#include <SeQuant/core/optimize/factorize.hpp>

#include <SeQuant/core/container.hpp>
#include <SeQuant/core/eval/eval_expr.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/optimize/cost_model.hpp>
#include <SeQuant/core/optimize/external_indices.hpp>
#include <SeQuant/core/optimize/fusion.hpp>
#include <SeQuant/core/optimize/fusion/graph.hpp>
#include <SeQuant/core/optimize/optimize.hpp>
#include <SeQuant/core/optimize/permutations.hpp>
#include <SeQuant/core/optimize/sum_cost.hpp>
#include <SeQuant/core/runtime.hpp>
#include <SeQuant/core/utility/expr.hpp>
#include <SeQuant/core/utility/indices.hpp>

#include <algorithm>
#include <atomic>
#include <bit>
#include <cmath>
#include <deque>
#include <functional>
#include <mutex>
#include <optional>
#include <queue>
#include <random>
#include <set>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace sequant::opt {
namespace {

using Scalar = Constant::scalar_type;
using Tensors = container::svector<ExprPtr>;
using Externals = container::set<Index>;

/// terms with more tensors are not factorized: the work per term is
/// exponential in their number
constexpr std::size_t max_tensors = 10;

/// a set of the tensors of a term
using Subset = std::uint32_t;

/// a set of the indices of a term, by their positions in Shape::indices
using Mask = std::uint64_t;

/// the extents and prices of a cost
struct Prices {
  std::function<std::size_t(const Index &)> extent;
  RooflineParams roofline;

  static Prices of(const OptimizeOptions &opts) {
    std::function<std::size_t(const Index &)> extent = opts.idx_to_extent;
    if (!extent)
      extent = [](const Index &idx) -> std::size_t {
        return idx.basis().extent();
      };
    return {.extent = std::move(extent), .roofline = opts.roofline};
  }

  template <typename Indices>
  double volume(const Indices &indices) const {
    double result = 1;
    for (const Index &idx : indices) result *= static_cast<double>(extent(idx));
    return result;
  }

  double contraction(const IndexSet &all, double operands_and_result) const {
    return sequant::opt::detail::roofline_op_cost(
        volume(all), operands_and_result, operands_and_result, roofline);
  }
};

std::shared_ptr<const fusion::Node> node_of(const Tensors &tensors, Subset m) {
  std::shared_ptr<const fusion::Node> node;
  for (std::size_t t = 0; t < tensors.size(); ++t)
    if (m >> t & 1)
      node = fusion::make_node(std::move(node), fusion::make_node(tensors[t]));
  return node;
}

Tensors pick(const Tensors &tensors, Subset m) {
  Tensors result;
  for (std::size_t t = 0; t < tensors.size(); ++t)
    if (m >> t & 1) result.push_back(tensors[t]);
  return result;
}

/// @returns the indices that occur once among the tensors in @p m
IndexSet lone_indices(const Tensors &tensors, Subset m) {
  container::map<Index, std::size_t> uses;
  for (const ExprPtr &x : pick(tensors, m))
    for (const Index &idx : fusion::indices_of(Tensors{x})) ++uses[idx];
  IndexSet result;
  for (const auto &[idx, n] : uses)
    if (n == 1) result.insert(idx);
  return result;
}

/// @returns what identifies the product of the tensors in @p m, which leaves
/// @p open open, up to the names of all its indices, if it has an identity
std::optional<std::size_t> network_id(fusion::ValueTable &values,
                                      const Tensors &tensors, Subset m,
                                      const IndexSet &open) {
  fusion::IndexColors colors;
  for (const Index &idx : open) colors.emplace(idx, 1);
  const auto node = node_of(tensors, m);
  try {
    return values.value(*node, *node, colors).id;
  } catch (const Exception &) {
    return std::nullopt;
  }
}

/// a hash of the labels and index spaces of the tensors in @p m
std::size_t shape_hash(const Tensors &tensors, Subset m) {
  std::size_t result = 0;
  for (std::size_t t = 0; t < tensors.size(); ++t) {
    if (!(m >> t & 1)) continue;
    const auto &tensor = tensors[t]->as<Tensor>();
    std::size_t one = std::hash<std::wstring_view>{}(tensor.label());
    // independent of the order of the slots, which symmetries may change
    for (const Index &idx : tensor.braketaux())
      if (idx.nonnull())
        one += std::hash<std::wstring_view>{}(idx.space().base_key()) * 31;
    // independent of the order of the tensors
    result += one * 0x9e3779b97f4a7c15ULL;
  }
  return result;
}

/// A product that is computed, identified once for all its uses
struct Computed {
  /// see network_id()
  std::size_t id;
  /// see shape_hash()
  std::size_t shape;
};

/// Identities of products that are shared by all who ask. Thread safe.
class Networks {
 public:
  std::optional<std::size_t> id(const Tensors &tensors, Subset m,
                                const IndexSet &open) {
    const std::lock_guard lock(mutex_);
    return network_id(values_, tensors, m, open);
  }

  std::optional<Computed> computed(const Tensors &product) {
    if (product.size() > max_tensors) return std::nullopt;
    const Subset all = (Subset{1} << product.size()) - 1;
    const auto i = id(product, all, lone_indices(product, all));
    if (!i) return std::nullopt;
    return Computed{.id = *i, .shape = shape_hash(product, all)};
  }

 private:
  std::mutex mutex_;
  fusion::ValueTable values_;
};

/// The values that are computed already. Thread safe.
class Available {
 public:
  Available(Networks &networks, const std::vector<Computed> &products)
      : networks_(networks) {
    for (const Computed &c : products) {
      ids_.insert(c.id);
      shapes_.insert(c.shape);
    }
  }

  template <typename Shape>
  bool contains(const Shape &shape, const Tensors &tensors, Subset m) const {
    // canonicalizing is expensive and serialized, most products can be ruled
    // out by the tensors they are made of
    if (!shapes_.contains(shape_hash(tensors, m))) return false;
    const auto id = networks_.id(tensors, m, shape.open_indices(m));
    return id && ids_.contains(*id);
  }

 private:
  Networks &networks_;
  std::unordered_set<std::size_t> ids_;
  std::unordered_set<std::size_t> shapes_;
};

/// Which indices every part of a product leaves open
struct Shape {
  /// the indices of the product
  container::svector<Index> indices;
  container::svector<double> extents;
  /// per subset of the tensors: its open indices and their volume
  std::vector<Mask> open;
  std::vector<double> volume;

  Shape(const Tensors &tensors, const Externals &externals,
        const Prices &prices) {
    const std::size_t n = tensors.size();
    const Subset full = (Subset{1} << n) - 1;
    container::svector<Mask> own(n, 0);
    Mask external = 0;
    for (std::size_t t = 0; t < n; ++t)
      for (const Index &idx : fusion::indices_of(Tensors{tensors[t]})) {
        auto it = std::ranges::find(indices, idx);
        if (it == indices.end()) {
          if (indices.size() == 64)
            throw Exception("factorize: a term has more than 64 indices");
          it = indices.insert(indices.end(), idx);
          extents.push_back(static_cast<double>(prices.extent(idx)));
          if (externals.contains(idx))
            external |= Mask{1} << (it - indices.begin());
        }
        own[t] |= Mask{1} << (it - indices.begin());
      }
    open.assign(full + 1, 0);
    volume.assign(full + 1, 1);
    for (Subset m = 1; m <= full; ++m) {
      Mask inside = 0, outside = external;
      for (std::size_t t = 0; t < n; ++t)
        (m >> t & 1 ? inside : outside) |= own[t];
      open[m] = inside & outside;
      volume[m] = volume_of(open[m]);
    }
  }

  double volume_of(Mask mask) const {
    double result = 1;
    for (; mask; mask &= mask - 1) result *= extents[std::countr_zero(mask)];
    return result;
  }

  bool is_open(Subset m, const Index &idx) const {
    const auto it = std::ranges::find(indices, idx);
    return it != indices.end() && (open[m] >> (it - indices.begin()) & 1);
  }

  IndexSet open_indices(Subset m) const {
    IndexSet result;
    for (Mask mask = open[m]; mask; mask &= mask - 1)
      result.insert(indices[std::countr_zero(mask)]);
    return result;
  }

  /// the cost of contracting the values of @p a and @p b
  double contraction(Subset a, Subset b, const RooflineParams &roofline) const {
    const double traffic = volume[a] + volume[b] + volume[a | b];
    return sequant::opt::detail::roofline_op_cost(volume_of(open[a] | open[b]),
                                                  traffic, traffic, roofline);
  }
};

/// The cheapest contraction order of every part of a product
struct Order {
  /// per subset: the cost of its cheapest order, and the first operand of its
  /// last contraction
  std::vector<double> cost;
  std::vector<Subset> split;

  /// finds the orders; what @p available has costs nothing
  Order(const Shape &shape, const Tensors &tensors, const Prices &prices,
        Available *available)
      : cost(shape.open.size(), 0), split(shape.open.size(), 0) {
    for (Subset m = 1; m < cost.size(); ++m) {
      if (std::popcount(m) < 2) continue;
      double best = -1;
      for (Subset a = (m - 1) & m; a; a = (a - 1) & m) {
        const Subset b = m ^ a;
        if (a < b) continue;
        const double c =
            cost[a] + cost[b] + shape.contraction(a, b, prices.roofline);
        if (best < 0 || c < best) best = c, split[m] = a;
      }
      cost[m] = available && available->contains(shape, tensors, m) ? 0 : best;
    }
  }

  /// @returns the product of the subset @p m, contracted in this order
  ExprPtr expr(const Tensors &tensors, Subset m) const {
    if (std::popcount(m) == 1) return tensors[std::countr_zero(m)]->clone();
    auto product = std::make_shared<Product>();
    product->append(1, expr(tensors, split[m]), Product::Flatten::No);
    product->append(1, expr(tensors, m ^ split[m]), Product::Flatten::No);
    return product;
  }
};

/// One way to write a term
struct Variant {
  Scalar coefficient;
  Tensors tensors;
};

/// A term, with its permuted forms if it is under a symmetrizer
using Term = std::vector<Variant>;

/// How to rank the factors
struct Ranking {
  /// the weight of the cost of forming a factor
  double factor_weight = 1;
  /// the spread of the random weights of the factors
  double noise = 0;
  /// a factor's gain is weighted by this power of the number of its terms
  double size_power = 0;
  std::uint64_t seed = 0;

  /// @returns the ranking of trial @p trial
  static Ranking of(std::size_t trial, std::uint64_t seed) {
    Ranking r;
    r.seed = seed + trial;
    if (trial == 0) return r;
    if (trial == 1) {
      r.factor_weight = 0.5;
      return r;
    }
    std::mt19937_64 rng(r.seed);
    std::uniform_real_distribution<double> uniform(0, 1);
    r.factor_weight = uniform(rng) < 0.3 ? 1 : uniform(rng);
    r.noise = uniform(rng) < 0.2 ? 0 : 2 * uniform(rng);
    r.size_power = uniform(rng) < 0.5 ? 0 : 2 * uniform(rng) - 1;
    return r;
  }
};

/// A factor taken out of a sum
struct Step {
  /// see Level::Candidate::group
  std::size_t group;
  /// the trial whose ranking factorized the sum of what was left
  std::size_t ranking;
  /// prescribed for what other sums get out of it, hence it need not pay off
  /// for this one alone. Not so when replayed: keeping such steps for good
  /// gets the search stuck.
  bool shared = false;
};

/// How to factorize a sum, as far as it is prescribed, and what was done
struct Plan {
  /// factors to take first, in this order, as far as two terms have them and,
  /// unless shared, they still pay off
  std::vector<Step> forced = {};
  /// factors not to take
  std::vector<std::size_t> banned = {};
  /// the factors taken
  std::vector<Step> taken = {};
};

/// The factorization of one sum
class Level {
 public:
  /// @param terms the summands
  /// @param externals the open indices of the sum
  /// @param forbidden indices that the factors enclosing the sum sum over
  Level(std::vector<Term> terms, Externals externals, IndexSet forbidden,
        const Prices &prices)
      : terms_(std::move(terms)),
        externals_(std::move(externals)),
        forbidden_(std::move(forbidden)),
        prices_(prices) {
    fusion::ValueTable values;
    fusion::IndexColors colors;
    for (const Index &idx : externals_) colors.emplace(idx, colors.size() + 1);
    std::map<std::vector<std::size_t>, std::size_t> groups;

    shapes_.resize(terms_.size());
    for (std::size_t t = 0; t < terms_.size(); ++t) {
      for (std::size_t v = 0; v < terms_[t].size(); ++v) {
        const Tensors &tensors = terms_[t][v].tensors;
        const Shape &shape =
            shapes_[t].emplace_back(tensors, externals_, prices_);
        const std::size_t n = tensors.size();
        if (n < 2) continue;
        const Subset full = (Subset{1} << n) - 1;
        const auto whole = node_of(tensors, full);
        for (Subset s = 1; s < full; ++s) {
          fusion::Value value;
          try {
            value = values.value(*node_of(tensors, s), *whole, colors);
          } catch (const Exception &) {
            continue;
          }
          const std::vector<std::size_t> key =
              interface(value, tensors, full ^ s, shape, colors);
          container::svector<std::uint8_t> slots;
          for (const Index &idx : value.slots)
            slots.push_back(std::ranges::find(shape.indices, idx) -
                            shape.indices.begin());
          const auto [it, inserted] = groups.try_emplace(key, groups.size());
          candidates_.push_back({.term = t,
                                 .variant = v,
                                 .factor = s,
                                 .group = it->second,
                                 .phase = value.phase,
                                 .slots = std::move(slots)});
        }
      }
    }
    num_groups_ = groups.size();
  }

  /// A product of some of the tensors of a term
  struct Part {
    std::size_t term;
    Tensors tensors;
    /// see network_id()
    std::size_t id;
  };

  /// What taking out the factors of a group leaves over
  struct Rest {
    std::size_t group;
    std::size_t id;
  };

  /// appends to @p parts the products within the terms, and to @p rests what
  /// the factors leave of them
  void networks(fusion::ValueTable &values, std::vector<Part> &parts,
                std::vector<Rest> &rests) const {
    std::map<std::tuple<std::size_t, std::size_t, Subset>, std::size_t> ids;
    for (const Candidate &c : candidates_) {
      const Tensors &tensors = terms_[c.term][c.variant].tensors;
      const Subset rest = ((Subset{1} << tensors.size()) - 1) ^ c.factor;
      const auto [it, inserted] = ids.try_emplace({c.term, c.variant, rest}, 0);
      if (inserted) {
        const auto id =
            network_id(values, tensors, rest, lone_indices(tensors, rest));
        it->second = id ? *id + 1 : 0;
        if (id && std::popcount(rest) > 1)
          parts.push_back({c.term, pick(tensors, rest), *id});
      }
      if (it->second) rests.push_back({c.group, it->second - 1});
    }
  }

  /// per term and variant
  using Orders = std::vector<std::vector<Order>>;

  /// The factors formed already, for solve() calls that have the same orders
  struct Cache {
    std::mutex mutex;
    /// by the ranking and the members of the group
    std::map<std::vector<std::size_t>, ExprPtr> products;
  };

  /// @returns the cheapest orders, given what @p available has
  Orders orders(Available *available) const {
    Orders result(terms_.size());
    for (std::size_t t = 0; t < terms_.size(); ++t)
      for (std::size_t v = 0; v < terms_[t].size(); ++v)
        result[t].emplace_back(shapes_[t][v], terms_[t][v].tensors, prices_,
                               available);
    return result;
  }

  /// @param orders see orders()
  /// @param trial the trial whose ranking chooses the factors beyond those
  /// prescribed by @p plan
  /// @returns the summands of the factorized sum
  std::vector<ExprPtr> solve(const Orders &orders, std::size_t trial,
                             std::uint64_t seed, Available *available,
                             Plan &plan, Cache *cache = nullptr) const {
    const Ranking ranking = Ranking::of(trial, seed);
    const std::size_t n_terms = terms_.size();
    std::vector<double> alone(n_terms);
    std::vector<std::size_t> best(n_terms, 0);
    for (std::size_t t = 0; t < n_terms; ++t)
      for (std::size_t v = 0; v < terms_[t].size(); ++v) {
        const double c = orders[t][v].cost.back();
        if (v == 0 || c < alone[t]) alone[t] = c, best[t] = v;
      }

    // the terms of every group, each with the cheapest way to take the factor
    // out of it
    struct Member {
      const Candidate *candidate;
      double saving;
    };
    struct Group {
      std::vector<Member> members;
      /// what forming the factor and contracting it with the sum costs
      double price = 0;
    };
    std::vector<Group> groups(num_groups_);
    for (const Candidate &c : candidates_) {
      const Order &order = orders[c.term][c.variant];
      const Shape &shape = shapes_[c.term][c.variant];
      const Subset rest = (order.cost.size() - 1) ^ c.factor;
      const double saving = alone[c.term] - order.cost[rest];
      // one addition per element of the residual
      if (!(saving > shape.volume[rest])) continue;
      Group &group = groups[c.group];
      if (group.members.empty())
        group.price = ranking.factor_weight * order.cost[c.factor] +
                      shape.contraction(c.factor, rest, prices_.roofline) -
                      shape.volume[rest];
      const Member member{&c, saving - shape.volume[rest]};
      if (!group.members.empty() &&
          group.members.back().candidate->term == c.term) {
        if (group.members.back().saving < member.saving)
          group.members.back() = member;
      } else {
        group.members.push_back(member);
      }
    }

    std::vector<char> used(n_terms, false);
    const auto gain = [&used](const Group &group) {
      double result = -group.price;
      std::size_t n = 0;
      for (const Member &m : group.members)
        if (!used[m.candidate->term]) result += m.saving, ++n;
      return n > 1 ? result : -1.0;
    };
    std::mt19937_64 rng(ranking.seed * 1000003 + n_terms);
    std::uniform_real_distribution<double> uniform(-1, 1);
    std::vector<double> weight(groups.size(), 1);
    // gains only shrink as terms are used, such that the queue needs updating
    // only where it is looked at
    std::priority_queue<std::pair<double, std::size_t>> queue;
    for (std::size_t g = 0; g < groups.size(); ++g) {
      if (ranking.noise != 0 || ranking.size_power != 0)
        weight[g] = std::exp(ranking.noise * uniform(rng)) *
                    std::pow(static_cast<double>(groups[g].members.size()),
                             ranking.size_power);
      if (const double x = gain(groups[g]); x > 0)
        queue.push({x * weight[g], g});
    }

    std::vector<ExprPtr> result;
    std::vector<char> closed(groups.size(), false);
    const auto take = [&](std::size_t g, std::size_t nested) {
      std::vector<const Candidate *> members;
      for (const Member &m : groups[g].members)
        if (!used[m.candidate->term]) members.push_back(m.candidate);
      for (const Candidate *m : members) used[m->term] = true;
      ExprPtr product = cached(cache, members, nested, [&] {
        return take_out(members, orders, nested, seed, available);
      });
      if (product) result.push_back(std::move(product));
      closed[g] = true;
      plan.taken.push_back({g, nested});
    };
    for (const std::size_t g : plan.banned)
      if (g < closed.size()) closed[g] = true;
    for (const Step &step : plan.forced) {
      if (closed[step.group]) continue;
      const Group &group = groups[step.group];
      const bool wanted =
          step.shared ? std::ranges::count_if(group.members,
                                              [&](const Member &m) {
                                                return !used[m.candidate->term];
                                              }) > 1
                      : gain(group) > 0;
      if (wanted) take(step.group, step.ranking);
    }
    while (!queue.empty()) {
      const auto [priority, g] = queue.top();
      queue.pop();
      const double now = gain(groups[g]);
      if (closed[g] || !(now > 0)) continue;
      if (now * weight[g] < priority * (1 - 1e-12)) {
        queue.push({now * weight[g], g});
        continue;
      }
      take(g, trial);
    }

    for (std::size_t t = 0; t < n_terms; ++t) {
      if (used[t]) continue;
      const Variant &variant = terms_[t][best[t]];
      const Order &order = orders[t][best[t]];
      ExprPtr expr = order.expr(variant.tensors, order.cost.size() - 1);
      result.push_back(scaled(std::move(expr), variant.coefficient));
    }
    return result;
  }

  /// @returns @p expr times @p factor
  static ExprPtr scaled(ExprPtr expr, const Scalar &factor) {
    if (factor == 1) return expr;
    if (expr->is<Product>()) {
      expr->as<Product>().scale(factor);
      return expr;
    }
    auto product = std::make_shared<Product>();
    product->scale(factor);
    product->append(1, std::move(expr), Product::Flatten::No);
    return product;
  }

 private:
  /// A part of a term in the role of the factor
  struct Candidate {
    std::size_t term;
    std::size_t variant;
    Subset factor;
    /// equal for factors that can be taken out together
    std::size_t group;
    std::int8_t phase;
    /// the open indices of the factor, in canonical order
    container::svector<std::uint8_t> slots;
  };

  /// @returns a copy of what @p form returns for these arguments
  template <typename Form>
  ExprPtr cached(Cache *cache, const std::vector<const Candidate *> &members,
                 std::size_t trial, const Form &form) const {
    if (!cache) return form();
    std::vector<std::size_t> key{trial};
    for (const Candidate *m : members)
      key.push_back(static_cast<std::size_t>(m - candidates_.data()));
    {
      const std::lock_guard lock(cache->mutex);
      if (const auto it = cache->products.find(key);
          it != cache->products.end())
        return it->second ? it->second->clone() : nullptr;
    }
    // equal keys give equal results, hence a race only repeats work
    ExprPtr product = form();
    const std::lock_guard lock(cache->mutex);
    cache->products.emplace(std::move(key),
                            product ? product->clone() : nullptr);
    return product;
  }

  /// @returns the open indices of the factor of @p c, in canonical order
  container::svector<Index> slot_indices(const Candidate &c) const {
    container::svector<Index> result;
    for (const std::uint8_t i : c.slots)
      result.push_back(shapes_[c.term][c.variant].indices[i]);
    return result;
  }

  /// @returns what identifies the factor @p value together with what the rest
  /// of the term, @p rest, does with its indices
  std::vector<std::size_t> interface(const fusion::Value &value,
                                     const Tensors &tensors, Subset rest,
                                     const Shape &shape,
                                     const fusion::IndexColors &colors) const {
    std::vector<std::size_t> result{value.id};
    for (const Index &idx : value.slots) {
      std::size_t kinds = 0;
      for (std::size_t t = 0; t < tensors.size(); ++t) {
        if (!(rest >> t & 1)) continue;
        const auto &tensor = tensors[t]->as<Tensor>();
        if (std::ranges::find(tensor.bra(), idx) != tensor.bra().end())
          kinds |= fusion::Bra;
        if (std::ranges::find(tensor.ket(), idx) != tensor.ket().end())
          kinds |= fusion::Ket;
        if (std::ranges::find(tensor.aux(), idx) != tensor.aux().end())
          kinds |= fusion::Aux;
      }
      result.push_back(kinds);
    }
    for (const Index &idx : shape.open_indices(rest))
      if (auto it = colors.find(idx); it != colors.end())
        result.push_back(8 + it->second);
    return result;
  }

  /// @returns the factor of @p members times the factorized sum of what is
  /// left of them, or null if that sum vanishes
  ExprPtr take_out(const std::vector<const Candidate *> &members,
                   const Orders &orders, std::size_t trial, std::uint64_t seed,
                   Available *available) const {
    const Candidate &first = *members.front();
    const Tensors &tensors = terms_[first.term][first.variant].tensors;
    const Order &order = orders[first.term][first.variant];
    const Tensors factor = pick(tensors, first.factor);

    const container::svector<Index> first_slots = slot_indices(first);
    Externals externals(first_slots.begin(), first_slots.end());
    for (const Index &idx : externals_)
      if (!shapes_[first.term][first.variant].is_open(first.factor, idx))
        externals.insert(idx);
    const CanonicalizeOptions canonical =
        CanonicalizeOptions::default_options()
            .copy_and_set(externals)
            .copy_and_set(CanonicalizeOptions::IgnoreNamedIndexLabel::No);
    IndexSet forbidden = forbidden_;
    for (const Index &idx : fusion::indices_of(factor)) forbidden.insert(idx);
    const IndexSet outer(externals_.begin(), externals_.end());

    // the residuals, equal ones added up
    std::vector<std::pair<ExprPtr, Scalar>> residuals;
    std::unordered_multimap<std::size_t, std::size_t> ids;
    for (const Candidate *m : members) {
      const Variant &variant = terms_[m->term][m->variant];
      const Subset full = (Subset{1} << variant.tensors.size()) - 1;
      const Tensors rest = pick(variant.tensors, full ^ m->factor);
      const auto map = fusion::residual_renaming(
          {.vertex = 0, .phase = m->phase, .slots = slot_indices(*m)},
          {.vertex = 0, .phase = first.phase, .slots = first_slots}, rest,
          factor, outer);
      auto product = std::make_shared<Product>();
      for (const ExprPtr &t : rest) {
        ExprPtr clone = t->clone();
        if (!map.empty()) clone->as<Tensor>().transform_indices(map);
        product->append(1, clone, Product::Flatten::No);
      }
      ExprPtr expr = product;
      canonicalize(expr, canonical);
      Scalar coefficient = variant.coefficient * Scalar(m->phase * first.phase);
      if (expr->is<Product>()) {
        coefficient *= expr->as<Product>().scalar();
        if (coefficient == 0) continue;
        expr->as<Product>().scale(Scalar(1) / expr->as<Product>().scalar());
      }
      const std::size_t hash = expr->hash_value();
      bool merged = false;
      for (auto [it, end] = ids.equal_range(hash); !merged && it != end; ++it)
        if (*residuals[it->second].first == *expr) {
          residuals[it->second].second += coefficient;
          merged = true;
        }
      if (!merged) {
        ids.emplace(hash, residuals.size());
        residuals.emplace_back(std::move(expr), coefficient);
      }
    }

    std::vector<Term> terms;
    for (const auto &[expr, coefficient] : residuals) {
      if (coefficient == 0) continue;
      Tensors rest;
      if (expr->is<Product>())
        for (const ExprPtr &f : expr->as<Product>().factors())
          rest.push_back(f);
      else
        rest.push_back(expr);
      // the dummies must differ from those of the enclosing factors
      const auto fresh =
          fusion::fresh_names(fusion::indices_of(rest), forbidden,
                              IndexSet(externals.begin(), externals.end()));
      if (!fresh.empty())
        for (ExprPtr &t : rest) {
          t = t->clone();
          t->as<Tensor>().transform_indices(fresh);
        }
      terms.push_back({Variant{coefficient, std::move(rest)}});
    }
    if (terms.empty()) return nullptr;

    const Level inner(std::move(terms), std::move(externals),
                      std::move(forbidden), prices_);
    Plan unprescribed;
    std::vector<ExprPtr> sum = inner.solve(inner.orders(available), trial, seed,
                                           available, unprescribed);
    auto product = std::make_shared<Product>();
    product->append(1, order.expr(tensors, first.factor), Product::Flatten::No);
    if (sum.size() == 1) {
      if (sum.front()->is<Product>()) {
        auto &lone = sum.front()->as<Product>();
        const Scalar scalar = lone.scalar();
        if (scalar != 1) {
          product->scale(scalar);
          lone.scale(Scalar(1) / scalar);
        }
      }
      product->append(1, sum.front(), Product::Flatten::No);
    } else {
      product->append(1, ex<Sum>(sum.begin(), sum.end()), Product::Flatten::No);
    }
    return product;
  }

  std::vector<Term> terms_;
  Externals externals_;
  IndexSet forbidden_;
  const Prices &prices_;
  /// per term and variant
  std::vector<std::vector<Shape>> shapes_;
  std::vector<Candidate> candidates_;
  std::size_t num_groups_ = 0;
};

/// runs @p job (i) for every i below @p n on num_threads() threads, in order
/// of i. Unlike sequant::for_each, this needs no parallel standard library.
template <typename Job>
void run_in_parallel(std::size_t n, const Job &job) {
  std::atomic<std::size_t> next = 0;
  parallel_do([&](int) {
    for (std::size_t i = next++; i < n; i = next++) job(i);
  });
}

using Node = FullBinaryNode<EvalExpr>;

/// @returns whether there is nothing to compute in @p result, which then has no
/// tree
bool is_trivial(const ResultExpr &result) {
  const ExprPtr &expr = result.expression();
  return expr->is<Constant>() || (expr->is<Sum>() && expr->size() == 0);
}

/// the tree of @p result. Its intermediates do not distinguish bra from ket, as
/// in export, which allows any pair of slots to be contracted.
Node tree_of(const ResultExpr &result) {
  return binarize<EvalExpr>(result, {.merge_indices = true});
}

/// The cost of evaluating expressions, every distinct intermediate once
class SharedCost {
 public:
  explicit SharedCost(const Prices &prices) : prices_(prices) {}

  /// the values with these hashes are computed already
  void assume(const std::unordered_set<std::size_t> &computed) {
    seen_.insert(computed.begin(), computed.end());
  }

  /// @returns the hashes of the values charged for or assumed so far. The
  /// partial sums within a sum are not among them, as their additions are
  /// charged to the whole sum only.
  const std::unordered_set<std::size_t> &values() const { return seen_; }

  /// @returns what evaluating @p result adds to the cost
  double add(const ResultExpr &result) {
    return is_trivial(result) ? 0 : add(tree_of(result));
  }

  /// @returns what the value of @p node adds to the cost
  double add(const Node &node) {
    // values are identified by their hash alone, such that the trees need not
    // be kept; a collision would only distort the estimate
    if (node.leaf() || !seen_.insert(hash::value(*node)).second) return 0;
    if (node->op_type() == EvalOp::Sum) {
      std::vector<const Node *> summands;
      collect_summands(node, summands);
      std::unordered_set<std::size_t> distinct;
      double result = 0;
      for (const Node *s : summands) {
        distinct.insert(hash::value(**base(*s)));
        result += add(*s);
      }
      const double size = prices_.volume(node->canon_indices());
      const auto n = static_cast<double>(summands.size());
      return result + sequant::opt::detail::roofline_op_cost(
                          size * n,
                          size * (n + static_cast<double>(distinct.size())),
                          2 * size, prices_.roofline);
    }
    double result = add(node.left()) + add(node.right());
    if (node->op_type() == EvalOp::Product && node.left()->is_tensor() &&
        node.right()->is_tensor()) {
      IndexSet all;
      double traffic = 0;
      for (const Node *n : {&node, &node.left(), &node.right()}) {
        for (const Index &idx : (*n)->canon_indices()) all.insert(idx);
        traffic += prices_.volume((*n)->canon_indices());
      }
      result += prices_.contraction(all, traffic);
    }
    return result;
  }

 private:
  /// @returns @p node without a numerical factor
  static const Node *base(const Node &node) {
    if (!node.leaf() && node->op_type() == EvalOp::Product) {
      if (node.left()->is_scalar()) return &node.right();
      if (node.right()->is_scalar()) return &node.left();
    }
    return &node;
  }

  static void collect_summands(const Node &node,
                               std::vector<const Node *> &result) {
    if (!node.leaf() && node->op_type() == EvalOp::Sum) {
      collect_summands(node.left(), result);
      collect_summands(node.right(), result);
    } else {
      result.push_back(&node);
    }
  }

  const Prices &prices_;
  std::unordered_set<std::size_t> seen_;
};

/// appends the factors of @p product and of the products within it to @p term
/// @returns whether these are all tensors and numbers
bool collect_factors(const Product &product, Variant &term) {
  term.coefficient *= product.scalar();
  for (const ExprPtr &factor : product.factors()) {
    if (factor->is<Tensor>())
      term.tensors.push_back(factor);
    else if (!factor->is<Product>() ||
             !collect_factors(factor->as<Product>(), term))
      return false;
  }
  return true;
}

/// @returns the tensors of @p summand if it can take part in factorization.
/// How they are nested does not matter, as factorization chooses the order.
std::optional<Variant> flat_term(const ExprPtr &summand) {
  Variant result{.coefficient = 1, .tensors = {}};
  if (summand->is<Tensor>()) {
    result.tensors.push_back(summand);
  } else if (summand->is<Product>()) {
    if (!collect_factors(summand->as<Product>(), result)) return std::nullopt;
  } else {
    return std::nullopt;
  }
  if (result.tensors.empty() || result.tensors.size() > max_tensors ||
      result.coefficient == 0)
    return std::nullopt;
  container::map<Index, std::size_t> uses;
  for (const ExprPtr &t : result.tensors) {
    if (detail::is_symmetrization_operator(t)) return std::nullopt;
    IndexSet own;
    for (const Index &idx : t->as<Tensor>().braketaux()) {
      if (!idx.nonnull()) continue;
      if (idx.has_proto_indices() || !own.insert(idx).second)
        return std::nullopt;
      ++uses[idx];
    }
  }
  // the indices of a term must fit into a Mask
  if (uses.size() > 64) return std::nullopt;
  // no hyperindices
  for (const auto &[idx, n] : uses)
    if (n > 2) return std::nullopt;
  return result;
}

/// @returns @p expr with a number that multiplies it as a whole moved into the
/// summands
ExprPtr unscaled(ExprPtr expr) {
  if (!expr->is<Product>()) return expr;
  const auto &product = expr->as<Product>();
  if (product.factors().size() != 1 || !product.factor(0)->is<Sum>())
    return expr;
  std::vector<ExprPtr> summands;
  for (const ExprPtr &summand : product.factor(0)->as<Sum>().summands())
    summands.push_back(Level::scaled(summand->clone(), product.scalar()));
  return ex<Sum>(summands.begin(), summands.end());
}

/// takes the symmetrizer off @p result, which must own its expression
std::optional<ExprPtr> take_symmetrizer(ResultExpr &result) {
  result.expression() = unscaled(result.expression());
  // a symmetrizer on only some of the summands can not be put back
  if (result.expression()->is<Sum>()) {
    std::optional<std::optional<ExprPtr>> first;
    for (const ExprPtr &summand : result.expression()->as<Sum>().summands()) {
      ExprPtr copy = summand->clone();
      std::optional<ExprPtr> own = pop_symmetrizer(copy);
      if (!first)
        first = std::move(own);
      else if (*first != own)
        throw Exception(
            "factorize: a symmetrizer must multiply all summands or none");
    }
  }
  std::optional<ExprPtr> symmetrizer = pop_symmetrizer(result);
  result.expression() = unscaled(result.expression());
  return symmetrizer;
}

/// One result and the best way found to compute it
struct Work {
  ResultExpr input;
  std::optional<ExprPtr> symmetrizer = {};
  /// the factorization of the flat summands; null: nothing to factorize
  std::unique_ptr<Level> level = {};
  /// the other summands, optimized
  std::vector<ExprPtr> others = {};
  /// the best found so far, without the symmetrizer
  std::optional<ResultExpr> best = {};
  /// the factors that the best takes out of the sum, empty if it is not a
  /// factorization of level
  std::vector<Step> steps = {};
  /// what the best costs on top of the intermediates of other results
  double cost = 0;
  /// the trial that found it, to break ties
  std::size_t trial = 0;
};

/// @returns the result of @p w with @p summands as its factorization
ResultExpr assemble(const Work &w, std::vector<ExprPtr> summands) {
  for (const ExprPtr &other : w.others) summands.push_back(other->clone());
  ResultExpr result = w.input.clone();
  result.expression() = summands.empty() ? ex<Constant>(0)
                        : summands.size() == 1
                            ? summands.front()
                            : ex<Sum>(summands.begin(), summands.end());
  return result;
}

/// @returns the binary contractions of tensors in @p result whose value has at
/// least @p threshold elements, with the hashes of their values
std::vector<std::pair<Tensors, std::size_t>> contractions_of(
    const ResultExpr &result, double threshold, const Prices &prices) {
  std::vector<std::pair<Tensors, std::size_t>> found;
  if (is_trivial(result)) return found;
  tree_of(result).visit(
      [&](const Node &node) {
        if (node.leaf() || node->op_type() != EvalOp::Product ||
            !node.left().leaf() || !node.right().leaf() ||
            !node.left()->is_tensor() || !node.right()->is_tensor())
          return;
        Tensors operands{node.left()->expr()->clone(),
                         node.right()->expr()->clone()};
        if (prices.volume(fusion::indices_of(operands)) < threshold) return;
        found.emplace_back(std::move(operands), hash::value(*node));
      },
      TreeTraversal::PreOrder);
  return found;
}

/// What the search of one result needs to know about another
struct Profile {
  /// of the result; building it modifies the expression, hence it can not be
  /// done by several threads
  std::optional<Node> tree = {};
  /// the hashes of the values it is charged for, see SharedCost::values()
  std::vector<std::size_t> values = {};
  /// its expensive binary contractions
  std::vector<Computed> expensive = {};
  /// its cost on its own
  double cost = 0;
};

Profile profile_of(const ResultExpr &result, double threshold,
                   const Prices &prices, Networks &networks) {
  Profile profile;
  if (is_trivial(result)) return profile;
  profile.tree.emplace(tree_of(result));
  for (const auto &[operands, _] : contractions_of(result, threshold, prices))
    if (const auto c = networks.computed(operands))
      profile.expensive.push_back(*c);
  SharedCost cost(prices);
  profile.cost = cost.add(*profile.tree);
  profile.values.assign(cost.values().begin(), cost.values().end());
  return profile;
}

/// The values that results could share, found by what their sums have in common
class Targets {
 public:
  /// a group of factors of the sum of a result, see Level::Candidate::group
  using Group = std::pair<std::size_t, std::size_t>;

  /// A change of several results at once
  struct Target {
    std::vector<std::size_t> results;
    /// the groups to take out of them, for a shared sum
    std::vector<Group> groups;
    /// the product to take as computed, for a shared product
    std::optional<Computed> product;
  };

  /// results that are affected by one target at most
  static constexpr std::size_t max_results = 16;

  Targets(const std::deque<Work> &work, Networks &networks) {
    fusion::ValueTable values;
    std::unordered_map<std::size_t, std::size_t> products;
    for (std::size_t i = 0; i < work.size(); ++i) {
      if (!work[i].level) continue;
      std::vector<Level::Part> parts;
      std::vector<Level::Rest> rests;
      work[i].level->networks(values, parts, rests);
      for (Level::Part &part : parts) {
        const auto [it, inserted] =
            products.try_emplace(part.id, products_.size());
        if (inserted) products_.push_back({.tensors = std::move(part.tensors)});
        SharedProduct &product = products_[it->second];
        ++product.uses;
        if (product.results.empty() || product.results.back() != i)
          product.results.push_back(i);
      }
      std::map<std::size_t, std::set<std::size_t>> left;
      for (const Level::Rest &rest : rests) left[rest.group].insert(rest.id);
      for (const auto &[group, ids] : left) {
        if (ids.size() < 2) continue;
        for (const std::size_t id : ids) by_rest_[id].push_back({i, group});
        groups_.push_back({{i, group}, {ids.begin(), ids.end()}});
      }
    }
    std::erase_if(products_, [](const SharedProduct &p) { return p.uses < 2; });
    for (SharedProduct &p : products_) {
      p.computed = networks.computed(p.tensors);
      p.tensors = {};
    }
  }

  /// @returns a target picked at random, or nothing if none was found
  std::optional<Target> pick(std::mt19937_64 &rng) const {
    constexpr std::size_t attempts = 32;
    if (!products_.empty() && (groups_.empty() || rng() % 2)) {
      const SharedProduct &product = products_[rng() % products_.size()];
      Target target{.results = product.results,
                    .groups = {},
                    .product = product.computed};
      if (target.results.size() > max_results) {
        std::ranges::shuffle(target.results, rng);
        target.results.resize(max_results);
      }
      return target;
    }
    for (std::size_t a = 0; a < attempts && !groups_.empty(); ++a) {
      const auto &[group, ids] = groups_[rng() % groups_.size()];
      const std::size_t first = rng() % ids.size();
      const std::size_t second =
          (first + 1 + rng() % (ids.size() - 1)) % ids.size();
      const std::vector<Group> &x = by_rest_.at(ids[first]);
      const std::vector<Group> &y = by_rest_.at(ids[second]);
      Target target;
      std::ranges::set_intersection(x, y, std::back_inserter(target.groups));
      if (target.groups.size() < 2) continue;
      std::ranges::shuffle(target.groups, rng);
      if (target.groups.size() > max_results) target.groups.resize(max_results);
      for (const Group &g : target.groups)
        if (std::ranges::find(target.results, g.first) == target.results.end())
          target.results.push_back(g.first);
      return target;
    }
    return std::nullopt;
  }

 private:
  struct SharedProduct {
    Tensors tensors;
    std::optional<Computed> computed = {};
    std::size_t uses = 0;
    std::vector<std::size_t> results = {};
  };

  std::vector<SharedProduct> products_;
  std::vector<std::pair<Group, std::vector<std::size_t>>> groups_;
  /// the groups that leave a network over, in ascending order
  std::unordered_map<std::size_t, std::vector<Group>> by_rest_;
};

/// Changes several results at once, such that they share a value that may not
/// pay off for any of them alone
///
/// @param moves the number of factorizations that may be tried; reduced by
/// those that were
void share(std::deque<Work> &work, std::vector<Profile> &profiles,
           const Targets &targets, std::size_t &moves, std::size_t &trial,
           std::mt19937_64 &rng, std::uint64_t seed, double threshold,
           const Prices &prices, Networks &networks) {
  /// targets tried at once, against the same results
  constexpr std::size_t batch = 16;

  struct Proposal {
    Targets::Target target;
    std::size_t trial;
    /// per affected result, the new form if it is to be taken
    std::vector<std::optional<ResultExpr>> results = {};
    std::vector<std::vector<Step>> steps = {};
    double gain = 0;
  };
  std::vector<Proposal> proposals;
  for (std::size_t k = 0; k < batch && moves > 0; ++k) {
    std::optional<Targets::Target> target = targets.pick(rng);
    if (!target) continue;
    moves -= std::min(moves, target->results.size());
    // equal rankings factorize equal sums equally
    proposals.push_back(
        {.target = std::move(*target), .trial = rng() % 2 ? 0 : trial++});
  }

  run_in_parallel(proposals.size(), [&](std::size_t p) {
    Proposal &proposal = proposals[p];
    const Targets::Target &target = proposal.target;
    const std::size_t n = target.results.size();
    const auto affected = [&target](std::size_t j) {
      return std::ranges::find(target.results, j) != target.results.end();
    };
    std::unordered_set<std::size_t> computed;
    for (std::size_t j = 0; j < work.size(); ++j)
      if (!affected(j))
        computed.insert(profiles[j].values.begin(), profiles[j].values.end());

    proposal.results.resize(n);
    proposal.steps.resize(n);
    for (std::size_t a = 0; a < n; ++a) {
      const std::size_t i = target.results[a];
      const Work &w = work[i];
      std::vector<Computed> available;
      if (target.product) available.push_back(*target.product);
      for (std::size_t j = 0; j < work.size(); ++j)
        if (!affected(j))
          available.insert(available.end(), profiles[j].expensive.begin(),
                           profiles[j].expensive.end());
      Available known(networks, available);
      Plan plan;
      for (const auto &[result, group] : target.groups)
        if (result == i)
          plan.forced.push_back({group, proposal.trial, /*shared=*/true});
      plan.forced.insert(plan.forced.end(), w.steps.begin(), w.steps.end());
      proposal.results[a] =
          assemble(w, w.level->solve(w.level->orders(&known), proposal.trial,
                                     seed, &known, plan));
      proposal.steps[a] = std::move(plan.taken);
    }

    // the cost of the affected results, with the new forms of those in use.
    // Forming a tree is far more expensive than pricing it, hence only once.
    std::vector<std::optional<Node>> after(n);
    for (std::size_t a = 0; a < n; ++a) {
      if (!is_trivial(*proposal.results[a]))
        after[a].emplace(tree_of(*proposal.results[a]));
    }
    std::vector<char> use(n, false);
    const auto total = [&] {
      SharedCost cost(prices);
      cost.assume(computed);
      double result = 0;
      for (std::size_t a = 0; a < n; ++a)
        if (const auto &tree =
                use[a] ? after[a] : profiles[target.results[a]].tree)
          result += cost.add(*tree);
      return result;
    };
    const double old = total();
    use.assign(n, true);
    double best = total();
    for (std::size_t a = 0; a < n; ++a) {
      use[a] = false;
      if (const double c = total(); c < best)
        best = c;
      else
        use[a] = true;
    }
    proposal.gain = old - best;
    for (std::size_t a = 0; a < n; ++a)
      if (!use[a]) proposal.results[a].reset();
  });

  const auto best = std::ranges::max_element(proposals, {}, &Proposal::gain);
  // only real gains, as the order of the additions alone would change the sum
  if (best == proposals.end() || !(best->gain > 0)) return;
  for (std::size_t a = 0; a < best->target.results.size(); ++a) {
    if (!best->results[a]) continue;
    const std::size_t i = best->target.results[a];
    work[i].best = std::move(best->results[a]);
    work[i].steps = std::move(best->steps[a]);
    profiles[i] = profile_of(*work[i].best, threshold, prices, networks);
  }
}

/// Improves the best of the results by undoing some of the factors taken out of
/// one of them and choosing others. A change is kept if the cost of all results
/// together does not grow.
///
/// This is a large neighborhood search (P. Shaw, CP 1998,
/// doi:10.1007/3-540-49481-2_30; S. Ropke, D. Pisinger, Transp. Sci. 40, 455
/// (2006), doi:10.1287/trsc.1050.0135).
///
/// @param moves the number of factorizations to try
/// @param threshold see contractions_of()
void improve(std::deque<Work> &work, std::size_t moves, std::uint64_t seed,
             double threshold, const Prices &prices, Networks &networks) {
  /// tried at once; fixed, such that results do not depend on the threads
  constexpr std::size_t batch = 32;
  /// batches spent on a result before another one is picked
  constexpr std::size_t batches_per_visit = 4;

  std::vector<Profile> profiles(work.size());
  run_in_parallel(work.size(), [&](std::size_t i) {
    profiles[i] = profile_of(*work[i].best, threshold, prices, networks);
  });

  std::mt19937_64 rng(seed + 1);
  // the rankings of the rounds are not tried again
  std::size_t trial = 1'000'000;
  const Targets targets(work, networks);
  for (std::size_t visit = 0; moves > 0; ++visit) {
    if (visit % 4 == 1) {
      // gains tend to open further ones
      for (std::size_t b = 0; b < batches_per_visit && moves > 0; ++b)
        share(work, profiles, targets, moves, trial, rng, seed, threshold,
              prices, networks);
      continue;
    }
    // results are picked in proportion to what they cost
    std::vector<double> weights;
    for (std::size_t i = 0; i < work.size(); ++i)
      weights.push_back(work[i].level ? profiles[i].cost : 0);
    if (std::ranges::none_of(weights, [](double w) { return w > 0; })) return;
    const std::size_t i = std::discrete_distribution<std::size_t>(
        weights.begin(), weights.end())(rng);
    Work &w = work[i];

    std::unordered_set<std::size_t> computed;
    std::vector<Computed> available;
    for (std::size_t j = 0; j < work.size(); ++j) {
      if (j == i) continue;
      computed.insert(profiles[j].values.begin(), profiles[j].values.end());
      available.insert(available.end(), profiles[j].expensive.begin(),
                       profiles[j].expensive.end());
    }
    // the cost that the others do not cover, which is what a change of this
    // result changes in the cost of all of them
    const auto cost_of = [&](const ResultExpr &result) {
      SharedCost cost(prices);
      cost.assume(computed);
      return cost.add(result);
    };
    Available known(networks, available);
    const Level::Orders orders = w.level->orders(&known);
    Level::Cache cache;
    double best = cost_of(*w.best);
    bool changed = false;

    for (std::size_t b = 0; b < batches_per_visit && moves > 0; ++b) {
      const std::size_t n = std::min(batch, moves);
      moves -= n;
      std::vector<Plan> plans(n);
      std::vector<std::size_t> trials(n);
      for (std::size_t k = 0; k < n; ++k) {
        trials[k] = trial++;
        const std::vector<Step> &steps = w.steps;
        // some start from scratch, which finds what lies far from the best
        if (steps.empty() || rng() % 8 == 0) continue;
        std::vector<char> drop(steps.size(), false);
        const std::size_t count =
            1 + rng() % std::min(steps.size(), 1 + steps.size() / 4);
        // a run of consecutive choices or scattered ones
        const bool run = rng() % 2;
        const std::size_t at = rng() % steps.size();
        for (std::size_t d = 0; d < count; ++d)
          drop[run ? (at + d) % steps.size() : rng() % steps.size()] = true;
        for (std::size_t s = 0; s < steps.size(); ++s) {
          if (!drop[s])
            plans[k].forced.push_back(steps[s]);
          else if (rng() % 2)
            plans[k].banned.push_back(steps[s].group);
        }
      }
      std::vector<std::optional<ResultExpr>> candidates(n);
      std::vector<double> costs(n);
      run_in_parallel(n, [&](std::size_t k) {
        candidates[k] = assemble(w, w.level->solve(orders, trials[k], seed,
                                                   &known, plans[k], &cache));
        costs[k] = cost_of(*candidates[k]);
      });
      const std::size_t k = static_cast<std::size_t>(
          std::ranges::min_element(costs) - costs.begin());
      // equally good ones are accepted to move on from where the search is
      if (costs[k] <= best) {
        best = costs[k];
        w.best = std::move(candidates[k]);
        w.steps = std::move(plans[k].taken);
        changed = true;
      }
    }
    if (changed) profiles[i] = profile_of(*w.best, threshold, prices, networks);
  }
}

}  // namespace

double detail::factorized_cost(const std::vector<ResultExpr> &results,
                               const OptimizeOptions &opts) {
  const Prices prices = Prices::of(opts);
  SharedCost cost(prices);
  double total = 0;
  for (const ResultExpr &result : results) {
    ResultExpr bare = result.clone();
    pop_symmetrizer(bare);
    total += cost.add(bare);
  }
  return total;
}

std::vector<ResultExpr> factorize(std::vector<ResultExpr> results,
                                  const OptimizeOptions &opts,
                                  const FactorizationOptions &search,
                                  FactorizationStats *stats) {
  const Prices prices = Prices::of(opts);
  OptimizeOptions single = opts;
  single.global = {};
  single.fuse = false;
  single.pinned = nullptr;
  single.recording = nullptr;
  single.term_batch_axes = {};
  OptimizeOptions fused = single;
  fused.fuse = true;

  std::deque<Work> work;
  for (ResultExpr &result : results) {
    // popping the symmetrizer changes the expression, which the caller shares
    Work &w = work.emplace_back(Work{.input = result.clone()});
    w.symmetrizer = take_symmetrizer(w.input);
  }

  // the cost of a result on top of @p computed
  const auto cost_of = [&prices](
                           const ResultExpr &result,
                           const std::unordered_set<std::size_t> &computed) {
    SharedCost cost(prices);
    cost.assume(computed);
    return cost.add(result);
  };

  std::mutex mutex;
  // the cost of all results evaluated term by term
  SharedCost single_cost(prices);
  double cost_single_term = 0;

  // the baselines and the data that all trials of a result share
  run_in_parallel(work.size(), [&](std::size_t i) {
    Work &w = work[i];
    if (stats) {
      ResultExpr alone = w.input.clone();
      optimize(alone, single);
      const std::lock_guard lock(mutex);
      cost_single_term += single_cost.add(alone);
    }
    w.best = w.input.clone();
    optimize(*w.best, fused);
    w.cost = cost_of(*w.best, {});

    const ExprPtr &sum = w.input.expression();
    if (!sum->is<Sum>()) return;
    const IndexSet head = head_indices(w.input);
    const Externals externals(head.begin(), head.end());
    std::vector<detail::Image> images{{}};
    if (w.symmetrizer)
      images = detail::images_of((*w.symmetrizer)->as<Tensor>());
    std::vector<Term> terms;
    for (const ExprPtr &summand : sum->as<Sum>().summands()) {
      const std::optional<Variant> flat = flat_term(summand);
      if (!flat) {
        ResultExpr other = w.input.clone();
        other.expression() = summand->clone();
        optimize(other, single);
        w.others.push_back(other.expression());
        continue;
      }
      Term &term = terms.emplace_back();
      for (const detail::Image &image : images) {
        Variant variant{.coefficient = flat->coefficient * Scalar(image.sign),
                        .tensors = {}};
        for (const ExprPtr &t : flat->tensors)
          variant.tensors.push_back(detail::permuted(t, image));
        term.push_back(std::move(variant));
      }
    }
    if (terms.size() > 1)
      w.level = std::make_unique<Level>(std::move(terms), externals, IndexSet{},
                                        prices);
  });

  // A result may count on an intermediate of another one that changes in the
  // same round, hence the best state of all results is remembered
  double best_total = 0;
  std::vector<ResultExpr> snapshot;
  std::vector<std::vector<Step>> snapshot_steps;
  /// @returns whether the current results are noticeably better than any
  /// before
  const auto remember = [&] {
    SharedCost total(prices);
    double cost = 0;
    for (const Work &w : work) cost += total.add(*w.best);
    if (!snapshot.empty() && !(cost < best_total)) return false;
    const bool noticeably = cost < best_total * (1 - 1e-3);
    best_total = cost;
    snapshot.clear();
    snapshot_steps.clear();
    for (const Work &w : work) {
      snapshot.push_back(*w.best);
      snapshot_steps.push_back(w.steps);
    }
    return noticeably;
  };
  remember();

  Networks networks;
  for (std::size_t round = 0; round < search.rounds; ++round) {
    // what each result may take as computed: the intermediates of its own best
    // and the expensive ones of the others
    std::vector<std::vector<Computed>> available(work.size());
    std::vector<std::unordered_set<std::size_t>> computed(work.size());
    if (round > 0) {
      double whole = 0;
      for (const Work &w : work) whole += w.cost;
      // only the expensive ones: looking the others up costs more than
      // reusing them gains
      const double threshold = 1e-4 * whole;
      std::vector<std::vector<std::pair<Tensors, std::size_t>>> expensive(
          work.size());
      run_in_parallel(work.size(), [&](std::size_t i) {
        expensive[i] = contractions_of(*work[i].best, threshold, prices);
      });
      std::vector<std::vector<std::optional<Computed>>> identified(work.size());
      for (std::size_t j = 0; j < work.size(); ++j)
        for (const auto &[tensors, _] : expensive[j])
          identified[j].push_back(networks.computed(tensors));
      run_in_parallel(work.size(), [&](std::size_t i) {
        for (std::size_t j = 0; j < work.size(); ++j)
          for (std::size_t e = 0; e < expensive[j].size(); ++e) {
            const auto &[tensors, hash] = expensive[j][e];
            if (identified[j][e]) available[i].push_back(*identified[j][e]);
            // its own intermediates are part of what a result costs
            if (j != i) computed[i].insert(hash);
          }
        work[i].cost = cost_of(*work[i].best, computed[i]);
      });
    }

    std::deque<Available> known;
    std::vector<Level::Orders> orders(work.size());
    std::vector<std::pair<std::size_t, std::size_t>> jobs;
    for (std::size_t i = 0; i < work.size(); ++i) {
      known.emplace_back(networks, available[i]);
      if (!work[i].level) continue;
      for (std::size_t t = 0; t < search.trials; ++t)
        jobs.emplace_back(round * search.trials + t, i);
    }
    run_in_parallel(work.size(), [&](std::size_t i) {
      if (work[i].level && search.trials > 0)
        orders[i] = work[i].level->orders(round ? &known[i] : nullptr);
    });
    // the large results first, for a better balance of the threads
    std::ranges::stable_sort(jobs, {}, [&work](const auto &job) {
      return -static_cast<std::ptrdiff_t>(
          work[job.second].input.expression()->size());
    });

    run_in_parallel(jobs.size(), [&](std::size_t job) {
      const auto [trial, i] = jobs[job];
      // every round tries the two fixed rankings and new random ones
      std::size_t ranking = trial % search.trials;
      if (ranking > 1) ranking += (trial / search.trials) * 7919;
      Work &w = work[i];
      Plan plan;
      ResultExpr candidate =
          assemble(w, w.level->solve(orders[i], ranking, search.seed,
                                     round ? &known[i] : nullptr, plan));
      const double cost = cost_of(candidate, computed[i]);
      const std::lock_guard lock(mutex);
      if (cost < w.cost || (cost == w.cost && trial < w.trial)) {
        w.best = std::move(candidate);
        w.steps = std::move(plan.taken);
        w.cost = cost;
        w.trial = trial;
      }
    });
    if (!remember() && round > 0) break;
  }

  if (search.moves > 0) {
    for (std::size_t i = 0; i < work.size(); ++i) {
      work[i].best = snapshot[i];
      work[i].steps = std::move(snapshot_steps[i]);
    }
    const double threshold = 1e-4 * best_total;
    improve(work, search.moves, search.seed, threshold, prices, networks);
    remember();
  }

  std::vector<ResultExpr> out;
  for (std::size_t i = 0; i < work.size(); ++i) {
    ResultExpr result = std::move(snapshot[i]);
    push_symmetrizer(result, std::move(work[i].symmetrizer));
    out.push_back(std::move(result));
  }
  if (stats)
    *stats = {.cost_single_term = cost_single_term, .cost = best_total};
  return out;
}

}  // namespace sequant::opt
