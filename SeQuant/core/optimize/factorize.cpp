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

/// The values that are computed already. Thread safe.
class Available {
 public:
  /// @param products tensor networks that are computed
  explicit Available(const std::vector<Tensors> &products) {
    for (const Tensors &t : products) {
      if (t.size() > max_tensors) continue;
      container::map<Index, std::size_t> uses;
      for (const ExprPtr &x : t)
        for (const Index &idx : fusion::indices_of(Tensors{x})) ++uses[idx];
      IndexSet open;
      for (const auto &[idx, n] : uses)
        if (n == 1) open.insert(idx);
      if (auto id = this->id(t, (Subset{1} << t.size()) - 1, open)) {
        ids_.insert(*id);
        shapes_.insert(shape(t, (Subset{1} << t.size()) - 1));
      }
    }
  }

  template <typename Shape>
  bool contains(const Shape &shape_of, const Tensors &tensors, Subset m) {
    // canonicalizing is expensive and serialized, most products can be ruled
    // out by the tensors they are made of
    if (!shapes_.contains(shape(tensors, m))) return false;
    const auto id = this->id(tensors, m, shape_of.open_indices(m));
    return id && ids_.contains(*id);
  }

 private:
  /// identifies a product up to the names of all its indices
  std::optional<std::size_t> id(const Tensors &tensors, Subset m,
                                const IndexSet &open) {
    fusion::IndexColors colors;
    for (const Index &idx : open) colors.emplace(idx, 1);
    const auto node = node_of(tensors, m);
    const std::lock_guard lock(mutex_);
    try {
      return values_.value(*node, *node, colors).id;
    } catch (const Exception &) {
      return std::nullopt;
    }
  }

  std::mutex mutex_;
  fusion::ValueTable values_;
  std::unordered_set<std::size_t> ids_;
  std::unordered_set<std::size_t> shapes_;

  /// a hash of the labels and index spaces of the tensors in @p m
  static std::size_t shape(const Tensors &tensors, Subset m) {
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

  /// @returns the summands of the factorized sum
  std::vector<ExprPtr> solve(const Ranking &ranking,
                             Available *available) const {
    const std::size_t n_terms = terms_.size();
    std::vector<std::vector<Order>> orders(n_terms);
    std::vector<double> alone(n_terms);
    std::vector<std::size_t> best(n_terms, 0);
    for (std::size_t t = 0; t < n_terms; ++t)
      for (std::size_t v = 0; v < terms_[t].size(); ++v) {
        orders[t].emplace_back(shapes_[t][v], terms_[t][v].tensors, prices_,
                               available);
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
    while (!queue.empty()) {
      const auto [priority, g] = queue.top();
      queue.pop();
      const double now = gain(groups[g]);
      if (!(now > 0)) continue;
      if (now * weight[g] < priority * (1 - 1e-12)) {
        queue.push({now * weight[g], g});
        continue;
      }
      std::vector<const Candidate *> members;
      for (const Member &m : groups[g].members)
        if (!used[m.candidate->term]) members.push_back(m.candidate);
      for (const Candidate *m : members) used[m->term] = true;
      if (ExprPtr product = take_out(members, orders, ranking, available))
        result.push_back(std::move(product));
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
                   const std::vector<std::vector<Order>> &orders,
                   const Ranking &ranking, Available *available) const {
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

    std::vector<ExprPtr> sum = Level(std::move(terms), std::move(externals),
                                     std::move(forbidden), prices_)
                                   .solve(ranking, available);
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

/// @returns the tensors of @p summand if it can take part in factorization
std::optional<Variant> flat_term(const ExprPtr &summand) {
  Variant result{.coefficient = 1, .tensors = {}};
  if (summand->is<Tensor>()) {
    result.tensors.push_back(summand);
  } else if (summand->is<Product>()) {
    result.coefficient = summand->as<Product>().scalar();
    for (const ExprPtr &f : summand->as<Product>().factors()) {
      if (!f->is<Tensor>()) return std::nullopt;
      result.tensors.push_back(f);
    }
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
  /// what the best costs on top of the intermediates of other results
  double cost = 0;
  /// the trial that found it, to break ties
  std::size_t trial = 0;
};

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
    for (const Work &w : work) snapshot.push_back(*w.best);
    return noticeably;
  };
  remember();

  for (std::size_t round = 0; round < search.rounds; ++round) {
    // what each result may take as computed: the intermediates of its own best
    // and the expensive ones of the others
    std::vector<std::vector<Tensors>> available(work.size());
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
        if (is_trivial(*work[i].best)) return;
        tree_of(*work[i].best)
            .visit(
                [&](const Node &node) {
                  if (node.leaf() || node->op_type() != EvalOp::Product ||
                      !node.left().leaf() || !node.right().leaf() ||
                      !node.left()->is_tensor() || !node.right()->is_tensor())
                    return;
                  const Tensors operands{node.left()->expr()->clone(),
                                         node.right()->expr()->clone()};
                  if (prices.volume(fusion::indices_of(operands)) < threshold)
                    return;
                  expensive[i].emplace_back(operands, hash::value(*node));
                },
                TreeTraversal::PreOrder);
      });
      run_in_parallel(work.size(), [&](std::size_t i) {
        for (std::size_t j = 0; j < work.size(); ++j)
          for (const auto &[tensors, hash] : expensive[j]) {
            available[i].push_back(tensors);
            // its own intermediates are part of what a result costs
            if (j != i) computed[i].insert(hash);
          }
        work[i].cost = cost_of(*work[i].best, computed[i]);
      });
    }

    std::deque<Available> known;
    std::vector<std::pair<std::size_t, std::size_t>> jobs;
    for (std::size_t i = 0; i < work.size(); ++i) {
      known.emplace_back(available[i]);
      if (!work[i].level) continue;
      for (std::size_t t = 0; t < search.trials; ++t)
        jobs.emplace_back(round * search.trials + t, i);
    }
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
      std::vector<ExprPtr> summands = w.level->solve(
          Ranking::of(ranking, search.seed), round ? &known[i] : nullptr);
      for (const ExprPtr &other : w.others) summands.push_back(other->clone());
      ResultExpr candidate = w.input.clone();
      candidate.expression() = summands.empty() ? ex<Constant>(0)
                               : summands.size() == 1
                                   ? summands.front()
                                   : ex<Sum>(summands.begin(), summands.end());
      const double cost = cost_of(candidate, computed[i]);
      const std::lock_guard lock(mutex);
      if (cost < w.cost || (cost == w.cost && trial < w.trial)) {
        w.best = std::move(candidate);
        w.cost = cost;
        w.trial = trial;
      }
    });
    if (!remember() && round > 0) break;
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
