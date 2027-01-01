#include <SeQuant/core/optimize/factorize.hpp>
#include <SeQuant/core/optimize/factorize/level.hpp>
#include <SeQuant/core/optimize/fusion.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/expr.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <algorithm>
#include <cmath>
#include <queue>
#include <random>
#include <set>
#include <tuple>
#include <unordered_map>
#include <utility>

namespace sequant::opt::detail::factorization {

Shape::Shape(const Tensors &tensors, const Externals &externals,
             const Prices &prices) {
  const std::size_t n = tensors.size();
  const Subset full = (Subset{1} << n) - 1;
  if (prices.is_volatile) {
    volatile_weight = prices.volatile_weight;
    for (std::size_t t = 0; t < n; ++t)
      if (prices.is_volatile(tensors[t]->as<Tensor>()))
        volatile_tensors |= Subset{1} << t;
  }
  container::svector<Mask> own(n, 0);
  Mask external = 0;
  for (std::size_t t = 0; t < n; ++t)
    for (const Index &idx : fusion::indices_of(Tensors{tensors[t]})) {
      auto it = std::ranges::find(indices, idx);
      if (it == indices.end()) {
        if (indices.size() == 64)
          throw opt::FactorizeUnsupported(
              "factorize: a term has more than 64 indices");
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

double Shape::volume_of(Mask mask) const {
  double result = 1;
  for (; mask; mask &= mask - 1) result *= extents[std::countr_zero(mask)];
  return result;
}

bool Shape::is_open(Subset m, const Index &idx) const {
  const auto it = std::ranges::find(indices, idx);
  return it != indices.end() && (open[m] >> (it - indices.begin()) & 1);
}

IndexSet Shape::open_indices(Subset m) const {
  IndexSet result;
  for (Mask mask = open[m]; mask; mask &= mask - 1)
    result.insert(indices[std::countr_zero(mask)]);
  return result;
}

double Shape::contraction(Subset a, Subset b,
                          const RooflineParams &roofline) const {
  const double traffic = volume[a] + volume[b] + volume[a | b];
  const double cost = sequant::opt::detail::roofline_op_cost(
      volume_of(open[a] | open[b]), traffic, traffic, roofline);
  return (a | b) & volatile_tensors ? volatile_weight * cost : cost;
}

Order::Order(const Shape &shape, const Tensors &tensors, const Prices &prices,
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

ExprPtr Order::expr(const Tensors &tensors, Subset m) const {
  if (std::popcount(m) == 1) return tensors[std::countr_zero(m)]->clone();
  auto product = std::make_shared<Product>();
  product->append(1, expr(tensors, split[m]), Product::Flatten::No);
  product->append(1, expr(tensors, m ^ split[m]), Product::Flatten::No);
  return product;
}

Ranking Ranking::of(std::size_t trial, std::uint64_t seed, bool prefers) {
  Ranking r;
  r.seed = seed + trial;
  if (trial == 0) return r;
  if (trial == 1) {
    r.factor_weight = 0.5;
    return r;
  }
  // every preferred factor before any other
  if (trial == 2 && prefers) {
    r.preference = 1e12;
    return r;
  }
  std::mt19937_64 rng(r.seed);
  std::uniform_real_distribution<double> uniform(0, 1);
  r.factor_weight = uniform(rng) < 0.3 ? 1 : uniform(rng);
  r.noise = uniform(rng) < 0.2 ? 0 : 2 * uniform(rng);
  r.size_power = uniform(rng) < 0.5 ? 0 : 2 * uniform(rng) - 1;
  if (prefers && uniform(rng) < 0.5) r.preference = std::exp2(8 * uniform(rng));
  return r;
}

Level::Level(std::vector<Term> terms, Externals externals, IndexSet forbidden,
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

  if (!prices_.hamiltonian) return;
  preferred_.assign(num_groups_, true);
  for (const Candidate &c : candidates_) {
    const Tensors &tensors = terms_[c.term][c.variant].tensors;
    for (std::size_t i = 0; i < tensors.size(); ++i)
      if ((c.factor >> i & 1) && tensors[i]->is<Tensor>() &&
          prices_.hamiltonian(tensors[i]->as<Tensor>()))
        preferred_[c.group] = false;
  }
}

void Level::networks(fusion::ValueTable &values, std::vector<Part> &parts,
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

Level::Orders Level::orders(Available *available) const {
  Orders result(terms_.size());
  for (std::size_t t = 0; t < terms_.size(); ++t)
    for (std::size_t v = 0; v < terms_[t].size(); ++v)
      result[t].emplace_back(shapes_[t][v], terms_[t][v].tensors, prices_,
                             available);
  return result;
}

std::vector<ExprPtr> Level::solve(const Orders &orders, std::size_t trial,
                                  std::uint64_t seed, Available *available,
                                  Plan &plan, Cache *cache) const {
  const Ranking ranking = Ranking::of(trial, seed, !preferred_.empty());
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
    if (!preferred_.empty() && preferred_[g]) weight[g] *= ranking.preference;
    if (const double x = gain(groups[g]); x > 0) queue.push({x * weight[g], g});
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

ExprPtr Level::scaled(ExprPtr expr, const Scalar &factor) {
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

container::svector<Index> Level::slot_indices(const Candidate &c) const {
  container::svector<Index> result;
  for (const std::uint8_t i : c.slots)
    result.push_back(shapes_[c.term][c.variant].indices[i]);
  return result;
}

std::vector<std::size_t> Level::interface(
    const fusion::Value &value, const Tensors &tensors, Subset rest,
    const Shape &shape, const fusion::IndexColors &colors) const {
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
    result.push_back(fusion::matching_kinds(static_cast<std::uint8_t>(kinds)));
  }
  for (const Index &idx : shape.open_indices(rest))
    if (auto it = colors.find(idx); it != colors.end())
      result.push_back(8 + it->second);
  return result;
}

ExprPtr Level::take_out(const std::vector<const Candidate *> &members,
                        const Orders &orders, std::size_t trial,
                        std::uint64_t seed, Available *available) const {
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
        {.vertex = 0, .phase = first.phase, .slots = first_slots}, rest, factor,
        outer);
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
      for (const ExprPtr &f : expr->as<Product>().factors()) rest.push_back(f);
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

}  // namespace sequant::opt::detail::factorization
