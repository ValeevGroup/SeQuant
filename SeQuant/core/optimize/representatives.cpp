#include <SeQuant/core/optimize/representatives.hpp>

#include <SeQuant/core/container.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/optimize/external_indices.hpp>
#include <SeQuant/core/optimize/fusion.hpp>
#include <SeQuant/core/optimize/optimize.hpp>
#include <SeQuant/core/optimize/single_term.hpp>
#include <SeQuant/core/optimize/sum.hpp>
#include <SeQuant/core/runtime.hpp>
#include <SeQuant/core/utility/indices.hpp>

#include <algorithm>
#include <cmath>
#include <numeric>
#include <optional>
#include <random>
#include <unordered_map>
#include <utility>
#include <vector>

namespace sequant::opt {

namespace {

using Scalar = Constant::scalar_type;

bool is_operator(const ExprPtr &expr) {
  if (!expr->is<Tensor>()) return false;
  const auto label = expr->as<Tensor>().label();
  return label == reserved::symm_label() || label == reserved::antisymm_label();
}

/// A permutation of the external indices under which a (anti)symmetrized term
/// is invariant up to its sign
struct Image {
  container::map<Index, Index> map = {};
  int sign = 1;
};

/// @returns the permutations of @p indices among those of equal space, with
/// their signs
std::vector<std::pair<std::vector<std::size_t>, int>> permutations_of(
    std::size_t n) {
  std::vector<std::size_t> p(n);
  std::iota(p.begin(), p.end(), std::size_t{0});
  std::vector<std::pair<std::vector<std::size_t>, int>> result;
  do {
    int sign = 1;
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = i + 1; j < n; ++j)
        if (p[i] > p[j]) sign = -sign;
    result.emplace_back(p, sign);
  } while (std::next_permutation(p.begin(), p.end()));
  return result;
}

/// Adds to @p map what moves @p indices [i] to the place of @p indices [p[i]]
/// @returns false if that would exchange indices of different kinds
bool permute(container::map<Index, Index> &map,
             const container::svector<Index> &indices,
             const std::vector<std::size_t> &p) {
  for (std::size_t i = 0; i < p.size(); ++i) {
    const Index &from = i < indices.size() ? indices[i] : Index{};
    const Index &to = p[i] < indices.size() ? indices[p[i]] : Index{};
    if (from == to) continue;
    if (!from.nonnull() || !to.nonnull() || from.space() != to.space() ||
        from.has_proto_indices() || to.has_proto_indices())
      return false;
    map.emplace(from, to);
  }
  return true;
}

/// @returns the images of the operator @p op, the identity first
std::vector<Image> images_of(const Tensor &op) {
  const auto bra = op.bra() | ranges::to<container::svector<Index>>;
  const auto ket = op.ket() | ranges::to<container::svector<Index>>;
  std::vector<Image> result;
  if (op.label() == reserved::symm_label()) {
    // Ŝ permutes columns
    for (const auto &[p, sign] :
         permutations_of(std::max(bra.size(), ket.size()))) {
      Image image;
      if (permute(image.map, bra, p) && permute(image.map, ket, p))
        result.push_back(std::move(image));
    }
  } else {
    // Â permutes bra and ket independently
    for (const auto &[b, b_sign] : permutations_of(bra.size()))
      for (const auto &[k, k_sign] : permutations_of(ket.size())) {
        Image image{.sign = b_sign * k_sign};
        if (permute(image.map, bra, b) && permute(image.map, ket, k))
          result.push_back(std::move(image));
      }
  }
  return result;
}

/// A summand, split into its operator and the rest
struct Summand {
  ExprPtr op;    // null: none
  ExprPtr body;  // null: the summand is left as it is
  /// whether op is a factor of the summand, not one applied to it from outside
  bool own = false;
};

/// whether @p expr is a product of tensors and scalars with plain indices
bool is_flat(const ExprPtr &expr) {
  const auto plain = [](const ExprPtr &f) {
    if (is_operator(f)) return false;
    if (!f->is<Tensor>()) return f->is_scalar() || f->is<Variable>();
    for (const Index &idx : f->as<Tensor>().braketaux())
      if (idx.nonnull() && idx.has_proto_indices()) return false;
    return true;
  };
  if (expr->is<Tensor>()) return plain(expr);
  return expr->is<Product>() &&
         std::ranges::all_of(expr->as<Product>().factors(), plain);
}

Summand split(const ExprPtr &summand, const ExprPtr &outer) {
  if (summand->is<Product>()) {
    const Product &product = summand->as<Product>();
    ExprPtr op;
    auto body = std::make_shared<Product>();
    body->scale(product.scalar());
    for (const ExprPtr &f : product.factors()) {
      if (!op && is_operator(f))
        op = f;
      else
        body->append(1, f, Product::Flatten::No);
    }
    const bool own = static_cast<bool>(op);
    if (!own) op = outer;
    if (!op || !is_flat(body)) return {op, nullptr};
    return {op, body, own};
  }
  if (!outer || !is_flat(summand)) return {outer, nullptr};
  return {outer, summand};
}

/// @returns @p expr times @p factor
std::shared_ptr<Product> scaled(const ExprPtr &expr, const Scalar &factor) {
  auto result = std::make_shared<Product>();
  result->scale(factor);
  if (expr->is<Product>()) {
    result->scale(expr->as<Product>().scalar());
    for (const ExprPtr &f : expr->as<Product>().factors())
      result->append(1, f->clone(), Product::Flatten::No);
  } else {
    result->append(1, expr->clone(), Product::Flatten::No);
  }
  return result;
}

/// Numbers the distinct canonical terms of all images
struct Terms {
  struct Entry {
    /// the operator that the term is written with; null: none
    ExprPtr op;
    /// canonical, without its coefficient
    ExprPtr canonical;
  };
  std::vector<Entry> entries;
  std::unordered_multimap<std::size_t, std::size_t> ids;

  std::size_t id(const ExprPtr &op, const ExprPtr &canonical) {
    const std::size_t hash = canonical->hash_value();
    for (auto [it, end] = ids.equal_range(hash); it != end; ++it) {
      const Entry &entry = entries[it->second];
      if (*entry.canonical == *canonical &&
          (op && entry.op ? *op == *entry.op : !op && !entry.op))
        return it->second;
    }
    ids.emplace(hash, entries.size());
    entries.push_back({op, canonical});
    return entries.size() - 1;
  }
};

/// One way to write a summand
struct Choice {
  ExprPtr body;
  std::size_t term;
  /// body = coefficient * the canonical term
  Scalar coefficient;
  ExprPtr optimized = {};
};

/// A summand of a state
struct Written {
  std::size_t summand;
  /// null: the summand is left as it is
  const Choice *choice;
  /// what the choice is multiplied with
  Scalar factor = 1;
};

/// The summands and the ways to write each of them
struct Problem {
  ResultExpr head;
  Terms terms = {};
  /// per summand; empty if it is left as it is
  std::vector<std::vector<Choice>> choices = {};
  /// per summand: what it is optimized to if it is left as it is
  std::vector<ExprPtr> fixed = {};
  FusionOptions fusion = {};
  bool reorder = false;

  /// @returns the summands of the state @p state: terms that are equal are
  /// added up, where the first of them is
  std::vector<Written> write(const std::vector<std::size_t> &state) const {
    std::vector<std::optional<Scalar>> sums(terms.entries.size());
    for (std::size_t s = 0; s < choices.size(); ++s) {
      if (choices[s].empty()) continue;
      const Choice &c = choices[s][state[s]];
      auto &sum = sums[c.term];
      sum = sum ? *sum + c.coefficient : c.coefficient;
    }
    std::vector<Written> result;
    for (std::size_t s = 0; s < choices.size(); ++s) {
      if (choices[s].empty()) {
        result.push_back({s, nullptr});
        continue;
      }
      const Choice &c = choices[s][state[s]];
      auto &sum = sums[c.term];
      if (!sum) continue;  // already written
      if (*sum != 0) result.push_back({s, &c, *sum / c.coefficient});
      sum.reset();
    }
    return result;
  }

  /// @returns @p body, an expression of the term of @p choice, times
  /// @p factor, with the operator of the term
  ExprPtr written(const Choice &choice, const ExprPtr &body,
                  const Scalar &factor) const {
    auto product = scaled(body, factor);
    if (const ExprPtr &op = terms.entries[choice.term].op)
      product->prepend(1, op->clone(), Product::Flatten::No);
    return product;
  }

  /// @returns what the state @p state costs after single-term optimization and
  /// fusion, done the way optimize() does them
  double cost(const std::vector<std::size_t> &state) const {
    std::vector<ExprPtr> summands;
    for (const Written &w : write(state)) {
      if (!w.choice) {
        summands.push_back(fixed[w.summand]);
        continue;
      }
      summands.push_back(written(*w.choice, w.choice->optimized, w.factor));
    }
    // fuse() counts nothing for a lone term
    summands.push_back(ex<Constant>(1));
    ResultExpr sum = head.clone();
    sum.expression() = ex<Sum>(summands.begin(), summands.end());
    if (reorder && sum.expression()->is<Sum>()) {
      const IndexSet externals = head_indices(sum);
      sum.expression() =
          detail::reorder_summands(sum.expression()->as<Sum>(), &externals)
              .first;
    }
    FusionStats stats;
    (void)fuse(sum, fusion, &stats);
    return stats.cost_after;
  }
};

/// simulated annealing (doi:10.1126/science.220.4598.671) over the choices
std::pair<double, std::vector<std::size_t>> anneal(
    const Problem &problem, const std::vector<std::size_t> &movable,
    std::size_t moves, std::uint64_t seed) {
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> uniform(0, 1);
  std::vector<std::size_t> state(problem.choices.size(), 0);
  double cost = problem.cost(state);
  std::pair<double, std::vector<std::size_t>> best{cost, state};
  for (std::size_t move = 0; move < moves; ++move) {
    // from 3 % of the cost down to 0.03 %
    const double temperature =
        0.03 * std::pow(0.01, static_cast<double>(move) / moves);
    std::vector<std::size_t> next = state;
    const std::size_t n = 1 + (uniform(rng) < 0.3) + (uniform(rng) < 0.1);
    for (std::size_t i = 0; i < n; ++i) {
      const std::size_t s = movable[rng() % movable.size()];
      next[s] = rng() % problem.choices[s].size();
    }
    if (next == state) continue;
    const double c = problem.cost(next);
    if (c > cost && !(uniform(rng) < std::exp((cost - c) / cost / temperature)))
      continue;
    cost = c;
    state = std::move(next);
    if (cost < best.first) best = {cost, state};
  }
  return best;
}

}  // namespace

ResultExpr select_representatives(const ResultExpr &expr,
                                  const OptimizeOptions &opts,
                                  const RepresentativeOptions &search,
                                  const ExprPtr &symmetrizer,
                                  RepresentativeStats *stats) {
  RepresentativeStats local;
  RepresentativeStats &out = stats ? *stats : local;
  out = {};

  // the sum, and what it is multiplied with
  ExprPtr sum = expr.expression();
  ExprPtr outer;
  std::shared_ptr<Product> prefactor;
  if (sum->is<Product>()) {
    const Product &product = sum->as<Product>();
    auto rest = std::make_shared<Product>();
    rest->scale(product.scalar());
    ExprPtr inner;
    for (const ExprPtr &f : product.factors()) {
      if (!outer && is_operator(f))
        outer = f;
      else if (!inner && f->is<Sum>())
        inner = f;
      else if (f->is_scalar() || f->is<Variable>())
        rest->append(1, f, Product::Flatten::No);
      else
        return expr;
    }
    if (!inner) return expr;
    sum = inner;
    prefactor = std::move(rest);
  }
  if (!sum->is<Sum>()) return expr;

  Problem problem{.head = expr};
  OptimizeOptions single = opts;
  single.global = {};
  single.fuse = false;
  // the trial terms are not part of the result
  single.pinned = nullptr;
  single.recording = nullptr;
  single.term_batch_axes = {};
  problem.fusion = detail::fusion_options(single);
  problem.reorder = opts.reorder == ReorderSum::Reorder;

  // the externals must keep their names, also those that a term uses twice
  const IndexSet externals = head_indices(expr);
  const CanonicalizeOptions canonical_form =
      CanonicalizeOptions::default_options()
          .copy_and_set(
              container::set<Index>(externals.begin(), externals.end()))
          .copy_and_set(CanonicalizeOptions::IgnoreNamedIndexLabel::No);

  const auto optimized = [&](const ExprPtr &term) {
    ResultExpr result = expr.clone();
    result.expression() = term->clone();
    return optimize_result(result, single).expr;
  };

  const auto &summands = sum->as<Sum>().summands();
  std::vector<std::size_t> movable;
  problem.fixed.resize(summands.size());
  for (std::size_t s = 0; s < summands.size(); ++s) {
    const Summand summand = split(summands[s], outer ? outer : symmetrizer);
    auto &choices = problem.choices.emplace_back();
    if (!summand.body) {
      problem.fixed[s] = summands[s];
      continue;
    }
    for (const Image &image : images_of(summand.op->as<Tensor>())) {
      ExprPtr body = summand.body->clone();
      if (!image.map.empty()) {
        body = scaled(body, image.sign);
        body->visit(
            [&image](ExprPtr &f) {
              if (f->is<Tensor>()) f->as<Tensor>().transform_indices(image.map);
            },
            /*atoms_only=*/true);
      }
      ExprPtr canonical = body->clone();
      canonicalize(canonical, canonical_form);
      Scalar coefficient{1};
      if (canonical->is<Product>())
        coefficient = canonical->as<Product>().scalar();
      // a term that vanishes is left as it is
      if (coefficient == 0 ||
          (canonical->is<Constant>() && canonical->as<Constant>().value() == 0))
        break;
      if (canonical->is<Product>())
        canonical = scaled(canonical, Scalar{1} / coefficient);
      const std::size_t term =
          problem.terms.id(summand.own ? summand.op : ExprPtr{}, canonical);
      if (std::ranges::any_of(choices, [&](const Choice &c) {
            return c.term == term && c.coefficient == coefficient;
          }))
        continue;
      // in canonical form, such that ties between equally cheap contraction
      // orders are broken alike for equal terms
      choices.push_back({scaled(canonical, coefficient), term, coefficient});
    }
    if (choices.empty()) problem.fixed[s] = summands[s];
    if (choices.size() > 1) movable.push_back(s);
  }
  out.terms_with_choice = movable.size();
  if (movable.empty()) return expr;

  std::vector<Choice *> all;
  for (auto &choices : problem.choices)
    for (Choice &c : choices) all.push_back(&c);
  sequant::for_each(all, [&](Choice *c) { c->optimized = optimized(c->body); });
  for (ExprPtr &term : problem.fixed)
    if (term) term = optimized(term);

  const std::size_t moves = search.moves ? search.moves : 100 * movable.size();
  std::vector<std::pair<double, std::vector<std::size_t>>> results(
      std::max<std::size_t>(search.restarts, 1));
  std::vector<std::size_t> restarts(results.size());
  std::iota(restarts.begin(), restarts.end(), std::size_t{0});
  sequant::for_each(restarts, [&](std::size_t r) {
    results[r] = anneal(problem, movable, moves, search.seed + r);
  });

  const std::vector<std::size_t> initial(summands.size(), 0);
  out.cost_before = out.cost_after = problem.cost(initial);
  const auto best = std::ranges::min_element(
      results, {}, [](const auto &result) { return result.first; });
  // rounding must not count as a gain
  if (!(best->first < out.cost_before * (1 - 1e-9))) return expr;
  out.cost_after = best->first;

  std::vector<ExprPtr> result;
  for (const Written &w : problem.write(best->second)) {
    const ExprPtr &summand = summands[w.summand];
    if (!w.choice) {
      result.push_back(summand);
      continue;
    }
    result.push_back(problem.written(*w.choice, w.choice->body, w.factor));
  }

  ResultExpr selected = expr.clone();
  ExprPtr new_sum =
      result.empty() ? ex<Constant>(0) : ex<Sum>(result.begin(), result.end());
  // a product that only wraps the sum is dropped, such that optimize() sees it
  if (prefactor &&
      (outer || prefactor->scalar() != 1 || !prefactor->factors().empty())) {
    if (outer) prefactor->prepend(1, outer->clone(), Product::Flatten::No);
    prefactor->append(1, new_sum, Product::Flatten::No);
    new_sum = prefactor;
  }
  selected.expression() = new_sum;
  return selected;
}

}  // namespace sequant::opt
