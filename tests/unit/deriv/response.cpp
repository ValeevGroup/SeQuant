#include "response.hpp"

#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/deriv/deriv.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/expressions/expr_algorithms.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/math.hpp>
#include <SeQuant/core/rational.hpp>
#include <SeQuant/domain/mbpt/models/cc.hpp>
#include <SeQuant/domain/mbpt/op.hpp>
#include <SeQuant/domain/mbpt/taylor_series.hpp>

#include <catch2/catch_test_macros.hpp>
#include "evaluator.hpp"
#include "identities.hpp"
#include "numerical_check.hpp"

#include <algorithm>
#include <string>
#include <utility>

namespace sequant::deriv::test {

namespace {

/// @p label {first_1…first_r;second_1…second_r}:A-N-S of rank r = @p rank
ExprPtr antisymmetric_leaf(std::wstring_view label, std::size_t rank,
                           std::wstring_view first, std::wstring_view second) {
  container::svector<Index> b, k;
  for (std::size_t n = 1; n <= rank; ++n) {
    b.emplace_back(std::wstring(first) + L"_" + std::to_wstring(n));
    k.emplace_back(std::wstring(second) + L"_" + std::to_wstring(n));
  }
  return ex<Tensor>(label, bra(std::move(b)), ket(std::move(k)), aux{},
                    Symmetry::Antisymm, BraKetSymmetry::Nonsymm,
                    ColumnSymmetry::Symm);
}

/// @p e expanded, like terms merged by rapid_simplify
ExprPtr expanded(const ExprPtr& e) {
  auto result = e->clone();
  expand(result);
  rapid_simplify(result);
  return result;
}

/// the data the response comparisons read: ε real, the projectors applied
const Data response_data{.real = {L"ε"}, .projectors = true};

/// the elements the response comparisons over @p free read: @p count nonzero
/// ones drawn with seed 7, 0 being every one
Sampling response_sampling(const container::set<Index>& free,
                           std::size_t count) {
  return {.count = count, .seed = 7, .groups = {free}};
}

}  // namespace

ExprPtr strength_at(int k) {
  return deserialize(L"ε{;;z_" + std::to_wstring(k) + L"}:N-N-N");
}

ExprPtr excitation_leaf(std::wstring_view label, std::size_t rank) {
  return antisymmetric_leaf(label, rank, L"a", L"i");
}

ExprPtr deexcitation_leaf(std::wstring_view label, std::size_t rank) {
  return antisymmetric_leaf(label, rank, L"i", L"a");
}

ExprPtr ground_state_lagrangian(const mbpt::CC& cc, std::size_t rank) {
  return simplify(
      mbpt::op::ref_av((1 + mbpt::op::Λ(rank, cc.skip_singles())) * cc.hbar(),
                       {.connect = cc.hbar_connections()}));
}

container::set<Index> z_indices(std::size_t n) {
  container::set<Index> result;
  for (std::size_t k = 1; k <= n; ++k)
    result.emplace(L"z_" + std::to_wstring(k));
  return result;
}

ExprPtr strength_derivative(const ExprPtr& e, const ExprPtr& strength,
                            std::size_t n) {
  container::svector<ExprPtr> diff_vars;
  for (std::size_t k = 1; k <= n; ++k)
    diff_vars.push_back(
        strength->is<Variable>() ? strength : strength_at(static_cast<int>(k)));
  return at_zero(diff(e, diff_vars), {strength});
}

ExprPtr with_leaves_replaced(
    const ExprPtr& e, std::wstring_view label,
    const std::function<ExprPtr(const Tensor&)>& make) {
  return mbpt::detail::substituted(e, [&](const Tensor& t) -> ExprPtr {
    return t.label() == label ? make(t) : nullptr;
  });
}

container::svector<container::map<Index, std::size_t>> slots_per_product(
    const ExprPtr& e) {
  container::svector<container::map<Index, std::size_t>> result;
  for (const auto& summand : summands_of(e))
    for (const auto& product : products_of(summand)) {
      auto& counts = result.emplace_back();
      product->visit(
          [&](const ExprPtr& leaf) {
            if (leaf->is<Tensor>())
              for (const auto& i : leaf->as<Tensor>().const_braketaux())
                ++counts[i];
          },
          /*atoms_only=*/true);
    }
  return result;
}

std::size_t max_slots(const ExprPtr& e) {
  std::size_t result = 0;
  for (const auto& counts : slots_per_product(e))
    for (const auto& [i, n] : counts) result = std::max(result, n);
  return result;
}

container::map<std::size_t, std::size_t> products_by_degree(const ExprPtr& e) {
  container::map<std::size_t, std::size_t> result;
  for (const auto& summand : summands_of(e))
    for (const auto& product : products_of(summand)) {
      if (product->is_zero()) continue;
      std::size_t degree = 0;
      product->visit(
          [&degree](const ExprPtr& leaf) {
            if (leaf->is<Tensor>() && leaf->as<Tensor>().label() == L"ε")
              ++degree;
          },
          /*atoms_only=*/true);
      ++result[degree];
    }
  return result;
}

ExprPtr frequency() { return deserialize(L"ω{;;z_91,z_92}:N-S-N"); }

ExprPtr steady_state(const ExprPtr& X, std::size_t t_order,
                     std::size_t lambda_order) {
  const auto eps = strength_at(9);
  const auto substituted = mbpt::taylor_series(
      mbpt::taylor_series(X, L"t", eps, t_order), L"λ", eps, lambda_order);
  return expanded(mbpt::taylor_series_time_derivative(
      substituted, L"iṫ", L"t", eps, frequency(), t_order));
}

ExprPtr amplitude_equations(const ExprPtr& L, const ExprPtr& lambda,
                            std::size_t order) {
  return strength_derivative(steady_state(diff(L, {lambda}), order, order),
                             strength_at(9), order);
}

ExprPtr multiplier_equations(const ExprPtr& L, const ExprPtr& t,
                             std::size_t order) {
  const auto eps = strength_at(9);
  // P is linear in λ and holds nothing else that depends on the strength
  const auto P = diff(L, {relabeled(t, L"iṫ")});
  const auto DP = mbpt::taylor_series_time_derivative(P, L"λ", L"λ", eps,
                                                      frequency(), order);
  return strength_derivative(
      expanded(steady_state(diff(L, {t}), order, order) - DP), eps, order);
}

ExprPtr multiplier_equations_without_euler_lagrange(const ExprPtr& L,
                                                    const ExprPtr& t,
                                                    std::size_t order) {
  return strength_derivative(steady_state(diff(L, {t}), order, order),
                             strength_at(9), order);
}

ExprPtr with_scalar_frequency(const ExprPtr& e) {
  return with_leaves_replaced(e, L"ω", [](const Tensor& w) {
    return ex<Variable>(L"ω") *
           make_kronecker(*w.aux().begin(), *(w.aux().begin() + 1));
  });
}

ExprPtr coefficient_of(const ExprPtr& leaf, std::wstring_view label,
                       const container::svector<Index>& aux) {
  const auto& t = leaf->as<Tensor>();
  auto a = container::svector<Index>(t.aux().begin(), t.aux().end());
  a.insert(a.end(), aux.begin(), aux.end());
  return mbpt::detail::tensor_like(t, label, {t.bra().begin(), t.bra().end()},
                                   {t.ket().begin(), t.ket().end()},
                                   std::move(a));
}

ExprPtr symmetrized_coefficient(const ExprPtr& leaf, std::wstring_view label,
                                const Index& x, const Index& y) {
  return ex<Constant>(rational{1, 2}) * (coefficient_of(leaf, label, {x, y}) +
                                         coefficient_of(leaf, label, {y, x}));
}

ExprPtr pairing_with(const Direction& direction,
                     const std::function<ExprPtr(const ExprPtr& x)>& equation,
                     const container::svector<std::size_t>& ranks,
                     std::size_t by) {
  container::svector<ExprPtr> terms;
  for (const auto r : ranks) {
    const auto x = renamed_apart(direction.label == L"λ"
                                     ? deexcitation_leaf(direction.label, r)
                                     : excitation_leaf(direction.label, r),
                                 by);
    const auto weight = factorial(r) * factorial(r);
    terms.push_back(ex<Constant>(rational{1, weight}) *
                    direction.coefficient(x) *
                    without_projectors_over(equation(x), indices_of_leaf(x)));
  }
  return expanded(ex<Sum>(std::move(terms)));
}

ExprPtr directional_derivative(const ExprPtr& X,
                               const std::vector<Direction>& directions,
                               const container::svector<std::size_t>& ranks) {
  auto result = X;
  std::size_t by = 50;
  for (const auto& d : directions) {
    result = pairing_with(
        d, [&result](const ExprPtr& x) { return diff(result, {x}); }, ranks,
        by);
    by += 10;
  }
  return result;
}

void require_same_elements(const ExprPtr& a, const ExprPtr& b,
                           const container::set<Index>& free,
                           std::size_t count) {
  require_same(a, b, free, response_data, response_sampling(free, count));
}

void require_different_elements(const ExprPtr& a, const ExprPtr& b,
                                const container::set<Index>& free,
                                std::size_t count) {
  require_different(a, b, free, response_data, response_sampling(free, count));
}

}  // namespace sequant::deriv::test
