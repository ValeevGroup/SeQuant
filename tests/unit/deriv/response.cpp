#include "response.hpp"

#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/deriv/deriv.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/domain/mbpt/models/cc.hpp>
#include <SeQuant/domain/mbpt/op.hpp>
#include <SeQuant/domain/mbpt/taylor_series.hpp>

#include "evaluator.hpp"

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

ExprPtr with_scalar_frequency(const ExprPtr& e) {
  return with_leaves_replaced(e, L"ω", [](const Tensor& w) {
    return ex<Variable>(L"ω") *
           make_kronecker(*w.aux().begin(), *(w.aux().begin() + 1));
  });
}

}  // namespace sequant::deriv::test
