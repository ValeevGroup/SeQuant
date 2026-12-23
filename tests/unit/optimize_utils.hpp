#ifndef SEQUANT_TESTS_UNIT_OPTIMIZE_UTILS_HPP
#define SEQUANT_TESTS_UNIT_OPTIMIZE_UTILS_HPP

#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/expressions/result_expr.hpp>
#include <SeQuant/core/optimize/optimize.hpp>
#include <SeQuant/core/utility/indices.hpp>

#include <utility>

namespace sequant::test {

/// @returns \p expr as the right-hand side of a result whose head has the
/// indices that \p expr leaves open (those used once)
inline ResultExpr with_head(const ExprPtr& expr) {
  const auto groups = get_unique_indices(expr);
  if (groups.bra.empty() && groups.ket.empty() && groups.aux.empty())
    return ResultExpr(Variable(L"R"), expr);
  return ResultExpr(
      Tensor(L"R", bra(groups.bra), ket(groups.ket), aux(groups.aux)), expr);
}

/// optimize() of \p expr with the head of with_head()
inline ExprPtr optimize_headless(const ExprPtr& expr,
                                 OptimizeOptions opts = {}) {
  return optimize(with_head(expr), std::move(opts)).expression();
}

/// optimize_result() of \p expr with the head of with_head()
inline OptimizeResult optimize_result_headless(const ExprPtr& expr,
                                               OptimizeOptions opts = {}) {
  return optimize_result(with_head(expr), std::move(opts));
}

}  // namespace sequant::test

#endif  // SEQUANT_TESTS_UNIT_OPTIMIZE_UTILS_HPP
