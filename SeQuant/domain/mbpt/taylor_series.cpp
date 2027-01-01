#include <SeQuant/domain/mbpt/taylor_series.hpp>

#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/domain/mbpt/op.hpp>

namespace sequant::mbpt {

namespace detail {

bool is_operator(const Expr& e) {
  return dynamic_cast<const FOperatorBase*>(&e) ||
         dynamic_cast<const BOperatorBase*>(&e);
}

}  // namespace detail

ExprPtr taylor_series(const ExprPtr& expr, std::wstring_view label,
                      const ExprPtr& strength, std::size_t order) {
  detail::check_taylor_series(expr, label, strength, order);
  detail::for_each_atom(expr, [](const ExprPtr& leaf) {
    if (detail::is_operator(*leaf))
      throw Exception(
          "mbpt::taylor_series: the expression holds operators; expand its "
          "tensor form");
  });
  return deriv::taylor_series(expr, label, strength, order);
}

}  // namespace sequant::mbpt
