#ifndef SEQUANT_DOMAIN_MBPT_TAYLOR_SERIES_HPP
#define SEQUANT_DOMAIN_MBPT_TAYLOR_SERIES_HPP

#include <SeQuant/core/deriv/taylor_series.hpp>
#include <SeQuant/core/expr_fwd.hpp>

#include <cstddef>
#include <string_view>

namespace sequant::mbpt {

/// @return deriv::taylor_series(expr, label, strength, order): the
/// coefficients are named as the perturbation operators of `mbpt` name
/// theirs (t¹, t², …)
/// @throw Exception what deriv::taylor_series() throws, and for an
/// mbpt::Operator in @p expr , whose tensors it would not replace
[[nodiscard]] ExprPtr taylor_series(const ExprPtr& expr,
                                    std::wstring_view label,
                                    const ExprPtr& strength, std::size_t order);

namespace detail {

using deriv::detail::base_of;
using deriv::detail::check_taylor_series;
using deriv::detail::for_each_atom;
using deriv::detail::fresh_indices;
using deriv::detail::substituted;
using deriv::detail::taylor_series_term;
using deriv::detail::tensor_like;

/// @return whether @p e is an mbpt::Operator
[[nodiscard]] bool is_operator(const Expr& e);

}  // namespace detail

}  // namespace sequant::mbpt

#endif  // SEQUANT_DOMAIN_MBPT_TAYLOR_SERIES_HPP
