//
// Created by Ajay Melekamburath on 4/27/26.
//

#ifndef SEQUANT_CORE_EXPORT_UTILS_HPP
#define SEQUANT_CORE_EXPORT_UTILS_HPP

#include <SeQuant/core/expr_fwd.hpp>
#include <SeQuant/core/expressions/constant.hpp>
#include <SeQuant/core/expressions/expr_ptr.hpp>
#include <SeQuant/core/expressions/power.hpp>
#include <SeQuant/core/expressions/product.hpp>
#include <SeQuant/core/expressions/sum.hpp>
#include <SeQuant/core/expressions/tensor.hpp>
#include <SeQuant/core/expressions/tensor_power.hpp>
#include <SeQuant/core/expressions/variable.hpp>
#include <SeQuant/core/utility/exception.hpp>

#include <functional>
#include <string>
#include <string_view>

namespace sequant::detail {

/// @return the basis instance of @p idx in decimal, with `_` in place of the
/// minus sign of a negative one (so it is valid in an identifier and, unlike a
/// letter, cannot be read as the tag of a space), to append to a block tag or
/// dimension name of a mode in that basis; empty if @p idx has none
std::string basis_instance_tag(const Index &idx);

/// @return the block tag of the mode @p idx: @p space_tag followed by
/// basis_instance_tag(idx)
/// @throw Exception if @p idx has a basis instance and @p space_tag ends in a
/// digit or `_`, which would make the instance indistinguishable from the tag
std::string block_tag(std::string space_tag, const Index &idx);

/// @return the dimension name of the mode @p idx: @p space_dim followed by
/// `_` and basis_instance_tag(idx) if @p idx has a basis instance, since each
/// basis has its own extent
/// @throw Exception if @p idx has a basis instance and @p space_dim ends in
/// `_`, which would make the name of a negative instance ambiguous
std::string dim_name(std::string space_dim, const Index &idx);

/// Formats a Power exponent for export framework
/// @param exponent the rational exponent
/// @param double_slash if true, use Julia's `//` rational syntax; otherwise
///        use `/` (Python style)
/// @return a string such as `2`, `(-3)`, `(1/2)`, `(-1//3)`
std::string format_power_exponent(const Power::exponent_type &exponent,
                                  bool double_slash);

/// Parenthesizes an already-stringified Power base when needed to keep
/// exponentiation precedence unambiguous in the target language.
/// @param base the Power base expression
/// @param base_str @p base already rendered to a string by the caller
/// @return @p base_str, wrapped in parens iff @p base is a Constant whose
///         value is a non-integer or negative real
std::string format_power_base(const ExprPtr &base, std::string base_str);

/// @return a short human-readable description of @p tensor (label and index
/// spaces) for use in diagnostics
std::string describe(const Tensor &tensor);

/// @return a short human-readable description of @p variable for use in
/// diagnostics
std::string describe(const Variable &variable);

/// Formats a Power for export framework
/// @param power the Power to format
/// @param base_str the base of @p power already rendered to a string
/// @param pow_op the exponentiation operator of the target language
/// @param double_slash see format_power_exponent
/// @param wrap_conj renders the complex conjugate of its argument, applied to
///        a conjugated Variable base and to a conjugated @p power
/// @return the formatted power
std::string format_power(
    const Power &power, std::string base_str, std::string_view pow_op,
    bool double_slash,
    const std::function<std::string(std::string)> &wrap_conj);

/// Formats an element-wise tensor power for export framework
/// @param power the TensorPower to format
/// @param base_str the base of @p power already rendered to a string
/// @param pow_op the element-wise exponentiation operator of the target
///        language
/// @param double_slash see format_power_exponent
/// @return the formatted power
std::string format_tensor_power(const TensorPower &power, std::string base_str,
                                std::string_view pow_op, bool double_slash);

/// @return the tensor that the operand of a broadcast carries: @p operand
/// itself, the base of a TensorPower, or the one such factor of a Product
/// with scalars; nullptr if @p operand is a scalar
/// @throw Exception if @p operand has more than one non-scalar factor or a
///        non-scalar that is neither a Tensor nor a TensorPower
const Tensor *broadcast_operand_tensor(const Expr &operand);

/// @return whether @p operand_tensor (as from broadcast_operand_tensor) has
/// the mode @p idx; false if it is null
bool broadcast_carries(const Tensor *operand_tensor, const Index &idx);

/// Renders @p expr in infix notation: sums as `a + b`, products as their
/// scalar prefactor (if not 1) and factors joined by @p product_separator
/// @param expr the expression to render
/// @param product_separator the separator between the factors of a Product
/// @param represent renders a Tensor, Variable, Constant, Power or
///        TensorPower; invoked with the expression cast to its concrete type
/// @param who names the caller in the exception message
/// @throw Exception if @p expr contains any other type of expression
template <typename Represent>
std::string stringify_expr(const Expr &expr, std::string_view product_separator,
                           Represent &&represent, std::string_view who) {
  if (expr.is<Tensor>()) {
    return represent(expr.as<Tensor>());
  } else if (expr.is<Variable>()) {
    return represent(expr.as<Variable>());
  } else if (expr.is<Constant>()) {
    return represent(expr.as<Constant>());
  } else if (expr.is<Power>()) {
    return represent(expr.as<Power>());
  } else if (expr.is<TensorPower>()) {
    return represent(expr.as<TensorPower>());
  } else if (expr.is<Product>()) {
    const Product &product = expr.as<Product>();
    std::string repr;

    if (!product.scalar().is_identity()) {
      repr += represent(Constant(product.scalar()));
      repr += product_separator;
    }

    for (std::size_t i = 0; i < product.size(); ++i) {
      const bool parenthesize = product.factor(i)->is<Sum>();
      if (parenthesize) repr += "(";
      repr +=
          stringify_expr(*product.factor(i), product_separator, represent, who);
      if (parenthesize) repr += ")";

      if (i + 1 < product.size()) {
        repr += product_separator;
      }
    }

    return repr;
  } else if (expr.is<Sum>()) {
    const Sum &sum = expr.as<Sum>();
    std::string repr;

    for (std::size_t i = 0; i < sum.size(); ++i) {
      ExprPtr summand = sum.summand(i);
      // write "a - b" rather than "a + -1 b"
      bool negative = false;
      if (i > 0 && summand->is<Product>()) {
        const Product &term = summand->as<Product>();
        negative = term.scalar().imag() == 0 && term.scalar().real() < 0;
        if (negative) {
          summand = ex<Product>(-term.scalar(), term.factors().begin(),
                                term.factors().end(), Product::Flatten::No);
        }
      }
      if (i > 0) repr += negative ? " - " : " + ";
      repr += stringify_expr(*summand, product_separator, represent, who);
    }

    return repr;
  }

  throw Exception("Unsupported expression type in " + std::string(who));
}

}  // namespace sequant::detail

#endif  // SEQUANT_CORE_EXPORT_UTILS_HPP
