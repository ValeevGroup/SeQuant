#ifndef SEQUANT_TESTS_UNIT_EQUAL_AFTER_EXPANSION_HPP
#define SEQUANT_TESTS_UNIT_EQUAL_AFTER_EXPANSION_HPP

#include <SeQuant/core/expr.hpp>

namespace sequant {

/// @returns whether the expansion of @p lhs - @p rhs simplifies to zero
inline bool equal_after_expansion(const ExprPtr &lhs, const ExprPtr &rhs) {
  ExprPtr diff =
      ex<Sum>(ExprPtrList{lhs->clone(), ex<Product>(Constant::scalar_type{-1},
                                                    ExprPtrList{rhs->clone()},
                                                    Product::Flatten::No)});
  expand(diff);
  simplify(diff);
  return (diff->is<Constant>() && diff->as<Constant>().value() == 0) ||
         (diff->is<Sum>() && diff->as<Sum>().size() == 0);
}

}  // namespace sequant

#endif  // SEQUANT_TESTS_UNIT_EQUAL_AFTER_EXPANSION_HPP
