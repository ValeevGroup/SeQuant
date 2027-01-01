#ifndef SEQUANT_TESTS_UNIT_DERIV_NUMERICAL_CHECK_HPP
#define SEQUANT_TESTS_UNIT_DERIV_NUMERICAL_CHECK_HPP

#include "evaluator.hpp"

#include <SeQuant/core/container.hpp>
#include <SeQuant/core/expr_fwd.hpp>
#include <SeQuant/core/expressions/result_expr.hpp>
#include <SeQuant/core/index.hpp>

#include <cstddef>
#include <string>
#include <string_view>

namespace sequant::deriv::test {

/// the number of operations of @p x : the size of the evaluator's enumeration
/// of the rearrangements of x (rearrangements_of()), the one
/// compare_tangents() counts; 1 for a Variable
std::size_t group_order(const ExprPtr& x, const Data& data = {});

/// the number of those that keep the block of @p x : each slot maps to a slot
/// of the same basis
std::size_t block_order(const ExprPtr& x, const Data& data = {});

/// the first term of @p r that core's simplify rejects or whose free indices
/// are not those of @p f , with the labels its projector carries, plus those
/// of @p x , and how; empty if none
std::string validity(const ExprPtr& f, const ExprPtr& x, const ExprPtr& r);

/// @p f as a function with the free indices @p free , its aux slots
ResultExpr function_of(const ExprPtr& f, const container::set<Index>& free);
/// function_of(f, free), with for free the indices that cannot be summed in
/// some term of @p f : those in one slot of its factors other than Â and Ŝ,
/// those that are only protoindices, and those of its Â and Ŝ
ResultExpr function_of(const ExprPtr& f);

/// the expression of sequant::deriv::differentiate() of function_of(f)
ExprPtr differentiate(const ExprPtr& f,
                      const container::svector<ExprPtr>& diff_vars,
                      const container::svector<ResultExpr>& definitions = {});
/// the expression of sequant::deriv::differentiate() of function_of(f, free)
ExprPtr differentiate(const ExprPtr& f,
                      const container::svector<ExprPtr>& diff_vars,
                      const container::svector<ResultExpr>& definitions,
                      const container::set<Index>& free);
/// the expression of sequant::deriv::at_zero() of function_of(f)
ExprPtr at_zero(const ExprPtr& f, const container::svector<ExprPtr>& zero_vars);

/// requires r == differentiate(f, x) to be @p expected (EquivalentTo; null: the
/// numerical check alone decides), to agree with compare_tangents() at every
/// element (256 drawn where there are more), with at least one nonzero element
/// compared unless r is the zero expression, and to pass validity()
void check_rule(const ExprPtr& f, const ExprPtr& x, const ExprPtr& expected,
                const Data& data = {});
/// check_rule() of the deserialized texts; an empty @p expected is null
void check_rule(std::wstring_view f, std::wstring_view x,
                std::wstring_view expected, const Data& data = {});

/// requires @p a and @p b to be the same nonzero array over @p free
/// (compare_arrays()); by default the strength ε is real
void require_same(const ExprPtr& a, const ExprPtr& b,
                  const container::set<Index>& free = {},
                  const Data& data = {.real = {L"ε"}});

}  // namespace sequant::deriv::test

#endif  // SEQUANT_TESTS_UNIT_DERIV_NUMERICAL_CHECK_HPP
