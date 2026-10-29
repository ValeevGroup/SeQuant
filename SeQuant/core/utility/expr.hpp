#ifndef SEQUANT_EXPR_UTILITIES_HPP
#define SEQUANT_EXPR_UTILITIES_HPP

#include <SeQuant/core/container.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/utility/expr_matcher.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/polynomial_division.hpp>
#include <SeQuant/core/utility/tensor.hpp>

#include <range/v3/algorithm/equal.hpp>
#include <range/v3/algorithm/find.hpp>
#include <range/v3/view/concat.hpp>
#include <range/v3/view/enumerate.hpp>

#include <algorithm>
#include <cassert>
#include <concepts>
#include <optional>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>

namespace sequant {

/// @returns A string describing (some of) the difference between the given
/// expressions. An empty diff means that they are equal. The produced diff is
/// meant to be (reasonably) human-readable.
std::string diff(const Expr &lhs, const Expr &rhs);

/// Checks whether the given expression is valid (i.e. uses
/// consistent indexing etc.)
/// @param expr The expression to validate
/// @param msg If given, the function will set the string to a message
///            describing why the provided expression is considered to
///            be invalid. If the expression is valid, the string will
///            be left unchanged.
/// @returns The validity of the expression
bool is_valid(const ExprPtr &expr, std::string *msg = nullptr);

/// Checks whether the given expression is valid (i.e. uses
/// consistent indexing etc.)
/// @param expr The expression to validate
/// @param msg If given, the function will set the string to a message
///            describing why the provided expression is considered to
///            be invalid. If the expression is valid, the string will
///            be left unchanged.
/// @returns The validity of the expression
bool is_valid(const Expr &expr, std::string *msg = nullptr);

/// Checks whether the given expression is valid (i.e. uses
/// consistent indexing etc.)
///
/// Unlike a bare Sum, a Sum on the rhs may broadcast: its summands may have
/// different external indices if each is a subset of the result's indices
/// and together they are all of them. A result index is never contracted, so
/// a term that uses it in several slots (a Hadamard product) supplies it. A
/// summand that is broadcast must not trace over an index if it has a single
/// non-scalar factor, a tensor.
/// @param expr The expression to validate
/// @param msg If given, the function will set the string to a message
///            describing why the provided expression is considered to
///            be invalid. If the expression is valid, the string will
///            be left unchanged.
/// @returns The validity of the expression
bool is_valid(const ResultExpr &expr, std::string *msg = nullptr);

/// @brief Applies index replacement rules to an ExprPtr
/// @note All replacements are applied simultaneously (i.e. they are not
/// chained). Indices of all tensors contained in the expression (including
/// e.g. operators) are transformed.
/// @param expr ExprPtr to transform
/// @param index_replacements index replacement map
/// @param scaling_factor to scale the result
/// @return a substituted and scaled expression pointer
[[nodiscard]] ExprPtr transform_expr(
    const ExprPtr &expr, const container::map<Index, Index> &index_replacements,
    Constant::scalar_type scaling_factor = 1);
[[nodiscard]] ExprPtr transform_expr(
    const Expr &expr, const container::map<Index, Index> &index_replacements,
    Constant::scalar_type scaling_factor = 1);

/// @brief Searches for tensors with the given label and removes them from the
/// given expression Note: The function assumes that there don't exist multiple
/// tensors of that name that differ in their indexing.
///
/// @param expression The expression to modify
/// @param label The label of the tensor that shall be removed
/// @returns The removed tensor, if any occurrence has been found
std::optional<ExprPtr> pop_tensor(ExprPtr &expression, std::wstring_view label);

/// Removes the (anti)symmetrization operator, i.e. the tensor labeled
/// reserved::symm_label() or, if there is none, the one labeled
/// reserved::antisymm_label(), from the given expression (see pop_tensor)
///
/// @param expression The expression to modify
/// @returns The removed operator, if any
std::optional<ExprPtr> pop_symmetrizer(ExprPtr &expression);

/// @copydoc pop_symmetrizer(ExprPtr&)
std::optional<ExprPtr> pop_symmetrizer(ResultExpr &expression);

namespace detail {
/// @return a copy of @p expression without its symmetrizer and
/// antisymmetrizer (see pop_tensor), e.g. to determine its external indices;
/// @p expression itself (not a copy) if it has neither
ExprPtr without_symmetrizers(const ExprPtr &expression);

/// @param result a result head
/// @param term a summand of the rhs of @p result; whether its symmetrizers
///        supply their indices is the caller's choice (is_valid() passes
///        @p term without them, see without_symmetrizers())
/// @return the (non-null) indices of @p result that @p term supplies, i.e. uses
///         in a bra, ket or aux slot; a head index is never contracted, so one
///         that @p term uses in several slots is supplied, too
container::set<Index> supplied_result_indices(const ResultExpr &result,
                                              const Expr &term);
}  // namespace detail

/// Inverse of pop_symmetrizer: multiplies the given expression from the left
/// with the given (anti)symmetrization operator
///
/// @param expression The expression to modify
/// @param symmetrizer The operator to re-attach, as returned by
/// pop_symmetrizer. If empty, @p expression is left unchanged.
void push_symmetrizer(ResultExpr &expression,
                      std::optional<ExprPtr> symmetrizer);

/// @returns Whether the given expression contains a symmetrization operator,
/// i.e. a tensor labeled reserved::symm_label(), anywhere
/// @note The assumption is that there are no cases in which only part of the
/// expression requires symmetrization
bool has_symmetrizer(const ExprPtr &expression);

/// Generates the expression that symmetrizes the given result over all
/// cyclic permutations of its bra-ket index pairs, based on the tensor named
/// @p precursor_name (with the same symmetries as @p result). Auxiliary
/// indices are not symmetrized.
///
/// @param result The result to symmetrize
/// @param precursor_name The name of the not yet symmetrized tensor
ExprPtr result_symmetrization(const Tensor &result,
                              std::wstring_view precursor_name);

/// @copydoc result_symmetrization(const Tensor&, std::wstring_view)
ExprPtr result_symmetrization(const ResultExpr &result,
                              std::wstring_view precursor_name);

/// Replaces a given target expression by a given replacement
///
/// If target and replacement have common indices, the indices in the
/// replacement will be updated for each individual match of target. This is
/// relevant in cases the provided comparator doesn't account for index
/// equality. For instance, in t{a1;a2} -> r{a1;a5} applied to var * t{a3;a4}
/// the replacement shares the index a1 with the target. If the target gets
/// matched to t{a3;a4}, the replacement will be adapted via a1 -> a3, whereas
/// the index a5 will be left as is. Overall, this would lead to var * r{a3;a5}.
///
/// @param expr The expression to perform the replacements in
/// @param target The target expression to be replaced
/// @param replacement The expression to replace the target with
/// @returns A reference to expr, which has been modified in-place (useful for
/// chaining)
///
/// @note At this time, target must not be a composite expression
ExprPtr &replace(ExprPtr &expr, const ExprMatcher &target,
                 const Expr &replacement);

template <typename EqualityComparator = std::equal_to<>>
[[deprecated(
    "This is only a backwards-compat shim. Use overload using "
    "ExprMatcher instead")]] ExprPtr &
replace(ExprPtr &expr, const ExprPtr &target, const ExprPtr &replacement,
        EqualityComparator = {}) {
  ExprMatcherOptions options{.cross_comparisons = true};
  if constexpr (std::same_as<std::remove_cvref_t<EqualityComparator>,
                             std::equal_to<>>) {
    options.tensor_cmp = TensorComparison::Identity;
  } else if constexpr (std::same_as<std::remove_cvref_t<EqualityComparator>,
                                    TensorBlockEqualComparator>) {
    options.tensor_cmp = TensorComparison::Block;
  } else {
    static_assert(false,
                  "Compatibility shim can't deal with the provided comparator");
  }

  return replace(expr, ExprMatcher(*target, std::move(options)), *replacement);
}

/// Replaces a given target expression by a given replacement. Result indices
/// are adapted as needed.
///
/// If target and replacement have common indices, the indices in the
/// replacement will be updated for each individual match of target. This is
/// relevant in cases the provided comparator doesn't account for index
/// equality. For instance, in t{a1;a2} -> r{a1;a5} applied to var * t{a3;a4}
/// the replacement shares the index a1 with the target. If the target gets
/// matched to t{a3;a4}, the replacement will be adapted via a1 -> a3, whereas
/// the index a5 will be left as is. Overall, this would lead to var * r{a3;a5}.
///
/// @param expr The expression to perform the replacements in
/// @param target The target expression to be replaced
/// @param replacement The expression to replace the target with
/// @returns A reference to expr, which has been modified in-place (useful for
/// chaining)
///
/// @note At this time, target must not be a composite expression
ResultExpr &replace(ResultExpr &expr, const ExprMatcher &target,
                    const Expr &replacement);

template <typename EqualityComparator = std::equal_to<>>
[[deprecated(
    "This is only a backwards-compat shim. Use overload using "
    "ExprMatcher instead")]] ResultExpr &
replace(ResultExpr &expr, const ExprPtr &target, const ExprPtr &replacement,
        EqualityComparator = {}) {
  ExprMatcherOptions options{.cross_comparisons = true};
  if constexpr (std::same_as<std::remove_cvref_t<EqualityComparator>,
                             std::equal_to<>>) {
    options.tensor_cmp = TensorComparison::Identity;
  } else if constexpr (std::same_as<std::remove_cvref_t<EqualityComparator>,
                                    TensorBlockEqualComparator>) {
    options.tensor_cmp = TensorComparison::Block;
  } else {
    static_assert(false,
                  "Compatibility shim can't deal with the provided comparator");
  }

  return replace(expr, ExprMatcher(*target, std::move(options)), *replacement);
}

/// Replaces a given (possibly composite) target expression by a given
/// replacement
///
/// Atomic targets are handled as in replace(ExprPtr&, const ExprMatcher&, const
/// Expr&) using TensorComparison::Identity for IndexMatching::Exact and
/// TensorComparison::Block for IndexMatching::Relabel. That is, they are
/// matched literally against the atoms of expr without prior simplification
/// (e.g. the target x^(2) doesn't match x x).
///
/// Composite targets (e.g. products or sums) are factored out of the
/// (simplified, i.e. expanded and canonicalized) expression via factor_out()
/// using DivisionMode::Split. That is, only terms that contain the target in
/// its entirety are affected and no other terms are introduced. Matching is
/// performed up to renaming of dummy indices and the permutational symmetries
/// of the involved tensors. With IndexMatching::Relabel, the target's external
/// indices may additionally bind to arbitrary indices of the expression that
/// belong to the same index space. Indices of the replacement that coincide
/// with external indices of the target are adapted for every match.
///
/// @param expr The expression to perform the replacements in
/// @param target The target expression to be replaced
/// @param replacement The expression to replace the target with
/// @param matching How the target's external indices are matched
/// @returns A reference to expr, which has been modified in-place (useful for
/// chaining)
///
/// @note For composite targets, the resulting expression is based on the
/// simplified form of expr
ExprPtr &replace(ExprPtr &expr, const ExprPtr &target, const Expr &replacement,
                 IndexMatching matching);

/// Like replace(ExprPtr&, const ExprPtr&, const Expr&, IndexMatching) but for a
/// ResultExpr whose result indices are adapted as needed
ResultExpr &replace(ResultExpr &expr, const ExprPtr &target,
                    const Expr &replacement, IndexMatching matching);

}  // namespace sequant

#endif
