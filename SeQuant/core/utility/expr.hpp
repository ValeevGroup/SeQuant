#ifndef SEQUANT_EXPR_UTILITIES_HPP
#define SEQUANT_EXPR_UTILITIES_HPP

#include <SeQuant/core/basis.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/utility/expr_matcher.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <SeQuant/core/utility/macros.hpp>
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

/// Finds the sums of @p expr whose value depends on the basis of the summed
/// index being orthonormal, e.g. to let a leaf evaluator verify that the
/// tensors it supplies are given in such bases.
///
/// A sum over an index is invariant to the choice of the basis only if it
/// pairs a covariant slot with a contravariant slot and, unless the basis is
/// real (IndexBasis::field()), one of the two is a bra slot and the other is
/// a ket slot, so that one transforms as the complex conjugate of the other;
/// over a real basis the types of the slots do not matter. An aux slot is
/// array-like and does not tell whether it is conjugated, so a pair with an
/// aux slot is only held to the variances. Any other sum,
/// e.g. over a pair of slots at least one of which has no variance
/// (SlotVariance::Unspecified), is correct in an orthonormal basis at most:
/// a sum over 2 bra slots or 2 ket slots of a complex basis is
/// not invariant to a unitary change of that basis either. The
/// slots of the (anti)symmetrizers are not summed with their indices and are
/// skipped.
/// @param expr an expression; only the slots of its tensors (normal-ordered
/// operators included) are examined, so an operator of another kind, e.g. one
/// that Wick's theorem has not been applied to yet, is not accounted for
/// @param external_indices the indices that @p expr does not sum over even
/// where one occurs in more than one slot of the tensors of a product; any
/// other index that does is taken to be summed over; must include the
/// protoindices of its members (see enforce_protoindices_named())
/// @return the bases of the indices of such sums; for an index without a
/// basis instance (IndexBasis::has_basis_instance()) this is the unnamed
/// basis of its space, and for one with protoindices the basis does not tell
/// their values. A basis with a general metric (IndexBasis::metric()) among
/// them is one that the registry says is not orthonormal: the sum over it is
/// wrong as written, not merely an assumption to verify.
container::set<IndexBasis> extract_bases_orthonormal_for_covariance(
    const ExprPtr &expr, const container::set<Index> &external_indices = {});

/// @overload
/// @param result a result, whose indices and their protoindices are the
/// external indices of its expression
container::set<IndexBasis> extract_bases_orthonormal_for_covariance(
    const ResultExpr &result);

/// Removes the terms of @p expression that vanish because they have, as a
/// factor, a Kronecker delta of two indices over disjoint spaces (see
/// disjoint()), e.g. of orbitals of different spin.
///
/// A product that has an (anti)symmetrizer or a transposition operator
/// (reserved::antisymm_label(), reserved::symm_label(),
/// reserved::transposition_label()) stands for the sum of its images under
/// the permutations of the indices of that operator, and such a permutation
/// can replace an index of a Kronecker delta by an index over another space.
/// Hence a Kronecker delta that shares an index with such an operator found
/// anywhere in its product (within a factor that is a sum or a product, too),
/// or in a product that product is nested in, is not taken to make the
/// product vanish, and is left alone: expand the operators first.
///
/// @param[in,out] expression the expression to modify; unchanged if no term
/// vanishes, and the zero Constant if every term does
void drop_terms_with_disjoint_kronecker(ExprPtr &expression);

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
/// An index that is summed within the replacement (it is in two slots of a
/// product, or of one tensor) is renamed for each match, to an index whose
/// label no index of expr or of the replacement has. The indices of an
/// (anti)symmetrizer are not summed, and are left as they are. A replacement
/// of the whole of expr is inserted unchanged.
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
/// An index that is summed within the replacement (it is in two slots of a
/// product, or of one tensor) is renamed for each match, to an index whose
/// label no index of expr or of the replacement has. The indices of an
/// (anti)symmetrizer are not summed, and are left as they are. A replacement
/// of the whole of expr is inserted unchanged.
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

}  // namespace sequant

#endif
