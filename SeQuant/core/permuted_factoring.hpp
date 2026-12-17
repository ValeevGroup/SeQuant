#ifndef SEQUANT_CORE_PERMUTED_FACTORING_HPP
#define SEQUANT_CORE_PERMUTED_FACTORING_HPP

#include <SeQuant/core/expr_fwd.hpp>

#include <cstddef>
#include <functional>

namespace sequant {

/// Statistics of factor_permuted_terms
struct PermutedFactoringStats {
  /// Number of groups that were factored
  std::size_t groups = 0;
  /// Number of product terms that were absorbed into groups
  std::size_t terms_merged = 0;
  /// Largest number of permuted terms in one group
  std::size_t max_group_size = 0;
};

/// Looks for sets of product terms in @p expr that are identical except that
/// exactly one tensor factor appears with a permuted index order (the other
/// factors agree up to a renaming of contracted indices) and replaces each such
/// set by a single product with a linear combination of the permuted tensors:
/// `c1 * R * T[p1] + c2 * R * T[p2] -> R * (c1 * T[p1] + c2 * T[p2])`
///
/// The sum that results is treated like one tensor without any symmetry by
/// later steps (e.g. the optimizer), hence only groups are factored for which
/// every member pairs the bra/ket slots of the singled-out tensor with the
/// remainder consistently.
///
/// @param expr a sum of products of tensors (anything else is returned as is)
/// @param stats if given, receives the statistics of the transformation
/// @param accept optional predicate that is asked whether a factored product
/// (the candidate replacement of the terms of a group) is acceptable;
/// rejected groups are left untouched
/// @return the new expression (@p expr itself if nothing could be factored)
ExprPtr factor_permuted_terms(
    const ExprPtr &expr, PermutedFactoringStats *stats = nullptr,
    const std::function<bool(const ExprPtr &)> &accept = {});

}  // namespace sequant

#endif  // SEQUANT_CORE_PERMUTED_FACTORING_HPP
