#ifndef SEQUANT_CORE_OPTIMIZE_FACTORIZE_RECOMBINE_HPP
#define SEQUANT_CORE_OPTIMIZE_FACTORIZE_RECOMBINE_HPP

// Contractions of sums with sums, found in a factorized expression; internal to
// factorize(). See doc/developer/fusion.rst

#include <SeQuant/core/optimize/factorize/level.hpp>
#include <SeQuant/core/optimize/permutations.hpp>
#include <optional>
#include <span>

namespace sequant::opt::detail::factorization {

/// the ways a symmetrizer permutes the external indices
using Images = std::span<const detail::Image>;

/// Replaces linearly dependent contractions of each sum within @p expr by
/// fewer ones.
///
/// Summands whose contractions have the same pattern (the same number of
/// external indices of each kind on either side and the same kind of
/// contracted ones) are the entries of a table, with a row per left operand and
/// assignment of the external indices, and a column per term of the right
/// operand. A table of rank r is r contractions of a sum of left operands with
/// a sum of terms, each added for one or more assignments; these sums of terms
/// are factorized anew.
///
/// @param externals the open indices of @p expr
/// @param images those of the symmetrizer that @p expr is under, if any; the
/// summands of @p expr, not of the sums within it, count modulo these
/// @returns the rewritten expression, nothing if there is nothing to replace
std::optional<ExprPtr> recombined(const ExprPtr &expr,
                                  const Externals &externals,
                                  const Prices &prices, Images images);

}  // namespace sequant::opt::detail::factorization

#endif  // SEQUANT_CORE_OPTIMIZE_FACTORIZE_RECOMBINE_HPP
