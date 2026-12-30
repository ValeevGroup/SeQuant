#ifndef SEQUANT_OPTIMIZE_OPTIMIZE_HPP
#define SEQUANT_OPTIMIZE_OPTIMIZE_HPP

#include <SeQuant/core/context.hpp>
#include <SeQuant/core/expr_fwd.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/optimize/options.hpp>

#include <cstddef>
#include <optional>

namespace sequant {

/// Result of \ref optimize_result: the optimized expression.
struct OptimizeResult {
  ExprPtr expr;
};

/// Optimize the expression for lower evaluation cost.
///
/// In each term an index stays open (is not summed over) if it occurs in a
/// single slot of the term, occurs only as a protoindex or as a protoindex of
/// an open index, or is among the named indices of the default context (see
/// CanonicalizeOptions::named_indices), whether or not the caller declared
/// those with this call in mind; every other index is summed over. Prefer
/// optimize(ResultExpr&, OptimizeOptions), which declares the result indices.
///
/// \param expr  Expression to be optimized.
/// \param opts  Optimization parameters; see \c OptimizeOptions. By default:
///              the cost metric is flop count, index extents are taken from
///              \c IndexBasis::extent(), and the summands of a sum
///              are reordered to cluster terms that share intermediates.
/// \return Optimized expression.
ExprPtr optimize(ExprPtr const& expr, OptimizeOptions opts = {});

/// \copydoc optimize(ExprPtr const&, OptimizeOptions)
///
/// \return The optimized expression, wrapped in \ref OptimizeResult.
OptimizeResult optimize_result(ExprPtr const& expr, OptimizeOptions opts = {});

/// Declares the result indices of \p expr and their protoindices as the named
/// indices of the default contexts (see CanonicalizeOptions::named_indices),
/// replacing any they have, until the returned object is destroyed.
///
/// optimize(ResultExpr&, OptimizeOptions) holds one for the duration of the
/// call. Hold one around code that handles the expression of \p expr in
/// pieces, e.g. optimizes its summands one at a time with
/// optimize(ExprPtr const&, OptimizeOptions) or computes the keys of its terms
/// with opt::schedule::canonical_term, so that every piece is canonicalized
/// and optimized with the same named indices.
///
/// \warning Until the returned object is destroyed, every canonicalization and
/// optimization on the calling thread, of any expression, has exactly these
/// named indices: in an expression that is not a piece of \p expr every other
/// index is taken to be summed over and is relabeled, its free indices
/// included. Hold one per ResultExpr, around the handling of its pieces only.
/// \warning Only the calling thread and the workers of the parallel
/// primitives (sequant::for_each, etc.) it launches see the declaration; a
/// piece handled on any other thread does not.
/// \note the other notes of set_scoped_default_context() apply
[[nodiscard]] detail::ImplicitContextResetter<
    container::map<Statistics, Context>>
set_scoped_result_indices(ResultExpr const& expr);

/// Optimize the expression of \p expr for lower evaluation cost.
///
/// The result indices of \p expr and their protoindices are its named indices
/// (see CanonicalizeOptions::named_indices) while it is optimized: they are
/// never relabeled and stay open in every term, even where one occurs on
/// several factors (e.g. a grid or Laplace index shared by the factors of a
/// THC-like product) and would otherwise be deduced to be summed over. This
/// replaces the named indices of the default context for the duration of the
/// call. Otherwise as optimize(ExprPtr const&, OptimizeOptions).
///
/// \param expr  Expression to be optimized, in place.
/// \param opts  Optimization parameters; see \c OptimizeOptions.
/// \return \p expr
ResultExpr& optimize(ResultExpr& expr, OptimizeOptions opts = {});

/// \copydoc optimize(ResultExpr&, OptimizeOptions)
[[nodiscard]] ResultExpr& optimize(ResultExpr&& expr,
                                   OptimizeOptions opts = {});

// Overloads for backwards compatibility

/// \deprecated Use the \c OptimizeOptions overload instead.
///
/// Equivalent to calling the primary overload with default \c OptimizeOptions
/// and \c OptimizeOptions::reorder_sum set to \p reorder_sum.
///
/// \param expr         Expression to be optimized.
/// \param reorder_sum  If true, reorder the summands of a sum to cluster terms
///                     that share intermediates.
/// \return Optimized expression.
[[deprecated(
    "use the OptimizeOptions"
    " overload of optimize() instead")]] ExprPtr
optimize(ExprPtr const& expr, bool reorder_sum);

/// \copydoc optimize(ExprPtr const&, bool)
[[deprecated(
    "use the OptimizeOptions"
    " overload of optimize() instead")]] ResultExpr&
optimize(ResultExpr& expr, bool reorder_sum);

/// \copydoc optimize(ExprPtr const&, bool)
[[nodiscard, deprecated("use the OptimizeOptions"
                        " overload of optimize() instead")]] ResultExpr&
optimize(ResultExpr&& expr, bool reorder_sum);

}  // namespace sequant

#endif  // SEQUANT_OPTIMIZE_OPTIMIZE_HPP
