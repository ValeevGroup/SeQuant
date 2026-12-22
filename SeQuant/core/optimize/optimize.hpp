#ifndef SEQUANT_OPTIMIZE_OPTIMIZE_HPP
#define SEQUANT_OPTIMIZE_OPTIMIZE_HPP

#include <SeQuant/core/expr_fwd.hpp>
#include <SeQuant/core/expressions/result_expr.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/optimize/options.hpp>

#include <cstddef>
#include <optional>
#include <vector>

namespace sequant {

/// Result of \ref optimize_result: the optimized expression.
struct OptimizeResult {
  ExprPtr expr;
  /// What the global optimization did; set iff OptimizeOptions::global is
  std::optional<opt::GlobalOptimizationReport> global = {};
};

/// Result of \ref optimize_result for several expressions.
struct OptimizeResults {
  /// The optimized expressions; their heads are those of the input
  std::vector<ResultExpr> results;
  /// What the global optimization did; set iff OptimizeOptions::global is
  std::optional<opt::GlobalOptimizationReport> global = {};
};

/// Optimize the expression for lower evaluation cost.
///
/// \param expr  Expression to be optimized.
/// \param opts  Optimization parameters; see \c OptimizeOptions. By default:
///              the cost metric is flop count, index extents are taken from
///              \c IndexBasis::extent(), and the summands of a sum
///              are reordered to cluster terms that share intermediates.
/// \return Optimized expression.
///
/// \note With OptimizeOptions::global set, only the summands of \p expr are
///       optimized jointly; pass several expressions to share between them.
[[deprecated(
    "an ExprPtr has no head, so its external indices are inferred; "
    "use the ResultExpr overload")]] ExprPtr
optimize(ExprPtr const& expr, OptimizeOptions opts = {});

/// \copydoc optimize(ExprPtr const&, OptimizeOptions)
///
/// \return The optimized expression, wrapped in \ref OptimizeResult.
[[deprecated(
    "an ExprPtr has no head, so its external indices are inferred; "
    "use the ResultExpr overload")]] OptimizeResult
optimize_result(ExprPtr const& expr, OptimizeOptions opts = {});

/// \copydoc optimize(ExprPtr const&, OptimizeOptions)
ResultExpr& optimize(ResultExpr& expr, OptimizeOptions opts = {});

/// \copydoc optimize(ExprPtr const&, OptimizeOptions)
[[nodiscard]] ResultExpr& optimize(ResultExpr&& expr,
                                   OptimizeOptions opts = {});

/// \copydoc optimize(ExprPtr const&, OptimizeOptions)
///
/// \return The optimized right-hand side of \p expr, wrapped in
///         \ref OptimizeResult.
OptimizeResult optimize_result(ResultExpr const& expr,
                               OptimizeOptions opts = {});

/// Optimizes the right-hand sides of several expressions: jointly if
/// OptimizeOptions::global is set, else each on its own.
///
/// \return The expressions with their heads unchanged and their right-hand
///         sides optimized, in the order of the input.
[[nodiscard]] std::vector<ResultExpr> optimize(std::vector<ResultExpr> exprs,
                                               OptimizeOptions opts = {});

/// \copydoc optimize(std::vector<ResultExpr>, OptimizeOptions)
OptimizeResults optimize_result(std::vector<ResultExpr> exprs,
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
