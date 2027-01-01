#ifndef SEQUANT_CORE_OPTIMIZE_FACTORIZE_HPP
#define SEQUANT_CORE_OPTIMIZE_FACTORIZE_HPP

#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/optimize/options.hpp>
#include <SeQuant/core/utility/exception.hpp>

#include <cstddef>
#include <cstdint>
#include <vector>

namespace sequant::opt {

/// thrown by factorize() for input that it does not support
class FactorizeUnsupported : public Exception {
  using Exception::Exception;
};

/// Controls how long factorize() searches
struct FactorizationOptions {
  SEQUANT_DESIGNATED_INIT_ONLY;
  /// Greedy factorizations tried per result and round; all but the first ones
  /// rank the factors with random weights. Run time is proportional to it.
  std::size_t trials = 32;
  /// Each round after the first treats the expensive intermediates of the
  /// previous one as computed already, which favors the factors that build on
  /// them. The search stops early once a round brings no noticeable gain.
  std::size_t rounds = 6;
  /// After the rounds, factorizations of single results tried by undoing some
  /// of the factors taken out and choosing others, judged by the cost of all
  /// results together. Run time is proportional to it.
  std::size_t moves = 4000;
  /// Runs with equal seeds give equal results
  std::uint64_t seed = 0;
  /// Contract sums with sums where the contractions of a sum are linearly
  /// dependent
  bool recombine = true;
  /// Ways tried to group a table of dependent contractions, the cheapest
  /// result being kept. The first is the one with the fewest contractions that
  /// elimination finds, the next three build them up one at a time, by
  /// different preferences, and all further ones at random, also reading the
  /// summands in a random order. The run time of recombination grows at least
  /// in proportion to it; building up a large table one contraction at a time
  /// takes much longer than elimination. More groupings do not necessarily give
  /// a cheaper result, as each round builds on the results of the one before.
  std::size_t groupings = 1;
};

/// The costs of all results together, with intermediates computed once
struct FactorizationStats {
  /// with every term evaluated on its own, in its cheapest order
  double cost_single_term = 0;
  /// as returned
  double cost = 0;
};

/// Factorizes sums, choosing the order of contraction of every term together
/// with the factors it shares with other terms.
///
/// The terms are products of tensors; how they are nested does not matter, as
/// their order of contraction is chosen anew. A factor shared by
/// several terms is taken out of them, `F R1 + F R2 -> F (R1 + R2)`, where `F`
/// is any part of each term, not just an operand of its cheapest contraction
/// order; the sums formed are factorized in turn. Terms under a symmetrizer
/// (`Ŝ` or `Â`, multiplying the sum or each of its terms) are also tried in
/// their permuted forms. Summands that are not products of tensors without
/// proto indices are optimized as optimize() does.
///
/// @param results the results, such as the residuals of all amplitude equations
/// @param opts the extents and roofline of the cost, and how the other summands
/// are optimized; `global`, `pinned`, `recording` and `term_batch_axes` are
/// ignored. With `batch_policy.is_volatile_leaf` given, what involves a
/// volatile tensor weighs `volatile_weight` times as much, such that work that
/// has to be repeated is kept small; all costs below are weighted likewise
/// @return the results, factorized. Together they cost no more than their sums,
/// without the symmetrizers, do after optimize() with OptimizeOptions::fuse, as
/// measured by the roofline cost of their distinct intermediates.
/// @throw Exception if a symmetrizer multiplies only some summands of a result
/// @note runs on num_threads() threads
/// @note the search is greedy, hence the result is not necessarily the best one
[[nodiscard]] std::vector<ResultExpr> factorize(
    std::vector<ResultExpr> results, const OptimizeOptions &opts = {},
    const FactorizationOptions &search = {},
    FactorizationStats *stats = nullptr);

namespace detail {
/// Takes the symmetrizer off @p result, which must own its expression, and
/// moves a number that multiplies it as a whole into the summands
/// @returns the symmetrizer, if there is one
/// @throw FactorizeUnsupported if a symmetrizer multiplies only some summands
[[nodiscard]] std::optional<ExprPtr> take_symmetrizer(ResultExpr &result);

/// @returns the roofline cost of evaluating @p results as written, every
/// distinct intermediate once and symmetrizers not counted
[[nodiscard]] double factorized_cost(const std::vector<ResultExpr> &results,
                                     const OptimizeOptions &opts);
}  // namespace detail

}  // namespace sequant::opt

#endif  // SEQUANT_CORE_OPTIMIZE_FACTORIZE_HPP
