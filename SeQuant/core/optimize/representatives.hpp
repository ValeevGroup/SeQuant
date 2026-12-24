#ifndef SEQUANT_CORE_OPTIMIZE_REPRESENTATIVES_HPP
#define SEQUANT_CORE_OPTIMIZE_REPRESENTATIVES_HPP

#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/optimize/options.hpp>

#include <cstddef>
#include <cstdint>

namespace sequant::opt {

/// Controls select_representatives()
struct RepresentativeOptions {
  SEQUANT_DESIGNATED_INIT_ONLY;
  /// Number of changes tried by each search (0: 100 per term that has a
  /// choice)
  std::size_t moves = 0;
  /// Number of independent searches, run in parallel; the best one wins
  std::size_t restarts = 8;
  /// Seed of the random number generators; equal seeds give equal results
  std::uint64_t seed = 0;
};

/// What select_representatives() did
struct RepresentativeStats {
  /// the number of terms that have more than one representative
  std::size_t terms_with_choice = 0;
  /// FusionStats::cost_after of the input and of the result
  double cost_before = 0;
  double cost_after = 0;
};

/// \brief Chooses how the summands under a symmetrizer are written, such that
/// more of them can be fused.
///
/// The value of `S X`, with `S` a symmetrizer Ŝ or an antisymmetrizer Â, does
/// not change if a term of `X` is replaced by one of its images under the
/// permutations of `S` (with the sign of the permutation for Â). Which images
/// are used decides which terms have factors in common. This searches for a
/// choice that minimizes the cost after single-term optimization and fuse(),
/// by simulated annealing. Terms that become equal are added up.
///
/// The symmetrizer of a summand is the one among its factors, else the one the
/// sum is multiplied with, else \p symmetrizer (for a caller that has removed
/// it, see pop_symmetrizer()). A summand without any is never changed. Ŝ
/// permutes its columns, Â its bra and its ket indices independently; only
/// indices of the same space are exchanged. Summands that are not flat
/// products, or that have indices with proto indices, are not changed either.
///
/// @param expr the expression; only its sum of products is looked at
/// @param opts how terms are optimized and costs counted, see OptimizeOptions
/// @return @p expr with other representatives, not optimized, or @p expr as it
/// is if none are cheaper than the input in canonical form. The terms of a
/// changed result are in canonical form.
/// @note each change tried fuses the whole sum, hence the run time grows with
/// the square of the number of terms if RepresentativeOptions::moves is 0
[[nodiscard]] ResultExpr select_representatives(
    const ResultExpr &expr, const OptimizeOptions &opts = {},
    const RepresentativeOptions &search = {}, const ExprPtr &symmetrizer = {},
    RepresentativeStats *stats = nullptr);

}  // namespace sequant::opt

#endif  // SEQUANT_CORE_OPTIMIZE_REPRESENTATIVES_HPP
