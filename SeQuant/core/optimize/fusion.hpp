#ifndef SEQUANT_CORE_OPTIMIZE_FUSION_HPP
#define SEQUANT_CORE_OPTIMIZE_FUSION_HPP

#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/optimize/global_options.hpp>
#include <SeQuant/core/optimize/options.hpp>

#include <cstddef>
#include <functional>
#include <vector>

namespace sequant::opt {

/// Controls fuse()
struct FusionOptions {
  /// Index to extent provider; if empty, the extent of the index's basis
  index_to_extent_t idx_to_extent = {};
  /// Extents of CSV/PNO composite indices, see OptimizeOptions::inner_pow;
  /// required if there are any
  std::function<double(Index const &, std::size_t)> inner_pow = {};
  /// How contractions and sums are charged for the data they move, see
  /// OptimizeOptions::roofline
  RooflineParams roofline = {};
  /// How many steps ahead to price a choice of factors: with 0 a factor is
  /// taken out if that pays off right away. Otherwise several choices are
  /// tried for every group of interdependent terms, each priced by what can
  /// then be fused, among the resulting terms looking one step less ahead, and
  /// within the sums formed. This also finds a product of sums,
  /// `(A + D)(B + C)`, none of whose sides pays off on its own. It costs
  /// several times the run time and memory.
  std::size_t lookahead = 0;
  /// Tells which tensors change from one evaluation of the expression to the
  /// next (e.g. amplitudes). Work on anything that contains one of them is
  /// weighted by volatile_weight, and terms whose residuals are volatile are
  /// not fused with terms whose residuals are not, such that what stays
  /// constant remains separate. Empty: nothing is volatile.
  std::function<bool(Tensor const &)> is_volatile_leaf = {};
  /// How often volatile values are computed for every time the others are
  double volatile_weight = 1;
};

/// What fuse() did
struct FusionStats {
  /// the number of factors taken out
  std::size_t groups = 0;
  /// the number of terms they were taken out of
  std::size_t terms_fused = 0;
  /// the cost of all contractions of the terms of the input, each counted
  /// however often it occurs
  double cost_before = 0;
  /// cost_before less what fusion saves, net of the cost of forming the sums
  double cost_after = 0;
  /// the number of groups of interdependent terms for which the choice of
  /// factors is not known to be the best one
  std::size_t inexact_components = 0;
};

/// Factors common operands out of the terms of a sum, `F R1 + F R2 ->
/// F (R1 + R2)`, wherever that lowers the cost, without changing the order in
/// which any term is contracted: only the two operands of the last contraction
/// of a term can be taken out. A flat product is evaluated left to right and a
/// nested one on its own first, so `A B C` is `(A B) C`.
///
/// @param expr an expression; anything but a sum is returned as it is
/// @return the fused expression, or @p expr itself if nothing pays off
/// @note the externals of @p expr are deduced as the indices that occur once in
/// a term; use the ResultExpr overload if this does not hold
[[nodiscard]] ExprPtr fuse(const ExprPtr &expr,
                           const FusionOptions &options = {},
                           FusionStats *stats = nullptr);

/// Like fuse(const ExprPtr&, const FusionOptions&, FusionStats*), with the
/// externals given by the result of @p expr
[[nodiscard]] ResultExpr fuse(const ResultExpr &expr,
                              const FusionOptions &options = {},
                              FusionStats *stats = nullptr);

namespace detail {
/// @return the FusionOptions that match @p opts
[[nodiscard]] FusionOptions fusion_options(const OptimizeOptions &opts);

/// fuse() with the externals of @p expr given
[[nodiscard]] ExprPtr fuse_with_externals(const ExprPtr &expr,
                                          const IndexSet &externals,
                                          const FusionOptions &options);
}  // namespace detail

/// Controls fusion_candidates()
struct FusionCandidateOptions {
  /// Index to extent provider; if empty, the extent of the index's basis
  index_to_extent_t idx_to_extent = {};
  /// Extents of CSV/PNO composite indices, see OptimizeOptions::inner_pow
  std::function<double(Index const &, std::size_t)> inner_pow = {};
  /// How many alternatives may replace one summand (0: no limit). The most
  /// promising ones are kept.
  std::size_t max_per_term = 4;
  /// Summands with more tensors than this are only split into one tensor and
  /// the rest
  std::size_t max_factors = 6;
  /// Only propose sums of one tensor in different index orders (or of
  /// different tensors of the same label), `R T[p1] + R T[p2] ->
  /// R (T[p1] + T[p2])`
  bool permutations_only = false;
  /// Also propose every common factor with the sum it leaves factored further,
  /// as in a Horner scheme: the factor most terms have in common is taken out
  /// first, and so on within the sum and among the terms that are left. Such a
  /// proposal can pay off although none of its steps does on its own.
  bool horner = false;
  /// If not empty, one value per summand: summands with equal values are ways
  /// to write the same term, of which an alternative takes only one
  std::vector<std::size_t> same_term = {};
};

/// Proposes common factors of the summands of @p sum, whatever order their
/// tensors are contracted in: every way to split a summand into two operands
/// is considered. Unlike fuse() this changes the contraction order, and it only
/// proposes: whether a proposal pays off depends on how the replacements are
/// then evaluated, which global optimization decides (see
/// GlobalOptimizationOptions::fuse).
///
/// @param sum a sum; anything else has no candidates
/// @param externals the open indices of the sum
/// @return the alternatives, the most promising first. They may overlap.
[[nodiscard]] std::vector<SumAlternative> fusion_candidates(
    const ExprPtr &sum, const IndexSet &externals,
    const FusionCandidateOptions &options = {});

}  // namespace sequant::opt

#endif  // SEQUANT_CORE_OPTIMIZE_FUSION_HPP
