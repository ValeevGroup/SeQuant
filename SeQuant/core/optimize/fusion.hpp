#ifndef SEQUANT_CORE_OPTIMIZE_FUSION_HPP
#define SEQUANT_CORE_OPTIMIZE_FUSION_HPP

#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/optimize/options.hpp>

#include <cstddef>
#include <functional>

namespace sequant::opt {

/// Controls fuse()
struct FusionOptions {
  /// Index to extent provider; if empty, the extent of the index's basis
  index_to_extent_t idx_to_extent = {};
  /// Extents of CSV/PNO composite indices, see OptimizeOptions::inner_pow;
  /// required if there are any
  std::function<double(Index const &, std::size_t)> inner_pow = {};
  /// The cost, in units of those of a contraction, of forming a sum: per
  /// element, once per summand and once more per distinct tensor among them
  std::size_t sum_element_cost = 16;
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

}  // namespace sequant::opt

#endif  // SEQUANT_CORE_OPTIMIZE_FUSION_HPP
