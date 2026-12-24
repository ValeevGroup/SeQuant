#ifndef SEQUANT_CORE_OPTIMIZE_FUSION_CUT_HPP
#define SEQUANT_CORE_OPTIMIZE_FUSION_CUT_HPP

// Which factors to take out of a sum, given the fusion graph and the costs

#include <SeQuant/core/optimize/single_term_detail.hpp>  // cost_t

#include <array>
#include <cstddef>
#include <span>
#include <vector>

namespace sequant::opt::fusion {

/// A term: an edge between the factors it could be fused on
struct CutEdge {
  /// the two vertices; they may be the same
  std::array<std::size_t, 2> vertex;
  /// what the term costs if it is not fused
  detail::cost_t alone;
  /// what it costs as a summand of the residual sum of either vertex, e.g. the
  /// cost of adding its residual
  std::array<detail::cost_t, 2> summand;
};

struct CutResult {
  /// per edge the side (0 or 1) it is fused on, or -1 for none. A vertex gets
  /// either no edge or at least two.
  std::vector<int> side;
  /// per edge its connected component, numbered from 0
  std::vector<std::size_t> component;
  std::size_t num_components = 0;
  /// further choices worth a look-ahead, each like \c side: the minimum cut
  /// with the largest source side, and taking out the factors of one part only
  /// for either part. Components that are not bipartite have none.
  std::vector<std::vector<int>> alternatives;
  /// the number of connected components that were not solved exactly
  std::size_t inexact_components = 0;
};

/// Minimizes the total cost, where each vertex with edges fused on it costs
/// @p vertex_cost once plus the summand costs of these edges, and every other
/// edge costs CutEdge::alone.
///
/// @pre CutEdge::alone does not exceed the cost of either of its vertices, so
/// that fusing a single term never pays
///
/// Connected components that are bipartite are solved exactly as a minimum
/// s-t cut; see the developer documentation for the reduction.
/// @param with_alternatives whether to fill CutResult::alternatives
[[nodiscard]] CutResult choose_fusions(
    std::span<const detail::cost_t> vertex_cost, std::span<const CutEdge> edges,
    bool with_alternatives = false);

}  // namespace sequant::opt::fusion

#endif  // SEQUANT_CORE_OPTIMIZE_FUSION_CUT_HPP
