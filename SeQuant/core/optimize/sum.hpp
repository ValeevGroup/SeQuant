#ifndef SEQUANT_CORE_OPTIMIZE_SUM_HPP
#define SEQUANT_CORE_OPTIMIZE_SUM_HPP

#include <SeQuant/core/binary_node.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/eval/eval_expr.hpp>
#include <SeQuant/core/expr_fwd.hpp>
#include <SeQuant/core/index.hpp>

#include <cstddef>
#include <utility>

namespace sequant::opt {

///
/// \brief Create clusters out of positions of terms in a sum that share common
///        intermediates.
///
/// \param expr A Sum to find clusters in.
/// \return A vector of clusters (vectors of position index of terms
///         in \c expr).
///
container::vector<container::vector<size_t>> clusters(Sum const& expr);

/// Same as \ref clusters(Sum const&) but uses precomputed eval nodes for the
/// summands, avoiding an internal \c binarize pass. \p nodes[i] must be the
/// binarized form of \c expr.at(i).
container::vector<container::vector<size_t>> clusters(
    Sum const& expr, container::vector<FullBinaryNode<EvalExpr>> const& nodes);

///
/// \brief Reorder summands so that terms having common intermediates appear
///        closer.
///
/// \param sum Expression to reorder.
/// \return Expression with summands re-ordered.
///
Sum reorder(Sum const& sum);

/// Same as \ref reorder(Sum const&) but uses precomputed eval nodes for the
/// summands. \p nodes[i] must be the binarized form of \c sum.at(i).
Sum reorder(Sum const& sum,
            container::vector<FullBinaryNode<EvalExpr>> const& nodes);

namespace detail {
/// \p sum with its summands reordered to cluster those that share
/// intermediates, and the clusters (positions in \p sum) in emission order.
/// \p externals are the indices that the result keeps (null: those used once)
std::pair<ExprPtr, container::vector<container::vector<std::size_t>>>
reorder_summands(Sum const& sum, IndexSet const* externals);
}  // namespace detail

}  // namespace sequant::opt

#endif  // SEQUANT_CORE_OPTIMIZE_SUM_HPP
