//
// Per-contraction-node batch annotation emitted by the order-aware batched
// cost model and threaded to the eval tree.
//

#ifndef SEQUANT_EVAL_NODE_BATCH_ANNOTATION_HPP
#define SEQUANT_EVAL_NODE_BATCH_ANNOTATION_HPP

#include <SeQuant/core/container.hpp>
#include <SeQuant/core/eval/fwd.hpp>
#include <SeQuant/core/index.hpp>

#include <cstddef>
#include <utility>

namespace sequant {

/// \brief Per-contraction-node batch annotation emitted by the order-aware
///        batched cost model (\c PeakBatchedModel::reconstruct_batched_modes)
///        and threaded to the eval tree via
///        \c BinarizationOptions::node_batch_axes.
///
/// One instance per contraction node, in the optimizer's left-first post-order.
/// Beyond \c axes, this is the annotation bridge to a runtime batched
/// evaluator that hoists loop-invariant intermediates: \c order_aware (the
/// gate) feeds per-level placement together with the runtime residency
/// \c EvalExpr::sliced_modes (the all-batched-modes cross-occurrence meet,
/// which carries the enclosing-contracted residency directly); \c
/// effective_count is the node's effective use count -- how many times its
/// value is (re)referenced across the enclosing batch loops it does not
/// carry, the product of per-mode batch counts over its escaped-outer set.
///
/// The defaults (\c order_aware == false, \c effective_count == 1) are the
/// order-blind values, so a node annotated by a non-batched objective (or not
/// annotated at all) rides along inert.
struct NodeBatchAnnotation {
  /// Batchable indices sliced at this node, each tagged with its
  /// \c BatchModeType (see \c EvalExpr::node_slice_mask).
  container::svector<std::pair<Index, BatchModeType>> axes{};
  /// Subset of \c axes for which this node is the loop-open site (the outermost
  /// node at which the physical batch loop over the index is introduced), as
  /// opposed to a deeper node that merely carries the sliced mode. An external
  /// batch loop opens once, at the term root (an external mode is on the final
  /// result, so the root is its outermost carrier); a contracted batch loop
  /// opens at its (unique) contraction node. Distinguished from \c axes so a
  /// consumer that needs the loop nest (\c peak_profile's ectx) counts each
  /// physical loop once instead of once-per-carrying-node. Default empty (off
  /// path and every non-open node). See \c EvalExpr::batch_loops_opened_here.
  container::svector<std::pair<Index, BatchModeType>> opened_here{};
  /// True iff the cost model priced this node as produced at the root scope
  /// although loops opened above it slice modes it carries: it is built once,
  /// outside those loops (in loops of its own if \c opened_here names any),
  /// and its consumer reads slices of the whole value. The schedule maker
  /// gives the node, and the subtree below it, a home that starts from an
  /// empty enclosing nest. See \c HoldPolicy and \c EvalExpr::root_scope.
  bool root_scope = false;
  /// For a held node (\c root_scope): how often it would be built per
  /// production of its consumer were it not held -- the batch
  /// recomputation factor of the cell its consumer reads it in (one per
  /// pass of the enclosing loops it does not carry). 0 for a node that is
  /// not held.
  std::size_t held_rebuild_count = 0;
  /// Effective use count; see the class doc.
  std::size_t effective_count = 1;
  /// True iff the order-aware cost model emitted this node (set for every node
  /// on the order-aware path, including a whole-nest invariant whose residency
  /// union is empty). The per-level placement order-aware gate: a positive
  /// signal an empty union cannot provide, distinguishing an off-path all-full
  /// node (do not hoist) from an order-aware whole-nest invariant (hoist to the
  /// run/term-scope root). Default false leaves the off path unhoisted. See
  /// \c EvalExpr::batch_order_aware.
  bool order_aware = false;
};

}  // namespace sequant

#endif  // SEQUANT_EVAL_NODE_BATCH_ANNOTATION_HPP
