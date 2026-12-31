//
// Op-count and cost probes read by the evaluation tests and the dry-run cost
// model: thread-local diagnostic counters stashed by the dry-run ops and by the
// ordered executor.
//

#ifndef SEQUANT_CORE_EVAL_OP_COUNTS_HPP
#define SEQUANT_CORE_EVAL_OP_COUNTS_HPP

#include <cstddef>

namespace sequant::eval {

namespace detail {

/// Diagnostic: the flops the last costed op (a product or an element-wise
/// power) computed (cm->flops), stashed by DryRunOps::record_op_cost and read
/// by \c CacheManager::tally_build (called from
/// eval.hpp) and the unit tests, so the per-build tally carries the same cost
/// the replay computed -- no second flop path. Thread-local; single-threaded
/// dry-run replay.
inline double& last_op_flops() noexcept {
  static thread_local double f = 0.0;
  return f;
}

/// Diagnostic: the roofline exec-cost estimate (cm->exec_cost) for the last
/// costed op, stashed by DryRunOps::record_op_cost alongside
/// \c last_op_flops() and
/// read by \c CacheManager::tally_build (called from eval.hpp) so each
/// per-build tally entry carries the same time estimate the replay computed.
/// Thread-local; single-threaded dry-run replay.
inline double& last_op_exec() noexcept {
  static thread_local double f = 0.0;
  return f;
}

/// The bytes of the transient copies the last op made beside its operands
/// and its result: an operand materialized to take a time-reversal half-sign
/// or inner half exchange that the op could not cancel or put on its result
/// (the TiledArray backend's move_signs and place_inner_maps, whose choice
/// the dry run reproduces in DryRunOps::prod and DryRunOps::sum). Set by the
/// dry run's ops, added to the op's working set by \c apply_one_op_traced
/// and \c sum_in_place_traced, which reset it before the op. Thread-local.
inline std::size_t& last_op_transient_bytes() noexcept {
  static thread_local std::size_t b = 0;
  return b;
}

/// The copies the dry run prices: every array the TiledArray backend makes
/// to give a value an array of its own (sequant::ta_copy_counts() there),
/// whether transient (last_op_transient_bytes()) or kept by the result.
/// Added to by the dry run's ops; the meter reads it per evaluation.
/// Thread-local.
struct PricedCopies {
  std::size_t count = 0;    ///< arrays
  std::size_t bytes = 0;    ///< their bytes, by the cost model
  std::size_t largest = 0;  ///< the bytes of the largest of them
};

/// the dry run's tally of priced copies (see PricedCopies)
inline PricedCopies& priced_copies() noexcept {
  static thread_local PricedCopies c;
  return c;
}

/// adds a copy of \p bytes to priced_copies(); a copy of nothing is none
inline void note_priced_copy(std::size_t bytes) noexcept {
  if (bytes == 0) return;
  auto& c = priced_copies();
  ++c.count;
  c.bytes += bytes;
  if (bytes > c.largest) c.largest = bytes;
}

/// Whether the transform being applied turns a node's value into the array
/// stored for it (a store) rather than a stored array into a value read
/// (\c convert_canon_orientation, the store of \c apply_canon_transform):
/// the dry run prices a time-reversal image it reads as a view of the value
/// read, and one it stores as an array of its own. Thread-local; set for the
/// duration of a store's transform by \c TransformStoreScope.
inline bool& transform_for_store() noexcept {
  static thread_local bool s = false;
  return s;
}

/// Sets \c transform_for_store for its lifetime.
struct TransformStoreScope {
  bool prev;
  explicit TransformStoreScope(bool store) noexcept
      : prev(transform_for_store()) {
    transform_for_store() = store;
  }
  ~TransformStoreScope() { transform_for_store() = prev; }
  TransformStoreScope(TransformStoreScope const&) = delete;
  TransformStoreScope& operator=(TransformStoreScope const&) = delete;
};

/// Test-facing (and cheap enough to stay live): what the most recent ordered
/// evaluation did, by op kind.
///
///  - \c builds     -- \c compute_cell calls (ordered_executor.hpp): one per
///                     Build production the walk actually performed.
///  - \c assembles  -- Assemble steps performed (a per-batch partial folded
///                     into its output's running result).
///  - \c probes     -- entries into the generic recursive evaluator
///                     \c evaluate_impl (eval.hpp) while the evaluation ran.
///                     The ordered executor computes every cell itself from
///                     table reads, so a completed ordered run leaves this at
///                     zero; a nonzero count means some production fell back
///                     to the tree-walking engine.
///
/// Reset at \c run_ordered_schedule_pre_results entry; thread-local, so a
/// reader must run on the thread that drove the evaluation.
struct OrderedOpCounts {
  std::size_t builds = 0;
  std::size_t assembles = 0;
  std::size_t probes = 0;
};

/// The per-thread counters behind \c ordered_op_counts; the executor tallies
/// into this slot directly.
inline OrderedOpCounts& ordered_op_counts_slot() noexcept {
  static thread_local OrderedOpCounts c;
  return c;
}

/// \return a snapshot of \c ordered_op_counts_slot (see \c OrderedOpCounts).
[[nodiscard]] inline OrderedOpCounts ordered_op_counts() noexcept {
  return ordered_op_counts_slot();
}

}  // namespace detail

/// \brief Switch and counts of the ordered executor's half builds of values
///        that are their own time-reversal image.
///
/// Wired onto the root cache with \c CacheManager::set_self_image_halving.
/// While \c enabled, a build inside a batch loop over a doublet axis (see
/// BackendArrayOps::axis_doublet_shift) of a value whose image IS its own
/// network (EvalExpr::self_image_identical: `V = s F(V)`, F the time
/// reversal of its mode signature and s its time_reversal_sign) computes the
/// up half of the loop's block only, and the rest from it through the time
/// reversal (BackendArrayOps::time_reverse):
///   - if the value carries the loop's mode, the build reads every operand
///     sliced by the loop as the up half of its doublet block
///     (Result::doublet_half), computes the up half U of the value, and
///     joins U with `s F(U)` as the down half (Result::join_doublet), the
///     half exchange of the loop's mode taken by the join and its sign
///     folded into s;
///   - if the value's production contracts the loop's mode, it computes the
///     partial sum P over the up half and adds `s F(P)`, the partial sum
///     over the down half.
/// The joined block is laid out as the full build's is, so what reads it,
/// assembles it or writes it back is unchanged. A build is halved along the
/// innermost doublet loop that slices or reduces it, and only if every
/// other loop that does is one over a doublet axis or slices a mode that
/// the time reversal does not exchange (else its block is not mapped onto
/// itself); anything else is built in full, as without the switch.
struct SelfImageHalving {
  /// the switch: off by default, and then every build is a full one
  bool enabled = false;

  /// \name counts, by the executor; cumulative until reset by the owner
  /// @{
  /// builds of a value that carries the loop's mode, its down half the
  /// image of its up half
  std::size_t carried = 0;
  /// builds over the up half of a contracted loop's block, the down half's
  /// partial sum the image of the up half's
  std::size_t contracted = 0;
  /// builds of a value that is its own time-reversal image, inside a batch
  /// loop over a doublet axis, built in full (its image is a renaming of it,
  /// or a loop's block is not mapped onto itself)
  std::size_t full = 0;
  /// @}
};

}  // namespace sequant::eval

#endif  // SEQUANT_CORE_EVAL_OP_COUNTS_HPP
