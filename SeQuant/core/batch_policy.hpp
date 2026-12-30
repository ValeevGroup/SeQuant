#ifndef SEQUANT_CORE_BATCH_POLICY_HPP
#define SEQUANT_CORE_BATCH_POLICY_HPP

#include <SeQuant/core/utility/aggregate.hpp>
#include <SeQuant/core/utility/exception.hpp>

#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <string>

namespace sequant {

class Index;
class Tensor;

/// The two runtime execution models for batched evaluation (see
/// `doc/developer/batched_evaluation.rst`,
/// "Two execution strategies"):
///   - \c forest_descent (default): one tree at a time,
///     `sequant::evaluate(Nodes const&, ...)`, unchanged.
///   - \c ordered: one fused, table-driven walk over the whole forest,
///     driven by the `eval::OrderedSchedule` IR
///     (`sequant::eval::evaluate_ordered_schedule`), so a value shared across
///     trees is built once per home block and reused, rather than rebuilt
///     per tree.
enum class BatchScheduler : std::uint8_t { forest_descent, ordered };
/// A place a value can live, as the batched cost model prices it. Random
/// access memory is the reference space (weight 1, no traffic cost beyond the
/// roofline term); a slower space such as local disk holds values at little
/// or no cost against the peak budget but charges for moving them.
struct MemorySpace {
  /// What one resident element counts against \c BatchPolicy::peak_threshold
  /// while the value is idle: 1 for memory, 0 for a space that does not use it.
  double residency_weight = 1.0;
  /// Cost of reading one element from the space, in the units of the
  /// performance cost (FLOPs, or roofline FLOP-equivalents).
  double read_cost = 0.0;
  /// Cost of writing one element to the space, in the same units.
  double write_cost = 0.0;
};

/// Lets the batched search hold an amplitude-independent operand outside the
/// loop that slices its consumer: the operand is produced once, whole, at the
/// root scope (in batches of its own if it has to be), and the consumer reads
/// slices of it. Without this an operand that carries a mode its consumer
/// slices is produced inside the consumer's loop, block by block, cannot
/// persist across evaluations, and is rebuilt on every one.
///
/// An operand that does depend on the amplitudes can be held too, for the
/// duration of one evaluation: see \ref amplitude_dependent.
struct HoldPolicy {
  /// Hold the amplitude-independent operands? Off by default.
  bool enabled = false;
  /// A value held outside its consumer's loop, or scatter-assembled at the
  /// root scope, lives in \c slow if its bytes (complex counted as two reals
  /// per element) are at least this, else in memory. Must agree with the size
  /// from which the executor keeps a whole root-scope value on disk (\c
  /// eval::DiskSpill::min_bytes).
  double slow_min_bytes = std::numeric_limits<double>::infinity();
  /// The space of the large held values. Default: free to hold, free to move.
  MemorySpace slow = {.residency_weight = 0.0};
  /// Let the search take a child that depends on the amplitudes from its own
  /// root cell when its consumer is read at the root cell. The child is then
  /// built once per evaluation, whole, and kept in memory while the consumer's
  /// loop runs: it counts its whole size against the budget, whatever its
  /// size. Independent of \c enabled, which is about the operands that do not
  /// depend on the amplitudes. Off (default): such a child is never held.
  bool amplitude_dependent = false;
  /// Produce every nested Product factor of a term that does not depend on the
  /// amplitudes at the root scope, whatever its size and wherever its consumer
  /// is read: the term's loops never enclose it, and its consumer reads slices
  /// of the whole value. Such a factor is optimized on its own, so the loops it
  /// needs are its own. Unlike the operands the search holds, it is not weighed
  /// against being rebuilt, and the size of the whole value is not counted
  /// against the budget of the term that reads it. Independent of \c enabled.
  /// Off (default): a nested product is produced inside the loops of its
  /// consumer that slice it.
  bool nested_products = false;
};

/// One batchability policy shared by the single-term optimizer and the runtime
/// batched evaluator (make_evaluator). All predicates default empty.
struct BatchPolicy {
  SEQUANT_DESIGNATED_INIT_ONLY;
  /// Spaces batchable in the contracted role: a mode of such a space is
  /// batchable where it is summed. Companion to \ref
  /// is_batchable_external_index (the external role). Splitting batchability by
  /// role lets a caller admit a space only where batching it is meaningful --
  /// e.g. a space batchable only as an external spectator contributes none of
  /// its contracted occurrences to the optimizer's 2^m search. Building block;
  /// the derived "batchable in any role" query is \ref is_batchable_index().
  /// Defaults to decline every index; a caller opts spaces in explicitly.
  std::function<bool(Index const&)> is_batchable_contracted_index =
      [](Index const&) { return false; };
  /// Spaces batchable in the external role: a mode of such a space is batchable
  /// where it is open on the term root (a spectator carried to the result), not
  /// where it is contracted. Building block; declared adjacent to its
  /// contracted companion. Defaults to decline every index; a caller that wants
  /// external batching sets this predicate explicitly (there is no fallback to
  /// the contracted role).
  std::function<bool(Index const&)> is_batchable_external_index =
      [](Index const&) { return false; };

  /// Derived "batchable in any role": the union of the two building-block
  /// predicates. This is never a settable field -- it is computed from
  /// \ref is_batchable_contracted_index and \ref is_batchable_external_index.
  /// The runtime batched evaluator's accept predicate is this union (a mode is
  /// accepted at runtime if it is batchable in either role); the factorizer's
  /// role filters instead consume the individual building blocks. The building
  /// blocks default-decline, so both are always callable here.
  std::function<bool(Index const&)> is_batchable_index() const {
    auto contracted = is_batchable_contracted_index;
    auto external = is_batchable_external_index;
    return [contracted, external](Index const& ix) {
      return contracted(ix) || external(ix);
    };
  }
  /// Per-index per-batch slice size (in elements) for a batchable index -- an
  /// UPPER BOUND, not a goal. Both the single-term optimizer and the runtime
  /// batched evaluator treat it as a ceiling: the realized whole-tile batch is
  /// rounded *down* to a tile multiple and never exceeds this value, except the
  /// one-tile floor (a lone tile larger than the target forms its own batch).
  std::function<std::size_t(Index const&)> batch_target_size = {};
  std::function<bool(Tensor const&)> is_volatile_leaf = {};

  /// If true, an external/spectator index -- open on the whole network's result
  /// yet contracted at no node -- is eligible for batching; its per-slice size
  /// comes from \c batch_target_size(ix) like any batchable index. Default
  /// false = no spectator batching.
  /// Necessary but not sufficient: the DP opens externals per node, and only
  /// where \c peak_threshold is finite -- the gate inside \c
  /// PeakBatchedModel::relax is exactly
  /// `batch_spectator_indices && std::isfinite(peak_threshold)`
  /// (\c optimize/cost_model.hpp), with no objective condition and no
  /// post-DP placement pass. Both batched objectives therefore admit
  /// spectator axes; an infinite budget admits none.
  bool batch_spectator_indices = false;

  /// If true, restrict batching to persistent (amplitude-independent) subtrees,
  /// declining to batch any subtree that contains a volatile leaf. If false
  /// (the default), batch ACROSS THE BOARD: slicing the batch axis shrinks any
  /// intermediate carrying it regardless of volatility (footprint objective)
  /// and leaves flops unchanged, so the persistence gate would only ever raise
  /// the modelled/realized peak. Set true to recover the persistent-only
  /// behavior (amortizes the per-replay partition + relaxed-screening cost over
  /// many reuses, at the price of a higher peak for volatile intermediates).
  /// Read identically by the single-term optimizer and the runtime evaluator.
  bool persistent_only = false;

  /// Footprint multiplier for the in-flight batch contribution that co-resides
  /// with a batch-accumulated intermediate (K += contribution). 0 = ignore
  /// (default); ~1 = full contribution materialized; backend-specific (TA's
  /// eager tile accumulation lowers it, multiple in-flight Summa steps raise it
  /// ~30%). Read by the single-term optimizer's PeakBatchedModel to price the
  /// accumulator + contribution co-residency of a node that contracts a
  /// batchable index.
  double accumulation_factor = 0.0;

  /// Whether, and how, the search may hold an operand outside the loop that
  /// slices its consumer; see \ref HoldPolicy.
  HoldPolicy hold = {};

  /// Selects between the two runtime execution models (\ref BatchScheduler
  /// above). Consulted by the
  /// `sequant::evaluate(Nodes const&, BatchPolicy const&, ...)` driver
  /// overload (`ordered_executor.hpp`) to select the driver. Default
  /// \c forest_descent selects the forest-descent evaluator.
  BatchScheduler scheduler = BatchScheduler::forest_descent;

  /// Peak-memory budget in bytes. It is a feasibility ceiling under both
  /// batched objectives, and it is the single knob that turns batching on:
  /// \c PeakBatchedModel::relax opens neither a contracted nor an external
  /// loop unless `std::isfinite(peak_threshold)`, so the default +infinity
  /// means no batching at all.
  ///
  /// - space-first (the deprecated \c DenseSpaceTimeBatched): among the
  ///   frontier points whose modeled byte peak is <= peak_threshold, minimize
  ///   flops, ties broken by lower peak; fall back to global min-peak (best
  ///   effort) when none fit.
  ///
  /// - time-first (\c DenseTimeSpaceBatched): among the frontier points whose
  ///   modeled byte peak is <= peak_threshold, minimize flops, ties broken
  ///   toward the least-sliced realization (\c nsl) and then lower peak --
  ///   so a schedule is not sliced for free below the ceiling. When nothing
  ///   fits, the fallback keeps the perf-first character: global min flops,
  ///   ties by min peak (accepting the overage).
  ///
  /// See \c PeakBatchedModel::select_root (\c optimize/cost_model.hpp) and
  /// the user guide, \c doc/user/guide/batching.rst,
  /// "Deciding what to batch".
  double peak_threshold = std::numeric_limits<double>::infinity();

  /// What the time-first objective does with a term none of whose schedules
  /// fits \c peak_threshold: it takes the cheapest schedule among those whose
  /// modeled peak exceeds the term's smallest achievable one by at most this
  /// fraction. +infinity (default): the cheapest schedule whatever its peak,
  /// which is the unbatched one -- a budget just below a term's smallest
  /// peak then switches that term's batching off. A small value (e.g. 0.25)
  /// keeps the overage close to the unavoidable one.
  double infeasible_peak_slack = std::numeric_limits<double>::infinity();

  /// Whether a term none of whose schedules fits \c peak_threshold is an
  /// error (default): optimization then throws \c PeakBudgetInfeasible,
  /// naming every such term and the smallest budget all terms fit. When
  /// false the term is scheduled anyway, over budget: the time-first
  /// objective by \c infeasible_peak_slack, the peak-first one with its
  /// smallest-peak schedule. Turn it off to use an unreachable budget as a
  /// request to batch as hard as possible.
  bool infeasible_is_error = true;
};

/// Thrown by the optimizer when a term has no schedule whose modeled peak
/// fits BatchPolicy::peak_threshold and BatchPolicy::infeasible_is_error is
/// set. For one term: \c min_peak_bytes is that term's smallest modeled
/// peak. For a sum: the largest of its terms' smallest peaks, i.e. the
/// smallest budget every term fits, with the terms listed in what().
class PeakBudgetInfeasible : public Exception {
 public:
  PeakBudgetInfeasible(std::string const& msg, double budget_bytes,
                       double min_peak_bytes)
      : Exception(msg),
        budget_bytes(budget_bytes),
        min_peak_bytes(min_peak_bytes) {}
  double budget_bytes;
  double min_peak_bytes;
};

}  // namespace sequant

#endif  // SEQUANT_CORE_BATCH_POLICY_HPP
