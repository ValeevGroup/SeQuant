#ifndef SEQUANT_CORE_OPTIMIZE_OPTIONS_HPP
#define SEQUANT_CORE_OPTIMIZE_OPTIONS_HPP

#include <SeQuant/core/batch_policy.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/eval/fwd.hpp>
#include <SeQuant/core/optimize/global_options.hpp>
#include <SeQuant/core/utility/aggregate.hpp>

#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <memory>
#include <optional>
#include <unordered_map>
#include <utility>

namespace sequant {

class Index;
class Tensor;
class Expr;

namespace opt::schedule {
class PinSession;
class RecordSession;
}  // namespace opt::schedule

namespace opt {

/// \return whether \p e is a tensor factor of a product the single-term
///         optimizer contracts: a Tensor or a TensorPower
bool is_tensor_factor(Expr const& e);

}  // namespace opt

/// Objective function to minimize in single-term and top-level optimize
/// routines. The `Dense*` models assume dense tensors:
/// - `DenseFLOPs` (the default) counts floating-point operations, the metric
///   used throughout the contraction-ordering literature.
/// - `DenseTimeSpace` is the objective intended for production. It is
///   perf-first, peak-second: it minimizes a performance cost -- the roofline
///   wall-time proxy of \ref RooflineParams --
///   and breaks ties by peak memory, the maximum over the evaluation schedule
///   of the combined size of all simultaneously-live tensors (intermediates and
///   resident input leaves, the all-co-resident model). With
///   common-subexpression elimination (`CSEOptions::subnet`) flops are counted
///   once per distinct subexpression, while the peak is approximate: holding a
///   result between its uses is not charged.
/// - `DenseTimeSpaceBatched` extends `DenseTimeSpace` with a per-index
///   batchability model: each index satisfying
///   `OptimizeOptions::batch_policy.is_batchable_index()` (the derived union of
///   the contracted- and external-role building blocks) may be sliced to
///   `min(extent, batch_policy.batch_target_size(ix))` elements --
///   `batch_target_size` is an upper bound, so this is a conservative
///   (over-)estimate of the realized whole-tile batch, which the backend rounds
///   *down* to a tile multiple (see `mode_batches_of_trange1`). Requires a
///   batchability role predicate (`batch_policy.is_batchable_contracted_index`
///   and/or `is_batchable_external_index`) and `batch_policy.batch_target_size`
///   to be set. Because slicing is perf-neutral, the perf-first primary never
///   prefers a flops-catastrophic factorization merely for its sliceability.
///
///   `peak_threshold` is a feasibility ceiling: among the schedules that fit
///   the budget the fewest flops win, ties broken toward the least-sliced
///   realization (`nsl`) and then lower peak, so nothing is sliced for free
///   below the ceiling. When no schedule fits, the fallback stays perf-first:
///   global min flops, ties by min peak. `peak_threshold` is also the switch
///   that turns batching on at all: `PeakBatchedModel::relax` opens neither a
///   contracted nor an external loop unless `std::isfinite(peak_threshold)`.
///   External opens are emitted per node, gated by exactly
///   `batch_policy.batch_spectator_indices && std::isfinite(peak_threshold)`,
///   with no post-DP external placement pass.
/// - `DenseSize`, `DenseSpaceTime` and `DenseSpaceTimeBatched` (and the
///   `DensePeakSize`/`DensePeakSizeBatched` spellings) are deprecated.
///
/// Naming: `Dense{Primary}{Secondary}`, `Space` = peak/size, `Time` = perf.
///
/// Leaves room for `Sparse*` models later.
enum class ObjectiveFunction : std::uint8_t {
  /// Floating-point operation count (the default).
  DenseFLOPs,
  /// \deprecated Use \c DenseTimeSpace. Result-tensor storage elements summed
  /// over intermediates -- a gross-traffic proxy, not a peak.
  DenseSize,
  /// \deprecated Use \c DenseTimeSpace. Peak-first, perf-second; can prefer a
  /// flops-catastrophic factorization for a lower peak.
  DenseSpaceTime,
  /// \deprecated Use \c DenseTimeSpaceBatched. Batched variant of
  /// \c DenseSpaceTime.
  DenseSpaceTimeBatched,
  /// Perf-first, peak-second; the objective intended for production.
  DenseTimeSpace,
  /// Batched variant of \c DenseTimeSpace.
  DenseTimeSpaceBatched,
  /// \deprecated Old spelling of \c DenseSpaceTime, sharing its value so that
  /// code and JSON inputs spelling it ("dense_peak_size") keep working: a
  /// `== DensePeakSize` guard catches `DenseSpaceTime`.
  DensePeakSize = DenseSpaceTime,
  /// \deprecated Old spelling of \c DenseSpaceTimeBatched.
  DensePeakSizeBatched = DenseSpaceTimeBatched
};

/// \brief Properties of an objective (cost) function.
struct ObjectiveProperties {
  /// Whether the cost of an evaluation tree is the sum of per-contraction costs
  /// that depend on the contraction only. A secondary criterion that merely
  /// breaks ties (e.g. peak memory for DenseTimeSpace, whose main cost is the
  /// operation count) does not affect this. Only additive objectives allow to
  /// optimize several terms jointly, where a contraction that has been
  /// computed already costs nothing the next time.
  bool additive = false;
};

/// \returns the properties of \p objective
constexpr ObjectiveProperties properties(ObjectiveFunction objective) noexcept {
  switch (objective) {
    case ObjectiveFunction::DenseFLOPs:
    case ObjectiveFunction::DenseSize:
    case ObjectiveFunction::DenseTimeSpace:
      return {.additive = true};
    case ObjectiveFunction::DenseSpaceTime:
    case ObjectiveFunction::DenseSpaceTimeBatched:
    case ObjectiveFunction::DenseTimeSpaceBatched:
      return {.additive = false};
  }
  return {};
}

/// Whether to reorder summands so terms with shared intermediates appear
/// closer to each other.
enum class ReorderSum : std::uint8_t { Reorder, NoReorder };

/// Common-subexpression-elimination (CSE) options for single-term
/// optimization. `subnet` recognizes equivalent subnetworks while searching for
/// an evaluation order, trading extra search time for potentially lower op
/// counts. (Room to grow, e.g. a maximum subnet size to consider.)
struct CSEOptions {
  SEQUANT_DESIGNATED_INIT_ONLY;
  bool subnet = false;
};

/// Parameters of the roofline cost, with which every FLOP-based cost charges
/// data movement: an operation costs \c max(flops, beta * Q). Data whose
/// operands and result fit in the cache (\c fast_mem_elems) is charged \c beta
/// = \c flops_per_cached_element_access, anything larger \c
/// flops_per_element_access, with \c Q = max(traffic, block_prefactor * flops /
/// sqrt(fast_mem_elems / block_tiles)): the compulsory single-pass traffic and
/// the finite-cache (Hong-Kung) re-read bound. Contractions and sums are
/// charged alike. \c flops_per_element_access == 0 gives pure FLOP counts. See
/// doc/developer/cost_model.rst ("Roofline performance cost").
struct RooflineParams {
  SEQUANT_DESIGNATED_INIT_ONLY;
  /// beta for data in main memory: how many FLOPs the machine performs in the
  /// time it takes to access one element, i.e. FLOP rate over element rate.
  /// 0 = data movement is free. The default is on the low side of current CPUs,
  /// where the value grows with the number of cores.
  double flops_per_element_access = 16.0;
  /// beta for data in the cache; never exceeds flops_per_element_access
  double flops_per_cached_element_access = 4.0;
  /// Capacity M of the binding fast memory level, in elements. The default is
  /// 32 MB of doubles. 0 = no cache: all data is charged as in main memory,
  /// and there is no re-read bound.
  double fast_mem_elems = 4e6;
  /// Resident-tile count c0 in the blocking bound (b ~ sqrt(M/c0)); ~3 for the
  /// A,B,C tiles of a blocked GEMM. Calibratable.
  double block_tiles = 3.0;
  /// Prefactor kappa folding FMA/packing/BLAS constants into the re-read term.
  double block_prefactor = 1.0;
};

/// Cost-model tuning knobs consumed by \ref opt::single_term_opt and forwarded
/// to the objective models. Bundled so callers (and \ref sequant::optimize via
/// \ref OptimizeOptions) pass one object rather than five positional arguments.
/// An empty \c is_volatile_leaf disables replay weighting; \c
/// roofline.flops_per_element_access == 0 counts FLOPs only.
struct CostParams {
  SEQUANT_DESIGNATED_INIT_ONLY;
  /// Marks a LEAF tensor as volatile (amplitude-dependent), so the contraction
  /// forming any subset that contains it is replayed every iteration. Empty =>
  /// nothing volatile (replay weighting off).
  std::function<bool(Tensor const&)> is_volatile_leaf = {};
  /// Replay weight on volatile contractions (conceptually the replay count).
  double volatile_weight = 1.0;
  /// Per-intermediate storage-footprint penalty (DenseFLOPs/DenseSize only; see
  /// OptimizeOptions::footprint_weight). Not used by the peak objectives.
  double footprint_weight = 0.0;
  /// Relative peak tolerance for the deprecated DenseSpaceTime's final
  /// selection; see
  /// OptimizeOptions::peak_flops_tolerance. Unused by DenseSpaceTimeBatched,
  /// whose final selection is instead threshold-gated by \c peak_threshold.
  double peak_flops_tolerance = 0.10;
  /// Prices of data movement in every FLOP cost; see \ref RooflineParams.
  RooflineParams roofline = {};
  /// In-flight batch-contribution footprint multiplier for the batched
  /// objectives; see BatchPolicy::accumulation_factor. 0 (default) = no
  /// penalty.
  double accumulation_factor = 0.0;
  /// Peak-memory budget in bytes for the batched objectives; see
  /// BatchPolicy::peak_threshold. A feasibility ceiling on root selection under
  /// both batched objectives (space-first minimizes flops among the points that
  /// fit, ties by lower peak; time-first minimizes flops, ties by fewer slices
  /// then lower peak), and the enable switch for batching itself: +infinity
  /// (the default) opens no loop at all.
  double peak_threshold = std::numeric_limits<double>::infinity();
  /// Prune disconnected (outer-product) subsets from the single-term DP; see
  /// OptimizeOptions::prune_outer_products. true (default) = prune.
  bool prune_outer_products = true;
  /// Gate for external-index batching; see
  /// BatchPolicy::batch_spectator_indices. false (default) => the DP opens no
  /// external loop, so \ref opt::detail::PeakBatchedModel emits no \c
  /// BatchModeType::External entries, so a non-external-aware caller sees
  /// none. Note this is necessary but not sufficient:
  /// the per-node gate in \c PeakBatchedModel::relax is
  /// `batch_spectator_indices && std::isfinite(peak_threshold)`, so a finite
  /// \c peak_threshold is required too. It is not conditioned on the
  /// objective, and there is no post-DP external placement pass.
  bool batch_spectator_indices = false;

  /// Spaces batchable in the contracted role, threaded from
  /// BatchPolicy::is_batchable_contracted_index. Building block consumed by the
  /// single-term optimizer's DP contracted-role filter (a mode of such a space
  /// is sliced where it is summed). Declared adjacent to its external
  /// companion. Defaults to decline every index.
  std::function<bool(Index const&)> is_batchable_contracted_index =
      [](Index const&) { return false; };
  /// Spaces batchable in the external role, threaded from
  /// BatchPolicy::is_batchable_external_index. Defaults to decline every index;
  /// a caller that wants external batching sets it explicitly (there is no
  /// fallback to the contracted-role predicate).
  std::function<bool(Index const&)> is_batchable_external_index =
      [](Index const&) { return false; };
  /// Per-index per-batch slice size (an upper bound) for a batchable index;
  /// threaded from BatchPolicy::batch_target_size. Consulted only by the
  /// batched objectives. Empty (default) => no target => no slicing.
  std::function<std::size_t(Index const&)> batch_target_size = {};
  /// k-aware inner (CSV/PNO composite) extent applied by every cost counter;
  /// threaded from OptimizeOptions::inner_pow. Required whenever the network
  /// has composite indices: empty does not fall back to the idxsz provider
  /// (k=1) -- inner_aware_volume throws instead, since such a fallback grossly
  /// mis-sizes multi-composite tensors, e.g. a 4-PAO integral. No default
  /// (matching OptimizeOptions::inner_pow and PeakBatchedModel::inner_pow);
  /// pass an explicit no-op only for composite-free work.
  std::function<double(Index const&, std::size_t)> inner_pow = {};
  /// When true, only persistent (volatile-leaf-free) subnetworks are batched;
  /// threaded from BatchPolicy::persistent_only. Batched objectives only.
  bool batch_persistent_only = false;
  /// Holding operands outside their consumer's loop, and the memory space of
  /// the large ones; threaded from BatchPolicy::hold. Batched objectives only.
  HoldPolicy hold = {};
  /// Threaded from BatchPolicy::infeasible_peak_slack.
  double infeasible_peak_slack = std::numeric_limits<double>::infinity();
  /// Threaded from BatchPolicy::infeasible_is_error.
  bool infeasible_is_error = true;
};

/// A type-erased provider mapping an Index to its extent. Used by the public
/// optimize() API. Callers reaching for the templated opt::single_term_opt
/// overloads (constrained by \ref opt::has_index_extent) should pass the
/// callable directly instead of wrapping it here — that keeps the cost
/// function's call site inlineable, whereas a value of this alias goes
/// through std::function's type-erased dispatch on every Index lookup.
using index_to_extent_t = std::function<std::size_t(Index const&)>;

/// Options that control behavior of \ref sequant::optimize.
struct OptimizeOptions {
  SEQUANT_DESIGNATED_INIT_ONLY;
  /// Objective function to minimize.
  ObjectiveFunction objective_function = ObjectiveFunction::DenseFLOPs;

  /// Whether to reorder summands so terms with shared intermediates appear
  /// closer to each other.
  ReorderSum reorder = ReorderSum::Reorder;

  /// Common-subexpression-elimination options. All disabled by default;
  /// enabling can reduce op counts at the cost of additional optimization time.
  CSEOptions CSE = {};

  /// Caller-supplied Index to extent provider. If empty, defaults to
  /// \c IndexBasis::extent() of the index's basis.
  index_to_extent_t idx_to_extent = {};

  /// Optional k-aware inner-composite extent for CSV/PNO tensor-of-tensor
  /// indices, used by the peak objectives' footprint accounting. For a group of
  /// \c k composites sharing a proto-index set, \c inner_pow(composite, k)
  /// should return the k-th power mean of the per-pair domain
  /// (\c (Sum_pairs d^k / nocc^N)^(1/k)), so that the product over the group
  /// times the outer \c nocc^N equals the true block-sparse volume
  /// \c Sum_pairs d^k. Required whenever the network has composite indices:
  /// leaving it empty does not fall back to \ref idx_to_extent (which would
  /// grossly mis-size multi-composite tensors and invert factorization
  /// choices, e.g. a 4-PAO integral) -- the sizing code throws instead. No
  /// default: pass an explicit no-op only for composite-free work.
  std::function<double(Index const&, std::size_t)> inner_pow = {};

  /// Batchability policy: bundles the per-index and per-leaf predicates
  /// that govern batched evaluation. All predicate fields default to empty (no
  /// batchable indices, no volatile leaves). The key sub-fields are:
  ///   - `is_batchable_contracted_index` / `is_batchable_external_index`: the
  ///     two role building blocks marking an Index as living in a batchable
  ///     space in the contracted / external role. The derived union
  ///     `is_batchable_index()` (= the eval cache's accept_aux) is the runtime
  ///     accept.
  ///   - `batch_target_size`: per-index slice size (an upper bound); a sliced
  ///     batchable index ix contributes min(extent, batch_target_size(ix)), a
  ///     conservative over-estimate of the realized tile-floored batch. Only
  ///     consulted by the batched objectives.
  ///   - `is_volatile_leaf`: marks a LEAF tensor as volatile (its value
  ///     changes between replays). Empty => no tensor is volatile => cost
  ///     weighting is disabled and volatile_weight is ignored. CC callers pass
  ///     label==volatile_label, the same classification the runtime eval cache
  ///     uses, so the optimizer's cost model and the cache agree.
  BatchPolicy batch_policy = {};

  /// Real-valued weight on the cost of each volatile contraction (re-evaluated
  /// on every replay of the network), while persistent (volatile-independent)
  /// contractions are counted once. Conceptually the expected number of
  /// replays. Default 1.0 (no change). Consulted whenever
  /// batch_policy.is_volatile_leaf is non-empty, by DenseFLOPs and by the peak
  /// objectives: it scales the per-contraction cost in all of them (see
  /// AdditiveModel and PeakModel/PeakBatchedModel's `cflops`). That cost is the
  /// primary mode for the time-first objectives (so volatile_weight materially
  /// changes which factorization DenseTimeSpace* picks) but only the tie-break
  /// among equal-peak schedules for the space-first ones.
  double volatile_weight = 1.0;

  /// Relative peak tolerance for the peak objectives' final selection: among
  /// the Pareto frontier of (peak, flops) trade-offs, pick the fewest-flops
  /// schedule whose peak is within (1 + peak_flops_tolerance) of the minimum.
  /// 0 = strict peak-min (flop tie-break only on exact peak ties). The default
  /// 0.10 trades up to a 10% peak increase for a (often much larger) flop
  /// reduction -- e.g. forming a persistent composite integral instead of
  /// recomputing a ladder term. Only consulted by the deprecated
  /// \c DenseSpaceTime. \c
  /// DenseSpaceTimeBatched's final selection is instead ceiling-gated by
  /// \ref BatchPolicy::peak_threshold.
  double peak_flops_tolerance = 0.10;

  /// Per-intermediate memory-footprint penalty added to the single-term
  /// optimization cost. For every binary contraction, the storage footprint of
  /// its RESULT intermediate (the product of the extents of the result's
  /// indices, i.e. its element count) is multiplied by this weight and added to
  /// the contraction cost. Unlike the FLOPs cost, this penalty is NOT scaled by
  /// \ref volatile_weight (peak footprint is a one-time materialization cost,
  /// not a per-replay one). 0 (default) disables the penalty, recovering the
  /// pure FLOPs/Size behavior.
  ///
  /// Rationale: the FLOPs cost is blind to the storage size of the
  /// intermediates it materializes, so it will happily pick an order (and thus
  /// expose, as a shareable subtree, a common subexpression) that carries a
  /// free large-space index -- e.g. a half-transformed DF integral that still
  /// carries a free projected-AO (PAO) index -- because forming it once is
  /// FLOPs-cheap. Such an intermediate can be enormous. A nonzero
  /// footprint_weight biases single-term optimization toward orders that defer
  /// or avoid materializing such large intermediates (e.g. transforming both
  /// large legs before exposing a shared subtree), trading a controlled amount
  /// of extra FLOPs for a lower peak footprint. Only consulted when
  /// objective_function == ObjectiveFunction::DenseFLOPs; the units are
  /// FLOPs-per-element, so a
  /// useful magnitude is on the order of the contracted-index extent that the
  /// offending intermediate would otherwise leave free.
  double footprint_weight = 0.0;

  /// Prices of data movement in every FLOP cost; see \ref RooflineParams. Not
  /// used by \c DenseSize.
  RooflineParams roofline = {};

  /// Optional out-channel: when non-null, optimize() records for each
  /// top-level summand's optimized ExprPtr its per-contraction-node
  /// sliced-sets (RPN / post-order, left-first, matching single_term_opt's
  /// Product construction). Consumed by binarize via BinarizationOptions to
  /// annotate eval nodes. Default null => no behavior change. Populated under
  /// either batched objective (\c DenseSpaceTimeBatched and \c
  /// DenseTimeSpaceBatched both thread it through as \c out_axes); every
  /// other objective leaves any pre-existing map entry for that summand
  /// untouched (it is simply never written).
  std::shared_ptr<std::unordered_map<sequant::Expr const*,
                                     container::vector<NodeBatchAnnotation>>>
      term_batch_axes = {};

  /// Prune disconnected (outer-product) subsets from the single-term
  /// contraction DP: a subset whose induced subgraph is disconnected under the
  /// "share a contractible (non-target) index" relation is an outer product the
  /// optimal tree never forms, so skipping it prunes search space without
  /// changing the result. \c true (default) prunes; \c false searches the full
  /// (unpruned) space and is exposed mainly for validation. (The environment
  /// variable \c SEQUANT_DISABLE_OUTER_PRODUCT_PRUNING force-disables pruning
  /// regardless of this flag.)
  bool prune_outer_products = true;

  /// Optional schedule pin (see opt/schedule_pin.hpp). When non-null, each
  /// summand is canonicalized, keyed, and rebuilt from the session's record
  /// for that key instead of being optimized (the single-term DP never runs);
  /// a summand with no record is left unoptimized and the miss is recorded in
  /// the session. Not owned.
  ///
  /// \warning Who calls \c PinSession::finish() (which throws on any miss,
  ///          duplicate or unused record):
  ///   - a top-level Sum: optimize_result calls it, and emits the summands in
  ///     document order, bypassing \ref reorder;
  ///   - a top-level Product, Tensor or Constant (per-summand callers): the
  ///     caller must call \c finish() once the whole root is done; otherwise
  ///     misses go unreported.
  ///
  /// \warning A session is single-use: it counts every record it hands out,
  ///          and once finished it refuses further use with an exception that
  ///          says so. Use a fresh PinSession per run, and reset this pointer
  ///          (and \ref recording) to null when the same OptimizeOptions
  ///          object is reused for another call.
  opt::schedule::PinSession* pinned = nullptr;

  /// Optional schedule recording (see opt/schedule_pin.hpp). When non-null,
  /// each summand is optimized on its canonicalized clone and its record is
  /// added to the session, keyed by the optimized summand's pointer. Not owned.
  opt::schedule::RecordSession* recording = nullptr;

  /// If set, all expressions passed to one call of optimize() are optimized
  /// jointly (see opt::GlobalOptimizationOptions); else each on its own.
  std::optional<opt::GlobalOptimizationOptions> global = {};

  /// Whether common factors are taken out of the terms of an optimized sum,
  /// keeping the order in which the terms are contracted (see opt::fuse). Sums
  /// that are factors of the input's terms are not searched.
  /// Ignored if global is set, which has GlobalOptimizationOptions::fuse.
  /// term_batch_axes, pinned and recording must be null.
  bool fuse = false;

  /// Whether a tensor belongs to the operator whose matrix elements the
  /// expressions are made of, such as the integrals and the Fock matrix of the
  /// Hamiltonian, rather than to the unknowns, such as the amplitudes. If set,
  /// factorize() and the factor moves of the global optimization prefer to take
  /// out factors that have none of these tensors, such that the sums left over
  /// collect them into intermediates that look like elements of the
  /// transformed Hamiltonian. This follows the factorization of D. A. Matthews
  /// and J. F. Stanton, J. Chem. Phys. 142, 064108 (2015),
  /// doi:10.1063/1.4907278, which credit the philosophy to the groups of
  /// R. J. Bartlett and H. F. Schaefer. It is a heuristic only: every factor
  /// can still be taken out. Is called from several threads at once. Empty: no
  /// preference
  std::function<bool(const Tensor&)> is_hamiltonian_tensor = {};
};

/// The cost knobs (\ref CostParams) that \p opts implies for the single-term
/// optimization
inline CostParams cost_params(OptimizeOptions const& opts) {
  CostParams cost;
  cost.is_volatile_leaf = opts.batch_policy.is_volatile_leaf;
  cost.volatile_weight = opts.volatile_weight;
  cost.footprint_weight = opts.footprint_weight;
  cost.peak_flops_tolerance = opts.peak_flops_tolerance;
  cost.roofline = opts.roofline;
  cost.accumulation_factor = opts.batch_policy.accumulation_factor;
  cost.hold = opts.batch_policy.hold;
  cost.infeasible_peak_slack = opts.batch_policy.infeasible_peak_slack;
  cost.infeasible_is_error = opts.batch_policy.infeasible_is_error;
  cost.peak_threshold = opts.batch_policy.peak_threshold;
  cost.prune_outer_products = opts.prune_outer_products;
  cost.batch_spectator_indices = opts.batch_policy.batch_spectator_indices;
  cost.is_batchable_contracted_index =
      opts.batch_policy.is_batchable_contracted_index;
  cost.is_batchable_external_index =
      opts.batch_policy.is_batchable_external_index;
  cost.batch_target_size = opts.batch_policy.batch_target_size;
  cost.inner_pow = opts.inner_pow;
  cost.batch_persistent_only = opts.batch_policy.persistent_only;
  return cost;
}

}  // namespace sequant

#endif  // SEQUANT_CORE_OPTIMIZE_OPTIONS_HPP
