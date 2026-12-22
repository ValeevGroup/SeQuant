#ifndef SEQUANT_CORE_EVAL_BACKENDS_DRYRUN_METER_HPP
#define SEQUANT_CORE_EVAL_BACKENDS_DRYRUN_METER_HPP

#include <SeQuant/core/batch_policy.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/eval/backends/dryrun/eval_expr.hpp>
#include <SeQuant/core/eval/backends/dryrun/size_regime.hpp>
#include <SeQuant/core/eval/cache_manager.hpp>
#include <SeQuant/core/eval/disk_spill.hpp>
#include <SeQuant/core/eval/hold_candidates.hpp>
#include <SeQuant/core/eval/op_counts.hpp>
#include <SeQuant/core/eval/ordered_executor.hpp>
#include <SeQuant/core/eval/peak_monitor.hpp>
#include <SeQuant/core/eval/peak_profile.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/logger.hpp>
#include <SeQuant/core/optimize/single_term_detail.hpp>
#include <SeQuant/core/utility/aggregate.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/string.hpp>

#include <algorithm>
#include <cstddef>
#include <functional>
#include <memory>
#include <optional>
#include <ostream>
#include <ranges>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace sequant::eval::dryrun {

/// Configuration for a faithful (gated) dry-run cache: the same footprint gate
/// and cross-occurrence batch-variant veto the real batched eval loop applies,
/// so a batch-variant giant (a `mu~`/`K`-carrying DF intermediate) is not
/// cached whole but recomputed sliced under each consumer's batch trigger.
///
/// The element types mirror the gated \c sequant::cache_manager overload
/// (\c cache_manager.hpp): \c is_volatile is invoked on every \c TreeNode
/// (deduced as \c EvalNodeDryRun for the dry-run backend).
///
/// This struct lives here (rather than only in the test) because \c meter()
/// and MPQC's dry-run entry point consume it.
struct CacheConfig {
  SEQUANT_DESIGNATED_INIT_ONLY;
  /// Footprint gate (bytes): a node whose result footprint exceeds this is not
  /// cached. 0 (default) disables the gate.
  double max_footprint = 0.;
  /// Minimum non-persistent repeats to cache an internal node (CSE rule).
  std::size_t min_repeats = 1;
  /// `bool(EvalNodeDryRun const&)`: true if the node is intrinsically volatile
  /// (typically the amplitude leaves). Empty => nothing is volatile.
  std::function<bool(EvalNodeDryRun const&)> is_volatile;
};

/// Builds a gated dry-run cache from an eval-node range, a \p cfg, and a
/// \p regime that supplies the moment-aware node-size model used for the
/// footprint gate.
///
/// The footprint functor sizes a node's result (its \c canon_indices()) with
/// the same moment-aware counter the DryRun \c Result uses
/// (\c memsize_counter over \c regime.idx_to_extent()/inner_pow_fn()), scaled
/// to bytes, so the gate compares like-for-like against \c cfg.max_footprint.
///
/// Unlike the simple \c cache_manager(nodes) factory the ad-hoc dry-run test
/// sites use, this routes through the gated overload so free-batchable-axis
/// giants are vetoed (matching the real run). The returned cache is used across
/// the whole forest without a per-summand reset (matching a real solve's
/// whole-iteration cache scope; the replay relies on the lifetime mask to
/// release each value after its last cross-term use, so cross-summand-shared
/// values are reused, not rebuilt).
///
/// \param nodes the evaluation forest (a range of \c EvalNodeDryRun).
/// \param cfg   footprint/repeat/volatility/batchability configuration.
/// \param regime the size regime supplying extents and CSV moment tables.
/// \return a \c CacheManager over \c EvalNodeDryRun.
/// \note The cache's keys point into \p nodes, so an lvalue forest must
///       outlive it; a temporary one is held by the cache (\c
///       sequant::cache_manager()).
template <typename NodeRange>
auto build_dryrun_cache(NodeRange&& nodes, CacheConfig const& cfg,
                        SizeRegime const& regime) {
  auto memsize = sequant::opt::detail::memsize_counter(regime.idx_to_extent(),
                                                       regime.inner_pow_fn());

  // Footprint (bytes) of a node's result: canon_indices() fed to the
  // moment-aware counter (as the counter's `result` slot; the empty lhs/rhs
  // contribute nothing) times 8 bytes/element. Same arithmetic as the DryRun
  // Result::size_in_bytes(), so the gate is faithful.
  auto footprint_of =
      [memsize = std::move(memsize)](EvalNodeDryRun const& n) -> double {
    std::vector<Index> const result(n->canon_indices().begin(),
                                    n->canon_indices().end());
    return memsize(std::vector<Index>{}, std::vector<Index>{}, result) * 8.0;
  };

  // Default the volatility predicate so the gated factory never invokes an
  // empty std::function (nothing volatile leaves that gate inert, matching the
  // factory's own default).
  std::function<bool(EvalNodeDryRun const&)> is_volatile =
      cfg.is_volatile ? cfg.is_volatile
                      : std::function<bool(EvalNodeDryRun const&)>(
                            [](EvalNodeDryRun const&) { return false; });

  // Note: the gated sequant::cache_manager() overload below stamps the
  // cross-occurrence lifetime mask on `nodes` itself before its DAG walk /
  // veto (cache_manager.hpp), so this call site does not need to do so.
  return sequant::cache_manager(std::forward<NodeRange>(nodes),
                                std::move(is_volatile), cfg.min_repeats,
                                std::move(footprint_of), cfg.max_footprint);
}

///
/// \brief One value's build-vs-home fidelity witness for a \c MeterReport
/// (see \c assemble_report): how many times a distinct value was built (over
/// its whole recompute tally) versus where it is homed and where it is used,
/// read off the matching \c RichSchedule::ValueCell (looked up by hash).
///
struct HomeFidelity {
  std::string label;       ///< value signature "idx:hash" (idx disambiguates a
                           ///< 64-bit hash collision between distinct nodes)
  std::size_t hash = 0;    ///< the value's EvalExpr::hash_value()
  std::size_t builds = 0;  ///< total builds across slices (recompute-aware)
  std::string home;        ///< dag-scope of home_modes ("" == root {} -- a
                           ///< whole-nest invariant)
  std::string uses;        ///< dag-scope list of the value's occurrences
};

///
/// \brief Summary of one metered dry-run (or wet) replay: the hierarchy-wide
/// peak (from a wired \c PeakMonitor), the persistent/volatile FLOPs and
/// CostModel exec-time split (rolled up from a \c CacheManager's recompute
/// tally, classified by \c compute_volatility), the total build count, and
/// the per-value build-vs-home fidelity list (see \c HomeFidelity).
///
struct MeterReport {
  double peak_bytes = 0;         ///< PeakMonitor high-water (dense on dry
                                 ///< run / sparse on wet run)
  std::size_t peak_op_hash = 0;  ///< location (op hash) of the peak

  double flops_persistent = 0, flops_volatile = 0;  ///< dense model; dry-only
  double cost_persistent = 0, cost_volatile = 0;  ///< CostModel exec; dry-only

  std::size_t builds_total = 0;

  /// High-water of a second evaluation over the same cache, after
  /// \c CacheManager::reset(): what an iteration costs once the persistent
  /// values exist. Set only if \c MeterOptions::steady_iteration asked for it;
  /// every other field describes the first evaluation alone.
  std::optional<double> peak_bytes_steady;
  /// High-water of the values charged as kept on disk (\c DiskSpill), over
  /// the evaluations metered; zero without \c MeterOptions::disk.
  double disk_peak_bytes = 0;
  /// The copies the evaluation makes to give a value an array of its own
  /// (eval::detail::PricedCopies): of the first evaluation, and of the
  /// second if \c MeterOptions::steady_iteration asked for it
  eval::detail::PricedCopies copies_first;
  std::optional<eval::detail::PricedCopies> copies_steady;
  /// With MeterOptions::hold_candidates: the flops and cost of the second
  /// (steady) evaluation, and the hold candidates of the forest with the
  /// builds of both evaluations attributed to them (eval::hold_candidates)
  double flops_steady = 0, cost_steady = 0;
  std::optional<eval::HoldCandidates> hold_candidates;

  std::vector<HomeFidelity> home_fidelity;  ///< sorted: builds desc

  BatchScheduler scheduler =
      BatchScheduler::forest_descent;  ///< which executor this report
                                       ///< describes
};

/// What \c meter measures beyond one evaluation of the forest.
struct MeterOptions {
  /// Also meter a second evaluation over the same cache, reset in between
  /// (\c MeterReport::peak_bytes_steady).
  bool steady_iteration = false;
  /// If set, large idle values of an ordered schedule are charged as kept on
  /// disk (see \c DiskSpill): they leave the peaks reported and are counted
  /// in \c MeterReport::disk_peak_bytes. The accounting is left in the
  /// object.
  DiskSpill* disk = nullptr;
  /// Machine parameters of the \c CostModel's exec-cost roofline; the default
  /// (no machine balance) prices every op by its flops. Pass the optimizer's
  /// \c RooflineParams so a replay of a DP-chosen tree prices each op the way
  /// the DP did.
  RooflineParams roofline = {};
  /// what a backend's leaf server holds beside a leaf while it serves it
  /// (see DryRunLeafEvaluator::fetch_transient); none if empty
  std::function<std::size_t(EvalNodeDryRun const&, std::size_t)>
      leaf_fetch_transient;
  /// With \c disk: before the first evaluation the modeled size of every
  /// value is entered into \c disk->measured_bytes (where none is), and
  /// the dry-run array ops make an on-disk zero destination, so a value
  /// the schedule keeps on disk and assembles by scattering is assembled
  /// there in the first evaluation already -- what a backend that seeds
  /// its DiskSpill with the plan's sizes does. Off: as before.
  bool assemble_on_disk_from_plan = false;
  /// Fill MeterReport::hold_candidates and the steady totals; needs
  /// steady_iteration.
  bool hold_candidates = false;
  /// If set, the switch and counts of the ordered executor's half builds of
  /// values that are their own time-reversal image (see
  /// \c SelfImageHalving), installed on the metered cache: the replay
  /// prices the half builds the wet run makes. The counts are left in the
  /// object.
  SelfImageHalving* self_image_halving = nullptr;
};

///
/// \brief Bottom-up memoized volatility over an evaluation \p forest: a node
/// is volatile iff \p is_volatile flags it directly, or (for an internal
/// node) either child is volatile -- the same rule the gated
/// \c sequant::cache_manager factory applies while building its NV/V
/// frontier (see cache_manager.hpp's DAG walk). Keyed by
/// \c TreeNode::hash_value() (rather than the node identity itself) so a
/// caller can classify a \c CacheManager::recompute_tally() entry -- keyed by
/// the same node identity but not necessarily the same node object -- by its
/// hash.
///
/// \param forest the evaluation forest (a range of eval nodes).
/// \param is_volatile `bool(TreeNode const&)`: true if the node is
///        intrinsically volatile. Only its value on leaves matters in
///        practice (volatility propagates up), but it is consulted on every
///        node, matching \c cache_manager's gated factory.
/// \return a map from \c hash_value() to whether that value is volatile.
///
template <class Forest, class IsVolatile>
std::unordered_map<std::size_t, bool> compute_volatility(
    Forest const& forest, IsVolatile const& is_volatile) {
  using Node = std::ranges::range_value_t<Forest>;

  std::unordered_map<std::size_t, bool> volatile_of;

  // Iterative bottom-up walk (explicit frame stack), not recursion: this
  // classifier runs on the ordered arm of assemble_report too, where an
  // equation's residual/energy is a single in-place Sum tree whose left spine
  // is as deep as the number of terms -- thousands for a large equation -- so a
  // recursive descent would overflow the call stack while merely assembling
  // the report. The walk order matches the recursive form: a frame is pushed,
  // its left child resolved, then its right, then the node itself is
  // classified and memoized.
  struct Frame {
    Node const* n = nullptr;
    int stage = 0;  //!< 0: resolve left, 1: resolve right, 2: classify
    bool vl = false;
    bool vr = false;
  };
  std::vector<Frame> stack;
  bool last_v = false;  //!< volatility of the most recently resolved node

  // Resolve \p n: answer straight away if it is memoized or a leaf, else push
  // a frame for it.
  auto const resolve = [&](Node const& n) {
    if (auto it = volatile_of.find(n->hash_value()); it != volatile_of.end()) {
      last_v = it->second;
      return;
    }
    if (n.leaf()) {
      bool const v = is_volatile(n);
      volatile_of.emplace(n->hash_value(), v);
      last_v = v;
      return;
    }
    stack.push_back(Frame{.n = &n});
  };

  for (auto const& tree : forest) {
    resolve(tree);
    while (!stack.empty()) {
      std::size_t const top = stack.size() - 1;
      int const stage = stack[top].stage++;
      Node const& n = *stack[top].n;
      if (stage == 0) {
        resolve(n.left());
        continue;
      }
      if (stage == 1) {
        stack[top].vl = last_v;
        resolve(n.right());
        continue;
      }
      stack[top].vr = last_v;
      bool const v = is_volatile(n) || stack[top].vl || stack[top].vr;
      volatile_of.emplace(n->hash_value(), v);
      last_v = v;
      stack.pop_back();
    }
  }
  return volatile_of;
}

///
/// \brief Assemble a \c MeterReport from a metered replay: a walked
/// \p cache (its \c recompute_tally() populated by \c CacheManager::
/// tally_build over the replay), the hierarchy-wide \p mon (\c PeakMonitor),
/// the \p rich linearized schedule (\c compute_dag_boulevard over the same
/// \p forest, supplying each value's home/use dag-scope), and \p is_volatile
/// (fed to \c compute_volatility to classify each distinct value).
///
/// Per distinct value (one \c cache.recompute_tally() entry): \c builds is
/// the sum, over its slices, of each slice's build count; \c node_flops /
/// \c node_exec are the sum, over its slices, of build-count times that
/// slice's actual (flops, exec). The value is classified persistent/volatile
/// by \c compute_volatility's verdict for its hash and folded into the
/// matching \c MeterReport::flops_*/cost_* accumulator. Its \c HomeFidelity
/// entry's \c home/uses are read off the \p rich cell sharing its hash (empty
/// if the value has no matching cell, e.g. a leaf never realized as its own
/// distinct product build).
///
/// \param cache the (root) cache whose \c recompute_tally() was populated by
///        a \c Trace::On metered replay.
/// \param mon the \c PeakMonitor wired onto \p cache's scope chain during the
///        replay.
/// \param rich the linearized schedule (\c compute_dag_boulevard) over the
///        same forest the replay walked.
/// \param forest the evaluation forest (fed to \c compute_volatility).
/// \param is_volatile `bool(TreeNode const&)`: intrinsic volatility
///        predicate, as for \c compute_volatility.
/// \param scheduler which executor this report describes (stashed verbatim
///        into \c MeterReport::scheduler).
/// \return the assembled \c MeterReport.
///
template <class Cache, class Forest, class IsVolatile>
MeterReport assemble_report(Cache const& cache, PeakMonitor const& mon,
                            RichSchedule const& rich, Forest const& forest,
                            IsVolatile const& is_volatile,
                            BatchScheduler scheduler) {
  MeterReport report;
  report.scheduler = scheduler;
  report.peak_bytes = static_cast<double>(mon.hwmark_bytes);
  report.peak_op_hash = mon.peak.op_hash;

  auto const volatility = compute_volatility(forest, is_volatile);

  // hash -> ValueCell* lookup, mirroring make_node_meta's map build
  // (ordered_executor.hpp): rich.cells is a flat vector, not keyed by hash.
  std::unordered_map<std::size_t, ValueCell const*> cell_by_hash;
  cell_by_hash.reserve(rich.cells.size());
  for (auto const& cell : rich.cells) cell_by_hash.emplace(cell.hash, &cell);

  std::size_t idx = 0;
  for (auto const& [node, tally] : cache.recompute_tally()) {
    std::size_t builds = 0;
    double node_flops = 0.0, node_exec = 0.0;
    for (auto const& [sig, rec] : tally.slices) {
      builds += rec.count;
      node_flops += static_cast<double>(rec.count) * rec.flops;
      node_exec += static_cast<double>(rec.count) * rec.exec;
    }
    report.builds_total += builds;

    std::size_t const hash = node->hash_value();
    bool const is_vol = [&] {
      auto it = volatility.find(hash);
      return it != volatility.end() && it->second;
    }();

    if (is_vol) {
      report.flops_volatile += node_flops;
      report.cost_volatile += node_exec;
    } else {
      report.flops_persistent += node_flops;
      report.cost_persistent += node_exec;
    }

    HomeFidelity hf;
    hf.label = std::to_string(idx++) + ":" + std::to_string(hash);
    hf.hash = hash;
    hf.builds = builds;
    if (auto it = cell_by_hash.find(hash); it != cell_by_hash.end()) {
      auto const* cell = it->second;
      hf.home = eval::detail::dag_scope(cell->home_modes);
      container::svector<Index> uses_modes;
      for (auto const& occ : cell->occurrences)
        for (auto const& [mode, range] : occ.ectx) uses_modes.push_back(mode);
      hf.uses = eval::detail::dag_scope(uses_modes);
    }
    report.home_fidelity.push_back(std::move(hf));
  }

  std::sort(report.home_fidelity.begin(), report.home_fidelity.end(),
            [](HomeFidelity const& a, HomeFidelity const& b) {
              return a.builds > b.builds;
            });

  return report;
}

///
/// \brief Runs the policy-selected executor (forest descent or ordered, per
/// \p policy.scheduler) over \p forest through the
/// DryRun sizing backend, metering the replay with a fresh, \c PeakMonitor
/// -wired, build-tallying cache, and returns the assembled \c MeterReport.
///
/// Mirrors MPQC's wet dispatch: this drives the per-root driver entry
/// (\c sequant::evaluate_each(Nodes const&, BatchPolicy const&, F,
/// CacheManager&, mode_order, ScopeGuardFactory), \c ordered_executor.hpp)
/// -- both executors are selected by the same \c policy.scheduler, not
/// independently maintained code paths -- so the metered replay is the run
/// \p policy describes, not a hand-rolled proxy of it. The roots of
/// \p forest are not summed: they may be the results of different equations
/// (residuals of different shapes, a scalar), which a real solve keeps
/// apart -- and holds all at once, which is how they are metered: a finished
/// root counts toward the peak of every later one, and all of them at the
/// end of each evaluation. Non-throwing wrapper (if desired) is the
/// caller's responsibility; an exception from the replay propagates out of
/// this call, but the RAII logger-state guard still restores
/// \c Logger::instance().eval on the way out.
///
/// \param forest the evaluation forest (a range of \c EvalNodeDryRun).
/// \param policy the batch policy driving the coexistence entry -- in
///        particular \c scheduler (executor selection) and
///        \c batch_target_size (the batch-partition source; also the source
///        of the \c block_of function this call builds its own \c rich
///        schedule with, for \c assemble_report -- the coexistence entry
///        builds an independent, internal \c RichSchedule of its own from
///        the same \p policy.batch_target_size to drive the executor).
/// \param regime the size regime supplying the DryRun \c CostModel.
/// \param cfg cache configuration (footprint gate, min repeats, volatility)
///        for the metered cache, built exactly as \c build_dryrun_cache does
///        (same footprint arithmetic, same is_volatile default) -- not via
///        that builder directly, since its is_volatile default (substituted
///        for an empty \c cfg.is_volatile) is internal to it and would
///        otherwise be invisible to \c assemble_report below, which also
///        needs a callable predicate (an empty \c cfg.is_volatile passed to
///        it directly throws \c std::bad_function_call from
///        \c compute_volatility). The same locally-defaulted predicate is
///        used for both.
/// \param trace optional sink for the eval trace; when non-null,
///        \c Logger::instance().eval.stream is redirected there for the
///        duration of the call (restored on exit, along with the elevated
///        \c eval.level and the installed \c eval.node_meta).
/// \param opts what to meter beyond the one evaluation, and the roofline
///        the \c CostModel prices each op by (\c MeterOptions).
/// \return the assembled \c MeterReport (peak, persistent/volatile
///         FLOPs+time, build-vs-home fidelity), stamped with
///         \p policy.scheduler.
///
inline MeterReport meter(std::vector<EvalNodeDryRun> const& forest,
                         BatchPolicy const& policy, SizeRegime const& regime,
                         CacheConfig const& cfg, std::ostream* trace = nullptr,
                         MeterOptions const& opts = {}) {
  if (opts.hold_candidates && !opts.steady_iteration)
    throw Exception(
        "meter: MeterOptions::hold_candidates needs steady_iteration");
  auto cm = std::make_shared<CostModel const>(regime, opts.roofline);
  DryRunLeafEvaluator yield{cm, opts.leaf_fetch_transient};

  // Default is_volatile the same way build_dryrun_cache does (an empty
  // cfg.is_volatile means nothing is volatile) -- but keep the defaulted
  // function local rather than routing through that builder, so the exact
  // same predicate can also be threaded to assemble_report below.
  std::function<bool(EvalNodeDryRun const&)> const is_volatile =
      cfg.is_volatile ? cfg.is_volatile
                      : std::function<bool(EvalNodeDryRun const&)>(
                            [](EvalNodeDryRun const&) { return false; });

  // Footprint (bytes) of a node's result, identical to build_dryrun_cache's
  // footprint_of (above): the moment-aware memsize counter over
  // canon_indices(), scaled to bytes, so cfg.max_footprint gates like-for-like.
  auto memsize = sequant::opt::detail::memsize_counter(regime.idx_to_extent(),
                                                       regime.inner_pow_fn());
  auto footprint_of =
      [memsize = std::move(memsize)](EvalNodeDryRun const& n) -> double {
    std::vector<Index> const result(n->canon_indices().begin(),
                                    n->canon_indices().end());
    return memsize(std::vector<Index>{}, std::vector<Index>{}, result) * 8.0;
  };

  auto cache =
      sequant::cache_manager(forest, is_volatile, cfg.min_repeats,
                             std::move(footprint_of), cfg.max_footprint);
  cache.set_recompute_tally_enabled(true);

  PeakMonitor mon;
  cache.set_peak_monitor(&mon);
  if (opts.disk) cache.set_disk_spill(opts.disk);
  if (opts.self_image_halving)
    cache.set_self_image_halving(opts.self_image_halving);

  // Backend array-ops for the dry-run backend: the batched executors build a
  // scatter destination / enumerate axis batches through this seam (the same
  // one the wet run uses), so the dry replay realizes the same scatter
  // footprint and batch count. Sourced from the shared CostModel -- no array in
  // the DAG is consulted. Must outlive the replay below (it is a local here).
  bool const zeros_on_disk = opts.disk && opts.assemble_on_disk_from_plan;
  auto const dry_aops = make_dryrun_array_ops(cm, zeros_on_disk);
  cache.set_array_ops(&dry_aops);

  // The same block_of source the driver entry itself derives from
  // policy.batch_target_size (ordered_executor.hpp's evaluate(Nodes const&,
  // BatchPolicy const&, ...)) -- an empty batch_target_size means "no
  // batching", guarded identically so compute_dag_boulevard never invokes an
  // empty std::function.
  std::function<std::size_t(Index const&)> const block_of =
      policy.batch_target_size
          ? policy.batch_target_size
          : std::function<std::size_t(Index const&)>(
                [](Index const&) -> std::size_t { return 1; });
  RichSchedule const rich = compute_dag_boulevard(forest, *cm, block_of);
  if (zeros_on_disk)
    for (auto const& cell : rich.cells)
      opts.disk->measured_bytes.try_emplace(
          cell.hash, cm->memsize(container::svector<Index>(
                         cell.carried.begin(), cell.carried.end())));

  // RAII save/restore of every Logger::eval field this call touches, so an
  // exception from the replay below still leaves the process-wide Singleton
  // exactly as this call found it.
  auto& logger = Logger::instance();
  struct LoggerStateGuard {
    Logger& l;
    std::size_t prev_level;
    std::ostream* prev_stream;
    std::function<std::string(std::size_t)> prev_node_meta;
    ~LoggerStateGuard() {
      l.eval.level = prev_level;
      l.eval.stream = prev_stream;
      l.eval.node_meta = std::move(prev_node_meta);
    }
  } guard{logger, logger.eval.level, logger.eval.stream, logger.eval.node_meta};

  // Ensure printing() so DryRunOps::prod records flops/exec (feeding
  // cache.tally_build) and note_working_set() actually observes the
  // PeakMonitor -- without raising the level any higher than a caller who
  // already wants a louder trace.
  logger.eval.level = std::max<std::size_t>(logger.eval.level, 1);
  if (trace) logger.eval.stream = trace;
  logger.eval.node_meta = make_node_meta(rich);

  // Forest descent (BatchScheduler::forest_descent) needs the same batched
  // custom evaluator MPQC's wet forest path installs (cck.ipp's `else`
  // branch, `cache.set_custom_evaluator(sequant::make_evaluator(ctx.
  // batch_policy, yielder, make_scope_guard))`): without it, plain
  // sequant::evaluate(Nodes const&, ...) ignores every node_slice_mask()
  // stamp and runs an unbatched, no-schedule single pass -- an infidelity
  // vs. the wet run this meter is supposed to mirror. Installed on the
  // forest path only: evaluate_impl consults cache.custom_evaluator() on
  // every non-leaf node, so installing it unconditionally would fire on the
  // ordered path's own evaluate_impl calls too. Ordered
  // (evaluate_ordered_schedule) drives its own executor via the driver entry
  // (sequant::evaluate_each(forest, policy, ...) below, which dispatches on
  // policy.scheduler) -- installing the forest custom evaluator for ordered
  // would silently reroute its builds through the forest evaluator instead
  // of run_ordered_contracted_block, diverging from what the wet ordered run
  // (which installs no custom evaluator) actually does.
  // Trace::On explicitly, matching the evaluate<Trace::On> right below: the
  // evaluator's nested per-batch/per-member re-entries carry their trace level
  // in the closure's type (make_batched_custom_evaluator's \tparam EvalTrace),
  // and note_working_set() -- the call that feeds `mon`, hence
  // MeterReport::peak_bytes -- is compile-time gated on it. Left at
  // Trace::Default this would (a) report a peak blind to every batched-inner
  // scratch in any build without SEQUANT_EVAL_TRACE (mpqc's, i.e. the
  // production dry-run predictor: measured 458x low on the C60 fixture) and
  // (b) make meter() itself ODR-divergent between a TU that defines
  // SEQUANT_EVAL_TRACE and one that does not.
  if (policy.scheduler == BatchScheduler::forest_descent)
    cache.set_custom_evaluator(sequant::make_evaluator<Trace::On>(
        policy, yield, sequant::make_no_scope_guard{}));

  // The roots are evaluated but not summed: they are the results of
  // different equations, of different shapes.
  eval::detail::priced_copies() = {};
  (void)sequant::evaluate_each<Trace::On>(forest, policy, yield, cache, {},
                                          sequant::make_no_scope_guard{});

  MeterReport report =
      assemble_report(cache, mon, rich, forest, is_volatile, policy.scheduler);
  report.copies_first = eval::detail::priced_copies();
  // the builds of the first evaluation by value, and the values it keeps
  // for the next (hold candidates)
  std::unordered_map<std::size_t, eval::BuildTotals> first_totals;
  eval::SliceCounts first_counts;
  std::unordered_set<std::size_t> kept;
  if (opts.hold_candidates) {
    first_totals = eval::build_totals(cache.recompute_tally());
    first_counts = eval::slice_counts(cache.recompute_tally());
    kept = eval::kept_values(cache);
  }
  if (opts.steady_iteration) {
    // persistent values stay; the volatile ones are built again
    cache.reset();
    mon.hwmark_bytes = 0;
    eval::detail::priced_copies() = {};
    (void)sequant::evaluate_each<Trace::On>(forest, policy, yield, cache, {},
                                            sequant::make_no_scope_guard{});
    report.peak_bytes_steady = static_cast<double>(mon.hwmark_bytes);
    report.copies_steady = eval::detail::priced_copies();
  }
  if (opts.hold_candidates) {
    auto const steady_totals =
        eval::build_totals(cache.recompute_tally(), &first_counts);
    for (auto const& [hash, t] : steady_totals) {
      report.flops_steady += t.flops;
      report.cost_steady += t.exec;
    }
    report.hold_candidates = eval::hold_candidates(
        forest, compute_volatility(forest, is_volatile), kept, first_totals,
        steady_totals, [&cm](EvalNodeDryRun const& n) {
          container::svector<Index> const ix(n->canon_indices().begin(),
                                             n->canon_indices().end());
          double const bytes = static_cast<double>(cm->memsize(ix));
          return std::pair<double, double>{bytes,
                                           bytes / cm->bytes_per_element(ix)};
        });
  }
  if (opts.disk)
    report.disk_peak_bytes = static_cast<double>(opts.disk->peak_bytes_on_disk);
  return report;
}

}  // namespace sequant::eval::dryrun

#endif  // SEQUANT_CORE_EVAL_BACKENDS_DRYRUN_METER_HPP
