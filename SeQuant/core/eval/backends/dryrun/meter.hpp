#ifndef SEQUANT_CORE_EVAL_BACKENDS_DRYRUN_METER_HPP
#define SEQUANT_CORE_EVAL_BACKENDS_DRYRUN_METER_HPP

#include <SeQuant/core/batch_policy.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/eval/backends/dryrun/eval_expr.hpp>
#include <SeQuant/core/eval/backends/dryrun/size_regime.hpp>
#include <SeQuant/core/eval/cache_manager.hpp>
#include <SeQuant/core/eval/disk_spill.hpp>
#include <SeQuant/core/eval/ordered_executor.hpp>
#include <SeQuant/core/eval/peak_monitor.hpp>
#include <SeQuant/core/eval/peak_profile.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/logger.hpp>
#include <SeQuant/core/optimize/single_term_detail.hpp>
#include <SeQuant/core/utility/aggregate.hpp>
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
  /// Minimum non-persistent repeats to cache an internal node (CSE rule); at
  /// least 1.
  std::size_t min_repeats = 1;
  /// `bool(EvalNodeDryRun const&)`: true if the node is intrinsically volatile
  /// (typically the amplitude leaves). Empty => nothing is volatile.
  std::function<bool(EvalNodeDryRun const&)> is_volatile;
};

namespace detail {

inline std::function<bool(EvalNodeDryRun const&)> default_is_volatile(
    CacheConfig const& cfg) {
  return cfg.is_volatile ? cfg.is_volatile
                         : std::function<bool(EvalNodeDryRun const&)>(
                               [](EvalNodeDryRun const&) { return false; });
}

}  // namespace detail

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

  auto is_volatile = detail::default_is_volatile(cfg);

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
};

using sequant::eval::compute_volatility;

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
///        for the metered cache, built via \c build_dryrun_cache with the
///        same defaulted \c is_volatile predicate threaded to
///        \c assemble_report.
/// \param trace optional sink for the eval trace; when non-null,
///        \c Logger::instance().eval.stream is redirected there for the
///        duration of the call (restored on exit, along with the elevated
///        \c eval.level and the installed \c eval.node_meta).
/// \param opts what to meter beyond the one evaluation (\c MeterOptions).
/// \return the assembled \c MeterReport (peak, persistent/volatile
///         FLOPs+time, build-vs-home fidelity), stamped with
///         \p policy.scheduler.
///
inline MeterReport meter(std::vector<EvalNodeDryRun> const& forest,
                         BatchPolicy const& policy, SizeRegime const& regime,
                         CacheConfig const& cfg, std::ostream* trace = nullptr,
                         MeterOptions const& opts = {}) {
  auto cm = std::make_shared<CostModel const>(regime);
  DryRunLeafEvaluator yield{cm};

  CacheConfig resolved_cfg = cfg;
  resolved_cfg.is_volatile = detail::default_is_volatile(cfg);
  auto const& is_volatile = resolved_cfg.is_volatile;

  auto cache = build_dryrun_cache(forest, resolved_cfg, regime);
  cache.set_recompute_tally_enabled(true);

  PeakMonitor mon;
  cache.set_peak_monitor(&mon);
  if (opts.disk) cache.set_disk_spill(opts.disk);

  // Backend array-ops for the dry-run backend: the batched executors build a
  // scatter destination / enumerate axis batches through this seam (the same
  // one the wet run uses), so the dry replay realizes the same scatter
  // footprint and batch count. Sourced from the shared CostModel -- no array in
  // the DAG is consulted. Must outlive the replay below (it is a local here).
  auto const dry_aops = make_dryrun_array_ops(cm);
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
  (void)sequant::evaluate_each<Trace::On>(forest, policy, yield, cache, {},
                                          sequant::make_no_scope_guard{});

  MeterReport report =
      assemble_report(cache, mon, rich, forest, is_volatile, policy.scheduler);
  if (opts.steady_iteration) {
    // persistent values stay; the volatile ones are built again
    cache.reset();
    mon.hwmark_bytes = 0;
    (void)sequant::evaluate_each<Trace::On>(forest, policy, yield, cache, {},
                                            sequant::make_no_scope_guard{});
    report.peak_bytes_steady = static_cast<double>(mon.hwmark_bytes);
  }
  if (opts.disk)
    report.disk_peak_bytes = static_cast<double>(opts.disk->peak_bytes_on_disk);
  return report;
}

}  // namespace sequant::eval::dryrun

#endif  // SEQUANT_CORE_EVAL_BACKENDS_DRYRUN_METER_HPP
