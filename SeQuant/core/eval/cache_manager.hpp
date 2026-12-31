#ifndef SEQUANT_EVAL_CACHE_MANAGER_HPP
#define SEQUANT_EVAL_CACHE_MANAGER_HPP

#include <SeQuant/core/asy_cost.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/eval/backend_array_ops.hpp>
#include <SeQuant/core/eval/dag_scope.hpp>
#include <SeQuant/core/eval/disk_spill.hpp>
#include <SeQuant/core/eval/eval_node.hpp>
#include <SeQuant/core/eval/eval_node_compare.hpp>
#include <SeQuant/core/eval/fwd.hpp>
#include <SeQuant/core/eval/lifetime_mask.hpp>
#include <SeQuant/core/eval/op_counts.hpp>
#include <SeQuant/core/eval/peak_monitor.hpp>
#include <SeQuant/core/eval/result.hpp>
#include <SeQuant/core/eval/value_id.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/macros.hpp>

#include <range/v3/algorithm/for_each.hpp>
#include <range/v3/view/filter.hpp>
#include <range/v3/view/map.hpp>
#include <range/v3/view/transform.hpp>

#include <algorithm>
#include <any>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <ostream>
#include <ranges>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <type_traits>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace sequant::eval {

/// \brief A store of values held outside a \c CacheManager hierarchy's own
///        entries that the peak metering must still see -- in practice the
///        ordered executor's \c CellRegistry.
///
/// One object describes the store from all three angles the metering needs,
/// so they cannot disagree: how many bytes it holds, which values those are,
/// and whether it holds a given buffer. A hierarchy is told about the store
/// with \c CacheManager::set_external_store on its chain-root cache.
struct ExternalStore {
  /// \return the bytes the store holds that no scope cache already counts.
  std::function<std::size_t()> bytes;

  /// Calls \c emit(hash, bytes) once per value \c bytes() counts.
  std::function<void(
      std::function<void(std::size_t hash, std::size_t bytes)> const& emit)>
      for_each;

  /// \return whether the store physically holds \p value (pointer identity),
  ///         i.e. whether \p value's bytes are among those \c bytes() counts
  ///         (or a scope cache's).
  std::function<bool(ResultPtr const& value)> holds;
};

// Forward declaration only: CellReadResolver (cell_registry.hpp) is a plain,
// non-template type, so CacheManager only needs a non-owning pointer to it;
// cell_registry.hpp includes this header, not the reverse.
class CellReadResolver;

/// \brief diagnostic (analysis-only, off by default): a global monotonic
///        "access clock" stamped on every genuine cache read, plus a
///        per-value (keyed by canonical node hash) record of the last clock at
///        which that value was read.
///
/// Home (root-homed) cache entries are pinned (life_c == SIZE_MAX), so their
/// lifetime counter never drains and cannot be used to infer their genuine last
/// use. This clock records the real thing: \c CacheManager::access_at (the
/// only genuine consumer-read path -- the store-return
/// \c entry::access() bypasses it) calls \c tick() and stamps the read value's
/// hash into \c last_access_map on every hit when \c enabled(). The record is a
/// global map keyed by node hash (not a per-entry field) deliberately: a
/// batch-loop tier-B value lives on a per-block scratch cache that is destroyed
/// at block close, so a per-entry field would be lost; the global map keeps the
/// value's final last-read clock across the whole run regardless of which
/// (root or transient scratch) scope held it. Reset by the harness before a
/// measured run. Single-threaded dry-run only. When \c enabled() is false every
/// stamp site is a no-op and the eval path is left untouched.
struct AccessClock {
  /// One-shot env gate (SEQUANT_UT_ACCESS_CLOCK). Read once; when unset every
  /// stamp site below is inert.
  static bool enabled() noexcept {
    static bool const on = std::getenv("SEQUANT_UT_ACCESS_CLOCK") != nullptr;
    return on;
  }
  static std::size_t& counter() noexcept {
    static std::size_t c = 0;
    return c;
  }
  /// hash -> final (max) clock at which a value with that hash was read.
  static std::unordered_map<std::size_t, std::size_t>&
  last_access_map() noexcept {
    static std::unordered_map<std::size_t, std::size_t> m;
    return m;
  }
  /// Advance and return the clock (one genuine read == one tick).
  static std::size_t tick() noexcept { return ++counter(); }
  /// Current clock value without advancing (used to timestamp the peak).
  static std::size_t now() noexcept { return counter(); }
  /// Record a genuine read of the value with hash @p h at a fresh clock tick.
  static void stamp(std::size_t h) noexcept {
    if (!enabled()) return;
    last_access_map()[h] = tick();
  }
  /// Clear the clock and the per-value record before a measured run.
  static void reset() noexcept {
    counter() = 0;
    last_access_map().clear();
  }
};

/// \brief diagnostic (analysis-only, off by default): counts and times every
///        `cache_map_.find(key)` performed by CacheManager. Each such find runs
///        TreeNodeEqualityComparator on any bucket match -- a recursive
///        structural compare of the whole subtree (memoized-hash O(1) per node
///        + linear bliss ConstGraphCmp on the connectivity graph, recursed into
///        left/right). This meter isolates the aggregate wall time that lookup
///        costs, so a schedule that issues more read-from-home lookups
///        (ordered) can be compared against one that inlines (forest). Env gate
///        SEQUANT_UT_LOOKUP_METER; when unset every site is a no-op passthrough
///        and the eval path is left untouched. Single-threaded runs only.
struct LookupMeter {
  static bool enabled() noexcept {
    static bool const on = std::getenv("SEQUANT_UT_LOOKUP_METER") != nullptr;
    return on;
  }
  static std::size_t& calls() noexcept {
    static std::size_t c = 0;
    return c;
  }
  static std::uint64_t& nanos() noexcept {
    static std::uint64_t n = 0;
    return n;
  }
  /// Time only the find() call in @p f (a nullary functor returning the
  /// iterator); accumulate count + elapsed ns; return f()'s result. Works for
  /// const and non-const maps alike (return type is deduced).
  template <typename F>
  static auto timed(F&& f) {
    if (!enabled()) return f();
    auto const t0 = std::chrono::steady_clock::now();
    auto r = f();
    auto const t1 = std::chrono::steady_clock::now();
    ++calls();
    nanos() += static_cast<std::uint64_t>(
        std::chrono::duration_cast<std::chrono::nanoseconds>(t1 - t0).count());
    return r;
  }
  static void reset() noexcept {
    calls() = 0;
    nanos() = 0;
  }
  /// Prints the accumulated totals to stderr at program teardown when enabled.
  struct Reporter {
    ~Reporter() {
      if (!enabled()) return;
      std::fprintf(stderr,
                   "[lookup-meter] cache_map_.find calls=%zu total_ms=%.3f "
                   "mean_ns=%.1f\n",
                   calls(), static_cast<double>(nanos()) / 1e6,
                   calls() ? static_cast<double>(nanos()) / calls() : 0.0);
    }
  };
  inline static Reporter reporter_{};
};

/// \brief diagnostic (analysis-only, off by default): scoped wall-clock timer
///        that accumulates elapsed time into named buckets, for locating where
///        the (single-threaded) ordered-executor driver spends time. Times are
///        inclusive (a region's time includes any nested regions and any TA
///        dispatch inside it), so compare siblings and drill into the hot one.
///        Env gate SEQUANT_UT_PHASE; inert when unset. Single-threaded only.
struct PhaseTimer {
  static bool enabled() noexcept {
    static bool const on = std::getenv("SEQUANT_UT_PHASE") != nullptr;
    return on;
  }
  // Backend-supplied barrier that drains all pending async work (set by the TA
  // backend to a world fence). When present, each Scope fences at both
  // boundaries so async work cannot leak across timer regions and every
  // region's time reflects the work it actually dispatched-and-completed.
  static std::function<void()>& fence_hook() noexcept {
    static std::function<void()> h;
    return h;
  }
  static std::size_t& barrier_count() noexcept {
    static std::size_t c = 0;
    return c;
  }
  static std::uint64_t& barrier_ns() noexcept {
    static std::uint64_t v = 0;
    return v;
  }
  static void barrier() noexcept {
    if (auto const& h = fence_hook()) {
      auto const t0 = std::chrono::steady_clock::now();
      h();
      barrier_ns() += static_cast<std::uint64_t>(
          std::chrono::duration_cast<std::chrono::nanoseconds>(
              std::chrono::steady_clock::now() - t0)
              .count());
      ++barrier_count();
    }
  }
  // name -> {total ns, call count}. Leaked so teardown Reporter can read it.
  static std::map<std::string, std::pair<std::uint64_t, std::uint64_t>>&
  acc() noexcept {
    static auto* const m =
        new std::map<std::string, std::pair<std::uint64_t, std::uint64_t>>();
    return *m;
  }
  struct Scope {
    char const* name;
    std::chrono::steady_clock::time_point t0;
    bool on;
    explicit Scope(char const* n) noexcept : name(n), on(enabled()) {
      if (on) t0 = std::chrono::steady_clock::now();
    }
    ~Scope() {
      if (!on) return;
      barrier();  // dtor-only: drain the async we dispatched before stopping
      auto const d = std::chrono::duration_cast<std::chrono::nanoseconds>(
                         std::chrono::steady_clock::now() - t0)
                         .count();
      auto& e = acc()[name];
      e.first += static_cast<std::uint64_t>(d);
      ++e.second;
    }
  };
  struct Reporter {
    ~Reporter() {
      if (!enabled()) return;
      std::fprintf(stderr, "[phase-timer] (inclusive wall, name: s / calls)\n");
      for (auto const& [n, e] : acc())
        std::fprintf(stderr, "  %-28s %8.3f s  %8llu\n", n.c_str(),
                     e.first / 1e9, static_cast<unsigned long long>(e.second));
    }
  };
  inline static Reporter reporter_{};
};

/// \brief diagnostic (analysis-only, off by default): splits CC-eval wall into
///        (a) time inside top-level evaluate_impl (the "body") and (b) the gap
///        between successive top-level evaluate_impl calls (the ordered
///        executor's schedule-walk / block-structure / call-site machinery).
///        Fences at body exit (via PhaseTimer::barrier) so each call owns its
///        async and the gap is pure between-call executor time. Depth-guarded:
///        nested evaluate_impl re-entries (forest's custom evaluator) fold into
///        the enclosing top-level call. Env gate SEQUANT_UT_EVALIMPL.
struct EvalImplTimeline {
  static bool enabled() noexcept {
    static bool const on = std::getenv("SEQUANT_UT_EVALIMPL") != nullptr;
    return on;
  }
  static int& depth() noexcept {
    static thread_local int d = 0;
    return d;
  }
  static std::uint64_t& body_ns() noexcept {
    static std::uint64_t v = 0;
    return v;
  }
  static std::uint64_t& gap_ns() noexcept {
    static std::uint64_t v = 0;
    return v;
  }
  static std::size_t& calls() noexcept {
    static std::size_t v = 0;
    return v;
  }
  static std::chrono::steady_clock::time_point& last_exit() noexcept {
    static std::chrono::steady_clock::time_point t{};
    return t;
  }
  static bool& have_last() noexcept {
    static bool b = false;
    return b;
  }
  static std::uint64_t& max_gap_ns() noexcept {
    static std::uint64_t v = 0;
    return v;
  }
  // Node-evaluation (prod / TA contraction) time inside the body, fenced so it
  // captures the contraction's full sync+async cost. body - prod == "other
  // inside evaluate_impl" (stack machine, cache access, apply_phase, store).
  static std::uint64_t& prod_ns() noexcept {
    static std::uint64_t v = 0;
    return v;
  }
  static void note_prod(std::chrono::steady_clock::time_point t0) noexcept {
    if (!enabled()) return;
    PhaseTimer::barrier();  // drain this contraction's async before stopping
    prod_ns() += static_cast<std::uint64_t>(
        std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now() - t0)
            .count());
  }
  // apply_phase (canonicalization-phase tensor multiply) time inside the body:
  // node-eval-adjacent TA work that is not the contraction.
  static std::uint64_t& phase_ns() noexcept {
    static std::uint64_t v = 0;
    return v;
  }
  static void note_phase(std::chrono::steady_clock::time_point t0) noexcept {
    if (!enabled()) return;
    PhaseTimer::barrier();
    phase_ns() += static_cast<std::uint64_t>(
        std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now() - t0)
            .count());
  }
  struct Scope {
    std::chrono::steady_clock::time_point entry;
    bool on;
    bool top;
    Scope() noexcept : on(enabled()), top(false) {
      if (!on) return;
      top = (depth() == 0);
      ++depth();
      if (top) {
        entry = std::chrono::steady_clock::now();
        if (have_last()) {
          auto const g = std::chrono::duration_cast<std::chrono::nanoseconds>(
                             entry - last_exit())
                             .count();
          gap_ns() += static_cast<std::uint64_t>(g);
          if (static_cast<std::uint64_t>(g) > max_gap_ns())
            max_gap_ns() = static_cast<std::uint64_t>(g);
        }
      }
    }
    ~Scope() {
      if (!on) return;
      --depth();
      if (!top) return;
      PhaseTimer::barrier();  // drain this body's async so the gap is pure
      auto const e = std::chrono::steady_clock::now();
      body_ns() += static_cast<std::uint64_t>(
          std::chrono::duration_cast<std::chrono::nanoseconds>(e - entry)
              .count());
      last_exit() = e;
      have_last() = true;
      ++calls();
    }
  };
  struct Reporter {
    ~Reporter() {
      if (!enabled()) return;
      std::fprintf(stderr,
                   "[evalimpl-timeline] top_calls=%zu  body=%.3f s  "
                   "gap(between-calls)=%.3f s  max_gap=%.1f ms\n",
                   calls(), body_ns() / 1e9, gap_ns() / 1e9,
                   max_gap_ns() / 1e6);
      auto const accounted = prod_ns() + phase_ns();
      std::fprintf(
          stderr,
          "[evalimpl-timeline]   of body: node-eval(prod)=%.3f s  "
          "apply_phase=%.3f s  other-inside=%.3f s\n",
          prod_ns() / 1e9, phase_ns() / 1e9,
          (body_ns() > accounted ? (body_ns() - accounted) / 1e9 : 0.0));
      std::fprintf(stderr,
                   "[evalimpl-timeline]   instrumentation barrier(): calls=%zu "
                   "total=%.3f s (this is fence overhead, NOT real work)\n",
                   PhaseTimer::barrier_count(), PhaseTimer::barrier_ns() / 1e9);
    }
  };
  inline static Reporter reporter_{};
};

/// \brief diagnostic (analysis-only, off by default): counts actual builds at
///        the single build chokepoint (finish_phase_b) -- every freshly
///        computed non-leaf node, cached or not. Unlike DefUseMeter (which
///        counts cache.store_and_access() calls, and so also counts
///        re-home/placement
///        stores of an already-built value), this counts real contraction
///        executions, so build_count > iterations for a node == genuine
///        recompute (re-run contraction), the ground truth the flop count
///        reflects. Env gate SEQUANT_UT_BUILD_METER. Single-threaded only.
/// Strict cache-fill-once mode (see entry::store): env
/// SEQUANT_UT_STRICT_FILL_ONCE.
[[nodiscard]] inline bool strict_fill_once() noexcept {
  static bool const on = std::getenv("SEQUANT_UT_STRICT_FILL_ONCE") != nullptr;
  return on;
}

struct BuildMeter {
  static bool enabled() noexcept {
    static bool const on = std::getenv("SEQUANT_UT_BUILD_METER") != nullptr;
    return on;
  }
  static std::unordered_map<std::size_t, std::size_t>& build_count() noexcept {
    static auto* const m = new std::unordered_map<std::size_t, std::size_t>();
    return *m;
  }
  static std::size_t& total() noexcept {
    static std::size_t t = 0;
    return t;
  }
  static std::unordered_map<std::size_t, std::string>& label_of() noexcept {
    static auto* const m = new std::unordered_map<std::size_t, std::string>();
    return *m;
  }
  static std::unordered_map<std::size_t, std::size_t>& read_count() noexcept {
    static auto* const m = new std::unordered_map<std::size_t, std::size_t>();
    return *m;
  }
  static std::unordered_map<std::size_t, std::size_t>& max_life_of() noexcept {
    static auto* const m = new std::unordered_map<std::size_t, std::size_t>();
    return *m;
  }
  /// Record one genuine cache read (access_at hit) of @p hash and its entry's
  /// @p max_life -- ground truth for "is the lifetime >= the real read count?".
  static void on_read(std::size_t hash, std::size_t max_life) noexcept {
    if (!enabled()) return;
    ++read_count()[hash];
    max_life_of()[hash] = max_life;
  }
  /// Record one fresh build of the non-leaf node @p hash (optional human
  /// @p label, kept from the first sighting for the dump).
  static void on_build(std::size_t hash,
                       std::string label = std::string{}) noexcept {
    if (!enabled()) return;
    ++total();
    ++build_count()[hash];
    if (!label.empty()) label_of().try_emplace(hash, std::move(label));
  }
  struct Reporter {
    ~Reporter() {
      if (!enabled()) return;
      std::map<std::size_t, std::size_t> hist;
      for (auto const& [h, c] : build_count()) ++hist[c];
      std::fprintf(stderr, "[build-meter] builds=%zu distinct=%zu", total(),
                   build_count().size());
      std::fprintf(stderr, " histogram(k:nodes):");
      for (auto const& [k, n] : hist) std::fprintf(stderr, " %zu:%zu", k, n);
      std::fprintf(stderr, "\n");
      if (char const* dump = std::getenv("SEQUANT_UT_BUILD_DUMP")) {
        if (std::FILE* fp = std::fopen(dump, "w")) {
          for (auto const& [h, c] : build_count()) {
            auto const it = label_of().find(h);
            auto const rit = read_count().find(h);
            auto const mit = max_life_of().find(h);
            std::fprintf(fp, "%zu\t%zu\t%zu\t%zu\t%s\n", h, c,
                         rit != read_count().end() ? rit->second : 0,
                         mit != max_life_of().end() ? mit->second : 0,
                         it != label_of().end() ? it->second.c_str() : "");
          }
          std::fclose(fp);
        }
      }
    }
  };
  inline static Reporter reporter_{};
};

/// \brief diagnostic (analysis-only, off by default): measures def-to-use
///        distance -- how many production "ops" elapse between a value being
///        stored (produced by a contraction) and each time it is consumed. A
///        global op-clock ticks once per genuine \c store_and_access(key,data);
///        each value
///        records its production tick, and every \c access_at hit accumulates
///        (current_clock - production_tick), weighted by the operand's bytes.
///        The byte-weighted aggregate proxies CPU-cache reload pressure: a
///        large operand that waited many ops between production and use is
///        likely evicted from cache and must be reloaded from DRAM when finally
///        read. Uniform across schedulers (both route produced values through
///        store_and_access() and reads through access_at). Robust to forest's
///        immediate-consume bypass: a distance-0 consumption contributes ~0 to
///        the byte-weighted sum. Env gate SEQUANT_UT_DEFUSE_METER; inert when
///        unset. Single-threaded runs only.
struct DefUseMeter {
  static bool enabled() noexcept {
    static bool const on = std::getenv("SEQUANT_UT_DEFUSE_METER") != nullptr;
    return on;
  }
  static std::size_t& op_clock() noexcept {
    static std::size_t c = 0;
    return c;
  }
  // Leaked (never destroyed) so the teardown Reporter can safely read them
  // regardless of static-destruction order.
  static std::unordered_map<std::size_t, std::size_t>& produce_at() noexcept {
    static auto* const m = new std::unordered_map<std::size_t, std::size_t>();
    return *m;
  }
  /// distinct-node -> number of store (production) events, exposing recompute:
  /// a node stored more than (iterations) times was rebuilt while cacheable.
  static std::unordered_map<std::size_t, std::size_t>& store_count() noexcept {
    static auto* const m = new std::unordered_map<std::size_t, std::size_t>();
    return *m;
  }
  static std::size_t& reads() noexcept {
    static std::size_t r = 0;
    return r;
  }
  static std::uint64_t& sum_dist() noexcept {
    static std::uint64_t s = 0;
    return s;
  }
  static long double& sum_dist_bytes() noexcept {
    static long double s = 0;
    return s;
  }
  static long double& sum_bytes() noexcept {
    static long double s = 0;
    return s;
  }
  static std::size_t& max_dist() noexcept {
    static std::size_t m = 0;
    return m;
  }
  /// Tick the op-clock and record this value's production time.
  static void on_store(std::size_t hash) noexcept {
    if (!enabled()) return;
    produce_at()[hash] = ++op_clock();
    ++store_count()[hash];
  }
  /// Accumulate the def-to-use distance for a consumption of @p hash whose
  /// current stored size is @p bytes. Values never stored (leaves/inputs) are
  /// skipped -- their production op is undefined.
  static void on_read(std::size_t hash, std::size_t bytes) noexcept {
    if (!enabled()) return;
    auto const it = produce_at().find(hash);
    if (it == produce_at().end()) return;
    std::size_t const d = op_clock() - it->second;
    ++reads();
    sum_dist() += d;
    sum_dist_bytes() += static_cast<long double>(d) * bytes;
    sum_bytes() += bytes;
    if (d > max_dist()) max_dist() = d;
  }
  struct Reporter {
    ~Reporter() {
      if (!enabled()) return;
      double const mean =
          reads() ? static_cast<double>(sum_dist()) / reads() : 0.0;
      double const meanw =
          sum_bytes() > 0 ? static_cast<double>(sum_dist_bytes() / sum_bytes())
                          : 0.0;
      std::fprintf(stderr,
                   "[defuse-meter] ops=%zu distinct=%zu reads=%zu "
                   "mean_dist=%.2f byteweighted_mean_dist=%.2f max_dist=%zu "
                   "sum_dist=%llu sum_dist_bytes=%.4e\n",
                   op_clock(), produce_at().size(), reads(), mean, meanw,
                   max_dist(), static_cast<unsigned long long>(sum_dist()),
                   static_cast<double>(sum_dist_bytes()));
      // Store-count histogram: how many distinct nodes were stored k times.
      // k > iterations => recompute (a cacheable node rebuilt while resident).
      std::map<std::size_t, std::size_t> hist;
      for (auto const& [h, c] : store_count()) ++hist[c];
      std::fprintf(stderr, "[defuse-meter] store-count histogram (k:nodes):");
      for (auto const& [k, n] : hist) std::fprintf(stderr, " %zu:%zu", k, n);
      std::fprintf(stderr, "\n");
      // Optional: dump the distinct stored-node hash set (hash store_count),
      // one per line, so two runs' cache-membership sets can be diffed.
      if (char const* const path = std::getenv("SEQUANT_UT_DEFUSE_DUMP")) {
        if (std::FILE* f = std::fopen(path, "w")) {
          for (auto const& [h, c] : store_count())
            std::fprintf(f, "%zu %zu\n", h, c);
          std::fclose(f);
        }
      }
    }
  };
  inline static Reporter reporter_{};
};

/// \brief Values that survive \c CacheManager::reset() across repeated
///        evaluations, keyed by the value's canonical hash.
///
/// Owned as a plain value member of the cache handle (see
/// \c CacheManager::persistent_values()) -- not chained through \c parent_,
/// so each handle's store is local to it, unlike the array-ops and
/// peak-monitor hooks that fall through to the scope-chain parent. It exists
/// so a value whose cell is marked persistent by the table-driven batched
/// executor's registry (the explicit value cells; see
/// \c CellReadResolver, cell_registry.hpp) can be written once and read back
/// across repeated evaluations (e.g. successive CC iterations) without being
/// reconstructed from the per-node \c entry lifetime bookkeeping above, whose
/// persistence flag is scoped to one \c cache_map_ and drained/rebuilt by
/// \c reset(). The batched executor's registry is the sole intended writer;
/// readers are the same registry resolving a persistent cell's operand read.
///
/// What it holds is the frontier of the invariant region, not all of it: the
/// table marks a cell persistent only when some consumer of it is volatile,
/// or it is a forest root (see \c TableCell::persistent and \c
/// detail::apply_persistence_frontier), so what accumulates here is the values
/// that feed the next evaluation's volatile work plus its results -- not every
/// invariant intermediate behind them. Nothing here is dropped by \c reset()
/// by design; its lifetime is bounded by \c clear_persistent_values() or by
/// the cache handle itself going away.
class PersistentValueStore {
 public:
  /// Store (or overwrite) the value for @p hash.
  void put(std::size_t hash, ResultPtr v) { map_[hash] = std::move(v); }

  /// \return the value stored for @p hash, or null if absent.
  [[nodiscard]] ResultPtr get(std::size_t hash) const {
    auto const it = map_.find(hash);
    return it == map_.end() ? nullptr : it->second;
  }

  /// \return whether a value is currently stored for @p hash.
  [[nodiscard]] bool holds(std::size_t hash) const {
    return map_.find(hash) != map_.end();
  }

  /// Drop the value stored for @p hash, if any.
  void erase(std::size_t hash) { map_.erase(hash); }

  /// Drop every stored value.
  void clear() { map_.clear(); }

  /// \return the number of values currently stored.
  [[nodiscard]] std::size_t size() const { return map_.size(); }

  /// \return the sum of \c Result::size_in_bytes() over every stored value.
  [[nodiscard]] std::size_t bytes() const {
    std::size_t total = 0;
    for (auto const& [h, v] : map_) total += v->size_in_bytes();
    return total;
  }

  /// Invoke \p f(hash, ResultPtr const&) for every stored value.
  template <typename F>
  void for_each(F&& f) const {
    for (auto const& [h, v] : map_) f(h, v);
  }

 private:
  std::unordered_map<std::size_t, ResultPtr> map_;
};

}  // namespace sequant::eval

namespace sequant {

/// \brief One entry of a \c CacheManager::BatchContext: the enclosing realized
///        batch loop's axis, DAG-scope nest position, and element range.
///
/// \details A free (non-template) type -- like \c DagScopeLevel / \c
/// ModeToLevel (\c dag_scope.hpp), which it embeds -- since none of its
/// fields depend on the owning \c CacheManager's \c TreeNode /
/// \c force_hash_collisions template parameters.
///
/// \c axis is what the forest-descent resolution path
/// (\c evaluate_impl's Enter-stage \c slice_to_use) resolves against: it looks
/// a fetched node's mode up by this exact \c Index (via
/// \c index_position(nd, axis)). \c level is the DAG-scope nest position a
/// level-based resolution path consults instead. \c range is the loop's
/// current element block.
/// \c exact_axis distinguishes the two producers: the ordered executor (which
/// co-evaluates a whole type-bucketed block under one canonical
/// \c block.axis) leaves it
/// \c nullopt, while the forest evaluator (which pushes each member's own
/// physical axis) fills it with that same axis -- redundant with
/// \c axis in practice, but keeping the two fields separate lets a level-based
/// resolution tell the two strategies apart without re-deriving which one
/// produced this entry.
/// \c doublet_shift is non-zero for a loop over a doublet axis
/// (BackendArrayOps::axis_doublet_shift, set by the ordered executor where it
/// opens the loop): \c range is then a block of the up half, and the loop
/// slices a mode as that block joined with the congruent block \c
/// doublet_shift elements on (DoubletBlock, Result::slice_mode_doublet).
struct BatchContextEntry {
  Index axis;
  DagScopeLevel level{};
  std::pair<std::size_t, std::size_t> range{};
  std::optional<Index> exact_axis{};
  std::size_t doublet_shift = 0;
};

/// \return \p value sliced along its mode \p mode by the loop \p loop: its
///         current block (\c BatchContextEntry::range), joined with the
///         congruent down block for a doublet loop
///         (Result::slice_mode_doublet)
[[nodiscard]] inline ResultPtr slice_by_loop(Result const& value,
                                             std::size_t mode,
                                             BatchContextEntry const& loop) {
  auto const [lo, hi] = loop.range;
  return loop.doublet_shift != 0
             ? value.slice_mode_doublet(mode, lo, hi, loop.doublet_shift)
             : value.slice_mode(mode, lo, hi);
}

/// writes \p block, a slice of \p dest along its mode \p mode by the loop
/// \p loop (slice_by_loop), into \p dest (Result::write_into_slice, or
/// Result::write_into_slice_doublet for a doublet loop)
inline void write_by_loop(Result& dest, Result const& block, std::size_t mode,
                          BatchContextEntry const& loop) {
  auto const [lo, hi] = loop.range;
  if (loop.doublet_shift != 0)
    dest.write_into_slice_doublet(block, mode, lo, hi, loop.doublet_shift);
  else
    dest.write_into_slice(block, mode, lo, hi);
}

///
/// This class implements a cache manager useful for the cases when the number
/// of times the cached objects will be accessed is known.
///
/// \note The cache does not own the nodes its entries are keyed by (see \c
///       eval::CachedValue): a key points at a node of the forest the cache
///       was built over. That forest must outlive the cache and keep its
///       nodes in place -- do not reallocate the vector holding its roots,
///       or move a \c container::svector that stores them inline, while the
///       cache is in use. Nothing checks this at run time; breaking it is
///       undefined behavior, and can serve a value cached for a different
///       node. \c cache_manager() holds a forest passed to it as a temporary;
///       \c ensure_hoist_slot() and a by-value constructor argument are held
///       too (see \c hold()). A copy of a cache shares its keys and what it
///       holds.
///
/// \tparam TreeNode The evaluation tree node type used as the cache key.
/// \tparam force_hash_collisions If true, forces all hash values to 0 (for
///         testing collision safety).
///
template <typename TreeNode, bool force_hash_collisions>
class CacheManager {
 public:
  /// The node type. Used for everything node-facing: the custom evaluator, the
  /// multiroot driver, the persistence predicate, and \c for_each_key --
  /// all of which see plain forest nodes, distinct from the
  /// cache-map key (\c cache_key_type, see below).
  using key_type = TreeNode;

  /// The cache-map key. \c CachedValue wraps a node; its identity on the
  /// forest-descent path is the node's canonical hash (\c hash::value). The
  /// batched (table-driven) executor never uses this map for values -- it
  /// keys by cell id instead. \c CachedValue is implicitly constructible from
  /// a node, so every call site that passes a bare node keeps compiling.
  using cache_key_type = eval::CachedValue<TreeNode>;

  /// A custom evaluator type. `evaluate()` consults the cache's custom
  /// evaluator (if set) before applying its standard recursive scheme to each
  /// *non-leaf* node, invoking it as `custom_evaluator(node, cache)`:
  ///   - a non-null `ResultPtr` means "I evaluated this subtree myself" (e.g.
  ///     blocked over a contracted index to bound peak memory) and is used (and
  ///     cached) as-is;
  ///   - a null result means "decline", and the standard scheme evaluates the
  ///     node (its children are in turn consulted via the threaded cache).
  /// The leaf evaluator is captured by the callable. A custom evaluator that
  /// (re)evaluates the subtree by the standard scheme on a transformed operand
  /// set should do so on a *scratch* cache (e.g. `CacheManager::empty()`) to
  /// avoid both re-interception and polluting this cache with partial results.
  using custom_evaluator_type =
      std::function<ResultPtr(key_type const&, CacheManager&)>;

  /// A shaped-product hook type. `evaluate()` consults the cache's shaped-
  /// product hook (if set) at each binary-Product node *before* the product is
  /// computed.  It receives the node (wrapped in a std::any as a
  /// std::reference_wrapper<key_type const>) plus the already-evaluated
  /// left/right operands and the [left, right, result] annotations.  It returns
  /// a non-null ResultPtr to *replace* the normal product (e.g. a shape-
  /// constrained emission of it), or a null ResultPtr to decline (the standard
  /// prod() then runs).  Empty (default) => never consulted, and every product
  /// takes the standard path.
  ///
  /// All backend-specific types (TA shapes, tranges, set_shape) stay inside the
  /// hook's closure (built by the backend, e.g. TAEvalContext::make_hook());
  /// the generic CacheManager and eval see only Result/ResultPtr/std::any.
  using shaped_product_hook_type = std::function<ResultPtr(
      std::any const& node, Result const& left, Result const& right,
      std::array<std::any, 3> const& annot)>;

  /// A multi-root driver type. When set, the free function
  /// `evaluate_multiroot(roots, layouts, leaf, cache)` (eval.hpp) routes the
  /// whole set of independent \p roots through this driver instead of
  /// evaluating each root as its own separate forest. This driver returns a
  /// map: one result per root, in input order, with no cross-root summation
  /// -- the roots need not even be commensurate in shape (e.g. independent
  /// CC residual equations). \p
  /// layouts holds one layout string per root, in the same order as \p
  /// roots, so heterogeneous roots (e.g. distinct CC residual annotations
  /// like R1 `{a;i}` vs R2 `{ab;ij}`) can each be permuted to their own
  /// result layout. The intended installer (ordered_executor.hpp)
  /// concatenates \p roots into one schedule so a subexpression shared
  /// across roots is built once (the same CSE `compute_dag_boulevard`
  /// already gives a concatenated node list), then returns each root's own
  /// (unsummed) `value_result`. The captured leaf evaluator and any
  /// batching policy live inside the closure, which is built at the call site
  /// that owns those concrete types (e.g. MPQC's batched CSV-CCk residual
  /// install). Empty (default) => `evaluate_multiroot` throws: there is no
  /// per-root fallback, so a multi-root caller must explicitly wire a driver
  /// that understands the cross-root CSE contract.
  using multiroot_driver_type = std::function<container::svector<ResultPtr>(
      container::svector<key_type> const& roots,
      container::svector<std::string> const& layouts, CacheManager&)>;

  /// The batch context: an ordered stack (outermost-first) of the enclosing
  /// realized batch loops, one entry per loop (see \c BatchContextEntry: axis
  /// K, its DAG-scope level, and the current `{block_lo, block_hi}` element
  /// range). Set on the per-block scratch by the batched evaluator before it
  /// re-enters evaluate(); read by the Enter-stage slice-on-use so a cached
  /// intermediate fetched from an ancestor scope is sliced to the modes of the
  /// loops the fetch crossed (see eval.hpp). Empty (default) => no enclosing
  /// batch loop, so slice-on-use is inert and a fetched value is served whole.
  using BatchContext = container::svector<BatchContextEntry>;

  /// Result of access_at(): the fetched pointer plus the hop distance (number
  /// of parent links crossed) to the scope that held it. hops == 0 means a
  /// local hit; a null ptr carries hops == 0.
  struct AccessResult {
    ResultPtr ptr;
    std::size_t hops;
  };

  /// Diagnostic (dry-run costing): per-distinct-value build tally for the
  /// avoidable-recompute rollup, keyed by the same node identity the cache
  /// dedups on (TreeNodeHasher + TreeNodeEqualityComparator = topological hash
  /// bin + Bliss connectivity 3-way cmp + recursive child compare), so two
  /// topologically-distinct nodes sharing a 64-bit hash are not folded and
  /// per-block / alpha-renamed builds of one value are folded.
  ///
  /// Recompute is measured with actual replay FLOPs, deduped at the (value,
  /// slice) granularity -- not against a build-once "full extent" denominator,
  /// which is ill-defined when slicing is non-uniform. \c slices maps a slice
  /// signature -- the enclosing batch context projected onto the modes this
  /// value actually carries (empty for a value invariant to every live loop) --
  /// to that slice's {build count, one build's actual cost}. Then:
  ///   total     = sum over slices of builds*cost   (== the replay's dryrun
  ///   sum) build-once = sum over slices of cost         (each distinct slice
  ///   once) avoidable = sum over slices of (builds-1)*cost.
  /// A value tiled over distinct slices (different blocks) has builds==1 per
  /// slice -> 0 avoidable (tiling is not recompute, even if the blocks are
  /// unequal). A value rebuilt at the same slice -- e.g. a node invariant to an
  /// enclosing loop, whose projected signature is identical every block -- has
  /// builds>1 at one slice -> (builds-1)*cost avoidable. Costs need not be
  /// uniform across slices; each slice carries its own realized cost.
  struct BuildRecord {
    std::size_t count = 0;  // number of builds of this exact (value, slice)
    double flops = 0;       // this slice's actual realized-extent FLOPs
    double exec = 0;        // this slice's actual roofline exec-cost estimate
  };
  struct BuildTally {
    std::unordered_map<std::string, BuildRecord> slices;
  };

 private:
  using hasher_type = eval::CachedValueHasher<TreeNode, force_hash_collisions>;
  using comparator_type = eval::CachedValueEqual<TreeNode>;

  class entry {
   private:
    size_t max_life;

    size_t life_c;

    ResultPtr data_p;

    /// Lazily-computed, memoized data_p->size_in_bytes(): disengaged until the
    /// size is first queried, then computed once and cached until data_p is
    /// replaced or released. size_in_bytes() walks the DistArray's tiles, which
    /// is expensive; it is only queried to populate the eval trace's memory
    /// diagnostics, so for held data we compute it at most once and never when
    /// it is not asked for. mutable so size_in_bytes() can stay const (the
    /// classic lazy-memoization pattern).
    mutable std::optional<size_t> size_bytes_;

    /// Persistent (P) entries are never drained on access and survive reset(),
    /// so their data lives across multiple evaluations (e.g. CC iterations);
    /// non-persistent (NP) entries are released after their last use and
    /// cleared by reset() (the default, and historical, behavior).
    bool persistent_;

    /// Regression tripwire (see \c store()): true iff a non-persistent entry
    /// has already been \c store()'d since its last \c reset(). After the
    /// combined single-DAG evaluation (every value built exactly once per
    /// evaluation), a second \c store() into the same NP entry with no
    /// intervening \c reset() means a duplicate producer survived -- a bug.
    /// Not consulted (or set) for persistent entries, which legitimately
    /// re-store across batch replays. Cleared by \c reset().
    bool stored_this_eval_ = false;

   public:
    explicit entry(size_t count, bool persistent = false) noexcept
        : max_life{count},
          life_c{count},
          data_p{nullptr},
          persistent_{persistent} {}

    [[nodiscard]] ResultPtr access() noexcept {
      if (!data_p) return nullptr;
      if (persistent_) return data_p;  // never drain a persistent entry
      if (decay() == 0) {              // last use: release the data
        size_bytes_.reset();
        // The value has now been fully consumed and released, so a later
        // store() of this key is a fresh re-production (e.g. the CCk energy
        // observable, evaluated on the residual's cache, recomputing a volatile
        // whose residual-side lifetime just drained), not a duplicate producer
        // within one eval. Clear the re-store tripwire so that legitimate
        // re-production is allowed; a true duplicate (two store()s with no
        // access draining the value in between) leaves the flag set and still
        // trips.
        stored_this_eval_ = false;
        return std::move(data_p);
      }
      return data_p;
    }

    // Not noexcept: under strict fill-once a duplicate store throws
    // unconditionally, and the SEQUANT_ASSERT below throws under
    // SEQUANT_ASSERT_BEHAVIOR=throw -- see the tripwire comment on
    // stored_this_eval_.
    /// @param strict_fill_once whether a duplicate-producer store on a
    ///        non-persistent entry throws; the caller
    ///        (CacheManager::store_and_access) passes its own \c
    ///        strict_fill_once() (per-instance, defaulting
    ///        to the env gate \c eval::strict_fill_once() -- see there),
    ///        rather than this function reading the env gate directly, so
    ///        tests can flip strictness deterministically without a
    ///        process-wide static latch.
    void store(ResultPtr&& data, bool strict_fill_once) {
      // Regression tripwire: a non-persistent entry re-stored without an
      // intervening reset() means the same value was produced twice within
      // one evaluation (a duplicate producer). Persistent entries are
      // excluded: they legitimately re-store across batch replays.
      if (!persistent_) {
        // Strict cache-fill-once (dry-run schedule test-drive): a duplicate
        // producer (the same value cell built twice without an intervening
        // reset -- e.g. a frame-sensitive key that made a consumer miss a
        // resident value and rebuild it) is a hard error, thrown
        // unconditionally. This must precede the SEQUANT_ASSERT below:
        // under SEQUANT_ASSERT_BEHAVIOR=ABORT the assert would std::abort()
        // on the same condition before this throw could run, so strict mode
        // would no longer be observable (nor catchable).
        if (stored_this_eval_ && strict_fill_once)
          throw Exception(
              "CacheManager::entry::store: value cell stored twice without an "
              "intervening reset() (duplicate producer / a consumer missed the "
              "resident cell and rebuilt it) -- cache-fill-once violated");
        // Non-strict: the assert is the dev-build catch for the same
        // duplicate-producer bug; it is compiled out in Release/RelWithDebInfo.
        SEQUANT_ASSERT(!stored_this_eval_);
        stored_this_eval_ = true;
      }
      data_p = std::move(data);
      size_bytes_
          .reset();  // (re)computed lazily on demand; see size_in_bytes()
    }

    void reset() noexcept {
      life_c = max_life;
      stored_this_eval_ = false;
      if (!persistent_) {  // persistent data (and its size) survives reset()
        data_p = nullptr;
        size_bytes_.reset();
      }
    }

    [[nodiscard]] bool persistent() const noexcept { return persistent_; }

    [[nodiscard]] size_t life_count() const noexcept { return life_c; }

    [[nodiscard]] size_t max_life_count() const noexcept { return max_life; }

    [[nodiscard]] size_t size_in_bytes() const noexcept {
      if (!data_p) return 0;
      if (!size_bytes_)
        size_bytes_ = data_p->size_in_bytes();  // lazy, memoized
      return *size_bytes_;
    }

    [[nodiscard]] bool alive() const noexcept { return data_p ? true : false; }

    /// \return the held buffer (null if none), for pointer-identity tests.
    [[nodiscard]] Result const* buffer() const noexcept { return data_p.get(); }

    /// \return true iff this entry currently holds the same buffer (pointer
    ///         identity) as @p other. A sliced/permuted/phase-shifted read of
    ///         this entry is a distinct buffer, so it compares unequal. Used by
    ///         the peak trace to detect an operand that aliases a cached buffer
    ///         (whose bytes are then already counted, and must not be added
    ///         again).
    [[nodiscard]] bool holds(ResultPtr const& other) const noexcept {
      return data_p && data_p.get() == other.get();
    }

   private:
    [[nodiscard]] int decay() noexcept {
      return life_c > 0 ? static_cast<int>(--life_c) : 0;
    }

  };  // entry

  // Not noexcept: forwards to entry::store(), which is not noexcept (see
  // there).
  ResultPtr store_and_access(entry& ent, ResultPtr&& data) {
    bool const was_alive = ent.alive();
    ent.store(std::move(data), strict_fill_once_);
    auto out = ent.access();
    note_alive_change(was_alive, ent);
    return out;
  }

  /// Keeps \c n_alive_ in step after \p ent, alive before iff \p was_alive,
  /// was stored into or read.
  void note_alive_change(bool was_alive, entry const& ent) noexcept {
    if (was_alive == ent.alive()) return;
    if (was_alive) {
      SEQUANT_ASSERT(n_alive_ > 0);
      --n_alive_;
    } else {
      ++n_alive_;
    }
  }

  std::unordered_map<cache_key_type, entry, hasher_type, comparator_type>
      cache_map_;

  /// The number of alive entries in \c cache_map_, so that the per-op
  /// residency queries skip a cache holding nothing without walking its keys.
  std::size_t n_alive_ = 0;

  /// \return whether no entry of \c cache_map_ is alive
  [[nodiscard]] bool none_alive() const noexcept {
    SEQUANT_ASSERT(n_alive_ == static_cast<std::size_t>(std::ranges::count_if(
                                   cache_map_, [](auto const& kv) {
                                     return kv.second.alive();
                                   })));
    return n_alive_ == 0;
  }

  /// What the keys of cache_map_ point into, where this cache owns it: a
  /// forest handed to cache_manager() as a temporary, and the copies hoist
  /// slots key (ensure_hoist_slot). Shared, so a copy of this cache keeps
  /// them alive too.
  std::vector<std::shared_ptr<void const>> held_;

  /// Diagnostic: per-distinct-value build tally (see BuildTally), keyed by the
  /// same node identity as cache_map_. Populated by tally_build() from the eval
  /// loop's build choke point (eval.hpp finish_phase_b) for every product
  /// build, whether that value is a cache entry, a footprint-gated recompute,
  /// or a per-batch rebuild -- so the rollup is complete. Held only on the
  /// scope- chain root (tally_build routes there); scratch caches never
  /// populate it, and reset() does not clear it (the tally spans the whole
  /// forest replay).
  // Keyed by node identity (not the cache's value-id): a per-distinct-value
  // build diagnostic the dry-run costing rolls up, consumed node-by-node by the
  // eval tests. The node-keyed value identity lives in cache_map_
  // (correctness); this rollup is node-keyed as well.
  std::unordered_map<TreeNode, BuildTally,
                     TreeNodeHasher<TreeNode, force_hash_collisions>,
                     TreeNodeEqualityComparator<TreeNode>>
      recompute_tally_;

  /// Gate for tally_build(): false (default) => tally_build is a no-op, so the
  /// wet (TA) eval path never populates recompute_tally_ and stays byte-
  /// identical. The dry-run costing replay (\c dryrun::meter) sets this true on
  /// the root cache before the replay. Held on the root only (tally_build
  /// routes there and checks it there).
  bool recompute_tally_enabled_ = false;

  /// Parent cache for the scope chain (loop-nest visibility). A batch scratch
  /// sets this to the cache one level up; access() delegates on a local miss
  /// so a loop-invariant node stored once at an ancestor level is found by
  /// every inner body without copy-down. Null (default) => standalone cache,
  /// with no chain to delegate to. Non-owning; the parent must outlive this
  /// cache.
  CacheManager* parent_ = nullptr;

  /// Backend realizations of external-axis batching's array ops (zero
  /// destination + axis chunking); see \c BackendArrayOps. Inherited from
  /// \c parent_ (only the root cache is wired in practice). Non-owning; the
  /// pointee must outlive this cache.
  BackendArrayOps const* array_ops_ = nullptr;

  /// Persistent value store local to this handle (see
  /// \c eval::PersistentValueStore) -- unlike \c array_ops_ and the other
  /// hooks above, deliberately not chained through \c parent_: a child
  /// scratch's store is its own, not the root's. Written by the table-driven
  /// batched executor's registry for cells it has marked persistent; \c
  /// reset() leaves it untouched by design (see \c reset()), so a value
  /// placed here survives across repeated evaluations of this handle (e.g.
  /// successive CC iterations) until \c clear_persistent_values() is called.
  eval::PersistentValueStore persistent_values_;

  /// Explicit value cells: the table-driven operand-read resolver of the
  /// ordered run currently in flight (see \c CellReadResolver,
  /// cell_registry.hpp), published here for the duration of that run.
  ///
  /// It is not a read path of this cache and has no production reader: the
  /// ordered executor holds the resolver itself and passes it to \c
  /// detail::compute_cell explicitly, and \c evaluate_impl (the
  /// forest-descent engine) never consults it. It is a test-only observation
  /// seam -- a \c custom_evaluator_ hook, which receives the live cache, can
  /// ask the table what it currently holds and whether a value is drained,
  /// which is what test_eval_ordered.cpp's in-place-eligibility case does.
  /// Inherited from \c parent_ (only the top-level cache of a table-driven
  /// run is wired), mirroring \c array_ops_. Null (default) => no ordered run
  /// in flight. Non-owning; the pointee must outlive this cache.
  eval::CellReadResolver* cell_read_resolver_ = nullptr;

  /// Running high-water mark (bytes) of the eval engine's live working set,
  /// updated by note_working_set() and cleared by reset(). Held here rather
  /// than in the recursive evaluate() so it persists across the whole
  /// evaluation of one term and is naturally reset between terms.
  size_t working_set_hwmark_ = 0;

  /// Optional custom evaluator consulted by evaluate() (see
  /// custom_evaluator_type). Empty => always defer to the standard scheme.
  custom_evaluator_type custom_evaluator_{};

  shaped_product_hook_type shaped_product_hook_{};

  /// Optional multi-root driver consulted by evaluate_multiroot() (see
  /// multiroot_driver_type). Empty => evaluate_multiroot() throws (no
  /// per-root fallback).
  multiroot_driver_type multiroot_driver_{};

  /// Enclosing realized batch loops for slice-on-use (see BatchContext). Empty
  /// (default) => no enclosing batch loop; the batched evaluator sets it on the
  /// per-block scratch before each re-entry. Not cleared by reset() (it is
  /// per-loop-iteration structural, re-set each block by the evaluator).
  BatchContext batch_context_{};

  /// Non-owning hierarchy-wide co-resident high-water tracker (see
  /// \c eval::PeakMonitor). Null (default) => \c note_working_set() only
  /// updates this cache's own \c working_set_hwmark_; \c peak_monitor() falls
  /// through to \c parent_ (only the root cache is wired in practice). The
  /// pointee must outlive this cache.
  eval::PeakMonitor* peak_monitor_ = nullptr;

  /// Non-owning: when set, the ordered executor charges large idle values as
  /// kept on disk and accounts for them here (see \c eval::DiskSpill).
  /// Looked up along the parent chain like \c peak_monitor_. Null (default)
  /// => every value is charged as in memory. The pointee must outlive its
  /// installation.
  eval::DiskSpill* disk_spill_ = nullptr;

  /// Non-owning: the switch and counts of the ordered executor's half builds
  /// of values that are their own time-reversal image (see \c
  /// eval::SelfImageHalving). Looked up along the parent chain like \c
  /// disk_spill_. Null (default) => every build is a full one. The pointee
  /// must outlive its installation.
  eval::SelfImageHalving* self_image_halving_ = nullptr;

  /// Non-owning: the store of values held outside this hierarchy's own \c
  /// cache_map_ entries that the peak metering must still count (see \c
  /// eval::ExternalStore) -- the ordered executor's \c CellRegistry. Looked
  /// up along the parent chain like \c array_ops_ (only the root cache is
  /// wired in practice). Null (default) => the metering sees this hierarchy's
  /// own entries alone. The pointee must outlive its installation.
  eval::ExternalStore const* external_store_ = nullptr;

  /// Per-instance cache-fill-once strictness (see entry::store), consulted
  /// instead of reading \c eval::strict_fill_once() directly. Defaults to
  /// that same env gate (\c SEQUANT_UT_STRICT_FILL_ONCE), so behavior is
  /// unchanged for every caller that never touches this field; a test can
  /// override it per-instance with \c set_strict_fill_once, deterministically
  /// and without the process-wide static latch \c eval::strict_fill_once()
  /// carries (mirrors \c CellRegistryHooks::strict_fill_once, the same fix
  /// for the same hazard -- see cell_registry.hpp).
  bool strict_fill_once_ = eval::strict_fill_once();

 public:
  /// Sets the cache-fill-once strictness (see strict_fill_once_).
  void set_strict_fill_once(bool strict) noexcept {
    strict_fill_once_ = strict;
  }

  /// \return the cache-fill-once strictness (see strict_fill_once_).
  [[nodiscard]] bool strict_fill_once() const noexcept {
    return strict_fill_once_;
  }

  /// Sets the custom evaluator (see custom_evaluator_type). Pass an empty
  /// std::function to clear it.
  void set_custom_evaluator(custom_evaluator_type fn) noexcept {
    custom_evaluator_ = std::move(fn);
  }

  /// \return the custom evaluator (empty if none is set).
  [[nodiscard]] custom_evaluator_type const& custom_evaluator() const noexcept {
    return custom_evaluator_;
  }

  /// Sets the shaped-product hook (see shaped_product_hook_).  Pass an empty
  /// std::function to clear it.
  void set_shaped_product_hook(shaped_product_hook_type fn) noexcept {
    shaped_product_hook_ = std::move(fn);
  }

  /// \return the shaped-product hook: this cache's own, or, when none is set
  ///         here, the nearest ancestor's (a batch-scope cache is created
  ///         empty under its parent, and the products evaluated inside a batch
  ///         block must see the same hook as those evaluated at root); empty
  ///         if no cache on the chain has one.
  [[nodiscard]] shaped_product_hook_type const& shaped_product_hook()
      const noexcept {
    if (!shaped_product_hook_ && parent_) return parent_->shaped_product_hook();
    return shaped_product_hook_;
  }

  /// Sets the multi-root driver (see multiroot_driver_type). Pass an empty
  /// std::function to clear it.
  void set_multiroot_driver(multiroot_driver_type fn) noexcept {
    multiroot_driver_ = std::move(fn);
  }

  /// \return the multi-root driver (empty if none is set).
  [[nodiscard]] multiroot_driver_type const& multiroot_driver() const noexcept {
    return multiroot_driver_;
  }

  /// Sets the batch context (see batch_context_). Pass an empty context to
  /// clear it.
  void set_batch_context(BatchContext c) noexcept {
    batch_context_ = std::move(c);
  }

  /// \return the batch context (empty if none is set).
  [[nodiscard]] BatchContext const& batch_context() const noexcept {
    return batch_context_;
  }

  /// Sets the scope-chain parent (see parent_). Pass nullptr to detach.
  void set_parent(CacheManager* p) noexcept { parent_ = p; }

  /// \return the scope-chain parent (see parent_), or nullptr if this is a
  ///         standalone / chain-root cache. Used by the batched evaluator to
  ///         walk up to a target ancestor level when hoisting an invariant.
  [[nodiscard]] CacheManager* parent() const noexcept { return parent_; }

  /// Sets the local peak monitor (see peak_monitor_). Pass nullptr to detach.
  /// Non-owning; the pointee must outlive this cache.
  void set_peak_monitor(eval::PeakMonitor* m) noexcept { peak_monitor_ = m; }

  /// Sets the disk-spill switch and accounting (see \c disk_spill_). Pass
  /// nullptr to detach. Non-owning; the pointee must outlive this cache.
  void set_disk_spill(eval::DiskSpill* s) noexcept { disk_spill_ = s; }

  /// \return the local disk-spill object if set, else the one inherited
  ///         from \c parent_; nullptr if none is wired along the chain.
  [[nodiscard]] eval::DiskSpill* disk_spill() const noexcept {
    return disk_spill_ ? disk_spill_
           : parent_   ? parent_->disk_spill()
                       : nullptr;
  }

  /// Sets the switch and counts of the half builds of values that are their
  /// own time-reversal image (see \c self_image_halving_). Pass nullptr to
  /// detach. Non-owning; the pointee must outlive this cache.
  void set_self_image_halving(eval::SelfImageHalving* h) noexcept {
    self_image_halving_ = h;
  }

  /// \return the local self-image halving object if set, else the one
  ///         inherited from \c parent_; nullptr if none is wired along the
  ///         chain.
  [[nodiscard]] eval::SelfImageHalving* self_image_halving() const noexcept {
    return self_image_halving_ ? self_image_halving_
           : parent_           ? parent_->self_image_halving()
                               : nullptr;
  }

  /// \return the local peak monitor if set, else the one inherited from
  ///         \c parent_ (only the root cache is wired in practice); nullptr
  ///         if none is wired anywhere along the chain. Non-owning.
  [[nodiscard]] eval::PeakMonitor* peak_monitor() const noexcept {
    return peak_monitor_ ? peak_monitor_
           : parent_     ? parent_->peak_monitor()
                         : nullptr;
  }

  /// Sets the backend array-ops (see BackendArrayOps). Non-owning; the pointee
  /// must outlive this cache. Absent (nullptr) anywhere along the chain means a
  /// batched external-axis scatter has no way to build its destination.
  void set_array_ops(BackendArrayOps const* a) noexcept { array_ops_ = a; }

  /// \return the local array-ops if set, else the one inherited from
  ///         \c parent_ (only the root cache is wired in practice); nullptr if
  ///         none is wired anywhere along the chain. Non-owning.
  [[nodiscard]] BackendArrayOps const* array_ops() const noexcept {
    return array_ops_ ? array_ops_ : parent_ ? parent_->array_ops() : nullptr;
  }

  /// \return the persistent value store local to this handle (see
  ///         \c persistent_values_). Not inherited from \c parent_ -- each
  ///         handle's store is its own.
  [[nodiscard]] eval::PersistentValueStore& persistent_values() noexcept {
    return persistent_values_;
  }
  [[nodiscard]] eval::PersistentValueStore const& persistent_values()
      const noexcept {
    return persistent_values_;
  }

  /// Explicitly drop every value in the persistent store (see
  /// \c persistent_values_). \c reset() does not do this by design: the
  /// persistent store outlives repeated evaluations of this handle.
  void clear_persistent_values() noexcept { persistent_values_.clear(); }

  /// Publishes the ordered run's cell-read resolver (see
  /// \c cell_read_resolver_ -- a test-only observation seam with no
  /// production reader, not a read path of this cache). Pass
  /// nullptr to detach. Non-owning; the pointee must outlive this cache.
  void set_cell_read_resolver(eval::CellReadResolver* r) noexcept {
    cell_read_resolver_ = r;
  }

  /// \return the local cell-read resolver if set, else the one inherited
  ///         from \c parent_ (only the top-level cache of a table-driven run
  ///         is wired); nullptr if none is wired anywhere along the chain --
  ///         i.e. no ordered run is in flight. Non-owning.
  [[nodiscard]] eval::CellReadResolver* cell_read_resolver() const noexcept {
    return cell_read_resolver_ ? cell_read_resolver_
           : parent_           ? parent_->cell_read_resolver()
                               : nullptr;
  }

  /// Sets the external store (see \c external_store_). Pass \c nullptr to
  /// detach.
  ///
  /// Installed on the chain-root handle only, and asserted so: \c
  /// chain_residency() folds the store in exactly where its parent walk
  /// bottoms out (\c parent_ == nullptr), and the lookup that finds it walks
  /// upward, so a store installed on a child would never be folded in at all
  /// -- its bytes would silently vanish from every residency and peak figure.
  void set_external_store(eval::ExternalStore const* store) noexcept {
    SEQUANT_ASSERT(parent_ == nullptr &&
                   "CacheManager::set_external_store: the external store must "
                   "be installed on the chain-root handle (chain_residency() "
                   "folds it in only there)");
    external_store_ = store;
  }

  /// \return the external store visible from this cache (local if set, else
  ///         \c parent_'s, like \c array_ops() / \c cell_read_resolver());
  ///         \c nullptr if none is wired anywhere along the chain. Whichever
  ///         single frame it resolves to is folded in exactly once per \c
  ///         chain_residency() call regardless of which scope in the chain
  ///         that call started from. Also lets a caller (e.g. an RAII install
  ///         guard) save the store currently in effect before overriding it
  ///         and restore exactly that afterward.
  [[nodiscard]] eval::ExternalStore const* external_store() const noexcept {
    return external_store_ ? external_store_
           : parent_       ? parent_->external_store()
                           : nullptr;
  }

  /// \return the bytes the external store holds (0 if none is wired).
  [[nodiscard]] std::size_t external_residency() const noexcept {
    auto const* const store = external_store();
    return store && store->bytes ? store->bytes() : 0;
  }

  /// Ensure a scope-hoist slot exists for @p key so a loop-invariant
  /// intermediate can be stored here (store_and_access() is a no-op for an
  /// unregistered key). The slot is non-persistent with an effectively
  /// unbounded life, so it is never drained by access() and lives until the
  /// next reset() -- per-batch for a batch scratch (rebuilt for the next
  /// batch of the loop it is scoped to), per-term for the real cache
  /// (rebuilt for the next term). Idempotent: an existing entry (with any
  /// stored data) is left untouched. The unbounded
  /// life -- rather than the emitted effective_count -- is deliberate: a
  /// whole-nest invariant's escaped-outer set is empty, so its emitted
  /// effective_count is 1, which as a life would drain the entry on first use;
  /// reset() is the correct lifetime boundary for a hoisted invariant.
  void ensure_hoist_slot(key_type const& key) {
    if (cache_map_.find(key) != cache_map_.end()) return;
    // The batched evaluator may hoist a node of a tree that does not outlive
    // this cache, and the key does not own its node, so the slot keys a copy
    // the cache holds. A hoisted invariant is a bounded subtree, so the copy
    // is cheap.
    auto copy = std::make_shared<TreeNode const>(key);
    cache_map_.try_emplace(
        cache_key_type{*copy},
        entry{std::numeric_limits<size_t>::max(), /*persistent=*/false});
    held_.push_back(std::move(copy));
  }

  /// Default persistence classifier: every entry is non-persistent (NP).
  struct all_non_persistent {
    bool operator()(key_type const&) const noexcept { return false; }
  };

  /// \param decaying iterable of (node, use-count) pairs to register for
  ///        caching. The keys are not owned by the map (see \c
  ///        eval::CachedValue): given as node pointers, as \c cache_manager()
  ///        does, every node must outlive this cache and stay at its address;
  ///        given by value, the cache holds \p decaying itself and keys into
  ///        that.
  /// \param is_persistent predicate classifying each node as persistent (P,
  ///        never released on access, survives reset()) or non-persistent (NP,
  ///        released after its last use and by reset()). Defaults to all-NP.
  ///        Consulted during construction only.
  /// \note P nodes should be registered with whatever use-count is convenient
  ///       (it is not consulted for P entries) and may have a count of 1 even
  ///       though NP caching only registers nodes repeated min_repeats times.
  template <typename Iterable, typename PersistencePred = all_non_persistent>
    requires(!std::same_as<std::remove_cvref_t<Iterable>, CacheManager>)
  explicit CacheManager(Iterable&& decaying,
                        PersistencePred is_persistent = {}) {
    using Key = std::remove_cvref_t<
        std::tuple_element_t<0, std::ranges::range_value_t<Iterable>>>;
    auto const register_all = [&](auto const& pairs) {
      for (auto&& [k, c] : pairs) {
        TreeNode const* n;
        if constexpr (std::is_convertible_v<Key, TreeNode const*>)
          n = k;
        else
          n = &k;
        cache_map_.try_emplace(cache_key_type{*n}, entry{c, is_persistent(*n)});
      }
    };
    if constexpr (std::is_convertible_v<Key, TreeNode const*>) {
      register_all(decaying);
    } else {
      static_assert(std::same_as<Key, TreeNode>,
                    "CacheManager: register (node, count) or (node pointer, "
                    "count) pairs");
      auto held = std::make_shared<std::remove_cvref_t<Iterable> const>(
          std::forward<Iterable>(decaying));
      register_all(*held);
      held_.push_back(std::move(held));
    }
  }

  /// Keeps @p owner alive for as long as this cache (or the cache it is
  /// moved into) exists. \c cache_manager() hands it the forest it was given
  /// as a temporary, whose nodes the keys point into.
  void hold(std::shared_ptr<void const> owner) {
    if (owner) held_.push_back(std::move(owner));
  }

  ///
  /// Resets all cached data.
  ///
  /// Does not touch \c persistent_values_ (see \c persistent_values()): that
  /// store is a separate, explicitly-managed handle-local cache meant to
  /// survive repeated evaluations; use \c clear_persistent_values() to drop
  /// it deliberately.
  ///
  void reset() noexcept {
    n_alive_ = 0;
    for (auto&& [k, v] : cache_map_) {
      v.reset();
      if (v.alive()) ++n_alive_;
    }
    working_set_hwmark_ = 0;
  }

  /// Fold the per-op live working set @p current_bytes into the running
  /// high-water mark and return the updated mark. Reported as `hw=` in the
  /// per-op eval trace; monotonically non-decreasing until reset(). @p op_hash
  /// (default 0) identifies the op node being evaluated at the call site (0
  /// when no node is in scope there); forwarded to \c peak_monitor()'s
  /// \c observe() so a wired \c PeakMonitor can report where its hierarchy-
  /// wide high-water was observed.
  size_t note_working_set(size_t current_bytes, size_t op_hash = 0) noexcept {
    working_set_hwmark_ = std::max(working_set_hwmark_, current_bytes);
    if (auto* m = peak_monitor()) {
      // Diagnostic (analysis-only): if a live-set capture hook is installed,
      // enumerate the chain's alive entries before observe() advances the mark
      // -- on every sample for on_sample, on each real high-water advance for
      // on_peak_liveset. Gated on a hook being set, so the default path
      // enumerates nothing.
      bool const advances =
          m->on_peak_liveset && current_bytes > m->hwmark_bytes;
      if (m->on_sample || advances) {
        std::vector<eval::PeakLiveEntry> live;
        for (CacheManager const* c = this; c; c = c->parent_)
          for (auto const& [k, e] : c->cache_map_)
            if (e.alive()) live.push_back({k->hash_value(), e.size_in_bytes()});
        // Fold in the external store's values (the ordered executor's
        // CellRegistry) alongside this hierarchy's own cache_map_ entries,
        // exactly as external_residency() folds into chain_residency().
        if (auto const* const store = external_store();
            store && store->for_each)
          store->for_each([&live](std::size_t hash, std::size_t bytes) {
            live.push_back({hash, bytes});
          });
        if (m->on_sample) m->on_sample(current_bytes, op_hash, live);
        if (advances) m->on_peak_liveset(current_bytes, live);
      }
      m->observe(current_bytes, op_hash);
    }
    // Diagnostic (SEQUANT_UT_PEAK_COMPOSE): on each new global max working set,
    // print what composes it -- the co-resident cache chain vs the single
    // transient result/scratch being formed (current_bytes - chain_residency),
    // plus the largest single alive entry. Answers whether the realized peak is
    // cache-co-residency-bound or transient-working-set-bound. Env-gated, off
    // by default; harmless (a fprintf on monotone maxima only).
    static bool const compose =
        std::getenv("SEQUANT_UT_PEAK_COMPOSE") != nullptr;
    if (compose) {
      static size_t g_max = 0;
      if (current_bytes > g_max) {
        g_max = current_bytes;
        size_t const chain = chain_residency();
        size_t const transient =
            current_bytes > chain ? current_bytes - chain : 0;
        size_t max_entry = 0, n_alive = 0;
        for (CacheManager const* c = this; c; c = c->parent_)
          for (auto const& [k, e] : c->cache_map_)
            if (e.alive()) {
              ++n_alive;
              max_entry = std::max(max_entry, e.size_in_bytes());
            }
        std::fprintf(stderr,
                     "[peak-compose] max=%.1f GB = cache_chain %.1f + "
                     "transient(result) %.1f | n_alive_chain=%zu "
                     "max_single_alive=%.1f GB\n",
                     current_bytes / 1e9, chain / 1e9, transient / 1e9, n_alive,
                     max_entry / 1e9);
      }
    }
    return working_set_hwmark_;
  }

  /// Current running high-water mark (bytes) of the live working set.
  [[nodiscard]] size_t working_set_hwmark() const noexcept {
    return working_set_hwmark_;
  }

  /// Diagnostic: record one product build of @p key at slice @p slice_sig
  /// costing @p flops (this build's actual, realized-extent cost). @p slice_sig
  /// is the enclosing batch context projected onto the modes @p key carries
  /// (empty when the value is invariant to every live loop), so repeats of one
  /// slice fold (recompute) while distinct slices stay separate (tiling).
  /// Routes to the scope-chain root so every build -- from any per-batch
  /// scratch -- accumulates in one map keyed by node identity (see
  /// recompute_tally_). Called only in the dry-run costing replay.
  /// @param key the node whose build is tallied; any node structurally equal
  /// to a tallied one folds into its record.
  void tally_build(key_type const& key, std::string const& slice_sig,
                   double flops, double exec) noexcept {
    if (parent_) {
      parent_->tally_build(key, slice_sig, flops, exec);
      return;
    }
    if (!recompute_tally_enabled_) return;  // wet path: no-op
    auto& slice = recompute_tally_[key].slices[slice_sig];
    slice.count += 1;     // one more build of this exact (value, slice)
    slice.flops = flops;  // this slice's actual cost (same for repeats)
    slice.exec = exec;    // this slice's actual exec-cost (same for repeats)
  }

  /// Enable/disable the per-node recompute tally (see
  /// recompute_tally_enabled_). Set on the root cache by the dry-run costing
  /// replay; left false everywhere else so tally_build() is a no-op on the wet
  /// eval path.
  void set_recompute_tally_enabled(bool on) noexcept {
    recompute_tally_enabled_ = on;
  }

  /// \return the per-distinct-value build tally accumulated by tally_build()
  ///         on this (root) cache (see recompute_tally_). Read after the replay
  ///         to roll up avoidable recompute per node identity.
  [[nodiscard]] std::unordered_map<
      TreeNode, BuildTally, TreeNodeHasher<TreeNode, force_hash_collisions>,
      TreeNodeEqualityComparator<TreeNode>> const&
  recompute_tally() const noexcept {
    return recompute_tally_;
  }

  /// Sum over alive entries of this cache's own residency (bytes). Unlike
  /// working_set_hwmark() (a high-water max over time), this is the current
  /// live residency at the instant of the call.
  [[nodiscard]] size_t current_residency() const noexcept {
    if (none_alive()) return 0;
    size_t s = 0;
    for (auto const& [k, e] : cache_map_)
      if (e.alive()) s += e.size_in_bytes();
    return s;
  }
  /// current_residency() of this cache plus every ancestor along the scope
  /// chain (parent_), plus -- exactly where the chain walk bottoms out
  /// (parent_ == nullptr) -- the external store's bytes: the total live
  /// residency visible at this scope at one instant, table-owned storage
  /// (the \c CellRegistry, once wired via \c set_external_store) included.
  /// Adding it only at the walk's base, rather than at every recursive
  /// level, is what keeps a single external total from being folded in once
  /// per scope on the chain -- see \c external_store()'s own doc comment.
  [[nodiscard]] size_t chain_residency() const noexcept {
    if (parent_) return current_residency() + parent_->chain_residency();
    return current_residency() + external_residency();
  }

  /// The residency visible at this scope that is NOT this cache's own
  /// entries: every ancestor's \c current_residency() plus the external
  /// store's bytes, i.e. \c chain_residency() less \c
  /// current_residency(). This is what a per-op working-set sample adds on
  /// top of this cache's own bytes (\c log::bytes(cache, ...)).
  ///
  /// \note On a chain-root cache (\c parent_ == nullptr) this is the external
  /// residency alone -- not zero. An op evaluated against the root cache sees
  /// the externally held values (the ordered executor's \c CellRegistry) just
  /// as an op in a nested scope does; asking only the parent for its \c
  /// chain_residency() silently dropped them at the outermost scope.
  [[nodiscard]] size_t outer_residency() const noexcept {
    return parent_ ? parent_->chain_residency() : external_residency();
  }

  /// \return true iff some alive entry on this cache or any ancestor along the
  ///         scope chain physically holds @p value (pointer identity).
  ///         Read-only: unlike access_at() it decays no lifetime. The peak
  ///         trace uses it to skip an operand whose bytes are already counted
  ///         -- locally in \c bytes(cache,...) or up-chain in \c
  ///         chain_residency()
  ///         -- because the operand aliases that resident buffer. A sliced (or
  ///         permuted, or phase-shifted) read of a resident value is a distinct
  ///         buffer with a different pointer, so it is correctly not skipped.
  [[nodiscard]] bool chain_holds(ResultPtr const& value) const noexcept {
    if (!value) return false;
    if (!none_alive())
      for (auto const& [k, e] : cache_map_)
        if (e.holds(value)) return true;
    return parent_ ? parent_->chain_holds(value) : false;
  }

  /// \return the buffers (by pointer identity) that \c chain_holds() would
  ///         report as held: one pass over the chain instead of one per query.
  [[nodiscard]] std::unordered_set<Result const*> chain_held_buffers() const {
    std::unordered_set<Result const*> out;
    for (CacheManager const* c = this; c; c = c->parent_) {
      if (c->none_alive()) continue;
      for (auto const& [k, e] : c->cache_map_)
        if (e.alive()) out.insert(e.buffer());
    }
    return out;
  }

  /// \return true iff @p value's bytes are already part of the residency a
  ///         working-set sample counts at this scope: some alive entry on the
  ///         scope chain holds it (\c chain_holds()), or the external store
  ///         does (\c eval::ExternalStore::holds -- the ordered executor's
  ///         \c CellRegistry). Read-only. The per-op peak trace uses this, not
  ///         \c chain_holds() alone, to decide whether an operand's bytes
  ///         must be added: an operand read whole from the external store is
  ///         the very buffer \c outer_residency() / \c chain_residency()
  ///         already count.
  [[nodiscard]] bool resident(ResultPtr const& value) const noexcept {
    if (!value) return false;
    if (chain_holds(value)) return true;
    auto const* const store = external_store();
    return store && store->holds && store->holds(value);
  }

  /// \return true iff some alive entry on this cache or any ancestor along the
  ///         scope chain physically holds @p value (pointer identity) and that
  ///         entry is either persistent (\c persistent(), never drained --
  ///         survives across evaluations) or has more than one consumer (\c
  ///         max_life_count() > 1) -- i.e. @p value is a shared buffer with at
  ///         least one read still pending (or a resident/persistent home read
  ///         by every consumer), so mutating it in place would corrupt those
  ///         other reads.
  ///
  /// One of the conditions of the in-place \c Sum accumulation (eval.hpp),
  /// which also requires that nobody outside the cache holds the value. It
  /// is strictly the "the accumulator is shared" test:
  /// a private single-use buffer is not reported here, so in-place still fires
  /// for it. Two cases yield a private (unshared) accumulator, both correctly
  /// returning false:
  ///   - a transient running total (freshly allocated by a prior \c sum() /
  ///     \c prod(), never \c store'd) is held by no entry at all; and
  ///   - a single-use CSE entry (\c max_life == 1) moves its buffer out on its
  ///     sole \c entry::access() (\c decay() reaches 0 -> \c
  ///     std::move(data_p)), so once it has been read as an operand it no
  ///     longer \c holds() it -- and even were it somehow still alive, \c
  ///     max_life > 1 excludes it.
  /// A value with a genuine multi-use count (\c max_life > 1, e.g. a
  /// subexpression shared across two roots) is never drained by a single read,
  /// so it stays held and is reported here -- the case the elided \c
  /// SEQUANT_ASSERT could not catch at runtime. A persistent entry
  /// (registered via the \c CacheManager(Iterable&&, PersistencePred) ctor,
  /// e.g. the \c make_batched_scratch path) is also reported even when its
  /// \c max_life == 1: \c entry::access() never drains a persistent entry, so
  /// it stays resident-forever and is shared across the batched replays --
  /// mutating it in place would corrupt every later read. Hence the guard is
  /// \c persistent() or \c max_life > 1, not \c max_life alone.
  /// A held non-persistent single-use entry (\c max_life == 1) is not reported
  /// (it drained its buffer out on its sole read, so it no longer holds it),
  /// keeping in-place enabled for the private common case.
  [[nodiscard]] bool chain_holds_shared(ResultPtr const& value) const noexcept {
    if (!value) return false;
    if (!none_alive())
      for (auto const& [k, e] : cache_map_)
        if (e.holds(value) && (e.persistent() || e.max_life_count() > 1))
          return true;
    return parent_ ? parent_->chain_holds_shared(value) : false;
  }

  ///
  /// @brief Access cached data.
  ///
  /// @param key The key that identifies the cached data.
  /// @return the fetched pointer plus the hop distance (number of parent links
  ///         crossed) to the scope that held it; {nullptr, 0} on a total miss.
  ///
  /// A local entry only "hits" if it is currently holding data; a key
  /// registered locally but never (yet) stored here -- e.g. a hoisted
  /// loop-invariant node whose value lives only at an ancestor level -- is a
  /// local miss just like an unregistered key, and must fall through the
  /// same way. Standalone (parent_ == nullptr) behavior is unchanged: a total
  /// miss returns {nullptr, 0}. The hop distance surfaces the value's lifetime
  /// scope so the caller (Enter-stage slice-on-use) can slice it to exactly the
  /// batch loops the fetch crossed.
  /// @param key the node to look up: any node structurally equal to a keyed
  /// one (the map is probed heterogeneously, see \c CachedValueHasher).
  [[nodiscard]] AccessResult access_at(key_type const& key) noexcept {
    if (auto found =
            eval::LookupMeter::timed([&] { return cache_map_.find(key); });
        found != cache_map_.end()) {
      bool const was_alive = found->second.alive();
      auto data = found->second.access();
      note_alive_change(was_alive, found->second);
      if (data) {
        // Diagnostic (SEQUANT_UT_ACCESS_CLOCK): stamp this genuine local-hit
        // read into the global access clock. No-op when the gate is off.
        eval::AccessClock::stamp(found->first->hash_value());
        eval::BuildMeter::on_read(found->first->hash_value(),
                                  found->second.max_life_count());
        // Nb: size_in_bytes() walks the array; only pay it when metering.
        if (eval::DefUseMeter::enabled())
          eval::DefUseMeter::on_read(found->first->hash_value(),
                                     found->second.size_in_bytes());
        return {data, 0};
      }
    }
    if (!parent_) return {nullptr, 0};
    auto up = parent_->access_at(key);
    return {up.ptr, up.hops + 1};  // count the link we just crossed
  }

  /// @param key The key that identifies the cached data.
  /// @return ResultPtr to Result. Thin forwarder to access_at() that drops the
  ///         hop distance, for the non-batched callers that do not slice.
  ResultPtr access(key_type const& key) noexcept { return access_at(key).ptr; }

  ///
  /// @param key The key to identify the cached data.
  /// @param data The data to be cached.
  /// \return Pointer to the stored data. Implictly accesses the stored data,
  ///         hence, decays the lifetime if the key accesses a decaying cache
  ///         entry. Passing @c key that was not present during construction of
  ///         this CacheManager object, stores nothing, but still returns a
  ///         valid pointer to @c data.
  // Not noexcept: forwards to entry::store(), which is not noexcept (see
  // there).
  [[nodiscard]] ResultPtr store_and_access(key_type const& key,
                                           ResultPtr data) {
    if (auto found =
            eval::LookupMeter::timed([&] { return cache_map_.find(key); });
        found != cache_map_.end()) {
      // Instrumentation (SEQUANT_REBUILD_TRACE, analysis-only): a store onto an
      // entry that is already alive means the value was still resident in cache
      // yet got rebuilt anyway -- a hash-bypassing recompute. Emit the hash and
      // the persistent flag so a persistent (should-never-recompute) value that
      // is nonetheless rebuilt-while-resident is caught. No-op when the gate is
      // off.
      static bool const rebuild_trace =
          std::getenv("SEQUANT_REBUILD_TRACE") != nullptr;
      if (rebuild_trace && found->second.alive())
        std::cerr << "REBUILD-RESIDENT persist=" << found->second.persistent()
                  << " hash=" << key->hash_value() << "\n";
      eval::DefUseMeter::on_store(key->hash_value());
      return store_and_access(found->second, std::move(data));
    }
    return data;
  }

  ///
  /// \brief Check if the key exists in the database: does not check if cache
  ///        exists
  ///
  /// Diagnostic accessor (SEQUANT_EVAL_WARN_CACHE_IDENTITY): the local entry
  /// for \p key as {persistent, max_life, life_c}, or nullopt if none.
  [[nodiscard]] std::optional<std::tuple<bool, size_t, size_t>> entry_state(
      key_type const& key) const noexcept {
    auto found = cache_map_.find(key);
    if (found == cache_map_.end()) return std::nullopt;
    return std::tuple{found->second.persistent(),
                      found->second.max_life_count(),
                      found->second.life_count()};
  }

  [[nodiscard]] bool exists(key_type const& key) const noexcept {
    return cache_map_.find(key) != cache_map_.end();
  }

  ///
  /// \brief Invokes \p fn with a const reference to every registered key.
  ///
  /// Keys are the canonical evaluation-tree nodes registered at construction;
  /// iteration order is unspecified. Use together with persistent()/alive() to
  /// enumerate, e.g., persistent entries that have not been populated yet.
  ///
  template <typename F>
    requires std::invocable<F&, key_type const&>
  void for_each_key(F&& fn) const {
    // The map key is a CachedValue; callers enumerate nodes (key_type), so hand
    // them the node.
    for (auto const& [k, v] : cache_map_) fn(*k);
  }

  /// if the key exists in the database, return the current lifetime count of
  /// the cached data otherwise return -1
  [[nodiscard]] int life(key_type const& key) const noexcept {
    auto iter = cache_map_.find(key);
    auto end = cache_map_.end();
    return iter == end ? -1 : static_cast<int>(iter->second.life_count());
  }

  /// if the key exists in the database, return the maximum lifetime count of
  /// the cached data that implies the maximum number of accesses allowed for
  /// this key before the cache is released. This value was set by the c'tor.
  [[nodiscard]] int max_life(key_type const& key) const noexcept {
    auto iter = cache_map_.find(key);
    auto end = cache_map_.end();
    return iter == end ? -1 : static_cast<int>(iter->second.max_life_count());
  }

  /// \return true iff the key is registered for caching and currently holds
  ///         stored data (i.e. has been stored and not yet drained by its
  ///         final access).
  [[nodiscard]] bool alive(key_type const& key) const noexcept {
    auto iter = cache_map_.find(key);
    return iter != cache_map_.end() && iter->second.alive();
  }

  /// \return true iff @p key is alive (holding data) at this cache or any
  ///         ancestor scope up the parent chain. Non-decrementing (unlike \c
  ///         access_at): a pure residency probe. Used by \c
  ///         make_batched_scratch to decide that a batch-invariant value
  ///         already resident at its home is read from there each batch (the
  ///         parent-chain fall-through), so it is neither registered nor
  ///         rebuilt in the per-batch scratch.
  [[nodiscard]] bool resident_in_chain(key_type const& key) const noexcept {
    if (auto iter =
            eval::LookupMeter::timed([&] { return cache_map_.find(key); });
        iter != cache_map_.end() && iter->second.alive())
      return true;
    return parent_ ? parent_->resident_in_chain(key) : false;
  }

  /// \return true iff the key is registered for caching and classified
  ///         persistent (P: never released on access, survives reset()).
  [[nodiscard]] bool persistent(key_type const& key) const noexcept {
    auto iter = cache_map_.find(key);
    return iter != cache_map_.end() && iter->second.persistent();
  }

  /// \return size in bytes of the data currently held for @p key, or 0 if
  ///         the key is not registered or no data is currently stored.
  [[nodiscard]] size_t entry_size_in_bytes(key_type const& key) const noexcept {
    auto iter = cache_map_.find(key);
    return iter == cache_map_.end() ? 0 : iter->second.size_in_bytes();
  }

  ///
  /// \return The number of entries with life_count greater than zero.
  ///
  [[nodiscard]] size_t alive_count() const noexcept {
    using ranges::views::filter;
    using ranges::views::transform;
    using ranges::views::values;
    return ranges::accumulate(cache_map_                            //
                                  | values                          //
                                  | filter(&entry::alive)           //
                                  | transform(&entry::life_count),  //
                              size_t{0});
  }

  ///
  /// \return Returns the sum of `Result::size_in_bytes` of alive entries.
  ///
  [[nodiscard]] size_t size_in_bytes() const noexcept {
    if (none_alive()) return 0;
    using ranges::views::transform;
    using ranges::views::values;
    return ranges::accumulate(
        cache_map_ | values | transform(&entry::size_in_bytes), size_t{0});
  }

  ///
  /// Get an empty cache manager.
  ///
  static CacheManager empty() noexcept {
    return CacheManager{std::vector<std::pair<TreeNode const*, size_t>>{}};
  }

  // for unit testing
  template <typename T>
  struct access_by;
  template <typename T>
  friend struct access_by;

};  // CacheManager

///
/// \brief Make a cache manager from an iterable of evaluable nodes.
///
/// \param nodes An iterable of eval nodes.
///
/// \param min_repeats Minimum number of repeats for a node to be cached. By
///                    default (1) everything is cached, so use-count tracking
///                    is exact. Pass 2 to
///                    cache only nodes reached more than once, which caches
///                    less and leaves the use counts approximate. Either way
///                    registration costs O(1) per cached node: the cache keys
///                    on the nodes' addresses and copies none of them.
///
/// \return A cache manager. Its keys point into \p nodes, which must outlive
///         it with its nodes in place (see \c CacheManager); the overload
///         below takes a temporary forest and has the cache hold it.
///
/// \see CacheManager
///
template <bool force_hash_collisions = false>
auto cache_manager(meta::eval_node_range auto const& nodes,
                   size_t min_repeats = 1) {
  using TreeNode =
      std::ranges::range_value_t<std::remove_cvref_t<decltype(nodes)>>;
  static_assert(
      std::is_reference_v<std::ranges::range_reference_t<decltype(nodes)>>,
      "cache_manager(): the node range must yield references to nodes (the "
      "cache keys on their addresses)");
  using Hasher = TreeNodeHasher<TreeNode, force_hash_collisions>;
  using Comp = TreeNodeEqualityComparator<TreeNode>;

  // Scan with pointer-based map (low memory)
  std::unordered_map<const TreeNode*, size_t, Hasher, Comp> imed_counts;

  auto imed_visitor = [&imed_counts](auto&& n) -> bool {
    if (auto found = imed_counts.find(&n); found != imed_counts.end()) {
      ++found->second;
      return false;
    }
    imed_counts.emplace(&n, 1);
    return true;
  };

  ranges::for_each(nodes, [&imed_visitor](auto&& tree) {
    tree.visit_internal(imed_visitor);
  });

  // Register the repeated entries by address: no node is copied.
  std::vector<std::pair<TreeNode const*, size_t>> filtered;
  for (auto&& [ptr, count] : imed_counts) {
    if (count >= min_repeats) filtered.emplace_back(ptr, count);
  }

  return CacheManager<TreeNode, force_hash_collisions>{std::move(filtered)};
}

/// \overload A forest passed as a temporary -- a container such as
/// `std::vector{node}`, or a view, which may own its nodes too (e.g.
/// `views::single(node)`) -- is moved into a holder the cache keeps, and the
/// cache is built over that. Holding a view that merely refers to nodes
/// elsewhere is harmless.
template <bool force_hash_collisions = false, typename Nodes>
  requires(meta::eval_node_range<Nodes> && !std::is_lvalue_reference_v<Nodes>)
auto cache_manager(Nodes&& nodes, size_t min_repeats = 1) {
  auto const forest = std::make_shared<Nodes const>(std::move(nodes));
  auto cache = cache_manager<force_hash_collisions>(*forest, min_repeats);
  cache.hold(forest);
  return cache;
}

///
/// \brief Make a cache manager that distinguishes persistent (P) from
///        non-persistent (NP) intermediates, deriving persistence from a
///        solver-supplied volatility predicate and the evaluation DAG.
///
/// A node is *volatile* (V) if its value changes between evaluations (e.g. it
/// depends on the amplitudes being solved). \p is_volatile flags intrinsically
/// volatile nodes (typically the amplitude leaves); volatility is then
/// propagated up the DAG (a node is V iff it is intrinsically volatile or any
/// child is V). Persistence is derived from volatility and the consumer
/// (parent) relationship:
///
///   - V node                       -> NP (released after last use)
///   - NV node with >=1 V consumer   -> P  (the NV/V frontier: constant data
///                                          feeding per-iteration work; kept
///                                          across evaluations)
///   - NV node with no V consumer    -> NP (only feeds other NV nodes, so it is
///                                          absorbed into them and not needed
///                                          across evaluations)
///
/// Only *internal* (non-leaf) nodes are cached: NP nodes that repeat at least
/// \p min_repeats times (the usual CSE rule), plus *all* P nodes regardless of
/// repeat count (a P node is reused across evaluations even if used once each).
///
/// Default footprint accessor for cache_manager: reports zero footprint for
/// every node, so the footprint gate is inert (combined with max_footprint==0).
struct zero_footprint {
  double operator()(auto const&) const noexcept { return 0.; }
};

/// \param nodes the evaluation forest.
/// \param is_volatile `bool(TreeNode const&)`: true if the node is
///        intrinsically volatile. Only its value on leaves matters in practice
///        (volatility propagates up), but it is consulted on every node.
/// \param min_repeats minimum NP repeats to cache (default 1). Pass 2 to
///                    cache only nodes reached more than once, which caches
///                    less and leaves the use counts approximate.
///                    Cost note: 1 registers every internal node, and a cached
///                    node is held in the cache map by value (a deep copy of
///                    its subtree). On the left-leaning Sum-tree binarize
///                    builds for a whole equation the spine has one node per
///                    summand, each with a strictly larger subtree, so
///                    registering all of them costs O(terms^2) nodes -- fine
///                    for a residual (tens of terms), fatal for a UCC BCH
///                    energy (thousands). A forest-descent caller that does not
///                    need the ordered executor's exact use counts should pass
///                    2 there.
/// \param footprint_of `double(TreeNode const&)`: the materialized storage
///        footprint of a node's result (e.g. its element count or byte size).
///        Consulted only when \p max_footprint > 0.
/// \param max_footprint footprint gate: any node whose \p footprint_of exceeds
///        this is NOT cached (neither as an NP repeat nor as a P frontier
///        node), so it is recomputed by each consumer instead of being
///        materialized whole and held. This bounds the peak/sustained footprint
///        of huge intermediates that carry a free large-space index (e.g. a
///        half-transformed DF integral with a free projected-AO index), at the
///        cost of recomputation. 0 (default) disables the gate.
///
/// A node is also refused run-scope residence when it is batch-variant: its
/// cross-occurrence lifetime mask is non-empty (\c !EvalExpr::mask_all_full();
/// this builder itself calls \c stamp_lifetime_masks over \p nodes before the
/// DAG walk below, so the mask is always current here regardless of caller --
/// see \c lifetime_mask.hpp). Such a node is sliced by some enclosing External
/// batch mode in every occurrence, so its value differs per batch of that mode
/// -- caching it whole at run scope would serve a wrong-batch value to a deeper
/// consumer on cache fall-through (the F1 hazard). Only an all-full node (empty
/// mask, including every node on the off path) is admitted.
/// \see CacheManager, cache_manager
template <bool force_hash_collisions = false,
          typename FootprintOf = zero_footprint>
auto cache_manager(meta::eval_node_range auto const& nodes, auto&& is_volatile,
                   size_t min_repeats = 1, FootprintOf footprint_of = {},
                   double max_footprint = 0.)
  requires requires(
      std::ranges::range_value_t<std::remove_cvref_t<decltype(nodes)>> const&
          n) {
    { is_volatile(n) } -> std::convertible_to<bool>;
    { footprint_of(n) } -> std::convertible_to<double>;
  }
{
  // Stamp the cross-occurrence lifetime mask on this same forest before the
  // DAG walk / veto below reads it (the batch-variant veto reads
  // EvalExpr::mask_all_full()). Doing this here -- rather than leaving it to
  // each caller -- makes "mask is current for the veto" an invariant of this
  // builder instead of a per-caller obligation: every caller of this overload
  // (SeQuant's build_dryrun_cache, mpqc's build_cache_manager) is covered
  // uniformly. Unconditional and idempotent; a no-op when the forest carries
  // no External node_slice_mask() stamps (every mask stays empty/all-full), so
  // this never changes behavior on the off path.
  eval::stamp_lifetime_masks(nodes);

  using TreeNode =
      std::ranges::range_value_t<std::remove_cvref_t<decltype(nodes)>>;
  using Hasher = TreeNodeHasher<TreeNode, force_hash_collisions>;
  using Comp = TreeNodeEqualityComparator<TreeNode>;

  // The DAG walk below keys on non-owning pointers into \p nodes, and so does
  // the cache it returns: copying a TreeNode deep-copies its whole subtree
  // (binary_node.hpp), which on the left-leaning Sum-tree of a whole equation
  // (one spine node per summand) costs O(terms^2). \p nodes must therefore be
  // a range of references to nodes that outlive the cache (asserted below;
  // the overload after this one holds a temporary forest). Hasher/Comp are
  // heterogeneous (eval_node_compare.hpp): a pointer key still hashes and
  // compares by node content, so structurally equal nodes dedup exactly as they
  // did with by-value keys.
  static_assert(
      std::is_reference_v<
          std::ranges::range_reference_t<std::remove_cvref_t<decltype(nodes)>>>,
      "cache_manager(): the node range must yield references to "
      "nodes that outlive the cache (the cache keys on their "
      "addresses)");
  using NodePtr = TreeNode const*;
  std::unordered_map<NodePtr, size_t, Hasher, Comp> counts;     // internal uses
  std::unordered_map<NodePtr, bool, Hasher, Comp> volatile_of;  // memoized
  std::unordered_set<NodePtr, Hasher, Comp> persistent;         // NV/V frontier

  // Single DAG walk: count internal-node uses (CSE), memoize volatility
  // bottom-up, and mark the NV/V frontier. Every (parent, child) edge is
  // visited exactly once (children are recursed only on a node's first visit),
  // so a child is marked persistent iff some volatile parent consumes it.
  // Iterative (explicit frame stack), not recursion: the forest's residual /
  // energy is a single in-place Sum tree whose left spine is as deep as the
  // number of summands (thousands for a UCC BCH expansion), and a recursive
  // descent would overflow the call stack here, while merely building the
  // cache. The per-node logic matches the recursive form: the use count is
  // bumped on every visit, children are descended only on a node's first
  // visit, and the frontier is marked from the parent once both children's
  // volatility is known.
  struct Frame {
    TreeNode const* n = nullptr;
    int stage = 0;  //!< 0: descend left, 1: descend right, 2: classify
    bool vl = false;
    bool vr = false;
  };
  std::vector<Frame> stack;
  bool last_v = false;  //!< volatility of the most recently classified node

  // Visit \p n: bump its use count, then answer straight away if it is
  // already classified or is a leaf, else push a frame for it.
  auto const descend = [&](TreeNode const& n) {
    bool const first = !volatile_of.contains(&n);
    if (!n.leaf()) ++counts[&n];  // count this use of an internal node
    if (!first) {
      last_v = volatile_of.at(&n);
      return;
    }
    if (n.leaf()) {
      bool const v = is_volatile(n);
      volatile_of.emplace(&n, v);
      last_v = v;
      return;
    }
    stack.push_back(Frame{.n = &n});
  };

  for (auto&& tree : nodes) {
    descend(tree);
    while (!stack.empty()) {
      std::size_t const top = stack.size() - 1;
      int const stage = stack[top].stage++;
      TreeNode const& n = *stack[top].n;
      if (stage == 0) {
        descend(n.left());
        continue;
      }
      if (stage == 1) {
        stack[top].vl = last_v;
        descend(n.right());
        continue;
      }
      stack[top].vr = last_v;
      bool const vl = stack[top].vl, vr = stack[top].vr;
      bool const v = is_volatile(n) || vl || vr;
      if (v) {  // n is a volatile consumer => its NV internal children are P
        if (!vl && !n.left().leaf()) persistent.insert(&n.left());
        if (!vr && !n.right().leaf()) persistent.insert(&n.right());
      }
      volatile_of.emplace(&n, v);
      last_v = v;
      stack.pop_back();
    }
  }
  // Diagnostic (SEQUANT_CACHE_EXCLUDE_HASHES="h1,h2,..."): never cache the
  // listed node hashes, so a suspected slot can be bisected out at runtime.
  if (char const* ex = std::getenv("SEQUANT_CACHE_EXCLUDE_HASHES")) {
    std::vector<std::size_t> excluded;
    std::string tok;
    for (std::istringstream in{std::string{ex}}; std::getline(in, tok, ',');)
      if (!tok.empty()) excluded.push_back(std::stoull(tok));
    for (auto it = counts.begin(); it != counts.end();) {
      if (std::find(excluded.begin(), excluded.end(),
                    (*it->first)->hash_value()) != excluded.end()) {
        persistent.erase(it->first);
        it = counts.erase(it);
      } else {
        ++it;
      }
    }
  }

  // Cache NP repeats + every P node; persistence = membership in `persistent`.
  // Footprint gate: a node whose result is larger than max_footprint is never
  // cached (so it is recomputed by each consumer rather than materialized whole
  // and held), bounding the footprint of huge free-large-index intermediates.
  // Batch-variant veto ("a batched node cannot be run-scope"): this builder
  // populates the outermost / persistent (run-scope) cache, so it must refuse
  // any node that is batch-variant -- one whose cached value would depend on
  // which batch is live. Such a node is refused for two reasons: caching it
  // whole contradicts the runtime slicing it (and the optimizer pricing it
  // sliced), and -- the F1 safety invariant -- a child batch scratch that
  // misses locally falls through to this cache for any key, so a batch-variant
  // final left here could be served full (wrong-batch) to an inner body. A node
  // is batch-variant iff its cross-occurrence lifetime mask is non-empty (\c
  // !n->mask_all_full(), \c lifetime_mask.hpp) -- some External batch mode (of
  // this node or an enclosing ancestor, over all its occurrences under the
  // canonical meet) slices it, so its value differs per batch of that mode even
  // if it slices nothing itself.
  // A node that is invariant to every batched mode is not vetoed and stays
  // cacheable at run scope -- this is where a hoisted loop-invariant
  // intermediate (all-full mask; or an External-only / no node_slice_mask
  // entry, e.g. gC) lands. Off path (no order-aware annotations, hence no \c
  // stamp_lifetime_masks External stamps): every mask is empty (all-full,
  // \c EvalExpr::sliced_modes() default-constructed), so the veto never fires
  // and every candidate is admitted.
  // Only the selected nodes are copied by value here -- into the cache map and,
  // for the frontier, into the owning set the returned is_persistent closes
  // over. A node that is not cached never pays a (deep) copy.
  std::vector<std::pair<TreeNode const*, size_t>> filtered;
  std::unordered_set<TreeNode const*> persistent_nodes;
  for (auto&& [np, c] : counts) {
    TreeNode const& n = *np;
    bool const is_p = persistent.contains(np);
    if (!(c >= min_repeats || is_p)) continue;
    // Batch-variant: a node whose cross-occurrence lifetime mask is non-empty
    // is sliced by some enclosing external mode in every occurrence => its
    // value differs per batch => refused run-scope residence. all-full (empty
    // mask; incl. the off path) is admitted.
    bool const batch_variant = !n->mask_all_full();
    if (batch_variant ||
        (max_footprint > 0. && footprint_of(n) > max_footprint)) {
      // Not cached => not persistent either: skipping the insert below keeps
      // is_persistent consistent with what is cached.
      continue;
    }
    filtered.emplace_back(np, c);
    if (is_p) persistent_nodes.insert(np);
  }

  // Consulted by the CacheManager constructor alone: the pointer set is
  // dropped once the entries carry their persistence flags.
  auto is_persistent = [&persistent_nodes](TreeNode const& n) {
    return persistent_nodes.contains(&n);
  };
  return CacheManager<TreeNode, force_hash_collisions>{std::move(filtered),
                                                       is_persistent};
}

/// \overload A forest passed as a temporary is moved into a holder the cache
/// keeps, and the cache is built over that (see the min_repeats-only
/// overload).
template <bool force_hash_collisions = false, typename Nodes,
          typename FootprintOf = zero_footprint>
  requires(meta::eval_node_range<Nodes> && !std::is_lvalue_reference_v<Nodes>)
auto cache_manager(Nodes&& nodes, auto&& is_volatile, size_t min_repeats = 1,
                   FootprintOf footprint_of = {}, double max_footprint = 0.)
  requires requires(std::ranges::range_value_t<Nodes> const& n) {
    { is_volatile(n) } -> std::convertible_to<bool>;
    { footprint_of(n) } -> std::convertible_to<double>;
  }
{
  auto const forest = std::make_shared<Nodes const>(std::move(nodes));
  auto cache = cache_manager<force_hash_collisions>(
      *forest, std::forward<decltype(is_volatile)>(is_volatile), min_repeats,
      std::move(footprint_of), max_footprint);
  cache.hold(forest);
  return cache;
}

///
/// \brief Estimates the peak memory required to hold the intermediates that
///        repeat when a Sum is evaluated term by term.
/// \note Reordering the terms in a Sum affects the peak cache memory.
///
/// \param expr A Sum whose terms will be evaluated by reusing intermediates.
/// \param min_repeats Minimum number of repeats for a node to be cached. If not
/// provided, will use the default of \c cache_manager().
/// \return AsyCost object representing the peak memory as a polynomial in
///         the index-space sizes of the stored tensors.
///
AsyCost peak_cache(Sum const& expr,
                   std::optional<size_t> min_repeats = std::nullopt);

}  // namespace sequant

#endif  // SEQUANT_EVAL_CACHE_MANAGER_HPP
