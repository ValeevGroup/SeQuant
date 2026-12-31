#ifndef SEQUANT_EVAL_EVAL_HPP
#define SEQUANT_EVAL_EVAL_HPP

#include <SeQuant/core/eval/fwd.hpp>
#include <SeQuant/core/eval/loop_space_key.hpp>

#include <SeQuant/core/batch_policy.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/eval/backend_array_ops.hpp>
#include <SeQuant/core/eval/cache_manager.hpp>
#include <SeQuant/core/eval/cell_registry.hpp>
#include <SeQuant/core/eval/eval_node.hpp>
#include <SeQuant/core/eval/lifetime_mask.hpp>
#include <SeQuant/core/eval/op_counts.hpp>
#include <SeQuant/core/eval/ordered_dump.hpp>
#include <SeQuant/core/eval/result.hpp>
#include <SeQuant/core/eval/slicing_signature.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/io/serialization/serialization.hpp>
#include <SeQuant/core/logger.hpp>
#include <SeQuant/core/meta.hpp>
#include <SeQuant/core/optimize/optimize.hpp>
#include <SeQuant/core/reserved.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/string.hpp>

#include <range/v3/algorithm/none_of.hpp>
#include <range/v3/range/operations.hpp>

#include <algorithm>
#include <any>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <deque>
#include <iostream>
#include <map>
#include <optional>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <vector>

// Headers for process_rss_bytes() — see log::process_rss_bytes() below.
#if defined(__APPLE__)
#include <mach/mach.h>
#elif defined(__linux__)
#include <unistd.h>
#include <fstream>
#endif

namespace sequant {

namespace log {

using Duration = std::chrono::nanoseconds;

struct Bytes {
  size_t value;
};

/// \return whether the eval trace is being printed (logger level > 0). The
/// eval engine's per-op memory diagnostics (the hwmark working set and the
/// cache total) feed only the trace output, so the standalone functions that
/// compute them -- the cache-aware bytes() overload below and eval()/cache()
/// -- short-circuit when this is false, and are thus computed only when a
/// trace line will actually be emitted.
[[nodiscard]] inline bool printing() noexcept {
  return Logger::instance().eval.level > 0;
}

template <typename T, typename... Ts>
[[nodiscard]] inline auto bytes(T const& arg, Ts const&... args) {
  auto one = [](auto const& a) -> size_t {
    if constexpr (requires {
                    static_cast<bool>(a);
                    a->size_in_bytes();
                  }) {
      // Smart-pointer-like operand: tolerate null so callers (e.g. a unary
      // op's dispatcher, which leaves `right` unevaluated) can
      // pass an empty ResultPtr without an external guard.
      return a ? a->size_in_bytes() : size_t{0};
    } else if constexpr (requires { a->size_in_bytes(); })
      return a->size_in_bytes();
    else
      return a.size_in_bytes();
  };
  return Bytes{(one(arg) + ... + one(args))};
}

/// Cache-aware bytes(): bytes(cache) + bytes(args...), where bytes(cache) sums
/// the (lazily memoized) sizes of the cache's alive entries. This is the
/// working-set/total walk used only to populate the trace's hwmark/total
/// fields, so it short-circuits to 0 when no trace line will be printed --
/// avoiding the per-op walk of every alive entry, which with persistent
/// entries is otherwise paid on every op of every iteration.
template <typename N, bool F, typename... Ts>
[[nodiscard]] inline Bytes bytes(CacheManager<N, F> const& cache,
                                 Ts const&... args) {
  if (!printing()) return Bytes{0};
  return Bytes{cache.size_in_bytes() + (size_t{0} + ... + bytes(args).value)};
}

/// The live working set of one op, in bytes: what a per-op trace event
/// passes to \c CacheManager::note_working_set. It is
///
///   own_bytes + cache.outer_residency() + bytes of each buffer that is not
///                                         already counted
///
/// where \p own_bytes is the evaluating cache's own residency, \c
/// outer_residency() is everything else resident at that scope (the
/// ancestors' entries and the externally held values, i.e. the ordered
/// executor's cell registry -- at the outermost scope too), and the buffers
/// are the op's result and operands. A buffer is skipped when it is null,
/// when \c CacheManager::resident() finds it -- by pointer identity -- among
/// the values the residency already counts (an operand read whole from a
/// cache at any scope, or from the registry), or when it is the same object
/// as an earlier buffer in the list (an in-place result, a value used as
/// both operands). A sliced or permuted read is a distinct buffer and is
/// added. A read through a non-trivial transform (a phase, a conjugation, a
/// time reversal) is a view that owns no bytes; what it reads -- the resident
/// value, a value loaded from disk, a slice -- is the value it holds
/// (Result::held_value), counted below.
///
/// Every sampling site goes through here so the three terms are assembled
/// the same way everywhere. Like the cache-aware \c bytes(), it
/// short-circuits to 0 -- walking no cache and no registry -- when no trace
/// line will be printed.
template <typename N, bool F>
[[nodiscard]] inline size_t working_set_given(CacheManager<N, F> const& cache,
                                              size_t own_bytes,
                                              ResultPtr const& a,
                                              ResultPtr const& b = {},
                                              ResultPtr const& c = {}) {
  if (!printing()) return 0;
  std::array<ResultPtr const*, 3> const buffers{&a, &b, &c};
  size_t total = own_bytes + cache.outer_residency();
  for (std::size_t i = 0; i < buffers.size(); ++i) {
    ResultPtr const& buf = *buffers[i];
    if (!buf || cache.resident(buf)) continue;
    bool repeated = false;
    for (std::size_t j = 0; j < i; ++j)
      repeated = repeated || *buffers[j] == buf;
    if (!repeated) total += buf->size_in_bytes();
  }
  // the values the buffers keep alive beside themselves (a view's or a
  // slice's source its reader took over, Result::held_value): each once, and
  // not when it is one of the buffers or resident
  std::array<ResultPtr, 3> held;
  for (std::size_t i = 0; i < buffers.size(); ++i) {
    if (!*buffers[i]) continue;
    ResultPtr h = (*buffers[i])->held_value();
    if (!h || cache.resident(h)) continue;
    bool counted = false;
    for (std::size_t j = 0; j < buffers.size(); ++j)
      counted = counted || *buffers[j] == h;
    for (std::size_t j = 0; j < i; ++j) counted = counted || held[j] == h;
    if (counted) continue;
    total += h->size_in_bytes();
    held[i] = std::move(h);
  }
  return total;
}

/// \c working_set_given() with the evaluating cache's own residency measured
/// now.
template <typename N, bool F>
[[nodiscard]] inline size_t working_set(CacheManager<N, F> const& cache,
                                        ResultPtr const& a,
                                        ResultPtr const& b = {},
                                        ResultPtr const& c = {}) {
  if (!printing()) return 0;
  return working_set_given(cache, cache.size_in_bytes(), a, b, c);
}

[[nodiscard]] inline auto to_string(Bytes bs) noexcept {
  return std::format("{}B", bs.value);
}

/// \return the process physical-memory footprint, in bytes. On macOS this is
/// `phys_footprint` from `TASK_VM_INFO` — the same accounted footprint Activity
/// Monitor reports in its "Memory" column, and what jetsam limits act on. It
/// excludes shared/reclaimable pages (frameworks, the shared cache, file-backed
/// clean pages), so it is much smaller than the raw resident-set size
/// (`mach_task_basic_info::resident_size`), which double-counts shared text and
/// is what made this column read far larger than Activity Monitor. On Linux we
/// read resident pages from `/proc/self/statm`. Returns 0 on other platforms
/// and on read failure (no exception, so safe to call from logging paths).
/// Cheap (~µs) — intended to be called once per log record.
[[nodiscard]] inline std::size_t process_rss_bytes() noexcept {
#if defined(__APPLE__)
  ::task_vm_info_data_t vm_info{};
  ::mach_msg_type_number_t vm_count = TASK_VM_INFO_COUNT;
  if (::task_info(::mach_task_self(), TASK_VM_INFO,
                  reinterpret_cast<::task_info_t>(&vm_info),
                  &vm_count) == KERN_SUCCESS &&
      vm_count >= TASK_VM_INFO_COUNT) {
    return static_cast<std::size_t>(vm_info.phys_footprint);
  }
  // Fallback: raw resident-set size (larger; includes shared pages).
  ::mach_task_basic_info_data_t info{};
  ::mach_msg_type_number_t count = MACH_TASK_BASIC_INFO_COUNT;
  if (::task_info(::mach_task_self(), MACH_TASK_BASIC_INFO,
                  reinterpret_cast<::task_info_t>(&info),
                  &count) != KERN_SUCCESS) {
    return 0;
  }
  return static_cast<std::size_t>(info.resident_size);
#elif defined(__linux__)
  // /proc/self/statm columns are page counts:
  //   total resident shared text lib data dt
  std::ifstream f("/proc/self/statm");
  std::size_t pages_total = 0, pages_resident = 0;
  if (!(f >> pages_total >> pages_resident)) return 0;
  static const long page_size = ::sysconf(_SC_PAGESIZE);
  if (page_size <= 0) return 0;
  return pages_resident * static_cast<std::size_t>(page_size);
#else
  return 0;
#endif
}

/// Convenience wrapper around process_rss_bytes() returning a Bytes.
[[nodiscard]] inline Bytes rss() noexcept { return Bytes{process_rss_bytes()}; }

/// type of data or operation
enum struct EvalMode : std::uint8_t {
  Constant,
  Variable,
  Power,
  Tensor,
  Permute,
  Product,
  MultByPhase,
  Sum,
  SumInplace,
  RealPart,
  ImagPart,
  Symmetrize,
  Antisymmetrize,
  ElementwisePower,
  Broadcast,
  Unknown
};

[[nodiscard]] EvalMode eval_mode(meta::eval_node auto const& node) {
  if (node.leaf()) {
    return node->is_constant()   ? EvalMode::Constant
           : node->is_variable() ? EvalMode::Variable
           : node->is_power()    ? EvalMode::Power
           : node->is_tensor()   ? EvalMode::Tensor
                                 : EvalMode::Unknown;
  } else {
    return node->is_product()                     ? EvalMode::Product
           : node->is_sum()                       ? EvalMode::Sum
           : node->op_type() == EvalOp::Adjoint   ? EvalMode::Permute
           : node->op_type() == EvalOp::Power     ? EvalMode::ElementwisePower
           : node->op_type() == EvalOp::Broadcast ? EvalMode::Broadcast
           : node->op_type() == EvalOp::RealPart  ? EvalMode::RealPart
           : node->op_type() == EvalOp::ImagPart  ? EvalMode::ImagPart
                                                  : EvalMode::Unknown;
  }
}

[[nodiscard]] constexpr auto to_string(EvalMode mode) noexcept {
  return (mode == EvalMode::Constant)           ? "Constant"
         : (mode == EvalMode::Variable)         ? "Variable"
         : (mode == EvalMode::Power)            ? "Power"
         : (mode == EvalMode::Tensor)           ? "Tensor"
         : (mode == EvalMode::Permute)          ? "Permute"
         : (mode == EvalMode::Product)          ? "Product"
         : (mode == EvalMode::MultByPhase)      ? "MultByPhase"
         : (mode == EvalMode::Sum)              ? "Sum"
         : (mode == EvalMode::SumInplace)       ? "SumInplace"
         : (mode == EvalMode::RealPart)         ? "RealPart"
         : (mode == EvalMode::ImagPart)         ? "ImagPart"
         : (mode == EvalMode::Symmetrize)       ? "Symmetrize"
         : (mode == EvalMode::Antisymmetrize)   ? "Antisymmetrize"
         : (mode == EvalMode::ElementwisePower) ? "ElementwisePower"
         : (mode == EvalMode::Broadcast)        ? "Broadcast"
                                                : "??";
}

enum struct CacheMode : std::uint8_t { Store, Access, Release };

[[nodiscard]] constexpr auto to_string(CacheMode mode) noexcept {
  return (mode == CacheMode::Store)    ? "Store"
         : (mode == CacheMode::Access) ? "Access"
                                       : "Release";
}

enum struct TermMode : std::uint8_t { Begin, End };

[[nodiscard]] constexpr auto to_string(TermMode mode) noexcept {
  return (mode == TermMode::Begin) ? "Begin" : "End";
}

/// One log record per eval op. Line format:
///
// clang-format off
/// Eval | <mode> | <time> | [left=L | right=R |] result=X | alloc=A | hw=H | rss=R | [<heap suffix> |] <label>
// clang-format on
///
/// Which fields are set depends on the op's arity:
///
///   mode                                          | left/right | alloc
///   ----------------------------------------------+------------+--------
///   Constant / Variable / Tensor (leaf)           | —          | result
///   Permute / MultByPhase /                       | —          | result
///     Symmetrize / Antisymmetrize                 |            |
///   SumInplace                                    | —          | 0B
///   Sum / Product                                 | set        | result
///
/// Only Sum and Product set left/right, since their operand sizes can
/// differ from the result. Other modes omit those fields rather than
/// zeroing them, so a logged 0B always means an empty buffer.
///
/// mem_result is the size of the buffer the op produces; for SumInplace
/// it's the size of the accumulator after the add. mem_alloc is what the
/// op allocated — equal to mem_result everywhere except SumInplace,
/// which writes into the accumulator and allocates nothing.
///
/// mem_hwmark is the eval engine's high-water mark: the running maximum,
/// over all ops since the cache was last reset, of the per-op live working
/// set
///
///   bytes(cache) + outer residency + bytes of the result and of each
///                                    operand not already counted
///
/// assembled by log::working_set() (see there for what "already counted"
/// means: an operand read full from a cache at any scope, or from the
/// ordered executor's cell registry, is counted once via the residency).
/// It is reported as a running max so it is
/// monotonically non-decreasing within one evaluation — the peak memory the
/// engine reaches — rather than the instantaneous per-op working set, which
/// oscillates as the cache fills and drains. The max is held by the
/// CacheManager and cleared by CacheManager::reset() (called per term), so
/// each term reports its own peak.
///
/// rss is the process physical-memory footprint measured immediately before
/// the record is emitted (`phys_footprint` via `TASK_VM_INFO` on macOS — the
/// value Activity Monitor's "Memory" column shows; resident pages from
/// `/proc/self/statm` on Linux; 0 on other platforms). Use it to triage
/// memory held outside the eval engine — long-lived tensors not in the
/// cache, runtime/library overhead, allocator fragmentation. mem_hwmark and
/// rss diverge by roughly that "everything else" component.
struct EvalStat {
  EvalMode mode;
  Duration time;
  Bytes mem_result{};
  Bytes mem_alloc{};
  Bytes mem_hwmark{};
  std::optional<Bytes> mem_left{};
  std::optional<Bytes> mem_right{};
};

struct CacheStat {
  CacheMode mode;
  size_t key;
  int curr_life, max_life;
  size_t num_alive;
  Bytes entry_memory;
  Bytes total_memory;
};

template <typename Arg, typename... Args>
void log(Arg const& arg, Args const&... args) {
  auto& l = Logger::instance();
  if (l.eval.level > 0) write_log(l, arg, std::format(" | {}", args)..., '\n');
}

template <typename... Args>
auto eval(EvalStat const& stat, Args const&... args) {
  if (!printing()) return;  // nothing to format/emit; skip rss() and formatting
  auto const result_s = std::format("result={}", to_string(stat.mem_result));
  auto const alloc_s = std::format("alloc={}", to_string(stat.mem_alloc));
  auto const hw_s = std::format("hw={}", to_string(stat.mem_hwmark));
  // Reduce this rank's RSS to the value to report (e.g. sum over ranks = true
  // total app memory). This runs on every rank (printing() is level>0,
  // identical across ranks), so an injected collective reducer is matched.
  auto const rss_local = process_rss_bytes();
  auto const& rss_reduce = Logger::instance().eval.rss_reduce;
  auto const rss_s = std::format(
      "rss={}",
      to_string(Bytes{rss_reduce ? rss_reduce(rss_local) : rss_local}));
  // Optional backend-supplied suffix (already reduced across ranks); omitted
  // entirely when the hook is unset or returns empty.
  auto const& heap_stats = Logger::instance().eval.heap_stats;
  auto const heap_s = heap_stats ? heap_stats() : std::string{};
  auto emit = [&](auto const&... trailer) {
    if (stat.mem_left) {
      SEQUANT_ASSERT(stat.mem_right);
      log("Eval",                                               //
          to_string(stat.mode),                                 //
          stat.time,                                            //
          std::format("left={}", to_string(*stat.mem_left)),    //
          std::format("right={}", to_string(*stat.mem_right)),  //
          result_s, alloc_s, hw_s, rss_s,                       //
          trailer...);
    } else {
      log("Eval",                //
          to_string(stat.mode),  //
          stat.time,             //
          result_s, alloc_s, hw_s, rss_s, trailer...);
    }
  };
  if (heap_s.empty())
    emit(args...);
  else
    emit(heap_s, args...);
}

template <typename... Args>
auto cache(CacheStat const& stat, Args const&... args) {
  log("Cache",                                                   //
      to_string(stat.mode),                                      //
      std::format("key={}", stat.key),                           //
      std::format("life={}/{}", stat.curr_life, stat.max_life),  //
      std::format("alive={}", stat.num_alive),                   //
      std::format("entry={}", to_string(stat.entry_memory)),     //
      std::format("total={}", to_string(stat.total_memory)),     //
      args...);
}

template <typename N, bool F, typename... Args>
auto cache(N const& node, CacheManager<N, F>& cm, Args const&... args) {
  if (!printing()) return;  // skip the entry/total size walks and formatting
  using CacheMode::Access;
  using CacheMode::Release;
  using CacheMode::Store;
  auto const key = hash::value(*node);
  auto const cur_l = cm.life(node);
  auto const max_l = cm.max_life(node);
  bool const release = cur_l == 0;
  bool const store = cur_l + 1 == max_l;
  cache(CacheStat{.mode = store     ? Store
                          : release ? Release
                                    : Access,
                  .key = key,
                  .curr_life = cur_l,
                  .max_life = max_l,
                  .num_alive = cm.alive_count(),
                  .entry_memory = {cm.entry_size_in_bytes(node)},
                  .total_memory = {bytes(cm)}},
        args...);
}

inline auto term(TermMode mode, std::string_view term) {
  log("Term", to_string(mode), term);
}

/// Invoke the optional post-op memory-release hook
/// (Logger::eval.release_memory) if set. Called after each freshly evaluated op
/// regardless of trace level, so a large transient's freed pages can be
/// returned before the next op allocates. The injected hook self-throttles;
/// empty hook = no-op.
inline void release_after_op() {
  if (auto const& rel = Logger::instance().eval.release_memory; rel) rel();
}

[[nodiscard]] auto label(meta::eval_node auto const& node) {
  // Guard on the structural leaf() (no children), not the semantic
  // node->is_primary(): a non-primary leaf (a constant/variable leaf, or any
  // leaf whose expr is not a primary tensor) is is_primary()==false yet has no
  // children, so the else branch's node.left()/node.right() would throw
  // (checked_ptr_access) -- the trace-only crash that fails every eval test
  // under SEQUANT_EVAL_TRACE.
  return node.leaf() ? node->label()
                     : std::format("{} {} {} -> {}", node.left()->label(),
                                   (node->is_product() ? "*"
                                    : node->is_sum()   ? "+"
                                                       : "??"),  //
                                   node.right()->label(), node->label());
}

/// Scope annotation for the batch-loop enter/leave markers (and reused by
/// slice_home_annot): the IndexBasis::base_key()s of the currently-open batch
/// loops, outermost-first, e.g. `scope={i,i,K}`. \p active is a CacheManager
/// batch_context() -- a sequence of {Index mode, element-range} entries.
template <typename BatchContext>
std::string scope_annot(BatchContext const& active) {
  std::string scope;
  for (auto const& e : active) {
    if (!scope.empty()) scope += ",";
    scope += toUtf8(eval::loop_space_key(e.axis));
  }
  return std::format("scope={{{}}}", scope);
}

/// Per-op slice/home-scope metadata, reported identically for the forest
/// evaluator and the ordered (DAG) executor so their traces diff cleanly:
///   canon=[<canon_indices full_labels>] sliced=[<ordinal>:<base_key> ...]
///   scope={..}
/// - canon = node->canon_indices() full_labels: This occurrence's array layout
///   (labels are valid here -- they identify the layout the ordinals index).
/// - sliced = this node's own batched modes -- its \c sliced_modes() stamp --
///   as `p:base_key` at each stamped mode's canonical position p.
///   Ordinal:basis-key only -- never a bare label (labels are tree-scoped;
///   ordinals are DAG-safe). This is the value's truthful batched set, not a
///   key-match against the open loops (which would misleadingly flag every
///   same-key mode, e.g. a spectator's contracted occ under an occ loop).
/// - scope = the open loops, outer..inner (see scope_annot).
template <meta::eval_node Node, typename BatchContext>
std::string slice_home_annot(Node const& node, BatchContext const& active) {
  std::string canon, sliced;
  auto const& idxs = node->canon_indices();
  for (auto const& ix : idxs) {
    canon += toUtf8(ix.full_label());
    canon += " ";
  }
  container::svector<std::size_t> spos;
  for (auto const& sm : node->sliced_modes())
    if (auto const p = index_position(node, sm);
        p && std::find(spos.begin(), spos.end(), *p) == spos.end())
      spos.push_back(*p);
  std::sort(spos.begin(), spos.end());
  for (auto const p : spos)
    sliced += std::format("{}:{} ", p,
                          toUtf8(std::wstring(idxs[p].basis().base_key())));
  auto annot = std::format("canon=[{}] sliced=[{}] {}", canon, sliced,
                           scope_annot(active));
  // Append any schedule-derived per-node metadata (e.g. the value's home
  // scope + use scopes -- properties the running annotation cannot see). Empty
  // provider => nothing appended => the base annotation as it stands.
  if (auto const& nm = Logger::instance().eval.node_meta; nm)
    annot += " " + nm(node->hash_value());
  return annot;
}

/// Enriched node-info trailer for trace emission: the node label (see the
/// single-arg overload) followed by the per-op slice/home-scope metadata (see
/// slice_home_annot), so every compute and cache-read trace line carries which
/// of the node's modes are sliced by the active batch loops and the loop-nest
/// scope. Centralized here so the forest and DAG paths reach it uniformly
/// through the one node-info trailer. Only invoked under printing() (at the
/// trace emission sites), so the canon/sliced formatting cost is trace-only.
template <meta::eval_node Node, typename BatchContext>
[[nodiscard]] std::string label(Node const& node, BatchContext const& active) {
  return std::format("{} {}", label(node), slice_home_annot(node, active));
}

}  // namespace log

// implementation details of the eval engine; prefer sequant::detail over an
// unnamed namespace in a header (see CppCoreGuidelines SF.21)
namespace detail {

///
/// Invokes @c fun that returns void on the arguments @c args and returns the
/// time duration as @c std::chrono::duration<double>.
template <typename F, typename... Args>
[[nodiscard]] log::Duration timed_eval_inplace(F&& fun, Args&&... args)
  requires(std::is_invocable_r_v<void, F, Args...>)
{
  using Clock = std::chrono::high_resolution_clock;
  auto tstart = Clock::now();
  std::forward<F>(fun)(std::forward<Args>(args)...);
  auto tend = Clock::now();
  return {tend - tstart};
}

template <typename T>
constexpr bool is_cache_manager_v = false;

template <typename N, bool F>
constexpr bool is_cache_manager_v<CacheManager<N, F>> = true;

// True if any of Args is a CacheManager. The fold over `||` is well-defined
// (and false) for an empty pack, so there is no tuple_element underflow to
// guard against. Used to keep the variadic cache-appending
// evaluate()/evaluate_impl() forwarders below from matching a call that already
// carries a cache -- e.g. the scope-executor overload
// evaluate(forest, policy, layout, leaf, cache, mode_order, guard), whose
// CacheManager is not the last argument. A last-argument-only check would fire
// on that overload, append a second cache, and fail to resolve.
template <typename... Args>
concept any_type_is_cache_manager =
    (... || is_cache_manager_v<std::remove_cvref_t<Args>>);

template <typename... Args>
auto&& arg0(Args&&... args) {
  return std::get<0>(std::forward_as_tuple(std::forward<Args>(args)...));
}

auto&& node0(auto&& val) { return std::forward<decltype(val)>(val); }
auto&& node0(std::ranges::range auto&& rng) {
  return ranges::front(std::forward<decltype(rng)>(rng));
}

enum struct CacheCheck : std::uint8_t { Checked, Unchecked };

}  // namespace detail

enum struct Trace : std::uint8_t {
  On,
  Off,
  Default =
#ifdef SEQUANT_EVAL_TRACE
      On
#else
      Off
#endif
};
static_assert(Trace::Default == Trace::On || Trace::Default == Trace::Off);

// implementation details of the eval engine; prefer sequant::detail over an
// unnamed namespace in a header (see CppCoreGuidelines SF.21)
namespace detail {
[[nodiscard]] consteval bool trace(Trace t) noexcept { return t == Trace::On; }
}  // namespace detail

/// \brief A default mode to batch the subtree at \p node over: the contracted
/// index (see contracted_indices) that satisfies \p accept, choosing the one
/// with the largest extent (IndexBasis::extent()) -- typically the
/// auxiliary/RI index, whose elimination most reduces the peak intermediate.
///
/// \param accept a predicate `bool(Index const&)` selecting which contracted
///        indices are eligible to batch over (e.g. only those in a given
///        IndexSpace). This lets a caller scope batching to specific modes.
/// \return nullopt if no contracted index satisfies \p accept.
template <typename IndexPredicate>
[[nodiscard]] inline std::optional<Index> batch_axis(
    meta::eval_node auto const& node, IndexPredicate const& accept) {
  std::optional<Index> best;
  for (Index const& ix : contracted_indices(node)) {
    if (!accept(ix)) continue;
    if (!best || best->basis().extent() < ix.basis().extent()) best = ix;
  }
  return best;
}

/// \overload Batches over any contracted index (largest extent).
[[nodiscard]] inline std::optional<Index> batch_axis(
    meta::eval_node auto const& node) {
  return batch_axis(node, [](Index const&) { return true; });
}

// index_position() lives in SeQuant/core/eval/slicing_signature.hpp (shared
// with the hoist path) and is available here through that include.

/// \return the first leaf in the subtree rooted at \p node whose canonical
///         indices contain \p ix, paired with the position of \p ix there; or
///         nullopt if no such leaf. Used to learn \p ix's tile structure from
///         a tensor that carries it.
template <typename Node>
[[nodiscard]] std::optional<std::pair<Node, std::size_t>> find_leaf_carrying(
    Node const& node, Index const& ix) {
  if (node.leaf()) {
    if (auto const p = index_position(node, ix)) return std::pair{node, *p};
    return std::nullopt;
  }
  if (auto found = find_leaf_carrying(node.left(), ix)) return found;
  return find_leaf_carrying(node.right(), ix);
}

///
/// \tparam EvalTrace If Trace::On, trace is written to the logger's stream.
///                   Default is to follow Trace::Default, which is itself
///                   equal to Trace::On or Trace::Off.
/// \tparam Cache If CacheCache::Checked (default) the root \p node is looked up
///               in \p cache before evaluating; a hit short-circuits it. Child
///               nodes are always evaluated Checked. Unchecked skips the lookup
///               for the root only.
///
/// \note The traversal is iterative: it maintains its own explicit work stack
///       (a `std::deque` of frames) rather than recursing, so evaluation depth
///       is bounded by the heap, not the C++ call stack. This keeps deep trees
///       (e.g. a Sum or product chain with thousands of operands) stack-safe.
///       Custom-evaluator interception is preserved exactly: it is consulted
///       when a frame is first visited and a non-null result short-circuits the
///       subtree (its children are never pushed), so subtree pruning -- the
///       mechanism batched eval relies on -- is unaffected.
///
/// \param node A node that can be evaluated using \p leaf_evaluator as the leaf
///             evaluator.
/// \param leaf_evaluator The leaf evaluator that satisfies
///           `meta::leaf_node_evaluator<Node, F>`.
/// \param cache The cache for common sub-expression elimination.
/// \return Evaluated result as ResultPtr.
///
// The tree-walking evaluation engine, and the forest-descent path's own: the
// batched forest evaluator re-enters this (evaluate_impl), never `evaluate`,
// so `evaluate` reads as the single outermost call and the whole batched
// recursion is contained in evaluate_impl. External callers use the thin
// `evaluate` overloads (below); internal re-entries (the scatter/contraction
// per-block re-evaluations and the hoisted-invariant builds) call
// evaluate_impl directly. The ordered (table-driven) executor does not come
// through here at all -- it computes each cell from its own table reads (\c
// eval::detail::compute_cell, ordered_executor.hpp), sharing this file's
// per-op kernels (apply_one_op_traced, sum_in_place_traced, fetch_leaf_traced,
// apply_canon_transform, try_custom_eval, note_fresh_build) rather than this
// stack machine.

namespace detail {
/// \return the enclosing batch loop of \p bctx over \p ix, the mode a batch
///         loop slices wherever a node carries it; null if no enclosing loop
///         is over \p ix
[[nodiscard]] inline BatchContextEntry const* batch_loop_of(
    container::svector<BatchContextEntry> const& bctx, Index const& ix) {
  for (auto const& e : bctx)
    if (e.axis == ix) return &e;
  return nullptr;
}

/// \return the element range of the enclosing batch loop of \p bctx over
///         \p ix (batch_loop_of); nullopt if no enclosing loop is over \p ix
[[nodiscard]] inline std::optional<std::pair<std::size_t, std::size_t>>
batch_range_of(container::svector<BatchContextEntry> const& bctx,
               Index const& ix) {
  if (auto const* e = batch_loop_of(bctx, ix)) return e->range;
  return std::nullopt;
}
}  // namespace detail

/// \brief The single-op compute kernel.
///
/// \details The raw op applied to already-evaluated operand results, dispatched
/// by \p node's op type, with the contraction annotation computed from \p node.
/// Value-in, value-out: it takes the operands' \c Result buffers and returns
/// the op's raw result, touching no cache and no value identity. It is exactly
/// the innermost `left->adjoint/pow/broadcast/sum/prod(...)` compute that both
/// the tree-walking \c evaluate_impl and the value/occurrence-driven ordered
/// executor perform, so both reach the op through this one function. Not
/// handled here (all caller-side): a leaf (a \c leaf_evaluator fetch, not an
/// op), the shaped-product hook (the caller calls this only when the hook
/// declines), \c apply_phase + store, the in-place-Sum fast path, and all tally
/// / trace / timing / \c last_op_flops sentinel.
///
/// \param aops the backend array-ops, which shape the modes an
///        EvalOp::Broadcast node adds to its operand
/// \param bctx the enclosing batch loops: a mode a Broadcast node adds is
///        restricted to the current batch of the loop over it
/// \throw Exception if \p node is an EvalOp::Broadcast node and \p aops is
///        null
/// \brief Whether \p node is a unary IR op (EvalOp::RealPart / ImagPart):
///        only its left operand is evaluated; the right child
///        is the Constant(1) sentinel kept to preserve FullBinaryNode's
///        invariant.
template <meta::can_evaluate Node>
[[nodiscard]] bool unary_op(Node const& node) noexcept {
  return node->is_unary_op();
}

template <meta::can_evaluate Node>
[[nodiscard]] ResultPtr apply_one_op(
    Node const& node, ResultPtr const& left_operand,
    ResultPtr const& right_operand, BackendArrayOps const* aops,
    container::svector<BatchContextEntry> const& bctx) {
  // an operand evaluated lazily (Result::is_lazy) is read whole first: the
  // operations act on values held in memory
  auto const load = [](ResultPtr const& r) {
    return r && r->is_lazy() ? r->in_memory() : r;
  };
  ResultPtr const left = load(left_operand);
  ResultPtr const right = load(right_operand);
  if (node->is_unary_op()) {
    // Unary Re/Im over the left operand; the right child is the Constant{1}
    // sentinel that keeps FullBinaryNode's two-children invariant (never
    // evaluated: a unary node's right is null here).
    switch (*node->op_type()) {
      case EvalOp::RealPart:
        return left->real_part();
      case EvalOp::ImagPart:
        return left->imag_part();
      default:
        SEQUANT_ABORT("apply_one_op: unhandled unary op");
    }
  }
  if (node->op_type() == EvalOp::Broadcast) {
    if (!aops)
      throw Exception(
          "evaluate: a Broadcast node needs BackendArrayOps "
          "(CacheManager::set_array_ops) to shape its result");
    // one rank-1 range per mode the operand lacks, in the node's mode order
    auto const& operand_indices = node.left()->canon_indices();
    container::svector<ResultPtr> new_mode_ranges;
    for (Index const& ix : node->canon_indices()) {
      if (std::ranges::find(operand_indices, ix) != operand_indices.end())
        continue;
      ResultPtr range = aops->make_zeros({ix});
      if (auto const* loop = detail::batch_loop_of(bctx, ix))
        range = slice_by_loop(*range, 0, *loop);
      new_mode_ranges.push_back(std::move(range));
    }
    std::array<std::any, 2> const ann{node.left()->annot(), node->annot()};
    return left->broadcast(ann, new_mode_ranges);
  }
  if (node->op_type() == EvalOp::Adjoint) {
    // Unary: only the left operand; the right child is the Constant(1)
    // sentinel.
    // the adjoint is the conjugating bra-ket swap of the leaf transform model
    std::array<std::any, 2> const adj_ann{node.left()->annot(), node->annot()};
    return left->apply_transform(
        CanonTransform{.conj = true, .braket_swap = true}, adj_ann);
  }
  // Unary as well: element-wise, in the operand's layout.
  if (node->op_type() == EvalOp::Power) return left->pow(power_exponent(node));
  std::array<std::any, 3> const ann{node.left()->annot(), node.right()->annot(),
                                    node->annot()};
  if (node->op_type() == EvalOp::Sum) return left->sum(*right, ann);
  SEQUANT_ASSERT(node->op_type() == EvalOp::Product);
  bool const de_nest =
      node.left()->tot() && node.right()->tot() && !node->tot();
  auto const de_nest_flag = de_nest ? DeNest::True : DeNest::False;
  // a leaf that is a Kronecker delta of two plain indices that can refer to
  // the same state: the element coordinates of two disjoint spaces say
  // nothing of that (orbitals of either spin are numbered alike)
  auto const kronecker = [](auto const& child) {
    if (!child.leaf() || !child->is_tensor()) return false;
    auto const& t = child->as_tensor();
    return t.label() == reserved::kronecker_label() &&
           ranges::none_of(t.const_braketaux(), &Index::has_proto_indices) &&
           !disjoint(t.bra()[0].space(), t.ket()[0].space());
  };
  // of two Kronecker deltas, the right one is the delta of the product
  if (kronecker(node.right()))
    return left->prod_with_kronecker(*right, ann, de_nest_flag);
  if (kronecker(node.left()))
    return right->prod_with_kronecker(*left, {ann[1], ann[0], ann[2]},
                                      de_nest_flag);
  return left->prod(*right, ann, de_nest_flag);
}

namespace detail {
/// Diagnostic support for SEQUANT_EVAL_WARN_CACHE_IDENTITY (see
/// evaluate_impl's check_identity): the first node stored under each slot.
inline bool identity_storers_on() {
  static bool const on =
      std::getenv("SEQUANT_EVAL_WARN_CACHE_IDENTITY") != nullptr;
  return on;
}
inline std::map<std::size_t, std::string>& identity_storers() {
  static std::map<std::size_t, std::string> m;
  return m;
}
}  // namespace detail

namespace detail {
/// \return the positions of the modes of \p nd that the forest-descent batch
///         loops \p loops slice: those whose index is the exact axis of a
///         loop (as \c slice_to_use slices them); a loop without an exact axis
///         (the ordered executor's) slices by the positions its cells
///         declare, which its caller passes instead
template <meta::can_evaluate Node>
[[nodiscard]] container::svector<std::size_t> exact_sliced_positions(
    Node const& nd, container::svector<BatchContextEntry> const& loops) {
  container::svector<std::size_t> result;
  auto const& indices = nd->canon_indices();
  for (std::size_t k = 0; k != indices.size(); ++k)
    for (auto const& loop : loops)
      if (loop.exact_axis && *loop.exact_axis == indices[k]) {
        result.push_back(k);
        break;
      }
  return result;
}

/// \throw SlicedTimeReversalImage if \p tr exchanges the halves (an entry
///        of its time reversal that is not HalfExchange::None) of a mode of
///        \p nd at one of the positions \p sliced, along which the value is
///        a slice, unless \p doublets declares that mode a doublet block
///        (DoubletBlock: the slice of a batch loop over a doublet axis, an up
///        block joined with its down partner block): the halves exchanged
///        inside a contiguous block are not the time reversal, those of a
///        doublet block are
template <meta::can_evaluate Node>
void check_unsliced_exchange(Node const& nd, CanonTransform const& tr,
                             std::span<std::size_t const> sliced,
                             std::span<DoubletBlock const> doublets = {}) {
  if (!tr.time_reversed) return;
  for (auto const k : sliced) {
    if (k >= tr.time_reversed->size())
      throw Exception(
          "check_unsliced_exchange: a sliced position beyond the modes of the "
          "node");
    if ((*tr.time_reversed)[k] != HalfExchange::None &&
        std::ranges::none_of(
            doublets, [k](DoubletBlock const& d) { return d.mode == k; }))
      throw SlicedTimeReversalImage(
          "a value read or stored as a time-reversal image (" + nd->label() +
              ") is sliced along a Kramers-union mode the time reversal "
              "exchanges (" +
              toUtf8(nd->canon_indices()[k].full_label()) + ")",
          nd->canon_indices()[k]);
  }
}

/// \throw Exception if a node of the tree \p root is read as a time-reversal
///        image that exchanges the halves of a mode whose index is the axis
///        of one of \p loops: the leaves of a tree evaluated inside those
///        loops are sliced along their axes (by label, as the batched
///        evaluator's sliced leaf evaluator slices them), and so is every mode
///        of an intermediate that carries one
template <meta::can_evaluate Node>
void check_unsliced_subtree(
    Node const& root, container::svector<BatchContextEntry> const& loops) {
  if (loops.empty()) return;
  root.visit(
      [&loops](Node const& n) {
        auto const& tr = n->canon_transform();
        if (!tr.time_reversed) return;
        container::svector<std::size_t> at;
        auto const& ix = n->canon_indices();
        for (std::size_t k = 0; k != ix.size(); ++k)
          for (auto const& loop : loops)
            if (loop.axis == ix[k]) {
              at.push_back(k);
              break;
            }
        check_unsliced_exchange(n, tr, {at.data(), at.size()});
      },
      TreeTraversal::PreOrder);
}

/// \return \p res read through \p tr as the value of \p nd: the time
///         reversal first (BackendArrayOps::time_reverse, over the modes of
///         \p nd; one that exchanges no halves is the conjugation alone and
///         needs no backend op), then the phase, the conjugation and the
///         bra<->ket relabeling (Result::apply_transform); \p res itself if
///         \p tr is trivial or \p res is null
/// \param sliced the positions of the modes of \p nd along which \p res is,
///        or the result is to be, a slice (see check_unsliced_exchange)
/// \param doublets the doublet blocks among them (see
///        check_unsliced_exchange), declared to the backend's time reversal
/// \throw std::runtime_error if \p tr is a time reversal that exchanges the
///        halves of a mode and \p aops has no time_reverse
/// \throw Exception if a mode \p tr exchanges is sliced and is no doublet
///        block
template <meta::can_evaluate Node>
[[nodiscard]] ResultPtr transform_result(
    Node const& nd, ResultPtr res, CanonTransform tr,
    BackendArrayOps const* aops, std::span<std::size_t const> sliced = {},
    std::span<DoubletBlock const> doublets = {}) {
  if (!res || tr.trivial()) return res;
  // a time reversal that exchanges no halves is the conjugation alone
  if (tr.time_reversed &&
      std::ranges::all_of(*tr.time_reversed, [](HalfExchange h) {
        return h == HalfExchange::None;
      })) {
    tr.conj = !tr.conj;
    tr.time_reversed.reset();
    if (tr.trivial()) return res;
  }
  if (tr.time_reversed) {
    check_unsliced_exchange(nd, tr, sliced, doublets);
    if (!aops || !aops->time_reverse)
      throw std::runtime_error(
          "a node read as a time-reversal image: no "
          "BackendArrayOps::time_reverse installed on the eval cache "
          "(CacheManager::set_array_ops)");
    res = aops->time_reverse(
        *res, nd->canon_indices(), *tr.time_reversed,
        container::svector<DoubletBlock>(doublets.begin(), doublets.end()));
    tr.time_reversed.reset();
    if (tr.trivial()) return res;
  }
  std::array<std::any, 2> const ann{std::any{nd->annot()},
                                    std::any{nd->annot()}};
  return res->apply_transform(tr, ann);
}
}  // namespace detail

/// \brief The value \p res of a node turned into the array stored for it:
///        the inverse of the node's whole CanonTransform, with none of the
///        trace or peak bookkeeping \c apply_canon_transform carries.
///
/// \details The conversion the storage sites perform: a cell, a cache slot
/// and a hoist slot hold the canonical orientation of a value while a
/// production hands up the node's own oriented one. The phase, the
/// conjugation and the bra<->ket relabeling are involutions, a time reversal
/// is not (F o F = -1 per mode it exchanges with a sign), so a store applies
/// the inverse (see inverse(CanonTransform)) and a read the transform. The
/// reading side goes through \c apply_canon_transform, where the transient
/// second buffer belongs on the peak monitor, or \c read_canon_orientation.
///
/// A null \p res passes through untouched and is never dereferenced -- a
/// missing result is diagnosed where it is read -- and so does a trivial
/// transform, with no allocation.
/// \param aops the backend's time reversal, needed for a node read as a
///        time-reversal image
/// \param sliced the positions of the modes of \p nd along which the value is
///        a slice (see detail::check_unsliced_exchange)
/// \param doublets the doublet blocks among them (DoubletBlock)
template <meta::can_evaluate Node>
[[nodiscard]] ResultPtr convert_canon_orientation(
    Node const& nd, ResultPtr res, BackendArrayOps const* aops = nullptr,
    std::span<std::size_t const> sliced = {},
    std::span<DoubletBlock const> doublets = {}) {
  eval::detail::TransformStoreScope const store{true};
  return detail::transform_result(nd, std::move(res),
                                  inverse(nd->canon_transform()), aops, sliced,
                                  doublets);
}

/// \brief The array \p res stored for a node read as the node's value: its
///        whole CanonTransform, without the bookkeeping of
///        \c apply_canon_transform (see \c convert_canon_orientation for the
///        other direction)
template <meta::can_evaluate Node>
[[nodiscard]] ResultPtr read_canon_orientation(
    Node const& nd, ResultPtr res, BackendArrayOps const* aops = nullptr,
    std::span<std::size_t const> sliced = {},
    std::span<DoubletBlock const> doublets = {}) {
  eval::detail::TransformStoreScope const read{false};
  return detail::transform_result(nd, std::move(res), nd->canon_transform(),
                                  aops, sliced, doublets);
}

/// \brief Apply a result's node CanonTransform, with the trace event and peak
///        accounting that conversion carries.
///
/// \details A cell/cache holds the canonical orientation of a value while
/// every consumer wants the node's own oriented one. Shared by \c
/// evaluate_impl (through its \c apply_phase lambda) and the ordered
/// executor's \c detail::compute_cell, so both convert identically --
/// including the \c MultByPhase trace event, whose \c note_working_set call
/// is what puts a materializing transform's transient second buffer on the
/// peak monitor (a transform that only aliases its source allocates nothing
/// and is charged nothing, see Result::is_buffer_alias()).
///
/// A trivial transform (the overwhelming majority) returns \p res untouched,
/// with no event and no allocation.
/// \param store if true, the inverse: the node's value \p res turned into
///        the array stored for it (see \c convert_canon_orientation)
/// \param sliced the positions of the modes of \p nd along which \p res is,
///        or is to be, a slice (see detail::check_unsliced_exchange); if
///        nullopt, those the forest-descent loops of \p cache slice
///        (detail::exact_sliced_positions)
/// \param doublets the doublet blocks among \p sliced (DoubletBlock): the
///        slices of the ordered executor's loops over doublet axes
/// \return \p r, an operand served from \p source (the value itself, a
///         slice or a time-reversal view of it), or what stands for it while
///         it keeps \p source alive (Result::holding_source): \p source is
///         what the read was served -- a value its reader took over or that
///         nobody else holds, a value loaded from disk, a slice, or a
///         resident value (which log::working_set_given does not count
///         again) -- so the view holds it through the op that consumes it.
///         A \p source that is itself a holder (Result::held_value: a view or
///         a slice keeping a value, which owns no bytes of its own -- an
///         operand read through a transform, a sliced last read, a stored
///         view) stands for what it holds, which is held in its place: a
///         holder is never held, so the chain is one link deep for every
///         caller and the working set counts the bytes it keeps.
///         \p r itself if \p source is null or is \p r.
[[nodiscard]] inline ResultPtr holding_source_of(ResultPtr r,
                                                 ResultPtr const& source) {
  if (!source || r == source) return r;
  ResultPtr kept = source;
  while (ResultPtr inner = kept->held_value()) kept = std::move(inner);
  if (r == kept) return r;
  if (auto h = r->holding_source(kept)) return h;
  return r;
}

template <Trace EvalTrace = Trace::Default, meta::can_evaluate Node, typename N,
          bool FHC>
[[nodiscard]] ResultPtr apply_canon_transform(
    Node const& nd, ResultPtr res, CacheManager<N, FHC>& cache,
    bool store = false,
    std::optional<std::span<std::size_t const>> sliced = std::nullopt,
    std::span<DoubletBlock const> doublets = {}) {
  auto const tr =
      store ? inverse(nd->canon_transform()) : nd->canon_transform();
  if (tr.trivial()) return res;

  // The cache total is taken before the phase view exists: an entry that is
  // itself a view memoizes its bytes on its first measurement, and reports
  // none while another view shares its parent.
  [[maybe_unused]] size_t cache_bytes = 0;
  if constexpr (detail::trace(EvalTrace)) cache_bytes = log::bytes(cache).value;

  ResultPtr post;
  auto const _ph0 = std::chrono::steady_clock::now();
  eval::detail::TransformStoreScope const direction{store};
  auto time = detail::timed_eval_inplace([&]() {
    if (sliced) {
      post = detail::transform_result(nd, res, tr, cache.array_ops(), *sliced,
                                      doublets);
    } else {
      auto const at = detail::exact_sliced_positions(nd, cache.batch_context());
      post = detail::transform_result(nd, res, tr, cache.array_ops(),
                                      {at.data(), at.size()});
    }
  });
  eval::EvalImplTimeline::note_phase(_ph0);

  if constexpr (detail::trace(EvalTrace)) {
    // res is counted unless this cache holds the node's value (it is then
    // part of cache_bytes) or it is otherwise resident.
    size_t const hwmark = log::working_set_given(
        cache, cache_bytes, post, cache.alive(nd) ? ResultPtr{} : res);
    auto stat = log::EvalStat{
        .mode = log::EvalMode::MultByPhase,
        .time = time,
        .mem_result = log::bytes(post),
        .mem_alloc = log::bytes(post),
        .mem_hwmark = {cache.note_working_set(hwmark, nd->hash_value())}};
    log::eval(stat,
              std::format("[{}{}{}{}] {}", int(tr.phase), tr.conj ? "*" : "",
                          tr.time_reversed ? "Θ" : "",
                          tr.braket_swap ? "^T" : "", nd->label()),
              log::slice_home_annot(nd, cache.batch_context()));
  }
  return post;
}

/// \brief \c apply_one_op plus the per-build bookkeeping every freshly
///        computed node carries.
///
/// \details The compute half of a node's evaluation, shared by \c
/// evaluate_impl's compute step and by the table-driven ordered executor (\c
/// detail::compute_cell, ordered_executor.hpp), so both perform it the same
/// way without re-entering the tree-walking engine: the shaped-product hook,
/// the \c SEQUANT_UT_FORCE_SYNC / \c SEQUANT_UT_PROD_TR diagnostics, the
/// recompute tally (at the (value, slice) granularity), the
/// \c EvalImplTimeline node-eval accounting, the per-op trace event (which is
/// what notes the working set on the peak monitor) and the trace's
/// release-after-op boundary.
///
/// Value-in, value-out like \c apply_one_op itself: it touches no cache
/// storage (\p cache is consulted only for the hook, the tally, the batch
/// context and the trace's residency arithmetic), applies no canonicalization
/// phase, and stores nothing. The in-place \c Sum fast path is not here --
/// it is the caller's (it depends on the caller's own provenance gate) -- and
/// neither is the build event (\c note_fresh_build), which fires after the
/// caller has decided what to do with the result.
///
/// \param broadcast_ctx the batch context a Broadcast node's added modes are
///        sliced by (see apply_one_op); null for \p cache's
/// \return the op's raw result, in the node's own oriented layout.
template <Trace EvalTrace = Trace::Default, meta::can_evaluate Node, typename N,
          bool FHC>
[[nodiscard]] ResultPtr apply_one_op_traced(
    Node const& node, ResultPtr const& left, ResultPtr const& right,
    CacheManager<N, FHC>& cache,
    container::svector<BatchContextEntry> const* broadcast_ctx = nullptr) {
  // The contraction annotation triple the shaped-product hook receives. A
  // unary (Adjoint, Power) node never reaches the hook, and its right child is
  // a Constant sentinel, so the triple is only built for a binary op.
  std::array<std::any, 3> const ann =
      is_unary(*node->op_type())
          ? std::array<std::any, 3>{}
          : std::array<std::any, 3>{node.left()->annot(), node.right()->annot(),
                                    node->annot()};
  ResultPtr result;
  log::Duration time{};
  // Record a build against node's identity (keyed by the exact cache
  // identity: hash-bin + Bliss, so 64-bit hash collisions are not folded) in
  // the (root) cache's recompute tally, if the op just costed itself: the
  // DryRun backend stashes a product's or element-wise power's realized cost
  // in last_op_flops. Deduped at the (value, slice) granularity using actual
  // replay FLOPs: a value built over distinct slices is tiling (not
  // recompute); the same value rebuilt at the same slice -- including a node
  // invariant to an enclosing loop, rebuilt every block -- is recompute. The
  // slice signature is the live batch context projected onto the modes node
  // carries (find_leaf_carrying), so an invariant's projection is identical
  // (empty for that loop) every block and its rebuilds fold. A no-op unless
  // the dry-run replay enabled the tally on the root cache (the wet TA path
  // leaves it disabled), so nothing is tallied off the costing path.
  //
  // The caller sets last_op_flops to the -1 sentinel before the op, so the
  // tally fires only when the op actually computed fresh flops for this node:
  // an op that costs nothing (a sum, an adjoint, DryRunOps::prod's
  // scalar*tensor early return, any op of the wet TA backend) leaves it unset,
  // and a stale value from a previous op must not be attributed here (it would
  // fold garbage into the identity-keyed tally).
  eval::detail::last_op_transient_bytes() = 0;
  auto const run_and_tally = [&]() {
    eval::detail::last_op_flops() = -1.0;
    time = detail::timed_eval_inplace([&]() {
      result =
          apply_one_op(node, left, right, cache.array_ops(),
                       broadcast_ctx ? *broadcast_ctx : cache.batch_context());
    });
    if (eval::detail::last_op_flops() >= 0.0) {
      std::string slice_sig;
      for (auto const& entry : cache.batch_context()) {
        Index const& ix = entry.axis;
        auto const& blk = entry.range;
        if (find_leaf_carrying(node, ix).has_value()) {
          slice_sig += toUtf8(ix.full_label());
          slice_sig += ':';
          slice_sig += std::to_string(blk.first);
          slice_sig += ';';
        }
      }
      cache.tally_build(node, slice_sig, eval::detail::last_op_flops(),
                        eval::detail::last_op_exec());
    }
  };
  if (node->op_type() != EvalOp::Product) {
    run_and_tally();
  } else {
    // Consult the shaped-product hook (if set) before evaluating the
    // product. The hook receives the node (wrapped in a std::any as a
    // std::reference_wrapper so the full IR node is inspectable) plus the
    // evaluated operands and annotations; a non-null return *replaces*
    // the normal product (e.g. a shape-constrained emission of it), a
    // null return declines and the standard prod() below runs. An empty
    // hook is never consulted; default-empty => the standard product runs.
    auto const _tp0 = std::chrono::steady_clock::now();  // node-eval start
    if (auto const& hook = cache.shaped_product_hook(); hook) {
      time = detail::timed_eval_inplace([&]() {
        result = hook(std::any{std::cref(node)}, *left, *right, ann);
      });
    }
    if (!result) run_and_tally();
    // node-eval done: fence + accumulate the contraction's full cost.
    eval::EvalImplTimeline::note_prod(_tp0);
  }

  SEQUANT_ASSERT(result);

  if constexpr (detail::trace(EvalTrace)) {
    // An adjoint is a view of its operand (Result::apply_transform), which it
    // keeps alive through the op that consumes it, as the TiledArray
    // backend's view holds its parent: counted there once, and not again
    // where a cache or the registry holds it (log::working_set_given).
    if (node->op_type() == EvalOp::Adjoint)
      result = holding_source_of(std::move(result), left);
    // A child fetched full aliases an already-counted buffer and is
    // skipped; an apply_phase / sliced / permuted child is a distinct buffer
    // and is added (see log::working_set); so is a transient copy the op
    // made of an operand (eval::detail::last_op_transient_bytes).
    size_t const hwmark = log::working_set(cache, result, left, right) +
                          eval::detail::last_op_transient_bytes();
    log::eval(log::EvalStat{.mode = log::eval_mode(node),
                            .time = time,
                            .mem_result = log::bytes(result),
                            .mem_alloc = log::bytes(result),
                            .mem_hwmark = {cache.note_working_set(
                                hwmark, node->hash_value())},
                            .mem_left = log::bytes(left),
                            .mem_right = log::bytes(right)},
              log::label(node, cache.batch_context()) + " | L." +
                  left->trange_annot() +
                  (right ? " R." + right->trange_annot() : std::string{}) +
                  " O." + result->trange_annot());
  }
  log::release_after_op();
  return result;
}

/// \brief The in-place accumulating \c Sum: `left += permute(right)`.
///
/// \details The zero-allocation fast path for a \c Sum marked
/// \c accumulate_in_place, with the \c Permute and \c SumInplace trace
/// events it carries. \p left is consumed (moved from and mutated), so the
/// caller must have established that it is an evaluation-local buffer nobody
/// else will read -- that provenance gate stays at the call site, since the
/// two callers answer it differently (\c evaluate_impl from the reference
/// count of \p left, the ordered executor from the cell registry via
/// \c CellReadResolver::operand_drained).
///
/// \return the (mutated) accumulator, in the node's own oriented layout.
template <Trace EvalTrace = Trace::Default, meta::can_evaluate Node, typename N,
          bool FHC>
[[nodiscard]] ResultPtr sum_in_place_traced(Node const& node, ResultPtr left,
                                            ResultPtr const& right,
                                            CacheManager<N, FHC>& cache) {
  std::array<std::any, 3> const ann{node.left()->annot(), node.right()->annot(),
                                    node->annot()};
  ResultPtr result;
  log::Duration time{};

  // The accumulator (left) is used as is, in its own layout --
  // never repermuted -- since binarize() pins a marked Sum's
  // canon_indices_ to its left operand's (see EvalExpr::binarize
  // (Sum)'s make_sum lambda), so this node's own target layout is
  // left's layout. The right addend generally is not already in
  // that layout (each summand of the original N-ary Sum
  // canonicalizes independently), so -- exactly as the allocating
  // sum() path below permutes both operands into the result's
  // layout (see e.g. ResultTensorBTAS::sum) -- it must be permuted
  // into left's layout (ann[0]) before the raw elementwise
  // add_inplace; skipping this for a tensor Sum silently adds
  // mismatched layouts. Scalars carry no layout: ResultScalar::
  // permute() is unimplemented (throws) and none is needed, since
  // ann[0]/ann[1]/ann[2] are all trivially empty for a scalar Sum.
  bool const needs_permute = node->result_type() == ResultType::Tensor;
  ResultPtr right_aligned = right;
  log::Duration perm_time{};
  if (needs_permute) {
    perm_time = detail::timed_eval_inplace([&]() {
      right_aligned = right->permute(std::array<std::any, 2>{ann[1], ann[0]});
    });
  }
  if constexpr (detail::trace(EvalTrace)) {
    if (needs_permute) {
      // Mirrors the top-level evaluate(node, layout, ...) Permute
      // event above: a genuine fresh allocation for the (typically
      // much smaller, single-term) right addend, logged separately
      // from the SumInplace event below.
      size_t const hwmark = log::working_set(cache, right_aligned, right);
      log::eval(log::EvalStat{.mode = log::EvalMode::Permute,
                              .time = perm_time,
                              .mem_result = log::bytes(right_aligned),
                              .mem_alloc = log::bytes(right_aligned),
                              .mem_hwmark = {cache.note_working_set(
                                  hwmark, node->hash_value())}},
                log::label(node, cache.batch_context()));
    }
  }

  // Move the accumulator out of left (leaving it null; it is not
  // read again below) and add the (now aligned) right addend into
  // it: zero allocation here, unlike the fresh buffer sum() below
  // returns.
  // a copy the accumulation makes of the addend (an addend that carries a
  // time-reversal half-sign or half map), priced by the dry run
  eval::detail::last_op_transient_bytes() = 0;
  time = detail::timed_eval_inplace([&]() {
    result = std::move(left);
    result->add_inplace(*right_aligned);
  });

  if constexpr (detail::trace(EvalTrace)) {
    // Mirrors the forest-level SumInplace accounting (the
    // Nodes-range evaluate() overload, below): bytes(cache, result)
    // already counts the (mutated) former-accumulator buffer, since
    // result now is that buffer, so only the (aligned) right addend
    // is added, and only if it is not already resident on the scope
    // chain. mem_alloc is zero -- SumInplace itself allocates
    // nothing (the right-alignment allocation, if any, was already
    // logged above as its own Permute event) -- and mem_left/
    // mem_right are left unset, matching the "SumInplace | --- |
    // 0B" row of the EvalStat doc table above.
    size_t const hwmark = log::working_set(cache, result, right_aligned) +
                          eval::detail::last_op_transient_bytes();
    log::eval(log::EvalStat{.mode = log::EvalMode::SumInplace,
                            .time = time,
                            .mem_result = log::bytes(result),
                            .mem_alloc = {0},
                            .mem_hwmark = {cache.note_working_set(
                                hwmark, node->hash_value())}},
              log::label(node, cache.batch_context()));
  }
  log::release_after_op();
  return result;
}

/// \brief Consult the cache chain's custom evaluator on \p node.
///
/// \details The subtree-pruning seam (see \c
/// CacheManager::custom_evaluator_type): a non-null return replaces the whole
/// production -- the node's own operands are never evaluated -- and a null
/// return declines to the standard scheme. Shared by \c evaluate_impl's
/// Enter stage and by the ordered executor's \c detail::compute_cell, which
/// consult it at the same point in a production (after the operand reads
/// have been resolved for this consumer, before any of them is performed),
/// with the same trace event.
///
/// \return the intercepted result, or null when there is no custom evaluator
///         or it declined. Leaves are the caller's business (the seam is
///         non-leaf only), as is what to do with a non-null result.
template <Trace EvalTrace = Trace::Default, meta::can_evaluate Node, typename N,
          bool FHC>
[[nodiscard]] ResultPtr try_custom_eval(Node const& node,
                                        CacheManager<N, FHC>& cache) {
  SEQUANT_ASSERT(!node.leaf());
  auto const& custom_eval = cache.custom_evaluator();
  if (!custom_eval) return nullptr;
  ResultPtr intercepted;
  auto time = detail::timed_eval_inplace(
      [&]() { intercepted = custom_eval(node, cache); });
  if (!intercepted) return nullptr;
  if constexpr (detail::trace(EvalTrace)) {
    size_t const hwmark = log::working_set(cache, intercepted);
    log::eval(log::EvalStat{.mode = log::eval_mode(node),
                            .time = time,
                            .mem_result = log::bytes(intercepted),
                            .mem_alloc = intercepted->is_buffer_alias()
                                             ? log::Bytes{0}
                                             : log::bytes(intercepted),
                            .mem_hwmark = {cache.note_working_set(
                                hwmark, node->hash_value())}},
              log::label(node, cache.batch_context()));
  }
  log::release_after_op();
  return intercepted;
}

/// \brief Run the leaf evaluator on \p node, with the trace event and peak
///        accounting a leaf fetch carries.
///
/// \details A leaf is accessed, not computed (the evaluator hands back a
/// precomputed input), but it still enters the working set, so the event is
/// emitted exactly as for an op. Shared by \c evaluate_impl's leaf branch
/// and by the ordered executor's \c detail::compute_cell -- which runs the
/// evaluator itself on a leaf operand's first touch, before recording it as
/// that leaf's cell -- so both account for it the same way.
///
/// The leaf evaluator is given the node, whose \c expr() is the stored
/// (canonical) spelling of the leaf, and returns the array of that spelling.
/// A leaf written in another order of an antisymmetric bundle (one whose bra
/// or ket holds indices of several spaces), or with a state the spelling does
/// not keep (an adjoint, a real-basis conjugation, a Kramers fold), differs
/// from it by the node's \c leaf_transform (its \c canon_transform), whose
/// sign is its \c canon_phase -- not its \c leaf_phase, the sign of its
/// denoted spelling, which differs from it for a time-reversed leaf and for
/// an anti-Hermitian one read through `{conj, braket_swap}`. That transform
/// is not applied here: the array as served is the canonical
/// orientation, which is what the cache and the cell registry hold (and a
/// lazy or on-disk array is kept as it is), so each caller stores it as
/// fetched and converts to the node's own oriented value once, with \c
/// apply_canon_transform, as it does for every other value it reads.
///
/// \return the leaf in the canonical orientation, whole (never sliced: the
///         declared slice of a read is applied by \c
///         CellReadResolver::fetch); the caller converts it to the leaf's own
///         with the node's transform.
template <Trace EvalTrace = Trace::Default, meta::can_evaluate Node, typename F,
          typename N, bool FHC>
  requires meta::leaf_node_evaluator<Node, F>
[[nodiscard]] ResultPtr fetch_leaf_traced(Node const& node,
                                          F const& leaf_evaluator,
                                          CacheManager<N, FHC>& cache) {
  if constexpr (!meta::variance_aware_leaf_evaluator<F>)
    sequant::detail::reject_slot_variances(*node);
  ResultPtr result;
  // what the leaf's server holds beside it while serving it (the dry run's
  // DryRunLeafEvaluator::fetch_transient)
  eval::detail::last_op_transient_bytes() = 0;
  auto time =
      detail::timed_eval_inplace([&]() { result = leaf_evaluator(node); });
  if constexpr (detail::trace(EvalTrace)) {
    size_t const hwmark = log::working_set(cache, result) +
                          eval::detail::last_op_transient_bytes();
    log::eval(log::EvalStat{.mode = log::eval_mode(node),
                            .time = time,
                            .mem_result = log::bytes(result),
                            .mem_alloc = log::bytes(result),
                            .mem_hwmark = {cache.note_working_set(
                                hwmark, node->hash_value())}},
              log::label(node, cache.batch_context()));
  }
  log::release_after_op();
  // The evaluator's array is that of the stored (canonical) spelling in the
  // node's expr(): the orientation the cache and the cell registry hold,
  // which is what the callers store. Each of them (evaluate_impl's leaf
  // branch, the ordered executor's compute_cell) converts to the node's own
  // oriented value ONCE on the way out (apply_canon_transform: the whole
  // transform -- its phase, the leaf's canon_phase, with the conjugation, the
  // bra-ket exchange and the time reversal; not leaf_phase, the sign of the
  // denoted spelling), so the fetch leaves the array as served.
  //
  // A leaf that stands for the result of an operation (EvalOpSetter::reset)
  // is the one whose expr() is as written: it has no leaf transform, the
  // evaluator serves its own oriented value, and that is converted to the
  // canonical orientation here, so that the callers treat every leaf alike.
  if (node->leaf_transform() == node->canon_transform()) return result;
  return convert_canon_orientation(node, std::move(result), cache.array_ops());
}

/// \brief The per-build event bookkeeping: the \c SEQUANT_UT_BUILD_METER
///        tally and the schedule-visualizer run event.
///
/// \details The single choke point every freshly computed node passes
/// through -- leaves, custom-eval subtrees and ordinary contractions alike --
/// so the per-node build coverage the visualizer joins onto the IR DAG is
/// complete. Shared by \c evaluate_impl (through \c finish_phase_b, and
/// directly on its leaf path) and by the ordered executor's \c
/// detail::compute_cell (ordered_executor.hpp), so both report their builds
/// the same way without re-entering that engine.
template <meta::can_evaluate Node, typename N, bool FHC>
void note_fresh_build(Node const& node, CacheManager<N, FHC>& cache) {
  // Diagnostic (SEQUANT_UT_BUILD_METER): count actual builds at this single
  // chokepoint (non-leaf only = real contraction executions). No-op when off.
  if (!node.leaf())
    eval::BuildMeter::on_build(node->hash_value(),
                               eval::BuildMeter::enabled()
                                   ? log::label(node, cache.batch_context())
                                   : std::string{});
}

template <Trace EvalTrace = Trace::Default,
          detail::CacheCheck Cache = detail::CacheCheck::Checked,
          meta::can_evaluate Node, typename F, typename N, bool FHC>
  requires meta::leaf_node_evaluator<Node, F>
ResultPtr evaluate_impl(Node const& node,         //
                        F const& leaf_evaluator,  //
                        CacheManager<N, FHC>& cache) {
  // Diagnostic (SEQUANT_UT_EVALIMPL): split CC-eval into time inside
  // top-level evaluate_impl (body) vs the gap between successive top-level
  // calls (executor/call-site machinery). See EvalImplTimeline.
  eval::EvalImplTimeline::Scope _tl_evalimpl;
  // B-full accounting: an entry into this engine. The ordered executor
  // computes every cell itself (detail::compute_cell, ordered_executor.hpp),
  // so an ordered run must leave this counter at zero -- see OrderedOpCounts.
  ++eval::detail::ordered_op_counts_slot().probes;
  // Apply a (possibly cached) result's node canonicalization transform
  // (apply_canon_transform, above -- shared with the ordered executor's own
  // compute_cell).
  auto apply_phase = [&cache](auto const& nd, ResultPtr res) -> ResultPtr {
    return apply_canon_transform<EvalTrace>(nd, std::move(res), cache);
  };
  // What is served from a value no cache on the chain holds any more (a hit
  // at the entry's last access) or ever held (a leaf not stored) keeps that
  // value alive through the op that consumes it (holding_source_of). What is
  // served from a value the chain holds through a non-trivial transform is a
  // view of the value read as the consumer reads it -- the value, or its
  // slice to the current block, which the dry run prices as an array of its
  // own, as it does the same read with no transform -- and keeps that alive
  // (\p as_read, the value sliced as the read slices it; a resident whole
  // value is not counted again). Priced under the trace only, where working
  // sets are sampled.
  auto hold_read = [&cache](ResultPtr served, ResultPtr const& value,
                            auto const& as_read) -> ResultPtr {
    if constexpr (detail::trace(EvalTrace)) {
      if (value && !value->is_on_disk() && !value->is_lazy()) {
        if (!cache.chain_holds(value))
          return holding_source_of(std::move(served), value);
        if (served != value && served->is_buffer_alias())
          return holding_source_of(std::move(served), as_read());
      }
    }
    return served;
  };

  // Diagnostic (SEQUANT_EVAL_WARN_CACHE_IDENTITY): on every cache hit,
  // re-evaluate the node from scratch and report a served value that
  // disagrees with the fresh one, i.e. two nodes with distinct values sharing
  // one slot (hash). Off by default; when on it costs a full re-evaluation
  // per hit, so it is a debugging aid for small systems only.
  auto check_identity = [&](auto const& nd, ResultPtr const& stored) {
    static bool const on =
        std::getenv("SEQUANT_EVAL_WARN_CACHE_IDENTITY") != nullptr;
    if (!on) return;
    static int reported = 0;
    if (reported > 40) return;
    auto fresh_cache = CacheManager<N, FHC>::empty();
    ResultPtr fresh = evaluate_impl<Trace::Off, detail::CacheCheck::Unchecked>(
        nd, leaf_evaluator, fresh_cache);
    ResultPtr served = apply_canon_transform<Trace::Off>(nd, stored, cache);
    double nf = -1, ns = -1, ndiff = -1;
    try {
      nf = std::sqrt(fresh->norm2());
      ns = std::sqrt(served->norm2());
      auto d = fresh->clone();
      d->add_inplace(*served->mult_by_phase(-1));
      ndiff = std::sqrt(d->norm2());
    } catch (...) {
      return;  // a backend without norm2/add_inplace (scalars): not checked
    }
    double const tol = 1e-9 * (1.0 + nf);
    if (std::abs(nf - ns) > tol || ndiff > tol) {
      ++reported;
      auto const op = nd.leaf()                          ? "leaf"
                      : nd->op_type() == EvalOp::Sum     ? "sum"
                      : nd->op_type() == EvalOp::Product ? "prod"
                                                         : "other";
      std::cerr
          << "[sequant-eval] CACHE IDENTITY MISMATCH hash=" << nd->hash_value()
          << " op=" << op << " label=" << nd->label()
          << " annot=" << nd->indices_annot()
          << " phase=" << int(nd->canon_transform().phase)
          << " lph=" << (nd.leaf() ? 0 : int(nd.left()->canon_phase()))
          << " rph=" << (nd.leaf() ? 0 : int(nd.right()->canon_phase()))
          << " lhash=" << (nd.leaf() ? 0 : nd.left()->hash_value())
          << (nd->canon_transform().conj ? "*" : "")
          << (nd->canon_transform().braket_swap ? "^T" : "")
          << " |fresh|=" << nf << " |served|=" << ns << " |diff|=" << ndiff
          << " expr="
          << toUtf8(io::serialization::to_string(to_expr(nd))).substr(0, 400)
          << " entry(persistent,max_life,life)=" <<
          [&] {
            auto st = cache.entry_state(nd);
            if (!st) return std::string{"(none)"};
            auto const& [pers, ml, lc] = *st;
            return std::string{pers ? "P," : "NP,"} + std::to_string(ml) + "," +
                   std::to_string(lc);
          }()
          << "\n    stored by: "
          << (detail::identity_storers().count(nd->hash_value())
                  ? detail::identity_storers().at(nd->hash_value())
                  : std::string{"(unknown)"})
          << "\n";
    }
  };

  // Slice-on-use: slice a value fetched at the Enter stage to the current batch
  // block for the `hops` innermost enclosing batch loops that `nd` carries and
  // that the value does not yet have baked in. `hops` == number of enclosing
  // loops crossed to reach the value's lifetime scope (0 for a local hit / a
  // freshly built value in this scope; d == batch_context().size() for a fresh
  // leaf whose lifetime is top). The slice set is exactly
  // (use scope minus lifetime scope) intersect carried(nd): the `hops`
  // innermost batch_context entries, filtered by index_position(nd, axis).
  // slice_mode is non-mutating, so a cached full value is left undisturbed.
  // Empty batch_context (the off path) => d == hops == 0 => the loop is empty
  // and the value is returned unchanged.
  auto slice_to_use = [&cache](ResultPtr value, auto const& nd,
                               std::size_t hops) -> ResultPtr {
    auto const& ctx = cache.batch_context();
    std::size_t const d = ctx.size();
    // hops (parent links access_at crossed) must not exceed d (batch_context
    // entries): each realized loop pushes exactly one entry and wires at most
    // one parent link, so hops <= d always. A violation would underflow
    // `d - hops` and silently under-slice (oversized result); assert loudly.
    SEQUANT_ASSERT(hops <= d);
    // The batched forest evaluator pushes each member's own physical axis as
    // `exact_axis`; a slice fires only where that is set (an intra-tree
    // exact match on `nd`), so this is a forest-descent primitive only. The
    // ordered executor does not come through here at all: it reads every
    // operand from its already-sliced cell (CellReadResolver::fetch).
    for (std::size_t i = d - hops; i < d; ++i) {
      if (!ctx[i].exact_axis) continue;
      auto const p_new = index_position(nd, *ctx[i].exact_axis);
      if (p_new) {
        auto const& blk = ctx[i].range;
        value = value->slice_mode(*p_new, blk.first, blk.second);
      }
    }
    return value;
  };

  // One entry of the explicit evaluation stack. `stage` records how far a node
  // has progressed; `left`/`right` hold its evaluated operands; `store_after`
  // marks a Checked node that exists in the cache map but has not been stored
  // yet, so its computed result must be cached (this replaces the recursive
  // wrapper's `evaluate<..., Unchecked>` re-entry).
  enum class Stage : std::uint8_t { Enter, NeedLeft, NeedRight, NeedLeftUnary };
  struct Frame {
    // Non-owning pointer into the tree being evaluated (which outlives this
    // call): a Node member would deep-copy the whole subtree into every frame
    // (binary_node.hpp), so evaluating the left-leaning Sum-tree binarize
    // builds for a whole equation -- one spine node per summand, each subtree
    // larger than the last -- would cost O(terms^2) nodes. Fatal on a UCC BCH
    // energy (thousands of terms).
    Node const* node_p;
    Node const& nd() const { return *node_p; }
    bool checked;
    Stage stage = Stage::Enter;
    bool store_after = false;
    ResultPtr left = {};
    ResultPtr right = {};
  };

  // Finalize a freshly computed result: if this Checked node needs
  // storing, cache it (phase-applied) and hand back the phase-applied cached
  // pointer -- exactly the recursive Checked wrapper's store path. Otherwise
  // pass the raw result through unchanged.
  auto finish_phase_b = [&cache, &apply_phase](Frame const& f,
                                               ResultPtr rb) -> ResultPtr {
    note_fresh_build(f.nd(), cache);
    if (!f.store_after) return rb;
    // the store turns the node's value into the array stored for it, the
    // inverse of its transform (see convert_canon_orientation)
    auto ptr = cache.store_and_access(
        f.nd(), apply_canon_transform<EvalTrace>(f.nd(), std::move(rb), cache,
                                                 /*store=*/true));
    if (detail::identity_storers_on())
      detail::identity_storers().try_emplace(
          f.nd()->hash_value(),
          f.nd()->indices_annot() + " [phase=" +
              std::to_string(int(f.nd()->canon_transform().phase)) + " lph=" +
              std::to_string(
                  f.nd().leaf() ? 0 : int(f.nd().left()->canon_phase())) +
              " rph=" +
              std::to_string(
                  f.nd().leaf() ? 0 : int(f.nd().right()->canon_phase())) +
              " lhash=" +
              std::to_string(f.nd().leaf() ? 0 : f.nd().left()->hash_value()) +
              (f.nd()->canon_transform().conj ? "*" : "") +
              (f.nd()->canon_transform().braket_swap ? "^T" : "") + "] <- " +
              toUtf8(io::serialization::to_string(to_expr(f.nd())))
                  .substr(0, 400));
    if constexpr (detail::trace(EvalTrace))
      log::cache(f.nd(), cache, log::label(f.nd(), cache.batch_context()));
    return apply_phase(f.nd(), ptr);
  };

  // A `std::deque` is used so that a reference to the top frame stays valid
  // across push_back (which reallocates a `std::vector`).
  std::deque<Frame> stk;
  stk.push_back(Frame{.node_p = &node,
                      .checked = (Cache == detail::CacheCheck::Checked)});

  ResultPtr ret;  // result handed up by the frame that most recently finalized

  // Deliver `r` to the parent frame and pop the just-completed frame.
  auto finalize = [&stk, &ret](ResultPtr r) {
    ret = std::move(r);
    stk.pop_back();
  };

  while (!stk.empty()) {
    Frame& f = stk.back();

    switch (f.stage) {
      case Stage::Enter: {
        // --- Checked cache wrapper: a hit returns directly; a miss on a node
        //     that exists in the map schedules a store once computed. ---
        if (f.checked) {
          if (auto m = cache.access_at(f.nd()); m.ptr) {
            check_identity(f.nd(), m.ptr);
            if constexpr (detail::trace(EvalTrace))
              log::cache(f.nd(), cache,
                         log::label(f.nd(), cache.batch_context()));
            // Slice-on-use: a value fetched `m.hops` scopes up does not have
            // this scope's (and any intervening) batch slices baked in, so
            // slice it to the current block for the loops the fetch crossed.
            // A local hit (hops == 0) or the off path (empty batch_context)
            // is a no-op, leaving apply_phase()'s own result.
            finalize(hold_read(
                slice_to_use(apply_phase(f.nd(), m.ptr), f.nd(), m.hops), m.ptr,
                [&] { return slice_to_use(m.ptr, f.nd(), m.hops); }));
            break;
          }
          f.store_after = cache.exists(f.nd());
        }

        // --- Custom-evaluator interception (non-leaf only): a non-null result
        //     short-circuits the subtree -- children are never pushed. This is
        //     the subtree pruning batched eval relies on; see the class note. A
        //     null return declines to the standard scheme below. ---
        if (!f.nd().leaf()) {
          if (ResultPtr intercepted =
                  try_custom_eval<EvalTrace>(f.nd(), cache)) {
            finalize(finish_phase_b(f, std::move(intercepted)));
            break;
          }
        }

        // --- Leaf. ---
        if (f.nd().leaf()) {
          // The full leaf (traced and cached full), via the shared leaf
          // fetch (fetch_leaf_traced, above). A provider is asked for the
          // array the leaf stores, which is already the canonical
          // orientation the cache holds -- unlike a computed node, whose
          // operands reach it in their own orientation -- so the leaf is
          // stored as fetched and its transform converts once on the way
          // out, exactly as the Enter-stage cache hit converts.
          ResultPtr result =
              fetch_leaf_traced<EvalTrace>(f.nd(), leaf_evaluator, cache);
          note_fresh_build(f.nd(), cache);
          // Store the full leaf under its canonical key (a block slice would
          // corrupt the cache), then return it sliced to the current block: a
          // freshly built leaf's lifetime is top, so every enclosing carried
          // batch loop is unbaked and is sliced here (hops == batch_context
          // size). On the off path (empty batch_context) this is a no-op.
          if (f.store_after) {
            result = cache.store_and_access(f.nd(), std::move(result));
            if constexpr (detail::trace(EvalTrace))
              log::cache(f.nd(), cache,
                         log::label(f.nd(), cache.batch_context()));
          }
          ResultPtr stored = apply_phase(f.nd(), result);
          finalize(hold_read(
              slice_to_use(stored, f.nd(), cache.batch_context().size()),
              result, [&] {
                return slice_to_use(result, f.nd(),
                                    cache.batch_context().size());
              }));
          break;
        }

        // --- Internal node: request the left operand (always Checked). The
        //     stage must advance before the push (push may grow the deque). ---
        f.stage = is_unary(*f.nd()->op_type()) ? Stage::NeedLeftUnary
                                               : Stage::NeedLeft;
        stk.push_back(Frame{.node_p = &f.nd().left(), .checked = true});
        break;
      }

      case Stage::NeedLeftUnary: {
        // Unary IR op (Adjoint, Power): only the left operand is evaluated;
        // the right child is the Constant sentinel kept to preserve
        // FullBinaryNode's invariant, and is intentionally never pushed (so
        // f.right stays null).
        f.left = std::move(ret);
        SEQUANT_ASSERT(f.left);
        ResultPtr result =
            apply_one_op_traced<EvalTrace>(f.nd(), f.left, f.right, cache);
        finalize(finish_phase_b(f, std::move(result)));
        break;
      }

      case Stage::NeedLeft: {
        f.left = std::move(ret);
        SEQUANT_ASSERT(f.left);
        f.stage = Stage::NeedRight;
        stk.push_back(Frame{.node_p = &f.nd().right(), .checked = true});
        break;
      }

      case Stage::NeedRight: {
        f.right = std::move(ret);
        SEQUANT_ASSERT(f.left);
        SEQUANT_ASSERT(f.right);

        ResultPtr result;
        // In-place accumulation is eligible only when f.left's provenance is
        // known to be an evaluation-local, exclusively-owned buffer:
        //  - !f.nd().left().leaf(): a leaf's ResultPtr comes straight out of
        //    the caller-supplied leaf_evaluator, whose provenance this engine
        //    cannot see -- a memoizing evaluator (the norm for AO integrals /
        //    amplitudes reused across calls, e.g. rand_tensor_yield in the
        //    unit tests) can hand out the same buffer to unrelated callers,
        //    so mutating it here would silently corrupt those other reads.
        //    Only an internal node's result is guaranteed freshly built by
        //    this evaluation (prod()/sum() allocate, or hand back a pending
        //    view that copies before it is written to), so only internal
        //    nodes are safe candidates.
        //  - f.left.use_count() == 1: nobody else holds f.left. An entry that
        //    the read of f.left drained holds it no longer, but whoever read
        //    it before may: an operand of a node up the stack that waits for
        //    its sibling (the subtree this Sum is in), or a result that the
        //    caller keeps from an earlier evaluation with this cache. A cache
        //    entry that holds f.left is another reference to it, so this
        //    condition implies the next one.
        //  - !cache.chain_holds_shared(f.left): even an internal node's result
        //    must not be a live, shared entry on the CacheManager's scope chain
        //    -- i.e. not referenced again elsewhere in this evaluation's
        //    tree/forest (multi-use, so some other read is pending). This is a
        //    runtime condition, not merely an assert: under this Release build
        //    SEQUANT_ASSERT expands to a no-op (SEQUANT_ASSERT_ENABLED
        //    undefined), so a guard that only asserted would be elided and the
        //    mutation would silently corrupt a value shared across roots (see
        //    the ordered-executor multi-root path, where a subexpression CSE'd
        //    across two independent roots is homed resident and read by both).
        //    chain_holds_shared() tests, by pointer identity, whether a live
        //    entry with more than one consumer (max_life > 1 -- a resident home
        //    or a not-yet-drained multi-use CSE entry) still holds f.left; a
        //    private single-use accumulator is not reported (a transient
        //    running total is held by no entry, and a single-use CSE entry
        //    moves its buffer out on its sole read, so it no longer holds it),
        //    so in-place still fires for the private common case -- see
        //    CacheManager::chain_holds_shared's own doc comment.
        //  - Explicit value cells: when a CellReadResolver is
        //    wired (the ordered executor's table-driven path), the same
        //    provenance question is answered from the cell registry
        //    instead -- eval::CellReadResolver::operand_drained(hash) is
        //    true iff the left operand's most recent table read was the last
        //    use of its source and took it over (a private/transient value,
        //    never a table read at all, is reported drained too: nothing else
        //    could be sharing it, exactly as chain_holds_shared() reports "not
        //    held" for the same case) -- see that method's own doc comment. The
        //    forest path (no resolver wired) keeps chain_holds_shared.
        // A marked Sum whose left child is a leaf (the common case for the
        // innermost Sum of a chain, whose left is the chain seed), or whose
        // left operand is a shared cache-resident value, therefore falls back
        // to the allocating sum() below despite being marked -- one bounded
        // extra allocation, not per term -- and every other (non-leaf-seeded,
        // private) Sum in the chain still accumulates in place from there on,
        // since each already-computed running total is a fresh,
        // evaluation-local buffer.
        bool const inplace_eligible =
            f.nd()->op_type() == EvalOp::Sum && f.nd()->accumulate_in_place() &&
            !f.nd().left().leaf() && f.left.use_count() == 1 &&
            !cache.chain_holds_shared(f.left);
        if (inplace_eligible) {
          // The accumulate-in-place Sum (sum_in_place_traced, above),
          // shared with the ordered executor's own compute_cell.
          result = sum_in_place_traced<EvalTrace>(f.nd(), std::move(f.left),
                                                  f.right, cache);
          finalize(finish_phase_b(f, std::move(result)));
          break;
        }
        // The op itself, with its hook / tally / timing / trace bookkeeping
        // (apply_one_op_traced, above) -- shared verbatim with the ordered
        // executor's own compute_cell.
        result = apply_one_op_traced<EvalTrace>(f.nd(), f.left, f.right, cache);
        finalize(finish_phase_b(f, std::move(result)));
        break;
      }
    }
  }

  return ret;
}

/// Top-level single-node evaluation entry: a thin redirect to the recursive
/// engine \c evaluate_impl. Kept distinct so that `evaluate` denotes the
/// outermost call while all internal recursion (including the batched
/// evaluator's per-block re-entries) is spelled \c evaluate_impl.
template <Trace EvalTrace = Trace::Default,
          detail::CacheCheck Cache = detail::CacheCheck::Checked,
          meta::can_evaluate Node, typename F, typename N, bool FHC>
  requires meta::leaf_node_evaluator<Node, F>
ResultPtr evaluate(Node const& node, F const& leaf_evaluator,
                   CacheManager<N, FHC>& cache) {
  return evaluate_impl<EvalTrace, Cache>(node, leaf_evaluator, cache);
}

///
/// \tparam EvalTrace If Trace::On, trace is written to the logger's stream.
///                   Default is to follow Trace::Default, which is itself
///                   equal to Trace::On or Trace::Off.
/// \param node A node that can be evaluated using \p leaf_evaluator as the leaf
///             evaluator.
/// \param layout The layout of the final result. Only meaningful if the result
///               has a layout (or supports permutation) eg. a tensor.
/// \param leaf_evaluator The leaf evaluator that satisfies
///           `meta::leaf_node_evaluator<Node, F>`.
/// \param cache The cache for common sub-expression elimination.
/// \return Evaluated result as ResultPtr.
///
template <Trace EvalTrace = Trace::Default, meta::can_evaluate Node, typename F,
          typename N, bool FHC>
  requires meta::leaf_node_evaluator<Node, F>  //
ResultPtr evaluate(Node const& node,           //
                   auto const& layout,         //
                   F const& leaf_evaluator,    //
                   CacheManager<N, FHC>& cache) {
  // if the layout is not the default constructed value need to permute
  bool const perm = layout != decltype(layout){};

  std::string xpr;
  if constexpr (detail::trace(EvalTrace)) {
    xpr = toUtf8(io::serialization::to_string(to_expr(node)));
    log::term(log::TermMode::Begin, xpr);
  }

  struct {
    ResultPtr pre, post;
  } result;

  result.pre = evaluate_impl<EvalTrace>(node, leaf_evaluator, cache);

  auto time = detail::timed_eval_inplace([&]() {
    result.post = perm ? result.pre->permute(
                             std::array<std::any, 2>{node->annot(), layout})
                       : result.pre;
    // the engine passes lazy views around, but this entry point hands the
    // caller a buffer of their own: a view onto a cache entry or a leaf
    // evaluator's array is materialized here
    if (result.post->is_buffer_alias()) result.post = result.post->clone();
  });

  SEQUANT_ASSERT(result.post);

  // logging
  if constexpr (detail::trace(EvalTrace)) {
    if (perm) {
      // result.pre aliases an already-counted buffer only when the inner
      // evaluate returned it unchanged (node resident at some scope, no
      // mult_by_phase result). A permuted/phase-shifted pre is a distinct
      // result and is added, with the bytes the backend reports for it (none
      // for a pending view that shares its parent's tiles).
      size_t const hwmark = log::working_set(cache, result.post, result.pre);
      auto stat = log::EvalStat{
          .mode = log::EvalMode::Permute,
          .time = time,
          .mem_result = log::bytes(result.post),
          .mem_alloc = log::bytes(result.post),
          .mem_hwmark = {cache.note_working_set(hwmark, node->hash_value())}};
      log::eval(stat, node->label(),
                log::slice_home_annot(node, cache.batch_context()));
    }
    log::term(log::TermMode::End, xpr);
  }
  return result.post;
}

namespace detail {

/// Throws unless root \p n (the \p i -th of its forest) can be summed with
/// the forest's \p first root: only results of one shape have a sum. Roots
/// that are results in their own right (residuals of different ranks, a
/// scalar next to a tensor) are not the summands of anything, and the
/// backends would add them without complaint, or crash.
template <meta::can_evaluate Node>
void require_summable_roots(Node const& first, Node const& n, std::size_t i) {
  bool const alike = n->is_scalar() == first->is_scalar() &&
                     (n->is_scalar() || n->canon_indices().size() ==
                                            first->canon_indices().size());
  if (!alike)
    throw Exception(
        "evaluate: root " + std::to_string(i) + " (" + n->label() +
        ") cannot be summed with root 0 (" + first->label() +
        "): the roots of a summed forest must be results of one shape -- to "
        "evaluate roots that are results in their own right use "
        "sequant::evaluate_each");
}

}  // namespace detail

///
/// \tparam EvalTrace If Trace::On, trace is written to the logger's stream.
///                   Default is to follow Trace::Default, which is itself
///                   equal to Trace::On or Trace::Off.
/// \param nodes A range of node that can be evaluated using \p leaf_evaluator
/// as the
///              leaf evaluator. The evaluation result of the elements of
///              \p nodes will be summed up: they must be results of one
///              shape (all scalars, or tensors of one rank), else this
///              throws; for roots that are results in their own right see
///              \c sequant::evaluate_each (ordered_executor.hpp).
///
/// \param layout The layout of the final result. Only meaningful if the result
///               has a layout (or supports permutation) eg. a tensor.
///               The results of each element from \p nodes will be permuted
///               to this layout before being summed.
///
/// \param leaf_evaluator The leaf evaluator that satisfies
///           `meta::leaf_node_evaluator<Node, F>`.
/// \param cache The cache for common sub-expression elimination.
/// \return Evaluated result as ResultPtr.
///
template <Trace EvalTrace = Trace::Default, meta::can_evaluate_range Nodes,
          typename F, typename N, bool FHC>
  requires meta::leaf_node_evaluator<std::ranges::range_value_t<Nodes>, F>
ResultPtr evaluate(Nodes const& nodes,  //
                   auto const& layout,  //
                   F const& leaf_evaluator, CacheManager<N, FHC>& cache) {
  ResultPtr result;

  std::size_t i = 0;
  for (auto&& n : nodes) {
    if (!result) {
      result = evaluate<EvalTrace>(n, layout, leaf_evaluator, cache);
      ++i;
      continue;
    }

    detail::require_summable_roots(*std::ranges::begin(nodes), n, i++);
    ResultPtr pre = evaluate<EvalTrace>(n, layout, leaf_evaluator, cache);
    // the value of the first root may be held by others: \p cache, the leaf
    // evaluator, the caller
    if (result.use_count() != 1) result = result->clone();
    auto time =
        detail::timed_eval_inplace([&]() { result->add_inplace(*pre); });

    // logging
    if constexpr (detail::trace(EvalTrace)) {
      // SumInplace allocates nothing: it writes into the accumulator. hwmark
      // counts the cache plus both operands live at this moment; pre's
      // bytes are skipped only when pre aliases an already-counted buffer
      // (fetched full). pre comes back from the permute-wrapping evaluate, so
      // a permuted/phase-shifted read is a distinct buffer with its own
      // pointer and is added.
      size_t const hwmark = log::working_set(cache, result, pre);
      auto stat = log::EvalStat{
          .mode = log::EvalMode::SumInplace,
          .time = time,
          .mem_result = log::bytes(result),
          .mem_alloc = {0},
          .mem_hwmark = {cache.note_working_set(hwmark, n->hash_value())}};
      log::eval(stat, n->label(),
                log::slice_home_annot(n, cache.batch_context()));
    }
  }

  return result;
}

///
/// \tparam EvalTrace If Trace::On, trace is written to the logger's stream.
///                   Default is to follow Trace::Default, which is itself
///                   equal to Trace::On or Trace::Off.
/// \param nodes A range of node that can be evaluated using \p leaf_evaluator
/// as the
///              leaf evaluator. The evaluation result of the elements of
///              \p nodes will be summed up.
///
/// \param leaf_evaluator The leaf evaluator that satisfies
///           `meta::leaf_node_evaluator<Node, F>`.
/// \param cache The cache for common sub-expression elimination.
/// \return Evaluated result as ResultPtr.
/// \note Because this function takes no layout argument, it is only useful
///       to evaluate summations of the elements in the \p nodes when they
///       are scalar results.
///
template <Trace EvalTrace = Trace::Default, meta::can_evaluate_range Nodes,
          typename F, typename N, bool FHC>
  requires meta::leaf_node_evaluator<std::ranges::range_value_t<Nodes>, F>
ResultPtr evaluate(Nodes const& nodes,  //
                   F const& leaf_evaluator, CacheManager<N, FHC>& cache) {
  using annot_type = decltype([](std::ranges::range_value_t<Nodes> const& n) {
    return n->annot();
  });

  static_assert(std::is_default_constructible_v<annot_type>);
  return evaluate<EvalTrace>(nodes, annot_type{}, leaf_evaluator, cache);
}

///
/// \brief The multi-root dispatch entry.
/// Consults the cache's `multiroot_driver()` (cache_manager.hpp) and routes
/// the whole set of independent \p roots through it, returning one result per
/// root with no cross-root summation (a map, not a sum). A multi-root caller
/// has no cheap per-tree fallback that would still give the cross-root CSE
/// this entry point exists for (see `multiroot_driver_type`'s own doc
/// comment) -- so with no driver installed this throws rather than silently
/// degrading to N independent (non-CSE'd) evaluations. The intended driver
/// (installed via `cache.set_multiroot_driver(...)`) is the ordered
/// executor's `evaluate_ordered_multiroot` (ordered_executor.hpp), closed
/// over the caller's own `OrderedSchedule`/`RichSchedule`/`target`/batching
/// policy.
///
/// \param roots The independent root trees to evaluate; a subexpression
///        shared across two or more of them is built exactly once by a
///        driver that concatenates them into one schedule (the ordered
///        executor's own contract -- see `evaluate_ordered_multiroot`).
/// \param layouts The layout each root's own result is permuted to, one
///        entry per element of \p roots in the same order; same meaning as
///        the forest-range `evaluate`'s \p layout, applied per-root (not
///        once across a cross-root sum) -- this is what lets heterogeneous
///        roots (e.g. distinct CC residual annotations) each land in their
///        own layout.
/// \param leaf_evaluator Unused when a driver is installed (its own leaf
///        evaluator lives inside the driver's closure) -- present only so
///        this entry's own call signature matches the rest of the `evaluate`
///        family; kept for interface symmetry, not consulted directly here
///        (there being no per-tree fallback path to consult it on).
/// \param cache The cache whose `multiroot_driver()` is consulted.
/// \return One `ResultPtr` per element of \p roots, in \p roots' own order.
/// \throws Exception if `cache.multiroot_driver()` is unset -- there
///         is no per-root fallback; a multi-root caller must explicitly
///         install a driver that understands the cross-root CSE contract.
/// \throws Exception if `layouts.size() != roots.size()`.
///
template <Trace EvalTrace = Trace::Default, typename node_t, typename F,
          typename N, bool FHC>
  requires meta::leaf_node_evaluator<node_t, F>
container::svector<ResultPtr> evaluate_multiroot(
    container::svector<node_t> const& roots,
    container::svector<std::string> const& layouts,
    [[maybe_unused]] F const& leaf_evaluator, CacheManager<N, FHC>& cache) {
  static_assert(
      std::is_same_v<node_t, N>,
      "evaluate_multiroot: the roots' node type must match the cache's key "
      "type");
  if (layouts.size() != roots.size())
    throw Exception(
        "evaluate_multiroot: layouts.size() must equal roots.size() -- one "
        "layout per root is required");
  auto const& drv = cache.multiroot_driver();
  if (!drv)
    throw Exception(
        "evaluate_multiroot: no multiroot driver installed on the cache -- "
        "there is no per-root fallback; install one via "
        "cache.set_multiroot_driver(...) (e.g. ordered_executor.hpp's "
        "evaluate_ordered_multiroot, closed over an OrderedSchedule built "
        "from the SAME roots)");
  return drv(roots, layouts, cache);
}

///
/// \tparam EvalTrace If Trace::On, trace is written to the logger's stream.
///                   Default is to follow Trace::Default, which is itself
///                   equal to Trace::On or Trace::Off.
/// \brief Evaluate given node (or a range of nodes) using an empty cache
///        manager. Calls the other sequant::evaluate function overloads.
/// \see evaluate.
/// \return Evaluated result as ResultPtr.
///
template <Trace EvalTrace = Trace::Default, typename... Args>
  requires(!detail::any_type_is_cache_manager<Args...>)
ResultPtr evaluate(Args&&... args) {
  using Node = std::remove_cvref_t<decltype(detail::node0(
      detail::arg0(std::forward<Args>(args)...)))>;
  auto cache = CacheManager<Node>::empty();
  return evaluate<EvalTrace>(std::forward<Args>(args)..., cache);
}

/// Empty-cache overload of the recursive engine (see \c evaluate_impl): builds
/// on a fresh CacheManager. Used by the batched evaluator's hoisted-invariant
/// build so that re-entry stays spelled evaluate_impl rather than the top-level
/// evaluate.
template <Trace EvalTrace = Trace::Default, typename... Args>
  requires(!detail::any_type_is_cache_manager<Args...>)
ResultPtr evaluate_impl(Args&&... args) {
  using Node = std::remove_cvref_t<decltype(detail::node0(
      detail::arg0(std::forward<Args>(args)...)))>;
  auto cache = CacheManager<Node>::empty();
  return evaluate_impl<EvalTrace>(std::forward<Args>(args)..., cache);
}

///
/// \tparam EvalTrace If Trace::On, trace is written to the logger's stream.
///                   Default is to follow Trace::Default, which is itself
///                   equal to Trace::On or Trace::Off.
/// \brief Calls sequant::evaluate followed by the particle-symmetrization
///        function.
///        The number of particles is inferred by the tensor present in the
///        evaluation node(s). Presence of odd-ranked tensors in the evaluation
///        node(s) is an error.
/// \return Evaluated result as ResultPtr.
///
template <Trace EvalTrace = Trace::Default, typename... Args>
ResultPtr evaluate_symm(Args&&... args) {
  ResultPtr pre = evaluate<EvalTrace>(std::forward<Args>(args)...);
  SEQUANT_ASSERT(pre);
  ResultPtr result;
  auto time = detail::timed_eval_inplace([&]() { result = pre->symmetrize(); });

  // logging
  if constexpr (detail::trace(EvalTrace)) {
    // cache is owned by the inner evaluate call and out of scope here;
    // hwmark reflects only the local working set (pre + freshly allocated
    // result both live during the symmetrize op).
    auto stat = log::EvalStat{.mode = log::EvalMode::Symmetrize,
                              .time = time,
                              .mem_result = log::bytes(result),
                              .mem_alloc = log::bytes(result),
                              .mem_hwmark = log::bytes(pre, result)};
    log::eval(
        stat,
        detail::node0(detail::arg0(std::forward<Args>(args)...))->label());
  }

  return result;
}

///
/// \tparam EvalTrace If Trace::On, trace is written to the logger's stream.
///                   Default is to follow Trace::Default, which is itself
///                   equal to Trace::On or Trace::Off.
/// \brief Calls sequant::evaluate followed by the anti-symmetrization function
/// on
///        the bra indices and the ket indices. The bra and ket indices are
///        inferred from the evaluation node(s).
/// \return Evaluated result as ResultPtr.
///
template <Trace EvalTrace = Trace::Default, typename... Args>
ResultPtr evaluate_antisymm(Args&&... args) {
  ResultPtr pre = evaluate<EvalTrace>(std::forward<Args>(args)...);
  SEQUANT_ASSERT(pre);

  auto const& n0 = detail::node0(detail::arg0(std::forward<Args>(args)...));

  ResultPtr result;
  auto time = detail::timed_eval_inplace([&]() {
    // the bra rank of the value: a leaf's placeholder may be the stored
    // spelling, which its transform exchanges, while an internal node's is
    // already the denoted one; denoted_expr() gives the denoted spelling of
    // both
    result = pre->antisymmetrize(
        n0->denoted_expr()->template as<Tensor>().bra_rank());
  });

  // logging
  if constexpr (detail::trace(EvalTrace)) {
    // See Symmetrize for the rationale on hwmark.
    auto stat = log::EvalStat{.mode = log::EvalMode::Antisymmetrize,
                              .time = time,
                              .mem_result = log::bytes(result),
                              .mem_alloc = log::bytes(result),
                              .mem_hwmark = log::bytes(pre, result)};
    log::eval(stat, n0->label());
  }
  return result;
}

/// \brief Builds a custom evaluator (see CacheManager::custom_evaluator_type)
/// that evaluates a subtree in batches over a contracted index, to bound the
/// peak memory of intermediates that carry that index.
///
/// For each node it is consulted on, the returned evaluator chooses a batch
/// mode \c K from the modes the optimizer annotated at that node
/// (\c EvalExpr::node_slice_mask; see the \c pick_sliceable lambda); it
/// declines if the node carries no accepted annotation. Annotations are
/// authoritative -- there is no heuristic fallback, so a node the
/// peak-constrained optimizer did not ask to batch is never batched. It asks
/// the backend to partition \c K into contiguous, whole-tile element-range
/// batches of at most
/// \p target_batch_size(K) elements each -- the target is an upper bound, not a
/// goal (Result::mode_batches). Mode selection is sliceability-aware: it takes
/// the first accepted mode that actually partitions into more than one batch in
/// the current (possibly already-outer-sliced) context, so a mode already
/// sliced by an outer re-entry is skipped and the node advances to its next
/// annotated mode; if no candidate is sliceable it declines (leaving small /
/// unselected / already-fully-sliced indices to the standard scheme).
///
/// A node the optimizer priced with *several* annotated modes is sliced on each
/// of them, and annotated modes may also sit at *different* nodes of one tree;
/// either way the batching nests. The per-batch scratch cache carries a
/// reinstalled copy of this evaluator, so when the standard-scheme replay of an
/// outer batch reaches an annotated node -- an inner one, or the same node with
/// a still-unsliced mode -- the evaluator fires again and slices the next mode
/// within the outer batch -- `for outer-batch: for inner-batch: replay`.
/// The reinstalled evaluator closes over the outer-sliced leaf evaluator, so
/// inner slicing composes on top of the outer slice; nesting is exact by the
/// same `sum_K = sum_{batches} sum_{K in batch}` identity applied per mode, and
/// a captured depth counter backstops runaway re-entry.
///
/// Otherwise it *replays the build of every compatible persistent final* in
/// the same batch passes: the group is the trigger node plus every key of
/// \p cache that is registered persistent, not yet alive, and batches over an
/// mode with the identical realized partition. Per batch, each group member is
/// evaluated by the standard scheme -- with every leaf carrying the member's
/// batch mode sliced to the batch's element range -- on a shared *registered*
/// scratch cache (see detail::make_batched_scratch), so sub-intermediates
/// repeated within a member (canonically-equal siblings) or shared between
/// members are evaluated once per batch, exactly as the real cache would share
/// them; the per-member partials are summed across batches. This is exact
/// because `sum_K = sum_{batches} sum_{K in batch}`, and never materializes
/// the whole batch-mode extent of any intermediate at once. Completed members
/// are stored into \p cache (canonical-phase convention); the trigger's result
/// is returned for evaluate() to cache as usual. Members nested inside other
/// members evaluate in earlier passes and are then seeded (slice-free w.r.t.
/// the outer batch mode) or re-derived sliced in the outer pass. Considering a
/// group candidate costs one leaf evaluation (the mode_batches probe); with an
/// unregistered (empty) cache the group is just the trigger.
///
/// Why a *group* of trees rather than the trigger alone: sub-intermediates are
/// shared between separately-intercepted finals, and a scratch scoped to one
/// final cannot see the other consumers. Concretely, in DF-based PNO-CCSD the
/// half-transformed DF factor gC = g.C (g the 3-index DF factor carrying the
/// aux index K, C the PNO coefficients) feeds both canonically-equal gCC
/// children of the particle-particle-ladder intermediate W = gCC.gCC *and* the
/// triply-transformed final gCCC. Unbatched, the real cache builds gC once and
/// serves all three uses (its keys are canonical, max_life = 3). Batching each
/// final in isolation rebuilds gC n_batches times *per final* -- the shared
/// scratch of a single pass dedups W's two gCC children within each batch, but
/// cross-final sharing with gCCC is restored only by streaming both finals
/// over the same batch partition in the same passes, which brings gC back to
/// one evaluation per batch (work parity with the unbatched path, at sliced
/// rather than full intermediate peak memory).
///
/// \param leaf_evaluator the leaf evaluator (captured).
/// \param target_batch_size per-index function
///        `std::function<std::size_t(Index const&)>` returning the per-batch
///        slice size (in elements) for a given (batch-mode) index -- an upper
///        BOUND, not a goal. Backend-neutral: a tiled backend rounds batch
///        boundaries to tile boundaries (down to a tile multiple), so realized
///        batches are uneven and each covers at most this many elements, except
///        the one-tile floor (a lone tile larger than the target).
/// \param accept predicate selecting which contracted indices may be batched
///        (e.g. only those in the auxiliary/RI IndexSpace). Defaults to any.
/// \param make_scope_guard factory, called with the batch count, returning an
///        RAII object held for the duration of the batched partial
///        contractions; a backend may use it to relax block-sparse screening
///        (scaled by the batch count) so per-batch screening does not drop
///        small contributions that are significant once summed over the full
///        batch mode. Defaults to a no-op (make_no_scope_guard).
///        Nested levels: when annotated modes sit at different nodes of one
///        tree (see the nesting note above the class), the re-entrant inner
///        evaluator is built with this same factory (unchanged, along with
///        \p accept, \p is_volatile, \p persistent_only and \p
///        target_batch_size -- see the reinstall below), so the inner level
///        constructs its own guard from `make_scope_guard(inner_batches)`.
///        The outer guard is held for the outer level's entire batch loop,
///        which includes the per-batch evaluate() calls that re-enter and
///        construct the inner guard -- so both guards are alive
///        simultaneously while the innermost contractions run. A backend
///        factory that relaxes screening scaled by its own level's batch
///        count therefore composes multiplicatively across nesting depth:
///        net relaxation = product of batch counts over all nesting levels
///        (outer_batches * inner_batches * ...), matching the invariant that
///        a contribution significant over the full product of batch modes
///        must not be screened away in any individual (outer-cell,
///        inner-cell, ...) combination. No extra bookkeeping is needed to
///        achieve this -- it falls out of RAII scoping plus unchanged
///        threading of the factory through re-entry; see
///        "nested scope guards compose multiplicatively" in test_eval_ta.cpp
///        for a structural proof (dense TensorD has no real screening to
///        relax, so it spies on guard construction/destruction instead).
/// \param is_volatile predicate flagging a volatile leaf node (e.g. an
///        amplitude tensor); the evaluator declines to batch any node whose
///        subtree contains such a leaf, so only persistent (build-once)
///        subtrees are streamed. Defaults to never_volatile (no persistence
///        gate). Same classification as the eval cache's volatility predicate.
///        Kept last so the prior 4-argument form (…, accept, make_scope_guard)
///        still compiles unchanged.
struct accept_any_index {
  bool operator()(Index const&) const noexcept { return true; }
};

/// Default scope-guard factory for make_batched_custom_evaluator: produces a
/// no-op guard. A backend may supply a factory whose returned RAII object
/// relaxes block-sparse screening for the duration of the batched partial
/// contractions, so that a result block whose norm clears the screening
/// threshold over the *full* batch mode is not dropped in every individual
/// batch (which would lose its contribution to the sum). The factory is called
/// with the batch count, so the backend can scale the relaxation accordingly
/// (e.g. divide a Cauchy-Schwarz norm-product screening threshold by n_batches:
/// the bound for a sub-sum over 1/n of the batch mode is ~1/n of the full
/// bound). See make_batched_custom_evaluator's \p make_scope_guard parameter.
///
/// Nesting: the factory is reused unchanged at every re-entrant (nested) level
/// (see \p make_scope_guard's doc on make_batched_custom_evaluator), so nested
/// levels each construct their own guard, scaled by their own level's batch
/// count, and the outer guard(s) remain alive while the inner one is
/// constructed and used. A per-level relaxation therefore composes
/// multiplicatively: net relaxation = product of batch counts over all alive
/// nesting levels, which is exactly the factor needed for a contribution
/// significant over the full product of batch modes to survive per-cell
/// screening at every nesting depth.
struct no_scope_guard {};
struct make_no_scope_guard {
  no_scope_guard operator()(std::size_t /*n_batches*/) const noexcept {
    return {};
  }
};

/// Default node-volatility predicate for make_batched_custom_evaluator: no node
/// is volatile, so batching is gated only by the index predicate. A caller may
/// instead supply a predicate flagging volatile (e.g. amplitude-dependent) leaf
/// nodes; the evaluator then declines to batch any node whose subtree contains
/// such a leaf, so only persistent (build-once) subtrees are streamed over the
/// batch mode (a volatile subtree is rebuilt every evaluation, so batching it
/// would pay the partition + relaxed-screening cost on every pass for no
/// lasting memory benefit).
struct never_volatile {
  template <typename Node>
  bool operator()(Node const&) const noexcept {
    return false;
  }
};

/// \return whether any node in the subtree rooted at \p n satisfies \p pred.
/// \note Iterative (an explicit stack), not recursive: this is called on whole
///       values, a forest root included (ordered_executor.hpp's volatile_of
///       resolves a value id to its node and asks this), and a residual reaches
///       the evaluator as a single in-place Sum tree whose left spine is as
///       deep as the term count. Pushing the right child before the left one
///       keeps the visit order the recursion's pre-order, so the short-circuit
///       sees the same first satisfying node.
template <typename Node, typename Pred>
[[nodiscard]] bool subtree_any(Node const& n, Pred const& pred) {
  // Small-buffer stack: the hot callers are per-node / per-value
  // (place_at_this_level's `collect` asks this of every non-leaf node of every
  // member root, and the ordered path's volatile_of asks it once per value),
  // and the recursion this replaced allocated nothing -- so the pending
  // frontier, which for anything but a deep spine is a handful of pointers,
  // stays on the stack. It still grows onto the heap for the spine case, which
  // is the point.
  container::svector<Node const*, 32> stack{&n};
  while (!stack.empty()) {
    Node const& c = *stack.back();
    stack.pop_back();
    if (pred(c)) return true;
    if (!c.leaf()) {
      stack.push_back(&c.right());
      stack.push_back(&c.left());
    }
  }
  return false;
}

namespace detail {

/// The scratch cache for one batched replay pass, plus the alive persistent
/// real-cache entries to pre-seed it with: the seeds are registered persistent
/// in the scratch so they survive the per-batch reset(), and the caller copies
/// their values in before the batch loop.
template <typename TreeNode, bool FHC>
struct BatchedScratch {
  CacheManager<TreeNode, FHC> cache;
  std::vector<TreeNode const*> seeds;
};

/// \brief Builds the scratch CacheManager for one batched replay pass over
/// \p members (each a subtree root paired with its batch mode).
///
/// Walks every member subtree with the same pruned counting walk as
/// cache_manager() (descend on first visit of a canonical-equal node, so
/// counts match access counts under caching -- and also on a re-encounter
/// whose slicing signature differs from the first visit's, so that
/// descendants' signatures under an inconsistently-sliced occurrence are
/// recorded rather than hidden by the prune) and registers every internal
/// subnode that repeats AND has a consistent slicing signature -- the position
/// of the containing member's batch mode in the subnode's canon_indices(), or
/// its absence, and likewise of each axis of the loops enclosing \p real
/// (whose values are already sliced along them) -- across all occurrences.
/// Signature consistency is what makes a scratch hit exact across members:
/// canonical equality maps the index at canonical position p to the index at
/// position p, so equal signatures plus equal realized element ranges
/// (guaranteed by the caller's grouping) imply identical slices.
/// Inconsistently-sliced subnodes are not registered and so are evaluated per
/// occurrence, unshared. Count inexactness arising from the pruned walk is
/// benign: an undercount makes evaluate() recompute a drained entry, an
/// overcount keeps an entry until the per-batch reset().
///
/// Subnodes whose signature is consistently 'absent' (no leaf below carries
/// the mode -- the mode is contracted at the member's root, so a subtree
/// containing a mode-carrying leaf carries the mode free in its
/// canon_indices()) have batch-invariant full values; those that are alive
/// persistent entries of \p real are returned as seeds and the caller copies
/// their values into the scratch before the batch loop.
///
/// \note The ordered (table-driven) executor does not come through here: it
/// resolves every operand read from the cell table's own storage, so the
/// seeding discipline below is the forest-descent one and the only one.
template <typename TreeNode, bool FHC, typename Members>
[[nodiscard]] BatchedScratch<TreeNode, FHC> make_batched_scratch(
    Members const& members, CacheManager<TreeNode, FHC> const& real) {
  using Hasher = TreeNodeHasher<TreeNode, FHC>;
  using Comp = TreeNodeEqualityComparator<TreeNode>;

  // The batch's external modes: obtained exactly as the evaluator obtains them
  // (partition each member root's node_slice_mask() by BatchModeType). An
  // External mode is an external that survives free onto a node's result, so a
  // node carrying one is not batch-invariant under that mode -- its value
  // depends on the external slice. When the caller nests an External mode
  // outside a Contracted one (the External mode is sliced by an outer re-entry,
  // then this scratch batches an inner Contracted mode), a persistent
  // intermediate that carries the External mode but not the Contracted `mode`
  // would look seedable under `mode` alone -- yet seeding its full
  // (unsliced-external) value would be wrong under the outer slice. Tracking
  // the External modes in the signature (below) forbids seeding/sharing such
  // nodes. When there is no External mode this list is empty and every
  // External-derived test is a no-op, leaving the Contracted-only behavior
  // untouched.
  container::svector<Index> ext_axes;
  for (auto const& [root, mode] : members) {
    if (root->leaf()) continue;
    for (auto const& [ix, knd] : (*root)->node_slice_mask())
      if (knd == BatchModeType::External &&
          std::find(ext_axes.begin(), ext_axes.end(), ix) == ext_axes.end())
        ext_axes.push_back(ix);
  }

  // The axes of the loops enclosing this scratch: \p real's values are
  // already sliced along them. Two canonically-equal occurrences that bind
  // an enclosing axis to different positions (or one binds it and the other
  // does not) hold different slices of one canonical value, so they are not
  // shared.
  container::svector<Index> encl_axes;
  for (auto const& e : real.batch_context())
    encl_axes.push_back(e.exact_axis ? *e.exact_axis : e.axis);

  struct Meta {
    std::size_t count = 0;
    std::optional<std::size_t> sig;
    // Positions of each External mode (in ext_axes order) in this node's
    // canonical result indices, or nullopt if the node does not carry it. This
    // is a function of the (canonical) node alone, so it is identical across
    // all occurrences of a canonically-equal node.
    container::svector<std::optional<std::size_t>> ext_sig;
    // Positions of each enclosing axis (in encl_axes order); unlike ext_sig it
    // may differ across occurrences, which then makes the node inconsistent.
    container::svector<std::optional<std::size_t>> encl_sig;
    bool consistent = true;
  };
  std::unordered_map<TreeNode const*, Meta, Hasher, Comp> meta;

  // The external-mode signature (positions of each ext axis on n's result, or
  // absent) is exactly slicing_signature(n, ext_axes); the batch-mode `sig`
  // below is the single-mode case, index_position(n, mode).
  auto ext_sig_of = [&ext_axes](TreeNode const& n) {
    return slicing_signature(n, ext_axes);
  };

  // Iterative pre-order (an explicit stack, not recursion): a member root can
  // be the node `evaluate` was called on -- a forest root, i.e. the residual's
  // single in-place Sum tree, whose left spine is as deep as the term count --
  // so a recursive descent here is O(spine) in call frames. Pushing the right
  // child before the left one keeps the pop order the recursion's pre-order, so
  // which occurrence is the `first` one (and so every recorded signature and
  // count) is unchanged.
  auto visit = [&meta, &ext_sig_of, &encl_axes](TreeNode const& root,
                                                Index const& mode) -> void {
    std::vector<TreeNode const*> stack{&root};
    while (!stack.empty()) {
      TreeNode const& n = *stack.back();
      stack.pop_back();
      if (n.leaf()) continue;
      auto const sig = index_position(n, mode);
      auto const esig = ext_sig_of(n);
      auto const csig = slicing_signature(n, encl_axes);
      auto const [it, first] = meta.try_emplace(&n);
      auto& e = it->second;
      if (first) {
        e.sig = sig;
        e.ext_sig = esig;
        e.encl_sig = csig;
      } else if (e.sig != sig || e.ext_sig != esig || e.encl_sig != csig) {
        e.consistent = false;
      }
      ++e.count;
      // Prune a re-encounter only when its signature matches the first one:
      // canonical equality maps canonical position p to position p, so an
      // equal signature here implies the descendants' signatures equal those
      // already recorded on the first walk (deeper accesses shared and
      // counted). A differing signature gives no such guarantee -- descend so
      // descendants' signatures under this occurrence are recorded too;
      // otherwise a descendant sliced differently only under this (unshared,
      // pruned) occurrence could pass the guard and serve wrong slices. The
      // extra descendant counts are real accesses: an inconsistently-sliced
      // occurrence is evaluated per occurrence, not served from the scratch at
      // n. The External signature is invariant across occurrences (a function
      // of the canonical node), so folding it into the match only tightens the
      // guard; the enclosing-axis signature is matched like the batch mode's.
      if (!first && e.sig == sig && e.ext_sig == esig && e.encl_sig == csig)
        continue;
      stack.push_back(&n.right());
      stack.push_back(&n.left());
    }
  };
  for (auto const& [root, mode] : members) {
    if (root->leaf()) continue;
    // member roots are accumulated by the caller, not cached here.
    visit(root->left(), mode);
    visit(root->right(), mode);
  }

  std::unordered_map<TreeNode, std::size_t, Hasher, Comp> reg;
  std::unordered_set<TreeNode, Hasher, Comp> seed_keys;
  std::vector<TreeNode const*> seeds;
  for (auto const& [ptr, e] : meta) {
    if (!e.consistent) continue;  // ambiguous slicing: never share
    // A node carrying any batched External mode has an external slice a
    // seeded/home-read full value would ignore -- so it is never
    // shareable-full.
    bool const carries_ext =
        std::any_of(e.ext_sig.begin(), e.ext_sig.end(),
                    [](auto const& p) { return p.has_value(); });
    // Seed an alive persistent batch-invariant real entry into the scratch
    // (persistent so it survives reset()), else register a repeated subnode.
    bool const seedable =
        !e.sig && !carries_ext && real.persistent(*ptr) && real.alive(*ptr);
    if (seedable) {
      seeds.push_back(ptr);
      seed_keys.insert(*ptr);
      reg.emplace(*ptr, e.count);  // count ignored for persistent entries
    } else if (e.count >= 2) {
      reg.emplace(*ptr, e.count);
    }
  }
  auto is_persistent = [seed_keys = std::move(seed_keys)](TreeNode const& n) {
    return seed_keys.contains(n);
  };
  CacheManager<TreeNode, FHC> scratch{std::move(reg), std::move(is_persistent)};
  return {std::move(scratch), std::move(seeds)};
}

}  // namespace detail

/// Opt-in sink for the batched evaluator's per-batch scratch high-watermarks.
/// The batched replay runs each aux/mu~ batch in a separate scratch
/// CacheManager whose transients never enter the outer cache, so the outer
/// cache's working_set_hwmark() misses the batched-inner peak. When a non-null
/// PeakSink is threaded through make_batched_custom_evaluator (and its nested
/// re-instantiations), each scratch's high-watermark folds (max) into this one
/// global accumulator, yielding the true batched-replay peak. A null sink
/// (the default) folds nothing and leaves each scratch's mark local.
using PeakSink = std::atomic<double>*;

/// \tparam EvalTrace trace level for the evaluator's own nested re-entries
///         (the per-batch/per-member \c evaluate_impl calls on the scratch
///         cache, and the re-installed inner evaluators). It is an explicit
///         template parameter rather than an in-body \c Trace::Default because
///         the returned closure's mangled name does not otherwise encode it:
///         two TUs that disagree about \c Trace::Default (e.g. one of them
///         defines \c SEQUANT_EVAL_TRACE) would emit the same closure symbol
///         with different bodies and the linker would silently keep one of
///         them, so a trace-enabled caller could end up running the
///         untraced body -- and with it none of the compile-time-gated
///         \c note_working_set() calls the \p peak sink folds. Defaulting to
///         \c Trace::Default keeps every existing call site unchanged, while
///         the value now rides in the type.
template <Trace EvalTrace = Trace::Default, typename F,
          typename IndexPredicate = accept_any_index,
          typename ScopeGuardFactory = make_no_scope_guard,
          typename IsVolatile = never_volatile>
[[nodiscard]] auto make_batched_custom_evaluator(
    F leaf_evaluator,
    std::function<std::size_t(Index const&)> target_batch_size,
    IndexPredicate accept = {}, ScopeGuardFactory make_scope_guard = {},
    IsVolatile is_volatile = {}, bool persistent_only = false,
    std::size_t depth = 0, PeakSink peak = nullptr) {
  return [leaf_evaluator = std::move(leaf_evaluator),
          target_batch_size = std::move(target_batch_size), accept, is_volatile,
          persistent_only, depth, peak,
          make_scope_guard](auto const& node, auto& cache) -> ResultPtr {
    // Runaway backstop: nesting re-enters this evaluator on the per-batch
    // scratch (see the reinstall below), incrementing depth once per nested
    // mode. Real trees nest a handful of modes deep; a large depth signals a
    // non-terminating re-entry (e.g. a mis-annotated mode that never shrinks).
    SEQUANT_ASSERT(depth < 8);
    // Slice a value to the current batch block for the `hops` innermost
    // enclosing batch loops that `nd` carries (see the Enter-stage
    // slice_to_use in evaluate() -- this is the same primitive, reachable from
    // the closure-internal probes below that bypass the Enter stage). `cache`
    // is the cache the closure fired on, so cache.batch_context() is this
    // node's enclosing context.
    auto slice_to_use = [&cache](ResultPtr value, auto const& nd,
                                 std::size_t hops) -> ResultPtr {
      auto const& ctx = cache.batch_context();
      std::size_t const d = ctx.size();
      // See the assert on the evaluate() copy of this lambda: hops <= d always
      // (one batch_context push + <=1 parent link per level); a violation would
      // underflow `d - hops` and silently under-slice.
      SEQUANT_ASSERT(hops <= d);
      for (std::size_t i = d - hops; i < d; ++i) {
        auto const& axis = ctx[i].axis;
        auto const& blk = ctx[i].range;
        if (auto const p = index_position(nd, axis))
          value = value->slice_mode(*p, blk.first, blk.second);
      }
      return value;
    };
    // A leaf evaluator that slices each fetched leaf to the enclosing batch
    // blocks, over the whole enclosing nest. Used at the three closure-internal
    // sites (pick_sliceable probe, carrier_full pre-size, hoist build) that
    // consume leaf slicing but bypass the Enter stage; feeding the raw
    // leaf_evaluator there would un-slice the enclosing loops and break the
    // "K is not re-picked" invariant (a re-entered probe would see K's full
    // extent and re-batch it). The main value path does not use this: it re-
    // enters evaluate() with the raw leaf_evaluator and lets the Enter-stage
    // slice_to_use do the slicing.
    auto slice_leaf = [&](auto const& ln) -> ResultPtr {
      if constexpr (!meta::variance_aware_leaf_evaluator<F>)
        sequant::detail::reject_slot_variances(*ln);
      return slice_to_use(leaf_evaluator(ln), ln, cache.batch_context().size());
    };
    // declares what leaf_evaluator does
    auto sliced_leaf = [&slice_leaf]() {
      if constexpr (meta::variance_aware_leaf_evaluator<F>)
        return variance_aware(slice_leaf);
      else
        return slice_leaf;
    }();
    // Synthesized DAG-scope level for a forest-evaluator push: this firing
    // realizes exactly one loop over `cache`'s own enclosing context, so every
    // push site below shares the same depth (`cache.batch_context().size() +
    // 1`, matching build_ordered_schedule's `d + 1` convention -- see
    // DagScopeLevel's doc comment) and differs only in the pushed axis's
    // basis key. Plumbing only: nothing resolves by `level` on this path -- the
    // forest evaluator resolves by exact axis (`exact_axis`, filled at each
    // push site below).
    auto const synth_level = [&cache](Index const& ax) -> DagScopeLevel {
      return DagScopeLevel{.depth = cache.batch_context().size() + 1,
                           .space = eval::loop_space_key(ax)};
    };
    // Mode selection is sliceability-aware and realizes the optimizer's
    // multi-mode nesting one mode per depth level. candidate_axes lists this
    // node's batch modes in the optimizer's annotated order (see
    // EvalExpr::node_slice_mask), keeping the accepted annotations.
    //
    // The optimizer's annotations are authoritative at every depth: a node
    // carrying no accepted annotation means "do not batch this node", and is
    // left unbatched. There is deliberately no heuristic fallback -- batching
    // is only ever realized where the peak-constrained optimizer asked for it,
    // so every realized batch loop is one the cost model priced. (Callers
    // therefore cannot batch without a peak budget: no budget => the optimizer
    // emits no annotations => nothing batches. See BatchPolicy::peak_threshold
    // and, on the MPQC side, validate_batch_config.)
    auto candidate_axes =
        [&accept](auto const& n) -> container::svector<Index> {
      container::svector<Index> out;
      for (auto const& entry : n->node_slice_mask())
        if (accept(entry.first)) out.push_back(entry.first);
      return out;
    };
    // Pick the first candidate mode that is actually sliceable (partitions into
    // > 1 batch) in this (possibly already-outer-sliced) context, returning it
    // together with its realized partition. A mode already sliced by an outer
    // re-entry yields a single batch on the sliced leaf and is skipped, so a
    // nested re-entry on the same node advances to the node's next annotated
    // mode -- realizing `for K-batch: for mu1-batch: replay` at one multi-mode
    // node. The recursive reinstall below walks one mode per depth level (the
    // depth < 8 backstop bounds the re-entry).
    auto pick_sliceable = [&](auto const& n)
        -> std::optional<std::pair<
            Index, container::svector<std::pair<std::size_t, std::size_t>>>> {
      BackendArrayOps const* const aops = cache.array_ops();
      auto const& ectx = cache.batch_context();
      // Is ix's mode already sliced by an enclosing block, so it must not be
      // re-picked? Mirrors slice_to_use exactly: an exact context axis slices
      // ix.
      auto already_sliced = [&](Index const& ix) {
        return detail::batch_range_of(ectx, ix).has_value();
      };
      for (Index const& ix : candidate_axes(n)) {
        if (already_sliced(ix)) continue;
        SEQUANT_ASSERT(aops &&
                       "batched forest eval requires backend array-ops "
                       "(CacheManager::set_array_ops)");
        // Refusal: the batches of a doublet axis are blocks of the up half
        // of its space, each to be joined with its down partner block; the
        // forest slices a value by index equality, one contiguous block per
        // batch, so its batches would cover half the space.
        if (aops->doublet_shift(ix) != 0)
          throw Exception(
              "batched forest evaluation: the loop axis " +
              toUtf8(ix.full_label()) +
              " is a doublet axis (BackendArrayOps::axis_doublet_shift), "
              "whose batches only the ordered executor slices");
        auto b = aops->axis_batches(ix, target_batch_size(ix));
        if (b.size() > 1) return std::make_pair(ix, std::move(b));
      }
      return std::nullopt;
    };

    // Persistence gate (opt-in via persistent_only): when set, decline to batch
    // any subtree containing a volatile leaf -- such a subtree is rebuilt every
    // evaluation, so batching pays the partition + relaxed-screening cost each
    // pass to amortize over nothing. By default (persistent_only == false) we
    // batch across the board: slicing the batch mode reduces the footprint of
    // any mode-carrying intermediate regardless of volatility, and the cost
    // model credits it accordingly, so the runtime must realize it too. (When
    // is_volatile is never_volatile the gate is moot either way.)
    if (persistent_only && subtree_any(node, is_volatile)) {
      return nullptr;
    }

    auto picked = pick_sliceable(node);
    if (!picked) {
      return nullptr;  // no accepted, sliceable mode (nothing to gain)
    }
    Index const K = std::move(picked->first);
    auto const batches = std::move(picked->second);

    using node_t = std::remove_cvref_t<decltype(node)>;
    using member_t = std::pair<node_t const*, Index>;
    TreeNodeEqualityComparator<node_t> const eq;

    // Classify the picked mode by BatchModeType. K is a batch mode of `node`;
    // the optimizer stamps it contracted (summed away -> block partials
    // accumulate) or external (an external index free on the node's result ->
    // block partials are disjoint slices, scattered into a pre-sized result).
    // The depth-0 heuristic fallback only ever yields a contracted index, so an
    // mode absent from node_slice_mask() is Contracted, so an unannotated
    // node takes the Contracted-only path with no External entry.
    BatchModeType picked_kind = BatchModeType::Contracted;
    for (auto const& [ix, knd] : node->node_slice_mask())
      if (ix == K) {
        picked_kind = knd;
        break;
      }

    // Per-level placement (order-aware only). This
    // firing realizes a batch loop over `K` at runtime `depth`. A
    // member-subtree node invariant to this loop (it does not carry `K` on its
    // result) is built once at its home level and served to every batch body
    // through the scope chain, rather than rebuilt per batch. A node's
    // residency (the batch modes it is variant to) is its \c sliced_modes():
    // the cross-occurrence lifetime-mask meet of all batched modes -- External
    // (occ) and Contracted (aux) alike -- that live on the node's own result
    // slots (consistent placement across occurrences -> CSE). A node variant to
    // an outer aux loop carries that aux free on a result slot, so the aux mode
    // survives the meet into sliced_modes.
    // A node is invariant to this loop iff `K` is not in its residency. Its
    // home level is the deepest enclosing batch_context entry whose mode is in
    // the residency (the innermost enclosing loop it is variant to); -1 (the
    // chain root / run-term cache) if it is invariant to the whole nest. The
    // node is built once at that level (walk-up), sliced to its home blocks,
    // and reused across this loop's batches. A node carrying `K` (K in its
    // residency) is loop-local: it is left to inline evaluation (descend),
    // which finds any deeper-hoisted invariants through the chain -- so
    // descending never rebuilds them.
    //
    // The walk-up decides placement from the residency-derived home level, and
    // hoists a node iff `K` is not in its sliced_modes (an External carrier has
    // K in sliced_modes -> loop-local -> descended, never hoisted).
    // The order-aware gate is the emitted `batch_order_aware()` bit (true for
    // every node the order-aware cost model emitted, including a whole-nest
    // invariant whose residency is empty): on the off path every node is
    // order-blind, so `targets` is empty, set_parent is not wired, and the
    // per-batch replay is left untouched. The bit is a positive signal an
    // empty residency cannot provide -- it is what distinguishes an off-path
    // all-full node (do not hoist) from an order-aware whole-nest invariant
    // (hoist to the root).
    auto place_at_this_level = [&](auto& scratch_cache, auto& parent_cache,
                                   std::vector<node_t const*> const&
                                       member_roots) {
      // The enclosing batch loops (strictly outer to this firing); this
      // level's mode K and any inner loop are not in it. A node is
      // hoistable here iff every residency (sliced_modes) mode is one of
      // these outer loops: then it is invariant to this loop and to every
      // inner loop, so its home is its deepest enclosing residency level
      // and it is built once there. If a residency mode is K (loop-local)
      // or an inner mode (its home is a deeper loop), it is not all-outer
      // -> descend, so the deeper level handles it sliced. The deepest
      // residency being outer <=> all residency outer (deepest is the max);
      // a node carrying an inner mode is deliberately not hoisted at this
      // outer level, since hoisting it would hold an aux carrier full over
      // aux at the outer occ level.
      auto const& ectx = parent_cache.batch_context();  // enclosing loops
      auto in_ectx = [&ectx](Index const& m) -> bool {
        for (auto const& e : ectx)
          if (e.axis == m) return true;
        return false;
      };
      auto residency_all_outer = [&in_ectx](node_t const& n) -> bool {
        for (auto const& ix : n->sliced_modes())
          if (!in_ectx(ix)) return false;
        return true;
      };
      // Placement here is purely the seed, so an order-aware,
      // residency-all-outer node is hoisted to its seed home (full on any
      // demoted mode), including a node carrying an external
      // node_slice_mask() stamp absent from its sliced_modes. A value
      // cached at its seed home is the same value the descended path
      // produces -- the Enter-stage slice-on-use slices it to the block
      // when a nested external loop consumes it -- so this is a placement
      // choice only, never a change of result. The table-driven ordered
      // executor makes its own placement decisions on cells.
      std::vector<node_t const*> targets;
      // Iterative pre-order (explicit stack): a member root can be the node
      // `evaluate` was called on -- a forest root, i.e. the residual's
      // single in-place Sum tree, whose left spine is as deep as the term
      // count -- so a recursive descent here is O(spine) in call frames.
      // Right pushed before left, so the pop order is the recursion's
      // pre-order and `targets` comes out in the same order.
      auto collect = [&](node_t const& root) -> void {
        std::vector<node_t const*> stack{&root};
        while (!stack.empty()) {
          node_t const& n = *stack.back();
          stack.pop_back();
          if (n.leaf()) continue;
          if (n->batch_order_aware() && residency_all_outer(n) &&
              !subtree_any(n, is_volatile)) {
            auto shares = [&](node_t const* p) { return eq(*p, n); };
            if (std::none_of(targets.begin(), targets.end(), shares))
              targets.push_back(&n);
            continue;  // built as a unit -- do not descend into it
          }
          stack.push_back(&n.right());
          stack.push_back(&n.left());
        }
      };
      for (node_t const* m : member_roots) {
        if (m->leaf()) continue;
        collect(m->left());
        collect(m->right());
      }
      if (targets.empty()) return;
      // Wire the scope chain only when there is something to hoist, which
      // keeps the off path unwired.
      scratch_cache.set_parent(&parent_cache);
      auto in_residency = [](node_t const& n, Index const& m) -> bool {
        auto const& sm = n->sliced_modes();
        return std::find(sm.begin(), sm.end(), m) != sm.end();
      };
      for (node_t const* dptr : targets) {
        node_t const& d = *dptr;
        // Home level = deepest enclosing-context entry whose mode is in d's
        // residency (sliced_modes); -1 => invariant to the whole nest
        // (chain root).
        int rl = -1;
        for (int i = static_cast<int>(ectx.size()) - 1; i >= 0; --i)
          if (in_residency(d, ectx[i].axis)) {
            rl = i;
            break;
          }
        // Locate the level-rl cache by walking up from parent_cache (the
        // level depth-1 cache): rl == -1 => the chain root (the real/term
        // cache); rl >= 0 => the scratch (depth-1 - rl) hops up. Runtime
        // nest depth aligns with the scope-chain position (each realized
        // loop = one context entry = one scratch level).
        auto* target = &parent_cache;
        if (rl == -1) {
          while (target->parent()) target = target->parent();
        } else {
          // Release-safe guard (SEQUANT_ASSERT elides in release): never
          // walk the chain off its end and dereference a null parent.
          if (rl > static_cast<int>(depth) - 1)
            throw Exception("hoist home level not strictly outer to this loop");
          for (int lvl = static_cast<int>(depth) - 1; lvl > rl; --lvl) {
            auto* const p = target->parent();
            if (!p)
              throw Exception(
                  "hoist walk-up exceeded the scope chain (a single-batch "
                  "sliced mode may have shifted the runtime nest depth)");
            target = p;
          }
        }
        target->ensure_hoist_slot(d);
        if (target->alive(d)) continue;  // built already in a broader scope
        // Build the whole invariant once on a fresh cache (no custom
        // evaluator, so no re-entry into this batched evaluator) with the
        // backend's array ops, which a node read as a time-reversal image
        // needs. `sliced_leaf` slices the enclosing loops d carries (up to
        // its home level); the loops it does not carry pass through
        // unsliced (built full over its deeper / invariant modes). The
        // fresh cache has no batch context, so the modes those loops
        // slice are checked here, node by node: a time reversal must not
        // exchange the halves of one of them. Store under the same
        // canonical-orientation convention the batched member store uses.
        detail::check_unsliced_subtree(d, cache.batch_context());
        auto build_cache = std::remove_cvref_t<decltype(cache)>::empty();
        build_cache.set_array_ops(cache.array_ops());
        ResultPtr built = evaluate_impl<EvalTrace>(d, sliced_leaf, build_cache);
        auto const at =
            detail::exact_sliced_positions(d, cache.batch_context());
        (void)target->store_and_access(
            d, convert_canon_orientation(d, std::move(built), cache.array_ops(),
                                         {at.data(), at.size()}));
      }
    };

    // DEBUG (behavior-neutral): log the trigger's depth, picked mode + kind,
    // and its full node_slice_mask() annotation + result indices, to diagnose
    // nested re-batching of a single aux mode. Emitted only when tracing is on.
    if (log::printing()) {
      std::string annot;
      for (auto const& [ix, knd] : node->node_slice_mask()) {
        annot += toUtf8(ix.full_label());
        annot += (knd == BatchModeType::External ? ":ext " : ":con ");
      }
      std::string res;
      for (auto const& ix : node->canon_indices()) {
        res += toUtf8(ix.full_label());
        res += " ";
      }
      auto scope_ctx = cache.batch_context();
      scope_ctx.push_back({K, synth_level(K), {0, 0}, K});
      log::log(
          "BatchAxes",
          std::format("depth={} picked={}:{} nbatches={} annot=[{}] "
                      "result=[{}] {}",
                      depth, toUtf8(K.full_label()),
                      picked_kind == BatchModeType::External ? "ext" : "con",
                      batches.size(), annot, res, log::scope_annot(scope_ctx)));
    }

    if (picked_kind == BatchModeType::External) {
      // Scatter branch. K survives to node's result as a free external mode,
      // so the per-block partials are disjoint slices of one result (not
      // summands of a contraction): they are write_into_slice()d into a
      // pre-sized result, never add_inplace()d. Inner batch modes -- of either
      // kind, at this node or a descendant -- still nest through the same
      // per-block reinstall the contracted path uses, so External composes with
      // Contracted: within each external block the reinstalled evaluator slices
      // any remaining mode (a contracted mode accumulates within the block, an
      // inner external mode scatters into its own block-local result). K itself
      // is not re-picked on the re-entry: the pushed batch_context makes the
      // re-entry's sliced_leaf slice K's carrier to this block, so the block
      // yields a single batch on the sliced leaf and is skipped (same invariant
      // as the contracted nesting).
      auto const dest_mode = index_position(node, K);
      SEQUANT_ASSERT(dest_mode &&
                     "external batch mode is not free on the node's result");
      // Backend array-ops from the cache chain -- the same source the ordered
      // (DAG) executor reads, so forest and DAG build identical scatter
      // destinations from the node's own index list.
      BackendArrayOps const* const aops = cache.array_ops();
      SEQUANT_ASSERT(aops &&
                     "batched external-mode scatter requires backend array-ops "
                     "(CacheManager::set_array_ops)");

      // A single-node scratch: an external mode is not a
      // persistent-final sharing mode, so the group/replay machinery (which
      // co-batches cross-term contracted finals) does not apply -- scatter just
      // this node. The scratch still dedups repeats within the node's subtree.
      std::vector<member_t> solo{{&node, K}};
      auto bs = detail::make_batched_scratch(solo, cache);
      bs.cache.set_array_ops(cache.array_ops());  // inherit backend ops
      for (auto const* s : bs.seeds)
        (void)bs.cache.store_and_access(*s, cache.access(*s));
      place_at_this_level(bs.cache, cache, std::vector<node_t const*>{&node});

      auto const scope_guard = make_scope_guard(batches.size());
      (void)scope_guard;

      if (log::printing())
        log::log("BatchScatter", "Begin",
                 std::format("external mode over {} blocks", batches.size()));

      ResultPtr dest;
      for (auto const& [e_lo, e_hi] : batches) {
        if (e_lo == e_hi) continue;
        // Per-block slice marker for trace post-processing (avoidable-recompute
        // accounting), mirroring the contracted BatchGroup path: tags every op
        // replayed in this external block with the enclosing scatter loop's
        // (mode, element-range-low). Without it, the same expression scattered
        // into disjoint external blocks would carry an identical touched-slice
        // signature and be miscounted as a duplicate rebuild, when each block
        // is in fact legitimate (1/nblocks of the work). Gated on printing() so
        // it is inert unless a trace is being emitted.
        if (log::printing())
          log::log("BatchIter", toUtf8(std::wstring(K.full_label())), e_lo);
        bs.cache.reset();
        // Extend the enclosing batch context by this block and set it on the
        // scratch, so the re-entry's Enter-stage slice-on-use (and its own
        // sliced_leaf) slices every leaf carrying K to this block and composes
        // inner slices on top. Slice-on-use also covers a cached intermediate
        // fetched from an ancestor scope. The raw leaf_evaluator
        // is threaded down; the Enter stage does the slicing.
        auto ctx = cache.batch_context();
        ctx.push_back({K, synth_level(K), {e_lo, e_hi}, K});
        bs.cache.set_batch_context(std::move(ctx));
        bs.cache.set_custom_evaluator(make_batched_custom_evaluator<EvalTrace>(
            sequant::detail::erase_leaf_evaluator<
                std::function<ResultPtr(node_t const&)>>(leaf_evaluator),
            target_batch_size, accept, make_scope_guard, is_volatile,
            persistent_only, depth + 1, peak));
        ResultPtr part =
            evaluate_impl<EvalTrace>(node, leaf_evaluator, bs.cache);
        // Pre-size the zero destination from the node's own index list on the
        // first block; the backend realizes it (flat or nested) with no array
        // in the DAG consulted. Every part is sliced to the current batch of
        // each enclosing loop the node carries, so the destination is too; K
        // is not among them (pick_sliceable never re-picks an enclosing mode),
        // so it stays at full extent for the scatter.
        if (!dest)
          dest = slice_to_use(aops->make_zeros(node->canon_indices()), node,
                              cache.batch_context().size());
        dest->write_into_slice(*part, *dest_mode, e_lo, e_hi);

        if (peak) {
          const double cand =
              static_cast<double>(bs.cache.working_set_hwmark());
          double cur = peak->load(std::memory_order_relaxed);
          while (cand > cur && !peak->compare_exchange_weak(
                                   cur, cand, std::memory_order_relaxed)) {
          }
        }
      }
      if (log::printing()) log::log("BatchScatter", "End");
      SEQUANT_ASSERT(dest);
      return dest;
    }

    // The replay group: the trigger plus every registered persistent key that
    // is not yet alive and batches over a mode with the identical realized
    // partition. All compatible persistent finals stream over the batch mode
    // in the same passes, so sub-intermediates shared between them (wherever
    // the scratch's slicing-signature guard admits sharing -- equal canonical
    // positions of the batch mode plus equal element ranges imply identical
    // slices) are evaluated once per batch instead of once per consumer.
    // The cost of considering a candidate is one leaf evaluation (the
    // mode_batches probe). With an unregistered (empty) real cache the group
    // is just the trigger.
    std::vector<member_t> group{{&node, K}};
    cache.for_each_key([&](node_t const& k) {
      if (!cache.persistent(k) || cache.alive(k)) return;
      if (eq(k, node)) return;  // the trigger occupies its own slot
      if (subtree_any(k, is_volatile)) return;  // defensive: P implies NV
      auto const pk = pick_sliceable(k);
      if (!pk) return;
      // Join iff this member's first sliceable mode realizes the identical
      // partition as the trigger (so all members stream over the same batches).
      if (pk->second != batches) return;
      group.emplace_back(&k, pk->first);
    });

    // Layer by nesting: a member whose subtree contains another member
    // evaluates in a later layer, with the inner result by then alive in the
    // real cache -- seeded into the outer pass when slice-free w.r.t. the
    // outer batch mode, re-derived sliced (correct, unshared) otherwise.
    // Iterative (explicit stack), for the same reason as the walks above: a
    // group member can be the node `evaluate` was called on, i.e. a forest root
    // whose left spine is as deep as the term count. Right pushed before left
    // keeps the pop order the recursion's pre-order, so the same node is found
    // first (and the answer, a bool, is order-independent anyway).
    auto contains = [&eq](node_t const& outer, node_t const& inner) -> bool {
      if (outer.leaf()) return false;
      std::vector<node_t const*> stack{&outer.right(), &outer.left()};
      while (!stack.empty()) {
        node_t const& n = *stack.back();
        stack.pop_back();
        if (eq(n, inner)) return true;
        if (!n.leaf()) {
          stack.push_back(&n.right());
          stack.push_back(&n.left());
        }
      }
      return false;
    };
    std::vector<std::vector<member_t>> layers;
    {
      std::vector<member_t> remaining = std::move(group);
      while (!remaining.empty()) {
        std::vector<member_t> layer, rest;
        for (auto const& m : remaining) {
          bool const outer = std::any_of(
              remaining.begin(), remaining.end(), [&](member_t const& o) {
                return m.first != o.first && contains(*m.first, *o.first);
              });
          (outer ? rest : layer).push_back(m);
        }
        SEQUANT_ASSERT(!layer.empty());  // containment is a strict order
        layers.push_back(std::move(layer));
        remaining = std::move(rest);
      }
    }

    // Trace: the batched path co-evaluates a GROUP -- the trigger plus any
    // cross-term persistent finals that slice over the same aux partition --
    // streaming them together over the aux batches in one pass (so a
    // sub-intermediate shared between members is computed once per batch, not
    // once per consumer). The members are SIBLINGS computed alongside each
    // other, NOT a term hierarchy; the per-op Eval lines below interleave
    // across members and batches. Bracket the group and list its members so
    // those ops can be attributed. Distinct "BatchGroup"/"BatchMember" labels
    // (not Term|Begin/End) to avoid implying nesting; the top-level evaluate
    // still emits the enclosing per-term Term markers.
    if (log::printing()) {
      std::size_t n_members = 0;
      for (auto const& layer : layers) n_members += layer.size();
      auto scope_ctx = cache.batch_context();
      scope_ctx.push_back({K, synth_level(K), {0, 0}, K});
      log::log(
          "BatchGroup", "Begin",
          std::format("{} members co-evaluated over {} aux batches {}",
                      n_members, batches.size(), log::scope_annot(scope_ctx)));
      for (auto const& layer : layers)
        for (auto const& mk : layer)
          log::log("BatchMember",
                   toUtf8(io::serialization::to_string(to_expr(*mk.first))));
    }

    // RAII scope for the batched partial contractions; a backend-supplied
    // factory may relax block-sparse screening here (scaled by the batch count)
    // so per-batch screening does not drop contributions that survive over the
    // full batch mode. Held for the entire loop below, including the per-batch
    // evaluate() calls that may re-enter this evaluator on an inner annotated
    // node (see the reinstall's `make_scope_guard` argument): the inner
    // level's own guard is then constructed and destroyed while this (outer)
    // guard is still alive, so a backend that relaxes screening scaled by its
    // own level's batch count composes multiplicatively across nesting depth
    // (net relaxation = product of batch counts over all alive levels).
    auto const scope_guard = make_scope_guard(batches.size());
    (void)scope_guard;

    ResultPtr trigger_result;
    for (auto const& layer : layers) {
      // The layer's scratch cache: registered from the member subtrees (same
      // canonical-equality counting as the real cache), so repeated subtrees
      // -- canonically-equal siblings within a member as well as
      // sub-intermediates shared between members -- are evaluated once per
      // batch. Carries no custom evaluator (no re-interception) and keeps the
      // partial, sliced intermediates out of the real cache; reset() between
      // batches drops the previous batch's partials, while pre-seeded alive
      // persistent entries (registered persistent in the scratch) survive.
      auto bs = detail::make_batched_scratch(layer, cache);
      bs.cache.set_array_ops(cache.array_ops());  // inherit backend ops
      for (auto const* s : bs.seeds)
        (void)bs.cache.store_and_access(*s, cache.access(*s));
      {
        std::vector<node_t const*> roots;
        roots.reserve(layer.size());
        for (auto const& mk : layer) roots.push_back(mk.first);
        place_at_this_level(bs.cache, cache, roots);
      }

      std::vector<ResultPtr> acc(layer.size());
      for (auto const& [e_lo, e_hi] : batches) {
        if (e_lo == e_hi) continue;
        // Per-slice marker for trace post-processing (avoidable-recompute
        // accounting): tags every op replayed in this iteration with the
        // enclosing batch loop's (mode, element-range-low). The mode label K
        // and the range low bound uniquely identify this slice within the
        // (single-mode-per-level) nesting. Gated on printing() so it is inert
        // unless a trace is being emitted.
        if (log::printing())
          log::log("BatchIter", toUtf8(std::wstring(K.full_label())), e_lo);
        bs.cache.reset();
        for (std::size_t m = 0; m != layer.size(); ++m) {
          auto const& [mem, Km] = layer[m];
          // Extend the enclosing batch context by this member's block and set
          // it on the scratch, so the re-entry's Enter-stage slice-on-use (and
          // its own sliced_leaf) slices every leaf carrying Km to this block
          // and composes inner slices on top. Slice-on-use also covers a
          // cached intermediate fetched from an ancestor scope.
          // Rebuilt from `cache.batch_context()` (the enclosing context) each
          // member so contexts do not accumulate across members. The raw
          // leaf_evaluator is threaded down (type-erased into a std::function
          // so this template's self-instantiation is finite: the leaf-evaluator
          // type is std::function at every deeper level); the Enter stage does
          // the slicing.
          auto ctx = cache.batch_context();
          ctx.push_back({Km, synth_level(Km), {e_lo, e_hi}, Km});
          bs.cache.set_batch_context(std::move(ctx));
          bs.cache.set_custom_evaluator(
              make_batched_custom_evaluator<EvalTrace>(
                  sequant::detail::erase_leaf_evaluator<
                      std::function<ResultPtr(node_t const&)>>(leaf_evaluator),
                  target_batch_size, accept, make_scope_guard, is_volatile,
                  persistent_only, depth + 1, peak));
          ResultPtr part =
              evaluate_impl<EvalTrace>(*mem, leaf_evaluator, bs.cache);
          if (!acc[m])
            acc[m] = std::move(part);
          else
            acc[m]->add_inplace(*part);
        }
        // Fold this batch's scratch high-watermark into the global sink. The
        // next iteration calls bs.cache.reset(), which zeroes the scratch
        // hwmark, so the fold must happen here (per batch), not after the
        // batches loop. The loop is serial (the nested evaluate() re-entry is
        // serial too), but the sink is atomic; a relaxed fetch-max CAS keeps it
        // correct regardless. A null sink skips the fold entirely, leaving
        // existing (sink-less) callers byte-unchanged.
        if (peak) {
          const double cand =
              static_cast<double>(bs.cache.working_set_hwmark());
          double cur = peak->load(std::memory_order_relaxed);
          while (cand > cur && !peak->compare_exchange_weak(
                                   cur, cand, std::memory_order_relaxed)) {
          }
        }
      }

      // Store the members into the real cache under the canonical-phase
      // convention (mirroring evaluate()'s Checked store), eagerly per layer
      // so later layers can seed them. The trigger is returned instead: its
      // Checked wrapper stores it (a direct store here would double-decay a
      // non-persistent trigger's life count).
      for (std::size_t m = 0; m != layer.size(); ++m) {
        auto const* mem = layer[m].first;
        if (mem == &node) {
          trigger_result = std::move(acc[m]);
          continue;
        }
        auto const at =
            detail::exact_sliced_positions(*mem, cache.batch_context());
        (void)cache.store_and_access(
            *mem, convert_canon_orientation(*mem, std::move(acc[m]),
                                            cache.array_ops(),
                                            {at.data(), at.size()}));
      }
    }
    if (log::printing()) {
      auto scope_ctx = cache.batch_context();
      scope_ctx.push_back({K, synth_level(K), {0, 0}, K});
      log::log("BatchGroup", "End", log::scope_annot(scope_ctx));
    }
    SEQUANT_ASSERT(trigger_result);
    return trigger_result;
  };
}

/// \brief Builds a batched custom evaluator (see make_batched_custom_evaluator)
/// from a \p policy object, lifting the policy's canonical Tensor-based
/// volatile-leaf predicate to the EvalNode predicate the batched evaluator
/// expects.
///
/// Exactly equivalent to calling make_batched_custom_evaluator with:
///   - target_batch_size = policy.batch_target_size
///   - accept           = policy.is_batchable_index()  (derived role union)
///   - make_scope_guard = make_scope_guard (forwarded)
///   - is_volatile      = EvalNode lift of policy.is_volatile_leaf:
///       n.leaf() && n->is_tensor() && policy.is_volatile_leaf(n->as_tensor())
///     (when policy.is_volatile_leaf is empty, no node is volatile)
///
/// \tparam EvalTrace trace level forwarded to make_batched_custom_evaluator
///        (same semantics and same rationale -- see there).
/// \param policy       BatchPolicy carrying the three batchability predicates.
/// \param yielder      The leaf evaluator (captured and forwarded).
/// \param make_scope_guard  Optional scope-guard factory (same semantics as in
///        make_batched_custom_evaluator; defaults to make_no_scope_guard).
/// \param peak      Optional PeakSink (same semantics as in
///        make_batched_custom_evaluator); defaults to null (no folding).
///        Note: \p peak is the 4th positional argument, after \p
///        make_scope_guard -- a caller who wants the sink but not a custom
///        scope guard must still pass the scope-guard factory explicitly
///        (e.g. `make_evaluator(policy, leaf, make_no_scope_guard{},
///        &sink)`); passing `&sink` in the 3rd slot silently binds it to
///        \p make_scope_guard (via template deduction) and leaves \p peak
///        null.
template <Trace EvalTrace = Trace::Default, class F,
          class ScopeGuardFactory = make_no_scope_guard>
[[nodiscard]] auto make_evaluator(BatchPolicy const& policy, F yielder,
                                  ScopeGuardFactory make_scope_guard = {},
                                  PeakSink peak = nullptr) {
  auto is_volatile_node = [p = policy.is_volatile_leaf](auto const& n) -> bool {
    if (!n.leaf() || !n->is_tensor()) return false;
    return p && p(n->as_tensor());
  };
  // BatchPolicy docs: an empty is_batchable_index or batch_target_size means
  // "no batching". Forwarding an empty std::function would instead throw
  // std::bad_function_call from batch_axis()/target_batch_size() at evaluation
  // time, so when either is unset, substitute predicates that decline batching
  // (accept nothing => batch_axis returns nullopt => target_batch_size is never
  // called) rather than partially-filled ones.
  // Runtime accept = the derived union of both batchability roles: a mode is
  // accepted at runtime if it is batchable in either the contracted or the
  // external role (see BatchPolicy::is_batchable_index()).
  std::function<bool(Index const&)> accept = policy.is_batchable_index();
  std::function<std::size_t(Index const&)> target = policy.batch_target_size;
  if (!accept || !target) {
    accept = [](Index const&) { return false; };
    target = [](Index const&) -> std::size_t { return 0; };
  }
  return make_batched_custom_evaluator<EvalTrace>(
      std::move(yielder), std::move(target), std::move(accept),
      std::move(make_scope_guard), std::move(is_volatile_node),
      policy.persistent_only, /*depth=*/0, peak);
}

}  // namespace sequant

#endif  // SEQUANT_EVAL_EVAL_HPP
