#ifndef SEQUANT_EVAL_BACKENDS_TILEDARRAY_RESULT_HPP
#define SEQUANT_EVAL_BACKENDS_TILEDARRAY_RESULT_HPP

#ifdef SEQUANT_HAS_TILEDARRAY

#include <sstream>

#include <SeQuant/core/algorithm.hpp>
#include <SeQuant/core/eval/cache_manager.hpp>
#include <SeQuant/core/eval/elementwise.hpp>
#include <SeQuant/core/eval/result.hpp>
#include <SeQuant/core/math.hpp>
#include <SeQuant/core/utility/exception.hpp>

#include <TiledArray/disk/disk_array.h>
#include <TiledArray/einsum/tiledarray.h>
#include <TiledArray/pmap/block_pmap.h>
#include <TiledArray/pmap/user_pmap.h>
#include <tiledarray.h>

#include <boost/core/demangle.hpp>
#include <range/v3/view/iota.hpp>

#include <algorithm>
#include <array>
#include <atomic>
#include <cctype>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <format>
#include <functional>
#include <iostream>
#include <map>
#include <memory>
#include <numeric>
#include <optional>
#include <set>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <typeinfo>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace sequant {

// implementation details of the TiledArray result backend; prefer
// sequant::detail over an unnamed namespace in a header (see CppCoreGuidelines
// SF.21 / "Use unnamed namespaces in headers ... no" guidance)
namespace detail {

/// @return true if SEQUANT_EVAL_WARN_TOT_SUM_INNER is set in the environment
/// (diagnostic for nested additions whose inner index order disagrees)
inline bool warn_tot_sum_inner() {
  static const bool on =
      std::getenv("SEQUANT_EVAL_WARN_TOT_SUM_INNER") != nullptr;
  return on;
}

// Instrumentation (SEQUANT_SYNC_STATS, analysis-only): count gop.fence() calls
// so the ordered-executor's synchronization overhead can be localized.
inline std::atomic<std::size_t>& fence_counter() {
  static std::atomic<std::size_t> c{0};
  return c;
}
inline void note_fence() {
  fence_counter().fetch_add(1, std::memory_order_relaxed);
}
inline std::atomic<std::size_t>& wait_counter() {
  static std::atomic<std::size_t> c{0};
  return c;
}
inline std::atomic<std::size_t>& slice_counter() {
  static std::atomic<std::size_t> c{0};
  return c;
}
inline void note_slice() {
  slice_counter().fetch_add(1, std::memory_order_relaxed);
}
// Drain policy: every backend op used to end with
// DistArray::wait_for_lazy_cleanup(world), which blocks until EVERY array
// scheduled for lazy deletion so far has finished its pending tasks. On one
// rank that is a cheap local wait; on many ranks it is a pipeline drain after
// each of the (tens of) thousands of ops an iteration issues, so no op's tail
// (remote sends, straggler tiles) overlaps the next op's start. The consumer
// chooses: `true` (default) keeps the drain, `false` lets ops pipeline and
// leaves the cleanup to run alongside the next op (temporaries are released a
// little later, so the peak can grow by the in-flight set).
inline std::atomic<bool>& drain_after_op_flag() {
  static std::atomic<bool> f{true};
  return f;
}
template <typename ArrayT>
inline void drain_lazy_cleanup(ArrayT const& arr) {
  if (drain_after_op_flag().load(std::memory_order_relaxed)) {
    ArrayT::wait_for_lazy_cleanup(arr.world());
    wait_counter().fetch_add(1, std::memory_order_relaxed);
  }
}
/// waits for the deferred cleanup of \p arr's world (see
/// TA::DistArray::wait_for_lazy_cleanup) and records the wait, whatever the
/// drain policy: for the operations that must not leave tasks behind (the
/// on-disk form writes and reads its tiles through them)
template <typename ArrayT>
void wait_for_lazy_cleanup(ArrayT const& arr) {
  ArrayT::wait_for_lazy_cleanup(arr.world());
  wait_counter().fetch_add(1, std::memory_order_relaxed);
}
/// Releases what the reads before this one left behind, then waits for the
/// deferred cleanup of \p arr 's world, whatever the drain policy.
///
/// A block read from a lazy or an on-disk value is an array of its own, not a
/// view of a resident one. The expression that consumed the previous block
/// keeps that block's array alive, through evaluation objects the runtime
/// destroys only at a fence, and nothing fences between the operations of a
/// loop: without this, every block read inside a loop stays in memory until
/// the loop ends. For the reads of such values (ResultOnDiskTA,
/// ResultLazyTA).
template <typename ArrayT>
void release_earlier_reads(ArrayT const& arr) {
  arr.world().gop.fence();
  note_fence();
  wait_for_lazy_cleanup(arr);
}
inline std::atomic<long long>& slice_ns() {
  static std::atomic<long long> c{0};
  return c;
}
struct FenceReporter {
  ~FenceReporter() {
    if (std::getenv("SEQUANT_SYNC_STATS"))
      std::cerr << "TOTAL gop.fence() calls = " << fence_counter().load()
                << " ; wait_for_lazy_cleanup calls = " << wait_counter().load()
                << " ; slice_mode calls = " << slice_counter().load()
                << " ; slice_mode total = " << (slice_ns().load() / 1e9) << " s"
                << "\n";
  }
};
inline FenceReporter fence_reporter_{};

}  // namespace detail

/// Whether every TA-backend op ends with DistArray::wait_for_lazy_cleanup
/// (see detail::drain_lazy_cleanup). Default true (the historical behavior).
inline void set_ta_drain_after_op(bool on) {
  detail::drain_after_op_flag().store(on, std::memory_order_relaxed);
}
inline bool ta_drain_after_op() {
  return detail::drain_after_op_flag().load(std::memory_order_relaxed);
}

/// What the TiledArray backend copies to give a value an array of its own
/// (see ta_copy_counts()), by kind:
enum class TACopyKind : std::size_t {
  /// a pending view with time-reversal half-signs or inner half maps (no
  /// expression spells them)
  image = 0,
  /// any other pending view: a block, a relabeling, a conjugation, a factor
  view = 1,
  /// a held value, deep-copied (Result::clone)
  clone = 2
};

/// The copies of ta_copy_counts(), by TACopyKind
struct TACopyCounts {
  /// arrays made
  std::array<std::size_t, 3> count{};
  /// their payload: elements (the inner cells' elements, for a nested
  /// value) times the size of the scalar
  std::array<std::size_t, 3> bytes{};

  [[nodiscard]] std::size_t total_count() const noexcept {
    return count[0] + count[1] + count[2];
  }
  [[nodiscard]] std::size_t total_bytes() const noexcept {
    return bytes[0] + bytes[1] + bytes[2];
  }
};

namespace detail {

/// the copy counter's slots (see note_copy()); this rank's
struct TACopySlots {
  std::array<std::atomic<std::size_t>, 3> count{};
  std::array<std::atomic<std::size_t>, 3> bytes{};
};
inline TACopySlots& ta_copy_slots() {
  static TACopySlots s;
  return s;
}

/// \return the payload of the tile \p t: its elements, or its inner cells'
///         elements for a nested tile, times the size of the scalar
template <typename Tile>
[[nodiscard]] std::size_t payload_bytes(Tile const& t) {
  using value_type = typename Tile::value_type;
  if constexpr (TA::detail::is_tensor_of_tensor_v<Tile>) {
    std::size_t n = 0;
    for (std::size_t c = 0; c != t.range().volume(); ++c)
      n += t.data()[c].size();
    return n * sizeof(typename value_type::value_type);
  } else {
    return t.size() * sizeof(value_type);
  }
}

/// Counts \p arr, an array the backend just made as a copy, as a copy of
/// kind \p kind: once (on every rank), and its local tiles' payload, added by
/// a task as each tile is computed. Nothing waits for the tiles.
template <typename ArrayT>
void note_copy(ArrayT const& arr, TACopyKind kind) {
  using value_type = typename ArrayT::value_type;
  auto const k = static_cast<std::size_t>(kind);
  auto& s = ta_copy_slots();
  s.count[k].fetch_add(1, std::memory_order_relaxed);
  for (auto it = arr.pmap()->begin(); it != arr.pmap()->end(); ++it) {
    auto const ord = *it;
    if (arr.is_zero(ord)) continue;
    arr.world().taskq.add(
        [k](value_type const& t) {
          ta_copy_slots().bytes[k].fetch_add(payload_bytes(t),
                                             std::memory_order_relaxed);
        },
        arr.find(ord));
  }
}

}  // namespace detail

/// Restarts the count of the copies the TiledArray backend makes (see
/// ta_copy_counts()), after the copies counted so far have finished counting
/// their tiles. Collective: fences \p world.
inline void reset_ta_copy_counts(madness::World& world) {
  world.gop.fence();
  auto& s = detail::ta_copy_slots();
  for (std::size_t k = 0; k != 3; ++k) {
    s.count[k].store(0, std::memory_order_relaxed);
    s.bytes[k].store(0, std::memory_order_relaxed);
  }
}

/// \return the copies the TiledArray backend made since the last
///         reset_ta_copy_counts(): every array it makes to give a pending
///         view (a time-reversal image, a block, a relabeling, a
///         conjugation, a factor) or a held value (a clone) an array of its
///         own, whether into the value's own result or as a transient
///         operand of one operation. The count is per operation (every rank
///         makes the copy, of its own tiles), the bytes are summed over the
///         ranks. Collective: fences \p world.
[[nodiscard]] inline TACopyCounts ta_copy_counts(madness::World& world) {
  world.gop.fence();
  auto& s = detail::ta_copy_slots();
  TACopyCounts c;
  for (std::size_t k = 0; k != 3; ++k) {
    c.count[k] = s.count[k].load(std::memory_order_relaxed);
    c.bytes[k] = s.bytes[k].load(std::memory_order_relaxed);
  }
  world.gop.sum(c.bytes.data(), c.bytes.size());
  return c;
}

namespace detail {
// Wire PhaseTimer's boundary barrier to a TA world fence so per-region phase
// timers cannot misattribute async (deferred) work across regions. Runs only
// under SEQUANT_UT_PHASE (PhaseTimer::Scope calls barrier() only when enabled).
inline const bool phase_fence_installed_ = [] {
  ::sequant::eval::PhaseTimer::fence_hook() = [] {
    TA::get_default_world().gop.fence();
    ::sequant::detail::note_fence();
  };
  return true;
}();

/// Inner-tensor mode count of a tensor-of-tensor DistArray (0 for a regular,
/// non-nested array). The outer trange carries no inner information, so the
/// inner rank is read from the first local non-empty inner tile and reduced
/// (max) across the world -- this makes it well-defined on ranks holding no
/// local data (or only empty inner tiles), as long as some rank holds a
/// non-empty inner tile. Needed to build a ToT-valid annotation ("outer;inner")
/// in the annotation-free array operations (add_inplace,
/// slice_array_over_mode), since a flat annotation trips DistArray's
/// is_tot_index() check. Being a collective, it is not for per-operation use:
/// the backend's results record their inner rank once and serve it locally
/// (ResultTensorOfTensorTA::inner_rank()).
template <typename ArrayT>
[[nodiscard]] std::size_t tot_inner_rank(ArrayT const& arr) {
  std::size_t r = 0;
  if constexpr (TA::detail::is_tensor_of_tensor_v<
                    typename ArrayT::value_type>) {
    // Inner tensors carry the rank; an outer tile may hold null/empty inner
    // views (e.g. a screened pair), so skip those -- calling range() on an
    // empty view asserts (ArenaTensor) or is UB (TA::Tensor).
    for (auto it = arr.begin(); it != arr.end() && r == 0; ++it) {
      // NOTE: own the tile by value. it->get() (TileReference::get) returns the
      // tile by value; binding it to a reference does not lifetime-extend the
      // temporary through this proxy chain, so a reference would dangle and the
      // inner loop below would read freed stack (ASan: stack-use-after-scope).
      // The copy is shallow over ArenaTensor's Cell pointers, which alias the
      // arena owned by the DistArray-resident tile (valid for arr's lifetime).
      auto const outer_tile = it->get();
      for (auto const& inner : outer_tile) {
        if (inner.empty()) continue;
        if (inner.range().rank() > 0) {
          r = inner.range().rank();
          break;
        }
      }
    }
    arr.world().gop.max(r);
  }
  return r;
}

/// \return a zero \p ArrayT over \p trange. Under a sparse policy its shape is
/// all zero, so it holds no tiles; under a dense policy every tile is set,
/// zero-filled for a regular array and holding empty inner tensors (so
/// tot_inner_rank() == 0) for a tensor of tensors.
/// \param pmap the array's process map; null: TiledArray's default map
/// \note TiledArray keeps the SparseShape threshold at or above the smallest
/// normal value, so a tile of zero norm is always a zero tile.
template <typename ArrayT>
[[nodiscard]] ArrayT make_zero_array(
    TA::World& world, TA::TiledRange const& trange,
    std::shared_ptr<TA::Pmap const> const& pmap = {}) {
  using shape_type = typename ArrayT::shape_type;
  if constexpr (!shape_type::is_dense()) {
    return ArrayT(world, trange,
                  shape_type(typename shape_type::value_type(0), trange), pmap);
  } else {
    using value_type = typename ArrayT::value_type;
    ArrayT result(world, trange, pmap);
    if constexpr (TA::detail::is_tensor_of_tensor_v<value_type>) {
      for (auto it = result.begin(); it != result.end(); ++it)
        if (result.is_local(it.index())) *it = value_type{it.make_range()};
    } else {
      result.fill_local(typename ArrayT::numeric_type(0));
    }
    world.gop.fence();
    note_fence();
    return result;
  }
}

///
/// \brief Particle-symmetrize a TA::DistArray (tensor-of-scalar or
///        tensor-of-tensor).
///
/// \param arr The array to be symmetrized.
///
/// \pre ToS: rank is even. ToT: outer rank == inner rank.
///
/// \return The symmetrized TA::DistArray.
///
template <typename... Args>
auto column_symmetrize_ta(TA::DistArray<Args...> const& arr) {
  using ranges::views::iota;
  constexpr bool is_tot = TA::detail::is_tensor_of_tensor_v<
      typename TA::DistArray<Args...>::value_type>;

  size_t const outer_rank = arr.trange().rank();

  if constexpr (is_tot) {
    size_t const inner_rank = tot_inner_rank(arr);
    // All-empty-inner ToT (e.g. every CSV pair screened out): no populated tile
    // to read a rank from, so tot_inner_rank() is 0. It represents zero, and
    // symmetrizing zero is zero -- return unchanged instead of failing the
    // equal-rank check below.
    if (inner_rank == 0) return arr;
    if (outer_rank != inner_rank)
      throw Exception(
          "ToT symmetrization requires equal outer and inner rank (outer=" +
          std::to_string(outer_rank) + ", inner=" + std::to_string(inner_rank) +
          ")");
  }

  // ToT (equal-rank, validated above): total rank = outer + inner = 2*outer.
  size_t const total_rank = is_tot ? 2 * outer_rank : outer_rank;

  if (total_rank % 2 != 0)
    throw Exception("This function only supports even-ranked tensors");

  size_t const nparticles = total_rank / 2;

  perm_t perm = iota(size_t{0}, total_rank) | ranges::to<perm_t>;

  auto make_annot = [nparticles](perm_t const& p) {
    if constexpr (is_tot) {
      perm_t const outer(p.begin(), p.begin() + nparticles);
      perm_t const inner(p.begin() + nparticles, p.end());
      return ords_to_annot(outer) + ";" + ords_to_annot(inner);
    } else {
      return ords_to_annot(p);
    }
  };

  auto const lannot = make_annot(perm);

  TA::DistArray<Args...> result;
  auto call_back = [&result, &lannot, &arr, &perm = std::as_const(perm),
                    &make_annot]() {
    auto const rannot = make_annot(perm);
    if (result.is_initialized()) {
      result(lannot) += arr(rannot);
    } else {
      result(lannot) = arr(rannot);
    }
  };

  symmetric_permutation(SymmetricParticleRange{perm.begin(),               //
                                               perm.begin() + nparticles,  //
                                               nparticles},
                        call_back);

  auto const nf = static_cast<double>(rational{1, factorial(nparticles)});
  result(lannot) = nf * result(lannot);

  ::sequant::detail::drain_lazy_cleanup(result);

  return result;
}

///
/// \brief This function implements the antisymmetrization of TA::DistArray.
///
/// \param arr The array to be antisymmetrized.
///
/// \param bra_rank The rank of the bra indices
///
/// \return The antisymmetrized TA::DistArray.
///
template <typename... Args>
auto particle_antisymmetrize_ta(TA::DistArray<Args...> const& arr,
                                size_t bra_rank) {
  using ranges::views::iota;
  size_t const rank = arr.trange().rank();
  SEQUANT_ASSERT(bra_rank <= rank);
  size_t const ket_rank = rank - bra_rank;

  if (bra_rank <= 1 && ket_rank <= 1) {
    // nothing to do
    return arr;
  }

  perm_t perm = iota(size_t{0}, rank) | ranges::to<perm_t>;
  perm_t bra_perm = iota(size_t{0}, bra_rank) | ranges::to<perm_t>;
  perm_t ket_perm = iota(bra_rank, rank) | ranges::to<perm_t>;

  const auto lannot = ords_to_annot(perm);

  auto process_permutations = [&lannot](const TA::DistArray<Args...>& input_arr,
                                        size_t range_rank, perm_t range_perm,
                                        const std::string& other_annot,
                                        bool is_bra) -> TA::DistArray<Args...> {
    if (range_rank <= 1) return input_arr;
    TA::DistArray<Args...> result;

    auto callback = [&](int parity) {
      const auto range_annot = ords_to_annot(range_perm);
      const auto annot = other_annot.empty()
                             ? range_annot
                             : (is_bra ? range_annot + "," + other_annot
                                       : other_annot + "," + range_annot);

      typename decltype(result)::numeric_type p_ = parity == 0 ? 1 : -1;
      if (result.is_initialized()) {
        result(lannot) += p_ * input_arr(annot);
      } else {
        result(lannot) = p_ * input_arr(annot);
      }
    };
    antisymmetric_permutation(ParticleRange{range_perm.begin(), range_rank},
                              callback);
    return result;
  };

  // Process bra permutations first
  const auto ket_annot = ket_rank == 0 ? "" : ords_to_annot(ket_perm);
  auto result = process_permutations(arr, bra_rank, bra_perm, ket_annot, true);

  // Process ket permutations
  const auto bra_annot = bra_rank == 0 ? "" : ords_to_annot(bra_perm);
  result = process_permutations(result, ket_rank, ket_perm, bra_annot, false);

  auto const nf = static_cast<double>(
      rational{1, factorial(bra_rank) * factorial(ket_rank)});
  result(lannot) = nf * result(lannot);

  ::sequant::detail::drain_lazy_cleanup(result);
  return result;
}

template <typename... Args>
inline void log_ta(Args const&... args) noexcept {
  log_result("[TA] ", args...);
}

/// Batch-step data-movement record, emitted at eval log level > 0 (the same
/// gate as the executor's `Eval | ...` records):
///
///   Batch | <Slice|Scatter|Accumulate|Materialize> | <time>ns | bytes=<B> |
///   [<backend suffix> |] <annot>
///
/// Slice: an operand block gathered out of a mode for one batch step;
/// Scatter: a per-batch block written into its pre-sized destination;
/// Accumulate: a per-batch block added into its accumulator. `local_bytes` is
/// the host size of this rank's share of the moved block: no collective (and
/// no backend suffix, whose hook may be one), so a batch op a rank runs on
/// its own never waits on the others. These movements are not eval-tree ops,
/// so the `Eval` records never see them; this is the only accounting of their
/// cost.
template <typename... Args>
inline void log_batch_op(char const* kind, std::chrono::nanoseconds elapsed,
                         TA::DistArray<Args...> const& moved,
                         std::string const& annot) noexcept {
  // Gated at run time by the trace level (like the per-op `Eval |` lines a
  // Trace::On evaluation emits), not by SEQUANT_EVAL_TRACE: the batched
  // executor's data movement (Slice / Scatter / Accumulate / Clone) is
  // exactly what a wet trace on a release build must account for.
  auto& l = Logger::instance();
  if (l.eval.level == 0) return;
  // this rank's share of the moved array: no collective here, so a batch op
  // a rank runs on its own never waits on the others (and the line costs a
  // tile walk, not a reduction)
  auto const bytes = TA::size_of<TA::MemorySpace::Host>(moved);
  write_log(l, "Batch | ", kind, " | ", elapsed.count(),
            "ns | local_bytes=", bytes, "B | ", annot, '\n');
}

/// Convert sequant::DeNest to TA::DeNest
inline constexpr TA::DeNest to_ta_denest(DeNest d) noexcept {
  return d == DeNest::True ? TA::DeNest::True : TA::DeNest::False;
}

/// Split a TA tensor-of-tensor (or flat) annotation string into its OUTER
/// labels. The annotation format is `outer0,outer1,...[;inner0,inner1,...]`;
/// only the comma-separated outer labels (the part before the optional `;`)
/// are returned, in order. Used to map a result's outer modes back onto the
/// operands' TiledRange1's when building a result outer TiledRange for an
/// imposed SparseShape.
[[nodiscard]] inline container::svector<std::string> outer_annot_labels(
    std::string const& annot) {
  container::svector<std::string> labels;
  auto const semi = annot.find(';');
  std::string const outer =
      semi == std::string::npos ? annot : annot.substr(0, semi);
  std::size_t pos = 0;
  while (pos <= outer.size()) {
    auto const comma = outer.find(',', pos);
    auto const end = comma == std::string::npos ? outer.size() : comma;
    if (end > pos) labels.emplace_back(outer.substr(pos, end - pos));
    if (comma == std::string::npos) break;
    pos = comma + 1;
  }
  return labels;
}

/// Split a TA ToT annotation string into its INNER labels: the comma-separated
/// labels AFTER the optional `;` (empty if the annotation has no inner part).
[[nodiscard]] inline container::svector<std::string> inner_annot_labels(
    std::string const& annot) {
  container::svector<std::string> labels;
  auto const semi = annot.find(';');
  if (semi == std::string::npos) return labels;
  std::string const inner = annot.substr(semi + 1);
  std::size_t pos = 0;
  while (pos <= inner.size()) {
    auto const comma = inner.find(',', pos);
    auto const end = comma == std::string::npos ? inner.size() : comma;
    if (end > pos) labels.emplace_back(inner.substr(pos, end - pos));
    if (comma == std::string::npos) break;
    pos = comma + 1;
  }
  return labels;
}

/// Does emitting a ToT*ToT general product `result(this) = (l(lan) * r(ran))`
/// require a NON-IDENTITY inner result permutation, which TiledArray's
/// cont_engine does not yet support (it throws "a non-identity inner result
/// permutation is not yet supported")?  The contraction produces the result's
/// inner modes in the natural order (left's non-contracted inner labels in left
/// order, then right's); if \p this_annot's inner labels are in a different
/// order, TA cannot emit it.  Detecting this lets the shaped-product path
/// decline gracefully (the caller falls through to the unshaped einsum prod(),
/// which DOES handle the reorder) instead of throwing.
[[nodiscard]] inline container::svector<std::string> tot_product_natural_inner(
    std::string const& lannot, std::string const& rannot,
    std::string const& this_annot) {
  auto const li = inner_annot_labels(lannot);
  auto const ri = inner_annot_labels(rannot);
  auto const ti = inner_annot_labels(this_annot);
  auto contains = [](container::svector<std::string> const& v,
                     std::string const& s) {
    return std::find(v.begin(), v.end(), s) != v.end();
  };
  // Natural order = left's inner labels that survive (appear in the result),
  // then right's inner labels that survive and are not already taken from left.
  container::svector<std::string> natural;
  for (auto const& s : li)
    if (contains(ti, s)) natural.push_back(s);
  for (auto const& s : ri)
    if (contains(ti, s) && !contains(natural, s)) natural.push_back(s);
  return natural;
}

[[nodiscard]] inline bool tot_product_needs_inner_reorder(
    std::string const& lannot, std::string const& rannot,
    std::string const& this_annot) {
  auto const ti = inner_annot_labels(this_annot);
  if (ti.empty()) return false;  // denest / no inner result modes
  return tot_product_natural_inner(lannot, rannot, this_annot) != ti;
}

/// \p this_annot with its inner labels in the natural order of the product
/// (see tot_product_needs_inner_reorder): the layout the contraction engine
/// can emit directly
[[nodiscard]] inline std::string tot_product_natural_annot(
    std::string const& lannot, std::string const& rannot,
    std::string const& this_annot) {
  auto const semi = this_annot.find(';');
  std::string out =
      semi == std::string::npos ? this_annot : this_annot.substr(0, semi);
  auto const natural = tot_product_natural_inner(lannot, rannot, this_annot);
  if (natural.empty()) return out;
  out += ';';
  for (std::size_t k = 0; k < natural.size(); ++k) {
    if (k) out += ',';
    out += natural[k];
  }
  return out;
}

/// Build the result's OUTER TiledRange for a binary product, given the two
/// operand arrays and the three (left, right, result) annotations. Each result
/// outer label is matched, in order, against the left operand's outer labels
/// (then the right's), and the corresponding TiledRange1 is taken from that
/// operand. A result outer label must appear on at least one operand (true for
/// any well-formed contraction). This is the trange handed to the result-shape
/// provider so it can assemble a SparseShape over the result's outer tiles.
[[nodiscard]] inline TA::TiledRange result_outer_trange(
    TA::TiledRange const& ltr, std::string const& lannot,
    TA::TiledRange const& rtr, std::string const& rannot,
    std::string const& cannot) {
  auto const lo = outer_annot_labels(lannot);
  auto const ro = outer_annot_labels(rannot);
  auto const co = outer_annot_labels(cannot);

  std::vector<TA::TiledRange1> dims;
  dims.reserve(co.size());
  for (auto const& lbl : co) {
    if (auto const i = find_position(lo, lbl)) {
      dims.emplace_back(ltr.dim(*i));
    } else if (auto const j = find_position(ro, lbl)) {
      dims.emplace_back(rtr.dim(*j));
    } else {
      throw Exception("result_outer_trange: result outer label '" + lbl +
                      "' is carried by neither operand of the binary product");
    }
  }
  return TA::TiledRange(dims.begin(), dims.end());
}

// defined below; the process maps of blocks need it before
[[nodiscard]] inline TA::TiledRange logical_trange(
    TA::TiledRange const& stored, container::svector<std::size_t> const& perm,
    container::svector<std::size_t> const& blk_lo,
    container::svector<std::size_t> const& blk_hi);

/// \brief The rule for the coordinates of the tiles of a key mode of a
///        KeyedPmap: from the mode's label (as an annotation spells it) and
///        its tiling, one coordinate per tile. A KeyedPmap owns alike the
///        tiles whose key modes have equal coordinates.
///
/// The application installs a rule (set_keyed_tile_coordinates()) when tiles
/// whose element bounds differ are to be owned alike; with none installed the
/// coordinates are the element lower bounds of the tiles. A rule gives a
/// block of a mode at its element coordinates the coordinates of the tiles
/// of the mode it holds, so that a block and the whole agree on where a key
/// lives, and gives two labels of one index space the same coordinates (a
/// map of an array keeps the labels the array was made under, and a product
/// that reads the array names its modes with labels of its own).
using KeyedTileCoordinates = std::function<std::vector<std::uint64_t>(
    std::string_view label, TA::TiledRange1 const& dim)>;

/// the rule set_keyed_tile_coordinates() installed (empty if none)
[[nodiscard]] inline KeyedTileCoordinates& installed_keyed_tile_coordinates() {
  static KeyedTileCoordinates rule;
  return rule;
}

/// \brief Installs \p rule as the rule for the coordinates of the tiles of key
///        modes (KeyedTileCoordinates); an empty \p rule restores the element
///        lower bounds.
///
/// A KeyedPmap reads the rule when it is made, and keeps the coordinates it
/// was made with: install the rule before the evaluation whose products are
/// placed by key, from one thread.
/// \return the rule installed before
inline KeyedTileCoordinates set_keyed_tile_coordinates(
    KeyedTileCoordinates rule) {
  return std::exchange(installed_keyed_tile_coordinates(), std::move(rule));
}

/// Keeps \p rule installed as the rule for the coordinates of the tiles of key
/// modes (set_keyed_tile_coordinates()) while it lives, and the rule installed
/// before it after. Scopes nest.
class ScopedKeyedTileCoordinates {
 public:
  explicit ScopedKeyedTileCoordinates(KeyedTileCoordinates rule)
      : saved_(set_keyed_tile_coordinates(std::move(rule))) {}
  ScopedKeyedTileCoordinates(ScopedKeyedTileCoordinates const&) = delete;
  ScopedKeyedTileCoordinates& operator=(ScopedKeyedTileCoordinates const&) =
      delete;
  ~ScopedKeyedTileCoordinates() {
    set_keyed_tile_coordinates(std::move(saved_));
  }

 private:
  KeyedTileCoordinates saved_;
};

/// \return the coordinates of the tiles of the mode labeled \p label and tiled
///         \p dim, one per tile: the installed rule's
///         (set_keyed_tile_coordinates()), else the element lower bounds
/// \throw Exception if the installed rule gives a number of coordinates other
///        than the number of tiles
[[nodiscard]] inline std::vector<std::uint64_t> keyed_tile_coordinates(
    std::string_view label, TA::TiledRange1 const& dim) {
  auto const n = static_cast<std::size_t>(dim.tile_extent());
  if (auto const& rule = installed_keyed_tile_coordinates()) {
    auto c = rule(label, dim);
    if (c.size() != n)
      throw Exception("keyed_tile_coordinates: the installed rule gives " +
                      std::to_string(c.size()) + " coordinates to the " +
                      std::to_string(n) + " tiles of the mode " +
                      std::string(label));
    return c;
  }
  using index1_type = TA::TiledRange1::index1_type;
  index1_type const first = dim.tiles_range().first;
  std::vector<std::uint64_t> c;
  c.reserve(n);
  for (std::size_t t = 0; t != n; ++t)
    c.push_back(static_cast<std::uint64_t>(
        dim.tile(first + static_cast<index1_type>(t)).first));
  return c;
}

/// the contribution of a tile coordinate to a key (the splitmix64 finalizer)
[[nodiscard]] inline std::uint64_t keyed_mix(std::uint64_t x) noexcept {
  x += 0x9e3779b97f4a7c15ull;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ull;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebull;
  return x ^ (x >> 31);
}

/// \return the key of the tiles whose coordinates along their key modes
///         (keyed_tile_coordinates()) are \p coordinates, in any order: what
///         KeyedPmap::key() gives for them, and the key under which a
///         KeyedOwnerTable names their owner
[[nodiscard]] inline std::uint64_t keyed_key(
    std::span<std::uint64_t const> coordinates) noexcept {
  std::uint64_t sum = 0;
  for (auto const c : coordinates) sum += keyed_mix(c);
  return sum;
}

/// The rank that owns the tiles of a key (keyed_key()), for the keys the
/// application places itself; a rank is taken modulo the number of ranks.
using KeyedOwnerTable = std::unordered_map<std::uint64_t, std::size_t>;

/// the table set_keyed_owner_table() installed (null if none)
[[nodiscard]] inline std::shared_ptr<KeyedOwnerTable const>&
installed_keyed_owner_table() {
  static std::shared_ptr<KeyedOwnerTable const> table;
  return table;
}

/// \brief Installs \p table as the owners of the keys it holds; a null
///        \p table clears it. A key that is not in the table is owned by the
///        rank its value modulo the number of ranks names.
///
/// A KeyedPmap takes the table installed when it is made, and keeps it.
/// Arrays agree on the owner of a key only if their maps were made under the
/// same table: install the table before the first keyed array of an
/// evaluation is made, from one thread, and the same table on every rank (the
/// owners of the tiles would otherwise differ between ranks).
/// \return the table installed before
inline std::shared_ptr<KeyedOwnerTable const> set_keyed_owner_table(
    std::shared_ptr<KeyedOwnerTable const> table) {
  return std::exchange(installed_keyed_owner_table(), std::move(table));
}

/// The key labels: the labels, as the annotations spell them, of the outer
/// modes whose tiles say where a value is kept (see annot_key_modes()).
using KeyLabels = std::set<std::string, std::less<>>;

/// the key labels set_key_labels() installed (null if none)
[[nodiscard]] inline std::shared_ptr<KeyLabels const>& installed_key_labels() {
  static std::shared_ptr<KeyLabels const> labels;
  return labels;
}

/// \brief Installs \p labels as the key labels; null: none.
///
/// With key labels installed the key modes of a value, nested or flat, are its
/// outer modes with one of these labels; with none, the outer modes its inner
/// modes depend on (annot_key_modes()). They also change which products are
/// computed by key (keyed_product_decision()). Install them before the first
/// array of an evaluation is kept by key, from one thread, and the same on
/// every rank.
/// \return the key labels installed before
inline std::shared_ptr<KeyLabels const> set_key_labels(
    std::shared_ptr<KeyLabels const> labels) {
  return std::exchange(installed_key_labels(), std::move(labels));
}

/// Keeps \p labels installed as the key labels (set_key_labels()) while it
/// lives, and those installed before it after. Scopes nest.
class ScopedKeyLabels {
 public:
  explicit ScopedKeyLabels(KeyLabels labels)
      : saved_(set_key_labels(
            std::make_shared<KeyLabels const>(std::move(labels)))) {}
  ScopedKeyLabels(ScopedKeyLabels const&) = delete;
  ScopedKeyLabels& operator=(ScopedKeyLabels const&) = delete;
  ~ScopedKeyLabels() { set_key_labels(std::move(saved_)); }

 private:
  std::shared_ptr<KeyLabels const> saved_;
};

/// \brief A process map that owns a tile by its position along chosen ("key")
///        modes only, through the coordinates of its tiles along them
///        (keyed_tile_coordinates(): by default their ELEMENT lower bounds)
///        rather than their tile indices.
///
/// Two arrays that carry the same key modes therefore agree on where the
/// tiles of a given key live, whatever their other modes, the order of the key
/// modes (the contributions of the key modes are added), and whether an array
/// is a tile block of another (a block keeps the element bounds of its
/// parent). The owner of a key is the rank the installed table names
/// (set_keyed_owner_table()), else the key modulo the number of ranks. The map
/// keeps its key modes and the labels of its modes, so that an alias of an
/// array on it can be put on a map of its own modes keyed as it is
/// (keyed_alias_pmap()). See keyed_product_placement().
class KeyedPmap final : public TA::Pmap {
 public:
  /// \param world the world
  /// \param dims the modes, in order
  /// \param is_key whether each mode is a key mode
  /// \param labels the label of each mode, as an annotation spells it, for
  ///        the rule for the coordinates of the tiles
  ///        (keyed_tile_coordinates()); empty: no mode is labeled
  /// \param owners the owners of the keys (null: none are named); by default
  ///        the table installed (set_keyed_owner_table())
  KeyedPmap(TA::World& world, std::vector<TA::TiledRange1> const& dims,
            container::svector<bool> const& is_key,
            container::svector<std::string> labels = {},
            std::shared_ptr<KeyedOwnerTable const> owners =
                installed_keyed_owner_table())
      : TA::Pmap(world, volume(dims)),
        is_key_(is_key),
        labels_(labels.empty() ? container::svector<std::string>(dims.size())
                               : std::move(labels)),
        weight_(dims.size()),
        extent_(dims.size()),
        contrib_(dims.size()),
        owners_(std::move(owners)) {
    SEQUANT_ASSERT(is_key.size() == dims.size());
    SEQUANT_ASSERT(labels_.size() == dims.size());
    std::size_t w = 1;
    for (std::size_t m = dims.size(); m-- != 0;) {
      weight_[m] = w;
      extent_[m] = static_cast<std::size_t>(dims[m].tile_extent());
      w *= extent_[m];
      if (!is_key[m]) continue;
      contrib_[m].reserve(extent_[m]);
      for (auto const c : keyed_tile_coordinates(labels_[m], dims[m]))
        contrib_[m].push_back(keyed_mix(c));
    }
    // the local tiles are listed: a dense array asks for their number
    for (size_type tile = 0; tile != size_; ++tile)
      if (is_local(tile)) local_.push_back(tile);
    local_size_ = local_.size();
  }

  /// whether each mode is a key mode
  [[nodiscard]] container::svector<bool> const& is_key() const noexcept {
    return is_key_;
  }
  /// the label of each mode (empty if it has none)
  [[nodiscard]] container::svector<std::string> const& labels() const noexcept {
    return labels_;
  }
  /// the table of owners the map was made with (null if none)
  [[nodiscard]] std::shared_ptr<KeyedOwnerTable const> const& owners()
      const noexcept {
    return owners_;
  }

  /// \return the key of the tile of ordinal \p tile: a function of the
  ///         coordinates of its tiles along the key modes only, the same on
  ///         every rank and for any number of ranks (keyed_key() of those
  ///         coordinates)
  [[nodiscard]] std::uint64_t key(const size_type tile) const {
    std::uint64_t sum = 0;
    for (std::size_t m = 0; m != weight_.size(); ++m)
      if (!contrib_[m].empty())
        sum += contrib_[m][(tile / weight_[m]) % extent_[m]];
    return sum;
  }

  /// \return whether \p other has the keys of this map, tile by tile, and its
  ///         table of owners: it then owns every tile as this map does
  [[nodiscard]] bool same_keys(KeyedPmap const& other) const {
    return extent_ == other.extent_ && contrib_ == other.contrib_ &&
           owners_ == other.owners_ && procs_ == other.procs_;
  }

  size_type owner(const size_type tile) const override {
    auto const k = key(tile);
    if (owners_)
      if (auto const it = owners_->find(k); it != owners_->end())
        return static_cast<size_type>(it->second % procs_);
    return static_cast<size_type>(k % procs_);
  }
  bool is_local(const size_type tile) const override {
    return owner(tile) == rank_;
  }
  const_iterator begin() const override {
    return Iterator(*this, local_.begin());
  }
  const_iterator end() const override { return Iterator(*this, local_.end()); }

 private:
  static std::size_t volume(std::vector<TA::TiledRange1> const& dims) {
    std::size_t v = 1;
    for (auto const& d : dims) v *= static_cast<std::size_t>(d.tile_extent());
    return v;
  }
  container::svector<bool> is_key_;         ///< whether each mode is a key
  container::svector<std::string> labels_;  ///< the label of each mode
  std::vector<std::size_t> weight_;         ///< row-major weight of each mode
  std::vector<std::size_t> extent_;         ///< tile extent of each mode
  /// per key mode, per tile: its contribution to the key (empty for the
  /// other modes)
  std::vector<std::vector<std::uint64_t>> contrib_;
  std::shared_ptr<KeyedOwnerTable const> owners_;  ///< see owners()
};

/// The maps on which a binary product is computed and left (see
/// keyed_product_placement()); a null map leaves TiledArray's own choice.
struct KeyedProductPlacement {
  /// the map of the result (TiledArray's Expr::set_pmap())
  std::shared_ptr<const TA::Pmap> result_pmap;
  /// the map over the fused modes that names the rank computing each slab
  /// (TiledArray's Expr::set_slab_pmap())
  std::shared_ptr<const TA::Pmap> slab_pmap;
  /// the outer labels (`outer,...`) of the layout to compute the product in,
  /// and the map of that layout, where it is not the result's: the result is
  /// then laid out on result_pmap from there (assign_placed_product()). Null
  /// map: computed as the result is laid out.
  std::string computed_outer;
  std::shared_ptr<const TA::Pmap> computed_pmap;
};

/// \return whether \p arr is kept on a KeyedPmap
template <typename ArrayT>
[[nodiscard]] bool is_keyed(ArrayT const& arr) {
  return arr.is_initialized() &&
         dynamic_cast<KeyedPmap const*>(arr.pmap().get()) != nullptr;
}

/// \return the modes of \p tr
[[nodiscard]] inline std::vector<TA::TiledRange1> trange_dims(
    TA::TiledRange const& tr) {
  std::vector<TA::TiledRange1> dims;
  dims.reserve(tr.rank());
  for (std::size_t m = 0; m != tr.rank(); ++m) dims.push_back(tr.dim(m));
  return dims;
}

/// \brief The process map of an alias array laid out \p tr, whose tile of
///        ordinal `ord` is the tile of ordinal `so` of the source `k`,
///        `{k, so} = source(ord)`, the sources kept on \p pmaps: a KeyedPmap
///        of the alias's own modes, keyed on the key modes of the first
///        source's map, labeled as its modes are and with its table of
///        owners, if every source is kept on a KeyedPmap and that map gives
///        every tile of the alias the key and the owner of its source tile;
///        else null.
///
/// An alias keeps every tile on the rank of its source tile, and so does such
/// a map: the alias is then kept by key as its sources are, and a product
/// placed by key (keyed_product_placement()) finds its tiles where the key
/// puts them. Whether the keys agree is for the rule for the coordinates of
/// the tiles to say (keyed_tile_coordinates()): under the element lower
/// bounds an alias that moves tiles along a key mode is not kept by key.
/// Every rank makes the same map; nothing is communicated.
/// \param source `std::size_t -> std::pair<std::size_t, std::size_t>`
template <typename Source>
[[nodiscard]] std::shared_ptr<KeyedPmap const> keyed_alias_pmap(
    TA::World& world, TA::TiledRange const& tr,
    std::span<std::shared_ptr<TA::Pmap const> const> pmaps,
    Source const& source) {
  container::svector<KeyedPmap const*> keyed(pmaps.size(), nullptr);
  for (std::size_t k = 0; k != pmaps.size(); ++k) {
    if (!pmaps[k]) continue;
    keyed[k] = dynamic_cast<KeyedPmap const*>(pmaps[k].get());
    if (!keyed[k]) return nullptr;
  }
  if (keyed.empty() || !keyed[0] || keyed[0]->is_key().size() != tr.rank())
    return nullptr;
  auto pmap = std::make_shared<KeyedPmap const>(
      world, trange_dims(tr), keyed[0]->is_key(), keyed[0]->labels(),
      keyed[0]->owners());
  for (std::size_t ord = 0; ord != pmap->size(); ++ord) {
    auto const [k, so] = source(ord);
    if (k >= keyed.size() || !keyed[k] || pmap->key(ord) != keyed[k]->key(so) ||
        pmap->owner(ord) != keyed[k]->owner(so))
      return nullptr;
  }
  return pmap;
}

/// Which products are placed by key (keyed_product_decision()) and which values
/// are kept by key (keyed_pmap_of())
// TODO: keep one placement model in production: remove the ones that give no
// speed-up and no reduction of communication traffic
enum class KeyedPlacementMode {
  /// none
  none,
  /// those the key labels installed name (set_key_labels()); none while no
  /// labels are installed
  key_labels,
  /// with key labels installed as key_labels; while none are, by the modes the
  /// inner modes of the operands and of the result depend on
  proto_index_fallback
};

/// the mode set_keyed_placement_mode() installed (none by default)
[[nodiscard]] inline KeyedPlacementMode& installed_keyed_placement_mode() {
  static KeyedPlacementMode mode = KeyedPlacementMode::none;
  return mode;
}

/// \brief Installs \p mode as the mode of the placement by key, for the whole
///        process.
///
/// Install it before the first array of an evaluation is made, from one
/// thread, and the same on every rank.
/// \return the mode installed before
inline KeyedPlacementMode set_keyed_placement_mode(KeyedPlacementMode mode) {
  return std::exchange(installed_keyed_placement_mode(), mode);
}

/// Keeps \p mode installed as the mode of the placement by key
/// (set_keyed_placement_mode()) while it lives, and the mode installed before
/// it after. Scopes nest.
class ScopedKeyedPlacementMode {
 public:
  explicit ScopedKeyedPlacementMode(KeyedPlacementMode mode)
      : saved_(set_keyed_placement_mode(mode)) {}
  ScopedKeyedPlacementMode(ScopedKeyedPlacementMode const&) = delete;
  ScopedKeyedPlacementMode& operator=(ScopedKeyedPlacementMode const&) = delete;
  ~ScopedKeyedPlacementMode() { set_keyed_placement_mode(saved_); }

 private:
  KeyedPlacementMode saved_;
};

/// \return whether the placement by key is enabled: a mode other than none is
///         installed (set_keyed_placement_mode())
[[nodiscard]] inline bool keyed_product_placement_enabled() {
  return installed_keyed_placement_mode() != KeyedPlacementMode::none;
}

/// \return whether products are placed and values kept by key now: the
///         placement is enabled (keyed_product_placement_enabled()) and, in the
///         mode KeyedPlacementMode::key_labels, key labels are installed
///         (set_key_labels())
[[nodiscard]] inline bool keyed_placement_in_effect() {
  auto const mode = installed_keyed_placement_mode();
  return mode == KeyedPlacementMode::proto_index_fallback ||
         (mode == KeyedPlacementMode::key_labels && installed_key_labels());
}

/// \return whether the outer label \p outer is a proto-index of the inner
///         label \p inner (the annotation of an inner index is its own label
///         followed by those of its proto-indices, see csv_labels()); "i_1"
///         does not match inside "i_12"
[[nodiscard]] inline bool is_proto_of(std::string const& outer,
                                      std::string const& inner) {
  if (outer.empty()) return false;
  for (auto pos = inner.find(outer, 1); pos != std::string::npos;
       pos = inner.find(outer, pos + 1)) {
    auto const end = pos + outer.size();
    if (end == inner.size() ||
        !std::isdigit(static_cast<unsigned char>(inner[end])))
      return true;
  }
  return false;
}

/// \return per outer label of \p outer, whether it is a key mode of an array
///         whose inner modes are labeled \p inner: whether one of them depends
///         on it (is_proto_of())
[[nodiscard]] inline container::svector<bool> key_modes(
    container::svector<std::string> const& outer,
    container::svector<std::string> const& inner) {
  container::svector<bool> is_key;
  is_key.reserve(outer.size());
  for (auto const& lbl : outer)
    is_key.push_back(
        std::any_of(inner.begin(), inner.end(),
                    [&](auto const& in) { return is_proto_of(lbl, in); }));
  return is_key;
}

/// \return per outer mode of a value annotated \p annot
///         (`outer,...[;inner,...]`), whether it is a key mode: with key labels
///         installed (set_key_labels()), whether its label is one of them (the
///         inner modes and the proto-indices play no part, so a flat value has
///         key modes too); with none, whether an inner mode depends on it
///         (key_modes())
[[nodiscard]] inline container::svector<bool> annot_key_modes(
    std::string const& annot) {
  auto const outer = outer_annot_labels(annot);
  auto const& labels = installed_key_labels();
  if (!labels) return key_modes(outer, inner_annot_labels(annot));
  container::svector<bool> is_key;
  is_key.reserve(outer.size());
  for (auto const& lbl : outer) is_key.push_back(labels->contains(lbl));
  return is_key;
}

/// \return a KeyedPmap of the key modes that the annotation \p annot
///         (`outer,...[;inner,...]`) gives an array laid out \p tr, labeled
///         with its outer labels; null if placement by key is not in effect
///         (keyed_placement_in_effect()) or the array has no key modes
[[nodiscard]] inline std::shared_ptr<KeyedPmap const> keyed_pmap_of(
    TA::World& world, TA::TiledRange const& tr, std::string const& annot) {
  if (!keyed_placement_in_effect()) return nullptr;
  auto outer = outer_annot_labels(annot);
  auto const is_key = annot_key_modes(annot);
  if (std::find(is_key.begin(), is_key.end(), true) == is_key.end())
    return nullptr;
  SEQUANT_ASSERT(outer.size() == tr.rank());
  return std::make_shared<KeyedPmap const>(world, trange_dims(tr), is_key,
                                           std::move(outer));
}

/// \return a KeyedPmap for an array laid out \p tr whose mode `to[m]` is
///         (a block of) mode m of \p src, an array kept on a KeyedPmap: keyed
///         on the same modes, labeled and with the owners as \p src's map;
///         null if \p src is not kept on one, placement by key is not in
///         effect, or \p src belongs to another World than the one a new array
///         is made in
/// \param to empty: the identity
template <typename ArrayT>
[[nodiscard]] std::shared_ptr<KeyedPmap const> keyed_pmap_like(
    ArrayT const& src, TA::TiledRange const& tr,
    container::svector<std::size_t> const& to = {}) {
  if (!keyed_placement_in_effect() || !is_keyed(src) ||
      &src.world() != &TA::get_default_world())
    return nullptr;
  auto const& k = static_cast<KeyedPmap const&>(*src.pmap());
  auto const rank = tr.rank();
  SEQUANT_ASSERT(k.is_key().size() == rank &&
                 (to.empty() || to.size() == rank));
  container::svector<bool> is_key(rank);
  container::svector<std::string> labels(rank);
  for (std::size_t m = 0; m != rank; ++m) {
    auto const t = to.empty() ? m : to[m];
    is_key[t] = k.is_key()[m];
    labels[t] = k.labels()[m];
  }
  return std::make_shared<KeyedPmap const>(src.world(), trange_dims(tr), is_key,
                                           std::move(labels), k.owners());
}

/// `out(annot) = expr`, \p out a new array, left on \p pmap if it is not null
template <typename ArrayT, typename E>
void assign_on(ArrayT& out, std::string const& annot, E&& expr,
               std::shared_ptr<TA::Pmap const> const& pmap) {
  if (pmap) expr.set_pmap(pmap);
  out(annot) = expr;
}

/// \return whether the maps \p a and \p b of the same tiles give every tile the
///         same owner
[[nodiscard]] inline bool same_owners(KeyedPmap const& a, TA::Pmap const& b) {
  SEQUANT_ASSERT(a.size() == b.size());
  if (auto const* k = dynamic_cast<KeyedPmap const*>(&b); k && a.same_keys(*k))
    return true;
  for (std::size_t ord = 0; ord != a.size(); ++ord)
    if (a.owner(ord) != b.owner(ord)) return false;
  return true;
}

/// \return a copy of \p arr, whose modes \p annot names, on the map \p pmap.
///         Collective.
template <typename ArrayT>
[[nodiscard]] ArrayT copy_on(ArrayT const& arr, std::string const& annot,
                             std::shared_ptr<TA::Pmap const> const& pmap) {
  ArrayT out;
  auto e = arr(annot);
  e.set_world(arr.world());
  assign_on(out, annot, e, pmap);
  ::sequant::detail::drain_lazy_cleanup(out);
  return out;
}

/// \brief \p arr kept by key, for an application that hands its arrays to
///        the evaluator.
/// \param annot the annotation of \p arr's modes (`outer,...[;inner,...]`, the
///        inner labels followed by those of their proto-indices), which gives
///        the key modes
/// \return \p arr itself if placement by key is not in effect
///         (keyed_placement_in_effect()), \p arr has no key modes, or
///         it is already on a KeyedPmap that owns every tile as one of its key
///         modes does; else a copy on such a map. Collective.
template <typename ArrayT>
[[nodiscard]] ArrayT to_keyed_pmap(ArrayT const& arr,
                                   std::string const& annot) {
  if (!arr.is_initialized()) return arr;
  auto const pmap = keyed_pmap_of(arr.world(), arr.trange(), annot);
  if (!pmap) return arr;
  // on a KeyedPmap: of these key modes, or of others (an array assigned from a
  // relabeled one keeps the map made for the other mode order)?
  if (is_keyed(arr) && same_owners(*pmap, *arr.pmap())) return arr;
  return copy_on(arr, annot, pmap);
}

/// \brief The array \p arr held by an operand of a product computed by key
///        (moves_operands_to_owners()), whose modes \p annot names, moved to
///        the owners of its keys.
/// \return the array on the KeyedPmap of the key modes \p annot gives it
///         (keyed_pmap_of()); null if there is nothing to move: \p arr has no
///         key modes, its tiles are where that map puts them, every rank has
///         them all (a replicated map), or it is kept by key on other key
///         modes. The last is a value that products read under several labels:
///         moved for each of them it would go back and forth. Collective.
template <typename ArrayT>
[[nodiscard]] std::optional<ArrayT> moved_to_owners(ArrayT const& arr,
                                                    std::string const& annot) {
  if (!arr.is_initialized() || arr.pmap()->is_replicated() ||
      &arr.world() != &TA::get_default_world())
    return std::nullopt;
  auto const pmap = keyed_pmap_of(arr.world(), arr.trange(), annot);
  if (!pmap) return std::nullopt;
  if (is_keyed(arr) &&
      static_cast<KeyedPmap const&>(*arr.pmap()).is_key() != pmap->is_key())
    return std::nullopt;
  if (same_owners(*pmap, *arr.pmap())) return std::nullopt;
  return copy_on(arr, annot, pmap);
}

/// The cases keyed_product_decision() tells apart. With key labels installed
/// (set_key_labels()) they are three: EqualKey, computed by key whether or not
/// the operands are kept by key, and NoKeyModes and OtherKeyedResult, for which
/// nothing is requested.
enum class KeyedProductCase {
  /// the result has no key modes
  NoKeyModes,
  /// an equal-key product of operands kept by key, both operands and the
  /// result with the same key modes: computed by key
  EqualKey,
  /// an equal-key product of operands kept by key, an operand with a further
  /// key mode, contracted away: computed by key too, but the tiles of that
  /// operand are owned by a key the result does not have, so they are fetched
  EqualOperandKeysResultFewer,
  /// an equal-key product an operand of which is not kept by key: only the
  /// result is put on its key map
  EqualKeyOperandNotKeyed,
  /// any other product whose result has key modes: only the result is put on
  /// its key map
  OtherKeyedResult
};

/// How many products of two tensors this rank placed, by case
/// (KeyedProductCase). Counted only where placement by key is in effect
/// (keyed_placement_in_effect()) and there is more than one rank.
struct KeyedProductCounts {
  std::size_t no_key_modes = 0;
  std::size_t equal_key = 0;
  std::size_t equal_operand_keys_result_fewer = 0;
  std::size_t equal_key_operand_not_keyed = 0;
  std::size_t other_keyed_result = 0;
};

/// the counters behind keyed_product_counts(), one per KeyedProductCase
[[nodiscard]] inline std::array<std::atomic<std::size_t>, 5>&
keyed_product_counters() {
  static std::array<std::atomic<std::size_t>, 5> counters{};
  return counters;
}

/// counts a product of the case \p c
inline void count_keyed_product(KeyedProductCase c) {
  keyed_product_counters()[static_cast<std::size_t>(c)].fetch_add(
      1, std::memory_order_relaxed);
}

/// \return the products counted on this rank since the start or the last
///         reset
/// \param reset whether to set the counters back to zero
inline KeyedProductCounts keyed_product_counts(bool reset = false) {
  auto const take = [&](KeyedProductCase c) {
    auto& n = keyed_product_counters()[static_cast<std::size_t>(c)];
    return reset ? n.exchange(0, std::memory_order_relaxed)
                 : n.load(std::memory_order_relaxed);
  };
  return {.no_key_modes = take(KeyedProductCase::NoKeyModes),
          .equal_key = take(KeyedProductCase::EqualKey),
          .equal_operand_keys_result_fewer =
              take(KeyedProductCase::EqualOperandKeysResultFewer),
          .equal_key_operand_not_keyed =
              take(KeyedProductCase::EqualKeyOperandNotKeyed),
          .other_keyed_result = take(KeyedProductCase::OtherKeyedResult)};
}

/// What keyed_product_decision() decides for a binary product
struct KeyedProductDecision {
  /// the case the decision follows from
  KeyedProductCase kind = KeyedProductCase::NoKeyModes;
  /// per outer mode of the result, in its order: whether it is a key mode of
  /// the result (annot_key_modes())
  container::svector<bool> result_key;
  /// per outer mode of the result: whether it is fused (an outer mode of
  /// both operands as well)
  container::svector<bool> fused;
  /// per outer mode of the result: whether it is a key mode of the left
  /// operand, the right operand or the result
  container::svector<bool> any_key;
  /// the result goes on a KeyedPmap of its key modes (result_key)
  bool result_by_key = false;
  /// the slabs are computed on a KeyedPmap of the fused modes, keyed on
  /// those that are a key mode of any of the three (any_key)
  bool slabs_by_key = false;
};

/// \brief The keyed placement of a binary product, from its annotations and
///        from whether its operands are kept by key, under the mode and the
///        key labels installed (no world; see keyed_product_placement()).
///
/// Where the placement by key is not in effect (keyed_placement_in_effect())
/// nothing is requested. The rule of the mode
/// KeyedPlacementMode::proto_index_fallback without key labels:
///
/// The key modes of an array are its outer modes that its inner
/// (proto-indexed) modes depend on: in a tensor of tensors `I(i,j,K;a<i,j>)`
/// they are `i` and `j`.
///  - An equal-key product: the result has key modes, each of them is fused
///    (Hadamard: an outer mode of both operands as well), and the key modes of
///    either operand that are outer modes of the result are exactly the
///    result's. If both operands are kept by key, its slabs are computed by
///    key and its result left there. If one is not, it is treated as any
///    other product.
///  - Any other product whose result has key modes: computed on TiledArray's
///    own distribution, its result put on its key map (every tile sent to its
///    owner once).
///  - A result without key modes: TiledArray's map. The slabs are computed by
///    key if the fused modes include every key mode of the operands among the
///    result's outer modes, there is one, and an operand is kept by key.
///
/// With key labels installed (set_key_labels()) the rule is another one: the
/// product is computed by key, its slabs and its result, if the result has key
/// labels among its outer modes and both operands have the same ones, whether
/// or not the operands are kept by key (one that is not is moved to its owners
/// first, moves_operands_to_owners(), or its tiles are fetched). For every
/// other product nothing is requested: it is TiledArray's, and its result
/// stays where it is computed.
/// \param lannot,rannot,cannot the annotations of the left and right operands
///        and of the result (`outer,...[;inner,...]`)
/// \param left_keyed,right_keyed whether the operand is kept on a KeyedPmap
[[nodiscard]] inline KeyedProductDecision keyed_product_decision(
    std::string const& lannot, std::string const& rannot,
    std::string const& cannot, bool left_keyed, bool right_keyed) {
  KeyedProductDecision d;
  auto const lo = outer_annot_labels(lannot);
  auto const ro = outer_annot_labels(rannot);
  auto const co = outer_annot_labels(cannot);
  if (!keyed_placement_in_effect()) {
    d.result_key.assign(co.size(), false);
    d.any_key.assign(co.size(), false);
    for (auto const& lbl : co)
      d.fused.push_back(find_position(lo, lbl).has_value() &&
                        find_position(ro, lbl).has_value());
    return d;
  }
  if (installed_key_labels()) {
    // the key labels among the outer modes of a value, in one order
    auto const key_labels_of = [](container::svector<std::string> const& outer,
                                  std::string const& annot) {
      auto const is_key = annot_key_modes(annot);
      KeyLabels labels;
      for (std::size_t m = 0; m != outer.size(); ++m)
        if (is_key[m]) labels.insert(outer[m]);
      return labels;
    };
    d.result_key = annot_key_modes(cannot);
    d.any_key = d.result_key;
    for (auto const& lbl : co)
      d.fused.push_back(find_position(lo, lbl).has_value() &&
                        find_position(ro, lbl).has_value());
    auto const key = key_labels_of(co, cannot);
    bool const by_key = !key.empty() && key_labels_of(lo, lannot) == key &&
                        key_labels_of(ro, rannot) == key;
    d.kind = key.empty() ? KeyedProductCase::NoKeyModes
             : by_key    ? KeyedProductCase::EqualKey
                         : KeyedProductCase::OtherKeyedResult;
    d.result_by_key = d.slabs_by_key = by_key;
    return d;
  }
  // whether each outer mode of the result is a key mode of each of the three
  auto const lkey = key_modes(co, inner_annot_labels(lannot));
  auto const rkey = key_modes(co, inner_annot_labels(rannot));
  d.result_key = key_modes(co, inner_annot_labels(cannot));
  bool any_result_key = false, any_slab_key = false, all_keys_fused = true,
       equal_key = true;
  for (std::size_t m = 0; m != co.size(); ++m) {
    bool const result_key = d.result_key[m];
    bool const fused = find_position(lo, co[m]).has_value() &&
                       find_position(ro, co[m]).has_value();
    bool const key = result_key || lkey[m] || rkey[m];
    d.fused.push_back(fused);
    d.any_key.push_back(key);
    any_result_key = any_result_key || result_key;
    if (key && fused) any_slab_key = true;
    if (key && !fused) all_keys_fused = false;
    if ((result_key && !fused) || lkey[m] != result_key ||
        rkey[m] != result_key)
      equal_key = false;
  }
  if (!any_result_key) {
    d.kind = KeyedProductCase::NoKeyModes;
    d.slabs_by_key =
        any_slab_key && all_keys_fused && (left_keyed || right_keyed);
    return d;
  }
  d.result_by_key = true;
  d.slabs_by_key = equal_key && left_keyed && right_keyed;
  // whether an operand has a key mode that is no mode of the result
  auto const contracts_key = [&co](container::svector<std::string> const& outer,
                                   std::string const& annot) {
    auto const is_key = key_modes(outer, inner_annot_labels(annot));
    for (std::size_t m = 0; m != outer.size(); ++m)
      if (is_key[m] && !find_position(co, outer[m])) return true;
    return false;
  };
  d.kind = !equal_key        ? KeyedProductCase::OtherKeyedResult
           : !d.slabs_by_key ? KeyedProductCase::EqualKeyOperandNotKeyed
           : contracts_key(lo, lannot) || contracts_key(ro, rannot)
               ? KeyedProductCase::EqualOperandKeysResultFewer
               : KeyedProductCase::EqualKey;
  return d;
}

/// \brief The maps on which to compute a binary product and leave its result,
///        by key (see keyed_product_decision()).
///
/// The result map is a KeyedPmap over the result's outer modes, keyed on its
/// key modes; the slab map a KeyedPmap over the fused modes in the result's
/// order (as TiledArray's set_slab_pmap() takes them); both labeled with the
/// result's outer labels (keyed_tile_coordinates()). Each changes where
/// tiles are computed and kept, never a value.
///
/// With key labels installed, a product whose outer modes are the same in the
/// operands and the result (Hadamard) and whose result is laid out as neither
/// operand is has a layout to be computed in, the left operand's
/// (KeyedProductPlacement::computed_outer): TiledArray computes such a product
/// in the layout of an operand and permutes the result's tiles, but reads the
/// requested map of the result for the operands as well, whose tiles would go
/// to other ranks than their owners.
/// \param world the world the result is evaluated in
/// \param ltr,rtr the outer tiled ranges of the left and right operands, as
///        their expressions see them (a block keeps its element bounds)
/// \param lannot,rannot,cannot the annotations of the operands and the result
/// \param left_keyed,right_keyed whether the operand is kept on a KeyedPmap
///        (see is_keyed())
/// \note counts the product (keyed_product_counts()) unless placement by key
///       is not in effect
/// \return the maps to request (place_product_by_key()); both null if
///         placement by key is not in effect (keyed_placement_in_effect()),
///         there is one rank, or the decision places nothing
[[nodiscard]] inline KeyedProductPlacement keyed_product_placement(
    TA::World& world, TA::TiledRange const& ltr, std::string const& lannot,
    TA::TiledRange const& rtr, std::string const& rannot,
    std::string const& cannot, bool left_keyed, bool right_keyed) {
  KeyedProductPlacement place;
  if (!keyed_placement_in_effect() || world.size() == 1) return place;
  auto const d =
      keyed_product_decision(lannot, rannot, cannot, left_keyed, right_keyed);
#ifndef TILEDARRAY_HAS_EXPR_SLAB_PMAP
  // TiledArray cannot compute the slabs by key: such a product keeps its maps
  // (and is not counted)
  if (d.slabs_by_key) return place;
#endif
  count_keyed_product(d.kind);
  if (!d.result_by_key && !d.slabs_by_key) return place;
  auto const lo = outer_annot_labels(lannot);
  auto const ro = outer_annot_labels(rannot);
  auto const co = outer_annot_labels(cannot);
  std::vector<TA::TiledRange1> dims;
  dims.reserve(co.size());
  for (auto const& lbl : co) {
    if (auto const i = find_position(lo, lbl))
      dims.push_back(ltr.dim(*i));
    else if (auto const j = find_position(ro, lbl))
      dims.push_back(rtr.dim(*j));
    else
      return place;  // not a product of these operands: no placement
  }
  if (d.result_by_key)
    place.result_pmap =
        std::make_shared<KeyedPmap>(world, dims, d.result_key, co);
  if (d.slabs_by_key) {
    std::vector<TA::TiledRange1> fused_dims;
    container::svector<bool> fused_key;
    container::svector<std::string> fused_labels;
    for (std::size_t m = 0; m != co.size(); ++m) {
      if (!d.fused[m]) continue;
      fused_dims.push_back(dims[m]);
      fused_key.push_back(d.any_key[m]);
      fused_labels.push_back(co[m]);
    }
    place.slab_pmap = std::make_shared<KeyedPmap>(world, fused_dims, fused_key,
                                                  std::move(fused_labels));
  }
  bool const hadamard =
      lo.size() == co.size() && ro.size() == co.size() &&
      std::find(d.fused.begin(), d.fused.end(), false) == d.fused.end();
  if (installed_key_labels() && hadamard && lo != co && ro != co) {
    place.computed_outer = lannot.substr(0, lannot.find(';'));
    place.computed_pmap = std::make_shared<KeyedPmap>(
        world, trange_dims(ltr), annot_key_modes(lannot), lo);
  }
  return place;
}

/// \return whether the operands of the product \p lannot * \p rannot ->
///         \p cannot are to be moved to the owners of their keys
///         (moved_to_owners()) before it is computed: with key labels
///         installed (set_key_labels()), whether it is computed by key
///         (keyed_product_placement())
[[nodiscard]] inline bool moves_operands_to_owners(std::string const& lannot,
                                                   std::string const& rannot,
                                                   std::string const& cannot) {
#ifdef TILEDARRAY_HAS_EXPR_SLAB_PMAP
  return keyed_placement_in_effect() && installed_key_labels() &&
         TA::get_default_world().size() > 1 &&
         keyed_product_decision(lannot, rannot, cannot, false, false)
             .slabs_by_key;
#else
  return false;
#endif
}

/// \return keyed_product_placement() of the product of the results \p x and
///         \p y for the annotations of the operands and the result, from the
///         arrays their expressions read: to be called once the product's
///         operands are in hand (a pending view that had to be applied first
///         has been)
template <typename X, typename Y>
[[nodiscard]] KeyedProductPlacement placement_of_operands(
    X const& x, std::string const& lannot, Y const& y,
    std::string const& rannot, std::string const& cannot) {
  if (!keyed_placement_in_effect()) return {};
  return keyed_product_placement(TA::get_default_world(), x.logical_trange(),
                                 lannot, y.logical_trange(), rannot, cannot,
                                 x.on_keyed_pmap(), y.on_keyed_pmap());
}

/// Requests the placement \p place on the product expression \p e: its result
/// map (TiledArray's Expr::set_pmap()) and, where TiledArray has it, its slab
/// map (Expr::set_slab_pmap()); a null map requests nothing. Only the ranks
/// that compute and keep the tiles change, not the values.
/// \return \p e
template <typename E>
decltype(auto) place_product_by_key(E&& e, KeyedProductPlacement const& place) {
  if (place.result_pmap) e.set_pmap(place.result_pmap);
#ifdef TILEDARRAY_HAS_EXPR_SLAB_PMAP
  if (place.slab_pmap) e.set_slab_pmap(place.slab_pmap);
#endif
  return std::forward<E>(e);
}

/// Map a contiguous element range `[elem_lo, elem_hi)` on a mode's TiledRange1
/// to the tile range `[tile_lo, tile_hi)` it must coincide with. A tiled
/// backend can only cut or scatter whole tiles, so the element bounds must be
/// in-range and fall on tile boundaries; this asserts both (mode_batches()
/// yields exactly such tile-aligned ranges). Shared by slice_mode() (gather a
/// block out) and write_into_slice() (scatter a block in) so both agree on the
/// element-to-tile contract and its alignment preconditions.
[[nodiscard]] inline std::pair<std::size_t, std::size_t> slice_bounds_to_tiles(
    TA::TiledRange1 const& tr1, std::size_t elem_lo, std::size_t elem_hi) {
  SEQUANT_ASSERT(elem_lo >= tr1.elements_range().first && elem_lo < elem_hi &&
                 elem_hi <= tr1.elements_range().second);
  std::size_t const tile_lo = tr1.element_to_tile(elem_lo);
  SEQUANT_ASSERT(tr1.tile(tile_lo).first == elem_lo);  // lo on a tile boundary
  std::size_t const tile_hi = (elem_hi >= tr1.elements_range().second)
                                  ? tr1.tile_extent()
                                  : tr1.element_to_tile(elem_hi);
  SEQUANT_ASSERT(elem_hi >= tr1.elements_range().second ||
                 tr1.tile(tile_hi).first == elem_hi);  // hi on a tile boundary
  return {tile_lo, tile_hi};
}

/// \return the TiledRange of \p arr, as printed by TiledArray
template <typename ArrayT>
[[nodiscard]] std::string ta_trange_string(ArrayT const& arr) {
  std::ostringstream os;
  os << arr.trange();
  return os.str();
}

/// \brief Where the tiles of \p arr live, for the eval trace.
///
/// Empty unless the eval trace is printed (`Logger::instance().eval.level`
/// nonzero) and `Logger::instance().eval.placement` is nonzero. At 1:
/// ` pmap=<class of the array's process map>`, followed by `:view` if
/// \p is_view (the array is the base of a pending view: its tiles, not yet
/// those of the result). At 2 also ` load=<max/mean>(max=<B>B,total=<B>B)`:
/// from the host bytes of the array's tiles on each rank, the ratio of the
/// busiest rank to the mean, the busiest rank's bytes and the total. At 3 also
/// ` bytes=[<B on rank 0>,...]`, one entry per rank. Levels 2 and 3 are
/// collective: every rank must build the trace annotation whenever the trace
/// is printed, as the `Eval` records already require.
template <typename ArrayT>
[[nodiscard]] std::string ta_placement_tag(ArrayT const& arr, bool is_view) {
  auto const& eval_log = Logger::instance().eval;
  auto const detail_level = eval_log.placement;
  if (eval_log.level == 0 || detail_level == 0 || !arr.is_initialized())
    return {};
  auto const& pmap = *arr.pmap();
  std::string name = boost::core::demangle(typeid(pmap).name());
  // drop the namespace, not that of a template argument
  if (auto const pos = name.rfind("::", name.find('<'));
      pos != std::string::npos)
    name.erase(0, pos + 2);
  std::string tag = " pmap=" + name + (is_view ? ":view" : "");
  if (detail_level == 1) return tag;

  auto& world = arr.world();
  std::size_t const local = TA::size_of<TA::MemorySpace::Host>(arr);
  std::size_t total = local, max = local;
  std::vector<std::size_t> bytes;  // per rank, only at level 3
  if (detail_level == 2) {
    world.gop.sum(total);
    world.gop.max(max);
  } else {
    bytes.assign(world.size(), 0);
    bytes[world.rank()] = local;
    world.gop.sum(bytes.data(), bytes.size());
    total = std::accumulate(bytes.begin(), bytes.end(), std::size_t{0});
    max = *std::max_element(bytes.begin(), bytes.end());
  }
  tag += std::format(" load={:.2f}(max={}B,total={}B)",
                     total ? double(max) * world.size() / double(total) : 0.0,
                     max, total);
  if (!bytes.empty()) {
    tag += " bytes=[";
    for (std::size_t r = 0; r != bytes.size(); ++r)
      tag += std::format("{}{}", r ? "," : "", bytes[r]);
    tag += "]";
  }
  return tag;
}

/// \return the Frobenius norm of \p arr, or -1 if its tile type does not
///         support TA::squared_norm
template <typename ArrayT>
[[nodiscard]] double ta_norm2(ArrayT const& arr) {
  if constexpr (requires(ArrayT const& a) {
                  { TA::squared_norm(a) } -> std::convertible_to<double>;
                })
    return std::sqrt(static_cast<double>(TA::squared_norm(arr)));
  else
    return -1.0;
}

/// diagnostic tile-by-tile comparison of \p a and \p b: counts of tiles
/// nonzero in both, only in one, or in neither, and the norms of the
/// one-sided tiles and of the difference on common tiles (local tiles only)
template <typename ArrayT>
[[nodiscard]] std::string ta_tile_diff(ArrayT const& a, ArrayT const& b) {
  if (a.trange() != b.trange()) return "(trange mismatch)";
  std::size_t only_a = 0, only_b = 0, both = 0, none = 0;
  double n_only_a = 0.0, n_only_b = 0.0, n_both_diff = 0.0;
  for (auto const& ord : a.tiles_range()) {
    bool const za = a.is_zero(ord), zb = b.is_zero(ord);
    if (za && zb) {
      ++none;
      continue;
    }
    if (!za && zb) {
      ++only_a;
      if (a.is_local(ord)) {
        auto const t = a.find_local(ord).get();
        if constexpr (requires { TA::norm(t); })
          n_only_a += std::pow(static_cast<double>(TA::norm(t)), 2);
      }
      continue;
    }
    if (za && !zb) {
      ++only_b;
      if (b.is_local(ord)) {
        auto const t = b.find_local(ord).get();
        if constexpr (requires { TA::norm(t); })
          n_only_b += std::pow(static_cast<double>(TA::norm(t)), 2);
      }
      continue;
    }
    ++both;
    if (a.is_local(ord) && b.is_local(ord)) {
      auto const ta = a.find_local(ord).get();
      auto const tb = b.find_local(ord).get();
      if constexpr (requires { TA::norm(ta.subt(tb)); })
        n_both_diff += std::pow(static_cast<double>(TA::norm(ta.subt(tb))), 2);
    }
  }
  std::ostringstream os;
  os << "tiles: both=" << both << " only_this=" << only_a
     << " only_other=" << only_b << " none=" << none
     << " |only_this|=" << std::sqrt(n_only_a)
     << " |only_other|=" << std::sqrt(n_only_b)
     << " |diff on both|=" << std::sqrt(n_both_diff);
  return os.str();
}

/// \return the TiledRange \p tr, as printed by TiledArray
[[nodiscard]] inline std::string ta_trange_string(TA::TiledRange const& tr) {
  std::ostringstream os;
  os << tr;
  return os.str();
}

/// \return a new array holding every element of \p arr raised to \p exponent
///         (see Result::pow); for a nested array, every inner element
/// \note The tiles are mapped into a fresh array by TA::foreach, so \p arr,
///       which may be shared (e.g. a cached leaf), is not modified. A sparse
///       array's zero tiles stay zero, which is only right for a positive
///       exponent; other exponents require every tile to be present. The same
///       holds for the empty inner tiles of a nested array.
template <typename ArrayT>
[[nodiscard]] ArrayT ta_elementwise_pow(ArrayT const& arr,
                                        rational const& exponent) {
  using tile_type = typename ArrayT::value_type;
  using numeric_type = typename ArrayT::numeric_type;
  if constexpr (TA::detail::is_tensor_of_tensor_v<tile_type>) {
    // checked here rather than in the tile tasks: an exception thrown inside
    // a MADNESS task aborts the process
    if (!(exponent > 0)) {
      int absent = 0;
      for (auto it = arr.begin(); it != arr.end() && absent == 0; ++it) {
        tile_type const tile = it->get();
        for (std::size_t k = 0; k < tile.total_size(); ++k)
          if (tile.data()[k].empty()) {
            absent = 1;
            break;
          }
      }
      arr.world().gop.max(absent);
      SEQUANT_ENFORCE(absent == 0,
                      "element-wise power with a non-positive exponent of a "
                      "nested array with an absent inner tile: its value "
                      "(inf or 1) is not representable");
    }
  }
  ElementwisePow const op{exponent};
  auto const elem = [op](numeric_type const& x) { return op(x); };
  auto const pow_tile = [elem](tile_type const& in) -> tile_type {
    if constexpr (TA::detail::is_tensor_of_tensor_v<tile_type>) {
      // an arena inner tile is a view that cannot allocate on its own, so
      // the outer tile is cloned (a fresh slab, absent inner tiles kept
      // absent) and powered in place
      tile_type out = in.clone();
      for (std::size_t k = 0; k < out.total_size(); ++k) {
        auto& inner = out.data()[k];
        auto* const x = inner.data();
        for (std::size_t e = 0; e < inner.size(); ++e) x[e] = elem(x[e]);
      }
      return out;
    } else {
      return in.unary(elem);
    }
  };
  if constexpr (TA::is_dense_v<typename ArrayT::policy_type>) {
    return TA::foreach (arr, [pow_tile](tile_type& out, tile_type const& in) {
      out = pow_tile(in);
    });
  } else {
    SEQUANT_ENFORCE(exponent > 0 || arr.shape().sparsity() == 0,
                    "element-wise power with a non-positive exponent of a "
                    "sparse array with zero tiles");
    return TA::foreach (
        arr, [pow_tile](tile_type& out, tile_type const& in) -> float {
          out = pow_tile(in);
          return out.norm();
        });
  }
}

/// \return \p arr expanded over the modes of \p result_annot that \p
///         operand_annot lacks (see Result::broadcast), or, for a null \p arr,
///         an array every element of which is \p scalar
/// \param world the World of the result
/// \param new_dims the TiledRange1 of each mode of \p result_annot absent from
///        \p operand_annot, in the result's mode order; a mode \p arr carries
///        keeps \p arr's TiledRange1
/// \note Each result tile is computed by a task that waits on the operand tile
///       it repeats (the result's tile index without the added modes), so no
///       fence is needed. For a sparse policy, a result tile is zero iff that
///       operand tile is: its norm is the operand's per-element norm spread
///       over the added modes, raised to the shape threshold if it would fall
///       below it.
template <typename ArrayT>
[[nodiscard]] ArrayT ta_broadcast(
    TA::World& world, ArrayT const* arr,
    typename ArrayT::numeric_type const& scalar,
    std::string const& operand_annot, std::string const& result_annot,
    container::svector<TA::TiledRange1> const& new_dims) {
  using tile_type = typename ArrayT::value_type;
  auto const pos = broadcast_operand_modes(outer_annot_labels(operand_annot),
                                           outer_annot_labels(result_annot));
  auto const rank = pos.size();
  std::size_t const operand_rank = static_cast<std::size_t>(
      std::count_if(pos.begin(), pos.end(), [](auto const& q) { return q; }));
  SEQUANT_ASSERT(arr || operand_rank == 0);
  SEQUANT_ASSERT(new_dims.size() == rank - operand_rank);

  std::vector<TA::TiledRange1> dims;
  dims.reserve(rank);
  for (std::size_t p = 0, k = 0; p < rank; ++p)
    dims.push_back(pos[p] ? arr->trange().dim(*pos[p]) : new_dims[k++]);
  TA::TiledRange const trange(dims.begin(), dims.end());

  // the operand tile a result tile repeats
  auto const operand_tile = [&pos, operand_rank](auto const& result_tile) {
    container::svector<std::size_t> out(operand_rank);
    for (std::size_t p = 0; p < pos.size(); ++p)
      if (pos[p]) out[*pos[p]] = result_tile[p];
    return out;
  };

  auto const make_result = [&]() -> ArrayT {
    using policy_type = typename ArrayT::policy_type;
    if constexpr (TA::is_dense_v<policy_type>) {
      return ArrayT(world, trange);
    } else {
      using shape_type = typename ArrayT::shape_type;
      using norm_type = typename shape_type::value_type;
      norm_type const threshold = shape_type::threshold();
      auto const norm_of = [&](TA::Range::index_type const& tile) -> norm_type {
        auto const volume = trange.make_tile_range(tile).volume();
        if (volume == 0) return 0;
        norm_type per_element;
        if (!arr) {
          if (scalar == typename ArrayT::numeric_type{0}) return 0;
          per_element = static_cast<norm_type>(std::abs(scalar) /
                                               std::sqrt(double(volume)));
        } else {
          auto const op_tile = operand_tile(tile);
          if (arr->is_zero(op_tile)) return 0;
          auto const op_volume =
              arr->trange().make_tile_range(op_tile).volume();
          // the per-element norm of op_tile repeated volume/op_volume times
          per_element = static_cast<norm_type>(
              arr->shape()[op_tile] /
              std::sqrt(double(volume) / double(op_volume)));
        }
        return std::max(per_element, threshold);
      };
      return ArrayT(world, trange,
                    shape_type(norm_of, trange, /*do_not_scale=*/true));
    }
  };
  ArrayT result = make_result();

  if (!arr) {
    result.init_tiles(
        [scalar](TA::Range const& r) { return tile_type(r, scalar); });
    return result;
  }
  auto const kernel = [pos](TA::Range const& r,
                            tile_type const& in) -> tile_type {
    tile_type out(r);
    auto const n = pos.size();
    container::svector<std::size_t> extents(n), out_strides(n), in_strides(n);
    for (std::size_t p = 0; p < n; ++p) {
      extents[p] = r.extent()[p];
      out_strides[p] = r.stride()[p];
      in_strides[p] = pos[p] ? in.range().stride()[*pos[p]] : 0;
    }
    broadcast_copy(out.data(), extents, out_strides, in.data(), in_strides);
    return out;
  };
  for (auto const ord : *result.pmap()) {
    if (result.is_zero(ord)) continue;
    auto const tile = trange.tiles_range().idx(ord);
    result.set(ord, world.taskq.add(kernel, trange.make_tile_range(ord),
                                    arr->find(operand_tile(tile))));
  }
  return result;
}

}  // namespace detail

/// TA::Tensor memory use logger
/// If TiledArray was configured with TA_TENSOR_MEM_PROFILE set this
/// prints the current use of memory by TA::Tensor objects in host memory space
/// to \p os .
/// \param world the world object to use for logging
/// \param label string to prepend to the profile
void log_ta_tensor_host_memory_use(madness::World& world,
                                   std::string_view label = "");

inline void log_ta_tensor_host_memory_use() {
#if defined(SEQUANT_EVAL_TRACE)
  log_ta_tensor_host_memory_use(TA::get_default_world(), "[TA]");
#endif
}

// defined below; declared here so the result classes' slice_mode() overrides
// can call it.
template <typename... Args>
[[nodiscard]] TA::DistArray<Args...> slice_array_over_mode(
    TA::DistArray<Args...> const& arr, std::size_t mode, std::size_t tile_lo,
    std::size_t tile_hi, std::optional<std::size_t> inner_rank_hint = {});

// defined below; declared here so the result classes' write_into_slice()
// overrides can call it. The scatter inverse of slice_array_over_mode().
template <typename... Args>
void write_array_into_mode(TA::DistArray<Args...>& dest,
                           TA::DistArray<Args...> const& block,
                           std::size_t mode, std::size_t tile_lo,
                           std::size_t tile_hi,
                           std::optional<std::size_t> inner_rank_hint = {});

/// Partition a TiledRange1 into contiguous, tile-aligned element-range batches,
/// each covering at most \p target_batch_size elements: whole tiles are
/// appended to a batch until the next tile would push it over the target, so \p
/// target_batch_size is an UPPER BOUND, not a goal. Tiles are not uniformly
/// sized, so batches are uneven; the last batch may be smaller, and any single
/// tile larger than the target forms its own batch (the one-tile floor -- the
/// only way a batch may exceed the target).
/// Element ranges `[lo, hi)` are in the TiledRange1's element coordinate system
/// (honoring a nonzero element lobound, e.g. a frozen-core offset). This is the
/// TA realization of Result::mode_batches(): the caller requests a target batch
/// size in *elements*, which we convert to whole-tile groups. Returns at least
/// one batch for a non-empty mode.
[[nodiscard]] inline container::svector<std::pair<std::size_t, std::size_t>>
mode_batches_of_trange1(TA::TiledRange1 const& tr1,
                        std::size_t target_batch_size) {
  container::svector<std::pair<std::size_t, std::size_t>> batches;
  auto const& er = tr1.elements_range();
  if (er.second <= er.first) return batches;  // empty mode
  std::size_t const target = std::max<std::size_t>(target_batch_size, 1);
  std::size_t grp_lo = er.first;
  std::size_t acc = 0;
  std::size_t const ntiles = tr1.tile_extent();
  for (std::size_t t = 0; t < ntiles; ++t) {
    auto const& tr = tr1.tile(t);
    std::size_t const tsz = tr.second - tr.first;
    // target_batch_size is an UPPER BOUND on the realized (whole-tile) batch:
    // if appending this tile to a non-empty batch would push it over the
    // target, close the batch at the previous tile boundary first. A batch thus
    // never exceeds the target, except via the one-tile floor (a lone tile
    // larger than the target still forms its own batch).
    if (acc > 0 && acc + tsz > target) {
      batches.emplace_back(grp_lo, tr.first);
      grp_lo = tr.first;
      acc = 0;
    }
    acc += tsz;
    if (t + 1 == ntiles) batches.emplace_back(grp_lo, tr.second);
  }
  return batches;
}

/// \brief The doublet shift of a Kramers-union mode tiled \p tr1: the offset
///        of its down half from its up half.
///
/// A space blocked [up half | down half] whose batch loops iterate doublet
/// blocks (BackendArrayOps::axis_doublet_shift, Result::slice_mode_doublet)
/// must be tiled in two congruent halves: an even number of tiles, the
/// extents of the tiles of the second half those of the first, in order.
/// Element p of the up half and element p + shift of the down half are then
/// partners, and every block of whole tiles of the up half has a partner
/// block of whole tiles of the same extents.
/// \return half the extent of \p tr1 if it is so tiled, else 0
[[nodiscard]] inline std::size_t doublet_shift_of_trange1(
    TA::TiledRange1 const& tr1) {
  auto const n = static_cast<std::size_t>(tr1.tile_extent());
  if (n == 0 || n % 2 != 0) return 0;
  auto const h = n / 2;
  for (std::size_t t = 0; t != h; ++t) {
    auto const& up = tr1.tile(t);
    auto const& dn = tr1.tile(t + h);
    if (up.second - up.first != dn.second - dn.first) return 0;
  }
  auto const& er = tr1.elements_range();
  return static_cast<std::size_t>(er.second - er.first) / 2;
}

/// \brief The batches of a loop over a doublet axis tiled \p tr1 (see
///        doublet_shift_of_trange1): a partition of its up half into blocks of
///        whole tiles, each of which the loop joins with its partner block of
///        the down half (Result::slice_mode_doublet).
///
/// \p target_batch_size counts elements of the whole space, as for any axis
/// (BackendArrayOps::axis_batches): a block of the up half holds at most
/// `target_batch_size / 2` elements, packed as mode_batches_of_trange1()
/// packs them (a single tile larger than that is a block of its own). The
/// ranges are in \p tr1's element coordinates.
/// \throw Exception if \p tr1 is not tiled in two congruent halves
[[nodiscard]] inline container::svector<std::pair<std::size_t, std::size_t>>
doublet_batches_of_trange1(TA::TiledRange1 const& tr1,
                           std::size_t target_batch_size) {
  if (doublet_shift_of_trange1(tr1) == 0) {
    std::ostringstream os;
    os << tr1;
    throw Exception("doublet_batches_of_trange1: the range " + os.str() +
                    " is not tiled in two congruent halves");
  }
  auto const h = static_cast<std::size_t>(tr1.tile_extent()) / 2;
  std::vector<std::size_t> bounds{static_cast<std::size_t>(tr1.tile(0).first)};
  for (std::size_t t = 0; t != h; ++t)
    bounds.push_back(static_cast<std::size_t>(tr1.tile(t).second));
  return mode_batches_of_trange1(TA::TiledRange1(bounds.begin(), bounds.end()),
                                 target_batch_size / 2);
}

/// \brief The on-disk form of a TiledArray result (see \c Result::on_disk ).
template <typename InMemoryResult, typename ArrayT>
class ResultOnDiskTA;

///
/// \brief Result for a tensor value of TA::DistArray type.
/// \tparam ArrayT TA::DistArray type. Tile type of ArrayT is regular tensor of
///                scalars (not a tensor of tensors)
///
namespace detail {

/// the element coordinate at which the ⇓ half of a Kramers-union mode begins:
/// the first element of the tile in the middle of the mode's tile range (a
/// union axis has an even tile count, the ⇑ tiles then the ⇓ tiles)
[[nodiscard]] inline std::int64_t kramers_half_boundary(
    TA::TiledRange1 const& dim) {
  auto const n = dim.tile_extent();
  SEQUANT_ASSERT(n % 2 == 0 && "a Kramers-union mode has an even tile count");
  return static_cast<std::int64_t>(dim.tile(n / 2).first);
}

/// Fills \p bounds, one element boundary per entry of \p modes, from the
/// tiling \p tr when the view's builder did not give them (the modes are a
/// full union axis of \p tr then). Given bounds are kept: they are coordinates
/// of the index space and stay valid on a slice, a relabel, or after the sign
/// moved onto another operand of that space.
inline void fill_signed_bounds(TA::TiledRange const& tr,
                               container::svector<std::size_t> const& modes,
                               container::svector<std::int64_t>& bounds) {
  if (bounds.size() == modes.size()) return;
  bounds.clear();
  for (auto const m : modes) {
    SEQUANT_ASSERT(m < tr.rank());
    bounds.push_back(kramers_half_boundary(tr.dim(m)));
  }
}

/// \return the tile at whose start the element \p elem lies, among the tiles
///         `[t_lo, t_hi)` of \p dim: the t with `dim.tile(t).first == elem`,
///         or t_hi if \p elem is the end of tile `t_hi - 1`; nullopt if
///         \p elem is no such tile boundary
[[nodiscard]] inline std::optional<std::size_t> tile_boundary_at(
    TA::TiledRange1 const& dim, std::size_t t_lo, std::size_t t_hi,
    std::size_t elem) {
  if (t_lo >= t_hi) return std::nullopt;
  auto const first = static_cast<std::size_t>(dim.tile(t_lo).first);
  auto const end = static_cast<std::size_t>(dim.tile(t_hi - 1).second);
  if (elem < first || elem > end) return std::nullopt;
  if (elem == end) return t_hi;
  auto const t = static_cast<std::size_t>(
      dim.element_to_tile(static_cast<TA::TiledRange1::index1_type>(elem)));
  if (static_cast<std::size_t>(dim.tile(t).first) != elem) return std::nullopt;
  return t;
}

/// \brief The tiles of the doublet block `[elem_lo, elem_hi)` +
///        `[elem_lo + shift, elem_hi + shift)` (Result::slice_mode_doublet)
///        of mode \p mode, tiled \p dim, among its tiles `[t_lo, t_hi)` (the
///        block a value already is along the mode, or all its tiles).
/// \return the tile ranges `{up_lo, up_hi, down_lo, down_hi}` of the up and
///         the down block
/// \throw Exception naming \p who, the mode and both ranges, unless the
///        block is not empty, its two ranges do not overlap, both lie within
///        the tiles `[t_lo, t_hi)` and on their boundaries, and they are
///        tiled congruently (the same tile extents, in order): a host may
///        hand in a union space whose halves are tiled differently
[[nodiscard]] inline std::array<std::size_t, 4> doublet_tiles(
    TA::TiledRange1 const& dim, std::size_t t_lo, std::size_t t_hi,
    std::size_t mode, std::size_t elem_lo, std::size_t elem_hi,
    std::size_t shift, std::string_view who) {
  auto const fail = [&](std::string const& why) {
    std::ostringstream os;
    os << who << ": the doublet block [" << elem_lo << ", " << elem_hi
       << ") + [" << elem_lo + shift << ", " << elem_hi + shift << ") of mode "
       << mode << " " << why;
    if (t_lo < t_hi)
      os << " (the mode: the elements [" << dim.tile(t_lo).first << ", "
         << dim.tile(t_hi - 1).second << ") in " << t_hi - t_lo << " tiles)";
    return Exception(os.str());
  };
  if (elem_lo >= elem_hi) throw fail("is empty");
  if (elem_hi - elem_lo > shift)
    throw fail("overlaps: each half is wider than the shift");
  if (t_lo >= t_hi ||
      elem_lo < static_cast<std::size_t>(dim.tile(t_lo).first) ||
      elem_hi + shift > static_cast<std::size_t>(dim.tile(t_hi - 1).second))
    throw fail("does not lie within the mode");
  auto const up_lo = tile_boundary_at(dim, t_lo, t_hi, elem_lo);
  auto const up_hi = tile_boundary_at(dim, t_lo, t_hi, elem_hi);
  auto const dn_lo = tile_boundary_at(dim, t_lo, t_hi, elem_lo + shift);
  auto const dn_hi = tile_boundary_at(dim, t_lo, t_hi, elem_hi + shift);
  if (!up_lo || !up_hi || !dn_lo || !dn_hi)
    throw fail("does not lie on tile boundaries");
  bool congruent = *up_hi - *up_lo == *dn_hi - *dn_lo;
  for (std::size_t k = 0; congruent && k != *up_hi - *up_lo; ++k) {
    auto const& u = dim.tile(*up_lo + k);
    auto const& d = dim.tile(*dn_lo + k);
    congruent = u.second - u.first == d.second - d.first;
  }
  if (!congruent) {
    std::ostringstream extents;
    std::array<std::pair<std::size_t, std::size_t>, 2> const blocks{
        std::pair{*up_lo, *up_hi}, std::pair{*dn_lo, *dn_hi}};
    for (std::size_t b = 0; b != 2; ++b) {
      extents << (b == 0 ? "{" : " and {");
      for (auto t = blocks[b].first; t != blocks[b].second; ++t)
        extents << (t == blocks[b].first ? "" : ", ")
                << dim.tile(t).second - dim.tile(t).first;
      extents << "}";
    }
    throw fail("is not tiled congruently: tiles of the extents " +
               extents.str());
  }
  return {*up_lo, *up_hi, *dn_lo, *dn_hi};
}

/// doublet_tiles() of the mode \p mode of a value laid out \p tr, over all
/// the mode's tiles
/// \throw Exception if \p tr has no mode \p mode, or from doublet_tiles()
[[nodiscard]] inline std::array<std::size_t, 4> doublet_tiles_of_mode(
    TA::TiledRange const& tr, std::size_t mode, std::size_t elem_lo,
    std::size_t elem_hi, std::size_t shift, std::string_view who) {
  if (mode >= tr.rank())
    throw Exception(std::string(who) + ": no mode " + std::to_string(mode) +
                    " in a value of rank " + std::to_string(tr.rank()));
  return doublet_tiles(tr.dim(mode), 0, tr.dim(mode).tile_extent(), mode,
                       elem_lo, elem_hi, shift, who);
}

/// \return the layout of the doublet block over the tiles \p t
///         (doublet_tiles) of mode \p mode of a value laid out \p tr, as
///         Result::slice_mode_doublet makes it: along the mode the up block's
///         tiles at their element coordinates, the down block's following on
///         from the end of the up block; every other mode as in \p tr
[[nodiscard]] inline TA::TiledRange doublet_trange(
    TA::TiledRange const& tr, std::size_t mode,
    std::array<std::size_t, 4> const& t) {
  std::vector<TA::TiledRange1> dims;
  dims.reserve(tr.rank());
  for (std::size_t m = 0; m != tr.rank(); ++m) {
    auto const& d = tr.dim(m);
    if (m != mode) {
      dims.push_back(d);
      continue;
    }
    std::vector<std::int64_t> b{static_cast<std::int64_t>(d.tile(t[0]).first)};
    for (auto u = t[0]; u != t[1]; ++u) b.push_back(d.tile(u).second);
    for (auto u = t[2]; u != t[3]; ++u)
      b.push_back(b.back() + (d.tile(u).second - d.tile(u).first));
    dims.emplace_back(b.begin(), b.end());
  }
  return TA::TiledRange(dims.begin(), dims.end());
}

/// \throw Exception naming \p who unless \p block, the layout of a block to
///        be written into a value laid out \p tr, is that of the doublet
///        block `[lo, hi)` + `[lo + shift, hi + shift)` of its mode \p mode,
///        whose tiles are \p t (doublet_trange)
inline void check_doublet_layout(TA::TiledRange const& block,
                                 TA::TiledRange const& tr, std::size_t mode,
                                 std::array<std::size_t, 4> const& t,
                                 std::size_t lo, std::size_t hi,
                                 std::size_t shift, std::string_view who) {
  if (block == doublet_trange(tr, mode, t)) return;
  std::ostringstream os;
  os << who << ": the block, laid out " << block
     << ", is not the doublet block [" << lo << ", " << hi << ") + ["
     << lo + shift << ", " << hi + shift << ") of mode " << mode
     << " of a value laid out " << tr;
  throw Exception(os.str());
}

/// \return the tile bounds of the block of a value laid out \p tr that is its
///         tiles `[t_lo, t_hi)` along mode \p mode and all its tiles along
///         every other mode
[[nodiscard]] inline std::pair<container::svector<std::size_t>,
                               container::svector<std::size_t>>
tile_block(TA::TiledRange const& tr, std::size_t mode, std::size_t t_lo,
           std::size_t t_hi) {
  container::svector<std::size_t> lo(tr.rank(), 0), hi(tr.rank());
  for (std::size_t m = 0; m != tr.rank(); ++m) hi[m] = tr.dim(m).tile_extent();
  lo[mode] = t_lo;
  hi[mode] = t_hi;
  return {std::move(lo), std::move(hi)};
}

/// \brief The process map of the block of \p parent's tiles between the tile
///        bounds \p lo and \p hi under which every tile of the block is owned
///        by the rank that owns its source tile in \p parent.
///
/// For reading a block of an array on disk, or of lazy tiles, into an array
/// of its own (the map is given to the block expression with set_pmap()):
/// each tile is then read, or evaluated, where it is kept and stays there.
/// Without it the new array gets the default map for its tiles, and a tile
/// read on one rank is in general sent to another. With placement by key
/// in effect (keyed_placement_in_effect()) the block of a \p parent kept
/// on a KeyedPmap is kept on one as well, of its own modes, if that map gives
/// every tile the key and the owner of its source tile (keyed_alias_pmap()).
/// \return the map; null if the block cannot follow \p parent, whose map is
///         replicated (each tile of the block must have one owner) or belongs
///         to another World than the one a new array is made in. The block is
///         then to be read without a map of its own.
template <typename ArrayT>
[[nodiscard]] std::shared_ptr<TA::Pmap const> block_source_pmap(
    ArrayT const& parent, container::svector<std::size_t> const& lo,
    container::svector<std::size_t> const& hi) {
  auto& world = parent.world();
  auto const& parent_pmap = parent.pmap();
  if (parent_pmap->is_replicated() || &world != &TA::get_default_world())
    return nullptr;
  auto const rank = parent.trange().rank();
  SEQUANT_ASSERT(lo.size() == rank && hi.size() == rank);
  container::svector<std::size_t> extents(rank);
  TA::Range::index_type lobound(rank);
  for (std::size_t m = 0; m != rank; ++m) {
    extents[m] = hi[m] - lo[m];
    lobound[m] = static_cast<TA::Range::index1_type>(lo[m]);
  }
  if (keyed_placement_in_effect() && is_keyed(parent)) {
    auto const tr = logical_trange(parent.trange(), {}, lo, hi);
    auto const& tiles = tr.tiles_range();
    auto const& parent_tiles = parent.trange().tiles_range();
    std::array<std::shared_ptr<TA::Pmap const>, 1> const src{parent_pmap};
    auto const source = [&](std::size_t ord) {
      auto idx = tiles.idx(ord);
      for (std::size_t m = 0; m != rank; ++m) idx[m] += lobound[m];
      return std::pair{std::size_t{0},
                       static_cast<std::size_t>(parent_tiles.ordinal(idx))};
    };
    if (auto keyed = keyed_alias_pmap(world, tr, src, source)) return keyed;
  }
  return std::make_shared<TA::detail::BlockPmap const>(
      world, parent_pmap, parent.trange().tiles_range(), TA::Range(extents),
      std::move(lobound), TA::Permutation{});
}

/// The tiles an alias array takes from its source arrays (alias_tiles).
struct TileAlias {
  /// per mode: the tile index of the source along that mode of every tile
  /// of the alias along it, in order
  container::svector<container::svector<std::size_t>> tiles;
  /// per mode: the element coordinate at which the alias's tiles along it
  /// begin, each following the previous one
  container::svector<std::int64_t> starts;
  /// the mode along which the alias joins the tiles of two sources
  std::size_t join = 0;
  /// per tile of the alias along \c join: its source, 0 or 1; empty: every
  /// tile is the first source's
  container::svector<std::size_t> source;
};

/// \brief An array whose tiles are tiles of \p srcs, shared rather than
///        copied: the tile at tile index `t` is the tile of source `k` at the
///        tile index `s`, `s[m] = map.tiles[m][t[m]]`, `k` the source of
///        `t[map.join]` (see TileAlias), re-based onto the alias's tiling.
///
/// Along mode m the alias's tiles have the extents of their source tiles, in
/// order, from `map.starts[m]` on; its shape takes the source tiles' norms.
/// Every tile lives on the rank that holds its source tile (a
/// TA::detail::UserPmap, or a KeyedPmap of the alias's own modes when the
/// sources are kept by key and the keys agree: keyed_alias_pmap()), so
/// building the alias moves no data and allocates
/// nothing but tile handles: a tile is a shallow copy of its source tile (a
/// TiledArray tile shares its data when copied) with its range shifted, made
/// by a local task once the source tile is ready. The alias and its sources
/// share tiles: neither may be written to while the other is read, which the
/// backend's views guarantee (a view is materialized into an array of its own
/// before it is written to). Along every mode but \c map.join the two sources
/// are tiled alike.
/// \param pmap the process map of the alias, if the caller knows one that owns
///        every tile where its source tile is; null: made as described above
template <typename ArrayT>
[[nodiscard]] ArrayT alias_tiles(std::array<ArrayT const*, 2> const& srcs,
                                 TileAlias map,
                                 std::shared_ptr<TA::Pmap const> pmap = {}) {
  using value_type = typename ArrayT::value_type;
  using shape_type = typename ArrayT::shape_type;
  using index1_type = typename TA::Range::index1_type;
  SEQUANT_ASSERT(srcs[0] != nullptr);
  auto& world = srcs[0]->world();
  std::size_t const rank = srcs[0]->trange().rank();
  SEQUANT_ASSERT(map.tiles.size() == rank && map.starts.size() == rank);
  SEQUANT_ASSERT(map.source.empty() || srcs[1] != nullptr);
  // the tiling: the source tiles' extents along every mode
  std::vector<TA::TiledRange1> dims;
  dims.reserve(rank);
  for (std::size_t m = 0; m != rank; ++m) {
    std::vector<std::int64_t> b{map.starts[m]};
    for (std::size_t t = 0; t != map.tiles[m].size(); ++t) {
      std::size_t const k =
          m == map.join && !map.source.empty() ? map.source[t] : 0;
      auto const& r = srcs[k]->trange().dim(m).tile(map.tiles[m][t]);
      b.push_back(b.back() + (r.second - r.first));
    }
    dims.emplace_back(b.begin(), b.end());
  }
  TA::TiledRange const tr(dims.begin(), dims.end());
  // copies, not references: the process map below outlives this call
  TA::Range const tiles = tr.tiles_range();
  std::array<TA::Range, 2> src_tiles;
  std::array<std::shared_ptr<TA::Pmap const>, 2> src_pmaps;
  for (std::size_t k = 0; k != 2; ++k)
    if (srcs[k]) {
      src_tiles[k] = srcs[k]->trange().tiles_range();
      src_pmaps[k] = srcs[k]->pmap();
    }
  auto const amap = std::make_shared<TileAlias const>(std::move(map));
  // the source and the source tile ordinal of the alias's tile ord
  auto const locate = [amap, tiles, src_tiles](std::size_t ord) {
    auto idx = tiles.idx(ord);
    auto const& mp = *amap;
    std::size_t const k =
        mp.source.empty() ? 0
                          : mp.source[static_cast<std::size_t>(idx[mp.join])];
    for (std::size_t m = 0; m != idx.size(); ++m)
      idx[m] = static_cast<index1_type>(
          mp.tiles[m][static_cast<std::size_t>(idx[m])]);
    return std::pair{k, static_cast<std::size_t>(src_tiles[k].ordinal(idx))};
  };
  shape_type shape;
  if constexpr (!shape_type::is_dense()) {
    TA::Tensor<typename shape_type::value_type> norms(tiles, 0);
    for (std::size_t ord = 0; ord != tiles.volume(); ++ord) {
      auto const [k, so] = locate(ord);
      norms.data()[ord] = srcs[k]->shape().data().data()[so];
    }
    // the norms are the sources' stored (already scaled) values
    shape = shape_type(norms, tr, /*do_not_scale=*/true);
  }
  // every tile lives where its source tile lives: on a map of the alias's own
  // modes keyed as the sources are, if they are kept by key and the keys
  // agree (keyed_alias_pmap()), else on a map that asks the sources' maps
  if (!pmap) pmap = keyed_alias_pmap(world, tr, src_pmaps, locate);
  if (!pmap) {
    auto const owner = [src_pmaps, locate](std::size_t ord) {
      auto const [k, so] = locate(ord);
      return src_pmaps[k]->owner(so);
    };
    std::size_t n_local = 0;
    for (std::size_t ord = 0; ord != tiles.volume(); ++ord)
      if (owner(ord) == static_cast<std::size_t>(world.rank())) ++n_local;
    pmap = std::make_shared<TA::detail::UserPmap>(world, tiles.volume(),
                                                  n_local, owner);
  }
  ArrayT dst(world, tr, shape, pmap);
  for (auto it = pmap->begin(); it != pmap->end(); ++it) {
    auto const ord = *it;
    if (dst.is_zero(ord)) continue;
    auto const [k, so] = locate(ord);
    SEQUANT_ASSERT(!srcs[k]->is_zero(so) && srcs[k]->is_local(so));
    auto const range = tr.make_tile_range(ord);
    // the source tile's future is local: the task only re-bases a handle
    dst.set(ord, world.taskq.add(
                     [range](value_type const& src) -> value_type {
                       value_type out = src;  // shallow: shares the data
                       typename TA::Range::index_type shift(range.rank());
                       for (std::size_t d = 0; d != range.rank(); ++d)
                         shift[d] =
                             static_cast<index1_type>(range.lobound(d)) -
                             static_cast<index1_type>(out.range().lobound(d));
                       out.shift_to(shift);
                       return out;
                     },
                     srcs[k]->find(so)));
  }
  return dst;
}

/// \brief The doublet block of the tiles \p t (doublet_tiles) of mode
///        \p mode of \p src, an array on disk or of lazy tiles, in memory:
///        the up and the down block each read as a block of \p src (only
///        their tiles are read or evaluated), joined into one array without
///        a copy (alias_tiles), the down block's tiles following the up
///        block's (the layout doublet_trange gives).
///
/// The reads release what the reads before them left behind
/// (release_earlier_reads). Every tile of the result lives on the rank that
/// holds its source tile in \p src (block_source_pmap). With placement by key
/// in effect (keyed_placement_in_effect()) the result of reading a \p src
/// kept on a KeyedPmap is kept on one, of the doublet block's modes, if the
/// keys agree (keyed_alias_pmap()): asked of the block as a whole, whose
/// layout the rule for the coordinates of the tiles knows, not of its halves.
/// \param annot an annotation of \p src's modes (nested for a tensor of
///        tensors)
template <typename ArrayT, typename SourceT>
[[nodiscard]] ArrayT read_doublet(SourceT const& src, std::string const& annot,
                                  std::size_t mode,
                                  std::array<std::size_t, 4> const& t) {
  auto const& tr = src.trange();
  std::array<ArrayT, 2> half;
  for (std::size_t h = 0; h != 2; ++h) {
    auto const [lo, hi] = tile_block(tr, mode, t[2 * h], t[2 * h + 1]);
    auto block = src(annot).block(lo, hi, TA::preserve_lobound);
    if (auto const pmap = block_source_pmap(src, lo, hi)) block.set_pmap(pmap);
    half[h](annot) = block;
  }
  ::sequant::detail::release_earlier_reads(half[1]);
  TileAlias map;
  map.tiles.resize(tr.rank());
  map.starts.resize(tr.rank());
  map.join = mode;
  for (std::size_t m = 0; m != tr.rank(); ++m) {
    auto const& d = half[0].trange().dim(m);
    map.starts[m] = static_cast<std::int64_t>(d.tile(0).first);
    for (std::size_t u = 0; u != static_cast<std::size_t>(d.tile_extent()); ++u)
      map.tiles[m].push_back(u);
  }
  auto const up = map.tiles[mode];
  auto const n = up.size();
  map.tiles[mode].insert(map.tiles[mode].end(), up.begin(), up.end());
  map.source.assign(2 * n, 0);
  std::fill(map.source.begin() + n, map.source.end(), std::size_t{1});
  std::shared_ptr<TA::Pmap const> pmap;
  if (keyed_placement_in_effect() && is_keyed(src) &&
      &src.world() == &TA::get_default_world()) {
    auto const joined = doublet_trange(tr, mode, t);
    auto const& tiles = joined.tiles_range();
    std::array<std::shared_ptr<TA::Pmap const>, 1> const src_pmap{src.pmap()};
    pmap =
        keyed_alias_pmap(src.world(), joined, src_pmap, [&](std::size_t ord) {
          auto idx = tiles.idx(ord);
          auto const x = static_cast<std::size_t>(idx[mode]);
          idx[mode] = static_cast<TA::Range::index1_type>(
              x < n ? t[0] + x : t[2] + (x - n));
          return std::pair{std::size_t{0}, static_cast<std::size_t>(
                                               tr.tiles_range().ordinal(idx))};
        });
  }
  return alias_tiles<ArrayT>({&half[0], &half[1]}, std::move(map),
                             std::move(pmap));
}

/// A copy of @p arr with a pending transform applied: @p factor times (the
/// elementwise conjugate when @p conj of) every tile, and the factor -1 on
/// every tile whose element lobound along mode @p modes[k] is at or past
/// @p bounds[k] -- the ⇓ half of a Kramers-union axis, the sign of the
/// time-reversal flip (see ArrayView::signed_halves). Tile by
/// tile, same tiling, shape and process map (the transform leaves every tile
/// norm unchanged); always a deep copy, never a tile shared with @p arr. The
/// copy's tiles are futures of local tasks: no fence is needed.
template <typename ArrayT>
ArrayT signed_copy(ArrayT const& arr, typename ArrayT::numeric_type factor,
                   bool conj, container::svector<std::size_t> const& modes,
                   container::svector<std::int64_t> const& bounds) {
  using value_type = typename ArrayT::value_type;
  using numeric_type = typename ArrayT::numeric_type;
  SEQUANT_ASSERT(modes.size() == bounds.size());
  auto& world = arr.world();
  auto const& tr = arr.trange();
  auto const& tiles = tr.tiles_range();
  for ([[maybe_unused]] auto const m : modes) SEQUANT_ASSERT(m < tr.rank());
  ArrayT dst(world, tr, arr.shape(), arr.pmap());
  for (auto it = dst.pmap()->begin(); it != dst.pmap()->end(); ++it) {
    auto const ord = *it;
    if (dst.is_zero(ord)) continue;
    auto const idx = tiles.idx(ord);
    numeric_type f = factor;
    for (std::size_t k = 0; k < modes.size(); ++k)
      if (static_cast<std::int64_t>(
              tr.dim(modes[k]).tile(idx[modes[k]]).first) >= bounds[k])
        f = -f;
    dst.set(ord, world.taskq.add(
                     [f, conj](value_type const& src) -> value_type {
                       if constexpr (TA::detail::is_complex_v<numeric_type>)
                         if (conj) return src.conj(f);
                       return src.scale(f);
                     },
                     arr.find(ord)));
  }
  return dst;
}

/// The half maps \p maps (one per mode of \p cell, identity allowed) applied
/// to \p cell IN PLACE: the element at coordinate x takes ±the element at its
/// source coordinate, mode by mode. Every mode a map swaps has an even
/// extent [⇑ | ⇓]. A signed permutation of halves pairs every element with
/// its source (an involution), so the elements are exchanged pairwise and no
/// second buffer is needed.
template <typename Cell>
void apply_half_maps(Cell& cell, container::svector<HalfMap> const& maps) {
  auto const& r = cell.range();
  std::size_t const rank = r.rank();
  SEQUANT_ASSERT(maps.size() == rank &&
                 "apply_half_maps: one half map per mode of the cell");
  container::svector<std::size_t> ext(rank), stride(rank);
  for (std::size_t m = 0; m != rank; ++m) {
    ext[m] = r.extent(m);
    if (!maps[m].identity() && ext[m] % 2 != 0)
      throw Exception(
          "apply_half_maps: a Kramers-union mode of a cell has an odd extent");
  }
  for (std::size_t m = rank, st = 1; m-- != 0;) {
    stride[m] = st;
    st *= ext[m];
  }
  // the source of the element at ordinal o, and its sign
  auto const source = [&](std::size_t o) {
    std::size_t from = 0;
    int sgn = 1;
    for (std::size_t m = 0; m != rank; ++m) {
      std::size_t x = (o / stride[m]) % ext[m];
      auto const& mp = maps[m];
      std::size_t const h = ext[m] / 2;
      if (x < h) {
        if (mp.a != 0)
          sgn *= mp.a;
        else {
          sgn *= mp.b;
          x += h;
        }
      } else {
        if (mp.d != 0)
          sgn *= mp.d;
        else {
          sgn *= mp.c;
          x -= h;
        }
      }
      from += x * stride[m];
    }
    return std::pair{from, sgn};
  };
  auto* data = cell.data();
  std::size_t const n = cell.size();
  for (std::size_t o = 0; o != n; ++o) {
    auto const [p, so] = source(o);
    if (p < o) continue;  // exchanged with o when p was visited
    if (p == o) {
      if (so < 0) data[o] = -data[o];
      continue;
    }
    auto const sp = source(p).second;
    auto const tmp = data[o];
    data[o] = so < 0 ? -data[p] : data[p];
    data[p] = sp < 0 ? -tmp : tmp;
  }
}

/// whether the tile of \p arr at tile index \p idx lies in the ⇓ half of an
/// odd number of the modes \p modes (boundaries \p bounds, see signed_copy)
template <typename ArrayT, typename Idx>
[[nodiscard]] bool negated_tile(
    ArrayT const& arr, Idx const& idx,
    container::svector<std::size_t> const& modes,
    container::svector<std::int64_t> const& bounds) {
  auto const& tr = arr.trange();
  bool negate = false;
  for (std::size_t k = 0; k < modes.size(); ++k)
    if (static_cast<std::int64_t>(tr.dim(modes[k]).tile(idx[modes[k]]).first) >=
        bounds[k])
      negate = !negate;
  return negate;
}

/// \p tile changed IN PLACE: negated if \p negate, and, for a nested tile,
/// the half maps \p inner (one per inner mode, see apply_half_maps) applied
/// to every cell. A tile's data are shared by its shallow copies.
template <typename Tile>
void change_tile(Tile& tile, bool negate,
                 container::svector<HalfMap> const& inner) {
  if constexpr (TA::detail::is_tensor_of_tensor_v<Tile>) {
    for (std::size_t c = 0; c != tile.range().volume(); ++c) {
      auto& cell = tile.data()[c];
      if (cell.empty()) continue;
      if (any_half_map(inner)) apply_half_maps(cell, inner);
      if (negate)
        for (std::size_t e = 0; e != cell.size(); ++e)
          cell.data()[e] = -cell.data()[e];
    }
  } else {
    SEQUANT_ASSERT(inner.empty() && "a flat array has no inner modes");
    if (negate)
      for (std::size_t e = 0; e != tile.size(); ++e)
        tile.data()[e] = -tile.data()[e];
  }
}

/// Applies to the freshly built array \p arr IN PLACE, tile by tile: the
/// factor -1 on every tile whose element lobound along mode \p modes[k] is at
/// or past \p bounds[k] (the ⇓ half of a Kramers-union axis, see
/// signed_copy), and, for a nested array, the half maps \p inner (one per
/// inner mode, see apply_half_maps) to every cell. The tiles keep their
/// norms. \p arr's tiles must be its own (a product's result): a tile shared
/// with another array would be changed there too. Collective; fences.
template <typename ArrayT>
void apply_in_place(ArrayT& arr, container::svector<std::size_t> const& modes,
                    container::svector<std::int64_t> const& bounds,
                    container::svector<HalfMap> const& inner) {
  using value_type = typename ArrayT::value_type;
  SEQUANT_ASSERT(modes.size() == bounds.size());
  if (modes.empty() && !any_half_map(inner)) return;
  auto& world = arr.world();
  auto const& tiles = arr.trange().tiles_range();
  for (auto it = arr.pmap()->begin(); it != arr.pmap()->end(); ++it) {
    auto const ord = *it;
    if (arr.is_zero(ord)) continue;
    bool const negate = negated_tile(arr, tiles.idx(ord), modes, bounds);
    // a task holds a shallow copy of the tile: its data are the array's
    world.taskq.add(
        [negate, inner](value_type tile) { change_tile(tile, negate, inner); },
        arr.find(ord));
  }
  world.gop.fence();
}

/// \p arr, an array just made whose tiles nothing else shares (the result of
/// a TiledArray assignment, which never shares an operand's tile), with the
/// half-signs and the half maps of apply_in_place: a new handle over the same
/// tiles, each changed in place by a task once it is computed. No copy and no
/// fence; \p arr itself must not be read again.
template <typename ArrayT>
[[nodiscard]] ArrayT changed_in_place(
    ArrayT const& arr, container::svector<std::size_t> const& modes,
    container::svector<std::int64_t> const& bounds,
    container::svector<HalfMap> const& inner) {
  using value_type = typename ArrayT::value_type;
  SEQUANT_ASSERT(modes.size() == bounds.size());
  if (modes.empty() && !any_half_map(inner)) return arr;
  auto& world = arr.world();
  auto const& tiles = arr.trange().tiles_range();
  ArrayT dst(world, arr.trange(), arr.shape(), arr.pmap());
  for (auto it = dst.pmap()->begin(); it != dst.pmap()->end(); ++it) {
    auto const ord = *it;
    if (dst.is_zero(ord)) continue;
    bool const negate = negated_tile(arr, tiles.idx(ord), modes, bounds);
    dst.set(ord, world.taskq.add(
                     [negate, inner](value_type tile) -> value_type {
                       change_tile(tile, negate, inner);
                       return tile;
                     },
                     arr.find(ord)));
  }
  return dst;
}

/// `result(annot) = expr`, the result's shape \p *shape imposed on the
/// expression if given (TiledArray's set_shape: the result computed and
/// stored only over it), for a result whose expressions take that shape
template <typename ArrayT, typename E, typename Shape>
void assign_product(ArrayT& result, std::string const& annot, E&& expr,
                    Shape const* shape) {
  if constexpr (requires { expr.set_shape(*shape); }) {
    if (shape) {
      result(annot) = expr.set_shape(*shape);
      return;
    }
  }
  result(annot) = expr;
}

/// assign_product() of the product \p expr computed and left on the maps
/// \p place (place_product_by_key()): in the layout of the result, or, where
/// \p place names another one to compute it in, in that one, the result then
/// laid out from it, every tile on the rank that computed it
template <typename ArrayT, typename E, typename Shape>
void assign_placed_product(ArrayT& result, std::string const& annot, E&& expr,
                           Shape const* shape,
                           KeyedProductPlacement const& place) {
  if (!place.computed_pmap) {
    assign_product(result, annot,
                   place_product_by_key(std::forward<E>(expr), place), shape);
    return;
  }
  auto const semi = annot.find(';');
  auto const computed =
      place.computed_outer +
      (semi == std::string::npos ? std::string{} : annot.substr(semi));
  std::optional<Shape> computed_shape;
  if (shape) {
    auto const to = outer_annot_labels(computed);
    std::vector<unsigned int> perm;
    for (auto const& lbl : outer_annot_labels(annot))
      perm.push_back(static_cast<unsigned int>(find_position(to, lbl).value()));
    computed_shape = shape->perm(TA::Permutation(perm.begin(), perm.end()));
  }
  KeyedProductPlacement there;
  there.result_pmap = place.computed_pmap;
  ArrayT tmp;
  assign_product(tmp, computed,
                 place_product_by_key(std::forward<E>(expr), there),
                 computed_shape ? &*computed_shape : nullptr);
  ::sequant::detail::drain_lazy_cleanup(tmp);
  auto t = tmp(computed);
  assign_on(result, annot, t, place.result_pmap);
}

/// A copy of the nested array \p arr with a pending transform applied: as
/// signed_copy, and the half maps \p inner (one per inner mode) applied to
/// every cell of the copy. Tile by tile; a deep copy.
template <typename ArrayT>
ArrayT mapped_copy(ArrayT const& arr, typename ArrayT::numeric_type factor,
                   bool conj, container::svector<std::size_t> const& modes,
                   container::svector<std::int64_t> const& bounds,
                   container::svector<HalfMap> const& inner) {
  using value_type = typename ArrayT::value_type;
  using numeric_type = typename ArrayT::numeric_type;
  static_assert(TA::detail::is_tensor_of_tensor_v<value_type>);
  SEQUANT_ASSERT(modes.size() == bounds.size());
  auto& world = arr.world();
  auto const& tr = arr.trange();
  auto const& tiles = tr.tiles_range();
  ArrayT dst(world, tr, arr.shape(), arr.pmap());
  for (auto it = dst.pmap()->begin(); it != dst.pmap()->end(); ++it) {
    auto const ord = *it;
    if (dst.is_zero(ord)) continue;
    auto const idx = tiles.idx(ord);
    numeric_type f = factor;
    for (std::size_t k = 0; k < modes.size(); ++k)
      if (static_cast<std::int64_t>(
              tr.dim(modes[k]).tile(idx[modes[k]]).first) >= bounds[k])
        f = -f;
    dst.set(ord, world.taskq.add(
                     [f, conj, inner](value_type const& src) -> value_type {
                       value_type out = [&] {
                         if constexpr (TA::detail::is_complex_v<numeric_type>)
                           if (conj) return src.conj(f);
                         return src.scale(f);
                       }();
                       if (any_half_map(inner))
                         for (std::size_t c = 0; c != out.range().volume(); ++c)
                           if (!out.data()[c].empty())
                             apply_half_maps(out.data()[c], inner);
                       return out;
                     },
                     arr.find(ord)));
  }
  return dst;
}

/// the stored mode that holds logical mode \p logical under \p perm (stored
/// mode s holds logical mode perm[s]; empty = identity)
[[nodiscard]] inline std::size_t stored_mode_of(
    container::svector<std::size_t> const& perm, std::size_t logical) {
  if (perm.empty()) return logical;
  for (std::size_t s = 0; s < perm.size(); ++s)
    if (perm[s] == logical) return s;
  SEQUANT_ASSERT(false && "stored_mode_of: no such logical mode");
  return logical;
}

/// splits a comma-separated label list (spaces ignored)
[[nodiscard]] inline container::svector<std::string> split_labels(
    std::string const& s) {
  container::svector<std::string> out;
  std::string cur;
  for (char c : s) {
    if (c == ',') {
      out.push_back(cur);
      cur.clear();
    } else if (c != ' ')
      cur += c;
  }
  if (!cur.empty() || !s.empty()) out.push_back(cur);
  return out;
}

[[nodiscard]] inline std::string join_labels(
    container::svector<std::string> const& toks) {
  std::string out;
  for (std::size_t i = 0; i < toks.size(); ++i) {
    if (i) out += ',';
    out += toks[i];
  }
  return out;
}

/// \p toks (logical order) reordered to the stored order under \p perm; a
/// list whose length is not \p perm's (the synthetic single inner label of a
/// zero nested array) is left as it is
inline void to_stored_order(container::svector<std::string>& toks,
                            container::svector<std::size_t> const& perm) {
  if (perm.empty() || toks.size() != perm.size()) return;
  container::svector<std::string> stored(toks.size());
  for (std::size_t s = 0; s < toks.size(); ++s) stored[s] = toks[perm[s]];
  toks = std::move(stored);
}

/// the annotation of the STORED array for the flat logical annotation
/// \p annot of a view relabeled by \p perm
[[nodiscard]] inline std::string stored_annot(
    std::string const& annot, container::svector<std::size_t> const& perm) {
  if (perm.empty()) return annot;
  auto toks = split_labels(annot);
  to_stored_order(toks, perm);
  return join_labels(toks);
}

/// the annotation of the STORED array for the nested logical annotation
/// \p annot (`outer;inner`) of a view relabeled by \p operm (outer) and
/// \p iperm (inner)
[[nodiscard]] inline std::string stored_annot_nested(
    std::string const& annot, container::svector<std::size_t> const& operm,
    container::svector<std::size_t> const& iperm) {
  auto const semi = annot.find(';');
  if (semi == std::string::npos) return stored_annot(annot, operm);
  auto outer = split_labels(annot.substr(0, semi));
  auto inner = split_labels(annot.substr(semi + 1));
  to_stored_order(outer, operm);
  to_stored_order(inner, iperm);
  return join_labels(outer) + ";" + join_labels(inner);
}

/// the TiledRange a view stands for: \p stored's dims cut to the view's tile
/// block (every mode keeps its element coordinates, as TA's
/// `preserve_lobound` block does) and reordered to the view's logical modes
[[nodiscard]] inline TA::TiledRange logical_trange(
    TA::TiledRange const& stored, container::svector<std::size_t> const& perm,
    container::svector<std::size_t> const& blk_lo,
    container::svector<std::size_t> const& blk_hi) {
  auto const rank = stored.rank();
  std::vector<TA::TiledRange1> dims;
  dims.reserve(rank);
  for (std::size_t m = 0; m < rank; ++m) {
    auto const s = stored_mode_of(perm, m);
    auto const& dim = stored.dim(s);
    if (blk_lo.empty()) {
      dims.push_back(dim);
      continue;
    }
    std::vector<std::size_t> bounds{
        static_cast<std::size_t>(dim.tile(blk_lo[s]).first)};
    for (std::size_t t = blk_lo[s]; t < blk_hi[s]; ++t)
      bounds.push_back(static_cast<std::size_t>(dim.tile(t).second));
    dims.emplace_back(bounds.begin(), bounds.end());
  }
  return TA::TiledRange(dims.begin(), dims.end());
}

/// \return whether the matrix \p arr is a Kronecker delta: ones where the
///         element coordinates of its two modes are equal, zeros elsewhere.
///         Collective.
template <typename ArrayT>
[[nodiscard]] bool is_kronecker_delta(ArrayT const& arr) {
  using numeric_type = typename ArrayT::numeric_type;
  // the elements that differ from those of a delta, and the ones found on
  // the diagonal: a tile that the array does not hold is zero
  std::array<std::size_t, 2> count{0, 0};
  for (auto const ord : *arr.pmap()) {
    if (arr.is_zero(ord)) continue;
    auto const tile = arr.find(ord).get();
    auto const& range = tile.range();
    std::size_t k = 0;
    for (auto i = range.lobound(0); i != range.upbound(0); ++i)
      for (auto j = range.lobound(1); j != range.upbound(1); ++j, ++k) {
        auto const value = tile.data()[k];
        if (value != numeric_type(i == j ? 1 : 0)) ++count[0];
        if (i == j) ++count[1];
      }
  }
  // every rank holds all tiles of a replicated array
  if (!arr.pmap()->is_replicated()) arr.world().gop.sum(count.data(), 2);
  auto const& rows = arr.trange().dim(0).elements_range();
  auto const& cols = arr.trange().dim(1).elements_range();
  auto const lo = std::max(rows.first, cols.first);
  auto const hi = std::min(rows.second, cols.second);
  return count[0] == 0 &&
         count[1] == static_cast<std::size_t>(hi > lo ? hi - lo : 0);
}

/// \return is_kronecker_delta(\p arr), whose elements are read once for each
///         array: what was found is kept until the array is destroyed, for
///         every handle to it, so the tiles of an array that has been asked
///         about must not be written to in place. Collective where the
///         elements are read, which is on every rank or on none; for the
///         driver thread.
template <typename ArrayT>
[[nodiscard]] bool is_kronecker_delta_once(ArrayT const& arr) {
  using impl_type = typename ArrayT::impl_type;
  struct Found {
    std::weak_ptr<const impl_type> array;
    bool is_delta;
  };
  static std::map<const impl_type*, Found> found;
  auto const key = arr.pimpl().get();
  if (auto const it = found.find(key);
      it != found.end() && !it->second.array.expired())
    return it->second.is_delta;
  // the arrays that are no more, one of which may have had this address
  std::erase_if(found,
                [](auto const& entry) { return entry.second.array.expired(); });
  auto const is_delta = is_kronecker_delta(arr);
  found.emplace(key, Found{arr.weak_pimpl(), is_delta});
  return is_delta;
}

/// the outer part of a possibly nested annotation
[[nodiscard]] inline std::string outer_part(std::string const& annot) {
  auto const semi = annot.find(';');
  return semi == std::string::npos ? annot : annot.substr(0, semi);
}

/// The two operands of a product with their half-signs placed (see
/// move_signs), and the signs the result takes in place. Null pointers = that
/// operand unchanged. \p X and \p Y are result classes exposing
/// outer_signed(), signed_modes(), signed_bounds(),
/// outer_stored_labels(annot), outer_perm() and with_signs()/without_signs().
template <typename X, typename Y>
struct SignMove {
  ResultPtr x, y;
  container::svector<std::size_t> result_modes;
  container::svector<std::int64_t> result_bounds;
};

/// The labels on which both operands of a product carry a half-sign over
/// the same boundary: the product pairs equal coordinates of a label both
/// operands carry (contracted or Hadamard), so the two signs multiply to 1
/// there and both are dropped. \return the signed STORED modes of \p x and
/// of \p y that cancel, position by position
template <typename X, typename Y>
[[nodiscard]] std::pair<container::svector<std::size_t>,
                        container::svector<std::size_t>>
cancelling_signs(X const& x, std::string const& xannot, Y const& y,
                 std::string const& yannot) {
  std::pair<container::svector<std::size_t>, container::svector<std::size_t>>
      out;
  if (!x.outer_signed() || !y.outer_signed()) return out;
  auto const xl = x.outer_stored_labels(xannot);
  auto const yl = y.outer_stored_labels(yannot);
  auto const& xm = x.signed_modes();
  auto const& ym = y.signed_modes();
  auto const& xb = x.signed_bounds();
  auto const& yb = y.signed_bounds();
  for (std::size_t kx = 0; kx != xm.size(); ++kx)
    for (std::size_t ky = 0; ky != ym.size(); ++ky) {
      if (xm[kx] >= xl.size() || ym[ky] >= yl.size()) continue;
      if (xl[xm[kx]] != yl[ym[ky]]) continue;
      // the same boundary (a view's are filled when it is built)
      if (kx >= xb.size() || ky >= yb.size() || xb[kx] != yb[ky]) continue;
      if (std::ranges::find(out.second, ym[ky]) != out.second.end()) continue;
      out.first.push_back(xm[kx]);
      out.second.push_back(ym[ky]);
      break;
    }
  return out;
}

/// \p r's view with the signs on the STORED modes \p drop removed, as a
/// result (a view's boundaries are filled when it is built: one per mode)
template <typename R>
[[nodiscard]] ResultPtr dropping_signs(
    R const& r, container::svector<std::size_t> const& drop) {
  container::svector<std::size_t> modes;
  container::svector<std::int64_t> bounds;
  auto const& m = r.signed_modes();
  auto const& b = r.signed_bounds();
  SEQUANT_ASSERT(b.size() == m.size());
  for (std::size_t k = 0; k != m.size(); ++k) {
    if (std::ranges::find(drop, m[k]) != drop.end()) continue;
    modes.push_back(m[k]);
    bounds.push_back(b[k]);
  }
  auto const bare = r.without_signs();
  if (modes.empty()) return bare;
  return static_cast<R const&>(*bare).with_signs(modes, bounds);
}

/// \return the size a placement compares two operands by: the elements of a
///         nested value with its inner cells (collective), the outer
///         elements of a flat one
template <typename R>
[[nodiscard]] double placement_size(R const& r) {
  if constexpr (requires { r.element_count(); })
    return r.element_count();
  else
    return static_cast<double>(r.logical_volume());
}

/// Places the half-signs of the operands \p x and \p y of a product with the
/// annotations \p xannot, \p yannot, \p cannot, label by label (doc/dev/specs/
/// 2026-12-02-time-reversal-unique-values-design.md, part C): a sign both
/// operands carry on one label over one boundary cancels (cancelling_signs);
/// a sign on a label the result carries goes to the result, applied in place
/// once it is built ((s A) B = s (A B) for a kept label, (s A) ∘ B =
/// s (A ∘ B) for a Hadamard one); a sign on a label the two operands contract
/// goes onto the smaller operand (sum_k (s_k A_k) B_k = sum_k A_k (s_k B_k)),
/// which materializes with it, as does an operand left with a sign on a label
/// only it carries (summed within it).
///
/// \param x_size,y_size the operands' sizes (placement_size()), asked for
///        only when a sign has to go onto one of them
template <typename X, typename Y, typename SizeX, typename SizeY>
[[nodiscard]] SignMove<X, Y> move_signs(X const& x, std::string const& xannot,
                                        Y const& y, std::string const& yannot,
                                        std::string const& cannot,
                                        SizeX&& x_size, SizeY&& y_size) {
  SignMove<X, Y> out;
  if (!x.outer_signed() && !y.outer_signed()) return out;
  auto const [xc, yc] = cancelling_signs(x, xannot, y, yannot);
  ResultPtr const xp = xc.empty() ? ResultPtr{} : dropping_signs(x, xc);
  ResultPtr const yp = yc.empty() ? ResultPtr{} : dropping_signs(y, yc);
  X const& x1 = xp ? static_cast<X const&>(*xp) : x;
  Y const& y1 = yp ? static_cast<Y const&>(*yp) : y;
  auto const cl = split_labels(outer_part(cannot));
  auto const find = [](container::svector<std::string> const& ls,
                       std::string const& l) -> std::optional<std::size_t> {
    auto const it = std::ranges::find(ls, l);
    if (it == ls.end()) return std::nullopt;
    return static_cast<std::size_t>(it - ls.begin());
  };
  // a sign's label and boundary
  using Signs = container::svector<std::pair<std::string, std::int64_t>>;
  struct Split {
    container::svector<std::size_t> stay_modes;
    container::svector<std::int64_t> stay_bounds;
    Signs contracted;
  };
  auto const split = [&](auto const& r, std::string const& rannot,
                         std::string const& oannot) {
    Split sp;
    if (!r.outer_signed()) return sp;
    auto const rl = r.outer_stored_labels(rannot);
    auto const ol = split_labels(outer_part(oannot));
    auto const& m = r.signed_modes();
    auto const& b = r.signed_bounds();
    SEQUANT_ASSERT(m.size() == b.size());
    for (std::size_t k = 0; k != m.size(); ++k) {
      SEQUANT_ASSERT(m[k] < rl.size());
      auto const& l = rl[m[k]];
      if (auto const c = find(cl, l)) {
        out.result_modes.push_back(*c);
        out.result_bounds.push_back(b[k]);
      } else if (find(ol, l)) {
        sp.contracted.emplace_back(l, b[k]);
      } else {
        sp.stay_modes.push_back(m[k]);
        sp.stay_bounds.push_back(b[k]);
      }
    }
    return sp;
  };
  auto sx = split(x1, xannot, yannot);
  auto sy = split(y1, yannot, xannot);
  if (!sx.contracted.empty() || !sy.contracted.empty()) {
    bool const x_smaller = x_size() < y_size();
    auto& target = x_smaller ? sx : sy;
    std::string const& tannot = x_smaller ? xannot : yannot;
    auto const tperm = x_smaller ? x1.outer_perm() : y1.outer_perm();
    auto const tl = split_labels(outer_part(tannot));
    for (auto const* from : {&sx.contracted, &sy.contracted})
      for (auto const& [l, bound] : *from) {
        auto const pos = find(tl, l);
        SEQUANT_ASSERT(pos.has_value());
        target.stay_modes.push_back(stored_mode_of(tperm, *pos));
        target.stay_bounds.push_back(bound);
      }
  }
  auto const rebuild = [](auto const& r, Split const& sp) -> ResultPtr {
    using R = std::remove_cvref_t<decltype(r)>;
    auto bare = r.without_signs();
    if (sp.stay_modes.empty()) return bare;
    return static_cast<R const&>(*bare).with_signs(sp.stay_modes,
                                                   sp.stay_bounds);
  };
  out.x = rebuild(x1, sx);
  out.y = rebuild(y1, sy);
  return out;
}

/// move_signs() with the operands' sizes asked for when needed
template <typename X, typename Y>
[[nodiscard]] SignMove<X, Y> move_signs(X const& x, std::string const& xannot,
                                        Y const& y, std::string const& yannot,
                                        std::string const& cannot) {
  return move_signs(
      x, xannot, y, yannot, cannot, [&] { return placement_size(x); },
      [&] { return placement_size(y); });
}

/// The sizes of the two operands of one product that the placements of its
/// half-signs and half maps compare (placement_size()), each asked for once,
/// when first needed (it may be collective)
template <typename X, typename Y>
class PlacementSizes {
 public:
  PlacementSizes(X const& x, Y const& y) : x_(x), y_(y) {}
  [[nodiscard]] double x() {
    if (!xs_) xs_ = placement_size(x_);
    return *xs_;
  }
  [[nodiscard]] double y() {
    if (!ys_) ys_ = placement_size(y_);
    return *ys_;
  }

 private:
  X const& x_;
  Y const& y_;
  std::optional<double> xs_, ys_;
};

/// The inner half maps of a product's operands placed (doc/dev/specs/
/// 2026-12-02-time-reversal-unique-values-design.md, part C): what stays on
/// each operand (a view whose remaining maps materialize it, the copy of that
/// operand being the only one the placement makes), what the result takes in
/// place, and the factor ±1 the placement leaves.
struct InnerMapPlacement {
  bool placed = false;  ///< nothing to place if false
  ResultPtr x, y;
  /// one per inner mode of the result, in the result's annotation order
  container::svector<HalfMap> result;
  int factor = 1;
  /// which operand keeps a map and is copied: 0 none, 1 x, 2 y
  int copied = 0;
};

/// \return the inner labels of a nested annotation `outer;inner`
[[nodiscard]] inline container::svector<std::string> inner_labels(
    std::string const& annot) {
  auto const semi = annot.find(';');
  if (semi == std::string::npos) return {};
  return split_labels(annot.substr(semi + 1));
}

/// Places the inner half maps of the operands \p x (nested) and \p y (nested
/// or flat) of a product with the annotations \p xannot, \p yannot,
/// \p cannot, label by label (a Kramers-union inner label carries the time
/// reversal's half exchange on an operand read as an image):
///   - a label both operands carry and the result does not (contracted):
///     sum_k (M A)_k (N B)_k = sum_k A_k (M^T N B)_k, so both maps go onto one
///     operand as one map, which is the identity -- they cancel -- when the
///     two are one exchange (Signed or Unsigned); else onto the smaller
///     operand;
///   - a label one operand carries and the result too (kept): the map goes
///     to the result, applied in place to it once it is built;
///   - a label both operands and the result carry (Hadamard): with M = D P
///     (signs after the exchange) the bigger operand's map and N the
///     smaller's, (M A) ∘ (N B) = P (A ∘ (M^T N) B): the exchange P goes to
///     the result, M^T N onto the smaller operand (nothing when the two maps
///     are equal);
///   - a label only one operand carries (summed within it): its map stays.
/// The signs the maps leave combine into the factor. An operand left with a
/// map is materialized when the product is built: the copy of the smaller
/// operand, or of an operand whose map cannot move.
/// \param x_size,y_size the operands' sizes, asked for only when a map has to
///        go onto one of them
template <typename X, typename Y, typename SizeX, typename SizeY>
[[nodiscard]] InnerMapPlacement place_inner_maps(
    X const& x, std::string const& xannot, Y const& y,
    std::string const& yannot, std::string const& cannot, SizeX&& x_size,
    SizeY&& y_size) {
  InnerMapPlacement out;
  constexpr bool y_nested = requires { y.inner_maps(); };
  auto const xl = x.inner_stored_labels(xannot);
  auto xm = x.inner_maps();
  if (xm.empty()) xm.assign(xl.size(), HalfMap{});
  container::svector<std::string> yl;
  container::svector<HalfMap> ym;
  if constexpr (y_nested) {
    yl = y.inner_stored_labels(yannot);
    ym = y.inner_maps();
    if (ym.empty()) ym.assign(yl.size(), HalfMap{});
  }
  if (!any_half_map(xm) && !any_half_map(ym)) return out;
  out.placed = true;
  auto const cl = inner_labels(cannot);
  out.result.assign(cl.size(), HalfMap{});
  auto const pos = [](container::svector<std::string> const& ls,
                      std::string const& l) -> std::optional<std::size_t> {
    auto const it = std::ranges::find(ls, l);
    if (it == ls.end()) return std::nullopt;
    return static_cast<std::size_t>(it - ls.begin());
  };
  // which operand is the smaller: decided once, when first needed (the
  // sizes may be collective)
  std::optional<bool> x_smaller;
  auto const smaller_is_x = [&] {
    if (!x_smaller) x_smaller = x_size() < y_size();
    return *x_smaller;
  };
  auto const absorb = [&](HalfMap const& m) {
    auto const [g, n] = split_sign(m);
    out.factor *= g;
    return n;
  };
  container::svector<std::string> labels = xl;
  for (auto const& l : yl)
    if (!pos(labels, l)) labels.push_back(l);
  for (auto const& l : labels) {
    auto const px = pos(xl, l), py = pos(yl, l), pc = pos(cl, l);
    HalfMap const mx = px ? xm[*px] : HalfMap{};
    HalfMap const my = py ? ym[*py] : HalfMap{};
    if (mx.identity() && my.identity()) continue;
    if (px && py) {
      if (!pc) {
        // contracted: (M A)·(N B) = A·(M^T N B) = (N^T M A)·B
        auto const [gy, onto_y] = split_sign(mx.transposed() * my);
        if (onto_y.identity()) {
          out.factor *= gy;
          xm[*px] = ym[*py] = HalfMap{};
        } else if (smaller_is_x()) {
          xm[*px] = absorb(my.transposed() * mx);
          ym[*py] = HalfMap{};
        } else {
          out.factor *= gy;
          ym[*py] = onto_y;
          xm[*px] = HalfMap{};
        }
      } else {
        // Hadamard: the bigger operand's exchange to the result
        bool const xs = smaller_is_x();
        HalfMap const big = xs ? my : mx, small = xs ? mx : my;
        out.result[*pc] = big.unsigned_part();
        auto const k = absorb(big.transposed() * small);
        (xs ? xm[*px] : ym[*py]) = k;
        (xs ? ym[*py] : xm[*px]) = HalfMap{};
      }
    } else if (pc) {
      // kept: the result takes it
      out.result[*pc] = px ? mx : my;
      (px ? xm[*px] : ym[*py]) = HalfMap{};
    }
    // else: summed within one operand, the map stays on it
  }
  out.x = x.with_inner_maps(xm, typename X::numeric_type(out.factor));
  if constexpr (y_nested) out.y = y.with_inner_maps(ym);
  out.copied = any_half_map(xm) ? 1 : (any_half_map(ym) ? 2 : 0);
  return out;
}

/// \brief A pending, zero-copy transform of the parent array a result shares:
///        the view a ResultTensorTA or a ResultTensorOfTensorTA stands for
///        instead of holding a value.
///
/// Composable parts, all optional: a tile block (a batch slice), a mode
/// relabeling (of the outer modes, and for a nested result of the inner modes
/// too), an elementwise conjugation, a scaling by a constant (a prefactor, a
/// phase), and the sign -1 on the ⇓ half of Kramers-union modes (the
/// time-reversal flip, F = phase · conj ∘ swap ∘ sign, whose swap MPQC serves
/// as an alias array and whose sign, conjugation and phase ride here). The
/// block and the relabelings are in the STORED array's mode order; the
/// result's own (logical) modes are the stored ones permuted by \c perm. The
/// view's value is `scale * conj(block(permuted stored))`, the half-signs
/// applied on top: the conjugation acts on the stored data, the factor on the
/// result. A consumer that is itself a TiledArray expression folds the view
/// in through with_expr(), as `scale * arr(stored annot).block(blk_lo,
/// blk_hi, preserve_lobound).conj()`, or hoists the factor through
/// with_unscaled_expr(); no expression spells a sign per half, so a signed
/// view materializes (detail::signed_copy) when consumed, unless a product
/// moves its signs onto a smaller operand (detail::move_signs).
/// Materialization happens from a const read path and is unsynchronized: a
/// Result is read and mutated by one thread at a time, which the evaluation
/// engine guarantees.
/// \tparam Scalar the numeric type of the array
template <typename Scalar>
struct ArrayView {
  /// the factor the (conjugated) block is scaled by
  Scalar scale = Scalar(1);
  /// elementwise conjugation pending
  bool conj = false;
  /// stored (outer) mode \c s holds logical mode \c perm[s]; empty = identity
  container::svector<std::size_t> perm;
  /// the inner modes' relabeling of a nested result, as \c perm; empty =
  /// identity (a flat result has none)
  container::svector<std::size_t> iperm;
  /// tile bounds `[blk_lo[s], blk_hi[s])` per STORED (outer) mode, in the
  /// stored array's tile coordinates; empty = the whole array
  container::svector<std::size_t> blk_lo, blk_hi;
  /// STORED (outer) modes along which the ⇓ half carries the factor -1
  container::svector<std::size_t> signed_halves;
  /// the element coordinate at which the ⇓ half begins, per entry of
  /// signed_halves; filled from the parent's tiling when left empty
  container::svector<std::int64_t> signed_bounds;
  /// the half maps of a nested value's inner modes (the half exchanges of a
  /// time reversal over its Kramers-union inner modes, see HalfMap), one per
  /// STORED inner mode; empty = none
  container::svector<HalfMap> inner_maps;

  [[nodiscard]] bool trivial() const noexcept {
    return scale == Scalar(1) && !conj && perm.empty() && iperm.empty() &&
           blk_lo.empty() && signed_halves.empty() && !any_half_map(inner_maps);
  }
  /// whether a consumer that is a TiledArray expression has to materialize
  /// the view first: no expression spells a sign per half or a half map
  [[nodiscard]] bool needs_copy() const noexcept {
    return !signed_halves.empty() || any_half_map(inner_maps);
  }
  [[nodiscard]] bool relabeled() const noexcept {
    return !perm.empty() || !iperm.empty();
  }
  /// the stored mode that holds logical (outer) mode \p logical
  [[nodiscard]] std::size_t stored_mode(std::size_t logical) const {
    return stored_mode_of(perm, logical);
  }
};

/// Composes the time reversal whose half exchanges are \p outer (one per
/// logical outer mode) and \p inner (one per logical inner mode; empty for a
/// flat value) onto the pending view \p v of a value: the conjugation, the
/// sign of every Signed outer mode's ⇓ half and the half map of every
/// exchanged inner mode; a sign \p v already carries on the ⇓ half of an
/// exchanged mode lands on the ⇑ half, which is -1 times the sign on the ⇓
/// half, and two signs on one half cancel. The exchanged outer modes are
/// whole axes of the view (the caller checks it), so a block of the view
/// along other modes stays.
/// The ⇓ half of an exchanged mode begins at the middle of the tiles of
/// \p tr, the tiling of the view's parent along it (the alias that
/// exchanges the halves keeps it); a sign the view carries on another mode
/// keeps its bound, a coordinate of the index space, which the parent's
/// tiling need not show (the parent of a doublet slice holds only the block
/// the view was along every other mode).
/// \return the STORED outer modes whose halves are exchanged: the caller
///         reads the parent through an alias that swaps their partner tiles
template <typename Scalar>
container::svector<std::size_t> compose_time_reversal(
    ArrayView<Scalar>& v, container::svector<HalfExchange> const& outer,
    container::svector<HalfExchange> const& inner, TA::TiledRange const& tr) {
  auto const had = v.signed_halves;
  auto const had_bounds = v.signed_bounds;
  container::svector<std::size_t> swapped;
  for (std::size_t m = 0; m != outer.size(); ++m) {
    if (outer[m] == HalfExchange::None) continue;
    auto const st = v.stored_mode(m);
    swapped.push_back(st);
    for (auto const s : v.signed_halves)
      if (s == st) v.scale = -v.scale;
    if (outer[m] == HalfExchange::Signed) v.signed_halves.push_back(st);
  }
  // two signs on the ⇓ half of one mode cancel
  container::svector<std::size_t> kept;
  for (auto const s : v.signed_halves) {
    auto const n = std::ranges::count(v.signed_halves, s);
    if (n % 2 == 1 && std::ranges::find(kept, s) == kept.end())
      kept.push_back(s);
  }
  v.signed_halves = std::move(kept);
  v.signed_bounds.clear();
  for (auto const st : v.signed_halves) {
    auto const it = std::ranges::find(had, st);
    if (std::ranges::find(swapped, st) == swapped.end() && it != had.end() &&
        had_bounds.size() == had.size())
      v.signed_bounds.push_back(had_bounds[it - had.begin()]);
    else
      v.signed_bounds.push_back(kramers_half_boundary(tr.dim(st)));
  }
  if (std::ranges::any_of(
          inner, [](HalfExchange x) { return x != HalfExchange::None; })) {
    if (v.inner_maps.empty()) v.inner_maps.assign(inner.size(), HalfMap{});
    SEQUANT_ASSERT(v.inner_maps.size() == inner.size());
    for (std::size_t st = 0; st != inner.size(); ++st) {
      auto const k = v.iperm.empty() ? st : v.iperm[st];
      auto const [g, n] = split_sign(half_map(inner[k]) * v.inner_maps[st]);
      if (g < 0) v.scale = -v.scale;
      v.inner_maps[st] = n;
    }
    if (!any_half_map(v.inner_maps)) v.inner_maps.clear();
  }
  v.conj = !v.conj;
  if constexpr (TA::detail::is_complex_v<Scalar>) v.scale = std::conj(v.scale);
  return swapped;
}

/// \brief The doublet slice (Result::slice_mode_doublet) of the value the
///        view \p view of \p base stands for, along its logical mode
///        \p mode: an alias of \p base's tiles (alias_tiles), \p view turned
///        into the view of that alias that stands for the slice.
///
/// Along the sliced mode the alias holds the tiles of `[elem_lo, elem_hi)`
/// at their element coordinates, followed by those of
/// `[elem_lo + shift, elem_hi + shift)`, re-based to begin at `elem_hi`: the
/// mode begins at `elem_lo` and has the extent `2 (elem_hi - elem_lo)`.
/// Along every other mode it holds the tiles of the block \p view is along
/// it (all of them if none) at their element coordinates, and \p view loses
/// its block. A half-sign of \p view on the sliced mode negates the tiles
/// at or past its bound in \p base's coordinates, a suffix of the alias's
/// tiles along the mode (the up block precedes its partner in \p base too):
/// its bound becomes the alias's coordinate of the first of them. Every
/// other part of \p view (the relabelings, the conjugation, the factor, the
/// other half-signs, the inner half maps) is unchanged.
/// \throw Exception naming \p who if \p base has no mode \p mode, or from
///        doublet_tiles()
template <typename ArrayT, typename Scalar>
[[nodiscard]] ArrayT doublet_alias(ArrayT const& base, ArrayView<Scalar>& view,
                                   std::size_t mode, std::size_t elem_lo,
                                   std::size_t elem_hi, std::size_t shift,
                                   std::string_view who) {
  auto const& tr = base.trange();
  std::size_t const rank = tr.rank();
  if (mode >= rank)
    throw Exception(std::string(who) + ": no mode " + std::to_string(mode) +
                    " in a value of rank " + std::to_string(rank));
  auto const lo_of = [&](std::size_t m) -> std::size_t {
    return view.blk_lo.empty() ? 0 : view.blk_lo[m];
  };
  auto const hi_of = [&](std::size_t m) -> std::size_t {
    return view.blk_lo.empty() ? tr.dim(m).tile_extent() : view.blk_hi[m];
  };
  std::size_t const s = view.stored_mode(mode);
  auto const t = doublet_tiles(tr.dim(s), lo_of(s), hi_of(s), mode, elem_lo,
                               elem_hi, shift, who);
  TileAlias map;
  map.tiles.resize(rank);
  map.starts.resize(rank);
  for (std::size_t m = 0; m != rank; ++m) {
    auto& tiles = map.tiles[m];
    if (m == s) {
      for (auto u = t[0]; u != t[1]; ++u) tiles.push_back(u);
      for (auto u = t[2]; u != t[3]; ++u) tiles.push_back(u);
      map.starts[m] = static_cast<std::int64_t>(elem_lo);
    } else {
      for (auto u = lo_of(m); u != hi_of(m); ++u) tiles.push_back(u);
      map.starts[m] = static_cast<std::int64_t>(tr.dim(m).tile(lo_of(m)).first);
    }
  }
  SEQUANT_ASSERT(view.signed_bounds.size() == view.signed_halves.size());
  for (std::size_t k = 0; k != view.signed_halves.size(); ++k) {
    if (view.signed_halves[k] != s) continue;
    auto at = static_cast<std::int64_t>(elem_lo);
    for (auto const u : map.tiles[s]) {
      auto const& r = tr.dim(s).tile(u);
      if (static_cast<std::int64_t>(r.first) >= view.signed_bounds[k]) break;
      at += static_cast<std::int64_t>(r.second - r.first);
    }
    view.signed_bounds[k] = at;
  }
  view.blk_lo.clear();
  view.blk_hi.clear();
  return alias_tiles<ArrayT>({&base, nullptr}, std::move(map));
}

/// \return the two halves of the value the view \p v of \p base stands for
///         along its logical mode \p mode, whose tile count is even (a
///         doublet block, see Result::write_into_slice_doublet): results of
///         type \p R, views of \p base over the first and the second half of
///         the mode's tiles, in its element coordinates; \p v's other parts
///         kept
template <typename R, typename ArrayT, typename Scalar>
[[nodiscard]] std::array<ResultPtr, 2> view_halves(ArrayT const& base,
                                                   ArrayView<Scalar> v,
                                                   std::size_t mode) {
  auto const& tr = base.trange();
  if (v.blk_lo.empty()) {
    v.blk_lo.assign(tr.rank(), 0);
    v.blk_hi.resize(tr.rank());
    for (std::size_t m = 0; m != tr.rank(); ++m)
      v.blk_hi[m] = tr.dim(m).tile_extent();
  }
  auto const s = v.stored_mode(mode);
  auto const lo = v.blk_lo[s];
  auto const n = v.blk_hi[s] - lo;
  SEQUANT_ASSERT(n % 2 == 0 && "a doublet block has an even tile count");
  std::array<ResultPtr, 2> out;
  for (std::size_t h = 0; h != 2; ++h) {
    auto w = v;
    w.blk_lo[s] = lo + h * (n / 2);
    w.blk_hi[s] = lo + (h + 1) * (n / 2);
    out[h] = eval_result<R>(base, std::move(w));
  }
  return out;
}

/// \return the view \p v of an array tiled \p tr turned into the view of
///         the half \p half (0: up, 1: down) of the value it stands for along
///         its logical mode \p mode, a doublet block (Result::doublet_half):
///         the first or the second half of the tiles the view holds along
///         the mode, at their element coordinates; a half-sign of \p v on
///         the mode, which negates the tiles at or past its bound (the down
///         half of a doublet block's image), becomes the half's factor when
///         it negates all of the half's tiles and is dropped when it
///         negates none (it stays where it splits the half)
/// \throw Exception naming \p who if \p half is not 0 or 1, if \p tr has
///        no mode \p mode, or if the view's tiles along it are not two
///        congruently tiled halves
template <typename Scalar>
[[nodiscard]] ArrayView<Scalar> half_view(TA::TiledRange const& tr,
                                          ArrayView<Scalar> v, std::size_t mode,
                                          std::size_t half,
                                          std::string_view who) {
  auto const rank = tr.rank();
  if (half > 1)
    throw Exception(std::string(who) + ": no half " + std::to_string(half) +
                    " of a doublet block (0: up, 1: down)");
  if (mode >= rank)
    throw Exception(std::string(who) + ": no mode " + std::to_string(mode) +
                    " in a value of rank " + std::to_string(rank));
  if (v.blk_lo.empty()) {
    v.blk_lo.assign(rank, 0);
    v.blk_hi.resize(rank);
    for (std::size_t m = 0; m != rank; ++m)
      v.blk_hi[m] = tr.dim(m).tile_extent();
  }
  auto const s = v.stored_mode(mode);
  auto const& dim = tr.dim(s);
  auto const lo = v.blk_lo[s];
  auto const n = v.blk_hi[s] - lo;
  bool congruent = n != 0 && n % 2 == 0;
  for (std::size_t k = 0; congruent && k != n / 2; ++k) {
    auto const& u = dim.tile(lo + k);
    auto const& d = dim.tile(lo + n / 2 + k);
    congruent = u.second - u.first == d.second - d.first;
  }
  if (!congruent) {
    std::ostringstream os;
    os << who << ": mode " << mode << " (tiles [" << lo << ", " << lo + n
       << ") of " << dim << ") is not a doublet block: not two congruently "
       << "tiled halves";
    throw Exception(os.str());
  }
  v.blk_lo[s] = lo + half * (n / 2);
  v.blk_hi[s] = lo + (half + 1) * (n / 2);
  auto const first = static_cast<std::int64_t>(dim.tile(v.blk_lo[s]).first);
  auto const end = static_cast<std::int64_t>(dim.tile(v.blk_hi[s] - 1).second);
  SEQUANT_ASSERT(v.signed_bounds.size() == v.signed_halves.size());
  for (std::size_t k = 0; k != v.signed_halves.size();) {
    if (v.signed_halves[k] == s &&
        (first >= v.signed_bounds[k] || end <= v.signed_bounds[k])) {
      if (first >= v.signed_bounds[k]) v.scale = -v.scale;
      v.signed_halves.erase(v.signed_halves.begin() + k);
      v.signed_bounds.erase(v.signed_bounds.begin() + k);
    } else {
      ++k;
    }
  }
  return v;
}

/// \brief The doublet block of mode \p mode whose up half is \p up and
///        whose down half is \p down (Result::join_doublet): an alias of
///        their tiles (alias_tiles), the down half's tiles following the up
///        half's along the mode from where the up half's begin (the layout
///        doublet_trange gives a doublet block), every other mode as the up
///        half's.
/// \throw Exception naming \p who unless \p up and \p down have one rank,
///        are tiled alike along every other mode (element coordinates
///        included) and congruently along \p mode
template <typename ArrayT>
[[nodiscard]] ArrayT join_alias(ArrayT const& up, ArrayT const& down,
                                std::size_t mode, std::string_view who) {
  auto const& ut = up.trange();
  auto const& dt = down.trange();
  auto const fail = [&](std::string const& why) {
    std::ostringstream os;
    os << who << ": " << why << " (the up half laid out " << ut
       << ", the down half " << dt << ")";
    return Exception(os.str());
  };
  if (ut.rank() != dt.rank()) throw fail("the halves are of different ranks");
  if (mode >= ut.rank()) throw fail("no mode " + std::to_string(mode));
  for (std::size_t m = 0; m != ut.rank(); ++m)
    if (m != mode && !(ut.dim(m) == dt.dim(m)))
      throw fail("the halves are laid out differently along mode " +
                 std::to_string(m));
  auto const& u = ut.dim(mode);
  auto const& d = dt.dim(mode);
  bool congruent = u.tile_extent() == d.tile_extent();
  for (std::size_t k = 0; congruent && k != u.tile_extent(); ++k)
    congruent = u.tile(k).second - u.tile(k).first ==
                d.tile(k).second - d.tile(k).first;
  if (!congruent)
    throw fail("the halves are not tiled congruently along mode " +
               std::to_string(mode));
  TileAlias map;
  map.tiles.resize(ut.rank());
  map.starts.resize(ut.rank());
  map.join = mode;
  for (std::size_t m = 0; m != ut.rank(); ++m) {
    auto const& dm = ut.dim(m);
    for (std::size_t t = 0; t != dm.tile_extent(); ++t)
      map.tiles[m].push_back(t);
    map.starts[m] = static_cast<std::int64_t>(dm.tile(0).first);
  }
  auto const k = u.tile_extent();
  for (std::size_t t = 0; t != k; ++t) map.tiles[mode].push_back(t);
  map.source.assign(2 * k, 0);
  std::fill(map.source.begin() + k, map.source.end(), std::size_t{1});
  return alias_tiles<ArrayT>({&up, &down}, std::move(map));
}

/// \return the process map to leave the sum of \p x and \p y on (their and the
///         sum's annotations \p xa, \p ya and \p target) so that it stays kept
///         by key; null: TiledArray's choice, the left operand's map, or its
///         default one if \p x is a block. The map is a KeyedPmap keyed as
///         \p x is, else, if \p x is a block, as \p y is (keyed_pmap_in()).
template <typename R>
[[nodiscard]] std::shared_ptr<TA::Pmap const> keyed_sum_pmap(
    R const& x, std::string const& xa, R const& y, std::string const& ya,
    std::string const& target) {
  if (auto pmap = x.keyed_pmap_in(xa, target)) return pmap;
  return x.is_block_view() ? y.keyed_pmap_in(ya, target) : nullptr;
}

/// Hands \p f the factor of a product of two flat operands, \p l and \p r
/// (results that may be scaled pending views), and their unscaled
/// expressions for \p la and \p ra: `f(factor, le, re)`. The consumer
/// applies the factor to its own result, so no operand's tiles are scaled:
/// TiledArray folds a product's scalar into the contraction kernel, and a
/// dot product scales the number it returns. A signed operand is
/// materialized by scale() first, so its factor is 1 here.
template <typename L, typename R, typename F>
decltype(auto) with_flat_product_operands(L const& l, std::string const& la,
                                          R const& r, std::string const& ra,
                                          F&& f) {
  auto const factor = l.scale() * r.scale();
  return l.with_unscaled_expr(la, [&](auto&& le) -> decltype(auto) {
    return r.with_unscaled_expr(ra, [&](auto&& re) -> decltype(auto) {
      return std::forward<F>(f)(factor, le, re);
    });
  });
}

/// Hands \p f the expressions of the two operands of a product in which
/// either is nested: \p l's unscaled, \p r's scaled by both operands'
/// factors, `f(le, re)`. A product-level scalar is not an option here: on a
/// nested-tile product it trips a range-congruence assert in TiledArray's
/// inner tile op, even with a factor of 1.
template <typename L, typename R, typename F>
decltype(auto) with_nested_product_operands(L const& l, std::string const& la,
                                            R const& r, std::string const& ra,
                                            F&& f) {
  return l.with_unscaled_expr(la, [&](auto&& le) -> decltype(auto) {
    return r.with_expr_scaled_by(ra, l.scale(),
                                 [&](auto&& re) -> decltype(auto) {
                                   return std::forward<F>(f)(le, re);
                                 });
  });
}

}  // namespace detail

/// A result may be a VIEW of another result's array -- a tile block of it (a
/// batch slice), a mode relabeling, a conjugation, a scaling by a constant (a
/// prefactor, a phase), the half-signs of the time-reversal flip, or any
/// combination -- pending rather than applied (detail::ArrayView). The view
/// shares the parent's tiles, so it costs no allocation and no pass over the
/// data (TiledArray copies the tiles of a block of a MUTABLE array;
/// with_expr() hands the parent over as a const array, whose preserve_lobound
/// block is a view there): consumers that are TiledArray expressions -- sums,
/// accumulation of the operand, the batch scatter -- fold it into their
/// expression through with_expr(), and the products and dot products through
/// detail::with_flat_product_operands() or
/// detail::with_nested_product_operands(), which also place the factors; a
/// consumer that needs an array (clone, the symmetrizers,
/// Result::get<ArrayT>()) materializes it once, into this result's own value,
/// after which the parent is released. A view with half-signs materializes
/// when consumed unless a product moves its signs onto a smaller operand
/// (detail::move_signs).
///
template <typename ArrayT, typename = std::enable_if_t<TA::detail::is_tensor_v<
                               typename ArrayT::value_type>>>
class ResultTensorTA final : public Result {
 public:
  using Result::id_t;
  using numeric_type = typename ArrayT::numeric_type;
  using view_type = detail::ArrayView<numeric_type>;

  explicit ResultTensorTA(ArrayT arr) : Result{std::move(arr)} {}

  /// a view of \p parent with \p view pending; an alias of \p parent's tiles
  /// (also when the view is trivial: it reads the tiles as they are and still
  /// copies before it is written to, so no two results share tiles one of
  /// them accumulates into). The parent may be accumulated into while a view
  /// of it is pending (a cached prefactor view of an in-place Sum's
  /// accumulator): TiledArray's `+=` builds the sum as a new array and
  /// rebinds the handle, so the view keeps reading the tiles it was taken
  /// over.
  ResultTensorTA(ArrayT parent, view_type view)
      : Result{}, parent_(std::move(parent)), view_(std::move(view)) {
    SEQUANT_ASSERT(parent_.is_initialized());
    SEQUANT_ASSERT(view_.iperm.empty() &&
                   "a flat result relabels no inner modes");
    detail::fill_signed_bounds(parent_.trange(), view_.signed_halves,
                               view_.signed_bounds);
  }

  /// a view of \p parent with \p view pending, \p parent an alias of some of
  /// the tiles of \p origin (a doublet slice, see slice_mode_doublet(); an
  /// empty \p origin: none). The view holds \p origin as a view holds its
  /// parent, and is accounted as a view of it (measured_size_in_bytes()).
  ResultTensorTA(ArrayT parent, view_type view, ArrayT origin)
      : ResultTensorTA(std::move(parent), std::move(view)) {
    origin_ = std::move(origin);
  }

  /// @return whether this result is a pending view of another array (see
  ///         is_buffer_alias()); get<>() materializes it on first read
  [[nodiscard]] bool is_view() const noexcept { return !has_value(); }

  [[nodiscard]] bool is_buffer_alias() const noexcept override {
    return !has_value();
  }

  /// the pending view (meaningful while is_view())
  [[nodiscard]] view_type const& view() const noexcept { return view_; }

  /// the tiled range of the value this result stands for, with the pending
  /// block cut and the modes relabeled; never materializes
  [[nodiscard]] TA::TiledRange logical_trange() const {
    if (has_value()) return Result::get<ArrayT>().trange();
    return detail::logical_trange(parent_.trange(), view_.perm, view_.blk_lo,
                                  view_.blk_hi);
  }

  [[nodiscard]] std::string trange_annot() const override {
    return detail::ta_trange_string(logical_trange()) +
           detail::ta_placement_tag(view_base(), !has_value());
  }

  /// Moves the array this result holds, annotated \p annot, to the owners of
  /// its keys (detail::moved_to_owners()) and holds it there: whoever holds
  /// this result (a cell of the evaluator, a cache of the application) finds it
  /// there from then on, so it is moved once. A pending view holds no array of
  /// its own, and the result it is a view of is not at hand: it stays as it is.
  /// Collective.
  void move_to_owners(std::string const& annot) const {
    if (!has_value()) return;
    if (auto moved = detail::moved_to_owners(Result::get<ArrayT>(), annot))
      reset_value(std::move(*moved));
  }

  /// whether the array whose tiles an expression of this result reads is
  /// kept on a detail::KeyedPmap: the held value, else the parent of the
  /// pending view (for a doublet slice or a time reversal that exchanges
  /// halves, an alias, kept by key if its source is and the keys agree:
  /// detail::keyed_alias_pmap())
  [[nodiscard]] bool on_keyed_pmap() const {
    return detail::is_keyed(view_base());
  }

  /// \return whether this result is a pending view of a tile block
  [[nodiscard]] bool is_block_view() const noexcept {
    return !has_value() && !view_.blk_lo.empty();
  }

  /// \return the KeyedPmap of this result's value (logical annotation
  ///         \p annot) laid out as the annotation \p target orders its outer
  ///         modes, keyed as the array it reads (detail::keyed_pmap_like());
  ///         null if that array is not kept by key or placement by key is
  ///         not in effect
  [[nodiscard]] std::shared_ptr<TA::Pmap const> keyed_pmap_in(
      std::string const& annot, std::string const& target) const {
    if (!detail::keyed_placement_in_effect() || !on_keyed_pmap())
      return nullptr;
    auto const from = detail::outer_annot_labels(annot);
    auto const tr = logical_trange();
    auto const v = base_view();
    container::svector<std::size_t> to(from.size());
    for (std::size_t s = 0; s != to.size(); ++s) {
      auto const pos = find_position(detail::outer_annot_labels(target),
                                     from[v.perm.empty() ? s : v.perm[s]]);
      SEQUANT_ASSERT(pos);
      to[s] = *pos;
    }
    return detail::keyed_pmap_like(
        view_base(), detail::result_outer_trange(tr, annot, tr, annot, target),
        to);
  }

  /// Hands \p f the TiledArray expression of this result's value for the
  /// logical annotation \p annot: `value(annot)` when the value is held, else
  /// the parent array with the pending view folded in -- its modes relabeled,
  /// the block cut by block(), the conjugation by conj(), the factor by
  /// scale(). A view with half-signs is materialized first. \p f must return
  /// the same type whatever expression it receives.
  template <typename F>
  decltype(auto) with_expr(std::string const& annot, F&& f) const {
    return with_expr_scaled_by(annot, numeric_type(1), std::forward<F>(f));
  }

  /// with_expr() with the expression scaled by \p extra on top of the view's
  /// own factor: `extra * scale() * (unscaled expression)`. A two-operand
  /// consumer that cannot take a product-level scalar puts both operands'
  /// factors on one operand this way and takes the other one unscaled, which
  /// keeps the number of expression types it is instantiated for down.
  template <typename F>
  decltype(auto) with_expr_scaled_by(std::string const& annot,
                                     numeric_type extra, F&& f) const {
    auto const factor = extra * scale();
    return with_unscaled_expr(annot, [&](auto&& e) -> decltype(auto) {
      if (factor == numeric_type(1)) return std::forward<F>(f)(e);
      return std::forward<F>(f)(factor * e);
    });
  }

  /// the factor of the pending view (see ArrayView::scale); 1 for a held
  /// value. A view with half-signs is materialized first (its factor goes
  /// into the signed copy), so the factor and with_unscaled_expr() agree.
  [[nodiscard]] numeric_type scale() const {
    if (!has_value() && !view_.signed_halves.empty()) ensure_materialized();
    return has_value() ? numeric_type(1) : view_.scale;
  }

  /// with_expr() without the factor: the expression of this result's value
  /// divided by scale(). For a consumer that applies the factor itself, such
  /// as a product that hoists it into its own scalar (TiledArray folds that
  /// into the contraction kernel instead of scaling the operand's tiles).
  ///
  /// The parent is handed to TiledArray as a CONST array. A block of a const
  /// array that keeps the parent's element coordinates (preserve_lobound) is
  /// a view there: the consuming expression reads the parent's own tiles,
  /// whereas a block of a mutable array is copied tile by tile. The const is
  /// the promise that nothing writes the parent's tiles while the expression
  /// is alive, which holds: a view is never written through, and the parent
  /// is released once this result holds a value of its own.
  template <typename F>
  decltype(auto) with_unscaled_expr(std::string const& annot, F&& f) const {
    if (!has_value() && !view_.signed_halves.empty()) ensure_materialized();
    if (has_value()) return std::forward<F>(f)(Result::get<ArrayT>()(annot));
    return view_expr(annot, std::forward<F>(f));
  }

  // --- the half-sign move protocol (detail::move_signs) ---
  [[nodiscard]] bool outer_signed() const noexcept {
    return !has_value() && !view_.signed_halves.empty();
  }
  [[nodiscard]] container::svector<std::size_t> const& signed_modes()
      const noexcept {
    return view_.signed_halves;
  }
  [[nodiscard]] container::svector<std::int64_t> const& signed_bounds()
      const noexcept {
    return view_.signed_bounds;
  }
  [[nodiscard]] container::svector<std::string> outer_stored_labels(
      std::string const& annot) const {
    return detail::split_labels(detail::stored_annot(annot, view_.perm));
  }
  [[nodiscard]] container::svector<std::size_t> outer_perm() const {
    return base_view().perm;
  }
  [[nodiscard]] std::size_t logical_volume() const {
    return logical_trange().elements_range().volume();
  }
  /// this result's view with the signs \p modes (STORED) added, as a result
  [[nodiscard]] ResultPtr with_signs(
      container::svector<std::size_t> const& modes,
      container::svector<std::int64_t> const& bounds) const {
    view_type v = base_view();
    for (std::size_t k = 0; k < modes.size(); ++k) {
      v.signed_halves.push_back(modes[k]);
      v.signed_bounds.push_back(bounds[k]);
    }
    return with_view(std::move(v));
  }
  /// this result's view with its signs dropped, as a result
  [[nodiscard]] ResultPtr without_signs() const {
    view_type v = base_view();
    v.signed_halves.clear();
    v.signed_bounds.clear();
    return with_view(std::move(v));
  }

  /// \brief The time reversal of this value as a view, composed with this
  ///        result's own pending view, nothing copied (see the nested
  ///        result's time_reversed()).
  /// \param outer the half exchanges of the logical modes; the view's own
  ///        half-signs compose with them (detail::compose_time_reversal)
  template <typename Alias>
  [[nodiscard]] ResultPtr time_reversed(
      container::svector<HalfExchange> const& outer, Alias&& alias) const {
    view_type v = base_view();
    ArrayT const& par = view_base();
    auto const swapped =
        detail::compose_time_reversal(v, outer, {}, par.trange());
    ArrayT p = swapped.empty() ? par : alias(par, swapped);
    return eval_result<this_type>(std::move(p), std::move(v), view_origin());
  }

  /// The two halves of this value along its logical mode \p mode, a doublet
  /// block (see write_into_slice_doublet()): views of it over the first and
  /// the second half of the mode's tiles, sharing its tiles, in its element
  /// coordinates. A view with half-signs is materialized first, as
  /// with_expr() would.
  [[nodiscard]] std::array<ResultPtr, 2> doublet_halves(
      std::size_t mode) const {
    if (!has_value() && !view_.signed_halves.empty()) ensure_materialized();
    return detail::view_halves<this_type>(view_base(), base_view(), mode);
  }

 private:
  using this_type = ResultTensorTA<ArrayT>;
  using annot_wrap = Annot<std::string>;

  /// the parent array of a pending view: an empty handle once the value is
  /// held (mutable: released by the const materialization)
  mutable ArrayT parent_;
  view_type view_;
  /// the array whose tiles parent_ aliases, of a doublet slice (see
  /// slice_mode_doublet()): held as a view holds its parent; else, and once
  /// the value is held, an empty handle
  mutable ArrayT origin_;

  [[nodiscard]] id_t type_id() const noexcept override {
    return id_for_type<this_type>();
  }

  // Diagnostic (see Result::fence): force all pending async work in this
  // array's world to complete so a lazily-executed op's timer captures
  // execution, not just dispatch.
  void fence() const noexcept override {
    view_base().world().gop.fence();
    ::sequant::detail::note_fence();
  }

  /// the array a further view of this result is a view of (the parent while
  /// this one is pending, else the held value), and that view
  [[nodiscard]] ArrayT const& view_base() const {
    return has_value() ? Result::get<ArrayT>() : parent_;
  }
  [[nodiscard]] view_type base_view() const {
    return has_value() ? view_type{} : view_;
  }
  /// the origin of a pending doublet slice (see origin_), passed on to a
  /// further view of it; else an empty handle
  [[nodiscard]] ArrayT view_origin() const {
    return has_value() ? ArrayT() : origin_;
  }
  /// the array whose tiles this result shares: the origin of a pending
  /// doublet slice, else view_base()
  [[nodiscard]] ArrayT const& tile_owner() const {
    return !has_value() && origin_.is_initialized() ? origin_ : view_base();
  }
  [[nodiscard]] ResultPtr with_view(view_type v) const {
    return eval_result<this_type>(view_base(), std::move(v), view_origin());
  }

  /// Hands \p f the TiledArray expression of the pending view without its
  /// factor and its half-signs: the parent, as a const array, its block cut,
  /// its modes relabeled for the logical annotation \p annot, conjugated.
  /// Never materializes.
  template <typename F>
  decltype(auto) view_expr(std::string const& annot, F&& f) const {
    auto const& parent = std::as_const(parent_);
    auto const stored = detail::stored_annot(annot, view_.perm);
    bool const conj = TA::detail::is_complex_v<numeric_type> && view_.conj;
    auto apply = [&](auto&& e) -> decltype(auto) {
      if constexpr (TA::detail::is_complex_v<numeric_type>)
        if (conj) return std::forward<F>(f)(e.conj());
      return std::forward<F>(f)(e);
    };
    if (view_.blk_lo.empty()) return apply(parent(stored));
    // The block keeps every mode's element coordinates (TA's
    // preserve_lobound), like the eager slice did, so a spectator mode with a
    // nonzero lobound still matches the operand it is contracted against;
    // the expressions derived from the block (conj(), scaling, negation)
    // carry the lobound along.
    return apply(
        parent(stored).block(view_.blk_lo, view_.blk_hi, TA::preserve_lobound));
  }

  [[nodiscard]] std::size_t logical_rank() const {
    return view_base().trange().rank();
  }
  [[nodiscard]] std::string dummy_annot() const {
    return TA::detail::dummy_annotation(
        static_cast<unsigned int>(logical_rank()));
  }

  /// the value this result stands for, as a fresh array, in ONE copy: the
  /// block, the relabeling, the conjugation and the factor of the pending
  /// view in one TiledArray assignment (which never shares an operand's
  /// tile), the half-signs then applied to that array's own tiles in place
  /// (detail::changed_in_place); or a deep copy of the held value
  [[nodiscard]] ArrayT materialize() const {
    if (has_value()) {
      auto c = TA::clone(Result::get<ArrayT>());
      detail::note_copy(c, TACopyKind::clone);
      return c;
    }
    auto const ann = dummy_annot();
    auto const t0 = std::chrono::steady_clock::now();
    ArrayT out;
    auto const factor = view_.scale;
    // a view of a value kept by key is applied into an array kept by key
    auto const pmap =
        detail::keyed_pmap_like(parent_, logical_trange(), view_.perm);
    view_expr(ann, [&](auto&& e) {
      if (factor == numeric_type(1))
        detail::assign_on(out, ann, e, pmap);
      else
        detail::assign_on(out, ann, factor * e, pmap);
    });
    if (!view_.signed_halves.empty()) {
      // the signed STORED modes, as the logical modes of the copy
      container::svector<std::size_t> modes;
      for (auto const s : view_.signed_halves)
        modes.push_back(view_.perm.empty() ? s : view_.perm[s]);
      out = detail::changed_in_place(out, modes, view_.signed_bounds, {});
    }
    detail::note_copy(out, view_.signed_halves.empty() ? TACopyKind::view
                                                       : TACopyKind::image);
    ::sequant::detail::drain_lazy_cleanup(out);
    detail::log_batch_op("Materialize", std::chrono::steady_clock::now() - t0,
                         out, ann);
    log_ta_tensor_host_memory_use();
    return out;
  }

  /// Result::get<ArrayT>() on a pending view: the view applied, once; the
  /// parent's tiles are released
  void ensure_materialized() const override {
    if (has_value()) return;
    reset_value(materialize());
    parent_ = ArrayT();
    origin_ = ArrayT();
  }

  /// the value this result stands for, without storing it: the held value
  /// (shallow), or the pending view applied into a temporary. For read-only
  /// consumers that must not turn a shared view into a held value.
  [[nodiscard]] ArrayT applied_value() const {
    return has_value() ? Result::get<ArrayT>() : materialize();
  }

  /// the logical labels of \p pre in \p post's order, composed onto this
  /// result's relabeling
  [[nodiscard]] view_type relabeled(std::string const& pre,
                                    std::string const& post) const {
    view_type v = base_view();
    auto const pre_t = detail::split_labels(pre);
    auto const post_t = detail::split_labels(post);
    if (pre_t == post_t) return v;
    SEQUANT_ASSERT(pre_t.size() == post_t.size());
    container::svector<std::size_t> np(pre_t.size());
    bool identity = true;
    for (std::size_t s = 0; s < pre_t.size(); ++s) {
      auto const& label = pre_t[v.perm.empty() ? s : v.perm[s]];
      auto it = std::find(post_t.begin(), post_t.end(), label);
      SEQUANT_ASSERT(it != post_t.end());
      np[s] = static_cast<std::size_t>(it - post_t.begin());
      if (np[s] != s) identity = false;
    }
    if (identity)
      v.perm.clear();
    else
      v.perm = std::move(np);
    return v;
  }

  /// the extents of the value, for a failure message (no materialization)
  [[nodiscard]] std::string extents() const {
    std::string s = "[";
    // logical_trange() returns by value: keep it alive for the loop
    const auto trange = logical_trange();
    for (auto const& e : trange.elements_range().extent())
      s += std::to_string(e) + ",";
    return s + "]";
  }

  [[nodiscard]] ResultPtr sum(
      Result const& other,
      std::array<std::any, 3> const& annot) const override {
    SEQUANT_ASSERT(other.is<this_type>());
    auto const& o = static_cast<this_type const&>(other);
    auto const a = annot_wrap{annot};

    detail::log_ta(a.lannot, " + ", a.rannot, " = ", a.this_annot, "\n");

    ArrayT result;
    // a TA failure names the operands (as the product's wrapper does): the
    // raw TA message carries no annotation
    try {
      with_expr(a.lannot, [&](auto&& le) {
        o.with_expr(a.rannot, [&](auto&& re) {
          detail::assign_on(result, a.this_annot, le + re,
                            detail::keyed_sum_pmap(*this, a.lannot, o, a.rannot,
                                                   a.this_annot));
        });
      });
    } catch (std::exception const& ex) {
      throw std::runtime_error(std::string("TA sum failed: ") + ex.what() +
                               " | " + a.lannot + " + " + a.rannot + " -> " +
                               a.this_annot);
    }
    ::sequant::detail::drain_lazy_cleanup(result);
    log_ta_tensor_host_memory_use();
    return eval_result<this_type>(std::move(result));
  }

  /// This value on disk: written tile by tile from the expression of the
  /// value (a pending view is applied on the way, not materialized first).
  [[nodiscard]] ResultPtr on_disk() const override {
    using disk_array_type = TA::DiskArray<typename ArrayT::value_type,
                                          typename ArrayT::policy_type>;
    auto const ann = dummy_annot();
    disk_array_type d;
    with_expr(ann, [&](auto&& e) {
      detail::assign_on(d, ann, e,
                        detail::keyed_pmap_like(view_base(), logical_trange(),
                                                base_view().perm));
    });
    return eval_result<ResultOnDiskTA<this_type, ArrayT>>(std::move(d), ann);
  }

  /// A batch slice is a pending view: the tile block of logical \p mode that
  /// covers `[elem_lo, elem_hi)` (tile-aligned, see slice_bounds_to_tiles),
  /// intersected with the block this result already is. No tile is copied;
  /// the signs, the phase, the conjugation and the relabeling stay pending.
  [[nodiscard]] ResultPtr slice_mode(std::size_t mode, std::size_t elem_lo,
                                     std::size_t elem_hi) const override {
    ::sequant::detail::note_slice();
    auto const& base = view_base();
    auto view = base_view();
    auto const s = view.stored_mode(mode);
    auto const [tile_lo, tile_hi] =
        detail::slice_bounds_to_tiles(base.trange().dim(s), elem_lo, elem_hi);
    if (view.blk_lo.empty()) {
      auto const rank = base.trange().rank();
      view.blk_lo.assign(rank, 0);
      view.blk_hi.resize(rank);
      for (std::size_t d = 0; d < rank; ++d)
        view.blk_hi[d] = base.trange().dim(d).tile_extent();
    }
    SEQUANT_ASSERT(tile_lo >= view.blk_lo[s] && tile_hi <= view.blk_hi[s] &&
                   "slice_mode: the slice must lie within the block this "
                   "result already is");
    view.blk_lo[s] = tile_lo;
    view.blk_hi[s] = tile_hi;
    return eval_result<this_type>(base, std::move(view), view_origin());
  }

  /// A doublet slice (Result::slice_mode_doublet) is a pending view, as a
  /// batch slice is: of an alias of this value's tiles (detail::doublet_alias)
  /// whose logical mode \p mode holds the tiles of `[elem_lo, elem_hi)` at
  /// their element coordinates followed by those of
  /// `[elem_lo + shift, elem_hi + shift)` re-based to begin at `elem_hi` (the
  /// mode begins at `elem_lo`, its extent `2 (elem_hi - elem_lo)`); every
  /// other mode keeps its element coordinates, the block this result already
  /// is along it cut into the alias. No tile is copied; the relabeling, the
  /// conjugation, the factor and the half-signs stay pending. The view holds
  /// this value's array (or its parent's tiles' owner) as a batch slice
  /// holds its parent, and is accounted alike (measured_size_in_bytes()).
  /// \throw Exception if the two ranges are not two disjoint, tile-aligned,
  ///        congruently tiled blocks of the mode (within the block this
  ///        result already is along it; detail::doublet_tiles)
  [[nodiscard]] ResultPtr slice_mode_doublet(std::size_t mode,
                                             std::size_t elem_lo,
                                             std::size_t elem_hi,
                                             std::size_t shift) const override {
    ::sequant::detail::note_slice();
    view_type view = base_view();
    ArrayT joined =
        detail::doublet_alias(view_base(), view, mode, elem_lo, elem_hi, shift,
                              "ResultTensorTA::slice_mode_doublet");
    return eval_result<this_type>(std::move(joined), std::move(view),
                                  tile_owner());
  }

  /// A half of a doublet block (Result::doublet_half) is a pending view, as
  /// a batch slice is: the first or the second half of the tiles of logical
  /// \p mode in the block this result is along it, at their element
  /// coordinates (detail::half_view). No tile is copied; the relabeling, the
  /// conjugation and the factor stay pending, and a half-sign on the mode (a
  /// doublet block's image carries one on its down half) becomes a factor.
  /// \throw Exception if \p half is not 0 or 1, or if the mode is not two
  ///        congruently tiled halves
  [[nodiscard]] ResultPtr doublet_half(std::size_t mode,
                                       std::size_t half) const override {
    ::sequant::detail::note_slice();
    auto v = detail::half_view(view_base().trange(), base_view(), mode, half,
                               "ResultTensorTA::doublet_half");
    return eval_result<this_type>(view_base(), std::move(v), view_origin());
  }

  /// The doublet block joined from this value, its up half, and \p down
  /// (Result::join_doublet), held: an alias of the two values' tiles
  /// (detail::join_alias), on the ranks that hold them. A held value's tiles
  /// are shared; a pending view is applied first, into an array of its own
  /// (a copy), so the block never shares a tile with a value it was read
  /// from.
  /// \throw Exception if \p down is not a result of this type or is not
  ///        laid out as this value is, along \p mode congruently
  [[nodiscard]] ResultPtr join_doublet(Result const& down,
                                       std::size_t mode) const override {
    constexpr std::string_view who = "ResultTensorTA::join_doublet";
    if (!down.is<this_type>())
      throw Exception(std::string(who) +
                      ": the down half is not a result of this type");
    ArrayT const up = applied_value();
    ArrayT const dn = static_cast<this_type const&>(down).applied_value();
    return eval_result<this_type>(detail::join_alias(up, dn, mode, who));
  }

  /// The norm of the pending view is its expression's, without the
  /// half-signs (they change no element's modulus), times the modulus of its
  /// factor: nothing is materialized.
  [[nodiscard]] double norm2() const override {
    if (has_value()) return detail::ta_norm2(Result::get<ArrayT>());
    if constexpr (requires(ArrayT const& a) {
                    { TA::squared_norm(a) } -> std::convertible_to<double>;
                  })
      return std::abs(view_.scale) * view_expr(dummy_annot(), [](auto&& e) {
               return static_cast<double>(e.norm().get());
             });
    else
      return -1.0;
  }
  [[nodiscard]] std::string layout_desc() const override {
    return detail::ta_trange_string(logical_trange());
  }
  [[nodiscard]] std::string tile_diff(Result const& other) const override {
    if (!other.is<this_type>()) return "(kind mismatch)";
    return detail::ta_tile_diff(applied_value(),
                                other.as<this_type>().applied_value());
  }

  /// Scatter \p block into this result's value (materialized first if this
  /// result is a pending view: a scatter writes, and a view must not write
  /// through to its parent). The block may itself be a pending view: it is
  /// folded into the assignment.
  void write_into_slice(Result const& block, std::size_t mode,
                        std::size_t block_lo, std::size_t block_hi) override {
    SEQUANT_ASSERT(block.is<this_type>());
    auto const& b = static_cast<this_type const&>(block);
    auto& dest = get<ArrayT>();
    auto const rank = dest.trange().rank();
    SEQUANT_ASSERT(mode < rank);
    auto const [tile_lo, tile_hi] = detail::slice_bounds_to_tiles(
        dest.trange().dim(mode), block_lo, block_hi);
    container::svector<std::size_t> lo(rank, 0), hi(rank);
    for (std::size_t d = 0; d < rank; ++d)
      hi[d] = dest.trange().dim(d).tile_extent();
    lo[mode] = tile_lo;
    hi[mode] = tile_hi;
    SEQUANT_ASSERT(b.logical_trange() ==
                       detail::logical_trange(dest.trange(), {}, lo, hi) &&
                   "write_into_slice: the block's layout is not the "
                   "destination sub-block's");
    auto const annot = dummy_annot();
    // preserve_lobound on the destination sub-block: the source block shares
    // its element coordinates (see write_array_into_mode)
    auto const t0 = std::chrono::steady_clock::now();
    b.with_expr(annot, [&](auto&& be) {
      dest(annot).block(lo, hi, TA::preserve_lobound) = be;
    });
    ::sequant::detail::drain_lazy_cleanup(dest);
    detail::log_batch_op("Scatter", std::chrono::steady_clock::now() - t0, dest,
                         annot + " mode=" + std::to_string(mode) + " tiles=[" +
                             std::to_string(tile_lo) + "," +
                             std::to_string(tile_hi) + ")");
    log_ta_tensor_host_memory_use();
  }

  /// Scatter the doublet block \p block (Result::write_into_slice_doublet):
  /// the first half of its mode \p mode into the tiles of
  /// `[block_lo, block_hi)`, the second half into those of
  /// `[block_lo + shift, block_hi + shift)`, each as write_into_slice()
  /// writes a block (this result materialized first if it is a pending view;
  /// the block may be one, each half folded into its assignment, which
  /// re-bases the second half's tiles).
  /// \throw Exception if the two ranges are not a doublet block of the mode
  ///        (detail::doublet_tiles) or \p block is not laid out as one
  void write_into_slice_doublet(Result const& block, std::size_t mode,
                                std::size_t block_lo, std::size_t block_hi,
                                std::size_t shift) override {
    constexpr std::string_view who = "ResultTensorTA::write_into_slice_doublet";
    if (!block.is<this_type>())
      throw Exception(std::string(who) +
                      ": the block is not a result of this type");
    auto const& b = static_cast<this_type const&>(block);
    auto& dest = get<ArrayT>();
    auto const t = detail::doublet_tiles_of_mode(dest.trange(), mode, block_lo,
                                                 block_hi, shift, who);
    detail::check_doublet_layout(b.logical_trange(), dest.trange(), mode, t,
                                 block_lo, block_hi, shift, who);
    auto const halves = b.doublet_halves(mode);
    auto const annot = dummy_annot();
    auto const t0 = std::chrono::steady_clock::now();
    for (std::size_t h = 0; h != 2; ++h) {
      auto const [lo, hi] =
          detail::tile_block(dest.trange(), mode, t[2 * h], t[2 * h + 1]);
      static_cast<this_type const&>(*halves[h])
          .with_expr(annot, [&](auto&& be) {
            dest(annot).block(lo, hi, TA::preserve_lobound) = be;
          });
    }
    ::sequant::detail::drain_lazy_cleanup(dest);
    detail::log_batch_op("Scatter", std::chrono::steady_clock::now() - t0, dest,
                         annot + " mode=" + std::to_string(mode) + " tiles=[" +
                             std::to_string(t[0]) + "," + std::to_string(t[1]) +
                             ")+[" + std::to_string(t[2]) + "," +
                             std::to_string(t[3]) + ")");
    log_ta_tensor_host_memory_use();
  }

  [[nodiscard]] ResultPtr prod(Result const& other,
                               std::array<std::any, 3> const& annot,
                               DeNest DeNestFlag) const override {
    auto const a = annot_wrap{annot};

    if (other.is<ResultScalar<numeric_type>>()) {
      // Scaling is a pending view: the factor is folded into the view, and
      // so is the relabelling from the operand's to the result's modes.
      auto scalar = other.get<numeric_type>();

      detail::log_ta(a.lannot, " * ", scalar, " = ", a.this_annot, "\n");

      view_type v = relabeled(a.lannot, a.this_annot);
      v.scale *= scalar;
      return with_view(std::move(v));
    }

    if (a.this_annot.empty()) {
      // the dot product reduces the two TA expressions, which carry the
      // pending transforms: neither operand's view is materialized; the
      // operands' factors multiply the number
      SEQUANT_ASSERT(other.is<this_type>());
      // half-signs: every label is contracted, so they cancel or go onto
      // the smaller operand (detail::move_signs)
      auto const& od0 = static_cast<this_type const&>(other);
      detail::PlacementSizes<this_type, this_type> sz(*this, od0);
      auto const mv = detail::move_signs(
          *this, a.lannot, od0, a.rannot, a.this_annot, [&] { return sz.x(); },
          [&] { return sz.y(); });
      this_type const& lx = mv.x ? static_cast<this_type const&>(*mv.x) : *this;
      this_type const& od = mv.y ? static_cast<this_type const&>(*mv.y) : od0;
      numeric_type const d = detail::with_flat_product_operands(
          lx, a.lannot, od, a.rannot,
          [](numeric_type factor, auto&& le, auto&& re) -> numeric_type {
            numeric_type const v = TA::dot(le, re);
            return factor * v;
          });
      ::sequant::detail::drain_lazy_cleanup(view_base());
      ::sequant::detail::drain_lazy_cleanup(od.view_base());

      detail::log_ta(a.lannot, " * ", a.rannot, " = ", d, "\n");

      log_ta_tensor_host_memory_use();
      return eval_result<ResultScalar<numeric_type>>(d);
    }

    if (!other.is<this_type>()) {
      // a nested operand takes the product (nested x flat, in either order)
      auto annot_swap = annot;
      std::swap(annot_swap[0], annot_swap[1]);
      return other.prod(*this, annot_swap, DeNestFlag);
    }

    auto const& o = static_cast<this_type const&>(other);
    detail::log_ta(a.lannot, " * ", a.rannot, " = ", a.this_annot, "\n");
    return product(o, a, nullptr);
  }

  /// The product of this and \p o (flat, \p a naming a result), the
  /// result's shape \p *shape imposed if given. The product is a TiledArray
  /// expression -- the expression layer handles contractions, Hadamard and
  /// general products natively -- so an operand that is a pending view
  /// (block, relabel, conjugation, phase) is taken as is. The half-signs of
  /// the larger signed operand move onto the smaller one and the result
  /// (detail::move_signs). The product is computed and left where its key says
  /// (detail::keyed_product_placement()), its operands moved to their owners
  /// first if they are to be (detail::moves_operands_to_owners()).
  [[nodiscard]] ResultPtr product(this_type const& o, annot_wrap const& a,
                                  TA::SparseShape<float> const* shape) const {
    if (detail::moves_operands_to_owners(a.lannot, a.rannot, a.this_annot)) {
      move_to_owners(a.lannot);
      o.move_to_owners(a.rannot);
    }
    auto const mv =
        detail::move_signs(*this, a.lannot, o, a.rannot, a.this_annot);
    this_type const& lx = mv.x ? static_cast<this_type const&>(*mv.x) : *this;
    this_type const& ly = mv.y ? static_cast<this_type const&>(*mv.y) : o;
    ArrayT result;
    try {
      detail::with_flat_product_operands(
          lx, a.lannot, ly, a.rannot,
          [&](numeric_type factor, auto&& le, auto&& re) {
            detail::assign_placed_product(
                result, a.this_annot, factor * (le * re), shape,
                detail::placement_of_operands(lx, a.lannot, ly, a.rannot,
                                              a.this_annot));
          });
    } catch (std::exception const& ex) {
      throw std::runtime_error("TA product failed: " + std::string(ex.what()) +
                               " | " + a.lannot + " * " + a.rannot + " -> " +
                               a.this_annot + " | A extents " + extents() +
                               " B extents " + o.extents());
    }
    // the signs moved onto the result: in place, on its own fresh tiles
    detail::apply_in_place(result, mv.result_modes, mv.result_bounds, {});
    ::sequant::detail::drain_lazy_cleanup(result);
    log_ta_tensor_host_memory_use();
    return eval_result<this_type>(std::move(result));
  }

 public:
  /// The product with the flat \p other, \p annot naming a result, with the
  /// result's shape \p shape imposed (the result computed and stored only
  /// over it, see apply_shaped_product): the half-signs placed as by prod(),
  /// the shape imposed on the TiledArray expression. Null for any other
  /// operand (a nested one takes a shaped product with this as its flat
  /// operand).
  [[nodiscard]] ResultPtr shaped_prod(
      Result const& other, std::array<std::any, 3> const& annot,
      TA::SparseShape<float> const& shape) const {
    annot_wrap const a{annot};
    if (a.this_annot.empty() || !other.is<this_type>()) return nullptr;
    detail::log_ta(a.lannot, " * ", a.rannot, " = ", a.this_annot,
                   " (shaped)\n");
    return product(static_cast<this_type const&>(other), a, &shape);
  }

 private:
  /// The contraction of this tensor with a Kronecker delta over exactly one
  /// mode, the other mode of the delta left in the result, is this tensor
  /// with that mode renamed and its elements moved to the range of the other
  /// mode: a pending view if that mode is tiled as the contracted one is,
  /// else this tensor retiled (TA::retile). The delta need not be tiled as
  /// this tensor is. Everything else is prod(), for which the contracted
  /// mode of the delta must be tiled as that mode of this tensor is:
  /// - a delta that is not a flat array, or that carries a factor;
  /// - a contraction over both modes of the delta, or over none;
  /// - a product that keeps the contracted mode, or sums over another one;
  /// - a delta whose contracted mode does not cover the elements that the
  ///   mode of this tensor does;
  /// - a delta that is not ones where the element coordinates of its modes
  ///   are equal and zeros elsewhere (detail::is_kronecker_delta_once()).
  [[nodiscard]] ResultPtr prod_with_kronecker(
      Result const& delta, std::array<std::any, 3> const& annot,
      DeNest DeNestFlag) const override {
    auto const a = annot_wrap{annot};
    if (!delta.is<this_type>()) return prod(delta, annot, DeNestFlag);
    auto const t_labels = detail::outer_annot_labels(a.lannot);
    auto const delta_labels = detail::outer_annot_labels(a.rannot);
    auto const result_labels = detail::outer_annot_labels(a.this_annot);
    SEQUANT_ASSERT(delta_labels.size() == 2);
    auto const has = [](auto const& labels, auto const& label) {
      return ranges::find(labels, label) != ranges::end(labels);
    };
    // the mode of the delta that this tensor has, and the one it has not
    std::size_t const shared = has(t_labels, delta_labels[0]) ? 0 : 1;
    auto const& from = delta_labels[shared];
    auto const& to = delta_labels[1 - shared];
    if (!has(t_labels, from) || has(t_labels, to) ||
        result_labels.size() != t_labels.size() || has(result_labels, from) ||
        !has(result_labels, to))
      return prod(delta, annot, DeNestFlag);
    auto const mode = static_cast<std::size_t>(ranges::find(t_labels, from) -
                                               ranges::begin(t_labels));

    // the delta must be the array of ones on the diagonal, over the elements
    // of the contracted mode
    auto const& d = delta.as<this_type>();
    auto const delta_trange = d.logical_trange();
    if (d.scale() != numeric_type(1) ||
        delta_trange.dim(shared).elements_range() !=
            logical_trange().dim(mode).elements_range())
      return prod(delta, annot, DeNestFlag);
    // a matrix that selects the elements of a subspace numbered apart from
    // its space has these ranges too, so the values are read as well
    if (!detail::is_kronecker_delta_once(d.applied_value())) {
      detail::log_ta("the Kronecker delta ", a.rannot,
                     " is not ones where the element coordinates of its "
                     "modes are equal: contracted as any matrix\n");
      return prod(delta, annot, DeNestFlag);
    }

    detail::log_ta(a.lannot, " * ", a.rannot, " = ", a.this_annot, "\n");

    std::string renamed;
    for (std::size_t m = 0; m != t_labels.size(); ++m) {
      if (m) renamed += ',';
      renamed += m == mode ? to : t_labels[m];
    }
    // nothing moves if the other mode of the delta is tiled as the
    // contracted mode is: a pending view, as a permutation is
    if (delta_trange.dim(1 - shared) == logical_trange().dim(mode))
      return with_view(relabeled(renamed, a.this_annot));

    auto const value = applied_value();
    // TA::retile reads the tiles of its source as they are: none may be
    // pending
    value.world().gop.fence();
    ::sequant::detail::note_fence();
    std::vector<TA::TiledRange1> dims(value.trange().begin(),
                                      value.trange().end());
    dims[mode] = delta_trange.dim(1 - shared);
    TA::TiledRange const target(dims.begin(), dims.end());
    ArrayT retiled = TA::retile(value, target);
    ::sequant::detail::wait_for_lazy_cleanup(retiled);
    log_ta_tensor_host_memory_use();

    auto result = eval_result<this_type>(std::move(retiled));
    return renamed == a.this_annot
               ? result
               : result->permute({std::any{renamed}, std::any{a.this_annot}});
  }

  /// A phase is a pending view: the factor rides on the view; a consumer
  /// folds it in through with_expr() or hoists it (with_unscaled_expr()).
  [[nodiscard]] ResultPtr mult_by_phase(std::int8_t factor) const override {
    view_type v = base_view();
    v.scale *= numeric_type(factor);
    return with_view(std::move(v));
  }

  /// Deep copy: \c TA::DistArray's own copy is a shallow (reference-counted)
  /// handle onto the same tiles, so an in-place accumulation into the copy
  /// would be seen by every other holder -- \c TA::clone allocates and copies
  /// the tiles. A pending view is applied into the copy directly, which is
  /// the one allocation either way.
  [[nodiscard]] ResultPtr clone() const override {
    auto const t0 = std::chrono::steady_clock::now();
    auto res = eval_result<this_type>(materialize());
    detail::log_batch_op("Clone", std::chrono::steady_clock::now() - t0,
                         res->template get<ArrayT>(), "");
    return res;
  }

  [[nodiscard]] ResultPtr permute(
      std::array<std::any, 2> const& ann) const override {
    auto const pre_annot = std::any_cast<std::string>(ann[0]);
    auto const post_annot = std::any_cast<std::string>(ann[1]);

    detail::log_ta(pre_annot, " = ", post_annot, " (view)\n");

    return with_view(relabeled(pre_annot, post_annot));
  }

  [[nodiscard]] ResultPtr apply_transform(
      CanonTransform t, std::array<std::any, 2> const& ann) const override {
    detail::check_no_time_reversal(t);
    auto const pre_annot = std::any_cast<std::string>(ann[0]);
    auto const post_annot = std::any_cast<std::string>(ann[1]);

    detail::log_ta(post_annot, " = apply_transform(", pre_annot, ") (view)\n");

    view_type v = relabeled(pre_annot, post_annot);
    if constexpr (TA::detail::is_complex_v<numeric_type>)
      if (t.conj) {
        // the value is scale * conj(stored): conjugating it conjugates the
        // factor as well
        v.conj = !v.conj;
        v.scale = std::conj(v.scale);
      }
    v.scale *= numeric_type(t.phase);
    return with_view(std::move(v));
  }

  [[nodiscard]] ResultPtr pow(rational const& exponent) const override {
    auto result = detail::ta_elementwise_pow(get<ArrayT>(), exponent);
    ::sequant::detail::drain_lazy_cleanup(result);
    log_ta_tensor_host_memory_use();
    return eval_result<this_type>(std::move(result));
  }

  [[nodiscard]] ResultPtr broadcast(
      std::array<std::any, 2> const& ann,
      container::svector<ResultPtr> const& new_mode_ranges) const override {
    auto const pre_annot = std::any_cast<std::string>(ann[0]);
    auto const post_annot = std::any_cast<std::string>(ann[1]);
    detail::log_ta(post_annot, " = broadcast(", pre_annot, ")\n");
    auto result = detail::ta_broadcast(get<ArrayT>().world(), &get<ArrayT>(),
                                       numeric_type{}, pre_annot, post_annot,
                                       new_mode_dims(new_mode_ranges));
    ::sequant::detail::drain_lazy_cleanup(result);
    log_ta_tensor_host_memory_use();
    return eval_result<this_type>(std::move(result));
  }

  [[nodiscard]] ResultPtr broadcast_scalar(
      Result const& scalar, std::array<std::any, 2> const& ann,
      container::svector<ResultPtr> const& new_mode_ranges) const override {
    if (!scalar.is<ResultScalar<numeric_type>>())
      throw Exception("broadcast: the scalar's type is not this array's");
    auto const post_annot = std::any_cast<std::string>(ann[1]);
    detail::log_ta(post_annot, " = broadcast(", scalar.get<numeric_type>(),
                   ")\n");
    auto result = detail::ta_broadcast<ArrayT>(
        get<ArrayT>().world(), nullptr, scalar.get<numeric_type>(),
        std::string{}, post_annot, new_mode_dims(new_mode_ranges));
    ::sequant::detail::drain_lazy_cleanup(result);
    log_ta_tensor_host_memory_use();
    return eval_result<this_type>(std::move(result));
  }

  /// Accumulate \p other into this result's value (materialized first if this
  /// result is a pending view: an accumulation writes, and a view must not
  /// write through to its parent). The operand may be a pending view.
  void add_inplace(Result const& other) override {
    SEQUANT_ASSERT(other.is<this_type>());
    auto const& o = static_cast<this_type const&>(other);

    auto& t = get<ArrayT>();
    SEQUANT_ASSERT(t.trange() == o.logical_trange());
    auto ann = TA::detail::dummy_annotation(t.trange().rank());

    detail::log_ta(ann, " += ", ann, "\n");

    auto const t0 = std::chrono::steady_clock::now();
    o.with_expr(ann, [&](auto&& oe) { t(ann) += oe; });
    ::sequant::detail::drain_lazy_cleanup(t);
    detail::log_batch_op("Accumulate", std::chrono::steady_clock::now() - t0, t,
                         ann);
    log_ta_tensor_host_memory_use();
  }

  [[nodiscard]] ResultPtr symmetrize() const override {
    return eval_result<this_type>(detail::column_symmetrize_ta(get<ArrayT>()));
  }

  [[nodiscard]] ResultPtr antisymmetrize(size_t bra_rank) const override {
    return eval_result<this_type>(
        detail::particle_antisymmetrize_ta(get<ArrayT>(), bra_rank));
  }

 private:
  /// the TiledRange1 of each rank-1 range Result::broadcast receives
  [[nodiscard]] static container::svector<TA::TiledRange1> new_mode_dims(
      container::svector<ResultPtr> const& new_mode_ranges) {
    container::svector<TA::TiledRange1> dims;
    dims.reserve(new_mode_ranges.size());
    for (auto const& r : new_mode_ranges) {
      if (!r->is<this_type>())
        throw Exception(
            "broadcast: a mode range is not of this array's type; the "
            "BackendArrayOps must build arrays of the evaluated type");
      SEQUANT_ASSERT(r->get<ArrayT>().trange().rank() == 1);
      dims.push_back(r->get<ArrayT>().trange().dim(0));
    }
    return dims;
  }

  [[nodiscard]] std::size_t size_in_bytes() const final {
    if (Logger::instance().eval.level == 0)
      return 0;  // size_of disabled untraced: it is collective
    return measured_size_in_bytes();
  }

  /// the bytes the value holds: the held array's, or the parent's when this
  /// pending view is its sole holder (0 while any rank holds another handle to
  /// the parent: the storage is counted once, on the holder). A tracer charges
  /// a view 0 allocated bytes through is_buffer_alias(). A doublet slice
  /// counts as a view of the array whose tiles its parent aliases
  /// (tile_owner()).
  [[nodiscard]] std::size_t measured_size_in_bytes() const final {
    auto const& v = tile_owner();
    // one collective for both the bytes and the sole-holder test: whether a
    // rank still holds another handle to the parent (a deferred deleter, a
    // task in flight) can differ between ranks, and the bytes are counted
    // only if no rank does
    std::array<std::size_t, 2> buf{
        TA::size_of<TA::MemorySpace::Host>(v),
        (has_value() || v.is_unique()) ? std::size_t{0} : 1};
    v.world().gop.sum(buf.data(), 2);
    return buf[1] ? 0 : buf[0];
  }
};

namespace detail {
/// \return the bytes this rank's tiles of the nested array \p arr hold,
///         counting each inner cell's storage once however many cells view it
///
/// A pair-mirrored leaf stores its K <= L tiles and gives each L > K tile
/// cells that are shallow views of its partner's cells (a diagonal tile's
/// i > j cells view its (j, i) cells). TA::size_of prices a view by its volume
/// once per tile it appears in, so it overstates such an array by the
/// mirrored share; this walk takes TA::size_of's count of each tile and gives
/// back the storage of every cell whose buffer an earlier cell already
/// brought in (the view object itself stays counted). Storage no cell of the
/// array references any more (a mirrored diagonal tile keeps its partner's
/// slab alive, i > j cells included) is not seen and not counted.
template <typename ArrayT>
std::size_t nested_bytes_held(ArrayT const& arr) {
  using tile_type = typename ArrayT::value_type;
  constexpr auto S = TA::MemorySpace::Host;
  std::size_t bytes = TA::size_of<S>(arr.shape());
  std::unordered_set<void const*> seen;
  for (auto const& tile_ref : arr) {
    tile_type const& tile = tile_ref.get();
    bytes += TA::size_of<S>(tile);
    for (auto const& cell : tile) {
      if (cell.empty()) continue;
      if (!seen.insert(static_cast<void const*>(cell.data())).second)
        bytes -= TA::size_of<S>(cell) - sizeof(cell);
    }
  }
  return bytes;
}
}  // namespace detail

template <typename ArrayT,
          typename = std::enable_if_t<
              TA::detail::is_tensor_of_tensor_v<typename ArrayT::value_type>>>
class ResultTensorOfTensorTA final : public Result {
 public:
  using Result::id_t;
  using numeric_type = typename ArrayT::numeric_type;
  using view_type = detail::ArrayView<numeric_type>;

  explicit ResultTensorOfTensorTA(ArrayT arr) : Result{std::move(arr)} {}

  /// a view of \p parent with \p view pending (see the flat result): a tile
  /// block over the OUTER modes, an outer and an inner relabeling, a
  /// conjugation, a factor, and the half-signs on outer modes
  ResultTensorOfTensorTA(ArrayT parent, view_type view)
      : Result{}, parent_(std::move(parent)), view_(std::move(view)) {
    SEQUANT_ASSERT(parent_.is_initialized());
    detail::fill_signed_bounds(parent_.trange(), view_.signed_halves,
                               view_.signed_bounds);
  }

  /// a view of \p parent with \p view pending, \p parent an alias of some of
  /// the tiles of \p origin (a doublet slice; see the flat result's)
  ResultTensorOfTensorTA(ArrayT parent, view_type view, ArrayT origin)
      : ResultTensorOfTensorTA(std::move(parent), std::move(view)) {
    origin_ = std::move(origin);
  }

  [[nodiscard]] bool is_view() const noexcept { return !has_value(); }

  [[nodiscard]] bool is_buffer_alias() const noexcept override {
    return !has_value();
  }

  [[nodiscard]] view_type const& view() const noexcept { return view_; }

  /// the rank of the inner tensors, read from a populated inner tile of the
  /// array this result stands for (detail::tot_inner_rank(), a
  /// world-collective reduction) and memoized once known; 0 while every inner
  /// tile is empty
  [[nodiscard]] std::size_t inner_rank() const {
    if (inner_rank_) return *inner_rank_;
    auto const r = detail::tot_inner_rank(view_base());
    if (r > 0) inner_rank_ = r;
    return r;
  }
  void note_inner_rank(std::size_t r) const noexcept { inner_rank_ = r; }

  /// the OUTER tiled range of the value this result stands for, with the
  /// pending block cut and the outer modes relabeled; never materializes
  [[nodiscard]] TA::TiledRange logical_trange() const {
    if (has_value()) return Result::get<ArrayT>().trange();
    return detail::logical_trange(parent_.trange(), view_.perm, view_.blk_lo,
                                  view_.blk_hi);
  }

  [[nodiscard]] std::string trange_annot() const override {
    return detail::ta_trange_string(logical_trange()) +
           detail::ta_placement_tag(view_base(), !has_value());
  }

  /// Moves the array this result holds to the owners of its keys and holds it
  /// there (see the flat result's move_to_owners())
  void move_to_owners(std::string const& annot) const {
    if (!has_value()) return;
    if (auto moved = detail::moved_to_owners(Result::get<ArrayT>(), annot))
      reset_value(std::move(*moved));
  }

  /// whether the array whose tiles an expression of this result reads is
  /// kept on a detail::KeyedPmap (see the flat result's on_keyed_pmap())
  [[nodiscard]] bool on_keyed_pmap() const {
    return detail::is_keyed(view_base());
  }

  /// \return whether this result is a pending view of a tile block
  [[nodiscard]] bool is_block_view() const noexcept {
    return !has_value() && !view_.blk_lo.empty();
  }

  /// \return the KeyedPmap of this result's value (logical annotation
  ///         \p annot) laid out as the annotation \p target orders its outer
  ///         modes, keyed as the array it reads (detail::keyed_pmap_like());
  ///         null if that array is not kept by key or placement by key is
  ///         not in effect
  [[nodiscard]] std::shared_ptr<TA::Pmap const> keyed_pmap_in(
      std::string const& annot, std::string const& target) const {
    if (!detail::keyed_placement_in_effect() || !on_keyed_pmap())
      return nullptr;
    auto const from = detail::outer_annot_labels(annot);
    auto const tr = logical_trange();
    auto const v = base_view();
    container::svector<std::size_t> to(from.size());
    for (std::size_t s = 0; s != to.size(); ++s) {
      auto const pos = find_position(detail::outer_annot_labels(target),
                                     from[v.perm.empty() ? s : v.perm[s]]);
      SEQUANT_ASSERT(pos);
      to[s] = *pos;
    }
    return detail::keyed_pmap_like(
        view_base(), detail::result_outer_trange(tr, annot, tr, annot, target),
        to);
  }

  /// the STORED annotation for the logical nested annotation \p logical
  [[nodiscard]] std::string translate(std::string const& logical) const {
    if (has_value()) return logical;
    return detail::stored_annot_nested(logical, view_.perm, view_.iperm);
  }

  /// Hands \p f the TiledArray expression of this result's value for the
  /// nested logical annotation \p annot (`outer;inner`); see
  /// ResultTensorTA::with_expr: the block over the outer modes, the outer and
  /// the inner relabeling, the conjugation and the factor folded in. A view
  /// with half-signs is materialized first.
  template <typename F>
  decltype(auto) with_expr(std::string const& annot, F&& f) const {
    return with_expr_scaled_by(annot, numeric_type(1), std::forward<F>(f));
  }

  /// with_expr() scaled by \p extra on top of the view's own factor (see
  /// ResultTensorTA::with_expr_scaled_by)
  template <typename F>
  decltype(auto) with_expr_scaled_by(std::string const& annot,
                                     numeric_type extra, F&& f) const {
    auto const factor = extra * scale();
    return with_unscaled_expr(annot, [&](auto&& e) -> decltype(auto) {
      if (factor == numeric_type(1)) return std::forward<F>(f)(e);
      return std::forward<F>(f)(factor * e);
    });
  }

  /// the factor of the pending view (see ResultTensorTA::scale)
  [[nodiscard]] numeric_type scale() const {
    if (!has_value() && view_.needs_copy()) ensure_materialized();
    return has_value() ? numeric_type(1) : view_.scale;
  }

  /// with_expr() without the factor (see ResultTensorTA::with_unscaled_expr).
  /// The parent is handed over as a const array, which makes the block a view
  /// in TiledArray (see ResultTensorTA::with_unscaled_expr).
  template <typename F>
  decltype(auto) with_unscaled_expr(std::string const& annot, F&& f) const {
    if (!has_value() && view_.needs_copy()) ensure_materialized();
    if (has_value()) return std::forward<F>(f)(Result::get<ArrayT>()(annot));
    return view_expr(annot, std::forward<F>(f));
  }

  // --- the half-sign move protocol (detail::move_signs) ---
  [[nodiscard]] bool outer_signed() const noexcept {
    return !has_value() && !view_.signed_halves.empty();
  }
  [[nodiscard]] container::svector<std::size_t> const& signed_modes()
      const noexcept {
    return view_.signed_halves;
  }
  [[nodiscard]] container::svector<std::int64_t> const& signed_bounds()
      const noexcept {
    return view_.signed_bounds;
  }
  [[nodiscard]] container::svector<std::string> outer_stored_labels(
      std::string const& annot) const {
    return detail::split_labels(detail::outer_part(translate(annot)));
  }
  [[nodiscard]] container::svector<std::size_t> outer_perm() const {
    return base_view().perm;
  }
  [[nodiscard]] std::size_t logical_volume() const {
    return logical_trange().elements_range().volume();
  }
  [[nodiscard]] ResultPtr with_signs(
      container::svector<std::size_t> const& modes,
      container::svector<std::int64_t> const& bounds) const {
    view_type v = base_view();
    for (std::size_t k = 0; k < modes.size(); ++k) {
      v.signed_halves.push_back(modes[k]);
      v.signed_bounds.push_back(bounds[k]);
    }
    return with_view(std::move(v));
  }
  [[nodiscard]] ResultPtr without_signs() const {
    view_type v = base_view();
    v.signed_halves.clear();
    v.signed_bounds.clear();
    return with_view(std::move(v));
  }

  // --- the inner half maps (detail::place_inner_maps) ---
  /// the pending half maps of the inner modes, one per STORED inner mode
  /// (empty = none)
  [[nodiscard]] container::svector<detail::HalfMap> inner_maps() const {
    return base_view().inner_maps;
  }
  /// the inner labels of the STORED array for the logical annotation
  /// \p annot
  [[nodiscard]] container::svector<std::string> inner_stored_labels(
      std::string const& annot) const {
    auto const stored = translate(annot);
    auto const semi = stored.find(';');
    if (semi == std::string::npos) return {};
    return detail::split_labels(stored.substr(semi + 1));
  }
  /// this result's view with the inner half maps \p maps (one per STORED
  /// inner mode; empty = none) in place of its own, and its factor times
  /// \p factor, as a result
  [[nodiscard]] ResultPtr with_inner_maps(
      container::svector<detail::HalfMap> maps,
      numeric_type factor = numeric_type(1)) const {
    view_type v = base_view();
    v.inner_maps = detail::any_half_map(maps)
                       ? std::move(maps)
                       : container::svector<detail::HalfMap>{};
    v.scale *= factor;
    return with_view(std::move(v));
  }
  /// \return the number of elements of the value, inner cells counted
  ///         (collective: a sum over the ranks); the size a placement of half
  ///         maps compares
  [[nodiscard]] double element_count() const {
    auto const& arr = view_base();
    auto const& tiles = arr.trange().tiles_range();
    auto const& vw = base_view();
    double n = 0;
    for (auto it = arr.pmap()->begin(); it != arr.pmap()->end(); ++it) {
      auto const ord = *it;
      if (arr.is_zero(ord)) continue;
      if (!vw.blk_lo.empty()) {
        auto const idx = tiles.idx(ord);
        bool inside = true;
        for (std::size_t m = 0; m < vw.blk_lo.size(); ++m)
          inside = inside && static_cast<std::size_t>(idx[m]) >= vw.blk_lo[m] &&
                   static_cast<std::size_t>(idx[m]) < vw.blk_hi[m];
        if (!inside) continue;
      }
      auto const tile = arr.find(ord).get();
      for (std::size_t c = 0; c != tile.range().volume(); ++c)
        n += static_cast<double>(tile.data()[c].size());
    }
    arr.world().gop.sum(n);
    return n;
  }

  /// \brief The time reversal of this value as a view, composed with this
  ///        result's own pending view, nothing copied.
  ///
  /// \p alias `(parent, stored modes) -> array` shares the parent's partner
  /// tiles along the exchanged outer modes (MPQC's kramers_swap_alias_array);
  /// the conjugation, the sign of every Signed outer mode's ⇓ half and the
  /// half exchange of every exchanged inner mode pend on the view (see
  /// ArrayView). A block of the pending view stays: it cuts no exchanged mode
  /// (the caller checks that the exchanged modes are whole). A doublet slice
  /// (slice_mode_doublet()) is whole along its joined mode: its parent, an
  /// alias, holds that mode as [up block | down block], two congruently
  /// tiled halves that are Kramers partners, which \p alias exchanges by
  /// tile count / 2 as it exchanges the halves of a whole mode.
  /// \param outer,inner the half exchanges of the logical outer and inner
  ///        modes; the view's own half-signs and half maps compose with them
  ///        (detail::compose_time_reversal)
  template <typename Alias>
  [[nodiscard]] ResultPtr time_reversed(
      container::svector<HalfExchange> const& outer,
      container::svector<HalfExchange> const& inner, Alias&& alias) const {
    view_type v = base_view();
    ArrayT const& par = view_base();
    auto const swapped =
        detail::compose_time_reversal(v, outer, inner, par.trange());
    ArrayT p = swapped.empty() ? par : alias(par, swapped);
    return noted(
        eval_result<this_type>(std::move(p), std::move(v), view_origin()),
        inner_rank_);
  }

  /// The two halves of this value along its outer logical mode \p mode, a
  /// doublet block (see the flat result's doublet_halves()). A view that
  /// carries half-signs, half maps or an inner relabeling is materialized
  /// first, as write_into_slice() would.
  [[nodiscard]] std::array<ResultPtr, 2> doublet_halves(
      std::size_t mode) const {
    if (!has_value() && (view_.needs_copy() || !view_.iperm.empty()))
      ensure_materialized();
    auto halves =
        detail::view_halves<this_type>(view_base(), base_view(), mode);
    for (auto& h : halves) noted(h, inner_rank_);
    return halves;
  }

 private:
  using this_type = ResultTensorOfTensorTA<ArrayT>;
  using annot_wrap = Annot<std::string>;

  using _inner_tensor_type = typename ArrayT::value_type::value_type;

  // "Regular" (non-nested) companion array for ToT * T products. The OUTER
  // tile type must be a TA::Tensor -- inner tile types like btas::Tensor are
  // only valid as the *innermost* tile.
  using compatible_regular_distarray_type =
      TA::DistArray<TA::Tensor<numeric_type>, typename ArrayT::policy_type>;

  // Only @c that_type type is allowed for ToT * T computation
  using that_type = ResultTensorTA<compatible_regular_distarray_type>;

  mutable ArrayT parent_;
  view_type view_;
  /// the array whose tiles parent_ aliases, of a doublet slice (see the flat
  /// result's origin_)
  mutable ArrayT origin_;
  mutable std::optional<std::size_t> inner_rank_;

  static std::size_t inner_count(std::string const& annot) {
    auto const semi = annot.find(';');
    if (semi == std::string::npos) return 0;
    return detail::split_labels(annot.substr(semi + 1)).size();
  }

  static ResultPtr noted(ResultPtr r, std::optional<std::size_t> rank) {
    static_cast<this_type&>(*r).inner_rank_ = rank;
    return r;
  }

  [[nodiscard]] id_t type_id() const noexcept override {
    return id_for_type<this_type>();
  }

  void fence() const noexcept override {
    view_base().world().gop.fence();
    ::sequant::detail::note_fence();
  }

  [[nodiscard]] ArrayT const& view_base() const {
    return has_value() ? Result::get<ArrayT>() : parent_;
  }
  [[nodiscard]] view_type base_view() const {
    return has_value() ? view_type{} : view_;
  }
  /// see the flat result's view_origin() and tile_owner()
  [[nodiscard]] ArrayT view_origin() const {
    return has_value() ? ArrayT() : origin_;
  }
  [[nodiscard]] ArrayT const& tile_owner() const {
    return !has_value() && origin_.is_initialized() ? origin_ : view_base();
  }
  [[nodiscard]] ResultPtr with_view(view_type v) const {
    return noted(
        eval_result<this_type>(view_base(), std::move(v), view_origin()),
        inner_rank_);
  }

  /// Hands \p f the TiledArray expression of the pending view without its
  /// factor, its half-signs and its half maps: the parent, as a const array,
  /// its outer block cut, its outer and inner modes relabeled for the
  /// logical annotation \p annot, conjugated (see the flat result's).
  /// Never materializes.
  template <typename F>
  decltype(auto) view_expr(std::string const& annot, F&& f) const {
    auto const& parent = std::as_const(parent_);
    auto const stored = translate(annot);
    bool const conj = TA::detail::is_complex_v<numeric_type> && view_.conj;
    auto apply = [&](auto&& e) -> decltype(auto) {
      if constexpr (TA::detail::is_complex_v<numeric_type>)
        if (conj) return std::forward<F>(f)(e.conj());
      return std::forward<F>(f)(e);
    };
    if (view_.blk_lo.empty()) return apply(parent(stored));
    return apply(
        parent(stored).block(view_.blk_lo, view_.blk_hi, TA::preserve_lobound));
  }

  [[nodiscard]] std::string dummy_annot(std::size_t inner) const {
    return TA::detail::dummy_annotation(
        static_cast<unsigned int>(view_base().trange().rank()),
        static_cast<unsigned int>(inner));
  }

  /// the value this result stands for, as a fresh array, in ONE copy (see
  /// the flat result's): the block, the outer and inner relabeling, the
  /// conjugation and the factor in one TiledArray assignment, the half-signs
  /// and the half maps then applied to that array's own tiles in place; or a
  /// deep copy of the held value. A view of an array whose inner tiles are
  /// all empty has no inner rank to annotate a block with; the slice of zero
  /// is zero.
  [[nodiscard]] ArrayT materialize() const {
    if (has_value()) {
      auto c = TA::clone(Result::get<ArrayT>());
      detail::note_copy(c, TACopyKind::clone);
      return c;
    }
    auto const inner = inner_rank();
    if (inner == 0)
      return detail::make_zero_array<ArrayT>(
          view_base().world(), logical_trange(),
          detail::keyed_pmap_like(parent_, logical_trange(), view_.perm));
    auto const ann = dummy_annot(inner);
    auto const t0 = std::chrono::steady_clock::now();
    ArrayT out;
    auto const factor = view_.scale;
    // a view of a value kept by key is applied into an array kept by key
    auto const pmap =
        detail::keyed_pmap_like(parent_, logical_trange(), view_.perm);
    view_expr(ann, [&](auto&& e) {
      if (factor == numeric_type(1))
        detail::assign_on(out, ann, e, pmap);
      else
        detail::assign_on(out, ann, factor * e, pmap);
    });
    if (view_.needs_copy()) {
      // the signed STORED outer modes and the maps of the STORED inner
      // modes, as the logical modes of the copy
      container::svector<std::size_t> modes;
      for (auto const s : view_.signed_halves)
        modes.push_back(view_.perm.empty() ? s : view_.perm[s]);
      container::svector<detail::HalfMap> maps;
      if (detail::any_half_map(view_.inner_maps)) {
        maps.assign(view_.inner_maps.size(), detail::HalfMap{});
        for (std::size_t st = 0; st != view_.inner_maps.size(); ++st)
          maps[view_.iperm.empty() ? st : view_.iperm[st]] =
              view_.inner_maps[st];
      }
      out = detail::changed_in_place(out, modes, view_.signed_bounds, maps);
    }
    detail::note_copy(
        out, view_.needs_copy() ? TACopyKind::image : TACopyKind::view);
    ::sequant::detail::drain_lazy_cleanup(out);
    detail::log_batch_op("Materialize", std::chrono::steady_clock::now() - t0,
                         out, ann);
    log_ta_tensor_host_memory_use();
    return out;
  }

  void ensure_materialized() const override {
    if (has_value()) return;
    reset_value(materialize());
    parent_ = ArrayT();
    origin_ = ArrayT();
  }

  /// the value as an array (materialized if pending)
  [[nodiscard]] ArrayT const& logical_array() const { return get<ArrayT>(); }

  static void compose_perm(container::svector<std::string> const& pre,
                           container::svector<std::string> const& post,
                           container::svector<std::size_t>& cur) {
    if (pre == post) return;
    SEQUANT_ASSERT(pre.size() == post.size());
    container::svector<std::size_t> np(pre.size());
    bool identity = true;
    for (std::size_t s = 0; s < pre.size(); ++s) {
      auto const& label = pre[cur.empty() ? s : cur[s]];
      auto it = std::find(post.begin(), post.end(), label);
      SEQUANT_ASSERT(it != post.end());
      np[s] = static_cast<std::size_t>(it - post.begin());
      if (np[s] != s) identity = false;
    }
    if (identity)
      cur.clear();
    else
      cur = std::move(np);
  }

  [[nodiscard]] view_type relabeled(std::string const& pre,
                                    std::string const& post) const {
    view_type v = base_view();
    auto split = [](std::string const& s) {
      auto const semi = s.find(';');
      return std::pair{
          detail::split_labels(semi == std::string::npos ? s
                                                         : s.substr(0, semi)),
          semi == std::string::npos ? container::svector<std::string>{}
                                    : detail::split_labels(s.substr(semi + 1))};
    };
    auto const [pre_o, pre_i] = split(pre);
    auto const [post_o, post_i] = split(post);
    compose_perm(pre_o, post_o, v.perm);
    compose_perm(pre_i, post_i, v.iperm);
    return v;
  }

  [[nodiscard]] std::string extents() const {
    std::string s = "[";
    // logical_trange() returns by value: keep it alive for the loop
    const auto trange = logical_trange();
    for (auto const& e : trange.elements_range().extent())
      s += std::to_string(e) + ",";
    return s + "]";
  }

  /// the value this result stands for, without storing it: the held value
  /// (shallow), or the pending view applied into a temporary. For read-only
  /// consumers that must not turn a shared view into a held value.
  [[nodiscard]] ArrayT applied_value() const {
    return has_value() ? Result::get<ArrayT>() : materialize();
  }

  /// Allocating addition. For nested arrays an addend whose inner tiles are
  /// all empty acts as the additive identity (the arena nested-tensor
  /// addition the pinned TiledArray provides). A relabeled inner view is
  /// materialized first: the sum takes no inner permutation.
  [[nodiscard]] ResultPtr sum(
      Result const& other,
      std::array<std::any, 3> const& annot) const override {
    SEQUANT_ASSERT(other.is<this_type>());
    auto const& o = static_cast<this_type const&>(other);
    auto const a = annot_wrap{annot};

    detail::log_ta(a.lannot, " + ", a.rannot, " = ", a.this_annot, "\n");

    if (detail::warn_tot_sum_inner()) {
      auto inner = [](std::string const& s) {
        auto p = s.find(';');
        return p == std::string::npos ? std::string{} : s.substr(p + 1);
      };
      const auto li = inner(translate(a.lannot)),
                 ri = inner(o.translate(a.rannot)), ti = inner(a.this_annot);
      if (li != ri || li != ti)
        std::cerr << "[sequant-eval] WARNING: nested sum with mismatched inner "
                     "annotations: "
                  << a.lannot << " + " << a.rannot << " = " << a.this_annot
                  << "\n";
    }
    if (!has_value() && !view_.iperm.empty()) ensure_materialized();
    if (!o.has_value() && !o.view_.iperm.empty()) o.ensure_materialized();

    ArrayT result;
    try {
      with_expr(a.lannot, [&](auto&& le) {
        o.with_expr(a.rannot, [&](auto&& re) {
          detail::assign_on(result, a.this_annot, le + re,
                            detail::keyed_sum_pmap(*this, a.lannot, o, a.rannot,
                                                   a.this_annot));
        });
      });
    } catch (std::exception const& ex) {
      throw std::runtime_error(std::string("TA sum failed: ") + ex.what() +
                               " | " + a.lannot + " + " + a.rannot + " -> " +
                               a.this_annot);
    }
    ::sequant::detail::drain_lazy_cleanup(result);
    log_ta_tensor_host_memory_use();
    return noted(eval_result<this_type>(std::move(result)),
                 inner_count(a.this_annot));
  }

  /// This value on disk (see ResultTensorTA::on_disk). An array whose inner
  /// tiles are all empty has no inner rank to annotate with: it stays in
  /// memory (null), where it costs nothing.
  [[nodiscard]] ResultPtr on_disk() const override {
    using disk_array_type = TA::DiskArray<typename ArrayT::value_type,
                                          typename ArrayT::policy_type>;
    auto const inner = inner_rank();
    if (inner == 0) return nullptr;
    auto const ann = dummy_annot(inner);
    disk_array_type d;
    with_expr(ann, [&](auto&& e) {
      detail::assign_on(d, ann, e,
                        detail::keyed_pmap_like(view_base(), logical_trange(),
                                                base_view().perm));
    });
    return eval_result<ResultOnDiskTA<this_type, ArrayT>>(std::move(d), ann);
  }

  /// A batch slice is a pending view: the tile block of outer \p mode that
  /// covers `[elem_lo, elem_hi)` (tile-aligned, see slice_bounds_to_tiles),
  /// intersected with the block this result already is. No tile is copied;
  /// the inner rank is the parent's.
  [[nodiscard]] ResultPtr slice_mode(std::size_t mode, std::size_t elem_lo,
                                     std::size_t elem_hi) const override {
    ::sequant::detail::note_slice();
    auto const& base = view_base();
    auto view = base_view();
    auto const s = view.stored_mode(mode);
    auto const [tile_lo, tile_hi] =
        detail::slice_bounds_to_tiles(base.trange().dim(s), elem_lo, elem_hi);
    if (view.blk_lo.empty()) {
      auto const rank = base.trange().rank();
      view.blk_lo.assign(rank, 0);
      view.blk_hi.resize(rank);
      for (std::size_t d = 0; d < rank; ++d)
        view.blk_hi[d] = base.trange().dim(d).tile_extent();
    }
    SEQUANT_ASSERT(tile_lo >= view.blk_lo[s] && tile_hi <= view.blk_hi[s] &&
                   "slice_mode: the slice must lie within the block this "
                   "result already is");
    view.blk_lo[s] = tile_lo;
    view.blk_hi[s] = tile_hi;
    return noted(eval_result<this_type>(base, std::move(view), view_origin()),
                 inner_rank_);
  }

  /// A doublet slice (Result::slice_mode_doublet) of outer \p mode is a
  /// pending view of an alias of this value's tiles, as the flat result's
  /// is; the inner rank is the parent's.
  [[nodiscard]] ResultPtr slice_mode_doublet(std::size_t mode,
                                             std::size_t elem_lo,
                                             std::size_t elem_hi,
                                             std::size_t shift) const override {
    ::sequant::detail::note_slice();
    view_type view = base_view();
    ArrayT joined =
        detail::doublet_alias(view_base(), view, mode, elem_lo, elem_hi, shift,
                              "ResultTensorOfTensorTA::slice_mode_doublet");
    return noted(eval_result<this_type>(std::move(joined), std::move(view),
                                        tile_owner()),
                 inner_rank_);
  }

  /// A half of a doublet block of outer \p mode (Result::doublet_half) is a
  /// pending view, as the flat result's is; the inner rank is the parent's.
  [[nodiscard]] ResultPtr doublet_half(std::size_t mode,
                                       std::size_t half) const override {
    ::sequant::detail::note_slice();
    auto v = detail::half_view(view_base().trange(), base_view(), mode, half,
                               "ResultTensorOfTensorTA::doublet_half");
    return noted(
        eval_result<this_type>(view_base(), std::move(v), view_origin()),
        inner_rank_);
  }

  /// The doublet block joined from this value and \p down along outer
  /// \p mode (Result::join_doublet), as the flat result's join.
  [[nodiscard]] ResultPtr join_doublet(Result const& down,
                                       std::size_t mode) const override {
    constexpr std::string_view who = "ResultTensorOfTensorTA::join_doublet";
    if (!down.is<this_type>())
      throw Exception(std::string(who) +
                      ": the down half is not a result of this type");
    auto const& d = static_cast<this_type const&>(down);
    ArrayT const up = applied_value();
    ArrayT const dn = d.applied_value();
    auto rank = inner_rank_ ? inner_rank_ : d.inner_rank_;
    return noted(eval_result<this_type>(detail::join_alias(up, dn, mode, who)),
                 rank);
  }

  /// A pending block is reduced in place, not materialized, and the view's
  /// factor scales the norm. The norm does not depend on inner-mode labels,
  /// so the parent is annotated over its outer modes only (TA's make_tsrexpr)
  /// and no inner rank is needed.
  [[nodiscard]] double norm2() const override {
    auto const unscaled = [&]() -> double {
      if (has_value() || view_.blk_lo.empty())
        return detail::ta_norm2(view_base());
      if constexpr (requires(ArrayT const& a) {
                      { TA::squared_norm(a) } -> std::convertible_to<double>;
                    }) {
        auto const& parent = std::as_const(parent_);
        return static_cast<double>(
            parent
                .make_tsrexpr(TA::detail::dummy_annotation(
                    static_cast<unsigned int>(parent.trange().rank())))
                .block(view_.blk_lo, view_.blk_hi, TA::preserve_lobound)
                .norm()
                .get());
      } else {
        return -1.0;
      }
    }();
    // -1 flags a tile type without a norm (see ta_norm2); the half-signs
    // and the half maps change no element's modulus, and the factor is the
    // view's (scale() would materialize a view that carries them)
    return unscaled < 0
               ? unscaled
               : std::abs(has_value() ? numeric_type(1) : view_.scale) *
                     unscaled;
  }
  [[nodiscard]] std::string layout_desc() const override {
    return detail::ta_trange_string(logical_trange());
  }
  [[nodiscard]] std::string tile_diff(Result const& other) const override {
    if (!other.is<this_type>()) return "(kind mismatch)";
    return detail::ta_tile_diff(applied_value(),
                                other.as<this_type>().applied_value());
  }

  /// Scatter \p block into this result's value (materialized first if this
  /// result is a pending view). The block may itself be a pending view. A
  /// block whose inner tiles are all empty is zero and leaves the
  /// destination slice as it was.
  void write_into_slice(Result const& block, std::size_t mode,
                        std::size_t block_lo, std::size_t block_hi) override {
    SEQUANT_ASSERT(block.is<this_type>());
    auto const& b = static_cast<this_type const&>(block);
    auto& dest = get<ArrayT>();
    auto const rank = dest.trange().rank();
    SEQUANT_ASSERT(mode < rank);
    auto const [tile_lo, tile_hi] = detail::slice_bounds_to_tiles(
        dest.trange().dim(mode), block_lo, block_hi);
    auto const inner = b.inner_rank();
    if (inner == 0) return;
    container::svector<std::size_t> lo(rank, 0), hi(rank);
    for (std::size_t d = 0; d < rank; ++d)
      hi[d] = dest.trange().dim(d).tile_extent();
    lo[mode] = tile_lo;
    hi[mode] = tile_hi;
    SEQUANT_ASSERT(b.logical_trange() ==
                       detail::logical_trange(dest.trange(), {}, lo, hi) &&
                   "write_into_slice: the block's layout is not the "
                   "destination sub-block's");
    // a relabeled inner view is materialized first (see sum)
    if (!b.has_value() && !b.view_.iperm.empty()) b.ensure_materialized();
    auto const annot = TA::detail::dummy_annotation(
        static_cast<unsigned int>(rank), static_cast<unsigned int>(inner));
    auto const t0 = std::chrono::steady_clock::now();
    b.with_expr(annot, [&](auto&& be) {
      dest(annot).block(lo, hi, TA::preserve_lobound) = be;
    });
    ::sequant::detail::drain_lazy_cleanup(dest);
    inner_rank_ = inner;
    detail::log_batch_op("Scatter", std::chrono::steady_clock::now() - t0, dest,
                         annot + " mode=" + std::to_string(mode) + " tiles=[" +
                             std::to_string(tile_lo) + "," +
                             std::to_string(tile_hi) + ")");
    log_ta_tensor_host_memory_use();
  }

  /// Scatter the doublet block \p block along outer \p mode (see the flat
  /// result's write_into_slice_doublet()). A block whose inner tiles are all
  /// empty is zero and leaves the destination as it was.
  void write_into_slice_doublet(Result const& block, std::size_t mode,
                                std::size_t block_lo, std::size_t block_hi,
                                std::size_t shift) override {
    constexpr std::string_view who =
        "ResultTensorOfTensorTA::write_into_slice_doublet";
    if (!block.is<this_type>())
      throw Exception(std::string(who) +
                      ": the block is not a result of this type");
    auto const& b = static_cast<this_type const&>(block);
    auto& dest = get<ArrayT>();
    auto const t = detail::doublet_tiles_of_mode(dest.trange(), mode, block_lo,
                                                 block_hi, shift, who);
    detail::check_doublet_layout(b.logical_trange(), dest.trange(), mode, t,
                                 block_lo, block_hi, shift, who);
    auto const inner = b.inner_rank();
    if (inner == 0) return;
    auto const halves = b.doublet_halves(mode);
    auto const annot = TA::detail::dummy_annotation(
        static_cast<unsigned int>(dest.trange().rank()),
        static_cast<unsigned int>(inner));
    auto const t0 = std::chrono::steady_clock::now();
    for (std::size_t h = 0; h != 2; ++h) {
      auto const [lo, hi] =
          detail::tile_block(dest.trange(), mode, t[2 * h], t[2 * h + 1]);
      static_cast<this_type const&>(*halves[h])
          .with_expr(annot, [&](auto&& be) {
            dest(annot).block(lo, hi, TA::preserve_lobound) = be;
          });
    }
    ::sequant::detail::drain_lazy_cleanup(dest);
    inner_rank_ = inner;
    detail::log_batch_op("Scatter", std::chrono::steady_clock::now() - t0, dest,
                         annot + " mode=" + std::to_string(mode) + " tiles=[" +
                             std::to_string(t[0]) + "," + std::to_string(t[1]) +
                             ")+[" + std::to_string(t[2]) + "," +
                             std::to_string(t[3]) + ")");
    log_ta_tensor_host_memory_use();
  }

  /// A zero nested array shaped like this result's value with \p mode
  /// widened to the full tiling that \p axis_src carries along
  /// \p axis_src_mode: the pre-sized destination of a batched scatter. The
  /// tilings are read from the results' layouts; nothing is materialized.
  [[nodiscard]] ResultPtr pre_sized_zeros_over_mode(
      std::size_t mode, Result const& axis_src,
      std::size_t axis_src_mode) const override {
    auto const self_tr = logical_trange();
    auto const rank = self_tr.rank();
    SEQUANT_ASSERT(mode < rank);
    TA::TiledRange1 const axis_dim = [&]() -> TA::TiledRange1 {
      if (axis_src.is<this_type>()) {
        auto const tr =
            static_cast<this_type const&>(axis_src).logical_trange();
        SEQUANT_ASSERT(axis_src_mode < tr.rank());
        return tr.dim(axis_src_mode);
      }
      SEQUANT_ASSERT(axis_src.is<that_type>());
      auto const tr = static_cast<that_type const&>(axis_src).logical_trange();
      SEQUANT_ASSERT(axis_src_mode < tr.rank());
      return tr.dim(axis_src_mode);
    }();
    std::vector<TA::TiledRange1> dims;
    dims.reserve(rank);
    for (std::size_t d = 0; d < rank; ++d) dims.push_back(self_tr.dim(d));
    dims[mode] = axis_dim;
    TA::TiledRange const tr(dims.begin(), dims.end());
    auto dest = detail::make_zero_array<ArrayT>(
        view_base().world(), tr,
        detail::keyed_pmap_like(view_base(), tr, base_view().perm));
    log_ta_tensor_host_memory_use();
    return noted(eval_result<this_type>(std::move(dest)), std::size_t{0});
  }

  /// The inner half maps of a product of two nested operands placed
  /// (detail::place_inner_maps), after the outer half-signs moved
  /// (detail::move_signs, \p mv)
  [[nodiscard]] detail::InnerMapPlacement place_maps(
      detail::SignMove<this_type, this_type> const& mv, this_type const& o,
      annot_wrap const& a,
      detail::PlacementSizes<this_type, this_type>& sz) const {
    this_type const& x = mv.x ? static_cast<this_type const&>(*mv.x) : *this;
    this_type const& y = mv.y ? static_cast<this_type const&>(*mv.y) : o;
    return detail::place_inner_maps(
        x, a.lannot, y, a.rannot, a.this_annot, [&] { return sz.x(); },
        [&] { return sz.y(); });
  }
  /// detail::move_signs() of a product of this and \p o, with the sizes
  /// \p sz
  template <typename O>
  [[nodiscard]] detail::SignMove<this_type, O> signs_of(
      O const& o, annot_wrap const& a,
      detail::PlacementSizes<this_type, O>& sz) const {
    return detail::move_signs(
        *this, a.lannot, o, a.rannot, a.this_annot, [&] { return sz.x(); },
        [&] { return sz.y(); });
  }
  /// the left operand of a product, its signs and half maps placed
  [[nodiscard]] this_type const& operand_x(
      detail::SignMove<this_type, this_type> const& mv,
      detail::InnerMapPlacement const& ip) const {
    if (ip.placed) return static_cast<this_type const&>(*ip.x);
    return mv.x ? static_cast<this_type const&>(*mv.x) : *this;
  }
  /// the right operand of a product, its signs and half maps placed
  [[nodiscard]] static this_type const& operand_y(
      detail::SignMove<this_type, this_type> const& mv,
      detail::InnerMapPlacement const& ip, this_type const& o) {
    if (ip.placed) return static_cast<this_type const&>(*ip.y);
    return mv.y ? static_cast<this_type const&>(*mv.y) : o;
  }

  /// Emit the general product `le * re` into \p result for the annotations
  /// \p a. TiledArray's contraction engine produces the result's inner modes
  /// in their natural order (the left operand's surviving inner labels in
  /// left order, then the right's); a result wanting another inner order is
  /// produced in the natural one and permuted into place.
  /// With a result shape \p shape the product is assigned with it imposed;
  /// a product that needs an inner reorder takes no shape (the caller
  /// declines it before). The product is computed and left on the maps
  /// \p place (detail::assign_placed_product()).
  template <typename ResultArrayT, typename L, typename R>
  static void emit_product(ResultArrayT& result, L&& le, R&& re,
                           annot_wrap const& a,
                           TA::SparseShape<float> const* shape,
                           detail::KeyedProductPlacement const& place) {
    if (!detail::tot_product_needs_inner_reorder(a.lannot, a.rannot,
                                                 a.this_annot)) {
      detail::assign_placed_product(result, a.this_annot, le * re, shape,
                                    place);
      return;
    }
    SEQUANT_ASSERT(!shape && "a shaped product with an inner reorder");
    auto const natural =
        detail::tot_product_natural_annot(a.lannot, a.rannot, a.this_annot);
    ResultArrayT tmp;
    // the placement names outer modes only, which the two layouts share; the
    // inner reorder below keeps the outer layout, and with it the map
    detail::assign_placed_product(tmp, natural, le * re, shape, place);
    ::sequant::detail::drain_lazy_cleanup(tmp);
    result(a.this_annot) = tmp(natural);
  }

  [[nodiscard]] ResultPtr prod(Result const& other,
                               std::array<std::any, 3> const& annot,
                               DeNest DeNestFlag) const override {
    auto const a = annot_wrap{annot};

    if (other.is<ResultScalar<numeric_type>>()) {
      auto scalar = other.get<numeric_type>();

      detail::log_ta(a.lannot, " * ", scalar, " = ", a.this_annot, "\n");

      // scaling is a pending view, and so is the relabeling from the
      // operand's to the result's modes
      view_type v = relabeled(a.lannot, a.this_annot);
      v.scale *= scalar;
      return with_view(std::move(v));
    } else if (a.this_annot.empty()) {
      // DOT product: the two expressions are reduced, views taken as is; the
      // operands' factors multiply the number
      SEQUANT_ASSERT(other.is<this_type>());
      // every label contracted: the half-signs and the half maps cancel or
      // go onto the smaller operand
      auto const& o0 = static_cast<this_type const&>(other);
      detail::PlacementSizes<this_type, this_type> sz(*this, o0);
      auto const mv = signs_of(o0, a, sz);
      auto const ip = place_maps(mv, o0, a, sz);
      auto const& o = operand_y(mv, ip, o0);
      numeric_type const d = detail::with_flat_product_operands(
          operand_x(mv, ip), a.lannot, o, a.rannot,
          [](numeric_type factor, auto&& le, auto&& re) -> numeric_type {
            numeric_type const v = TA::dot(le, re);
            return factor * v;
          });
      ::sequant::detail::drain_lazy_cleanup(view_base());
      ::sequant::detail::drain_lazy_cleanup(o.view_base());

      detail::log_ta(a.lannot, " * ", a.rannot, " = ", d, "\n");

      log_ta_tensor_host_memory_use();
      return eval_result<ResultScalar<numeric_type>>(d);
    }

    detail::log_ta(a.lannot, " * ", a.rannot, " = ", a.this_annot, "\n");
    return product(other, a, DeNestFlag, nullptr);
  }

 public:
  /// The product with \p other (flat or nested; \p annot naming a result)
  /// with the result's shape \p shape imposed (the result computed and
  /// stored only over it, see apply_shaped_product): the half-signs and the
  /// inner half maps placed as by prod(), the shape imposed on the
  /// TiledArray expression. Null for any other operand, and for a general
  /// product whose result needs an inner reorder (TiledArray's expression
  /// layer emits none): the caller takes prod() then.
  [[nodiscard]] ResultPtr shaped_prod(
      Result const& other, std::array<std::any, 3> const& annot,
      DeNest DeNestFlag, TA::SparseShape<float> const& shape) const {
    annot_wrap const a{annot};
    if (a.this_annot.empty() ||
        !(other.is<that_type>() || other.is<this_type>()))
      return nullptr;
    detail::log_ta(a.lannot, " * ", a.rannot, " = ", a.this_annot,
                   " (shaped)\n");
    return product(other, a, DeNestFlag, &shape);
  }

 private:
  /// The product of this and \p other (\p a naming a result), the result's
  /// shape \p *shape imposed if given (null for a general product whose
  /// result needs an inner reorder, which takes none)
  [[nodiscard]] ResultPtr product(Result const& other, annot_wrap const& a,
                                  DeNest DeNestFlag,
                                  TA::SparseShape<float> const* shape) const {
    bool const general = other.is<that_type>() ||
                         (other.is<this_type>() && DeNestFlag == DeNest::False);
    if (shape && general &&
        detail::tot_product_needs_inner_reorder(a.lannot, a.rannot,
                                                a.this_annot))
      return nullptr;

    auto const describe = [&](std::string const& what) {
      return "TA ToT product failed: " + what + " | " + a.lannot + " * " +
             a.rannot + " -> " + a.this_annot + " | left outer extents " +
             extents();
    };

    // the operands of a product computed by key go to their owners first, and
    // stay there (see the flat result's product())
    if (detail::moves_operands_to_owners(a.lannot, a.rannot, a.this_annot)) {
      move_to_owners(a.lannot);
      if (other.is<that_type>())
        static_cast<that_type const&>(other).move_to_owners(a.rannot);
      else if (other.is<this_type>())
        static_cast<this_type const&>(other).move_to_owners(a.rannot);
    }

    // Every product is a TiledArray expression, so an operand that is a
    // pending view (a block, a relabel, a conjugation, a phase) is taken as
    // is; the half-signs of the larger signed operand move onto the smaller
    // one and the result (detail::move_signs).
    if (other.is<that_type>()) {
      // ToT * T -> ToT
      auto const& o = static_cast<that_type const&>(other);
      detail::PlacementSizes<this_type, that_type> sz(*this, o);
      auto const mv = signs_of(o, a, sz);
      this_type const& lx0 =
          mv.x ? static_cast<this_type const&>(*mv.x) : *this;
      that_type const& ly = mv.y ? static_cast<that_type const&>(*mv.y) : o;
      // every inner label of a nested times a flat operand is kept: its half
      // maps go to the result
      auto const ip = detail::place_inner_maps(
          lx0, a.lannot, ly, a.rannot, a.this_annot, [&] { return sz.x(); },
          [&] { return sz.y(); });
      this_type const& lx =
          ip.placed ? static_cast<this_type const&>(*ip.x) : lx0;
      ArrayT result;
      try {
        detail::with_nested_product_operands(
            lx, a.lannot, ly, a.rannot, [&](auto&& le, auto&& re) {
              emit_product(result, le, re, a, shape,
                           detail::placement_of_operands(
                               lx, a.lannot, ly, a.rannot, a.this_annot));
            });
      } catch (std::exception const& ex) {
        throw std::runtime_error(describe(ex.what()));
      }
      // the signs and half maps moved onto the result: in place
      detail::apply_in_place(result, mv.result_modes, mv.result_bounds,
                             ip.result);
      ::sequant::detail::drain_lazy_cleanup(result);
      log_ta_tensor_host_memory_use();
      return noted(eval_result<this_type>(std::move(result)),
                   inner_count(a.this_annot));

    } else if (other.is<this_type>() && DeNestFlag == DeNest::True) {
      // ToT * ToT -> T: the inner tensors contracted away
      auto const& o = static_cast<this_type const&>(other);
      detail::PlacementSizes<this_type, this_type> sz(*this, o);
      auto const mv = signs_of(o, a, sz);
      auto const ip = place_maps(mv, o, a, sz);
      this_type const& lx = operand_x(mv, ip);
      this_type const& ly = operand_y(mv, ip, o);
      compatible_regular_distarray_type result;
      try {
        detail::with_nested_product_operands(
            lx, a.lannot, ly, a.rannot, [&](auto&& le, auto&& re) {
              detail::assign_placed_product(
                  result, a.this_annot, le.dot_inner(re), shape,
                  detail::placement_of_operands(lx, a.lannot, ly, a.rannot,
                                                a.this_annot));
            });
      } catch (std::exception const& ex) {
        throw std::runtime_error(describe(ex.what()));
      }
      // every inner label is contracted away: only outer signs reach the
      // result, in place
      detail::apply_in_place(result, mv.result_modes, mv.result_bounds, {});
      ::sequant::detail::drain_lazy_cleanup(result);
      log_ta_tensor_host_memory_use();
      return eval_result<that_type>(std::move(result));

    } else if (other.is<this_type>() && DeNestFlag == DeNest::False) {
      // ToT * ToT -> ToT
      auto const& o = static_cast<this_type const&>(other);
      detail::PlacementSizes<this_type, this_type> sz(*this, o);
      auto const mv = signs_of(o, a, sz);
      auto const ip = place_maps(mv, o, a, sz);
      this_type const& lx = operand_x(mv, ip);
      this_type const& ly = operand_y(mv, ip, o);
      ArrayT result;
      try {
        detail::with_nested_product_operands(
            lx, a.lannot, ly, a.rannot, [&](auto&& le, auto&& re) {
              emit_product(result, le, re, a, shape,
                           detail::placement_of_operands(
                               lx, a.lannot, ly, a.rannot, a.this_annot));
            });
      } catch (std::exception const& ex) {
        throw std::runtime_error(describe(ex.what()));
      }
      // the signs and half maps moved onto the result: in place
      detail::apply_in_place(result, mv.result_modes, mv.result_bounds,
                             ip.result);
      ::sequant::detail::drain_lazy_cleanup(result);
      log_ta_tensor_host_memory_use();
      return noted(eval_result<this_type>(std::move(result)),
                   inner_count(a.this_annot));
    } else {
      throw detail::invalid_operand();
    }
  }

  /// A phase is a pending view: the factor rides on the view (see the flat
  /// result)
  [[nodiscard]] ResultPtr mult_by_phase(std::int8_t factor) const override {
    view_type v = base_view();
    v.scale *= numeric_type(factor);
    return with_view(std::move(v));
  }

  /// Deep copy; see \c ResultTensorTA::clone. \c TA::clone deep-copies the
  /// (nested) tiles too, so the copy shares no inner tensor with this one. A
  /// pending view is applied into the copy directly.
  [[nodiscard]] ResultPtr clone() const override {
    auto const t0 = std::chrono::steady_clock::now();
    auto res = noted(eval_result<this_type>(materialize()), inner_rank_);
    detail::log_batch_op("Clone", std::chrono::steady_clock::now() - t0,
                         res->template get<ArrayT>(), "");
    return res;
  }

  [[nodiscard]] ResultPtr permute(
      std::array<std::any, 2> const& ann) const override {
    auto const pre_annot = std::any_cast<std::string>(ann[0]);
    auto const post_annot = std::any_cast<std::string>(ann[1]);

    detail::log_ta(pre_annot, " = ", post_annot, " (view)\n");

    return with_view(relabeled(pre_annot, post_annot));
  }

  [[nodiscard]] ResultPtr apply_transform(
      CanonTransform t, std::array<std::any, 2> const& ann) const override {
    detail::check_no_time_reversal(t);
    auto const pre_annot = std::any_cast<std::string>(ann[0]);
    auto const post_annot = std::any_cast<std::string>(ann[1]);

    detail::log_ta(post_annot, " = apply_transform(", pre_annot, ") (view)\n");

    view_type v = relabeled(pre_annot, post_annot);
    if constexpr (TA::detail::is_complex_v<numeric_type>)
      if (t.conj) {
        // the value is scale * conj(stored): conjugating it conjugates the
        // factor as well
        v.conj = !v.conj;
        v.scale = std::conj(v.scale);
      }
    v.scale *= numeric_type(t.phase);
    return with_view(std::move(v));
  }

  [[nodiscard]] ResultPtr pow(rational const& exponent) const override {
    auto result = detail::ta_elementwise_pow(get<ArrayT>(), exponent);
    ::sequant::detail::drain_lazy_cleanup(result);
    log_ta_tensor_host_memory_use();
    return eval_result<this_type>(std::move(result));
  }

  [[nodiscard]] ResultPtr broadcast(
      std::array<std::any, 2> const&,
      container::svector<ResultPtr> const&) const override {
    throw Exception("broadcast is not supported for tensor-of-tensor results");
  }

  [[nodiscard]] ResultPtr broadcast_scalar(
      Result const&, std::array<std::any, 2> const&,
      container::svector<ResultPtr> const&) const override {
    throw Exception("broadcast is not supported for tensor-of-tensor results");
  }

  /// Accumulate \p other into this result's value (materialized first if
  /// this result is a pending view). A relabeled inner view operand is
  /// materialized first (see sum); any other view is folded in.
  void add_inplace(Result const& other) override {
    SEQUANT_ASSERT(other.is<this_type>());
    auto const& o = static_cast<this_type const&>(other);

    auto& t = get<ArrayT>();
    if (!o.has_value() && !o.view_.iperm.empty()) o.ensure_materialized();
    SEQUANT_ASSERT(t.trange() == o.logical_trange());
    // ToT annotation needs an inner block ("outer;inner"); an operand whose
    // inner tiles are all empty has no rank to give. Take the rank from
    // whichever operand has data; if both are empty the add is an identity
    // no-op (t += 0), nothing to annotate.
    auto const inner = std::max(this->inner_rank(), o.inner_rank());
    if (inner == 0) return;
    auto ann = TA::detail::dummy_annotation(t.trange().rank(), inner);

    detail::log_ta(ann, " += ", ann, "\n");

    auto const t0 = std::chrono::steady_clock::now();
    o.with_expr(ann, [&](auto&& oe) { t(ann) += oe; });
    ::sequant::detail::drain_lazy_cleanup(t);
    inner_rank_ = inner;  // populated now, if it was not already
    detail::log_batch_op("Accumulate", std::chrono::steady_clock::now() - t0, t,
                         ann);
    log_ta_tensor_host_memory_use();
  }

  [[nodiscard]] ResultPtr symmetrize() const override {
    return noted(
        eval_result<this_type>(detail::column_symmetrize_ta(get<ArrayT>())),
        inner_rank_);
  }

  [[nodiscard]] ResultPtr antisymmetrize(size_t /*bra_rank*/) const override {
    // not implemented yet
    return nullptr;
  }

 private:
  [[nodiscard]] std::size_t size_in_bytes() const final {
    if (Logger::instance().eval.level == 0)
      return 0;  // size_of disabled untraced: it is collective
    return measured_size_in_bytes();
  }

  /// the logical size of the value (see ResultTensorTA), with each inner
  /// cell's storage counted once however many cells view it
  /// (detail::nested_bytes_held)
  [[nodiscard]] std::size_t measured_size_in_bytes() const final {
    auto const& v = tile_owner();
    // one collective for both the bytes and the sole-holder test: whether a
    // rank still holds another handle to the parent (a deferred deleter, a
    // task in flight) can differ between ranks, and the bytes are counted
    // only if no rank does; each inner cell's storage is counted once however
    // many cells view it (detail::nested_bytes_held)
    std::array<std::size_t, 2> buf{
        detail::nested_bytes_held(v),
        (has_value() || v.is_unique()) ? std::size_t{0} : 1};
    v.world().gop.sum(buf.data(), 2);
    return buf[1] ? 0 : buf[0];
  }
};

/// \brief The on-disk form of a TiledArray result: the value held in a
///        TA::DiskArray, whose tiles live in scratch files and are read when
///        needed.
///
/// It is for storage (see \c Result::on_disk ): \c in_memory() loads the
/// value, \c slice_mode() loads one tile block of it, and
/// \c write_into_slice() writes a block of it (\c slice_mode_doublet() and
/// \c write_into_slice_doublet() a doublet block); every other operation
/// throws. A slice, like the whole value, comes back as an ordinary
/// in-memory result.
///
/// \tparam InMemoryResult the in-memory result class of the value (\c
///         ResultTensorTA or \c ResultTensorOfTensorTA )
/// \tparam ArrayT that class's array type
template <typename InMemoryResult, typename ArrayT>
class ResultOnDiskTA final : public Result {
 public:
  using disk_array_type =
      TA::DiskArray<typename ArrayT::value_type, typename ArrayT::policy_type>;

  /// \param arr the value, on disk
  /// \param annot an annotation of \p arr 's modes (nested for a tensor of
  ///        tensors), used for every expression on it. May be empty for an
  ///        array that holds no tiles yet (see \c zero ): it is then taken
  ///        from the first block written.
  ResultOnDiskTA(disk_array_type arr, std::string annot)
      : Result{std::move(arr)}, annot_(std::move(annot)) {}

  /// The zero value over \p trange , on disk: an array that holds no tiles,
  /// to be assembled by \c write_into_slice . Sparse policy only (a dense
  /// array cannot be without tiles): null otherwise.
  /// \param pmap the array's process map, which says on whose disk a tile is
  ///        kept; null: TiledArray's default map
  [[nodiscard]] static ResultPtr zero(
      TA::World& world, TA::TiledRange const& trange,
      std::shared_ptr<TA::Pmap const> const& pmap = {}) {
    if constexpr (std::is_same_v<typename ArrayT::policy_type,
                                 TA::SparsePolicy>) {
      TA::Tensor<float> norms(trange.tiles_range(), 0.0f);
      TA::SparseShape<float> shape(norms, trange, /* do_not_scale = */ true);
      return eval_result<ResultOnDiskTA>(
          disk_array_type(world, trange, shape, pmap), std::string{});
    } else {
      return nullptr;
    }
  }

  [[nodiscard]] bool is_on_disk() const noexcept override { return true; }

  [[nodiscard]] ResultPtr in_memory() const override {
    auto const& d = get<disk_array_type>();
    if (annot_.empty())  // nothing was ever written: the value is zero
      return eval_result<InMemoryResult>(detail::make_zero_array<ArrayT>(
          d.world(), d.trange(), detail::keyed_pmap_like(d, d.trange())));
    ArrayT out;
    out(annot_) = d(annot_);
    ::sequant::detail::release_earlier_reads(out);
    return eval_result<InMemoryResult>(std::move(out));
  }

  /// Loads the tile block of \p mode covering elements
  /// [\p elem_lo, \p elem_hi); only the block's tiles are read, each by the
  /// rank that keeps it on disk, which then holds it.
  [[nodiscard]] ResultPtr slice_mode(std::size_t mode, std::size_t elem_lo,
                                     std::size_t elem_hi) const override {
    auto const& d = get<disk_array_type>();
    auto const [lo, hi] = block_of(d, mode, elem_lo, elem_hi);
    if (annot_.empty())  // nothing was ever written: slice the zero value
      return eval_result<InMemoryResult>(
                 detail::make_zero_array<ArrayT>(
                     d.world(), d.trange(),
                     detail::keyed_pmap_like(d, d.trange())))
          ->slice_mode(mode, elem_lo, elem_hi);
    ArrayT out;
    auto block = d(annot_).block(lo, hi, TA::preserve_lobound);
    if (auto const pmap = detail::block_source_pmap(d, lo, hi))
      block.set_pmap(pmap);
    out(annot_) = block;
    ::sequant::detail::release_earlier_reads(out);
    return eval_result<InMemoryResult>(std::move(out));
  }

  /// Loads the doublet block `[elem_lo, elem_hi)` + `[elem_lo + shift,
  /// elem_hi + shift)` of \p mode (Result::slice_mode_doublet): the two
  /// blocks are read as slice_mode() reads one, only their tiles, and joined
  /// without a copy (detail::read_doublet), laid out as the doublet slice of
  /// the in-memory value is.
  /// \throw Exception if the ranges are not a doublet block of the mode
  ///        (detail::doublet_tiles)
  [[nodiscard]] ResultPtr slice_mode_doublet(std::size_t mode,
                                             std::size_t elem_lo,
                                             std::size_t elem_hi,
                                             std::size_t shift) const override {
    auto const& d = get<disk_array_type>();
    auto const t =
        detail::doublet_tiles_of_mode(d.trange(), mode, elem_lo, elem_hi, shift,
                                      "ResultOnDiskTA::slice_mode_doublet");
    if (annot_.empty())  // nothing was ever written: slice the zero value
      return eval_result<InMemoryResult>(
                 detail::make_zero_array<ArrayT>(
                     d.world(), d.trange(),
                     detail::keyed_pmap_like(d, d.trange())))
          ->slice_mode_doublet(mode, elem_lo, elem_hi, shift);
    return eval_result<InMemoryResult>(
        detail::read_doublet<ArrayT>(d, annot_, mode, t));
  }

  /// A half of a doublet block kept on disk (Result::doublet_half): the
  /// block read whole, then halved.
  [[nodiscard]] ResultPtr doublet_half(std::size_t mode,
                                       std::size_t half) const override {
    return in_memory()->doublet_half(mode, half);
  }

  /// Writes \p block , an in-memory result, to the tile block of \p mode
  /// covering elements [\p block_lo, \p block_hi). The tiles of the block
  /// are replaced; the rest of the value is not touched.
  void write_into_slice(Result const& block, std::size_t mode,
                        std::size_t block_lo, std::size_t block_hi) override {
    SEQUANT_ASSERT(block.is<InMemoryResult>());
    auto& d = get<disk_array_type>();
    auto const [lo, hi] = block_of(d, mode, block_lo, block_hi);
    auto const& b = block.as<InMemoryResult>();
    // an all-empty nested block stands for zero and has no inner rank to
    // annotate: writing it would change nothing
    std::size_t inner = 0;
    if constexpr (requires { b.inner_rank(); }) {
      inner = b.inner_rank();
      if (inner == 0) return;
    }
    if (annot_.empty())
      annot_ = inner ? TA::detail::dummy_annotation(
                           static_cast<unsigned int>(d.trange().rank()),
                           static_cast<unsigned int>(inner))
                     : TA::detail::dummy_annotation(
                           static_cast<unsigned int>(d.trange().rank()));
    b.with_expr(annot_, [&](auto&& be) {
      d(annot_).block(lo, hi, TA::preserve_lobound) = be;
    });
    ::sequant::detail::wait_for_lazy_cleanup(d);
  }

  /// Writes \p block, an in-memory doublet block of \p mode
  /// (Result::write_into_slice_doublet): the first half of its mode to the
  /// tiles of `[block_lo, block_hi)`, the second half to those of
  /// `[block_lo + shift, block_hi + shift)`, each as write_into_slice()
  /// writes a block. The rest of the value is not touched.
  /// \throw Exception if the ranges are not a doublet block of the mode or
  ///        \p block is not laid out as one
  void write_into_slice_doublet(Result const& block, std::size_t mode,
                                std::size_t block_lo, std::size_t block_hi,
                                std::size_t shift) override {
    constexpr std::string_view who = "ResultOnDiskTA::write_into_slice_doublet";
    if (!block.is<InMemoryResult>())
      throw Exception(std::string(who) +
                      ": the block is not an in-memory result of this value");
    auto& d = get<disk_array_type>();
    auto const t = detail::doublet_tiles_of_mode(d.trange(), mode, block_lo,
                                                 block_hi, shift, who);
    auto const& b = block.as<InMemoryResult>();
    detail::check_doublet_layout(b.logical_trange(), d.trange(), mode, t,
                                 block_lo, block_hi, shift, who);
    // an all-empty nested block stands for zero (see write_into_slice)
    std::size_t inner = 0;
    if constexpr (requires { b.inner_rank(); }) {
      inner = b.inner_rank();
      if (inner == 0) return;
    }
    if (annot_.empty())
      annot_ = inner ? TA::detail::dummy_annotation(
                           static_cast<unsigned int>(d.trange().rank()),
                           static_cast<unsigned int>(inner))
                     : TA::detail::dummy_annotation(
                           static_cast<unsigned int>(d.trange().rank()));
    auto const halves = b.doublet_halves(mode);
    for (std::size_t h = 0; h != 2; ++h) {
      auto const [lo, hi] =
          detail::tile_block(d.trange(), mode, t[2 * h], t[2 * h + 1]);
      halves[h]->template as<InMemoryResult>().with_expr(
          annot_, [&](auto&& be) {
            d(annot_).block(lo, hi, TA::preserve_lobound) = be;
          });
    }
    ::sequant::detail::wait_for_lazy_cleanup(d);
  }

  /// the bytes of the value on disk, summed over all processes (collective)
  [[nodiscard]] std::size_t size_in_bytes() const override {
    auto const& d = get<disk_array_type>();
    std::size_t bytes = 0;
    for (auto it = d.pmap()->begin(); it != d.pmap()->end(); ++it)
      if (!d.is_zero(*it)) bytes += d.find_local(*it).get().serialized_size();
    d.world().gop.sum(bytes);
    return bytes;
  }

  /// A copy shares the value on disk, which is never modified in place.
  [[nodiscard]] ResultPtr clone() const override {
    return eval_result<ResultOnDiskTA>(get<disk_array_type>(), annot_);
  }

  [[nodiscard]] ResultPtr sum(Result const&,
                              std::array<std::any, 3> const&) const override {
    throw detail::unimplemented_method("sum (on-disk result)");
  }
  [[nodiscard]] ResultPtr prod(Result const&, std::array<std::any, 3> const&,
                               DeNest) const override {
    throw detail::unimplemented_method("prod (on-disk result)");
  }
  [[nodiscard]] ResultPtr permute(
      std::array<std::any, 2> const&) const override {
    throw detail::unimplemented_method("permute (on-disk result)");
  }
  void add_inplace(Result const&) override {
    throw detail::unimplemented_method("add_inplace (on-disk result)");
  }
  [[nodiscard]] ResultPtr symmetrize() const override {
    throw detail::unimplemented_method("symmetrize (on-disk result)");
  }
  [[nodiscard]] ResultPtr antisymmetrize(std::size_t) const override {
    throw detail::unimplemented_method("antisymmetrize (on-disk result)");
  }
  [[nodiscard]] ResultPtr mult_by_phase(std::int8_t) const override {
    throw detail::unimplemented_method("mult_by_phase (on-disk result)");
  }

 private:
  std::string annot_;

  [[nodiscard]] id_t type_id() const noexcept override {
    return id_for_type<ResultOnDiskTA>();
  }

  /// the tile bounds of the block of \p mode covering elements [lo, hi)
  static std::pair<container::svector<std::size_t>,
                   container::svector<std::size_t>>
  block_of(disk_array_type const& d, std::size_t mode, std::size_t elem_lo,
           std::size_t elem_hi) {
    auto const rank = d.trange().rank();
    SEQUANT_ASSERT(mode < rank);
    auto const [tile_lo, tile_hi] =
        detail::slice_bounds_to_tiles(d.trange().dim(mode), elem_lo, elem_hi);
    container::svector<std::size_t> lo(rank, 0), hi(rank);
    for (std::size_t r = 0; r < rank; ++r)
      hi[r] = d.trange().dim(r).tile_extent();
    lo[mode] = tile_lo;
    hi[mode] = tile_hi;
    return {lo, hi};
  }
};

/// \brief A lazily evaluated TiledArray value: an array of lazy tiles
///        (TiledArray's lazy-tile concept: eval_type and an explicit
///        conversion to it), evaluated into an ordinary in-memory result when
///        it is read.
///
/// \c in_memory() evaluates the whole value and \c slice_mode() only the
/// tiles of one block (\c slice_mode_doublet() of a doublet block); a
/// pending phase and conjugation (\c apply_transform,
/// \c mult_by_phase) are applied to what is read. It holds nothing of its own
/// (\c size_in_bytes() is 0), and every arithmetic operation throws: the
/// evaluator reads it first (Result::is_lazy).
///
/// \tparam InMemoryResult the in-memory result class of the value (\c
///         ResultTensorTA or \c ResultTensorOfTensorTA )
/// \tparam InMemoryArrayT that class's array type
/// \tparam LazyArrayT a TA::DistArray of lazy tiles that evaluate to the
///         tiles of \p InMemoryArrayT
template <typename InMemoryResult, typename InMemoryArrayT, typename LazyArrayT>
class ResultLazyTA final : public Result {
 public:
  /// \param arr the lazy value
  /// \param annot an annotation of \p arr 's modes (nested for a tensor of
  ///        tensors), used for every expression on it
  /// \param pending a phase and conjugation applied to what is read
  ResultLazyTA(LazyArrayT arr, std::string annot, CanonTransform pending = {})
      : Result{std::move(arr)}, annot_(std::move(annot)), pending_(pending) {}

  [[nodiscard]] bool is_lazy() const noexcept override { return true; }

  [[nodiscard]] ResultPtr in_memory() const override {
    auto const& d = get<LazyArrayT>();
    InMemoryArrayT out;
    out(annot_) = d(annot_);
    ::sequant::detail::release_earlier_reads(out);
    return finish(eval_result<InMemoryResult>(std::move(out)));
  }

  /// Evaluates the tile block of \p mode covering elements
  /// [\p elem_lo, \p elem_hi); only the block's tiles are evaluated, each by
  /// the rank that owns its lazy tile, which then holds it.
  [[nodiscard]] ResultPtr slice_mode(std::size_t mode, std::size_t elem_lo,
                                     std::size_t elem_hi) const override {
    auto const& d = get<LazyArrayT>();
    auto const rank = d.trange().rank();
    SEQUANT_ASSERT(mode < rank);
    auto const [tile_lo, tile_hi] =
        detail::slice_bounds_to_tiles(d.trange().dim(mode), elem_lo, elem_hi);
    container::svector<std::size_t> lo(rank, 0), hi(rank);
    for (std::size_t r = 0; r < rank; ++r)
      hi[r] = d.trange().dim(r).tile_extent();
    lo[mode] = tile_lo;
    hi[mode] = tile_hi;
    InMemoryArrayT out;
    auto block = d(annot_).block(lo, hi, TA::preserve_lobound);
    if (auto const pmap = detail::block_source_pmap(d, lo, hi))
      block.set_pmap(pmap);
    out(annot_) = block;
    ::sequant::detail::release_earlier_reads(out);
    return finish(eval_result<InMemoryResult>(std::move(out)));
  }

  /// Evaluates the doublet block `[elem_lo, elem_hi)` + `[elem_lo + shift,
  /// elem_hi + shift)` of \p mode (Result::slice_mode_doublet): the tiles of
  /// the two blocks only, each block as slice_mode() evaluates one, joined
  /// without a copy (detail::read_doublet); the pending phase and
  /// conjugation applied as there.
  /// \throw Exception if the ranges are not a doublet block of the mode
  ///        (detail::doublet_tiles)
  [[nodiscard]] ResultPtr slice_mode_doublet(std::size_t mode,
                                             std::size_t elem_lo,
                                             std::size_t elem_hi,
                                             std::size_t shift) const override {
    auto const& d = get<LazyArrayT>();
    auto const t =
        detail::doublet_tiles_of_mode(d.trange(), mode, elem_lo, elem_hi, shift,
                                      "ResultLazyTA::slice_mode_doublet");
    return finish(eval_result<InMemoryResult>(
        detail::read_doublet<InMemoryArrayT>(d, annot_, mode, t)));
  }

  /// A half of a lazy doublet block (Result::doublet_half): the block
  /// evaluated whole, then halved.
  [[nodiscard]] ResultPtr doublet_half(std::size_t mode,
                                       std::size_t half) const override {
    return in_memory()->doublet_half(mode, half);
  }

  /// A phase and a conjugation stay pending; a bra-ket swap or a relabeling
  /// is applied to the value read whole.
  [[nodiscard]] ResultPtr apply_transform(
      CanonTransform t, std::array<std::any, 2> const& ann) const override {
    if (t.braket_swap || std::any_cast<std::string>(ann[0]) !=
                             std::any_cast<std::string>(ann[1]))
      return in_memory()->apply_transform(t, ann);
    CanonTransform p = pending_;
    p.phase = static_cast<std::int8_t>(p.phase * t.phase);
    p.conj = p.conj != t.conj;
    return eval_result<ResultLazyTA>(get<LazyArrayT>(), annot_, p);
  }
  [[nodiscard]] ResultPtr mult_by_phase(std::int8_t f) const override {
    CanonTransform p = pending_;
    p.phase = static_cast<std::int8_t>(p.phase * f);
    return eval_result<ResultLazyTA>(get<LazyArrayT>(), annot_, p);
  }

  /// nothing of its own: its tiles are computed when read
  [[nodiscard]] std::size_t size_in_bytes() const override { return 0; }
  [[nodiscard]] std::size_t measured_size_in_bytes() const override {
    return 0;
  }
  [[nodiscard]] ResultPtr clone() const override {
    return eval_result<ResultLazyTA>(get<LazyArrayT>(), annot_, pending_);
  }
  [[nodiscard]] ResultPtr sum(Result const&,
                              std::array<std::any, 3> const&) const override {
    throw detail::unimplemented_method("sum (lazy result)");
  }
  [[nodiscard]] ResultPtr prod(Result const&, std::array<std::any, 3> const&,
                               DeNest) const override {
    throw detail::unimplemented_method("prod (lazy result)");
  }
  [[nodiscard]] ResultPtr permute(
      std::array<std::any, 2> const&) const override {
    throw detail::unimplemented_method("permute (lazy result)");
  }
  void add_inplace(Result const&) override {
    throw detail::unimplemented_method("add_inplace (lazy result)");
  }
  [[nodiscard]] ResultPtr symmetrize() const override {
    throw detail::unimplemented_method("symmetrize (lazy result)");
  }
  [[nodiscard]] ResultPtr antisymmetrize(std::size_t) const override {
    throw detail::unimplemented_method("antisymmetrize (lazy result)");
  }

 private:
  std::string annot_;
  CanonTransform pending_;
  [[nodiscard]] id_t type_id() const noexcept override {
    return id_for_type<ResultLazyTA>();
  }
  /// \p r with the pending phase and conjugation applied (a view of it)
  [[nodiscard]] ResultPtr finish(ResultPtr r) const {
    if (pending_.trivial()) return r;
    return r->apply_transform(pending_, {annot_, annot_});
  }
};

// The block-sparse real and complex results are instantiated once, in
// SeQuant-eval-ta (result_inst_*.cpp, one class per TU): every virtual member
// expands the TiledArray expressions for each pair of operand forms that
// with_expr() hands out, which costs GBs of compiler memory per class. The
// nested results are instantiated over the arena-pinned inner tile
// (TA::ArenaTensor), the inner tile of a CSV/PNO array.
extern template class ResultTensorTA<
    TA::DistArray<TA::Tensor<double>, TA::SparsePolicy>>;
extern template class ResultTensorTA<
    TA::DistArray<TA::Tensor<std::complex<double>>, TA::SparsePolicy>>;
extern template class ResultTensorOfTensorTA<
    TA::DistArray<TA::Tensor<TA::ArenaTensor<double>>, TA::SparsePolicy>>;
extern template class ResultTensorOfTensorTA<TA::DistArray<
    TA::Tensor<TA::ArenaTensor<std::complex<double>>>, TA::SparsePolicy>>;

/// \brief Restrict a TA::DistArray to a contiguous tile range of one mode.
///
/// Keeps tiles `[tile_lo, tile_hi)` of mode \p mode and all tiles of every
/// other mode; the result's `mode`-th TiledRange1 covers only those tiles.
/// Every mode's original element lobound is preserved (via TA's
/// `preserve_lobound` block), so a spectator index that carries a nonzero
/// lobound (e.g. an active-occupied index with a frozen-core offset) keeps it
/// and still matches the unsliced operand it is contracted against. Implemented
/// with TA's `block()`, so block-sparse shape is preserved. Used to evaluate a
/// tensor
/// network in batches over a contracted index (see
/// make_batched_custom_evaluator): slicing every leaf that carries the index
/// to a tile range, evaluating, and summing reproduces the full contraction
/// because `sum_K = sum_{blocks} sum_{K in block}`.
///
/// \param inner_rank_hint for a nested \p arr, its inner rank (0 for an
///        all-empty-inner array) when the caller knows it (see
///        ResultTensorOfTensorTA::inner_rank()); unset, it is read from the
///        tiles with detail::tot_inner_rank(), a world-collective reduction.
template <typename... Args>
[[nodiscard]] TA::DistArray<Args...> slice_array_over_mode(
    TA::DistArray<Args...> const& arr, std::size_t mode, std::size_t tile_lo,
    std::size_t tile_hi, std::optional<std::size_t> inner_rank_hint) {
  using ranges::views::iota;
  auto const rank = arr.trange().rank();
  SEQUANT_ASSERT(mode < rank);
  SEQUANT_ASSERT(tile_lo < tile_hi &&
                 tile_hi <= arr.trange().dim(mode).tile_extent());
  container::svector<std::size_t> lo(rank, 0), hi(rank);
  for (std::size_t d = 0; d < rank; ++d)
    hi[d] = arr.trange().dim(d).tile_extent();
  lo[mode] = tile_lo;
  hi[mode] = tile_hi;
  // the slice of an array kept by key is kept by key
  auto const pmap = detail::keyed_pmap_like(
      arr, detail::logical_trange(arr.trange(), {}, lo, hi));
  // For a tensor-of-tensor array the annotation must label an inner block
  // ("outer;inner"); a flat annotation trips DistArray's is_tot_index() check.
  // The block() is over outer modes only, so both sides share one annotation.
  using value_type = typename TA::DistArray<Args...>::value_type;
  std::string annot;
  if constexpr (TA::detail::is_tensor_of_tensor_v<value_type>) {
    auto const inner_rank =
        inner_rank_hint ? *inner_rank_hint : detail::tot_inner_rank(arr);
    if (inner_rank == 0) {
      // All-empty-inner ToT: tot_inner_rank() is 0, so there's no inner rank to
      // build the ToT annotation block() needs. The slice of zero is zero, so
      // build the sliced outer trange by hand (mode cut to [tile_lo,tile_hi),
      // every dim's original element lobound preserved, matching the
      // preserve_lobound block() below) and return a zero ToT over it.
      std::vector<TA::TiledRange1> tr1s;
      tr1s.reserve(rank);
      for (std::size_t d = 0; d < rank; ++d) {
        auto const& dim = arr.trange().dim(d);
        std::vector<std::size_t> bounds{
            static_cast<std::size_t>(dim.tile(lo[d]).first)};
        for (std::size_t t = lo[d]; t < hi[d]; ++t)
          bounds.push_back(static_cast<std::size_t>(dim.tile(t).second));
        tr1s.emplace_back(bounds.begin(), bounds.end());
      }
      return detail::make_zero_array<TA::DistArray<Args...>>(
          arr.world(), TA::TiledRange(tr1s.begin(), tr1s.end()), pmap);
    }
    annot = TA::detail::dummy_annotation(static_cast<unsigned int>(rank),
                                         static_cast<unsigned int>(inner_rank));
  } else {
    annot = detail::ords_to_annot(iota(std::size_t{0}, rank));
  }
  TA::DistArray<Args...> out;
  // preserve_lobound: keep every mode's original element lobound instead of
  // rebasing the block to 0. We only sub-range the batch mode; the other modes
  // are taken in full, but plain block() would still rebase them to 0 -- giving
  // a spectator index like the active-occupied i (whose DistArray carries an
  // ncore lobound) a 0 lobound in this sliced operand, which then mismatches
  // the unsliced operand's TiledRange1 for the same index when the two are
  // combined by einsum's general product (Einsum::index::operator| asserts that
  // a shared index has the same TiledRange1 in both operands). The batch mode
  // keeps its real element offset too, consistently across all sliced operands.
  auto const t0 = std::chrono::steady_clock::now();
  detail::assign_on(out, annot, arr(annot).block(lo, hi, TA::preserve_lobound),
                    pmap);
  ::sequant::detail::drain_lazy_cleanup(arr);
  detail::log_batch_op("Slice", std::chrono::steady_clock::now() - t0, out,
                       annot + " mode=" + std::to_string(mode) + " tiles=[" +
                           std::to_string(tile_lo) + "," +
                           std::to_string(tile_hi) + ")");
  return out;
}

/// \brief Scatter a per-block DistArray into a contiguous tile range of one
///        mode of a pre-sized destination -- the inverse of
///        slice_array_over_mode().
///
/// Writes \p block into tiles `[tile_lo, tile_hi)` of \p dest's mode \p mode,
/// leaving every other tile of \p dest untouched. \p dest must already be
/// allocated over its full TiledRange (the caller sizes the whole shape), and
/// \p block's TiledRange must equal \p dest's sub-block over `[tile_lo,
/// tile_hi)` (as produced by slice_array_over_mode() for the same mode/range).
/// Implemented with TA's block() on the assignment LHS, so only the addressed
/// sub-block is written and block-sparse shape is preserved. Every mode's
/// element lobound is preserved (via TA's `preserve_lobound`), exactly as the
/// lobound-preserving gather in slice_array_over_mode(): the destination
/// sub-block and the source share element coordinates, so a spectator index
/// carrying a nonzero lobound (e.g. a frozen-core offset) lands at its true
/// offset rather than being rebased to 0. Reconstructs a whole result from a
/// disjoint, gap-free tiling of one mode: scattering each block of a partition
/// reproduces the array `slice_array_over_mode()` would gather back out.
///
/// \param inner_rank_hint for a nested \p block, its inner rank (0 for an
///        all-empty-inner block) when the caller knows it; unset, it is read
///        from the tiles with detail::tot_inner_rank() (a world-collective
///        reduction), as in slice_array_over_mode().
template <typename... Args>
void write_array_into_mode(TA::DistArray<Args...>& dest,
                           TA::DistArray<Args...> const& block,
                           std::size_t mode, std::size_t tile_lo,
                           std::size_t tile_hi,
                           std::optional<std::size_t> inner_rank_hint) {
  using ranges::views::iota;
  auto const rank = dest.trange().rank();
  SEQUANT_ASSERT(mode < rank);
  SEQUANT_ASSERT(tile_lo < tile_hi &&
                 tile_hi <= dest.trange().dim(mode).tile_extent());
  container::svector<std::size_t> lo(rank, 0), hi(rank);
  for (std::size_t d = 0; d < rank; ++d)
    hi[d] = dest.trange().dim(d).tile_extent();
  lo[mode] = tile_lo;
  hi[mode] = tile_hi;
  // For a tensor-of-tensor array the annotation must label an inner block
  // ("outer;inner"); a flat annotation trips DistArray's is_tot_index() check.
  // The block() is over outer modes only, so both sides share one annotation.
  using value_type = typename TA::DistArray<Args...>::value_type;
  std::string annot;
  if constexpr (TA::detail::is_tensor_of_tensor_v<value_type>) {
    auto const inner_rank =
        inner_rank_hint ? *inner_rank_hint : detail::tot_inner_rank(block);
    if (inner_rank == 0) {
      // block has all-empty inner tiles (tot_inner_rank() == 0): it represents
      // zero and there is no inner rank to form the ToT annotation block()
      // needs. A zero contribution leaves the pre-sized destination slice as
      // it was, so skip the scatter entirely -- mirroring the zero-ToT early
      // return in slice_array_over_mode().
      return;
    }
    annot = TA::detail::dummy_annotation(static_cast<unsigned int>(rank),
                                         static_cast<unsigned int>(inner_rank));
  } else {
    annot = detail::ords_to_annot(iota(std::size_t{0}, rank));
  }
  // preserve_lobound: address the destination sub-block in its original element
  // coordinates (keeping every mode's lobound) so it matches the source block,
  // which slice_array_over_mode() also gathered with preserve_lobound. Plain
  // block() would rebase the sub-block to 0 and mismatch the source trange.
  auto const t0 = std::chrono::steady_clock::now();
  dest(annot).block(lo, hi, TA::preserve_lobound) = block(annot);
  ::sequant::detail::drain_lazy_cleanup(dest);
  detail::log_batch_op("Scatter", std::chrono::steady_clock::now() - t0, block,
                       annot + " mode=" + std::to_string(mode) + " tiles=[" +
                           std::to_string(tile_lo) + "," +
                           std::to_string(tile_hi) + ")");
}

/// \brief Compute the result's OUTER TiledRange for a binary product from the
///        type-erased operands and the [left, right, result] annotations.
///
/// Dispatches on each operand's concrete result kind (flat \c ResultTensorTA vs
/// nested \c ResultTensorOfTensorTA) to read its array's TiledRange, then maps
/// the result's outer labels back onto the operands (see
/// detail::result_outer_trange). This is the trange handed to the result-shape
/// provider. \tparam NumericT, \tparam PolicyT name the concrete array types.
/// \tparam InnerTileT the inner tile type of a nested (ToT) operand; defaults
/// to the arena-pinned \c TA::ArenaTensor<NumericT> of a CSV/PNO array. A
/// nested Result over another inner tile is a distinct (type-id) Result kind
/// and must be named here for \c Result::is<> to recognize it.
template <typename NumericT, typename PolicyT,
          typename InnerTileT = TA::ArenaTensor<NumericT>>
[[nodiscard]] TA::TiledRange result_outer_trange_from_results(
    Result const& left, Result const& right,
    std::array<std::any, 3> const& annot) {
  using FlatArray = TA::DistArray<TA::Tensor<NumericT>, PolicyT>;
  using ToTArray = TA::DistArray<TA::Tensor<InnerTileT>, PolicyT>;
  using ToTResult = ResultTensorOfTensorTA<ToTArray>;

  using FlatResult = ResultTensorTA<FlatArray>;

  auto const a = Annot<std::string>{annot};

  // Each operand's TiledRange by kind: a flat result reports the range of the
  // value it stands for (a pending view is not materialized for it), a nested
  // one its array's. Then defer to the label-matching detail helper.
  auto trange_of = [&](Result const& r) -> TA::TiledRange {
    if (r.is<ToTResult>()) return r.as<ToTResult>().logical_trange();
    return r.as<FlatResult>().logical_trange();
  };
  return detail::result_outer_trange(trange_of(left), a.lannot,
                                     trange_of(right), a.rannot, a.this_annot);
}

/// \brief Emit a binary product through the STANDARD expression layer with an
///        imposed result SparseShape, instead of the einsum path used by
///        Result::prod().
///
/// This is the application side of the result-shape-constraint feature: when a
/// method-supplied provider returns a SparseShape for a Product node, the eval
/// emits the product as `out(ca) = (lhs(la) * rhs(ra)).set_shape(s)` (general
/// product) or `out(ca) = lhs(la).dot_inner(rhs(ra)).set_shape(s)` (the
/// DeNest::True ToT*ToT->flat path), so the result is computed/stored only over
/// the kept region. The product is the results' own (ResultTensorTA::
/// shaped_prod, ResultTensorOfTensorTA::shaped_prod): the time-reversal
/// half-signs and inner half maps of its operands are placed as by prod(),
/// and only the assignment imposes the shape.
///
/// Operand/result nesting determines which `ResultTensor*TA` wraps the output:
///   - both operands flat (T * T)           -> flat result
///   - exactly one ToT (T * ToT / ToT * T)  -> ToT result
///   - both ToT, \p de_nest false           -> ToT result (general product)
///   - both ToT, \p de_nest true            -> flat result (dot_inner)
///
/// \param left,right  The operands (TA tensor or ToT results).
/// \param annot       [left, right, result] annotations.
/// \param shape       The SparseShape to impose on the result's outer modes.
///                    Held by the local expression by pointer; this function
///                    keeps it alive until the assignment completes.
/// \param de_nest     The DeNest flag computed at the binary-product site
///                    (left.tot && right.tot && !result.tot).
/// \return The shaped product wrapped in the appropriate ResultTensor*TA, or a
///         null ResultPtr if the operand kinds are not a supported shaped form
///         (the caller then falls through to the unshaped prod()).
template <typename NumericT, typename PolicyT,
          typename InnerTileT = TA::ArenaTensor<NumericT>>
[[nodiscard]] ResultPtr apply_shaped_product(
    Result const& left, Result const& right,
    std::array<std::any, 3> const& annot, TA::SparseShape<float> const& shape,
    bool de_nest) {
  using FlatArray = TA::DistArray<TA::Tensor<NumericT>, PolicyT>;
  using ToTArray = TA::DistArray<TA::Tensor<InnerTileT>, PolicyT>;
  using FlatResult = ResultTensorTA<FlatArray>;
  using ToTResult = ResultTensorOfTensorTA<ToTArray>;

  bool const l_tot = left.is<ToTResult>();
  bool const r_tot = right.is<ToTResult>();
  bool const l_flat = left.is<FlatResult>();
  bool const r_flat = right.is<FlatResult>();

  // No world fence after the assignments: the expression engine folds the
  // imposed shape into its own shape (a mask) when the expression is
  // initialized, inside the assignment, so the caller's shape object need not
  // outlive it; a per-product fence would only serialize the asynchronous
  // tile work against the executor's bookkeeping.

  // T * T -> T
  if (l_flat && r_flat)
    return left.as<FlatResult>().shaped_prod(right, annot, shape);
  // ToT * T -> ToT, ToT * ToT -> ToT (general product), ToT * ToT -> flat T
  // (inner contraction / denest). A general product whose result needs an
  // inner reorder TiledArray's expression layer cannot emit is declined
  // (null): the caller falls through to the unshaped einsum prod(), and the
  // shape is simply not imposed on this node -- lossless, just less
  // aggressive.
  if (l_tot && (r_flat || r_tot))
    return left.as<ToTResult>().shaped_prod(
        right, annot, de_nest ? DeNest::True : DeNest::False, shape);
  // T * ToT -> ToT: the nested operand takes the product, as in prod()
  if (l_flat && r_tot) {
    auto swapped = annot;
    std::swap(swapped[0], swapped[1]);
    return right.as<ToTResult>().shaped_prod(left, swapped, DeNest::False,
                                             shape);
  }
  // Unsupported operand kinds for a shaped product (e.g. a scalar operand):
  // decline so the caller falls through to the unshaped prod().
  return nullptr;
}

}  // namespace sequant

#endif  // SEQUANT_HAS_TILEDARRAY

#endif  // SEQUANT_EVAL_BACKENDS_TILEDARRAY_RESULT_HPP
