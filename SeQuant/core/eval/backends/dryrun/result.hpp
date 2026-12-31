#ifndef SEQUANT_CORE_EVAL_BACKENDS_DRYRUN_RESULT_HPP
#define SEQUANT_CORE_EVAL_BACKENDS_DRYRUN_RESULT_HPP

#include <SeQuant/core/algorithm.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/eval/backend_array_ops.hpp>
#include <SeQuant/core/eval/backends/dryrun/cost_model_object.hpp>
#include <SeQuant/core/eval/op_counts.hpp>
#include <SeQuant/core/eval/result.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/logger.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/string.hpp>

#include <format>
#include <stdexcept>

#include <algorithm>
#include <any>
#include <array>
#include <atomic>
#include <cstddef>
#include <limits>
#include <memory>
#include <numeric>
#include <optional>
#include <utility>

namespace sequant::eval::dryrun {

///
/// \brief Annotation type DryRun's Result ops decode from the eval engine's
///        std::any [l,r,res] / [pre,post] triples/pairs.
///
/// Unlike \c EvalExprTAPP (opaque \c int64_t index-label hashes -- see
/// \c backends/tapp/eval_expr.hpp), DryRun's annotation is the plain literal
/// (canon-order) index list itself: \c Result::prod/sum/permute need each
/// index's actual space/extent (via \c CostModel), not just an opaque
/// identity, to compute a modeled size.
///
using annot_t = container::svector<Index>;

/// Per-mode assembled element coverage recorded by write_into_slice(): maps an
/// outer mode position to the contiguous `[lo, hi)` element range filled so far
/// by scattered blocks. Lets a zero-data DryRun destination report the realized
/// (assembled) size along a partitioned mode and detect gaps/overlaps between
/// blocks -- the assemble-side analogue of ExtentOverrides for slice_mode().
using AssembledCoverage =
    container::map<std::size_t, std::pair<std::size_t, std::size_t>>;

class ResultDryRun;
class ResultDryRunNested;

/// The time-reversal state a dry-run token carries: the half maps pending on
/// it, one per index (canon order; empty = none), as the TiledArray backend's
/// view of an image carries them (the outer ones as a tile swap and a sign on
/// the ⇓ half, the inner ones as half maps of every cell), and whether it was
/// read as a view of the value it was read from (it owns no bytes then).
struct ImageState {
  container::svector<sequant::detail::HalfMap> pending;
  bool view = false;
  /// the value this token keeps alive beside itself (Result::holding_source):
  /// one its reader took over, of which the token is a view or a slice, as
  /// the TiledArray backend's view holds its parent; null if none. Counted
  /// once by a working-set sample (Result::held_value), not in the token's
  /// size_in_bytes()
  ResultPtr held;
  /// the token is the dry run's relabeling (permute()) of a value that owns
  /// its array and has half-signs or half maps pending: an array of its own
  /// here, which stands for the one copy the TiledArray backend makes of the
  /// value when an accumulation consumes it (its relabeling is lazy), so
  /// add_inplace() does not price that copy again
  bool relabeled = false;
};

namespace detail {

/// \return the time-reversal state of the dry-run token \p r, or null if
///         \p r is no dry-run tensor token (a scalar)
[[nodiscard]] inline ImageState const* image_of(Result const& r);
/// \return the bytes the dry-run token \p r holds when materialized
[[nodiscard]] inline std::size_t owned_bytes_of(Result const& r);
/// sets the time-reversal state of the dry-run token \p r
inline void set_image_of(Result& r, ImageState s);

/// which operands of an operation are copied (see placement_copies())
struct OperandCopies {
  bool l = false, r = false;
};

/// The copies of \p c: prices them as transient copies of the operation
/// (eval::detail::last_op_transient_bytes()) and adds them to
/// eval::detail::priced_copies().
/// \return their bytes
inline std::size_t price_transient_copies(OperandCopies c, std::size_t lsize,
                                          std::size_t rsize) {
  std::size_t const lb = c.l ? lsize : 0, rb = c.r ? rsize : 0;
  eval::detail::note_priced_copy(lb);
  eval::detail::note_priced_copy(rb);
  eval::detail::last_op_transient_bytes() += lb + rb;
  return lb + rb;
}

/// \return which operands a product of the operands \p l and \p r
///         (annotations, pending half maps and sizes in bytes) into \p c
///         copies to place their pending time-reversal half-signs and inner
///         half maps, by the TiledArray backend's rules (move_signs,
///         place_inner_maps): an outer half-sign both operands carry
///         cancels, one on a label the result carries goes to the result in
///         place, one on a contracted label onto the smaller operand, one on
///         a label only its operand carries stays there; an inner half map
///         cancels on a contracted label both operands map alike (else the
///         composite goes onto the smaller operand), goes to the result on a
///         kept label, on a Hadamard label leaves the smaller operand the
///         composite of the two, and stays on an operand that alone carries
///         its label. An operand left with a sign or a map is copied once.
///         An outer exchange without a sign is a tile alias: no copy.
[[nodiscard]] inline OperandCopies placement_copies(
    annot_t const& l, container::svector<sequant::detail::HalfMap> const& lp,
    std::size_t lsize, annot_t const& r,
    container::svector<sequant::detail::HalfMap> const& rp, std::size_t rsize,
    annot_t const& c) {
  using sequant::detail::HalfMap;
  using sequant::detail::signs_a_half;
  using sequant::detail::split_sign;
  if (lp.empty() && rp.empty()) return {};
  auto const pend = [](auto const& p, std::size_t k) {
    return k < p.size() ? p[k] : HalfMap{};
  };
  auto const find = [](annot_t const& a,
                       Index const& ix) -> std::optional<std::size_t> {
    for (std::size_t k = 0; k != a.size(); ++k)
      if (a[k] == ix) return k;
    return std::nullopt;
  };
  bool copy_l = false, copy_r = false, to_smaller = false;
  bool const l_smaller = lsize < rsize;
  auto const outer = [&](annot_t const& x, auto const& xp, annot_t const& y,
                         auto const& yp, bool& copy_x) {
    for (std::size_t k = 0; k != x.size(); ++k) {
      if (x[k].has_proto_indices() || !signs_a_half(pend(xp, k))) continue;
      auto const j = find(y, x[k]);
      if (j && signs_a_half(pend(yp, *j))) continue;  // cancels
      if (find(c, x[k])) continue;                    // onto the result
      if (j)
        to_smaller = true;
      else
        copy_x = true;
    }
  };
  outer(l, lp, r, rp, copy_l);
  outer(r, rp, l, lp, copy_r);
  auto const inner = [&](annot_t const& x, auto const& xp, annot_t const& y,
                         auto const& yp, bool& copy_x, bool x_is_l) {
    for (std::size_t k = 0; k != x.size(); ++k) {
      if (!x[k].has_proto_indices()) continue;
      auto const mx = pend(xp, k);
      auto const j = find(y, x[k]);
      auto const my = j ? pend(yp, *j) : HalfMap{};
      if (mx.identity() && my.identity()) continue;
      if (!j) {
        if (!find(c, x[k])) copy_x = true;  // summed within the operand
        continue;                           // else kept: onto the result
      }
      if (!x_is_l) continue;  // a shared label is placed once, from l
      if (!find(c, x[k])) {
        // contracted
        if (!split_sign(mx.transposed() * my).second.identity())
          to_smaller = true;
      } else {
        // Hadamard: the bigger operand's exchange to the result
        HalfMap const big = l_smaller ? my : mx, small = l_smaller ? mx : my;
        if (!split_sign(big.transposed() * small).second.identity())
          to_smaller = true;
      }
    }
  };
  inner(l, lp, r, rp, copy_l, true);
  inner(r, rp, l, lp, copy_r, false);
  if (to_smaller) (l_smaller ? copy_l : copy_r) = true;
  return {copy_l, copy_r};
}

/// \return the bytes of placement_copies()
[[nodiscard]] inline std::size_t placement_copy_bytes(
    annot_t const& l, container::svector<sequant::detail::HalfMap> const& lp,
    std::size_t lsize, annot_t const& r,
    container::svector<sequant::detail::HalfMap> const& rp, std::size_t rsize,
    annot_t const& c) {
  auto const cp = placement_copies(l, lp, lsize, r, rp, rsize, c);
  return (cp.l ? lsize : 0) + (cp.r ? rsize : 0);
}

/// \return whether a value annotated \p x with the pending half maps \p xp
///         is materialized by a consumer that is a TiledArray expression: it
///         carries an outer half-sign or an inner half map (no expression
///         spells them)
[[nodiscard]] inline bool needs_copy(
    annot_t const& x, container::svector<sequant::detail::HalfMap> const& xp) {
  for (std::size_t k = 0; k < x.size() && k < xp.size(); ++k)
    if (x[k].has_proto_indices() ? !xp[k].identity()
                                 : sequant::detail::signs_a_half(xp[k]))
      return true;
  return false;
}

/// \return which operands a sum copies: each operand with an outer half-sign
///         or an inner half map pending is materialized (needs_copy())
[[nodiscard]] inline OperandCopies sum_copies(
    annot_t const& l, container::svector<sequant::detail::HalfMap> const& lp,
    annot_t const& r, container::svector<sequant::detail::HalfMap> const& rp) {
  return {needs_copy(l, lp), needs_copy(r, rp)};
}

/// \return the bytes of sum_copies()
[[nodiscard]] inline std::size_t sum_copy_bytes(
    annot_t const& l, container::svector<sequant::detail::HalfMap> const& lp,
    std::size_t lsize, annot_t const& r,
    container::svector<sequant::detail::HalfMap> const& rp, std::size_t rsize) {
  auto const cp = sum_copies(l, lp, r, rp);
  return (cp.l ? lsize : 0) + (cp.r ? rsize : 0);
}

}  // namespace detail

///
/// \brief Builds whichever concrete DryRun Result type matches \p idx's
///        content: a nested \c ResultDryRunNested if any index in \p idx is
///        proto-indexed (a CSV/PNO composite leg, e.g. a CSV amplitude's PNO
///        domain leg `a_1<i_1,i_2>`), otherwise a flat \c ResultDryRun.
///
/// Dispatch is by content of the decoded result annotation, not by either
/// operand's concrete type -- exactly mirroring how the real eval engine
/// itself decides tensor-of-tensor-ness (\c EvalExpr::tot(), from the same
/// proto-indexed-leg criterion). This is what lets \c prod()/sum() freely
/// combine a flat operand (e.g. a bare 3-center DF integral) with a nested
/// one (e.g. a CSV/PNO coefficient), exactly as real CSV-CCSD terms do,
/// without either side needing to know the other's concrete type.
///
[[nodiscard]] inline ResultPtr make_dryrun_result(
    container::svector<Index> idx, std::shared_ptr<CostModel const> cm,
    ExtentOverrides overrides = {}, ExtentOverrides lobounds = {});

namespace detail {

/// A byte size computed on first request and kept until \c reset(); copies
/// carry the stored value. Atomic so that \c size_in_bytes() const stays safe
/// to call concurrently on a token shared between evaluations running on
/// different threads; nothing in SeQuant does that itself.
class SizeMemo {
 public:
  SizeMemo() = default;
  SizeMemo(SizeMemo const& other) noexcept
      : v_{other.v_.load(std::memory_order_relaxed)} {}
  SizeMemo& operator=(SizeMemo const& other) noexcept {
    v_.store(other.v_.load(std::memory_order_relaxed),
             std::memory_order_relaxed);
    return *this;
  }

  template <typename F>
  [[nodiscard]] std::size_t get(F&& compute) const {
    std::size_t v = v_.load(std::memory_order_relaxed);
    if (v == k_unknown_) {
      v = std::forward<F>(compute)();
      v_.store(v, std::memory_order_relaxed);
    }
    return v;
  }

  void reset() noexcept { v_.store(k_unknown_, std::memory_order_relaxed); }

 private:
  // A size equal to this (only an overflowed one can be) is never memoized,
  // only recomputed on every request.
  static constexpr std::size_t k_unknown_ =
      std::numeric_limits<std::size_t>::max();
  mutable std::atomic<std::size_t> v_{k_unknown_};
};

/// A dry-run result's extent overrides together with the byte size they
/// imply, computed on first request (\c size). Reads see the overrides as a
/// const \c ExtentOverrides; every change goes through assignment or \c
/// modify, which forget the size. A moved-from object keeps the size; do not
/// read it.
class SizedOverrides {
 public:
  SizedOverrides() = default;
  explicit SizedOverrides(ExtentOverrides ov) : ov_{std::move(ov)} {}

  operator ExtentOverrides const&() const noexcept { return ov_; }

  SizedOverrides& operator=(ExtentOverrides ov) {
    ov_ = std::move(ov);
    bytes_.reset();
    return *this;
  }

  /// Applies \p f(ExtentOverrides&) to the overrides.
  template <typename F>
  void modify(F&& f) {
    bytes_.reset();
    std::forward<F>(f)(ov_);
  }

  /// \return the byte size, \p compute() on first request
  template <typename F>
  [[nodiscard]] std::size_t size(F&& compute) const {
    return bytes_.get(std::forward<F>(compute));
  }

 private:
  ExtentOverrides ov_;
  SizeMemo bytes_;
};

/// Whether any index of \p idx carries proto-indices, i.e. whether a result
/// over \p idx is nested.
[[nodiscard]] inline bool has_proto(container::svector<Index> const& idx) {
  return std::any_of(idx.begin(), idx.end(),
                     [](Index const& ix) { return ix.has_proto_indices(); });
}

/// \p a overlaid with \p b: every position of \p b wins, the rest come from
/// \p a.
[[nodiscard]] inline ExtentOverrides merge_overrides(ExtentOverrides const& a,
                                                     ExtentOverrides const& b) {
  ExtentOverrides out = a;
  for (auto const& [pos, n] : b) out[pos] = n;
  return out;
}

// Remap positional overrides from one annotation's mode positions to another's
// by matching labels: position p (labeled `from[p]`) -> the position of that
// same label in `to`. A position whose label is absent from `to` (e.g. an index
// this op contracts away) is dropped -- it has no mode in the result. This is
// how a sliced mode's width survives prod/sum/permute now that the value itself
// carries no labels: the op's annotation is the only place labels live, so two
// positional maps from different operands can only be combined after both are
// projected onto a common annotation (the result's).
[[nodiscard]] inline ExtentOverrides remap_overrides_by_annot(
    ExtentOverrides const& ov, annot_t const& from, annot_t const& to) {
  ExtentOverrides out;
  for (auto const& [pos, w] : ov) {
    if (pos >= from.size()) continue;
    if (auto const p = find_position(to, from[pos])) out.emplace(*p, w);
  }
  return out;
}

// Project a value's positional overrides into label space via its annotation:
// position p -> (annot[p] -> width). For the flops call, whose out/contracted
// index sets are annotation labels (see CostModel::flops).
[[nodiscard]] inline container::map<Index, std::size_t> extents_by_label(
    ExtentOverrides const& ov, annot_t const& annot) {
  container::map<Index, std::size_t> out;
  for (auto const& [pos, w] : ov)
    if (pos < annot.size()) out.emplace(annot[pos], w);
  return out;
}

/// Uniform read access to a DryRun Result's (index list, overrides, cost
/// model) regardless of which concrete DryRun type \p r is. \c is<T>() /
/// \c as<T>() are public Result methods, so no friendship is needed; these
/// are declared here and defined below, after both concrete classes, because
/// their bodies need those classes' definitions.
[[nodiscard]] container::svector<Index> indices_of(Result const& r);
/// Positional extent overrides of \p r's sliced modes.
[[nodiscard]] ExtentOverrides overrides_of(Result const& r);
/// Positional lower bounds of sliced modes (mode -> element lobound); a mode
/// absent here is whole (lobound 0). Kept parallel to \c ExtentOverrides so a
/// slice preserves its absolute position, as the TA backend does.
[[nodiscard]] ExtentOverrides lobounds_of(Result const& r);

/// The realized element range of position \p pos of an operand: (lo, extent)
/// -- sliced modes from the overrides, whole modes from the regime.
/// (lo, extent); extent is 0 when unknown (whole mode whose label the regime
/// does not size, e.g. a fixture hyperindex) -- callers compare only known
/// extents.
[[nodiscard]] inline std::pair<std::size_t, std::size_t> range_at(
    ExtentOverrides const& ov, ExtentOverrides const& lob,
    std::shared_ptr<CostModel const> const& cm, annot_t const& annot,
    std::size_t pos) {
  std::size_t lo = 0, ext = 0;
  if (auto it = ov.find(pos); it != ov.end())
    ext = it->second;
  else
    try {
      ext = cm->regime().extent(annot[pos]);
    } catch (std::exception const&) {
      ext = 0;  // unknown
    }
  if (auto it = lob.find(pos); it != lob.end()) lo = it->second;
  return {lo, ext};
}

/// Dry-run conformance check (the dry-run analogue of TA's einsum index-map
/// merge and is_range_set_congruent): every label shared by the two operand
/// annotations must realize the same element range (lobound and extent) on
/// both sides. A whole operand meeting a sliced partner (extent mismatch) or
/// two operands sliced to different batches of one loop (lobound mismatch,
/// e.g. a stale per-batch cell reused across batches) is a schedule/runtime
/// slicing defect: the wet backend hangs or asserts on it, and this check
/// turns it into a dry-run failure. Throws with both ranges named.
inline void check_shared_ranges(char const* op, annot_t const& lannot,
                                ExtentOverrides const& lov,
                                ExtentOverrides const& llob,
                                annot_t const& rannot,
                                ExtentOverrides const& rov,
                                ExtentOverrides const& rlob,
                                std::shared_ptr<CostModel const> const& cm) {
  for (std::size_t lp = 0; lp < lannot.size(); ++lp) {
    auto const rpos = find_position(rannot, lannot[lp]);
    if (!rpos) continue;
    std::size_t const rp = *rpos;
    // Both whole on this label => trivially equal (no regime query needed).
    if (!lov.count(lp) && !llob.count(lp) && !rov.count(rp) && !rlob.count(rp))
      continue;
    auto const [llo, lext] = range_at(lov, llob, cm, lannot, lp);
    auto const [rlo, rext] = range_at(rov, rlob, cm, rannot, rp);
    if (llo == rlo && (lext == rext || lext == 0 || rext == 0)) continue;
    auto lbls = [](annot_t const& a) {
      std::string s;
      for (auto const& x : a) s += toUtf8(x.full_label()) + " ";
      return s;
    };
    throw Exception(std::format(
        "[dryrun] {}: shared label {} realizes DIFFERENT ranges on the two "
        "operands: L[{}]=[{},{}) vs R[{}]=[{},{}) -- a whole operand against "
        "a sliced partner (extent) or two slices of different batches "
        "(lobound); L=({}) R=({})",
        op, toUtf8(lannot[lp].full_label()), lp, llo, llo + lext, rp, rlo,
        rlo + rext, lbls(lannot), lbls(rannot)));
  }
}

/// Accumulation (add_inplace) conformance: the accumulator and the partial
/// must realize the same range on every mode (same slicing, same batch) --
/// summing a partial of one batch into a cell of another is the stale-cell
/// signature. Positional (both carry the result's own index order).
inline void check_accumulate_ranges(
    container::svector<Index> const& idx, ExtentOverrides const& ov,
    ExtentOverrides const& lob, Result const& other,
    std::shared_ptr<CostModel const> const& cm) {
  auto const oov = overrides_of(other);
  auto const olob = lobounds_of(other);
  annot_t const a(idx.begin(), idx.end());
  for (std::size_t pos = 0; pos < idx.size(); ++pos) {
    if (!ov.count(pos) && !lob.count(pos) && !oov.count(pos) &&
        !olob.count(pos))
      continue;
    auto const [lo, ext] = range_at(ov, lob, cm, a, pos);
    auto const [olo, oext] = range_at(oov, olob, cm, a, pos);
    if (lo == olo && (ext == oext || ext == 0 || oext == 0)) continue;
    throw Exception(std::format(
        "[dryrun] add_inplace: mode {} ({}) accumulator range [{},{}) vs "
        "partial range [{},{}) -- accumulating a partial of a different "
        "slicing/batch into this cell",
        pos, toUtf8(idx[pos].full_label()), lo, lo + ext, olo, olo + oext));
  }
}

///
/// \brief Shared op bodies for the two DryRun Result concrete types.
///
/// Both \c ResultDryRun and \c ResultDryRunNested carry exactly an (index
/// list, ExtentOverrides, CostModel) triple and differ only in what they
/// additionally expose (\c ResultDryRunNested splits its index list into
/// outer()/inner() views for CSV-composite-aware inspection/testing).
/// Implemented once here so the two classes' prod/sum/permute/slice_mode/
/// mode_batches bodies are one-line forwards, not near-duplicated logic.
///
struct DryRunOps {
  /// Publish one op's realized-extent \p flops / \p exec: to the eval loop's
  /// build tally (through last_op_flops/last_op_exec), to the eval trace, and
  /// to the replay cost sink if one is attached to \p cm. Called only when
  /// the eval trace is on.
  static void record_op_cost(CostModel const& cm, double flops, double exec) {
    sequant::eval::detail::last_op_flops() = flops;
    sequant::eval::detail::last_op_exec() = exec;
    write_log(Logger::instance(), "OpCost", std::format(" | {}", flops),
              std::format(" | {}", exec), '\n');
    cm.tally_op(flops, exec);
  }

  [[nodiscard]] static ResultPtr sum(container::svector<Index> const&,
                                     ExtentOverrides const& ov,
                                     std::shared_ptr<CostModel const> const& cm,
                                     Result const& other,
                                     std::array<std::any, 3> const& annot,
                                     ExtentOverrides const& lob = {}) {
    auto const a = Annot<annot_t>{annot};
    auto const other_ov = overrides_of(other);
    auto const other_lob = lobounds_of(other);
    check_shared_ranges("sum", a.lannot, ov, lob, a.rannot, other_ov, other_lob,
                        cm);
    // Both summands share the result's index set (possibly reordered); project
    // each operand's positional slice widths onto the result annotation by
    // label before merging (position k is a different mode in each operand).
    auto merged = merge_overrides(
        remap_overrides_by_annot(ov, a.lannot, a.this_annot),
        remap_overrides_by_annot(other_ov, a.rannot, a.this_annot));
    auto merged_lob = merge_overrides(
        remap_overrides_by_annot(lob, a.lannot, a.this_annot),
        remap_overrides_by_annot(other_lob, a.rannot, a.this_annot));
    return make_dryrun_result(
        container::svector<Index>(a.this_annot.begin(), a.this_annot.end()), cm,
        std::move(merged), std::move(merged_lob));
  }

  [[nodiscard]] static ResultPtr prod(
      container::svector<Index> const& idx, ExtentOverrides const& ov,
      std::shared_ptr<CostModel const> const& cm, Result const& other,
      std::array<std::any, 3> const& annot, ExtentOverrides const& lob = {}) {
    if (other.is<ResultScalar<double>>()) {
      // Scalar * tensor: shape (and any accumulated slicing) unchanged.
      return make_dryrun_result(idx, cm, ov, lob);
    }
    auto const a = Annot<annot_t>{annot};
    auto const other_ov = overrides_of(other);
    auto const other_lob = lobounds_of(other);
    check_shared_ranges("prod", a.lannot, ov, lob, a.rannot, other_ov,
                        other_lob, cm);
    auto merged_lob = merge_overrides(
        remap_overrides_by_annot(lob, a.lannot, a.this_annot),
        remap_overrides_by_annot(other_lob, a.rannot, a.this_annot));
    // Result overrides: each operand's positional slice widths are positional
    // against its own annotation (== its canon index order); project both onto
    // the result's annotation by label (dropping any contracted-away mode),
    // then merge. Merging the two raw positional maps directly would be wrong
    // -- position k means a different mode in each operand.
    auto merged = merge_overrides(
        remap_overrides_by_annot(ov, a.lannot, a.this_annot),
        remap_overrides_by_annot(other_ov, a.rannot, a.this_annot));

    // Emit the cost model's own flops / roofline exec_cost for this op into the
    // eval trace (gated on the eval log level), interleaved right before the
    // generic engine's `Eval | Product` line for the same op. This lets trace
    // post-processing weight avoidable recomputation by modelled time without
    // re-deriving the cost downstream (which would silently drift from the
    // model). The (out, contracted) index sets and the realized (sliced) extent
    // overrides feed the same CostModel closures every other dry-run size query
    // uses, so per-op costs are consistent with the whole-forest totals.
    if (Logger::instance().eval.level > 0) {
      // Cost this op in the einsum annotation label space (lannot/rannot/
      // this_annot), not the operands' stored `indices_` (idx / indices_of(
      // other)). A DAG value has no intrinsic labels -- only ops bind labels to
      // it, meaningful only within that op; a value's `indices_` merely holds
      // whatever labels its producer used, which say nothing about how a
      // consumer binds it. The two diverge for every CSE-shared value used
      // under a different binding: e.g. the (g.C)(g.C) legs are the same cached
      // value (its `indices_` reads [i_1 i_4 K_2 a_4] from its producer) yet
      // this op binds it as lannot=[i_2 i_3 K_2 a_3] and rannot=[i_2 i_1 K_2
      // a_1]. Deriving `contracted` from the producer-labeled stored indices
      // instead of this op's annotations unions modes from different label
      // contexts and exploded the flops (6.65e16 vs the correct ~1.3e13). out U
      // (lannot & rannot) == lannot U rannot == the real contraction volume.
      container::svector<Index> out(a.this_annot.begin(), a.this_annot.end());
      container::svector<Index> contracted;
      for (auto const& ix : a.lannot)
        if (std::find(a.rannot.begin(), a.rannot.end(), ix) != a.rannot.end())
          contracted.push_back(ix);
      // Slice widths in label space for the flops call: project each operand's
      // positional overrides through its annotation. A batched label shared by
      // both operands (e.g. a contracted, batched aux index) carries the same
      // width from either side, so the first insertion wins harmlessly.
      auto label_extents = extents_by_label(ov, a.lannot);
      for (auto const& [lbl, w] : extents_by_label(other_ov, a.rannot))
        label_extents.emplace(lbl, w);
      double const flops = cm->flops(out, contracted, label_extents);
      // Roofline traffic == the op's compulsory single-pass data movement:
      // read both operands, write the result -- each at its realized (sliced)
      // extent. This is the same footprint the optimizer's DP charges (S[lp] +
      // S[rp] + S[n]; PeakModel::relax / BatchedPeakModel::relax), so the
      // replay prices a DP-chosen tree the way the DP priced it. Each footprint
      // is sized against its own index list with its own positional overrides:
      // `idx`/`ov` for the left operand, the other value's stored indices and
      // overrides for the right, and `out`/`merged` for the result (exactly
      // what make_dryrun_result below hands the result token). Charging only
      // one operand (as this once did, with a placeholder for the other) both
      // under-counts the movement and makes `exec` depend on which operand
      // landed on the left -- which the data movement does not. The
      // finite-cache re-read effect is the separate Hong-Kung term inside
      // roofline_op_cost, not this one.
      double const exec = cm->exec_cost(
          flops, sequant::base_field(out, contracted), cm->memsize(idx, ov),
          cm->memsize(indices_of(other), other_ov), cm->memsize(out, merged));
      // merged/ov carry the runtime slicing, so a contraction re-executed once
      // per occ block is charged once per block at its sliced size.
      record_op_cost(*cm, flops, exec);
      // last_op_flops (set by record_op_cost) is this build's actual
      // realized-extent cost. The eval loop's build choke point reads it and
      // records it against the node's identity, at the (value, slice)
      // granularity, in the (root) cache's recompute tally -- so avoidable
      // recompute is the actual FLOPs a slice was rebuilt beyond once, with no
      // ill-defined "full extent" denominator (slicing is non-uniform). prod
      // cannot form the node identity here (it has no node, and the include
      // cycle dryrun/eval_expr.hpp -> cost_model_object.hpp keeps the node type
      // out of the CostSink), so the rollup is done there. See
      // CacheManager::tally_build / recompute_tally().
    }

    if (a.this_annot.empty()) {
      // Full contraction -> scalar. No real numeric value is ever tracked by
      // this zero-data backend (only sizes/costs), so the placeholder 0.0
      // is never meant to be read as a physical result.
      return eval_result<ResultScalar<double>>(0.0);
    }
    return make_dryrun_result(
        container::svector<Index>(a.this_annot.begin(), a.this_annot.end()), cm,
        std::move(merged), std::move(merged_lob));
  }

  /// Element-wise power: the result has the operand's shape (and slicing).
  /// Its cost, one operation per element, is recorded like a product's.
  [[nodiscard]] static ResultPtr pow(container::svector<Index> const& idx,
                                     ExtentOverrides const& ov,
                                     std::shared_ptr<CostModel const> const& cm,
                                     ExtentOverrides const& lob = {}) {
    if (Logger::instance().eval.level > 0) {
      double const flops = cm->flops(idx, {}, extents_by_label(ov, idx));
      auto const bytes = cm->memsize(idx, ov);
      record_op_cost(
          *cm, flops,
          cm->exec_cost(flops, sequant::base_field(idx, idx), bytes, 0, bytes));
    }
    return make_dryrun_result(idx, cm, ov, lob);
  }

  /// Broadcast: the result is shaped by the result annotation \p ann[1];
  /// a mode of the operand annotation \p ann[0] keeps the operand's slicing
  /// (\p ov, \p lob), every other mode takes that of its rank-1 range in
  /// \p new_mode_ranges (in result mode order). Its cost, one write per
  /// result element, is recorded like a product's.
  [[nodiscard]] static ResultPtr broadcast(
      container::svector<Index> const& idx, ExtentOverrides const& ov,
      std::shared_ptr<CostModel const> const& cm,
      std::array<std::any, 2> const& ann,
      container::svector<ResultPtr> const& new_mode_ranges,
      ExtentOverrides const& lob = {}) {
    auto const pre = std::any_cast<annot_t>(ann[0]);
    auto const post = std::any_cast<annot_t>(ann[1]);
    auto merged = remap_overrides_by_annot(ov, pre, post);
    auto merged_lob = remap_overrides_by_annot(lob, pre, post);
    std::size_t k = 0;
    for (std::size_t p = 0; p < post.size(); ++p) {
      if (find_position(pre, post[p])) continue;
      SEQUANT_ASSERT(k < new_mode_ranges.size());
      Result const& range = *new_mode_ranges[k++];
      if (auto const w = overrides_of(range); w.count(0)) merged[p] = w.at(0);
      if (auto const lo = lobounds_of(range); lo.count(0))
        merged_lob[p] = lo.at(0);
    }
    SEQUANT_ASSERT(k == new_mode_ranges.size());
    container::svector<Index> out(post.begin(), post.end());
    if (Logger::instance().eval.level > 0) {
      double const flops = cm->flops(out, {}, extents_by_label(merged, post));
      record_op_cost(
          *cm, flops,
          cm->exec_cost(flops, sequant::base_field(out, out),
                        cm->memsize(idx, ov), 0, cm->memsize(out, merged)));
    }
    return make_dryrun_result(std::move(out), cm, std::move(merged),
                              std::move(merged_lob));
  }

  [[nodiscard]] static ResultPtr permute(
      ExtentOverrides const& ov, std::shared_ptr<CostModel const> const& cm,
      std::array<std::any, 2> const& ann, ExtentOverrides const& lob = {}) {
    auto const pre = std::any_cast<annot_t>(ann[0]);
    auto const post = std::any_cast<annot_t>(ann[1]);
    // Reordering modes moves each mode's position, so the positional overrides
    // must move with them: project them from `pre` onto `post` by label. The
    // value's own index list cannot stand in for `pre`: a CSE-shared value
    // keeps the labels of whichever occurrence produced it.
    return make_dryrun_result(
        container::svector<Index>(post.begin(), post.end()), cm,
        remap_overrides_by_annot(ov, pre, post),
        remap_overrides_by_annot(lob, pre, post));
  }

  [[nodiscard]] static ResultPtr slice_mode(
      container::svector<Index> const& idx, ExtentOverrides const& ov,
      std::shared_ptr<CostModel const> const& cm, std::size_t mode,
      std::size_t elem_lo, std::size_t elem_hi,
      ExtentOverrides const& lob = {}) {
    SEQUANT_ASSERT(mode < idx.size());
    auto merged = ov;
    merged[mode] = elem_hi - elem_lo;  // positional: mode `mode`, any label
    auto merged_lob = lob;
    merged_lob[mode] = elem_lo;  // Absolute position preserved (as TA does)
    return make_dryrun_result(idx, cm, std::move(merged),
                              std::move(merged_lob));
  }

  /// The doublet block `[elem_lo, elem_hi)` + `[elem_lo + shift,
  /// elem_hi + shift)` of mode \p mode (Result::slice_mode_doublet): extent
  /// `2 (elem_hi - elem_lo)`, lobound \p elem_lo, the up block's.
  /// \throw Exception if the two blocks overlap
  [[nodiscard]] static ResultPtr slice_mode_doublet(
      container::svector<Index> const& idx, ExtentOverrides const& ov,
      std::shared_ptr<CostModel const> const& cm, std::size_t mode,
      std::size_t elem_lo, std::size_t elem_hi, std::size_t shift,
      ExtentOverrides const& lob = {}) {
    SEQUANT_ASSERT(mode < idx.size());
    if (elem_lo > elem_hi || elem_hi - elem_lo > shift)
      throw Exception(std::format(
          "[dryrun] slice_mode_doublet: [{},{}) and its partner {} elements "
          "on overlap on mode {} ({})",
          elem_lo, elem_hi, shift, mode, toUtf8(idx[mode].full_label())));
    auto merged = ov;
    merged[mode] = 2 * (elem_hi - elem_lo);
    auto merged_lob = lob;
    merged_lob[mode] = elem_lo;
    return make_dryrun_result(idx, cm, std::move(merged),
                              std::move(merged_lob));
  }

  /// The half \p half (0: up, 1: down) of mode \p mode, a doublet block of
  /// even extent (Result::doublet_half): a slice of half the mode's extent,
  /// the up half at the block's lobound, the down half following it.
  /// \throw Exception if \p half is not 0 or 1, if there is no mode
  ///        \p mode, or if its extent is odd
  [[nodiscard]] static ResultPtr doublet_half(
      container::svector<Index> const& idx, ExtentOverrides const& ov,
      std::shared_ptr<CostModel const> const& cm, std::size_t mode,
      std::size_t half, ExtentOverrides const& lob = {}) {
    if (mode >= idx.size() || half > 1)
      throw Exception(
          std::format("[dryrun] doublet_half: no half {} of mode {} of a "
                      "value of {} modes",
                      half, mode, idx.size()));
    auto const it = ov.find(mode);
    std::size_t const extent =
        it != ov.end() ? it->second : cm->regime().extent(idx[mode]);
    if (extent % 2 != 0)
      throw Exception(std::format(
          "[dryrun] doublet_half: mode {} ({}) of extent {} is not a doublet "
          "block",
          mode, toUtf8(idx[mode].full_label()), extent));
    auto const lo_it = lob.find(mode);
    std::size_t const lo = lo_it != lob.end() ? lo_it->second : 0;
    std::size_t const n = extent / 2;
    return slice_mode(idx, ov, cm, mode, lo + half * n, lo + (half + 1) * n,
                      lob);
  }

  /// The doublet block of mode \p mode whose up half is the token \p up and
  /// whose down half is \p down (Result::join_doublet): an array of its own,
  /// of twice \p up's extent along the mode, at its lobound, with no
  /// time-reversal state. A half read as a view is copied into it (the
  /// TiledArray backend applies a pending view into an array of its own),
  /// which is priced (eval::detail::priced_copies); a half that owns its
  /// array is not.
  /// \throw Exception unless the two tokens have as many modes and the same
  ///        extent along each
  [[nodiscard]] static ResultPtr join_doublet(
      Result const& up, Result const& down, std::size_t mode,
      std::shared_ptr<CostModel const> const& cm) {
    auto const idx = indices_of(up);
    auto const ov = overrides_of(up);
    auto const dov = overrides_of(down);
    auto const extent = [&](ExtentOverrides const& o, std::size_t m) {
      auto const it = o.find(m);
      return it != o.end() ? it->second : cm->regime().extent(idx[m]);
    };
    if (mode >= idx.size() || indices_of(down).size() != idx.size())
      throw Exception(
          std::format("[dryrun] join_doublet: no mode {} of the two halves "
                      "({} and {} modes)",
                      mode, idx.size(), indices_of(down).size()));
    // a mode neither half overrides has its index's extent in both (and a
    // composite mode, which no slice overrides, has no integer extent)
    for (std::size_t m = 0; m != idx.size(); ++m)
      if ((ov.find(m) != ov.end() || dov.find(m) != dov.end()) &&
          extent(ov, m) != extent(dov, m))
        throw Exception(std::format(
            "[dryrun] join_doublet: the halves' extents {} and {} along mode "
            "{} ({}) differ",
            extent(ov, m), extent(dov, m), m, toUtf8(idx[m].full_label())));
    for (Result const* h : {&up, &down})
      if (auto const* im = image_of(*h); im && im->view)
        eval::detail::note_priced_copy(owned_bytes_of(*h));
    auto merged = ov;
    merged[mode] = 2 * extent(ov, mode);
    return make_dryrun_result(idx, cm, std::move(merged), lobounds_of(up));
  }

  /// Scatter \p block into the `[block_lo, block_hi)` element slice of the
  /// destination's mode \p mode -- the inverse of slice_mode(). Zero-data:
  /// updates only the destination's modelled size and assembled-coverage
  /// bookkeeping. \p ov and \p cov are the destination's (mutated in place),
  /// \p lob its lobounds. A non-zero \p shift scatters the doublet block
  /// `[block_lo, block_hi)` + `[block_lo + shift, block_hi + shift)` instead
  /// (slice_mode_doublet()), of extent `2 (block_hi - block_lo)`: the
  /// coverage of the mode is then that of the up blocks, and the assembled
  /// extent twice its width.
  static void write_into_slice(container::svector<Index> const& idx,
                               ExtentOverrides& ov, AssembledCoverage& cov,
                               std::shared_ptr<CostModel const> const& cm,
                               Result const& block, std::size_t mode,
                               std::size_t block_lo, std::size_t block_hi,
                               ExtentOverrides const& lob,
                               std::size_t shift = 0) {
    SEQUANT_ASSERT(mode < idx.size());
    SEQUANT_ASSERT(block_lo < block_hi);
    // the elements of the block along the mode per element of its range
    std::size_t const per = shift != 0 ? 2 : 1;
    std::size_t const width = per * (block_hi - block_lo);
    Index const& mix = idx[mode];
    // The block is a per-batch form of this same value, so its modes are this
    // result's modes position for position (as the TA backend requires). Its
    // labels may be another occurrence's -- a shared value passed through by
    // pow or a scalar product keeps the producer's -- so they are never
    // matched against \p idx.
    auto const bov = overrides_of(block);
    auto const bidx = indices_of(block);
    SEQUANT_ASSERT(bidx.size() == idx.size());
    // Tile/width consistency: the block's modelled extent on `mode` must equal
    // the slice width it is being written into.
    std::size_t const block_extent = [&] {
      if (auto ov_it = bov.find(mode); ov_it != bov.end()) return ov_it->second;
      return cm->regime().extent(mix);
    }();
    if (block_extent != width) {
      std::cerr << "[scatter-mismatch] result idx=[";
      for (auto const& x : idx) std::cerr << toUtf8(x.full_label()) << " ";
      std::cerr << "] slice mode=" << mode << " (" << toUtf8(mix.full_label())
                << ") block idx=[";
      for (auto const& x : bidx) std::cerr << toUtf8(x.full_label()) << " ";
      std::cerr << "] block_extent=" << block_extent << " expected slice=["
                << block_lo << "," << block_hi << ")=" << width
                << " regime_extent(mix)=" << cm->regime().extent(mix)
                << " block_ov={";
      for (auto const& [bp, ex] : bov) std::cerr << bp << ":" << ex << " ";
      std::cerr << "}" << std::endl;
    }
    SEQUANT_ASSERT(block_extent == width);
    if (block_extent != width)
      throw Exception(std::format(
          "[dryrun] write_into_slice: block extent {} on mode {} ({}) != "
          "destination slice [{},{}){}",
          block_extent, mode, toUtf8(mix.full_label()), block_lo, block_hi,
          shift != 0 ? " joined with its partner" : ""));
    // The block's absolute position on this mode (if it is a slice) must be
    // the destination slice it is written into.
    auto const blob = lobounds_of(block);
    if (auto lit = blob.find(mode);
        lit != blob.end() && lit->second != block_lo)
      throw Exception(std::format(
          "[dryrun] write_into_slice: block lobound {} on mode {} ({}) != "
          "destination slice lobound {}",
          lit->second, mode, toUtf8(mix.full_label()), block_lo));
    // Every other mode the block shares with the destination must realize the
    // destination's range there (e.g. the same enclosing batch): the scatter
    // places the block along `mode` only. Compare the block with the
    // destination's view of the written region, which on `mode` is the range
    // just checked above.
    {
      auto view_ov = ov;
      auto view_lob = lob;
      view_ov[mode] = block_extent;
      if (blob.count(mode))
        view_lob[mode] = block_lo;
      else
        view_lob.erase(mode);
      // both sides spelled by `idx`: a positional comparison
      check_shared_ranges("write_into_slice", idx, view_ov, view_lob, idx, bov,
                          blob, cm);
    }
    // Merge the block's range into the assembled coverage, requiring
    // contiguity: a block that neither appends after nor prepends before the
    // filled range would leave a gap or overlap another block (a
    // double-count). This is what makes disjoint gap-free tiling the only
    // accepted assembly.
    if (auto it = cov.find(mode); it == cov.end()) {
      cov.emplace(mode,
                  std::pair<std::size_t, std::size_t>{block_lo, block_hi});
    } else {
      auto& lohi = it->second;
      bool const append = block_lo == lohi.second;
      bool const prepend = block_hi == lohi.first;
      // Refusal, not an invariant: a block that neither appends after nor
      // prepends before the filled range leaves a gap or overlaps an already
      // assembled block (a double count), and the assembled extent below would
      // then be computed from a coverage that does not describe what was
      // written. SEQUANT_ASSERT is compiled out in non-Debug builds, so an
      // assert alone would let the dry run silently accept an incorrect
      // scatter; throw instead, naming the offending block and the coverage it
      // does not abut.
      if (!append && !prepend)
        throw Exception(std::format(
            "[dryrun] write_into_slice: block [{},{}) on mode {} ({}) neither "
            "appends after nor prepends before the assembled coverage [{},{}) "
            "-- a gapped or overlapping scatter",
            block_lo, block_hi, mode, toUtf8(mix.full_label()), lohi.first,
            lohi.second));
      if (append)
        lohi.second = block_hi;
      else
        lohi.first = block_lo;
    }
    // Reflect the assembled element width (hi - lo, lobound preserved; twice
    // that for doublet blocks) as the realized extent of the batch mode so
    // size_in_bytes() tracks the reconstructed footprint.
    auto const& lohi = cov.at(mode);
    ov[mode] = per * (lohi.second - lohi.first);  // positional: dest mode
  }

  [[nodiscard]] static container::svector<std::pair<std::size_t, std::size_t>>
  mode_batches(container::svector<Index> const& idx, ExtentOverrides const& ov,
               std::shared_ptr<CostModel const> const& cm, std::size_t mode,
               std::size_t target_batch_size) {
    SEQUANT_ASSERT(mode < idx.size());
    Index const& ix = idx[mode];  // for the regime extent / slice partition
    std::size_t extent;
    if (auto it = ov.find(mode); it != ov.end())  // positional override
      extent = it->second;
    else
      extent = cm->regime().extent(ix);

    container::svector<std::pair<std::size_t, std::size_t>> out;
    if (target_batch_size == 0 || extent == 0) {
      out.push_back({0, extent});
      return out;
    }
    // Caller-supplied partition: if the mode's space has a recorded batch
    // partition (SizeRegime::space_slice_extents), the wet backend slices this
    // axis along whole tiles (mode_batches_of_trange1 reads the operand's real
    // TiledRange1), so a batch boundary always falls on a tile edge and a
    // (sub)range spanning N whole tiles yields N batches -- not extent/target
    // uniform blocks. The partition slices are those target-grouped tile edges
    // (batch_slice_extents_from_tiles applied the target once, at harvest), so
    // we emit the prefix of partition slices that sums to `extent`:
    //   - outer call (ov absent, extent == full axis) => all slices, the full
    //     partition (e.g. aux 672 -> [168,168,168,168], 4 batches);
    //   - nested call (ov narrowed the axis to one outer batch, extent < full)
    //     => the prefix reaching that extent, so a single-tile sub-range (168)
    //     is one atomic batch, matching the wet backend, instead of being
    //     re-sliced into ceil(168/64)=3 uniform blocks (which then cascade).
    // `target_batch_size` is not re-applied here: the partition already encodes
    // it. If `extent` does not land on a partition boundary (not tile-aligned),
    // fall through to uniform blocks. The dry-run stays model-agnostic -- it
    // only reads slice extents; the caller decided the tiling.
    auto const& slices = cm->regime().slice_extents(ix);
    if (!slices.empty()) {
      std::size_t lo = 0;
      for (std::size_t const s : slices) {
        if (lo >= extent) break;
        out.push_back({lo, lo + s});
        lo += s;
      }
      if (lo == extent) return out;  // extent tile-aligned to the partition
      out.clear();                   // not aligned -> uniform fallback below
    }
    // Fallback: uniform target_batch_size blocks (no partition recorded).
    for (std::size_t lo = 0; lo < extent; lo += target_batch_size)
      out.push_back({lo, std::min(extent, lo + target_batch_size)});
    return out;
  }

  /// The batches of a loop over the doublet axis \p axis, of doublet shift
  /// \p shift (SizeRegime::doublet_shift): blocks of the up half `[0, shift)`
  /// of its space. The space's recorded partition
  /// (SizeRegime::space_slice_extents), if any, gives the extents of the
  /// realized doublet blocks, each twice its up block; else
  /// `target_batch_size / 2` doublets each (at least one), as the target
  /// counts elements of the whole space.
  [[nodiscard]] static container::svector<std::pair<std::size_t, std::size_t>>
  doublet_batches(Index const& axis, std::shared_ptr<CostModel const> const& cm,
                  std::size_t shift, std::size_t target_batch_size) {
    container::svector<std::pair<std::size_t, std::size_t>> out;
    if (target_batch_size == 0) {
      out.push_back({0, shift});
      return out;
    }
    auto const& slices = cm->regime().slice_extents(axis);
    if (!slices.empty()) {
      std::size_t lo = 0;
      for (std::size_t const s : slices) {
        if (s % 2 != 0 || lo >= shift) break;
        out.push_back({lo, lo + s / 2});
        lo += s / 2;
      }
      if (lo == shift) return out;
      out.clear();  // no partition into doublet blocks -> uniform blocks
    }
    std::size_t const step = std::max<std::size_t>(target_batch_size / 2, 1);
    for (std::size_t lo = 0; lo < shift; lo += step)
      out.push_back({lo, std::min(shift, lo + step)});
    return out;
  }
};

}  // namespace detail

///
/// \brief Flat (non-CSV) zero-data tensor token.
///
/// Carries only its own literal outer index list (canon order -- the same
/// order \c EvalExpr::canon_indices()/annot() use, so \c slice_mode()/
/// \c mode_batches()'s positional `mode` argument indexes it correctly), an
/// \c ExtentOverrides table recording any runtime \c slice_mode()/
/// \c mode_batches() narrowing (keyed by Index so it survives reshaping
/// across prod/sum/permute), and a shared \c CostModel. No tensor data is
/// ever allocated or copied; every op is index-set bookkeeping plus a
/// CostModel query. Mirrors \c ResultTensorTAPP's structure
/// (backends/tapp/result.hpp) with every real-tensor line replaced by that
/// bookkeeping.
///
class ResultDryRun final : public Result {
 public:
  using Result::id_t;

  ResultDryRun(container::svector<Index> idxset,
               std::shared_ptr<CostModel const> cm,
               ExtentOverrides overrides = {}, ExtentOverrides lobounds = {})
      : Result{Payload{}},
        indices_{std::move(idxset)},
        cm_{std::move(cm)},
        overrides_{std::move(overrides)},
        lobounds_{std::move(lobounds)} {}
  [[nodiscard]] ExtentOverrides const& lobounds() const noexcept {
    return lobounds_;
  }

  [[nodiscard]] container::svector<Index> const& indices() const noexcept {
    return indices_;
  }
  [[nodiscard]] ExtentOverrides const& overrides() const noexcept {
    return overrides_;
  }

  /// the time-reversal state of the token (see ImageState)
  [[nodiscard]] ImageState const& image() const noexcept { return image_; }
  void set_image(ImageState s) { image_ = std::move(s); }
  /// whether this token is the on-disk form of its value (an assembly
  /// destination made by make_dryrun_array_ops' make_zeros_on_disk): it is
  /// charged to the disk, not to memory, and read through in_memory() or,
  /// a block of it, slice_mode()
  [[nodiscard]] bool is_on_disk() const noexcept override { return on_disk_; }
  void set_on_disk(bool v) noexcept { on_disk_ = v; }
  /// the value of an on-disk token, read whole: the same token, in memory
  /// (no copy is priced: the read is the operand of its consumer)
  [[nodiscard]] ResultPtr in_memory() const override {
    auto r = std::make_shared<ResultDryRun>(*this);
    r->on_disk_ = false;
    return r;
  }
  /// the bytes the token's value holds when it is materialized: its size
  /// even while it is read as a view (size_in_bytes() is 0 then)
  [[nodiscard]] std::size_t owned_bytes() const {
    return overrides_.size(
        [this] { return cm_->memsize(indices_, overrides_); });
  }
  /// a token read as a view of the value it was read from owns no bytes
  [[nodiscard]] bool is_buffer_alias() const noexcept override {
    return image_.view;
  }

  /// The contiguous `[lo, hi)` element range of outer mode \p mode assembled so
  /// far by write_into_slice() (empty `{0, 0}` if nothing written).
  [[nodiscard]] std::pair<std::size_t, std::size_t> assembled_range(
      std::size_t mode) const {
    if (auto it = assembled_.find(mode); it != assembled_.end())
      return it->second;
    return {0, 0};
  }

 private:
  struct Payload {};

  [[nodiscard]] id_t type_id() const noexcept override {
    return id_for_type<ResultDryRun>();
  }

  [[nodiscard]] ResultPtr sum(
      Result const& other,
      std::array<std::any, 3> const& annot) const override {
    if (auto const* o = detail::image_of(other)) {
      auto const a = Annot<annot_t>{annot};
      (void)detail::price_transient_copies(
          detail::sum_copies(a.lannot, image_.pending, a.rannot, o->pending),
          owned_bytes(), detail::owned_bytes_of(other));
    }
    return detail::DryRunOps::sum(indices_, overrides_, cm_, other, annot,
                                  lobounds_);
  }

  [[nodiscard]] ResultPtr prod(Result const& other,
                               std::array<std::any, 3> const& annot,
                               DeNest /*DeNestFlag*/) const override {
    if (other.is<ResultScalar<double>>()) {
      // a factor is a pending view of the TiledArray backend: the token
      // keeps its time-reversal state, relabeled from the operand's modes to
      // the result's
      auto const a = Annot<annot_t>{annot};
      return with_image(
          detail::DryRunOps::prod(indices_, overrides_, cm_, other, annot,
                                  lobounds_),
          std::array<std::any, 2>{std::any{a.lannot}, std::any{a.this_annot}});
    }
    // the copies the product makes to place pending half-signs and maps
    if (auto const* o = detail::image_of(other)) {
      auto const a = Annot<annot_t>{annot};
      std::size_t const lsize = owned_bytes(),
                        rsize = detail::owned_bytes_of(other);
      (void)detail::price_transient_copies(
          detail::placement_copies(a.lannot, image_.pending, lsize, a.rannot,
                                   o->pending, rsize, a.this_annot),
          lsize, rsize);
    }
    return detail::DryRunOps::prod(indices_, overrides_, cm_, other, annot,
                                   lobounds_);
  }

  [[nodiscard]] ResultPtr apply_transform(
      CanonTransform t, std::array<std::any, 2> const& ann) const override {
    sequant::detail::check_no_time_reversal(t);
    // The phase and the elementwise conjugation move no data in the size
    // model; only the relabeling can reorder modes, exactly as permute does.
    // A token read as an image stays one (the phase and the conjugation of
    // the time reversal follow its half exchanges). Read (not stored), the
    // TiledArray backend serves the value as a pending view of the array
    // read, which every consumer folds into its expression: a view here too,
    // no bytes of its own. Stored, the array is one of its own.
    auto r = permute(ann);
    if (!eval::detail::transform_for_store()) {
      auto const* had = detail::image_of(*r);
      ImageState st = had ? *had : ImageState{};
      st.view = true;
      st.relabeled = false;
      detail::set_image_of(*r, std::move(st));
    }
    return r;
  }
  /// A relabeling is a pending view of the TiledArray backend: the token
  /// keeps its time-reversal state, its pending maps following the modes
  [[nodiscard]] ResultPtr permute(
      std::array<std::any, 2> const& ann) const override {
    return with_image(
        detail::DryRunOps::permute(overrides_, cm_, ann, lobounds_), ann);
  }

  [[nodiscard]] ResultPtr pow(rational const& /*exponent*/) const override {
    price_materialized_read();
    return detail::DryRunOps::pow(indices_, overrides_, cm_, lobounds_);
  }

  [[nodiscard]] ResultPtr broadcast(
      std::array<std::any, 2> const& ann,
      container::svector<ResultPtr> const& new_mode_ranges) const override {
    price_materialized_read();
    return detail::DryRunOps::broadcast(indices_, overrides_, cm_, ann,
                                        new_mode_ranges, lobounds_);
  }

  [[nodiscard]] ResultPtr broadcast_scalar(
      Result const& /*scalar*/, std::array<std::any, 2> const& ann,
      container::svector<ResultPtr> const& new_mode_ranges) const override {
    return detail::DryRunOps::broadcast({}, {}, cm_, ann, new_mode_ranges);
  }

  /// A block is a pending view of the TiledArray backend: the token keeps
  /// its time-reversal state (a slice reorders no mode)
  [[nodiscard]] ResultPtr slice_mode(std::size_t mode, std::size_t elem_lo,
                                     std::size_t elem_hi) const override {
    auto r = detail::DryRunOps::slice_mode(indices_, overrides_, cm_, mode,
                                           elem_lo, elem_hi, lobounds_);
    if (!image_.pending.empty() || image_.view || image_.held)
      detail::set_image_of(*r, image_);
    return r;
  }

  /// A doublet block (DryRunOps::slice_mode_doublet), as slice_mode() takes
  /// a block
  [[nodiscard]] ResultPtr slice_mode_doublet(std::size_t mode,
                                             std::size_t elem_lo,
                                             std::size_t elem_hi,
                                             std::size_t shift) const override {
    auto r = detail::DryRunOps::slice_mode_doublet(
        indices_, overrides_, cm_, mode, elem_lo, elem_hi, shift, lobounds_);
    if (!image_.pending.empty() || image_.view || image_.held)
      detail::set_image_of(*r, image_);
    return r;
  }

  /// A half of a doublet block (DryRunOps::doublet_half), as slice_mode()
  /// takes a block; no half map pends on the halved mode (the TiledArray
  /// backend's half of a block's image is an alias of tiles, its sign a
  /// factor)
  [[nodiscard]] ResultPtr doublet_half(std::size_t mode,
                                       std::size_t half) const override {
    auto r = detail::DryRunOps::doublet_half(indices_, overrides_, cm_, mode,
                                             half, lobounds_);
    ImageState st = image_;
    if (mode < st.pending.size()) {
      st.pending[mode] = sequant::detail::HalfMap{};
      if (!sequant::detail::any_half_map(st.pending)) st.pending.clear();
    }
    if (!st.pending.empty() || st.view || st.held)
      detail::set_image_of(*r, std::move(st));
    return r;
  }

  /// The doublet block joined from this token and \p down
  /// (DryRunOps::join_doublet)
  [[nodiscard]] ResultPtr join_doublet(Result const& down,
                                       std::size_t mode) const override {
    return detail::DryRunOps::join_doublet(*this, down, mode, cm_);
  }

  /// The on-disk form of a token that stands for a pending view of the
  /// TiledArray backend (a stored image): the backend writes the value's
  /// array, its time-reversal half exchanges applied (materialized first,
  /// a transient copy, if it carries a half-sign or a half map), so what is
  /// read back carries none -- the token without its time-reversal state.
  /// Any other token has no on-disk form (null): the meter charges a value
  /// kept on disk to the disk by its size (see DiskSpill).
  [[nodiscard]] ResultPtr on_disk() const override {
    if (image_.pending.empty() && !image_.view) return nullptr;
    if (detail::needs_copy(indices_, image_.pending))
      (void)detail::price_transient_copies({true, false}, owned_bytes(), 0);
    auto r = std::make_shared<ResultDryRun>(*this);
    r->image_ = {};
    return r;
  }

  void write_into_slice(Result const& block, std::size_t mode,
                        std::size_t block_lo, std::size_t block_hi) override {
    write_block(block, mode, block_lo, block_hi, 0);
  }

  void write_into_slice_doublet(Result const& block, std::size_t mode,
                                std::size_t block_lo, std::size_t block_hi,
                                std::size_t shift) override {
    write_block(block, mode, block_lo, block_hi, shift);
  }

  /// write_into_slice(), or write_into_slice_doublet() for a non-zero
  /// \p shift (see DryRunOps::write_into_slice)
  void write_block(Result const& block, std::size_t mode, std::size_t block_lo,
                   std::size_t block_hi, std::size_t shift) {
    // the TiledArray backend writes into an array of the destination's own
    // and copies a block that carries a half-sign or a half map
    materialize_in_place();
    if (auto const* b = detail::image_of(block);
        b && detail::needs_copy(detail::indices_of(block), b->pending))
      (void)detail::price_transient_copies({false, true}, 0,
                                           detail::owned_bytes_of(block));
    overrides_.modify([&](ExtentOverrides& ov) {
      detail::DryRunOps::write_into_slice(indices_, ov, assembled_, cm_, block,
                                          mode, block_lo, block_hi, lobounds_,
                                          shift);
    });
  }

  void add_inplace(Result const& other) override {
    SEQUANT_ASSERT(other.is<ResultDryRun>() || other.is<ResultDryRunNested>());
    detail::check_accumulate_ranges(indices_, overrides_, lobounds_, other,
                                    cm_);
    overrides_ =
        detail::merge_overrides(overrides_, detail::overrides_of(other));
    lobounds_ = detail::merge_overrides(lobounds_, detail::lobounds_of(other));
    // the TiledArray backend accumulates into an array of the accumulator's
    // own (a pending view takes one first, its half-signs and maps applied)
    // and copies an addend that carries a half-sign or a half map
    materialize_in_place();
    if (auto const* o = detail::image_of(other);
        o && detail::needs_copy(detail::indices_of(other), o->pending)) {
      // a relabeled addend's own array is that copy, in the working set
      // already (ImageState::relabeled)
      if (o->relabeled)
        eval::detail::note_priced_copy(detail::owned_bytes_of(other));
      else
        (void)detail::price_transient_copies({false, true}, 0,
                                             detail::owned_bytes_of(other));
    }
  }

  /// A token that stands for a pending view of the TiledArray backend (an
  /// image read, or a value with half-signs or half maps pending) takes an
  /// array of its own, as the backend's get<>() makes one: priced as a copy,
  /// owned from then on
  void materialize_in_place() {
    // What the new array is made from stays alive beside it until the copy
    // is done, a transient of the op: the value a read took over
    // (ImageState::held), else this token's own array (a value with
    // half-signs or half maps pending); a view of a value held elsewhere adds
    // nothing.
    if (image_.pending.empty() && !image_.view) {
      // a slice of a value its read took over takes its own array
      if (image_.held)
        eval::detail::last_op_transient_bytes() += image_.held->size_in_bytes();
      image_.held.reset();
      return;
    }
    eval::detail::last_op_transient_bytes() +=
        image_.held ? image_.held->size_in_bytes()
                    : (image_.view ? 0 : owned_bytes());
    eval::detail::note_priced_copy(owned_bytes());
    image_ = {};
  }
  /// the copy the TiledArray backend makes of a pending view that an
  /// operation reads as an array (get<>()), priced: a transient of the
  /// operation
  void price_materialized_read() const {
    if (image_.pending.empty() && !image_.view) return;
    eval::detail::note_priced_copy(owned_bytes());
    eval::detail::last_op_transient_bytes() += owned_bytes();
  }

  [[nodiscard]] ResultPtr symmetrize() const override {
    price_materialized_read();
    return eval_result<ResultDryRun>(indices_, cm_, overrides_, lobounds_);
  }

  [[nodiscard]] ResultPtr antisymmetrize(size_t /*bra_rank*/) const override {
    price_materialized_read();
    return eval_result<ResultDryRun>(indices_, cm_, overrides_, lobounds_);
  }

  [[nodiscard]] ResultPtr mult_by_phase(std::int8_t /*factor*/) const override {
    auto r = eval_result<ResultDryRun>(indices_, cm_, overrides_, lobounds_);
    static_cast<ResultDryRun&>(*r).image_ = image_;
    return r;
  }

  /// \p r (this token relabeled by \p ann) with this token's time-reversal
  /// state, its pending maps following the relabeling
  [[nodiscard]] ResultPtr with_image(ResultPtr r,
                                     std::array<std::any, 2> const& ann) const {
    if (image_.pending.empty() && !image_.view && !image_.held) return r;
    ImageState st;
    st.view = image_.view;
    st.held = image_.held;
    st.relabeled = !image_.view && !image_.pending.empty();
    if (!image_.pending.empty()) {
      auto const pre = std::any_cast<annot_t>(ann[0]);
      auto const post = std::any_cast<annot_t>(ann[1]);
      st.pending.assign(post.size(), sequant::detail::HalfMap{});
      for (std::size_t k = 0; k != pre.size() && k != image_.pending.size();
           ++k)
        for (std::size_t q = 0; q != post.size(); ++q)
          if (post[q] == pre[k]) st.pending[q] = image_.pending[k];
    }
    detail::set_image_of(*r, std::move(st));
    return r;
  }

  /// A clone owns its array: the TiledArray backend makes one (a pending
  /// view applied, its half-signs and maps with it, or a held value copied).
  /// Priced as a copy.
  [[nodiscard]] ResultPtr clone() const override {
    auto r = std::make_shared<ResultDryRun>(*this);
    r->image_ = {};
    eval::detail::note_priced_copy(r->owned_bytes());
    return r;
  }

  /// a view owns no bytes, nor does a view or a slice of a value it keeps
  /// alive (ImageState::held, counted on its own by the working set), as the
  /// TiledArray backend's lazy block of its parent owns none
  [[nodiscard]] std::size_t size_in_bytes() const final {
    if (image_.view || image_.held) return 0;
    return owned_bytes();
  }

  [[nodiscard]] ResultPtr held_value() const override { return image_.held; }

  /// this token, keeping \p source alive beside itself; null when it is an
  /// array of its own as large as \p source (a whole relabeling, priced as a
  /// copy already)
  [[nodiscard]] ResultPtr holding_source(
      ResultPtr const& source) const override {
    if (!image_.view && source->size_in_bytes() <= owned_bytes())
      return nullptr;
    auto r = std::make_shared<ResultDryRun>(*this);
    r->image_.held = source;
    return r;
  }

  container::svector<Index> indices_;
  std::shared_ptr<CostModel const> cm_;
  /// positional extent overrides, with the size_in_bytes() they imply
  /// memoized: the meter asks every live token for it on every op
  detail::SizedOverrides overrides_;
  ExtentOverrides lobounds_;  // positional lobounds of sliced modes
  AssembledCoverage assembled_;
  ImageState image_;
  bool on_disk_ = false;
};

///
/// \brief CSV/PNO tensor-of-tensor zero-data token.
///
/// Like \c ResultDryRun, but additionally exposes an outer()/inner() split of
/// its (canon-order) index list -- inner = the proto-indexed (composite)
/// legs, e.g. a CSV amplitude's PNO domain leg `a_1<i_1,i_2>`; outer = every
/// other (plain) leg, e.g. the PAO index `mu~_1`. The split is purely an
/// observability/testing convenience: \c size_in_bytes()'s arithmetic is
/// identical to \c ResultDryRun's (\c CostModel::memsize already routes any
/// index list containing a proto-indexed entry through the moment-aware
/// `inner_pow` path internally, via \c tot_indices/inner_aware_volume --
/// content-driven, not type-driven), so tests that want to confirm "this used
/// the k-th moment, not extent^k" can inspect inner() directly.
///
/// Position semantics for \c slice_mode()/\c mode_batches(): the `mode`
/// argument the runtime passes is always resolved against the full
/// canon-order list (an optional trailing constructor argument, defaulting to
/// `outer ++ inner` when the caller does not need position accuracy, e.g. a
/// hand-built test instance); the \c DryRunLeafEvaluator (eval_expr.hpp)
/// always supplies the leaf's true \c canon_indices() order there, since only
/// leaf-constructed instances are ever sliced by the runtime (\c slice_mode()
/// is invoked only inside the batched evaluator's leaf-wrapping closure, never
/// on a prod()/sum()-produced intermediate).
///
class ResultDryRunNested final : public Result {
 public:
  using Result::id_t;

  ResultDryRunNested(container::svector<Index> outer,
                     container::svector<Index> inner,
                     std::shared_ptr<CostModel const> cm,
                     ExtentOverrides overrides = {},
                     container::svector<Index> canon_order = {},
                     ExtentOverrides lobounds = {})
      : Result{Payload{}},
        outer_{std::move(outer)},
        inner_{std::move(inner)},
        indices_{canon_order.empty()
                     ? [this] {
                         container::svector<Index> c = outer_;
                         c.insert(c.end(), inner_.begin(), inner_.end());
                         return c;
                       }()
                     : std::move(canon_order)},
        cm_{std::move(cm)},
        overrides_{std::move(overrides)},
        lobounds_{std::move(lobounds)} {}
  [[nodiscard]] ExtentOverrides const& lobounds() const noexcept {
    return lobounds_;
  }

  [[nodiscard]] container::svector<Index> const& outer() const noexcept {
    return outer_;
  }
  [[nodiscard]] container::svector<Index> const& inner() const noexcept {
    return inner_;
  }
  [[nodiscard]] container::svector<Index> const& indices() const noexcept {
    return indices_;
  }
  [[nodiscard]] ExtentOverrides const& overrides() const noexcept {
    return overrides_;
  }

  /// the time-reversal state of the token (see ImageState)
  [[nodiscard]] ImageState const& image() const noexcept { return image_; }
  void set_image(ImageState s) { image_ = std::move(s); }
  /// See \c ResultDryRun::is_on_disk.
  [[nodiscard]] bool is_on_disk() const noexcept override { return on_disk_; }
  void set_on_disk(bool v) noexcept { on_disk_ = v; }
  /// See \c ResultDryRun::in_memory.
  [[nodiscard]] ResultPtr in_memory() const override {
    auto r = std::make_shared<ResultDryRunNested>(*this);
    r->on_disk_ = false;
    return r;
  }
  /// the bytes the token's value holds when it is materialized: its size
  /// even while it is read as a view (size_in_bytes() is 0 then)
  [[nodiscard]] std::size_t owned_bytes() const {
    return overrides_.size(
        [this] { return cm_->memsize(indices_, overrides_); });
  }
  /// a token read as a view of the value it was read from owns no bytes
  [[nodiscard]] bool is_buffer_alias() const noexcept override {
    return image_.view;
  }

  /// The contiguous `[lo, hi)` element range of outer mode \p mode assembled so
  /// far by write_into_slice() (empty `{0, 0}` if nothing written).
  [[nodiscard]] std::pair<std::size_t, std::size_t> assembled_range(
      std::size_t mode) const {
    if (auto it = assembled_.find(mode); it != assembled_.end())
      return it->second;
    return {0, 0};
  }

 private:
  struct Payload {};

  [[nodiscard]] id_t type_id() const noexcept override {
    return id_for_type<ResultDryRunNested>();
  }

  [[nodiscard]] ResultPtr sum(
      Result const& other,
      std::array<std::any, 3> const& annot) const override {
    if (auto const* o = detail::image_of(other)) {
      auto const a = Annot<annot_t>{annot};
      (void)detail::price_transient_copies(
          detail::sum_copies(a.lannot, image_.pending, a.rannot, o->pending),
          owned_bytes(), detail::owned_bytes_of(other));
    }
    return detail::DryRunOps::sum(indices_, overrides_, cm_, other, annot,
                                  lobounds_);
  }

  [[nodiscard]] ResultPtr prod(Result const& other,
                               std::array<std::any, 3> const& annot,
                               DeNest /*DeNestFlag*/) const override {
    if (other.is<ResultScalar<double>>()) {
      // a factor is a pending view of the TiledArray backend: the token
      // keeps its time-reversal state, relabeled from the operand's modes to
      // the result's
      auto const a = Annot<annot_t>{annot};
      return with_image(
          detail::DryRunOps::prod(indices_, overrides_, cm_, other, annot,
                                  lobounds_),
          std::array<std::any, 2>{std::any{a.lannot}, std::any{a.this_annot}});
    }
    // the copies the product makes to place pending half-signs and maps
    if (auto const* o = detail::image_of(other)) {
      auto const a = Annot<annot_t>{annot};
      std::size_t const lsize = owned_bytes(),
                        rsize = detail::owned_bytes_of(other);
      (void)detail::price_transient_copies(
          detail::placement_copies(a.lannot, image_.pending, lsize, a.rannot,
                                   o->pending, rsize, a.this_annot),
          lsize, rsize);
    }
    return detail::DryRunOps::prod(indices_, overrides_, cm_, other, annot,
                                   lobounds_);
  }

  [[nodiscard]] ResultPtr apply_transform(
      CanonTransform t, std::array<std::any, 2> const& ann) const override {
    sequant::detail::check_no_time_reversal(t);
    // The phase and the elementwise conjugation move no data in the size
    // model; only the relabeling can reorder modes, exactly as permute does.
    // A token read as an image stays one (the phase and the conjugation of
    // the time reversal follow its half exchanges). Read (not stored), the
    // TiledArray backend serves the value as a pending view of the array
    // read, which every consumer folds into its expression: a view here too,
    // no bytes of its own. Stored, the array is one of its own.
    auto r = permute(ann);
    if (!eval::detail::transform_for_store()) {
      auto const* had = detail::image_of(*r);
      ImageState st = had ? *had : ImageState{};
      st.view = true;
      st.relabeled = false;
      detail::set_image_of(*r, std::move(st));
    }
    return r;
  }
  /// A relabeling is a pending view of the TiledArray backend: the token
  /// keeps its time-reversal state, its pending maps following the modes
  [[nodiscard]] ResultPtr permute(
      std::array<std::any, 2> const& ann) const override {
    return with_image(
        detail::DryRunOps::permute(overrides_, cm_, ann, lobounds_), ann);
  }

  [[nodiscard]] ResultPtr pow(rational const& /*exponent*/) const override {
    price_materialized_read();
    return detail::DryRunOps::pow(indices_, overrides_, cm_, lobounds_);
  }

  [[nodiscard]] ResultPtr broadcast(
      std::array<std::any, 2> const& ann,
      container::svector<ResultPtr> const& new_mode_ranges) const override {
    price_materialized_read();
    return detail::DryRunOps::broadcast(indices_, overrides_, cm_, ann,
                                        new_mode_ranges, lobounds_);
  }

  [[nodiscard]] ResultPtr broadcast_scalar(
      Result const& /*scalar*/, std::array<std::any, 2> const& ann,
      container::svector<ResultPtr> const& new_mode_ranges) const override {
    return detail::DryRunOps::broadcast({}, {}, cm_, ann, new_mode_ranges);
  }

  /// A block is a pending view of the TiledArray backend: the token keeps
  /// its time-reversal state (a slice reorders no mode)
  [[nodiscard]] ResultPtr slice_mode(std::size_t mode, std::size_t elem_lo,
                                     std::size_t elem_hi) const override {
    auto r = detail::DryRunOps::slice_mode(indices_, overrides_, cm_, mode,
                                           elem_lo, elem_hi, lobounds_);
    if (!image_.pending.empty() || image_.view || image_.held)
      detail::set_image_of(*r, image_);
    return r;
  }

  /// A doublet block (DryRunOps::slice_mode_doublet), as slice_mode() takes
  /// a block
  [[nodiscard]] ResultPtr slice_mode_doublet(std::size_t mode,
                                             std::size_t elem_lo,
                                             std::size_t elem_hi,
                                             std::size_t shift) const override {
    auto r = detail::DryRunOps::slice_mode_doublet(
        indices_, overrides_, cm_, mode, elem_lo, elem_hi, shift, lobounds_);
    if (!image_.pending.empty() || image_.view || image_.held)
      detail::set_image_of(*r, image_);
    return r;
  }

  /// A half of a doublet block (DryRunOps::doublet_half), as slice_mode()
  /// takes a block; no half map pends on the halved mode (the TiledArray
  /// backend's half of a block's image is an alias of tiles, its sign a
  /// factor)
  [[nodiscard]] ResultPtr doublet_half(std::size_t mode,
                                       std::size_t half) const override {
    auto r = detail::DryRunOps::doublet_half(indices_, overrides_, cm_, mode,
                                             half, lobounds_);
    ImageState st = image_;
    if (mode < st.pending.size()) {
      st.pending[mode] = sequant::detail::HalfMap{};
      if (!sequant::detail::any_half_map(st.pending)) st.pending.clear();
    }
    if (!st.pending.empty() || st.view || st.held)
      detail::set_image_of(*r, std::move(st));
    return r;
  }

  /// The doublet block joined from this token and \p down
  /// (DryRunOps::join_doublet)
  [[nodiscard]] ResultPtr join_doublet(Result const& down,
                                       std::size_t mode) const override {
    return detail::DryRunOps::join_doublet(*this, down, mode, cm_);
  }

  /// The on-disk form of a token that stands for a pending view of the
  /// TiledArray backend (a stored image): the backend writes the value's
  /// array, its time-reversal half exchanges applied (materialized first,
  /// a transient copy, if it carries a half-sign or a half map), so what is
  /// read back carries none -- the token without its time-reversal state.
  /// Any other token has no on-disk form (null): the meter charges a value
  /// kept on disk to the disk by its size (see DiskSpill).
  [[nodiscard]] ResultPtr on_disk() const override {
    if (image_.pending.empty() && !image_.view) return nullptr;
    if (detail::needs_copy(indices_, image_.pending))
      (void)detail::price_transient_copies({true, false}, owned_bytes(), 0);
    auto r = std::make_shared<ResultDryRunNested>(*this);
    r->image_ = {};
    return r;
  }

  void write_into_slice(Result const& block, std::size_t mode,
                        std::size_t block_lo, std::size_t block_hi) override {
    write_block(block, mode, block_lo, block_hi, 0);
  }

  void write_into_slice_doublet(Result const& block, std::size_t mode,
                                std::size_t block_lo, std::size_t block_hi,
                                std::size_t shift) override {
    write_block(block, mode, block_lo, block_hi, shift);
  }

  /// write_into_slice(), or write_into_slice_doublet() for a non-zero
  /// \p shift (see DryRunOps::write_into_slice)
  void write_block(Result const& block, std::size_t mode, std::size_t block_lo,
                   std::size_t block_hi, std::size_t shift) {
    // the TiledArray backend writes into an array of the destination's own
    // and copies a block that carries a half-sign or a half map
    materialize_in_place();
    if (auto const* b = detail::image_of(block);
        b && detail::needs_copy(detail::indices_of(block), b->pending))
      (void)detail::price_transient_copies({false, true}, 0,
                                           detail::owned_bytes_of(block));
    overrides_.modify([&](ExtentOverrides& ov) {
      detail::DryRunOps::write_into_slice(indices_, ov, assembled_, cm_, block,
                                          mode, block_lo, block_hi, lobounds_,
                                          shift);
    });
  }

  void add_inplace(Result const& other) override {
    SEQUANT_ASSERT(other.is<ResultDryRun>() || other.is<ResultDryRunNested>());
    detail::check_accumulate_ranges(indices_, overrides_, lobounds_, other,
                                    cm_);
    overrides_ =
        detail::merge_overrides(overrides_, detail::overrides_of(other));
    lobounds_ = detail::merge_overrides(lobounds_, detail::lobounds_of(other));
    // the TiledArray backend accumulates into an array of the accumulator's
    // own (a pending view takes one first, its half-signs and maps applied)
    // and copies an addend that carries a half-sign or a half map
    materialize_in_place();
    if (auto const* o = detail::image_of(other);
        o && detail::needs_copy(detail::indices_of(other), o->pending)) {
      // a relabeled addend's own array is that copy, in the working set
      // already (ImageState::relabeled)
      if (o->relabeled)
        eval::detail::note_priced_copy(detail::owned_bytes_of(other));
      else
        (void)detail::price_transient_copies({false, true}, 0,
                                             detail::owned_bytes_of(other));
    }
  }

  /// A token that stands for a pending view of the TiledArray backend (an
  /// image read, or a value with half-signs or half maps pending) takes an
  /// array of its own, as the backend's get<>() makes one: priced as a copy,
  /// owned from then on
  void materialize_in_place() {
    // What the new array is made from stays alive beside it until the copy
    // is done, a transient of the op: the value a read took over
    // (ImageState::held), else this token's own array (a value with
    // half-signs or half maps pending); a view of a value held elsewhere adds
    // nothing.
    if (image_.pending.empty() && !image_.view) {
      // a slice of a value its read took over takes its own array
      if (image_.held)
        eval::detail::last_op_transient_bytes() += image_.held->size_in_bytes();
      image_.held.reset();
      return;
    }
    eval::detail::last_op_transient_bytes() +=
        image_.held ? image_.held->size_in_bytes()
                    : (image_.view ? 0 : owned_bytes());
    eval::detail::note_priced_copy(owned_bytes());
    image_ = {};
  }
  /// the copy the TiledArray backend makes of a pending view that an
  /// operation reads as an array (get<>()), priced: a transient of the
  /// operation
  void price_materialized_read() const {
    if (image_.pending.empty() && !image_.view) return;
    eval::detail::note_priced_copy(owned_bytes());
    eval::detail::last_op_transient_bytes() += owned_bytes();
  }

  [[nodiscard]] ResultPtr symmetrize() const override {
    price_materialized_read();
    return eval_result<ResultDryRunNested>(outer_, inner_, cm_, overrides_,
                                           indices_, lobounds_);
  }

  [[nodiscard]] ResultPtr antisymmetrize(size_t /*bra_rank*/) const override {
    // the TiledArray backend has no nested antisymmetrizer: nothing is read
    return eval_result<ResultDryRunNested>(outer_, inner_, cm_, overrides_,
                                           indices_, lobounds_);
  }

  [[nodiscard]] ResultPtr mult_by_phase(std::int8_t /*factor*/) const override {
    auto r = eval_result<ResultDryRunNested>(outer_, inner_, cm_, overrides_,
                                             indices_, lobounds_);
    static_cast<ResultDryRunNested&>(*r).image_ = image_;
    return r;
  }

  /// \p r (this token relabeled by \p ann) with this token's time-reversal
  /// state, its pending maps following the relabeling
  [[nodiscard]] ResultPtr with_image(ResultPtr r,
                                     std::array<std::any, 2> const& ann) const {
    if (image_.pending.empty() && !image_.view && !image_.held) return r;
    ImageState st;
    st.view = image_.view;
    st.held = image_.held;
    st.relabeled = !image_.view && !image_.pending.empty();
    if (!image_.pending.empty()) {
      auto const pre = std::any_cast<annot_t>(ann[0]);
      auto const post = std::any_cast<annot_t>(ann[1]);
      st.pending.assign(post.size(), sequant::detail::HalfMap{});
      for (std::size_t k = 0; k != pre.size() && k != image_.pending.size();
           ++k)
        for (std::size_t q = 0; q != post.size(); ++q)
          if (post[q] == pre[k]) st.pending[q] = image_.pending[k];
    }
    detail::set_image_of(*r, std::move(st));
    return r;
  }

  /// See \c ResultDryRun::clone: owns its array, priced as a copy.
  [[nodiscard]] ResultPtr clone() const override {
    auto r = std::make_shared<ResultDryRunNested>(*this);
    r->image_ = {};
    eval::detail::note_priced_copy(r->owned_bytes());
    return r;
  }

  /// a view owns no bytes, nor does a view or a slice of a value it keeps
  /// alive (ImageState::held, counted on its own by the working set), as the
  /// TiledArray backend's lazy block of its parent owns none
  [[nodiscard]] std::size_t size_in_bytes() const final {
    if (image_.view || image_.held) return 0;
    return owned_bytes();
  }

  [[nodiscard]] ResultPtr held_value() const override { return image_.held; }

  /// this token, keeping \p source alive beside itself; null when it is an
  /// array of its own as large as \p source (a whole relabeling, priced as a
  /// copy already)
  [[nodiscard]] ResultPtr holding_source(
      ResultPtr const& source) const override {
    if (!image_.view && source->size_in_bytes() <= owned_bytes())
      return nullptr;
    auto r = std::make_shared<ResultDryRunNested>(*this);
    r->image_.held = source;
    return r;
  }

  container::svector<Index> outer_;
  container::svector<Index> inner_;
  container::svector<Index> indices_;  // canon order; outer_++inner_ content
  std::shared_ptr<CostModel const> cm_;
  /// positional extent overrides, with the size_in_bytes() they imply
  /// memoized: the meter asks every live token for it on every op
  detail::SizedOverrides overrides_;
  ExtentOverrides lobounds_;  // positional lobounds of sliced modes
  AssembledCoverage assembled_;
  ImageState image_;
  bool on_disk_ = false;
};

[[nodiscard]] inline ResultPtr make_dryrun_result(
    container::svector<Index> idx, std::shared_ptr<CostModel const> cm,
    ExtentOverrides overrides, ExtentOverrides lobounds) {
  if (!detail::has_proto(idx))
    return eval_result<ResultDryRun>(std::move(idx), std::move(cm),
                                     std::move(overrides), std::move(lobounds));
  container::svector<Index> outer, inner;
  for (auto const& ix : idx)
    (ix.has_proto_indices() ? inner : outer).push_back(ix);
  return eval_result<ResultDryRunNested>(std::move(outer), std::move(inner),
                                         std::move(cm), std::move(overrides),
                                         std::move(idx), std::move(lobounds));
}

namespace detail {

[[nodiscard]] inline container::svector<Index> indices_of(Result const& r) {
  if (r.is<ResultDryRun>()) return r.as<ResultDryRun>().indices();
  SEQUANT_ASSERT(r.is<ResultDryRunNested>());
  return r.as<ResultDryRunNested>().indices();
}

[[nodiscard]] inline ExtentOverrides overrides_of(Result const& r) {
  if (r.is<ResultDryRun>()) return r.as<ResultDryRun>().overrides();
  SEQUANT_ASSERT(r.is<ResultDryRunNested>());
  return r.as<ResultDryRunNested>().overrides();
}
[[nodiscard]] inline ExtentOverrides lobounds_of(Result const& r) {
  if (r.is<ResultDryRun>()) return r.as<ResultDryRun>().lobounds();
  SEQUANT_ASSERT(r.is<ResultDryRunNested>());
  return r.as<ResultDryRunNested>().lobounds();
}

inline ImageState const* image_of(Result const& r) {
  if (r.is<ResultDryRun>()) return &r.as<ResultDryRun>().image();
  if (r.is<ResultDryRunNested>()) return &r.as<ResultDryRunNested>().image();
  return nullptr;
}
inline void set_image_of(Result& r, ImageState s) {
  if (r.is<ResultDryRun>())
    static_cast<ResultDryRun&>(r).set_image(std::move(s));
  else if (r.is<ResultDryRunNested>())
    static_cast<ResultDryRunNested&>(r).set_image(std::move(s));
}
/// marks the dry-run token \p r as the on-disk form of its value, or not
inline void set_on_disk(Result& r, bool v) {
  if (r.is<ResultDryRun>())
    static_cast<ResultDryRun&>(r).set_on_disk(v);
  else if (r.is<ResultDryRunNested>())
    static_cast<ResultDryRunNested&>(r).set_on_disk(v);
}
inline std::size_t owned_bytes_of(Result const& r) {
  if (r.is<ResultDryRun>()) return r.as<ResultDryRun>().owned_bytes();
  if (r.is<ResultDryRunNested>())
    return r.as<ResultDryRunNested>().owned_bytes();
  return 0;
}
/// a copy of the dry-run tensor token \p r: bookkeeping, no copy priced
inline ResultPtr copy_token(Result const& r) {
  if (r.is<ResultDryRun>())
    return std::make_shared<ResultDryRun>(r.as<ResultDryRun>());
  SEQUANT_ASSERT(r.is<ResultDryRunNested>());
  return std::make_shared<ResultDryRunNested>(r.as<ResultDryRunNested>());
}

}  // namespace detail

/// \brief Build a \c BackendArrayOps for the dry-run cost backend.
///
/// \details The dry-run analogue of \c make_ta_array_ops: \c make_zeros returns
/// a full-extent dry-run token shaped by the descriptor (every mode at its
/// space's natural \c CostModel extent), and \c axis_batches partitions an
/// axis's full space extent exactly
/// as \c DryRunOps::mode_batches does for an unsliced, override-free
/// single-mode token (so the dry run realizes the same batch count the wet
/// backend does, via the shared \c SizeRegime::space_slice_extents partition).
/// Install it on the eval cache (\c CacheManager::set_array_ops) for a dry-run
/// batched eval.
/// \param zeros_on_disk also install make_zeros_on_disk: a full-extent token
///        that is the on-disk form of its value (see DiskSpill::measured_bytes)
[[nodiscard]] inline BackendArrayOps make_dryrun_array_ops(
    std::shared_ptr<CostModel const> cm, bool zeros_on_disk = false) {
  BackendArrayOps aops;
  aops.axis_batches = [cm](Index const& axis, std::size_t target_batch_size) {
    if (auto const shift = cm->regime().doublet_shift(axis))
      return detail::DryRunOps::doublet_batches(axis, cm, shift,
                                                target_batch_size);
    return detail::DryRunOps::mode_batches(container::svector<Index>{axis}, {},
                                           cm, /*mode=*/0, target_batch_size);
  };
  // the doublet spaces the regime declares (SizeRegime::doublet_spaces)
  if (!cm->regime().doublet_spaces.empty())
    aops.axis_doublet_shift = [cm](Index const& axis) {
      return cm->regime().doublet_shift(axis);
    };
  aops.make_zeros =
      [cm](container::vector<Index> const& descriptor) -> ResultPtr {
    return make_dryrun_result(
        container::svector<Index>(descriptor.begin(), descriptor.end()), cm);
  };
  // a same-shape token with no flops, carrying the half exchanges composed
  // with those it had: read, a view of the value read (no bytes of its own,
  // as the TiledArray backend's alias view); stored, an array of its own. A
  // doublet block's half exchanges are a whole mode's: the same token.
  aops.time_reverse =
      [](Result const& operand, Index::index_vector const& /*indices*/,
         container::svector<HalfExchange> const& exchange,
         container::svector<DoubletBlock> const& /*doublets*/) -> ResultPtr {
    auto r = detail::copy_token(operand);
    auto const* had = detail::image_of(operand);
    SEQUANT_ASSERT(had && "dryrun time_reverse: no dry-run tensor token");
    ImageState st;
    st.held = had->held;
    st.pending = had->pending;
    if (st.pending.empty())
      st.pending.assign(exchange.size(), sequant::detail::HalfMap{});
    SEQUANT_ASSERT(st.pending.size() == exchange.size());
    for (std::size_t k = 0; k != exchange.size(); ++k)
      st.pending[k] =
          sequant::detail::split_sign(sequant::detail::half_map(exchange[k]) *
                                      st.pending[k])
              .second;
    if (!sequant::detail::any_half_map(st.pending)) st.pending.clear();
    st.view = !eval::detail::transform_for_store();
    detail::set_image_of(*r, std::move(st));
    return r;
  };
  if (zeros_on_disk)
    aops.make_zeros_on_disk =
        [cm](container::vector<Index> const& descriptor) -> ResultPtr {
      auto r = make_dryrun_result(
          container::svector<Index>(descriptor.begin(), descriptor.end()), cm);
      detail::set_on_disk(*r, true);
      return r;
    };
  return aops;
}

}  // namespace sequant::eval::dryrun

#endif  // SEQUANT_CORE_EVAL_BACKENDS_DRYRUN_RESULT_HPP
