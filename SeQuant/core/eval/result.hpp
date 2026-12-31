#ifndef SEQUANT_EVAL_RESULT_HPP
#define SEQUANT_EVAL_RESULT_HPP

#include <SeQuant/core/eval/canon_transform.hpp>
#include <SeQuant/core/eval/fwd.hpp>

#include <SeQuant/core/algorithm.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/hash.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/logger.hpp>
#include <SeQuant/core/rational.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/string.hpp>

#include <range/v3/range/conversion.hpp>
#include <range/v3/view/intersperse.hpp>
#include <range/v3/view/iota.hpp>
#include <range/v3/view/join.hpp>
#include <range/v3/view/transform.hpp>

#include <any>
#include <cstdint>
#include <memory>
#include <string>
#include <utility>

namespace sequant {

// implementation details of the eval Result layer; prefer sequant::detail over
// an unnamed namespace in a header (see CppCoreGuidelines SF.21 / "Use unnamed
// namespaces in headers ... no" guidance)
namespace detail {

[[maybe_unused]] inline Exception invalid_operand(
    std::string_view msg = "Invalid operand for binary op") noexcept {
  return Exception{std::string{msg}};
}

[[maybe_unused]] inline Exception unimplemented_method(
    std::string_view msg) noexcept {
  return Exception{
      std::string{"Not implemented in this derived class: "}.append(msg)};
}

/// \throw Exception if \p t carries a time reversal, which
///        Result::apply_transform does not apply (see
///        BackendArrayOps::time_reverse)
inline void check_no_time_reversal(CanonTransform const& t) {
  if (t.time_reversed)
    throw Exception(
        "Result::apply_transform: the time reversal of a transform is "
        "applied through BackendArrayOps::time_reverse, not here");
}

// It is an iterator type
template <typename It>
struct IterPair {
  It first, second;
  IterPair(It beg, It end) noexcept : first{beg}, second{end} {};
};

template <typename It>
void swap(IterPair<It>& l, IterPair<It>& r) {
  using std::iter_swap;
  std::iter_swap(l.first, r.first);
  std::iter_swap(l.second, r.second);
}

template <typename It>
bool operator<(IterPair<It> const& l, IterPair<It> const& r) noexcept {
  return *l.first < *r.first;
}

using perm_t = container::svector<size_t>;

struct SymmetricParticleRange {
  perm_t::iterator bra_beg;
  perm_t::iterator ket_beg;
  size_t nparticles;
};

struct ParticleRange {
  perm_t::iterator beg;
  size_t size;
};

inline bool valid_particle_range(SymmetricParticleRange const& rng) {
  using std::distance;
  auto bra_end = rng.bra_beg + rng.nparticles;
  auto ket_end = rng.ket_beg + rng.nparticles;
  return std::is_sorted(rng.bra_beg, bra_end) &&
         std::is_sorted(rng.ket_beg, ket_end) &&
         distance(rng.bra_beg, bra_end) == distance(rng.ket_beg, ket_end);
}

inline auto iter_pairs(SymmetricParticleRange const& rng) {
  using ranges::views::iota;
  using ranges::views::transform;

  return iota(size_t{0}, rng.nparticles)  //
         | transform([b = rng.bra_beg, k = rng.ket_beg](auto i) {
             return IterPair{b + i, k + i};
           });
}

///
/// \brief This function permutes the given range of antisymmetric particles
///        in-place and calls the given callback function with the parity of the
///        permutation as the argument.
///
/// \param rng The antisymmetric particle range.
///
/// \param call_back A function object which is called with the parity of the
///                  particle antisymmetric permutation.
///
template <typename F, typename = std::enable_if_t<std::is_invocable_v<F, int>>>
void antisymmetric_permutation(ParticleRange const& rng, F call_back) {
  // if the range has 1 or no elements, there is no permutation
  if (rng.size <= 1) {
    call_back(0);
    return;
  }
  int parity = 0;
  auto end = rng.beg + rng.size;
  for (auto yn = true; yn; yn = next_permutation_parity(parity, rng.beg, end)) {
    call_back(parity);
  }
}

///
/// \brief This function permutes the given range of symmetric particles
///        in-place and calls the given callback function.
///
/// \param rng The symmetric particle range.
///
/// \param call_back A function object which is called after permutation.
///
template <typename F, typename = std::enable_if_t<std::is_invocable_v<F>>>
void symmetric_permutation(SymmetricParticleRange const& rng, F call_back) {
  auto ips = iter_pairs(rng) | ranges::to_vector;
  do {
    call_back();
  } while (std::next_permutation(ips.begin(), ips.end()));
}

template <typename RngOfOrdinals>
std::string ords_to_annot(RngOfOrdinals const& ords) {
  return join_strings<std::string>(ords, ",",
                                   [](auto x) { return std::to_string(x); });
}

/// Maps an integer annot value to a short symbolic name (i0, i1, ...).
/// BTAS/TAPP annot vectors carry index hashes rather than small ordinals,
/// so raw values look like 6073936079388559375. The mapping is process-
/// global and monotonic so the same hash gets the same label across log
/// lines, which makes a trace easy to follow.
inline std::string annot_label(std::int64_t key) noexcept {
  static container::unordered_map<std::int64_t, std::string> labels;
  static std::size_t next_id = 0;
  if (auto it = labels.find(key); it != labels.end()) return it->second;
  auto name = "i" + std::to_string(next_id++);
  return labels.emplace(key, std::move(name)).first->second;
}

template <typename RngOfOrdinals>
std::string ords_to_labels(RngOfOrdinals const& ords) {
  return join_strings<std::string>(ords, ",", [](auto x) {
    return annot_label(static_cast<std::int64_t>(x));
  });
}

template <typename... Args>
inline void log_result([[maybe_unused]] Args const&... args) noexcept {
#ifdef SEQUANT_EVAL_TRACE
  auto& l = Logger::instance();
  if (l.eval.level > 1) write_log(l, args...);
#endif
}

template <typename... Args>
inline void log_constant(Args const&... args) noexcept {
  log_result("[CONST] ", args...);
}

}  // namespace detail

/******************************************************************************/

///
/// \brief Factory function for Result objects.
///
/// \tparam T A concrete type derived from Result.
/// \tparam Args The argument types for the constructor of T.
/// \param args The arguments for the constructor of T.
/// \return ResultPtr object.
///
template <typename T, typename... Args>
ResultPtr eval_result(Args&&... args) noexcept {
  return std::make_shared<T>(std::forward<Args>(args)...);
}

///
/// \brief This class represents a triplet of annotations used in a tensor
///        contraction or summation.
///
/// \tparam T Annotation type eg. TA::DistArray takes std::string.
///
template <typename T>
struct Annot {
  explicit Annot(std::array<std::any, 3> const& a)
      : lannot(std::any_cast<T>(a[0])),
        rannot(std::any_cast<T>(a[1])),
        this_annot(std::any_cast<T>(a[2])) {}

  /// Annotation of the left operand.
  T const lannot;

  /// Annotation of the right operand.
  T const rannot;

  /// Annotation of the result.
  T const this_annot;
};

///
/// \brief A type-erased class for the result of an evaluation. An object of
///        this class can represent a tensor (eg. TA::DistArray,
///        btas::Tensor, etc.) or a scalar (eg. double, std::complex
///        etc.).
///
class Result {
 public:
  using id_t = size_t;

  virtual ~Result() noexcept = default;

  /// \return a compact, human-readable rendering of the backing tensor's
  ///         tiled range (for eval traces -- lets a reader spot a
  ///         sliced-vs-unsliced mode mismatch that a release build's elided
  ///         TA_ASSERT would otherwise let deadlock). Default empty for
  ///         backends with no tiled range (e.g. DryRun). A distributed backend
  ///         also appends where the data lives, per
  ///         \c Logger::eval.placement while the eval trace is printed
  ///         (\c Logger::eval.level > 0); at placement levels 2 and up that
  ///         part is computed by a collective reduction, so the call must then
  ///         be made on every rank.
  [[nodiscard]] virtual std::string trange_annot() const { return {}; }

  ///
  /// \return Returns true if the concrete type of the object is T.
  ///
  template <typename T>
  [[nodiscard]] bool is() const noexcept {
    return this->type_id() == id_for_type<std::decay_t<T>>();
  }

  ///
  /// \return T const& where T is the concrete type of the object.
  ///
  template <typename T>
  [[nodiscard]] T const& as() const {
    SEQUANT_ASSERT(this->is<std::decay_t<T>>());
    return static_cast<T const&>(*this);
  }

  ///
  /// \brief Sum other Result object with this object.
  ///
  /// @note In std::array<std::any, 3> is expected to be [l,r,res] where
  ///       the elements are the annotations for left, right and result
  ///       respectively.
  ///
  [[nodiscard]] virtual ResultPtr sum(Result const&,
                                      std::array<std::any, 3> const&) const = 0;

  ///
  /// \brief Perform product binary operation with this object and other.
  ///
  /// @note In std::array<std::any, 3> is expected to be [l,r,res] where
  ///       the elements are the annotations for left, right and result
  ///       respectively.
  ///
  [[nodiscard]] virtual ResultPtr prod(Result const&,
                                       std::array<std::any, 3> const&,
                                       DeNest DeNestFlag) const = 0;

  ///
  /// \brief prod() with \p delta the value of a Kronecker delta of two
  ///        indices that can refer to the same state. A delta of indices of
  ///        disjoint spaces (sequant::disjoint()) is zero, and is given to
  ///        prod() instead.
  ///
  /// The result is that of prod(), whatever the form of \p delta.
  ///
  /// For the supplier of \p delta: a backend may give the product to prod(),
  /// so \p delta must be an operand that prod() takes, and its elements are
  /// read in every build. The array is held by reference, and a backend may
  /// keep what it read of it for as long as the array exists: its elements
  /// must not be changed in place once it has been given.
  ///
  /// For a backend that overrides this: where \p delta is the matrix whose
  /// element (i, j), in the element coordinates of its two modes (which may
  /// cover different element ranges), is 1 if i == j and 0 otherwise, its
  /// contraction with a tensor over one mode renames the mode and moves the
  /// tensor's elements to the element range of the other mode of the delta:
  /// those outside it are dropped, and the rest of the range is zero. That
  /// needs no arithmetic. The override must find out whether \p delta has
  /// that form: the same state need not have the same element coordinate in
  /// two spaces (a subspace numbered from zero, a space that holds the
  /// orbitals of one spin after those of the other), and the matrix is then
  /// of another form, whose product is that of prod().
  ///
  /// @note The annotations are [this, delta, result].
  ///
  [[nodiscard]] virtual ResultPtr prod_with_kronecker(
      Result const& delta, std::array<std::any, 3> const& annot,
      DeNest DeNestFlag) const {
    return prod(delta, annot, DeNestFlag);
  }

  ///
  /// \brief Permute this object according to the annotations in the argument.
  ///
  /// @note In std::array<std::any, 2> is expected to be [pre,post] where
  ///       the elements are the annotations for the eval result before
  ///       permutation and after permutation respectively.
  ///
  [[nodiscard]] virtual ResultPtr permute(
      std::array<std::any, 2> const&) const = 0;

  ///
  /// \brief Applies a canonicalization transform to this result on
  /// retrieval: the returned result equals `phase * (conj? elementwise-conj)`
  /// of this, with slots relabeled per \p ann ({source annot, target annot};
  /// equal annots = no transposition). The caller handles the trivial
  /// transform (returns the ResultPtr unchanged, exactly as apply_phase
  /// short-circuits phase==1). Not pure: only data-bearing results
  /// implement it; the default throws.
  /// \note The time reversal of \p t (CanonTransform::time_reversed) is not
  ///       this method's: the caller applies it first, through
  ///       BackendArrayOps::time_reverse (see transform_result in eval.hpp),
  ///       and an implementation throws if \p t still carries one (see
  ///       check_no_time_reversal).
  ///
  [[nodiscard]] virtual ResultPtr apply_transform(
      CanonTransform /*t*/, std::array<std::any, 2> const& /*ann*/) const {
    throw detail::unimplemented_method("apply_transform");
  }

  ///
  /// \brief The real part of this result. Re is a projection (not an
  /// involution), so unlike the conjugation channels it is served by a
  /// dedicated IR node (EvalOp::RealPart), not by CanonTransform. Not pure:
  /// only scalar-backed results need it today (the conjugate-pair fold emits
  /// Re/Im of fully contracted c-number networks); the default throws.
  ///
  [[nodiscard]] virtual ResultPtr real_part() const {
    throw detail::unimplemented_method("real_part");
  }

  ///
  /// \brief The imaginary part of this result; see real_part().
  ///
  [[nodiscard]] virtual ResultPtr imag_part() const {
    throw detail::unimplemented_method("imag_part");
  }

  ///
  /// \brief Raise every element of this result to the power \p exponent.
  ///
  /// Used to evaluate the EvalOp::Power IR node. Returns a fresh result of the
  /// same layout as this one (the node's canon indices are its operand's); this
  /// result is not modified. An integer exponent is exact (repeated
  /// multiplication, and the reciprocal for a negative exponent); any other
  /// goes through \c std::pow on the element type with the exponent converted
  /// to \c double (for complex elements, \c std::pow(std::complex, double)).
  /// A zero element raised to a negative power yields `inf` per IEEE; it is
  /// neither checked nor asserted. Not a pure virtual: only tensor-backed
  /// results need it; the default throws.
  ///
  [[nodiscard]] virtual ResultPtr pow(rational const& /*exponent*/) const {
    throw detail::unimplemented_method("pow");
  }

  ///
  /// \brief Expand this result over the modes it lacks.
  ///
  /// Used to evaluate the EvalOp::Broadcast IR node. Returns a fresh result
  /// over the modes of \p ann[1] that is constant along every mode absent
  /// from \p ann[0] and equals this result along the others. \p ann is
  /// [operand_annot, result_annot]; the result's modes are a superset of this
  /// result's. \p new_mode_ranges holds one rank-1 result per mode of the
  /// result that this result lacks (none if it lacks none), in the result's
  /// mode order, built by BackendArrayOps::make_zeros (and restricted to the
  /// current batch when a batch loop runs over that mode): the result's range
  /// along that mode is that result's range. A mode this result carries keeps
  /// this result's range. Not a pure virtual: only tensor-backed results need
  /// it; the default throws. A ResultScalar forwards to broadcast_scalar() of
  /// \p new_mode_ranges' first element.
  ///
  [[nodiscard]] virtual ResultPtr broadcast(
      std::array<std::any, 2> const& /*ann*/,
      container::svector<ResultPtr> const& /*new_mode_ranges*/) const {
    throw detail::unimplemented_method("broadcast");
  }

  ///
  /// \brief Expand the scalar \p scalar over every mode of \p ann[1].
  ///
  /// The broadcast() of a scalar operand (a ResultScalar), dispatched to the
  /// backend's tensor type through the first of \p new_mode_ranges, which
  /// hold one rank-1 result per mode of the result (see broadcast()). Returns
  /// a fresh result every element of which is \p scalar's value; this result
  /// is not modified. Not a pure virtual: only tensor-backed results need it;
  /// the default throws.
  ///
  [[nodiscard]] virtual ResultPtr broadcast_scalar(
      Result const& /*scalar*/, std::array<std::any, 2> const& /*ann*/,
      container::svector<ResultPtr> const& /*new_mode_ranges*/) const {
    throw detail::unimplemented_method("broadcast_scalar");
  }

  ///
  /// \brief Restrict this result to a contiguous *element* range of one mode.
  ///
  /// Keeps elements `[elem_lo, elem_hi)` of mode \p mode and all elements of
  /// every other mode. Element semantics keep this backend-neutral (no notion
  /// of tiles); a tiled backend may require `[elem_lo, elem_hi)` to fall on
  /// tile boundaries (mode_batches() returns such ranges). Used to evaluate a
  /// tensor network in batches over a contracted index (see
  /// make_batched_custom_evaluator): slicing every leaf that carries the index,
  /// evaluating, and summing reproduces the full contraction. Not a pure
  /// virtual: only tensor-backed results need it; the default throws.
  ///
  [[nodiscard]] virtual ResultPtr slice_mode(std::size_t /*mode*/,
                                             std::size_t /*elem_lo*/,
                                             std::size_t /*elem_hi*/) const {
    throw detail::unimplemented_method("slice_mode");
  }

  ///
  /// \brief Scatter \p block into the `[block_lo, block_hi)` element slice of
  ///        this result's mode \p mode.
  ///
  /// The inverse of slice_mode(): where slice_mode() gathers one contiguous
  /// element block out of a mode, write_into_slice() scatters a per-block
  /// result into a pre-sized destination's `[block_lo, block_hi)` slice along
  /// outer \p mode, leaving every other mode untouched. Used to assemble a
  /// result that is evaluated one block at a time over a partitioned
  /// (Hadamard/spectator) mode: partitioning the mode into disjoint blocks,
  /// evaluating each, and write_into_slice()-ing each block into its slice
  /// reconstructs the whole result. Unlike add_inplace() (which accumulates,
  /// correct only for a contracted mode), the blocks are disjoint slices of
  /// one pre-sized result. Element semantics keep this backend-neutral (no
  /// notion of tiles); a tiled backend may require `[block_lo, block_hi)` to
  /// fall on tile boundaries and preserves each mode's element lobound. Not a
  /// pure virtual: only tensor-backed results need it; the default throws.
  /// Mirrors the slice_mode() precedent.
  ///
  virtual void write_into_slice(Result const& /*block*/, std::size_t /*mode*/,
                                std::size_t /*block_lo*/,
                                std::size_t /*block_hi*/) {
    throw detail::unimplemented_method("write_into_slice");
  }

  ///
  /// \brief Restrict this result to a doublet block of one mode: elements
  ///        `[elem_lo, elem_hi)` and `[elem_lo + shift, elem_hi + shift)`
  ///        of mode \p mode, joined into one mode of extent
  ///        `2 (elem_hi - elem_lo)`, the first range first.
  ///
  /// The slice a batch loop over a doublet axis takes
  /// (BackendArrayOps::axis_doublet_shift): `[elem_lo, elem_hi)` is a block
  /// of the up half of a Kramers-union mode, \p shift the offset of the down
  /// half, and the joined block [up block | down block] is closed under the
  /// exchange of the halves, as the whole mode is. Every other mode keeps all
  /// its elements. Element semantics, as slice_mode(): a backend places the
  /// joined mode as it places a slice (a backend that rebases a slice to
  /// zero rebases this one too). Requires `elem_hi - elem_lo <= shift` (the
  /// two ranges do not overlap) and `elem_hi + shift` within the mode. Not a
  /// pure virtual: the default throws (not implemented by this backend).
  ///
  [[nodiscard]] virtual ResultPtr slice_mode_doublet(
      std::size_t /*mode*/, std::size_t /*elem_lo*/, std::size_t /*elem_hi*/,
      std::size_t /*shift*/) const {
    throw detail::unimplemented_method("slice_mode_doublet");
  }

  ///
  /// \brief Scatter the doublet block \p block into elements
  ///        `[block_lo, block_hi)` and `[block_lo + shift, block_hi + shift)`
  ///        of this result's mode \p mode.
  ///
  /// The inverse of slice_mode_doublet(), as write_into_slice() is of
  /// slice_mode(): \p block's mode \p mode has extent
  /// `2 (block_hi - block_lo)`, its first half written to the first range and
  /// its second half to the second; every other mode of \p block is this
  /// result's. Writing the doublet blocks of a partition of the up half
  /// rebuilds the whole mode. Not a pure virtual: the default throws (not
  /// implemented by this backend).
  ///
  virtual void write_into_slice_doublet(Result const& /*block*/,
                                        std::size_t /*mode*/,
                                        std::size_t /*block_lo*/,
                                        std::size_t /*block_hi*/,
                                        std::size_t /*shift*/) {
    throw detail::unimplemented_method("write_into_slice_doublet");
  }

  ///
  /// \brief One half of mode \p mode of this result, a doublet block (see
  ///        slice_mode_doublet()): the first half (\p half 0, the up block)
  ///        or the second (\p half 1, the down block).
  ///
  /// The two halves of a doublet block are congruent. A half keeps the
  /// element coordinates it has in this result (a backend that rebases a
  /// slice to zero rebases this one too), so the down half follows the up
  /// half as it does in the joined mode. Every other mode keeps all its
  /// elements. Not a pure virtual: the default throws (not implemented by
  /// this backend).
  ///
  [[nodiscard]] virtual ResultPtr doublet_half(std::size_t /*mode*/,
                                               std::size_t /*half*/) const {
    throw detail::unimplemented_method("doublet_half");
  }

  ///
  /// \brief The doublet block of mode \p mode whose up half is this result
  ///        and whose down half is \p down: the inverse of doublet_half().
  ///
  /// \p down is laid out as this result is along every mode, and along
  /// \p mode it has as many elements, tiled congruently by a backend that
  /// tiles; where its mode \p mode begins is not read. The joined mode
  /// begins where this result's mode does and is laid out as
  /// slice_mode_doublet() lays out a doublet block, the up half first. Not a
  /// pure virtual: the default throws (not implemented by this backend).
  ///
  [[nodiscard]] virtual ResultPtr join_doublet(Result const& /*down*/,
                                               std::size_t /*mode*/) const {
    throw detail::unimplemented_method("join_doublet");
  }

  ///
  /// \brief Build a zero-filled result shaped like \c *this but with mode
  ///        \p mode carrying the FULL extent of an external (spectator) axis.
  ///
  /// Used to PRE-SIZE the destination of an external-axis scatter (see
  /// make_batched_custom_evaluator's External branch): \c *this is one block
  /// partial (the node's result with the external axis sliced to a single
  /// block, but full on every other mode), and \p axis_src is the unsliced
  /// axis-carrying leaf whose mode \p axis_src_mode holds the external axis at
  /// its FULL extent/tiling. The returned result has \c *this's TiledRange with
  /// dim \p mode replaced by \c axis_src's dim \p axis_src_mode, zero-filled,
  /// so the per-block partials can be write_into_slice()d into their disjoint
  /// slices. \p axis_src's tiling on \p axis_src_mode must be the tiling the
  /// block partials slice from (guaranteed when both derive from the same
  /// leaf). Not a pure virtual: only tensor-backed results need it; the default
  /// throws. Mirrors the slice_mode()/write_into_slice() precedent.
  ///
  [[nodiscard]] virtual ResultPtr pre_sized_zeros_over_mode(
      std::size_t /*mode*/, Result const& /*axis_src*/,
      std::size_t /*axis_src_mode*/) const {
    throw detail::unimplemented_method("pre_sized_zeros_over_mode");
  }

  ///
  /// \brief Add other Result object into this object.
  ///
  /// \name keeping a value on disk
  /// A backend that can keep a value on disk gives it a second, *on-disk*
  /// form: a result that holds the same value without holding it in memory.
  /// The on-disk form is for storage, not arithmetic: of the operations
  /// above it need only support \c slice_mode, which reads a slice into
  /// memory, and \c write_into_slice, which writes a block (and their
  /// doublet forms, for a value batched over a doublet axis); the rest may
  /// throw. \c size_in_bytes of an on-disk form is the size of the value,
  /// wherever it is.
  /// @{

  /// \return this value in its on-disk form, or null if this kind of result
  ///         cannot be kept on disk (the default). This result is unchanged;
  ///         its memory is released when it is.
  [[nodiscard]] virtual ResultPtr on_disk() const { return nullptr; }

  /// \return whether this result is the on-disk form of a value.
  [[nodiscard]] virtual bool is_on_disk() const noexcept { return false; }

  /// \return whether this result is lazily evaluated: its value is computed
  ///         when it is read (in_memory(), or slice_mode() for a block of it)
  ///         and is not held. A lazy result takes no part in arithmetic
  ///         itself: the evaluator reads it first (apply_one_op, the cell
  ///         registry).
  [[nodiscard]] virtual bool is_lazy() const noexcept { return false; }

  /// \return the value of this on-disk or lazy result, whole, in memory.
  ///         Only those forms implement it; the default throws.
  [[nodiscard]] virtual ResultPtr in_memory() const {
    throw detail::unimplemented_method("in_memory");
  }
  /// @}

  virtual void add_inplace(Result const&) = 0;

  /// Diagnostic: the Frobenius norm of the held value (0 for scalars and
  /// backends without a numeric norm). Default throws.
  [[nodiscard]] virtual double norm2() const {
    throw detail::unimplemented_method("norm2");
  }
  /// Diagnostic: a short description of the held value's layout (e.g. the
  /// tiled range of an array). Default: empty.
  [[nodiscard]] virtual std::string layout_desc() const { return {}; }
  /// Diagnostic: tile-by-tile comparison with another value of the same
  /// kind: counts of tiles present (non-zero) only here / only there, and the
  /// norm of the difference restricted to those one-sided tiles. Default:
  /// empty.
  [[nodiscard]] virtual std::string tile_diff(Result const& /*other*/) const {
    return {};
  }

  ///
  /// \brief An independently owned deep copy of this result.
  ///
  /// The copy shares no mutable state with this object: \c add_inplace() or
  /// \c write_into_slice() on either one leaves the other unchanged. Needed
  /// wherever an accumulation takes ownership of a buffer it does not own --
  /// the ordered executor's Assemble step seeds its running sum from the
  /// first batch's partial, which may still be read again (the producing cell
  /// has life left, or is persistent across evaluations) and so must not be
  /// mutated in place.
  ///
  [[nodiscard]] virtual ResultPtr clone() const = 0;

  ///
  /// \brief Particle symmetrize the eval result
  ///
  [[nodiscard]] virtual ResultPtr symmetrize() const = 0;

  ///
  /// \brief Particle antisymmetrize the eval result
  ///
  [[nodiscard]] virtual ResultPtr antisymmetrize(size_t bra_rank) const = 0;

  [[nodiscard]] bool has_value() const noexcept;

  [[nodiscard]] virtual ResultPtr mult_by_phase(std::int8_t) const = 0;

  ///
  /// \return Cast the type-erased data to the type \tparam T, and return a ref.
  ///
  /// A result that is a pending view of another result's storage (see
  /// is_buffer_alias()) materializes its value here first, once.
  template <typename T>
  [[nodiscard]] T& get() {
    ensure_materialized();
    SEQUANT_ASSERT(has_value());
    return *std::any_cast<T>(&value_);
  }

  ///
  /// \return Cast the type-erased data to the type \tparam T, and return a
  ///         const ref.
  ///
  /// A result that is a pending view of another result's storage (see
  /// is_buffer_alias()) materializes its value here first, once.
  template <typename T>
  [[nodiscard]] T const& get() const {
    ensure_materialized();
    SEQUANT_ASSERT(has_value());
    return *std::any_cast<const T>(&value_);
  }

  /// \return true while this result stands for a transformation of another
  ///         result's storage that has not been applied -- a batch slice, a
  ///         mode permutation, a conjugation, a scaling by a constant -- and
  ///         so shares that storage instead of holding its own: it costs no
  ///         allocation, and a backend consumer that can take the
  ///         transformation into its own expression does so instead of
  ///         asking for the value. get<T>() applies it (once) on demand.
  ///         Default: false (a value held).
  [[nodiscard]] virtual bool is_buffer_alias() const noexcept { return false; }

  /// @return the bytes of storage this result keeps alive that no other
  ///         result accounts for: for a result that holds its own value, the
  ///         value's size. Storage shared between results (see
  ///         is_buffer_alias()) is meant to be reported by exactly one of
  ///         them; a backend that cannot tell which may approximate this, so
  ///         a sum over results is exact only where results never share
  ///         storage. Within SeQuant it feeds diagnostics (the eval trace,
  ///         the peak monitor, the residency counts), not evaluation.
  [[nodiscard]] virtual std::size_t size_in_bytes() const = 0;

  /// @return the size of the object in bytes, measured even where
  ///         size_in_bytes() is switched off for cost: a backend whose
  ///         measurement is collective (TiledArray's) gates size_in_bytes()
  ///         behind the eval trace, since the trace calls it on every op; the
  ///         schedule document's run record calls this once per production
  ///         instead. Default: size_in_bytes().
  [[nodiscard]] virtual std::size_t measured_size_in_bytes() const {
    return size_in_bytes();
  }

  /// @return what stands for this value -- a slice or a time-reversal view
  ///         of \p source, or another value read from it -- while it keeps
  ///         \p source alive beside itself: the value its reader took over
  ///         (the last read of a cell, CellRegistry::take; a cache entry at
  ///         its last access; a leaf nobody else holds), which the view holds
  ///         through the op that consumes it. Null (the default) where the
  ///         backend accounts for that itself: TiledArray's views report their
  ///         parent's bytes when they are its only holder
  ///         (measured_size_in_bytes). The dry run, whose views own no bytes,
  ///         keeps \p source (see held_value).
  [[nodiscard]] virtual ResultPtr holding_source(
      ResultPtr const& source) const {
    (void)source;
    return nullptr;
  }

  /// @return the value this result keeps alive beside itself (see
  ///         holding_source), or null. A working-set sample counts it once,
  ///         and not when it is counted otherwise (an operand of the same op,
  ///         a resident value; log::working_set_given).
  [[nodiscard]] virtual ResultPtr held_value() const { return nullptr; }

  /// Diagnostic (analysis-only): force any deferred/asynchronous computation
  /// backing this result to complete. Default no-op (scalars are always ready);
  /// distributed-array backends override to fence their world. Used to make an
  /// otherwise lazily-executed op's wall-clock timer capture execution rather
  /// than just dispatch, when SEQUANT_UT_FORCE_SYNC is set at the call site.
  virtual void fence() const noexcept {}

 protected:
  template <typename T,
            typename = std::enable_if_t<!std::is_convertible_v<T, Result>>>
  explicit Result(T&& arg) noexcept
      : value_{std::make_any<std::decay_t<T>>(std::forward<T>(arg))} {}

  /// a result without a value yet: a pending view (see is_buffer_alias()),
  /// which stores its value through reset_value() when first asked for it
  Result() noexcept = default;

  /// Stores \p value as this result's value. Logically const: a pending view
  /// materializing itself does not change what the result stands for.

  /// Called by get<T>() before the cast: a pending view materializes its value
  /// here (reset_value()). Default no-op.

  [[nodiscard]] virtual id_t type_id() const noexcept = 0;

  /// @brief hook for lazily-transformed results: called by get<>() before
  /// handing out the stored value, so a result that carries a pending
  /// transform (see e.g. ResultTensorTA::is_view) materializes it here.
  /// Default: no-op.
  virtual void ensure_materialized() const {}

  /// @return the stored value _without_ the materialization hook (for a
  ///         backend's own lazy paths)
  template <typename T>
  [[nodiscard]] T const& raw() const {
    SEQUANT_ASSERT(has_value());
    return *std::any_cast<const T>(&value_);
  }

  /// replaces the stored value (used by ensure_materialized overrides)
  template <typename T>
  void reset_value(T&& arg) const {
    value_ = std::make_any<std::decay_t<T>>(std::forward<T>(arg));
  }

  template <typename T>
  [[nodiscard]] static id_t id_for_type() noexcept {
    static id_t id = next_id();
    return id;
  }

 private:
  /// mutable so that a pending view can materialize itself on first read
  /// through a const handle. _Not_ thread-safe: a Result is owned by one
  /// evaluation (the serial evaluate() stack / cache); concurrent get<>() on
  /// a pending view is not supported
  mutable std::any value_;

  [[nodiscard]] static id_t next_id() noexcept;
};

///
/// \brief Result for a constant or a variable value.
///
/// \tparam T numeric type of the constant value (eg. double, complex<double>,
///         etc.)
template <typename T>
class ResultScalar final : public Result {
 public:
  using Result::id_t;

  explicit ResultScalar(T v) noexcept : Result{std::move(v)} {}

  [[nodiscard]] T value() const noexcept { return get<T>(); }

  [[nodiscard]] ResultPtr clone() const override {
    return std::make_shared<ResultScalar<T>>(value());
  }

  [[nodiscard]] ResultPtr sum(Result const& other,
                              std::array<std::any, 3> const&) const override {
    if (other.is<ResultScalar<T>>()) {
      auto const& o = other.as<ResultScalar<T>>();
      auto s = value() + o.value();

      detail::log_constant(value(), " + ", o.value(), " = ", s, "\n");

      return eval_result<ResultScalar<T>>(s);
    } else {
      throw detail::invalid_operand();
    }
  }

  [[nodiscard]] ResultPtr prod(Result const& other,
                               std::array<std::any, 3> const& maybe_empty,
                               DeNest DeNestFlag) const override {
    if (other.is<ResultScalar<T>>()) {
      auto const& o = other.as<ResultScalar<T>>();
      auto p = value() * o.value();

      detail::log_constant(value(), " * ", o.value(), " = ", p, "\n");

      return eval_result<ResultScalar<T>>(value() * o.value());
    } else {
      auto maybe_empty_ = maybe_empty;
      std::swap(maybe_empty_[0], maybe_empty_[1]);
      return other.prod(*this, maybe_empty_, DeNestFlag);
    }
  }

  [[nodiscard]] ResultPtr permute(
      std::array<std::any, 2> const&) const override {
    throw detail::unimplemented_method("permute");
  }

  [[nodiscard]] ResultPtr broadcast(
      std::array<std::any, 2> const& ann,
      container::svector<ResultPtr> const& new_mode_ranges) const override {
    SEQUANT_ASSERT(!new_mode_ranges.empty());
    return new_mode_ranges.front()->broadcast_scalar(*this, ann,
                                                     new_mode_ranges);
  }

  void add_inplace(Result const& other) override {
    SEQUANT_ASSERT(other.is<ResultScalar<T>>());
    detail::log_constant(value(), " += ", other.get<T>(), "\n");
    auto& val = get<T>();
    val += other.get<T>();
  }

  [[nodiscard]] ResultPtr symmetrize() const override {
    throw detail::unimplemented_method("symmetrize");
  }

  [[nodiscard]] ResultPtr antisymmetrize(size_t /*bra_rank*/) const override {
    throw detail::unimplemented_method("antisymmetrize");
  }

  [[nodiscard]] ResultPtr mult_by_phase(std::int8_t factor) const override {
    return eval_result<ResultScalar<T>>(value() * T(factor));
  }

  [[nodiscard]] ResultPtr apply_transform(
      CanonTransform t, std::array<std::any, 2> const&) const override {
    auto v = value();
    if constexpr (!std::is_arithmetic_v<T>) {
      using std::conj;
      if (t.conj) v = conj(v);
    }
    return eval_result<ResultScalar<T>>(v * T(t.phase));
  }

  [[nodiscard]] ResultPtr real_part() const override {
    if constexpr (std::is_arithmetic_v<T>) {
      return eval_result<ResultScalar<T>>(value());
    } else {
      using std::real;
      return eval_result<ResultScalar<T>>(T(real(value())));
    }
  }

  [[nodiscard]] ResultPtr imag_part() const override {
    if constexpr (std::is_arithmetic_v<T>) {
      return eval_result<ResultScalar<T>>(T{0});
    } else {
      using std::imag;
      return eval_result<ResultScalar<T>>(T(imag(value())));
    }
  }

 private:
  [[nodiscard]] id_t type_id() const noexcept override {
    return id_for_type<ResultScalar<T>>();
  }

  [[nodiscard]] std::size_t size_in_bytes() const final { return sizeof(T); }
};

}  // namespace sequant

#endif  // SEQUANT_EVAL_RESULT_HPP
