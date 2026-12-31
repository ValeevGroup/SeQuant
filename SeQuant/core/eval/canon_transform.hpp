#ifndef SEQUANT_CORE_EVAL_CANON_TRANSFORM_HPP
#define SEQUANT_CORE_EVAL_CANON_TRANSFORM_HPP

#include <SeQuant/core/container.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/utility/exception.hpp>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <utility>

namespace sequant {

///
/// \brief How time reversal acts on one mode of a stored array.
///
/// \details A mode over a spin-free index of a space whose flavoured subspaces
/// are registered Kramers partners (a Kramers-union mode) ranges over the up
/// half followed by the down half, and time reversal exchanges the two
/// halves: `Signed` gives the up half of the image `+` the down half of the
/// source and its down half `-` the up half of the source, `Unsigned`
/// exchanges them without a sign. A mode over a flavoured index reads the
/// same block of its partner space, and a mode without a flavour is read in
/// place: `None` for both.
enum class HalfExchange : std::uint8_t { None, Unsigned, Signed };

///
/// \brief Canonicalization byproduct mapping a node's _cached_ canonical result
///        to the value the node denotes. Applied on retrieval
///        (see apply_canon_transform in eval.hpp) and excluded from the node's
///        own (slot) hash, so that every transform of one canonical value
///        shares its slot. conj/braket_swap do enter the parent's structural
///        hash via structural_salt(): a uniform conjugation hoists, a mixed
///        one salts (see doc/developer/conjugation.rst, "The eval boundary").
///
/// \details The value a node denotes is `phase * [conj] [F]` of the stored
/// array, mode by mode, F the time reversal: the elementwise conjugate with
/// the halves of the modes exchanged as the entries of `time_reversed` say.
/// The entries are numbered as the canonical indices of the node are
/// (EvalExpr::canon_indices). The mode order is no channel: every member of
/// a family lists its own labels in the stored order. F commutes with the
/// phase and the conjugation, and `F o F = (-1)^n`, n the number of `Signed`
/// entries, so a time reversal is not its own inverse (see inverse()).
struct CanonTransform {
  std::int8_t phase = 1;     ///< +/-1 linear byproduct (antisymmetric reorder)
  bool conj = false;         ///< elementwise complex conjugation
  bool braket_swap = false;  ///< bra<->ket transposition of the canonical slots
  /// engaged: the node is the time-reversal image of the stored value, one
  /// entry per stored mode (none for a scalar)
  std::optional<container::svector<HalfExchange>> time_reversed = std::nullopt;

  [[nodiscard]] bool trivial() const noexcept {
    return phase == 1 && !conj && !braket_swap && !time_reversed;
  }
  /// salt for the _parent_'s hash combination: conj/swap only -- the phase
  /// is no part of it (a product folds its children's phases into its own
  /// transform; a sum has phase 1 and combines the phase of each summand
  /// that has one into that summand's hash, see sum_chain in eval_expr.cpp),
  /// and neither is the time reversal: the identity of a product comes from
  /// its own flattened, oriented network, and a Sum or a unary node takes
  /// the time reversal of its operands into account itself
  [[nodiscard]] std::size_t structural_salt() const noexcept {
    return (conj ? 1u : 0u) | (braket_swap ? 2u : 0u);
  }
  /// @return the number of modes whose halves the time reversal exchanges
  ///         with a sign; 0 if this is no time reversal
  [[nodiscard]] std::size_t n_signed() const noexcept {
    std::size_t n = 0;
    if (time_reversed)
      for (auto const h : *time_reversed)
        if (h == HalfExchange::Signed) ++n;
    return n;
  }
  friend bool operator==(CanonTransform const&,
                         CanonTransform const&) = default;
};

/// @return whether @p tr hoists out of a product or a sum node: elementwise
/// conjugation distributes over contraction and addition
/// (`(A·B)꙳ = A꙳·B꙳`, `(Σ T)꙳ = Σ T꙳`), while a bra<->ket exchange respells
/// the node's own result -- the partition its placeholder is built from --
/// so a transform carrying one salts the parent's hash instead
[[nodiscard]] inline bool hoistable(CanonTransform const& tr) noexcept {
  return tr.conj && !tr.braket_swap;
}

/// @return the composition "@p a after @p b": phases multiply, conj/swap
/// compose as Z2, and two time reversals cancel, leaving `-1` for every mode
/// that both exchange with a sign (the signed exchange applied twice)
/// @throw Exception if both are time reversals of different mode
///        signatures: a mode signed by one and exchanged without a sign by
///        the other would leave a sign on one half only, which no transform
///        carries
[[nodiscard]] inline CanonTransform compose(CanonTransform const& a,
                                            CanonTransform const& b) {
  CanonTransform result{.phase = static_cast<std::int8_t>(a.phase * b.phase),
                        .conj = a.conj != b.conj,
                        .braket_swap = a.braket_swap != b.braket_swap};
  if (a.time_reversed && b.time_reversed) {
    if (*a.time_reversed != *b.time_reversed)
      throw Exception(
          "compose: two time reversals of different mode signatures");
    if (a.n_signed() % 2)
      result.phase = static_cast<std::int8_t>(-result.phase);
  } else if (a.time_reversed) {
    result.time_reversed = a.time_reversed;
  } else if (b.time_reversed) {
    result.time_reversed = b.time_reversed;
  }
  return result;
}

/// @return the transform that undoes @p t: what turns the value a node
/// denotes into the array stored for it. The time reversal is its own
/// inverse up to `-1` for every mode it exchanges with a sign.
[[nodiscard]] inline CanonTransform inverse(CanonTransform const& t) {
  CanonTransform result = t;
  if (t.n_signed() % 2) result.phase = static_cast<std::int8_t>(-result.phase);
  return result;
}

namespace detail {

/// A signed permutation of the two halves of a Kramers-union mode: the
/// matrix [[a, b], [c, d]] acting on the pair (⇑ half, ⇓ half) of a mode, so
/// that the mapped value's ⇑ half is a·(⇑ half) + b·(⇓ half) of the source
/// and its ⇓ half c·(⇑ half) + d·(⇓ half), element by element (one of a, b
/// and one of c, d is ±1, the other 0). The time reversal's half exchanges
/// are two of them (half_map()): Unsigned [[0, 1], [1, 0]], Signed
/// [[0, 1], [-1, 0]]; composing them with each other and transposing them
/// (a signed permutation's inverse) gives the others, the sign on the ⇓ half
/// alone [[1, 0], [0, -1]] among them. A pending view applies them to the
/// inner modes of a nested value (ArrayView::inner_maps), and a product
/// places them on its operands and its result (place_inner_maps).
struct HalfMap {
  std::int8_t a = 1, b = 0, c = 0, d = 1;

  [[nodiscard]] bool operator==(HalfMap const&) const = default;
  [[nodiscard]] bool identity() const noexcept { return *this == HalfMap{}; }
  /// whether it exchanges the halves (else it keeps them in place)
  [[nodiscard]] bool swaps() const noexcept { return a == 0; }
  /// the inverse, as of any signed permutation
  [[nodiscard]] HalfMap transposed() const noexcept { return {a, c, b, d}; }
  /// this map applied after \p o
  [[nodiscard]] HalfMap operator*(HalfMap const& o) const noexcept {
    auto const m = [](int x, int y, int z, int w) {
      return static_cast<std::int8_t>(x * y + z * w);
    };
    return {m(a, o.a, b, o.c), m(a, o.b, b, o.d), m(c, o.a, d, o.c),
            m(c, o.b, d, o.d)};
  }
  /// the halves exchanged as the map exchanges them, without signs
  [[nodiscard]] HalfMap unsigned_part() const noexcept {
    return swaps() ? HalfMap{0, 1, 1, 0} : HalfMap{};
  }
};

/// \return the half map of a half exchange of the time reversal
[[nodiscard]] inline HalfMap half_map(HalfExchange x) noexcept {
  switch (x) {
    case HalfExchange::None:
      return {};
    case HalfExchange::Unsigned:
      return {0, 1, 1, 0};
    case HalfExchange::Signed:
      return {0, 1, -1, 0};
  }
  return {};
}

/// \return \p m as a factor ±1 times the map whose nonzero entry in the ⇑ row
///         is +1
[[nodiscard]] inline std::pair<std::int8_t, HalfMap> split_sign(
    HalfMap const& m) noexcept {
  std::int8_t const g = m.a != 0 ? m.a : m.b;
  return {g, HalfMap{static_cast<std::int8_t>(g * m.a),
                     static_cast<std::int8_t>(g * m.b),
                     static_cast<std::int8_t>(g * m.c),
                     static_cast<std::int8_t>(g * m.d)}};
}

/// whether \p maps maps anything (an empty list maps nothing)
[[nodiscard]] inline bool any_half_map(
    container::svector<HalfMap> const& maps) noexcept {
  return std::ranges::any_of(maps,
                             [](HalfMap const& m) { return !m.identity(); });
}

/// \return whether the map, its sign divided out (split_sign), still signs
///         a half: the half-sign an image's view carries on an outer mode
[[nodiscard]] inline bool signs_a_half(HalfMap const& m) noexcept {
  auto const n = split_sign(m).second;
  return n.c == -1 || n.d == -1;
}

}  // namespace detail

/// The slice guard's refusal: a value read or stored as a time-reversal image
/// is a slice along a mode whose halves the time reversal exchanges (a block
/// of a Kramers-union mode, whose halves are not exchanged inside the block),
/// or along a flavoured mode by the loop over the other flavour. The batched
/// evaluators and the dry run throw it alike, so a caller that batched the
/// space of mode() can name that space.
class SlicedTimeReversalImage : public Exception {
 public:
  /// what was sliced
  enum class Cause {
    /// a Kramers-union mode the time reversal exchanges (by a loop over the
    /// union space)
    exchanged_union_mode,
    /// a flavoured mode, by the loop over the other flavour (the two loops
    /// are one only under the Kramers-blind loop fusion)
    loop_over_other_flavour
  };

  SlicedTimeReversalImage(std::string const& what, Index mode,
                          Cause cause = Cause::exchanged_union_mode)
      : Exception(what), mode_(std::move(mode)), cause_(cause) {}

  /// \return the sliced mode, as the value carries it
  [[nodiscard]] Index const& mode() const noexcept { return mode_; }
  /// \return what was sliced
  [[nodiscard]] Cause cause() const noexcept { return cause_; }

 private:
  Index mode_;
  Cause cause_;
};

}  // namespace sequant

#endif  // SEQUANT_CORE_EVAL_CANON_TRANSFORM_HPP
