//
// Created by Eduard Valeyev on 2019-02-13.
//

#ifndef SEQUANT_ATTR_HPP
#define SEQUANT_ATTR_HPP

#include <SeQuant/core/utility/macros.hpp>

#include <cassert>
#include <compare>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <initializer_list>
#include <ostream>
#include <span>
#include <string>
#include <type_traits>

namespace sequant {

/// whether a basis (IndexBasis::metric()) is orthonormal
enum class IndexBasisMetric : std::uint8_t { Unit, General };
/// @deprecated the metric is a property of a basis, use IndexBasisMetric
using IndexSpaceMetric [[deprecated("use IndexBasisMetric")]] =
    IndexBasisMetric;

/// describes the scalar field over which the vector spaces representing the
/// bra/ket modes are defined. Physically this is a single global choice for a
/// computation, but it is carried as per-basis metadata (IndexBasis::field(),
/// which for the own basis of a space is IndexSpace::field()); a tensor's
/// effective field is resolved from its bra/ket bases (see
/// sequant::base_field), so a global real/complex switch is expressed by
/// setting the field uniformly on all spaces. It controls how the
/// bra<->ket (Riesz) dual pairing is realized -- linearly via a symmetric
/// bilinear form (`Field::Real`, the adjoint is the transpose) or antilinearly
/// via a Hermitian sesquilinear form (`Field::Complex`, the adjoint is the
/// conjugate-transpose). Together with a tensor's #Hermiticity it determines
/// the tensor's #BraKetSymmetry.
/// @sa Hermiticity, BraKetSymmetry, to_braket_symmetry, IndexBasis::field,
///     sequant::base_field
enum class Field : std::uint8_t { Real, Complex };

// clang-format off
/// describes supported symmetries of tensorial objects with respect to permutations of columns (in tensor notation), i.e., pairs of {bra[i],ket[i]} slots
// clang-format on
enum class ColumnSymmetry : std::uint8_t { Symm, Nonsymm };

// clang-format off
/// describes supported symmetries of bra or ket of _particle-symmetric_ tensorial objects
/// @note bra or ket can be symmetric or antisymmetric only if the tensor is particle-symmetric, otherwise it does not make sense to permute indices corresponding to distinguishable particles
// clang-format on
enum class Symmetry : std::uint8_t { Symm, Antisymm, Nonsymm };

/// describes supported symmetries of tensorial objects w.r.t. bra-ket exchange,
/// i.e., the swap of bra slot bundle with ket slot bundle
///
/// @note Currently there is no support for swapping bra index with the ket
///       index for a single particle, only whole bra-ket swaps are considered.
enum class BraKetSymmetry : std::uint8_t { Symm, Conjugate, Nonsymm };

/// describes the abstract symmetry of a tensorial object under (Hermitian)
/// adjoint, i.e. whether the abstract tensor equals (`Hermitian`), equals minus
/// (`AntiHermitian`), or is unrelated to (`NonHermitian`) its own adjoint.
///
/// Unlike #BraKetSymmetry this is a field-agnostic property of the abstract
/// tensor: e.g. a 2-electron integral is `Hermitian` whether the computation is
/// real or complex, a cluster amplitude is `NonHermitian` in either. The
/// observable bra<->ket exchange symmetry (#BraKetSymmetry) is the *derived*
/// composition of this trait with the ambient #Field (see to_braket_symmetry):
/// `Hermitian` becomes `Symm` over a real field and `Conjugate` over a complex
/// one; the remaining cases become `Nonsymm`.
/// @note `AntiHermitian` cannot yet be represented in #BraKetSymmetry (which
///       lacks the antisymmetric cases) and therefore currently derives to
///       `Nonsymm`; the trait is recorded for forward compatibility.
enum class Hermiticity : std::uint8_t {
  Hermitian,
  AntiHermitian,
  NonHermitian
};

/// @return the bra<->ket exchange symmetry implied by a tensor's @p hermiticity
///         (a field-agnostic abstract trait) over the scalar @p field
/// @sa Hermiticity, Field, BraKetSymmetry
inline BraKetSymmetry to_braket_symmetry(Hermiticity hermiticity, Field field) {
  switch (hermiticity) {
    case Hermiticity::Hermitian:
      return field == Field::Real ? BraKetSymmetry::Symm
                                  : BraKetSymmetry::Conjugate;
    case Hermiticity::AntiHermitian:
      // BraKetSymmetry has no antisymmetric/anti-conjugate cases yet
      return BraKetSymmetry::Nonsymm;
    case Hermiticity::NonHermitian:
      return BraKetSymmetry::Nonsymm;
  }
  SEQUANT_UNREACHABLE;
}

/// @return the (field-agnostic) #Hermiticity consistent with @p
/// braket_symmetry;
///         used to back-fill the trait when a tensor is constructed by
///         specifying its #BraKetSymmetry directly (legacy/explicit path).
/// @note `Symm` and `Conjugate` both map to `Hermitian` (they differ only in
///       the field, which is not encoded here); `Nonsymm` maps to
///       `NonHermitian` (the `AntiHermitian` preimage is not recoverable).
inline Hermiticity to_hermiticity(BraKetSymmetry braket_symmetry) {
  switch (braket_symmetry) {
    case BraKetSymmetry::Symm:
    case BraKetSymmetry::Conjugate:
      return Hermiticity::Hermitian;
    case BraKetSymmetry::Nonsymm:
      return Hermiticity::NonHermitian;
  }
  SEQUANT_UNREACHABLE;
}

/// describes whether to SEQUANT_ASSERT the vector space semantics of bra/ket
/// slots in tensor networks
/// @sa Context::assert_strict_braket_symmetry
enum class AssertStrictBraKetSymmetry : std::uint8_t { Yes, No };

/// describes whether tensor networks require the slots that hold an index of
/// a basis with a general metric to have a variance
/// @sa Context::assert_strict_slot_variance
enum class AssertStrictSlotVariance : std::uint8_t { Yes, No };

/// describes type of single-particle basis
enum class SPBasis : std::uint8_t { Spinor, Spinfree };

inline std::wstring to_wstring(Symmetry sym) {
  switch (sym) {
    case Symmetry::Symm:
      return L"symmetric";
    case Symmetry::Antisymm:
      return L"antisymmetric";
    case Symmetry::Nonsymm:
      return L"nonsymmetric";
  }

  SEQUANT_UNREACHABLE;
}

enum class BraKetPos : std::uint8_t {
  Bra,
  Ket,
};

/// index slot types
///
/// @note This does not include slot bundles, like braket, etc.
enum class SlotType : std::uint8_t {
  Bra = 0b1,
  Ket = 0b10,
  Aux = 0b100,
  Proto = 0b1000,
};

template <typename CharT, typename Traits>
std::basic_ostream<CharT, Traits>& operator<<(
    std::basic_ostream<CharT, Traits>& stream, SlotType origin) {
  switch (origin) {
    case SlotType::Bra:
      stream << "Bra";
      break;
    case SlotType::Ket:
      stream << "Ket";
      break;
    case SlotType::Aux:
      stream << "Aux";
      break;
    case SlotType::Proto:
      stream << "Proto";
      break;
  }
  return stream;
}

struct SlotTypes {
  std::underlying_type_t<SlotType> active = 0;

  constexpr SlotTypes(SlotType type)
      : active(static_cast<decltype(active)>(type)) {}
  constexpr SlotTypes(decltype(active) val) : active(val) {}

  constexpr bool operator==(const SlotTypes&) const = default;
  constexpr auto operator<=>(const SlotTypes&) const = default;

  constexpr bool operator&(SlotType type) const {
    return active & static_cast<decltype(active)>(type);
  }

  constexpr SlotTypes operator|(SlotType type) const {
    return {static_cast<decltype(active)>(active |
                                          static_cast<decltype(active)>(type))};
  }
};

constexpr SlotTypes operator|(SlotType lhs, SlotType rhs) {
  using IntType = std::underlying_type_t<SlotType>;
  return {static_cast<IntType>(static_cast<IntType>(lhs) |
                               static_cast<IntType>(rhs))};
}

static constexpr const SlotTypes AnySlotType =
    SlotType::Bra | SlotType::Ket | SlotType::Aux | SlotType::Proto;

/// describes how the components of a tensor transform, in one of its slots,
/// when the basis of the index in that slot changes
///
/// Whether a slot is a bra or a ket slot (#SlotType) says whether a change of
/// basis acts on it with a matrix or with the complex conjugate of that
/// matrix, and its position among the bra or ket slots says which particle it
/// belongs to. Neither says
/// whether the slot holds the tensor's components *along* the basis functions
/// or its projections *onto* them, which differ unless the basis is
/// orthonormal (see IndexBasisMetric):
/// - a #Covariant slot holds projections onto the basis functions, like each
///   slot of the matrix element of an operator between two of them; its
///   components transform as the basis functions themselves do;
/// - a #Contravariant slot holds expansion coefficients, like each slot of
///   the coefficients of an operator expanded in products of basis functions;
///   its components transform inversely, so that the sum over an index in a
///   covariant and a contravariant slot does not depend on the basis.
///
/// Converting one into the other takes the metric of the basis or its
/// inverse. #Unspecified, the default, covers two cases: the basis is
/// orthonormal, where the two coincide, or the variance follows from the
/// context (see WickTheorem). A slot of #Unspecified variance whose basis has
/// a general metric is rejected only by the strict checks (see
/// Context::assert_strict_slot_variance()).
enum class SlotVariance : std::uint8_t {
  Unspecified,
  Covariant,
  Contravariant
};

/// @return the variance opposite to @p variance ; unspecified if it is
inline SlotVariance opposite(SlotVariance variance) {
  switch (variance) {
    case SlotVariance::Covariant:
      return SlotVariance::Contravariant;
    case SlotVariance::Contravariant:
      return SlotVariance::Covariant;
    case SlotVariance::Unspecified:
      break;
  }
  return SlotVariance::Unspecified;
}

/// The variance that slots agree on: that of the slots that have one, and
/// none if they differ or no slot has one.
class CommonSlotVariance {
 public:
  /// accounts for a slot of variance @p variance
  constexpr void add(SlotVariance variance) {
    if (variance == SlotVariance::Unspecified) return;
    if (variance_ == SlotVariance::Unspecified)
      variance_ = variance;
    else if (variance_ != variance)
      differ_ = true;
  }

  /// @return true if a slot that has a variance was added
  constexpr bool specified() const {
    return variance_ != SlotVariance::Unspecified;
  }

  /// @return true if two of the slots added have different variances
  constexpr bool differ() const { return differ_; }

  /// @return the variance of the slots added that have one;
  /// SlotVariance::Unspecified if there are none or they differ()
  constexpr SlotVariance get() const {
    return differ_ ? SlotVariance::Unspecified : variance_;
  }

 private:
  SlotVariance variance_ = SlotVariance::Unspecified;
  bool differ_ = false;
};

/// the variances of the slots of one type (bra, ket or aux) of a tensor, in
/// slot order; holds up to #max_size slots
///
/// Converts from a single #SlotVariance, meaning every slot, and from a list,
/// one entry per slot; slots past the end of the list are unspecified.
/// @warning A braced list of one variance is a list: `SlotVarianceList{v}`
/// and `.bra = {v}` give `v` to slot 0 only, whereas `SlotVarianceList(v)`
/// and `.bra = v` give it to every slot.
class SlotVarianceList {
 public:
  /// the largest number of slots whose variances can be given
  static constexpr std::size_t max_size = 32;

  /// every slot is SlotVariance::Unspecified
  constexpr SlotVarianceList() = default;

  /// every slot has variance @p variance
  constexpr SlotVarianceList(SlotVariance variance)
      : bits_(every_slot * static_cast<std::uint64_t>(variance)) {}

  /// slot `i` has variance `variances.begin()[i]`
  /// @throw Exception if @p variances has more than #max_size entries
  constexpr SlotVarianceList(std::initializer_list<SlotVariance> variances) {
    SEQUANT_ENFORCE(variances.size() <= max_size,
                    "SlotVarianceList: too many slots");
    std::size_t slot = 0;
    for (const SlotVariance variance : variances) set(slot++, variance);
  }

  /// @return the variance of slot @p slot ; SlotVariance::Unspecified if
  /// @p slot is not less than #max_size
  constexpr SlotVariance operator[](std::size_t slot) const {
    if (slot >= max_size) return SlotVariance::Unspecified;
    return static_cast<SlotVariance>((bits_ >> (2 * slot)) & 3u);
  }

  /// sets the variance of slot @p slot to @p variance
  /// @throw Exception if @p slot is not less than #max_size
  constexpr void set(std::size_t slot, SlotVariance variance) {
    SEQUANT_ENFORCE(slot < max_size, "SlotVarianceList: too many slots");
    bits_ = (bits_ & ~(std::uint64_t{3} << (2 * slot))) |
            (static_cast<std::uint64_t>(variance) << (2 * slot));
  }

  /// @return true if the variance of some slot is specified
  constexpr bool specified() const { return bits_ != 0; }

  /// @return true if the first @p size slots have the same variance
  constexpr bool uniform(std::size_t size) const {
    return first(size) == SlotVarianceList((*this)[0]).first(size);
  }

  /// @return the variances of the first @p size slots, the rest unspecified
  constexpr SlotVarianceList first(std::size_t size) const {
    SlotVarianceList result = *this;
    if (size < max_size) result.bits_ &= (std::uint64_t{1} << (2 * size)) - 1;
    return result;
  }

  /// @return this list for a bundle of @p size slots: the first @p size
  /// variances of a list made from a single variance, else this list
  /// @throw Exception if the list specifies the variance of a slot that the
  /// bundle does not have, or @p size exceeds #max_size and a variance is
  /// specified
  constexpr SlotVarianceList fit(std::size_t size) const {
    if (!specified()) return *this;
    SEQUANT_ENFORCE(size <= max_size,
                    "SlotVarianceList: variances can be given for a bundle "
                    "of at most 32 slots");
    if (*this == SlotVarianceList((*this)[0])) return first(size);
    SEQUANT_ENFORCE(*this == first(size),
                    "SlotVarianceList: a variance is given for a slot that "
                    "the tensor does not have");
    return *this;
  }

  /// @param perm a from-permutation of the first `perm.size()` slots
  /// @return this list with the variance of slot `perm[i]` in slot `i`
  constexpr SlotVarianceList permuted(std::span<const std::size_t> perm) const {
    if (!specified()) return *this;
    SlotVarianceList result = *this;
    for (std::size_t i = 0; i != perm.size() && i != max_size; ++i)
      result.set(i, (*this)[perm[i]]);
    return result;
  }

  /// @return the variances as one number, 2 bits per slot, slot 0 lowest; 0
  /// if none is specified
  constexpr std::uint64_t bits() const { return bits_; }

  constexpr bool operator==(const SlotVarianceList&) const = default;
  constexpr auto operator<=>(const SlotVarianceList&) const = default;

 private:
  /// 2 bits per slot
  std::uint64_t bits_ = 0;

  /// the lowest bit of every slot
  static constexpr std::uint64_t every_slot = 0x5555555555555555u;
};

/// the variances of the slots of a tensor: a #SlotVarianceList for the slots
/// of each #SlotType
struct SlotVariances {
  SlotVarianceList bra = {};
  SlotVarianceList ket = {};
  SlotVarianceList aux = {};

  constexpr bool operator==(const SlotVariances&) const = default;
  constexpr auto operator<=>(const SlotVariances&) const = default;

  /// @return true if the variance of some slot is specified
  constexpr bool specified() const { return *this != SlotVariances{}; }

  /// @return the variances of the slots of type @p type ; unspecified for
  /// SlotType::Proto
  constexpr SlotVarianceList operator[](SlotType type) const {
    switch (type) {
      case SlotType::Bra:
        return bra;
      case SlotType::Ket:
        return ket;
      case SlotType::Aux:
        return aux;
      case SlotType::Proto:
        break;
    }
    return {};
  }
};

enum class Statistics : std::uint8_t {
  FermiDirac,
  BoseEinstein,
  Arbitrary,
};

enum class Action : std::uint8_t { Create, Annihilate };

/// applies (Hermitian) adjoint to @c action
inline Action adjoint(Action action) {
  return action == Action::Create ? Action::Annihilate : Action::Create;
}

enum class Vacuum : std::uint8_t { Physical, SingleProduct, MultiProduct };

inline std::wstring to_string(Vacuum V) {
  switch (V) {
    case Vacuum::Physical:
      return L"PhysicalVacuum";
    case Vacuum::SingleProduct:
      return L"SingleProductVacuum";
    case Vacuum::MultiProduct:
      return L"MultiProductVacuum";
  }

  SEQUANT_UNREACHABLE;
}

/// describes typesetting convention for bra/ket tensor slots
enum class BraKetSlotTypesetting : std::uint8_t {
  /// all indices are typeset naively, with empty slots indicated by
  /// `\testvisiblespace`
  Naive,
  /// tensor package is used to ensure consistent alignment of bra and ket slots
  TensorPackage
};

}  // namespace sequant

#endif  // SEQUANT_ATTR_HPP
