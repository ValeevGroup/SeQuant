#ifndef SEQUANT_SLOTTED_INDEX_H
#define SEQUANT_SLOTTED_INDEX_H

#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/index.hpp>

#include <range/v3/range/primitives.hpp>
#include <range/v3/view/iota.hpp>
#include <range/v3/view/transform.hpp>

#include <cstddef>
#include <cstdint>
#include <utility>

namespace sequant {

/// A slot of a tensor: the Index that occupies it (null if the slot is empty)
/// together with what the tensor knows about the slot itself, which the Index
/// does not record: the type of the slot, its position among the slots of
/// that type, and how the components of the tensor transform in it.
///
/// An IndexSlot refers to the Index held by the tensor; it does not own it,
/// so it must not outlive the tensor or a change of its indices. It converts
/// implicitly to the Index.
///
/// @sa SlottedIndex for the owning counterpart
class IndexSlot {
 public:
  IndexSlot(const Index &idx, SlotType type, std::size_t ordinal,
            SlotVariance variance)
      : idx_(&idx), ordinal_(ordinal), type_(type), variance_(variance) {}

  /// @return the Index in this slot; null if the slot is empty
  const Index &index() const { return *idx_; }
  operator const Index &() const { return *idx_; }

  SlotType type() const { return type_; }

  /// @return the position of this slot among the slots of its type()
  std::size_t ordinal() const { return ordinal_; }

  /// @return how the components of the tensor transform in this slot
  SlotVariance variance() const { return variance_; }

 private:
  const Index *idx_;
  std::size_t ordinal_;
  SlotType type_;
  SlotVariance variance_;
};

/// @param slots a range of IndexSlot objects, e.g. the slots of a tensor
/// @return a view of the Index in each of @p slots , in the same order; the
/// Index of an empty slot is null
template <typename Slots>
auto as_indices(Slots &&slots) {
  return std::forward<Slots>(slots) |
         ranges::views::transform(&IndexSlot::index);
}

/// The variances of the slots of a tensor that is built from the indices of
/// other tensors, when each index brings the variance of its slot with it.
/// @param slots a range of IndexSlot objects, e.g. the slots of a tensor
/// @param bra,ket,aux ranges of the Index objects that the bra, ket and aux
/// slots of the new tensor hold
/// @return the variances of the slots of the new tensor. A slot has the
/// variance of those of @p slots that hold the same index and have a
/// variance: of the ones of its own type if there are any (an index can be
/// in a bra and in a ket slot of one tensor), else of all of them. It is
/// unspecified if there are none, or if they differ in variance.
template <typename Slots, typename Bra, typename Ket, typename Aux>
SlotVariances variances_of_indices(Slots &&slots, const Bra &bra,
                                   const Ket &ket, const Aux &aux) {
  constexpr auto unspecified = SlotVariance::Unspecified;
  // the one variance of the slots seen so far
  struct Common {
    SlotVariance variance = unspecified;
    bool differ = false;
    void add(SlotVariance other) {
      if (variance == unspecified)
        variance = other;
      else if (variance != other)
        differ = true;
    }
    SlotVariance get() const { return differ ? unspecified : variance; }
  };
  SlotVariances result;
  auto follow = [&slots](const auto &indices, SlotVarianceList &variances,
                         SlotType type) {
    std::size_t ordinal = 0;
    for (const Index &index : indices) {
      Common same_type, any_type;
      for (const IndexSlot slot : slots) {
        if (slot.variance() == unspecified || slot.index() != index) continue;
        any_type.add(slot.variance());
        if (slot.type() == type) same_type.add(slot.variance());
      }
      const SlotVariance variance =
          same_type.variance != unspecified ? same_type.get() : any_type.get();
      if (variance != unspecified) variances.set(ordinal, variance);
      ++ordinal;
    }
  };
  follow(bra, result.bra, SlotType::Bra);
  follow(ket, result.ket, SlotType::Ket);
  follow(aux, result.aux, SlotType::Aux);
  return result;
}

namespace detail {

/// @param bra,ket,aux random-access sized ranges of the Index objects that
/// a tensor holds in its bra, ket and aux slots; the result refers to them
/// @param variances the variances of the slots
/// @return a random-access view of the slots, bra then ket then aux, as
/// IndexSlot objects
template <typename Bra, typename Ket, typename Aux>
auto index_slots(const Bra &bra, const Ket &ket, const Aux &aux,
                 SlotVariances variances) {
  const std::size_t nbra = ranges::size(bra);
  const std::size_t nket = ranges::size(ket);
  const std::size_t naux = ranges::size(aux);
  // counts in 32 bits: range-v3 gives the iota view of a 64-bit integer a
  // class type as its difference type, which the ranges and containers of
  // the standard library do not accept
  return ranges::views::iota(std::uint32_t{0},
                             static_cast<std::uint32_t>(nbra + nket + naux)) |
         ranges::views::transform(
             [&bra, &ket, &aux, nbra, nket, variances](std::size_t i) {
               if (i < nbra)
                 return IndexSlot(bra[i], SlotType::Bra, i, variances.bra[i]);
               i -= nbra;
               if (i < nket)
                 return IndexSlot(ket[i], SlotType::Ket, i, variances.ket[i]);
               i -= nket;
               return IndexSlot(aux[i], SlotType::Aux, i, variances.aux[i]);
             });
}

}  // namespace detail

/// Combination of an Index along with information about the Slot it occupies
///
/// @note Usage of this class only makes sense, if the index in question does
/// not appear in multiple slots
///
/// @sa Index
/// @sa IndexSlot for the non-owning counterpart, a slot as a tensor holds it
class SlottedIndex {
 public:
  SlottedIndex(Index idx, SlotType slot,
               SlotVariance variance = SlotVariance::Unspecified)
      : idx_(std::move(idx)), slot_(std::move(slot)), variance_(variance) {}

  explicit SlottedIndex(const IndexSlot &slot)
      : SlottedIndex(slot.index(), slot.type(), slot.variance()) {}

  Index &index() { return idx_; }

  const Index &index() const { return idx_; }

  SlotType slot_type() const { return slot_; }

  /// @return how the components of the tensor transform in the slot
  SlotVariance variance() const { return variance_; }

  friend bool operator==(const SlottedIndex &lhs, const SlottedIndex &rhs) {
    return lhs.index() == rhs.index() && lhs.slot_type() == rhs.slot_type() &&
           lhs.variance() == rhs.variance();
  }

  friend bool operator!=(const SlottedIndex &lhs, const SlottedIndex &rhs) {
    return !(lhs == rhs);
  }

 private:
  Index idx_;
  SlotType slot_;
  SlotVariance variance_;
};

}  // namespace sequant

#endif
