//
// Created by Eduard Valeyev on 3/20/18.
//

#ifndef SEQUANT_CORE_SPACE_H
#define SEQUANT_CORE_SPACE_H

#include <SeQuant/core/fwd.hpp>

#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/hash.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/string.hpp>

#include <range/v3/algorithm/any_of.hpp>

#include <cmath>
#include <cwctype>
#include <string_view>
#include <type_traits>

namespace sequant {

class QuantumNumbersAttr;  // used to constrain TypeAttr ctor

class Index;  // friend of TypeAttr

/// @brief TypeAttr denotes the type of index space.
///
/// This class models a host (complete) space partitioned into disjoint
/// subspaces. To simplify implementation of set operations
/// (intersection, union, etc.) it is encoded as a fixed-width (32) bitset.
class TypeAttr {
 public:
  /// default ctor creates a null TypeAttr
  constexpr TypeAttr() noexcept = default;

  /// the null TypeAttr
  const static TypeAttr null;

  /// first (most significant) bit reserved for creating default space used by
  /// Index that is distinct from the null space
  const static TypeAttr reserved;

  /// @brief Constructs from a bitset representation

  /// @warning first (most significant) bit is reserved for internal use
  /// @param bitset bitset representation of this Type
  /// @pre `(bitset & make_reserved().bitset) == null.bitset`
  explicit constexpr TypeAttr(bitset_t bitset) noexcept : bitset(bitset) {
    SEQUANT_ASSERT((this->bitset & bitset::reserved) == bitset::null);
  }

  /// construct TypeAddr from things that can be cast to bitset_t, but exclude
  /// bool and QuantumNumbersAttr
  template <typename T>
    requires(meta::is_statically_castable_v<std::decay_t<T>, bitset_t> &&
             !std::is_same_v<std::decay_t<T>, bool> &&
             !std::is_same_v<std::decay_t<T>, QuantumNumbersAttr> &&
             !std::is_same_v<std::decay_t<T>, TypeAttr> &&
             !std::is_enum_v<std::decay_t<T>>)
  constexpr TypeAttr(T &&value) noexcept
      : TypeAttr(static_cast<bitset_t>(std::forward<T>(value))) {}

  constexpr explicit operator int64_t() const {
    return static_cast<int64_t>(bitset);
  }
  constexpr explicit operator bitset_t() const { return bitset; }
  constexpr bitset_t to_bitset() const { return bitset; }
  constexpr int32_t to_int32() const { return bitset; }

  /// @return true if this object is non-null (i.e. has any bits set)
  constexpr explicit operator bool() const { return bitset != 0; }

  constexpr TypeAttr(const TypeAttr &other) { *this = other; }

  constexpr TypeAttr &operator=(const TypeAttr &other) {
    bitset = other.to_int32();
    return *this;
  }

  /// @return union of `*this` and @p other, i.e. `*this` AND @p other
  /// @note equivalent to `this->to_int32() | other.to_int32()`
  constexpr TypeAttr unIon(TypeAttr other) const {
    return TypeAttr(this->to_int32() | other.to_int32());
  }

  /// @return union of @p a and @p b, i.e. @p a AND @p b
  friend constexpr TypeAttr operator|(const TypeAttr a, const TypeAttr b) {
    return a.unIon(b);
  }

  /// @return `*this` XOR @p other
  /// @note equivalent to `this->to_int32() ^ other.to_int32()`
  constexpr const TypeAttr xOr(TypeAttr other) const {
    return TypeAttr(this->to_int32() ^ other.to_int32());
  }

  /// @return @p a XOR @p b
  friend constexpr TypeAttr operator^(const TypeAttr a, const TypeAttr b) {
    return a.xOr(b);
  }

  /// @return intersection of `*this` AND @p other
  /// @note equivalent to `this->to_int32() & other.to_int32()`
  constexpr const TypeAttr intersection(TypeAttr other) const {
    return TypeAttr(this->to_int32() & other.to_int32());
  }

  /// @return intersection of @p a AND @p b
  friend constexpr TypeAttr operator&(const TypeAttr a, const TypeAttr b) {
    return a.intersection(b);
  }

  /// @return complement of `*this`
  /// @note equivalent to `~this->to_int32()`
  constexpr TypeAttr operator~() const { return ~this->to_int32(); }

  friend constexpr bool operator==(const TypeAttr lhs, const TypeAttr rhs) {
    return lhs.to_int32() == rhs.to_int32();
  }
  friend constexpr bool operator!=(const TypeAttr lhs, const TypeAttr rhs) {
    return !(lhs == rhs);
  }

  /// @return true if \c other is included in this object
  constexpr bool includes(TypeAttr other) const {
    return intersection(other) == other;
  }
  /// @return true if in canonical order this object preceeds \c other
  friend constexpr bool operator<(TypeAttr a, TypeAttr b) {
    return a.to_int32() < b.to_int32();
  }

 private:
  bitset_t bitset = 0;

  friend class Index;

  /// makes reserved object
  static TypeAttr make_reserved() {
    TypeAttr result;
    result.bitset = 0x80000000;
    return result;
  }
};  // struct TypeAttr

inline const TypeAttr TypeAttr::null;
inline const TypeAttr TypeAttr::reserved = TypeAttr::make_reserved();

/// denotes other quantum numbers (particle type, spin, etc.)
class QuantumNumbersAttr {
 public:
  /// default ctor creates a null QuantumNumbersAttr
  /// @post `static_cast<bool>(*this) == false`
  constexpr QuantumNumbersAttr() noexcept = default;

  /// the null TypeAttr
  const static QuantumNumbersAttr null;

  /// first (most significant) bit reserved for creating default space used by
  /// Index that is distinct from the null space
  const static QuantumNumbersAttr reserved;

  /// @brief Constructs from a bitset representation

  /// @warning first (most significant) bit is reserved for internal use
  /// @param bitset bitset representation of this Type
  /// @pre `(bitset & make_reserved().bitset()) == null.bitset()`
  explicit constexpr QuantumNumbersAttr(bitset_t bitset) noexcept
      : bitset(bitset) {
    SEQUANT_ASSERT((this->bitset & bitset::reserved) == bitset::null);
  }

  template <typename QN,
            typename = std::enable_if_t<
                meta::is_statically_castable_v<std::decay_t<QN>, bitset_t> &&
                !std::is_same_v<std::decay_t<QN>, bool> &&
                !std::is_same_v<std::decay_t<QN>, TypeAttr> &&
                !std::is_same_v<std::decay_t<QN>, QuantumNumbersAttr>>>
  constexpr QuantumNumbersAttr(QN &&value) noexcept
      : bitset(static_cast<bitset_t>(std::forward<QN>(value))) {
    SEQUANT_ASSERT((this->bitset & bitset::reserved) == bitset::null);
  }

  constexpr explicit operator int64_t() const {
    return static_cast<int64_t>(bitset);
  }
  constexpr explicit operator bitset_t() const { return bitset; }
  constexpr bitset_t to_bitset() const { return bitset; }
  constexpr int32_t to_int32() const { return bitset; }

  /// @return true if this object is non-null (i.e. has any bits set)
  constexpr explicit operator bool() const { return bitset != 0; }

  /// @return `*this` XOR @p other
  /// @note equivalent to `this->to_int32() ^ other.to_int32()`
  constexpr QuantumNumbersAttr xOr(QuantumNumbersAttr other) const {
    return QuantumNumbersAttr(this->to_int32() ^ other.to_int32());
  }

  /// @return @p a XOR @p b
  friend constexpr QuantumNumbersAttr operator^(const QuantumNumbersAttr a,
                                                const QuantumNumbersAttr b) {
    return a.xOr(b);
  }

  /// @return union of `*this` and @p other, i.e. `*this` AND @p other
  /// @note equivalent to `this->to_int32() | other.to_int32()`
  constexpr QuantumNumbersAttr unIon(QuantumNumbersAttr other) const {
    return QuantumNumbersAttr(this->to_int32() | other.to_int32());
  }

  /// @return union of @p a and @p b, i.e. @p a AND @p b
  friend constexpr QuantumNumbersAttr operator|(const QuantumNumbersAttr a,
                                                const QuantumNumbersAttr b) {
    return a.unIon(b);
  }

  /// @return intersection of `*this` AND @p other
  /// @note equivalent to `this->to_int32() & other.to_int32()`
  constexpr QuantumNumbersAttr intersection(QuantumNumbersAttr other) const {
    return QuantumNumbersAttr(this->to_int32() & other.to_int32());
  }

  /// @return intersection of @p a AND @p b
  friend constexpr QuantumNumbersAttr operator&(const QuantumNumbersAttr a,
                                                const QuantumNumbersAttr b) {
    return a.intersection(b);
  }

  /// @return complement of `*this`
  /// @note equivalent to `~this->to_int32()`
  constexpr QuantumNumbersAttr operator~() const { return ~this->to_int32(); }

  friend constexpr bool operator==(QuantumNumbersAttr lhs,
                                   QuantumNumbersAttr rhs) {
    return lhs.to_int32() == rhs.to_int32();
  }
  friend constexpr bool operator!=(QuantumNumbersAttr lhs,
                                   QuantumNumbersAttr rhs) {
    return !(lhs == rhs);
  }

  /// @return true if \c other is included in this object
  bool includes(QuantumNumbersAttr other) const {
    return intersection(other) == other;
  }
  /// @return true if in canonical order this object preceeds \c other
  friend constexpr bool operator<(QuantumNumbersAttr lhs,
                                  QuantumNumbersAttr rhs) {
    return lhs.to_int32() < rhs.to_int32();
  }

 private:
  bitset_t bitset = bitset::null;

  friend class Index;

  /// makes reserved object
  static QuantumNumbersAttr make_reserved() {
    QuantumNumbersAttr result;
    result.bitset = bitset::reserved;
    return result;
  }
};  // struct QuantumNumbersAttr

inline const QuantumNumbersAttr QuantumNumbersAttr::null;
inline const QuantumNumbersAttr QuantumNumbersAttr::reserved =
    QuantumNumbersAttr::make_reserved();

/// @brief a collection of attributes which define a space of (1-particle)
/// states
///
/// IndexSpace has a base_label, TypeAttr or interpretable bitset in the
/// context of other spaces. IndexSpace may also have QuantumNumberAttr which
/// differentiate spaces with different quanta, such as spin projection quantum
/// numbers. IndexSpace may additionally have a (nominal) dimension, which is
/// useful in symbolic manipulation of indexed expressions, such as tensor
/// network evaluation; a basis of the space may have an extent of its own
/// (IndexBasis::extent()).
class IndexSpace {
 public:
  /// @brief Attr describes all attributes of a space (occupancy + quantum
  /// numbers)
  struct Attr : TypeAttr, QuantumNumbersAttr {
    Attr(TypeAttr type, QuantumNumbersAttr qns) noexcept
        : TypeAttr(type), QuantumNumbersAttr(qns){};
    Attr(int32_t type, int32_t qns) noexcept
        : TypeAttr(type), QuantumNumbersAttr(qns){};

    /// @brief default ctor creates a null Attr
    /// @post `static_cast<bool>(*this) == false`
    Attr() = default;
    Attr(const Attr &) = default;
    Attr(Attr &&) = default;
    Attr &operator=(const Attr &) = default;
    Attr &operator=(Attr &&) = default;

    /// the null Attr
    const static Attr null;

    /// this Attr is reserved for creating default space used by
    /// Index that is distinct from the null space
    const static Attr reserved;

    constexpr const TypeAttr &type() const {
      return static_cast<const TypeAttr &>(*this);
    }
    constexpr TypeAttr &type() { return static_cast<TypeAttr &>(*this); }
    constexpr const QuantumNumbersAttr &qns() const {
      return static_cast<const QuantumNumbersAttr &>(*this);
    }
    constexpr QuantumNumbersAttr &qns() {
      return static_cast<QuantumNumbersAttr &>(*this);
    }

    constexpr explicit operator int64_t() const {
      return (static_cast<int64_t>(this->type()) << 32) +
             static_cast<int64_t>(this->qns());
    }

    /// @return true if either `type()` or `qns()` is non-null
    explicit operator bool() const {
      return static_cast<bool>(this->type()) || static_cast<bool>(this->qns());
    }

    /// union of Attr = union of TypeAttr and union of QuantumNumbersAttr
    /// @return union of `*this` and @p other, i.e. `*this` AND @p other
    Attr unIon(Attr other) const {
      return {this->type().unIon(other.type()), this->qns().unIon(other.qns())};
    }

    /// @return union of @p a and @p b
    /// @sa Attr::unIon
    friend Attr operator|(Attr a, Attr b) { return a.unIon(b); }

    /// intersection of Attr = intersection of TypeAttr and intersection of
    /// QuantumNumbersAttr
    /// @return intersection of `*this` AND @p other
    Attr intersection(Attr other) const {
      return Attr(this->type().intersection(other.type()),
                  this->qns().intersection(other.qns()));
    }
    /// @return intersection of @p a and @p b
    /// @sa Attr::intersection
    friend Attr operator&(Attr a, Attr b) { return a.intersection(b); }

    /// @return true if \p other is included in this object
    bool includes(Attr other) const {
      return this->type().includes(other.type()) &&
             this->qns().includes(other.qns());
    }

    constexpr bool operator==(Attr other) const {
      return this->type() == other.type() && this->qns() == other.qns();
    }
    constexpr bool operator!=(Attr other) const { return !(*this == other); }

    /// Attr objects are ordered by quantum numbers, then by type
    constexpr bool operator<(Attr other) const {
      if (this->qns() == other.qns()) {
        return this->type() < other.type();
      } else {
        return this->qns() < other.qns();
      }
    }

    /// makes reserved object
    static Attr make_reserved() {
      Attr result{Type::reserved, QuantumNumbers::reserved};
      return result;
    }
  };  // struct Attr

  using Type = TypeAttr;
  using QuantumNumbers = QuantumNumbersAttr;

  /// exception type thrown when encountered unknown/invalid
  /// IndexSpace::base_key() or Index::label()
  struct bad_key : Exception {
    bad_key() : Exception("bad key") {}
    template <basic_string_convertible S>
    bad_key(S &&key) : Exception(std::string("bad key: ") + toUtf8(key)) {}
  };

  struct KeyCompare {
    using is_transparent = void;
    bool operator()(const IndexSpace &a, const IndexSpace &b) const {
      return a.base_key() < b.base_key();
    }
    bool operator()(const std::wstring &a, const IndexSpace &b) const {
      return a < b.base_key();
    }
    bool operator()(const std::wstring_view &a, const IndexSpace &b) const {
      return a < b.base_key();
    }
    bool operator()(const IndexSpace &a, const std::wstring &b) const {
      return a.base_key() < b;
    }
    bool operator()(const IndexSpace &a, const std::wstring_view &b) const {
      return a.base_key() < b;
    }
    bool operator()(const std::wstring &a, const std::wstring &b) const {
      return a < b;
    }
    bool operator()(const std::wstring &a, const std::wstring_view &b) const {
      return a < b;
    }
    bool operator()(const std::wstring_view &a, const std::wstring &b) const {
      return a < b;
    }
  };

  struct AttrCompare {
    using is_transparent = void;
    bool operator()(const IndexSpace &a, const IndexSpace &b) const {
      return a.attr() < b.attr();
    }
    bool operator()(const IndexSpace &a, const IndexSpace::Attr &b) const {
      return a.attr() < b;
    }
    bool operator()(const IndexSpace::Attr &a, const IndexSpace &b) const {
      return a < b.attr();
    }
  };

  friend constexpr bool operator==(IndexSpace const &,
                                   IndexSpace const &) noexcept;
  friend constexpr std::strong_ordering operator<=>(
      const IndexSpace &s1, const IndexSpace &s2) noexcept;

  constexpr Attr attr() const noexcept { return attr_; }
  constexpr Type type() const noexcept { return attr().type(); }
  QuantumNumbers qns() const noexcept { return attr().qns(); }

  /// Default ctor creates null space (with null label, type and quantum
  /// numbers)
  IndexSpace() noexcept = default;

  const static IndexSpace null;

  explicit operator bool() const { return *this != null; }

  template <basic_string_convertible S>
  IndexSpace(S &&type_label, TypeAttr typeattr,
             QuantumNumbersAttr qnattr = QuantumNumbersAttr{0},
             std::size_t dimension = 10, Field field = Field::Complex)
      : attr_(typeattr, qnattr),
        base_key_(toUtf16(std::forward<S>(type_label))),
        dimension_(dimension),
        field_(field) {}

  explicit IndexSpace(std::string_view label);
  explicit IndexSpace(std::wstring_view label);

  IndexSpace(const IndexSpace &other) = default;
  /// move constructor
  /// @param[in,out] other on output is null
  /// @post state of this object is identical to the input state of @p other
  IndexSpace(IndexSpace &&other) noexcept
      : attr_(std::move(other.attr_)),
        base_key_(std::move(other.base_key_)),
        dimension_(std::move(other.dimension_)),
        field_(other.field_) {
    other = null;
  }
  IndexSpace &operator=(const IndexSpace &other) = default;
  /// move constructor
  /// @param[in,out] other on output is null
  /// @post state of this object is identical to the input state of @p other
  IndexSpace &operator=(IndexSpace &&other) {
    attr_ = std::move(other.attr_);
    base_key_ = std::move(other.base_key_);
    dimension_ = std::move(other.dimension_);
    field_ = other.field_;
    other = null;
    return *this;
  }

  const std::wstring &base_key() const { return base_key_; }

  template <std::ranges::contiguous_range View>
    requires(std::same_as<std::remove_cvref_t<std::ranges::range_value_t<View>>,
                          char> ||
             std::same_as<std::remove_cvref_t<std::ranges::range_value_t<View>>,
                          wchar_t>)
  static auto reduce_key(View &&key) {
    using std::ranges::begin;
    using std::ranges::end;
    using CharT = std::remove_cvref_t<std::ranges::range_value_t<View>>;

    auto to_return = [](auto &&range) {
      std::basic_string_view<CharT> view(begin(range), end(range));

      if constexpr (std::same_as<CharT, char>) {
        return toUtf16(view);
      } else {
        return view;
      }
    };

    const auto underscore_pos = std::ranges::find(key, static_cast<CharT>('_'));
    if (underscore_pos != end(key)) {
      // base key ends at underscore
      return to_return(std::ranges::subrange(begin(key), underscore_pos));
    }

    const auto digit_pos = std::ranges::find_if(key, [](CharT c) {
      if constexpr (std::same_as<CharT, char>) {
        return c >= 0 && std::isdigit(static_cast<unsigned char>(c));
      }
      return std::iswdigit(c) != 0;
    });

    if (digit_pos != end(key) && digit_pos != begin(key)) {
      // base key ends at first digit (unless the digit is the first character)
      return to_return(std::ranges::subrange(begin(key), digit_pos));
    }

    // No ordinal to separate from key -> entire key is base key (reduced key)
    return to_return(key);
  }

  template <typename CharT>
  static auto reduce_key(const CharT *key) {
    return reduce_key(std::basic_string_view<CharT>(key));
  }

  /// @return the (nominal) dimension of the space, the extent of its own
  /// basis; a named basis instance of the space may have an extent of its own
  /// (IndexBasis::extent())
  std::size_t dimension() const { return dimension_; }

  /// Set the dimension of the space.
  void dimension(std::size_t n) { dimension_ = n; }

  /// @deprecated use dimension()
  [[deprecated("use dimension()")]] std::size_t approximate_size() const {
    return dimension_;
  }

  /// @deprecated use dimension(n)
  [[deprecated("use dimension(n)")]] void approximate_size(std::size_t n) {
    dimension_ = n;
  }

  /// @return the scalar Field of the own basis of this space (a named basis
  /// instance of the space may have a field of its own, see
  /// IndexBasis::field()); controls whether the bra<->ket dual pairing
  /// involving that basis is real (symmetric bilinear) or complex (Hermitian
  /// sesquilinear). Like dimension, this is non-identity metadata (does
  /// not participate in attr()/hash/comparison). Defaults to Field::Complex.
  /// @sa IndexBasis::field, AbstractTensor::_base_field
  Field field() const { return field_; }

  /// Set the scalar Field of the own basis of this space.
  void field(Field f) { field_ = f; }

 private:
  Attr attr_ = {};
  std::wstring base_key_ = {};
  std::size_t dimension_ = {};
  Field field_ = Field::Complex;
};  // class IndexSpace

inline const IndexSpace IndexSpace::null;
inline const IndexSpace::Attr IndexSpace::Attr::null;
inline const IndexSpace::Attr IndexSpace::Attr::reserved =
    IndexSpace::Attr::make_reserved();

inline auto hash_value(const IndexSpace &space) {
  auto result = hash_value(static_cast<std::int64_t>(space.attr()));
  hash::combine(result, space.base_key());
  // dimension is an attribute that should not affect expression
  // manipulation, so we do not include it in hash
  return result;
}

/// @return true if type2 is included in type1, i.e. `intersection(type1, type2)
/// == type2`
inline bool includes(IndexSpace::Type type1, IndexSpace::Type type2) {
  return type1.includes(type2);
}
/// @return true if qns2 is included in qns1, i.e.
/// `intersection(qns1, qns2) == qns2`
inline bool includes(IndexSpace::QuantumNumbers qns1,
                     IndexSpace::QuantumNumbers qns2) {
  return qns1.includes(qns2);
}
/// @return true if \p subspace is included in \p space, i.e.
/// `intersection(space, subspace) == subspace`
inline bool includes(const IndexSpace &space, const IndexSpace &subspace) {
  return space.attr().includes(subspace.attr());
}

/// @return true if no state is in both @p space1 and @p space2 : their types
/// have no base space in common, or their quantum numbers differ and have
/// none in common. Two indices over such spaces never refer to the same
/// state, so their overlap and their Kronecker delta are zero
/// @note the quantum numbers are compared as one set of bits. Spaces that
/// differ in one quantum number (e.g. spin) and share the bits of another
/// are not found disjoint, and a space without quantum numbers is found
/// disjoint from every space that has some
inline bool disjoint(const IndexSpace &space1, const IndexSpace &space2) {
  return !space1.type().intersection(space2.type()) ||
         (space1.qns() != space2.qns() &&
          !space1.qns().intersection(space2.qns()));
}

/// IndexSpace is ordered by its attributes and (if attributes are default,
/// i.e., reserved) by labels
[[nodiscard]] inline constexpr std::strong_ordering operator<=>(
    const IndexSpace &s1, const IndexSpace &s2) noexcept {
  using SO = std::strong_ordering;

  if (s1.attr() != s2.attr()) {
    return s1.attr() < s2.attr() ? SO::less : SO::greater;
  }
  if (s1.attr() == IndexSpace::Attr::reserved &&
      s1.base_key() != s2.base_key()) {
    return s1.base_key() < s2.base_key() ? SO::less : SO::greater;
  }
  return SO::equal;
}

///
/// IndexSpace are equal if they have equal @c IndexSpace::attr() and
/// @c IndexSpace::base_key().
///
[[nodiscard]] inline constexpr bool operator==(
    IndexSpace const &space1, IndexSpace const &space2) noexcept {
  return space1.attr() == space2.attr() &&
         space1.base_key() == space2.base_key();
}

std::string to_string(IndexSpace::Type type);
std::string to_string(IndexSpace::QuantumNumbers qns);
std::string to_string(IndexSpace::Attr attr);
std::string to_string(const IndexSpace &space);

/// true if `std::remove_cvref_t<T>` is an IndexSpace or is convertible to
/// std::basic_string
template <typename T>
concept index_space_or_label =
    (std::is_same_v<std::remove_cvref_t<T>, IndexSpace> ||
     meta::is_basic_string_convertible_v<std::remove_cvref_t<T>>);

}  // namespace sequant

#endif  // SEQUANT_CORE_SPACE_H
