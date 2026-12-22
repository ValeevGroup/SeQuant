#ifndef SEQUANT_CORE_OPTIMIZE_SATURATING_UINT128_HPP
#define SEQUANT_CORE_OPTIMIZE_SATURATING_UINT128_HPP

#include <SeQuant/core/rational.hpp>
#include <SeQuant/core/utility/exception.hpp>

#include <cmath>
#include <compare>
#include <concepts>
#include <cstdint>
#include <type_traits>

#ifdef __SIZEOF_INT128__

namespace sequant::opt::detail {

/// \brief Non-negative 128-bit integer whose sums and products stick at the
/// largest value instead of wrapping.
///
/// That value stands for "not representable". A search compares many
/// candidates that it then rejects, so overflowing one of them is no error:
/// it compares as larger than every representable cost. Only a result that
/// is not representable is one (see require_representable).
class SaturatingUint128 {
  __extension__ typedef unsigned __int128 rep;
  static constexpr rep saturated = ~rep{0};

 public:
  constexpr SaturatingUint128() = default;

  /// \pre \p v is not negative
  template <std::integral I>
  constexpr SaturatingUint128(I v) : v_(static_cast<rep>(v)) {}

  /// \brief \p x rounded up; saturates if too large, infinity included
  /// \throw Exception if \p x is negative or NaN
  static SaturatingUint128 ceil(double x) {
    if (!(x >= 0)) throw Exception("a cost must be a non-negative number");
    SaturatingUint128 r;
    r.v_ = x < 0x1p128 ? static_cast<rep>(std::ceil(x)) : saturated;
    return r;
  }

  constexpr bool is_representable() const { return v_ != saturated; }

  constexpr SaturatingUint128& operator+=(SaturatingUint128 o) {
    if (__builtin_add_overflow(v_, o.v_, &v_)) v_ = saturated;
    return *this;
  }
  constexpr SaturatingUint128& operator*=(SaturatingUint128 o) {
    if (__builtin_mul_overflow(v_, o.v_, &v_)) v_ = saturated;
    return *this;
  }
  /// \throw Exception if the difference is negative or \c *this is not
  /// representable
  constexpr SaturatingUint128& operator-=(SaturatingUint128 o) {
    if (!is_representable() || o.v_ > v_)
      throw Exception("cost difference is not representable");
    v_ -= o.v_;
    return *this;
  }

  friend constexpr SaturatingUint128 operator+(SaturatingUint128 a,
                                               SaturatingUint128 b) {
    return a += b;
  }
  friend constexpr SaturatingUint128 operator*(SaturatingUint128 a,
                                               SaturatingUint128 b) {
    return a *= b;
  }
  friend constexpr SaturatingUint128 operator-(SaturatingUint128 a,
                                               SaturatingUint128 b) {
    return a -= b;
  }
  friend constexpr auto operator<=>(SaturatingUint128,
                                    SaturatingUint128) = default;

  /// \brief The value as a floating-point or wider integer type \p T
  template <typename T>
  T convert_to() const {
    if constexpr (std::is_floating_point_v<T>) {
      return static_cast<T>(v_);
    } else {
      T r(static_cast<std::uint64_t>(v_ >> 64));
      r <<= 64;
      r += static_cast<std::uint64_t>(v_);
      return r;
    }
  }

 private:
  rep v_ = 0;
};

}  // namespace sequant::opt::detail

#endif  // __SIZEOF_INT128__

#endif  // SEQUANT_CORE_OPTIMIZE_SATURATING_UINT128_HPP
