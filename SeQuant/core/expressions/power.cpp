#include <SeQuant/core/expressions/expr_ptr.hpp>
#include <SeQuant/core/expressions/power.hpp>
#include <SeQuant/core/hash.hpp>
#include <SeQuant/core/io/latex/latex.hpp>
#include <SeQuant/core/math.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/macros.hpp>

#include <algorithm>

namespace sequant {

Power::Power(ExprPtr base, exponent_type exponent)
    : base_{}, exponent_{std::move(exponent)} {
  SEQUANT_ASSERT(base);
  SEQUANT_ASSERT(base->is<Constant>() || base->is<Variable>());
  // clone on construction so that external
  // mutations of the input cannot invalidate our memoized hash
  base_ = base->clone();
  // 0^n is defined only for n >= 0 (0^0 = 1 by convention)
  SEQUANT_ASSERT(!base_->is<Constant>() || !base_->as<Constant>().is_zero() ||
                 exponent_ >= 0);
}

const ExprPtr& Power::base() const { return base_; }

const Power::exponent_type& Power::exponent() const { return exponent_; }

bool Power::conjugated() const { return conjugated_; }

std::optional<std::int8_t> Power::conjugation_sign(
    const exponent_type& exponent) const {
  // conj(z^n) is conj(z)^n on every branch for an integer n only
  if (!base_->is<Variable>() || denominator(exponent) != 1) return std::nullopt;
  const auto base_sign =
      kconjugation_sign(base_->as<Variable>().conjugation_parity());
  if (!base_sign) return std::nullopt;
  // conj(z) = s z, so conj(z)^n = s^n z^n
  return (*base_sign == 1 || numerator(exponent) % 2 == 0) ? std::int8_t{1}
                                                           : std::int8_t{-1};
}

std::int8_t Power::conjugate() {
  conjugated_ = !conjugated_;
  std::int8_t sign = 1;
  if (conjugated_) {
    if (const auto s = conjugation_sign(exponent_)) {
      conjugated_ = false;
      sign = *s;
    }
  }
  reset_hash_value();
  return sign;
}

bool Power::is_zero() const {
  return exponent_ > 0 && base_->is<Constant>() &&
         base_->as<Constant>().is_zero();
}

std::wstring Power::to_latex() const { return io::latex::to_string(*this); }

void Power::flatten(ExprPtr& expr) {
  if (!expr || !expr->is<Power>()) return;
  const auto& pw = expr->as<Power>();

  // b^1 = b and conjugate if needed
  if (pw.exponent_ == 1) {
    // sequant::adjoint(const ExprPtr&) clones and keeps the sign the base's
    // adjoint may carry as a scalar factor
    auto lifted =
        pw.conjugated_ ? sequant::adjoint(pw.base_) : pw.base_->clone();
    expr = std::move(lifted);
    return;
  }
  // b^0 = 1 for any base (the ctor rejects 0^(negative)
  if (pw.exponent_ == 0) {
    expr = ex<Constant>(Constant::scalar_type{1});
    return;
  }
  if (!pw.base_->is<Constant>()) return;

  using scalar_type = Constant::scalar_type;
  const auto& base_val = pw.base_->as<Constant>().value();

  // 1^k = 1 for any rational k.
  if (base_val == scalar_type{1}) {
    expr = ex<Constant>(scalar_type{1});
    return;
  }
  // 0^k for k < 0 is undefined; the ctor rejects it, and a disabled assert
  // must not let it fold to 0 or divide by zero below
  if (Constant::is_zero(base_val) && pw.exponent_ < 0) return;

  scalar_type value{0};
  if (denominator(pw.exponent_) == 1) {
    // integer exponent, any Constant base: exp-by-squaring; for negative
    // exponents we power the magnitude and invert at the end
    auto exp_nr = numerator(pw.exponent_);
    const bool negate = exp_nr < 0;
    if (negate) exp_nr = -exp_nr;
    // refuse a value too large to build: with the base written as
    // (n_re + i n_im) / d over a common denominator d, every part of the
    // value is bounded by (|n_re| + |n_im|)^k and every denominator by d^k
    const auto& d_re = denominator(base_val.real());
    const auto& d_im = denominator(base_val.imag());
    const intmax_t common_denominator = d_re * d_im;
    const intmax_t numerator_bound = abs(numerator(base_val.real())) * d_im +
                                     abs(numerator(base_val.imag())) * d_re;
    unsigned base_bits = msb(common_denominator) + 1;
    if (numerator_bound != 0)
      base_bits = std::max<unsigned>(base_bits, msb(numerator_bound) + 1);
    if (exp_nr * base_bits > default_max_folded_bits) return;
    value = scalar_type{1};
    scalar_type b = base_val;
    while (exp_nr > 0) {
      if (exp_nr % 2 != 0) value *= b;
      exp_nr /= 2;
      if (exp_nr > 0) b *= b;
    }
    if (negate) value = scalar_type{1} / value;
  } else if (Constant::is_zero(base_val)) {
    // 0^k = 0 for the k > 0 the ctor admits (k = 0 was handled above)
  } else if (base_val.imag() == 0 && base_val.real() > 0) {
    // a rational power of a positive rational folds iff it has no root
    const auto form = simplest_radical_form({{base_val.real(), pw.exponent_}});
    if (!form || form->root_order != 1) return;
    value = scalar_type{form->rational_part};
  } else {
    return;
  }

  if (pw.conjugated_) value = conj(value);
  expr = ex<Constant>(std::move(value));
}

Expr::type_id_type Power::type_id() const { return get_type_id<Power>(); }

bool Power::is_scalar() const { return true; }

ExprPtr Power::clone() const {
  auto cloned = ex<Power>(base_, exponent_);
  cloned->as<Power>().conjugated_ = conjugated_;
  cloned->as<Power>().copy_canonical_mark(*this);
  return cloned;
}

std::int8_t Power::adjoint() { return conjugate(); }

std::int8_t Power::kconjugate() { return conjugate(); }

Power& Power::operator*=(const Expr& that) {
  // b^e1 *= b^e2  ->  b^(e1+e2)
  if (that.is<Power>()) {
    const auto& other = that.as<Power>();
    if (conjugated_ == other.conjugated_ && *base_ == *other.base_) {
      // nothing changes until the product is known to be a Power: a refused
      // product leaves this as it was, also where that is this
      const exponent_type exponent = exponent_ + other.exponent_;
      bool conjugated = conjugated_;
      if (conjugated) {
        // under the summed exponent the base may consume the conjugation
        if (const auto s = conjugation_sign(exponent)) {
          if (*s != 1)
            throw Exception(
                "Power::operator*=(that): the product is minus a Power; "
                "multiply the expressions instead");
          conjugated = false;
        }
      }
      exponent_ = exponent;
      conjugated_ = conjugated;
      reset_hash_value();
      return *this;
    }
  }
  // (b^e)* *= b*  ->  (b^(e+1))*
  else if (base_->is<Variable>() && that.is<Variable>()) {
    // check effective conjugation of Variable in this and that, if valid
    // operation iff they match
    const auto& base_var = base_->as<Variable>();
    const auto& that_var = that.as<Variable>();
    if (base_var.label() == that_var.label() &&
        base_var.conjugation_parity() == that_var.conjugation_parity() &&
        (base_var.conjugated() ^ conjugated_) == that_var.conjugated()) {
      exponent_ += rational{1};
      reset_hash_value();
      return *this;
    }
  }
  // C^e *= C  ->  C^(e+1)
  else if (!conjugated_ && *base_ == that) {
    exponent_ += rational{1};
    reset_hash_value();
    return *this;
  }
  throw Exception("Power::operator*=(that): not valid for that");
}

Expr::hash_type Power::memoizing_hash() const {
  auto compute_hash = [this]() {
    if (exponent_ == 1 && !conjugated_) return hash::value(*base_);
    auto val = hash::value(*base_);
    hash::combine(val, hash::value(exponent_));
    hash::combine(val, conjugated_);
    return val;
  };

  if (!hash_value_) {
    hash_value_ = compute_hash();
  } else {
    SEQUANT_ASSERT(*hash_value_ == compute_hash());
  }
  return *hash_value_;
}

bool Power::static_equal(const Expr& that) const {
  const auto& other = static_cast<const Power&>(that);
  return exponent_ == other.exponent_ && conjugated_ == other.conjugated_ &&
         *base_ == *other.base_;
}

bool Power::static_less_than(const Expr& that) const {
  const auto& other = static_cast<const Power&>(that);
  if (*base_ != *other.base_) return *base_ < *other.base_;
  if (exponent_ != other.exponent_) return exponent_ < other.exponent_;
  return conjugated_ < other.conjugated_;
}

std::weak_ordering Power::static_lexicographic_compare(
    const Expr& that, const LexicographicCompareOptions& opts) const {
  const auto& other = static_cast<const Power&>(that);
  if (auto cmp = base_->lexicographic_compare(*other.base_, opts); cmp != 0)
    return cmp;
  if (auto cmp = std::compare_weak_order_fallback(exponent_, other.exponent_);
      cmp != 0)
    return cmp;
  return conjugated_ <=> other.conjugated_;
}
}  // namespace sequant
