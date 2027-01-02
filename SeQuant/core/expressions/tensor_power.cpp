#include <SeQuant/core/expressions/tensor_power.hpp>

#include <SeQuant/core/expressions/constant.hpp>
#include <SeQuant/core/expressions/power.hpp>
#include <SeQuant/core/expressions/tensor.hpp>
#include <SeQuant/core/expressions/variable.hpp>
#include <SeQuant/core/hash.hpp>
#include <SeQuant/core/io/latex/latex.hpp>
#include <SeQuant/core/math.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/macros.hpp>

#include <cstdint>
#include <string>
#include <string_view>
#include <utility>

namespace sequant {

namespace {

/// @return the precondition of TensorPower(@p base, @p exponent) that is
///         violated, or nullptr if there is none
const char* tensor_power_violation(const ExprPtr& base,
                                   const rational& exponent) {
  if (!base || !base->is<AbstractTensor>() ||
      !base->as<AbstractTensor>()._is_cnumber())
    return "base must be a c-number tensor; name a compound tensor-valued "
           "expression as a ResultExpr and raise the resulting leaf";
  if (base->is<TensorPower>()) return "use pow() to compose exponents";
  if (denominator(exponent) != 1 &&
      base->as<AbstractTensor>()._symmetry() == Symmetry::Antisymm)
    return "a non-integer power of an antisymmetric tensor is not defined";
  return nullptr;
}

/// how a relation of the base that holds at the sign −1 carries over to its
/// power: at +1 (Even), at −1 (Odd), or not at all (NonInteger)
enum class ExponentParity { Even, Odd, NonInteger };

ExponentParity parity_of(const rational& exponent) {
  if (denominator(exponent) != 1) return ExponentParity::NonInteger;
  return numerator(exponent) % 2 == 0 ? ExponentParity::Even
                                      : ExponentParity::Odd;
}

/// @return @p signed_relation , a relation of the base that holds at the
///         sign −1, as it holds for the power of the base: @p unsigned_relation
///         under an even exponent, itself under an odd one, @p none under a
///         non-integer one
template <typename Relation>
Relation signed_relation_of_power(const rational& exponent,
                                  Relation signed_relation,
                                  Relation unsigned_relation, Relation none) {
  switch (parity_of(exponent)) {
    case ExponentParity::Even:
      return unsigned_relation;
    case ExponentParity::Odd:
      return signed_relation;
    case ExponentParity::NonInteger:
      return none;
  }
  SEQUANT_UNREACHABLE;
}

}  // namespace

TensorPower::TensorPower(ExprPtr base, exponent_type exponent)
    : base_{}, exponent_{std::move(exponent)} {
  // as SEQUANT_ENFORCE does, with the violated precondition as the message
  if (const char* violation = tensor_power_violation(base, exponent_))
    enforce_failed(std::string("TensorPower: ") + violation);
  base_ = base->clone();
}

TensorPower::TensorPower(const TensorPower& other)
    : Expr(other),
      AbstractTensor(other),
      base_(other.base_->clone()),
      exponent_(other.exponent_) {}

TensorPower& TensorPower::operator=(const TensorPower& other) {
  if (this != &other) {
    Expr::operator=(other);
    AbstractTensor::operator=(other);
    base_ = other.base_->clone();
    exponent_ = other.exponent_;
  }
  return *this;
}

const ExprPtr& TensorPower::base() const { return base_; }

const AbstractTensor& TensorPower::base_tensor() const {
  return base_->as<AbstractTensor>();
}

const TensorPower::exponent_type& TensorPower::exponent() const {
  return exponent_;
}

Expr::type_id_type TensorPower::type_id() const {
  return get_type_id<TensorPower>();
}

bool TensorPower::is_scalar() const { return false; }

ExprPtr TensorPower::clone() const {
  auto cloned = ex<TensorPower>(base_, exponent_);
  cloned->as<TensorPower>().copy_canonical_mark(*this);
  return cloned;
}

std::int8_t TensorPower::adjoint() {
  auto base = base_->clone();
  const auto sign = base->adjoint();
  return replace_base(std::move(base), sign, "adjoint");
}

std::int8_t TensorPower::kconjugate() {
  auto base = base_->clone();
  const auto sign = base->kconjugate();
  return replace_base(std::move(base), sign, "kconjugate");
}

std::int8_t TensorPower::replace_base(ExprPtr base, std::int8_t base_sign,
                                      std::string_view operation) {
  const auto exponent_parity = parity_of(exponent_);
  if (base_sign != 1 && exponent_parity == ExponentParity::NonInteger)
    throw Exception("TensorPower::" + std::string(operation) +
                    ": the base becomes minus a tensor, whose non-integer "
                    "power is not a sign times a TensorPower");
  base_ = std::move(base);
  reset_hash_value();
  return base_sign == 1 || exponent_parity == ExponentParity::Even ? 1 : -1;
}

ExprPtr TensorPower::canonicalize(CanonicalizeOptions opts) {
  return canonicalize_tensor_leaf(
      *this, opts, [this](const AbstractTensor& canonical) {
        *this = static_cast<const TensorPower&>(canonical);
      });
}

std::wstring TensorPower::to_latex() const {
  return io::latex::to_string(*this);
}

Symmetry TensorPower::_symmetry() const {
  const auto base_symmetry = base_tensor()._symmetry();
  if (denominator(exponent_) == 1 && numerator(exponent_) % 2 == 0 &&
      base_symmetry == Symmetry::Antisymm)
    return Symmetry::Symm;
  return base_symmetry;
}

BraKetSymmetry TensorPower::_braket_symmetry() const {
  const auto base_symmetry = base_tensor()._braket_symmetry();
  switch (base_symmetry) {
    case BraKetSymmetry::Antisymm:
      return signed_relation_of_power(exponent_, base_symmetry,
                                      BraKetSymmetry::Symm,
                                      BraKetSymmetry::Nonsymm);
    case BraKetSymmetry::AntiConjugate:
      return signed_relation_of_power(exponent_, base_symmetry,
                                      BraKetSymmetry::Conjugate,
                                      BraKetSymmetry::Nonsymm);
    case BraKetSymmetry::Symm:
    case BraKetSymmetry::Conjugate:
    case BraKetSymmetry::Nonsymm:
      return base_symmetry;
  }
  SEQUANT_UNREACHABLE;
}

ColumnSymmetry TensorPower::_column_symmetry() const {
  return base_tensor()._column_symmetry();
}

AbstractTensor& TensorPower::base_tensor_mut() {
  return base_->as<AbstractTensor>();
}

AbstractTensor* TensorPower::_clone() const { return new TensorPower(*this); }

std::shared_ptr<AbstractTensor> TensorPower::_clone_shared() const {
  return std::make_shared<TensorPower>(*this);
}

AbstractTensor::const_any_view_randsz TensorPower::_bra() const {
  return base_tensor()._bra();
}

AbstractTensor::const_any_view_randsz TensorPower::_ket() const {
  return base_tensor()._ket();
}

AbstractTensor::const_any_view_randsz TensorPower::_aux() const {
  return base_tensor()._aux();
}

AbstractTensor::const_any_view_rand TensorPower::_braket() const {
  return base_tensor()._braket();
}

AbstractTensor::const_any_view_rand TensorPower::_braketaux() const {
  return base_tensor()._braketaux();
}

AbstractTensor::const_any_slot_view_randsz TensorPower::_slots() const {
  return base_tensor()._slots();
}

std::size_t TensorPower::_bra_rank() const { return base_tensor()._bra_rank(); }

std::size_t TensorPower::_bra_net_rank() const {
  return base_tensor()._bra_net_rank();
}

std::size_t TensorPower::_ket_rank() const { return base_tensor()._ket_rank(); }

std::size_t TensorPower::_ket_net_rank() const {
  return base_tensor()._ket_net_rank();
}

std::size_t TensorPower::_aux_rank() const { return base_tensor()._aux_rank(); }

std::size_t TensorPower::_num_slots() const {
  return base_tensor()._num_slots();
}

std::size_t TensorPower::_num_indices() const {
  return base_tensor()._num_indices();
}

Hermiticity TensorPower::_hermiticity() const {
  const auto base_hermiticity = base_tensor()._hermiticity();
  if (base_hermiticity != Hermiticity::AntiHermitian) return base_hermiticity;
  return signed_relation_of_power(exponent_, base_hermiticity,
                                  Hermiticity::Hermitian,
                                  Hermiticity::NonHermitian);
}

ConjugationParity TensorPower::_conjugation_parity() const {
  const auto base_parity = base_tensor()._conjugation_parity();
  if (parity_of(exponent_) == ExponentParity::NonInteger)
    return ConjugationParity::None;
  if (base_parity != ConjugationParity::Odd) return base_parity;
  return signed_relation_of_power(
      exponent_, base_parity, ConjugationParity::Even, ConjugationParity::None);
}

ConjugationSymmetry TensorPower::_conjugation_symmetry() const {
  const auto base_symmetry = base_tensor()._conjugation_symmetry();
  if (parity_of(exponent_) == ExponentParity::NonInteger)
    return ConjugationSymmetry::Nonsymm;
  if (base_symmetry != ConjugationSymmetry::Antisymm) return base_symmetry;
  return signed_relation_of_power(exponent_, base_symmetry,
                                  ConjugationSymmetry::Symm,
                                  ConjugationSymmetry::Nonsymm);
}

Field TensorPower::_base_field() const { return base_tensor()._base_field(); }

std::size_t TensorPower::_color() const { return base_tensor()._color(); }

std::size_t TensorPower::_color_salt() const {
  auto salt = hash::value(exponent_);
  hash::combine(salt, static_cast<std::size_t>(get_type_id<TensorPower>()));
  if (const auto base_salt = base_tensor()._color_salt(); base_salt != 0)
    hash::combine(salt, base_salt);
  return salt ? salt : 1;
}

SlotVariances TensorPower::_slot_variances() const {
  return base_tensor()._slot_variances();
}

bool TensorPower::_is_cnumber() const { return base_tensor()._is_cnumber(); }

std::wstring_view TensorPower::_label() const { return base_tensor()._label(); }

std::wstring TensorPower::_to_latex() const { return to_latex(); }

std::size_t TensorPower::_hash_value() const { return hash_value(); }

bool TensorPower::operator<(const AbstractTensor& that) const {
  if (const auto* other = dynamic_cast<const TensorPower*>(&that))
    return static_less_than(*other);
  return cross_type_less(*this, that);
}

bool TensorPower::_transform_indices(
    const container::map<Index, Index>& index_map) {
  const auto result = base_tensor_mut()._transform_indices(index_map);
  reset_hash_value();
  return result;
}

void TensorPower::_swap_bra_ket() {
  base_tensor_mut()._swap_bra_ket();
  reset_hash_value();
}

void TensorPower::_permute_bra(std::span<const std::size_t> perm) {
  base_tensor_mut()._permute_bra(perm);
  reset_hash_value();
}

void TensorPower::_permute_ket(std::span<const std::size_t> perm) {
  base_tensor_mut()._permute_ket(perm);
  reset_hash_value();
}

void TensorPower::_permute_aux(std::span<const std::size_t> perm) {
  base_tensor_mut()._permute_aux(perm);
  reset_hash_value();
}

void TensorPower::_permute_columns(std::span<std::size_t> perm) {
  base_tensor_mut()._permute_columns(perm);
  reset_hash_value();
}

AbstractTensor::any_view_randsz TensorPower::_bra_mutable() {
  reset_hash_value();
  return base_tensor_mut()._bra_mutable();
}

AbstractTensor::any_view_randsz TensorPower::_ket_mutable() {
  reset_hash_value();
  return base_tensor_mut()._ket_mutable();
}

AbstractTensor::any_view_randsz TensorPower::_aux_mutable() {
  reset_hash_value();
  return base_tensor_mut()._aux_mutable();
}

Expr::hash_type TensorPower::memoizing_hash() const {
  auto compute_hash = [this]() {
    auto val = hash::value(*base_);
    hash::combine(val, hash::value(exponent_));
    return val;
  };

  if (!hash_value_) {
    hash_value_ = compute_hash();
  } else {
    SEQUANT_ASSERT(*hash_value_ == compute_hash());
  }
  return *hash_value_;
}

bool TensorPower::static_equal(const Expr& that) const {
  const auto& other = static_cast<const TensorPower&>(that);
  return exponent_ == other.exponent_ && *base_ == *other.base_;
}

bool TensorPower::static_less_than(const Expr& that) const {
  const auto& other = static_cast<const TensorPower&>(that);
  // bases can be unequal without either preceding the other; the exponents
  // then decide, which keeps the order transitive
  if (*base_ < *other.base_) return true;
  if (*other.base_ < *base_) return false;
  return exponent_ < other.exponent_;
}

std::weak_ordering TensorPower::static_lexicographic_compare(
    const Expr& that, const LexicographicCompareOptions& opts) const {
  const auto& other = static_cast<const TensorPower&>(that);
  if (auto cmp = base_->lexicographic_compare(*other.base_, opts); cmp != 0)
    return cmp;
  return std::compare_weak_order_fallback(exponent_, other.exponent_);
}

namespace {

ExprPtr make_scalar_power(const ExprPtr& base, rational exponent) {
  if (base->is<Constant>() && base->as<Constant>().is_zero() && exponent < 0)
    throw Exception("pow: 0 raised to a negative exponent is undefined");
  return ex<Power>(base, std::move(exponent));
}

/// @return @p base raised to @p exponent, @p base itself if @p exponent is 1
/// @throw Exception if TensorPower(@p base, @p exponent) is not defined
ExprPtr make_tensor_power(const ExprPtr& base, rational exponent) {
  if (exponent == 1) return base->clone();
  if (const char* violation = tensor_power_violation(base, exponent))
    throw Exception(std::string("pow: ") + violation);
  return ex<TensorPower>(base, std::move(exponent));
}

}  // namespace

ExprPtr pow(ExprPtr base, rational exponent) {
  if (exponent == 1) return base->clone();

  if (base->is<Power>()) {
    const auto& inner = base->as<Power>();
    if (denominator(exponent) != 1 && numerator(inner.exponent()) % 2 == 0)
      throw Exception(
          "pow: (x^a)^b with even a and non-integer b is |x|^(ab), not "
          "x^(ab)");
    const auto composed = inner.exponent() * exponent;
    // the free function carries the sign at which a base of definite
    // conjugation parity consumes the conjugation as a scalar factor
    auto result = composed == 1 ? inner.base()->clone()
                                : make_scalar_power(inner.base(), composed);
    return inner.conjugated() ? sequant::adjoint(result) : result;
  }

  if (base->is_scalar()) {
    if (!base->is<Constant>() && !base->is<Variable>())
      throw Exception(
          "pow: a scalar base must be a Constant, Variable or Power");
    return make_scalar_power(base, std::move(exponent));
  }

  if (base->is<TensorPower>()) {
    const auto& inner = base->as<TensorPower>();
    if (denominator(exponent) != 1 && numerator(inner.exponent()) % 2 == 0)
      throw Exception(
          "pow: (T^a)^b with even a and non-integer b is |T|^(ab), not "
          "T^(ab); name T^a as a ResultExpr and raise the resulting leaf");
    return make_tensor_power(inner.base(), inner.exponent() * exponent);
  }

  if (!base->is<AbstractTensor>())
    throw Exception(
        "pow: base must be a scalar or a c-number tensor; name a compound "
        "tensor-valued expression as a ResultExpr and raise the resulting "
        "leaf");
  return make_tensor_power(base, std::move(exponent));
}

}  // namespace sequant
