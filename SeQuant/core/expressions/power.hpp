#ifndef SEQUANT_EXPRESSIONS_POWER_HPP
#define SEQUANT_EXPRESSIONS_POWER_HPP

#include <SeQuant/core/expressions/constant.hpp>
#include <SeQuant/core/expressions/expr.hpp>
#include <SeQuant/core/expressions/expr_ptr.hpp>
#include <SeQuant/core/expressions/variable.hpp>
#include <SeQuant/core/rational.hpp>

#include <cstdint>
#include <optional>
#include <string>
#include <type_traits>

namespace sequant {

/// @brief Represents base^exponent where base is a scalar (Constant or
/// Variable) and exponent is a rational number.
class Power : public Expr {
 public:
  using exponent_type = rational;

  Power() = delete;
  virtual ~Power() = default;
  Power(const Power&) = default;
  Power(Power&&) = default;
  Power& operator=(const Power&) = default;
  Power& operator=(Power&&) = default;

  /// @param[in] base the base expression; must be a Constant or Variable.
  /// @param[in] exponent rational exponent
  Power(ExprPtr base, exponent_type exponent);

  /// @overload constructs a `Variable` base from @p label
  template <typename L>
    requires std::constructible_from<std::wstring, L> &&
             (!std::convertible_to<L, ExprPtr>)
  Power(L&& label, exponent_type exponent)
      : Power(ex<Variable>(std::forward<L>(label)), std::move(exponent)) {}

  /// @overload constructs a `Constant` base from scalar @p value
  template <typename V>
    requires(!std::constructible_from<std::wstring, V> &&
             !std::convertible_to<V, ExprPtr> &&
             std::constructible_from<Constant::scalar_type, V>)
  Power(V&& value, exponent_type exponent)
      : Power(ex<Constant>(std::forward<V>(value)), std::move(exponent)) {}

  /// @return the base expression
  const ExprPtr& base() const;

  /// @return the rational exponent
  const exponent_type& exponent() const;

  /// @return whether this Power holds a complex conjugation, i.e. denotes
  ///         `conj(base^exponent)`: conjugate(), adjoint() or kconjugate()
  ///         has set it and the base has not consumed it (see conjugate())
  /// @note Conjugation is tracked as a flag rather than pushed into the base
  /// because, for a fixed branch, `conj(base^exponent)` and
  /// `conj(base)^exponent` differ on the branch cut. As sets of branches
  /// they coincide, and SeQuant treats a Power as a branch chosen
  /// consistently, so for a base that can hold a conjugation, a Variable of
  /// parity `None`, the two are identified by Power::operator*= and by
  /// simplify(); evaluation with the principal branch agrees with this
  /// except for bases on the negative real axis. That axis is half of where
  /// a Variable of parity `Even` lives, so a base of definite parity is not
  /// identified so: its conjugation is consumed under an integer exponent,
  /// where the two agree on every branch, and is otherwise kept as the flag,
  /// which simplify() leaves in place.
  bool conjugated() const;

  /// @brief complex-conjugates this. Under an integer exponent
  /// `conj(base^exponent)` is `conj(base)^exponent` on every branch, and
  /// there the conjugate follows the base: a Variable base of definite
  /// #ConjugationParity consumes the conjugation, an `Even` base at +1 and
  /// an `Odd` one at `(-1)^exponent`. Any other Power toggles its flag, a
  /// non-integer power of such a base included (see conjugated()).
  /// @return the sign consumed; sequant::conjugate(const ExprPtr&) turns it
  ///         into a scalar factor
  /// @sa kconjugation_sign(), Variable::conjugation_parity()
  [[nodiscard]] std::int8_t conjugate();

  /// @return true if the base is zero and the exponent is positive
  /// @note Construction rejects all undefined 0^n cases; 0^0 is legal and
  /// treated as 1.
  bool is_zero() const override;

  std::wstring to_latex() const override;

  /// @brief Attempts to flatten a Power, mutating @p expr in place. Folds
  /// when @p expr holds a Power and any of:
  ///   - the exponent is 1 (then `b^1 = b` and conjugate if needed);
  ///   - the exponent is 0 (then `b^0 = 1` for any base);
  ///   - the base is the `Constant` 1 (then `1^k = 1` for any rational @c k);
  ///   - the base is a Constant and the exponent is an integer, unless the
  ///     exponent times the bit width of the base, i.e. of the larger of
  ///     its common denominator and `|Re numerator| + |Im numerator|` over
  ///     that denominator, which bounds the width of the value from above,
  ///     exceeds default_max_folded_bits;
  ///   - the base is the `Constant` 0 (then `0^k = 0` for the `k > 0` the
  ///     constructor admits);
  ///   - the base is a positive real rational and the value is rational,
  ///     i.e. its simplest_radical_form() has no root (e.g. `4^{1/2} -> 2`,
  ///     `(1/8)^{1/3} -> 1/2`, `(9/16)^{3/2} -> 27/64`).
  /// On success, @p expr is rebound to the folded expression; otherwise it
  /// is left unchanged.
  static void flatten(ExprPtr& expr);

  static constexpr type_rank_type type_rank = expr_type_rank::power;
  static constexpr std::string static_type_name(
      std::type_identity<Power> = {}) {
    return "sequant::Power";
  }

  type_id_type type_id() const override;

  bool is_scalar() const override;

  ExprPtr clone() const override;

  /// @brief adjoint of a Power is its complex conjugate, see conjugate()
  [[nodiscard]] std::int8_t adjoint() override;

  /// @brief K-conjugate of a Power is its complex conjugate, see conjugate()
  [[nodiscard]] std::int8_t kconjugate() override;

  /// @brief Combines exponents when effective bases match:
  ///   - `b^e1 *= b^e2` → `b^(e1+e2)` when this and @p that share the same
  ///      Power-level conjugation flag.
  ///   - `b^e *= B` → `b^(e+1)` for a bare scalar @p B equal to this
  ///      Power's effective base. For a Variable base the labels and the
  ///      conjugation parities must match and the effective conjugations
  ///      align. For a Constant base
  ///      only the fully unconjugated case combines.
  /// @throw Exception if @p that is not combinable, or if the product is
  ///        minus a Power: two conjugated Powers of an `Odd` Variable whose
  ///        exponents sum to an odd integer.
  Power& operator*=(const Expr& that);

 private:
  ExprPtr base_;
  bool conjugated_ = false;
  exponent_type exponent_;

  /// @return the sign `s` in `conj(base^exponent) = s base^exponent` if the
  ///         base states one under @p exponent, see conjugate(); else nullopt
  std::optional<std::int8_t> conjugation_sign(
      const exponent_type& exponent) const;

  /// @return hash of this Power
  /// @note when exponent is 1 and not conjugated the hash matches the base's
  hash_type memoizing_hash() const override;

  bool static_equal(const Expr& that) const override;

  bool static_less_than(const Expr& that) const override;

  /// orders by base, then by exponent, then unconjugated before conjugated
  std::weak_ordering static_lexicographic_compare(
      const Expr& that, const LexicographicCompareOptions& opts) const override;
};
}  // namespace sequant

#endif  // SEQUANT_EXPRESSIONS_POWER_HPP
