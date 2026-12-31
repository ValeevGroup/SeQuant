#ifndef SEQUANT_EXPRESSIONS_TENSOR_POWER_HPP
#define SEQUANT_EXPRESSIONS_TENSOR_POWER_HPP

#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/expressions/abstract_tensor.hpp>
#include <SeQuant/core/expressions/expr.hpp>
#include <SeQuant/core/expressions/expr_ptr.hpp>
#include <SeQuant/core/rational.hpp>

#include <compare>
#include <memory>
#include <string>
#include <type_traits>

namespace sequant {

/// @brief Represents the element-wise rational power of a c-number tensor
/// leaf, e.g. `D^{-1}` for a perturbation-theory denominator.
///
/// The power is taken element by element, hence the indices, and so the
/// bra/ket/aux structure, are those of the base.
class TensorPower : public Expr, public AbstractTensor {
 public:
  using exponent_type = rational;

  TensorPower() = delete;
  virtual ~TensorPower() = default;
  /// deep-clones the base
  TensorPower(const TensorPower& other);
  TensorPower(TensorPower&&) = default;
  /// deep-clones the base
  TensorPower& operator=(const TensorPower& other);
  TensorPower& operator=(TensorPower&&) = default;

  /// @param[in] base a c-number AbstractTensor Expr that is not a TensorPower;
  ///            cloned
  /// @param[in] exponent any rational; a non-integer exponent requires the
  ///            symmetry of @p base to not be Symmetry::Antisymm
  /// @throw Exception if a precondition is violated, as SEQUANT_ENFORCE does
  ///        (under SEQUANT_ASSERT_BEHAVIOR=ABORT it aborts instead; pow()
  ///        checks the same preconditions and always throws)
  TensorPower(ExprPtr base, exponent_type exponent);

  /// @return the base expression
  const ExprPtr& base() const;

  /// @return the base as an AbstractTensor
  const AbstractTensor& base_tensor() const;

  /// @return the rational exponent
  const exponent_type& exponent() const;

  static constexpr type_rank_type type_rank = expr_type_rank::tensor_power;
  static constexpr std::string static_type_name(
      std::type_identity<TensorPower> = {}) {
    return "sequant::TensorPower";
  }

  type_id_type type_id() const override;

  bool is_scalar() const override;

  ExprPtr clone() const override;

  /// @brief adjoint of the power is the power of the adjoint
  /// @return the sign consumed: the base's sign for an odd integer exponent
  ///         (`(s x)^p = s^p x^p`), 1 otherwise
  [[nodiscard]] std::int8_t adjoint() override;

  /// @brief K-conjugation of the power is the power of the K-conjugate; the
  /// sign rule is adjoint()'s
  [[nodiscard]] std::int8_t kconjugate() override;

  /// canonicalizes the slots like Tensor::canonicalize; the byproduct, the
  /// phase of the base raised to the exponent, follows from _symmetry()
  ExprPtr canonicalize(CanonicalizeOptions opts =
                           CanonicalizeOptions::default_options()) override;

  std::wstring to_latex() const override;

  bool operator<(const AbstractTensor& that) const override;

 private:
  /// @return the symmetry of the base, except that for an even integer
  /// exponent an antisymmetric base becomes Symmetry::Symm
  Symmetry _symmetry() const override;
  /// @return the braket symmetry of the base
  BraKetSymmetry _braket_symmetry() const override;
  /// @return the column symmetry of the base
  ColumnSymmetry _column_symmetry() const override;

  // the rest of the AbstractTensor interface forwards to the base; mutating
  // members flush the memoized hash
  AbstractTensor* _clone() const override;
  std::shared_ptr<AbstractTensor> _clone_shared() const override;
  const_any_view_randsz _bra() const override;
  const_any_view_randsz _ket() const override;
  const_any_view_randsz _aux() const override;
  const_any_view_rand _braket() const override;
  const_any_view_rand _braketaux() const override;
  const_any_slot_view_randsz _slots() const override;
  std::size_t _bra_rank() const override;
  std::size_t _bra_net_rank() const override;
  std::size_t _ket_rank() const override;
  std::size_t _ket_net_rank() const override;
  std::size_t _aux_rank() const override;
  std::size_t _num_slots() const override;
  std::size_t _num_indices() const override;
  Hermiticity _hermiticity() const override;
  Field _base_field() const override;
  std::size_t _color() const override;
  /// @return a nonzero hash of the exponent, the TensorPower type id and the
  /// salt of the base, if nonzero
  std::size_t _color_salt() const override;
  SlotVariances _slot_variances() const override;
  bool _is_cnumber() const override;
  std::wstring_view _label() const override;
  std::wstring _to_latex() const override;
  std::size_t _hash_value() const override;
  bool _transform_indices(
      const container::map<Index, Index>& index_map) override;
  void _swap_bra_ket() override;
  void _permute_bra(std::span<const std::size_t> perm) override;
  void _permute_ket(std::span<const std::size_t> perm) override;
  void _permute_aux(std::span<const std::size_t> perm) override;
  void _permute_columns(std::span<std::size_t> perm) override;
  any_view_randsz _bra_mutable() override;
  any_view_randsz _ket_mutable() override;
  any_view_randsz _aux_mutable() override;

  ExprPtr base_;
  exponent_type exponent_;

  AbstractTensor& base_tensor_mut();

  hash_type memoizing_hash() const override;

  bool static_equal(const Expr& that) const override;

  bool static_less_than(const Expr& that) const override;

  /// orders by base, then by exponent
  std::weak_ordering static_lexicographic_compare(
      const Expr& that, const LexicographicCompareOptions& opts) const override;
};

/// @brief raises a scalar or a c-number tensor leaf to a rational power
///
/// A Constant or Variable base gives a Power, a c-number tensor base a
/// TensorPower. Exponents of nested powers are composed when that is exact:
/// for a TensorPower `T^a` and exponent `b`, `(T^a)^b = T^{ab}` for real `T`
/// only if `b` is an integer or `a` has an odd numerator.
/// @param[in] base a Constant, Variable, Power, c-number AbstractTensor or
///            TensorPower
/// @param[in] exponent any rational
/// @throw Exception if @p base is not supported or the composition is inexact
ExprPtr pow(ExprPtr base, rational exponent);

}  // namespace sequant

#endif  // SEQUANT_EXPRESSIONS_TENSOR_POWER_HPP
