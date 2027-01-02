#ifndef SEQUANT_EXPRESSIONS_VARIABLE_HPP
#define SEQUANT_EXPRESSIONS_VARIABLE_HPP

#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/expressions/expr.hpp>
#include <SeQuant/core/expressions/labeled.hpp>
#include <SeQuant/core/utility/macros.hpp>

#include <cstdint>
#include <string>
#include <string_view>
#include <type_traits>

namespace sequant {

class ExprPtr;

/// @brief a named scalar, a "run-time" complex rational number
///
// clang-format off
/// A Variable is a tensor with no slots, so it has one state, conjugated
/// (`꙳`), and one trait that the state normalizes against, its
/// #ConjugationParity, by the rule a Tensor follows
/// (sequant::normalize_core_states()):
///
/// | #ConjugationParity | the scalar is | `z꙳`               | sign returned by conjugate() |
/// |--------------------|---------------|--------------------|------------------------------|
/// | `Even`             | real          | `z`                | +1                           |
/// | `Odd`              | imaginary     | `-z`               | -1                           |
/// | `None`             | complex       | a distinct scalar  | +1                           |
///
/// The parity is part of a Variable's identity: a real `z` and a complex `z`
/// are two variables.
// clang-format on
class Variable : public Expr, public MutatableLabeled {
 public:
  /// @brief the fixed library default for the trait a constructor leaves
  ///        unspecified
  struct Defaults {
    /// default parity: a complex scalar, whose conjugate is a scalar of its
    /// own
    static constexpr ConjugationParity conjugation_parity =
        ConjugationParity::None;
  };

  Variable() = delete;
  virtual ~Variable() = default;
  Variable(const Variable &) = default;
  Variable(Variable &&) = default;
  Variable &operator=(const Variable &) = default;
  Variable &operator=(Variable &&) = default;
  template <typename U>
    requires(!is_variable_v<U> && !is_an_expr_v<std::remove_reference_t<U>> &&
             !Expr::is_shared_ptr_of_expr_or_derived<
                 std::remove_reference_t<U>>::value &&
             std::constructible_from<std::wstring, U>)
  explicit Variable(U &&label,
                    ConjugationParity parity = Defaults::conjugation_parity)
      : label_(std::forward<U>(label)), conjugation_parity_(parity) {
    adopt_marks();
  }

  /// @param label the name; a trailing `꙳` (sequant::conjugate_label) is
  ///        adopted as the conjugated state and normalized against @p parity,
  ///        so that a printed name (decorated_label()) reads back as the
  ///        variable it printed
  /// @param parity the behaviour of the scalar under complex conjugation
  /// @throw Exception if @p label ends in an adjoint mark `⁺`, which a
  ///        variable has no state for, repeats a mark, or carries a `꙳` that
  ///        an `Odd` @p parity normalizes to minus the variable, which no
  ///        Variable holds; sequant::conjugate(const ExprPtr&) builds that
  Variable(std::wstring label,
           ConjugationParity parity = Defaults::conjugation_parity);

  /// @copydoc Variable(std::wstring,ConjugationParity)
  Variable(const std::string &label,
           ConjugationParity parity = Defaults::conjugation_parity);

  /// @return variable label
  /// @warning conjugation does not change it
  std::wstring_view label() const override;

  /// @param label the new label; a trailing `꙳` is adopted as in the
  ///        constructors, normalized against the parity, and a plain label
  ///        keeps the state
  /// @throw Exception as the constructors do, in which case the variable is
  ///        left as the call found it
  void set_label(std::wstring label) override;

  /// @return the behaviour of the scalar under complex conjugation
  ConjugationParity conjugation_parity() const;

  /// @brief complex-conjugates this: toggles the conjugated state and
  /// normalizes it against conjugation_parity()
  /// @return the sign consumed, −1 for an `Odd` variable and +1 otherwise;
  ///         sequant::conjugate(const ExprPtr&) turns it into a scalar factor
  [[nodiscard]] std::int8_t conjugate();

  /// @return whether this is the conjugate of the variable label() names,
  ///         which only a variable of parity `None` can be
  bool conjugated() const;

  /// @return label() followed by the `꙳` of a conjugated variable: the printed
  ///         name, the counterpart of Tensor::decorated_label()
  std::wstring decorated_label() const;

  std::wstring to_latex() const override;

  static constexpr type_rank_type type_rank = expr_type_rank::variable;
  static constexpr std::string static_type_name(
      std::type_identity<Variable> = {}) {
    return "sequant::Variable";
  }

  type_id_type type_id() const override;

  bool is_scalar() const override;

  ExprPtr clone() const override;

  /// @brief adjoint of a Variable is its complex conjugate, see conjugate()
  [[nodiscard]] virtual std::int8_t adjoint() override;

  /// @brief K-conjugate of a Variable is its complex conjugate, see
  /// conjugate()
  [[nodiscard]] std::int8_t kconjugate() override;

 private:
  /// adopts a trailing `꙳` of label_ into conjugated_ and normalizes it;
  /// refuses `⁺`, and a `꙳` whose normalization carries −1
  /// @note on a throw the label has been stripped of its marks and the state
  ///       set; the caller restores what it needs
  void adopt_marks();

  /// @brief reduces the conjugated state against the parity
  /// @return the sign consumed
  [[nodiscard]] std::int8_t normalize_state();

  std::wstring label_;
  bool conjugated_ = false;
  ConjugationParity conjugation_parity_ = Defaults::conjugation_parity;

  hash_type memoizing_hash() const override;

  bool static_equal(const Expr &that) const override;

  /// orders by label, then by conjugation parity, then unconjugated before
  /// conjugated
  std::weak_ordering static_lexicographic_compare(
      const Expr &that, const LexicographicCompareOptions &opts) const override;

};  // class Variable

}  // namespace sequant

#endif  // SEQUANT_EXPRESSIONS_VARIABLE_HPP
