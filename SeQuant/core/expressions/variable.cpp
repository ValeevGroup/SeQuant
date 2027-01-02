#include <SeQuant/core/expressions/variable.hpp>
#include <SeQuant/core/hash.hpp>
#include <SeQuant/core/io/latex/latex.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/string.hpp>

#include <string>
#include <string_view>
#include <tuple>

namespace sequant {

Variable::Variable(std::wstring label, ConjugationParity parity)
    : label_(std::move(label)),
      conjugated_(false),
      conjugation_parity_(parity) {
  adopt_marks();
}

Variable::Variable(const std::string &label, ConjugationParity parity)
    : label_(sequant::toUtf16(label)),
      conjugated_(false),
      conjugation_parity_(parity) {
  adopt_marks();
}

void Variable::adopt_marks() {
  const auto [adjointed, kconjugated] = split_state_marks(label_);
  if (adjointed)
    throw Exception("Variable: a variable name carries no adjoint mark");
  if (!kconjugated) return;
  conjugated_ = true;
  if (normalize_state() != 1)
    throw Exception(
        "Variable: the label's mark denotes minus a variable; build it with "
        "sequant::conjugate(const ExprPtr&)");
}

std::int8_t Variable::normalize_state() {
  // a tensor with no slots: the exchange of bra and ket is empty, so the
  // conjugate is the adjoint and the parity alone decides what it is
  const auto normalized = normalize_core_states(
      /* adjointed = */ false, conjugated_, Hermiticity::NonHermitian,
      conjugation_parity_, [] { return true; });
  conjugated_ = normalized.kconjugated;
  return normalized.sign;
}

Expr::type_id_type Variable::type_id() const { return get_type_id<Variable>(); }

bool Variable::is_scalar() const { return true; }

Expr::hash_type Variable::memoizing_hash() const {
  auto compute_hash = [this]() {
    auto val = hash::value(label_);
    hash::combine(val, conjugated_);
    // a complex variable is keyed by its label and state alone
    if (conjugation_parity_ != ConjugationParity::None)
      hash::combine(val, conjugation_parity_);
    return val;
  };

  if (!hash_value_) {
    hash_value_ = compute_hash();
  } else {
    SEQUANT_ASSERT(*hash_value_ == compute_hash());
  }

  return *hash_value_;
}

bool Variable::static_equal(const Expr &that) const {
  const auto &other = static_cast<const Variable &>(that);
  return label_ == other.label_ && conjugated_ == other.conjugated_ &&
         conjugation_parity_ == other.conjugation_parity_;
}

std::weak_ordering Variable::static_lexicographic_compare(
    const Expr &that, const LexicographicCompareOptions &) const {
  const auto &that_cast = static_cast<const Variable &>(that);
  if (auto cmp = label_ <=> that_cast.label_; cmp != 0) return cmp;
  if (auto cmp = conjugation_parity_ <=> that_cast.conjugation_parity_;
      cmp != 0)
    return cmp;
  return conjugated_ <=> that_cast.conjugated_;
}

std::wstring_view Variable::label() const { return label_; }

void Variable::set_label(std::wstring label) {
  auto before = std::tuple{std::move(label_), conjugated_};
  label_ = std::move(label);
  try {
    adopt_marks();
  } catch (...) {
    std::tie(label_, conjugated_) = std::move(before);
    throw;
  }
  reset_hash_value();
}

ConjugationParity Variable::conjugation_parity() const {
  return conjugation_parity_;
}

std::int8_t Variable::conjugate() {
  conjugated_ = !conjugated_;
  const auto sign = normalize_state();
  reset_hash_value();
  return sign;
}

bool Variable::conjugated() const { return conjugated_; }

std::wstring Variable::decorated_label() const {
  std::wstring result(label_);
  if (conjugated_) result.push_back(sequant::conjugate_label);
  return result;
}

std::wstring Variable::to_latex() const {
  std::wstring result = L"{" + io::latex::utf_to_string(label_) + L"}";
  if (conjugated_) result = L"{" + result + L"^{*}}";
  return result;
}

ExprPtr Variable::clone() const { return ex<Variable>(*this); }

std::int8_t Variable::adjoint() { return conjugate(); }

std::int8_t Variable::kconjugate() { return conjugate(); }

}  // namespace sequant
