//
// Created by Eduard Valeyev on 3/20/18.
//

#ifndef SEQUANT_CORE_OP_H
#define SEQUANT_CORE_OP_H

#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/expressions/abstract_tensor.hpp>
#include <SeQuant/core/hash.hpp>
#include <SeQuant/core/hugenholtz.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/ranges.hpp>
#include <SeQuant/core/space.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/strong.hpp>

#include <algorithm>
#include <compare>
#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <iterator>
#include <memory>
#include <numeric>
#include <string>
#include <string_view>
#include <tuple>
#include <type_traits>
#include <utility>

#include <range/v3/algorithm/adjacent_find.hpp>
#include <range/v3/algorithm/equal.hpp>
#include <range/v3/algorithm/find_if.hpp>
#include <range/v3/algorithm/for_each.hpp>
#include <range/v3/algorithm/sort.hpp>
#include <range/v3/functional/comparisons.hpp>
#include <range/v3/iterator/basic_iterator.hpp>
#include <range/v3/range/access.hpp>
#include <range/v3/range/primitives.hpp>
#include <range/v3/range/traits.hpp>
#include <range/v3/view/concat.hpp>
#include <range/v3/view/counted.hpp>
#include <range/v3/view/iota.hpp>
#include <range/v3/view/reverse.hpp>
#include <range/v3/view/transform.hpp>

namespace sequant {

// strong type wrapper for objects associated with creation operators
DEFINE_STRONG_TYPE_FOR_RANGE_AND_RANGESIZE(cre);
// strong type wrapper for objects associated with annihilation operators
DEFINE_STRONG_TYPE_FOR_RANGE_AND_RANGESIZE(ann);

/// @brief Op is a creator/annihilator operator
///
/// Op = Index + Action + SlotVariance
///
/// The variance is that of the single-particle state the operator creates or
/// annihilates: covariant for a state of the basis, contravariant for a state
/// of its dual. It only matters if the basis has a general metric.
/// @tparam S specifies the particle statistics
template <Statistics S = Statistics::FermiDirac>
class Op {
 public:
  static constexpr Statistics statistics = S;

  Op() = default;
  Op(Index index, Action action,
     SlotVariance variance = SlotVariance::Unspecified) noexcept
      : index_(std::move(index)), action_(action), variance_(variance) {}

  const Index &index() const { return index_; }
  Index &index() { return index_; }
  const Action &action() const { return action_; }
  SlotVariance variance() const { return variance_; }
  void set_variance(SlotVariance variance) { variance_ = variance; }

  /// @brief changes this to its (Hermitian) adjoint
  void adjoint() { action_ = sequant::adjoint(action_); }

  static std::wstring core_label() {
    return get_default_context(S).spbasis() == SPBasis::Spinor
               ? (S == Statistics::FermiDirac ? L"a" : L"b")
               : L"E";
  }

  /// @return the string representation of @c this in LaTeX format
  std::wstring to_latex() const {
    std::wstring result;
    result = L"{";
    result += core_label();
    result += (action() == Action::Create ? L"^{\\dagger}_" : L"_");
    result += to_latex_in_slot(index(), variance());
    result += L"}";
    return result;
  }

  /// compares 2 Op objects while ignoring Index label (see Index::TypeCompare)
  struct TypeCompare {
    bool operator()(const Op<S> &first, const Op<S> &second) {
      if (first.action() != second.action())
        return first.action() < second.action();
      if (first.variance() != second.variance())
        return first.variance() < second.variance();
      return Index::TypeCompare{}(first.index(), second.index());
    }
  };

  /// tests equality of 2 Op objects while ignoring Index label (see
  /// Index::TypeEquality)
  struct TypeEquality {
    bool operator()(const Op<S> &first, const Op<S> &second) {
      bool result = (first.action() == second.action()) &&
                    first.variance() == second.variance() &&
                    Index::TypeEquality{}(first.index(), second.index());
      return result;
    }
  };

 private:
  Index index_;
  Action action_ = Action::Create;
  SlotVariance variance_ = SlotVariance::Unspecified;
};

/// @brief The ordering operator

/// @return true if @c op1 preceeds @c op2 in the canonical order; Op objects
/// are ordered lexicographically, first by statistics (fermions < bosons)
/// then by action (cre < ann), then by their indices, then by variance
template <Statistics S1, Statistics S2>
inline bool operator<(const Op<S1> &op1, const Op<S2> &op2) {
  if constexpr (S1 == S2) {
    if (op1.action() == op2.action()) {
      if (op1.index() == op2.index()) return op1.variance() < op2.variance();
      return op1.index() < op2.index();
    } else {
      return op1.action() < op2.action();
    }
  } else
    return S1 < S2;
}

/// @brief hashing function

/// @tparam S a Statistics value specifying the operator statistics
/// @param[in] op a const reference to an `Op<S>` object
/// @return the hash value of the object referred to by @c op
template <Statistics S>
inline auto hash_value(const Op<S> &op) {
  auto val = hash_value(op.index());
  hash::combine(val, op.action());
  hash::combine(val, S);
  if (op.variance() != SlotVariance::Unspecified)
    hash::combine(val, op.variance());
  return val;
}

template <Statistics S>
bool operator==(const Op<S> &op1, const Op<S> &op2) {
  return op1.index() == op2.index() && op1.action() == op2.action() &&
         op1.variance() == op2.variance();
}

template <Statistics S>
bool operator!=(const Op<S> &op1, const Op<S> &op2) {
  return !(op1 == op2);
}

/// @return the order of @p op1 relative to @p op2 : by action (cre < ann),
/// then by index, then by variance
template <Statistics S>
std::weak_ordering lexicographic_compare(const Op<S> &op1, const Op<S> &op2) {
  if (auto cmp = op1.action() <=> op2.action(); cmp != 0) return cmp;
  if (auto cmp = op1.index() <=> op2.index(); cmp != 0) return cmp;
  return op1.variance() <=> op2.variance();
}

using BOp = Op<Statistics::BoseEinstein>;
using FOp = Op<Statistics::FermiDirac>;

inline BOp bcre(Index i, SlotVariance variance = SlotVariance::Unspecified) {
  return BOp(i, Action::Create, variance);
}
template <typename I>
inline BOp bcre(Index i, std::initializer_list<I> pi) {
  return BOp(Index(i, pi), Action::Create);
}
inline BOp bann(Index i, SlotVariance variance = SlotVariance::Unspecified) {
  return BOp(i, Action::Annihilate, variance);
}
template <typename I>
inline BOp bann(Index i, std::initializer_list<I> pi) {
  return BOp(Index(i, pi), Action::Annihilate);
}
inline FOp fcre(Index i, SlotVariance variance = SlotVariance::Unspecified) {
  return FOp(i, Action::Create, variance);
}
template <typename I>
inline FOp fcre(Index i, std::initializer_list<I> pi) {
  return FOp(Index(i, pi), Action::Create);
}
inline FOp fann(Index i, SlotVariance variance = SlotVariance::Unspecified) {
  return FOp(i, Action::Annihilate, variance);
}
template <typename I>
inline FOp fann(Index i, std::initializer_list<I> pi) {
  return FOp(Index(i, pi), Action::Annihilate);
}

/// @return true if this is a particle creator, false otherwise
template <Statistics S>
bool is_creator(const Op<S> &op) {
  return op.action() == Action::Create;
};

/// @return true if this is a particle annihilator, false otherwise
template <Statistics S>
bool is_annihilator(const Op<S> &op) {
  return op.action() == Action::Annihilate;
};

/// @return true if this is a pure quasiparticle creator with respect to the
/// given vacuum, false otherwise
template <Statistics S>
bool is_pure_qpcreator(const Op<S> &op,
                       Vacuum vacuum = get_default_context(S).vacuum(),
                       const std::shared_ptr<const IndexBasisRegistry> &ibr =
                           get_default_context(S).index_basis_registry()) {
  switch (vacuum) {
    case Vacuum::Physical:
      return op.action() == Action::Create;
    case Vacuum::SingleProduct: {
      return (ibr->is_pure_occupied(op.index().space()) &&
              op.action() == Action::Annihilate) ||
             (ibr->is_pure_unoccupied(op.index().space()) &&
              op.action() == Action::Create);
    }
    case Vacuum::MultiProduct: {
      const auto &sp = op.index().space();
      const auto &target = op.action() == Action::Create
                               ? ibr->vacuum_unoccupied_space(sp.qns())
                               : ibr->reference_occupied_space(sp.qns());
      return target.type().includes(sp.type());
    }
  }

  SEQUANT_UNREACHABLE;
};

/// @return true if this is a quasiparticle creator with respect to the given
/// vacuum, false otherwise
template <Statistics S>
bool is_qpcreator(const Op<S> &op,
                  Vacuum vacuum = get_default_context(S).vacuum(),
                  const std::shared_ptr<const IndexBasisRegistry> &ibr =
                      get_default_context(S).index_basis_registry()) {
  switch (vacuum) {
    case Vacuum::Physical:
      return op.action() == Action::Create;
    case Vacuum::SingleProduct: {
      return (ibr->contains_occupied(op.index().space()) &&
              op.action() == Action::Annihilate) ||
             (ibr->contains_unoccupied(op.index().space()) &&
              op.action() == Action::Create);
    }
    case Vacuum::MultiProduct: {
      const auto &sp = op.index().space();
      const auto &target = op.action() == Action::Create
                               ? ibr->vacuum_unoccupied_space(sp.qns())
                               : ibr->reference_occupied_space(sp.qns());
      return static_cast<bool>(sp.type().intersection(target.type()));
    }
  }

  SEQUANT_UNREACHABLE;
};

template <Statistics S>
IndexSpace qpcreator_space(
    const Op<S> &op, Vacuum vacuum = get_default_context(S).vacuum(),
    const std::shared_ptr<const IndexBasisRegistry> &ibr =
        get_default_context(S).index_basis_registry()) {
  switch (vacuum) {
    case Vacuum::Physical:
      return op.action() == Action::Create ? op.index().space()
                                           : IndexSpace::null;
    case Vacuum::SingleProduct:
      return op.action() == Action::Annihilate
                 ? ibr->intersection(
                       op.index().space(),
                       ibr->vacuum_occupied_space(op.index().space().qns()))
                 : ibr->intersection(
                       op.index().space(),
                       ibr->vacuum_unoccupied_space(op.index().space().qns()));
    case Vacuum::MultiProduct: {
      const auto &sp = op.index().space();
      return op.action() == Action::Create
                 ? ibr->intersection(sp, ibr->vacuum_unoccupied_space(sp.qns()))
                 : ibr->intersection(sp,
                                     ibr->reference_occupied_space(sp.qns()));
    }
  }

  SEQUANT_UNREACHABLE;
}

/// @return true if this is a pure quasiparticle annihilator with respect to
/// the given vacuum, false otherwise
template <Statistics S>
bool is_pure_qpannihilator(
    const Op<S> &op, Vacuum vacuum = get_default_context(S).vacuum(),
    const std::shared_ptr<const IndexBasisRegistry> &ibr =
        get_default_context(S).index_basis_registry()) {
  switch (vacuum) {
    case Vacuum::Physical:
      return op.action() == Action::Annihilate;
    case Vacuum::SingleProduct: {
      return (ibr->is_pure_unoccupied(op.index().space()) &&
              op.action() == Action::Annihilate) ||
             (ibr->is_pure_occupied(op.index().space()) &&
              op.action() == Action::Create);
    }
    case Vacuum::MultiProduct: {
      const auto &sp = op.index().space();
      const auto &target = op.action() == Action::Annihilate
                               ? ibr->vacuum_unoccupied_space(sp.qns())
                               : ibr->reference_occupied_space(sp.qns());
      return target.type().includes(sp.type());
    }
  }

  SEQUANT_UNREACHABLE;
};

/// @return true if this is a quasiparticle annihilator with respect to the
/// given vacuum, false otherwise
template <Statistics S>
bool is_qpannihilator(const Op<S> &op,
                      Vacuum vacuum = get_default_context(S).vacuum(),
                      const std::shared_ptr<const IndexBasisRegistry> &ibr =
                          get_default_context(S).index_basis_registry()) {
  switch (vacuum) {
    case Vacuum::Physical:
      return op.action() == Action::Annihilate;
    case Vacuum::SingleProduct: {
      return (ibr->contains_occupied(op.index().space()) &&
              op.action() == Action::Create) ||
             (ibr->contains_unoccupied(op.index().space()) &&
              op.action() == Action::Annihilate);
    }
    case Vacuum::MultiProduct: {
      const auto &sp = op.index().space();
      const auto &target = op.action() == Action::Annihilate
                               ? ibr->vacuum_unoccupied_space(sp.qns())
                               : ibr->reference_occupied_space(sp.qns());
      return static_cast<bool>(sp.type().intersection(target.type()));
    }
  }

  SEQUANT_UNREACHABLE;
};

template <Statistics S>
IndexSpace qpannihilator_space(
    const Op<S> &op, Vacuum vacuum = get_default_context(S).vacuum(),
    const std::shared_ptr<const IndexBasisRegistry> &ibr =
        get_default_context(S).index_basis_registry()) {
  switch (vacuum) {
    case Vacuum::Physical:
      return op.action() == Action::Annihilate ? op.index().space()
                                               : IndexSpace::null;
    case Vacuum::SingleProduct:
      return op.action() == Action::Create
                 ? ibr->intersection(
                       op.index().space(),
                       ibr->vacuum_occupied_space(op.index().space().qns()))
                 : ibr->intersection(
                       op.index().space(),
                       ibr->vacuum_unoccupied_space(op.index().space().qns()));
    case Vacuum::MultiProduct: {
      const auto &sp = op.index().space();
      return op.action() == Action::Annihilate
                 ? ibr->intersection(sp, ibr->vacuum_unoccupied_space(sp.qns()))
                 : ibr->intersection(sp,
                                     ibr->reference_occupied_space(sp.qns()));
    }
  }

  SEQUANT_UNREACHABLE;
}

/// @return true if @p left is a quasiparticle annihilator and @p right is a
/// quasiparticle creator with respect to the given vacuum, and their
/// quasiparticle spaces overlap, i.e. if the pair has a nonzero contraction
template <Statistics S>
bool can_contract(const Op<S> &left, const Op<S> &right,
                  Vacuum vacuum = get_default_context(S).vacuum(),
                  const std::shared_ptr<const IndexBasisRegistry> &ibr =
                      get_default_context(S).index_basis_registry()) {
  // only cre.ann and ann.cre have nonzero reference expectation values; an
  // active op is both a qp creator and a qp annihilator, so the actions must
  // be checked explicitly
  if (vacuum == Vacuum::MultiProduct && left.action() == right.action())
    return false;
  if (is_qpannihilator<S>(left, vacuum, ibr) &&
      is_qpcreator<S>(right, vacuum, ibr)) {
    const auto qpspace_left = qpannihilator_space<S>(left, vacuum, ibr);
    const auto qpspace_right = qpcreator_space<S>(right, vacuum, ibr);
    const auto qpspace_common = ibr->intersection(qpspace_left, qpspace_right);
    if (qpspace_common) return true;
  }
  return false;
}

template <Statistics S = Statistics::FermiDirac>
class NormalOperator;

namespace detail {
/// @return the name of @p S , for composing Expr type names
constexpr std::string statistics_name(Statistics S) {
  switch (S) {
    case Statistics::FermiDirac:
      return "FermiDirac";
    case Statistics::BoseEinstein:
      return "BoseEinstein";
    case Statistics::Arbitrary:
      return "Arbitrary";
  }
  SEQUANT_UNREACHABLE;
}

/// element access to an Expr @p Derived that is a @p Vector : the mutable
/// accessors invalidate the memoized hash of @p Derived , which must befriend
/// this class
/// @note declares no member types, which would make those of @p Vector
/// ambiguous in @p Derived
template <typename Derived, typename Vector>
class VectorExprAccess {
 public:
  const typename Vector::value_type &operator[](std::size_t i) const {
    return vector()[i];
  }
  typename Vector::value_type &operator[](std::size_t i) {
    return mutable_vector()[i];
  }
  const typename Vector::value_type &at(std::size_t i) const {
    return vector().at(i);
  }
  typename Vector::value_type &at(std::size_t i) {
    return mutable_vector().at(i);
  }
  auto begin() const { return vector().begin(); }
  auto begin() { return mutable_vector().begin(); }
  auto end() const { return vector().end(); }
  auto end() { return mutable_vector().end(); }
  auto rbegin() const { return vector().rbegin(); }
  auto rbegin() { return mutable_vector().rbegin(); }
  auto rend() const { return vector().rend(); }
  auto rend() { return mutable_vector().rend(); }
  void push_back(const typename Vector::value_type &value) {
    mutable_vector().push_back(value);
  }
  void push_back(typename Vector::value_type &&value) {
    mutable_vector().push_back(std::move(value));
  }
  template <typename... Args>
  typename Vector::value_type &emplace_back(Args &&...args) {
    return mutable_vector().emplace_back(std::forward<Args>(args)...);
  }
  void pop_back() { mutable_vector().pop_back(); }
  template <typename... Args>
  auto insert(typename Vector::const_iterator pos, Args &&...args) {
    return mutable_vector().insert(pos, std::forward<Args>(args)...);
  }
  auto insert(typename Vector::const_iterator pos,
              std::initializer_list<typename Vector::value_type> values) {
    return mutable_vector().insert(pos, values);
  }
  auto erase(typename Vector::const_iterator pos) {
    return mutable_vector().erase(pos);
  }
  auto erase(typename Vector::const_iterator first,
             typename Vector::const_iterator last) {
    return mutable_vector().erase(first, last);
  }
  void clear() { mutable_vector().clear(); }
  template <typename... Args>
  void resize(Args &&...args) {
    mutable_vector().resize(std::forward<Args>(args)...);
  }

 private:
  const Vector &vector() const {
    return static_cast<const Vector &>(static_cast<const Derived &>(*this));
  }
  Vector &mutable_vector() {
    auto &derived = static_cast<Derived &>(*this);
    derived.reset_hash_value();
    return static_cast<Vector &>(derived);
  }
};

}  // namespace detail

/// @brief Operator is a sequence of Op objects
///
/// @tparam S specifies the particle statistics
template <Statistics S = Statistics::FermiDirac>
class Operator
    : public container::svector<Op<S>>,
      public Expr,
      public detail::VectorExprAccess<Operator<S>, container::svector<Op<S>>> {
  using access_type =
      detail::VectorExprAccess<Operator<S>, container::svector<Op<S>>>;
  friend access_type;

 public:
  using base_type = container::svector<Op<S>>;
  static constexpr Statistics statistics = S;

  // iterate over this using the base_type
  using iterator = typename base_type::iterator;
  using const_iterator = typename base_type::const_iterator;

  using access_type::at;
  using access_type::begin;
  using access_type::clear;
  using access_type::emplace_back;
  using access_type::end;
  using access_type::erase;
  using access_type::insert;
  using access_type::pop_back;
  using access_type::push_back;
  using access_type::rbegin;
  using access_type::rend;
  using access_type::resize;
  using base_type::cbegin;
  using base_type::cend;
  using base_type::empty;
  using base_type::size;
  using access_type::operator[];

  Operator() = default;
  explicit Operator(std::initializer_list<Op<S>> ops) : base_type(ops) {}
  explicit Operator(base_type &&ops) : base_type(std::move(ops)) {}
  template <typename I>
  Operator(Action action, std::initializer_list<I> indices)
      : base_type(make_ops(action, indices)) {}

  operator base_type &() const & { return *this; }
  operator base_type &&() && { return *this; }

  /// @brief adjoint of an Operator is a reversed string of the adjoints of its
  /// ops
  /// @return +1: an operator string's adjoint carries no sign
  [[nodiscard]] virtual std::int8_t adjoint() override {
    std::reverse(this->begin(), this->end());
    std::for_each(this->begin(), this->end(), [](Op<S> &op) { op.adjoint(); });
    this->reset_hash_value();
    return 1;
  }

  /// @brief K-conjugate of an operator string is the string itself: complex
  /// conjugation acts through the coefficients that multiply it
  /// @return +1
  [[nodiscard]] std::int8_t kconjugate() override { return 1; }

  /// @return the string representation of @c this in LaTeX format
  std::wstring to_latex() const override {
    std::wstring result;
    result = L"{";
    for (const auto &o : *this) result += o.to_latex();
    result += L"}";
    return result;
  }

  static constexpr type_rank_type type_rank =
      S == Statistics::FermiDirac     ? expr_type_rank::foperator
      : S == Statistics::BoseEinstein ? expr_type_rank::boperator
                                      : default_type_rank;
  static constexpr std::string static_type_name(
      std::type_identity<Operator> = {}) {
    return "sequant::Operator<" + detail::statistics_name(S) + ">";
  }

  type_id_type type_id() const override { return get_type_id<Operator>(); };

  ExprPtr clone() const override { return std::make_shared<Operator>(*this); }

 private:
  base_type make_ops(Action action, IndexList indices) {
    base_type result;
    result.reserve(indices.size());
    for (const auto &idx : indices) result.emplace_back(idx, action);
    return result;
  }

  base_type make_ops(Action action, WstrList index_labels) {
    base_type result;
    result.reserve(index_labels.size());
    for (const auto &idx_label : index_labels)
      result.emplace_back(Index{idx_label}, action);
    return result;
  }

  bool static_equal(const Expr &that) const override;

 protected:
  /// orders by the Op objects (lexicographically)
  std::weak_ordering static_lexicographic_compare(
      const Expr &that, const LexicographicCompareOptions &opts) const override;

 private:
  bool is_cnumber() const override { return false; }

  bool commutes_with_atom(const Expr &that) const override {
    bool result = true;
    // does not commute with Operator<S>
    // TODO implement checks of commutativity with Operator<S>
    if (that.is<Operator<S>>()) {
      result = false;
    } else if (that.is<NormalOperator<S>>()) {
      result = that.as<NormalOperator<S>>().commutes_with_atom(*this);
    }
    return result;
  }

  hash_type memoizing_hash() const override {
    auto compute_hash = [this]() {
      using std::begin;
      using std::end;
      const auto &ops = static_cast<const base_type &>(*this);
      auto value = hash::range(begin(ops), end(ops));
      return value;
    };
    if (!hash_value_) {
      hash_value_ = compute_hash();
    } else {
      SEQUANT_ASSERT(*hash_value_ == compute_hash());
    }
    return *hash_value_;
  }
};

template <Statistics S>
inline bool operator==(const Operator<S> &one, const Operator<S> &another) {
  using base_type = container::svector<Op<S>>;
  if (one.size() == another.size()) {
    if (one.empty()) return true;
    // compare hash values first
    if (one.hash_value() ==
        another.hash_value())  // hash values agree -> do full comparison
      return static_cast<const base_type &>(one) ==
             static_cast<const base_type &>(another);
    else
      return false;
  } else
    return false;
}

template <Statistics S>
bool Operator<S>::static_equal(const Expr &that) const {
  const auto &that_cast = static_cast<const Operator &>(that);
  return *this == that_cast;
}

template <Statistics S>
std::weak_ordering Operator<S>::static_lexicographic_compare(
    const Expr &that, const LexicographicCompareOptions &) const {
  const auto &this_ops = static_cast<const base_type &>(*this);
  const auto &that_ops =
      static_cast<const base_type &>(static_cast<const Operator &>(that));
  return std::lexicographical_compare_three_way(
      this_ops.begin(), this_ops.end(), that_ops.begin(), that_ops.end(),
      [](const Op<S> &a, const Op<S> &b) {
        return sequant::lexicographic_compare(a, b);
      });
}

template <Statistics S, typename T>
concept index_or_op_sequence =
    (meta::is_statically_castable_v<meta::range_value_t<T>, Index> ||
     meta::is_statically_castable_v<meta::range_value_t<T>, Op<S>>);

// clang-format off
/// @brief NormalOperator is an Operator normal-ordered with respect to a
/// vacuum.

/// @note Normal ordering means all creators are to the left of all
/// annihilators. It is natural to express at least number-conserving normal
/// operators (i.e. those with equal number of creators and annihilators) as
/// tensors with creators as superscripts and annihilators as subscripts.
/// Operator `cre(p1) cre(p2) ... cre(pN) ann(qN) ... ann(q2) ann(q1)` is
/// represented in tensor notation as \f$ \tensor*{a}{*^{p1\dots}_{q1\dots} *^{pN}_{qN}} \f$ , hence it is
/// natural to specify annihilators in the order of their particle index (i.e.
/// as `q1` `q2`, etc.) which is reverse of the order of their appearance in
/// Operator.
///
/// @note The tensor notation becomes less intuitive for number non-conserving
/// operators, e.g. `cre(p1) cre(p2) ann(q2)` could be represented as \f$ \tensor*{a}{*^{p1}_{q2} *^{p1}_{\textvisiblespace}} \f$ or \f$ \tensor*{a}{*^{p1}_{\textvisiblespace} *^{p1}_{q2}} \f$. To make it explicit that ann(q2) acts on
/// same particle as `cre(p2)` the latter notation is used; similarly, `cre(p1) ann(q1) ann(q2)` is represented as \f$ \tensor*{a}{*^{\textvisiblespace}_{q1} *^{p1}_{q2}} \f$.
///
/// @tparam S specifies the particle statistics
// clang-format on
template <Statistics S>
class NormalOperator : public Operator<S>,
                       public AbstractTensor,
                       public Labeled {
 public:
  static constexpr Statistics statistics = S;
  using base_type = Operator<S>;
  using vector_type = typename Operator<S>::base_type;

  // iterate over this using the base_type
  using iterator = typename Operator<S>::iterator;
  using const_iterator = typename Operator<S>::const_iterator;

  using base_type::at;
  using base_type::begin;
  using base_type::cbegin;
  using base_type::cend;
  using base_type::emplace_back;
  using base_type::empty;
  using base_type::end;
  using base_type::push_back;
  using base_type::size;
  using base_type::operator[];

  /// constructs an identity operator
  NormalOperator(Vacuum v = get_default_context(S).vacuum()) : vacuum_(v) {}

  /// constructs a single-Op operator
  /// \param op an operator
  /// \param v the vacuum state
  NormalOperator(Op<S> op, Vacuum v = get_default_context(S).vacuum())
      : Operator<S>{std::move(op)},
        vacuum_(v),
        ncreators_((*this)[0].action() == Action::Create ? 1 : 0) {}

  /// @tparam IndexOrOpSequence1 type representing a sequence of objects that
  /// can be statically cast into Index or Op<S>
  /// @tparam IndexOrOpSequence2 type representing a sequence of objects that
  /// can be statically cast into Index or Op<S>
  /// @param creators sequence of creator indices or operators (in order of
  /// particle indices)
  /// @param annihilators sequence of annihilator indices or operators (in order
  /// of particle indices).
  /// @param v vacuum state with respect to which the operator is normal-ordered
  template <typename IndexOrOpSequence1, typename IndexOrOpSequence2>
    requires index_or_op_sequence<S, IndexOrOpSequence1> &&
                 index_or_op_sequence<S, IndexOrOpSequence2>
  NormalOperator(const cre<IndexOrOpSequence1> &creators,
                 const ann<IndexOrOpSequence2> &annihilators,
                 Vacuum v = get_default_context(S).vacuum())
      : Operator<S>{}, vacuum_(v), ncreators_(ranges::size(creators)) {
    this->reserve(ranges::size(creators) + ranges::size(annihilators));
    for (const auto &c : creators) {
      SEQUANT_ASSERT((!std::is_same_v<std::remove_cvref_t<IndexOrOpSequence1>,
                                      std::array<meta::castable_to_any, 0>>));
      if constexpr (meta::is_statically_castable_v<
                        meta::range_value_t<IndexOrOpSequence1>, Index>)
        this->emplace_back(c, Action::Create);
      else {
        SEQUANT_ASSERT(c.action() == Action::Create);
        this->emplace_back(c);
      }
    }
    for (const auto &a : annihilators | ranges::views::reverse) {
      SEQUANT_ASSERT((!std::is_same_v<std::remove_cvref_t<IndexOrOpSequence2>,
                                      std::array<meta::castable_to_any, 0>>));
      if constexpr (meta::is_statically_castable_v<
                        meta::range_value_t<IndexOrOpSequence2>, Index>)
        this->emplace_back(a, Action::Annihilate);
      else {
        SEQUANT_ASSERT(a.action() == Action::Annihilate);
        this->emplace_back(a);
      }
    }
  }

  NormalOperator(const NormalOperator &other)
      : Operator<S>(other),
        vacuum_(other.vacuum_),
        ncreators_(other.ncreators_),
        hug_(other.hug_ ? std::make_unique<hug_type>(*other.hug_) : nullptr) {}
  NormalOperator(NormalOperator &&) = default;
  NormalOperator &operator=(NormalOperator &&) = default;
  NormalOperator &operator=(const NormalOperator &other) {
    static_cast<base_type &>(*this) = static_cast<const base_type &>(other);
    vacuum_ = other.vacuum_;
    ncreators_ = other.ncreators_;
    hug_ = other.hug_ ? std::make_unique<hug_type>(*other.hug_) : nullptr;
    return *this;
  }

  /// @return the vacuum state with respect to which the operator is
  /// normal-ordered.
  Vacuum vacuum() const { return vacuum_; }
  /// @return the range of creators, in the order of increasing particle index
  auto creators() const {
    return ranges::views::counted(this->cbegin(), ncreators());
  }
  /// @return the range of annihilators, in the order of increasing particle
  /// index
  auto annihilators() const {
    return ranges::views::counted(this->crbegin(), nannihilators());
  }
  /// @return the number of creators
  auto ncreators() const { return ncreators_; }
  /// @return the number of annihilators
  auto nannihilators() const { return this->size() - ncreators(); }
  /// @return view of creators and annihilators as a single range
  auto creann() const {
    return ranges::views::concat(creators(), annihilators());
  }

  /// @return number of creators/annihilators
  /// @throw Exception if the operator is not particle number conserving
  /// (i.e. if ncreators() != nannihilators() )
  auto rank() const {
    if (ncreators() != nannihilators()) {
      throw Exception("NormalOperator::rank(): ncreators != nannihilators");
    }
    return ncreators();
  }

  /// @return the representation of @c *this as a Hugenholtz vertex
  /// @sa HugenholtzVertex
  const auto &hug() const {
    if (!hug_) {
      hug_ = std::make_unique<hug_type>(
          static_cast<const typename base_type::base_type &>(*this));
    }
    return hug_;
  }

  /// @return all possible values returned by label() for this operator type
  /// @internal labels()[0] is the label used for physical vacuum, and
  /// labels()[1] for independent-particle vacuum
  static const container::svector<std::wstring> &labels();

  std::wstring_view label() const override {
    return vacuum() == Vacuum::Physical ? labels()[0] : labels()[1];
  }

  std::wstring to_latex() const override {
    const auto &ctx = get_default_context();
    const auto bkst = ctx.braket_slot_typesetting();

    std::wstring core_label;
    if (vacuum() == Vacuum::Physical) {
      core_label += Op<S>::core_label();
    } else {
      core_label += L"\\tilde{";
      core_label += Op<S>::core_label();
      core_label += L"}";
    }

    switch (bkst) {
      case BraKetSlotTypesetting::Naive: {
        std::wstring result = L"{";
        result += core_label;
        const auto ncreators = this->ncreators();
        const auto nannihilators = this->nannihilators();
        if (ncreators > 0) {
          result += L"^";
          result += L"{";
          if (ncreators < nannihilators) {  // if have more annihilators than
                                            // creators pad on
            // the left with square underbrackets, i.e. ⎵
            const auto iend = nannihilators - ncreators;
            if (iend > 0) result += L"\\textvisiblespace";
            for (size_t i = 1; i != iend; ++i) {
              result += L"\\,\\textvisiblespace";
            }
            result += L"\\,";
          }
          for (const auto &o : creators())
            result += to_latex_in_slot(o.index(), o.variance());
          result += L"}";
        }
        if (nannihilators > 0) {
          result += L"_";
          result += L"{";
          if (ncreators > nannihilators) {  // if have more creators than
                                            // annihilators pad on
            // the left with square underbrackets, i.e. ⎵
            const auto iend = ncreators - nannihilators;
            if (iend > 0) result += L"\\textvisiblespace";
            for (size_t i = 1; i != iend; ++i) {
              result += L"\\,\\textvisiblespace";
            }
            result += L"\\,";
          }
          for (const auto &o : annihilators())
            result += to_latex_in_slot(o.index(), o.variance());
          result += L"}";
        }
        result += L"}";
        return result;
      }

      case BraKetSlotTypesetting::TensorPackage: {
        return to_latex_tensor(core_label, this->_bra(), this->_ket(),
                               this->_aux(), /* left_align = */ false,
                               this->_slot_variances());
      }
    }

    SEQUANT_UNREACHABLE;
  }

  /// overload base_type::erase
  iterator erase(const_iterator it) {
    if (it->action() == Action::Create) --ncreators_;
    if (hug_) hug_->erase(it - begin(), *it);
    this->reset_hash_value();
    return Operator<S>::erase(it);
  }

  /// overload base_type::insert
  template <typename T>
  iterator insert(const_iterator it, T &&value) {
    if (value.action() == Action::Create) ++ncreators_;
    auto result = Operator<S>::insert(it, std::forward<T>(value));
    if (hug_) hug_->insert(result - begin(), *result);
    this->reset_hash_value();
    return result;
  }

  static constexpr Expr::type_rank_type type_rank =
      S == Statistics::FermiDirac     ? expr_type_rank::fnoperator
      : S == Statistics::BoseEinstein ? expr_type_rank::bnoperator
                                      : Expr::default_type_rank;
  static constexpr std::string static_type_name(
      std::type_identity<NormalOperator> = {}) {
    return "sequant::NormalOperator<" + detail::statistics_name(S) + ">";
  }

  Expr::type_id_type type_id() const override {
    return Expr::get_type_id<NormalOperator>();
  };

  ExprPtr clone() const override {
    return std::make_shared<NormalOperator>(*this);
  }

  [[nodiscard]] virtual std::int8_t adjoint() override {
    // same as base adjoint(), but updates extra state
    [[maybe_unused]] const auto sign = Operator<S>::adjoint();
    SEQUANT_ASSERT(sign == 1);
    hug_.reset();
    ncreators_ = nannihilators();
    return 1;
  }

  /// @brief K-conjugate of an operator string is the string itself
  /// @return +1
  [[nodiscard]] std::int8_t kconjugate() override { return 1; }

  /// Replaces indices using the index map
  /// @param index_map maps Index to Index
  /// @return true if one or more indices changed
  template <template <typename, typename, typename... Args> class Map,
            typename... Args>
  bool transform_indices(const Map<Index, Index, Args...> &index_map) {
    bool mutated = false;
    // iterated as the vector: the mutable begin()/end() would reset the hash
    // even if no index changes
    ranges::for_each(static_cast<vector_type &>(*this), [&](auto &&op) {
      if (op.index().transform(index_map)) mutated = true;
    });
    if (mutated) this->reset_hash_value();
    return mutated;
  }

 private:
  Vacuum vacuum_;
  std::size_t ncreators_ = 0;
  using hug_type = HugenholtzVertex<Op<S>, typename Op<S>::TypeEquality>;
  mutable std::unique_ptr<hug_type> hug_;  // only created if needed

  bool static_equal(const Expr &that) const override;

  bool static_less_than(const Expr &that) const override {
    auto range_hash = [](const auto &sized_range) {
      using ranges::begin;
      using ranges::size;
      auto b = begin(sized_range);
      auto e = b + size(sized_range);
      auto val = hash::range(b, e);
      return val;
    };
    auto range_compare = [](const auto &sized_range1,
                            const auto &sized_range2) {
      using ranges::begin;
      using ranges::size;
      auto b1 = begin(sized_range1);
      auto e1 = b1 + size(sized_range1);
      auto b2 = begin(sized_range2);
      auto e2 = b2 + size(sized_range2);
      auto val = std::lexicographical_compare(b1, e1, b2, e2);
      return val;
    };

    const auto &that_cast = static_cast<const NormalOperator<S> &>(that);
    if (this == &that) return false;
    if (this->ncreators() == that_cast.ncreators()) {
      if (this->nannihilators() == that_cast.nannihilators()) {
        // unlike Tensor comparison, we don't memoize hashes of creators and
        // annihilators separately
        auto cre_hash = range_hash(this->creators());
        auto that_cre_hash = range_hash(that_cast.creators());
        if (cre_hash == that_cre_hash) {
          auto ann_hash = range_hash(this->annihilators());
          auto that_ann_hash = range_hash(that_cast.annihilators());
          if (ann_hash == that_ann_hash)
            return false;
          else {
            return range_compare(this->annihilators(),
                                 that_cast.annihilators());
          }
        } else {
          return range_compare(this->creators(), that_cast.creators());
        }
      } else {
        return this->nannihilators() < that_cast.nannihilators();
      }
    } else {
      return this->ncreators() < that_cast.ncreators();
    }
  }

  /// orders by label (see LexicographicCompareOptions::cardinal_tensor_labels
  /// ), then by the numbers of creators and annihilators, then by the Op
  /// objects (lexicographically), then by vacuum
  std::weak_ordering static_lexicographic_compare(
      const Expr &that,
      const LexicographicCompareOptions &opts) const override {
    const auto &that_cast = static_cast<const NormalOperator<S> &>(that);
    if (auto cmp = detail::lexicographic_compare_tensor_labels(
            this->label(), that_cast.label(), opts);
        cmp != 0)
      return cmp;
    if (auto cmp = this->ncreators() <=> that_cast.ncreators(); cmp != 0)
      return cmp;
    if (auto cmp = this->nannihilators() <=> that_cast.nannihilators();
        cmp != 0)
      return cmp;
    if (auto cmp = Operator<S>::static_lexicographic_compare(that, opts);
        cmp != 0)
      return cmp;
    return this->vacuum() <=> that_cast.vacuum();
  }

  template <Statistics>
  friend class Operator;
  bool commutes_with_atom(const Expr &that) const override {
    const auto &ibr = get_default_context(S).index_basis_registry();

    bool result = true;
    /// does not commute with Operator<S>
    /// TODO implement checks of commutativity with Operator<S>
    if (that.is<Operator<S>>()) {
      result = false;
    } else if (that.is<NormalOperator<S>>()) {
      const auto &op_that = that.as<NormalOperator<S>>();
      if (vacuum() ==
          op_that.vacuum()) {  // can only check commutativity for same vacua
        // the two products differ by the contractions of either order
        for (auto &&op_l : *this) {
          for (auto &&op_r : op_that) {
            if (sequant::can_contract(op_l, op_r, vacuum_, ibr) ||
                sequant::can_contract(op_r, op_l, vacuum_, ibr)) {
              return false;
            }
          }
        }
        // without a contractible pair two fermionic operators of odd rank
        // anticommute
        if constexpr (S == Statistics::FermiDirac)
          result = (this->ncreators() + this->nannihilators()) % 2 == 0 ||
                   (op_that.ncreators() + op_that.nannihilators()) % 2 == 0;
      } else {  // NormalOperators for different vacua do not commute
        result = false;
      }
    }
    return result;
  }

  // these implement the AbstractTensor interface
  NormalOperator *_clone() const override final {
    return new NormalOperator(*this);
  }
  std::shared_ptr<AbstractTensor> _clone_shared() const override final {
    return std::make_shared<NormalOperator>(*this);
  }

  AbstractTensor::const_any_view_randsz _bra() const override final {
    return annihilators() |
           ranges::views::transform(
               [](auto &&op) -> const Index & { return op.index(); });
  }
  AbstractTensor::const_any_view_randsz _ket() const override final {
    return creators() |
           ranges::views::transform(
               [](auto &&op) -> const Index & { return op.index(); });
  }
  // empty, but not a default-constructed any_view: range-v3's end() of one
  // dereferences a null pointer
  AbstractTensor::const_any_view_randsz _aux() const override final {
    return ranges::counted_view<const Index *>(nullptr, 0);
  }
  AbstractTensor::const_any_view_rand _braket() const override final {
    return ranges::views::concat(annihilators(), creators()) |
           ranges::views::transform(
               [](auto &&op) -> const Index & { return op.index(); });
  }
  AbstractTensor::const_any_view_rand _braketaux() const override final {
    return _braket();
  }
  AbstractTensor::const_any_slot_view_randsz _slots() const override final {
    const std::size_t nbra = nannihilators();
    // counts in 32 bits for the reason given in detail::index_slots
    return ranges::views::iota(std::uint32_t{0},
                               static_cast<std::uint32_t>(this->size())) |
           ranges::views::transform([this, nbra](std::size_t i) {
             return i < nbra
                        ? IndexSlot(annihilators()[i].index(), SlotType::Bra, i,
                                    annihilators()[i].variance())
                        : IndexSlot(creators()[i - nbra].index(), SlotType::Ket,
                                    i - nbra, creators()[i - nbra].variance());
           });
  }
  SlotVariances _slot_variances() const override final {
    SlotVariances result;
    auto set = [](SlotVarianceList &list, const auto &ops) {
      std::size_t slot = 0;
      for (const auto &op : ops) {
        if (op.variance() != SlotVariance::Unspecified)
          list.set(slot, op.variance());
        ++slot;
      }
    };
    set(result.bra, annihilators());
    set(result.ket, creators());
    return result;
  }
  std::size_t _bra_rank() const override final { return nannihilators(); }
  std::size_t _bra_net_rank() const override final {
    // there are no null slots in NormalOperator
    return _bra_rank();
  }
  std::size_t _ket_rank() const override final { return ncreators(); }
  std::size_t _ket_net_rank() const override final {
    // there are no null slots in NormalOperator
    return _ket_rank();
  }
  std::size_t _aux_rank() const override final { return 0; }
  Symmetry _symmetry() const override final {
    return (S == Statistics::FermiDirac
                ? (get_default_context(S).spbasis() == SPBasis::Spinor
                       ? Symmetry::Antisymm
                       : Symmetry::Nonsymm)
                : (Symmetry::Symm));
  }
  // The adjoint of a normal-ordered product swaps its creators and
  // annihilators, so it is self-adjoint (Hermitian) only if it is provably so
  // at the *index* level: its annihilator and creator index bundles coincide as
  // multisets (so the bra<->ket swap maps it to itself). Matching index spaces
  // is not enough -- e.g. a^+_p a_q (p != q) has adjoint a^+_q a_p, a distinct
  // operator, so it must stay nonsymmetric. Hermiticity is the field-agnostic
  // source of truth; braket_symmetry is derived from it against the ambient
  // Field (Hermitian -> Symm real / Conjugate complex).
  Hermiticity _hermiticity() const override final {
    if (this->_bra_rank() != this->_ket_rank())
      return Hermiticity::NonHermitian;
    // Sort borrowed indices to compare multisets without copying protoindices;
    // the operator owns the indices throughout this comparison.
    // an index is in a slot of a variance, which the adjoint keeps
    auto sorted_ops = [](auto &&ops) {
      static_assert(
          std::is_lvalue_reference_v<
              ranges::range_reference_t<std::remove_cvref_t<decltype(ops)>>>,
          "the view must yield the operator's own ops, not copies");
      container::svector<const Op<S> *> result;
      for (const Op<S> &op : ops) result.push_back(&op);
      ranges::sort(result, [](const Op<S> *a, const Op<S> *b) {
        if (a->index() == b->index()) return a->variance() < b->variance();
        return a->index() < b->index();
      });
      return result;
    };
    return ranges::equal(sorted_ops(this->annihilators()),
                         sorted_ops(this->creators()),
                         [](const Op<S> *a, const Op<S> *b) {
                           return a->index() == b->index() &&
                                  a->variance() == b->variance();
                         })
               ? Hermiticity::Hermitian
               : Hermiticity::NonHermitian;
  }
  BraKetSymmetry _braket_symmetry() const override final {
    return to_braket_symmetry(_hermiticity(), this->_base_field());
  }
  ColumnSymmetry _column_symmetry() const override final {
    return ColumnSymmetry::Symm;
  }
  /// exchanges the creator and annihilator bundles: the annihilators' indices
  /// become the creators' (in particle order) and vice versa. For an operator
  /// string that is the adjoint's rearrangement, which carries no sign, so
  /// the exchange is a symmetry exactly when the operator is Hermitian
  /// (equal creator and annihilator index multisets), the only case a
  /// braket-foldable operator presents; a permutation the exchange induces
  /// inside a bundle is the caller's to sign, as for a Tensor.
  void _swap_bra_ket() override final {
    [[maybe_unused]] const auto sign = this->adjoint();
    SEQUANT_ASSERT(sign == 1);
  }
  std::size_t _color() const override final {
    return S == Statistics::FermiDirac ? 1 : 2;
  }
  bool _is_cnumber() const override final { return false; }
  std::wstring_view _label() const override final { return label(); }
  std::wstring _to_latex() const override final { return to_latex(); }
  std::size_t _hash_value() const override final { return this->hash_value(); }
  bool _transform_indices(
      const container::map<Index, Index> &index_map) override final {
    return transform_indices(index_map);
  }
  bool operator<(const AbstractTensor &other) const override final {
    auto *other_nop = dynamic_cast<const NormalOperator<S> *>(&other);
    if (other_nop) {
      const Expr *other_expr = static_cast<const Expr *>(other_nop);
      return this->static_less_than(*other_expr);
    } else
      return false;  // TODO do we compare typeid? labels? probably the latter
  }

  AbstractTensor::any_view_randsz _bra_mutable() override final {
    this->reset_hash_value();
    return ranges::views::counted(this->rbegin(), nannihilators()) |
           ranges::views::transform(
               [](auto &&op) -> Index & { return op.index(); });
  }
  AbstractTensor::any_view_randsz _ket_mutable() override final {
    this->reset_hash_value();
    return ranges::views::counted(this->begin(), ncreators()) |
           ranges::views::transform(
               [](auto &&op) -> Index & { return op.index(); });
  }
  AbstractTensor::any_view_randsz _aux_mutable() override final {
    return ranges::counted_view<Index *>(nullptr, 0);
  }

  // a permutation of slots moves each Op whole, i.e. its variance with its
  // index
  void _permute_bra(std::span<const std::size_t> perm) override final {
    const auto variances = variances_of(annihilators());
    AbstractTensor::_permute_bra(perm);
    permute_variances(ranges::views::counted(this->rbegin(), nannihilators()),
                      variances, perm);
  }
  void _permute_ket(std::span<const std::size_t> perm) override final {
    const auto variances = variances_of(creators());
    AbstractTensor::_permute_ket(perm);
    permute_variances(ranges::views::counted(this->begin(), ncreators()),
                      variances, perm);
  }
  void _permute_columns(std::span<std::size_t> perm) override final {
    const auto bra_variances = variances_of(annihilators());
    const auto ket_variances = variances_of(creators());
    // this makes perm the permutation that was applied
    AbstractTensor::_permute_columns(perm);
    permute_variances(ranges::views::counted(this->rbegin(), nannihilators()),
                      bra_variances, perm.first(nannihilators()));
    permute_variances(ranges::views::counted(this->begin(), ncreators()),
                      ket_variances, perm.first(ncreators()));
  }

  template <typename Ops>
  static container::svector<SlotVariance> variances_of(Ops &&ops) {
    container::svector<SlotVariance> result;
    for (const auto &op : ops) result.push_back(op.variance());
    return result;
  }

  /// gives the Op in slot `i` of @p ops the variance `from[perm[i]]`
  template <typename Ops>
  static void permute_variances(Ops &&ops,
                                const container::svector<SlotVariance> &from,
                                std::span<const std::size_t> perm) {
    SEQUANT_ASSERT(from.size() == perm.size());
    for (std::size_t i = 0; i != perm.size(); ++i)
      ops[i].set_variance(from[perm[i]]);
  }

  void _permute_aux(std::span<const std::size_t> perm) override final {
    if (perm.size() != 0)
      throw Exception(
          "NormalOperator::_permute_aux(p): there are no aux indices, p must "
          "be null");
  }
};

template <>
const container::svector<std::wstring> &
NormalOperator<Statistics::BoseEinstein>::labels();
template <>
const container::svector<std::wstring> &
NormalOperator<Statistics::FermiDirac>::labels();

static_assert(
    is_tensor<NormalOperator<Statistics::FermiDirac>>,
    "The NormalOperator<Statistics::FermiDirac> class does not fulfill the "
    "requirements of the Tensor interface");
static_assert(
    is_tensor<NormalOperator<Statistics::BoseEinstein>>,
    "The NormalOperator<Statistics::BoseEinstein> class does not fulfill the "
    "requirements of the Tensor interface");

template <Statistics S>
bool operator==(const NormalOperator<S> &op1, const NormalOperator<S> &op2) {
  using base_type = Operator<S>;
  if (op1.vacuum() == op2.vacuum() && op1.ncreators() == op2.ncreators()) {
    return static_cast<const base_type &>(op1) ==
           static_cast<const base_type &>(op2);
  } else
    return false;
}

template <Statistics S>
bool NormalOperator<S>::static_equal(const Expr &that) const {
  const auto &that_cast = static_cast<const NormalOperator &>(that);
  return *this == that_cast;
}

/// @brief NormalOperatorSequence is a sequence NormalOperator objects, all
/// ordered with respect to same vacuum
///
/// @tparam S specifies the particle statistics
template <Statistics S = Statistics::FermiDirac>
class NormalOperatorSequence
    : public container::svector<NormalOperator<S>>,
      public Expr,
      public detail::VectorExprAccess<NormalOperatorSequence<S>,
                                      container::svector<NormalOperator<S>>> {
  using access_type =
      detail::VectorExprAccess<NormalOperatorSequence<S>,
                               container::svector<NormalOperator<S>>>;
  friend access_type;

 public:
  using base_type = container::svector<NormalOperator<S>>;
  static constexpr Statistics statistics = S;

  using access_type::at;
  using access_type::begin;
  using access_type::clear;
  using access_type::end;
  using access_type::erase;
  using access_type::insert;
  using access_type::pop_back;
  using access_type::rbegin;
  using access_type::rend;
  using access_type::resize;
  using base_type::cbegin;
  using base_type::cend;
  using base_type::empty;
  using base_type::size;
  using access_type::operator[];

  /// constructs an empty sequence
  NormalOperatorSequence() { check_vacuum(); }

  /// constructs from a parameter pack
  template <typename... NOps,
            typename = std::enable_if_t<
                (std::is_convertible_v<NOps, NormalOperator<S>> && ...)>>
  NormalOperatorSequence(NOps &&...operators)
      : base_type({std::forward<NOps>(operators)...}) {
    check_vacuum();
  }

  /// constructs from an initializer list of normal operators
  NormalOperatorSequence(std::initializer_list<NormalOperator<S>> operators)
      : base_type(operators) {
    check_vacuum();
  }

  /// constructs from an initializer list of Ops
  NormalOperatorSequence(std::initializer_list<Op<S>> operators)
      : base_type(operators.begin(), operators.end()) {
    check_vacuum();
  }

  Vacuum vacuum() const { return vacuum_; }

  /// appends @p nop; an empty sequence adopts its vacuum
  /// @throw Exception if @p nop does not use the vacuum of the operators of
  ///        this
  void push_back(const NormalOperator<S> &nop) {
    adopt_vacuum(nop);
    access_type::push_back(nop);
  }
  void push_back(NormalOperator<S> &&nop) {
    adopt_vacuum(nop);
    access_type::push_back(std::move(nop));
  }
  /// constructs a NormalOperator from @p args and push_back's it
  template <typename... Args>
  NormalOperator<S> &emplace_back(Args &&...args) {
    push_back(NormalOperator<S>(std::forward<Args>(args)...));
    return base_type::back();
  }

  operator const base_type &() const & { return *this; }
  operator base_type &&() && { return *this; }

  /// @return the total number of `Op<S>` objects in this
  /// @warning not to be confused with `NormalOperatorSequence<S>::size()` that
  /// returns the number of `NormalOperator<S>` objects
  auto opsize() const {
    size_t opsz = 0;
    for (auto &&nop : *this) {
      opsz += nop.size();
    }
    return opsz;
  }

  /// @brief adjoint of a NormalOperatorSequence is a reversed sequence of
  /// adjoints
  /// @return +1: an operator string's adjoint carries no sign
  [[nodiscard]] virtual std::int8_t adjoint() override {
    std::reverse(this->begin(), this->end());
    std::for_each(this->begin(), this->end(), [](NormalOperator<S> &op) {
      [[maybe_unused]] const auto sign = op.adjoint();
      SEQUANT_ASSERT(sign == 1);
    });
    reset_hash_value();
    return 1;
  }

  /// @brief K-conjugate of an operator string is the string itself
  /// @return +1
  [[nodiscard]] std::int8_t kconjugate() override { return 1; }

  std::wstring to_latex() const override {
    std::wstring result;
    result = L"{";
    for (const auto &op : *this) result += op.to_latex();
    result += L"}";
    return result;
  }

  static constexpr Expr::type_rank_type type_rank = Expr::default_type_rank;
  static constexpr std::string static_type_name(
      std::type_identity<NormalOperatorSequence> = {}) {
    return "sequant::NormalOperatorSequence<" + detail::statistics_name(S) +
           ">";
  }

  Expr::type_id_type type_id() const override {
    return Expr::get_type_id<NormalOperatorSequence>();
  };

  ExprPtr clone() const override { return ex<NormalOperatorSequence>(*this); }

  friend bool operator==(const NormalOperatorSequence &nopseq1,
                         const NormalOperatorSequence &nopseq2) {
    return nopseq1.vacuum() == nopseq2.vacuum() &&
           static_cast<const base_type &>(nopseq1) ==
               static_cast<const base_type &>(nopseq2);
  }

 private:
  Vacuum vacuum_ = Vacuum::Physical;
  /// ensures that all operators use same vacuum, and sets vacuum_
  /// @note an empty sequence takes the default context's vacuum, its only
  ///       distinguishing state (@sa operator==), so every constructor must
  ///       call this
  void check_vacuum() {
    const bool all_same_vaccum =
        std::ranges::adjacent_find(*this, std::ranges::not_equal_to{},
                                   [](const NormalOperator<S> &op) {
                                     return op.vacuum();
                                   }) == this->end();

    if (!all_same_vaccum) throw mixed_vacua();

    vacuum_ =
        size() > 0 ? this->cbegin()->vacuum() : get_default_context(S).vacuum();
  }

  /// sets vacuum_ to that of @p nop if empty, else checks that they match
  void adopt_vacuum(const NormalOperator<S> &nop) {
    if (empty())
      vacuum_ = nop.vacuum();
    else if (nop.vacuum() != vacuum_)
      throw mixed_vacua();
  }

  static Exception mixed_vacua() {
    return Exception(
        "NormalOperatorSequence expects all constituent "
        "NormalOperator objects to use same vacuum");
  }

  bool static_equal(const Expr &that) const override {
    const auto &that_cast = static_cast<const NormalOperatorSequence &>(that);
    return *this == that_cast;
  }

  /// orders by vacuum, then by the NormalOperator objects (lexicographically)
  std::weak_ordering static_lexicographic_compare(
      const Expr &that,
      const LexicographicCompareOptions &opts) const override {
    const auto &that_cast = static_cast<const NormalOperatorSequence &>(that);
    if (auto cmp = this->vacuum() <=> that_cast.vacuum(); cmp != 0) return cmp;
    const auto &this_nops = static_cast<const base_type &>(*this);
    const auto &that_nops = static_cast<const base_type &>(that_cast);
    return std::lexicographical_compare_three_way(
        this_nops.begin(), this_nops.end(), that_nops.begin(), that_nops.end(),
        [&opts](const NormalOperator<S> &a, const NormalOperator<S> &b) {
          return a.lexicographic_compare(b, opts);
        });
  }
};

using BOperator = Operator<Statistics::BoseEinstein>;
using BNOperator = NormalOperator<Statistics::BoseEinstein>;
using BNOperatorSeq = NormalOperatorSequence<Statistics::BoseEinstein>;
using FOperator = Operator<Statistics::FermiDirac>;
using FNOperator = NormalOperator<Statistics::FermiDirac>;
using FNOperatorSeq = NormalOperatorSequence<Statistics::FermiDirac>;

template <typename... Attr>
inline ExprPtr bcrex(Index i, Attr &&...attr) {
  return ex<BNOperator>(cre({bcre(i, std::forward<Attr>(attr)...)}), ann());
}
template <typename... Attr>
inline ExprPtr bannx(Index i, Attr &&...attr) {
  return ex<BNOperator>(cre({}), ann({bann(i, std::forward<Attr>(attr)...)}));
}
template <typename... Attr>
inline ExprPtr fcrex(Index i, Attr &&...attr) {
  return ex<FNOperator>(cre({fcre(i, std::forward<Attr>(attr)...)}), ann());
}
template <typename... Attr>
inline ExprPtr fannx(Index i, Attr &&...attr) {
  return ex<FNOperator>(cre(), ann({fann(i, std::forward<Attr>(attr)...)}));
}

/// converts NormalOperatorSequence to NormalOperator
/// @tparam S Statistics
/// @param[in] opseq a `NormalOperatorSequence<S>` object
/// @param[in] target_partner_indices ptr to sequence of Index pairs whose
/// `Op<S>` will act on same particle, if possible; if null, will not be used
/// @return @c {phase,normal_operator} , where @c phase is +1 or -1, and @c
/// normal_operator is a `NormalOperator<S>` object
/// @note will try to ensure that `Op<S>` objects for each there is a pairs of
/// Indices in @p target_index_columns will act on the same particle in the
/// result
template <Statistics S = Statistics::FermiDirac>
std::tuple<int, std::shared_ptr<NormalOperator<S>>> normalize(
    const NormalOperatorSequence<S> &opseq,
    const container::svector<std::pair<Index, Index>> &target_partner_indices =
        {}) {
  int phase = 1;
  container::svector<Op<S>> creators, annihilators;

  using opseq_view_type = flattened_rangenest<const NormalOperatorSequence<S>>;
  auto opseq_view = opseq_view_type(&opseq);
  using std::begin;
  using std::end;

  auto opseq_view_iter = begin(opseq_view);
  auto opseq_view_end = end(opseq_view);
  std::size_t pos = 0;
  const auto nops = opseq.opsize();  // # of Op<S>
  const auto nnops = opseq.size();   // # of NormalOperator<S>
  SEQUANT_ASSERT(nnops > 0);
  auto vacuum = opseq.vacuum();
  container::svector<container::svector<Op<S>>> annihilator_groups(nnops);
  while (opseq_view_iter != opseq_view_end) {
    // creators: since they go left, concat them to preserve the order of
    // NormalOperators and creators within Operators ...
    if (is_creator(*opseq_view_iter)) {
      creators.push_back(*opseq_view_iter);
    }  // annihilators: rev-concat the groups corresponding to NormalOperators
       // to obtain the desired order of normalized NormalOperators, but within
       // each group simply concat to preserve the original order
    else {
      SEQUANT_ASSERT(is_annihilator(*opseq_view_iter));

      // distance from the given Op to the end of NOpSeq (to rev-concat NOps we
      // are pushing to the first available group ... since we are using vector
      // we are filling Op groups from the back, but this does not create any
      // extra phase)
      const auto distance_to_end = nops - pos - 1;
      const auto op_group =
          nnops - ranges::get_cursor(opseq_view_iter).range_ordinal() -
          1;  // group idx = reverse of the NOp index within NopSeq
      SEQUANT_ASSERT(op_group < nnops);
      const auto total_distance =
          distance_to_end + annihilator_groups[op_group]
                                .size();  // we are fwd-concating Ops within
                                          // groups, hence extra phase
      annihilator_groups[op_group].push_back(*opseq_view_iter);
      if (S == Statistics::FermiDirac && total_distance % 2 == 1) {
        phase *= -1;
      }
    }
    ++pos;
    ++opseq_view_iter;
  }

  // convert annihilator_groups to annihilators
  // N.B. the NormalOperator ctor expects annihilators in reverse order!
  ranges::for_each(annihilator_groups | ranges::views::reverse,
                   [&annihilators](const auto &agrp) {
                     ranges::for_each(agrp | ranges::views::reverse,
                                      [&annihilators](const auto &op) {
                                        annihilators.push_back(op);
                                      });
                   });

  // if particle_ops given, reorder to preserve the "original" pairs of Op<S>,
  // if possible. Max number of such pairs (annihilator/creator columns,
  // in tensor notation) = min(#cre,#ann)
  if (!target_partner_indices.empty()) {
    const auto ncre = ranges::size(creators);
    const auto nann = ranges::size(annihilators);
    const auto rank = std::min(ncre, nann);

    // for every creator/annihilator, in reverse/forward order, if it is in
    // target_index_columns, locate matching annihilator/creator, if any, and
    // place in the
    if (ncre == rank) {
      const auto nann_extra = nann - rank;
      for (std::int64_t p = rank - 1; p >= 0;
           --p) {  // "reverse" particle index
        const auto &cre_op = *(creators.begin() + p);
        auto cre_it_in_index_cols = ranges::find_if(
            target_partner_indices, [&cre_op](const auto &idx_pair) {
              return idx_pair.first == cre_op.index();
            });
        if (cre_it_in_index_cols != target_partner_indices.end()) {
          const auto &ann_idx = cre_it_in_index_cols->second;
          auto source_ann_it = ranges::find_if(
              annihilators,
              [&ann_idx](const auto &v) { return v.index() == ann_idx; });
          if (source_ann_it != annihilators.end()) {
            SEQUANT_ASSERT(p + nann_extra < annihilators.size());
            const auto target_ann_it = annihilators.begin() + p + nann_extra;
            if (target_ann_it != source_ann_it) {
              if (S == Statistics::FermiDirac) phase *= -1.;  // 1 swap
              std::swap(*source_ann_it, *target_ann_it);
            }
          }
        }
      }
    }       // ncre == rank
    else {  // nann == rank
      SEQUANT_ASSERT(nann == rank);
      const auto ncre_extra = ncre - rank;
      for (std::int64_t p = rank - 1; p >= 0;
           --p) {  // "reverse" particle index
        const auto &ann_op = *(annihilators.begin() + p);
        auto ann_it_in_index_cols = ranges::find_if(
            target_partner_indices, [&ann_op](const auto &idx_pair) {
              return idx_pair.second == ann_op.index();
            });
        if (ann_it_in_index_cols != target_partner_indices.end()) {
          const auto &cre_idx = ann_it_in_index_cols->first;
          auto source_cre_it = ranges::find_if(
              creators,
              [&cre_idx](const auto &v) { return v.index() == cre_idx; });
          if (source_cre_it != creators.end()) {
            SEQUANT_ASSERT(p + ncre_extra < creators.size());
            const auto target_cre_it = creators.begin() + p + ncre_extra;
            if (source_cre_it != target_cre_it) {
              if (S == Statistics::FermiDirac) phase *= -1.;  // 1 swap
              std::swap(*source_cre_it, *target_cre_it);
            }
          }
        }
      }
    }  // nann == rank
  }

  return std::make_tuple(phase, std::make_shared<NormalOperator<S>>(
                                    cre(std::move(creators)),
                                    ann(std::move(annihilators)), vacuum));
}

/// @return the adjoint of @p t, as a @c T
/// @throw Exception if the adjoint of @p t is minus a @c T (an anti-Hermitian
///        Tensor), which a @c T cannot hold; sequant::adjoint(const ExprPtr&)
///        returns such an adjoint with its sign as a scalar factor
template <typename T>
std::decay_t<T> adjoint(
    T &&t, std::void_t<decltype(std::declval<T &>().adjoint())> * = nullptr) {
  std::decay_t<T> result(std::forward<T>(t));
  if constexpr (std::is_void_v<decltype(result.adjoint())>) {
    result.adjoint();  // an Op: no sign to account for
  } else {
    if (result.adjoint() != 1)
      throw Exception(
          "sequant::adjoint(T): the adjoint carries a sign that a T cannot "
          "hold; use sequant::adjoint(const ExprPtr&)");
  }
  return result;
}

}  // namespace sequant

#endif  // SEQUANT_CORE_OP_H
