//
// Created by Eduard Valeyev on 2019-03-24.
//

#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/expressions/constant.hpp>
#include <SeQuant/core/expressions/tensor.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/meta.hpp>
#include <SeQuant/core/tensor_canonicalizer.hpp>
#include <SeQuant/core/utility/exception.hpp>

#include <algorithm>
#include <compare>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <type_traits>
#include <typeinfo>
#include <utility>
#include <vector>

#include <range/v3/algorithm/for_each.hpp>
#include <range/v3/algorithm/lexicographical_compare.hpp>
#include <range/v3/algorithm/sort.hpp>
#include <range/v3/functional/identity.hpp>
#include <range/v3/range/access.hpp>

namespace sequant {

template <typename T>
using get_support = decltype(std::get<0>(std::declval<T>()));

template <typename T>
constexpr bool is_tuple_like_v = meta::is_detected_v<get_support, T>;

/// orders indices (or bra/ket pairs of indices) by their spaces, then puts
/// external indices before internal ones
struct TensorBlockIndexComparer {
  TensorBlockIndexComparer() = default;

  /// @param externals the external indices (only those of the tensor being
  /// canonicalized are needed)
  explicit TensorBlockIndexComparer(container::set<Index> externals)
      : externals_(std::move(externals)) {}

  template <typename T>
  bool operator()(const T& lhs, const T& rhs) const {
    return compare<T>(lhs, rhs) < 0;
  }

  template <typename T>
  int compare(const T& lhs, const T& rhs) const {
    if constexpr (is_tuple_like_v<T>) {
      static_assert(
          std::tuple_size_v<T> == 2,
          "TensorBlockIndexComparer can only deal with tuple-like objects "
          "of size 2");
      const auto& lhs_first = std::get<0>(lhs);
      const auto& lhs_second = std::get<1>(lhs);
      const auto& rhs_first = std::get<0>(rhs);
      const auto& rhs_second = std::get<1>(rhs);

      static_assert(std::is_same_v<std::decay_t<decltype(lhs_first)>, Index>,
                    "TensorBlockIndexComparer can only work with indices");
      static_assert(std::is_same_v<std::decay_t<decltype(lhs_second)>, Index>,
                    "TensorBlockIndexComparer can only work with indices");
      static_assert(std::is_same_v<std::decay_t<decltype(rhs_first)>, Index>,
                    "TensorBlockIndexComparer can only work with indices");
      static_assert(std::is_same_v<std::decay_t<decltype(rhs_second)>, Index>,
                    "TensorBlockIndexComparer can only work with indices");

      // First compare only index spaces of equivalent pairs
      int res = compare_spaces(lhs_first, rhs_first);
      if (res != 0) {
        return res;
      }

      res = compare_spaces(lhs_second, rhs_second);
      if (res != 0) {
        return res;
      }

      // Then consider externality of equivalent pairs
      res = compare_externality(lhs_first, rhs_first);
      if (res != 0) {
        return res;
      }

      res = compare_externality(lhs_second, rhs_second);
      return res;
    } else {
      static_assert(std::is_same_v<std::decay_t<T>, Index>,
                    "TensorBlockIndexComparer can only work with indices");

      int res = compare_spaces(lhs, rhs);
      if (res != 0) {
        return res;
      }

      res = compare_externality(lhs, rhs);
      return res;
    }
  }

  int compare_spaces(const Index& lhs, const Index& rhs) const {
    if (lhs.basis() != rhs.basis()) {
      return lhs.basis() < rhs.basis() ? -1 : 1;
    }

    if (lhs.has_proto_indices() != rhs.has_proto_indices()) {
      return lhs.has_proto_indices() ? -1 : 1;
    }

    if (lhs.proto_indices().size() != rhs.proto_indices().size()) {
      return lhs.proto_indices().size() < rhs.proto_indices().size() ? -1 : 1;
    }

    for (std::size_t i = 0; i < lhs.proto_indices().size(); ++i) {
      const auto& lhs_proto = lhs.proto_indices()[i];
      const auto& rhs_proto = rhs.proto_indices()[i];

      int res = compare_spaces(lhs_proto, rhs_proto);
      if (res != 0) {
        return res;
      }
    }

    // Index spaces are equal
    return 0;
  }

  /// external indices come before internal ones
  int compare_externality(const Index& lhs, const Index& rhs) const {
    if (externals_.empty()) return 0;

    const bool lhs_is_ext = externals_.find(lhs) != externals_.end();
    const bool rhs_is_ext = externals_.find(rhs) != externals_.end();

    if (lhs_is_ext != rhs_is_ext) {
      return lhs_is_ext ? -1 : 1;
    }

    return 0;
  }

 private:
  container::set<Index> externals_;
};

/// orders indices by Index::operator<, and bra/ket pairs of indices
/// lexicographically
struct IndexTieBreakLess {
  template <typename T>
  bool operator()(const T& lhs, const T& rhs) const {
    if constexpr (is_tuple_like_v<T>) {
      static_assert(std::tuple_size_v<T> == 2,
                    "IndexTieBreakLess can only deal with tuple-like objects "
                    "of size 2");

      const Index& lhs_first = std::get<0>(lhs);
      const Index& lhs_second = std::get<1>(lhs);
      const Index& rhs_first = std::get<0>(rhs);
      const Index& rhs_second = std::get<1>(rhs);

      if (lhs_first != rhs_first) {
        return lhs_first < rhs_first;
      }

      return lhs_second < rhs_second;
    } else {
      return lhs < rhs;
    }
  }
};

/// orders by TensorBlockIndexComparer (without externality), then breaks ties
/// by IndexTieBreakLess
struct TensorIndexComparer {
  template <typename T>
  bool operator()(const T& lhs, const T& rhs) const {
    const int res = TensorBlockIndexComparer{}.compare<T>(lhs, rhs);
    return res != 0 ? res < 0 : IndexTieBreakLess{}(lhs, rhs);
  }
};

TensorCanonicalizer::~TensorCanonicalizer() = default;

TensorCanonicalizer::index_comparer_t
TensorCanonicalizer::default_index_comparer() {
  return TensorIndexComparer{};
}

TensorCanonicalizer::index_pair_comparer_t
TensorCanonicalizer::default_index_pair_comparer() {
  return TensorIndexComparer{};
}

const std::shared_ptr<NullTensorCanonicalizer>&
NullTensorCanonicalizer::instance() {
  static const auto result = std::make_shared<NullTensorCanonicalizer>();
  return result;
}

ExprPtr NullTensorCanonicalizer::apply(AbstractTensor&) const { return {}; }

container::set<Index> DefaultTensorCanonicalizer::external_indices_of(
    const AbstractTensor& t) const {
  container::set<Index> result;
  if (external_indices_.empty()) return result;
  for (const Index& idx : slots(t)) {
    if (external_indices_.find(idx) != external_indices_.end())
      result.insert(idx);
  }
  return result;
}

namespace {
/// @return the canonicalization phase byproduct @p phase -- the convention
///         every TensorCanonicalizer::apply() returns, nullptr for +1 and
///         Constant(-1) for -1 -- multiplied by @p sign, spelled in the same
///         convention so that a +1 product stays nullptr
ExprPtr multiply_phase(ExprPtr phase, std::int8_t sign) {
  if (sign == 1) return phase;
  if (!phase) return ex<Constant>(-1);
  SEQUANT_ASSERT(phase->is<Constant>() && phase->as<Constant>().value() == -1);
  return {};
}
}  // namespace

bool braket_orientation_pinned(const AbstractTensor& t) {
  const auto lbl = t._label();
  return lbl == reserved::antisymm_label() || lbl == reserved::symm_label() ||
         lbl == reserved::transposition_label();
}

bool braket_foldable(const AbstractTensor& t) {
  return braket_swap_sign(t._braket_symmetry()).has_value() &&
         !braket_orientation_pinned(t);
}

std::int8_t kramers_conjugate_mark(AbstractTensor& t) {
  auto* e = dynamic_cast<Expr*>(&t);
  if (!e || !dynamic_cast<Tensor*>(&t))
    throw std::logic_error(
        "kramers_conjugate_mark: only a Tensor carries the core conjugation "
        "states");
  // T{a;b} -> T⁺{b;a} = conj T{a;b}: the adjoint state with the bundles
  // exchanged is the core model's spelling of the elementwise conjugate. A
  // definite hermiticity consumes the state into the exchange itself
  // (T{b;a} = s conj T{a;b}) at the returned sign.
  return e->adjoint();
}

bool kramers_orientation_free(const AbstractTensor& t) {
  if (!t._is_cnumber() || braket_orientation_pinned(t)) return false;
  const auto bks = t._braket_symmetry();
  return braket_swap_sign(bks).has_value() ||
         bks == BraKetSymmetry::Conjugate ||
         bks == BraKetSymmetry::AntiConjugate;
}

namespace {
/// the number of composite (proto-carrying) slots in @p slots (a view,
/// taken by value: an any_view is iterated through a non-const begin())
template <typename Slots>
std::size_t n_composite(Slots slots) {
  std::size_t n = 0;
  for (const Index& idx : slots)
    if (idx.has_proto_indices()) ++n;
  return n;
}
}  // namespace

std::pair<bool, std::int8_t> kramers_uprow_exchange(AbstractTensor& t) {
  if (!kramers_foldable(t)) return {false, 1};
  const auto bks = t._braket_symmetry();
  if (bks != BraKetSymmetry::Conjugate && bks != BraKetSymmetry::AntiConjugate)
    return {false, 1};
  const auto isr = get_default_context().index_basis_registry();
  if (!isr) return {false, 1};
  auto n_down = [&isr](auto slots) {
    std::size_t n = 0;
    for (const Index& idx : slots)
      if (isr->kramers_partner(idx.space()) &&
          !isr->kramers_canonical(idx.space()))
        ++n;
    return n;
  };
  if (n_down(t._bra()) <= n_down(t._ket())) return {false, 1};
  // a Hermitian tensor whose bra and ket carry different numbers of
  // composite slots is oriented by kramers_composite_ket_exchange (composites
  // in the ket), which this rule must not undo; an anti-Hermitian one is not
  // (that rule is for Conjugate only) and is exchanged here as always
  if (bks == BraKetSymmetry::Conjugate &&
      n_composite(t._bra()) != n_composite(t._ket()))
    return {false, 1};
  auto* e = dynamic_cast<Expr*>(&t);
  if (!e) return {false, 1};
  // the definite hermiticity consumes the state: a bundle exchange at this
  // sign, the spelling of s conj T{a;b}
  const auto sign = e->adjoint();
  SEQUANT_ASSERT(!dynamic_cast<Tensor&>(t).adjointed());
  return {true, sign};
}

std::pair<bool, std::int8_t> kramers_composite_ket_exchange(AbstractTensor& t) {
  if (!kramers_foldable(t)) return {false, 1};
  if (t._braket_symmetry() != BraKetSymmetry::Conjugate) return {false, 1};
  if (n_composite(t._bra()) <= n_composite(t._ket())) return {false, 1};
  auto* e = dynamic_cast<Expr*>(&t);
  if (!e) return {false, 1};
  // the hermiticity consumes the state: a bundle exchange, the spelling of
  // conj T{a;b}
  const auto sign = e->adjoint();
  SEQUANT_ASSERT(!dynamic_cast<Tensor&>(t).adjointed());
  return {true, sign};
}

namespace {
/// the bra and ket of @p t in its VALUE orientation: a kept adjoint state
/// spells conj T{a;b} as T⁺{b;a} (see kramers_conjugate_mark), so the
/// value's bundles are the spelled ones exchanged back
std::pair<container::svector<Index>, container::svector<Index>>
kramers_value_bundles(const AbstractTensor& t) {
  container::svector<Index> bra, ket;
  for (const Index& idx : t._bra()) bra.push_back(idx);
  for (const Index& idx : t._ket()) ket.push_back(idx);
  if (const auto* tensor = dynamic_cast<const Tensor*>(&t);
      tensor && tensor->adjointed())
    std::swap(bra, ket);
  return {std::move(bra), std::move(ket)};
}
}  // namespace

bool kramers_foldable(const AbstractTensor& t) {
  return t._is_cnumber() &&
         t._kramers_symmetry() == KramersSymmetry::TimeReversal &&
         !braket_orientation_pinned(t);
}

bool kramers_flip_slots_deep(AbstractTensor& t) {
  const auto isr = get_default_context().index_basis_registry();
  if (!isr) return false;
  bool flipped = false;
  auto flip = [&](auto&& slots) {
    for (auto& idx : slots) {
      auto f = kramers_flipped_deep(idx, *isr);
      if (f == idx) continue;
      idx = std::move(f);
      flipped = true;
    }
  };
  flip(t._bra_mutable());
  flip(t._ket_mutable());
  flip(t._aux_mutable());
  return flipped;
}

bool kramers_flip_slots(AbstractTensor& t) {
  const auto isr = get_default_context().index_basis_registry();
  if (!isr) return false;
  bool flipped = false;
  // in place, slot by slot
  auto flip = [&](auto&& slots) {
    for (auto& idx : slots) {
      auto f = kramers_flipped(idx, *isr);
      if (!f) continue;
      idx = std::move(*f);
      flipped = true;
    }
  };
  flip(t._bra_mutable());
  flip(t._ket_mutable());
  flip(t._aux_mutable());
  return flipped;
}

bool kramers_union_index(const Index& idx, const IndexBasisRegistry& isr) {
  const auto& sp = idx.space();
  if (isr.kramers_partner(sp)) return false;  // a flavoured index
  // sp is the union of a Kramers-partnered pair of the same type: its quantum
  // numbers are EXACTLY the union of the pair's (the pair differs from sp in
  // the spin sector alone). A spin-free space of the same type that carries a
  // trait bit no partnered pair has (an AO/PAO-like space without flavoured
  // clones of its own) is not a union, even though a flavoured space's
  // quantum numbers are a subset of its own.
  for (const auto& s : isr) {
    if (s.type() != sp.type()) continue;
    const auto partner = isr.kramers_partner(s);
    if (!partner) continue;
    if ((s.qns() | partner->qns()) == sp.qns()) return true;
  }
  return false;
}

bool has_kramers_union_slot(const AbstractTensor& t) {
  const auto isr = get_default_context().index_basis_registry();
  if (!isr) return false;
  auto any_union = [&](auto slots) {
    for (const Index& idx : slots)
      if (kramers_union_index(idx, *isr)) return true;
    return false;
  };
  return any_union(t._bra()) || any_union(t._ket()) || any_union(t._aux());
}

std::wstring kramers_flavor_key(const AbstractTensor& t, bool flipped) {
  const auto isr = get_default_context().index_basis_registry();
  auto bundle = [&](auto slots) {
    std::wstring b;
    for (const Index& idx : slots) {
      if (!isr || !isr->kramers_partner(idx.space())) {
        b += L'-';
        continue;
      }
      const bool down = !isr->kramers_canonical(idx.space());
      b += (down != flipped) ? L'b' : L'a';  // up 'a' orders before down 'b'
    }
    std::sort(b.begin(), b.end());
    return b;
  };
  // the value orientation (a kept adjoint state exchanges the bundles), and
  // for a tensor whose bra<->ket exchange the fold may spell (a bare swap or
  // the adjoint itself) the two bundles in a canonical order, so the key is
  // orientation-invariant
  const auto [bra_v, ket_v] = kramers_value_bundles(t);
  std::wstring bra = bundle(bra_v), ket = bundle(ket_v), aux = bundle(t._aux());
  if (kramers_orientation_free(t) && ket < bra) std::swap(bra, ket);
  std::wstring key(t._label());
  key += L'|';
  key += bra;
  key += L'|';
  key += ket;
  key += L'|';
  key += aux;
  return key;
}

bool kramers_noncanonical(const AbstractTensor& t) {
  const auto isr = get_default_context().index_basis_registry();
  if (!isr) return false;
  std::size_t n_up = 0, n_down = 0;
  auto count = [&](auto slots) {
    for (const Index& idx : slots) {
      if (!isr->kramers_partner(idx.space())) continue;
      if (isr->kramers_canonical(idx.space()))
        ++n_up;
      else
        ++n_down;
    }
  };
  count(t._bra());
  count(t._ket());
  count(t._aux());
  if (n_up + n_down == 0) return false;
  if (n_down != n_up) return n_down > n_up;
  return kramers_flavor_key(t, true) < kramers_flavor_key(t, false);
}

int canonicalize_kramers(AbstractTensor& t, bool mark) {
  if (!kramers_foldable(t)) return 1;
  const auto isr = get_default_context().index_basis_registry();
  if (!isr) return 1;
  // orientation/permutation-invariant decision (see kramers_noncanonical);
  // count the down slots for the phase
  if (!kramers_noncanonical(t)) return 1;  // nothing to fold
  int n_down = 0;
  auto visit = [&](const Index& idx) {
    if (isr->kramers_partner(idx.space()) &&
        !isr->kramers_canonical(idx.space()))
      ++n_down;
  };
  for (const auto& idx : t._bra()) visit(idx);
  for (const auto& idx : t._ket()) visit(idx);
  for (const auto& idx : t._aux()) visit(idx);
  kramers_flip_slots(t);
  int phase = (n_down % 2) ? -1 : 1;
  if (mark) phase *= kramers_conjugate_mark(t);
  return phase;
}

std::int8_t DefaultTensorCanonicalizer::canonicalize_braket(AbstractTensor& t,
                                                            bool fold_signed) {
  if (!braket_foldable(t)) {
    return 1;
  }
  const auto bks = t._braket_symmetry();
  if (!fold_signed && bks == BraKetSymmetry::Antisymm) {
    return 1;
  }

  // the sign every respelling below contributes, for the caller to record
  std::int8_t sign = 1;

  // bra<->ket exchange is a symmetry for Symm/Antisymm tensors, so pick a
  // canonical orientation, a plain respelling. The choice is governed by the
  // canonical "colors" of the bra and ket bundles -- i.e. their index spaces
  // and slot variances, not the index labels -- so the result is
  // label-independent. Bundles with identical slots (e.g. g{p,q;r,s}) compare
  // equal and are left untouched; only differing-color bundles are reoriented
  // (so e.g. a half-tensor X{;a;x} folds into X{a;;x}).
  // a slot is identified by the space of its index and its variance
  using slot_t = std::pair<Index, SlotVariance>;
  const TensorBlockIndexComparer cmp;
  auto slot_less = [&cmp](const slot_t& a, const slot_t& b) {
    const int res = cmp.compare_spaces(a.first, b.first);
    return res != 0 ? res < 0 : a.second < b.second;
  };

  // Compare the bundles by their slot sequences *sorted by color*, so the
  // decision is independent of the within-bundle slot order. Column/perm
  // symmetry can permute the bra (and ket) order without changing the tensor,
  // and a comparison over the as-given order could otherwise pick different
  // orientations for equivalent inputs.
  const SlotVariances variances = t._slot_variances();
  auto sorted_slots = [&slot_less](auto&& indices, SlotVarianceList vars) {
    std::vector<slot_t> slots;
    std::size_t i = 0;
    for (auto&& idx : indices) slots.emplace_back(idx, vars[i++]);
    ranges::sort(slots, slot_less);
    return slots;
  };
  const auto bra_slots = sorted_slots(t._bra(), variances.bra);
  const auto ket_slots = sorted_slots(t._ket(), variances.ket);

  // canonical orientation: the bundle whose slots are lexicographically
  // larger goes to bra (three-way compare, so a full tie is detected without
  // re-comparing in reverse)
  const auto slot_order = std::lexicographical_compare_three_way(
      bra_slots.begin(), bra_slots.end(), ket_slots.begin(), ket_slots.end(),
      [&cmp](const slot_t& a, const slot_t& b) {
        const auto order = cmp.compare_spaces(a.first, b.first) <=> 0;
        return order != 0 ? order : a.second <=> b.second;
      });
  bool swap = slot_order < 0;

  // Kramers (time-reversal) tensors: prefer the orientation whose bra
  // carries fewer down-flavored indices, so the up-row spelling is reached
  // by the braket move and "first flavored slot up" is a braket-invariant
  // notion for the Kramers fold. Ties fall through to the space criterion.
  if (t._kramers_symmetry() == KramersSymmetry::TimeReversal) {
    if (const auto isr = get_default_context().index_basis_registry()) {
      auto n_down = [&isr](const std::vector<slot_t>& v) {
        std::size_t n = 0;
        for (const auto& [idx, variance] : v)
          if (isr->kramers_partner(idx.space()) &&
              !isr->kramers_canonical(idx.space()))
            ++n;
        return n;
      };
      const auto nb = n_down(bra_slots), nk = n_down(ket_slots);
      if (nb != nk) swap = nb > nk;
    }
  }

  if (swap) {
    t._swap_bra_ket();
    // Symm: +1, Antisymm: -1
    sign = static_cast<std::int8_t>(sign * *braket_swap_sign(bks));
  }
  return sign;
}

ExprPtr DefaultTensorCanonicalizer::apply(AbstractTensor& t) const {
  const auto braket_sign = canonicalize_braket(t);

  const auto ctx = get_default_context_snapshot();
  const auto& idxcmp = ctx.index_comparer();
  const auto& paircmp = ctx.index_pair_comparer();

  // indices are ordered by space, then external indices go first, then the
  // context's comparers order the rest; the default comparers start with the
  // space comparison, so only their tie-break is left to do
  const bool default_idxcmp =
      idxcmp.target_type() == typeid(TensorIndexComparer);
  const bool default_paircmp =
      paircmp.target_type() == typeid(TensorIndexComparer);
  auto idx_fallback = [&](const auto& lhs, const auto& rhs) {
    return default_idxcmp ? IndexTieBreakLess{}(lhs, rhs) : idxcmp(lhs, rhs);
  };
  auto pair_fallback = [&](const auto& lhs, const auto& rhs) {
    return default_paircmp ? IndexTieBreakLess{}(lhs, rhs) : paircmp(lhs, rhs);
  };

  const TensorBlockIndexComparer block_cmp(external_indices_of(t));
  auto block_order = [&block_cmp](const auto& lhs, const auto& rhs) {
    return block_cmp.compare(lhs, rhs);
  };
  auto result =
      this->apply(t, block_order, block_order, idx_fallback, pair_fallback);
  return multiply_phase(std::move(result), braket_sign);
}

ExprPtr TensorBlockCanonicalizer::apply(AbstractTensor& t) const {
  std::int8_t braket_sign = canonicalize_braket(t, fold_signed_braket_);
  const int kramers_phase = fold_kramers_ ? canonicalize_kramers(t) : 1;
  // the flipped spelling may prefer the other braket orientation
  if (fold_kramers_)
    braket_sign = static_cast<std::int8_t>(
        braket_sign * canonicalize_braket(t, fold_signed_braket_));

  // the external indices of the (possibly flipped) spelling go first
  const TensorBlockIndexComparer block_cmp(external_indices_of(t));
  auto block_order = [&block_cmp](const auto& lhs, const auto& rhs) {
    return block_cmp.compare(lhs, rhs);
  };
  auto no_tie_break = [](const auto&, const auto&) { return false; };
  auto result = DefaultTensorCanonicalizer::apply(t, block_order, block_order,
                                                  no_tie_break, no_tie_break);

  // combine the braket respelling sign with the Kramers fold phase
  return multiply_phase(std::move(result),
                        static_cast<std::int8_t>(braket_sign * kramers_phase));
}

}  // namespace sequant
