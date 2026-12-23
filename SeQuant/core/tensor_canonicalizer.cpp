//
// Created by Eduard Valeyev on 2019-03-24.
//

#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/meta.hpp>
#include <SeQuant/core/tensor_canonicalizer.hpp>

#include <cstddef>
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

void DefaultTensorCanonicalizer::canonicalize_braket(AbstractTensor& t) {
  if (t._braket_symmetry() != BraKetSymmetry::Symm) {
    return;
  }

  // bra<->ket exchange is a symmetry for braket-symmetric tensors, so pick a
  // canonical orientation. The choice is governed solely by the canonical
  // "colors" of the bra and ket bundles -- i.e. their index spaces and slot
  // variances, not the index labels -- so the result is label-independent.
  // Bundles with identical slots (e.g. g{p,q;r,s}) compare equal and are left
  // untouched; only
  // differing-color bundles are reoriented (so e.g. a half-tensor X{;a;x} folds
  // into X{a;;x}).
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
  // larger goes to bra.
  if (ranges::lexicographical_compare(bra_slots, ket_slots, slot_less)) {
    t._swap_bra_ket();
  }
}

ExprPtr DefaultTensorCanonicalizer::apply(AbstractTensor& t) const {
  canonicalize_braket(t);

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
  return this->apply(t, block_order, block_order, idx_fallback, pair_fallback);
}

ExprPtr TensorBlockCanonicalizer::apply(AbstractTensor& t) const {
  canonicalize_braket(t);

  const TensorBlockIndexComparer block_cmp(external_indices_of(t));
  auto block_order = [&block_cmp](const auto& lhs, const auto& rhs) {
    return block_cmp.compare(lhs, rhs);
  };
  auto no_tie_break = [](const auto&, const auto&) { return false; };
  return DefaultTensorCanonicalizer::apply(t, block_order, block_order,
                                           no_tie_break, no_tie_break);
}

}  // namespace sequant
