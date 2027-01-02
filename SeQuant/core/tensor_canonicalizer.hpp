//
// Created by Robert Adam on 2023-09-08
//

#ifndef SEQUANT_CORE_TENSOR_CANONICALIZER_HPP
#define SEQUANT_CORE_TENSOR_CANONICALIZER_HPP

#include <SeQuant/core/algorithm.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/tensor_canonicalizer_fwd.hpp>
#include <SeQuant/core/utility/macros.hpp>

#include <range/v3/algorithm/for_each.hpp>
#include <range/v3/algorithm/is_sorted.hpp>
#include <range/v3/range/conversion.hpp>
#include <range/v3/view/iota.hpp>
#include <range/v3/view/take.hpp>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <type_traits>
#include <utility>

namespace sequant {

/// @brief Base class for Tensor canonicalizers
/// To make custom canonicalizer make a derived class and install an instance
/// of that class in a Context (see Context::set_tensor_canonicalizer())
class TensorCanonicalizer {
 public:
  using index_comparer_t = tensor_index_comparer_t;
  using index_pair_t = tensor_index_pair_t;
  using index_pair_comparer_t = tensor_index_pair_comparer_t;

  virtual ~TensorCanonicalizer();

  /// @return the default index comparer
  static index_comparer_t default_index_comparer();

  /// @return the default index pair comparer
  static index_pair_comparer_t default_index_pair_comparer();

  /// @return a side effect of canonicalization (e.g. phase), or nullptr if none
  /// @internal what should be returned if canonicalization requires
  /// complex conjugation? Special ExprPtr type (e.g. ConjOp)? Or the actual
  /// return of the canonicalization?
  // TODO generalize for complex tensors
  virtual ExprPtr apply(AbstractTensor&) const = 0;

 protected:
  static inline auto mutable_bra_range(AbstractTensor& t) {
    return t._bra_mutable();
  }
  static inline auto mutable_ket_range(AbstractTensor& t) {
    return t._ket_mutable();
  }
  static inline auto mutable_aux_range(AbstractTensor& t) {
    return t._aux_mutable();
  }
};

/// @brief null Tensor canonicalizer does nothing
class NullTensorCanonicalizer : public TensorCanonicalizer {
 public:
  virtual ~NullTensorCanonicalizer() = default;

  /// @return the process-wide instance; Context::version() compares
  /// canonicalizers by identity, so contexts that install this one rather than
  /// a new one each share a version
  static const std::shared_ptr<NullTensorCanonicalizer>& instance();

  ExprPtr apply(AbstractTensor&) const override;
};

/// @return whether @p t 's braket orientation is pinned: the reserved
///         (anti)symmetrization/transposition bookkeeping operators, whose
///         bra<->ket orientation defines/extracts external indices and must
///         never be reoriented
bool braket_orientation_pinned(const AbstractTensor& t);

/// @return whether the bra<->ket exchange is a respelling of @p t, i.e. a
///         braket symmetry with a braket_swap_sign() (BraKetSymmetry::Symm,
///         free, or BraKetSymmetry::Antisymm, carrying -1) on a tensor whose
///         orientation is not pinned. A Conjugate/AntiConjugate tensor's two
///         orientations are two values (`T{q;p} = s conj(T{p;q})`), so they
///         are never exchanged. Every fold site gates on this predicate and
///         records the sign DefaultTensorCanonicalizer::canonicalize_braket()
///         returns.
bool braket_foldable(const AbstractTensor& t);

class DefaultTensorCanonicalizer : public TensorCanonicalizer {
 public:
  DefaultTensorCanonicalizer() = default;

  /// @tparam IndexContainer a Container of Index objects such that @c
  /// IndexContainer::value_type is convertible to Index (e.g. this can be
  /// std::vector or std::set , but not std::map)
  /// @param external_indices container of external Index objects; must
  /// include the protoindices of its members (see
  /// enforce_protoindices_named())
  /// @warning @c external_indices is assumed to be immutable during the
  /// lifetime of this object
  template <typename IndexContainer>
  DefaultTensorCanonicalizer(IndexContainer&& external_indices) {
    ranges::for_each(external_indices, [this](const Index& idx) {
      this->external_indices_.emplace(idx);
    });
    enforce_protoindices_named(external_indices_);
  }
  virtual ~DefaultTensorCanonicalizer() = default;

  /// Canonicalizes the assignment of indices to bra and ket of a
  /// braket-foldable tensor (see braket_foldable()): a bare swap for
  /// BraKetSymmetry::Symm/Antisymm. Every other tensor, a
  /// BraKetSymmetry::Conjugate/AntiConjugate one among them, is left as
  /// written
  /// @param fold_signed if false, a respelling that costs a sign (an
  ///        Antisymm tensor) is left untouched
  /// @return the sign the respelling contributed (+1 or -1): the tensor as it
  ///         stood is that sign times the tensor this leaves behind. The
  ///         caller must record it, e.g. in the phase byproduct of apply()
  static std::int8_t canonicalize_braket(AbstractTensor& t,
                                         bool fold_signed = true);

  /// Implements TensorCanonicalizer::apply
  /// @note Canonicalizes @c t by sorting its bra (if @c
  /// t.symmetry()==Symmetry::Nonsymm ) or its bra and ket (if @c
  /// t.symmetry()!=Symmetry::Nonsymm ),
  ///       with the external indices appearing "before" (smaller particle
  ///       indices) than the internal indices
  ExprPtr apply(AbstractTensor& t) const override;

  /// Canonicalizes (sorts the slots of) @p t with the given comparers; slots
  /// that these do not order are ordered by their variances
  template <typename IndexComp, typename IndexPairComp>
  ExprPtr apply(AbstractTensor& t, const IndexComp& idxcmp,
                const IndexPairComp& paircmp) const {
    using index_pair_ref = std::pair<const Index&, const Index&>;
    auto pair_less = [&paircmp](const index_pair_ref& lhs,
                                const index_pair_ref& rhs) {
      if constexpr (std::is_invocable_r_v<bool, const IndexPairComp&,
                                          const index_pair_ref&,
                                          const index_pair_ref&>) {
        return paircmp(lhs, rhs);
      } else {
        if (paircmp(lhs.first, rhs.first)) return true;
        if (paircmp(rhs.first, lhs.first)) return false;
        return paircmp(lhs.second, rhs.second);
      }
    };
    auto order = [](const auto& less) {
      return [&less](const auto& lhs, const auto& rhs) {
        return less(lhs, rhs) ? -1 : (less(rhs, lhs) ? 1 : 0);
      };
    };
    auto no_tie_break = [](const auto&, const auto&) { return false; };
    return this->apply(t, order(idxcmp), order(pair_less), no_tie_break,
                       no_tie_break);
  }

  /// Core of DefaultTensorCanonicalizer::apply, only does the canonicalization
  /// (sorting of the slots)
  ///
  /// What a slot is, the space of its index and its variance, comes before
  /// the label of the index in it, so that the layout of the slots of the
  /// canonical tensor does not depend on the labels.
  /// @param idx_order 3-way comparison of two indices (negative, 0, positive)
  /// @param pair_order 3-way comparison of two {bra index, ket index} pairs
  /// @param idx_tie less-than comparison of two indices, orders the slots
  ///        that neither @p idx_order nor their variances do
  /// @param pair_tie same as @p idx_tie , for pairs
  template <typename IndexOrder, typename IndexPairOrder, typename IndexTie,
            typename IndexPairTie>
  ExprPtr apply(AbstractTensor& t, const IndexOrder& idx_order,
                const IndexPairOrder& pair_order, const IndexTie& idx_tie,
                const IndexPairTie& pair_tie) const {
    // nothing to do for non-particle-symmetric tensors
    if (t._column_symmetry() == ColumnSymmetry::Nonsymm) return nullptr;

    auto s = symmetry(t);
    auto is_antisymm = (s == Symmetry::Antisymm);
    const auto _bra_rank = bra_rank(t);
    const auto _ket_rank = ket_rank(t);
    [[maybe_unused]] const auto _aux_rank = aux_rank(t);
    const auto _rank = std::min(_bra_rank, _ket_rank);

    // nothing to do for rank-1 tensors
    if (_bra_rank == 1 && _ket_rank == 1) return nullptr;

    // slots are sorted through their ordinals and then permuted, since a slot
    // is more than the index in it
    // N.B. indexing the type-erased views of the slots is slow
    auto pointers_to = [](auto&& indices) {
      container::svector<const Index*> result;
      result.reserve(indices.size());
      for (const Index& idx : indices) result.push_back(&idx);
      return result;
    };
    const auto _bra = pointers_to(t._bra());
    const auto _ket = pointers_to(t._ket());
    const SlotVariances variances = t._slot_variances();
    const bool has_variances = variances.specified();

    auto slot_less = [&idx_order, &idx_tie, has_variances](
                         const auto& indices, SlotVarianceList vars) {
      return [&indices, &idx_order, &idx_tie, has_variances, vars](
                 std::size_t i, std::size_t j) {
        const Index& lhs = *indices[i];
        const Index& rhs = *indices[j];
        if (const int res = idx_order(lhs, rhs); res != 0) return res < 0;
        if (has_variances && vars[i] != vars[j]) return vars[i] < vars[j];
        return idx_tie(lhs, rhs);
      };
    };

    bool even = true;
    switch (s) {
      case Symmetry::Antisymm:
      case Symmetry::Symm: {
        auto bra_perm = identity_permutation(_bra_rank);
        auto ket_perm = identity_permutation(_ket_rank);
        const int parity =
            bubble_sort_parity(bra_perm, slot_less(_bra, variances.bra)) *
            bubble_sort_parity(ket_perm, slot_less(_ket, variances.ket));
        if (is_antisymm) even = parity == 1;
        permute_slots(t, bra_perm, ket_perm);
      } break;

      case Symmetry::Nonsymm: {
        // sort particles with bra and ket functions first,
        // then the particles with either bra or ket index
        using index_pair_ref = std::pair<const Index&, const Index&>;
        auto column_less = [&](std::size_t i, std::size_t j) {
          const index_pair_ref lhs{*_bra[i], *_ket[i]};
          const index_pair_ref rhs{*_bra[j], *_ket[j]};
          if (const int res = pair_order(lhs, rhs); res != 0) return res < 0;
          if (has_variances) {
            const std::pair lhs_variances{variances.bra[i], variances.ket[i]};
            const std::pair rhs_variances{variances.bra[j], variances.ket[j]};
            if (lhs_variances != rhs_variances)
              return lhs_variances < rhs_variances;
          }
          return pair_tie(lhs, rhs);
        };

        auto perm = identity_permutation(std::max(_bra_rank, _ket_rank));
        bubble_sort(perm.begin(), perm.begin() + _rank, column_less);
        if (_bra_rank > _rank)
          bubble_sort(perm.begin() + _rank, perm.end(),
                      slot_less(_bra, variances.bra));
        else if (_ket_rank > _rank)
          bubble_sort(perm.begin() + _rank, perm.end(),
                      slot_less(_ket, variances.ket));
        permute_slots(t, perm | ranges::views::take(_bra_rank),
                      perm | ranges::views::take(_ket_rank));
      } break;
    }

    // TODO: Handle auxiliary index symmetries once they are introduced
    // auto _aux = mutable_aux_range(t);
    // ranges::sort(_aux, comp);

    ExprPtr result =
        is_antisymm ? (even == false ? ex<Constant>(-1) : nullptr) : nullptr;
    return result;
  }

 protected:
  /// @return the external indices among the indices of @p t
  container::set<Index> external_indices_of(const AbstractTensor& t) const;

  /// @return the ordinals `0, 1, ... n-1`, with counted swaps
  static container::svector<SwapCountable<std::size_t>> identity_permutation(
      std::size_t n) {
    return ranges::views::iota(std::size_t{0}, n) |
           ranges::to<container::svector<SwapCountable<std::size_t>>>();
  }

  /// permutes the bra and the ket slots of @p t by the from-permutations
  /// @p bra_perm and @p ket_perm , unless they are the identity
  template <typename BraPerm, typename KetPerm>
  static void permute_slots(AbstractTensor& t, const BraPerm& bra_perm,
                            const KetPerm& ket_perm) {
    using perm_t = container::svector<std::size_t>;
    if (!ranges::is_sorted(bra_perm))
      t._permute_bra(bra_perm | ranges::to<perm_t>());
    if (!ranges::is_sorted(ket_perm))
      t._permute_ket(ket_perm | ranges::to<perm_t>());
  }

 private:
  container::set<Index> external_indices_;
};

class TensorBlockCanonicalizer : public DefaultTensorCanonicalizer {
 public:
  TensorBlockCanonicalizer() = default;
  ~TensorBlockCanonicalizer() = default;

  /// \param fold_signed_braket if false, canonicalize_braket leaves a tensor
  ///        whose bra<->ket exchange costs a sign (Antisymm) untouched, so
  ///        that only sign-free respellings (Symm) fold. Eval-boundary
  ///        bridge: the two orientations of such a tensor stay separate
  ///        spellings, each asked of a leaf provider as written, while the
  ///        phase of the respellings that do happen composes into the leaf's
  ///        retrieval transform and so reaches its value (normalize_leaf()
  ///        in eval_expr.cpp).
  explicit TensorBlockCanonicalizer(bool fold_signed_braket)
      : fold_signed_braket_(fold_signed_braket) {}

  template <typename IndexContainer>
  TensorBlockCanonicalizer(const IndexContainer& external_indices)
      : DefaultTensorCanonicalizer(external_indices) {}

  ExprPtr apply(AbstractTensor& t) const override;

 private:
  bool fold_signed_braket_ = true;
};

}  // namespace sequant

#endif  // SEQUANT_CORE_TENSOR_CANONICALIZER_HPP
