//
// Created by Eduard Valeyev on 2019-03-22.
//

#ifndef SEQUANT_ABSTRACT_TENSOR_HPP
#define SEQUANT_ABSTRACT_TENSOR_HPP

#include <SeQuant/core/algorithm.hpp>
#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/expressions/expr.hpp>
#include <SeQuant/core/expressions/expr_algorithms.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/io/latex/latex.hpp>
#include <SeQuant/core/slotted_index.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/macros.hpp>

#include <compare>
#include <cstdint>
#include <cstdlib>
#include <memory>
#include <string>
#include <string_view>
#include <typeinfo>

#include <range/v3/algorithm/copy.hpp>
#include <range/v3/algorithm/stable_sort.hpp>
#include <range/v3/range/concepts.hpp>
#include <range/v3/view/any_view.hpp>
#include <range/v3/view/zip.hpp>

#include <boost/core/demangle.hpp>

namespace sequant {

class TensorCanonicalizer;

/// AbstractTensor is a [tensor](https://en.wikipedia.org/wiki/Tensor) over
/// general (i.e., not necessarily commutative)
/// rings. A tensor with \f$ k \geq 0 \f$ ket
/// (see [Dirac notation](https://en.wikipedia.org/wiki/Bra-ket_notation) ) and
/// \f$ b \geq 0 \f$ bra modes
/// describes elements of a tensor product of \f$ b+k \f$ vector spaces.
/// Equivalently it represents a linear map between the tensor product
/// of \f$ k \f$ _primal_ vector spaces to the tensor product of \f$ b \f$
/// _dual_ vector spaces. Tensor modes are 1-to-1 represented by unique
/// [indices](https://en.wikipedia.org/wiki/Abstract_index_notation),
/// represented by Index objects.
///
/// It is also necessary to support modes that are "array-like" in that they
/// do not refer to a vector space or its dual; such modes can represent
/// ordinal indices (e.g. to treat a collection/sequence of tensors as
/// a single tensor) Thus each tensor has zero or more auxiliary (aux) modes.
/// The aux modes are invariant under the transformations of vector spaces and
/// do not contribute to the tensor symmetries.
///
/// Tensors can have the following symmetries:
/// - Tensors can be symmetric or nonsymmetric with respect to the transposition
///   of corresponding {bra,ket} modes in bra/ket mode ranges. This
///   symmetry is used to treat particles as indistinguishable or
///   distinguishable in physical simulation. See more below on how such mode
///   _bundles_ are handled.
/// - Tensors can be symmetric, antisymmetric, and nonsymmetric
///   with respect to the transposition of modes within the bra or ket sets.
///   This symmetry is used to model the
///   distinguishable and indistinguishable (bosonic and fermionic) degrees
///   of freedom in many-body quantum mechanics context. More complicated
///   symmetries are not yet supported.
/// - Tensors can be symmetric, conjugate, or nonsymmetric with respect to
///   swap of bra with ket. This symmetry corresponds to time reversal in
///   physical simulation.
///
/// The supporting rings are not assumed to be scalars, hence tensor
/// product supporting the concept of tensor is not necessarily commutative.
///
/// For some applications the pairing of bra and ket modes is important, hence
/// it is necessary to support not only tensors where first bra mode is paired
/// with the first ket, but it is then necessary to support bra and ket
/// modes that are unpaired. This introduces notion of bra/ket _slots_.
/// A slot is either occupied by a non-null Index (hence corresponds to a bra
/// or ket mode), or empty (i.e., occupied by a null Index).
/// Tensors with non-symmetric bras and kets can have empty slots in arbitrary
/// positions in bra and ket slot bundles. Such tensors symmetric with
/// respect to reordering of braket bundles (`_column_symmetry()`)
/// assume the canonical order of slots, defined as follows:
/// - paired braket slot bundles (both bra and ket slots are nonempty) appear
///    first
/// - unpaired bra slots appear next (with ket slots empty, or without
///   altogether is there are no unpaired ket slots)
/// - unpaired ket slots appear next (without matching bra slots).
///
/// Empty aux slots are not permitted.
///
/// A slot can have a _variance_ (SlotVariance), which says how it transforms
/// under a change of a basis that is not orthonormal: as the basis does
/// (covariant) or with the inverse (contravariant). The variance is part of
/// what a slot is, so the symmetries above permute slots together with the
/// indices and the variances in them. It is unspecified by default, which
/// is what tensors over orthonormal bases need. `_slots()` returns the slots
/// with their variances.
///
/// \note This interface class defines a Tensor _concept_. All Tensor objects
/// must fulfill the is_tensor trait (see below). To adapt an existing class
/// intrusively derive it from AbstractTensor and implement all member
/// functions. This allows to implement heterogeneous containers of objects
/// that meet the Tensor concept.
class AbstractTensor {
  inline auto missing_instantiation_for(const char* fn_name) const {
    std::ostringstream oss;
    oss << "AbstractTensor::" << fn_name << " not implemented in class "
        << boost::core::demangle(typeid(*this).name());
    return Exception(oss.str());
  }

 public:
  virtual ~AbstractTensor() = default;

  /// clones this object
  //// @throw missing_instantiation_for if not overloaded
  virtual AbstractTensor* _clone() const {
    throw missing_instantiation_for("_clone");
  }

  /// clones this object producing a shared_ptr<AbstractTensor> so that if the
  /// derived class is an Expr, hence derived from
  /// `std::enable_shared_from_this`, the weak pointer is set correctly
  //// @throw missing_instantiation_for if not overloaded
  virtual std::shared_ptr<AbstractTensor> _clone_shared() const {
    throw missing_instantiation_for("_clone_shared");
  }

  using const_any_view_rand =
      ranges::any_view<const Index&, ranges::category::random_access>;
  using const_any_view_randsz =
      ranges::any_view<const Index&, ranges::category::random_access |
                                         ranges::category::sized>;
  using const_any_slot_view_randsz =
      ranges::any_view<IndexSlot, ranges::category::random_access |
                                      ranges::category::sized>;
  using any_view_rand =
      ranges::any_view<Index&, ranges::category::random_access>;
  using any_view_randsz =
      ranges::any_view<Index&, ranges::category::random_access |
                                   ranges::category::sized>;

  /// accessor for bra slots
  /// @return view of a contiguous range of bra Index objects; empty slots
  /// may be empty (i.e., occupied by null indices).
  virtual const_any_view_randsz _bra() const {
    throw missing_instantiation_for("_bra");
  }
  /// accesses ket slots
  /// @return view of a contiguous range of ket Index objects; empty slots
  /// may be empty (i.e., occupied by null indices).
  virtual const_any_view_randsz _ket() const {
    throw missing_instantiation_for("_ket");
  }
  /// accesses aux (non-vector-space) indices
  /// @return view of a contiguous range of aux Index objects
  virtual const_any_view_randsz _aux() const {
    throw missing_instantiation_for("_aux");
  }
  /// accesses bra and ket slots
  /// @return concatenated (hence, non contiguous) view of bra and ket slots
  virtual const_any_view_rand _braket() const {
    throw missing_instantiation_for("_braket");
  }
  /// accesses bra, ket, and aux slots
  /// @return view of a not necessarily contiguous view of bra, ket, and aux
  /// slots
  virtual const_any_view_rand _braketaux() const {
    throw missing_instantiation_for("_braketaux");
  }
  /// accesses all slots, whatever their types
  /// @return view of the slots as IndexSlot objects, each of which refers to
  /// the Index in the slot (null if the slot is empty) and converts to it
  virtual const_any_slot_view_randsz _slots() const {
    throw missing_instantiation_for("_slots");
  }
  /// @return the number of bra slots (some may be empty, hence this is the
  /// gross rank)
  virtual std::size_t _bra_rank() const {
    throw missing_instantiation_for("_bra_rank");
  }
  /// @return the number of nonempty bra slots (i.e., nonnull bra indices)
  virtual std::size_t _bra_net_rank() const {
    throw missing_instantiation_for("_bra_net_rank");
  }
  /// @return the number of bra slots (some may be empty, hence this is the
  /// gross rank)
  virtual std::size_t _ket_rank() const {
    throw missing_instantiation_for("_ket_rank");
  }
  /// @return the number of nonempty ket slots (i.e., nonnull bra indices)
  virtual std::size_t _ket_net_rank() const {
    throw missing_instantiation_for("_ket_net_rank");
  }
  /// @return the number of aux slots
  virtual std::size_t _aux_rank() const {
    throw missing_instantiation_for("_aux_rank");
  }
  /// @return the number of slots
  virtual std::size_t _num_slots() const {
    throw missing_instantiation_for("_num_slots");
  }
  /// @return the number of indices
  virtual std::size_t _num_indices() const {
    throw missing_instantiation_for("_num_indices");
  }
  /// @return the permutational symmetry of the vector space indices of
  /// the tensor
  virtual Symmetry _symmetry() const {
    throw missing_instantiation_for("_symmetry");
  }
  /// @return the symmetry of tensor under exchange of vectors space (bra) and
  /// its dual (ket)
  virtual BraKetSymmetry _braket_symmetry() const {
    throw missing_instantiation_for("_braket_symmetry");
  }
  /// @return the (field-agnostic) symmetry of the abstract tensor under
  /// (Hermitian) adjoint
  /// @note the observable #_braket_symmetry() is the resolution of this trait
  /// against the ambient Field; by default this back-fills the trait from
  /// #_braket_symmetry() via to_hermiticity(), which is exact except that the
  /// parity is assumed Even. A type that tracks hermiticity directly should
  /// override this to preserve it.
  /// @sa to_hermiticity, to_braket_symmetry
  virtual Hermiticity _hermiticity() const {
    return to_hermiticity(this->_braket_symmetry());
  }
  /// @return the behaviour of the represented operator under complex
  /// conjugation K in the position representation (see #ConjugationParity).
  /// The default, #ConjugationParity::Even, is exact for an operator-valued
  /// tensor: a bra<->ket exchange already spells its adjoint, so it carries
  /// no independent conjugation state of its own. A type whose value is a
  /// scalar array (e.g. Tensor) should override this to report its own trait.
  virtual ConjugationParity _conjugation_parity() const {
    return ConjugationParity::Even;
  }
  /// @return the elementwise conjugation symmetry of the array; the derived
  /// observable, see to_conjugation_symmetry()
  virtual ConjugationSymmetry _conjugation_symmetry() const {
    return ConjugationSymmetry::Nonsymm;
  }
  /// @return the base scalar Field of the tensor: the OR of the
  /// IndexBasis::field() of its bra/ket indices (Complex dominates). Together
  /// with _hermiticity() this determines _braket_symmetry() (a real-field
  /// Hermitian tensor is bra<->ket Symm, a complex-field one Conjugate).
  /// @sa sequant::base_field, IndexBasis::field
  virtual Field _base_field() const {
    return base_field(this->_bra(), this->_ket());
  }
  /// @return the symmetry of tensor under exchange of matching {bra,ket} slot
  /// pairs
  /// @note slots are left-aligned
  virtual ColumnSymmetry _column_symmetry() const {
    throw missing_instantiation_for("_column_symmetry");
  }
  /// @return the variances of the slots, i.e. how the components of the
  /// tensor transform in them under a change of basis; unspecified unless
  /// overridden
  /// @sa SlotVariance
  virtual SlotVariances _slot_variances() const { return {}; }
  virtual std::size_t _color() const {
    throw missing_instantiation_for("_color");
  }
  /// @return a value mixed into the network vertex shade; distinguishes
  /// decorations of one label, e.g. a power of a tensor from the tensor;
  /// 0 (the default) is not mixed in
  virtual std::size_t _color_salt() const { return 0; }
  /// @return true if this is a c-number; if false,
  /// @sa Expr::is_cnumber()
  virtual bool _is_cnumber() const {
    throw missing_instantiation_for("_is_cnumber");
  }
  virtual std::wstring_view _label() const {
    throw missing_instantiation_for("_label");
  }
  virtual std::wstring _to_latex() const {
    throw missing_instantiation_for("_to_latex");
  }

  virtual bool operator<(const AbstractTensor&) const {
    throw missing_instantiation_for("operator<");
  }

  /// hashes the tensor's identity , i.e., this includes hashes of the index
  /// labels (ordinals)
  /// @return hash of the tensor's identity
  /// @warning this hash value is not invariant with respect to tensor
  /// symmetries, i.e. permuting bra indices will not leave the hash invariant
  /// even if the tensor is
  virtual std::size_t _hash_value() const {
    throw missing_instantiation_for("_hash_value");
  }

  virtual bool _transform_indices(const container::map<Index, Index>&) {
    throw missing_instantiation_for("_transform_indices");
  }

  /// permutes bra slots according to @p perm
  /// @param perm from-permutation, i.e. Index in slot `permutation[i]` will be
  /// in slot `i`
  virtual void _permute_bra(std::span<const std::size_t> perm) {
    permute_impl(_bra_mutable(), perm);
  }
  /// permutes ket slots according to @p perm
  /// @param perm from-permutation, i.e. Index in slot `permutation[i]` will be
  /// in slot `i`
  virtual void _permute_ket(std::span<const std::size_t> perm) {
    permute_impl(_ket_mutable(), perm);
  }
  /// permutes aux slots according to @p perm
  /// @param perm from-permutation, i.e. Index in slot `permutation[i]` will be
  /// in slot `i`
  virtual void _permute_aux(std::span<const std::size_t> perm) {
    permute_impl(_aux_mutable(), perm);
  }
  /// permutes column slot bundles according to @p perm
  /// @param perm from-permutation, i.e. Index pair in column `permutation[i]`
  /// will end up in column `i`
  virtual void _permute_columns(std::span<std::size_t> perm) {
    permute_columns_impl(_bra_mutable(), _ket_mutable(), perm);
  }
  /// swaps bra and ket slots. A respelling, not a value operation: it does
  /// not record a transposition. Used where
  /// the swap is a symmetry (BraKetSymmetry::Symm) or the caller tracks the
  /// value itself.
  virtual void _swap_bra_ket() {
    throw missing_instantiation_for("_swap_bra_ket");
  }
  /// @return mutable view of bra
  /// @warning this is used for mutable access, flush memoized state before
  /// returning!
  virtual any_view_randsz _bra_mutable() {
    throw missing_instantiation_for("_bra_mutable");
  }
  /// @return mutable view to ket
  /// @warning this is used for mutable access, flush memoized state before
  /// returning!
  virtual any_view_randsz _ket_mutable() {
    throw missing_instantiation_for("_ket_mutable");
  }
  /// @return mutable view of aux indices
  /// @warning this is used for mutable access, flush memoized state before
  /// returning!
  virtual any_view_randsz _aux_mutable() {
    throw missing_instantiation_for("_aux_mutable");
  }

 private:
  friend class TensorCanonicalizer;

  static void permute_impl(AbstractTensor::any_view_randsz indices,
                           std::span<const std::size_t> perm) {
    const auto n = indices.size();
    SEQUANT_ASSERT(indices.size() == perm.size());
    container::svector<Index> sorted_indices(n);
    for (std::size_t i = 0; i != n; ++i) {
      sorted_indices[i] = std::move(indices[perm[i]]);
    }
    for (std::size_t i = 0; i != n; ++i) {
      indices[i] = std::move(sorted_indices[i]);
    }
  }

  static void permute_columns_impl(AbstractTensor::any_view_randsz bra_indices,
                                   any_view_randsz ket_indices,
                                   std::span<std::size_t> perm_from) {
    const auto n = std::max(bra_indices.size(), ket_indices.size());
    SEQUANT_ASSERT(n == perm_from.size());

    // N.B. column slot bundles are kept in canonical order, see AbstractTensor
    // class dox: paired bundles first, then bra (paired with null ket) and
    // ket (unpaired).

    // 1. count each type of bundles
    std::size_t npaired = 0;
    std::size_t nunpaired_bra = 0;
    for (const auto& [bra_idx, ket_idx] :
         ranges::views::zip(bra_indices, ket_indices)) {
      if (bra_idx.nonnull()) {
        if (ket_idx.nonnull())
          ++npaired;
        else
          ++nunpaired_bra;
      }
    }
    // corner case: there are only unpaired bra slots, no unpaired ket slots
    if (bra_indices.size() > ket_indices.size()) {
      SEQUANT_ASSERT(ket_indices.size() == npaired);
      nunpaired_bra += bra_indices.size() - ket_indices.size();
    }

    // adjust perm to ensure that different types of bundles do not mix
    // this ends up just a simple stable sort according to the bundle type
    // i.e. bring elements of perm_from with values [0,npaired) to the front,
    // etc.
    ranges::stable_sort(perm_from, [&](const auto& i, const auto j) {
      enum { paired = 0, bra_unpaired = 1, ket_unpaired = 2 };
      auto to_type = [&](const auto& i) {
        if (i < npaired)
          return paired;
        else if (i < npaired + nunpaired_bra)
          return bra_unpaired;
        else
          return ket_unpaired;
      };
      return to_type(i) < to_type(j);
    });

    container::svector<Index> sorted_indices(n);
    for (std::size_t i = 0; i != bra_indices.size(); ++i) {
      SEQUANT_ASSERT(perm_from[i] < bra_indices.size());
      sorted_indices[i] = std::move(bra_indices[perm_from[i]]);
    }
    for (std::size_t i = 0; i != bra_indices.size(); ++i) {
      bra_indices[i] = std::move(sorted_indices[i]);
    }
    for (std::size_t i = 0; i != ket_indices.size(); ++i) {
      SEQUANT_ASSERT(perm_from[i] < ket_indices.size());
      sorted_indices[i] = std::move(ket_indices[perm_from[i]]);
    }
    for (std::size_t i = 0; i != ket_indices.size(); ++i) {
      ket_indices[i] = std::move(sorted_indices[i]);
    }
  }
};

/// @name customization points to support generic algorithms on AbstractTensor
/// objects.
/// @{
inline auto braket(const AbstractTensor& t) { return t._braket(); }
inline auto braketaux(const AbstractTensor& t) { return t._braketaux(); }
/// @return a view of the slots of @p t , bra then ket then aux, each an
/// IndexSlot that refers to the Index held by @p t and converts to it
inline auto slots(const AbstractTensor& t) { return t._slots(); }
inline auto slot_variances(const AbstractTensor& t) {
  return t._slot_variances();
}
inline auto bra_rank(const AbstractTensor& t) { return t._bra_rank(); }
inline auto bra_net_rank(const AbstractTensor& t) { return t._bra_net_rank(); }
inline auto ket_rank(const AbstractTensor& t) { return t._ket_rank(); }
inline auto ket_net_rank(const AbstractTensor& t) { return t._ket_net_rank(); }
inline auto aux_rank(const AbstractTensor& t) { return t._aux_rank(); }
inline auto num_indices(const AbstractTensor& t) { return t._num_indices(); }
inline auto num_slots(const AbstractTensor& t) { return t._num_slots(); }
inline auto symmetry(const AbstractTensor& t) { return t._symmetry(); }
inline auto braket_symmetry(const AbstractTensor& t) {
  return t._braket_symmetry();
}
inline auto hermiticity(const AbstractTensor& t) { return t._hermiticity(); }
inline auto conjugation_symmetry(const AbstractTensor& t) {
  return t._conjugation_symmetry();
}
inline auto base_field(const AbstractTensor& t) { return t._base_field(); }
inline auto column_symmetry(const AbstractTensor& t) {
  return t._column_symmetry();
}
inline auto color(const AbstractTensor& t) { return t._color(); }
inline auto is_cnumber(const AbstractTensor& t) { return t._is_cnumber(); }
inline auto label(const AbstractTensor& t) { return t._label(); }
/// @return the core states of @p t as Tensor::states_code() numbers them: its
/// own if it is a Tensor, those of its base if it is a TensorPower, and 0 (no
/// state) for any other type, since only a c-number tensor has core states
std::uint8_t states_code(const AbstractTensor& t);

namespace detail {

/// Compares what ranks between the label and the indices in every order of
/// tensors: the core states (see states_code()), then the bra, ket and aux
/// ranks. The orders agree on this prefix, whichever types they compare, so
/// that together they are one strict weak order.
/// @return the order of @p a and @p b by these alone
std::strong_ordering compare_states_and_ranks(const AbstractTensor& a,
                                              const AbstractTensor& b);

/// @return the order of tensor labels @p a and @p b : cardinal labels (see
/// LexicographicCompareOptions::cardinal_tensor_labels) precede all others, in
/// the order given there; all others are ordered lexicographically
inline std::weak_ordering lexicographic_compare_tensor_labels(
    std::wstring_view a, std::wstring_view b,
    const LexicographicCompareOptions& opts) {
  if (a == b) return std::weak_ordering::equivalent;
  if (auto cmp = opts.cardinal_position(a) <=> opts.cardinal_position(b);
      cmp != 0)
    return cmp;
  return a <=> b;
}

/// @return the lexicographic order of the Index ranges @p a and @p b
/// @note takes forwarding references since some views (e.g.
/// ranges::any_view) are not iterable when const
template <typename Range1, typename Range2>
std::weak_ordering lexicographic_compare_indices(Range1&& a, Range2&& b) {
  using ranges::begin;
  using ranges::end;
  auto a_it = begin(a);
  auto b_it = begin(b);
  const auto a_end = end(a);
  const auto b_end = end(b);
  for (; a_it != a_end && b_it != b_end; ++a_it, ++b_it) {
    if (auto cmp = *a_it <=> *b_it; cmp != 0) return cmp;
  }
  if (a_it != a_end) return std::weak_ordering::greater;
  if (b_it != b_end) return std::weak_ordering::less;
  return std::weak_ordering::equivalent;
}

/// Lexicographically compares tensors @p a and @p b : by label (see
/// lexicographic_compare_tensor_labels), then by core states and by bra, ket
/// and aux ranks (see compare_states_and_ranks), then by bra, ket and aux
/// indices, then by symmetry, braket symmetry, column symmetry, slot variances
/// and conjugation symmetry
/// @param bra a callable returning the bra indices of a tensor
/// @param ket a callable returning the ket indices of a tensor
/// @param aux a callable returning the aux indices of a tensor
template <typename T, typename Bra, typename Ket, typename Aux>
std::weak_ordering lexicographic_compare_tensors(
    const T& a, const T& b, const LexicographicCompareOptions& opts,
    const Bra& bra, const Ket& ket, const Aux& aux) {
  if (auto cmp = lexicographic_compare_tensor_labels(label(a), label(b), opts);
      cmp != 0)
    return cmp;
  if (auto cmp = compare_states_and_ranks(a, b); cmp != 0) return cmp;
  if (auto cmp = lexicographic_compare_indices(bra(a), bra(b)); cmp != 0)
    return cmp;
  if (auto cmp = lexicographic_compare_indices(ket(a), ket(b)); cmp != 0)
    return cmp;
  if (auto cmp = lexicographic_compare_indices(aux(a), aux(b)); cmp != 0)
    return cmp;
  if (auto cmp = symmetry(a) <=> symmetry(b); cmp != 0) return cmp;
  if (auto cmp = braket_symmetry(a) <=> braket_symmetry(b); cmp != 0)
    return cmp;
  if (auto cmp = column_symmetry(a) <=> column_symmetry(b); cmp != 0)
    return cmp;
  if (auto cmp = slot_variances(a) <=> slot_variances(b); cmp != 0) return cmp;
  return conjugation_symmetry(a) <=> conjugation_symmetry(b);
}

}  // namespace detail

/// Lexicographically compares tensors @p a and @p b : by label (cardinal
/// labels, see LexicographicCompareOptions::cardinal_tensor_labels , first),
/// then by core states (see states_code()), then by bra, ket and aux ranks,
/// then by bra, ket and aux indices, then by symmetry, braket symmetry, column
/// symmetry, slot variances and conjugation symmetry
/// @return the order of @p a relative to @p b
inline std::weak_ordering lexicographic_compare(
    const AbstractTensor& a, const AbstractTensor& b,
    const LexicographicCompareOptions& opts) {
  return detail::lexicographic_compare_tensors(
      a, b, opts, [](const AbstractTensor& t) { return t._bra(); },
      [](const AbstractTensor& t) { return t._ket(); },
      [](const AbstractTensor& t) { return t._aux(); });
}

/// @return the LaTeX representation of @p idx as the index of a slot of
/// variance @p variance : overlined if the slot is contravariant, underlined
/// if covariant, as is if the variance is unspecified or the slot is empty
inline std::wstring to_latex_in_slot(const Index& idx, SlotVariance variance) {
  if (!idx) return io::latex::to_string(idx);
  switch (variance) {
    case SlotVariance::Contravariant:
      return L"{\\overline{" + io::latex::to_string(idx) + L"}}";
    case SlotVariance::Covariant:
      return L"{\\underline{" + io::latex::to_string(idx) + L"}}";
    case SlotVariance::Unspecified:
      break;
  }
  return io::latex::to_string(idx);
}

/// produces LaTeX representation typeset using <a
/// href="https://ctan.org/pkg/tensor?lang=en">tensor package</a>, with bra
/// indices as subscripts and ket indices as superscripts

/// @param[in] core_label the tensor core label
/// @param[in] bra the tensor bra indices
/// @param[in] ket the tensor ket indices
/// @param[in] aux the tensor aux indices
/// @param[in] variances the variances of the slots, shown as by
/// to_latex_in_slot()
/// @param[in] left_align if true, will typeset `bra[0]` above `ket[0]`,
/// `bra[1]` above `ket[1]`, etc.; else will typeset `bra[-1]` above `ket[-1]`,
/// etc.
inline std::wstring to_latex_tensor(const std::wstring& core_label,
                                    AbstractTensor::const_any_view_randsz bra,
                                    AbstractTensor::const_any_view_randsz ket,
                                    AbstractTensor::const_any_view_randsz aux,
                                    bool left_align = true,
                                    const SlotVariances& variances = {}) {
  std::wstring result = L"{\\tensor*{" + core_label + L"}{";

  const auto braket_rank_max = std::max(bra.size(), ket.size());
  const auto num_paired = std::min(bra.size(), ket.size());
  const auto num_unpaired = braket_rank_max - num_paired;
  const auto unpaired_type =
      bra.size() > ket.size() ? SlotType::Bra : SlotType::Ket;

  std::size_t col = 0;

  // loop over left-aligned unpaired slots, if left_align==false
  if (!left_align && num_unpaired) {
    auto& unpaired_indices = unpaired_type == SlotType::Bra ? bra : ket;
    for (; col != num_unpaired; ++col) {
      result += L"*^";
      if (unpaired_type == SlotType::Ket) {
        result += to_latex_in_slot(unpaired_indices[col],
                                   variances[unpaired_type][col]);
      } else
        result += L"{}";
      result += L"_";
      if (unpaired_type == SlotType::Bra) {
        result += to_latex_in_slot(unpaired_indices[col],
                                   variances[unpaired_type][col]);
      } else
        result += L"{}";
    }
  }

  // loop over paired indices
  auto paired_bra =
      unpaired_type == SlotType::Bra && left_align == false ? col : 0;
  auto paired_ket =
      unpaired_type == SlotType::Ket && left_align == false ? col : 0;
  const auto paired_fence = col + num_paired;
  for (; col != paired_fence; ++col, ++paired_bra, ++paired_ket) {
    result += L"*^";
    result += to_latex_in_slot(ket[paired_ket], variances.ket[paired_ket]);
    result += L"_";
    result += to_latex_in_slot(bra[paired_bra], variances.bra[paired_bra]);
  }

  // loop over right-aligned unpaired slots, if left_align==true
  if (left_align && num_unpaired) {
    auto& unpaired_indices = unpaired_type == SlotType::Bra ? bra : ket;
    for (; col != braket_rank_max; ++col) {
      result += L"*^";
      if (unpaired_type == SlotType::Ket) {
        result += to_latex_in_slot(unpaired_indices[col],
                                   variances[unpaired_type][col]);
      } else
        result += L"{}";
      result += L"_";
      if (unpaired_type == SlotType::Bra) {
        result += to_latex_in_slot(unpaired_indices[col],
                                   variances[unpaired_type][col]);
      } else
        result += L"{}";
    }
  }
  result += L"}";

  // aux
  if (aux.size() != 0) {
    result += L"[";
    const auto aux_rank = aux.size();
    for (std::size_t i = 0; i < aux_rank; ++i) {
      result += to_latex_in_slot(aux[i], variances.aux[i]);
      if (i + 1 < aux_rank) {
        result += L",";
      }
    }
    result += L"]";
  }

  result += L"}";
  return result;
}

/// Type trait for checking whether a given class fulfills the Tensor interface
/// requirements Object @c t of a type that meets the concept must satisfy the
/// following:
///         - @c braket(t) and
///         @c indices(t) are valid expressions and evaluate to a range of Index
///         objects;
///         - @c bra_rank(t), @c ket_rank(t) and @c aux_rank(t) are valid
///         expression and return sizes of the @c bra(t), @c ket(t) and
///         @c aux(t) ranges, respectively;
///         - @c symmetry(t) is a valid expression and evaluates to a Symmetry
///         object that describes the symmetry of bra/ket of a
///         _particle-symmetric_ @c t ;
///         - @c braket_symmetry(t) is a valid expression and evaluates to a
///         BraKetSymmetry object that describes the bra-ket symmetry of @c t ;
///         - @c hermiticity(t) is a valid expression and evaluates to a
///         Hermiticity object that describes the field-agnostic adjoint
///         symmetry of @c t (whose resolution against the Field is
///         @c braket_symmetry(t) );
///         - @c base_field(t) is a valid expression and evaluates to a Field
///         object (the OR of @c t 's bra/ket index spaces' fields);
///         - @c column_symmetry(t) is a valid expression and evaluates to a
///         ColumnSymmetry object that describes the symmetry of @c t with
///         respect to permutations of particles;
///         - @c color(t) is a valid expression and returns whether a
///         nonnegative integer that identifies the type of a tensor; tensors
///         with different colors can be reordered in a Product at will
///         - @c is_cnumber(t) is a valid expression and returns whether t
///         commutes with other tensor of same color (tensors of different
///         colors are, for now, always assumed to commute)
///         - @c label(t) is a valid expression and its return is convertible to
///         a std::wstring;
template <typename T>
concept is_tensor = requires(const T& obj) {
  { braket(obj) } -> std::ranges::range;
  { braketaux(obj) } -> std::ranges::range;
  { bra_rank(obj) } -> std::convertible_to<std::size_t>;
  { ket_rank(obj) } -> std::convertible_to<std::size_t>;
  { aux_rank(obj) } -> std::convertible_to<std::size_t>;
  { symmetry(obj) } -> std::convertible_to<Symmetry>;
  { braket_symmetry(obj) } -> std::convertible_to<BraKetSymmetry>;
  { hermiticity(obj) } -> std::convertible_to<Hermiticity>;
  { base_field(obj) } -> std::convertible_to<Field>;
  { column_symmetry(obj) } -> std::convertible_to<ColumnSymmetry>;
  { color(obj) } -> std::convertible_to<std::size_t>;
  { is_cnumber(obj) } -> std::convertible_to<bool>;
  { label(obj) } -> std::constructible_from<std::wstring>;
};
static_assert(is_tensor<AbstractTensor>,
              "The AbstractTensor class does not fulfill the requirements of "
              "the Tensor interface");

/// @tparam IndexMap a {source Index -> target Index} map type; if it is not
///         @c container::map<Index,Index>
///         will need to make a copy.
/// @param[in,out] t an AbstractTensor object whose indices will be transformed
/// @param[in] index_map a const reference to an IndexMap object that specifies
/// the transformation
/// @return false if no indices were transformed, true otherwise
template <typename IndexMap = container::map<Index, Index>>
inline bool transform_indices(AbstractTensor& t, const IndexMap& index_map) {
  if constexpr (std::is_same_v<IndexMap, container::map<Index, Index>>) {
    return t._transform_indices(index_map);
  } else {
    container::map<Index, Index> index_map_copy;
    for (auto&& [from, to] : index_map) index_map_copy.emplace(from, to);
    return t._transform_indices(index_map_copy);
  }
}

/// permutes bra slots of @p t according to @p perm
/// @param t reference to an AbstractTensor object
/// @param perm from-permutation, i.e. Index in input slot `permutation[i]` will
/// be in slot `i`
inline void permute_bra(AbstractTensor& t, std::span<const std::size_t> perm) {
  return t._permute_bra(perm);
}

/// permutes ket slots of @p t according to @p perm
/// @param t reference to an AbstractTensor object
/// @param perm from-permutation, i.e. Index in input slot `permutation[i]` will
/// be in slot `i`
inline void permute_ket(AbstractTensor& t, std::span<const std::size_t> perm) {
  return t._permute_ket(perm);
}

/// permutes braket slot groups of @p t according to @p perm
/// @param t reference to an AbstractTensor object
/// @param perm from-permutation, i.e. Index pair in input slot `permutation[i]`
/// will be in slot `i`
inline void permute_braket(AbstractTensor& t, std::span<std::size_t> perm) {
  return t._permute_columns(perm);
}

// defined in AbstractTensor
// inline bool operator<(const AbstractTensor& first, const AbstractTensor&
// second) {
//  return first.operator<(second);
//}

///@}

using AbstractTensorPtr = std::shared_ptr<AbstractTensor>;

/// @brief orders AbstractTensor objects of unlike concrete types
///
/// Compares label, then core states (see states_code()), then bra, ket and aux
/// ranks, then the Expr type id of the two objects. Tensor and TensorPower
/// order objects of their own type by the same label, states and ranks first.
/// @return true if @p a precedes @p b; false if they compare equal in all of
///         these
bool cross_type_less(const AbstractTensor& a, const AbstractTensor& b);

/// @brief orders AbstractTensor objects by the Expr type id of their concrete
/// types
/// @return true if the Expr type id of @p a is less than that of @p b; false
///         if both are of the same concrete type
bool expr_type_id_less(const AbstractTensor& a, const AbstractTensor& b);

/// @brief Check if a tensor with a certain label is present in an expression
/// @param expr input expression
/// @param label tensor label to find in the expression
/// @return true if tensor with given label is found
bool has_tensor(const ExprPtr& expr, std::wstring label);

/// @brief Removes tensor with a certain label from an expression
/// @param expr An expression pointer
/// @param label Label of the tensor to remove
/// @return ExprPtr with the tensor removed
ExprPtr remove_tensor(const ExprPtr& expr, std::wstring label);

}  // namespace sequant

#endif  // SEQUANT_ABSTRACT_TENSOR_HPP
