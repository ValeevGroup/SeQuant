//
// Created by Eduard Valeyev on 3/23/18.
//

#ifndef SEQUANT_EXPRESSIONS_TENSOR_HPP
#define SEQUANT_EXPRESSIONS_TENSOR_HPP

#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/basis.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/expressions/abstract_tensor.hpp>
#include <SeQuant/core/expressions/expr.hpp>
#include <SeQuant/core/expressions/labeled.hpp>
#include <SeQuant/core/hash.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/io/latex/latex.hpp>
#include <SeQuant/core/reserved.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/string.hpp>
#include <SeQuant/core/utility/strong.hpp>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <initializer_list>
#include <iterator>
#include <limits>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

#include <range/v3/algorithm/adjacent_find.hpp>
#include <range/v3/algorithm/contains.hpp>
#include <range/v3/algorithm/count_if.hpp>
#include <range/v3/algorithm/for_each.hpp>
#include <range/v3/algorithm/sort.hpp>
#include <range/v3/range/access.hpp>
#include <range/v3/range/conversion.hpp>
#include <range/v3/view/concat.hpp>
#include <range/v3/view/counted.hpp>
#include <range/v3/view/filter.hpp>
#include <range/v3/view/transform.hpp>

namespace sequant {

// strong type wrapper for objects associated with bra
DEFINE_STRONG_TYPE_FOR_RANGE_AND_RANGESIZE(bra);
// strong type wrapper for objects associated with ket
DEFINE_STRONG_TYPE_FOR_RANGE_AND_RANGESIZE(ket);
// strong type wrapper for objects associated with aux
DEFINE_STRONG_TYPE_FOR_RANGE_AND_RANGESIZE(aux);

namespace detail {

/// @return the address of the one stored copy of @p variances , which is
/// never destroyed; null if @p variances specifies no variance
const SlotVariances *intern(const SlotVariances &variances);

}  // namespace detail

/// @brief named-parameter pack of a Tensor's symmetry attributes and of the
/// variances of its slots
///
/// Passed to the Tensor constructors as a single argument (the named-parameter
/// idiom via designated initializers) instead of the order-sensitive positional
/// `Symmetry`/`BraKetSymmetry`/`ColumnSymmetry` arguments. Each field is
/// optional; an unset one falls back to the *fixed* library default (see
/// Tensor::resolve_symmetries). This makes it easy to define one symmetry pack
/// for a translation unit (e.g. `constexpr TensorSymmetries
/// particle_symmetric{.column = ColumnSymmetry::Symm};`) and reuse it at every
/// construction site.
///
/// @note #braket and #hermiticity are two ways to specify the same underlying
///       trait: if #braket is set it is used directly (and, unless #hermiticity
///       is also set, the Hermiticity is back-filled from it); otherwise the
///       braket symmetry is *derived* from #hermiticity, #conjugation_parity
///       and the tensor's base field. Prefer #hermiticity for field-agnostic
///       physical facts.
struct TensorSymmetries {
  /// bra/ket permutational symmetry
  std::optional<Symmetry> perm = std::nullopt;
  /// bra<->ket exchange symmetry (an alternative to #hermiticity; see note)
  std::optional<BraKetSymmetry> braket = std::nullopt;
  /// abstract (field-agnostic) adjoint symmetry
  std::optional<Hermiticity> hermiticity = std::nullopt;
  /// behaviour of the represented operator under complex conjugation (the
  /// elementwise ConjugationSymmetry is derived from it and the base field)
  std::optional<ConjugationParity> conjugation_parity = std::nullopt;
  /// particle (column) permutation symmetry
  std::optional<ColumnSymmetry> column = std::nullopt;
  /// Kramers (time-reversal) symmetry
  std::optional<KramersSymmetry> kramers = std::nullopt;
  /// how the components transform in each bra, ket and aux slot under a
  /// change of basis; unspecified by default, which is all that tensors over
  /// orthonormal bases need. A symmetry of the tensor permutes slots with
  /// their variances and the indices in them. An empty slot has no variance.
  /// A single SlotVariance is the variance of every slot of a bundle and a
  /// braced list gives one per slot, also if it has one entry: `.bra = {v}`
  /// leaves every bra slot but the first without a variance (see
  /// SlotVarianceList).
  SlotVariances variance = {};
};

/// @brief a Tensor is an instance of AbstractTensor over a scalar field, i.e.
/// Tensors have commutative addition and product operations
///
// clang-format off
/// ### The two core states: adjointed and K-conjugated
///
/// A Tensor is `<bra|O|ket>`: the matrix, over the slots' basis, of a core
/// `O` with the traits #Hermiticity and #ConjugationParity. Two commuting Z2
/// states act on the core, not on the array, so both are covariant for every
/// slot structure (rectangular and half tensors, aux slots, bra/ket-less
/// tensors alike):
///
/// | state        | mark | denotes                                     | via          |
/// |--------------|------|---------------------------------------------|--------------|
/// | adjointed    | `⁺`  | `t⁺{q;p} = conj t{p;q}`, the matrix of `O†` | adjoint()    |
/// | K-conjugated | `꙳`  | `t꙳{p;q} = <p|K O K⁻¹|q>`, slots in place   | kconjugate() |
///
/// Normalization against the traits runs at construction, in set_states(),
/// adjoint(), kconjugate(), set_label()/adopt_marks(), with_slots(), and the
/// slot-mutating APIs transform_indices(), set_bra() and set_ket()
/// (renormalize_after_slot_mutation(), which also derives #BraKetSymmetry and
/// the elementwise #ConjugationSymmetry again from the traits and the new
/// slots' #Field, so a mutated tensor is the tensor a construction over those
/// slots would have given; a mutation that keeps the slots' field and leaves
/// a bra or ket slot in place changes nothing and skips it), so a state set
/// through any of those always denotes
/// a genuinely distinct array. A mutation whose normalization would consume a
/// sign is refused and leaves the tensor as the call found it, since no Tensor
/// holds a sign. The AbstractTensor primitives _swap_bra_ket() and
/// _bra_mutable() / _ket_mutable() do not reconcile anything: normalization and
/// the tensor-network machinery drive them themselves:
///
/// | #Hermiticity    | `t⁺`             | kept? | sign returned by adjoint() |
/// |-----------------|------------------|-------|----------------------------|
/// | `Hermitian`     | `t`              | no    | +1                         |
/// | `AntiHermitian` | `-t`             | no    | -1                         |
/// | `NonHermitian`  | a distinct array | yes   | +1                         |
///
/// | #ConjugationParity | `t꙳`             | kept? | sign returned by kconjugate() |
/// |--------------------|------------------|-------|-------------------------------|
/// | `Even`             | `t`              | no    | +1                            |
/// | `Odd`              | `-t`             | no    | -1                            |
/// | `None`             | a distinct array | yes   | +1                            |
///
/// The parity is a property of the operator, so `꙳` normalizes against it in
/// every basis (unlike the elementwise conjugation_symmetry(), which is read
/// through the basis). Over a real basis, and for a bra/ket-less tensor,
/// `t⁺{q;p}` and `t꙳{p;q}` are two spellings of one value, so the coset rule
/// identifies them (normalize_states()): a definite hermiticity consumes the
/// mark at its sign, with the bundles exchanged, so there `kconjugate()`
/// agrees with `conjugate()`; an indefinite one keeps `꙳`, the spelling with
/// the slots as written.
/// Elementwise conjugation of the value is the adjoint with the slots
/// exchanged, in every basis; transposition is not a state.
///
/// label() is always the bare array name; trailing marks in a constructor or
/// set_label() argument are adopted into the states (adopt_marks()).
/// decorated_label() (label plus the marks, `⁺` first) is what printing and
/// the exporters use; hashing, equality, ordering and graph colouring combine
/// the bare label with the states, so `t`, `t⁺`, `t꙳` and `t⁺꙳` are distinct
/// everywhere those consumers look.
///
/// Both states are involutions and commute. Operator-valued AbstractTensors
/// (NormalOperator) have an adjoint and are K-invariant, so the states live
/// on Tensor only (see as_cnumber_tensor()).
// clang-format on

class Tensor : public Expr, public AbstractTensor, public MutatableLabeled {
 public:
  /// @brief the fixed library defaults used to resolve the symmetry attributes
  ///        a Tensor constructor leaves unspecified
  ///
  /// Every programmatic constructor resolves an omitted `std::optional`
  /// symmetry argument (or an unset TensorSymmetries field) against these; see
  /// resolve_symmetries(). They are *independent of the active
  /// sequant::Context* -- unlike deserialization, whose corresponding defaults
  /// come from Context. There is deliberately no BraKetSymmetry default: it is
  /// *derived* from #hermiticity, #conjugation_parity and the tensor's
  /// #base_field via to_braket_symmetry().
  struct Defaults {
    /// default bra/ket permutational Symmetry
    static constexpr Symmetry symmetry = Symmetry::Nonsymm;
    /// default (field-agnostic) Hermiticity; the observable BraKetSymmetry is
    /// derived from this and the tensor's base field
    static constexpr Hermiticity hermiticity = Hermiticity::NonHermitian;
    /// default parity: a real operator; the observable ConjugationSymmetry is
    /// derived from this and the tensor's base field
    static constexpr ConjugationParity conjugation_parity =
        ConjugationParity::Even;
    /// default particle-exchange ColumnSymmetry
    static constexpr ColumnSymmetry column_symmetry = ColumnSymmetry::Nonsymm;
    /// default Kramers (time-reversal) symmetry
    static constexpr KramersSymmetry kramers_symmetry =
        KramersSymmetry::Nonsymm;
  };

 private:
  // Tensors typically have few bra/ket indices and (almost) never aux indices;
  // since sizeof(Index) is large, the inline capacities are kept small.
  using index_container_type = container::svector<Index, 3>;
  using aux_container_type = container::svector<Index, 2>;
  static auto make_indices(IndexList indices) { return indices; }
  template <typename Container = index_container_type>
  static auto make_indices(WstrList index_labels) {
    Container result;
    result.reserve(index_labels.size());
    for (const auto &label : index_labels) {
      result.push_back(Index{label});
    }
    return result;
  }
  template <typename Container = index_container_type>
  static auto make_indices(
      std::initializer_list<const wchar_t *> index_labels) {
    Container result;
    result.reserve(index_labels.size());
    for (const auto &label : index_labels) {
      result.push_back(Index{label});
    }
    return result;
  }
  template <typename Container = index_container_type, typename IndexRange>
  static Container make_indices(IndexRange &&indices) {
    if constexpr (std::is_same_v<Container, std::decay_t<IndexRange>>) {
      return std::forward<IndexRange>(indices);
    } else {
      using ranges::begin;
      using ranges::end;
      return Container(begin(indices), end(indices));
    }
  }

  /// @return concatenated view of the bra and ket index ranges
  auto braket() { return ranges::views::concat(bra_, ket_); }

  /// @return concatenated view of bra, ket, and aux index ranges
  auto indices() { return ranges::views::concat(bra_, ket_, aux_); }

  /// asserts that @p label is not reserved
  /// @note Tensor with reserved labels are constructed using friends of Tensor
  ///       or are to be avoided to avoid confusion with other tensorials like
  ///       NormalOperator
  /// @param label a Tensor label candidate
  void assert_nonreserved_label(std::wstring_view label) const;

  // utility for dispatching to private ctor
  struct reserved_tag {};

  // list of friends who can make Tensor objects with reserved labels
  friend ExprPtr make_overlap(const Index &bra_index, const Index &ket_index,
                              SlotVariance bra_variance,
                              SlotVariance ket_variance);
  friend ExprPtr make_kronecker(const Index &bra_index, const Index &ket_index,
                                SlotVariance bra_variance,
                                SlotVariance ket_variance);

  /// validates bra, ket, and aux indices

  // clang-format off
  /// @pre if assert_enabled() returns true uses SEQUANT_ASSERT to assert that
  ///        - if `symmetry()==Symmetry::Antisymm` `bra()` and `ket()` do not contain null indices, and
  ///        - `aux()` does not contains null indices, or
  ///        - there are no duplicate indices within bra, within ket, or within aux
  // clang-format on
  void validate_indices() const {
    if constexpr (assert_enabled()) {
      // antisymmetric bra or ket cannot support null indices (because it is not
      // clear what antisymmetry means if some slots can be empty; permutation
      // of 2 empty slots is supposed to do what?) by analogy symmetric bra or
      // ket should not have null indices, but limited circumstances do allow
      // null indices in such context ... but no use cases
      if (symmetry() != Symmetry::Nonsymm) {
        SEQUANT_ASSERT(
            !ranges::contains(bra_, Index::null) &&
            "Tensor ctor: found null indices in symmetric/antisymmetric bra");
        SEQUANT_ASSERT(
            !ranges::contains(ket_, Index::null) &&
            "Tensor ctor: found null indices in symmetric/antisymmetric ket");
      } else {  // asymmetric tensor

        // matching bra and ket slots cannot be both empty
        const auto braket_rank = std::min(bra_rank(), ket_rank());
        for (std::size_t r = 0; r != braket_rank; ++r) {
          SEQUANT_ASSERT(
              !(bra_[r] == Index::null && ket_[r] == Index::null) &&
              "Tensor ctor: found null indices in both matching slots of "
              "asymmetric bra and ket");
        }

        // if bra and ket differ in size, make sure unpaired slots are not empty
        if (bra_rank() != ket_rank()) {
          const auto longer_bundle_type =
              bra_rank() > ket_rank() ? SlotType::Bra : SlotType::Ket;
          [[maybe_unused]] auto *longer_bundle =
              longer_bundle_type == SlotType::Bra
                  ? &bra_[0]
                  : &ket_[0];  // n.b. these are contiguous
          const auto rank = std::max(bra_rank(), ket_rank());

          for (std::size_t r = braket_rank; r != rank; ++r) {
            SEQUANT_ASSERT(
                !(longer_bundle[r] == Index::null) &&
                ((std::string("Tensor ctor: found null index in a slot of "
                              "asymmetric ") +
                  (longer_bundle_type == SlotType::Bra ? "bra" : "ket") +
                  " that does have a matching " +
                  (longer_bundle_type == SlotType::Bra ? "ket" : "bra") +
                  " slot")
                     .c_str()));
          }
        }
      }
      SEQUANT_ASSERT(!ranges::contains(aux_, Index::null) &&
                     "Tensor ctor: found null aux indices");
      // check for duplicates
      {
        auto assert_that_contains_no_duplicates =
            [](const auto &indices, [[maybe_unused]] const char *id) -> void {
          // sort via ptrs
          auto index_ptrs = indices |
                            ranges::views::transform(
                                [&](const Index &index) { return &index; }) |
                            ranges::to<container::svector<Index const *>>;
          ranges::sort(index_ptrs,
                       [](Index const *l, Index const *r) { return *l < *r; });
          SEQUANT_ASSERT(
              ranges::adjacent_find(index_ptrs,
                                    [](Index const *l, Index const *r) {
                                      // N.B. multiple null indices OK
                                      return *l == *r && *l != Index::null;
                                    }) == index_ptrs.end() &&
              (std::string("Tensor ctor: duplicate ") + id + " indices")
                  .c_str());
        };
        assert_that_contains_no_duplicates(bra_, "bra");
        assert_that_contains_no_duplicates(ket_, "ket");
        assert_that_contains_no_duplicates(aux_, "aux");
      }
    }  // if constexpr (assert_enabled())
  }

  /// put slots/slot bundles in canonical order:
  /// - if tensor is asymmetric but particle symmetric make sure
  ///   braket bundles are first, then bra-only braket bundles (paired with
  ///   empty ket slots or unpaired if there are no unpaired ket slots) then, if
  ///   any, ket-only braket bundles (unpaired).
  void canonicalize_slots() {
    // if tensor is particle symmetric make sure
    // braket bundles are first, then bra-only, then ket-only
    if (symmetry() == Symmetry::Nonsymm &&
        column_symmetry() == ColumnSymmetry::Symm) {
      const bool have_empty_slots =
          bra_rank() != bra_net_rank() || ket_rank() != ket_net_rank();
      if (have_empty_slots) {
        // the variance of a slot moves with its index
        const SlotVariances variances = slot_variances();
        SlotVariances canonical_variances{.aux = variances.aux};
        const bool has_variances = variances.specified();
        auto move_variance = [has_variances](
                                 SlotVarianceList &to, std::size_t to_slot,
                                 SlotVarianceList from, std::size_t from_slot) {
          if (has_variances) to.set(to_slot, from[from_slot]);
        };
        decltype(bra_)::value_type canonical_bra_;
        canonical_bra_.reserve(bra_.size());
        decltype(ket_)::value_type canonical_ket_;
        canonical_ket_.reserve(ket_.size());
        // push all braket bundles first
        for (std::size_t p = 0; p != std::min(bra_rank(), ket_rank()); ++p) {
          const auto nonempty_bra = bra_[p].nonnull();
          const auto nonempty_ket = ket_[p].nonnull();
          assert(nonempty_bra ||
                 nonempty_ket);  // validate_indices() checked this
          if (nonempty_bra && nonempty_ket) {
            // we know that no empty braket bundles exist, so move the indices
            // out
            move_variance(canonical_variances.bra, canonical_bra_.size(),
                          variances.bra, p);
            move_variance(canonical_variances.ket, canonical_ket_.size(),
                          variances.ket, p);
            canonical_bra_.emplace_back(std::move(bra_[p]));
            canonical_ket_.push_back(std::move(ket_[p]));
          }
        }

        std::size_t num_bra_indices = canonical_bra_.size();
        std::size_t num_ket_indices = canonical_ket_.size();
        for (std::size_t p = 0; p != bra_.size(); ++p) {
          Index &idx = bra_[p];
          if (idx.nonnull()) {
            move_variance(canonical_variances.bra, canonical_bra_.size(),
                          variances.bra, p);
            canonical_bra_.emplace_back(std::move(idx));
            ++num_bra_indices;
            canonical_ket_.emplace_back(Index::null);
          }
        }
        for (std::size_t p = 0; p != ket_.size(); ++p) {
          Index &idx = ket_[p];
          if (idx.nonnull()) {
            move_variance(canonical_variances.ket, canonical_ket_.size(),
                          variances.ket, p);
            canonical_ket_.emplace_back(std::move(idx));
            ++num_ket_indices;
          }
        }
        // done, assert that all nonnull indices moved out
        assert(ranges::count_if(
                   bra_, [](const Index &idx) { return idx.nonnull(); }) == 0);
        ;
        assert(ranges::count_if(
                   ket_, [](const Index &idx) { return idx.nonnull(); }) == 0);
        ;
        if (has_variances)
          slot_variances_ = detail::intern(canonical_variances);
        bra_ = sequant::bra(std::move(canonical_bra_));
        ket_ = sequant::ket(std::move(canonical_ket_));
        bra_net_rank_ = to_net_rank(num_bra_indices);
        ket_net_rank_ = to_net_rank(num_ket_indices);
      }
    }
    drop_variances_of_empty_slots();
  }

  /// an empty slot has no variance, so that a tensor does not depend on how
  /// the variances of its empty slots were given
  void drop_variances_of_empty_slots() {
    if (!slot_variances_) return;
    SlotVariances variances = *slot_variances_;
    auto drop = [](SlotVarianceList &list, const auto &slots) {
      for (std::size_t p = 0; p != slots.size(); ++p)
        if (!slots[p].nonnull() && list[p] != SlotVariance::Unspecified)
          list.set(p, SlotVariance::Unspecified);
    };
    drop(variances.bra, bra_);
    drop(variances.ket, ket_);
    drop(variances.aux, aux_);
    if (variances != *slot_variances_)
      slot_variances_ = detail::intern(variances);
  }

  /// the five symmetry attributes of a Tensor, fully resolved (no defaulting
  /// left to do)
  struct ResolvedSymmetries {
    Symmetry symmetry;
    BraKetSymmetry braket_symmetry;
    Hermiticity hermiticity;
    ConjugationParity conjugation_parity;
    ColumnSymmetry column_symmetry;
    KramersSymmetry kramers_symmetry;
    /// whether #column_symmetry was spelled out by the caller rather than
    /// defaulted; see check_symmetries()
    bool column_symmetry_specified;
    /// whether #symmetry was spelled out by the caller rather than defaulted;
    /// see check_symmetries()
    bool symmetry_specified;
    SlotVariances variance;
  };

  /// Resolves the (possibly unspecified) symmetry attributes of a tensor.
  /// - #BraKetSymmetry is a *derived* property: if not given explicitly it is
  ///   computed from the (explicit or default) #Hermiticity and
  ///   #ConjugationParity and the tensor's @p base_fld via
  ///   to_braket_symmetry().
  /// - an explicitly given #BraKetSymmetry is accepted only where the traits
  ///   derive it: the traits that are given are used as given, and the
  ///   missing ones are back-filled with the values that reproduce the pin
  ///   (the first parity of Even, Odd, None and, for it, the first of
  ///   Hermitian, AntiHermitian, NonHermitian that does), so that deriving
  ///   the exchange symmetry from the
  ///   traits again reproduces what was given. A pin no trait combination
  ///   derives over @p base_fld (Symm or Antisymm over a complex basis, where
  ///   the exchange relates an array to its conjugate) is refused: such an
  ///   array is real, and a real array is declared through the basis field.
  ///   A Kronecker delta's symmetries are resolved over a real basis whatever
  ///   its slots' field (see symmetry_field()).
  /// - #Symmetry, #Hermiticity, #ConjugationParity, #ColumnSymmetry and
  ///   #KramersSymmetry fall back to the *fixed* library defaults in
  ///   Tensor::Defaults -- the safest, fully non-symmetric / non-Hermitian
  ///   choice -- when not specified.
  /// @param syms the (partially specified) symmetry pack
  /// @param base_fld the tensor's #base_field, used to derive the
  ///        #BraKetSymmetry from the #Hermiticity and #ConjugationParity
  /// @throw Exception if the given #BraKetSymmetry is not derivable from the
  ///        given traits over @p base_fld
  /// @note Programmatic Tensor construction never consults the default
  ///       sequant::Context: the meaning of a ctor call is independent of
  ///       ambient global state (so it is predictable and lock-free). Only the
  ///       deserializer honors the Context-level symmetry defaults, since it is
  ///       the boundary that turns under-specified external input into tensors;
  ///       domains that need a different programmatic default (e.g. mbpt, whose
  ///       tensors are particle/column-symmetric) pass it explicitly.
  static ResolvedSymmetries resolve_symmetries(const TensorSymmetries &syms,
                                               Field base_fld) {
    const Symmetry s_resolved = syms.perm.value_or(Defaults::symmetry);
    const ColumnSymmetry ps_resolved =
        syms.column.value_or(Defaults::column_symmetry);
    const KramersSymmetry ks_resolved =
        syms.kramers.value_or(Defaults::kramers_symmetry);
    if (!syms.braket.has_value()) {
      const Hermiticity h = syms.hermiticity.value_or(Defaults::hermiticity);
      const ConjugationParity k =
          syms.conjugation_parity.value_or(Defaults::conjugation_parity);
      return {s_resolved,
              to_braket_symmetry(h, k, base_fld),
              h,
              k,
              ps_resolved,
              ks_resolved,
              syms.column.has_value(),
              syms.perm.has_value(),
              syms.variance};
    }
    // an explicit exchange symmetry: search the traits that derive it, the
    // given ones fixed
    constexpr std::array hermiticities{Hermiticity::Hermitian,
                                       Hermiticity::AntiHermitian,
                                       Hermiticity::NonHermitian};
    constexpr std::array parities{ConjugationParity::Even,
                                  ConjugationParity::Odd,
                                  ConjugationParity::None};
    for (const auto k : parities) {
      if (syms.conjugation_parity.has_value() && k != *syms.conjugation_parity)
        continue;
      for (const auto h : hermiticities) {
        if (syms.hermiticity.has_value() && h != *syms.hermiticity) continue;
        if (to_braket_symmetry(h, k, base_fld) == *syms.braket)
          return {s_resolved,
                  *syms.braket,
                  h,
                  k,
                  ps_resolved,
                  ks_resolved,
                  syms.column.has_value(),
                  syms.perm.has_value(),
                  syms.variance};
      }
    }
    const auto name = [](BraKetSymmetry b) -> const char * {
      switch (b) {
        case BraKetSymmetry::Symm:
          return "Symm";
        case BraKetSymmetry::Conjugate:
          return "Conjugate";
        case BraKetSymmetry::Nonsymm:
          return "Nonsymm";
        case BraKetSymmetry::Antisymm:
          return "Antisymm";
        case BraKetSymmetry::AntiConjugate:
          return "AntiConjugate";
      }
      SEQUANT_UNREACHABLE;
    };
    throw Exception(
        std::string("Tensor: BraKetSymmetry::") + name(*syms.braket) +
        " is not derivable from " +
        (syms.hermiticity.has_value() || syms.conjugation_parity.has_value()
             ? "the given traits"
             : "any hermiticity and conjugation parity") +
        " over a " + (base_fld == Field::Real ? "real" : "complex") +
        " basis; declare the basis real (IndexBasisRegistry::field) if "
        "the array is real, or declare the Hermiticity trait (the H/A letter "
        "of a serialized symmetry annotation) instead of pinning the "
        "exchange symmetry");
  }

  /// @return the field the symmetries of a tensor labeled @p label are
  ///         resolved over, given the @p base_fld of its slots: Field::Real for
  ///         the Kronecker delta, which is 0 or 1 in any basis and hence a real
  ///         array, @p base_fld for any other tensor
  /// @param label the label, with or without trailing state marks
  template <basic_string_convertible S>
  static Field symmetry_field(const S &label, Field base_fld) {
    if (base_fld == Field::Real) return base_fld;
    auto bare = toUtf16(label);
    split_state_marks(bare);
    return bare == reserved::kronecker_label() ? Field::Real : base_fld;
  }

  /// @return the elementwise ConjugationSymmetry an array of @p parity would
  ///         have over the current bra_/ket_, or Nonsymm for a tensor with no
  ///         bra/ket slot at all
  /// @note the aux slots take no part: they are array-like, with no
  ///       primal/dual pairing, so they carry no basis over which the
  ///       conjugation relation could be stated. A tensor without bra/ket
  ///       slots has no such basis either, so it asserts no conjugation
  ///       symmetry rather than borrowing a vacuously real field.
  ConjugationSymmetry conjugation_symmetry_of(ConjugationParity parity) const {
    const auto has_slot = [](const auto &indices) {
      for (const Index &idx : indices)
        if (idx) return true;
      return false;
    };
    if (!has_slot(bra_) && !has_slot(ket_)) return ConjugationSymmetry::Nonsymm;
    return to_conjugation_symmetry(parity,
                                   symmetry_field(label_, base_field()));
  }

  /// @return the elementwise ConjugationSymmetry derived from
  ///         conjugation_parity_ over the current bra_/ket_
  ConjugationSymmetry derive_conjugation_symmetry() const {
    return conjugation_symmetry_of(conjugation_parity_);
  }

  // fully-resolved terminal ctor (range form)
  template <basic_string_convertible S, range_of_castables_to_index IndexRange1,
            range_of_castables_to_index IndexRange2,
            range_of_castables_to_index IndexRange3>
  Tensor(S &&label, const bra<IndexRange1> &bra_indices,
         const ket<IndexRange2> &ket_indices,
         const aux<IndexRange3> &aux_indices, reserved_tag,
         ResolvedSymmetries rsym)
      : label_(toUtf16(std::forward<S>(label))),
        bra_(make_indices(bra_indices)),
        ket_(make_indices(ket_indices)),
        aux_(make_indices<aux_container_type>(aux_indices)),
        bra_net_rank_(to_net_rank(ranges::count_if(
            bra_, [](const Index &idx) { return static_cast<bool>(idx); }))),
        ket_net_rank_(to_net_rank(ranges::count_if(
            ket_, [](const Index &idx) { return static_cast<bool>(idx); }))),
        symmetry_(rsym.symmetry),
        braket_symmetry_(rsym.braket_symmetry),
        hermiticity_(rsym.hermiticity),
        conjugation_parity_(rsym.conjugation_parity),
        column_symmetry_(rsym.column_symmetry),
        kramers_symmetry_(rsym.kramers_symmetry),
        slot_variances_(detail::intern(fit_variances(rsym.variance))) {
    // the conjugation symmetry is resolved before the label's marks are
    // adopted: normalizing the states reads it
    conjugation_symmetry_ = derive_conjugation_symmetry();
    adopt_marks();
    validate_indices();
    check_symmetries(rsym.column_symmetry_specified, rsym.symmetry_specified);
    canonicalize_slots();
  }

  // fully-resolved terminal ctor (move form)
  template <basic_string_convertible S>
  Tensor(S &&label, bra<index_container_type> &&bra_indices,
         ket<index_container_type> &&ket_indices,
         aux<aux_container_type> &&aux_indices, reserved_tag,
         ResolvedSymmetries rsym)
      : label_(toUtf16(std::forward<S>(label))),
        bra_(std::move(bra_indices)),
        ket_(std::move(ket_indices)),
        aux_(std::move(aux_indices)),
        bra_net_rank_(to_net_rank(ranges::count_if(
            bra_, [](const Index &idx) { return static_cast<bool>(idx); }))),
        ket_net_rank_(to_net_rank(ranges::count_if(
            ket_, [](const Index &idx) { return static_cast<bool>(idx); }))),
        symmetry_(rsym.symmetry),
        braket_symmetry_(rsym.braket_symmetry),
        hermiticity_(rsym.hermiticity),
        conjugation_parity_(rsym.conjugation_parity),
        column_symmetry_(rsym.column_symmetry),
        kramers_symmetry_(rsym.kramers_symmetry),
        slot_variances_(detail::intern(fit_variances(rsym.variance))) {
    // the conjugation symmetry is resolved before the label's marks are
    // adopted: normalizing the states reads it
    conjugation_symmetry_ = derive_conjugation_symmetry();
    adopt_marks();
    validate_indices();
    check_symmetries(rsym.column_symmetry_specified, rsym.symmetry_specified);
    canonicalize_slots();
  }

  // defaulting reserved-tag ctor (range form)
  template <basic_string_convertible S, range_of_castables_to_index IndexRange1,
            range_of_castables_to_index IndexRange2,
            range_of_castables_to_index IndexRange3>
  Tensor(S &&label, const bra<IndexRange1> &bra_indices,
         const ket<IndexRange2> &ket_indices,
         const aux<IndexRange3> &aux_indices, reserved_tag,
         const TensorSymmetries &syms = {})
      : Tensor(
            std::forward<S>(label), bra_indices, ket_indices, aux_indices,
            reserved_tag{},
            resolve_symmetries(
                syms, symmetry_field(label, sequant::base_field(
                                                make_indices(bra_indices),
                                                make_indices(ket_indices))))) {}

  // defaulting reserved-tag ctor (move form)
  template <basic_string_convertible S>
  Tensor(S &&label, bra<index_container_type> &&bra_indices,
         ket<index_container_type> &&ket_indices,
         aux<aux_container_type> &&aux_indices, reserved_tag,
         const TensorSymmetries &syms = {})
      // base_field() takes its arguments by value and the indices are moved
      // only in the delegated ctor's member-init list, so this reads them
      // intact
      : Tensor(
            std::forward<S>(label), std::move(bra_indices),
            std::move(ket_indices), std::move(aux_indices), reserved_tag{},
            resolve_symmetries(
                syms, symmetry_field(label, sequant::base_field(
                                                bra_indices, ket_indices)))) {}

 public:
  /// constructs an uninitialized Tensor
  /// @sa Tensor::operator bool()
  Tensor() = default;
  virtual ~Tensor();

  // clang-format off
  /// @name nontrivial constructors
  /// @note if `SEQUANT_ASSERT_ENABLED` is `#define`d and invalid combinations of indices are found, these will assert via SEQUANT_ASSERT that these conditions do not occur:
  /// - null indices are found in any slot of antisymmetric bra or ket (it's not clear what permutation of 2 empty slots is supposed to do in general)
  /// - null indices are found in any slot of symmetric bra or ket: can assign consistent semantics if have empty slots in the shorter of the bra/ket, but not clear if there is a use case that demands this
  /// - null indices are found in both slots of bra-ket slot pairs (meaning is unclear)
  /// - null indices are found in any aux slot (why would empty slots be needed?)
  /// - asymmetric tensor has a bra/ket slot without a matching ket/bra slot; this is primarily to make operations (such as canonicalization) easier on such tensors; null indices can be used to ensure complete bra/ket bundles in asymmetric tensors
  /// - duplicate indices are found within bra, within ket, or within aux (but same index can appear in bra and ket, for example).
  /// @{
  // clang-format on

  /// @param label the tensor label
  /// @param bra_indices list of bra indices (or objects that can be converted
  /// to indices)
  /// @param ket_indices list of ket indices (or objects that can be converted
  /// to indices)
  /// @param s bra/ket permutational symmetry; if unset (`std::nullopt`),
  /// defaults to Tensor::Defaults::symmetry (#Symmetry::Nonsymm)
  /// @param bks_opt symmetry under bra-ket exchange; if unset (`std::nullopt`)
  /// it is *derived* from the default Tensor::Defaults::hermiticity
  /// (#Hermiticity::NonHermitian), i.e. #BraKetSymmetry::Nonsymm
  /// @param ps particle- (column-) exchange symmetry; if unset
  /// (`std::nullopt`), defaults to Tensor::Defaults::column_symmetry
  /// (#ColumnSymmetry::Nonsymm)
  /// @param ks Kramers (time-reversal) symmetry; defaults to
  /// Tensor::Defaults::kramers_symmetry (#KramersSymmetry::Nonsymm)
  template <basic_string_convertible S, range_of_castables_to_index IndexRange1,
            range_of_castables_to_index IndexRange2>
  Tensor(S &&label, const bra<IndexRange1> &bra_indices,
         const ket<IndexRange2> &ket_indices,
         std::optional<Symmetry> s = std::nullopt,
         std::optional<BraKetSymmetry> bks_opt = std::nullopt,
         std::optional<ColumnSymmetry> ps = std::nullopt,
         KramersSymmetry ks = KramersSymmetry::Nonsymm)
      : Tensor(std::forward<S>(label), bra_indices, ket_indices, sequant::aux{},
               reserved_tag{},
               TensorSymmetries{
                   .perm = s, .braket = bks_opt, .column = ps, .kramers = ks}) {
    assert_nonreserved_label(label_);
  }

  /// @param label the tensor label
  /// @param bra_indices list of bra indices (or objects that can be converted
  /// to indices)
  /// @param ket_indices list of ket indices (or objects that can be converted
  /// to indices)
  /// @param aux_indices list of aux indices (or objects that can be
  /// converted to indices)
  /// @param s bra/ket permutational symmetry; if unset (`std::nullopt`),
  /// defaults to Tensor::Defaults::symmetry (#Symmetry::Nonsymm)
  /// @param bks_opt symmetry under bra-ket exchange; if unset (`std::nullopt`)
  /// it is *derived* from the default Tensor::Defaults::hermiticity
  /// (#Hermiticity::NonHermitian), i.e. #BraKetSymmetry::Nonsymm
  /// @param ps particle- (column-) exchange symmetry; if unset
  /// (`std::nullopt`), defaults to Tensor::Defaults::column_symmetry
  /// (#ColumnSymmetry::Nonsymm)
  /// @param ks Kramers (time-reversal) symmetry; defaults to
  /// Tensor::Defaults::kramers_symmetry (#KramersSymmetry::Nonsymm)
  template <basic_string_convertible S, range_of_castables_to_index IndexRange1,
            range_of_castables_to_index IndexRange2,
            range_of_castables_to_index IndexRange3>
  Tensor(S &&label, const bra<IndexRange1> &bra_indices,
         const ket<IndexRange2> &ket_indices,
         const aux<IndexRange3> &aux_indices,
         std::optional<Symmetry> s = std::nullopt,
         std::optional<BraKetSymmetry> bks_opt = std::nullopt,
         std::optional<ColumnSymmetry> ps = std::nullopt,
         KramersSymmetry ks = KramersSymmetry::Nonsymm)
      : Tensor(std::forward<S>(label), bra_indices, ket_indices, aux_indices,
               reserved_tag{},
               TensorSymmetries{
                   .perm = s, .braket = bks_opt, .column = ps, .kramers = ks}) {
    assert_nonreserved_label(label_);
  }

  /// @param label the tensor label
  /// @param bra_indices list of bra indices (or objects that can be converted
  /// to indices)
  /// @param ket_indices list of ket indices (or objects that can be converted
  /// to indices)
  /// @param s bra/ket permutational symmetry; if unset (`std::nullopt`),
  /// defaults to Tensor::Defaults::symmetry (#Symmetry::Nonsymm)
  /// @param bks_opt symmetry under bra-ket exchange; if unset (`std::nullopt`)
  /// it is *derived* from the default Tensor::Defaults::hermiticity
  /// (#Hermiticity::NonHermitian), i.e. #BraKetSymmetry::Nonsymm
  /// @param ps particle- (column-) exchange symmetry; if unset
  /// (`std::nullopt`), defaults to Tensor::Defaults::column_symmetry
  /// (#ColumnSymmetry::Nonsymm)
  /// @param ks Kramers (time-reversal) symmetry; defaults to
  /// Tensor::Defaults::kramers_symmetry (#KramersSymmetry::Nonsymm)
  template <basic_string_convertible S>
  Tensor(S &&label, bra<index_container_type> &&bra_indices,
         ket<index_container_type> &&ket_indices,
         std::optional<Symmetry> s = std::nullopt,
         std::optional<BraKetSymmetry> bks_opt = std::nullopt,
         std::optional<ColumnSymmetry> ps = std::nullopt,
         KramersSymmetry ks = KramersSymmetry::Nonsymm)
      : Tensor(std::forward<S>(label), std::move(bra_indices),
               std::move(ket_indices), sequant::aux{}, reserved_tag{},
               TensorSymmetries{
                   .perm = s, .braket = bks_opt, .column = ps, .kramers = ks}) {
    assert_nonreserved_label(label_);
  }

  /// @param label the tensor label
  /// @param bra_indices list of bra indices (or objects that can be converted
  /// to indices)
  /// @param ket_indices list of ket indices (or objects that can be converted
  /// to indices)
  /// @param aux_indices list of aux indices (or objects that can be
  /// converted to indices)
  /// @param s bra/ket permutational symmetry; if unset (`std::nullopt`),
  /// defaults to Tensor::Defaults::symmetry (#Symmetry::Nonsymm)
  /// @param bks_opt symmetry under bra-ket exchange; if unset (`std::nullopt`)
  /// it is *derived* from the default Tensor::Defaults::hermiticity
  /// (#Hermiticity::NonHermitian), i.e. #BraKetSymmetry::Nonsymm
  /// @param ps particle- (column-) exchange symmetry; if unset
  /// (`std::nullopt`), defaults to Tensor::Defaults::column_symmetry
  /// (#ColumnSymmetry::Nonsymm)
  /// @param ks Kramers (time-reversal) symmetry; defaults to
  /// Tensor::Defaults::kramers_symmetry (#KramersSymmetry::Nonsymm)
  template <basic_string_convertible S>
  Tensor(S &&label, bra<index_container_type> &&bra_indices,
         ket<index_container_type> &&ket_indices,
         aux<aux_container_type> &&aux_indices,
         std::optional<Symmetry> s = std::nullopt,
         std::optional<BraKetSymmetry> bks_opt = std::nullopt,
         std::optional<ColumnSymmetry> ps = std::nullopt,
         KramersSymmetry ks = KramersSymmetry::Nonsymm)
      : Tensor(std::forward<S>(label), std::move(bra_indices),
               std::move(ket_indices), std::move(aux_indices), reserved_tag{},
               TensorSymmetries{
                   .perm = s, .braket = bks_opt, .column = ps, .kramers = ks}) {
    assert_nonreserved_label(label_);
  }

  /// @name field-agnostic constructors
  /// Specify the abstract #Hermiticity rather than the #BraKetSymmetry; the
  /// latter is *derived* by resolving the former against the tensor's
  /// #base_field (the OR of its bra/ket indices' IndexBasis::field(); see
  /// to_braket_symmetry). Prefer these when the tensor's adjoint symmetry is a
  /// physical fact independent of whether the computation is real or complex
  /// (e.g. integrals are Hermitian, amplitudes are not).
  /// @{

  /// @param label the tensor label
  /// @param bra_indices list of bra indices
  /// @param ket_indices list of ket indices
  /// @param s bra/ket permutational symmetry
  /// @param h the abstract symmetry under (Hermitian) adjoint; the observable
  /// #BraKetSymmetry is derived from this and the tensor's #base_field
  /// @param ps particle- (column-) exchange symmetry; if unset
  /// (`std::nullopt`), defaults to Tensor::Defaults::column_symmetry
  /// (#ColumnSymmetry::Nonsymm)
  /// @param ks Kramers (time-reversal) symmetry; defaults to
  /// Tensor::Defaults::kramers_symmetry (#KramersSymmetry::Nonsymm)
  template <basic_string_convertible S, range_of_castables_to_index IndexRange1,
            range_of_castables_to_index IndexRange2>
  Tensor(S &&label, const bra<IndexRange1> &bra_indices,
         const ket<IndexRange2> &ket_indices, Symmetry s, Hermiticity h,
         std::optional<ColumnSymmetry> ps = std::nullopt,
         KramersSymmetry ks = KramersSymmetry::Nonsymm)
      // braket_symmetry_ must be derived from h before canonicalize_slots()
      // runs, so let the reserved-tag ctor do it
      : Tensor(std::forward<S>(label), bra_indices, ket_indices, sequant::aux{},
               reserved_tag{},
               TensorSymmetries{
                   .perm = s, .hermiticity = h, .column = ps, .kramers = ks}) {
    assert_nonreserved_label(label_);
  }

  /// @param label the tensor label
  /// @param bra_indices list of bra indices
  /// @param ket_indices list of ket indices
  /// @param aux_indices list of aux indices
  /// @param s bra/ket permutational symmetry
  /// @param h the abstract symmetry under (Hermitian) adjoint; the observable
  /// #BraKetSymmetry is derived from this and the tensor's #base_field
  /// @param ps particle- (column-) exchange symmetry; if unset
  /// (`std::nullopt`), defaults to Tensor::Defaults::column_symmetry
  /// (#ColumnSymmetry::Nonsymm)
  /// @param ks Kramers (time-reversal) symmetry; defaults to
  /// Tensor::Defaults::kramers_symmetry (#KramersSymmetry::Nonsymm)
  template <basic_string_convertible S, range_of_castables_to_index IndexRange1,
            range_of_castables_to_index IndexRange2,
            range_of_castables_to_index IndexRange3>
  Tensor(S &&label, const bra<IndexRange1> &bra_indices,
         const ket<IndexRange2> &ket_indices,
         const aux<IndexRange3> &aux_indices, Symmetry s, Hermiticity h,
         std::optional<ColumnSymmetry> ps = std::nullopt,
         KramersSymmetry ks = KramersSymmetry::Nonsymm)
      // braket_symmetry_ must be derived from h before canonicalize_slots()
      // runs, so let the reserved-tag ctor do it
      : Tensor(std::forward<S>(label), bra_indices, ket_indices, aux_indices,
               reserved_tag{},
               TensorSymmetries{
                   .perm = s, .hermiticity = h, .column = ps, .kramers = ks}) {
    assert_nonreserved_label(label_);
  }

  /// @}

  /// @name named-parameter symmetry constructors
  /// Specify the tensor's symmetries as a single TensorSymmetries pack (the
  /// named-parameter idiom) rather than positional arguments; unset fields fall
  /// back to the fixed library defaults. Convenient for reusing one symmetry
  /// pack (e.g. a per-TU default) across many construction sites.
  /// @{

  /// @param label the tensor label
  /// @param bra_indices list of bra indices
  /// @param ket_indices list of ket indices
  /// @param syms the (partially specified) symmetry pack
  template <basic_string_convertible S, range_of_castables_to_index IndexRange1,
            range_of_castables_to_index IndexRange2>
  Tensor(S &&label, const bra<IndexRange1> &bra_indices,
         const ket<IndexRange2> &ket_indices, TensorSymmetries syms)
      : Tensor(std::forward<S>(label), bra_indices, ket_indices, sequant::aux{},
               reserved_tag{}, syms) {
    assert_nonreserved_label(label_);
  }

  /// @param label the tensor label
  /// @param bra_indices list of bra indices
  /// @param ket_indices list of ket indices
  /// @param aux_indices list of aux indices
  /// @param syms the (partially specified) symmetry pack
  template <basic_string_convertible S, range_of_castables_to_index IndexRange1,
            range_of_castables_to_index IndexRange2,
            range_of_castables_to_index IndexRange3>
  Tensor(S &&label, const bra<IndexRange1> &bra_indices,
         const ket<IndexRange2> &ket_indices,
         const aux<IndexRange3> &aux_indices, TensorSymmetries syms)
      : Tensor(std::forward<S>(label), bra_indices, ket_indices, aux_indices,
               reserved_tag{}, syms) {
    assert_nonreserved_label(label_);
  }

  /// @param label the tensor label
  /// @param bra_indices list of bra indices
  /// @param ket_indices list of ket indices
  /// @param syms the (partially specified) symmetry pack
  template <basic_string_convertible S>
  Tensor(S &&label, bra<index_container_type> &&bra_indices,
         ket<index_container_type> &&ket_indices, TensorSymmetries syms)
      : Tensor(std::forward<S>(label), std::move(bra_indices),
               std::move(ket_indices), sequant::aux{}, reserved_tag{}, syms) {
    assert_nonreserved_label(label_);
  }

  /// @param label the tensor label
  /// @param bra_indices list of bra indices
  /// @param ket_indices list of ket indices
  /// @param aux_indices list of aux indices
  /// @param syms the (partially specified) symmetry pack
  template <basic_string_convertible S>
  Tensor(S &&label, bra<index_container_type> &&bra_indices,
         ket<index_container_type> &&ket_indices,
         aux<aux_container_type> &&aux_indices, TensorSymmetries syms)
      : Tensor(std::forward<S>(label), std::move(bra_indices),
               std::move(ket_indices), std::move(aux_indices), reserved_tag{},
               syms) {
    assert_nonreserved_label(label_);
  }

  /// @}

  /// @return true if the Tensor is initialized
  explicit operator bool() const { return !label_.empty(); }

  /// @return "core" label of the tensor
  std::wstring_view label() const override { return label_; }
  /// @param label the new label; trailing marks (`⁺`, `꙳`) in @p label
  ///        replace the states, exactly as in the constructors, while a label
  ///        without marks keeps them; callers that only rename must not pass
  ///        a label ending in a mark.
  /// @throw Exception if the marks' normalization consumes a sign (see
  ///        adopt_marks()), if the bare label is a reserved density label
  ///        (see reserved::density_labels()) and this lacks its defining
  ///        symmetries, or if it is the overlap or Kronecker delta label and
  ///        this is not between one bra and one ket index; in each case the
  ///        tensor is left as the call found it
  void set_label(std::wstring label) override {
    // the normalization of a refused mark may have exchanged the bundles
    // before it reported the sign, so the whole slot state is restored
    auto label_before = std::move(label_);
    auto slots_before = slot_snapshot();
    label_ = std::move(label);
    try {
      // the field the symmetries are resolved over depends on the label
      if (symmetry_field(label_, base_field()) !=
          symmetry_field(label_before, base_field()))
        rederive_field_symmetries();
      adopt_marks();
      if (ranges::contains(reserved::density_labels(), label_))
        check_density_symmetries();
      if (label_ == reserved::overlap_label() ||
          label_ == reserved::kronecker_label())
        check_identity_shape();
    } catch (...) {
      label_ = std::move(label_before);
      restore_slots(std::move(slots_before));
      throw;
    }
    reset_hash_value();
  }
  /// @return the bra slot range (empty slots are occupied by null indices)
  const auto &bra() const { return bra_; }
  /// @brief replaces the indices in the bra slots, whose number can change,
  /// then reconciles the field-derived symmetries and the states with the new
  /// slots (see renormalize_after_slot_mutation())
  /// @param indices the new indices, one per slot
  /// @note if every bra slot had the same variance, every new one has it,
  /// however many there are; else slot `i` keeps its variance and a slot that
  /// is added has none
  /// @throw Exception if the normalization consumes a sign, in which case the
  ///        tensor is left as the call found it
  void set_bra(index_container_type indices) {
    auto before = slot_snapshot_if_stateful();
    const auto key_before = slot_key();
    if (slot_variances_) {
      SlotVariances variances = *slot_variances_;
      variances.bra =
          resized_variances(variances.bra, bra_.size(), indices.size());
      slot_variances_ = detail::intern(variances);
    }
    bra_ = sequant::bra(std::move(indices));
    bra_net_rank_ = to_net_rank(
        ranges::count_if(bra_, [](const Index &idx) { return idx.nonnull(); }));
    drop_variances_of_empty_slots();
    reset_hash_value();
    renormalize_after_slot_mutation("set_bra", std::move(before), key_before);
  }
  /// @return the ket slot range (empty slots are occupied by null indices)
  const auto &ket() const { return ket_; }
  /// @brief replaces the indices in the ket slots, whose number can change,
  /// then reconciles the field-derived symmetries and the states with the new
  /// slots (see renormalize_after_slot_mutation())
  /// @param indices the new indices, one per slot
  /// @note if every ket slot had the same variance, every new one has it,
  /// however many there are; else slot `i` keeps its variance and a slot that
  /// is added has none
  /// @throw Exception if the normalization consumes a sign, in which case the
  ///        tensor is left as the call found it
  void set_ket(index_container_type indices) {
    auto before = slot_snapshot_if_stateful();
    const auto key_before = slot_key();
    if (slot_variances_) {
      SlotVariances variances = *slot_variances_;
      variances.ket =
          resized_variances(variances.ket, ket_.size(), indices.size());
      slot_variances_ = detail::intern(variances);
    }
    ket_ = sequant::ket(std::move(indices));
    ket_net_rank_ = to_net_rank(
        ranges::count_if(ket_, [](const Index &idx) { return idx.nonnull(); }));
    drop_variances_of_empty_slots();
    reset_hash_value();
    renormalize_after_slot_mutation("set_ket", std::move(before), key_before);
  }
  /// @return the aux slot range (empty slots are occupied by null indices)
  const auto &aux() const { return aux_; }
  /// @brief replaces the indices in the aux slots, whose number can change; the
  /// field-derived symmetries and the states stay as they are, since the aux
  /// bundle is no part of base_field() and no part of the net ranks (see
  /// renormalize_after_slot_mutation())
  /// @param indices the new indices, one per slot
  /// @note if every aux slot had the same variance, every new one has it,
  /// however many there are; else slot `i` keeps its variance and a slot that
  /// is added has none
  void set_aux(aux_container_type indices) {
    if (slot_variances_) {
      SlotVariances variances = *slot_variances_;
      variances.aux =
          resized_variances(variances.aux, aux_.size(), indices.size());
      slot_variances_ = detail::intern(variances);
    }
    aux_ = sequant::aux(std::move(indices));
    drop_variances_of_empty_slots();
    reset_hash_value();
  }
  /// @return concatenated view of the bra and ket slot ranges
  auto braket() const { return ranges::views::concat(bra_, ket_); }
  /// @return concatenated view of the bra and ket index ranges (i.e., nonempty
  /// slots)
  auto braket_indices() const {
    return ranges::views::filter(
        braket(), [](const Index &idx) { return idx.nonnull(); });
  }
  /// @return concatenated view of all indices of this tensor (bra, ket and
  /// aux)
  auto braketaux() const { return ranges::views::concat(bra_, ket_, aux_); }
  /// @return view of all slots, whatever their types, bra then ket then aux,
  /// each an IndexSlot that refers to the Index in the slot (null if the slot
  /// is empty) and converts to it
  auto slots() const {
    return detail::index_slots(bra_, ket_, aux_, slot_variances());
  }
  /// @return concatenated view of all nonnull indices of this tensor (bra, ket
  /// and aux)
  auto braketaux_indices() const {
    return ranges::views::filter(
        braketaux(), [](const Index &idx) { return idx.nonnull(); });
  }
  /// @return concatenated view of all nonnull indices of this tensor
  auto indices() const {
    return ranges::views::filter(
        ranges::views::concat(bra_, ket_, aux_),
        [](const Index &idx) { return idx.nonnull(); });
  }
  /// @return view of the bra+ket slots
  /// @note this is to work around broken lookup rules
  auto const_braket() const { return this->braket(); }
  /// @return view of the bra+ket indices
  /// @note this is to work around broken lookup rules
  auto const_braket_indices() const { return this->braket_indices(); }
  /// @return const view of all slots
  /// @note this is to work around broken lookup rules
  auto const_braketaux() const { return this->braketaux(); }
  /// @return const view of all slots
  /// @note this is to work around broken lookup rules
  auto const_slots() const { return this->slots(); }
  /// @return const view of all indices
  /// @note this is to work around broken lookup rules
  auto const_braketaux_indices() const { return this->braketaux_indices(); }
  /// @return const view of all indices
  /// @note this is to work around broken lookup rules
  auto const_indices() const { return this->indices(); }
  /// Returns the Symmetry object describing the symmetry of the bra and ket of
  /// the Tensor, i.e. what effect swapping indices in positions @c i  and @c j
  /// in <em>either bra or ket</em> has on the elements of the Tensor;
  /// Tensor's are <em>always assumed</em> to be particle-symmetric, i.e.
  /// swapping indices in positions @c i and @c j in <b>both bra and ket</b>;
  /// The allowed values are Symmetry::Symm, Symmetry::Antisymm, and
  /// Symmetry::Nonsymm
  /// @return the Symmetry object describing the symmetry of the bra and ket of
  /// the Tensor.
  Symmetry symmetry() const { return symmetry_; }
  /// @return the BraKetSymmetry object describing the symmetry of the Tensor
  /// under exchange of bra and ket.
  /// @note this is the *derived* observable; it is the composition of the
  /// (field-agnostic) #hermiticity and #conjugation_parity with this
  /// tensor's #base_field, resolved when this Tensor was constructed (see
  /// to_braket_symmetry).
  BraKetSymmetry braket_symmetry() const { return braket_symmetry_; }
  /// @return the Hermiticity object describing the (field-agnostic) symmetry of
  /// the abstract tensor under (Hermitian) adjoint.
  /// @sa braket_symmetry()
  Hermiticity hermiticity() const { return hermiticity_; }
  /// @return the trait of the represented operator under complex conjugation
  ConjugationParity conjugation_parity() const { return conjugation_parity_; }
  /// @return the elementwise conjugation symmetry of this array, derived at
  ///         construction from conjugation_parity() and base_field() (the
  ///         bra/ket slots only; aux slots are array-like and pair nothing).
  ///         A tensor without bra/ket slots has no basis for the relation to
  ///         be stated over and asserts none: Nonsymm.
  ConjugationSymmetry conjugation_symmetry() const {
    return conjugation_symmetry_;
  }
  /// @return the conjugation symmetry this tensor would have with parity
  ///         Even: Nonsymm without bra/ket slots, else
  ///         to_conjugation_symmetry(Even, base_field())
  /// @note the default a reader compares against to tell whether this
  ///       tensor's conjugation symmetry says anything of its own
  /// @sa conjugation_symmetry()
  ConjugationSymmetry even_parity_conjugation_symmetry() const {
    return conjugation_symmetry_of(ConjugationParity::Even);
  }
  /// @return the base scalar Field of this tensor: the OR of its bra/ket
  /// indices' IndexBasis::field() (Complex dominates). Together with
  /// #hermiticity and #conjugation_parity it determines #braket_symmetry.
  /// @sa sequant::base_field, IndexBasis::field
  Field base_field() const { return sequant::base_field(bra_, ket_); }
  /// @return the ColumnSymmetry object describing the symmetry of the Tensor
  /// under exchange of _columns_ (i.e., pairs of matching {bra[i],ket[i]}
  /// slot bundles).
  ColumnSymmetry column_symmetry() const { return column_symmetry_; }
  KramersSymmetry kramers_symmetry() const { return kramers_symmetry_; }
  /// sets the Kramers (time-reversal) symmetry attribute
  void set_kramers_symmetry(KramersSymmetry ks) {
    kramers_symmetry_ = ks;
    reset_hash_value();
  }
  /// @return the traits, for rebuilding this tensor with other slots; the
  ///         field-dependent symmetries are derived again from them
  /// @note #TensorSymmetries::variance is left unspecified: the variances
  ///       belong to the slots, so the caller states those of the new slots
  ///       (see slot_variances() and slot_variances_of())
  /// @note no #TensorSymmetries::braket is pinned: the traits always derive
  ///       the stored exchange symmetry (resolve_symmetries() accepts no
  ///       other), so it is derived again from #hermiticity,
  ///       #conjugation_parity and the new slots' field, which is what
  ///       with_slots() does and what a rebuild onto slots over another field
  ///       needs
  TensorSymmetries symmetries() const {
    return {.perm = symmetry_,
            .hermiticity = hermiticity_,
            .conjugation_parity = conjugation_parity_,
            .column = column_symmetry_,
            .kramers = kramers_symmetry_};
  }

  /// @return number of bra slots (some may be occupied by null indices, hence
  /// this is the gross rank)
  std::size_t bra_rank() const { return bra_.size(); }
  /// @return number of nonnull bra indices (i.e. non-empty slots)
  std::size_t bra_net_rank() const { return bra_net_rank_; }
  /// @return number of ket slots (some may be occupied by null indices, hence
  /// this is the gross rank)
  std::size_t ket_rank() const { return ket_.size(); }
  /// @return number of nonnull ket indices  (i.e. non-empty slots)
  std::size_t ket_net_rank() const { return ket_net_rank_; }
  /// @return number of aux indices
  std::size_t aux_rank() const { return aux_.size(); }
  /// @return the variances of each bra, ket and aux slot
  /// @sa SlotVariance
  SlotVariances slot_variances() const {
    return slot_variances_ ? *slot_variances_ : SlotVariances{};
  }
  /// sets the variance of a nonempty slot
  /// @param type the type of the slot: SlotType::Bra, SlotType::Ket or
  /// SlotType::Aux
  /// @param ordinal the position of the slot among the slots of @p type
  /// @param variance the variance of the slot
  /// @throw Exception if this tensor has no such slot
  void set_slot_variance(SlotType type, std::size_t ordinal,
                         SlotVariance variance) {
    SEQUANT_ENFORCE(
        type == SlotType::Bra || type == SlotType::Ket || type == SlotType::Aux,
        "Tensor::set_slot_variance: not a bra, ket or aux slot");
    SEQUANT_ENFORCE(ordinal < (type == SlotType::Bra   ? bra_.size()
                               : type == SlotType::Ket ? ket_.size()
                                                       : aux_.size()),
                    "Tensor::set_slot_variance: no slot with this ordinal");
    SlotVariances variances = slot_variances();
    SlotVarianceList &list = type == SlotType::Bra   ? variances.bra
                             : type == SlotType::Ket ? variances.ket
                                                     : variances.aux;
    list.set(ordinal, variance);
    slot_variances_ = detail::intern(variances);
    drop_variances_of_empty_slots();
    this->reset_hash_value();
  }
  /// @param bra,ket,aux ranges of the Index objects that the bra, ket and aux
  /// slots of another tensor hold
  /// @return the variances of the slots of that tensor if every index of this
  /// tensor brings the variance of its slot with it
  /// @sa variances_of_indices
  template <typename Bra, typename Ket, typename Aux>
  SlotVariances slot_variances_of(const Bra &bra, const Ket &ket,
                                  const Aux &aux) const {
    if (!slot_variances_) return {};
    return variances_of_indices(slots(), bra, ket, aux);
  }
  /// @return number of slots
  std::size_t num_slots() const {
    return bra_.size() + ket_.size() + aux_.size();
  }
  /// @return number of indices
  std::size_t num_indices() const {
    return std::ranges::count_if(
        braketaux(), [](const Index &idx) { return idx.nonnull(); });
  }
  /// @return number of indices in bra/ket
  /// @throw Exception if bra and ket ranks do not match
  std::size_t rank() const {
    if (bra_rank() != ket_rank()) {
      throw Exception("Tensor::rank(): bra rank != ket rank");
    }
    return bra_rank();
  }

  std::wstring to_latex() const override {
    auto &ctx = get_default_context();
    const auto bkst = ctx.braket_slot_typesetting();

    // either rank > 1 or sum of bra and ket ranks > 1
    // and label is not antisymmetrizer label, since it is already implied
    bool add_bar =
        (bra_rank() == ket_rank() ? rank() > 1 : bra_rank() + ket_rank() > 1) &&
        this->label() != reserved::antisymm_label();

    std::wstring core_label;
    if ((this->symmetry() == Symmetry::Antisymm) && add_bar)
      core_label += L"\\bar{";
    core_label += io::latex::utf_to_string(label_);
    if ((this->symmetry() == Symmetry::Antisymm) && add_bar) core_label += L"}";
    // the states are part of the core label -- `t`, `t⁺` and `t꙳` are
    // different arrays -- and typeset as its superscript
    if (adjointed_ || kconjugated_)
      core_label = L"{" + core_label + L"^{" +
                   sequant::latex_state_marks(adjointed_, kconjugated_) + L"}}";

    const SlotVariances variances = slot_variances();
    switch (bkst) {
      case BraKetSlotTypesetting::Naive: {
        std::wstring result = L"{";
        result += core_label;

        // ket
        result += L"^";
        result += L"{";
        for (std::size_t i = 0; i != ket_.size(); ++i) {
          result += ket_[i] ? to_latex_in_slot(ket_[i], variances.ket[i])
                            : L"\\textvisiblespace";
        }
        result += L"}";

        // bra
        result += L"_";
        result += L"{";
        for (std::size_t i = 0; i != bra_.size(); ++i) {
          result += bra_[i] ? to_latex_in_slot(bra_[i], variances.bra[i])
                            : L"\\textvisiblespace";
        }
        result += L"}";

        // aux
        if (!this->aux_.empty()) {
          result += L"[";
          const aux_container_type &__aux = this->aux();
          for (std::size_t i = 0; i < aux_rank(); ++i) {
            result += to_latex_in_slot(__aux[i], variances.aux[i]);

            if (i + 1 < aux_rank()) {
              result += L",";
            }
          }
          result += L"]";
        }

        result += L"}";
        return result;
      }

      case BraKetSlotTypesetting::TensorPackage: {
        return to_latex_tensor(core_label, this->_bra(), this->_ket(),
                               this->_aux(), /* left_align = */ true,
                               variances);
      }
    }
    abort();  // unreachable
  }

  /// @note a tensor in which an index occurs more than once, protoindices
  /// included, is a tensor network and is canonicalized as one, with the
  /// given options; any other is canonicalized by the default tensor
  /// canonicalizer
  ExprPtr canonicalize(CanonicalizeOptions opts =
                           CanonicalizeOptions::default_options()) override;

  /// @return whether this is the adjoint of the array label() names
  bool adjointed() const { return adjointed_; }
  /// @return the two states as one number, `adjointed | kconjugated << 1`:
  ///         the hash term, the ordering key (`t < t⁺ < t꙳ < t⁺꙳`), the graph
  ///         colour term and the block comparators' key after the label all
  ///         read this one value, so they agree on what the states are
  std::uint8_t states_code() const {
    return static_cast<std::uint8_t>((adjointed_ ? 1 : 0) |
                                     (kconjugated_ ? 2 : 0));
  }
  /// @return whether this is the K-conjugate of the array label() names
  bool kconjugated() const { return kconjugated_; }

  /// @brief the adjoint: exchanges bra and ket, toggles the adjointed state,
  /// normalizes (see normalize_states()); over a real basis with both traits
  /// indefinite the result is the K-conjugate with the slots in place
  /// @return the sign consumed; sequant::adjoint(const ExprPtr&) turns it
  ///         into a scalar factor
  [[nodiscard]] std::int8_t adjoint() override {
    _swap_bra_ket();
    adjointed_ = !adjointed_;
    const auto sign = normalize_states();
    reset_hash_value();
    return sign;
  }

  /// @brief complex conjugation of the represented operator, `K O K⁻¹`:
  /// toggles the K-conjugated state, slots untouched, normalizes. Over a real
  /// basis this is the elementwise conjugate of the array; over a complex
  /// basis it is a different operator's matrix and _not_ the conjugate of the
  /// values (that is adjoint() with the slots exchanged).
  /// @note where the conjugation is the adjoint (a real basis, or no bra/ket
  ///       slots) a definite #Hermiticity consumes the mark and exchanges the
  ///       bundles, so this leaves the slots in place only for a tensor whose
  ///       hermiticity is indefinite
  /// @return the sign consumed: −1 for an odd-parity array, or for an
  ///         anti-Hermitian one whose conjugation is the adjoint
  [[nodiscard]] std::int8_t kconjugate() override {
    kconjugated_ = !kconjugated_;
    const auto sign = normalize_states();
    reset_hash_value();
    return sign;
  }

  /// @brief sets both states on a tensor whose slots already are the intended
  /// ones (a rebuild, the deserializer, OpMaker): the states are assigned
  /// rather than toggled, no exchange preceding them
  /// @note the normalization that follows can still exchange the bundles,
  ///       since over a real basis the coset rule trades a `⁺` for a `꙳`
  ///       with the slots exchanged back
  /// @return the sign consumed by the normalization
  [[nodiscard]] std::int8_t set_states(bool adjointed, bool kconjugated) {
    adjointed_ = adjointed;
    kconjugated_ = kconjugated;
    const auto sign = normalize_states();
    reset_hash_value();
    return sign;
  }

  /// @return label() followed by the marks of the set states, `⁺` first:
  ///         the printed core label and the exporters' array-name source
  std::wstring decorated_label() const {
    std::wstring result(label_);
    sequant::append_state_marks(result, adjointed_, kconjugated_);
    return result;
  }

  /// @brief rebuilds this tensor with new slot bundles, carrying every
  /// non-slot attribute: label, #Symmetry, #Hermiticity, #ConjugationParity,
  /// #ColumnSymmetry, and the two core states; the field-dependent
  /// #BraKetSymmetry and #ConjugationSymmetry are derived again over the new
  /// slots. The variances stay with the slots; a bundle whose size changes is
  /// treated as in set_bra(). A caller that permutes the slots permutes the
  /// variances itself (see slot_variances_of()).
  ///
  /// The sanctioned rebuild API for transforms that rewrite a tensor's slots
  /// (relabeling, expansion, factorization rules): rebuilding through a plain
  /// constructor silently drops the states (and can demote Hermiticity),
  /// corrupting every complex-field workflow downstream.
  // N.B. the slot bundle types are qualified because at this point in the
  // class the bra()/ket()/aux() member accessors shadow the strong-type
  // templates
  // (any index ranges: the constructor below moves them into this tensor's
  // own containers)
  template <typename BraRange, typename KetRange, typename AuxRange>
  [[nodiscard]] Tensor with_slots(sequant::bra<BraRange> new_bra,
                                  sequant::ket<KetRange> new_ket,
                                  sequant::aux<AuxRange> new_aux) const {
    // the traits (label, symmetry, hermiticity, conjugation parity, column
    // symmetry) and the states are carried; the field-dependent symmetries
    // are derived again from them and the new slots, so a rebuild onto
    // slots of another field stays consistent
    auto syms = symmetries();
    if (slot_variances_)
      syms.variance = {
          .bra = resized_variances(slot_variances_->bra, bra_.size(),
                                   ranges::size(new_bra.value())),
          .ket = resized_variances(slot_variances_->ket, ket_.size(),
                                   ranges::size(new_ket.value())),
          .aux = resized_variances(slot_variances_->aux, aux_.size(),
                                   ranges::size(new_aux.value()))};
    const auto rsym = resolve_symmetries(
        syms, symmetry_field(label_, sequant::base_field(new_bra.value(),
                                                         new_ket.value())));
    Tensor t(label_, std::move(new_bra), std::move(new_ket), std::move(new_aux),
             reserved_tag{}, rsym);
    t.adjointed_ = adjointed_;
    t.kconjugated_ = kconjugated_;
    // the states denote a value relative to *this* tensor's traits; over the
    // new slots' field they are normalized again, as a fresh construction
    // would, so that a set state always denotes a distinct value. A rebuild
    // whose normalization costs a sign names minus a tensor, which no Tensor
    // can hold.
    if (t.normalize_states() != 1)
      throw Exception(
          "Tensor::with_slots: over the new slots' traits the states denote "
          "minus the tensor; apply sequant::adjoint / kconjugate to the "
          "expression instead");
    t.reset_hash_value();
    return t;
  }

  /// Replaces indices using the index map
  /// @param index_map maps Index to Index
  /// @return true if one or more indices changed
  /// @note a replacement can move the tensor onto a basis of another #Field, so
  ///       the field-derived symmetries and the states are reconciled with the
  ///       new slots afterwards (see renormalize_after_slot_mutation()); a
  ///       relabeling within one field leaves both as they are
  /// @throw Exception if the normalization consumes a sign, in which case the
  ///        tensor is left as the call found it
  template <template <typename, typename, typename... Args> class Map,
            typename... Args>
  bool transform_indices(const Map<Index, Index, Args...> &index_map) {
    auto before = slot_snapshot_if_stateful();
    const auto key_before = slot_key();
    bool mutated = false;
    ranges::for_each(indices(), [&](auto &idx) {
      if (idx.transform(index_map)) mutated = true;
    });
    if (mutated) {
      this->reset_hash_value();
      renormalize_after_slot_mutation("transform_indices", std::move(before),
                                      key_before);
    }
    return mutated;
  }

  static constexpr type_rank_type type_rank = expr_type_rank::tensor;
  static constexpr std::string static_type_name(
      std::type_identity<Tensor> = {}) {
    return "sequant::Tensor";
  }

  type_id_type type_id() const override { return get_type_id<Tensor>(); };

  ExprPtr clone() const override { return ex<Tensor>(*this); }

  hash_type bra_hash_value() const {
    if (!bra_hash_value_)  // if hash not computed, or reset, recompute
      memoizing_hash();
    return *bra_hash_value_;
  }

  using Expr::operator<;
  bool operator<(const AbstractTensor &other) const override final {
    auto *other_tensor = dynamic_cast<const Tensor *>(&other);
    if (other_tensor) {
      const Expr *other_expr = static_cast<const Expr *>(other_tensor);
      return this->static_less_than(*other_expr);
    } else
      return cross_type_less(*this, other);
  }

 private:
  std::wstring label_{};
  sequant::bra<index_container_type> bra_{};
  sequant::ket<index_container_type> ket_{};
  sequant::aux<aux_container_type> aux_{};
  mutable std::optional<hash_type>
      bra_hash_value_;  // memoized byproduct of memoizing_hash()
  std::uint16_t bra_net_rank_;
  std::uint16_t ket_net_rank_;
  Symmetry symmetry_ = Symmetry::Nonsymm;
  BraKetSymmetry braket_symmetry_ = BraKetSymmetry::Nonsymm;
  // field-agnostic abstract trait; braket_symmetry_ is its resolution
  // (together with conjugation_parity_) against base_field() at construction.
  // Not folded into the hash / static_equal: braket_symmetry_ is the
  // observable that drives canonicalization.
  // N.B. not separately serialized: (de)serialization records braket_symmetry_,
  // from which hermiticity is reconstructed via to_hermiticity().
  Hermiticity hermiticity_ = Hermiticity::NonHermitian;
  // field-agnostic trait; conjugation_symmetry_ is its resolution against
  // base_field() (see derive_conjugation_symmetry()) at construction. The
  // parity itself is not folded into the hash / static_equal, only the resolved
  // conjugation_symmetry_ (see memoizing_hash).
  ConjugationParity conjugation_parity_ = ConjugationParity::Even;
  ConjugationSymmetry conjugation_symmetry_ = ConjugationSymmetry::Nonsymm;
  ColumnSymmetry column_symmetry_ = ColumnSymmetry::Nonsymm;
  KramersSymmetry kramers_symmetry_ = KramersSymmetry::Nonsymm;
  // the two core states (see the class doc): `⁺` the adjoint of the
  // represented operator, `꙳` its complex conjugate K O K⁻¹; both are kept
  // out of label_ so that label() names the array and rebuilds cannot lose or
  // invent them
  bool adjointed_ = false;
  bool kconjugated_ = false;

  /// the variances of the slots, interned (see detail::intern); null if none
  /// is specified, which is the case for nearly every tensor
  const SlotVariances *slot_variances_ = nullptr;

  /// @return @p count as the storage type of the net ranks
  static std::uint16_t to_net_rank(std::size_t count) {
    SEQUANT_ENFORCE(count <= std::numeric_limits<std::uint16_t>::max(),
                    "Tensor: too many bra or ket indices");
    return static_cast<std::uint16_t>(count);
  }

  /// everything about a Tensor that its slots decide: the three bundles, the
  /// cached net ranks, the slot variances, the two core states and the two
  /// field-derived symmetries. Taken before a slot mutation
  /// (slot_snapshot_if_stateful()) so that a refused mutation is undone whole,
  /// down to the slots' #Field, which Index equality does not see.
  struct SlotSnapshot {
    sequant::bra<index_container_type> bra;
    sequant::ket<index_container_type> ket;
    sequant::aux<aux_container_type> aux;
    std::size_t bra_net_rank;
    std::size_t ket_net_rank;
    const SlotVariances *slot_variances;
    bool adjointed;
    bool kconjugated;
    BraKetSymmetry braket_symmetry;
    ConjugationSymmetry conjugation_symmetry;
  };

  /// @return the slot-decided state of this tensor where a core state is set,
  ///         and nothing otherwise: only a set state can make the
  ///         normalization in renormalize_after_slot_mutation() refuse, and
  ///         only a refusal has anything to undo
  std::optional<SlotSnapshot> slot_snapshot_if_stateful() const {
    if (!adjointed_ && !kconjugated_) return std::nullopt;
    return slot_snapshot();
  }

  /// @return the slot-decided state of this tensor
  SlotSnapshot slot_snapshot() const {
    return SlotSnapshot{bra_,
                        ket_,
                        aux_,
                        bra_net_rank_,
                        ket_net_rank_,
                        slot_variances_,
                        adjointed_,
                        kconjugated_,
                        braket_symmetry_,
                        conjugation_symmetry_};
  }

  /// @brief puts back what slot_snapshot_if_stateful() recorded
  void restore_slots(SlotSnapshot &&saved) {
    bra_ = std::move(saved.bra);
    ket_ = std::move(saved.ket);
    aux_ = std::move(saved.aux);
    bra_net_rank_ = to_net_rank(saved.bra_net_rank);
    ket_net_rank_ = to_net_rank(saved.ket_net_rank);
    slot_variances_ = saved.slot_variances;
    adjointed_ = saved.adjointed;
    kconjugated_ = saved.kconjugated;
    braket_symmetry_ = saved.braket_symmetry;
    conjugation_symmetry_ = saved.conjugation_symmetry;
    reset_hash_value();
  }

  /// what the field-derived symmetries and the state normalization depend on
  /// besides the traits: the slots' #Field, and whether there is a bra or ket
  /// slot at all (see conjugation_symmetry_of() and
  /// kconjugation_is_the_adjoint())
  using SlotKey = std::pair<Field, bool>;
  SlotKey slot_key() const {
    return {base_field(), bra_net_rank_ != 0 || ket_net_rank_ != 0};
  }

  /// @brief brings the field-derived attributes and the two core states back in
  /// line with the slots after a mutation, so that a mutated tensor is the
  /// tensor a construction over the new slots would have given:
  /// #BraKetSymmetry and the elementwise #ConjugationSymmetry are derived again
  /// from the field-agnostic traits and the slots' #Field, and the states are
  /// then normalized against them. A mutation that leaves slot_key() as it
  /// was, e.g. a relabeling within one field, changes none of them and
  /// returns at once.
  /// @param api the mutating member's name, for the exception message
  /// @param before the slot state as the call found it, from
  ///        slot_snapshot_if_stateful()
  /// @param key_before slot_key() as the call found it
  /// @note a mutation can put the tensor on a basis of another field, where the
  ///       coset rule identifies `⁺` with `꙳` and a definite trait consumes the
  ///       mark outright, so a state left as written would name a different
  ///       array. The normalization may then exchange the bundles: a `⁺`
  ///       moved onto a real basis is traded for a `꙳` with bra and ket
  ///       swapped back, so a caller that reads bra() after set_bra() on a
  ///       marked tensor across a field change finds its indices in the ket.
  ///       The value is the same; the spelling is the normalized one.
  /// @throw Exception if the normalization consumes a −1: that names minus a
  ///        tensor, which no Tensor can hold, exactly as in with_slots(). The
  ///        tensor is restored to what @p before recorded first, so a refused
  ///        mutation leaves it as the call found it, down to the slots' field.
  /// derives #BraKetSymmetry and the elementwise #ConjugationSymmetry again
  /// from the field-agnostic traits over symmetry_field()
  void rederive_field_symmetries() {
    braket_symmetry_ =
        resolve_symmetries(symmetries(), symmetry_field(label_, base_field()))
            .braket_symmetry;
    conjugation_symmetry_ = derive_conjugation_symmetry();
  }

  void renormalize_after_slot_mutation(std::string_view api,
                                       std::optional<SlotSnapshot> &&before,
                                       const SlotKey &key_before) {
    if (slot_key() == key_before) return;
    rederive_field_symmetries();
    if (adjointed_ || kconjugated_) {
      SEQUANT_ASSERT(before.has_value());
      if (normalize_states() != 1) {
        restore_slots(std::move(*before));
        throw Exception(
            "Tensor::" + std::string(api) +
            ": over the mutated slots' traits the states denote minus the "
            "tensor; apply sequant::adjoint / kconjugate to the expression "
            "instead");
      }
    }
    reset_hash_value();
  }

  /// @brief reduces the states against the traits and returns the sign it
  /// consumes: `⁺` against the hermiticity (`T⁺ = ±T` clears it), `꙳`
  /// against the parity (`T꙳ = ±T` clears it, see kconjugation_sign()). Over
  /// a real basis, or with no bra/ket slot, `T⁺{q;p}` and `T꙳{p;q}` are two
  /// spellings of one value (kconjugation_is_the_adjoint()), so the coset
  /// rule identifies them: a definite hermiticity consumes the mark
  /// altogether at its sign, with the bundles exchanged; an indefinite one
  /// keeps `꙳`, which is what makes adjoint() leave the slots in place and
  /// toggle `꙳` there.
  [[nodiscard]] std::int8_t normalize_states() {
    std::int8_t sign = 1;
    if (adjointed_) {
      if (const auto s = adjoint_sign(hermiticity_)) {
        adjointed_ = false;
        sign = static_cast<std::int8_t>(sign * *s);
      } else if (kconjugation_is_the_adjoint()) {
        // coset rule: `T⁺{q;p}` and `T꙳{p;q}` are one value, so the `⁺` is
        // traded for a `꙳` with the bundles exchanged back (a bra/ket-less
        // tensor has nothing to exchange)
        adjointed_ = false;
        kconjugated_ = !kconjugated_;
        if (bra_net_rank() != 0 || ket_net_rank() != 0) _swap_bra_ket();
      }
    }
    if (kconjugated_ && kconjugation_is_the_adjoint()) {
      // the other direction of the coset rule: `T꙳{p;q}` is `T⁺{q;p}`, which
      // a definite hermiticity reduces to `±T{q;p}` -- the mark is consumed
      // and the bundles are exchanged (a bra/ket-less tensor has nothing to
      // exchange). Ahead of the parity check, so a definite hermiticity wins
      // where the parity is indefinite; there is no cycle with the `⁺` branch
      // above, which trades `⁺` for `꙳` only where the hermiticity is not.
      if (const auto s = adjoint_sign(hermiticity_)) {
        kconjugated_ = false;
        sign = static_cast<std::int8_t>(sign * *s);
        if (bra_net_rank() != 0 || ket_net_rank() != 0) _swap_bra_ket();
      }
    }
    if (kconjugated_) {
      if (const auto s = kconjugation_sign()) {
        kconjugated_ = false;
        sign = static_cast<std::int8_t>(sign * *s);
      }
    }
    return sign;
  }

  /// whether `T⁺{q;p}` and `T꙳{p;q}` denote one value: over a real basis
  /// (`Kp = p`, so the conjugate of the value is the K-conjugated operator's
  /// matrix element), and for a tensor without bra/ket slots (empty exchange)
  bool kconjugation_is_the_adjoint() const {
    return base_field() == Field::Real ||
           (bra_net_rank() == 0 && ket_net_rank() == 0);
  }

  /// @return the sign `s` in `T꙳ = s T` that the parity states, if any. The
  ///         parity states it in every basis (`K O K⁻¹ = ±O` is a property of
  ///         the operator, not of the matrix; the elementwise
  ///         conjugation_symmetry() is a different, basis-dependent
  ///         observable). Where the hermiticity states a sign too -- over a
  ///         real basis, or without bra/ket slots, where the conjugation is
  ///         the adjoint -- normalize_states() applies that one first.
  std::optional<std::int8_t> kconjugation_sign() const {
    switch (conjugation_parity_) {
      case ConjugationParity::Even:
        return std::int8_t{1};
      case ConjugationParity::Odd:
        return std::int8_t{-1};
      case ConjugationParity::None:
        return std::nullopt;
    }
    SEQUANT_UNREACHABLE;
  }

  /// adopts trailing marks of label_ (`⁺`, `꙳`, either order, at most one
  /// each) into the states and normalizes; a mark whose normalization carries
  /// −1 names minus a tensor, which no Tensor can hold, and is refused
  /// @note on a throw the label has been stripped of its marks and the states
  ///       set; the caller restores what it needs
  void adopt_marks() {
    const auto [adj, kconj] = split_state_marks(label_);
    if (!adj && !kconj) return;
    adjointed_ = adj;
    kconjugated_ = kconj;
    if (normalize_states() != 1)
      throw Exception(
          "Tensor: the label's marks denote minus a tensor; build it with "
          "sequant::adjoint / sequant::kconjugate(const ExprPtr&)");
  }

  /// @param column_symmetry_specified whether the column symmetry was spelled
  ///        out by the caller rather than defaulted; a *specified* value that
  ///        contradicts a reserved label's defining symmetry is an error, an
  ///        unspecified one is simply replaced by the correct value
  /// @sa make_symmetrizer(), make_antisymmetrizer()
  void check_symmetries(bool column_symmetry_specified,
                        bool symmetry_specified) {
    if (symmetry_ == Symmetry::Symm || symmetry_ == Symmetry::Antisymm) {
      // (Anti)symmetry in bra and ket indices automatically implies column
      // symmetry. As for the reserved labels below, reject a contradicting
      // *specified* value and supply the correct one otherwise.
      // N.B. must run before the reserved-label check below, which would
      // otherwise report the (Antisymm) antisymmetrizer as contradicting.
      if (column_symmetry_specified && column_symmetry_ != ColumnSymmetry::Symm)
        throw Exception(
            "Tensor: (anti)symmetry in bra and ket implies column (particle) "
            "symmetry, which the given ColumnSymmetry contradicts");
      column_symmetry_ = ColumnSymmetry::Symm;
    }

    // The (anti)symmetrizer is a permutation-bookkeeping operator whose
    // bra<->ket orientation defines/extracts the external indices and must be
    // preserved; it must never be bra<->ket-symmetric (Symm), or
    // canonicalization would swap its bra and ket and corrupt external-index
    // extraction.
    if (label_ == reserved::antisymm_label() ||
        label_ == reserved::symm_label()) {
      if (braket_symmetry_ != BraKetSymmetry::Nonsymm)
        throw Exception(
            "(Anti)symmetrization operators must not have braket symmetry");
      // the defining bra/ket permutational symmetry is not a free parameter
      // either: Â antisymmetrizes within bra and within ket, Ŝ only across the
      // {bra,ket} particle columns. As for the column symmetry below, reject a
      // contradicting *specified* value and supply the correct one otherwise.
      const Symmetry defining_symmetry = label_ == reserved::antisymm_label()
                                             ? Symmetry::Antisymm
                                             : Symmetry::Nonsymm;
      if (symmetry_specified && symmetry_ != defining_symmetry)
        throw Exception(
            "(Anti)symmetrization operators must have their defining bra/ket "
            "permutational symmetry");
      symmetry_ = defining_symmetry;
      // (Anti)symmetrization operators act on indistinguishable particles,
      // hence are always column-symmetric; supplying it when unspecified makes
      // them compare equal however they were built (a mismatch would silently
      // prevent otherwise-equal terms from cancelling).
      if (column_symmetry_specified && column_symmetry_ != ColumnSymmetry::Symm)
        throw Exception(
            "(Anti)symmetrization operators must be column (particle) "
            "symmetric");
      column_symmetry_ = ColumnSymmetry::Symm;
    }

    if (ranges::contains(reserved::density_labels(), label_)) {
      // the permutational symmetry of a 1-body density is void; normalizing
      // it keeps every spelling of the same γ equal
      if (bra_.size() == 1 && ket_.size() == 1) symmetry_ = Symmetry::Nonsymm;
      check_density_symmetries();
    }

    check_identity_shape();
  }

  /// @throw Exception if this is an overlap or Kronecker delta (see
  ///        reserved::overlap_label(), reserved::kronecker_label()) but not
  ///        between one bra and one ket index: the code that reduces them
  ///        reads those two slots unchecked
  void check_identity_shape() const {
    if ((label_ == reserved::overlap_label() ||
         label_ == reserved::kronecker_label()) &&
        (bra_.size() != 1 || ket_.size() != 1 || !aux_.empty() ||
         !bra_[0].nonnull() || !ket_[0].nonnull()))
      throw Exception(
          "Tensor: an overlap or Kronecker delta has exactly one bra and one "
          "ket index and no auxiliary index");
  }

  /// @return @p variances with each list made to fit the bundle of slots it
  /// describes (see SlotVarianceList::fit)
  SlotVariances fit_variances(const SlotVariances &variances) const {
    return {.bra = variances.bra.fit(bra_.size()),
            .ket = variances.ket.fit(ket_.size()),
            .aux = variances.aux.fit(aux_.size())};
  }

  /// @return @p variances of a bundle of @p size slots, for the same bundle
  /// resized to @p new_size slots: a bundle of one variance keeps it
  static SlotVarianceList resized_variances(SlotVarianceList variances,
                                            std::size_t size,
                                            std::size_t new_size) {
    return variances.specified() && variances.uniform(size)
               ? SlotVarianceList(variances[0]).fit(new_size)
               : variances.first(new_size);
  }

  /// @return a nonzero hash of the slot variances
  /// @pre a variance is specified
  std::size_t variance_key() const {
    std::size_t key = hash::value(slot_variances_->bra.bits());
    hash::combine(key, slot_variances_->ket.bits());
    hash::combine(key, slot_variances_->aux.bits());
    return key == 0 ? 1 : key;
  }

  /// @throw Exception unless this reference density (see
  ///        reserved::density_labels()) has the defining symmetries that
  ///        density::symmetries() gives for its label and rank
  void check_density_symmetries() const;

  hash_type memoizing_hash() const override {
    auto compute_hash = [this]() {
      using std::begin;
      using std::end;
      auto val = hash::range(begin(bra()), end(bra()));
      bra_hash_value_ = val;
      hash::range(val, begin(ket()), end(ket()));
      hash::range(val, begin(aux()), end(aux()));
      hash::combine(val, label_);
      hash::combine(val, symmetry_);
      hash::combine(val, braket_symmetry_);
      // the conjugation symmetry enters where the tensor asserts one: over a
      // real basis every tensor with a bra or ket slot does (Symm for the
      // default parity), over a complex basis none does, so complex-field
      // tensors keep their hash
      if (conjugation_symmetry_ != ConjugationSymmetry::Nonsymm)
        hash::combine(val, conjugation_symmetry_);
      hash::combine(val, column_symmetry_);
      if (kramers_symmetry_ != KramersSymmetry::Nonsymm)
        hash::combine(val, kramers_symmetry_);
      // the states enter the hash as one numeric term on the bare label; the
      // default state adds nothing, so unmarked tensors keep their hash
      if (adjointed_ || kconjugated_) hash::combine(val, states_code());
      // only if specified, so that the hash of every other tensor is what it
      // was before tensors had variances
      if (slot_variances_) hash::combine(val, variance_key());
      return val;
    };
    if (!hash_value_) {
      hash_value_ = compute_hash();
    } else {
      SEQUANT_ASSERT(*hash_value_ == compute_hash());
    }
    return *hash_value_;
  }
  void reset_hash_value() const override {
    Expr::reset_hash_value();
    bra_hash_value_.reset();
  }

  bool static_equal(const Expr &that) const override {
    const auto &that_cast = static_cast<const Tensor &>(that);
    if (this->label() == that_cast.label() &&
        this->adjointed_ == that_cast.adjointed_ &&
        this->kconjugated_ == that_cast.kconjugated_ &&
        this->symmetry() == that_cast.symmetry() &&
        this->braket_symmetry() == that_cast.braket_symmetry() &&
        this->conjugation_symmetry() == that_cast.conjugation_symmetry() &&
        this->column_symmetry() == that_cast.column_symmetry() &&
        this->kramers_symmetry() == that_cast.kramers_symmetry() &&
        this->slot_variances_ == that_cast.slot_variances_ &&
        this->bra_rank() == that_cast.bra_rank() &&
        this->ket_rank() == that_cast.ket_rank() &&
        this->aux_rank() == that_cast.aux_rank()) {
      // compare hash values first
      if (this->hash_value() ==
          that.hash_value())  // hash values agree -> do full comparison
        return this->bra() == that_cast.bra() &&
               this->ket() == that_cast.ket() && this->aux() == that_cast.aux();
      else
        return false;
    } else
      return false;
  }

  bool static_less_than(const Expr &that) const override {
    if (this == &that) return false;

    const auto &that_cast = static_cast<const Tensor &>(that);
    if (this->label() != that_cast.label()) {
      return this->label() < that_cast.label();
    }

    if (this->states_code() != that_cast.states_code()) {
      return this->states_code() < that_cast.states_code();
    }
    if (this->kramers_symmetry() != that_cast.kramers_symmetry()) {
      return this->kramers_symmetry() == KramersSymmetry::Nonsymm;
    }

    if (this->bra_rank() != that_cast.bra_rank()) {
      return this->bra_rank() < that_cast.bra_rank();
    }

    if (this->ket_rank() != that_cast.ket_rank()) {
      return this->ket_rank() < that_cast.ket_rank();
    }

    if (this->aux_rank() != that_cast.aux_rank()) {
      return this->aux_rank() < that_cast.aux_rank();
    }

    //          v1: compare hashes only
    //          return Expr::static_less_than(that);
    //          v2: compare fully
    if (this->bra_hash_value() != that_cast.bra_hash_value()) {
      return std::lexicographical_compare(
          this->bra().begin(), this->bra().end(), that_cast.bra().begin(),
          that_cast.bra().end());
    }

    if (this->ket() != that_cast.ket()) {
      return std::lexicographical_compare(
          this->ket().begin(), this->ket().end(), that_cast.ket().begin(),
          that_cast.ket().end());
    }

    if (this->aux() != that_cast.aux()) {
      return std::lexicographical_compare(
          this->aux().begin(), this->aux().end(), that_cast.aux().begin(),
          that_cast.aux().end());
    }

    return this->slot_variances() < that_cast.slot_variances();
  }

  std::weak_ordering static_lexicographic_compare(
      const Expr &that,
      const LexicographicCompareOptions &opts) const override {
    return detail::lexicographic_compare_tensors(
        *this, static_cast<const Tensor &>(that), opts,
        [](const Tensor &t) -> const auto & { return t.bra(); },
        [](const Tensor &t) -> const auto & { return t.ket(); },
        [](const Tensor &t) -> const auto & { return t.aux(); });
  }

  Tensor *_clone() const override final { return new Tensor(*this); }
  std::shared_ptr<AbstractTensor> _clone_shared() const override final {
    return std::make_shared<Tensor>(*this);
  }

  // these implement the AbstractTensor interface
  AbstractTensor::const_any_view_randsz _bra() const override final {
    return ranges::counted_view<const Index *>(
        bra_.empty() ? nullptr : &(bra_[0]), bra_.size());
  }
  AbstractTensor::const_any_view_randsz _ket() const override final {
    return ranges::counted_view<const Index *>(
        ket_.empty() ? nullptr : &(ket_[0]), ket_.size());
  }
  AbstractTensor::const_any_view_randsz _aux() const override final {
    return ranges::counted_view<const Index *>(
        aux_.empty() ? nullptr : &(aux_[0]), aux_.size());
  }
  AbstractTensor::const_any_view_rand _braket() const override final {
    return braket();
  }
  AbstractTensor::const_any_view_rand _braketaux() const override final {
    return braketaux();
  }
  AbstractTensor::const_any_slot_view_randsz _slots() const override final {
    return slots();
  }
  std::size_t _bra_rank() const override final { return bra_rank(); }
  std::size_t _ket_rank() const override final { return ket_rank(); }
  std::size_t _bra_net_rank() const override final { return bra_net_rank(); }
  std::size_t _ket_net_rank() const override final { return ket_net_rank(); }
  std::size_t _aux_rank() const override final { return aux_rank(); }
  std::size_t _num_slots() const override final { return num_slots(); }
  std::size_t _num_indices() const override final { return num_indices(); }
  Symmetry _symmetry() const override final { return symmetry_; }
  BraKetSymmetry _braket_symmetry() const override final {
    return braket_symmetry_;
  }
  Hermiticity _hermiticity() const override final { return hermiticity_; }
  ConjugationParity _conjugation_parity() const override final {
    return conjugation_parity_;
  }
  ConjugationSymmetry _conjugation_symmetry() const override final {
    return conjugation_symmetry_;
  }
  ColumnSymmetry _column_symmetry() const override final {
    return column_symmetry_;
  }
  KramersSymmetry _kramers_symmetry() const override final {
    return kramers_symmetry_;
  }
  SlotVariances _slot_variances() const override final {
    return slot_variances();
  }
  std::size_t _color() const override final { return 0; }
  bool _is_cnumber() const override final { return true; }
  std::wstring_view _label() const override final { return label_; }
  std::wstring _to_latex() const override final { return to_latex(); }
  std::size_t _hash_value() const override final { return this->hash_value(); }
  bool _transform_indices(
      const container::map<Index, Index> &index_map) override final {
    return transform_indices(index_map);
  }

  AbstractTensor::any_view_randsz _bra_mutable() override final {
    this->reset_hash_value();
    return ranges::counted_view<Index *>(bra_.empty() ? nullptr : &(bra_[0]),
                                         bra_.size());
  }
  AbstractTensor::any_view_randsz _ket_mutable() override final {
    this->reset_hash_value();
    return ranges::counted_view<Index *>(ket_.empty() ? nullptr : &(ket_[0]),
                                         ket_.size());
  }
  AbstractTensor::any_view_randsz _aux_mutable() override final {
    this->reset_hash_value();
    return ranges::counted_view<Index *>(aux_.empty() ? nullptr : &(aux_[0]),
                                         aux_.size());
  }

  void _permute_bra(std::span<const std::size_t> perm) override final {
    AbstractTensor::_permute_bra(perm);
    permute_variances(&SlotVariances::bra, perm);
  }
  void _permute_ket(std::span<const std::size_t> perm) override final {
    AbstractTensor::_permute_ket(perm);
    permute_variances(&SlotVariances::ket, perm);
  }
  void _permute_aux(std::span<const std::size_t> perm) override final {
    AbstractTensor::_permute_aux(perm);
    permute_variances(&SlotVariances::aux, perm);
  }
  void _permute_columns(std::span<std::size_t> perm) override final {
    // this makes perm the permutation that was applied
    AbstractTensor::_permute_columns(perm);
    permute_variances(&SlotVariances::bra, perm.first(bra_.size()));
    permute_variances(&SlotVariances::ket, perm.first(ket_.size()));
  }

  /// permutes the variances of the slots of @p bundle as the slots are
  /// permuted by the from-permutation @p perm
  void permute_variances(SlotVarianceList SlotVariances::*bundle,
                         std::span<const std::size_t> perm) {
    if (!slot_variances_) return;
    SlotVariances variances = *slot_variances_;
    variances.*bundle = (variances.*bundle).permuted(perm);
    slot_variances_ = detail::intern(variances);
  }

  /// swaps bra and ket slots
  void _swap_bra_ket() override final {
    this->reset_hash_value();
    std::swap(bra_.value(), ket_.value());
    std::swap(bra_net_rank_, ket_net_rank_);
    if (slot_variances_) {
      SlotVariances variances = *slot_variances_;
      std::swap(variances.bra, variances.ket);
      slot_variances_ = detail::intern(variances);
    }

    validate_indices();
    canonicalize_slots();
  }

};  // class Tensor

static_assert(is_tensor<Tensor>,
              "The Tensor class does not fulfill the requirements of the "
              "Tensor interface");

using TensorPtr = std::shared_ptr<Tensor>;

/// @return @p t viewed as a c-number Tensor, or nullptr if @p t is some other
///         AbstractTensor (e.g. an operator-valued NormalOperator), which
///         carries neither core state: an operator has an adjoint and is
///         K-invariant
inline Tensor *as_cnumber_tensor(AbstractTensor &t) {
  return dynamic_cast<Tensor *>(&t);
}
inline const Tensor *as_cnumber_tensor(const AbstractTensor &t) {
  return dynamic_cast<const Tensor *>(&t);
}
/// @brief canonicalizes an Expr that is a tensor leaf, as Tensor::canonicalize
/// does
///
/// A leaf in which an index occurs more than once, protoindices included, is a
/// tensor network and is canonicalized as one, with @p opts; any other is
/// canonicalized in place by the default tensor canonicalizer, through the
/// AbstractTensor interface of @p leaf .
/// @param[in,out] leaf an Expr that is an AbstractTensor
/// @param[in] opts the canonicalization options
/// @param[in] assign assigns the canonical form computed as a tensor network,
///            an object of the same type as @p leaf , to @p leaf
/// @return the byproduct of canonicalization (e.g. a phase), or nullptr
ExprPtr canonicalize_tensor_leaf(
    Expr &leaf, CanonicalizeOptions opts,
    const std::function<void(const AbstractTensor &)> &assign);

namespace detail {
inline SlotVariances metric_variances(SlotVariance bra_variance,
                                      SlotVariance ket_variance) {
  SlotVariances variances;
  if (bra_variance != SlotVariance::Unspecified)
    variances.bra.set(0, bra_variance);
  if (ket_variance != SlotVariance::Unspecified)
    variances.ket.set(0, ket_variance);
  return variances;
}
}  // namespace detail

/// The metric tensor of a basis is one tensor whose components depend on the
/// variances of its two slots: the overlap of the basis functions if both are
/// covariant, the inverse of that overlap if both are contravariant, and the
/// Kronecker delta if they differ. make_overlap() makes the first two (and
/// the overlap of two different bases), make_kronecker() the last.

/// @param bra_index,ket_index the indices in the bra and the ket slot
/// @param bra_variance,ket_variance the variances of the two slots
/// @return the overlap of @p bra_index and @p ket_index
inline ExprPtr make_overlap(
    const Index &bra_index, const Index &ket_index,
    SlotVariance bra_variance = SlotVariance::Unspecified,
    SlotVariance ket_variance = SlotVariance::Unspecified) {
  // an overlap is Hermitian and particle (column) symmetric by definition;
  // both are stated here so that it compares equal to the same overlap
  // obtained by deserialization
  return ex<Tensor>(Tensor(
      reserved::overlap_label(), bra{bra_index}, ket{ket_index}, aux{},
      Tensor::reserved_tag{},
      TensorSymmetries{
          .perm = Symmetry::Nonsymm,
          .hermiticity = Hermiticity::Hermitian,
          .column = ColumnSymmetry::Symm,
          .variance = detail::metric_variances(bra_variance, ket_variance)}));
}

/// @param bra_index,ket_index the indices in the bra and the ket slot
/// @param bra_variance,ket_variance the variances of the two slots; a
/// Kronecker delta over a basis with a general metric is the same in every
/// basis only if one slot is covariant and the other contravariant
/// @return the Kronecker delta of @p bra_index and @p ket_index
inline ExprPtr make_kronecker(
    const Index &bra_index, const Index &ket_index,
    SlotVariance bra_variance = SlotVariance::Unspecified,
    SlotVariance ket_variance = SlotVariance::Unspecified) {
  // a Kronecker delta is 0 or 1, so it is bra-ket symmetric whatever the
  // field of its indices (its Hermiticity derives from that); as in
  // make_overlap it is particle (column) symmetric
  return ex<Tensor>(Tensor(
      reserved::kronecker_label(), bra{bra_index}, ket{ket_index}, aux{},
      Tensor::reserved_tag{},
      TensorSymmetries{
          .perm = Symmetry::Nonsymm,
          .braket = BraKetSymmetry::Symm,
          .column = ColumnSymmetry::Symm,
          .variance = detail::metric_variances(bra_variance, ket_variance)}));
}

/// @param bra,ket the indices in the bra and the ket slot
/// @param bra_variance,ket_variance the variances of the two slots
/// @return true if an overlap between @p bra and @p ket is a Kronecker delta:
/// the indices are in one basis, i.e. have the same protoindices (compared in
/// order, as by Index::operator==; symmetric ones are kept sorted) and are
/// not in two different basis instances, neither is the own basis of a space
/// in which the other, a named basis instance, has no registered part
/// (IndexBasisRegistry::is_projection_on_own_basis()), and either neither
/// basis has a general metric (IndexBasis::metric()) or one slot is covariant
/// and the other contravariant
/// @note the condition on registered parts is a relation between spaces,
/// which only a registry records: it is read from the registry of the default
/// Context, so the result holds for that Context only
inline bool is_kronecker_equivalent(
    const Index &bra, const Index &ket,
    SlotVariance bra_variance = SlotVariance::Unspecified,
    SlotVariance ket_variance = SlotVariance::Unspecified) {
  if (bra.proto_indices() != ket.proto_indices() ||
      different_instances(bra.basis(), ket.basis()) ||
      default_registry_is_projection_on_own_basis(bra.basis(), ket.basis()))
    return false;
  return (bra.basis().metric() == IndexBasisMetric::Unit &&
          ket.basis().metric() == IndexBasisMetric::Unit) ||
         (bra_variance != SlotVariance::Unspecified &&
          ket_variance == opposite(bra_variance));
}

/// @param bra,ket the indices in the bra and the ket slot
/// @param bra_variance,ket_variance the variances of the two slots
/// @return the identity between @p bra and @p ket: their Kronecker delta if
/// is_kronecker_equivalent() of the arguments, else their overlap; like that
/// function, it reads the registry of the default Context
inline ExprPtr make_identity(
    const Index &bra, const Index &ket,
    SlotVariance bra_variance = SlotVariance::Unspecified,
    SlotVariance ket_variance = SlotVariance::Unspecified) {
  return is_kronecker_equivalent(bra, ket, bra_variance, ket_variance)
             ? make_kronecker(bra, ket, bra_variance, ket_variance)
             : make_overlap(bra, ket, bra_variance, ket_variance);
}

/// @name (anti)symmetrization operator factories
/// The reserved (anti)symmetrization operators Ŝ/Â have *defining* symmetries
/// that are not free parameters: both are braket-Nonsymm (their bra<->ket
/// orientation defines which indices are external) and column- (particle-)
/// symmetric (they act on indistinguishable particles), and Â is additionally
/// Antisymm in bra and in ket. These factories spell those out, so that a
/// (anti)symmetrizer built programmatically is identical to one obtained by
/// deserialization; the Tensor ctors reject any contradicting symmetry.
/// @{

/// the defining symmetries of the reserved antisymmetrization operator Â
inline constexpr TensorSymmetries antisymmetrizer_symmetries{
    .perm = Symmetry::Antisymm,
    .braket = BraKetSymmetry::Nonsymm,
    .column = ColumnSymmetry::Symm};

/// the defining symmetries of the reserved symmetrization operator Ŝ
inline constexpr TensorSymmetries symmetrizer_symmetries{
    .perm = Symmetry::Nonsymm,
    .braket = BraKetSymmetry::Nonsymm,
    .column = ColumnSymmetry::Symm};

/// @brief makes an antisymmetrization operator Â
/// @param bra_indices the bra ("upper") external indices
/// @param ket_indices the ket ("lower") external indices
/// @return an ExprPtr to the Â Tensor
template <range_of_castables_to_index IndexRange1,
          range_of_castables_to_index IndexRange2>
ExprPtr make_antisymmetrizer(const bra<IndexRange1> &bra_indices,
                             const ket<IndexRange2> &ket_indices) {
  return ex<Tensor>(Tensor(reserved::antisymm_label(), bra_indices, ket_indices,
                           antisymmetrizer_symmetries));
}

/// @brief makes an antisymmetrization operator Â
/// @param bra_indices the bra ("upper") external indices
/// @param ket_indices the ket ("lower") external indices
/// @param aux_indices the aux indices
/// @return an ExprPtr to the Â Tensor
template <range_of_castables_to_index IndexRange1,
          range_of_castables_to_index IndexRange2,
          range_of_castables_to_index IndexRange3>
ExprPtr make_antisymmetrizer(const bra<IndexRange1> &bra_indices,
                             const ket<IndexRange2> &ket_indices,
                             const aux<IndexRange3> &aux_indices) {
  return ex<Tensor>(Tensor(reserved::antisymm_label(), bra_indices, ket_indices,
                           aux_indices, antisymmetrizer_symmetries));
}

/// @brief makes a symmetrization operator Ŝ
/// @param bra_indices the bra ("upper") external indices
/// @param ket_indices the ket ("lower") external indices
/// @return an ExprPtr to the Ŝ Tensor
template <range_of_castables_to_index IndexRange1,
          range_of_castables_to_index IndexRange2>
ExprPtr make_symmetrizer(const bra<IndexRange1> &bra_indices,
                         const ket<IndexRange2> &ket_indices) {
  return ex<Tensor>(Tensor(reserved::symm_label(), bra_indices, ket_indices,
                           symmetrizer_symmetries));
}

/// @brief makes a symmetrization operator Ŝ
/// @param bra_indices the bra ("upper") external indices
/// @param ket_indices the ket ("lower") external indices
/// @param aux_indices the aux indices
/// @return an ExprPtr to the Ŝ Tensor
template <range_of_castables_to_index IndexRange1,
          range_of_castables_to_index IndexRange2,
          range_of_castables_to_index IndexRange3>
ExprPtr make_symmetrizer(const bra<IndexRange1> &bra_indices,
                         const ket<IndexRange2> &ket_indices,
                         const aux<IndexRange3> &aux_indices) {
  return ex<Tensor>(Tensor(reserved::symm_label(), bra_indices, ket_indices,
                           aux_indices, symmetrizer_symmetries));
}

/// @}

}  // namespace sequant

#endif  // SEQUANT_EXPRESSIONS_TENSOR_HPP
