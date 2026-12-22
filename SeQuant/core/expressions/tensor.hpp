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
///       braket symmetry is *derived* from #hermiticity and the tensor's base
///       field. Prefer #hermiticity for field-agnostic physical facts.
struct TensorSymmetries {
  /// bra/ket permutational symmetry
  std::optional<Symmetry> perm = std::nullopt;
  /// bra<->ket exchange symmetry (an alternative to #hermiticity; see note)
  std::optional<BraKetSymmetry> braket = std::nullopt;
  /// abstract (field-agnostic) adjoint symmetry
  std::optional<Hermiticity> hermiticity = std::nullopt;
  /// particle (column) permutation symmetry
  std::optional<ColumnSymmetry> column = std::nullopt;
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
  /// *derived* from #hermiticity and the tensor's #base_field via
  /// to_braket_symmetry().
  struct Defaults {
    /// default bra/ket permutational Symmetry
    static constexpr Symmetry symmetry = Symmetry::Nonsymm;
    /// default (field-agnostic) Hermiticity; the observable BraKetSymmetry is
    /// derived from this and the tensor's base field
    static constexpr Hermiticity hermiticity = Hermiticity::NonHermitian;
    /// default particle-exchange ColumnSymmetry
    static constexpr ColumnSymmetry column_symmetry = ColumnSymmetry::Nonsymm;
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

  /// the four symmetry attributes of a Tensor, fully resolved (no defaulting
  /// left to do)
  struct ResolvedSymmetries {
    Symmetry symmetry;
    BraKetSymmetry braket_symmetry;
    Hermiticity hermiticity;
    ColumnSymmetry column_symmetry;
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
  ///   computed from the (explicit or default) #Hermiticity and the tensor's
  ///   @p base_fld via to_braket_symmetry().
  /// - #Symmetry, #Hermiticity and #ColumnSymmetry fall back to the *fixed*
  ///   library defaults in Tensor::Defaults -- the safest, fully non-symmetric
  ///   / non-Hermitian choice -- when not specified.
  /// @param syms the (partially specified) symmetry pack
  /// @param base_fld the tensor's #base_field, used to derive the
  ///        #BraKetSymmetry from the #Hermiticity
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
    const Hermiticity h_resolved =
        syms.hermiticity.value_or(Defaults::hermiticity);
    const BraKetSymmetry bks_resolved =
        syms.braket.has_value() ? *syms.braket
                                : to_braket_symmetry(h_resolved, base_fld);
    // #braket and #hermiticity spell the same underlying trait, so a caller
    // that gives both must give a consistent pair. N.B. the comparison is on
    // the *derived* braket symmetry, so pinning AntiHermitian (which
    // BraKetSymmetry cannot represent) alongside its Nonsymm braket is legal.
    if (syms.braket.has_value() && syms.hermiticity.has_value() &&
        to_braket_symmetry(*syms.hermiticity, base_fld) != *syms.braket)
      throw Exception(
          "Tensor: the given BraKetSymmetry and Hermiticity contradict each "
          "other");
    // an explicit Hermiticity is reported verbatim, to preserve traits that
    // the BraKetSymmetry round-trip cannot represent (e.g. AntiHermitian)
    const Hermiticity hermiticity_resolved =
        syms.hermiticity.has_value()
            ? *syms.hermiticity
            : (syms.braket.has_value() ? to_hermiticity(*syms.braket)
                                       : h_resolved);
    return {s_resolved,
            bks_resolved,
            hermiticity_resolved,
            ps_resolved,
            syms.column.has_value(),
            syms.perm.has_value(),
            syms.variance};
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
        column_symmetry_(rsym.column_symmetry),
        slot_variances_(detail::intern(fit_variances(rsym.variance))) {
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
        column_symmetry_(rsym.column_symmetry),
        slot_variances_(detail::intern(fit_variances(rsym.variance))) {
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
      : Tensor(std::forward<S>(label), bra_indices, ket_indices, aux_indices,
               reserved_tag{},
               resolve_symmetries(
                   syms, sequant::base_field(make_indices(bra_indices),
                                             make_indices(ket_indices)))) {}

  // defaulting reserved-tag ctor (move form)
  template <basic_string_convertible S>
  Tensor(S &&label, bra<index_container_type> &&bra_indices,
         ket<index_container_type> &&ket_indices,
         aux<aux_container_type> &&aux_indices, reserved_tag,
         const TensorSymmetries &syms = {})
      // base_field() takes its arguments by value and the indices are moved
      // only in the delegated ctor's member-init list, so this reads them
      // intact
      : Tensor(std::forward<S>(label), std::move(bra_indices),
               std::move(ket_indices), std::move(aux_indices), reserved_tag{},
               resolve_symmetries(
                   syms, sequant::base_field(bra_indices, ket_indices))) {}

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
  template <basic_string_convertible S, range_of_castables_to_index IndexRange1,
            range_of_castables_to_index IndexRange2>
  Tensor(S &&label, const bra<IndexRange1> &bra_indices,
         const ket<IndexRange2> &ket_indices,
         std::optional<Symmetry> s = std::nullopt,
         std::optional<BraKetSymmetry> bks_opt = std::nullopt,
         std::optional<ColumnSymmetry> ps = std::nullopt)
      : Tensor(std::forward<S>(label), bra_indices, ket_indices, sequant::aux{},
               reserved_tag{},
               TensorSymmetries{.perm = s, .braket = bks_opt, .column = ps}) {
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
  template <basic_string_convertible S, range_of_castables_to_index IndexRange1,
            range_of_castables_to_index IndexRange2,
            range_of_castables_to_index IndexRange3>
  Tensor(S &&label, const bra<IndexRange1> &bra_indices,
         const ket<IndexRange2> &ket_indices,
         const aux<IndexRange3> &aux_indices,
         std::optional<Symmetry> s = std::nullopt,
         std::optional<BraKetSymmetry> bks_opt = std::nullopt,
         std::optional<ColumnSymmetry> ps = std::nullopt)
      : Tensor(std::forward<S>(label), bra_indices, ket_indices, aux_indices,
               reserved_tag{},
               TensorSymmetries{.perm = s, .braket = bks_opt, .column = ps}) {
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
  template <basic_string_convertible S>
  Tensor(S &&label, bra<index_container_type> &&bra_indices,
         ket<index_container_type> &&ket_indices,
         std::optional<Symmetry> s = std::nullopt,
         std::optional<BraKetSymmetry> bks_opt = std::nullopt,
         std::optional<ColumnSymmetry> ps = std::nullopt)
      : Tensor(std::forward<S>(label), std::move(bra_indices),
               std::move(ket_indices), sequant::aux{}, reserved_tag{},
               TensorSymmetries{.perm = s, .braket = bks_opt, .column = ps}) {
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
  template <basic_string_convertible S>
  Tensor(S &&label, bra<index_container_type> &&bra_indices,
         ket<index_container_type> &&ket_indices,
         aux<aux_container_type> &&aux_indices,
         std::optional<Symmetry> s = std::nullopt,
         std::optional<BraKetSymmetry> bks_opt = std::nullopt,
         std::optional<ColumnSymmetry> ps = std::nullopt)
      : Tensor(std::forward<S>(label), std::move(bra_indices),
               std::move(ket_indices), std::move(aux_indices), reserved_tag{},
               TensorSymmetries{.perm = s, .braket = bks_opt, .column = ps}) {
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
  template <basic_string_convertible S, range_of_castables_to_index IndexRange1,
            range_of_castables_to_index IndexRange2>
  Tensor(S &&label, const bra<IndexRange1> &bra_indices,
         const ket<IndexRange2> &ket_indices, Symmetry s, Hermiticity h,
         std::optional<ColumnSymmetry> ps = std::nullopt)
      // braket_symmetry_ must be derived from h before canonicalize_slots()
      // runs, so let the reserved-tag ctor do it
      : Tensor(std::forward<S>(label), bra_indices, ket_indices, sequant::aux{},
               reserved_tag{},
               TensorSymmetries{.perm = s, .hermiticity = h, .column = ps}) {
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
  template <basic_string_convertible S, range_of_castables_to_index IndexRange1,
            range_of_castables_to_index IndexRange2,
            range_of_castables_to_index IndexRange3>
  Tensor(S &&label, const bra<IndexRange1> &bra_indices,
         const ket<IndexRange2> &ket_indices,
         const aux<IndexRange3> &aux_indices, Symmetry s, Hermiticity h,
         std::optional<ColumnSymmetry> ps = std::nullopt)
      // braket_symmetry_ must be derived from h before canonicalize_slots()
      // runs, so let the reserved-tag ctor do it
      : Tensor(std::forward<S>(label), bra_indices, ket_indices, aux_indices,
               reserved_tag{},
               TensorSymmetries{.perm = s, .hermiticity = h, .column = ps}) {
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
  /// @throw Exception if @p label is a reserved density label (see
  ///        reserved::density_labels()) and this lacks its defining
  ///        symmetries, or the overlap or Kronecker delta label and this is
  ///        not between one bra and one ket index
  void set_label(std::wstring label) override {
    if (ranges::contains(reserved::density_labels(), label) ||
        label == reserved::overlap_label() ||
        label == reserved::kronecker_label()) {
      const auto previous = std::exchange(label_, std::move(label));
      try {
        if (ranges::contains(reserved::density_labels(), label_))
          check_density_symmetries();
        check_identity_shape();
      } catch (...) {
        label_ = previous;
        throw;
      }
    } else {
      label_ = std::move(label);
    }
    reset_hash_value();
  }
  /// @return the bra slot range (empty slots are occupied by null indices)
  const auto &bra() const { return bra_; }
  /// replaces the indices in the bra slots, whose number can change
  /// @param indices the new indices, one per slot
  /// @note if every bra slot had the same variance, every new one has it,
  /// however many there are; else slot `i` keeps its variance and a slot that
  /// is added has none
  void set_bra(index_container_type indices) {
    if (slot_variances_) {
      SlotVariances variances = *slot_variances_;
      variances.bra =
          resized_variances(variances.bra, bra_.size(), indices.size());
      slot_variances_ = detail::intern(variances);
    }
    bra_ = sequant::bra(std::move(indices));
    drop_variances_of_empty_slots();
    reset_hash_value();
  }
  /// @return the ket slot range (empty slots are occupied by null indices)
  const auto &ket() const { return ket_; }
  /// replaces the indices in the ket slots, whose number can change
  /// @param indices the new indices, one per slot
  /// @note if every ket slot had the same variance, every new one has it,
  /// however many there are; else slot `i` keeps its variance and a slot that
  /// is added has none
  void set_ket(index_container_type indices) {
    if (slot_variances_) {
      SlotVariances variances = *slot_variances_;
      variances.ket =
          resized_variances(variances.ket, ket_.size(), indices.size());
      slot_variances_ = detail::intern(variances);
    }
    ket_ = sequant::ket(std::move(indices));
    drop_variances_of_empty_slots();
    reset_hash_value();
  }
  /// @return the aux slot range (empty slots are occupied by null indices)
  const auto &aux() const { return aux_; }
  /// replaces the indices in the aux slots, whose number can change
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
  /// (field-agnostic) #hermiticity with this tensor's #base_field, resolved
  /// when this Tensor was constructed (see to_braket_symmetry).
  BraKetSymmetry braket_symmetry() const { return braket_symmetry_; }
  /// @return the Hermiticity object describing the (field-agnostic) symmetry of
  /// the abstract tensor under (Hermitian) adjoint.
  /// @sa braket_symmetry()
  Hermiticity hermiticity() const { return hermiticity_; }
  /// @return the base scalar Field of this tensor: the OR of its bra/ket
  /// indices' IndexBasis::field() (Complex dominates). Together with
  /// #hermiticity it determines #braket_symmetry.
  /// @sa sequant::base_field, IndexBasis::field
  Field base_field() const { return sequant::base_field(bra_, ket_); }
  /// @return the ColumnSymmetry object describing the symmetry of the Tensor
  /// under exchange of _columns_ (i.e., pairs of matching {bra[i],ket[i]}
  /// slot bundles).
  ColumnSymmetry column_symmetry() const { return column_symmetry_; }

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
    core_label += io::latex::utf_to_string(this->label());
    if ((this->symmetry() == Symmetry::Antisymm) && add_bar) core_label += L"}";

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

  /// @brief adjoint of a Tensor swaps its bra and ket
  virtual void adjoint() override;

  /// Replaces indices using the index map
  /// @param index_map maps Index to Index
  /// @return true if one or more indices changed
  template <template <typename, typename, typename... Args> class Map,
            typename... Args>
  bool transform_indices(const Map<Index, Index, Args...> &index_map) {
    bool mutated = false;
    ranges::for_each(indices(), [&](auto &idx) {
      if (idx.transform(index_map)) mutated = true;
    });
    if (mutated) this->reset_hash_value();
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
  // field-agnostic abstract trait; braket_symmetry_ is its resolution against
  // base_field() at construction. Not folded into the hash / static_equal:
  // braket_symmetry_ is the observable that drives canonicalization, and
  // AntiHermitian/NonHermitian currently share it.
  // N.B. not separately serialized: (de)serialization records braket_symmetry_,
  // from which hermiticity is reconstructed via to_hermiticity(); this is
  // lossless except that AntiHermitian round-trips as NonHermitian (both
  // serialize as Nonsymm). Acceptable while AntiHermitian is unused (it has no
  // distinct canonicalization behavior yet); revisit if that changes.
  Hermiticity hermiticity_ = Hermiticity::NonHermitian;
  ColumnSymmetry column_symmetry_ = ColumnSymmetry::Nonsymm;
  /// the variances of the slots, interned (see detail::intern); null if none
  /// is specified, which is the case for nearly every tensor
  const SlotVariances *slot_variances_ = nullptr;

  /// @return @p count as the storage type of the net ranks
  static std::uint16_t to_net_rank(std::size_t count) {
    SEQUANT_ENFORCE(count <= std::numeric_limits<std::uint16_t>::max(),
                    "Tensor: too many bra or ket indices");
    return static_cast<std::uint16_t>(count);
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
      hash::combine(val, column_symmetry_);
      // only if specified, so that the hash of every other tensor is what it
      // was before tensors had variances
      if (slot_variances_) hash::combine(val, variance_key());
      // N.B. adjointness is baked into the label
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
        this->symmetry() == that_cast.symmetry() &&
        this->braket_symmetry() == that_cast.braket_symmetry() &&
        this->column_symmetry() == that_cast.column_symmetry() &&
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
  ColumnSymmetry _column_symmetry() const override final {
    return column_symmetry_;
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
