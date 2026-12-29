//
// Created by Eduard Valeyev on 2019-04-01.
//

#ifndef SEQUANT_CONVENTION_HPP
#define SEQUANT_CONVENTION_HPP

#include <SeQuant/domain/mbpt/fwd.hpp>

#include <SeQuant/core/basis.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/index_basis_registry.hpp>

#include <cstdint>
#include <limits>
#include <string_view>

namespace sequant {
namespace mbpt {

/// @brief Conventions for partitioning the single-particle Hilbert space
enum class Convention : std::uint8_t {
  Minimal,  //!< occupied/hole + unoccupied/particle + their union
  SR,       //!< single determinant reference: occupied (frozen + active) +
            //!< unoccupied (active + frozen)
  MR,  //!< multi determinant reference: occupied (frozen + active) + active +
       //!< unoccupied (active + frozen)
  MinimalMR,  //!< MR, without frozen spaces
  F12,        //!< SR + complement from complete basis, used for F12 methods
  QCiFS       //!< ``Quantum Chemistry in Fock Space'' = superset of above
};

/// @brief Conventions for representing spin quantum numbers
enum class SpinConvention : std::uint8_t {
  None,  //!< particles are assumed spin-free, spin bits are set to Spin::none
  Default,  //!< fermions are assumed spin-1/2 (Spin::any, Spin::up,
            //!< Spin::down), bosons are spin-free (Spin::none)
  Legacy,  //!< all particles are assumed spin-free, spin bits set to Spin::null
};

/// @brief installs the index basis registry of a convention and the
///        single-product vacuum into the default Context
///
/// Every other setting of the current default Context, including the
/// canonicalizer configuration, is kept.
/// @throw Exception if the calling thread has an active scoped context (see
/// set_scoped_default_context()), whose settings would otherwise be
/// installed process-wide
void load(Convention conv = Convention::Minimal,
          SpinConvention spconv = SpinConvention::Default);

/// @brief decorate IndexSpace labels with spin
std::wstring decorate_label(std::wstring label, bool up);

/// @brief add fermionic spin spaces to registry
void add_fermi_spin(IndexBasisRegistry& ibr);

/// the basis instance add_ao_basis registers the OBS AO basis as: above every
/// CSV instance, below the PAO one, so an AO basis sorts after every other
/// basis of its space (IndexBasis orders by space, then instance)
inline constexpr IndexBasis::instance_type default_ao_basis_instance =
    std::numeric_limits<IndexBasis::instance_type>::max() - 1;

/// @brief registers the OBS AO basis `μ` as a named instance of the orbital
/// space it spans, with a general metric (the AOs are not orthonormal)

/// The OBS AOs span the complete space less the CABS, if the registry has a
/// space spelled `α'` (`p` in the single-reference conventions, also those
/// with an ABS); that space must be registered. The basis instance is
/// default_ao_basis_instance; register `μ` by hand, with
/// IndexBasisRegistry::add(label, space, instance, spec), for another. The
/// extent defaults to the space's dimension (populate it with
/// IndexBasisRegistry::extent(label, n) before the registry is given to a
/// Context, which holds it immutable). No spin-cased counterparts (`μ↑`,
/// `μ↓`) are registered, unlike by add_pao_basis(): the AO basis is the
/// target of csv_transform() after spin tracing, and spin-casing an index in
/// it throws (see make_spinalpha()) unless they are registered by hand. The
/// other AO bases of a computation (a VBS, an ABS and their unions) are the
/// layout of the program's basis registry, which registers them itself.
/// @param ibr the IndexBasisRegistry to which add the AO basis
/// @param spin_any the quantum numbers of the spin-agnostic orbital spaces
///        in the target convention (Spin::null for SpinConvention::Legacy,
///        else Spin::any)
/// @throw Exception if `μ` is already registered, the instance is named over
///        the space, a space that includes it or one it includes (`μ` and that
///        basis would be a basis and its part), or the space is not
///        registered; the registry is then left untouched
void add_ao_basis(std::shared_ptr<IndexBasisRegistry>& ibr,
                  IndexSpace::QuantumNumbers spin_any);

/// @deprecated the VBS and ABS AO bases are the layout of the program's basis
/// registry, which registers them itself; this registers MPQC's layout from
/// the labels of SeQuant's single-reference conventions: the OBS AO basis `μ`
/// spans `p`, or `m` with \p vbs; with \p vbs the VBS AO basis `Α` spans `e`
/// and `Γ` = `μ` + `Α` spans their union; with \p abs the ABS AO basis `σ`
/// spans `α'`, `ρ` = `μ` + `σ` spans the union of the OBS and `α'`, and with
/// \p vbs also `Ρ` = `Γ` + `σ` spans the union of all three. Every space a
/// basis spans must be registered. Each basis is an instance of its own,
/// counting down from \p instance in the order above: one AO basis is not the
/// part of another in a subspace, since the other AOs of a union overlap with
/// that subspace. The instances so taken (up to six, \p instance down to
/// \p instance - 5) can no longer serve as unnamed instances of these spaces
/// or their subspaces: an index given one over a subspace is taken as the part
/// of the AO basis there, and is rejected unless that part is registered (see
/// IndexBasisRegistry::resolve()). Keep \p instance clear of the instance
/// numbers the program uses otherwise (e.g. for CSVs); the default is. A
/// basis whose instance is already named over the space, a space that
/// includes it or one it includes is rejected, as by
/// add_ao_basis(ibr, spin_any). An integer third argument still selects this
/// overload
/// (`add_ao_basis(ibr, spin_any, 1)` is \p vbs); an instance cannot be given
/// to add_ao_basis(ibr, spin_any).
/// @param vbs if true, have separate virtual basis
/// @param abs if true, have an auxiliary (F12) basis
/// @param instance the basis instance of `μ`
[[deprecated(
    "the VBS and ABS AO bases are the program's basis-registry layout; "
    "register them there, and the OBS AO basis with add_ao_basis(ibr, "
    "spin_any)")]] void
add_ao_basis(std::shared_ptr<IndexBasisRegistry>& ibr,
             IndexSpace::QuantumNumbers spin_any, bool vbs, bool abs = false,
             IndexBasis::instance_type instance = default_ao_basis_instance);

/// @deprecated the AO bases are named instances of the orbital spaces, see
/// add_ao_basis(), to which this forwards; unlike the AO spaces this used to
/// register, the bases need every space they span registered
[[deprecated("the AO bases are named basis instances; use add_ao_basis")]] void
add_ao_spaces(std::shared_ptr<IndexBasisRegistry>& ibr,
              IndexSpace::QuantumNumbers spin_any, bool vbs = false,
              bool abs = false);

/// @brief add DF spaces to registry
void add_df_spaces(std::shared_ptr<IndexBasisRegistry>& ibr);

/// @brief add THC spaces to registry
void add_thc_spaces(std::shared_ptr<IndexBasisRegistry>& ibr);

/// @deprecated the PAO basis is a named instance of the particle space, see
/// add_pao_basis(), to which this forwards; like it, this registers the OBS
/// AO basis `μ` if \p ibr has none, which add_ao_spaces() cannot then
/// register, so call that one first
[[deprecated(
    "the PAO basis is a named basis instance; use add_pao_basis")]] void
add_pao_spaces(std::shared_ptr<IndexBasisRegistry>& ibr,
               IndexSpace::QuantumNumbers spin_any);

/// the basis instance add_pao_basis registers by default: above every CSV
/// instance, so a PAO basis sorts after every other basis of the particle
/// space (IndexBasis orders by space, then instance)
inline constexpr IndexBasis::instance_type default_pao_basis_instance =
    std::numeric_limits<IndexBasis::instance_type>::max();

/// @brief what add_pao_basis() registers the PAO basis with besides the
/// particle space: each member is given by name, and each has a default
struct PAOBasisSpec {
  /// the label the PAO basis is registered under
  std::wstring_view label = L"μ̃";
  /// the label of the AO basis the PAOs are projected from, which they follow
  std::wstring_view ao_basis = L"μ";
  /// the basis instance of the PAO basis
  IndexBasis::instance_type instance = default_pao_basis_instance;
};

/// @brief registers the PAO basis as a named instance of the particle space
/// less the part of it that the reference occupies

/// expects \p ibr to have a defined particle space. The PAOs are the AOs
/// with the orbitals that the reference occupies projected out, so they span
/// the particle space less its reference-occupied part: all of it in a
/// single-reference convention, the virtual space (without the active
/// orbitals) in a multireference one; "particle space" stands for that space
/// below. The entry follows the AO basis they
/// are projected from (IndexBasisRegistry::follow()), `spec.ao_basis`: the
/// OBS AO basis `μ` by default, which add_ao_basis() registers first if
/// \p ibr has no `μ`; any other AO basis (e.g. the OBS+VBS one of a program
/// with a separate virtual basis) must be registered already, and must span
/// the particle space. The PAO bases' extent, metric (general) and field are
/// those of that basis, set through its label (populate the extent with
/// IndexBasisRegistry::extent(label, n) before the registry is given to a
/// Context, which holds it immutable). The α- and β-spin PAO bases are
/// registered alongside, as the same instance of the spin-cased particle
/// spaces (if \p ibr has them) under the spin-annotated label (`μ̃↑`,
/// `μ̃↓`), so that a PAO index can be spin-cased (see make_spinalpha());
/// they follow the same basis, since the AOs do not depend on spin.
/// @param spin_any the quantum numbers of the spin-agnostic particle space
/// @param spec the label, the AO basis and the instance of the PAO basis, by
///        name (see PAOBasisSpec), e.g. `{.ao_basis = L"Γ"}`
/// @throw Exception if the label is that of the AO basis or it or a
///        spin-annotated version of it is already registered, if the
///        instance is already named over a particle space, a space that
///        includes it or one it includes (as that of the AO basis is: the
///        PAOs are not a part of it), if the AO basis is
///        missing and is not `μ` or `μ` cannot be registered (see
///        add_ao_basis()), or if it is registered but is a space, follows an
///        entry itself or does not span the particle space; the registry is
///        then left untouched
void add_pao_basis(std::shared_ptr<IndexBasisRegistry>& ibr,
                   IndexSpace::QuantumNumbers spin_any,
                   const PAOBasisSpec& spec = {});

/// @brief add batching spaces to registry
void add_batching_spaces(std::shared_ptr<IndexBasisRegistry>& ibr);

/// @name built-in definitions of IndexSpace
/// @{

/// Most standard models only need 2 base spaces, occupied and unoccupied.
/// This is minimal partitioning sufficient for computing expectation values
/// in context of single-reference MBPT.
std::shared_ptr<IndexBasisRegistry> make_min_sr_spaces(
    SpinConvention scv = SpinConvention::Default);

/// Common partitioning for single reference F12 calculations.
/// notably, this set contains an other_unoccupied space, α', commonly used to
/// construct an approximately complete representation
std::shared_ptr<IndexBasisRegistry> make_F12_sr_spaces(
    SpinConvention spconv = SpinConvention::Default);

/// Multireference partitioning contains an active space, x, which is assumed to
/// have partial occupancy although it is considered unoccupied with respect to
/// a SingleProduct Vacuum. This leads to a variety of additional composite
/// spaces with may or may not be occupied.
std::shared_ptr<IndexBasisRegistry> make_mr_spaces(
    SpinConvention spconv = SpinConvention::Default);

/// like make_mr_spaces, but without frozen orbitals
std::shared_ptr<IndexBasisRegistry> make_min_mr_spaces(
    SpinConvention spconv = SpinConvention::Default);

/// 'Standard' choice of partitioning orbitals in a single reference.
/// Includes frozen_core, active_occupied, active_unoccupied, and
/// inactive_unoccupied orbitals as base spaces.
std::shared_ptr<IndexBasisRegistry> make_sr_spaces(
    SpinConvention spconv = SpinConvention::Default);

/// Legacy partitioning similar to previous versions of SeQuant which had
/// compile time hard coded partitioning. This is useful when verifying
/// previously obtained results which have been canonicalized in this context.
std::shared_ptr<IndexBasisRegistry> make_legacy_spaces(
    SpinConvention spconv = SpinConvention::Default);

/// make fermi and bose space registries for multicomponent models
std::pair<std::shared_ptr<IndexBasisRegistry>,
          std::shared_ptr<IndexBasisRegistry>>
make_fermi_and_bose_spaces(SpinConvention spconv = SpinConvention::Default);

/// @}

/// @brief Checks whether IBR has batching space labelled by "z"
/// @throws Assertion failure if batching space "z" is not found in the registry
inline void check_for_batching_space() {
  SEQUANT_ASSERT(
      sequant::get_default_context().index_basis_registry()->contains(L"z"));
}

}  // namespace mbpt
}  // namespace sequant

#endif  // SEQUANT_CONVENTION_HPP
