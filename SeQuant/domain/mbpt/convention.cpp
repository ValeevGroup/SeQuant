//
// Created by Eduard Valeyev on 2019-04-01.
//

#include <SeQuant/domain/mbpt/convention.hpp>
#include <SeQuant/domain/mbpt/op.hpp>
#include <SeQuant/domain/mbpt/rules/df.hpp>
#include <SeQuant/domain/mbpt/space_qns.hpp>
#include <SeQuant/domain/mbpt/spin.hpp>

#include <SeQuant/core/container.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/space.hpp>
#include <SeQuant/core/utility/context.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/macros.hpp>

#include <cassert>
#include <cstdlib>
#include <memory>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace sequant {
namespace mbpt {

void load(Convention conv, SpinConvention spconv) {
  if (sequant::detail::implicit_context_overlay<
          container::map<Statistics, sequant::Context>>())
    throw Exception(
        "mbpt::load: cannot install a process-wide context while a scoped "
        "context is active on this thread");
  std::shared_ptr<IndexBasisRegistry> ibr;
  switch (conv) {
    case Convention::Minimal:
      ibr = make_min_sr_spaces(spconv);
      break;
    case Convention::SR:
      ibr = make_sr_spaces(spconv);
      break;
    case Convention::MinimalMR:
      ibr = make_min_mr_spaces(spconv);
      break;
    case Convention::MR:
      ibr = make_mr_spaces(spconv);
      break;
    case Convention::F12:
      ibr = make_F12_sr_spaces(spconv);
      break;
    case Convention::QCiFS:
      ibr = make_legacy_spaces(spconv);
      break;
  }
  sequant::Context ctx = get_default_context_snapshot();
  ctx.set(std::move(ibr));
  ctx.set(Vacuum::SingleProduct);
  set_default_context(std::move(ctx));
}

void add_fermi_spin(IndexBasisRegistry& ibr) {
  IndexBasisRegistry result = ibr;

  for (auto&& space : ibr) {
    if (space.base_key() != L"") {
      // the spin label does not change the basis, so the parent space's field
      // carries over
      IndexSpace spin_up(spinannotation_add(space.base_key(), Spin::alpha),
                         space.type(), Spin::alpha, space.dimension(),
                         space.field());
      IndexSpace spin_down(spinannotation_add(space.base_key(), Spin::beta),
                           space.type(), Spin::beta, space.dimension(),
                           space.field());
      result.add(spin_up);
      result.add(spin_down);
      result.add_kramers_partners(spin_up, spin_down);
    }
  }
  const bool nulltype_ok = true;
  result.reference_occupied_space(ibr.reference_occupied_space(nulltype_ok));
  result.vacuum_occupied_space(ibr.vacuum_occupied_space(nulltype_ok));
  result.particle_space(ibr.particle_space(nulltype_ok));
  result.hole_space(ibr.hole_space(nulltype_ok));
  result.complete_space(ibr.complete_space(nulltype_ok));

  ibr = std::move(result);
}

namespace {

/// @throw Exception, naming @p caller, if a label of @p bases is registered
/// in @p ibr, or @p instance is named there over its space, a space that
/// includes it or one it includes: the new basis and that one would then be
/// a basis and its part
void require_unregistered(
    const IndexBasisRegistry& ibr, const char* caller,
    const container::svector<std::pair<std::wstring, IndexSpace>>& bases,
    IndexBasis::instance_type instance) {
  for (const auto& [label, space] : bases) {
    if (ibr.contains(label))
      throw Exception(std::string(caller) + ": the label '" + toUtf8(label) +
                      "' is already registered");
    for (const auto& [taken, basis] : ibr.bases()) {
      if (basis.basis_instance() != instance) continue;
      if (basis.space() == space)
        throw Exception(std::string(caller) + ": instance " +
                        std::to_string(instance) + " of space " +
                        toUtf8(space.base_key()) + " is already named '" +
                        toUtf8(taken) + "'");
      const bool part = includes(basis.space(), space);
      if (part || includes(space, basis.space()))
        throw Exception(std::string(caller) + ": instance " +
                        std::to_string(instance) + " is already named '" +
                        toUtf8(taken) + "' over the space " +
                        toUtf8(basis.space().base_key()) + ", which " +
                        (part ? "includes" : "is included in") + " the space " +
                        toUtf8(space.base_key()) + " of '" + toUtf8(label) +
                        "': one would be a part of the other");
    }
  }
}

}  // namespace

void add_ao_basis(std::shared_ptr<IndexBasisRegistry>& ibr,
                  IndexSpace::QuantumNumbers spin_any) {
  // the OBS AOs span the complete space less the CABS `α'`, if one is
  // registered as a space: the CABS is the F12 complement of the OBS, and
  // has no role. Every lookup and check precedes the registration, so a
  // failure leaves the registry untouched; the space is taken by value, since
  // add() may reallocate the registry's table
  if (!ibr->complete_space(/* nulltype_ok = */ true))
    throw Exception(
        "add_ao_basis: the registry designates no complete space, which the "
        "OBS AO basis 'μ' spans");
  IndexSpace::Type obs_type = ibr->complete_space(spin_any).type();
  if (const auto* cabs = ibr->retrieve_space_ptr(L"α'"))
    obs_type = obs_type.xOr(obs_type.intersection(cabs->type()));
  const auto* obs_ptr = ibr->retrieve_space_ptr(obs_type, spin_any);
  if (!obs_ptr)
    throw Exception(
        "add_ao_basis: the AO basis 'μ' spans the complete space less the "
        "CABS, which is not registered");
  const IndexSpace obs = *obs_ptr;
  require_unregistered(*ibr, "add_ao_basis", {{L"μ", obs}},
                       default_ao_basis_instance);
  ibr->add(L"μ", obs, default_ao_basis_instance,
           {.metric = IndexBasisMetric::General});
}

void add_ao_basis(std::shared_ptr<IndexBasisRegistry>& ibr,
                  IndexSpace::QuantumNumbers spin_any, bool vbs, bool abs,
                  IndexBasis::instance_type instance) {
  // matches the MPQC layout, see spindex.h
  // this will not work for MR
  // the AOs of a basis set span an orbital space; the union of two AO bases
  // spans the union of their spaces, which must be registered. Every space is
  // looked up and every label checked before anything is registered, so a
  // failure leaves the registry untouched. The spaces are taken by value:
  // add() may reallocate the registry's table
  auto union_space = [&](std::wstring_view label, const IndexSpace& s1,
                         const IndexSpace& s2) -> IndexSpace {
    const auto* space =
        ibr->retrieve_space_ptr(s1.type() | s2.type(), spin_any);
    if (!space)
      throw Exception("add_ao_basis: the AO basis '" + toUtf8(label) +
                      "' spans the union of the spaces " +
                      toUtf8(s1.base_key()) + " and " + toUtf8(s2.base_key()) +
                      ", which is not registered");
    return *space;
  };
  container::svector<std::pair<std::wstring, IndexSpace>> bases;
  const IndexSpace obs = ibr->retrieve_space(vbs ? L"m" : L"p");
  bases.emplace_back(L"μ", obs);  // OBS AO
  IndexSpace vbs_plus;
  if (vbs) {
    const IndexSpace vbs_space = ibr->retrieve_space(L"e");
    vbs_plus = union_space(L"Γ", obs, vbs_space);
    bases.emplace_back(L"Α", vbs_space);  // VBS AO
    bases.emplace_back(L"Γ", vbs_plus);   // VBS+ = OBS + VBS
  }
  if (abs) {
    const IndexSpace abs_space = ibr->retrieve_space(L"α'");
    bases.emplace_back(L"σ", abs_space);  // ABS AO in F12 methods
    bases.emplace_back(L"ρ", union_space(L"ρ", obs, abs_space));  // OBS + ABS
    if (vbs)  // VABS+ = VBS+ + ABS
      bases.emplace_back(L"Ρ", union_space(L"Ρ", vbs_plus, abs_space));
  }
  // each basis is an instance of its own: with one instance an AO basis
  // would be the part of the union bases in its space, i.e. the other AOs of
  // a union would have no overlap with that space
  using instance_type = IndexBasis::instance_type;
  const auto last = static_cast<instance_type>(bases.size() - 1);
  if (instance < std::numeric_limits<instance_type>::min() + last)
    throw Exception("add_ao_basis: instance " + std::to_string(instance) +
                    " leaves no room below it for the instances of the " +
                    std::to_string(bases.size()) + " AO bases");
  for (instance_type i = 0; i <= last; ++i)
    require_unregistered(*ibr, "add_ao_basis", {bases[i]}, instance - i);
  for (instance_type i = 0; i <= last; ++i)
    ibr->add(bases[i].first, bases[i].second, instance - i,
             {.metric = IndexBasisMetric::General});
}

void add_ao_spaces(std::shared_ptr<IndexBasisRegistry>& ibr,
                   IndexSpace::QuantumNumbers spin_any, bool vbs, bool abs) {
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  add_ao_basis(ibr, spin_any, vbs, abs);
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
}

void add_pao_spaces(std::shared_ptr<IndexBasisRegistry>& ibr,
                    IndexSpace::QuantumNumbers spin_any) {
  add_pao_basis(ibr, spin_any);
}

void add_pao_basis(std::shared_ptr<IndexBasisRegistry>& ibr,
                   IndexSpace::QuantumNumbers spin_any,
                   const PAOBasisSpec& spec) {
  // the PAOs are the AOs projected on the particle space (of either spin),
  // so every PAO basis follows the AO basis for its extent, metric and
  // field. Everything is checked before anything is registered, so a failure
  // leaves the registry untouched. The spaces are taken by value: add() may
  // reallocate the table
  const std::wstring label(spec.label), followed(spec.ao_basis);
  if (label == followed)
    throw Exception("add_pao_basis: '" + toUtf8(label) +
                    "' is the label of the AO basis the PAO bases follow");
  // the PAOs have the orbitals that the reference occupies projected out, so
  // they span the particle space less any part of it that the reference
  // occupies (the active orbitals of a multireference convention)
  const auto particle_type = ibr->particle_space(/* nulltype_ok = */ false);
  const auto uocc_type = particle_type.xOr(particle_type.intersection(
      ibr->reference_occupied_space(/* nulltype_ok = */ true)));
  if (!uocc_type)
    throw Exception(
        "add_pao_basis: the reference occupies all of the particle space");
  container::svector<std::pair<std::wstring, IndexSpace>> bases;
  bases.emplace_back(label, ibr->retrieve_space(uocc_type, spin_any));
  for (const auto spin : {Spin::alpha, Spin::beta})
    if (const auto* uocc_spin = ibr->retrieve_space_ptr(uocc_type, spin))
      bases.emplace_back(spinannotation_add(label, spin), *uocc_spin);
  require_unregistered(*ibr, "add_pao_basis", bases, spec.instance);
  bool registered_ao = false;
  if (!ibr->contains(followed)) {
    if (followed != L"μ")
      throw Exception("add_pao_basis: the AO basis '" + toUtf8(followed) +
                      "' the PAO bases follow is not registered");
    // else the PAOs would be the part of the AO basis in the particle space
    if (spec.instance == default_ao_basis_instance)
      throw Exception("add_pao_basis: instance " +
                      std::to_string(spec.instance) +
                      " is that of the AO basis 'μ' the PAO bases follow");
    add_ao_basis(ibr, spin_any);
    registered_ao = true;
  } else if (!ibr->retrieve(followed).has_basis_instance())
    throw Exception("add_pao_basis: '" + toUtf8(followed) +
                    "' is a space, not the AO basis the PAO bases follow");
  else if (auto source = ibr->follows(followed))
    throw Exception("add_pao_basis: the AO basis '" + toUtf8(followed) +
                    "' follows '" + toUtf8(*source) +
                    "', so the PAO bases cannot follow it");
  // the AOs must span the PAOs they are projected on
  const IndexSpace ao_space = ibr->retrieve(followed).space();
  for (const auto& [l, space] : bases)
    if (!includes(ao_space, space)) {
      if (registered_ao) ibr->remove(followed);
      throw Exception("add_pao_basis: the AO basis '" + toUtf8(followed) +
                      "' spans " + toUtf8(ao_space.base_key()) +
                      ", which does not include the particle space " +
                      toUtf8(space.base_key()) + " of '" + toUtf8(l) + "'");
    }
  for (const auto& [l, space] : bases)
    ibr->add(l, space, spec.instance, {.follows = followed});
}

void add_df_spaces(std::shared_ptr<IndexBasisRegistry>& ibr) {
  // matches the MPQC layout, see spindex.h
  ibr->add(IndexSpace{L"Κ", 0b00001, TensorFactorizationQNS::df});  // DFBS AO
}

void add_batching_spaces(std::shared_ptr<IndexBasisRegistry>& ibr) {
  ibr->add(IndexSpace{L"z", 0b100000, BatchingQNS::batch});  // Batching Space
}

void add_thc_spaces(std::shared_ptr<IndexBasisRegistry>& ibr) {
  ibr->add(IndexSpace{L"L", 0b000001, TensorFactorizationQNS::thc})  // THC AO
      ;
}

std::shared_ptr<IndexBasisRegistry> make_min_sr_spaces(SpinConvention spconv) {
  auto ibr = std::make_shared<IndexBasisRegistry>();

  const auto spin_any = IndexSpace::QuantumNumbers{
      spconv == SpinConvention::Legacy ? Spin::null : Spin::any};
  ibr->add(L"i", 0b01,
           {.qns = spin_any,
            .vacuum_occupied = true,
            .reference_occupied = true,
            .hole = true})
      .add(L"a", 0b10, {.qns = spin_any, .particle = true})
      .add_union(L"p", {L"i", L"a"}, {.complete = true});
  if (spconv == SpinConvention::Default) add_fermi_spin(*ibr);
  ibr->physical_particle_attribute_mask(bitset_t(spin_any));

  return ibr;
}

// Multireference supspace uses a subset of its occupied orbitals to define a
// vacuum occupied subspace.
//  this leaves an active space which is partially occupied/unoccupied. This
//  definition is convenient when coupled with SR vacuum.
std::shared_ptr<IndexBasisRegistry> make_mr_spaces(SpinConvention spconv) {
  auto ibr = std::make_shared<IndexBasisRegistry>();

  const auto spin_any = IndexSpace::QuantumNumbers{
      spconv == SpinConvention::Legacy ? Spin::null : Spin::any};
  ibr->add(L"o", 0b00001, {.qns = spin_any})
      .add(L"i", 0b00010, {.qns = spin_any})
      .add(L"u", 0b00100, {.qns = spin_any})
      .add(L"a", 0b01000, {.qns = spin_any})
      .add(L"g", 0b10000, {.qns = spin_any})
      .add_union(L"O", {L"o", L"i"}, {.vacuum_occupied = true})
      .add_union(L"M", {L"o", L"i", L"u"}, {.reference_occupied = true})
      .add_union(L"I", {L"i", L"u"}, {.hole = true})
      .add_union(L"E", {L"u", L"a", L"g"})
      .add_union(L"A", {L"u", L"a"}, {.particle = true})
      .add_union(L"p", {L"M", L"E"}, {.complete = true});

  if (spconv == SpinConvention::Default) add_fermi_spin(*ibr);
  ibr->physical_particle_attribute_mask(bitset_t(spin_any));

  return ibr;
}

std::shared_ptr<IndexBasisRegistry> make_min_mr_spaces(SpinConvention spconv) {
  auto ibr = std::make_shared<IndexBasisRegistry>();

  const auto spin_any = IndexSpace::QuantumNumbers{
      spconv == SpinConvention::Legacy ? Spin::null : Spin::any};
  ibr->add(L"i", 0b0001, {.qns = spin_any, .vacuum_occupied = true})
      .add(L"u", 0b0010, {.qns = spin_any})
      .add(L"a", 0b0100, {.qns = spin_any})
      .add_union(L"I", {L"i", L"u"}, {.reference_occupied = true, .hole = true})
      .add_union(L"A", {L"u", L"a"}, {.particle = true})
      .add_union(L"p", {L"I", L"a"}, {.complete = true});

  if (spconv == SpinConvention::Default) add_fermi_spin(*ibr);
  ibr->physical_particle_attribute_mask(bitset_t(spin_any));

  return ibr;
}

std::shared_ptr<IndexBasisRegistry> make_sr_spaces(SpinConvention spconv) {
  auto ibr = std::make_shared<IndexBasisRegistry>();

  const auto spin_any = IndexSpace::QuantumNumbers{
      spconv == SpinConvention::Legacy ? Spin::null : Spin::any};
  ibr->add(L"o", 0b0001, {.qns = spin_any})
      .add(L"i", 0b0010, {.qns = spin_any, .hole = true})
      .add(L"a", 0b0100, {.qns = spin_any, .particle = true})
      .add(L"g", 0b1000, {.qns = spin_any})
      .add_union(L"m", {L"o", L"i"},
                 {.vacuum_occupied = true, .reference_occupied = true})
      .add_union(L"e", {L"a", L"g"})
      .add_union(L"x", {L"i", L"a"})
      .add_union(L"p", {L"m", L"e"}, {.complete = true});
  if (spconv == SpinConvention::Default) add_fermi_spin(*ibr);
  ibr->physical_particle_attribute_mask(bitset_t(spin_any));

  return ibr;
}

std::shared_ptr<IndexBasisRegistry> make_F12_sr_spaces(SpinConvention spconv) {
  auto ibr = std::make_shared<IndexBasisRegistry>();

  const auto spin_any = IndexSpace::QuantumNumbers{
      spconv == SpinConvention::Legacy ? Spin::null : Spin::any};
  ibr->add(L"o", 0b00001, {.qns = spin_any})
      .add(L"i", 0b00010, {.qns = spin_any, .hole = true})
      .add(L"a", 0b00100, {.qns = spin_any, .particle = true})
      .add(L"g", 0b01000, {.qns = spin_any})
      .add(L"α'", 0b10000, {.qns = spin_any})
      .add_union(L"m", {L"o", L"i"},
                 {.vacuum_occupied = true, .reference_occupied = true})
      .add_union(L"e", {L"a", L"g"})
      .add_union(L"x", {L"i", L"a"})
      .add_union(L"p", {L"m", L"e"})
      .add_unIon(L"h", {L"x", L"g"})
      .add_unIon(L"c", {L"g", L"α'"})
      .add_union(L"α", {L"e", L"α'"})
      .add_union(L"H", {L"i", L"α"})
      .add_union(L"κ", {L"p", L"α'"}, {.complete = true});
  if (spconv == SpinConvention::Default) add_fermi_spin(*ibr);
  ibr->physical_particle_attribute_mask(bitset_t(spin_any));

  return ibr;
}

std::shared_ptr<IndexBasisRegistry> make_legacy_spaces(SpinConvention spconv) {
  auto ibr = std::make_shared<IndexBasisRegistry>();

  const auto spin_any = IndexSpace::QuantumNumbers{
      spconv == SpinConvention::Legacy ? Spin::null : Spin::any};
  ibr->add(L"o", 0b0000001, {.qns = spin_any})
      .add(L"n", 0b0000010, {.qns = spin_any})
      .add(L"i", 0b0000100, {.qns = spin_any, .hole = true})
      .add(L"u", 0b0001000, {.qns = spin_any})
      .add(L"a", 0b0010000, {.qns = spin_any, .particle = true})
      .add(L"g", 0b0100000, {.qns = spin_any})
      .add(L"α'", 0b1000000, {.qns = spin_any})
      .add_union(L"m", {L"o", L"n", L"i"},
                 {.vacuum_occupied = true, .reference_occupied = true})
      .add_union(L"M", {L"m", L"u"})
      .add_union(L"e", {L"a", L"g"})
      .add_union(L"E", {L"u", L"e"})
      .add_union(L"x", {L"i", L"u", L"a"})
      .add_union(L"p", {L"m", L"x", L"e"})
      .add_union(L"κ", {L"p", L"α'"}, {.complete = true});

  if (spconv == SpinConvention::Default) add_fermi_spin(*ibr);
  ibr->physical_particle_attribute_mask(bitset_t(spin_any));

  return ibr;
}

std::pair<std::shared_ptr<IndexBasisRegistry>,
          std::shared_ptr<IndexBasisRegistry>>
make_fermi_and_bose_spaces(SpinConvention spconv) {
  auto ibr = std::make_shared<IndexBasisRegistry>();

  const auto fspin_any = IndexSpace::QuantumNumbers{
      spconv == SpinConvention::Legacy ? Spin::null : Spin::any};
  ibr->add(L"i", 0b001, {.qns = fspin_any})  // fermi occupied
      .add(L"a", 0b010, {.qns = fspin_any})  // fermi unoccupied
      .add_union(L"p", {L"i", L"a"})         // fermi all
      ;
  if (spconv == SpinConvention::Default) add_fermi_spin(*ibr);
  const auto bspin_any = IndexSpace::QuantumNumbers{Spin::any};
  ibr->add(L"β", 0b100, {.qns = bspin_any});  // bose

  auto fermi_ibr = std::make_shared<IndexBasisRegistry>(ibr->bases());
  fermi_ibr->vacuum_occupied_space(L"i");
  fermi_ibr->reference_occupied_space(L"i");
  fermi_ibr->hole_space(L"i");
  fermi_ibr->particle_space(L"a");
  fermi_ibr->complete_space(L"p");
  fermi_ibr->physical_particle_attribute_mask(bitset_t(fspin_any));

  auto bose_ibr = std::make_shared<IndexBasisRegistry>(ibr->bases());
  bose_ibr->vacuum_occupied_space(IndexSpace::null);
  bose_ibr->reference_occupied_space(IndexSpace::null);
  bose_ibr->hole_space(IndexSpace::null);
  bose_ibr->particle_space(L"β");
  bose_ibr->complete_space(L"β");
  bose_ibr->physical_particle_attribute_mask(bitset_t(bspin_any));

  return std::make_pair(std::move(fermi_ibr), std::move(bose_ibr));
}

}  // namespace mbpt
}  // namespace sequant
