#include <SeQuant/domain/mbpt/models/hf.hpp>

#include <SeQuant/core/context.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index_basis_registry.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/domain/mbpt/context.hpp>
#include <SeQuant/domain/mbpt/op.hpp>
#include <SeQuant/domain/mbpt/op_registry.hpp>
#include <SeQuant/domain/mbpt/utils.hpp>
#include <SeQuant/domain/mbpt/vac_av.hpp>

#include <string>
#include <string_view>
#include <utility>

namespace sequant::mbpt::hf {

namespace {

constexpr std::wstring_view rotation_label = L"κ̂";

[[noreturn]] void reject(std::string_view function, const std::string& text) {
  throw Exception("mbpt::hf::" + std::string(function) + ": " + text);
}

/// the reference-occupied space and its complement, after the checks every
/// function here makes
std::pair<IndexSpace, IndexSpace> spaces(std::string_view function) {
  if (get_default_context().vacuum() != Vacuum::SingleProduct ||
      !detail::reference_is_vacuum())
    reject(function,
           "the vacuum must be SingleProduct and the reference the vacuum");
  if (get_default_mbpt_context().csv() == CSV::Yes)
    reject(function,
           "orbital rotations with pair-specific orbitals are not supported");
  // the reference being the vacuum, the vacuum-unoccupied space is the
  // complement of the reference-occupied one
  const auto ibr = get_default_context().index_basis_registry();
  const auto occupied = ibr->reference_occupied_space(Spin::any);
  try {
    return {occupied, ibr->vacuum_unoccupied_space(Spin::any)};
  } catch (const Exception&) {
    reject(function, "the unoccupied space is not registered");
  }
}

/// the default mbpt context, its operator registry copied and holding κ̂ as
/// a non-Hermitian excitation operator
Context rotation_context(std::string_view function) {
  auto result = get_default_mbpt_context().clone();
  const auto registry = result.mutable_op_registry();
  const std::wstring label(rotation_label);
  if (!registry->contains(label))
    registry->add(label, OpClass::Ex);
  else if (registry->to_class(label) != OpClass::Ex ||
           registry->hermiticity(label) != Hermiticity::NonHermitian ||
           registry->has_basis_grants(label))
    reject(function,
           "the operator label κ̂ is registered, but not as a non-Hermitian "
           "excitation operator without basis grants");
  return result;
}

ExprPtr rotated(std::string_view function, std::size_t order,
                const std::pair<IndexSpace, IndexSpace>& s) {
  const auto scope =
      set_scoped_default_mbpt_context(rotation_context(function));
  const auto K = ex<op_t>(
      [] { return rotation_label; },
      [s] {
        return OpMaker<Statistics::FermiDirac>(std::wstring(rotation_label),
                                               ncre(1), nann(1), cre(s.second),
                                               ann(s.first))();
      },
      [s](qnc_t& qns) {
        qns = combine(generic_excitation_qns(1, 1, s.second, s.first), qns);
      });
  return simplify(op::ref_av(lst(op::H(), K - adjoint(K), order)));
}

}  // namespace

ExprPtr rotated_energy(std::size_t order) {
  return rotated("rotated_energy", order, spaces("rotated_energy"));
}

}  // namespace sequant::mbpt::hf
