#ifndef SEQUANT_DOMAIN_MBPT_MODELS_HF_HPP
#define SEQUANT_DOMAIN_MBPT_MODELS_HF_HPP

#include <SeQuant/core/expr_fwd.hpp>

#include <cstddef>

namespace sequant::mbpt::hf {

/// @return the Hartree-Fock energy as a function of an orbital rotation,
/// ⟨0|e^(−(K̂ − K̂⁺)) H e^(K̂ − K̂⁺)|0⟩ − ⟨0|H|0⟩ through @p order in κ,
/// simplified, where K̂ = Σ κ̂{a;i} a†_a a_i takes every orbital of the
/// reference-occupied space (i) into every orbital of its complement (a),
/// which in an F12 context includes the CABS orbitals.
/// H is op::H(), normal ordered, so ⟨0|H|0⟩ is not part of the result. Its
/// derivatives at κ = 0 are the electronic gradient and Hessian.
/// Needs the operator registry of the default mbpt context to hold the
/// operators of op::H(). For the duration of the call, κ̂ is added to a copy
/// of it as a non-Hermitian excitation operator, so the caller's registry
/// need not hold κ̂ and is left unchanged
/// @throw Exception if the vacuum is not Vacuum::SingleProduct, the reference
/// is not the vacuum, the unoccupied space is not registered, the mbpt
/// context has CSV::Yes (orbital rotations with pair-specific orbitals are not
/// supported), or the operator registry holds κ̂ other than as a
/// non-Hermitian excitation operator without basis grants
[[nodiscard]] ExprPtr rotated_energy(std::size_t order);

}  // namespace sequant::mbpt::hf

#endif  // SEQUANT_DOMAIN_MBPT_MODELS_HF_HPP
