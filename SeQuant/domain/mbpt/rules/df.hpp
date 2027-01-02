//
// Created by Eduard Valeyev on 3/8/25.
//

#ifndef SEQUANT_DOMAIN_MBPT_RULES_DF_HPP
#define SEQUANT_DOMAIN_MBPT_RULES_DF_HPP

#include <SeQuant/core/expr_fwd.hpp>
#include <SeQuant/core/space.hpp>

#include <string_view>

namespace sequant::mbpt {

///
/// Converts the 4-center (2-electron integral) tensors into a (antisymmetrized)
/// product of two rank-3 tensors. Each bra and ket slot of a factor has the
/// variance (SlotVariance) of the slot of the decomposed tensor that its index
/// comes from; the slots of the auxiliary index have none.
///
/// \param expr The expression to be density-fit.
/// \param aux_space The index space representing the auxiliary indices
/// introduced through the decomposition.
/// \param tensor_label The label of the tensor that shall be decomposed; only
/// a tensor with 2 bra and 2 ket slots, none of them empty, and no auxiliary
/// slots is decomposed
/// \param factor_label The label of the rank-3 tensors used in the
/// decomposition.
/// \return The density-fitted expression (potentially unchanged,
/// if the target tensor was not contained in the given expression)
///
[[nodiscard]] ExprPtr density_fit(ExprPtr const& expr, IndexSpace aux_space,
                                  std::wstring_view tensor_label,
                                  std::wstring_view factor_label);

namespace detail {
/// \return true if \p tensor has 2 bra and 2 ket slots, none of them empty,
/// and no auxiliary slots: the tensors that density_fit() and
/// tensor_hypercontract() decompose
bool has_two_particle_slots(const Tensor& tensor);
}  // namespace detail

}  // namespace sequant::mbpt

#endif  // SEQUANT_DOMAIN_MBPT_RULES_DF_HPP
