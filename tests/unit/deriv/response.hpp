#ifndef SEQUANT_TESTS_UNIT_DERIV_RESPONSE_HPP
#define SEQUANT_TESTS_UNIT_DERIV_RESPONSE_HPP

#include <SeQuant/core/container.hpp>
#include <SeQuant/core/expr_fwd.hpp>
#include <SeQuant/core/index.hpp>

#include <cstddef>
#include <functional>
#include <string_view>

namespace sequant::mbpt {
class CC;
}

namespace sequant::deriv::test {

/// the strength ε{;;z_k}:N-N-N
ExprPtr strength_at(int k);

/// @p label {a_1…a_r;i_1…i_r}:A-N-S of rank r = @p rank , as t and iṫ
ExprPtr excitation_leaf(std::wstring_view label, std::size_t rank);

/// @p label {i_1…i_r;a_1…a_r}:A-N-S of rank r = @p rank , as λ
ExprPtr deexcitation_leaf(std::wstring_view label, std::size_t rank);

/// the simplified ground-state Lagrangian ⟨0|(1+Λ) H̄|0⟩ of @p cc , whose
/// excitation rank is @p rank , with Λ as @p cc builds it
ExprPtr ground_state_lagrangian(const mbpt::CC& cc, std::size_t rank);

/// z_1 … z_n
container::set<Index> z_indices(std::size_t n);

/// the derivative of @p e by ε{;;z_1} … ε{;;z_n}, or n times by @p strength
/// if it is a Variable, where @p strength is zero
ExprPtr strength_derivative(const ExprPtr& e, const ExprPtr& strength,
                            std::size_t n);

/// @p e with each tensor labelled @p label replaced by what @p make returns
ExprPtr with_leaves_replaced(const ExprPtr& e, std::wstring_view label,
                             const std::function<ExprPtr(const Tensor&)>& make);

/// for each product of @p e expanded, the number of slots of each index
container::svector<container::map<Index, std::size_t>> slots_per_product(
    const ExprPtr& e);

/// the most slots an index of a product of @p e takes
std::size_t max_slots(const ExprPtr& e);

/// the number of nonzero products of @p e expanded, by their number of
/// tensors labelled ε
container::map<std::size_t, std::size_t> products_by_degree(const ExprPtr& e);

/// the frequency ω{;;z_91,z_92}:N-S-N, the tensor that gives the frequency
/// tensor's label and symmetries; its index names are not used
ExprPtr frequency();

/// @p e with each ω{;;u,z} replaced by the scalar ω times δ{u;z}: a diagonal
/// frequency, as CC::tʼ() and CC::λʼ() write it
ExprPtr with_scalar_frequency(const ExprPtr& e);

}  // namespace sequant::deriv::test

#endif  // SEQUANT_TESTS_UNIT_DERIV_RESPONSE_HPP
