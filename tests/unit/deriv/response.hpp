#ifndef SEQUANT_TESTS_UNIT_DERIV_RESPONSE_HPP
#define SEQUANT_TESTS_UNIT_DERIV_RESPONSE_HPP

#include <SeQuant/core/container.hpp>
#include <SeQuant/core/expr_fwd.hpp>
#include <SeQuant/core/index.hpp>

#include <cstddef>
#include <functional>
#include <string>
#include <string_view>
#include <vector>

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

// the response equations, in the strength strength_at(9)

/// the frequency ω{;;z_91,z_92}:N-S-N, the tensor that gives the frequency
/// tensor's label and symmetries; its index names are not used
ExprPtr frequency();

/// @p X in the steady state: the Taylor series of t through @p t_order , that
/// of λ through @p lambda_order , then each iṫ replaced by the time derivative
/// of the Taylor series of t (mbpt::taylor_series_time_derivative()); expanded
ExprPtr steady_state(const ExprPtr& X, std::size_t t_order,
                     std::size_t lambda_order);

/// the amplitude equations of order @p order : diff(L, {λ}) in the steady
/// state through @p order , differentiated @p order times by the strength,
/// at zero strength; @p lambda is the multiplier leaf λ
ExprPtr amplitude_equations(const ExprPtr& L, const ExprPtr& lambda,
                            std::size_t order);

/// the multiplier equations of order @p order : steady_state(diff(L, {t}))
/// minus the time derivative D[P] of P = diff(L, {iṫ}), whose λ is replaced by
/// the time derivative of its Taylor series directly, differentiated as
/// amplitude_equations() does; @p t is the amplitude leaf t, iṫ is written
/// like it
ExprPtr multiplier_equations(const ExprPtr& L, const ExprPtr& t,
                             std::size_t order);

/// multiplier_equations() without the Euler-Lagrange term D[P]
ExprPtr multiplier_equations_without_euler_lagrange(const ExprPtr& L,
                                                    const ExprPtr& t,
                                                    std::size_t order);

/// @p e with each ω{;;u,z} replaced by the scalar ω times δ{u;z}: a diagonal
/// frequency, as CC::tʼ() and CC::λʼ() write it
ExprPtr with_scalar_frequency(const ExprPtr& e);

/// @p leaf labelled @p label , with the auxiliary indices @p aux appended
ExprPtr coefficient_of(const ExprPtr& leaf, std::wstring_view label,
                       const container::svector<Index>& aux);

/// ½(c{…;x,y} + c{…;y,x}), c being @p leaf labelled @p label : a coefficient
/// of second order averaged over its two perturbation slots
ExprPtr symmetrized_coefficient(const ExprPtr& leaf, std::wstring_view label,
                                const Index& x, const Index& y);

/// a direction of directional_derivative()
struct Direction {
  /// the label of the leaf: t or iṫ (an excitation) or λ (a de-excitation)
  std::wstring label = {};
  /// the coefficient contracted into the slots of the leaf it is given
  std::function<ExprPtr(const ExprPtr& leaf)> coefficient = {};
};

/// the pairing ⟨c, R⟩ = Σ_μ c_μ R_μ over unique excitations μ: per rank r of
/// @p ranks , (1/r!)² c · R(x) with SeQuant's unrestricted sums, x the leaf
/// of rank r of @p direction with indices of ordinal @p by + 1 on, c its
/// coefficient and R(x) what @p equation returns for x. The Â or Ŝ that
/// belongs to x is removed, that of the equation stays; expanded
ExprPtr pairing_with(const Direction& direction,
                     const std::function<ExprPtr(const ExprPtr& x)>& equation,
                     const container::svector<std::size_t>& ranks,
                     std::size_t by = 50);

/// Σ_μ c_μ ∂X/∂x_μ over unique excitations μ, for each of @p directions in
/// turn: pairing_with() with R(x) = diff(X, {x}). The leaf of the k-th
/// direction, k = 0, 1, …, has indices of ordinal 51 + 10k on
ExprPtr directional_derivative(const ExprPtr& X,
                               const std::vector<Direction>& directions,
                               const container::svector<std::size_t>& ranks);

/// require_same() of @p a and @p b over @p free , ε real and the projectors
/// applied: at every element, or, if @p count is not 0, at @p count nonzero
/// elements drawn with seed 7
void require_same_elements(const ExprPtr& a, const ExprPtr& b,
                           const container::set<Index>& free,
                           std::size_t count = 0);

/// require_different() of @p a and @p b , read as require_same_elements()
/// reads them
void require_different_elements(const ExprPtr& a, const ExprPtr& b,
                                const container::set<Index>& free,
                                std::size_t count = 0);

}  // namespace sequant::deriv::test

#endif  // SEQUANT_TESTS_UNIT_DERIV_RESPONSE_HPP
