#include <SeQuant/core/container.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/deriv/deriv.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/index_basis_registry.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/rational.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/expr.hpp>
#include <SeQuant/core/utility/string.hpp>
#include <SeQuant/domain/mbpt/convention.hpp>
#include <SeQuant/domain/mbpt/models/cc.hpp>
#include <SeQuant/domain/mbpt/op.hpp>
#include <SeQuant/domain/mbpt/spin.hpp>
#include <SeQuant/domain/mbpt/taylor_series.hpp>
#include <SeQuant/domain/mbpt/utils.hpp>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_exception.hpp>
#include "contexts.hpp"
#include "csv_test_utils.hpp"
#include "evaluator.hpp"
#include "identities.hpp"
#include "numerical_check.hpp"
#include "response.hpp"

#include <algorithm>
#include <array>
#include <complex>
#include <cstddef>
#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

using namespace sequant;

namespace {

using deriv::test::require_different;
using deriv::test::require_same;
using deriv::test::strength_at;
using tests::csv::tensors_labelled;
using tests::csv::term_count;

/// @p e , a sum, without its last summand
ExprPtr without_last_summand(const ExprPtr& e) {
  REQUIRE(e->is<Sum>());
  const auto terms = deriv::test::summands_of(e);
  return ex<Sum>(terms.begin(), terms.end() - 1);
}

/// the first tensor of @p e labelled @p label whose bra has @p rank slots
const AbstractTensor& first_leaf(const ExprPtr& e, std::wstring_view label,
                                 std::size_t rank) {
  const auto leaves = tensors_labelled(e, label);
  const auto it = std::ranges::find_if(
      leaves, [&](const auto* t) { return t->_bra_rank() == rank; });
  REQUIRE(it != leaves.end());
  return **it;
}

/// whether @p x and @p y have the same symmetries, slot counts and the same
/// index space in each bra and ket slot
bool alike_leaves(const AbstractTensor& x, const AbstractTensor& y) {
  if (x._symmetry() != y._symmetry() ||
      x._braket_symmetry() != y._braket_symmetry() ||
      x._column_symmetry() != y._column_symmetry() ||
      x._bra_rank() != y._bra_rank() || x._ket_rank() != y._ket_rank() ||
      x._aux_rank() != y._aux_rank())
    return false;
  for (std::size_t k = 0; k != x._bra_rank(); ++k)
    if (x._bra()[k].space() != y._bra()[k].space()) return false;
  for (std::size_t k = 0; k != x._ket_rank(); ++k)
    if (x._ket()[k].space() != y._ket()[k].space()) return false;
  return true;
}

using deriv::test::amplitude_equations;
using deriv::test::deexcitation_leaf;
using deriv::test::excitation_leaf;
using deriv::test::Expressions;
using deriv::test::externals_of;
using deriv::test::multiplier_equations;
using deriv::test::multiplier_equations_without_euler_lagrange;
using deriv::test::products_by_degree;
using deriv::test::require_different_elements;
using deriv::test::require_same_elements;
using deriv::test::steady_state;
using deriv::test::strength_derivative;
using deriv::test::terms_where;
using deriv::test::with_scalar_frequency;
using deriv::test::without_terms_of;

/// the quasienergy Lagrangian of @p cc in the strength strength_at(9), that
/// of the response helpers
ExprPtr lagrangian_of(const mbpt::CC& cc) {
  return cc.quasienergy_lagrangian(strength_at(9));
}

/// the quasienergy Lagrangian of CCSD (CC{2}), or of CCD if @p ccd
ExprPtr ccsd_or_ccd_lagrangian(bool ccd) {
  return lagrangian_of(mbpt::CC{2, {.skip_singles = ccd}});
}

/// e^(−T) X e^T of CC{2}, or of CCD if @p ccd , for the one-body operator
/// @p X
ExprPtr one_body_bar(const ExprPtr& X, bool ccd = false) {
  return mbpt::lst(X, mbpt::op::T(2, ccd), 2,
                   {.unitary = false, .use_connected_form = true});
}

/// the perturbation operator h¹{z_k}
ExprPtr perturbation_operator(std::size_t k) {
  return mbpt::op::Hʼ(1, {.order = 1, .batch_ordinals = {k}});
}

/// checks the order-1 amplitude and multiplier equations of rank @p rank
/// derived from @p L against CC{2}'s @p amplitude (tʼ) and @p multiplier
/// (λʼ), at @p amplitude_count and @p multiplier_count elements, 0 being every
/// one; the controls: tʼ and λʼ without their ω term. Unless
/// SEQUANT_SKIP_LONG_TESTS, also at @p multiplier_count : the multiplier
/// equations without the Euler-Lagrange term are λʼ without its ω term
void check_order1(const ExprPtr& L, std::size_t rank, const ExprPtr& amplitude,
                  const ExprPtr& multiplier, std::size_t amplitude_count,
                  std::size_t multiplier_count) {
  INFO("rank " << rank);
  const auto t = excitation_leaf(L"t", rank);
  const auto A = with_scalar_frequency(
      amplitude_equations(L, deexcitation_leaf(L"λ", rank), 1));
  const auto M = with_scalar_frequency(multiplier_equations(L, t, 1));
  CHECK(term_count(A) == (rank == 1 ? 27 : 67));
  CHECK(term_count(M) == (rank == 1 ? 134 : 67));
  const auto free_t = externals_of(amplitude),
             free_l = externals_of(multiplier);
  const auto multiplier_without_omega = without_terms_of(multiplier, {L"ω"});
  require_same_elements(A, amplitude, free_t, amplitude_count);
  require_different_elements(A, without_terms_of(amplitude, {L"ω"}), free_t,
                             amplitude_count);
  require_same_elements(M, multiplier, free_l, multiplier_count);
  require_different_elements(M, multiplier_without_omega, free_l,
                             multiplier_count);
#ifndef SEQUANT_SKIP_LONG_TESTS
  const auto no_euler_lagrange = with_scalar_frequency(
      multiplier_equations_without_euler_lagrange(L, t, 1));
  require_same_elements(no_euler_lagrange, multiplier_without_omega, free_l,
                        multiplier_count);
  require_different_elements(no_euler_lagrange, multiplier, free_l,
                             multiplier_count);
#endif
}

/// @p e without its first term for which @p match is true; there must be one
ExprPtr without_first_term_where(
    const ExprPtr& e, const std::function<bool(const ExprPtr&)>& match) {
  bool removed = false;
  const auto result = terms_where(e, [&](const ExprPtr& term) {
    if (removed || !match(term)) return true;
    removed = true;
    return false;
  });
  REQUIRE(removed);
  return result;
}

/// @p e without its first product of strength degree @p n
ExprPtr without_first_product_of_degree(const ExprPtr& e, std::size_t n) {
  return without_first_term_where(e, [n](const ExprPtr& product) {
    return products_by_degree(product).contains(n);
  });
}

#ifndef SEQUANT_SKIP_LONG_TESTS

using deriv::test::biorthogonal;
using deriv::test::coefficient_of;
using deriv::test::Direction;
using deriv::test::directional_derivative;
using deriv::test::max_slots;
using deriv::test::projector_of;
using deriv::test::residual_variable;
using deriv::test::symmetrized_coefficient;
using deriv::test::with_leaves_replaced;
using deriv::test::with_same_spin_antisymmetrizer;
using deriv::test::z_indices;

/// a copy of @p e , simplified
ExprPtr simplified_copy(const ExprPtr& e) { return simplify(e->clone()); }

/// @p e , simplified first if @p simplify_first
ExprPtr simplified_if(bool simplify_first, const ExprPtr& e) {
  return simplify_first ? simplified_copy(e) : e;
}

/// directional_derivative() over the excitation ranks @p ranks
std::function<ExprPtr(const ExprPtr&, const std::vector<Direction>&)>
derivative_along(const container::svector<std::size_t>& ranks) {
  return [ranks](const ExprPtr& X, const std::vector<Direction>& directions) {
    return directional_derivative(X, directions, ranks);
  };
}

/// rank 1 of the order-1 multiplier equations from the steady-state
/// Lagrangian differentiated by the zeroth-order t: the steady state taken
/// before diff leaves no iṫ, hence no Euler-Lagrange term, and the result is
/// λʼ without its ω term, at @p count elements; the control: λʼ
void check_steady_state_substituted_first(const ExprPtr& L,
                                          const ExprPtr& multiplier,
                                          std::size_t count) {
  const auto r = with_scalar_frequency(strength_derivative(
      deriv::diff(steady_state(L, 1, 1), {excitation_leaf(L"t", 1)}),
      strength_at(9), 1));
  const auto free = externals_of(multiplier);
  require_same_elements(r, without_terms_of(multiplier, {L"ω"}), free, count);
  require_different_elements(r, multiplier, free, count);
}

/// the elements the closed-shell comparisons read, 0 being every one
struct ClosedShellSampling {
  std::size_t amplitude1 = 0;
  std::size_t multiplier1 = 0;
  std::size_t rank2 = 0;
  /// the spin-orbital equations, traced after differentiation
  std::size_t traced_after_diff = 0;
  /// also the rank-1 multiplier equation traced after differentiation,
  /// Â{a_1;i_1} in front
  bool traced_after_diff_multiplier1 = false;
};

/// the order-1 equations of the traced Lagrangian, differentiated by the
/// traced leaves, after SeQuant's biorthogonal step, against CC{2}'s traced
/// tʼ and λʼ, each with the control without its ω term, and the multipliers
/// without the Euler-Lagrange term; then the spin-orbital equations traced
void check_closed_shell(const ClosedShellSampling& counts) {
  const mbpt::CC cc{2};
  const auto L = lagrangian_of(cc);
  const auto Lt = simplify(mbpt::closed_shell_spintrace(L, {}));
  CHECK(term_count(Lt) == 159);
  const auto tp = cc.tʼ(1, 1, 1), lp = cc.λʼ(1, 1, 1);
  const auto traced = [](const ExprPtr& e) {
    return simplify(mbpt::closed_shell_CC_spintrace_v2(e));
  };
  for (std::size_t rank : {1, 2}) {
    INFO("rank " << rank);
    const auto amplitude = traced(tp[rank]), multiplier = traced(lp[rank]);
    const auto amplitude_without_omega =
        traced(without_terms_of(tp[rank], {L"ω"}));
    const auto multiplier_without_omega =
        traced(without_terms_of(lp[rank], {L"ω"}));
    const auto* p = projector_of(amplitude);
    const auto* q = projector_of(multiplier);
    REQUIRE((p && q));
    const auto lambda = residual_variable(Lt, amplitude, true),
               t = residual_variable(Lt, multiplier, false);
    const auto A = with_scalar_frequency(
        biorthogonal(amplitude_equations(Lt, lambda, 1), *p));
    const auto M =
        with_scalar_frequency(biorthogonal(multiplier_equations(Lt, t, 1), *q));
    const auto no_euler_lagrange = with_scalar_frequency(biorthogonal(
        multiplier_equations_without_euler_lagrange(Lt, t, 1), *q));
    CHECK(term_count(A) == (rank == 1 ? 49 : 107));
    CHECK(term_count(M) == (rank == 1 ? 322 : 121));
    const auto free_t = externals_of(amplitude),
               free_l = externals_of(multiplier);
    const auto ca = rank == 1 ? counts.amplitude1 : counts.rank2;
    const auto cm = rank == 1 ? counts.multiplier1 : counts.rank2;
    require_same_elements(A, amplitude, free_t, ca);
    require_different_elements(A, amplitude_without_omega, free_t, ca);
    require_same_elements(M, multiplier, free_l, cm);
    require_different_elements(M, multiplier_without_omega, free_l, cm);
    require_same_elements(no_euler_lagrange, multiplier_without_omega, free_l,
                          cm);
    require_different_elements(no_euler_lagrange, multiplier, free_l, cm);

    // traced after differentiation: the spin-orbital equations. The derivative
    // by a rank-1 leaf carries no projector, and closed_shell_CC_spintrace_v2
    // asserts on an equation with a free perturbation index and none in front
    INFO("traced after differentiation");
    const auto co = counts.traced_after_diff;
    const auto lambda_so = deexcitation_leaf(L"λ", rank);
    const auto t_so = excitation_leaf(L"t", rank);
    const auto in_front = [rank](const wchar_t* projector, const ExprPtr& e) {
      return rank == 1 ? deserialize(projector) * e : e;
    };
    const auto A2 = with_scalar_frequency(traced(
        in_front(L"Â{i_1;a_1}:A-N-S", amplitude_equations(L, lambda_so, 1))));
    require_same_elements(A2, amplitude, free_t, co);
    require_different_elements(A2, amplitude_without_omega, free_t, co);
    if (rank == 1 && !counts.traced_after_diff_multiplier1) continue;
    const auto M2 = with_scalar_frequency(traced(
        in_front(L"Â{a_1;i_1}:A-N-S", multiplier_equations(L, t_so, 1))));
    require_same_elements(M2, multiplier, free_l, co);
    require_different_elements(M2, multiplier_without_omega, free_l, co);
  }
}

/// an order-1 equation compared over the CC variants: tʼ[rank] if amplitude,
/// else λʼ[rank], at count elements of each spin case, 0 being every one
struct Order1Equation {
  bool amplitude = true;
  std::size_t rank = 1;
  std::size_t count = 0;
};

/// in the context of the CC variant @p variant with the batching space z
/// added: the order-1 equations of its quasienergy Lagrangian against CC{2}'s
/// tʼ(1, 1, 1), λʼ(1, 1, 1) in that context, each with the control
/// without its ω term, and the multiplier equations without the
/// Euler-Lagrange term against λʼ without its ω term. Closed shell: L traced
/// first, the equations after SeQuant's biorthogonal step; open shell: the one
/// spin case of L, each spin case of tʼ, λʼ. Returns the number of spin cases
/// compared
std::size_t check_variant_order1(const deriv::test::CCVariant& variant,
                                 const std::vector<Order1Equation>& equations) {
  std::size_t compared = 0;
  deriv::test::with_variant_equations(
      variant, [&](const deriv::test::VariantEquations&) {
        auto context = get_default_context();
        auto registry = std::make_shared<IndexBasisRegistry>(
            *context.index_basis_registry());
        mbpt::add_batching_spaces(registry);
        context.set(registry);
        const auto scope = set_scoped_default_context(context);
        const mbpt::CC cc{2};
        auto L = lagrangian_of(cc);
        if (variant.traced) {
          L = simplify(mbpt::closed_shell_spintrace(L, {}));
        } else if (variant.open_shell) {
          const auto cases = mbpt::open_shell_CC_spintrace(L);
          REQUIRE(cases.size() == 1);
          L = simplify(cases.front()->clone());
        }
        CHECK(term_count(L) == (variant.traced       ? 159
                                : variant.open_shell ? 267
                                                     : 60));
        const auto tp = cc.tʼ(1, 1, 1), lp = cc.λʼ(1, 1, 1);
        for (const auto& [amplitude, rank, count] : equations) {
          INFO((amplitude ? "tʼ[" : "λʼ[") << rank << "]");
          const auto& e = (amplitude ? tp : lp)[rank];
          Expressions spin_cases;
          if (variant.traced)
            spin_cases.push_back(
                simplify(mbpt::closed_shell_CC_spintrace_v2(e)));
          else if (variant.open_shell)
            for (const auto& c : mbpt::open_shell_CC_spintrace(e))
              spin_cases.push_back(simplify(c->clone()));
          else
            spin_cases.push_back(e);
          for (std::size_t c = 0; c != spin_cases.size(); ++c) {
            INFO("spin case " << c);
            auto generated = spin_cases[c];
            const auto x = residual_variable(L, generated, amplitude);
            // the perturbation index z_1 of an open-shell residual is not a
            // slot of its differentiation variable
            REQUIRE(x->as<Tensor>().bra_rank() == x->as<Tensor>().ket_rank());
            auto expected = amplitude ? amplitude_equations(L, x, 1)
                                      : multiplier_equations(L, x, 1);
            auto no_euler_lagrange =
                amplitude
                    ? nullptr
                    : multiplier_equations_without_euler_lagrange(L, x, 1);
            // before Â is put in front: Â times the residual is one term
            auto generated_without_omega = without_terms_of(generated, {L"ω"});
            if (variant.open_shell) {
              generated = with_same_spin_antisymmetrizer(generated, x);
              generated_without_omega =
                  with_same_spin_antisymmetrizer(generated_without_omega, x);
            } else if (variant.traced) {
              const auto* p = projector_of(generated);
              REQUIRE(p);
              expected = biorthogonal(expected, *p);
              if (no_euler_lagrange)
                no_euler_lagrange = biorthogonal(no_euler_lagrange, *p);
            }
            const auto free = externals_of(generated);
            expected = with_scalar_frequency(expected);
            require_same_elements(expected, generated, free, count);
            require_different_elements(expected, generated_without_omega, free,
                                       count);
            if (no_euler_lagrange) {
              INFO("without the Euler-Lagrange term");
              no_euler_lagrange = with_scalar_frequency(no_euler_lagrange);
              require_same_elements(no_euler_lagrange, generated_without_omega,
                                    free, count);
              require_different_elements(no_euler_lagrange, generated, free,
                                         count);
            }
            ++compared;
          }
        }
      });
  return compared;
}

/// the direction of the leaf @p leaf with the coefficient @p coefficient {…;z}
Direction first_order_direction(std::wstring leaf, std::wstring coefficient,
                                const Index& z) {
  return {.label = std::move(leaf),
          .coefficient = [coefficient = std::move(coefficient),
                          z](const ExprPtr& x) {
            return coefficient_of(x, coefficient, {z});
          }};
}

/// the direction of the leaf @p leaf with the coefficient @p coefficient of
/// second order in z_1, z_2, averaged over its two perturbation slots
Direction second_order_direction(std::wstring leaf, std::wstring coefficient) {
  return {
      .label = std::move(leaf),
      .coefficient = [coefficient = std::move(coefficient)](const ExprPtr& x) {
        return symmetrized_coefficient(x, coefficient, Index(L"z_1"),
                                       Index(L"z_2"));
      }};
}

/// ω{;;u,w}
ExprPtr omega_at(const Index& u, const Index& w) {
  return mbpt::detail::tensor_like(deriv::test::frequency()->as<Tensor>(), L"ω",
                                   {}, {}, {u, w});
}

/// the direction of the leaf @p leaf with the coefficient of the second
/// derivative of D p(ε): ω{z_1,w} p_sym{w,z_2}, plus ω{z_2,v} p_sym{v,z_1} if
/// @p both , p being @p coefficient
Direction frequency_direction(std::wstring leaf, std::wstring coefficient,
                              bool both) {
  return {.label = std::move(leaf),
          .coefficient = [coefficient = std::move(coefficient),
                          both](const ExprPtr& x) {
            const Index z1(L"z_1"), z2(L"z_2"), w(L"z_95"), v(L"z_96");
            auto result = omega_at(z1, w) *
                          symmetrized_coefficient(x, coefficient, w, z2);
            if (both)
              result = result + omega_at(z2, v) * symmetrized_coefficient(
                                                      x, coefficient, v, z1);
            return result;
          }};
}

/// the terms of @p e that hold a tensor labelled @p label
ExprPtr terms_holding(const ExprPtr& e, std::wstring_view label) {
  const auto kept = terms_where(e, [label](const ExprPtr& term) {
    return !tensors_labelled(term, label).empty();
  });
  REQUIRE_FALSE(kept->is_zero());
  return kept;
}

/// @p e with each first-order @p from {…;x} replaced by the second-order
/// ½(@p to {…;x,y} + @p to {…;y,x}), y being @p other
ExprPtr raised_to_second_order(const ExprPtr& e, std::wstring_view from,
                               std::wstring_view to, const Index& other) {
  return with_leaves_replaced(e, from, [&](const Tensor& t) {
    const auto bare =
        mbpt::detail::tensor_like(t, to, {t.bra().begin(), t.bra().end()},
                                  {t.ket().begin(), t.ket().end()}, {});
    return symmetrized_coefficient(bare, to, *t.aux().begin(), other);
  });
}

/// the elements the order-2 comparisons read, 0 being every one
struct Order2Sampling {
  std::size_t amplitude1 = 0;
  std::size_t multiplier1 = 0;
  std::size_t rank2 = 0;
  /// the multiplier part of the structure check
  std::size_t structure_multiplier = 0;
  /// both sides simplified before they are compared
  bool simplified = false;
  /// the ranks of the structure check: the part of Ω² (Ξ²) holding t² (λ²)
  /// against the part of Ω¹ (Ξ¹) holding t¹ (λ¹) raised to second order
  std::vector<std::size_t> structure_ranks = {};
  /// ½ on ∂_t²Ξ⁰·(t¹, t¹) as a fourth control of Ξ²
  bool fourth_control = false;
};

/// the order-2 amplitude (Ω²) and multiplier (Ξ²) equations of CCSD against
/// the chain rule assembled from the parts of explicit order 0 and 1 in ε of
/// Ω = diff(L, {λ}), Ξ⁰ = diff(L, {t}), P = diff(L, {iṫ}), each with three
/// controls; then the part holding t² (λ²) against the order-1 part holding
/// t¹ (λ¹) raised to second order plus the second frequency term
void check_order2(const Order2Sampling& counts) {
  using deriv::at_zero;
  using deriv::diff;
  const auto L = ccsd_or_ccd_lagrangian(false);
  const auto eps = strength_at(9), e2 = strength_at(2);
  const Index z1(L"z_1"), z2(L"z_2");
  const auto half = ex<Constant>(rational{1, 2});
  const auto minus = ex<Constant>(-1);
  const auto prepared = [&counts](const ExprPtr& e) {
    return simplified_if(counts.simplified, e);
  };
  const auto along = derivative_along({1, 2});
  for (std::size_t rank : {1, 2}) {
    INFO("rank " << rank);
    const auto lambda = deexcitation_leaf(L"λ", rank);
    const auto t = excitation_leaf(L"t", rank);
    const auto Om = diff(L, {lambda}), Xi0 = diff(L, {t}),
               P = diff(L, {excitation_leaf(L"iṫ", rank)});
    const auto Om2 = amplitude_equations(L, lambda, 2);
    const auto Xi2 = multiplier_equations(L, t, 2);
    CHECK(term_count(Om2) == (rank == 1 ? 74 : 224));
    CHECK(term_count(Xi2) == (rank == 1 ? 484 : 208));

    const auto O0 = at_zero(Om, {eps});
    const auto O1a = strength_derivative(Om, eps, 1),
               O1b = at_zero(diff(Om, {e2}), {eps});
    const auto O_lin = along(O0, {second_order_direction(L"t", L"t²")});
    const auto O_quad = along(O0, {first_order_direction(L"t", L"t¹", z1),
                                   first_order_direction(L"t", L"t¹", z2)});
    const auto O_src1 = along(O1a, {first_order_direction(L"t", L"t¹", z2)});
    const auto O_src2 = along(O1b, {first_order_direction(L"t", L"t¹", z1)});
    const auto O_w = along(Om, {frequency_direction(L"iṫ", L"t²", true)});
    const auto O_w1 = along(Om, {frequency_direction(L"iṫ", L"t²", false)});

    const auto X0 = at_zero(Xi0, {eps});
    const auto X1a = strength_derivative(Xi0, eps, 1),
               X1b = at_zero(diff(Xi0, {e2}), {eps});
    const auto X_lin = along(X0, {second_order_direction(L"t", L"t²")}) +
                       along(X0, {second_order_direction(L"λ", L"λ²")});
    const auto X_tt = along(X0, {first_order_direction(L"t", L"t¹", z1),
                                 first_order_direction(L"t", L"t¹", z2)});
    const auto X_tl = along(X0, {first_order_direction(L"t", L"t¹", z1),
                                 first_order_direction(L"λ", L"λ¹", z2)}) +
                      along(X0, {first_order_direction(L"t", L"t¹", z2),
                                 first_order_direction(L"λ", L"λ¹", z1)});
    const auto X_src1 = along(X1a, {first_order_direction(L"t", L"t¹", z2)}) +
                        along(X1a, {first_order_direction(L"λ", L"λ¹", z2)});
    const auto X_src2_t = along(X1b, {first_order_direction(L"t", L"t¹", z1)}),
               X_src2_l = along(X1b, {first_order_direction(L"λ", L"λ¹", z1)});
    // −D[P]
    const auto X_w = minus * along(P, {frequency_direction(L"λ", L"λ²", true)});
    const auto X_w1 =
        minus * along(P, {frequency_direction(L"λ", L"λ²", false)});

    const auto free_t = externals_of(Om2), free_l = externals_of(Xi2);
    const auto ct = rank == 1 ? counts.amplitude1 : counts.rank2;
    const auto cl = rank == 1 ? counts.multiplier1 : counts.rank2;
    const auto generated_t = prepared(Om2), generated_l = prepared(Xi2);
    const auto control = [&](const char* what, const ExprPtr& generated,
                             const ExprPtr& chain_rule,
                             const container::set<Index>& free,
                             std::size_t count) {
      INFO("control: " << what);
      require_different_elements(generated, prepared(chain_rule), free, count);
    };
    require_same_elements(generated_t,
                          prepared(O_lin + O_quad + O_src1 + O_src2 + O_w),
                          free_t, ct);
    control("∂Ω¹{z_2}·t¹{z_1} removed", generated_t,
            O_lin + O_quad + O_src1 + O_w, free_t, ct);
    control("½ on ∂²Ω⁰·(t¹, t¹)", generated_t,
            O_lin + half * O_quad + O_src1 + O_src2 + O_w, free_t, ct);
    control("the second frequency term removed", generated_t,
            O_lin + O_quad + O_src1 + O_src2 + O_w1, free_t, ct);

    require_same_elements(
        generated_l,
        prepared(X_lin + X_tt + X_tl + X_src1 + X_src2_t + X_src2_l + X_w),
        free_l, cl);
    control("∂_λΞ¹{z_2}·λ¹{z_1} removed", generated_l,
            X_lin + X_tt + X_tl + X_src1 + X_src2_t + X_w, free_l, cl);
    control("½ on ∂_t∂_λΞ⁰·(t¹, λ¹)", generated_l,
            X_lin + X_tt + half * X_tl + X_src1 + X_src2_t + X_src2_l + X_w,
            free_l, cl);
    control("the second frequency term removed", generated_l,
            X_lin + X_tt + X_tl + X_src1 + X_src2_t + X_src2_l + X_w1, free_l,
            cl);
    if (counts.fourth_control)
      control("½ on ∂_t²Ξ⁰·(t¹, t¹)", generated_l,
              X_lin + half * X_tt + X_tl + X_src1 + X_src2_t + X_src2_l + X_w,
              free_l, cl);

    if (std::ranges::find(counts.structure_ranks, rank) ==
        counts.structure_ranks.end())
      continue;
    struct Part {
      ExprPtr second, first;
      std::wstring_view order1, order2;
      std::size_t count;
    };
    for (const auto& [second, first, order1, order2, count] :
         {Part{Om2, amplitude_equations(L, lambda, 1), L"t¹", L"t²", ct},
          Part{Xi2, multiplier_equations(L, t, 1), L"λ¹", L"λ²",
               rank == 1 ? counts.structure_multiplier : cl}}) {
      INFO("the part holding " << toUtf8(order2));
      const auto part2 = terms_holding(second, order2);
      const auto part1 = terms_holding(first, order1);
      // ω{z_1,w} p¹{w} becomes ω{z_2,w} p²_sym{w,z_1}
      const auto omega_z2 = with_leaves_replaced(
          terms_holding(part1, L"ω"), L"ω", [&z2](const Tensor& w) {
            return omega_at(z2, *(w.aux().begin() + 1));
          });
      const auto raised = raised_to_second_order(part1, order1, order2, z2);
      const auto free = externals_of(second);
      require_same_elements(
          part2, raised + raised_to_second_order(omega_z2, order1, order2, z1),
          free, count);
      control("the second frequency term removed", part2, raised, free, count);
    }
  }
}

/// the indices of the space z of @p term
container::set<Index> perturbation_indices(const ExprPtr& term) {
  container::set<Index> result;
  term->visit(
      [&result](const ExprPtr& leaf) {
        if (leaf->is<Tensor>())
          for (const auto& i : leaf->as<Tensor>().const_braketaux())
            if (i.space().base_key() == L"z") result.insert(i);
      },
      /*atoms_only=*/true);
  return result;
}

/// @p e with the perturbation indices of each term, all summed, renamed in
/// order to z_(base+1), z_(base+2), …
ExprPtr with_perturbation_indices_from(const ExprPtr& e, int base) {
  Expressions terms;
  for (const auto& term : deriv::test::summands_of(e)) {
    int n = base;
    terms.push_back(transform_expr(
        term,
        deriv::test::names_for(perturbation_indices(term),
                               [&n](const Index&) -> std::optional<Index> {
                                 return Index(L"z_" + std::to_wstring(++n));
                               })));
  }
  return ex<Sum>(terms.begin(), terms.end());
}

/// the steady-state Lagrangian with its summed perturbation indices named
/// z_1, z_2, … like the differentiation variables ε{;;z_1}, ε{;;z_2} against
/// named apart, by the first and the second derivative; the control: the
/// index of h¹ cut loose from its strength
void check_index_coincidence(bool ccd) {
  const auto eps = strength_at(9);
  const auto Ls = steady_state(ccsd_or_ccd_lagrangian(ccd), 1, 1);
  CHECK(term_count(Ls) == (ccd ? 66 : 444));
  const auto coinciding = with_perturbation_indices_from(Ls, 0),
             apart = with_perturbation_indices_from(Ls, 40);
  const Index z1(L"z_1"), z2(L"z_2");
  REQUIRE(std::ranges::any_of(deriv::test::summands_of(coinciding),
                              [&](const ExprPtr& term) {
                                const auto z = perturbation_indices(term);
                                return z.contains(z1) && z.contains(z2);
                              }));
  REQUIRE(std::ranges::none_of(deriv::test::summands_of(apart),
                               [&](const ExprPtr& term) {
                                 const auto z = perturbation_indices(term);
                                 return z.contains(z1) || z.contains(z2);
                               }));
  REQUIRE(max_slots(Ls) <= 2);
  // each index of each product of the second derivative in at most two slots
  REQUIRE(max_slots(
              deriv::diff(coinciding, {strength_at(1), strength_at(2)})) <= 2);
  const auto cut_loose =
      with_leaves_replaced(apart, L"h¹", [](const Tensor& h) {
        return mbpt::detail::tensor_like(
            h, h.label(), {h.bra().begin(), h.bra().end()},
            {h.ket().begin(), h.ket().end()}, {Index(L"z_77")});
      });
  for (std::size_t n : {1, 2}) {
    INFO(n << " derivatives");
    const auto c = strength_derivative(coinciding, eps, n);
    const auto free = z_indices(n);
    require_same_elements(c, strength_derivative(apart, eps, n), free);
    require_different_elements(c, strength_derivative(cut_loose, eps, n), free);
  }
}

// the response functions; [C]: Christiansen, Jørgensen, Hättig, Int. J.
// Quantum Chem. 68, 1 (1998)

using deriv::test::pairing_with;

/// the excitation ranks of CC{2}, or of CCD if @p ccd
container::svector<std::size_t> excitation_ranks(bool ccd) {
  return ccd ? container::svector<std::size_t>{2}
             : container::svector<std::size_t>{1, 2};
}

/// the response kernel F_N of @p L , N = @p n , the response function before
/// the real part is taken: its steady state differentiated n times by the
/// strength, at zero strength. Full: t and λ through n, the steady state
/// truncated at strength degree n first; reduced: t through ⌊n/2⌋, λ through
/// ⌊(n−1)/2⌋
ExprPtr response_kernel(const ExprPtr& L, std::size_t n, bool full) {
  const auto eps = strength_at(9);
  if (!full)
    return strength_derivative(steady_state(L, n / 2, (n - 1) / 2), eps, n);
  return strength_derivative(
      mbpt::truncate_taylor_series(steady_state(L, n, n), eps, n), eps, n);
}

/// the part of @p L of explicit order 0 in the strength: L⁰
ExprPtr zeroth_order_part(const ExprPtr& L) {
  return deriv::at_zero(L, {strength_at(9)});
}

/// the part of @p L of explicit order 1 in the strength ε{;;z_k}: L¹{z_k}
ExprPtr first_order_part(const ExprPtr& L, int k) {
  return deriv::at_zero(deriv::diff(L, {strength_at(k)}), {strength_at(9)});
}

/// @p e closed-shell spin-traced
ExprPtr spin_traced(const ExprPtr& e) {
  return simplify(mbpt::closed_shell_spintrace(e, {}));
}

/// @p e with the indices @p x and @p y exchanged
ExprPtr with_indices_exchanged(const ExprPtr& e, const Index& x,
                               const Index& y) {
  return transform_expr(e, container::map<Index, Index>{{x, y}, {y, x}});
}

/// @p e without its first term that holds a tensor labelled @p label
ExprPtr without_first_term_of(const ExprPtr& e, std::wstring_view label) {
  return without_first_term_where(e, [label](const ExprPtr& term) {
    return !tensors_labelled(term, label).empty();
  });
}

/// the terms of @p e with @p t leaves t¹, @p lambda leaves λ¹ and @p h
/// leaves h¹
ExprPtr terms_with_leaf_counts(const ExprPtr& e, std::size_t t,
                               std::size_t lambda, std::size_t h) {
  const auto kept = terms_where(e, [&](const ExprPtr& term) {
    return tensors_labelled(term, L"t¹").size() == t &&
           tensors_labelled(term, L"λ¹").size() == lambda &&
           tensors_labelled(term, L"h¹").size() == h;
  });
  REQUIRE_FALSE(kept->is_zero());
  return kept;
}

/// [C 5.32], P(η^X t^Y + @p f F t^X t^Y), the printed f being ½, over
/// (X, Y) = (z_1, z_2) and, if @p both , (z_2, z_1): η^X t^Y = ∂_t L¹{X}·t¹{Y},
/// F t^X t^Y = ∂_t² L⁰·(t¹{X}, t¹{Y}), with the excitation ranks @p ranks
ExprPtr linear_response_formula(const ExprPtr& L,
                                const container::svector<std::size_t>& ranks,
                                rational f, bool both) {
  const auto L0 = zeroth_order_part(L);
  const auto term = [&](int x, int y) {
    const Index X(L"z_" + std::to_wstring(x)), Y(L"z_" + std::to_wstring(y));
    return directional_derivative(first_order_part(L, x),
                                  {first_order_direction(L"t", L"t¹", Y)},
                                  ranks) +
           ex<Constant>(f) *
               directional_derivative(L0,
                                      {first_order_direction(L"t", L"t¹", X),
                                       first_order_direction(L"t", L"t¹", Y)},
                                      ranks);
  };
  return both ? term(1, 2) + term(2, 1) : term(1, 2);
}

/// the factors of the four parts of [C 5.33], as printed by default
struct QuadraticFactors {
  rational fx = {1, 2};
  rational g = {1, 6};
  rational a = 1;
  rational b = {1, 2};
};

/// the parts of [C 5.33] for each permutation (X, Y, Z) of (z_1, z_2, z_3)
/// in lexicographic order: ∂_t² L¹{X}·(t¹{Y}, t¹{Z}) (F^X t^Y t^Z),
/// ∂_t³ L⁰·(t¹{X}, t¹{Y}, t¹{Z}) (G t^X t^Y t^Z), ∂_λ∂_t L¹{Y}·(λ¹{X}, t¹{Z})
/// (t̄^X A^Y t^Z), ∂_λ∂_t² L⁰·(λ¹{X}, t¹{Y}, t¹{Z}) (t̄^X B t^Y t^Z)
using QuadraticParts = std::vector<std::array<ExprPtr, 4>>;

QuadraticParts quadratic_response_parts(
    const ExprPtr& L, const container::svector<std::size_t>& ranks) {
  const auto L0 = zeroth_order_part(L);
  const std::array L1{first_order_part(L, 1), first_order_part(L, 2),
                      first_order_part(L, 3)};
  const auto t = [](int k) {
    return first_order_direction(L"t", L"t¹",
                                 Index(L"z_" + std::to_wstring(k)));
  };
  const auto lambda = [](int k) {
    return first_order_direction(L"λ", L"λ¹",
                                 Index(L"z_" + std::to_wstring(k)));
  };
  const auto along = derivative_along(ranks);
  QuadraticParts result;
  std::array p{1, 2, 3};
  do {
    const auto [x, y, z] = p;
    result.push_back({along(L1[x - 1], {t(y), t(z)}),
                      along(L0, {t(x), t(y), t(z)}),
                      along(L1[y - 1], {lambda(x), t(z)}),
                      along(L0, {lambda(x), t(y), t(z)})});
  } while (std::ranges::next_permutation(p).found);
  return result;
}

/// [C 5.33], P{[f_x F^X + f_g G t^X] t^Y + t̄^X [f_a A^Y + f_b B t^Y]} t^Z,
/// from @p parts and the factors @p f , without the permutation @p skip if
/// given
ExprPtr quadratic_response_formula(const QuadraticParts& parts,
                                   const QuadraticFactors& f,
                                   std::optional<std::size_t> skip = {}) {
  const std::array factors{f.fx, f.g, f.a, f.b};
  Expressions terms;
  for (std::size_t s = 0; s != parts.size(); ++s) {
    if (skip == s) continue;
    for (std::size_t k = 0; k != factors.size(); ++k)
      if (factors[k] != 0)
        terms.push_back(ex<Constant>(factors[k]) * parts[s][k]);
  }
  return ex<Sum>(terms.begin(), terms.end());
}

/// the first-order amplitudes T¹{z_k} of CC{2}
ExprPtr first_order_amplitudes(std::size_t k) {
  return mbpt::op::Tʼ(2, {.order = 1, .batch_ordinals = {k}});
}

/// the polarizability without perturbed multipliers [doi 10.1002/wcms.1406,
/// eq 45], its θ being h¹{z_1}, its h¹ h¹{z_2}, its X T¹{z_1} and its T¹
/// T¹{z_2}: ⟨0|(1+Λ)[θ̄ T¹ + h̄¹ X + H̄ T¹ X]|0⟩, every operator connected to
/// the amplitudes
ExprPtr polarizability_eq45(const mbpt::CC& cc) {
  const auto x = first_order_amplitudes(1), t1 = first_order_amplitudes(2);
  const auto expr =
      (1 + mbpt::op::Λ(2)) *
      (one_body_bar(perturbation_operator(1)) * t1 +
       one_body_bar(perturbation_operator(2)) * x + cc.hbar() * t1 * x);
  return simplify(mbpt::op::ref_av(
      expr,
      {.connect = mbpt::concat(
           cc.hbar_connections(),
           {{L"h¹", L"t"}, {L"h¹", L"t¹"}, {L"f", L"t¹"}, {L"g", L"t¹"}})}));
}

/// the polarizability as an expectation value [doi 10.1002/wcms.1406, eq 39],
/// its θ being h¹{z_1}, its T¹, Λ¹ T¹{z_2}, Λ¹{z_2}:
/// ⟨0|(1+Λ) θ̄ T¹ + Λ¹ θ̄|0⟩, θ connected to the amplitudes
ExprPtr polarizability_eq39() {
  const auto theta = one_body_bar(perturbation_operator(1));
  const auto expr =
      (1 + mbpt::op::Λ(2)) * theta * first_order_amplitudes(2) +
      mbpt::op::Λʼ(2, {.order = 1, .batch_ordinals = {2}}) * theta;
  return simplify(
      mbpt::op::ref_av(expr, {.connect = {{L"h¹", L"t"}, {L"h¹", L"t¹"}}}));
}

/// requires @p F to be unchanged by the exchange of @p x and @p y , both
/// sides simplified first if @p simplify_first ; the control: F without its
/// first term holding h¹, a term not symmetric by itself, against its own
/// exchange. The equality holds for any function of the strengths (mixed
/// partial derivatives commute): it guards the engine's handling of the
/// perturbation indices, not the generators
void check_exchange(const ExprPtr& F, const Index& x, const Index& y,
                    const container::set<Index>& free, std::size_t count,
                    bool simplify_first) {
  INFO(toUtf8(x.label()) << " exchanged with " << toUtf8(y.label()));
  const auto prepared = [simplify_first](const ExprPtr& e) {
    return simplified_if(simplify_first, e);
  };
  require_same_elements(prepared(F), prepared(with_indices_exchanged(F, x, y)),
                        free, count);
  INFO("control: without its first term holding h¹, against its own exchange");
  const auto D = without_first_term_of(F, L"h¹");
  require_different_elements(
      prepared(D), prepared(with_indices_exchanged(D, x, y)), free, count);
}

/// the number of products of @p degrees
std::size_t product_count(
    const container::map<std::size_t, std::size_t>& degrees) {
  std::size_t result = 0;
  for (const auto& [degree, n] : degrees) result += n;
  return result;
}

/// the steady-state @p S truncated at strength degree @p n : every product of
/// degree at most n, fewer products than S, which holds products of higher
/// degree; its n-th strength derivative equals that of S, the control being
/// the truncation without its first product of degree n, at @p count elements,
/// both sides simplified first if @p simplify_first
void check_truncation(const ExprPtr& S, std::size_t n, std::size_t count,
                      bool simplify_first) {
  const auto eps = strength_at(9);
  const auto truncated = mbpt::truncate_taylor_series(S, eps, n);
  const auto before = products_by_degree(S),
             after = products_by_degree(truncated);
  INFO("the truncation at degree " << n);
  REQUIRE(before.rbegin()->first > n);
  REQUIRE(after.rbegin()->first <= n);
  REQUIRE(product_count(after) < product_count(before));
  const auto prepared = [simplify_first](const ExprPtr& e) {
    return simplified_if(simplify_first, e);
  };
  const auto untruncated = prepared(strength_derivative(S, eps, n));
  const auto free = z_indices(n);
  require_same_elements(prepared(strength_derivative(truncated, eps, n)),
                        untruncated, free, count);
  INFO("control: the truncation without its first product of degree " << n);
  const auto lacking = without_first_product_of_degree(truncated, n);
  require_different_elements(prepared(strength_derivative(lacking, eps, n)),
                             untruncated, free, count);
}

/// the N = 2 reduced kernel against [C 5.32], with or without singles
/// (@p ccd ), spin-traced if @p traced , at @p count elements; controls: 1 in
/// place of ½ on F, the permutation (z_2, z_1) left out
void check_linear_response_formula(bool ccd, bool traced, std::size_t count) {
  const auto L = ccsd_or_ccd_lagrangian(ccd);
  const auto ranks = excitation_ranks(ccd);
  const auto prepared = [traced](const ExprPtr& e) {
    return traced ? spin_traced(e) : e;
  };
  const auto R2 = prepared(response_kernel(L, 2, false));
  const auto free = z_indices(2);
  const rational half{1, 2};
  require_same_elements(
      R2, prepared(linear_response_formula(L, ranks, half, true)), free, count);
  {
    INFO("control: 1 in place of ½ on F");
    require_different_elements(
        R2, prepared(linear_response_formula(L, ranks, 1, true)), free, count);
  }
  INFO("control: the permutation (z_2, z_1) left out");
  require_different_elements(
      R2, prepared(linear_response_formula(L, ranks, half, false)), free,
      count);
}

/// the elements the [C 5.33] comparisons of the quadratic response kernel
/// read, 0 being every one
struct QuadraticSampling {
  /// the G and B parts, both sides simplified first
  std::size_t parts = 0;
  /// the whole kernel, both sides simplified first
  std::size_t whole = 0;
  /// the controls 1 in place of ½ on F^X and ½ in place of 1/6 on G of the
  /// whole kernel, and one permutation left out of the G and B parts
  bool all_controls = false;
};

/// the N = 3 reduced CCSD kernel against [C 5.33], at the elements of
/// @p counts : if @p whole , the whole kernel, else each of the four parts
/// into which it splits by its numbers of t¹, λ¹ and h¹, against its part of
/// the formula
void check_quadratic_response_formula(const QuadraticSampling& counts,
                                      bool whole) {
  const auto L = ccsd_or_ccd_lagrangian(false);
  const auto R3 = response_kernel(L, 3, false);
  const auto parts = quadratic_response_parts(L, excitation_ranks(false));
  const auto free = z_indices(3);
  const auto formula = [&parts](const QuadraticFactors& f,
                                std::optional<std::size_t> skip = {}) {
    return quadratic_response_formula(parts, f, skip);
  };
  const auto control = [&free](const char* what, const ExprPtr& kernel,
                               const ExprPtr& other, std::size_t count) {
    INFO("control: " << what);
    require_different_elements(kernel, other, free, count);
  };
  const rational half{1, 2};
  if (!whole) {
    const auto G = terms_with_leaf_counts(R3, 3, 0, 0),
               FX = terms_with_leaf_counts(R3, 2, 0, 1),
               A = terms_with_leaf_counts(R3, 1, 1, 1),
               B = terms_with_leaf_counts(R3, 2, 1, 0);
    CHECK(term_count(G) == 72);
    CHECK(term_count(FX) == 18);
    CHECK(term_count(A) == 66);
    CHECK(term_count(B) == 306);
    REQUIRE(term_count(G) + term_count(FX) + term_count(A) + term_count(B) ==
            term_count(R3));
    {
      INFO("the F^X part");
      const QuadraticFactors f{.fx = half, .g = 0, .a = 0, .b = 0};
      require_same_elements(FX, formula(f), free);
      control("1 in place of ½", FX, formula({.fx = 1, .g = 0, .a = 0, .b = 0}),
              0);
      control("one permutation left out", FX, formula(f, 0), 0);
    }
    {
      INFO("the A^Y part");
      const QuadraticFactors f{.fx = 0, .g = 0, .a = 1, .b = 0};
      require_same_elements(A, formula(f), free);
      control("one permutation left out", A, formula(f, 0), 0);
    }
    {
      INFO("the G part");
      const auto Gs = simplified_copy(G);
      const QuadraticFactors f{.fx = 0, .g = {1, 6}, .a = 0, .b = 0};
      require_same_elements(Gs, simplified_copy(formula(f)), free,
                            counts.parts);
      control("½ in place of 1/6", Gs,
              simplified_copy(formula({.fx = 0, .g = half, .a = 0, .b = 0})),
              counts.parts);
      if (counts.all_controls)
        control("one permutation left out", Gs, simplified_copy(formula(f, 0)),
                counts.parts);
    }
    INFO("the B part");
    const auto Bs = simplified_copy(B);
    const QuadraticFactors f{.fx = 0, .g = 0, .a = 0, .b = half};
    require_same_elements(Bs, simplified_copy(formula(f)), free, counts.parts);
    control("1 in place of ½", Bs,
            simplified_copy(formula({.fx = 0, .g = 0, .a = 0, .b = 1})),
            counts.parts);
    if (counts.all_controls)
      control("one permutation left out", Bs, simplified_copy(formula(f, 0)),
              counts.parts);
    return;
  }
  INFO("the whole kernel");
  const auto c = counts.whole;
  const auto Rs = simplified_copy(R3);
  require_same_elements(Rs, simplified_copy(formula({})), free, c);
  control("one permutation left out", Rs, simplified_copy(formula({}, 0)), c);
  control("the t̄ B t t part removed", Rs, simplified_copy(formula({.b = 0})),
          c);
  if (!counts.all_controls) return;
  control("1 in place of ½ on F^X", Rs, simplified_copy(formula({.fx = 1})), c);
  control("½ in place of 1/6 on G", Rs, simplified_copy(formula({.g = half})),
          c);
}

/// the amplitude equations of order 1 by the multiplier leaf, as the
/// derivative by ε{;;z_k} of the steady state of diff(L, {λ}) at zero
/// strength, with their frequency term
std::function<ExprPtr(const ExprPtr&)> first_order_amplitude_equations(
    const ExprPtr& L, int k) {
  return [L, k](const ExprPtr& lambda) {
    return deriv::at_zero(
        deriv::diff(steady_state(deriv::diff(L, {lambda}), 1, 1),
                    {strength_at(k)}),
        {strength_at(9)});
  };
}

/// the N = 2 full kernel minus the reduced one against
/// ⟨λ¹{z_2}, Ω¹{z_1}⟩ + ⟨λ¹{z_1}, Ω¹{z_2}⟩ + ⟨λ²_sym, Ω⁰⟩ + ⟨Ξ⁰, t²_sym⟩
/// − Σ_w [ω{z_1,w} ⟨λ, t²_sym{w,z_2}⟩ + ω{z_2,w} ⟨λ, t²_sym{w,z_1}⟩], Ω¹ with
/// its frequency term, Ω⁰, Ξ⁰ the ground-state equations; controls: without
/// the frequency term, with its sign flipped
void check_full_minus_reduced(bool ccd, std::size_t count) {
  const auto L = ccsd_or_ccd_lagrangian(ccd);
  const auto ranks = excitation_ranks(ccd);
  const auto eps = strength_at(9);
  const Index z1(L"z_1"), z2(L"z_2");
  const auto along = derivative_along(ranks);
  const auto difference =
      response_kernel(L, 2, true) - response_kernel(L, 2, false);
  const auto first_order =
      pairing_with(first_order_direction(L"λ", L"λ¹", z2),
                   first_order_amplitude_equations(L, 1), ranks) +
      pairing_with(first_order_direction(L"λ", L"λ¹", z1),
                   first_order_amplitude_equations(L, 2), ranks);
  // ℋ at zero strength
  const auto H0 = deriv::at_zero(
      L, {eps, excitation_leaf(L"iṫ", 1), excitation_leaf(L"iṫ", 2)});
  const auto second_order = along(H0, {second_order_direction(L"λ", L"λ²")}) +
                            along(H0, {second_order_direction(L"t", L"t²")});
  // diff(L, {iṫ}) is −λ
  const auto frequency_term =
      along(L, {frequency_direction(L"iṫ", L"t²", true)});
  const auto free = z_indices(2);
  require_same_elements(difference, first_order + second_order + frequency_term,
                        free, count);
  {
    INFO("control: without the frequency term");
    require_different_elements(difference, first_order + second_order, free,
                               count);
  }
  INFO("control: the frequency term with its sign flipped");
  require_different_elements(
      difference, first_order + second_order - frequency_term, free, count);
}

/// requires adjoint(@p F ), F a kernel over z_1, z_2, to be the complex
/// conjugate of F at every element (element_of(): compare_arrays() cannot
/// conjugate); controls: adjoint(F) against F, adjoint(F without its last
/// summand) against the conjugate of F
void check_adjoint(const ExprPtr& F) {
  const deriv::test::Data data{.real = {L"ε"}, .projectors = true};
  deriv::test::Domains domains;
  deriv::test::add_domain(Index(L"z_1"), {}, domains);
  const auto& values = domains.front().second;
  const auto A = adjoint(F), A_dropped = adjoint(without_last_summand(F));
  const auto close = [](std::complex<double> x, std::complex<double> y) {
    return std::abs(x - y) <= 1e-12 * std::max(1., std::abs(x));
  };
  std::size_t elements = 0, nonzero = 0;
  bool differs = false, differs_dropped = false;
  for (const int u : values)
    for (const int v : values) {
      const deriv::test::Values at{{L"z_1", u}, {L"z_2", v}};
      const auto f = deriv::test::element_of(F, at, data);
      const auto a = deriv::test::element_of(A, at, data);
      INFO("at z_1 = " << u << ", z_2 = " << v);
      REQUIRE(close(a, std::conj(f)));
      ++elements;
      nonzero += std::abs(f) > 1e-12;
      differs = differs || !close(a, f);
      differs_dropped =
          differs_dropped ||
          !close(deriv::test::element_of(A_dropped, at, data), std::conj(f));
    }
  CHECK(elements == 4);
  REQUIRE(nonzero != 0);
  REQUIRE(differs);
  REQUIRE(differs_dropped);
}

#endif  // SEQUANT_SKIP_LONG_TESTS

}  // namespace

// CC::quasienergy_lagrangian of CCSD and CCD: at zero strength and zero iṫ
// the ground-state Lagrangian, linear in the strength, the pairing −⟨λ, iṫ⟩,
// iṫ written like t, and the rejected input
TEST_CASE("deriv/response/lagrangian", "[deriv][response]") {
  using deriv::at_zero;
  using deriv::diff;
  using deriv::test::deexcitation_leaf;
  using deriv::test::excitation_leaf;
  using deriv::test::externals_of;
  using deriv::test::ground_state_lagrangian;

  const auto scope = deriv::test::response_context();
  const deriv::test::Data data{.real = {L"ε"}, .projectors = true};
  const auto eps = strength_at(9);
  const container::svector<ExprPtr> idot{excitation_leaf(L"iṫ", 1),
                                         excitation_leaf(L"iṫ", 2)};
  const mbpt::CC ccsd{2};
  const auto L = ccsd.quasienergy_lagrangian(eps);
  CHECK(term_count(L) == 60);

  SECTION("zero strength and zero time derivative") {
    const auto ground = ground_state_lagrangian(ccsd, 2);
    const auto L0 = at_zero(L, {eps, idot[0], idot[1]});
    CHECK(term_count(L0) == 48);
    require_same(L0, ground, {}, data);
    require_different(L0, without_last_summand(ground), {}, data);

    // Λ(N, skip_singles()): with Λ(N) the result would hold λ₁
    const mbpt::CC ccd{2, {.skip_singles = true}};
    const auto Ld = ccd.quasienergy_lagrangian(eps);
    CHECK(term_count(Ld) == 14);
    for (const auto* label : {L"t", L"λ", L"iṫ"})
      REQUIRE(std::ranges::none_of(
          tensors_labelled(Ld, label),
          [](const auto* t) { return t->_bra_rank() == 1; }));
    const auto ground_d = ground_state_lagrangian(ccd, 2);
    const auto Ld0 = at_zero(Ld, {eps, idot[0], idot[1]});
    CHECK(term_count(Ld0) == 11);
    require_same(Ld0, ground_d, {}, data);
    require_different(Ld0, without_last_summand(ground_d), {}, data);

    // hbar_comm_rank truncates H̄ inside ℋ; control: the untruncated one
    const mbpt::CC truncated{2, {.hbar_comm_rank = 3}};
    const auto Lt0 =
        at_zero(truncated.quasienergy_lagrangian(eps), {eps, idot[0], idot[1]});
    require_same(Lt0, ground_state_lagrangian(truncated, 2), {}, data);
    require_different(Lt0, ground, {}, data);
  }

  SECTION("linear in the strength") {
    const auto e1 = strength_at(1);
    REQUIRE(diff(L, {e1, strength_at(2)})->is_zero());
    const container::set<Index> z1{Index(L"z_1")};
    const mbpt::CC ccd{2, {.skip_singles = true}};
    for (const auto* cc : {&ccsd, &ccd}) {
      const bool skip = cc->skip_singles();
      INFO((skip ? "CCD" : "CCSD"));
      const auto first = at_zero(
          diff(skip ? ccd.quasienergy_lagrangian(eps) : L, {e1}), {eps});
      const auto direct = simplify(mbpt::op::ref_av(
          (1 + mbpt::op::Λ(2, skip)) *
              one_body_bar(perturbation_operator(1), skip),
          {.connect = mbpt::concat(cc->hbar_connections(), {{L"h¹", L"t"}})}));
      CHECK(term_count(first) == (skip ? 2 : 10));
      require_same(first, direct, z1, data);
      require_different(first, without_last_summand(direct), z1, data);
    }
  }

  SECTION("index of the strength") {
    const auto e1 = strength_at(1);
    const container::set<Index> z1{Index(L"z_1")};
    const auto from_z9 = at_zero(diff(L, {e1}), {eps});
    const auto from_z1 =
        at_zero(diff(ccsd.quasienergy_lagrangian(e1), {e1}), {e1});
    require_same(from_z1, from_z9, z1, data);
    require_different(without_last_summand(from_z1), from_z9, z1, data);
  }

  SECTION("pairing") {
    const auto pairing = simplify(L - at_zero(L, idot));
    CHECK(term_count(pairing) == 2);
    const auto expected = deserialize(
        L"-1 λ{i_1;a_1}:A-N-S * iṫ{a_1;i_1}:A-N-S - 1/4 "
        L"λ{i_1,i_2;a_1,a_2}:A-N-S * iṫ{a_1,a_2;i_1,i_2}:A-N-S");
    require_same(pairing, expected, {}, data);
    require_different(pairing, ex<Constant>(-1) * expected, {}, data);

    const container::svector<ExprPtr> minus_lambda{
        deserialize(L"-1 λ{i_1;a_1}:A-N-S"),
        deserialize(L"-1 Â{a_1,a_2;i_1,i_2}:A-N-S * "
                    L"λ{i_1,i_2;a_1,a_2}:A-N-S")};
    for (std::size_t rank : {1, 2}) {
      INFO("rank " << rank);
      const auto by_idot = diff(L, {idot[rank - 1]});
      const auto free = externals_of(by_idot);
      require_same(by_idot, minus_lambda[rank - 1], free, data);
      require_different(by_idot, deexcitation_leaf(L"λ", rank), free, data);
      REQUIRE(tensors_labelled(diff(L, {excitation_leaf(L"t", rank)}), L"iṫ")
                  .empty());
      // control: the derivative by λ holds iṫ
      REQUIRE_FALSE(
          tensors_labelled(diff(L, {deexcitation_leaf(L"λ", rank)}), L"iṫ")
              .empty());
    }
  }

  SECTION("time-derivative tensor") {
    for (std::size_t rank : {1, 2}) {
      INFO("rank " << rank);
      const auto& leaf = first_leaf(L, L"iṫ", rank);
      REQUIRE(alike_leaves(leaf, first_leaf(L, L"t", rank)));
      // control: λ has the symmetries of t, not its spaces
      REQUIRE_FALSE(alike_leaves(leaf, first_leaf(L, L"λ", rank)));
    }

    const auto back = deserialize(serialize(L));
    REQUIRE(*back == *L);
#ifndef SEQUANT_SKIP_LONG_TESTS
    require_same(back, L, {}, data);
    // control: ℋ + ⟨λ, iṫ⟩, the sign of the pairing flipped
    require_different(back, ex<Constant>(2) * at_zero(L, idot) - L, {}, data);
#endif

    for (const auto* label : {L"t", L"λ"}) {
      INFO(toUtf8(label));
      const auto S = mbpt::taylor_series(L, label, eps, 1);
      REQUIRE(tensors_labelled(S, L"iṫ¹").empty());
      REQUIRE_FALSE(tensors_labelled(S, L"iṫ").empty());
    }
    // control: the Taylor series of iṫ itself makes iṫ¹
    REQUIRE_FALSE(
        tensors_labelled(mbpt::taylor_series(L, L"iṫ", eps, 1), L"iṫ¹")
            .empty());

    const auto conjugate = adjoint(L);
    REQUIRE(tensors_labelled(conjugate, L"iṫ⁺").size() == 2);
    REQUIRE(tensors_labelled(conjugate, L"iṫ").empty());

    const auto& leaf = first_leaf(L, L"iṫ", 1);
    REQUIRE(dynamic_cast<const Tensor&>(leaf).to_latex() ==
            L"{\\tensor*{i\\dot{t}}{*^{i_1}_{a_1}}}");
  }

  SECTION("preconditions") {
    using Catch::Matchers::Message;
    const auto rejects = [](const mbpt::CC& cc, const ExprPtr& strength,
                            const std::string& what) {
      REQUIRE_THROWS_MATCHES(
          cc.quasienergy_lagrangian(strength), Exception,
          Message("mbpt::CC::quasienergy_lagrangian: " + what));
    };
    const std::string ansatz = "only the traditional ansatz is supported";
    rejects(mbpt::CC{2, {.ansatz = mbpt::CC::Ansatz::U, .hbar_comm_rank = 4}},
            eps, ansatz);
    rejects(mbpt::CC{2, {.ansatz = mbpt::CC::Ansatz::oT}}, eps, ansatz);

    rejects(ccsd, nullptr, "the strength is null");
    const std::string shape =
        "the strength must be a tensor with one auxiliary index and no other "
        "slot";
    rejects(ccsd, ex<Variable>(L"ε"), shape);
    rejects(ccsd, deserialize(L"ε{i_1;;z_9}:N-N-N"), shape);
    rejects(ccsd, deserialize(L"ε{;;z_8,z_9}:N-N-N"), shape);
    rejects(ccsd, deserialize(L"ε⁺{;;z_9}:N-N-N"),
            "the strength must not have an adjoint label");
    for (const auto* label : {L"f", L"g", L"h¹", L"t", L"λ", L"iṫ"}) {
      INFO(toUtf8(label));
      rejects(ccsd, deserialize(label + std::wstring(L"{;;z_9}:N-N-N")),
              "the strength must be labelled unlike the other tensors of the "
              "Lagrangian");
    }

    rejects(ccsd, deserialize(L"ε{;;i_9}:N-N-N"),
            "the strength index must be in the batching index space z");
    rejects(ccsd, deserialize(L"ε{;;z_9<i_1>}:N-N-N"),
            "the strength index must have no protoindices");
    const std::string ordinal =
        "the strength index must have an ordinal below "
        "Index::min_tmp_index()";
    rejects(ccsd, ex<Tensor>(L"ε", bra{}, ket{}, aux{Index(L"z")}), ordinal);
    const auto& z =
        get_default_context().index_basis_registry()->retrieve(L"z");
    rejects(ccsd, ex<Tensor>(L"ε", bra{}, ket{}, aux{Index::make_tmp_index(z)}),
            ordinal);

    auto context = get_default_context();
    context.set(mbpt::make_mr_spaces());
    const auto mr = set_scoped_default_context(context);
    rejects(ccsd, eps, "the reference must be the Wick vacuum");
  }
}

// the first-order amplitude and multiplier equations of CCSD, spin-orbital,
// against CC::tʼ and CC::λʼ
TEST_CASE("deriv/response/equations/order1", "[deriv][response]") {
  const auto scope = deriv::test::response_context();
  const mbpt::CC cc{2};
  const auto L = lagrangian_of(cc);
  const auto tp = cc.tʼ(1, 1, 1), lp = cc.λʼ(1, 1, 1);
#ifdef SEQUANT_SKIP_LONG_TESTS
  check_order1(L, 1, tp[1], lp[1], 0, 4);
#else
  check_order1(L, 1, tp[1], lp[1], 0, 8);
  check_steady_state_substituted_first(L, lp[1], 8);
  check_order1(L, 2, tp[2], lp[2], 16, 16);
#endif
}

#ifndef SEQUANT_SKIP_LONG_TESTS
// the same from the closed-shell traced Lagrangian, after SeQuant's
// biorthogonal transform, against the traced CC::tʼ and CC::λʼ
TEST_CASE("deriv/response/equations/closed-shell", "[deriv][response]") {
  const auto scope = deriv::test::response_context();
  check_closed_shell(
      {.amplitude1 = 0, .multiplier1 = 2, .rank2 = 8, .traced_after_diff = 8});
}
#endif

// the second-order equations of CCSD: from the steady state truncated at
// strength degree 2 against the untruncated one, and against the chain rule
// written out with directional derivatives
TEST_CASE("deriv/response/equations/order2", "[deriv][response]") {
  const auto scope = deriv::test::response_context();
  const auto eps = strength_at(9);
  {
    INFO("the steady state truncated at strength degree 2");
    const auto S = steady_state(deriv::diff(ccsd_or_ccd_lagrangian(false),
                                            {deexcitation_leaf(L"λ", 1)}),
                                2, 2);
    const auto untruncated = strength_derivative(S, eps, 2);
    const auto free = externals_of(untruncated);
    const auto truncated = mbpt::truncate_taylor_series(S, eps, 2);
    require_same_elements(strength_derivative(truncated, eps, 2), untruncated,
                          free, 8);
    INFO("control: the truncation without its first product of degree 2");
    require_different_elements(
        strength_derivative(without_first_product_of_degree(truncated, 2), eps,
                            2),
        untruncated, free, 8);
  }
#ifndef SEQUANT_SKIP_LONG_TESTS
  check_order2({.amplitude1 = 0,
                .multiplier1 = 4,
                .rank2 = 8,
                .structure_multiplier = 4,
                .simplified = true,
                .structure_ranks = {1}});
#endif
}

#ifndef SEQUANT_SKIP_LONG_TESTS
// the strength derivatives of the steady-state CCD Lagrangian do not depend
// on whether its summed perturbation indices are named like those of the
// differentiation variables
TEST_CASE("deriv/response/equations/index-coincidence", "[deriv][response]") {
  const auto scope = deriv::test::response_context();
  check_index_coincidence(/*ccd=*/true);
}

// the cases above at every element, and index-coincidence for CCSD; hidden,
// run by hand

TEST_CASE("deriv/response/equations/order1/every-element",
          "[deriv][response][.slow]") {
  const auto scope = deriv::test::response_context();
  const mbpt::CC cc{2};
  const auto L = lagrangian_of(cc);
  const auto tp = cc.tʼ(1, 1, 1), lp = cc.λʼ(1, 1, 1);
  check_order1(L, 1, tp[1], lp[1], 0, 0);
  check_steady_state_substituted_first(L, lp[1], 0);
  check_order1(L, 2, tp[2], lp[2], 0, 0);
}

TEST_CASE("deriv/response/equations/closed-shell/every-element",
          "[deriv][response][.slow]") {
  const auto scope = deriv::test::response_context();
  check_closed_shell({.traced_after_diff_multiplier1 = true});
}

TEST_CASE("deriv/response/equations/order2/every-element",
          "[deriv][response][.slow]") {
  const auto scope = deriv::test::response_context();
  check_order2({.structure_ranks = {1, 2}, .fourth_control = true});
}

TEST_CASE("deriv/response/equations/index-coincidence/ccsd",
          "[deriv][response][.slow]") {
  const auto scope = deriv::test::response_context();
  check_index_coincidence(/*ccd=*/false);
}
#endif

#ifndef SEQUANT_SKIP_LONG_TESTS
// the reduced linear response kernel of CCSD against the polarizability of
// doi 10.1002/wcms.1406, eq 45, and ε-derivative of ⟨h¹⟩ against its eq 39
TEST_CASE("deriv/response/functions/polarizability", "[deriv][response]") {
  const auto scope = deriv::test::response_context();
  const mbpt::CC cc{2};
  const auto L = lagrangian_of(cc);
  const auto eps = strength_at(9);
  const Index z1(L"z_1"), z2(L"z_2");
  const auto free = z_indices(2);
  const auto R2 = response_kernel(L, 2, false);
  const auto eq45 = polarizability_eq45(cc);
  require_same_elements(R2, eq45, free, 1);
  {
    INFO("control: X and T¹ exchanged");
    // z_1 and z_2 then stand in two slots of one product each, which simplify
    // and the spin trace read as summed: compared as built
    const auto exchanged =
        with_leaves_replaced(eq45, L"t¹", [&](const Tensor& t) {
          return with_indices_exchanged(t.clone(), z1, z2);
        });
    require_different_elements(R2, exchanged, free, 1);
  }

  // the expectation value of h¹{z_1}, differentiated by ε{;;z_2}
  const auto expectation = deriv::at_zero(
      deriv::diff(steady_state(deriv::diff(L, {strength_at(1)}), 1, 1),
                  {strength_at(2)}),
      {eps});
  const auto eq39 = polarizability_eq39();
  require_same_elements(expectation, eq39, free);
  INFO("control: eq 39 without its λ¹ terms");
  require_different_elements(expectation, without_terms_of(eq39, {L"λ¹"}),
                             free);
}

// the reduced linear response kernel of CCD against [C], eq 5.32
TEST_CASE("deriv/response/functions/linear-christiansen-5.32",
          "[deriv][response]") {
  const auto scope = deriv::test::response_context();
  check_linear_response_formula(/*ccd=*/true, /*traced=*/false, 0);
}

// the reduced quadratic response kernel of CCSD, in its four parts, against
// [C], eq 5.33
TEST_CASE("deriv/response/functions/quadratic-christiansen-5.33/parts",
          "[deriv][response]") {
  const auto scope = deriv::test::response_context();
  check_quadratic_response_formula({.parts = 1}, /*whole=*/false);
}

// the same kernel, whole, against [C], eq 5.33
TEST_CASE("deriv/response/functions/quadratic-christiansen-5.33/whole",
          "[deriv][response]") {
  const auto scope = deriv::test::response_context();
  check_quadratic_response_formula({.whole = 1}, /*whole=*/true);
}

// the full minus the reduced linear response kernel of CCD against the
// pairings of the equations with the coefficients the reduced one leaves out
TEST_CASE("deriv/response/functions/full-minus-reduced", "[deriv][response]") {
  const auto scope = deriv::test::response_context();
  check_full_minus_reduced(/*ccd=*/true, 2);
}

// the reduced kernels of order 2 (CCSD) and 3 (CCD) against themselves with
// two perturbation indices exchanged; they hold no ω and no iṫ
TEST_CASE("deriv/response/functions/symmetry", "[deriv][response]") {
  const auto scope = deriv::test::response_context();
  const Index z1(L"z_1"), z2(L"z_2"), z3(L"z_3");
  const auto F2 = response_kernel(ccsd_or_ccd_lagrangian(false), 2, false);
  check_exchange(F2, z1, z2, z_indices(2), 1, /*simplify_first=*/true);
  const auto F3 = response_kernel(ccsd_or_ccd_lagrangian(true), 3, false);
  check_exchange(F3, z1, z2, z_indices(3), 2, /*simplify_first=*/false);
  check_exchange(F3, z2, z3, z_indices(3), 2, /*simplify_first=*/false);
  // the check of the generators: the reduced kernels hold no ω and no iṫ
  for (const auto& F : {F2, F3})
    for (const auto* label : {L"ω", L"iṫ"}) {
      INFO(toUtf8(label));
      REQUIRE(tensors_labelled(F, label).empty());
    }
  // control: the full kernel holds ω
  REQUIRE_FALSE(
      tensors_labelled(response_kernel(ccsd_or_ccd_lagrangian(true), 2, true),
                       L"ω")
          .empty());
}

// the strength derivatives of a steady-state Lagrangian truncated by
// mbpt::truncate_taylor_series against those of the untruncated one
TEST_CASE("deriv/response/functions/truncation", "[deriv][response]") {
  const auto scope = deriv::test::response_context();
  {
    INFO("N = 2 full, CCD");
    const auto S = steady_state(ccsd_or_ccd_lagrangian(true), 2, 2);
    const auto before = products_by_degree(S),
               after = products_by_degree(
                   mbpt::truncate_taylor_series(S, strength_at(9), 2));
    CHECK(product_count(before) == 186);
    CHECK(product_count(after) == 86);
    CHECK(before.rbegin()->first == 6);
    CHECK(after.rbegin()->first == 2);
    check_truncation(S, 2, 1, /*simplify_first=*/false);
  }
  INFO("N = 3 reduced, CCSD");
  const auto S = steady_state(ccsd_or_ccd_lagrangian(false), 1, 1);
  const auto before = products_by_degree(S),
             after = products_by_degree(
                 mbpt::truncate_taylor_series(S, strength_at(9), 3));
  CHECK(product_count(before) == 444);
  CHECK(product_count(after) == 427);
  CHECK(before.rbegin()->first == 5);
  CHECK(after.rbegin()->first == 3);
  check_truncation(S, 3, 1, /*simplify_first=*/true);
}

// the reduced linear response kernel of CCD against [C], eq 5.32, both
// closed-shell traced
TEST_CASE("deriv/response/functions/closed-shell-linear-christiansen-5.32",
          "[deriv][response]") {
  const auto scope = deriv::test::response_context();
  check_linear_response_formula(/*ccd=*/true, /*traced=*/true, 1);
}

// the adjoint of the reduced linear response kernel of CCD against its
// complex conjugate
TEST_CASE("deriv/response/functions/adjoint", "[deriv][response]") {
  const auto scope = deriv::test::response_context();
  check_adjoint(response_kernel(ccsd_or_ccd_lagrangian(true), 2, false));
}

// the cases above at every element, or for CCSD; hidden, run by hand

TEST_CASE("deriv/response/functions/linear-christiansen-5.32/ccsd",
          "[deriv][response][.slow]") {
  const auto scope = deriv::test::response_context();
  check_linear_response_formula(/*ccd=*/false, /*traced=*/false, 0);
}

TEST_CASE("deriv/response/functions/quadratic-christiansen-5.33/every-element",
          "[deriv][response][.slow]") {
  const auto scope = deriv::test::response_context();
  check_quadratic_response_formula({.all_controls = true}, /*whole=*/false);
  check_quadratic_response_formula({.all_controls = true}, /*whole=*/true);
}

TEST_CASE("deriv/response/functions/full-minus-reduced/ccsd",
          "[deriv][response][.slow]") {
  const auto scope = deriv::test::response_context();
  check_full_minus_reduced(/*ccd=*/false, 0);
}

TEST_CASE("deriv/response/functions/closed-shell-polarizability",
          "[deriv][response][.slow]") {
  const auto scope = deriv::test::response_context();
  const mbpt::CC cc{2};
  const auto R2 = spin_traced(response_kernel(lagrangian_of(cc), 2, false));
  const auto eq45 = polarizability_eq45(cc);
  const auto free = z_indices(2);
  require_same_elements(R2, spin_traced(eq45), free);
  INFO("control: eq 45 without its last term, traced");
  require_different_elements(R2, spin_traced(without_last_summand(eq45)), free);
}

TEST_CASE("deriv/response/functions/symmetry/ccsd",
          "[deriv][response][.slow]") {
  const auto scope = deriv::test::response_context();
  const Index z1(L"z_1"), z2(L"z_2"), z3(L"z_3");
  const auto F3 = response_kernel(ccsd_or_ccd_lagrangian(false), 3, false);
  check_exchange(F3, z1, z2, z_indices(3), 0, /*simplify_first=*/false);
  check_exchange(F3, z2, z3, z_indices(3), 0, /*simplify_first=*/false);
}

TEST_CASE("deriv/response/functions/symmetry/full-quadratic-ccd",
          "[deriv][response][.slow]") {
  const auto scope = deriv::test::response_context();
  const Index z1(L"z_1"), z2(L"z_2"), z3(L"z_3");
  const auto F3 = response_kernel(ccsd_or_ccd_lagrangian(true), 3, true);
  REQUIRE_FALSE(tensors_labelled(F3, L"ω").empty());
  check_exchange(F3, z1, z2, z_indices(3), 0, /*simplify_first=*/false);
  check_exchange(F3, z2, z3, z_indices(3), 0, /*simplify_first=*/false);
}

TEST_CASE("deriv/response/functions/truncation/ccsd",
          "[deriv][response][.slow]") {
  const auto scope = deriv::test::response_context();
  check_truncation(steady_state(ccsd_or_ccd_lagrangian(false), 1, 1), 3, 0,
                   /*simplify_first=*/true);
}

TEST_CASE("deriv/response/functions/adjoint/ccsd", "[deriv][response][.slow]") {
  const auto scope = deriv::test::response_context();
  const auto L = ccsd_or_ccd_lagrangian(false);
  {
    INFO("reduced");
    check_adjoint(response_kernel(L, 2, false));
  }
  INFO("full");
  check_adjoint(response_kernel(L, 2, true));
}
#endif

#ifndef SEQUANT_SKIP_LONG_TESTS
// the first-order equations in the CC variants of the identity tests
// (identities.hpp) against CC::tʼ and CC::λʼ in that variant
TEST_CASE("deriv/response/cc-variants/open-shell", "[deriv][response]") {
  // tʼ[1], λʼ[1]: 2 spin cases each; tʼ[2], λʼ[2]: 3 each
  CHECK(check_variant_order1({.open_shell = true},
                             {{.amplitude = true, .rank = 1},
                              {.amplitude = false, .rank = 1},
                              {.amplitude = true, .rank = 2},
                              {.amplitude = false, .rank = 2}}) == 10);
}

TEST_CASE("deriv/response/cc-variants/pair-specific", "[deriv][response]") {
  CHECK(check_variant_order1(
            {.csv = true}, {{.amplitude = true, .rank = 1, .count = 4},
                            {.amplitude = false, .rank = 1, .count = 1},
                            {.amplitude = true, .rank = 2, .count = 4},
                            {.amplitude = false, .rank = 2, .count = 4}}) == 4);
}

TEST_CASE("deriv/response/cc-variants/pair-specific-closed-shell",
          "[deriv][response]") {
  // λʼ[1] costs seconds per element: every-element/rank-1 only
  CHECK(check_variant_order1({.csv = true, .traced = true},
                             {{.amplitude = true, .rank = 1, .count = 2},
                              {.amplitude = true, .rank = 2, .count = 4},
                              {.amplitude = false, .rank = 2, .count = 4}}) ==
        3);
}

// the cases above at every element; hidden, run by hand

TEST_CASE("deriv/response/cc-variants/pair-specific/every-element",
          "[deriv][response][.slow]") {
  CHECK(check_variant_order1({.csv = true},
                             {{.amplitude = true, .rank = 1},
                              {.amplitude = false, .rank = 1},
                              {.amplitude = true, .rank = 2},
                              {.amplitude = false, .rank = 2}}) == 4);
}

TEST_CASE(
    "deriv/response/cc-variants/pair-specific-closed-shell/every-element/"
    "rank-1",
    "[deriv][response][.slow]") {
  CHECK(check_variant_order1({.csv = true, .traced = true},
                             {{.amplitude = true, .rank = 1},
                              {.amplitude = false, .rank = 1}}) == 2);
}

TEST_CASE(
    "deriv/response/cc-variants/pair-specific-closed-shell/every-element/"
    "amplitude-rank-2",
    "[deriv][response][.slow]") {
  CHECK(check_variant_order1({.csv = true, .traced = true},
                             {{.amplitude = true, .rank = 2}}) == 1);
}

TEST_CASE(
    "deriv/response/cc-variants/pair-specific-closed-shell/every-element/"
    "multiplier-rank-2",
    "[deriv][response][.slow]") {
  CHECK(check_variant_order1({.csv = true, .traced = true},
                             {{.amplitude = false, .rank = 2}}) == 1);
}
#endif
