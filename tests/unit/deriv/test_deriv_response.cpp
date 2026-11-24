#include <SeQuant/core/container.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/deriv/deriv.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/index_basis_registry.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/string.hpp>
#include <SeQuant/domain/mbpt/convention.hpp>
#include <SeQuant/domain/mbpt/models/cc.hpp>
#include <SeQuant/domain/mbpt/op.hpp>
#include <SeQuant/domain/mbpt/taylor_series.hpp>
#include <SeQuant/domain/mbpt/utils.hpp>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_exception.hpp>
#include "contexts.hpp"
#include "csv_test_utils.hpp"
#include "evaluator.hpp"
#include "numerical_check.hpp"
#include "response.hpp"

#include <algorithm>
#include <cstddef>
#include <string>
#include <string_view>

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
