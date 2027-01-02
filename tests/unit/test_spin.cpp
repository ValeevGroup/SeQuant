//
// Created by Nakul Teke on 12/20/19.
//

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "catch2_sequant.hpp"

#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/density.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/hash.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/rational.hpp>
#include <SeQuant/core/space.hpp>
#include <SeQuant/core/tensor_canonicalizer.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/expr.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <SeQuant/core/utility/string.hpp>
#include <SeQuant/domain/mbpt/biorthogonalization.hpp>
#include <SeQuant/domain/mbpt/convention.hpp>
#include <SeQuant/domain/mbpt/models/cc.hpp>
#include <SeQuant/domain/mbpt/op.hpp>
#include <SeQuant/domain/mbpt/space_qns.hpp>  // mbpt::Spin
#include <SeQuant/domain/mbpt/spin.hpp>

#include <cassert>
#include <cstddef>
#include <initializer_list>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <vector>

#include <range/v3/algorithm/for_each.hpp>
#include <range/v3/view/interface.hpp>
#include <range/v3/view/transform.hpp>
#include <range/v3/view/view.hpp>

// the particle-symmetric default symmetry pack `particle_symmetric` (column =
// Symm) is defined in catch2_sequant.hpp and shared across the MBPT test TUs
using namespace sequant::tests;

TEST_CASE("spin", "[spin]") {
  using namespace sequant;
  using namespace sequant::mbpt;

  using reserved::antisymm_label;
  using reserved::symm_label;

  using IdxGroupList = container::svector<container::svector<Index>>;

  // P.S. ref outputs produced with complete canonicalization
  auto ctx = get_default_context();
  ctx.set(CanonicalizeOptions{.method = CanonicalizationMethod::Complete});
  auto _ = set_scoped_default_context(ctx);

  SECTION("protoindices supported") {
    auto ibr = get_default_context().index_basis_registry();
    Index i1(L"i_1");
    Index a1(L"a_1", {i1});

    const auto expr = ex<Tensor>(L"t", bra{i1}, ket{a1}, particle_symmetric) *
                      ex<Tensor>(L"F", bra{a1}, ket{i1}, particle_symmetric);
    REQUIRE_NOTHROW(spintrace(expr));
    {  // assume spin-free spaces
      auto expr_st = spintrace(expr);
      simplify(expr_st);
      REQUIRE_THAT(expr_st, EquivalentTo("2 t{i1;a1<i1>} F{a1<i1>;i1}"));
    }
    {  // assume spin-dependent spaces
      auto expr_st = spintrace(expr, {}, /* assume_spin_free_spaces */ false);
      simplify(expr_st);
      REQUIRE_THAT(expr_st, EquivalentTo("t{i↓1;a↓1<i↓1>} F{a↓1<i↓1>;i↓1} + "
                                         "t{i↑1;a↑1<i↑1>} F{a↑1<i↑1>;i↑1}"));
    }
  }

  SECTION("ASCII label") {
    IndexSpace pup(L"p↑", 0b011, mbpt::Spin::alpha);
    IndexSpace pdown(L"p↓", 0b011, mbpt::Spin::beta);
    IndexSpace alphaup(L"α↑", 0b110, mbpt::Spin::alpha);

    auto p1 = Index(L"p↑_1", pup);
    auto p2 = Index(L"p↓_2", pdown);
    auto p3 = Index(L"p↑_3", pup);
    auto p4 = Index(L"p↓_4", pdown);
    auto alpha1 = Index(L"α↑_1", alphaup);

    SEQUANT_PRAGMA_CLANG(diagnostic push)
    SEQUANT_PRAGMA_CLANG(diagnostic ignored "-Wdeprecated-declarations")
    SEQUANT_PRAGMA_GCC(diagnostic push)
    SEQUANT_PRAGMA_GCC(diagnostic ignored "-Wdeprecated-declarations")
    REQUIRE(p1.ascii_label() == "pa_1");
    REQUIRE(p2.ascii_label() == "pb_2");
    REQUIRE(p3.ascii_label() == "pa_3");
    REQUIRE(p4.ascii_label() == "pb_4");
    REQUIRE(alpha1.ascii_label() == "alphaa_1");
    SEQUANT_PRAGMA_GCC(diagnostic pop)
    SEQUANT_PRAGMA_CLANG(diagnostic pop)
  }

  SECTION("Index: add/remove spin") {
    auto i = Index(L"i", {L"i", 0b01, mbpt::Spin::any});
    auto i1 = Index(L"i_1", {L"i", 0b01, mbpt::Spin::any});
    auto p = Index(L"p", {L"p", 0b11, mbpt::Spin::any});
    auto p1 = Index(L"p_1", {L"p", 0b11, mbpt::Spin::any});
    auto p1_a = Index(L"p↑_1", {L"p↑", 0b11, mbpt::Spin::alpha});
    auto p2 = Index(L"p_2", {L"p", 0b11, mbpt::Spin::any});
    auto p2_b = Index(L"p↓_2", {L"p↓", 0b11, mbpt::Spin::beta});

    const IndexSpace P{L"p", 0b11, mbpt::Spin::any};
    auto p_i = Index(P, {i});
    auto p1_i = Index(P, 1, {i});
    auto p_i1 = Index(P, {i1});
    auto p1_i1 = Index(P, 1, {i1});

    // make_spinalpha
    {
      // plain
      REQUIRE_NOTHROW(make_spinalpha(p));
      REQUIRE(make_spinalpha(p).label() == L"p↑");
      IndexSpace p_a(L"p↑", 0b11, mbpt::Spin::alpha);
      REQUIRE(make_spinalpha(p).space() == p_a);
      REQUIRE_NOTHROW(make_spinalpha(p1));
      REQUIRE(make_spinalpha(p1) == p1_a);
      // idempotent
      REQUIRE_NOTHROW(make_spinalpha(p1_a));
      REQUIRE(make_spinalpha(p1_a) == p1_a);
      // can flip spin
      REQUIRE_NOTHROW(make_spinalpha(p2_b));
      REQUIRE(make_spinalpha(p2_b) == make_spinalpha(p2));

      // proto: only the index itself is spin-cased
      REQUIRE_NOTHROW(make_spinalpha(p_i));
      REQUIRE(make_spinalpha(p_i).label() == L"p↑");
      REQUIRE(make_spinalpha(p_i).full_label() == L"p↑<i>");
      REQUIRE(make_spinalpha(p_i).to_latex() == L"{p↑^{{i}}}");
      REQUIRE_NOTHROW(make_spinalpha(p1_i));
      REQUIRE(make_spinalpha(p1_i).label() == L"p↑_1");
      REQUIRE(make_spinalpha(p1_i).full_label() == L"p↑_1<i>");
      REQUIRE(make_spinalpha(p1_i).to_latex() == L"{p↑_1^{{i}}}");
      REQUIRE_NOTHROW(make_spinalpha(p_i1));
      REQUIRE(make_spinalpha(p_i1).label() == L"p↑");
      REQUIRE(make_spinalpha(p_i1).full_label() == L"p↑<i_1>");
      REQUIRE(make_spinalpha(p_i1).to_latex() == L"{p↑^{{i_1}}}");
      REQUIRE_NOTHROW(make_spinalpha(p1_i1));
      REQUIRE(make_spinalpha(p1_i1).label() == L"p↑_1");
      REQUIRE(make_spinalpha(p1_i1).full_label() == L"p↑_1<i_1>");
      REQUIRE(make_spinalpha(p1_i1).to_latex() == L"{p↑_1^{{i_1}}}");
      // a protoindex keeps its spin
      REQUIRE(make_spinalpha(Index(P, 1, {make_spinbeta(i1)})).full_label() ==
              L"p↑_1<i↓_1>");
      REQUIRE(make_spinfree(Index(P, 1, {make_spinbeta(i1)})).full_label() ==
              L"p_1<i↓_1>");
    }

    // make_spinbeta
    {
      REQUIRE_NOTHROW(make_spinbeta(p1));
      REQUIRE(make_spinbeta(p2) == p2_b);
      // idempotent
      REQUIRE_NOTHROW(make_spinbeta(p2_b));
      REQUIRE(make_spinbeta(p2_b) == p2_b);
      // can flip spin
      REQUIRE_NOTHROW(make_spinbeta(p1_a));
      REQUIRE(make_spinbeta(p1_a) == make_spinbeta(p1));

      // proto
      // N.B. only test spin flip
      REQUIRE_NOTHROW(make_spinbeta(make_spinalpha(p1_i1)));
      REQUIRE(make_spinbeta(make_spinalpha(p1_i1)) == make_spinbeta((p1_i1)));
      REQUIRE(make_spinbeta(make_spinalpha(p1_i1)) ==
              make_spinbeta(make_spinbeta((p1_i1))));
    }

    // make spinnull
    {
      // plain
      REQUIRE_NOTHROW(make_spinfree(p1_a));
      REQUIRE(make_spinfree(p1_a) == p1);
      REQUIRE_NOTHROW(make_spinfree(p2_b));
      REQUIRE(make_spinfree(p2_b) == p2);
      REQUIRE_NOTHROW(make_spinfree(p1));
      REQUIRE(make_spinfree(p1) == p1);
      // idempotent
      REQUIRE_NOTHROW(make_spinfree(p2));
      REQUIRE(make_spinfree(p2) == p2);

      // proto
      REQUIRE_NOTHROW(make_spinfree(make_spinalpha(p1_i1)));
      REQUIRE(make_spinfree(make_spinalpha(p1_i1)) == p1_i1);
      REQUIRE(make_spinfree(make_spinalpha(p1_i1)) == make_spinfree(p1_i1));
    }
  }

  SECTION("Tensor: can_expand, ms_conserving_columns, remove_spin") {
    auto p1 = Index(L"p↑_1");
    auto p2 = Index(L"p↓_2");
    auto p3 = Index(L"p↑_3");
    auto p4 = Index(L"p↓_4");

    auto input = ex<Tensor>(L"t", bra{p1, p2}, ket{p3, p4}, particle_symmetric);
    REQUIRE(can_expand(input->as<Tensor>()) == true);
    REQUIRE(ms_conserving_columns(input->as<Tensor>()) == true);

    auto spin_swap_tensor = swap_spin(input->as<Tensor>());
    REQUIRE_THAT(spin_swap_tensor, EquivalentTo("t{p↓1,p↑2;p↓3,p↑4}"));

    auto result = remove_spin(input);
    for (auto& i : result->as<Tensor>().const_braket_indices())
      REQUIRE(i.space().base_key() == L"p");

    input = ex<Tensor>(L"t", bra{p1, p3}, ket{p2, p4}, particle_symmetric);
    REQUIRE_THAT(swap_spin(input), EquivalentTo("t{p↓1,p↓3;p↑2,p↑4}"));

    // each protoindex has a spin of its own
    REQUIRE_THAT(swap_spin(deserialize<ExprPtr>(L"t{a↑_1<i↑_1,i↓_2>;i↑_1}")),
                 EquivalentTo("t{a↓_1<i↓_1,i↑_2>;i↓_1}"));
    // an index or a protoindex without a spin is left as is
    REQUIRE_THAT(swap_spin(deserialize<ExprPtr>(L"t{a↑_1<i_2>;i↑_1}")),
                 EquivalentTo("t{a↓_1<i_2>;i↓_1}"));
    REQUIRE_THAT(swap_spin(deserialize<ExprPtr>(L"t{a_1<i↑_1>;a_2<i↑_1>}")),
                 EquivalentTo("t{a_1<i↓_1>;a_2<i↓_1>}"));
    // ... also if generated by an IndexFactory
    {
      const auto tmp = Index::make_tmp_index(Index(L"i_1").basis());
      const auto t = ex<Tensor>(L"t", bra{tmp}, ket{L"i_1"});
      REQUIRE(*swap_spin(t) == *t);
    }
    // the protoindices of the aux indices are flipped too
    REQUIRE_THAT(swap_spin(deserialize<ExprPtr>(L"B{a↑_1;i↑_1;x_1<i↑_1>}")),
                 EquivalentTo("B{a↓_1;i↓_1;x_1<i↓_1>}"));
    REQUIRE(can_expand(input->as<Tensor>()) == false);
    REQUIRE(ms_conserving_columns(input->as<Tensor>()) == false);
  }

  SECTION("slot variances") {
    constexpr auto U = SlotVariance::Unspecified;
    constexpr auto C = SlotVariance::Covariant;
    constexpr auto X = SlotVariance::Contravariant;
    const SlotVariances variances{.bra = {X, C}, .ket = {U, X}};
    const Tensor t(L"t", bra{L"p↑_1", L"p↓_2"}, ket{L"p↑_3", L"p↓_4"},
                   TensorSymmetries{.column = ColumnSymmetry::Symm,
                                    .variance = variances});
    // changing the spin of an index leaves the slots as they are
    REQUIRE(swap_spin(t).slot_variances() == variances);
    REQUIRE(remove_spin(t.clone())->as<Tensor>().slot_variances() == variances);
    // the indices take the variances of their slots to the other bundle
    REQUIRE(swap_bra_ket(t.clone())->as<Tensor>().slot_variances() ==
            SlotVariances{.bra = {U, X}, .ket = {X, C}});
    // also of an index that is in a bra and in a ket slot
    REQUIRE(
        swap_bra_ket(
            ex<Tensor>(L"t", bra{L"a_1", L"a_2"}, ket{L"a_1", L"a_3"},
                       TensorSymmetries{.variance = {.bra = {X}, .ket = {C}}}))
            ->as<Tensor>()
            .slot_variances() == SlotVariances{.bra = {C}, .ket = {X}});

    // each term of the expansion of an antisymmetric tensor permutes slots
    const Tensor g(L"g", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"},
                   TensorSymmetries{.perm = Symmetry::Antisymm,
                                    .variance = {.bra = {X, C}}});
    const auto expanded = expand_antisymm(g);
    REQUIRE(expanded->is<Sum>());
    std::size_t nterms = 0;
    expanded->visit(
        [&nterms, C, X](const ExprPtr& expr) {
          if (!expr.is<Tensor>()) return;
          const auto& term = expr.as<Tensor>();
          ++nterms;
          REQUIRE(term.slot_variances().bra == (term.bra()[0] == Index{L"i_1"}
                                                    ? SlotVarianceList{X, C}
                                                    : SlotVarianceList{C, X}));
        },
        true);
    REQUIRE(nterms == 2);
  }

  SECTION("Tensor: expand_antisymm") {
    // 1-body
    auto input = ex<Tensor>(L"t", bra{L"a_1"}, ket{L"i_1"}, particle_symmetric);
    auto result = expand_antisymm(input->as<Tensor>());
    REQUIRE(input->as<Tensor>() == result->as<Tensor>());
    REQUIRE(!result->is<Sum>());
    REQUIRE_THAT(result, EquivalentTo("t{a1;i1}"));

    // 1-body
    input = ex<Tensor>(L"t", bra{L"a_1"}, ket{L"i_1"}, Symmetry::Antisymm);
    result = expand_antisymm(input->as<Tensor>());
    REQUIRE(input->as<Tensor>().symmetry() == Symmetry::Antisymm);
    REQUIRE(result->as<Tensor>().symmetry() == Symmetry::Nonsymm);
    REQUIRE_THAT(result, EquivalentTo("t{a1;i1}"));

    // 2-body
    input = ex<Tensor>(L"g", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"},
                       Symmetry::Antisymm);
    result = expand_antisymm(input->as<Tensor>());
    REQUIRE_THAT(result, EquivalentTo("g{i1,i2;a1,a2} - g{i2,i1;a1,a2}"));

    // 3-body
    input = ex<Tensor>(L"t", bra{L"a_1", L"a_2", L"a_3"},
                       ket{L"i_1", L"i_2", L"i_3"}, Symmetry::Antisymm);
    result = expand_antisymm(input->as<Tensor>());
    REQUIRE_THAT(result,
                 EquivalentTo("t{a1,a2,a3;i1,i2,i3} - t{a1,a3,a2;i1,i2,i3} - "
                              "t{a2,a1,a3;i1,i2,i3} + t{a2,a3,a1;i1,i2,i3} + "
                              "t{a3,a1,a2;i1,i2,i3} - t{a3,a2,a1;i1,i2,i3}"));
  }

  SECTION("Constant") {
    auto exprPtr = ex<Constant>(rational{1, 4});
    auto result = spintrace(exprPtr);
    REQUIRE(result->is<Constant>());
    REQUIRE(result->is_atom());
    REQUIRE_THAT(result, EquivalentTo("1/4"));
    REQUIRE_THAT(swap_spin(exprPtr), EquivalentTo("1/4"));
  }
  SECTION("Variable") {
    auto exprPtr = ex<Variable>(L"Var");
    auto result = spintrace(exprPtr);
    REQUIRE(result->is<Variable>());
    REQUIRE(result->is_atom());
    REQUIRE(result->as<Variable>().label() == L"Var");
    REQUIRE(to_latex(swap_spin(exprPtr->clone())) == to_latex(exprPtr));
  }

  SECTION("Tensor") {
    {
      const auto expr = ex<Constant>(rational{1, 4}) *
                        ex<Tensor>(L"g", bra{L"p_1", L"p_2"},
                                   ket{L"p_3", L"p_4"}, Symmetry::Antisymm);
      auto result =
          spintrace(expr, IdxGroupList{{L"p_1", L"p_3"}, {L"p_2", L"p_4"}});
      REQUIRE_THAT(result,
                   EquivalentTo("-1/2 g{p1,p2;p4,p3} + g{p1,p2;p3,p4}"));
    }
    {
      // Ensure auxiliary indices are ignored
      const ExprPtr expr = deserialize("1/4 g{p1,p2;p3,p4;p5} d{;;p5}",
                                       {.def_perm_symm = Symmetry::Antisymm});
      auto result = spintrace(expr, IdxGroupList{{"p1", "p3"}, {"p2", "p4"}});
      REQUIRE_THAT(
          result,
          EquivalentTo(
              "-1/2 g{p1,p2;p4,p3;p5} d{;;p5} + g{p1,p2;p3,p4;p5} d{;;p5}"));
    }
    {
      // Note the provided external index pairings which is different from the
      // way this tensor is written down Also, the prefactor of -1 is important
      // as this forces the code to take a path where it traces a product which
      // ends up as a single tensor (due to an additional factor of -1 induces
      // by the chosen pairing of external indices)
      ExprPtr expr = deserialize(L"- g{p1,p2;p3,p4}:A");
      ExprPtr result =
          spintrace(expr, IdxGroupList{{L"p_1", L"p_4"}, {L"p_2", L"p_3"}});

      REQUIRE_THAT(result,
                   EquivalentTo(L"4 g{p1,p2;p4,p3} - 2 g{p1,p2;p3,p4}"));
    }
    {  // non-closed-shell -> keep spin labels
      const auto expr = ex<Constant>(rational{1, 4}) *
                        ex<Tensor>(L"g", bra{L"p_1", L"p_2"},
                                   ket{L"p_3", L"p_4"}, Symmetry::Antisymm);
      auto result =
          spintrace(expr, IdxGroupList{{L"p_1", L"p_3"}, {L"p_2", L"p_4"}},
                    /* spinfree = */ false);
      REQUIRE_THAT(
          result,
          EquivalentTo(
              "1/4 g{p↑_1,p↑_2;p↑_3,p↑_4}:N-N-S - 1/4 "
              "g{p↑_2,p↑_1;p↑_3,p↑_4}:N-N-S + 1/4 g{p↑_1,p↓_2;p↑_3,p↓_4}:N-N-S "
              "+ 1/4 g{p↑_2,p↓_1;p↑_4,p↓_3}:N-N-S + 1/4 "
              "g{p↓_1,p↓_2;p↓_3,p↓_4}:N-N-S - 1/4 "
              "g{p↓_2,p↓_1;p↓_3,p↓_4}:N-N-S"));
    }
  }

  SECTION("Product") {
    const auto expr =
        ex<Tensor>(L"f", bra{L"i_1"}, ket{L"a_1"}, particle_symmetric) *
        ex<Tensor>(L"t", bra{L"a_1"}, ket{L"i_1"}, particle_symmetric);
    auto result = spintrace(expr);
    canonicalize(result);
    REQUIRE_THAT(result, EquivalentTo("2 f{i1;a1} t{a1;i1}"));
  }

  SECTION("Scaled Product") {
    {
      // 1/2 * g * t1 * t1
      const auto expr =
          ex<Constant>(rational{1, 2}) *
          ex<Tensor>(L"g", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"},
                     Symmetry::Antisymm) *
          ex<Tensor>(L"t", bra{L"a_1"}, ket{L"i_1"}, particle_symmetric) *
          ex<Tensor>(L"t", bra{L"a_2"}, ket{L"i_2"}, particle_symmetric);
      auto result = spintrace(expr);
      canonicalize(result);
      REQUIRE_THAT(result,
                   EquivalentTo("- g{i1,i2;a1,a2} t{a1;i2} t{a2;i1} "
                                "+ 2 g{i1,i2;a1,a2} t{a1;i1} t{a2;i2}"));
    }
  }

  SECTION("Scaled Product with variable") {
    ExprPtr expr = deserialize(L"1/2 Var g{i1,i2;a1,a2}:A t{a1;i1} t{a2;i2}");
    auto result = spintrace(expr);
    canonicalize(result);
    REQUIRE_THAT(
        result,
        EquivalentTo(
            L"2 Var * g{i_1,i_2;a_1,a_2}:N * t{a_1;i_1}:N * t{a_2;i_2}:N"
            " - 1 Var * g{i_1,i_2;a_1,a_2}:N * t{a_1;i_2}:N * t{a_2;i_1}:N"));
  }

  SECTION("Tensor times variable") {
    ResultExpr expr = deserialize<ResultExpr>(
        L"R2{a1,a2;i1,i2}:A = Â{i1,i2;a1,a2}:A INTkx{a1,a2;i1,i2}:A H");
    auto results = closed_shell_spintrace(expr);
    REQUIRE_THAT(
        results.at(0),
        EquivalentTo(L"R2{a_1,a_2;i_1,i_2}:N = -2 H * Ŝ{i_1,i_2;a_1,a_2}:N "
                     L"* INTkx{a_1,a_2;i_2,i_1}:N + 4 H * "
                     L"Ŝ{i_1,i_2;a_1,a_2}:N * INTkx{a_1,a_2;i_1,i_2}:N"));
  }

  SECTION("Sum") {
    // f * t1 + 1/2 * g * t1 * t1 + 1/4 * g * t2
    const auto ex1 =
        ex<Tensor>(L"f", bra{L"i_1"}, ket{L"a_1"}, particle_symmetric) *
        ex<Tensor>(L"t", bra{L"a_1"}, ket{L"i_1"}, particle_symmetric);
    const auto ex2 =
        ex<Constant>(rational{1, 2}) *
        ex<Tensor>(L"g", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"},
                   Symmetry::Antisymm) *
        ex<Tensor>(L"t", bra{L"a_1"}, ket{L"i_1"}, particle_symmetric) *
        ex<Tensor>(L"t", bra{L"a_2"}, ket{L"i_2"}, particle_symmetric);
    const auto ex3 = ex<Constant>(rational{1, 4}) *
                     ex<Tensor>(L"g", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"},
                                Symmetry::Antisymm) *
                     ex<Tensor>(L"t", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"},
                                Symmetry::Antisymm);

    auto expr = ex1 + ex2 + ex3;
    auto result = ex<Constant>(rational{1, 2}) * spintrace(expr);
    expand(result);
    rapid_simplify(result);
    canonicalize(result);
    REQUIRE(result->is<Sum>());
    REQUIRE(result->size() == 5);
    REQUIRE_THAT(result, EquivalentTo("-1/2 g{i1,i2;a1,a2} t{a1,a2;i2,i1} "
                                      "+ g{i1,i2;a1,a2} t{a1,a2;i1,i2} "
                                      "+ f{i1;a1} t{a1;i1} "
                                      "- 1/2 g{i1,i2;a1,a2} t{a1;i2} t{a2;i1} "
                                      "+ g{i1,i2;a1,a2} t{a1;i1} t{a2;i2}"));
  }  // Sum

  SECTION("Expand Antisymmetrizer"){// 0-body
                                    {auto input = ex<Constant>(1);
  auto result = expand_A_op(input);
  REQUIRE(result->size() == 0);
  REQUIRE(result->is_atom());

  input = ex<Constant>(1) * ex<Tensor>(reserved::antisymm_label(), bra{L"i_1"},
                                       ket{L"a_1"}, Symmetry::Antisymm);
  result = expand_A_op(input);
  REQUIRE(result->size() == 0);
  REQUIRE(result->is_atom());
}

// 1-body
{
  auto input = ex<Tensor>(reserved::antisymm_label(), bra{L"i_1"}, ket{L"a_1"},
                          Symmetry::Antisymm) *
               ex<Tensor>(L"t", bra{L"a_1"}, ket{L"i_1"}, Symmetry::Antisymm);
  auto result = expand_A_op(input);
  REQUIRE(result->size() == 1);
  REQUIRE(!result->is<Sum>());
}

// 2-body
{
  auto input = ex<Tensor>(L"g", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"},
                          Symmetry::Antisymm);
  auto result = expand_A_op(input);
  REQUIRE_THAT(result, EquivalentTo("g{i1,i2;a1,a2}:A"));

  input = ex<Tensor>(antisymm_label(), bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"},
                     Symmetry::Antisymm) *
          ex<Tensor>(L"g", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"},
                     Symmetry::Antisymm);
  result = expand_A_op(input);
  REQUIRE_THAT(result, SimplifiesTo("1/4 g{i1,i2;a1,a2}:A "
                                    "- 1/4 g{i1,i2;a2,a1}:A "
                                    "- 1/4 g{i2,i1;a1,a2}:A "
                                    "+ 1/4 g{i2,i1;a2,a1}:A"));

  // A * g * t1 * t1
  input = ex<Tensor>(antisymm_label(), bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"},
                     Symmetry::Antisymm) *
          ex<Tensor>(L"g", bra{L"a_1", L"a_2"}, ket{L"a_3", L"a_4"},
                     Symmetry::Antisymm) *
          ex<Tensor>(L"t", bra{L"a_3"}, ket{L"i_1"}, particle_symmetric) *
          ex<Tensor>(L"t", bra{L"a_4"}, ket{L"i_2"}, particle_symmetric);
  result = expand_A_op(input);
  REQUIRE(result->is<Sum>());
  REQUIRE(result->size() == 4);
  REQUIRE_THAT(result,
               SimplifiesTo("1/4 g{a1,a2;a3,a4}:A t{a3;i1} t{a4;i2} "
                            "- 1/4 g{a2,a1;a3,a4}:A t{a3;i1} t{a4;i2} "
                            "- 1/4 g{a1,a2;a3,a4}:A t{a3;i2} t{a4;i1} "
                            "+ 1/4 g{a2,a1;a3,a4}:A t{a3;i2} t{a4;i1}"));

  // A * g * t1 * t1 * t1 * t1
  input = ex<Tensor>(antisymm_label(), bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"},
                     Symmetry::Antisymm) *
          ex<Tensor>(L"g", bra{L"i_3", L"i_4"}, ket{L"a_3", L"a_4"},
                     Symmetry::Antisymm) *
          ex<Tensor>(L"t", bra{L"a_3"}, ket{L"i_1"}, particle_symmetric) *
          ex<Tensor>(L"t", bra{L"a_4"}, ket{L"i_2"}, particle_symmetric) *
          ex<Tensor>(L"t", bra{L"a_1"}, ket{L"i_3"}, particle_symmetric) *
          ex<Tensor>(L"t", bra{L"a_2"}, ket{L"i_4"}, particle_symmetric);
  result = expand_A_op(input);
  REQUIRE_THAT(
      result,
      SimplifiesTo(
          "1/4 g{i3,i4;a3,a4}:A t{a3;i1} t{a4;i2} t{a1;i3} t{a2;i4} "
          "- 1/4 g{i3,i4;a3,a4}:A t{a3;i2} t{a4;i1} t{a1;i3} t{a2;i4} "
          "- 1/4 g{i3,i4;a3,a4}:A t{a3;i1} t{a4;i2} t{a2;i3} t{a1;i4} "
          "+ 1/4 g{i3,i4;a3,a4}:A t{a3;i2} t{a4;i1} t{a2;i3} t{a1;i4}"));
}

// 3-body
{
  auto input = ex<Tensor>(L"t", bra{L"a_1", L"a_2", L"a_3"},
                          ket{L"i_1", L"i_2", L"i_3"}, Symmetry::Antisymm);
  auto result = expand_A_op(input);
  REQUIRE_THAT(result, SimplifiesTo("t{a1,a2,a3;i1,i2,i3}:A"));

  input = ex<Tensor>(antisymm_label(), bra{L"i_1", L"i_2", L"i_3"},
                     ket{L"a_1", L"a_2", L"a_3"}, Symmetry::Antisymm) *
          ex<Tensor>(L"t", bra{L"a_1", L"a_2", L"a_3"},
                     ket{L"i_1", L"i_2", L"i_3"}, Symmetry::Antisymm);
  result = expand_A_op(input);
  REQUIRE(result->is<Sum>());
  REQUIRE(result->size() == 36);
}

{  // 4-body
  const auto input =
      ex<Tensor>(antisymm_label(), bra{L"i_1", L"i_2", L"i_3", L"i_4"},
                 ket{L"a_1", L"a_2", L"a_3", L"a_4"}, Symmetry::Antisymm) *
      ex<Tensor>(L"t", bra{L"a_1", L"a_2", L"a_3", L"a_4"},
                 ket{L"i_1", L"i_2", L"i_3", L"i_4"}, Symmetry::Antisymm);
  auto asm_input = expand_A_op(input);
  REQUIRE(asm_input->size() == 576);
  REQUIRE(asm_input->is<Sum>());
}

#ifndef SEQUANT_SKIP_LONG_TESTS
{  // 5-body
  const auto input =
      ex<Tensor>(antisymm_label(), bra{L"i_1", L"i_2", L"i_3", L"i_4", L"i_5"},
                 ket{L"a_1", L"a_2", L"a_3", L"a_4", L"a_5"},
                 Symmetry::Antisymm) *
      ex<Tensor>(L"t", bra{L"a_1", L"a_2", L"a_3", L"a_4", L"a_5"},
                 ket{L"i_1", L"i_2", L"i_3", L"i_4", L"i_5"},
                 Symmetry::Antisymm);
  auto asm_input = expand_A_op(input);
  REQUIRE(asm_input->size() == 14400);
  REQUIRE(asm_input->is<Sum>());
}
#endif
}

SECTION("Expand Symmetrizer") {
  {  // 2-body
    const auto input = ex<Tensor>(symm_label(), bra{L"i_1", L"i_2"},
                                  ket{L"a_1", L"a_2"}, Symmetry::Nonsymm) *
                       ex<Tensor>(L"t", bra{L"a_1", L"a_2"},
                                  ket{L"i_1", L"i_2"}, Symmetry::Antisymm);
    auto result = S_maps(input);
    REQUIRE(result->size() == 2);
    REQUIRE(result->is<Sum>());
    REQUIRE_THAT(result, SimplifiesTo("1/2 t{a1,a2;i1,i2}:A +"
                                      " 1/2 t{a2,a1;i2,i1}:A"));
  }

  {  // 3-body
    const auto input =
        ex<Tensor>(symm_label(), bra{L"i_1", L"i_2", L"i_3"},
                   ket{L"a_1", L"a_2", L"a_3"}, Symmetry::Nonsymm) *
        ex<Tensor>(L"t", bra{L"a_1", L"a_2", L"a_3"},
                   ket{L"i_1", L"i_2", L"i_3"}, Symmetry::Antisymm);
    auto result = S_maps(input);
    REQUIRE_THAT(result, SimplifiesTo("1/6 t{a1,a2,a3;i1,i2,i3}:A "
                                      "+ 1/6 t{a1,a3,a2;i1,i3,i2}:A "
                                      "+ 1/6 t{a2,a1,a3;i2,i1,i3}:A "
                                      "+ 1/6 t{a2,a3,a1;i2,i3,i1}:A "
                                      "+ 1/6 t{a3,a1,a2;i3,i1,i2}:A "
                                      "+ 1/6 t{a3,a2,a1;i3,i2,i1}:A"));
  }

  {  // 4-body
    const auto input =
        ex<Tensor>(symm_label(), bra{L"i_1", L"i_2", L"i_3", L"i_4"},
                   ket{L"a_1", L"a_2", L"a_3", L"a_4"}, Symmetry::Nonsymm) *
        ex<Tensor>(L"t", bra{L"a_1", L"a_2", L"a_3", L"a_4"},
                   ket{L"i_1", L"i_2", L"i_3", L"i_4"}, Symmetry::Antisymm);
    auto result = S_maps(input);
    REQUIRE_THAT(result, SimplifiesTo("1/24 t{a1,a2,a3,a4;i1,i2,i3,i4}:A "
                                      "+ 1/24 t{a1,a2,a4,a3;i1,i2,i4,i3}:A "
                                      "+ 1/24 t{a1,a3,a2,a4;i1,i3,i2,i4}:A "
                                      "+ 1/24 t{a1,a3,a4,a2;i1,i3,i4,i2}:A "
                                      "+ 1/24 t{a1,a4,a2,a3;i1,i4,i2,i3}:A "
                                      "+ 1/24 t{a1,a4,a3,a2;i1,i4,i3,i2}:A "
                                      "+ 1/24 t{a2,a1,a3,a4;i2,i1,i3,i4}:A "
                                      "+ 1/24 t{a2,a1,a4,a3;i2,i1,i4,i3}:A "
                                      "+ 1/24 t{a2,a3,a1,a4;i2,i3,i1,i4}:A "
                                      "+ 1/24 t{a2,a3,a4,a1;i2,i3,i4,i1}:A "
                                      "+ 1/24 t{a2,a4,a1,a3;i2,i4,i1,i3}:A "
                                      "+ 1/24 t{a2,a4,a3,a1;i2,i4,i3,i1}:A "
                                      "+ 1/24 t{a3,a1,a2,a4;i3,i1,i2,i4}:A "
                                      "+ 1/24 t{a3,a1,a4,a2;i3,i1,i4,i2}:A "
                                      "+ 1/24 t{a3,a2,a1,a4;i3,i2,i1,i4}:A "
                                      "+ 1/24 t{a3,a2,a4,a1;i3,i2,i4,i1}:A "
                                      "+ 1/24 t{a3,a4,a1,a2;i3,i4,i1,i2}:A "
                                      "+ 1/24 t{a3,a4,a2,a1;i3,i4,i2,i1}:A "
                                      "+ 1/24 t{a4,a1,a2,a3;i4,i1,i2,i3}:A "
                                      "+ 1/24 t{a4,a1,a3,a2;i4,i1,i3,i2}:A "
                                      "+ 1/24 t{a4,a2,a1,a3;i4,i2,i1,i3}:A "
                                      "+ 1/24 t{a4,a2,a3,a1;i4,i2,i3,i1}:A "
                                      "+ 1/24 t{a4,a3,a1,a2;i4,i3,i1,i2}:A "
                                      "+ 1/24 t{a4,a3,a2,a1;i4,i3,i2,i1}:A"));
  }

  {
    const auto input =
        ex<Tensor>(symm_label(), bra{L"i_1", L"i_2", L"i_3"},
                   ket{L"a_1", L"a_2", L"a_3"}, Symmetry::Nonsymm) *
        ex<Tensor>(L"g", bra{L"i_4", L"i_5"}, ket{L"a_4", L"a_5"},
                   particle_symmetric) *
        ex<Tensor>(L"t", bra{L"a_3"}, ket{L"i_4"}, particle_symmetric) *
        ex<Tensor>(L"t", bra{L"a_5"}, ket{L"i_1"}, particle_symmetric) *
        ex<Tensor>(L"t", bra{L"a_4"}, ket{L"i_2"}, particle_symmetric) *
        ex<Tensor>(L"t", bra{L"a_1", L"a_2"}, ket{L"i_5", L"i_3"},
                   particle_symmetric);
    auto result = S_maps(input);
    REQUIRE(result->is<Sum>());
    REQUIRE(result->size() == 6);
    result->canonicalize();
    rapid_simplify(result);
    REQUIRE_THAT(
        result,
        EquivalentTo(
            "1/6 g{i4,i5;a4,a5} t{a2;i4} t{a4;i3} t{a5;i1} t{a1,a3;i5,i2} + "
            "1/6  g{i4,i5;a4,a5} t{a1;i5} t{a4;i2} t{a5;i3} t{a2,a3;i4,i1} + "
            "1/6  g{i4,i5;a4,a5} t{a3;i4} t{a4;i1} t{a5;i2} t{a1,a2;i3,i5} + "
            "1/6  g{i4,i5;a4,a5} t{a1;i5} t{a4;i3} t{a5;i2} t{a2,a3;i1,i4} + "
            "1/6  g{i4,i5;a4,a5} t{a2;i4} t{a4;i1} t{a5;i3} t{a1,a3;i2,i5} + "
            "1/6  g{i4,i5;a4,a5} t{a3;i4} t{a4;i2} t{a5;i1} t{a1,a2;i5,i3}"));
  }
}

SECTION("partial expansion + S_maps = full expansion") {
  auto input = ex<Tensor>(antisymm_label(), bra{L"i_1", L"i_2"},
                          ket{L"a_1", L"a_2"}, Symmetry::Antisymm) *
               ex<Tensor>(L"t", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"},
                          Symmetry::Antisymm);
  auto result = symmetrize_expr(input);
  REQUIRE_THAT(
      result,
      SimplifiesTo("1/2 Ŝ{i_1,i_2;a_1,a_2} * t{a_1,a_2;i_1,i_2}:A-N-S "
                   "- 1/2 Ŝ{i_1,i_2;a_1,a_2} * t{a_1,a_2;i_2,i_1}:A-N-S"));

  result = S_maps(result);
  REQUIRE_THAT(
      result,
      SimplifiesTo(
          "1/4 t{a_1,a_2;i_1,i_2}:A-N-S + 1/4 t{a_2,a_1;i_2,i_1}:A-N-S "
          "- 1/4 t{a_1,a_2;i_2,i_1}:A-N-S - 1/4 t{a_2,a_1;i_1,i_2}:A-N-S"));

  result = expand_A_op(input);
  REQUIRE_THAT(
      result,
      SimplifiesTo(
          "1/4 t{a_1,a_2;i_1,i_2}:A-N-S - 1/4 t{a_1,a_2;i_2,i_1}:A-N-S "
          "- 1/4 t{a_2,a_1;i_1,i_2}:A-N-S + 1/4 t{a_2,a_1;i_2,i_1}:A-N-S"));
}

SECTION("partial spintracing + S_maps = full spintracing") {
  auto input = ex<Tensor>(antisymm_label(), bra{L"i_1", L"i_2"},
                          ket{L"a_1", L"a_2"}, Symmetry::Antisymm) *
               ex<Tensor>(L"t", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"},
                          Symmetry::Antisymm);
  auto result = closed_shell_spintrace(
      input, IdxGroupList{{L"i_1", L"a_1"}, {L"i_2", L"a_2"}});
  REQUIRE_THAT(
      result,
      EquivalentTo("-2 Ŝ{i_1,i_2;a_1,a_2} * t{a_1,a_2;i_2,i_1}:N-N-S "
                   "+ 4 Ŝ{i_1,i_2;a_1,a_2} * t{a_1,a_2;i_1,i_2}:N-N-S"));
  result = S_maps(result);
  REQUIRE_THAT(
      result, EquivalentTo(
                  "-1 t{a_1,a_2;i_2,i_1}:N-N-S - 1 t{a_2,a_1;i_1,i_2}:N-N-S "
                  "+ 2 t{a_1,a_2;i_1,i_2}:N-N-S + 2 t{a_2,a_1;i_2,i_1}:N-N-S"));

  result = closed_shell_spintrace(
      input, IdxGroupList{{L"i_1", L"a_1"}, {L"i_2", L"a_2"}}, true);
  REQUIRE_THAT(
      result, EquivalentTo(
                  "-1 t{a_1,a_2;i_2,i_1}:N-N-S - 1 t{a_2,a_1;i_1,i_2}:N-N-S "
                  "+ 2 t{a_1,a_2;i_1,i_2}:N-N-S + 2 t{a_2,a_1;i_2,i_1}:N-N-S"));
}

SECTION("Symmetrize expression") {
  {  // g * t1 + g * t1
    auto input =
        ex<Tensor>(L"g", bra{L"a_1", L"a_2"}, ket{L"i_1", L"a_3"},
                   Symmetry::Symm) *
            ex<Tensor>(L"t", bra{L"a_3"}, ket{L"i_2"}, particle_symmetric) +
        ex<Tensor>(L"g", bra{L"a_2", L"a_1"}, ket{L"i_2", L"a_3"},
                   Symmetry::Symm) *
            ex<Tensor>(L"t", bra{L"a_3"}, ket{L"i_1"}, particle_symmetric);

    auto const ext_idxs = external_indices(input);
    auto bixs = ext_idxs | ranges::views::transform(
                               [](auto&& vec) { return get_bra_idx(vec); });
    auto kixs = ext_idxs | ranges::views::transform(
                               [](auto&& vec) { return get_ket_idx(vec); });
    auto result = ex<Tensor>(Tensor{symm_label(), bra(std::move(kixs)),
                                    ket(std::move(bixs)), particle_symmetric}) *
                  input;
    REQUIRE_THAT(result,
                 EquivalentTo("2 Ŝ{i1,i2;a1,a2} g{a1,a2;i2,a3}:S t{a3;i1}"));
  }

  {  // symmetrize only one g
    auto input = ex<Tensor>(L"g", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"},
                            Symmetry::Symm);

    auto const ext_idxs = external_indices(input);
    auto bixs = ext_idxs | ranges::views::transform(
                               [](auto&& vec) { return get_bra_idx(vec); });
    auto kixs = ext_idxs | ranges::views::transform(
                               [](auto&& vec) { return get_ket_idx(vec); });
    auto result = ex<Tensor>(Tensor{symm_label(), bra(std::move(kixs)),
                                    ket(std::move(bixs)), particle_symmetric}) *
                  input;
    REQUIRE_THAT(result, EquivalentTo("Ŝ{i1,i2;a1,a2} * g{a1,a2;i1,i2}:S"));
  }

  {  // g * t1 * t1 * t1 + g * t1 * t1 * t1
    auto input =
        ex<Tensor>(L"g", bra{L"i_3", L"i_4"}, ket{L"i_1", L"a_3"},
                   Symmetry::Symm) *
            ex<Tensor>(L"t", bra{L"a_1"}, ket{L"i_3"}, particle_symmetric) *
            ex<Tensor>(L"t", bra{L"a_2"}, ket{L"i_4"}, particle_symmetric) *
            ex<Tensor>(L"t", bra{L"a_3"}, ket{L"i_2"}, particle_symmetric) +
        ex<Tensor>(L"g", bra{L"i_3", L"i_4"}, ket{L"i_2", L"a_3"},
                   Symmetry::Symm) *
            ex<Tensor>(L"t", bra{L"a_2"}, ket{L"i_3"}, particle_symmetric) *
            ex<Tensor>(L"t", bra{L"a_1"}, ket{L"i_4"}, particle_symmetric) *
            ex<Tensor>(L"t", bra{L"a_3"}, ket{L"i_1"}, particle_symmetric);

    auto const ext_idxs = external_indices(input);
    auto bixs = ext_idxs | ranges::views::transform(
                               [](auto&& vec) { return get_bra_idx(vec); });
    auto kixs = ext_idxs | ranges::views::transform(
                               [](auto&& vec) { return get_ket_idx(vec); });
    auto result =
        ex<Tensor>(Tensor{reserved::symm_label(), bra(std::move(kixs)),
                          ket(std::move(bixs)), particle_symmetric}) *
        input;
    REQUIRE_THAT(
        result,
        EquivalentTo(
            "2 Ŝ{i3,i4;a2,a1} g{i1,i2;i4,a3}:S t{a1;i1} t{a2;i2} t{a3;i3}"));
  }

  {  // 2 g * t1 * t1 * t2 + 2 g * t1 * t1 * t2
    auto input =
        ex<Constant>(2) *
            ex<Tensor>(L"g", bra{L"i_3", L"i_4"}, ket{L"a_3", L"a_4"},
                       Symmetry::Symm) *
            ex<Tensor>(L"t", bra{L"a_3"}, ket{L"i_3"}, particle_symmetric) *
            ex<Tensor>(L"t", bra{L"a_2"}, ket{L"i_4"}, particle_symmetric) *
            ex<Tensor>(L"t", bra{L"a_1", L"a_4"}, ket{L"i_1", L"i_2"},
                       particle_symmetric) +
        ex<Constant>(2) *
            ex<Tensor>(L"g", bra{L"i_3", L"i_4"}, ket{L"a_3", L"a_4"},
                       Symmetry::Symm) *
            ex<Tensor>(L"t", bra{L"a_3"}, ket{L"i_3"}, particle_symmetric) *
            ex<Tensor>(L"t", bra{L"a_1"}, ket{L"i_4"}, particle_symmetric) *
            ex<Tensor>(L"t", bra{L"a_2", L"a_4"}, ket{L"i_2", L"i_1"},
                       particle_symmetric);

    auto const ext_idxs = external_indices(input);
    auto bixs = ext_idxs | ranges::views::transform(
                               [](auto&& vec) { return get_bra_idx(vec); });
    auto kixs = ext_idxs | ranges::views::transform(
                               [](auto&& vec) { return get_ket_idx(vec); });
    auto result =
        ex<Tensor>(Tensor{reserved::symm_label(), bra(std::move(kixs)),
                          ket(std::move(bixs)), particle_symmetric}) *
        input;
    simplify(result);
    REQUIRE(result->is<Sum>() == false);
    REQUIRE_THAT(result,
                 EquivalentTo("4 Ŝ{i1,i2;a1,a2} g{i3,i4;a3,a4}:S "
                              "t{a_1;i_3} * t{a_3;i_4} * t{a_2,a_4;i_1,i_2}"));
  }
}

SECTION("Partial symmetrizer") {
  auto ctx = get_default_context();
  ctx.set(mbpt::make_mr_spaces());
  auto resetter = set_scoped_default_context(ctx);

  auto expr = deserialize<ResultExpr>(
      L"R{a1,a2;u1,i1}:A = 2 " + reserved::antisymm_label() +
      L"{;a1,a2} Y{u2;u1}:A g{a1;a3}:A t{a2,a3;u2,i1}:A");
  auto equivalent = deserialize<ResultExpr>(
      "R{a1,a2;u1,i1}:A = Y{u2;u1}:A g{a1;a3}:A t{a2,a3;u2,i1}:A - Y{u2;u1}:A "
      "g{a2;a3}:A t{a1,a3;u2,i1}:A");

  REQUIRE(expand_A_op(expr.expression()) == equivalent.expression());

  SECTION("closed_shell") {
    for (bool full_expansion : {false, true}) {
      CAPTURE(full_expansion);
      auto res_expr = closed_shell_spintrace(expr, full_expansion);
      auto res_equiv = closed_shell_spintrace(equivalent, full_expansion);

      REQUIRE(res_expr.size() == 1);
      REQUIRE(res_equiv.size() == 1);
      REQUIRE_THAT(res_expr.front(), EquivalentTo(res_equiv.front()));
    }
  }
  SECTION("rigorous") {
    auto res_expr = spintrace(expr);
    auto res_equiv = spintrace(equivalent);

    REQUIRE(res_expr.size() == 1);
    REQUIRE(res_equiv.size() == 1);
    REQUIRE_THAT(res_expr.front(), EquivalentTo(res_equiv.front()));
  }
  SECTION("consent") {
    for (bool full_expansion : {false, true}) {
      CAPTURE(full_expansion);
      auto res_expr = closed_shell_spintrace(expr, full_expansion);
      auto res_equiv = closed_shell_spintrace(equivalent, full_expansion);
      auto res_expr_rig = spintrace(expr);
      auto res_equiv_rig = spintrace(equivalent);

      REQUIRE(res_expr.size() == 1);
      REQUIRE(res_equiv.size() == 1);
      REQUIRE(res_expr_rig.size() == 1);
      REQUIRE(res_equiv_rig.size() == 1);

      REQUIRE_THAT(res_expr.front(), EquivalentTo(res_expr_rig.front()));
      REQUIRE_THAT(res_equiv.front(), EquivalentTo(res_equiv_rig.front()));
    }
  }
}

SECTION("Swap bra kets") {
  // Constant
  {
    auto input = ex<Constant>(rational{1, 2});
    auto result = swap_bra_ket(input);
    REQUIRE_THAT(result, EquivalentTo("1/2"));
  }

  // Tensor
  {
    auto input = ex<Tensor>(L"g", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"},
                            particle_symmetric);
    auto result = swap_bra_ket(input);
    REQUIRE_THAT(result, EquivalentTo("g{a1,a2;i1,i2}"));
  }

  // Tensor with aux indices
  {
    auto input = ex<Tensor>(L"B", bra{L"i_1"}, ket{L"a_1"}, aux{L"x_1"},
                            particle_symmetric);
    auto result = swap_bra_ket(input);
    REQUIRE_THAT(result, EquivalentTo("B{a1;i1;x1}"));
  }

  // Product
  {
    auto input = ex<Tensor>(L"g", bra{L"a_5", L"a_6"}, ket{L"i_5", L"i_6"},
                            particle_symmetric) *
                 ex<Tensor>(L"t", bra{L"i_2"}, ket{L"a_6"}, particle_symmetric);
    auto result = swap_bra_ket(input);
    REQUIRE_THAT(result, EquivalentTo("g{i5,i6;a5,a6} t{a6;i2}"));
  }

  // Sum
  {
    auto input =
        ex<Tensor>(L"f", bra{L"i_1"}, ket{L"i_5"}, particle_symmetric) +
        ex<Tensor>(L"g", bra{L"a_5", L"a_6"}, ket{L"i_5", L"i_6"},
                   particle_symmetric) *
            ex<Tensor>(L"t", bra{L"i_2"}, ket{L"a_6"}, particle_symmetric);
    auto result = swap_bra_ket(input);
    // TODO: This should be EquivalentTo but canonicalization currently doesn't
    // permit expressions that break co/contra variance of index contractions.
    REQUIRE_THAT(result, SimplifiesTo("f{i5;i1} + g{i5,i6;a5,a6} t{a6;i2}"));
  }
}

SECTION("Closed-shell spintrace CCD") {
  // Energy expression
  {
    {  // standard = v1 , expression can be parsed directly without requiring
       // cast to Sum
      const auto input =
          deserialize(L"1/4 g{i_1,i_2;a_1,a_2} t{a_1,a_2;i_1,i_2}",
                      {.def_perm_symm = Symmetry::Antisymm});
      auto result = closed_shell_CC_spintrace_v1(input);
      REQUIRE_THAT(result,
                   EquivalentTo(L"- g{i_1,i_2;a_1,a_2} t{a_1,a_2;i_2,i_1} + "
                                L"2 g{i_1,i_2;a_1,a_2} t{a_1,a_2;i_1,i_2}"));
    }
    {  // compact = v2
      const auto input = ex<Sum>(
          ExprPtrList{deserialize(L"1/4 g{i_1,i_2;a_1,a_2} t{a_1,a_2;i_1,i_2}",
                                  {.def_perm_symm = Symmetry::Antisymm})});

      auto result = closed_shell_CC_spintrace_v2(input);
      REQUIRE_THAT(result,
                   EquivalentTo(L"- g{i_1,i_2;a_1,a_2} t{a_1,a_2;i_2,i_1} + "
                                L"2 g{i_1,i_2;a_1,a_2} t{a_1,a_2;i_1,i_2}"));
    }
    {  // compact = v2, two summands, both tracers
      for (bool naive : {false, true}) {
        const auto input = ex<Sum>(ExprPtrList{
            deserialize(L"3/4 g{i_1,i_2;a_1,a_2} t{a_1,a_2;i_1,i_2}",
                        {.def_perm_symm = Symmetry::Antisymm}),
            deserialize(L"-1/2 g{i_1,i_2;a_1,a_2} t{a_1,a_2;i_1,i_2}",
                        {.def_perm_symm = Symmetry::Antisymm})});

        auto result =
            closed_shell_CC_spintrace_v2(input, {.naive_spintrace = naive});
        REQUIRE_THAT(result,
                     EquivalentTo(L"- g{i_1,i_2;a_1,a_2} t{a_1,a_2;i_2,i_1} + "
                                  L"2 g{i_1,i_2;a_1,a_2} t{a_1,a_2;i_1,i_2}"));
      }
    }
    {  // CSV (aka PNO) for regular cs
      const auto pno_ccd_energy_so = deserialize(
          L"1/4 g{a1<i1,i2>, a2<i1,i2>;i1, i2}:A-C t{i1,i2;a1<i1,i2>, "
          L"a2<i1,i2>}:A");

      // why???
      const auto pno_ccd_energy_so_as_sum =
          ex<Sum>(ExprPtrList{pno_ccd_energy_so});
      auto pno_ccd_energy_sf =
          closed_shell_CC_spintrace_v1(pno_ccd_energy_so_as_sum);
      REQUIRE_THAT(pno_ccd_energy_sf,
                   EquivalentTo("2 g{a1<i1,i2>,a2<i1,i2>;i1,i2}:N-C "
                                "t{i1,i2;a1<i1,i2>,a2<i1,i2>}:N-N - "
                                "g{a1<i1,i2>,a2<i1,i2>;i1,i2}:N-C "
                                "t{i1,i2;a2<i1,i2>,a1<i1,i2>}:N-N"));
    }
    {  // CSV (aka PNO) for more compact equations
      const auto pno_ccd_energy_so = deserialize(
          L"1/4 g{a1<i1,i2>, a2<i1,i2>;i1, i2}:A-C t{i1,i2;a1<i1,i2>, "
          L"a2<i1,i2>}:A");

      // why???
      const auto pno_ccd_energy_so_as_sum =
          ex<Sum>(ExprPtrList{pno_ccd_energy_so});
      auto pno_ccd_energy_sf =
          closed_shell_CC_spintrace_v2(pno_ccd_energy_so_as_sum);
      REQUIRE_THAT(pno_ccd_energy_sf,
                   EquivalentTo("2 g{a1<i1,i2>,a2<i1,i2>;i1,i2}:N-C "
                                "t{i1,i2;a1<i1,i2>,a2<i1,i2>}:N-N - "
                                "g{a1<i1,i2>,a2<i1,i2>;i1,i2}:N-C "
                                "t{i1,i2;a2<i1,i2>,a1<i1,i2>}:N-N"));
    }
  }
}

SECTION("Closed-shell spintrace CCSD") {
  // These terms from CCSD R1 equations
  {
    // A * f
    const auto input =
        ex<Tensor>(antisymm_label(), bra{L"i_1"}, ket{L"a_1"}) *
        ex<Tensor>(L"f", bra{L"a_1"}, ket{L"i_1"}, particle_symmetric);
    auto result = ex<Constant>(rational{1, 2}) *
                  spintrace(input, IdxGroupList{{L"i_1", L"a_1"}});
    expand(result);
    rapid_simplify(result);
    canonicalize(result);
    REQUIRE_THAT(result, EquivalentTo("f{a1;i1}"));
  }

  {
    // - A * f * t1
    const auto input =
        ex<Constant>(-1) *
        ex<Tensor>(antisymm_label(), bra{L"i_1"}, ket{L"a_1"}) *
        ex<Tensor>(L"f", bra{L"i_2"}, ket{L"i_1"}, particle_symmetric) *
        ex<Tensor>(L"t", bra{L"a_1"}, ket{L"i_2"}, particle_symmetric);
    auto result = ex<Constant>(rational{1, 2}) *
                  spintrace(input, IdxGroupList{{L"i_1", L"a_1"}});
    expand(result);
    REQUIRE_THAT(result, EquivalentTo("- f{i2;i1} t{a1;i2}"));
  }

  {
    // A * f * t1
    const auto input =
        ex<Tensor>(antisymm_label(), bra{L"i_1"}, ket{L"a_1"}) *
        ex<Tensor>(L"f", bra{L"a_1"}, ket{L"a_2"}, particle_symmetric) *
        ex<Tensor>(L"t", bra{L"a_2"}, ket{L"i_1"}, particle_symmetric);
    auto result = ex<Constant>(rational{1, 2}) *
                  spintrace(input, IdxGroupList{{L"i_1", L"a_1"}});
    expand(result);
    REQUIRE_THAT(result, EquivalentTo("f{a1;a2} t{a2;i1}"));
  }

  {
    // -1/2 * A * g * t2
    const auto input = ex<Constant>(rational{-1, 2}) *
                       ex<Tensor>(antisymm_label(), bra{L"i_1"}, ket{L"a_1"}) *
                       ex<Tensor>(L"g", bra{L"i_2", L"i_3"},
                                  ket{L"i_1", L"a_2"}, Symmetry::Antisymm) *
                       ex<Tensor>(L"t", bra{L"a_1", L"a_2"},
                                  ket{L"i_2", L"i_3"}, Symmetry::Antisymm);
    auto result = ex<Constant>(rational{1, 2}) *
                  spintrace(input, IdxGroupList{{L"i_1", L"a_1"}});
    expand(result);
    REQUIRE_THAT(
        result,
        EquivalentTo(
            "g{i2,i3;i1,a2} t{a1,a2;i3,i2} - 2 g{i2,i3;a2,i1} t{a1,a2;i3,i2}"));
  }

  {
    // -1/2 * A * g * t2
    const auto input = ex<Constant>(rational{-1, 2}) *
                       ex<Tensor>(antisymm_label(), bra{L"i_1"}, ket{L"a_1"}) *
                       ex<Tensor>(L"g", bra{L"i_2", L"a_1"},
                                  ket{L"a_2", L"a_3"}, Symmetry::Antisymm) *
                       ex<Tensor>(L"t", bra{L"a_2", L"a_3"},
                                  ket{L"i_1", L"i_2"}, Symmetry::Antisymm);
    auto result = ex<Constant>(rational{1, 2}) *
                  spintrace(input, IdxGroupList{{L"i_1", L"a_1"}});
    expand(result);

    REQUIRE_THAT(result, EquivalentTo("- g{a1,i2;a3,a2} t{a2,a3;i1,i2} + 2 "
                                      "g{a1,i2;a3,a2} t{a2,a3;i2,i1}"));
  }

  {
    // A * f * t2
    const auto input =
        ex<Tensor>(antisymm_label(), bra{L"i_1"}, ket{L"a_1"}) *
        ex<Tensor>(L"f", bra{L"i_2"}, ket{L"a_2"}, Symmetry::Antisymm) *
        ex<Tensor>(L"t", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"},
                   Symmetry::Antisymm);
    auto result = ex<Constant>(rational{1, 2}) *
                  spintrace(input, IdxGroupList{{L"i_1", L"a_1"}});
    expand(result);
    REQUIRE_THAT(
        result,
        EquivalentTo("-f{i2;a2} t{a1,a2;i2,i1} + 2 f{i2;a2} t{a1,a2;i1,i2}"));
  }

  {
    // A * g * t1 * t1
    const auto input =
        ex<Tensor>(antisymm_label(), bra{L"i_1"}, ket{L"a_1"}) *
        ex<Tensor>(L"g", bra{L"i_2", L"a_1"}, ket{L"a_2", L"a_3"},
                   Symmetry::Antisymm) *
        ex<Tensor>(L"t", bra{L"a_2"}, ket{L"i_2"}, particle_symmetric) *
        ex<Tensor>(L"t", bra{L"a_3"}, ket{L"i_1"}, particle_symmetric);
    auto result = ex<Constant>(rational{1, 2}) *
                  spintrace(input, IdxGroupList{{L"i_1", L"a_1"}});
    expand(result);
    REQUIRE_THAT(result, EquivalentTo("2 g{a1,i2;a3,a2} t{a2;i2} t{a3;i1} - "
                                      "g{a1,i2;a3,a2} t{a2;i1} t{a3;i2}"));
  }

  {
    // A * g * t2 * t2
    const auto input =
        ex<Tensor>(antisymm_label(), bra{L"i_1"}, ket{L"a_1"}) *
        ex<Tensor>(L"g", bra{L"i_2", L"i_3"}, ket{L"i_1", L"a_2"},
                   Symmetry::Antisymm) *
        ex<Tensor>(L"t", bra{L"a_2"}, ket{L"i_2"}, particle_symmetric) *
        ex<Tensor>(L"t", bra{L"a_1"}, ket{L"i_3"}, particle_symmetric);
    auto result = ex<Constant>(rational{1, 2}) *
                  spintrace(input, IdxGroupList{{L"i_1", L"a_1"}});
    expand(result);
    REQUIRE_THAT(result, EquivalentTo("g{i2,i3;i1,a2} t{a1;i3} t{a2;i2} - 2 "
                                      "g{i2,i3;a2,i1} t{a1;i3} t{a2;i2}"));
  }

  {
    // A * f * t1 * t1
    const auto input =
        ex<Constant>(-1) *
        ex<Tensor>(antisymm_label(), bra{L"i_1"}, ket{L"a_1"}) *
        ex<Tensor>(L"f", bra{L"i_2"}, ket{L"a_2"}, particle_symmetric) *
        ex<Tensor>(L"t", bra{L"a_2"}, ket{L"i_1"}, particle_symmetric) *
        ex<Tensor>(L"t", bra{L"a_1"}, ket{L"i_2"}, particle_symmetric);
    auto result = ex<Constant>(rational{1, 2}) *
                  spintrace(input, IdxGroupList{{L"i_1", L"a_1"}});
    expand(result);
    REQUIRE_THAT(result, EquivalentTo("-f{i2;a2} t{a1;i2} t{a2;i1}"));
  }

  {
    // -1/2 * A * g * t1 * t2
    const auto input =
        ex<Constant>(rational{-1, 2}) *
        ex<Tensor>(antisymm_label(), bra{L"i_1"}, ket{L"a_1"}) *
        ex<Tensor>(L"g", bra{L"i_2", L"i_3"}, ket{L"a_2", L"a_3"},
                   Symmetry::Antisymm) *
        ex<Tensor>(L"t", bra{L"a_1"}, ket{L"i_2"}, particle_symmetric) *
        ex<Tensor>(L"t", bra{L"a_2", L"a_3"}, ket{L"i_1", L"i_3"},
                   Symmetry::Antisymm);
    auto result = ex<Constant>(rational{1, 2}) *
                  spintrace(input, IdxGroupList{{L"i_1", L"a_1"}});
    expand(result);
    REQUIRE_THAT(result,
                 EquivalentTo("g{i2,i3;a2,a3} t{a1;i3} t{a2,a3;i1,i2} - 2 "
                              "g{i2,i3;a2,a3} t{a1;i3} t{a2,a3;i2,i1}"));
  }

  {
    // -1/2 * A * g * t1 * t2
    const auto input =
        ex<Constant>(rational{-1, 2}) *
        ex<Tensor>(antisymm_label(), bra{L"i_1"}, ket{L"a_1"}) *
        ex<Tensor>(L"g", bra{L"i_2", L"i_3"}, ket{L"a_2", L"a_3"},
                   Symmetry::Antisymm) *
        ex<Tensor>(L"t", bra{L"a_2"}, ket{L"i_1"}, particle_symmetric) *
        ex<Tensor>(L"t", bra{L"a_1", L"a_3"}, ket{L"i_2", L"i_3"},
                   Symmetry::Antisymm);
    auto result = ex<Constant>(rational{1, 2}) *
                  spintrace(input, IdxGroupList{{L"i_1", L"a_1"}});
    expand(result);
    REQUIRE_THAT(result,
                 EquivalentTo("g{i2,i3;a2,a3} t{a2;i1} t{a1,a3;i3,i2} - 2 "
                              "g{i2,i3;a2,a3} t{a3;i1} t{a1,a2;i3,i2}"));
  }

  {
    // A * g * t1 * t2
    const auto input =
        ex<Constant>(1) *
        ex<Tensor>(antisymm_label(), bra{L"i_1"}, ket{L"a_1"}) *
        ex<Tensor>(L"g", bra{L"i_2", L"i_3"}, ket{L"a_2", L"a_3"},
                   Symmetry::Antisymm) *
        ex<Tensor>(L"t", bra{L"a_2"}, ket{L"i_2"}, particle_symmetric) *
        ex<Tensor>(L"t", bra{L"a_1", L"a_3"}, ket{L"i_1", L"i_3"},
                   Symmetry::Antisymm);
    auto result = ex<Constant>(rational{1, 2}) *
                  spintrace(input, IdxGroupList{{L"i_1", L"a_1"}});
    expand(result);
    REQUIRE_THAT(result,
                 EquivalentTo("-2 g{i2,i3;a2,a3} t{a3;i2} t{a1,a2;i1,i3} + 4 "
                              "g{i2,i3;a2,a3} t{a2;i2} t{a1,a3;i1,i3} + "
                              "g{i2,i3;a2,a3} t{a3;i2} t{a1,a2;i3,i1} - 2 "
                              "g{i2,i3;a2,a3} t{a2;i2} t{a1,a3;i3,i1}"));
  }

  {
    // - A * g * t1 * t1 * t1
    auto input =
        ex<Constant>(-1) *
        ex<Tensor>(L"g", bra{L"i_2", L"i_3"}, ket{L"a_2", L"a_3"},
                   Symmetry::Antisymm) *
        ex<Tensor>(L"t", bra{L"a_2"}, ket{L"i_2"}, particle_symmetric) *
        ex<Tensor>(L"t", bra{L"a_3"}, ket{L"i_1"}, particle_symmetric) *
        ex<Tensor>(L"t", bra{L"a_1"}, ket{L"i_3"}, particle_symmetric);
    auto result = ex<Constant>(rational{1, 2}) *
                  spintrace(input, IdxGroupList{{L"i_1", L"a_1"}});
    expand(result);
    REQUIRE_THAT(result,
                 EquivalentTo("-2 g{i2,i3;a2,a3} t{a1;i3} t{a2;i2} t{a3;i1} + "
                              "g{i2,i3;a2,a3} t{a1;i3} t{a2;i1} t{a3;i2}"));
  }
}  // CCSD R1

SECTION("Closed-shell CC spintrace for variable, constant, product") {
  {  // test variable * tensors
    auto expr1 = sequant::deserialize(L"-ω Â{i1,i2;a1,a2} t{a1,a2;i1,i2}",
                                      {.def_perm_symm = Symmetry::Antisymm});

    auto result_v1 = mbpt::closed_shell_CC_spintrace_v1(expr1);
    REQUIRE_THAT(result_v1, EquivalentTo(L"-ω Ŝ{i1,i2;a1,a2} t{a1,a2;i1,i2}"));

    auto result_v2 = mbpt::closed_shell_CC_spintrace_v2(expr1);
    REQUIRE_THAT(result_v2, EquivalentTo(L"-ω Ŝ{i1,i2;a1,a2} t{a1,a2;i1,i2}"));
  }
  {  // test a single variable
    auto expr1 = sequant::deserialize(L"ω");

    auto result_v1 = mbpt::closed_shell_CC_spintrace_v1(expr1);
    REQUIRE_THAT(result_v1, EquivalentTo(L"ω"));

    auto result_v2 = mbpt::closed_shell_CC_spintrace_v2(expr1);
    REQUIRE_THAT(result_v2, EquivalentTo(L"ω"));
  }
  {  // test a single constant
    auto expr1 = sequant::deserialize(L"1/4");

    auto result_v1 = mbpt::closed_shell_CC_spintrace_v1(expr1);
    REQUIRE_THAT(result_v1, EquivalentTo(L"1/4"));

    auto result_v2 = mbpt::closed_shell_CC_spintrace_v2(expr1);
    REQUIRE_THAT(result_v2, EquivalentTo(L"1/4"));
  }
  {  // test a product of tensors
    const auto input = deserialize(L"1/4 g{i_1,i_2;a_1,a_2} t{a_1,a_2;i_1,i_2}",
                                   {.def_perm_symm = Symmetry::Antisymm});

    auto result_v1 = closed_shell_CC_spintrace_v1(input);
    REQUIRE_THAT(result_v1,
                 EquivalentTo(L"- g{i_1,i_2;a_1,a_2} t{a_1,a_2;i_2,i_1} + "
                              L"2 g{i_1,i_2;a_1,a_2} t{a_1,a_2;i_1,i_2}"));

    auto result_v2 = closed_shell_CC_spintrace_v2(input);
    REQUIRE_THAT(result_v2,
                 EquivalentTo(L"- g{i_1,i_2;a_1,a_2} t{a_1,a_2;i_2,i_1} + "
                              L"2 g{i_1,i_2;a_1,a_2} t{a_1,a_2;i_1,i_2}"));
  }
}

SECTION("Closed-shell spintrace CCSDT terms") {
  SECTION("A3-f-t3 partial") {
    auto input = ex<Constant>(3) *
                 ex<Tensor>(antisymm_label(), bra{L"i_1", L"i_2", L"i_3"},
                            ket{L"a_1", L"a_2", L"a_3"}, Symmetry::Antisymm) *
                 ex<Tensor>(L"t", bra{L"a_1", L"a_2", L"a_3"},
                            ket{L"i_2", L"i_3", L"i_4"}, Symmetry::Antisymm) *
                 ex<Tensor>(L"f", bra{L"i_4"}, ket{L"i_1"}, particle_symmetric);

    auto result = expand_A_op(input);
    REQUIRE(result->size() == 36);
    result = closed_shell_spintrace(
        input,
        IdxGroupList{{L"i_1", L"a_1"}, {L"i_2", L"a_2"}, {L"i_3", L"a_3"}});
    REQUIRE(result->size() == 4);

    REQUIRE_THAT(
        result,
        EquivalentTo("24 Ŝ{i_1,i_2,i_3;a_1,a_2,a_3} * f{i_4;i_3}:N-N-S * "
                     "t{a_1,a_2,a_3;i_1,i_2,i_4}:N-N-S - 12"
                     " Ŝ{i_1,i_2,i_3;a_1,a_2,a_3} * f{i_4;i_3}:N-N-S * "
                     "t{a_1,a_2,a_3;i_2,i_1,i_4}:N-N-S + 12"
                     " Ŝ{i_1,i_2,i_3;a_1,a_2,a_3} * f{i_4;i_1}:N-N-S * "
                     "t{a_1,a_2,a_3;i_2,i_3,i_4}:N-N-S - 24"
                     " Ŝ{i_1,i_2,i_3;a_1,a_2,a_3} * f{i_4;i_2}:N-N-S * "
                     "t{a_1,a_2,a_3;i_1,i_3,i_4}:N-N-S "));
  }

  SECTION("A3-g-t3-full") {
    auto input = ex<Constant>(rational{3, 2}) *
                 ex<Tensor>(antisymm_label(), bra{L"i_1", L"i_2", L"i_3"},
                            ket{L"a_1", L"a_2", L"a_3"}, Symmetry::Antisymm) *
                 ex<Tensor>(L"g", bra{L"a_1", L"a_2"}, ket{L"a_4", L"a_5"},
                            Symmetry::Antisymm) *
                 ex<Tensor>(L"t", bra{L"a_3", L"a_4", L"a_5"},
                            ket{L"i_1", L"i_2", L"i_3"}, Symmetry::Antisymm);

    auto result_1 = expand_A_op(input);
    REQUIRE(result_1->size() == 36);
    result_1 = expand_antisymm(result_1);
    result_1 = closed_shell_spintrace(
        input,
        IdxGroupList{{L"i_1", L"a_1"}, {L"i_2", L"a_2"}, {L"i_3", L"a_3"}},
        true);
    simplify(result_1);
    REQUIRE(result_1->size() == 18);  // 18 raw terms
    REQUIRE_THAT(
        result_1,
        EquivalentTo(
            "  8 g{a_1,a_2;a_4,a_5}:N-N-S * t{a_3,a_4,a_5;i_3,i_1,i_2}:N-N-S + "
            "2"
            "g{a_1,a_2;a_4,a_5}:N-N-S * t{a_3,a_4,a_5;i_2,i_3,i_1}:N-N-S - 4"
            "g{a_1,a_3;a_4,a_5}:N-N-S * t{a_2,a_4,a_5;i_3,i_1,i_2}:N-N-S - 4"
            "g{a_2,a_3;a_4,a_5}:N-N-S * t{a_1,a_4,a_5;i_1,i_3,i_2}:N-N-S - 4 "
            "g{a_1,a_2;a_4,a_5}:N-N-S * t{a_3,a_4,a_5;i_2,i_1,i_3}:N-N-S - 4 "
            "g{a_2,a_3;a_4,a_5}:N-N-S * t{a_1,a_4,a_5;i_2,i_1,i_3}:N-N-S + 2 "
            "g{a_2,a_3;a_4,a_5}:N-N-S * t{a_1,a_4,a_5;i_3,i_1,i_2}:N-N-S - 4"
            "g{a_1,a_2;a_4,a_5}:N-N-S * t{a_3,a_4,a_5;i_3,i_2,i_1}:N-N-S + 2 "
            "g{a_2,a_3;a_4,a_5}:N-N-S * t{a_1,a_4,a_5;i_2,i_3,i_1}:N-N-S - 4 "
            "g{a_1,a_2;a_4,a_5}:N-N-S * t{a_3,a_4,a_5;i_1,i_3,i_2}:N-N-S - 4 "
            "g{a_1,a_3;a_4,a_5}:N-N-S * t{a_2,a_4,a_5;i_1,i_2,i_3}:N-N-S + 8 "
            "g{a_2,a_3;a_4,a_5}:N-N-S * t{a_1,a_4,a_5;i_1,i_2,i_3}:N-N-S + 8 "
            "g{a_1,a_3;a_4,a_5}:N-N-S * t{a_2,a_4,a_5;i_2,i_1,i_3}:N-N-S + 2 "
            "g{a_1,a_3;a_4,a_5}:N-N-S * t{a_2,a_4,a_5;i_3,i_2,i_1}:N-N-S - 4 "
            "g{a_1,a_3;a_4,a_5}:N-N-S * t{a_2,a_4,a_5;i_2,i_3,i_1}:N-N-S - 4 "
            "g{a_2,a_3;a_4,a_5}:N-N-S * t{a_1,a_4,a_5;i_3,i_2,i_1}:N-N-S + 2 "
            "g{a_1,a_2;a_4,a_5}:N-N-S * t{a_3,a_4,a_5;i_1,i_2,i_3}:N-N-S + 2"
            "g{a_1,a_3;a_4,a_5}:N-N-S * t{a_2,a_4,a_5;i_1,i_3,i_2}:N-N-S"));

    // the new efficient method, does spintracing with partial expansion, then
    // expanding by S_map (this method is used in
    // closed_shell_CC_spintrace_v2)
    auto result_2 = closed_shell_spintrace(
        input,
        IdxGroupList{{L"i_1", L"a_1"}, {L"i_2", L"a_2"}, {L"i_3", L"a_3"}});
    simplify(result_2);
    result_2 = S_maps(result_2);
    simplify(result_2);

    REQUIRE(result_2->size() == 18);  // 18 raw terms
    REQUIRE_THAT(
        result_2,
        EquivalentTo(
            "8 g{a_1,a_2;a_4,a_5}:N-N-S * t{a_3,a_4,a_5;i_3,i_1,i_2}:N-N-S + 2"
            "g{a_1,a_2;a_4,a_5}:N-N-S * t{a_3,a_4,a_5;i_2,i_3,i_1}:N-N-S - 4 "
            "g{a_1,a_3;a_4,a_5}:N-N-S * t{a_2,a_4,a_5;i_3,i_1,i_2}:N-N-S - 4 "
            "g{a_2,a_3;a_4,a_5}:N-N-S * t{a_1,a_4,a_5;i_1,i_3,i_2}:N-N-S - 4 "
            "g{a_1,a_2;a_4,a_5}:N-N-S * t{a_3,a_4,a_5;i_2,i_1,i_3}:N-N-S - 4"
            "g{a_2,a_3;a_4,a_5}:N-N-S * t{a_1,a_4,a_5;i_2,i_1,i_3}:N-N-S+ 2 "
            "g{a_2,a_3;a_4,a_5}:N-N-S * t{a_1,a_4,a_5;i_3,i_1,i_2}:N-N-S - 4 "
            "g{a_1,a_2;a_4,a_5}:N-N-S * t{a_3,a_4,a_5;i_3,i_2,i_1}:N-N-S + 2 "
            "g{a_2,a_3;a_4,a_5}:N-N-S * t{a_1,a_4,a_5;i_2,i_3,i_1}:N-N-S - 4"
            "g{a_1,a_2;a_4,a_5}:N-N-S * t{a_3,a_4,a_5;i_1,i_3,i_2}:N-N-S - 4"
            "g{a_1,a_3;a_4,a_5}:N-N-S * t{a_2,a_4,a_5;i_1,i_2,i_3}:N-N-S + 8 "
            "g{a_2,a_3;a_4,a_5}:N-N-S * t{a_1,a_4,a_5;i_1,i_2,i_3}:N-N-S + 8 "
            "g{a_1,a_3;a_4,a_5}:N-N-S * t{a_2,a_4,a_5;i_2,i_1,i_3}:N-N-S + 2 "
            "g{a_1,a_3;a_4,a_5}:N-N-S * t{a_2,a_4,a_5;i_3,i_2,i_1}:N-N-S - 4 "
            "g{a_1,a_3;a_4,a_5}:N-N-S * t{a_2,a_4,a_5;i_2,i_3,i_1}:N-N-S - 4 "
            "g{a_2,a_3;a_4,a_5}:N-N-S * t{a_1,a_4,a_5;i_3,i_2,i_1}:N-N-S + 2 "
            "g{a_1,a_2;a_4,a_5}:N-N-S * t{a_3,a_4,a_5;i_1,i_2,i_3}:N-N-S + 2 "
            "g{a_1,a_3;a_4,a_5}:N-N-S * t{a_2,a_4,a_5;i_1,i_3,i_2}:N-N-S"));
  }

  SECTION("the most expensive terms in CCSDT in v2") {  // results in 1 term
    const auto input = ex<Sum>(ExprPtrList{
        deserialize(L" 3/2 Â{i_1,i_2,i_3;a_1,a_2,a_3} * "
                    L"g{a_1,a_2;a_4,a_5} * t{a_3,a_4,a_5;i_1,i_2,i_3}",
                    {.def_perm_symm = Symmetry::Antisymm})});

    auto result = closed_shell_CC_spintrace_v2(input);
    REQUIRE_THAT(
        result,
        EquivalentTo(
            L"3 Ŝ{i_1,i_2,i_3;a_1,a_2,a_3} * "
            "g{a_1,a_2;a_4,a_5}:N-N-S * t{a_3,a_4,a_5;i_3,i_1,i_2}:N-N-S"));
  }

  SECTION("most expensive CCSDT term in v1") {  // results in 4 terms
    const auto input = ex<Sum>(ExprPtrList{
        deserialize(L"3/2 Â{i_1,i_2,i_3;a_1,a_2,a_3} * g{a_1,a_2;a_4,a_5} * "
                    "t{a_3,a_4,a_5;i_1,i_2,i_3}",
                    {.def_perm_symm = Symmetry::Antisymm})});

    auto result = closed_shell_CC_spintrace_v1(input);
    REQUIRE(result->size() == 4);
    REQUIRE_THAT(
        result,
        EquivalentTo(
            L"-1 Ŝ{i_1,i_2,i_3;a_1,a_2,a_3} * "
            "g{a_1,a_2;a_4,a_5}:N-N-S * t{a_3,a_4,a_5;i_1,i_2,i_3}:N-N-S + "
            "5/2 Ŝ{i_1,i_2,i_3;a_1,a_2,a_3} * g{a_1,a_2;a_4,a_5}:N-N-S *"
            " t{a_3,a_4,a_5;i_3,i_1,i_2}:N-N-S -"
            " 1/2 Ŝ{i_1,i_2,i_3;a_1,a_2,a_3} * g{a_1,a_2;a_4,a_5}:N-N-S *"
            " t{a_3,a_4,a_5;i_3,i_2,i_1}:N-N-S -"
            " Ŝ{i_1,i_2,i_3;a_1,a_2,a_3} * g{a_1,a_2;a_4,a_5}:N-N-S *"
            " t{a_3,a_4,a_5;i_2,i_1,i_3}:N-N-S"));
  }

  SECTION("NNS projection of the v2 term rebuilds the v1 terms") {
    const auto input = ex<Sum>(ExprPtrList{
        deserialize(L"3/2 Â{i_1,i_2,i_3;a_1,a_2,a_3} * g{a_1,a_2;a_4,a_5} * "
                    "t{a_3,a_4,a_5;i_1,i_2,i_3}",
                    {.def_perm_symm = Symmetry::Antisymm})});
    const auto v1 = closed_shell_CC_spintrace_v1(input);
    const auto v2 = closed_shell_CC_spintrace_v2(input);

    // mirror biorthogonal_nns_project: R'(a;i) = sum_p w_p R(a;p(i)), with the
    // kets permuted and weighted exactly as in the numerical backends
    const container::svector<Index> kets{Index(L"i_1"), Index(L"i_2"),
                                         Index(L"i_3")};
    const auto& weights =
        mbpt::detail::nns_projection_weights<double>(kets.size());
    REQUIRE(weights.size() == 6);
    Sum projected;
    for (std::size_t p = 0; p < weights.size(); ++p) {
      const auto permuted =
          mbpt::detail::compute_permuted_indices({0, 1, 2}, p, kets.size());
      container::map<Index, Index> replacements;
      for (std::size_t k = 0; k < kets.size(); ++k)
        replacements.emplace(kets[k], kets[permuted[k]]);
      projected.append(
          transform_expr(v2, replacements, to_rational(weights[p])));
    }

    // the permuted symmetrizers are merged modulo the symmetrizer, as the
    // v2 pipeline does
    REQUIRE_THAT(S_maps(ex<Sum>(std::move(projected))),
                 EquivalentTo(S_maps(v1)));
  }

  SECTION("f * t3") {
    auto input = ex<Tensor>(L"f", bra{L"i_4"}, ket{L"i_1"}) *
                 ex<Tensor>(L"t", bra{L"a_1", L"a_2", L"a_3"},
                            ket{L"i_2", L"i_3", L"i_4"}, Symmetry::Antisymm);

    auto result = expand_A_op(input);
    REQUIRE(result->size() == 2);
    result = expand_antisymm(result);
    result = closed_shell_spintrace(
        input,
        IdxGroupList{{L"i_1", L"a_1"}, {L"i_2", L"a_2"}, {L"i_3", L"a_3"}});
    REQUIRE(result->size() == 6);
    simplify(result);
    REQUIRE(result->size() == 6);
  }

  SECTION("A * g * t3") {
    auto input = ex<Constant>(rational{-1, 4}) *
                 ex<Tensor>(antisymm_label(), bra{L"i_1", L"i_2", L"i_3"},
                            ket{L"a_1", L"a_2", L"a_3"}, Symmetry::Antisymm) *
                 ex<Tensor>(L"g", bra{L"i_4", L"a_1"}, ket{L"i_1", L"a_4"},
                            Symmetry::Antisymm) *
                 ex<Tensor>(L"t", bra{L"a_2", L"a_3", L"a_4"},
                            ket{L"i_2", L"i_3", L"i_4"}, Symmetry::Antisymm);
    auto result = expand_A_op(input);
    REQUIRE(result->size() == 36);
    result = expand_antisymm(result);
    result = closed_shell_spintrace(
        input,
        IdxGroupList{{L"i_1", L"a_1"}, {L"i_2", L"a_2"}, {L"i_3", L"a_3"}});
    REQUIRE(result->size() == 20);
  }

  SECTION("g * t3") {
    auto input = ex<Tensor>(L"g", bra{L"i_4", L"a_1"}, ket{L"i_1", L"a_4"},
                            Symmetry::Antisymm) *
                 ex<Tensor>(L"t", bra{L"a_2", L"a_3", L"a_4"},
                            ket{L"i_2", L"i_3", L"i_4"}, Symmetry::Antisymm);
    auto result = expand_A_op(input);
    REQUIRE(result->size() == 2);
    result = expand_antisymm(result);
    result = closed_shell_spintrace(
        input,
        IdxGroupList{{L"i_1", L"a_1"}, {L"i_2", L"a_2"}, {L"i_3", L"a_3"}});
    REQUIRE(result->size() == 12);
    simplify(result);
    REQUIRE(result->size() == 12);
  }
}

SECTION("Merge P operators") {
  auto P1 = Tensor(reserved::transposition_label(), bra{L"i_1", L"i_2"}, ket{},
                   Symmetry::Symm);
  auto P2 = Tensor(reserved::transposition_label(), bra{}, ket{L"a_1", L"a_2"},
                   Symmetry::Symm);
  auto P3 = Tensor(reserved::transposition_label(), bra{L"i_1", L"i_2"},
                   ket{L"a_1", L"a_2"}, Symmetry::Symm);
  auto P4 =
      Tensor(reserved::transposition_label(), bra{}, ket{}, Symmetry::Symm);
  auto P12 = merge_tensors(P1, P2);
  auto P34 = merge_tensors(P3, P4);
  REQUIRE_THAT(P12, EquivalentTo("P̂{i1,i2;a1,a2}:S"));
  REQUIRE_THAT(P34, EquivalentTo("P̂{i1,i2;a1,a2}:S"));
}

SECTION("Permutation operators") {
  auto A_12 = ex<Tensor>(antisymm_label(), bra{L"i_1", L"i_2"},
                         ket{L"a_1", L"a_2"}, Symmetry::Antisymm);
  auto A_23 = ex<Tensor>(antisymm_label(), bra{L"i_2", L"i_3"},
                         ket{L"a_2", L"a_3"}, Symmetry::Antisymm);
  auto A2 = ex<Tensor>(antisymm_label(), bra{L"i_1", L"i_2"},
                       ket{L"a_1", L"a_2"}, Symmetry::Antisymm);
  auto A3 = ex<Tensor>(antisymm_label(), bra{L"i_1", L"i_2", L"i_3"},
                       ket{L"a_1", L"a_2", L"a_3"}, Symmetry::Antisymm);
  auto A4 = ex<Tensor>(antisymm_label(), bra{L"i_1", L"i_2", L"i_3", L"i_4"},
                       ket{L"a_1", L"a_2", L"a_3", L"a_4"}, Symmetry::Antisymm);
  auto A5 = ex<Tensor>(
      antisymm_label(), bra{L"i_1", L"i_2", L"i_3", L"i_4", L"i_5"},
      ket{L"a_1", L"a_2", L"a_3", L"a_4", L"a_5"}, Symmetry::Antisymm);

  auto Avec2 = open_shell_A_op(A2->as<Tensor>());
  auto P3 = open_shell_P_op_vector(A3->as<Tensor>());
  auto Avec3 = open_shell_A_op(A3->as<Tensor>());
  REQUIRE(P3[0]->size() == 0);
  REQUIRE(P3[1]->size() == 9);
  REQUIRE(P3[2]->size() == 9);
  REQUIRE(P3[3]->size() == 0);

  auto P4 = open_shell_P_op_vector(A4->as<Tensor>());
  auto Avec4 = open_shell_A_op(A4->as<Tensor>());
  REQUIRE(P4[0]->size() == 0);
  REQUIRE(P4[1]->size() == 16);
  REQUIRE(P4[2]->size() == 36);
  REQUIRE(P4[3]->size() == 16);
  REQUIRE(P4[4]->size() == 0);

  auto P5 = open_shell_P_op_vector(A5->as<Tensor>());
  auto Avec5 = open_shell_A_op(A5->as<Tensor>());
  REQUIRE(P5[0]->size() == 0);
  REQUIRE(P5[1]->size() == 25);
  REQUIRE(P5[2]->size() == 100);
  REQUIRE(P5[3]->size() == 100);
  REQUIRE(P5[4]->size() == 25);
  REQUIRE(P5[5]->size() == 0);

  // each protoindex has a spin of its own
  const container::vector<Index> occs{L"i_1", L"i_2", L"i_3"};
  const auto A_pno = ex<Tensor>(
      antisymm_label(), bra{occs[0], occs[1], occs[2]},
      ket{Index(L"a_1", occs), Index(L"a_2", occs), Index(L"a_3", occs)},
      Symmetry::Antisymm);
  const auto Avec_pno = open_shell_A_op(A_pno->as<Tensor>());
  REQUIRE(Avec_pno.size() == 4);
  const auto& aab = Avec_pno[1]->as<Tensor>();
  REQUIRE(aab.bra().at(2).full_label() == std::wstring(L"i↓_3"));
  REQUIRE(aab.ket().at(0).full_label() ==
          std::wstring(L"a↑_1<i↑_1, i↑_2, i↓_3>"));
  REQUIRE(aab.ket().at(2).full_label() ==
          std::wstring(L"a↓_3<i↑_1, i↑_2, i↓_3>"));
}

SECTION("Relation in spin P operators") {
  auto input = ex<Tensor>(L"g", bra{L"i_4", L"a_1"}, ket{L"i_1", L"i_2"},
                          Symmetry::Antisymm) *
               ex<Tensor>(L"t", bra{L"a_2", L"a_3"}, ket{L"i_3", L"i_4"},
                          Symmetry::Antisymm);

  auto P13_b = ex<Tensor>(reserved::transposition_label(), bra{},
                          ket{L"a_1", L"a_3"}, Symmetry::Nonsymm);
  auto P13_k = ex<Tensor>(reserved::transposition_label(), bra{L"i_1", L"i_3"},
                          ket{}, Symmetry::Nonsymm);
  auto P12_b = ex<Tensor>(reserved::transposition_label(), bra{},
                          ket{L"a_1", L"a_2"}, Symmetry::Nonsymm);
  auto P12_k = ex<Tensor>(reserved::transposition_label(), bra{L"i_1", L"i_2"},
                          ket{}, Symmetry::Nonsymm);

  auto P23_b = ex<Tensor>(reserved::transposition_label(), bra{},
                          ket{L"a_2", L"a_3"}, Symmetry::Nonsymm);
  auto P23_k = ex<Tensor>(reserved::transposition_label(), bra{L"i_2", L"i_3"},
                          ket{}, Symmetry::Nonsymm);

  auto P4_1313 =
      ex<Tensor>(reserved::transposition_label(), bra{L"i_1", L"i_3"},
                 ket{L"a_1", L"a_3"}, Symmetry::Nonsymm);
  auto P4_1323 =
      ex<Tensor>(reserved::transposition_label(), bra{L"i_1", L"i_3"},
                 ket{L"a_2", L"a_3"}, Symmetry::Nonsymm);
  auto P4_2313 =
      ex<Tensor>(reserved::transposition_label(), bra{L"i_2", L"i_3"},
                 ket{L"a_1", L"a_3"}, Symmetry::Nonsymm);
  auto P4_2323 =
      ex<Tensor>(reserved::transposition_label(), bra{L"i_2", L"i_3"},
                 ket{L"a_2", L"a_3"}, Symmetry::Nonsymm);

  auto P4_1212 =
      ex<Tensor>(reserved::transposition_label(), bra{L"i_1", L"i_2"},
                 ket{L"a_1", L"a_2"}, Symmetry::Nonsymm);
  auto P4_1213 =
      ex<Tensor>(reserved::transposition_label(), bra{L"i_1", L"i_2"},
                 ket{L"a_1", L"a_3"}, Symmetry::Nonsymm);
  auto P4_1312 =
      ex<Tensor>(reserved::transposition_label(), bra{L"i_1", L"i_3"},
                 ket{L"a_1", L"a_2"}, Symmetry::Nonsymm);

  auto p_aab = (ex<Constant>(1) - P13_b - P23_b - P13_k - P23_k + P4_1313 +
                P4_1323 + P4_2313 + P4_2323) /
               9;

  auto p_abb = (ex<Constant>(1) - P13_b - P12_b - P13_k - P12_k + P4_1212 +
                P4_1213 + P4_1312 + P4_1313) /
               9;

  auto p6_input = p_aab * input;
  expand(p6_input);
  auto p6_result = expand_P_op(p6_input);
  simplify(p6_result);

  auto A_12 = ex<Tensor>(antisymm_label(), bra{L"i_1", L"i_2"},
                         ket{L"a_1", L"a_2"}, Symmetry::Antisymm);
  auto A_23 = ex<Tensor>(antisymm_label(), bra{L"i_2", L"i_3"},
                         ket{L"a_2", L"a_3"}, Symmetry::Antisymm);
  auto A3 = ex<Tensor>(antisymm_label(), bra{L"i_1", L"i_2", L"i_3"},
                       ket{L"a_1", L"a_2", L"a_3"}, Symmetry::Antisymm);

  p6_result = A_12 * p6_result;
  expand(p6_result);
  canonicalize(p6_result);
  p6_result = expand_A_op(p6_result);
  simplify(p6_result);

  auto p7_input = p_abb * input;
  expand(p7_input);
  auto p7_result = expand_P_op(p7_input);
  simplify(p7_result);

  p7_result = A_23 * p7_result;
  expand(p7_result);
  p7_result = expand_A_op(p7_result);
  simplify(p7_result);

  auto expanded_A = A3 * input;
  expanded_A = expand_A_op(expanded_A);
  simplify(expanded_A);
  REQUIRE(p6_result == p7_result);
  REQUIRE(p6_result == expanded_A);
}

SECTION("Expand P operator pair-wise") {
  auto P1 = Tensor(reserved::transposition_label(), bra{L"i_1", L"i_2"}, ket{});
  auto P2 = Tensor(reserved::transposition_label(),
                   bra{L"i_1", L"i_2", L"i_3", L"i_4"}, ket{});
  auto P3 = Tensor(reserved::transposition_label(), bra{}, ket{L"a_1", L"a_2"});
  auto P4 = Tensor(reserved::transposition_label(), bra{L"i_1", L"i_2"},
                   ket{L"a_1", L"a_2"});
  auto P5 = Tensor(reserved::transposition_label(),
                   bra{L"i_1", L"i_2", L"i_3", L"i_4"},
                   ket{L"a_1", L"a_2", L"a_3", L"a_4"});

  // g* t3
  auto input = ex<Tensor>(L"g", bra{L"i_4", L"a_1"}, ket{L"i_1", L"a_4"},
                          Symmetry::Antisymm) *
               ex<Tensor>(L"t", bra{L"a_2", L"a_3", L"a_4"},
                          ket{L"i_2", L"i_3", L"i_4"}, Symmetry::Antisymm);

  size_t n_p = 0;
  for (auto& P : {P1, P2, P3, P4, P5}) {
    auto term = ex<Tensor>(P) * input;
    expand(term);
    auto result = expand_P_op(term);
    switch (n_p) {
      case 0:
        REQUIRE_THAT(result,
                     EquivalentTo("g{i4,a1;i2,a4}:A t{a2,a3,a4;i1,i3,i4}:A"));
        break;
      case 1:
        REQUIRE_THAT(result,
                     EquivalentTo("g{i3,a1;i2,a4}:A t{a2,a3,a4;i1,i4,i3}:A"));
        break;
      case 2:
        REQUIRE_THAT(result,
                     EquivalentTo("g{i4,a2;i1,a4}:A t{a1,a3,a4;i2,i3,i4}:A"));
        break;
      case 3:
        REQUIRE_THAT(result,
                     EquivalentTo("g{i4,a2;i2,a4}:A t{a1,a3,a4;i1,i3,i4}:A"));
        break;
      case 4:
        REQUIRE_THAT(result,
                     EquivalentTo("g{i3,a2;i2,a3}:A t{a1,a4,a3;i1,i4,i3}:A"));
        break;
      default:
        break;
    }
    ++n_p;
  }

  auto input2 = ex<Tensor>(L"g", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"},
                           Symmetry::Antisymm);
  auto term = ex<Tensor>(P2) * input2;
  expand(term);
  auto result = expand_P_op(term);
  REQUIRE_THAT(result, EquivalentTo("-g{a1,a2;i1,i2}:A"));
}

SECTION("Open-shell spin-tracing") {
  const auto i1A = Index(L"i↑_1");
  const auto i2A = Index(L"i↑_2");
  const auto i3A = Index(L"i↑_3");
  const auto i4A = Index(L"i↑_4");
  const auto i5A = Index(L"i↑_5");
  const auto i1B = Index(L"i↓_1");
  const auto i2B = Index(L"i↓_2");
  const auto i3B = Index(L"i↓_3");

  const auto a1A = Index(L"a↑_1");
  const auto a2A = Index(L"a↑_2");
  const auto a3A = Index(L"a↑_3");
  const auto a1B = Index(L"a↓_1");
  const auto a2B = Index(L"a↓_2");
  const auto a3B = Index(L"a↓_3");

  // Tensor canonicalize
  {
    auto t3 = ex<Tensor>(Tensor(L"t", bra{a3A, a2B, a2A}, ket{i1A, i2B, i3A},
                                particle_symmetric));
    auto f = ex<Tensor>(Tensor(L"f", bra{a1A}, ket{a2A}, particle_symmetric));
    auto ft3 = f * t3;
    ft3->canonicalize();
    REQUIRE_THAT(ft3, EquivalentTo("f{a↑1;a↑2} t{a↑3,a↑2,a↓2;i↑1,i↑3,i↓2}"));
  }

  //  g
  {
    auto input = ex<Constant>(rational{1, 4}) *
                 ex<Tensor>(L"g", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"},
                            Symmetry::Antisymm);
    auto result = open_shell_spintrace(
        input, IdxGroupList{{L"i_1", L"a_1"}, {L"i_2", L"a_2"}});
    REQUIRE(result.size() == 3);
    REQUIRE_THAT(result[0], EquivalentTo("1/4 g{a↑1,a↑2;i↑1,i↑2}:A"));
    REQUIRE_THAT(result[1], EquivalentTo("1/4 g{a↑1,a↓2;i↑1,i↓2}"));
    REQUIRE_THAT(result[2], EquivalentTo("1/4 g{a↓1,a↓2;i↓1,i↓2}:A"));
  }

  // an input that simplifies to zero gives zero in every spin case
  {
    auto g = ex<Tensor>(L"g", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"},
                        Symmetry::Antisymm);
    auto input = ex<Sum>(ExprPtrList{g, ex<Constant>(-1) * g->clone()});
    std::vector<ExprPtr> result;
    REQUIRE_NOTHROW(
        result = open_shell_spintrace(
            input, IdxGroupList{{L"i_1", L"a_1"}, {L"i_2", L"a_2"}}));
    REQUIRE(result.size() == 3);
    for (auto& r : result) {
      simplify(r);
      CHECK(r->is_zero());
    }
  }

  // f_oo * t2
  {
    auto input =
        ex<Constant>(rational{1, 2}) *
        ex<Tensor>(L"f", bra{L"i_3"}, ket{L"i_1"}, particle_symmetric) *
        ex<Tensor>(L"t", bra{L"a_1", L"a_2"}, ket{L"i_2", L"i_3"},
                   Symmetry::Antisymm);

    auto result = open_shell_spintrace(
        input, IdxGroupList{{L"i_1", L"a_1"}, {L"i_2", L"a_2"}});
    REQUIRE(result.size() == 3);
    REQUIRE_THAT(result[0],
                 EquivalentTo("1/2 f{i↑3;i↑1} t{a↑1,a↑2;i↑2,i↑3}:A"));
    REQUIRE_THAT(result[1], EquivalentTo("-1/2 f{i↑2;i↑1} t{a↑1,a↓2;i↑2,i↓2}"));
    REQUIRE_THAT(result[2],
                 EquivalentTo("1/2 f{i↓3;i↓1} t{a↓1,a↓2;i↓2,i↓3}:A"));
  }

  // g * t1
  {
    auto input = ex<Constant>(rational{1, 2}) *
                 ex<Tensor>(L"g", bra{L"i_3", L"a_1"}, ket{L"i_1", L"i_2"},
                            Symmetry::Antisymm) *
                 ex<Tensor>(L"t", bra{L"a_2"}, ket{L"i_3"}, Symmetry::Nonsymm);
    auto result = open_shell_spintrace(
        input, IdxGroupList{{L"i_1", L"a_1"}, {L"i_2", L"a_2"}});
    REQUIRE(result.size() == 3);
    REQUIRE(
        toUtf8(to_latex(result[0])) ==
        toUtf8(L"{{{\\frac{1}{2}}}{\\bar{g}^{{i↑_1}{i↑_2}}_{{i↑_3}{a↑_1}}}{t^{{"
               L"i↑_3}}_{{a↑_2}}}}"));
    REQUIRE(to_latex(result[1]) ==
            L"{{{-\\frac{1}{2}}}{g^{{i↑_1}{i↓_2}}_{{a↑_1}{i↓_1}}}{t^{{i↓_1}}_"
            L"{{a↓_2}}}}");
    REQUIRE(to_latex(result[2]) ==
            L"{{{\\frac{1}{2}}}{\\bar{g}^{{i↓_1}{i↓_2}}_{{i↓_3}{a↓_1}}}{t^{{"
            L"i↓_3}}_{{a↓_2}}}}");
  }

  // f * t3
  {
    auto input =
        ex<Constant>(rational{1, 12}) *
        ex<Tensor>(L"f", bra{L"a_1"}, ket{L"a_4"}, particle_symmetric) *
        ex<Tensor>(L"t", bra{L"a_2", L"a_3", L"a_4"},
                   ket{L"i_1", L"i_2", L"i_3"}, Symmetry::Antisymm);
    auto result = open_shell_spintrace(
        input,
        IdxGroupList{{L"i_1", L"a_1"}, {L"i_2", L"a_2"}, {L"i_3", L"a_3"}});
    REQUIRE(result.size() == 4);
    REQUIRE_THAT(result[0],
                 EquivalentTo("1/12 f{a↑1;a↑4} t{a↑2,a↑3,a↑4;i↑1,i↑2,i↑3}:A"));
    REQUIRE_THAT(result[1],
                 EquivalentTo("-1/12 f{a↑1;a↑3} t{a↑2,a↑3,a↓3;i↑_1,i↑2,i↓3} + "
                              "1/12 f{a↑1;a↑3} t{a↑2,a↑3,a↓3;i↑2,i↑1,i↓3}"));
    REQUIRE_THAT(result[2],
                 EquivalentTo("-1/12 f{a↑1;a↑2} t{a↑2,a↓2,a↓3;i↑1,i↓3,i↓2} + "
                              "1/12 f{a↑1;a↑2} t{a↑2,a↓2,a↓3;i↑1,i↓2,i↓3}"));
    REQUIRE_THAT(result[3],
                 EquivalentTo("1/12 f{a↓1;a↓4} t{a↓2,a↓3,a↓4;i↓1,i↓2,i↓3}:A"));
  }

  // aab: g*t3 (CCSDT R3 4)
  {
    auto A2_aab = Tensor(antisymm_label(), bra{i1A, i2A}, ket{a1A, a2A},
                         Symmetry::Antisymm);
    auto A2_abb = Tensor(antisymm_label(), bra{i2B, i3B}, ket{a2B, a3B},
                         Symmetry::Antisymm);

    auto g = Tensor(L"g", bra{i3A, i4A}, ket{i1A, i2A}, Symmetry::Antisymm);
    auto t3 = Tensor(L"t", bra{a1A, a2A, a3B}, ket{i3A, i4A, i3B},
                     particle_symmetric);

    auto input = ex<Tensor>(A2_aab) * ex<Tensor>(g) * ex<Tensor>(t3);
    auto result = expand_A_op(input);
    REQUIRE_THAT(result,
                 EquivalentTo("-1 g{i↑_3,i↑_4;i↑_1,i↑_2}:A-N-S * "
                              "t{a↑_1,a↑_2,a↓_3;i↑_4,i↑_3,i↓_3}:N-N-S"));

    g = Tensor(L"g", bra{i4A, i5A}, ket{i1A, i2A}, Symmetry::Antisymm);
    t3 = Tensor(L"t", bra{a1A, a2A, a3B}, ket{i4A, i5A, i3B},
                particle_symmetric);

    input = ex<Tensor>(A2_aab) * ex<Tensor>(g) * ex<Tensor>(t3);
    result = expand_A_op(input);
    REQUIRE_THAT(result,
                 EquivalentTo("-1 g{i↑_3,i↑_4;i↑_1,i↑_2}:A-N-S * "
                              "t{a↑_1,a↑_2,a↓_3;i↑_4,i↑_3,i↓_3}:N-N-S"));
  }

  // CCSDT R3 10 aaa, bbb
  {
    auto input = ex<Constant>(rational{1, 8}) *
                 ex<Tensor>(L"g", bra{L"i_4", L"i_5"}, ket{L"a_4", L"a_5"},
                            Symmetry::Antisymm) *
                 ex<Tensor>(L"t", bra{L"a_1", L"a_4"}, ket{L"i_1", L"i_2"},
                            Symmetry::Antisymm) *
                 ex<Tensor>(L"t", bra{L"a_2", L"a_3", L"a_5"},
                            ket{L"i_3", L"i_4", L"i_5"}, Symmetry::Antisymm);

    auto result = open_shell_spintrace(
        input,
        IdxGroupList{{L"i_1", L"a_1"}, {L"i_2", L"a_2"}, {L"i_3", L"a_3"}});
    REQUIRE(result[0]->size() == 3);
    auto A3_aaa = Tensor(antisymm_label(), bra{i1A, i2A, i3A},
                         ket{a1A, a2A, a3A}, Symmetry::Antisymm);
    auto result2 = ex<Tensor>(A3_aaa) * result[0];
    expand(result2);
    result2 = expand_A_op(result2);
    canonicalize(result2);
    rapid_simplify(result2);
    REQUIRE(result2->size() == 27);

    auto A3_bbb = Tensor(antisymm_label(), bra{i1B, i2B, i3B},
                         ket{a1B, a2B, a3B}, Symmetry::Antisymm);
    auto result3 = ex<Tensor>(A3_bbb) * result[3];
    expand(result3);
    result3 = expand_A_op(result3);
    canonicalize(result3);
    rapid_simplify(result3);
    REQUIRE(result3->size() == 27);
  }

  // CCSDT R3 10 aab
  {
    auto input =
        ex<Constant>(rational{1, 8}) *
            ex<Tensor>(reserved::transposition_label(), bra{L"i_1", L"i_3"},
                       ket{L"a_1", L"a_3"}, Symmetry::Nonsymm) *
            ex<Tensor>(L"g", bra{L"i_4", L"i_5"}, ket{L"a_4", L"a_5"},
                       Symmetry::Antisymm) *
            ex<Tensor>(L"t", bra{L"a_1", L"a_4"}, ket{L"i_1", L"i_2"},
                       Symmetry::Antisymm) *
            ex<Tensor>(L"t", bra{L"a_2", L"a_3", L"a_5"},
                       ket{L"i_3", L"i_4", L"i_5"}, Symmetry::Antisymm) +
        ex<Constant>(rational{1, 8}) *
            ex<Tensor>(reserved::transposition_label(), bra{L"i_2", L"i_3"},
                       ket{L"a_2", L"a_3"}, Symmetry::Nonsymm) *
            ex<Tensor>(L"g", bra{L"i_4", L"i_5"}, ket{L"a_4", L"a_5"},
                       Symmetry::Antisymm) *
            ex<Tensor>(L"t", bra{L"a_1", L"a_4"}, ket{L"i_1", L"i_2"},
                       Symmetry::Antisymm) *
            ex<Tensor>(L"t", bra{L"a_2", L"a_3", L"a_5"},
                       ket{L"i_3", L"i_4", L"i_5"}, Symmetry::Antisymm);

    input = expand_P_op(input);
    auto result = open_shell_spintrace(
        input,
        IdxGroupList{{L"i_1", L"a_1"}, {L"i_2", L"a_2"}, {L"i_3", L"a_3"}});

    auto result_aab = ex<Tensor>(Tensor(antisymm_label(), bra{i1A, i2A},
                                        ket{a1A, a2A}, Symmetry::Antisymm)) *
                      result[1];
    expand(result_aab);
    result_aab = expand_A_op(result_aab);
    canonicalize(result_aab);
    rapid_simplify(result_aab);
    REQUIRE(result_aab->size() == 18);

    auto input2 = ex<Constant>(rational{1, 8}) *
                  ex<Tensor>(antisymm_label(), bra{L"i_1", L"i_2", L"i_3"},
                             ket{L"a_1", L"a_2", L"a_3"}, Symmetry::Antisymm) *
                  ex<Tensor>(L"g", bra{L"i_4", L"i_5"}, ket{L"a_4", L"a_5"},
                             Symmetry::Antisymm) *
                  ex<Tensor>(L"t", bra{L"a_1", L"a_4"}, ket{L"i_1", L"i_2"},
                             Symmetry::Antisymm) *
                  ex<Tensor>(L"t", bra{L"a_2", L"a_3", L"a_5"},
                             ket{L"i_3", L"i_4", L"i_5"}, Symmetry::Antisymm);

    auto result2 = open_shell_spintrace(
        input2,
        IdxGroupList{{L"i_1", L"a_1"}, {L"i_2", L"a_2"}, {L"i_3", L"a_3"}});
    REQUIRE(result2[1]->size() == 24);
  }
}

SECTION("Open-shell CC spintrace energy") {
  // CC energy
  {
    const auto input = deserialize(
        L"f{i_1;a_1} t{a_1;i_1} "
        L"+ 1/4 g{i_1,i_2;a_1,a_2} t{a_1,a_2;i_1,i_2} "
        L"+ 1/2 g{i_1,i_2;a_1,a_2} t{a_1;i_1} t{a_2;i_2}",
        {.def_perm_symm = Symmetry::Antisymm});
    auto result = open_shell_CC_spintrace(input);
    REQUIRE(result.size() == 1);
    REQUIRE_THAT(
        result[0],
        EquivalentTo(L"f{i↑1;a↑1} t{a↑1;i↑1} "
                     L"+ f{i↓1;a↓1} t{a↓1;i↓1} "
                     L"+ 1/4 g{i↑1,i↑2;a↑1,a↑2}:A t{a↑1,a↑2;i↑1,i↑2}:A "
                     L"+ 1/4 g{i↓1,i↓2;a↓1,a↓2}:A t{a↓1,a↓2;i↓1,i↓2}:A "
                     L"+ g{i↑1,i↓1;a↑1,a↓1} t{a↑1,a↓1;i↑1,i↓1} "
                     L"+ 1/2 g{i↑1,i↑2;a↑1,a↑2}:A t{a↑1;i↑1} t{a↑2;i↑2} "
                     L"+ 1/2 g{i↓1,i↓2;a↓1,a↓2}:A t{a↓1;i↓1} t{a↓2;i↓2} "
                     L"+ g{i↑1,i↓1;a↑1,a↓1} t{a↑1;i↑1} t{a↓1;i↓1}"));
  }
  // CCD Energy (a single Product)
  {
    const auto input = deserialize(L"1/4 g{i_1,i_2;a_1,a_2} t{a_1,a_2;i_1,i_2}",
                                   {.def_perm_symm = Symmetry::Antisymm});
    REQUIRE(input->is<Product>());
    auto result = open_shell_CC_spintrace(input);
    REQUIRE(result.size() == 1);
    REQUIRE_THAT(
        result[0],
        EquivalentTo(L"1/4 g{i↑1,i↑2;a↑1,a↑2}:A t{a↑1,a↑2;i↑1,i↑2}:A "
                     L"+ 1/4 g{i↓1,i↓2;a↓1,a↓2}:A t{a↓1,a↓2;i↓1,i↓2}:A "
                     L"+ g{i↑1,i↓2;a↑1,a↓2} t{a↑1,a↓2;i↑1,i↓2}"));
  }
}

SECTION("ResultExpr") {
  auto ctx = get_default_context();
  ctx.set(mbpt::make_mr_spaces());
  auto resetter = set_scoped_default_context(ctx);

  const std::vector<std::wstring> inputs = {
      L"R = 1/4",
      L"R = Var",
      L"R{p1,p2;p3,p4}:A = g{p1,p2;p3,p4}:A",
      L"R = f{i1;a1} t{a1;i1}",
      L"R = 1/2 Var g{i1,i2;a1,a2}:A t{a1;i1} t{a2;i2}",
      L"R{a1,a2;i1,u1}:A = g{a1,a2;i1,u1}:A",
      L"R{a1,u1;i1,i2}:A = g{a1,u1;i1,i2}:A",
      L"R{a1,u1;i1,u2}:A = g{a1,u1;i1,u2}:A",
      L"R{a1,u1;i1,u2}:A = f{a1;i1}:A γ{u1;u2} + g{a1,u1;i1,u3}:A "
      L"γ{u3;u2}",
  };
  const std::vector<std::vector<std::wstring>> expected_outputs = {
      {L"R = 1/4"},
      {L"R = Var"},
      {L"R{p1,p2;p3,p4} = 4 g{p1,p2;p3,p4} - 2 g{p2,p1;p3,p4}"},
      {L"R = 2 f{i1;a1} t{a1;i1}"},
      {L"R = 2 Var * g{i_1,i_2;a_1,a_2} * t{a_1;i_1} * t{a_2;i_2}"
       " - 1 Var * g{i_1,i_2;a_1,a_2} * t{a_1;i_2} * t{a_2;i_1}"},
      {L"R{a1,a2;i1,u1} = 4 g{a1,a2;i1,u1} - 2 g{a2,a1;i1,u1}"},
      {L"R{a1,u1;i1,i2} = 4 g{a1,u1;i1,i2} - 2 g{a1,u1;i2,i1}"},
      {L"R{a1,u1;u2,i1} = 4 g{u1,a1;i1,u2} - 2 g{u1,a1;u2,i1}",
       L"R{a1,u1;i1,u2} = 4 g{a1,u1;i1,u2} - 2 g{u1,a1;i1,u2}"},
      {
          L"R{a1,u1;u2,i1} = -2 f{a1;i1} γ{u1;u2} "
          "- 2 g{a1,u1;i1,u3} γ{u3;u2} "
          "+ 4 g{a1,u1;u3,i1} γ{u3;u2}",
          L"R{a1,u1;i1,u2} = 4 f{a1;i1} γ{u1;u2} "
          "+ 4 g{a1,u1;i1,u3} γ{u3;u2} "
          "- 2 g{a1,u1;u3,i1} γ{u3;u2}",
      },
  };

  SECTION("permuted results with mixed spaces") {
    // each result R{P(bra);ket} must match tracing the nonsymmetric
    // R{P(bra);ket} = g{P(bra);ket}, whose sign comes from canonicalizing g
    // instead; for 3 bra indices the permutations do not alternate in sign.
    // Permutations that pair the same bra and ket spaces yield one result.
    auto csv = [](const auto& indices) {
      return join_strings<std::wstring>(indices, L",", [](const Index& idx) {
        return std::wstring(idx.full_label());
      });
    };

    const std::vector<std::pair<std::wstring, std::size_t>> slots_and_counts = {
        {L"a1,u1,i1;i2,u2,a2", 6}, {L"a1,a2,u1;i1,i2,u2", 2}};
    for (const auto& [slots, count] : slots_and_counts)
      for (std::wstring symm : {L"A", L"S"}) {
        CAPTURE(toUtf8(slots), toUtf8(symm));
        const ResultExpr input = deserialize<ResultExpr>(
            L"R{" + slots + L"}:" + symm + L" = g{" + slots + L"}:" + symm);
        auto reference = [&](const ResultExpr& result) {
          const std::wstring result_slots =
              csv(result.bra()) + L";" + csv(result.ket());
          return deserialize<ResultExpr>(L"R{" + result_slots + L"}:N = g{" +
                                         result_slots + L"}:" + symm);
        };

        for (bool closed_shell : {true, false}) {
          CAPTURE(closed_shell);
          auto trace = [&](const ResultExpr& expr) {
            return closed_shell ? closed_shell_spintrace(expr.clone())
                                : spintrace(expr.clone());
          };
          const auto actual = trace(input);
          REQUIRE(actual.size() == count);
          for (const ResultExpr& result : actual) {
            const auto expected = trace(reference(result));
            REQUIRE(expected.size() == 1);
            REQUIRE_THAT(result, EquivalentTo(expected.front()));
          }
        }
      }
  }

  REQUIRE(inputs.size() == expected_outputs.size());

  for (std::size_t i = 0; i < inputs.size(); ++i) {
    CAPTURE(toUtf8(inputs.at(i)));
    const ResultExpr input = deserialize<ResultExpr>(inputs.at(i));

    container::svector<ResultExpr> expected;
    for (std::size_t k = 0; k < expected_outputs.at(i).size(); ++k) {
      expected.push_back(deserialize<ResultExpr>(expected_outputs.at(i).at(k)));
    }

    SECTION("closed_shell" + std::to_string(i)) {
      container::svector<ResultExpr> actual =
          closed_shell_spintrace(input.clone());

      REQUIRE(actual.size() == expected.size());
      for (std::size_t k = 0; k < expected.size(); ++k) {
        CAPTURE(k);
        REQUIRE_THAT(actual.at(k), EquivalentTo(expected.at(k)));
      }
    }
    SECTION("rigorous" + std::to_string(i)) {
      container::svector<ResultExpr> actual = spintrace(input.clone());

      REQUIRE(actual.size() == expected.size());
      for (std::size_t k = 0; k < expected.size(); ++k) {
        CAPTURE(k);
        REQUIRE_THAT(actual.at(k), EquivalentTo(expected.at(k)));
      }
    }
  }
}
}

TEST_CASE("spin-traced densities", "[spin]") {
  using namespace sequant;
  using namespace sequant::mbpt;

  // a spin-traced density is a spin component of it, like a spin-traced t: its
  // label is kept and it becomes perm-nonsymmetric
  const auto g = ex<Tensor>(L"g", bra{L"i_3", L"i_4"}, ket{L"i_1", L"i_2"},
                            Symmetry::Antisymm);
  for (const auto& label :
       {reserved::rdm_label(), reserved::cumulant_label()}) {
    CAPTURE(toUtf8(label));
    const auto expr = g * density::make_density(label, bra{L"i_1", L"i_2"},
                                                ket{L"i_3", L"i_4"});
    for (bool closed_shell : {true, false}) {
      CAPTURE(closed_shell);
      ExprPtr result;
      REQUIRE_NOTHROW(result = closed_shell ? closed_shell_spintrace(expr)
                                            : spintrace(expr));
      std::size_t n_density = 0;
      result->visit(
          [&n_density, &label](const ExprPtr& e) {
            if (!e->is<Tensor>()) return;
            const auto& t = e->as<Tensor>();
            REQUIRE(t.label() != reserved::spinfree_rdm_label());
            if (t.label() != label) return;
            ++n_density;
            REQUIRE(t.rank() == 2);
            REQUIRE(t.symmetry() == Symmetry::Nonsymm);
            REQUIRE(t.hermiticity() == Hermiticity::Hermitian);
            REQUIRE(t.column_symmetry() == ColumnSymmetry::Symm);
          },
          /*atoms_only=*/true);
      REQUIRE(n_density > 0);
    }
    // open-shell spin tracing keeps a single-spin block antisymmetric, and
    // never produces Γ either
    for (const auto& block : open_shell_spintrace(expr, {})) {
      block->visit(
          [&label](const ExprPtr& e) {
            if (!e->is<Tensor>()) return;
            const auto& t = e->as<Tensor>();
            REQUIRE(t.label() != reserved::spinfree_rdm_label());
            if (t.label() != label) return;
            REQUIRE(t.hermiticity() == Hermiticity::Hermitian);
            REQUIRE(t.column_symmetry() == ColumnSymmetry::Symm);
          },
          /*atoms_only=*/true);
    }
  }
}

TEST_CASE("spincase-index-keeps-proto-symmetry", "[spin]") {
  using namespace sequant;

  Index a(L"a_1", {Index(L"i_1"), Index(L"i_2")}, /*symmetric=*/false);
  auto b = mbpt::make_spinalpha(a);
  CHECK_FALSE(b.symmetric_proto_indices());
}

TEST_CASE("spincase-index-keeps-basis-instance", "[spin][basis]") {
  using namespace sequant;

  for (bool symmetric : {false, true}) {
    const Index x = Index(L"a_1", {Index(L"i_1"), Index(L"i_2")}, symmetric)
                        .replace_basis_instance(1);
    for (auto make :
         {&mbpt::make_spinalpha, &mbpt::make_spinbeta, &mbpt::make_spinfree}) {
      const Index s = make(x);
      CHECK(s.basis().basis_instance() == 1);
      CHECK(s.proto_indices().size() == 2);
      CHECK(s.symmetric_proto_indices() == symmetric);
    }
  }
}

// a named basis instance and a generic index of the same ordinal are two
// indices with one label up to the basis name; the index lists of the spin
// tracers must keep both, else the named one is never assigned a spin
namespace {
sequant::IndexSpace ibr_space_of(const sequant::Index& idx) {
  return sequant::get_default_context().index_basis_registry()->retrieve_space(
      idx.space().type(), idx.space().qns());
}
}  // namespace

TEST_CASE("spintrace-named-basis", "[spin][basis]") {
  using namespace sequant;
  using sequant::mbpt::make_spinalpha;
  using sequant::mbpt::make_spinbeta;
  using sequant::mbpt::make_spinfree;
  using sequant::mbpt::spintrace;
  auto ibr = mbpt::make_sr_spaces();
  const IndexSpace uocc = ibr->retrieve_space(L"a");
  ibr->add(L"μ̃", uocc, 77, {.extent = 120});
  // the spin-cased counterparts are bases of their own, e.g. of different
  // extents in a spin-polarized state
  ibr->add(L"μ̃↑", L"a↑", 77, {.extent = 60});
  ibr->add(L"μ̃↓", L"a↓", 77, {.extent = 50});
  auto ctx = set_scoped_default_context(
      Context({.index_basis_registry_shared_ptr = std::move(ibr),
               .vacuum = Vacuum::SingleProduct}));
  const IndexBasis pao =
      get_default_context().index_basis_registry()->retrieve(L"μ̃");
  const Index a1(uocc, 1), m1(pao, 1), m2(pao, 2);
  const Index i1(L"i_1"), i2(L"i_2");

  // spin-casing a named index: the registry's entry for the instance in the
  // spin-cased space, with its own metadata
  const Index m1a = make_spinalpha(m1), m1b = make_spinbeta(m1);
  CHECK(m1a.label() == L"μ̃↑_1");
  CHECK(m1a.basis().extent() == 60);
  CHECK(m1b.label() == L"μ̃↓_1");
  CHECK(m1b.basis().basis_instance() == 77);
  CHECK(m1b.basis().extent() == 50);
  CHECK(m1b.space() == ibr_space_of(m1b));  // sanity: a↓ with the same attr
  CHECK(make_spinfree(m1a) == m1);
  CHECK(make_spinfree(m1b) == m1);
  CHECK(make_spinfree(m1b).basis().extent() == 120);

  auto term = [&](const Index& m) {
    return ex<Tensor>(L"g", bra{a1, m}, ket{i1, i2}, Symmetry::Antisymm) *
           ex<Tensor>(L"t", bra{i1, i2}, ket{a1, m}, Symmetry::Antisymm);
  };
  ExprPtr same_ordinal, other_ordinal;
  REQUIRE_NOTHROW(same_ordinal = spintrace(term(m1)));
  REQUIRE_NOTHROW(other_ordinal = spintrace(term(m2)));
  CHECK(*same_ordinal == *other_ordinal);
  CHECK(to_latex(same_ordinal).find(L"\\tilde{\\mu}") != std::wstring::npos);
  // open-shell: the spin-cased named index keeps a label of its own, so it is
  // not taken for the generic a↑_1 / a↓_1
  const auto os = mbpt::open_shell_spintrace(term(m1), {});
  REQUIRE(os.size() == 1);
  CHECK(to_latex(os[0]).find(L"\\tilde{\\mu}") != std::wstring::npos);
  CHECK(to_latex(os[0]) != to_latex(ex<Constant>(0)));

  // a missing counterpart is an error, not derived from the index's own basis
  {
    auto half = mbpt::make_sr_spaces();
    half->add(L"μ̃", uocc, 77, {.extent = 120});
    half->add(L"μ̃↑", L"a↑", 77, {.extent = 60});
    auto half_ctx = set_scoped_default_context(
        Context({.index_basis_registry_shared_ptr = std::move(half),
                 .vacuum = Vacuum::SingleProduct}));
    const Index m1_half(
        get_default_context().index_basis_registry()->retrieve(L"μ̃"), 1);
    CHECK_NOTHROW(make_spinalpha(m1_half));
    CHECK_THROWS_WITH(make_spinbeta(m1_half),
                      Catch::Matchers::ContainsSubstring("a↓"));
    CHECK_THROWS_AS(spintrace(term(m1_half)), Exception);
  }
}

TEST_CASE("expand_A_op: the terms of a sum share the antisymmetrizer",
          "[spin]") {
  using namespace sequant;
  using namespace sequant::mbpt;
  const std::wstring text =
      L"Â{i_1,i_2;a_1,a_2}:A-N-S g{i_3,i_4;i_1,i_2}:A-C-S "
      L"t{a_1,a_2;i_3,i_4}:A-N-S + "
      L"Â{i_1,i_2;a_1,a_2}:A-N-S g{i_3,a_1;a_3,i_1}:A-C-S "
      L"t{a_2,a_3;i_2,i_3}:A-N-S";
  auto reference = expand_A_op(deserialize(text));
  simplify(reference);

  // unless they are named, the indices of the antisymmetrizer are summed
  // ones to the canonicalizer, which may rename them in each term on its own.
  // Whether it does depends on the method: for these terms Topological does
  // and Complete does not, so the method is set here
  const auto topological = CanonicalizeOptions::default_options().copy_and_set(
      CanonicalizationMethod::Topological);
  {
    auto ctx = get_default_context();
    ctx.set(topological);
    const auto scope = set_scoped_default_context(ctx);
    auto renamed = deserialize(text);
    simplify(renamed);
    REQUIRE_THROWS_WITH(
        expand_A_op(renamed),
        Catch::Matchers::ContainsSubstring("different antisymmetrizers"));
  }
  {
    const auto A = deserialize(L"Â{i_1,i_2;a_1,a_2}:A-N-S");
    container::set<Index> named;
    for (const auto& index : A->as<Tensor>().const_indices())
      named.insert(index);
    auto ctx = get_default_context();
    ctx.set(topological.copy_and_set(named));
    const auto scope = set_scoped_default_context(ctx);
    auto kept = deserialize(text);
    simplify(kept);
    auto expanded = expand_A_op(kept);
    simplify(expanded);
    auto difference = expanded - reference;
    simplify(difference);
    REQUIRE(difference->is_zero());
  }
  // the same indices in another order are another antisymmetrizer
  REQUIRE_THROWS_AS(
      expand_A_op(deserialize(L"Â{i_1,i_2;a_1,a_2}:A-N-S G{a_1,a_2;i_1,i_2} + "
                              L"Â{i_2,i_1;a_1,a_2}:A-N-S F{a_1,a_2;i_1,i_2}")),
      Exception);
  // terms without one are left alone
  REQUIRE_NOTHROW(
      expand_A_op(deserialize(L"Â{i_1,i_2;a_1,a_2}:A-N-S G{a_1,a_2;i_1,i_2} + "
                              L"F{a_1,a_2;i_1,i_2}")));
}

TEST_CASE("expand_A_op: a factor that is a sum is antisymmetrized", "[spin]") {
  using namespace sequant;
  using namespace sequant::mbpt;
  const auto input = deserialize(
      L"2 Â{i_1,i_2;a_1,a_2}:A-N-S (G{a_1,a_2;i_1,i_2}:N-N-N + "
      L"f{a_1;i_1} f{a_2;i_2})");
  REQUIRE(input->is<Product>());
  REQUIRE(input->as<Product>().factor(1)->is<Sum>());

  // of the product as it is: expand_A_op(const ExprPtr&) expands it first
  auto expanded = expand_A_op(input.as_shared_ptr<Product>());
  expand(expanded);
  simplify(expanded);

  auto reference = input->clone();
  expand(reference);
  reference = expand_A_op(reference);
  simplify(reference);

  REQUIRE(reference->is<Sum>());
  REQUIRE(reference->size() == 6);  // 4 of G, 2 of f f
  auto difference = expanded - reference;
  simplify(difference);
  REQUIRE(difference->is_zero());
}

TEST_CASE("spintrace: the terms of a sum share the antisymmetrizer", "[spin]") {
  using namespace sequant;
  using namespace sequant::mbpt;
  using Catch::Matchers::ContainsSubstring;
  const auto mismatched = deserialize(
      L"Â{i_1,i_2;a_1,a_2}:A-N-S g{a_1,a_2;i_1,i_2}:A-C-S + "
      L"Â{i_2,i_1;a_1,a_2}:A-N-S t{a_1,a_2;i_1,i_2}:A-N-S");
  REQUIRE_THROWS_WITH(symmetrize_expr(mismatched),
                      ContainsSubstring("different antisymmetrizers"));
  REQUIRE_THROWS_WITH(open_shell_CC_spintrace(mismatched),
                      ContainsSubstring("different antisymmetrizers"));
  // the closed-shell tracers go through one of the two
  const container::svector<container::svector<Index>> ext = {
      {Index{L"i_1"}, Index{L"a_1"}}, {Index{L"i_2"}, Index{L"a_2"}}};
  REQUIRE_THROWS_WITH(closed_shell_spintrace(mismatched, ext),
                      ContainsSubstring("different antisymmetrizers"));
  REQUIRE_THROWS_WITH(closed_shell_spintrace(mismatched, ext, true),
                      ContainsSubstring("different antisymmetrizers"));

  // closed_shell_CC_spintrace() traces a sum term by term with one method
  // (V2), so it checks the sum itself
  for (auto method :
       {BiorthogonalizationMethod::V1, BiorthogonalizationMethod::V2}) {
    REQUIRE_THROWS_WITH(
        closed_shell_CC_spintrace(mismatched, {.method = method}),
        ContainsSubstring("different antisymmetrizers"));
  }

  const auto matched = deserialize(
      L"Â{i_1,i_2;a_1,a_2}:A-N-S g{a_1,a_2;i_1,i_2}:A-C-S + "
      L"Â{i_1,i_2;a_1,a_2}:A-N-S t{a_1,a_2;i_1,i_2}:A-N-S");
  REQUIRE_NOTHROW(symmetrize_expr(matched));
  REQUIRE_NOTHROW(open_shell_CC_spintrace(matched));
  REQUIRE_NOTHROW(closed_shell_spintrace(matched, ext));
}

TEST_CASE("expand_A_op: a product has one antisymmetrizer", "[spin]") {
  using namespace sequant;
  using namespace sequant::mbpt;
  using Catch::Matchers::ContainsSubstring;
  const auto two = deserialize(
      L"Â{i_1,i_2;a_1,a_2}:A-N-S Â{i_3,i_4;a_3,a_4}:A-N-S "
      L"G{a_1,a_2;i_1,i_2}:N-N-N G{a_3,a_4;i_3,i_4}:N-N-N");
  REQUIRE_THROWS_WITH(expand_A_op(two),
                      ContainsSubstring("several antisymmetrizers"));
  REQUIRE_THROWS_WITH(symmetrize_expr(two),
                      ContainsSubstring("several antisymmetrizers"));
  REQUIRE_THROWS_WITH(open_shell_CC_spintrace(two),
                      ContainsSubstring("several antisymmetrizers"));
  // also as a term of a sum; open_shell_CC_spintrace() does not pass the
  // terms to either of the functions above
  const auto sum =
      deserialize(L"Â{i_1,i_2;a_1,a_2}:A-N-S F{a_1,a_2;i_1,i_2}:N-N-N") + two;
  REQUIRE(sum->is<Sum>());
  REQUIRE_THROWS_WITH(expand_A_op(sum),
                      ContainsSubstring("several antisymmetrizers"));
  REQUIRE_THROWS_WITH(open_shell_CC_spintrace(sum),
                      ContainsSubstring("several antisymmetrizers"));
}

TEST_CASE("expand_A_op: kinds of antisymmetrizers", "[spin]") {
  using namespace sequant;
  using namespace sequant::mbpt;
  using Catch::Matchers::ContainsSubstring;
  const auto different = ContainsSubstring("different antisymmetrizers");

  // a rank-1 antisymmetrizer is only removed, but it names the indices of the
  // result all the same
  REQUIRE_THROWS_WITH(expand_A_op(deserialize(L"Â{i_1;a_1}:A-N-S f{a_1;i_1} + "
                                              L"Â{i_2;a_2}:A-N-S f{a_2;i_2}")),
                      different);
  REQUIRE_NOTHROW(
      expand_A_op(deserialize(L"Â{i_1;a_1}:A-N-S f{a_1;i_1} + "
                              L"Â{i_1;a_1}:A-N-S t{a_1;i_1}")));

  // terms of different ranks
  REQUIRE_THROWS_WITH(
      expand_A_op(deserialize(L"Â{i_1;a_1}:A-N-S f{a_1;i_1} + "
                              L"Â{i_1,i_2;a_1,a_2}:A-N-S G{a_1,a_2;i_1,i_2}")),
      different);

  // an antisymmetrizer that does not conserve the particle number
  const std::wstring R = L"R{a_1;i_1,i_2}:N-N-N", L = L"L{a_1;i_1,i_2}:N-N-N";
  REQUIRE_THROWS_WITH(expand_A_op(deserialize(L"Â{i_1,i_2;a_1}:A-N-S " + R +
                                              L" + Â{i_2,i_1;a_1}:A-N-S " + L)),
                      different);
  const auto ip = expand_A_op(deserialize(L"Â{i_1,i_2;a_1}:A-N-S " + R +
                                          L" + Â{i_1,i_2;a_1}:A-N-S " + L));
  REQUIRE(ip->is<Sum>());
  REQUIRE(ip->size() == 4);  // the 2 orders of i_1, i_2, of each term

  // spintrace() expands the antisymmetrizer by expand_A_op(), after
  // external_indices() has asserted the same of the sum, if asserts are on
  if (assert_behavior() == AssertBehavior::Ignore)
    REQUIRE_THROWS_WITH(
        spintrace(
            deserialize(L"Â{i_1,i_2;a_1,a_2}:A-N-S g{a_1,a_2;i_1,i_2}:A-C-S + "
                        L"Â{i_2,i_1;a_1,a_2}:A-N-S t{a_1,a_2;i_1,i_2}:A-N-S")),
        different);
}

TEST_CASE("expand_A_op: a factor it cannot permute is named", "[spin]") {
  using namespace sequant;
  using namespace sequant::mbpt;
  REQUIRE_THROWS_WITH(
      expand_A_op(deserialize(L"Â{i_1,i_2;a_1,a_2}:A-N-S") * op::t(2)),
      Catch::Matchers::ContainsSubstring(
          "Invalid Expr type in transform_product: "));
}

TEST_CASE("expand_A_op: an antisymmetrizer within a sum factor", "[spin]") {
  using namespace sequant;
  using namespace sequant::mbpt;
  auto has_A = [](const ExprPtr& expr) {
    return has_tensor(expr, reserved::antisymm_label());
  };
  const std::wstring A = L"Â{i_1,i_2;a_1,a_2}:A-N-S";
  const auto input =
      deserialize(L"2 x (" + A + L" g{a_1,a_2;i_1,i_2}:A-C-S + " + A +
                  L" t{a_1,a_2;i_1,i_2}:A-N-S)");
  REQUIRE(input->is<Product>());
  const auto input_copy = input->clone();

  auto expanded = expand_A_op(input);
  REQUIRE(*input == *input_copy);
  REQUIRE(!has_A(expanded));

  auto reference = input->clone();
  expand(reference);
  reference = expand_A_op(reference);
  REQUIRE(!has_A(reference));
  auto difference = expanded - reference;
  simplify(difference);
  REQUIRE(difference->is_zero());

  // the check of the terms is of the expanded sum
  REQUIRE_THROWS_WITH(
      expand_A_op(
          deserialize(L"2 x (" + A +
                      L" g{a_1,a_2;i_1,i_2}:A-C-S + "
                      L"Â{i_2,i_1;a_1,a_2}:A-N-S t{a_1,a_2;i_1,i_2}:A-N-S)")),
      Catch::Matchers::ContainsSubstring("different antisymmetrizers"));

  // open_shell_spintrace() expands the antisymmetrizer by expand_A_op()
  const container::svector<container::svector<Index>> ext = {
      {Index{L"i_1"}, Index{L"a_1"}}, {Index{L"i_2"}, Index{L"a_2"}}};
  const auto traced = open_shell_spintrace(input, ext);
  auto reference_input = input->clone();
  expand(reference_input);
  const auto traced_reference = open_shell_spintrace(reference_input, ext);
  REQUIRE(traced.size() == traced_reference.size());
  for (std::size_t s = 0; s != traced.size(); ++s) {
    auto d = traced[s] - traced_reference[s];
    simplify(d);
    REQUIRE(d->is_zero());
  }
}

TEST_CASE("symmetrize_expr: an antisymmetrizer within a sum factor", "[spin]") {
  using namespace sequant;
  using namespace sequant::mbpt;
  const std::wstring A = L"Â{i_1,i_2;a_1,a_2}:A-N-S";
  const auto input =
      deserialize(L"2 x (" + A + L" g{a_1,a_2;i_1,i_2}:A-C-S + " + A +
                  L" t{a_1,a_2;i_1,i_2}:A-N-S)");
  REQUIRE(input->is<Product>());
  const auto input_copy = input->clone();

  auto symmetrized = symmetrize_expr(input);
  REQUIRE(*input == *input_copy);
  REQUIRE(!has_tensor(symmetrized, reserved::antisymm_label()));
  REQUIRE(has_tensor(symmetrized, reserved::symm_label()));

  auto reference = input->clone();
  expand(reference);
  reference = symmetrize_expr(reference);
  auto difference = symmetrized - reference;
  simplify(difference);
  REQUIRE(difference->is_zero());
}

TEST_CASE("CC spintrace: an antisymmetrizer within a sum factor", "[spin]") {
  using namespace sequant;
  using namespace sequant::mbpt;
  const std::wstring A = L"Â{i_1,i_2;a_1,a_2}:A-N-S";
  const auto input =
      deserialize(L"2 x (" + A + L" g{a_1,a_2;i_1,i_2}:A-C-S + " + A +
                  L" t{a_1,a_2;i_1,i_2}:A-N-S)");
  REQUIRE(input->is<Product>());
  const auto input_copy = input->clone();
  auto expanded_input = input->clone();
  expand(expanded_input);
  REQUIRE(expanded_input->is<Sum>());

  auto same = [](ExprPtr a, const ExprPtr& b) {
    auto difference = a - b;
    simplify(difference);
    return difference->is_zero();
  };

  for (auto method :
       {BiorthogonalizationMethod::V1, BiorthogonalizationMethod::V2}) {
    const auto traced = closed_shell_CC_spintrace(input, {.method = method});
    REQUIRE(!has_tensor(traced, reserved::antisymm_label()));
    REQUIRE(same(
        traced, closed_shell_CC_spintrace(expanded_input, {.method = method})));
  }

  const auto traced = open_shell_CC_spintrace(input);
  const auto reference = open_shell_CC_spintrace(expanded_input);
  REQUIRE(traced.size() == 3);
  REQUIRE(traced.size() == reference.size());
  for (std::size_t s = 0; s != traced.size(); ++s) {
    REQUIRE(!has_tensor(traced[s], reserved::antisymm_label()));
    REQUIRE(same(traced[s], reference[s]));
  }
  REQUIRE(*input == *input_copy);

  // the terms are checked once expanded: closed_shell_spintrace(), which
  // closed_shell_CC_spintrace() calls, expands too, but V2 gives it the
  // summands one at a time
  {
    auto sum = std::make_shared<Sum>();
    sum->append(input->clone());
    sum->append(
        deserialize(L"Â{i_2,i_1;a_1,a_2}:A-N-S f{a_1;i_1} t{a_2;i_2}:A-N-S"));
    for (auto method :
         {BiorthogonalizationMethod::V1, BiorthogonalizationMethod::V2}) {
      REQUIRE_THROWS_WITH(
          closed_shell_CC_spintrace(ExprPtr(sum), {.method = method}),
          Catch::Matchers::ContainsSubstring("different antisymmetrizers"));
    }
  }

  // a product that expands to a scalar
  const auto zero = open_shell_CC_spintrace(
      deserialize(L"0 x (" + A + L" g{a_1,a_2;i_1,i_2}:A-C-S + " + A +
                  L" t{a_1,a_2;i_1,i_2}:A-N-S)"));
  REQUIRE(zero.size() == 1);
  REQUIRE(zero[0]->is_zero());
}

TEST_CASE("spintrace: the argument is left as it is", "[spin]") {
  using namespace sequant;
  using namespace sequant::mbpt;
  // expand() rewrites the summands of a sum in place
  const std::wstring A = L"Â{i_1,i_2;a_1,a_2}:A-N-S";
  auto make = [&]() {
    auto sum = std::make_shared<Sum>();
    sum->append(deserialize(L"2 x (" + A + L" g{a_1,a_2;i_1,i_2}:A-C-S + " + A +
                            L" t{a_1,a_2;i_1,i_2}:A-N-S)"));
    sum->append(deserialize(A + L" f{a_1;i_1} t{a_2;i_2}:A-N-S"));
    return ExprPtr(sum);
  };
  const auto original = make();
  REQUIRE(original->is<Sum>());
  REQUIRE(original->as<Sum>().summand(0)->is<Product>());
  const container::svector<container::svector<Index>> ext = {
      {Index{L"i_1"}, Index{L"a_1"}}, {Index{L"i_2"}, Index{L"a_2"}}};

  auto leaves_argument = [&](auto&& function) {
    const auto argument = make();
    function(argument);
    return *argument == *original;
  };
  REQUIRE(leaves_argument([](auto& e) { (void)expand_A_op(e); }));
  REQUIRE(leaves_argument([](auto& e) { (void)symmetrize_expr(e); }));
  REQUIRE(leaves_argument([&](auto& e) { (void)spintrace(e, ext); }));
  REQUIRE(
      leaves_argument([&](auto& e) { (void)closed_shell_spintrace(e, ext); }));
  REQUIRE(
      leaves_argument([&](auto& e) { (void)open_shell_spintrace(e, ext); }));
  REQUIRE(leaves_argument([](auto& e) {
    (void)closed_shell_CC_spintrace(e,
                                    {.method = BiorthogonalizationMethod::V1});
  }));
  REQUIRE(leaves_argument([](auto& e) {
    (void)closed_shell_CC_spintrace(e,
                                    {.method = BiorthogonalizationMethod::V2});
  }));
  REQUIRE(leaves_argument([](auto& e) {
    (void)mbpt::detail::closed_shell_CC_spintrace_v2_via_biorthogonalization(e);
  }));
  REQUIRE(leaves_argument([](auto& e) { (void)open_shell_CC_spintrace(e); }));
}

// the reference is too slow for valgrind; other tests cover V2 there
TEST_CASE("closed_shell_CC_spintrace: V2 vs biorthogonalization",
          "[spin][valgrind_skip]") {
  using namespace sequant;
  using namespace sequant::mbpt;

  // closed_shell_CC_spintrace needs the antisymmetrizer to stay in front
  auto ctx = get_default_context();
  ctx.set(CanonicalizeOptions{.method = CanonicalizationMethod::Complete});
  auto _ = set_scoped_default_context(ctx);

  // the original implementation of V2
  auto reference = [](const ExprPtr& e) {
    return mbpt::detail::closed_shell_CC_spintrace_v2_via_biorthogonalization(
        e);
  };
  // V2
  auto direct = [](const ExprPtr& e) {
    return closed_shell_CC_spintrace(e,
                                     {.method = BiorthogonalizationMethod::V2});
  };
  auto same = [](ExprPtr a, const ExprPtr& b) {
    auto difference = a - b;
    simplify(difference);
    return difference->is_zero();
  };
  auto term = [](const std::wstring& str) {
    return ex<Sum>(
        ExprPtrList{deserialize(str, {.def_perm_symm = Symmetry::Antisymm})});
  };

  SECTION("no external indices") {
    const auto input = term(L"1/4 g{i_1,i_2;a_1,a_2} t{a_1,a_2;i_1,i_2}");
    REQUIRE_THAT(direct(input),
                 EquivalentTo(L"- g{i_1,i_2;a_1,a_2} t{a_1,a_2;i_2,i_1} + "
                              L"2 g{i_1,i_2;a_1,a_2} t{a_1,a_2;i_1,i_2}"));
    REQUIRE(same(direct(input), reference(input)));
  }

  SECTION("single terms") {
    const std::wstring A2 = L"Â{i_1,i_2;a_1,a_2} * ";
    const std::wstring A3 = L"Â{i_1,i_2,i_3;a_1,a_2,a_3} * ";
    const std::wstring A4 = L"Â{i_1,i_2,i_3,i_4;a_1,a_2,a_3,a_4} * ";
    // the 4-column terms include those in which terms related by a column
    // permutation combine into a coefficient that exceeds that of the core
    // term: the reference can choose the terms with the largest coefficient
    // only because it applies the symmetrizer first
    for (const auto& str : {
             std::wstring(L"f{a_1;i_1}"),
             std::wstring(L"f{a_1;a_2} * t{a_2;i_1}"),
             std::wstring(L"g{i_2,a_1;i_1,a_2} * t{a_2;i_2}"),
             A2 + L"g{a_1,a_2;i_1,i_2}",
             L"1/2 " + A2 + L"g{a_1,a_2;a_3,a_4} * t{a_3,a_4;i_1,i_2}",
             A2 + L"g{i_3,a_1;i_1,a_3} * t{a_3,a_2;i_3,i_2}",
             L"1/4 " + A2 +
                 L"g{i_3,i_4;a_3,a_4} * t{a_1,a_3;i_1,i_2} * "
                 L"t{a_2,a_4;i_3,i_4}",
             L"3/2 " + A3 + L"g{a_1,a_2;a_4,a_5} * t{a_3,a_4,a_5;i_1,i_2,i_3}",
             A3 + L"t{a_1;i_1} * t{a_2;i_2} * t{a_3;i_3}",
             A3 + L"t{a_1;i_1} * t{a_2,a_3;i_2,i_3}",
             A3 + L"g{i_4,a_1;i_1,a_4} * t{a_4,a_2,a_3;i_4,i_2,i_3}",
             A4 + L"t{a_1,a_2;i_1,i_2} * t{a_3,a_4;i_3,i_4}",
             A4 + L"t{a_1;i_1} * t{a_2;i_2} * t{a_3;i_3} * t{a_4;i_4}",
             A4 + L"t{a_1;i_1} * t{a_2;i_2} * t{a_3,a_4;i_3,i_4}",
             A4 + L"g{i_5,i_6;a_5,a_6} * t{a_1,a_2,a_5;i_1,i_2,i_5} * "
                  L"t{a_3,a_4,a_6;i_3,i_4,i_6}",
             A4 + L"g{a_1,a_2;a_5,a_6} * t{a_5,a_6,a_3,a_4;i_1,i_2,i_3,i_4}",
         }) {
      const auto input = term(str);
      INFO(toUtf8(str));
      ExprPtr result_reference, result_direct;
      REQUIRE_NOTHROW(result_reference = reference(input));
      REQUIRE_NOTHROW(result_direct = direct(input));
      REQUIRE(same(result_direct, result_reference));
    }
  }

  SECTION("coupled-cluster amplitude equations") {
    for (const bool lambda : {false, true}) {
      const auto eqs = lambda ? CC{3}.λ() : CC{3}.t();
      for (std::size_t rank = 1; rank != eqs.size(); ++rank) {
        INFO((lambda ? "λ" : "t") << " equations, rank " << rank);
        const auto result_direct = direct(eqs[rank]);
        const auto result_reference = reference(eqs[rank]);
        REQUIRE(result_direct->size() == result_reference->size());
        REQUIRE(same(result_direct, result_reference));
      }
    }
  }

  SECTION("the order of the indices of the antisymmetrizer") {
    // the antisymmetrizer is an antisymmetric tensor contracted with the rest
    // of the term: a permutation of its bra (or ket) indices scales the
    // result by its parity, so the result is that of the canonicalized input.
    // The reference is not used: it is correct for the canonical order only
    auto minus = [](const ExprPtr& e) { return ex<Constant>(-1) * e; };
    auto canonicalized = [](const ExprPtr& e) {
      auto result = e->clone();
      canonicalize(result);
      return result;
    };

    const std::wstring core2 = L" * f{a_1;a_3} * t{a_3,a_2;i_1,i_2}";
    const auto result2 = direct(term(L"Â{i_1,i_2;a_1,a_2}" + core2));
    for (const auto& [A, even] :
         {std::pair{std::wstring(L"Â{i_2,i_1;a_1,a_2}"), false},
          std::pair{std::wstring(L"Â{i_1,i_2;a_2,a_1}"), false},
          std::pair{std::wstring(L"Â{i_2,i_1;a_2,a_1}"), true}}) {
      INFO(toUtf8(A));
      const auto input = term(A + core2);
      REQUIRE(same(direct(input), even ? result2 : minus(result2)));
      REQUIRE(same(direct(input), direct(canonicalized(input))));
    }

    const std::wstring core3 = L" * f{a_1;a_4} * t{a_4,a_2,a_3;i_1,i_2,i_3}";
    const auto result3 = direct(term(L"Â{i_1,i_2,i_3;a_1,a_2,a_3}" + core3));
    for (const auto& [A, even] :
         {std::pair{std::wstring(L"Â{i_2,i_3,i_1;a_1,a_2,a_3}"), true},
          std::pair{std::wstring(L"Â{i_2,i_1,i_3;a_1,a_2,a_3}"), false},
          std::pair{std::wstring(L"Â{i_2,i_1,i_3;a_2,a_1,a_3}"), true}}) {
      INFO(toUtf8(A));
      const auto input = term(A + core3);
      REQUIRE(same(direct(input), even ? result3 : minus(result3)));
      REQUIRE(same(direct(input), direct(canonicalized(input))));
    }
  }

  SECTION("a product with a scalar variable") {
    const auto input = ex<Sum>(
        ExprPtrList{ex<Variable>(L"ω") *
                    deserialize(L"Â{i_1,i_2;a_1,a_2} * f{a_1;a_3} * "
                                L"t{a_3,a_2;i_1,i_2}",
                                {.def_perm_symm = Symmetry::Antisymm})});
    const auto reference =
        ex<Variable>(L"ω") * direct(term(L"Â{i_1,i_2;a_1,a_2} * f{a_1;a_3} * "
                                         L"t{a_3,a_2;i_1,i_2}"));
    REQUIRE(same(direct(input), reference));
  }

  SECTION("unsupported input") {
    using Catch::Matchers::ContainsSubstring;
    // the antisymmetrizer pairs the external indices into columns, hence is
    // needed if there are 2 or more
    REQUIRE_THROWS_WITH(direct(term(L"g{a_1,a_2;i_1,i_2}")),
                        ContainsSubstring("must include the antisymmetrizer"));
    // an unpaired external index
    REQUIRE_THROWS_WITH(
        direct(term(L"Â{i_1,i_2;a_1} * f{i_3;i_1} * t{a_1;i_2,i_3}")),
        ContainsSubstring("must be paired"));
  }
}

TEST_CASE("symmetrizers permute labels", "[spin]") {
  using namespace sequant;
  using namespace sequant::mbpt;

  auto term = [](std::wstring_view str) {
    return deserialize<ExprPtr>(str, {.def_perm_symm = Symmetry::Nonsymm});
  };

  SECTION("an index follows its protoindices") {
    // a_3<i_1> is not an index of the symmetrizer: it is rewritten too
    REQUIRE_THAT(
        S_maps(term(L"Ŝ{i_1,i_2;a_1<i_1>,a_2<i_2>} X{a_1<i_1>;i_1} "
                    L"Y{a_2<i_2>;i_2} Z{a_3<i_1>;a_3<i_1>}")),
        EquivalentTo("1/2 X{a_1<i_1>;i_1} Y{a_2<i_2>;i_2} Z{a_3<i_1>;a_3<i_1>}"
                     " + 1/2 X{a_2<i_2>;i_2} Y{a_1<i_1>;i_1} "
                     "Z{a_3<i_2>;a_3<i_2>}"));
    REQUIRE_THAT(
        expand_P_op(term(L"P̂{i_1,i_2;} X{a_1<i_1>;i_1} Y{a_2<i_2>;i_2}")),
        EquivalentTo("X{a_1<i_2>;i_2} Y{a_2<i_1>;i_1}"));
    REQUIRE_THAT(expand_P_op(term(L"P̂{i_1,i_2;a_1<i_1>,a_2<i_2>} "
                                  L"X{a_1<i_1>;i_1} Y{a_2<i_2>;i_2}")),
                 EquivalentTo("X{a_2<i_2>;i_2} Y{a_1<i_1>;i_1}"));
  }

  SECTION("indices of one pair can be antisymmetrized") {
    const auto input = term(
        L"Â{i_1,i_2;a_1<i_1,i_2>,a_2<i_1,i_2>} "
        L"t{a_1<i_1,i_2>,a_2<i_1,i_2>;i_1,i_2}");
    REQUIRE_THAT(expand_A_op(input),
                 EquivalentTo("1/4 t{a_1<i_1,i_2>,a_2<i_1,i_2>;i_1,i_2}"
                              " - 1/4 t{a_1<i_1,i_2>,a_2<i_1,i_2>;i_2,i_1}"
                              " - 1/4 t{a_2<i_1,i_2>,a_1<i_1,i_2>;i_1,i_2}"
                              " + 1/4 t{a_2<i_1,i_2>,a_1<i_1,i_2>;i_2,i_1}"));
    REQUIRE_THAT(symmetrize_expr(input),
                 EquivalentTo("1/2 Ŝ{i_1,i_2;a_1<i_1,i_2>,a_2<i_1,i_2>} "
                              "t{a_1<i_1,i_2>,a_2<i_1,i_2>;i_1,i_2}"
                              " - 1/2 Ŝ{i_1,i_2;a_1<i_1,i_2>,a_2<i_1,i_2>} "
                              "t{a_1<i_1,i_2>,a_2<i_1,i_2>;i_2,i_1}"));
  }

  // SEQUANT_ENFORCE aborts when asserts abort
  if (assert_behavior() != AssertBehavior::Abort) {
    using Catch::Matchers::ContainsSubstring;

    SECTION("indices of different ranges cannot be permuted") {
      // a_1<i_1> and a_2<i_2> span different ranges, so neither can be
      // permuted without i_1 and i_2, nor i_1 and i_2 without them
      const auto input =
          term(L"Â{i_1,i_2;a_1<i_1>,a_2<i_2>} t{a_1<i_1>,a_2<i_2>;i_1,i_2}");
      REQUIRE_THROWS_WITH(expand_A_op(input),
                          ContainsSubstring("not among its indices"));
      REQUIRE_THROWS_WITH(symmetrize_expr(input),
                          ContainsSubstring("not among its indices"));
      for (const auto method :
           {BiorthogonalizationMethod::V1, BiorthogonalizationMethod::V2})
        REQUIRE_THROWS_WITH(
            closed_shell_CC_spintrace(
                deserialize<ExprPtr>(
                    L"Â{i_1,i_2;a_1<i_1>,a_2<i_2>} f{a_1<i_1>;a_3<i_1,i_2>} "
                    L"t{a_3<i_1,i_2>,a_2<i_2>;i_1,i_2}",
                    {.def_perm_symm = Symmetry::Antisymm}),
                {.method = method}),
            ContainsSubstring("not among its indices"));
      // the protoindices are not indices of the antisymmetrizer; the
      // permutations of the symmetrizer that stands for it are checked too
      const auto input2 =
          term(L"Â{i_1,i_2;a_1<i_3>,a_2<i_4>} t{a_1<i_3>,a_2<i_4>;i_1,i_2}");
      REQUIRE_THROWS_WITH(expand_A_op(input2),
                          ContainsSubstring("not among its indices"));
      REQUIRE_THROWS_WITH(symmetrize_expr(input2),
                          ContainsSubstring("not among its indices"));
      REQUIRE_THROWS_WITH(
          expand_P_op(term(L"P̂{;a_1<i_1>,a_2<i_2>} X{a_1<i_1>;i_1} "
                           L"Y{a_2<i_2>;i_2}")),
          ContainsSubstring("not among its indices"));
      REQUIRE_THROWS_WITH(
          S_maps(term(L"Ŝ{i_1,i_2;a_1<i_1>,a_2<i_1>} X{a_1<i_1>;i_1} "
                      L"Y{a_2<i_1>;i_2}")),
          ContainsSubstring("not among its indices"));
    }

    SECTION("a term with two indices of one label is rejected") {
      REQUIRE_THROWS_WITH(
          S_maps(term(L"Ŝ{i_1,i_2;a_1<i_1>,a_2<i_2>} X{a_1<i_1>;i_1} "
                      L"Y{a_2<i_2>;i_2} Z{a_1<i_2>;a_1<i_2>}")),
          ContainsSubstring("have one label and different protoindices"));
    }
  }
}

TEST_CASE("open-shell spintrace with protoindices", "[spin]") {
  using namespace sequant;
  using namespace sequant::mbpt;

  // a_2<i_1> is summed and depends on the external i_1
  const auto input =
      deserialize<ExprPtr>(L"f{a_1<i_1>;a_2<i_1>} t{a_2<i_1>;i_1}",
                           {.def_perm_symm = Symmetry::Antisymm});
  const Index i1(L"i_1");
  const Index a1(L"a_1", {i1});
  const auto result = open_shell_spintrace(
      input, container::svector<container::svector<Index>>{{i1, a1}});
  REQUIRE(result.size() == 2);
  REQUIRE_THAT(result[0],
               EquivalentTo("f{a↑_1<i↑_1>;a↑_2<i↑_1>} t{a↑_2<i↑_1>;i↑_1}"));
  REQUIRE_THAT(result[1],
               EquivalentTo("f{a↓_1<i↓_1>;a↓_2<i↓_1>} t{a↓_2<i↓_1>;i↓_1}"));
}

TEST_CASE("protoindices take their own spins", "[spin]") {
  using namespace sequant;
  using namespace sequant::mbpt;

  // the virtuals depend on both occupieds, which have opposite spins in some
  // terms
  const auto input = deserialize<ExprPtr>(
      L"g{i_1,i_2;a_3<i_1,i_2>,a_4<i_1,i_2>} "
      L"t{a_3<i_1,i_2>,a_4<i_1,i_2>;i_1,i_2}",
      {.def_perm_symm = Symmetry::Antisymm});

  SECTION("spintrace") {
    REQUIRE_THAT(
        spintrace(input, {}, /* spinfree_index_spaces = */ false),
        EquivalentTo("2 g{i↑_1,i↑_2;a↑_1<i↑_1,i↑_2>,a↑_2<i↑_1,i↑_2>}:N-N-S "
                     "t{a↑_1<i↑_1,i↑_2>,a↑_2<i↑_1,i↑_2>;i↑_1,i↑_2}:N-N-S - "
                     "2 g{i↑_1,i↑_2;a↑_1<i↑_1,i↑_2>,a↑_2<i↑_1,i↑_2>}:N-N-S "
                     "t{a↑_1<i↑_1,i↑_2>,a↑_2<i↑_1,i↑_2>;i↑_2,i↑_1}:N-N-S + "
                     "2 g{i↓_1,i↓_2;a↓_1<i↓_1,i↓_2>,a↓_2<i↓_1,i↓_2>}:N-N-S "
                     "t{a↓_1<i↓_1,i↓_2>,a↓_2<i↓_1,i↓_2>;i↓_1,i↓_2}:N-N-S - "
                     "2 g{i↓_1,i↓_2;a↓_1<i↓_1,i↓_2>,a↓_2<i↓_1,i↓_2>}:N-N-S "
                     "t{a↓_1<i↓_1,i↓_2>,a↓_2<i↓_1,i↓_2>;i↓_2,i↓_1}:N-N-S + "
                     "4 g{i↓_1,i↑_1;a↓_1<i↑_1,i↓_1>,a↑_1<i↑_1,i↓_1>}:N-N-S "
                     "t{a↓_1<i↑_1,i↓_1>,a↑_1<i↑_1,i↓_1>;i↓_1,i↑_1}:N-N-S"));
    // the spin-free result has no trace of the spins
    REQUIRE_THAT(spintrace(input, {}),
                 EquivalentTo("8 g{i_1,i_2;a_1<i_1,i_2>,a_2<i_1,i_2>}:N-N-S "
                              "t{a_1<i_1,i_2>,a_2<i_1,i_2>;i_1,i_2}:N-N-S - "
                              "4 g{i_1,i_2;a_1<i_1,i_2>,a_2<i_1,i_2>}:N-N-S "
                              "t{a_1<i_1,i_2>,a_2<i_1,i_2>;i_2,i_1}:N-N-S"));
  }

  SECTION("open_shell_spintrace") {
    const auto result = open_shell_spintrace(input, {});
    REQUIRE(result.size() == 1);
    REQUIRE_THAT(
        result[0],
        EquivalentTo("g{i↑_1,i↑_2;a↑_1<i↑_1,i↑_2>,a↑_2<i↑_1,i↑_2>}:A-N-S "
                     "t{a↑_1<i↑_1,i↑_2>,a↑_2<i↑_1,i↑_2>;i↑_1,i↑_2}:A-N-S + "
                     "g{i↓_1,i↓_2;a↓_1<i↓_1,i↓_2>,a↓_2<i↓_1,i↓_2>}:A-N-S "
                     "t{a↓_1<i↓_1,i↓_2>,a↓_2<i↓_1,i↓_2>;i↓_1,i↓_2}:A-N-S + "
                     "4 g{i↓_1,i↑_1;a↓_1<i↑_1,i↓_1>,a↑_1<i↑_1,i↓_1>}:N-N-S "
                     "t{a↓_1<i↑_1,i↓_1>,a↑_1<i↑_1,i↓_1>;i↓_1,i↑_1}:N-N-S"));
  }

  // an index that is external in a term takes its protoindices with it
  SECTION("external indices name their protoindices") {
    if (assert_behavior() != AssertBehavior::Abort) {
      const auto f = deserialize<ExprPtr>(L"f{i_1;i_2} f{i_2;i_1}");
      const container::svector<container::svector<Index>> externals{
          {Index(L"a_1", {Index(L"i_3")})}};
      using Catch::Matchers::ContainsSubstring;
      REQUIRE_THROWS_WITH(
          open_shell_spintrace(f, externals),
          ContainsSubstring("a protoindex that is not external"));
    }
  }

  // the external virtuals depend on external occupieds of either spin
  SECTION("open_shell_CC_spintrace") {
    const Index i1(L"i_1"), i2(L"i_2"), i3(L"i_3");
    {
      const container::vector<Index> occs{i1, i2};
      const Index a1(L"a_1", occs), a2(L"a_2", occs);
      const auto result = open_shell_CC_spintrace(
          ex<Constant>(rational(1, 4)) *
          ex<Tensor>(reserved::antisymm_label(), bra{i1, i2}, ket{a1, a2},
                     Symmetry::Antisymm) *
          ex<Tensor>(L"g", bra{a1, a2}, ket{i1, i2}, Symmetry::Antisymm));
      REQUIRE(result.size() == 3);
      REQUIRE_THAT(result[1],
                   EquivalentTo("1/4 g{a↑_1<i↑_1,i↓_2>,a↓_2<i↑_1,i↓_2>;"
                                "i↑_1,i↓_2}:N-N-S"));
    }
    // rank 3: the spin-traced terms are antisymmetrized
    {
      const container::vector<Index> occs{i1, i2, i3};
      const Index a1(L"a_1", occs), a2(L"a_2", occs), a3(L"a_3", occs);
      const auto result = open_shell_CC_spintrace(
          ex<Constant>(rational(1, 36)) *
          ex<Tensor>(reserved::antisymm_label(), bra{i1, i2, i3},
                     ket{a1, a2, a3}, Symmetry::Antisymm) *
          ex<Tensor>(L"W", bra{a1, a2, a3}, ket{i1, i2, i3},
                     Symmetry::Antisymm));
      REQUIRE(result.size() == 4);
      REQUIRE_THAT(
          result[1],
          EquivalentTo("1/18 W{a↑_1<i↑_1,i↑_2,i↓_1>,a↑_2<i↑_1,i↑_2,i↓_1>,"
                       "a↓_1<i↑_1,i↑_2,i↓_1>;i↑_1,i↑_2,i↓_1}:N-N-S"));
    }
  }
}
