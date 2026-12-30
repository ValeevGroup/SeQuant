//
// Created by Eduard Valeyev on 3/23/18.
//

#include "./gwt.hpp"

#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/density.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/hash.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/op.hpp>
#include <SeQuant/core/rational.hpp>
#include <SeQuant/core/runtime.hpp>
#include <SeQuant/core/tensor_canonicalizer.hpp>
#include <SeQuant/core/utility/debug.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/nodiscard.hpp>
#include <SeQuant/core/utility/scope.hpp>
#include <SeQuant/core/utility/string.hpp>
#include <SeQuant/core/utility/timer.hpp>
#include <SeQuant/core/wick.hpp>
#include <SeQuant/domain/mbpt/convention.hpp>
#include <SeQuant/domain/mbpt/spin.hpp>
#include <SeQuant/domain/mbpt/vac_av.hpp>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "catch2_sequant.hpp"

#include <range/v3/range/conversion.hpp>
#include <range/v3/view/replace.hpp>

#include <algorithm>
#include <array>
#include <iostream>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <tuple>
#include <type_traits>
#include <vector>

namespace sequant {

// the particle-symmetric default symmetry pack `particle_symmetric` (column =
// Symm) is defined in catch2_sequant.hpp and shared across the MBPT test TUs
using namespace sequant::tests;

struct WickAccessor {};

template <>
template <>
struct WickTheorem<Statistics::FermiDirac>::access_by<WickAccessor> {
  auto compute_nontensor_wick(WickTheorem<Statistics::FermiDirac>& wick) {
    return wick.compute_nontensor_wick(false);
  }
  auto compute_contractions(WickTheorem<Statistics::FermiDirac>& wick) {
    return wick.compute_contractions(false, false);
  }
};

auto compute_nontensor_wick(WickTheorem<Statistics::FermiDirac>& wick) {
  return WickTheorem<Statistics::FermiDirac>::access_by<WickAccessor>{}
      .compute_nontensor_wick(wick);
}

/// the standard theorem's contractions under any vacuum, bypassing the
/// MultiProduct dispatch of WickTheorem::compute()
auto compute_contractions(WickTheorem<Statistics::FermiDirac>& wick) {
  return WickTheorem<Statistics::FermiDirac>::access_by<WickAccessor>{}
      .compute_contractions(wick);
}

}  // namespace sequant

#if 1
TEST_CASE("wick", "[algorithms][wick][valgrind_skip]") {
  using namespace sequant;

  Index::reset_tmp_index();

  SECTION("Op contractions") {
    // {vacuum, first, second, can contract}
    const std::vector<std::tuple<Vacuum, decltype(fann(L"i_1")),
                                 decltype(fann(L"i_1")), bool>>
        fermion_contractions{
            {Vacuum::Physical, fann(L"i_1"), fcre(L"i_2"), true},
            {Vacuum::Physical, fcre(L"i_1"), fcre(L"i_2"), false},
            {Vacuum::Physical, fcre(L"i_1"), fann(L"i_2"), false},
            {Vacuum::Physical, fann(L"i_1"), fann(L"i_2"), false},
            {Vacuum::SingleProduct, fann(L"i_1"), fcre(L"i_2"), false},
            {Vacuum::SingleProduct, fcre(L"i_1"), fcre(L"i_2"), false},
            {Vacuum::SingleProduct, fcre(L"i_1"), fann(L"i_2"), true},
            {Vacuum::SingleProduct, fann(L"i_1"), fann(L"i_2"), false},
            {Vacuum::SingleProduct, fann(L"i_1"), fcre(L"a_2"), false},
            {Vacuum::SingleProduct, fcre(L"i_1"), fcre(L"a_2"), false},
            {Vacuum::SingleProduct, fcre(L"i_1"), fann(L"a_2"), false},
            {Vacuum::SingleProduct, fann(L"i_1"), fann(L"a_2"), false},
            {Vacuum::SingleProduct, fann(L"a_1"), fcre(L"i_2"), false},
            {Vacuum::SingleProduct, fcre(L"a_1"), fcre(L"i_2"), false},
            {Vacuum::SingleProduct, fcre(L"a_1"), fann(L"i_2"), false},
            {Vacuum::SingleProduct, fann(L"a_1"), fann(L"i_2"), false},
            {Vacuum::SingleProduct, fann(L"a_1"), fcre(L"a_2"), true},
            {Vacuum::SingleProduct, fcre(L"a_1"), fcre(L"a_2"), false},
            {Vacuum::SingleProduct, fcre(L"a_1"), fann(L"a_2"), false},
            {Vacuum::SingleProduct, fann(L"a_1"), fann(L"a_2"), false},
            {Vacuum::SingleProduct, fann(L"p_1"), fcre(L"i_2"), false},
            {Vacuum::SingleProduct, fcre(L"p_1"), fcre(L"i_2"), false},
            {Vacuum::SingleProduct, fcre(L"p_1"), fann(L"i_2"), true},
            {Vacuum::SingleProduct, fann(L"p_1"), fann(L"i_2"), false},
        };
    for (const auto& [vacuum, first, second, expected] : fermion_contractions) {
      CAPTURE(static_cast<int>(vacuum), toUtf8(first.index().label()),
              toUtf8(second.index().label()));
      REQUIRE(FWickTheorem::can_contract(first, second, vacuum) == expected);
    }

    REQUIRE(BWickTheorem::can_contract(bann(L"i_1"), bcre(L"i_2"),
                                       Vacuum::Physical));
    REQUIRE(!BWickTheorem::can_contract(bcre(L"i_1"), bcre(L"i_2"),
                                        Vacuum::Physical));
    REQUIRE(!BWickTheorem::can_contract(bcre(L"i_1"), bann(L"i_2"),
                                        Vacuum::Physical));
    REQUIRE(!BWickTheorem::can_contract(bann(L"i_1"), bann(L"i_2"),
                                        Vacuum::Physical));

    // MultiProduct vacuum: i = core (vacuum-occupied), u = active
    // (reference-occupied, vacuum-unoccupied), a = virtual
    {
      auto ctx = get_default_context();
      ctx.set(mbpt::make_mr_spaces());
      ctx.set(Vacuum::MultiProduct);
      auto ctx_resetter = set_scoped_default_context(ctx);
      const auto ibr = ctx.index_basis_registry();
      const auto MP = Vacuum::MultiProduct;

      // core behaves as in SingleProduct
      REQUIRE(is_pure_qpannihilator(fcre(L"i_1"), MP, ibr));
      REQUIRE(!is_qpcreator(fcre(L"i_1"), MP, ibr));
      REQUIRE(is_pure_qpcreator(fann(L"i_1"), MP, ibr));
      REQUIRE(!is_qpannihilator(fann(L"i_1"), MP, ibr));
      // virtual behaves as in SingleProduct
      REQUIRE(is_pure_qpcreator(fcre(L"a_1"), MP, ibr));
      REQUIRE(!is_qpannihilator(fcre(L"a_1"), MP, ibr));
      REQUIRE(is_pure_qpannihilator(fann(L"a_1"), MP, ibr));
      REQUIRE(!is_qpcreator(fann(L"a_1"), MP, ibr));
      // active is both
      REQUIRE(is_pure_qpcreator(fcre(L"u_1"), MP, ibr));
      REQUIRE(is_pure_qpannihilator(fcre(L"u_1"), MP, ibr));
      REQUIRE(is_pure_qpcreator(fann(L"u_1"), MP, ibr));
      REQUIRE(is_pure_qpannihilator(fann(L"u_1"), MP, ibr));
      // general p: both, but not pure
      REQUIRE(is_qpcreator(fcre(L"p_1"), MP, ibr));
      REQUIRE(!is_pure_qpcreator(fcre(L"p_1"), MP, ibr));
      const auto p_qns = fcre(L"p_1").index().space().qns();
      REQUIRE(qpcreator_space(fcre(L"p_1"), MP, ibr) ==
              ibr->vacuum_unoccupied_space(p_qns));
      REQUIRE(qpannihilator_space(fcre(L"p_1"), MP, ibr) ==
              ibr->reference_occupied_space(p_qns));

      // contractions: only cre·ann over R and ann·cre over U
      REQUIRE(FWickTheorem::can_contract(fcre(L"i_1"), fann(L"i_2"), MP));
      REQUIRE(!FWickTheorem::can_contract(fann(L"i_1"), fcre(L"i_2"), MP));
      REQUIRE(FWickTheorem::can_contract(fann(L"a_1"), fcre(L"a_2"), MP));
      REQUIRE(!FWickTheorem::can_contract(fcre(L"a_1"), fann(L"a_2"), MP));
      REQUIRE(FWickTheorem::can_contract(fcre(L"u_1"), fann(L"u_2"), MP));
      REQUIRE(FWickTheorem::can_contract(fann(L"u_1"), fcre(L"u_2"), MP));
      REQUIRE(!FWickTheorem::can_contract(fcre(L"u_1"), fcre(L"u_2"), MP));
      REQUIRE(!FWickTheorem::can_contract(fann(L"u_1"), fann(L"u_2"), MP));
      REQUIRE(!FWickTheorem::can_contract(fcre(L"i_1"), fann(L"a_2"), MP));
      REQUIRE(!FWickTheorem::can_contract(fcre(L"u_1"), fann(L"i_2"), MP));
      REQUIRE(!FWickTheorem::can_contract(fann(L"u_1"), fcre(L"a_2"), MP));

      // bosons stay Physical-only
      if (sequant::assert_behavior() != sequant::AssertBehavior::Abort) {
        REQUIRE_THROWS_AS(
            BWickTheorem::can_contract(bann(L"i_1"), bcre(L"i_2"), MP),
            Exception);
      }
    }
  }

  SECTION("constructors") {
    REQUIRE_NOTHROW(FWickTheorem{FNOperatorSeq{}});
    REQUIRE_NOTHROW(BWickTheorem{BNOperatorSeq{}});

    {
      auto opseq1 = ex<FNOperatorSeq>(FNOperator(cre({L"i_1"}), ann({L"i_2"})),
                                      FNOperator(cre({L"i_3"}), ann({L"i_4"})),
                                      FNOperator(cre({L"i_5"}), ann({L"i_6"})));
      REQUIRE_NOTHROW(FWickTheorem{opseq1});
      auto wick1 = FWickTheorem{opseq1};

      SEQUANT_PRAGMA_CLANG(diagnostic push)
      SEQUANT_PRAGMA_CLANG(diagnostic ignored "-Wdeprecated-declarations")
      SEQUANT_PRAGMA_GCC(diagnostic push)
      SEQUANT_PRAGMA_GCC(diagnostic ignored "-Wdeprecated-declarations")

      if (get_default_context().spbasis() == SPBasis::Spinor) {
        REQUIRE_NOTHROW(wick1.spinfree(false));
        REQUIRE_THROWS_AS(wick1.spinfree(true), Exception);
      }
      if (get_default_context().spbasis() == SPBasis::Spinfree) {
        REQUIRE_NOTHROW(wick1.spinfree(true));
        REQUIRE_THROWS_AS(wick1.spinfree(false), Exception);
      }

      SEQUANT_PRAGMA_GCC(diagnostic pop)
      SEQUANT_PRAGMA_CLANG(diagnostic pop)
    }

  }  // SECTION("constructors")

  SECTION("physical vacuum") {
    constexpr Vacuum V = Vacuum::Physical;
    auto ctx = get_default_context();
    ctx.set(sequant::mbpt::make_sr_spaces());
    ctx.set(V);
    auto raii_tmp = set_scoped_default_context(ctx);

    auto switch_to_spinfree_context = detail::NoDiscard([&]() {
      auto context_sf = get_default_context();
      context_sf.set(SPBasis::Spinfree);
      return set_scoped_default_context(context_sf);
    });

    // a normal operator: no full contractions, itself otherwise
    {
      const auto nop = ex<FNOperator>(cre({L"i_1"}), ann({L"i_2"}), V);
      for (const auto& input :
           {nop, ex<Product>(ExprPtrList{nop}), nop + nop}) {
        const auto full_contractions = FWickTheorem{input->clone()}.compute();
        REQUIRE(full_contractions == ex<Constant>(0));
      }
      REQUIRE_THAT(
          FWickTheorem{nop->clone()}.full_contractions(false).compute(),
          EquivalentTo(L"a{i_2;i_1}"));
      // the unit operator is left alone
      const auto unit = ex<FNOperator>(cre(), ann(), V);
      REQUIRE(FWickTheorem{unit->clone()}.compute() == unit);
    }

    // number operator
    {
      {
        auto opseq1 = ex<FNOperatorSeq>(FNOperator(cre({L"i_1"}), ann()),
                                        FNOperator(cre(), ann({L"i_2"})));
        auto wick1 = FWickTheorem{opseq1};
        REQUIRE_NOTHROW(wick1.compute());
        // full contractions = null (N is already in normal form)
        auto full_contractions = FWickTheorem{opseq1}.compute();
        REQUIRE(full_contractions->is<Constant>());
        REQUIRE(full_contractions->as<Constant>().value<int>() == 0);
        // partial contractions = N
        auto partial_contractions =
            FWickTheorem{opseq1}.full_contractions(false).compute();
        REQUIRE_THAT(partial_contractions, EquivalentTo(L"a{i_2;i_1}"));
      }
      {
        auto opseq1 = ex<BNOperatorSeq>(BNOperator(cre({L"i_1"}), ann()),
                                        BNOperator(cre(), ann({L"i_2"})));
        auto wick1 = BWickTheorem{opseq1};
        REQUIRE_NOTHROW(wick1.compute());
        // full contractions = null
        auto full_contractions = BWickTheorem{opseq1}.compute();
        REQUIRE(full_contractions->is<Constant>());
        REQUIRE(full_contractions->as<Constant>().value<int>() == 0);
        // partial contractions = N
        auto partial_contractions =
            BWickTheorem{opseq1}.full_contractions(false).compute();
        REQUIRE_THAT(partial_contractions, EquivalentTo(L"b{i_2;i_1}"));
      }
    }

    // hole number operator
    {
      {
        auto opseq1 = ex<FNOperatorSeq>(FNOperator(cre({}), ann({L"i_1"})),
                                        FNOperator(cre({L"i_2"}), ann({})));
        auto wick1 = FWickTheorem{opseq1};
        REQUIRE_NOTHROW(wick1.compute());
        // full contractions = delta
        auto full_contractions = FWickTheorem{opseq1}.compute();
        REQUIRE_THAT(full_contractions, EquivalentTo(L"δ{i_1;i_2}"));
        // partial contractions = delta - N
        auto partial_contractions =
            FWickTheorem{opseq1}.full_contractions(false).compute();
        // std::wcout << "partial_contractions=" <<
        // to_latex(partial_contractions) << std::endl;
        REQUIRE_THAT(partial_contractions,
                     EquivalentTo(L"δ{i_1;i_2} - a{i_1;i_2}"));
      }
      {
        auto opseq1 = ex<BNOperatorSeq>(BNOperator(cre({}), ann({L"i_1"})),
                                        BNOperator(cre({L"i_2"}), ann({})));
        auto wick1 = BWickTheorem{opseq1};
        REQUIRE_NOTHROW(wick1.compute());
        // full contractions = delta
        auto full_contractions = BWickTheorem{opseq1}.compute();
        REQUIRE_THAT(full_contractions, EquivalentTo(L"δ{i_1;i_2}"));
        // partial contractions = delta + N
        auto partial_contractions =
            BWickTheorem{opseq1}.full_contractions(false).compute();
        // std::wcout << "partial_contractions=" <<
        // to_latex(partial_contractions) << std::endl;
        REQUIRE_THAT(partial_contractions,
                     EquivalentTo(L"δ{i_1;i_2} + b{i_1;i_2}"));
      }
    }

    // requested connections exclude the uncontracted term also when the
    // operators are given directly rather than as an expression
    {
      auto opseq1 = ex<FNOperatorSeq>(FNOperator(cre(), ann({L"i_1"})),
                                      FNOperator(cre({L"i_2"}), ann()));
      auto full_contractions = FWickTheorem{opseq1}.compute();
      REQUIRE_FALSE(full_contractions->is<Constant>());
      auto connected_contractions = FWickTheorem{opseq1}
                                        .full_contractions(false)
                                        .set_nop_connections({{0, 1}})
                                        .compute();
      REQUIRE_THAT(connected_contractions, EquivalentTo(full_contractions));
    }

    // connections of an expression input are processed by compute(); a later
    // call replaces the earlier one
    {
      const auto expr = ex<Tensor>(L"f", bra{L"i_1"}, ket{L"i_2"}) *
                        ex<FNOperator>(cre({L"i_1"}), ann({L"i_2"})) *
                        ex<Tensor>(L"f", bra{L"i_3"}, ket{L"i_4"}) *
                        ex<FNOperator>(cre({L"i_3"}), ann({L"i_4"}));
      auto contractions = [&expr](bool connect, bool twice) {
        auto wick = FWickTheorem{expr};
        wick.full_contractions(false);
        if (connect) wick.set_nop_connections({{0, 1}});
        if (twice) wick.set_nop_connections({{0, 1}});
        return wick.compute();
      };
      const auto connected = contractions(true, false);
      REQUIRE_THAT(connected, !EquivalentTo(contractions(false, false)));
      REQUIRE_THAT(contractions(true, true), EquivalentTo(connected));
    }

    // general string of creators/annihilators, from Nick Mayhall
    {
      // sequence of individual ops; i_1 appears twice, hence every index is
      // named to keep it external
      const auto ops = {fann("i_1"), fcre("i_2"), fcre("i_3"),
                        fann("i_4"), fann("i_5"), fcre("i_1")};
      auto scope = scoped_canonicalize_options(
          CanonicalizeOptions::default_options().copy_and_set(
              container::set<Index>{Index{L"i_1"}, Index{L"i_2"}, Index{L"i_3"},
                                    Index{L"i_4"}, Index{L"i_5"}}));
      REQUIRE_NOTHROW(FWickTheorem(ops));
      FWickTheorem w(ops);
      REQUIRE_NOTHROW(w.full_contractions(false).compute());
      auto partial_contractions =
          FWickTheorem{ops}.full_contractions(false).compute();
      REQUIRE_THAT(
          partial_contractions,
          EquivalentTo(
              L"- δ{i_1;i_2} * a{i_4,i_5;i_3,i_1} - δ{i_1;i_2} * δ{i_4;i_1} * "
              L"a{i_5;i_3} + δ{i_1;i_2} * δ{i_5;i_1} * a{i_4;i_3} + δ{i_1;i_3} "
              L"* a{i_4,i_5;i_2,i_1} + δ{i_1;i_3} * δ{i_4;i_1} * a{i_5;i_2} - "
              L"δ{i_1;i_3} * δ{i_5;i_1} * a{i_4;i_2} - a{i_4,i_5;i_2,i_3} + "
              L"δ{i_4;i_1} * a{i_1,i_5;i_2,i_3} - δ{i_5;i_1} * "
              L"a{i_1,i_4;i_2,i_3} + a{i_1,i_4,i_5;i_2,i_3,i_1}"));
    }

    // three 1-body operators
    {
      auto opseq1 = ex<FNOperatorSeq>(FNOperator(cre({L"i_1"}), ann({L"i_2"})),
                                      FNOperator(cre({L"i_3"}), ann({L"i_4"})),
                                      FNOperator(cre({L"i_5"}), ann({L"i_6"})));
      auto wick1 = FWickTheorem{opseq1};
      REQUIRE_NOTHROW(wick1.compute());
      auto result = FWickTheorem{opseq1}.compute();
      REQUIRE(result->is<Constant>());
      REQUIRE(result->as<Constant>().value<int>() == 0);
    }

    // two 2-body operators
    {
      auto opseq =
          ex<FNOperatorSeq>(FNOperator(cre({}), ann({L"i_1", L"i_2"})),
                            FNOperator(cre({L"i_3", L"i_4"}), ann({})));
      auto wick = FWickTheorem{opseq};
      REQUIRE_NOTHROW(wick.compute());
      auto result = wick.compute();
      REQUIRE(result->is<Sum>());
      REQUIRE(result->size() == 2);
    }

    // two 3-body operators
    {
      auto opseq =
          ex<FNOperatorSeq>(FNOperator(cre({}), ann({L"i_1", L"i_2", L"i_3"})),
                            FNOperator(cre({L"i_4", L"i_5", L"i_6"}), ann({})));
      auto wick = FWickTheorem{opseq};
      REQUIRE_NOTHROW(wick.compute());
      auto result = wick.compute();
      REQUIRE(result->is<Sum>());
      REQUIRE(result->size() == 6);
    }

    // two 4-body operators
    {
      auto opseq = ex<FNOperatorSeq>(
          FNOperator(cre({}), ann({L"i_1", L"i_2", L"i_3", L"i_4"})),
          FNOperator(cre({L"i_5", L"i_6", L"i_7", L"i_8"}), ann({})));
      auto wick = FWickTheorem{opseq};
      REQUIRE_NOTHROW(wick.compute());
      auto result = wick.compute();
      REQUIRE(result->is<Sum>());
      REQUIRE(result->size() == 24);
    }

    // 1/2 * 1 * 1/2 body ops, full contraction
    {
      auto opseq = ex<FNOperatorSeq>(FNOperator(cre({}), ann({L"i_1"})),
                                     FNOperator(cre({L"i_2"}), ann({L"i_3"})),
                                     FNOperator(cre({L"i_4"}), ann({})));
      auto wick = FWickTheorem{opseq};
      REQUIRE_NOTHROW(wick.compute());
      auto result = wick.compute();
      REQUIRE(result->is<Product>());
      REQUIRE(result->size() == 2);  // product of 2 terms
    }

    // 1/2 * 1 * 1/2 body ops, partial contraction
    {
      auto opseq = ex<FNOperatorSeq>(FNOperator(cre({}), ann({L"i_1"})),
                                     FNOperator(cre({L"i_2"}), ann({L"i_3"})),
                                     FNOperator(cre({L"i_4"}), ann({})));
      auto wick = FWickTheorem{opseq};
      REQUIRE_NOTHROW(wick.full_contractions(false).compute());
      auto result = wick.full_contractions(false).compute();
      REQUIRE(result->is<Sum>());
      REQUIRE(result->size() == 5);
      REQUIRE_THAT(
          result,
          EquivalentTo(L"- a{i_1;i_2} * δ{i_3;i_4} - a{i_3;i_4} * δ{i_1;i_2} + "
                       L"a{i_3;i_2} * δ{i_1;i_4} + a{i_1,i_3;i_2,i_4} + "
                       L"δ{i_1;i_2} * δ{i_3;i_4}"));
    }

    // three 1-body operators, partial contraction
    {
      auto opseq1 = ex<FNOperatorSeq>(FNOperator(cre({L"i_1"}), ann({L"i_2"})),
                                      FNOperator(cre({L"i_3"}), ann({L"i_4"})),
                                      FNOperator(cre({L"i_5"}), ann({L"i_6"})));
      auto wick1 = FWickTheorem{opseq1};
      REQUIRE_NOTHROW(wick1.full_contractions(false).compute());
      auto result = FWickTheorem{opseq1}.full_contractions(false).compute();
      REQUIRE(result->is<Sum>());
      REQUIRE(result->size() == 5);
      REQUIRE_THAT(
          result,
          EquivalentTo(
              L"a{i_6;i_1} * δ{i_2;i_3} * δ{i_4;i_5} - a{i_6,i_2;i_1,i_3} * "
              L"δ{i_4;i_5} + a{i_2,i_4,i_6;i_1,i_3,i_5} + a{i_6,i_4;i_1,i_3} * "
              L"δ{i_2;i_5} - a{i_6,i_4;i_1,i_5} * δ{i_2;i_3}"));
    }

    // two 2-body operators, partial contraction: Eq. 9b of DOI 10.1063/1.474405
    {
      auto opseq = ex<FNOperatorSeq>(
          FNOperator(cre({L"i_1", L"i_2"}), ann({L"i_3", L"i_4"})),
          FNOperator(cre({L"i_5", L"i_6"}), ann({L"i_7", L"i_8"})));
      auto wick = FWickTheorem{opseq};
      REQUIRE_NOTHROW(wick.full_contractions(false).compute());
      auto result = wick.full_contractions(false).compute();
      auto result_latex = to_latex(result);
      REQUIRE(result->is<Sum>());
      REQUIRE(result->size() == 7);
      REQUIRE_THAT(
          result,
          EquivalentTo(
              L"a{i_8,i_7,i_4;i_1,i_5,i_2} * δ{i_3;i_6} + "
              L"a{i_3,i_4,i_7,i_8;i_1,i_2,i_5,i_6} + a{i_8,i_7;i_1,i_2} * "
              L"δ{i_3;i_6} * δ{i_4;i_5} + a{i_8,i_7,i_4;i_6,i_1,i_2} * "
              L"δ{i_3;i_5} + a{i_8,i_3,i_7;i_1,i_5,i_2} * δ{i_4;i_6} + "
              L"a{i_8,i_3,i_7;i_6,i_1,i_2} * δ{i_4;i_5} - a{i_8,i_7;i_1,i_2} * "
              L"δ{i_3;i_5} * δ{i_4;i_6}"));

      // we use this example in the paper, both as bare ops and contracted with
      // scalars to make all indices dummy and the topological optimizations
      // kicking in ... see if the paper's explanation of how
      // topology works is correct
      {
        auto expr =
            ex<Tensor>(L"g", bra{L"i_1", L"i_2"}, ket{L"i_3", L"i_4"},
                       Symmetry::Antisymm) *
            ex<FNOperator>(cre({L"i_1", L"i_2"}), ann({L"i_3", L"i_4"})) *
            ex<Tensor>(L"g", bra{L"i_5", L"i_6"}, ket{L"i_7", L"i_8"},
                       Symmetry::Antisymm) *
            ex<FNOperator>(cre({L"i_5", L"i_6"}), ann({L"i_7", L"i_8"}));
        auto wick = FWickTheorem{expr};

        // first with topology utilization
        REQUIRE_NOTHROW(
            wick.full_contractions(false).use_topology(true).compute());
        wick.stats().reset();
        auto result =
            wick.full_contractions(false).use_topology(true).compute();
        result->rapid_canonicalize();
        REQUIRE(result->is<Sum>());
        REQUIRE(result->size() == 3);
        REQUIRE(wick.stats().num_attempted_contractions == 2);
        REQUIRE(wick.stats().num_useful_contractions == 3);
        auto result_latex_w_topology = to_latex(result);

        // now without topology
        wick = FWickTheorem{expr};
        REQUIRE_NOTHROW(
            wick.full_contractions(false).use_topology(false).compute());
        wick.stats().reset();
        result = wick.full_contractions(false).use_topology(false).compute();
        result->rapid_canonicalize();
        REQUIRE(result->is<Sum>());
        REQUIRE(result->size() == 3);
        REQUIRE(wick.stats().num_attempted_contractions == 6);
        REQUIRE(wick.stats().num_useful_contractions == 8);
        auto result_latex_wo_topology = to_latex(result);
        REQUIRE(result_latex_wo_topology == result_latex_w_topology);
      }

      // if Wick's theorem's result is in "canonical" (columns-matching-inputs
      // ... this is what Kutzelnigg calls generalized Wick's theorem) it works
      // same for spinor and spinfree basis for physical vacuum
      auto raii_tmp = switch_to_spinfree_context();
      REQUIRE_NOTHROW(wick.full_contractions(false).compute());
      auto result_sf = wick.full_contractions(false).compute();
      auto result_sf_latex = to_latex(result_sf);
      REQUIRE(result->is<Sum>());
      REQUIRE(result->size() == 7);
      auto result_sf_latex_with_E_replaced_by_a =
          result_sf_latex | ranges::views::replace(L'E', L'a') |
          ranges::to<std::wstring>();
      REQUIRE(result_latex == result_sf_latex_with_E_replaced_by_a);
    }

    // use_topology treats two ops as equivalent only if swapping them alone
    // is a symmetry, not merely if some symmetry maps one to the other
    {
      // @return the results with use_topology off and on
      auto compute = [](const ExprPtr& expr) {
        std::array<ExprPtr, 2> result;
        for (const bool top : {false, true}) {
          FWickTheorem wick{expr->clone()};
          result[top] = wick.use_topology(top).compute();
        }
        REQUIRE(simplify(result[1] - result[0]) == ex<Constant>(0));
        return result;
      };
      auto nop = [](IndexList c, IndexList a) {
        return ex<FNOperator>(cre(c), ann(a), Vacuum::Physical);
      };
      // a†_p1 and a†_p2 are attached to distinct, equivalent tensors
      auto X = [](std::wstring_view b, std::wstring_view k) {
        return ex<Tensor>(L"X", bra{b}, ket{k}, Symmetry::Nonsymm);
      };
      auto x_result =
          compute(X(L"p_1", L"p_3") * X(L"p_2", L"p_4") * nop({}, {L"p_3"}) *
                  nop({}, {L"p_4"}) * nop({L"p_1", L"p_2"}, {}));
      REQUIRE_THAT(x_result[1],
                   EquivalentTo(X(L"p_1", L"p_2") * X(L"p_2", L"p_1") -
                                X(L"p_1", L"p_1") * X(L"p_2", L"p_2")));
      // the columns of h are only interchangeable together
      auto h = [](IndexList b, IndexList k) {
        return ex<Tensor>(L"h", bra(b), ket(k), Symmetry::Nonsymm,
                          BraKetSymmetry::Nonsymm, ColumnSymmetry::Symm);
      };
      auto h_result = compute(
          nop({}, {L"p_5", L"p_6"}) * h({L"p_1", L"p_2"}, {L"p_3", L"p_4"}) *
          nop({L"p_1", L"p_2"}, {L"p_3", L"p_4"}) * nop({L"p_7", L"p_8"}, {}));
      REQUIRE_THAT(h_result[1],
                   EquivalentTo(h({L"p_5", L"p_6"}, {L"p_7", L"p_8"}) -
                                h({L"p_5", L"p_6"}, {L"p_8", L"p_7"}) -
                                h({L"p_6", L"p_5"}, {L"p_7", L"p_8"}) +
                                h({L"p_6", L"p_5"}, {L"p_8", L"p_7"})));
      // p_1 and p_2 are each shared by two operators
      compute(nop({}, {L"p_1", L"p_2"}) * nop({L"p_1", L"p_2"}, {}));
    }

    // an index-free factor does not take part in the topology analysis
    {
      auto expr = ex<Variable>(L"c") *
                  ex<Tensor>(L"g", bra{L"i_1", L"i_2"}, ket{L"i_3", L"i_4"},
                             Symmetry::Antisymm) *
                  ex<FNOperator>(cre({L"i_1", L"i_2"}), ann({L"i_3", L"i_4"})) *
                  ex<Tensor>(L"g", bra{L"i_5", L"i_6"}, ket{L"i_7", L"i_8"},
                             Symmetry::Antisymm) *
                  ex<FNOperator>(cre({L"i_5", L"i_6"}), ann({L"i_7", L"i_8"}));
      std::array<ExprPtr, 2> result;
      std::array<std::size_t, 2> attempted;
      for (const bool top : {false, true}) {
        FWickTheorem wick{expr->clone()};
        REQUIRE_NOTHROW(
            result[top] =
                wick.full_contractions(false).use_topology(top).compute());
        attempted[top] = wick.stats().num_attempted_contractions;
      }
      REQUIRE(simplify(result[1] - result[0]) == ex<Constant>(0));
      REQUIRE(attempted[1] < attempted[0]);
    }

  }  // SECTION("physical vacuum")

  SECTION("fermi vacuum") {
    // default vacuum is already spin-orbital Fermi vacuum

    auto switch_to_spinfree_context = detail::NoDiscard([&]() {
      auto context_sf = get_default_context();
      context_sf.set(SPBasis::Spinfree);
      return set_scoped_default_context(context_sf);
    });

    // two (pure qp) 1-body operators
    {
      auto opseq = ex<FNOperatorSeq>(FNOperator(cre({L"i_1"}), ann({L"a_1"})),
                                     FNOperator(cre({L"a_2"}), ann({L"i_2"})));
      auto wick = FWickTheorem{opseq};
      REQUIRE_NOTHROW(wick.compute());
      auto result = wick.compute();
      REQUIRE(result->is<Product>());
      REQUIRE(result->size() == 2);  // product of 2 terms

      // spin-free result is simply twice the spin-orbital result
      auto raii_tmp = switch_to_spinfree_context();
      auto result_sf = wick.compute();
      REQUIRE(simplify(result_sf - result * ex<Constant>(2)) ==
              ex<Constant>(0));
    }

    // two (pure qp) N-nonconserving 2-body operators
    {
      auto opseq =
          ex<FNOperatorSeq>(FNOperator(cre({L"i_1", L"i_2"}), ann({L"a_1"})),
                            FNOperator(cre({L"a_2"}), ann({L"i_3", L"i_4"})));
      auto wick = FWickTheorem{opseq};
      REQUIRE_NOTHROW(wick.compute());
      auto result = wick.compute();
      REQUIRE(result->is<Sum>());
      REQUIRE(result->size() == 2);
    }

    // two general 1-body operators
    {
      auto opseq = ex<FNOperatorSeq>(FNOperator(cre({L"p_1"}), ann({L"p_2"})),
                                     FNOperator(cre({L"p_3"}), ann({L"p_4"})));
      auto wick = FWickTheorem{opseq};
      REQUIRE_NOTHROW(wick.compute());
      auto result = wick.compute();
      REQUIRE(result->is<Product>());
      REQUIRE_THAT(
          result,
          EquivalentTo(L"δ{p_4;m_1} * δ{m_1;p_1} * δ{p_2;e_1} * δ{e_1;p_3}"));
    }
    // two general 1-body operators, partial contractions: Eq. 21a of
    // DOI 10.1063/1.474405
    {
      auto opseq = ex<FNOperatorSeq>(FNOperator(cre({L"p_1"}), ann({L"p_2"})),
                                     FNOperator(cre({L"p_3"}), ann({L"p_4"})));
      auto wick = FWickTheorem{opseq};
      REQUIRE_NOTHROW(wick.full_contractions(false).compute());
      auto result = wick.full_contractions(false).compute();
      REQUIRE(result->is<Sum>());
      REQUIRE(result->size() == 4);
      REQUIRE(
          4 ==
          GWT({1, 1}, /* full_contractions_only = */ false).result().size());
      REQUIRE_THAT(
          result,
          EquivalentTo(L"- δ{p_4;m_1} * δ{m_1;p_1} * ã{p_2;p_3} + δ{p_4;m_1} * "
                       L"δ{m_1;p_1} * δ{p_2;e_1} * δ{e_1;p_3} + δ{p_2;e_1} * "
                       L"δ{e_1;p_3} * ã{p_4;p_1} + ã{p_2,p_4;p_1,p_3}"));
    }

    // two (pure qp) 2-body operators
    {
      auto opseq = ex<FNOperatorSeq>(
          FNOperator(cre({L"i_1", L"i_2"}), ann({L"a_1", L"a_2"})),
          FNOperator(cre({L"a_3", L"a_4"}), ann({L"i_3", L"i_4"})));
      auto wick = FWickTheorem{opseq};
      REQUIRE_NOTHROW(wick.compute());
      auto result = wick.compute();
      auto result_latex = to_latex(result);
      // std::wcout << "<" << to_latex(opseq) << "> = " << result_latex <<
      // std::endl;
      REQUIRE(result->is<Sum>());
      REQUIRE(result->size() == 4);
      REQUIRE_THAT(
          result,
          EquivalentTo(L"δ{i_4;i_1} * δ{i_3;i_2} * δ{a_2;a_3} * δ{a_1;a_4} - "
                       L"δ{i_4;i_1} * δ{i_3;i_2} * δ{a_2;a_4} * δ{a_1;a_3} - "
                       L"δ{i_3;i_1} * δ{i_4;i_2} * δ{a_2;a_3} * δ{a_1;a_4} + "
                       L"δ{i_3;i_1} * δ{i_4;i_2} * δ{a_2;a_4} * δ{a_1;a_3}"));

      // in spin-free result first and fourth terms are multiplied by 4, second
      // and third terms multiplied by 2
      auto raii_tmp = switch_to_spinfree_context();
      auto result_sf = wick.compute();
      auto result_sf_latex = to_latex(result_sf);
      //     std::wcout << "<" << to_latex(opseq) << "> = " <<
      //     to_latex(result_sf)
      //     << std::endl;
      REQUIRE(result_sf->is<Sum>());
      REQUIRE(result_sf->size() == 4);
      REQUIRE_THAT(
          result_sf,
          EquivalentTo(L"4 δ{i_4;i_1} * δ{i_3;i_2} * δ{a_2;a_3} * δ{a_1;a_4} - "
                       L"2 δ{i_4;i_1} * δ{i_3;i_2} * δ{a_2;a_4} * δ{a_1;a_3} - "
                       L"2 δ{i_3;i_1} * δ{i_4;i_2} * δ{a_2;a_3} * δ{a_1;a_4} + "
                       L"4 δ{i_3;i_1} * δ{i_4;i_2} * δ{a_2;a_4} * δ{a_1;a_3}"));
    }
    // two (pure qp) 3-body operators
    {
      auto opseq = ex<FNOperatorSeq>(FNOperator(cre({L"i_1", L"i_2", L"i_3"}),
                                                ann({L"a_1", L"a_2", L"a_3"})),
                                     FNOperator(cre({L"a_4", L"a_5", L"a_6"}),
                                                ann({L"i_4", L"i_5", L"i_6"})));
      auto wick = FWickTheorem{opseq};
      REQUIRE_NOTHROW(wick.compute());
      auto result = wick.compute();
      REQUIRE(result->is<Sum>());
      REQUIRE(result->size() == 36);
    }

    // one general 1-body operator + one general 2-body operator, partial
    // contraction: Eq. 9 of DOI 10.1063/1.474405
    {
      auto opseq = ex<FNOperatorSeq>(
          FNOperator(cre({L"p_1"}), ann({L"p_2"})),
          FNOperator(cre({L"p_3", L"p_4"}), ann({L"p_5", L"p_6"})));
      auto wick = FWickTheorem{opseq};
      REQUIRE_NOTHROW(wick.full_contractions(false).compute());
      auto result = wick.full_contractions(false).compute();
      REQUIRE(result->is<Sum>());
      REQUIRE(result->size() == 9);
      REQUIRE(
          9 ==
          GWT({1, 2}, /* full_contractions_only = */ false).result().size());
    }

    // two general 2-body operators
    {
      auto opseq = ex<FNOperatorSeq>(
          FNOperator(cre({L"p_1", L"p_2"}), ann({L"p_3", L"p_4"})),
          FNOperator(cre({L"p_5", L"p_6"}), ann({L"p_7", L"p_8"})));
      auto wick = FWickTheorem{opseq};
      REQUIRE_NOTHROW(wick.compute());
      auto result = wick.compute();
      REQUIRE(result->is<Sum>());
      REQUIRE(result->size() == 4);
      REQUIRE(4 == GWT({2, 2}).result().size());
    }
    // two general 2-body operators, partial contractions: Eqs. 22 of
    // DOI 10.1063/1.474405
    {
      auto opseq = ex<FNOperatorSeq>(
          FNOperator(cre({L"p_1", L"p_2"}), ann({L"p_3", L"p_4"})),
          FNOperator(cre({L"p_5", L"p_6"}), ann({L"p_7", L"p_8"})));
      auto wick = FWickTheorem{opseq};
      REQUIRE_NOTHROW(wick.full_contractions(false).compute());
      auto result = wick.full_contractions(false).compute();
      REQUIRE(result->is<Sum>());
      REQUIRE(result->size() == 49);  // the MK paper only gives 47 terms,
                                      // misses the 2 double-hole contractions
      REQUIRE(
          49 ==
          GWT({2, 2}, /* full_contractions_only = */ false).result().size());
    }
    // one general 2-body operator and one 2-body excitation operator
    {
      auto opseq = ex<FNOperatorSeq>(
          FNOperator(cre({L"p_1", L"p_2"}), ann({L"p_3", L"p_4"})),
          FNOperator(cre({L"a_3", L"a_4"}), ann({L"i_3", L"i_4"})));
      auto wick = FWickTheorem{opseq};
      REQUIRE_NOTHROW(wick.compute());
      auto result = wick.compute();
      // std::wcout << "<" << to_latex(opseq) << "> = " << to_latex(result)
      //            << std::endl;
      REQUIRE(result->is<Sum>());
      REQUIRE(result->size() == 4);
      REQUIRE_THAT(
          result,
          EquivalentTo(L"δ{i_4;p_1} * δ{i_3;p_2} * δ{p_4;a_3} * δ{p_3;a_4} - "
                       L"δ{i_4;p_1} * δ{i_3;p_2} * δ{p_4;a_4} * δ{p_3;a_3} - "
                       L"δ{i_3;p_1} * δ{i_4;p_2} * δ{p_4;a_3} * δ{p_3;a_4} + "
                       L"δ{i_3;p_1} * δ{i_4;p_2} * δ{p_4;a_4} * δ{p_3;a_3}"));

      // in spin-free result first and fourth terms are multiplied by 4, second
      // and third terms multiplied by 2
      auto raii_tmp = switch_to_spinfree_context();
      auto result_sf = wick.compute();
      auto result_sf_latex = to_latex(result_sf);
      //     std::wcout << "<" << to_latex(opseq) << "> = " <<
      //     to_latex(result_sf)
      //     << std::endl;
      REQUIRE(result_sf->is<Sum>());
      REQUIRE(result_sf->size() == 4);
      REQUIRE_THAT(
          result_sf,
          EquivalentTo(L"4 δ{i_4;p_1} * δ{i_3;p_2} * δ{p_4;a_3} * δ{p_3;a_4} - "
                       L"2 δ{i_4;p_1} * δ{i_3;p_2} * δ{p_4;a_4} * δ{p_3;a_3} - "
                       L"2 δ{i_3;p_1} * δ{i_4;p_2} * δ{p_4;a_3} * δ{p_3;a_4} + "
                       L"4 δ{i_3;p_1} * δ{i_4;p_2} * δ{p_4;a_4} * δ{p_3;a_3}"));
    }

    // two general 3-body operators
    {
      auto opseq =
          ex<FNOperatorSeq>(FNOperator(cre({L"p_1", L"p_2", L"p_3"}),
                                       ann({L"p_4", L"p_5", L"p_6"})),
                            FNOperator(cre({L"p_7", L"p_8", L"p_9"}),
                                       ann({L"p_10", L"p_11", L"p_12"})));
      auto wick = FWickTheorem{opseq};
      REQUIRE_NOTHROW(wick.compute());
      auto result = wick.compute();
      REQUIRE(result->is<Sum>());
      REQUIRE(result->size() == 36);
      REQUIRE(36 == GWT({3, 3}).result().size());
    }

    // two N-nonconserving operators
    {
      auto opseq = ex<FNOperatorSeq>(
          FNOperator(cre({L"p_1", L"p_2", L"p_3"}), ann({L"p_4", L"p_5"})),
          FNOperator(cre({L"p_7", L"p_8"}), ann({L"p_10", L"p_11", L"p_12"})));
      auto wick = FWickTheorem{opseq};
      REQUIRE_NOTHROW(wick.compute());
      auto result = wick.compute();
      REQUIRE(result->is<Sum>());
      REQUIRE(result->size() == 12);
    }

    // more N-nonconserving operators
    {
      auto input =
          ex<FNOperator>(cre({L"i_1"}), ann(L"a_3", L"a_4")) *
          (ex<Constant>(rational{1, 4}) *
           ex<Tensor>(L"g", bra{L"p_1", L"p_2"}, ket{L"p_3", L"p_4"},
                      Symmetry::Antisymm) *
           ex<FNOperator>(cre({L"p_1", L"p_2"}), ann({L"p_3", L"p_4"}))) *
          ex<FNOperator>(cre({L"a_2"}), ann({}));
      // the external indices are the context's named indices
      auto scope = scoped_canonicalize_options(
          CanonicalizeOptions::default_options().copy_and_set(
              container::set<Index>{Index(L"i_1"), Index(L"a_3"), Index(L"a_4"),
                                    Index(L"a_2")}));
      auto wick = FWickTheorem{input};
      wick.use_topology(true);
      ExprPtr result;
      REQUIRE_NOTHROW(result = wick.compute());
      // std::wcout << "result = " << to_latex(result) << std::endl;
      REQUIRE(to_latex(result) == L"{\\bar{g}^{{a_2}{i_1}}_{{a_3}{a_4}}}");
      auto rapid = scoped_canonicalize_options(
          CanonicalizeOptions::default_options().copy_and_set(
              CanonicalizationMethod::Rapid));
      canonicalize(result);
      REQUIRE(to_latex(result) == L"{{-}{\\bar{g}^{{i_1}{a_2}}_{{a_3}{a_4}}}}");
    }

    // general string of creators/annihilators, from Nick Mayhall
    {
      // sequence of individual ops
      const auto ops = {fann("p_1"), fcre("p_2"), fcre("p_3"),
                        fann("p_4"), fann("p_5"), fcre("p_1")};
      REQUIRE_NOTHROW(FWickTheorem(ops));
      FWickTheorem w(ops);
      REQUIRE_NOTHROW(w.full_contractions(false).compute());
      auto partial_contractions =
          FWickTheorem{ops}.full_contractions(false).compute();
      REQUIRE(partial_contractions.is<Sum>());
      REQUIRE(partial_contractions.as<Sum>().size() == 34);
      // REQUIRE(
      //       to_latex(partial_contractions) ==
      //       L"{ \\bigl( -
      //       {{s^{{e_{133}}}_{{p_1}}}{s^{{p_2}}_{{e_{133}}}}{\\tilde{a}^{{p_3}{p_1}}_{{p_4}{p_5}}}}
      //       -
      //       {{s^{{e_{133}}}_{{p_1}}}{s^{{p_2}}_{{e_{133}}}}{s^{{p_3}}_{{m_{134}}}}{s^{{m_{134}}}_{{p_4}}}{\\tilde{a}^{{p_1}}_{{p_5}}}}
      //       +
      //       {{s^{{e_{133}}}_{{p_1}}}{s^{{p_2}}_{{e_{133}}}}{s^{{p_3}}_{{m_{134}}}}{s^{{m_{134}}}_{{p_4}}}{s^{{e_{135}}}_{{p_5}}}{s^{{p_1}}_{{e_{135}}}}}
      //       +
      //       {{s^{{e_{133}}}_{{p_1}}}{s^{{p_2}}_{{e_{133}}}}{s^{{p_3}}_{{m_{136}}}}{s^{{m_{136}}}_{{p_5}}}{\\tilde{a}^{{p_1}}_{{p_4}}}}
      //       -
      //       {{s^{{e_{133}}}_{{p_1}}}{s^{{p_2}}_{{e_{133}}}}{s^{{p_3}}_{{m_{136}}}}{s^{{m_{136}}}_{{p_5}}}{s^{{e_{137}}}_{{p_4}}}{s^{{p_1}}_{{e_{137}}}}}
      //       -
      //       {{s^{{e_{133}}}_{{p_1}}}{s^{{p_2}}_{{e_{133}}}}{s^{{e_{138}}}_{{p_4}}}{s^{{p_1}}_{{e_{138}}}}{\\tilde{a}^{{p_3}}_{{p_5}}}}
      //       +
      //       {{s^{{e_{133}}}_{{p_1}}}{s^{{p_2}}_{{e_{133}}}}{s^{{e_{139}}}_{{p_5}}}{s^{{p_1}}_{{e_{139}}}}{\\tilde{a}^{{p_3}}_{{p_4}}}}
      //       +
      //       {{s^{{e_{140}}}_{{p_1}}}{s^{{p_3}}_{{e_{140}}}}{\\tilde{a}^{{p_2}{p_1}}_{{p_4}{p_5}}}}
      //       +
      //       {{s^{{e_{140}}}_{{p_1}}}{s^{{p_3}}_{{e_{140}}}}{s^{{p_2}}_{{m_{141}}}}{s^{{m_{141}}}_{{p_4}}}{\\tilde{a}^{{p_1}}_{{p_5}}}}
      //       -
      //       {{s^{{e_{140}}}_{{p_1}}}{s^{{p_3}}_{{e_{140}}}}{s^{{p_2}}_{{m_{141}}}}{s^{{m_{141}}}_{{p_4}}}{s^{{e_{142}}}_{{p_5}}}{s^{{p_1}}_{{e_{142}}}}}
      //       -
      //       {{s^{{e_{140}}}_{{p_1}}}{s^{{p_3}}_{{e_{140}}}}{s^{{p_2}}_{{m_{143}}}}{s^{{m_{143}}}_{{p_5}}}{\\tilde{a}^{{p_1}}_{{p_4}}}}
      //       +
      //       {{s^{{e_{140}}}_{{p_1}}}{s^{{p_3}}_{{e_{140}}}}{s^{{p_2}}_{{m_{143}}}}{s^{{m_{143}}}_{{p_5}}}{s^{{e_{144}}}_{{p_4}}}{s^{{p_1}}_{{e_{144}}}}}
      //       +
      //       {{s^{{e_{140}}}_{{p_1}}}{s^{{p_3}}_{{e_{140}}}}{s^{{e_{145}}}_{{p_4}}}{s^{{p_1}}_{{e_{145}}}}{\\tilde{a}^{{p_2}}_{{p_5}}}}
      //       -
      //       {{s^{{e_{140}}}_{{p_1}}}{s^{{p_3}}_{{e_{140}}}}{s^{{e_{146}}}_{{p_5}}}{s^{{p_1}}_{{e_{146}}}}{\\tilde{a}^{{p_2}}_{{p_4}}}}
      //       -
      //       {{s^{{e_{147}}}_{{p_1}}}{s^{{p_1}}_{{e_{147}}}}{\\tilde{a}^{{p_2}{p_3}}_{{p_4}{p_5}}}}
      //       -
      //       {{s^{{e_{147}}}_{{p_1}}}{s^{{p_1}}_{{e_{147}}}}{s^{{p_2}}_{{m_{148}}}}{s^{{m_{148}}}_{{p_4}}}{\\tilde{a}^{{p_3}}_{{p_5}}}}
      //       -
      //       {{s^{{e_{147}}}_{{p_1}}}{s^{{p_1}}_{{e_{147}}}}{s^{{p_2}}_{{m_{148}}}}{s^{{m_{148}}}_{{p_4}}}{s^{{p_3}}_{{m_{149}}}}{s^{{m_{149}}}_{{p_5}}}}
      //       +
      //       {{s^{{e_{147}}}_{{p_1}}}{s^{{p_1}}_{{e_{147}}}}{s^{{p_2}}_{{m_{150}}}}{s^{{m_{150}}}_{{p_5}}}{\\tilde{a}^{{p_3}}_{{p_4}}}}
      //       +
      //       {{s^{{e_{147}}}_{{p_1}}}{s^{{p_1}}_{{e_{147}}}}{s^{{p_2}}_{{m_{150}}}}{s^{{m_{150}}}_{{p_5}}}{s^{{p_3}}_{{m_{151}}}}{s^{{m_{151}}}_{{p_4}}}}
      //       +
      //       {{s^{{e_{147}}}_{{p_1}}}{s^{{p_1}}_{{e_{147}}}}{s^{{p_3}}_{{m_{152}}}}{s^{{m_{152}}}_{{p_4}}}{\\tilde{a}^{{p_2}}_{{p_5}}}}
      //       -
      //       {{s^{{e_{147}}}_{{p_1}}}{s^{{p_1}}_{{e_{147}}}}{s^{{p_3}}_{{m_{153}}}}{s^{{m_{153}}}_{{p_5}}}{\\tilde{a}^{{p_2}}_{{p_4}}}}
      //       -
      //       {{s^{{p_2}}_{{m_{154}}}}{s^{{m_{154}}}_{{p_4}}}{\\tilde{a}^{{p_3}{p_1}}_{{p_1}{p_5}}}}
      //       +
      //       {{s^{{p_2}}_{{m_{154}}}}{s^{{m_{154}}}_{{p_4}}}{s^{{p_3}}_{{m_{155}}}}{s^{{m_{155}}}_{{p_5}}}{\\tilde{a}^{{p_1}}_{{p_1}}}}
      //       +
      //       {{s^{{p_2}}_{{m_{154}}}}{s^{{m_{154}}}_{{p_4}}}{s^{{e_{156}}}_{{p_5}}}{s^{{p_1}}_{{e_{156}}}}{\\tilde{a}^{{p_3}}_{{p_1}}}}
      //       +
      //       {{s^{{p_2}}_{{m_{157}}}}{s^{{m_{157}}}_{{p_5}}}{\\tilde{a}^{{p_3}{p_1}}_{{p_1}{p_4}}}}
      //       -
      //       {{s^{{p_2}}_{{m_{157}}}}{s^{{m_{157}}}_{{p_5}}}{s^{{p_3}}_{{m_{158}}}}{s^{{m_{158}}}_{{p_4}}}{\\tilde{a}^{{p_1}}_{{p_1}}}}
      //       -
      //       {{s^{{p_2}}_{{m_{157}}}}{s^{{m_{157}}}_{{p_5}}}{s^{{e_{159}}}_{{p_4}}}{s^{{p_1}}_{{e_{159}}}}{\\tilde{a}^{{p_3}}_{{p_1}}}}
      //       +
      //       {{s^{{p_3}}_{{m_{160}}}}{s^{{m_{160}}}_{{p_4}}}{\\tilde{a}^{{p_2}{p_1}}_{{p_1}{p_5}}}}
      //       -
      //       {{s^{{p_3}}_{{m_{160}}}}{s^{{m_{160}}}_{{p_4}}}{s^{{e_{161}}}_{{p_5}}}{s^{{p_1}}_{{e_{161}}}}{\\tilde{a}^{{p_2}}_{{p_1}}}}
      //       -
      //       {{s^{{p_3}}_{{m_{162}}}}{s^{{m_{162}}}_{{p_5}}}{\\tilde{a}^{{p_2}{p_1}}_{{p_1}{p_4}}}}
      //       +
      //       {{s^{{p_3}}_{{m_{162}}}}{s^{{m_{162}}}_{{p_5}}}{s^{{e_{163}}}_{{p_4}}}{s^{{p_1}}_{{e_{163}}}}{\\tilde{a}^{{p_2}}_{{p_1}}}}
      //       +
      //       {{s^{{e_{164}}}_{{p_4}}}{s^{{p_1}}_{{e_{164}}}}{\\tilde{a}^{{p_2}{p_3}}_{{p_1}{p_5}}}}
      //       -
      //       {{s^{{e_{165}}}_{{p_5}}}{s^{{p_1}}_{{e_{165}}}}{\\tilde{a}^{{p_2}{p_3}}_{{p_1}{p_4}}}}
      //       + {{\\tilde{a}^{{p_2}{p_3}{p_1}}_{{p_1}{p_4}{p_5}}}}\\bigr) }");
    }

    // odd number of ops -> full contraction is 0
    {
      auto opseq = ex<FNOperatorSeq>(
          FNOperator(cre({L"p_1", L"p_2"}), ann({L"p_4", L"p_5"})),
          FNOperator(cre({L"p_7", L"p_8"}), ann({L"p_10", L"p_11", L"p_12"})));
      auto wick = FWickTheorem{opseq};
      REQUIRE_NOTHROW(wick.compute());
      auto result = wick.compute();
      REQUIRE(result->is<Constant>());
      REQUIRE(result->as<Constant>().value<int>() == 0);
    }

    // 4-body ^ 4-body
    SECTION("wick(4^4)") {
      auto opseq = ex<FNOperatorSeq>(
          FNOperator(cre({L"p_1", L"p_2", L"p_3", L"p_4"}),
                     ann({L"p_5", L"p_6", L"p_7", L"p_8"})),
          FNOperator(cre({L"p_21", L"p_22", L"p_23", L"p_24"}),
                     ann({L"p_25", L"p_26", L"p_27", L"p_28"})));
      auto wick = FWickTheorem{opseq};
      auto result = wick.compute(true);
      REQUIRE(result->is<Constant>());
      REQUIRE(result->as<Constant>().value<int>() == 576);
      REQUIRE(576 == GWT({4, 4}).result().size());
    }

    // three general 1-body operators
    {
      auto opseq = ex<FNOperatorSeq>(FNOperator(cre({L"p_1"}), ann({L"p_2"})),
                                     FNOperator(cre({L"p_3"}), ann({L"p_4"})),
                                     FNOperator(cre({L"p_5"}), ann({L"p_6"})));
      auto wick = FWickTheorem{opseq};
      REQUIRE_NOTHROW(wick.compute());
      auto result = wick.compute();
      REQUIRE(result->is<Sum>());
      REQUIRE(result->size() == 2);
      REQUIRE(2 == GWT({1, 1, 1}).result().size());
    }

    // 4 general 1-body operators
    {
      auto opseq = ex<FNOperatorSeq>(FNOperator(cre({L"p_1"}), ann({L"p_2"})),
                                     FNOperator(cre({L"p_3"}), ann({L"p_4"})),
                                     FNOperator(cre({L"p_5"}), ann({L"p_6"})),
                                     FNOperator(cre({L"p_7"}), ann({L"p_8"})));
      auto wick1 = FWickTheorem{opseq};
      auto result1 = wick1.compute();
      REQUIRE(result1->is<Sum>());
      REQUIRE(result1->size() == 9);
      REQUIRE(9 == GWT({1, 1, 1, 1}).result().size());
      auto wick2 = FWickTheorem{opseq};
      auto result2 = wick2.set_nop_connections({{1, 2}, {1, 3}}).compute();
      REQUIRE(result2->is<Sum>());
      REQUIRE(result2->size() == 2);
    }

    // 4-body ^ 2-body ^ 2-body
    {
      auto opseq = ex<FNOperatorSeq>(
          FNOperator(cre({L"p_1", L"p_2", L"p_3", L"p_4"}),
                     ann({L"p_5", L"p_6", L"p_7", L"p_8"})),
          FNOperator(cre({L"p_9", L"p_10"}), ann({L"p_11", L"p_12"})),
          FNOperator(cre({L"p_13", L"p_14"}), ann({L"p_15", L"p_16"})));
      auto wick = FWickTheorem{opseq};
      auto result = wick.compute();
      REQUIRE(result->is<Sum>());
      REQUIRE(result->size() == 576);
      REQUIRE(576 == GWT({4, 2, 2}).result().size());
    }

    // 2-body ^ 2-body ^ 2-body
    {
      auto opseq = ex<FNOperatorSeq>(
          FNOperator(cre({L"p_1", L"p_2"}), ann({L"p_5", L"p_6"})),
          FNOperator(cre({L"p_9", L"p_10"}), ann({L"p_11", L"p_12"})),
          FNOperator(cre({L"p_17", L"p_18"}), ann({L"p_19", L"p_20"})));
      auto wick = FWickTheorem{opseq};
      auto result = wick.compute();
      REQUIRE(result->is<Sum>());
      REQUIRE(result->size() == 80);
      REQUIRE(80 == GWT({2, 2, 2}).result().size());
    }

    // 2-body ^ 2-body ^ 2-body ^ 2-body
    {
      auto opseq = ex<FNOperatorSeq>(
          FNOperator(cre({L"p_1", L"p_2"}), ann({L"p_5", L"p_6"})),
          FNOperator(cre({L"p_9", L"p_10"}), ann({L"p_11", L"p_12"})),
          FNOperator(cre({L"p_13", L"p_14"}), ann({L"p_15", L"p_16"})),
          FNOperator(cre({L"p_17", L"p_18"}), ann({L"p_19", L"p_20"})));
      auto wick = FWickTheorem{opseq};
      auto result = wick.compute(true);
      REQUIRE(result->is<Constant>());
      REQUIRE(result->as<Constant>().value<int>() == 4752);
    }
#ifndef SEQUANT_SKIP_LONG_TESTS
    REQUIRE(4752 == GWT({2, 2, 2, 2}).result().size());
#endif

#ifndef SEQUANT_SKIP_LONG_TESTS

// set to 1 to use GWT to count terms for large contractions
#define SEQUANT_EXPENSIVELY_VALIDATE_LONG_TESTS 0

    // 4-body ^ 2-body ^ 4-body
    {
      auto opseq = ex<FNOperatorSeq>(
          FNOperator(cre({L"p_1", L"p_2", L"p_3", L"p_4"}),
                     ann({L"p_5", L"p_6", L"p_7", L"p_8"})),
          FNOperator(cre({L"p_9", L"p_10"}), ann({L"p_11", L"p_12"})),
          FNOperator(cre({L"p_21", L"p_22", L"p_23", L"p_24"}),
                     ann({L"p_25", L"p_26", L"p_27", L"p_28"})));
      auto wick = FWickTheorem{opseq};
      auto result = wick.compute(true);
      REQUIRE(result->is<Constant>());
      REQUIRE(result->as<Constant>().value<int>() == 50688);
      if (SEQUANT_EXPENSIVELY_VALIDATE_LONG_TESTS)
        REQUIRE(50688 == GWT({4, 2, 4}).result().size());
    }

// comment out to run superlong tests
#define SEQUANT_SKIP_SUPERLONG_TESTS

#ifndef SEQUANT_SKIP_SUPERLONG_TESTS
    // 4-body ^ 2-body ^ 2-body ^ 2-body
    {
      auto opseq = ex<FNOperatorSeq>(
          FNOperator(cre({L"p_1", L"p_2", L"p_3", L"p_4"}),
                     ann({L"p_5", L"p_6", L"p_7", L"p_8"})),
          FNOperator(cre({L"p_9", L"p_10"}), ann({L"p_11", L"p_12"})),
          FNOperator(cre({L"p_13", L"p_14"}), ann({L"p_15", L"p_16"})),
          FNOperator(cre({L"p_17", L"p_18"}), ann({L"p_19", L"p_20"})));
      auto wick = FWickTheorem{opseq};
      auto result = wick.compute(true);
      REQUIRE(result->is<Constant>());
      REQUIRE(result->as<Constant>().value<int>() == 117504);
      if (SEQUANT_EXPENSIVELY_VALIDATE_LONG_TESTS)
        REQUIRE(117504 == GWT({4, 2, 2, 2}).result().size());
    }

    // 3-body ^ 2-body ^ 2-body ^ 3-body
    {
      auto opseq = ex<FNOperatorSeq>(
          FNOperator(cre({L"p_1", L"p_2", L"p_3"}),
                     ann({L"p_5", L"p_6", L"p_7"})),
          FNOperator(cre({L"p_9", L"p_10"}), ann({L"p_11", L"p_12"})),
          FNOperator(cre({L"p_13", L"p_14"}), ann({L"p_15", L"p_16"})),
          FNOperator(cre({L"p_17", L"p_18", L"p_19"}),
                     ann({L"p_20", L"p_21", L"p_22"})));
      auto wick = FWickTheorem{opseq};
      auto result = wick.compute(true);
      REQUIRE(result->is<Constant>());
      REQUIRE(result->as<Constant>().value<int>() == 202320);
      if (SEQUANT_EXPENSIVELY_VALIDATE_LONG_TESTS)
        REQUIRE(202320 == GWT({3, 2, 2, 3}).result().size());
    }

    // 4-body ^ 4-body ^ 4-body
    {
      auto opseq = ex<FNOperatorSeq>(
          FNOperator(cre({L"p_1", L"p_2", L"p_3", L"p_4"}),
                     ann({L"p_5", L"p_6", L"p_7", L"p_8"})),
          FNOperator(cre({L"p_11", L"p_12", L"p_13", L"p_14"}),
                     ann({L"p_15", L"p_16", L"p_17", L"p_18"})),
          FNOperator(cre({L"p_21", L"p_22", L"p_23", L"p_24"}),
                     ann({L"p_25", L"p_26", L"p_27", L"p_28"})));
      auto wick = FWickTheorem{opseq};
      auto result = wick.compute(true);
      REQUIRE(result->is<Constant>());
      REQUIRE(result->as<Constant>().value<int>() == 4783104);
      if (SEQUANT_EXPENSIVELY_VALIDATE_LONG_TESTS)
        REQUIRE(4783104 == GWT({4, 4, 4}).result().size());
    }
#endif

#endif

    // the context may name an index that appears twice; it is then external,
    // so use_topology may not treat the operators carrying it as equivalent
    {
      auto coeff = [](std::wstring_view label, IndexList b, IndexList k) {
        return ex<Tensor>(label, bra(b), ket(k), Symmetry::Antisymm,
                          BraKetSymmetry::Nonsymm, ColumnSymmetry::Symm);
      };
      auto in = coeff(L"g", {L"i_1", L"i_2"}, {L"a_1", L"a_2"}) *
                ex<FNOperator>(cre({L"i_1", L"i_2"}), ann({L"a_1", L"a_2"})) *
                coeff(L"t", {L"a_3", L"a_4"}, {L"i_3", L"i_4"}) *
                ex<FNOperator>(cre({L"a_3", L"a_4"}), ann({L"i_3", L"i_4"}));
      auto scope = scoped_canonicalize_options(
          CanonicalizeOptions::default_options().copy_and_set(
              container::set<Index>{Index(L"i_1"), Index(L"a_3")}));
      for (const bool full : {true, false}) {
        INFO("full=" << full);
        std::array<ExprPtr, 2> result;
        for (const bool top : {false, true}) {
          FWickTheorem wick{in->clone()};
          result[top] =
              wick.full_contractions(full).use_topology(top).compute();
        }
        REQUIRE(
            get_used_indices_with_counts(result[1]).contains(Index(L"i_1")));
        REQUIRE(simplify(result[1] - result[0]) == ex<Constant>(0));
      }
    }

    // the operators of an expression input must use the context's vacuum,
    // like those of an operator sequence
    {
      auto physical =
          ex<FNOperator>(cre({L"i_1"}), ann({L"a_1"}), Vacuum::Physical) *
          ex<FNOperator>(cre({L"a_2"}), ann({L"i_2"}), Vacuum::Physical);
      REQUIRE_THROWS_AS(FWickTheorem{physical}.compute(), Exception);
      REQUIRE_THROWS_AS(
          FWickTheorem{
              ex<FNOperatorSeq>(
                  FNOperator(cre({L"i_1"}), ann({L"a_1"}), Vacuum::Physical),
                  FNOperator(cre({L"a_2"}), ann({L"i_2"}), Vacuum::Physical))}
              .compute(),
          Exception);
    }
  }  // SECTION("fermi vacuum")

  // t:S ã{a1,a2;i1,i2} is identically zero (a1<->a2 is an automorphism of
  // odd phase); topology pruning must not turn it into a nonzero result
  SECTION("zero by symmetry") {
    for (auto symm : {Symmetry::Symm, Symmetry::Antisymm}) {
      ExprPtr results[2];
      for (auto topology : {false, true}) {
        auto input =
            ex<FNOperator>(cre({L"i_3", L"i_4"}), ann({L"a_3", L"a_4"})) *
            ex<Tensor>(L"t", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"}, symm) *
            ex<FNOperator>(cre({L"a_1", L"a_2"}), ann({L"i_1", L"i_2"}));
        auto scope = scoped_canonicalize_options(
            CanonicalizeOptions::default_options().copy_and_set(
                container::set<Index>{Index(L"i_3"), Index(L"i_4"),
                                      Index(L"a_3"), Index(L"a_4")}));
        auto wick = FWickTheorem{input};
        wick.use_topology(topology);
        auto result = wick.compute();
        simplify(result);
        results[topology] = result;
      }
      if (symm == Symmetry::Symm) {
        REQUIRE_THAT(results[false], EquivalentTo("0"));
        REQUIRE_THAT(results[true], EquivalentTo("0"));
      } else {
        REQUIRE(!results[false]->is_zero());
        REQUIRE_THAT(results[true], EquivalentTo(results[false]));
      }
    }
  }

  // an index that the context names is external to the theorem even if it
  // appears twice, for the canonicalization of the input and of the result as
  // well as for the reduction
  SECTION("named indices from the context") {
    const Index p3(L"p_3"), p4(L"p_4");
    auto input = ex<Tensor>(L"f", bra{p3}, ket{p4}) *
                 ex<FNOperator>(cre({p3}), ann({p4})) *
                 ex<FNOperator>(cre({L"a_1"}), ann({L"i_1"}));
    // p_3 and p_4 appear twice, hence are summed over by default
    auto summed = FWickTheorem{input->clone()}.compute();
    REQUIRE_THAT(summed,
                 EquivalentTo(ex<Tensor>(L"f", bra{L"i_1"}, ket{L"a_1"})));

    ExprPtr fixed;
    FWickTheorem wick{input->clone()};
    {
      auto scope = scoped_canonicalize_options(
          CanonicalizeOptions::default_options().copy_and_set(
              container::set<Index>{p3}));
      fixed = wick.compute();
      REQUIRE(get_used_indices_with_counts(fixed).contains(p3));
      REQUIRE_THAT(fixed, !EquivalentTo(summed));
    }
    // the external indices are those of the context in effect at the call,
    // not those of the compute: summing over p_3 afterwards recovers the
    // summed result
    wick.reduce(fixed);
    REQUIRE_THAT(fixed, EquivalentTo(summed));
  }

  // a second compute() counts the indices of the product again, not those of
  // the operator sequence that the first one split off from it, in which
  // every index of the example appears once
  SECTION("repeated compute agrees") {
    auto input = ex<Tensor>(L"f", bra{L"p_3"}, ket{L"p_4"}) *
                 ex<FNOperator>(cre({L"p_3"}), ann({L"p_4"})) *
                 ex<FNOperator>(cre({L"a_1"}), ann({L"i_1"}));
    FWickTheorem wick{input};
    auto first = wick.compute();
    REQUIRE_THAT(first,
                 EquivalentTo(ex<Tensor>(L"f", bra{L"i_1"}, ket{L"a_1"})));
    auto second = wick.compute();
    REQUIRE_THAT(second, EquivalentTo(first));
  }

  // an operator sequence is subject to the same rule as an expression: an
  // index that appears twice is a dummy unless the context names it
  SECTION("operator sequence with a repeated index") {
    const Index p2(L"p_2");
    auto op1 = FNOperator(cre({L"p_1"}), ann({p2}));
    auto op2 = FNOperator(cre({L"p_3"}), ann({L"p_4"}));
    auto op3 = FNOperator(cre({p2}), ann({L"p_5"}));
    auto opseq = FNOperatorSeq{op1, op2, op3};
    auto from_opseq = FWickTheorem{opseq}.compute();
    auto from_expr = FWickTheorem{ex<FNOperator>(op1) * ex<FNOperator>(op2) *
                                  ex<FNOperator>(op3)}
                         .compute();
    REQUIRE(!get_used_indices_with_counts(from_expr).contains(p2));
    REQUIRE_THAT(from_opseq, EquivalentTo(from_expr));

    auto scope = scoped_canonicalize_options(
        CanonicalizeOptions::default_options().copy_and_set(
            container::set<Index>{Index{L"p_1"}, p2, Index{L"p_3"},
                                  Index{L"p_4"}, Index{L"p_5"}}));
    auto named = FWickTheorem{opseq}.compute();
    REQUIRE(get_used_indices_with_counts(named).contains(p2));
    REQUIRE_THAT(named, !EquivalentTo(from_expr));
  }

  // reduce() tells the covariant indices (dummies it may relabel freely) from
  // the noncovariant ones against the external indices in effect, for a
  // product and for a sum of products alike: with the context naming p_3
  // only, a_1 and a_2 are dummies that appear once, hence noncovariant, and
  // the overlap between them is left alone in both cases
  SECTION("reduce of a product and of a sum agree") {
    auto input = ex<Tensor>(L"f", bra{L"p_3"}, ket{L"p_4"}) *
                 ex<FNOperator>(cre({L"p_3"}), ann({L"p_4"})) *
                 ex<FNOperator>(cre({L"a_1"}), ann({L"i_1"}));
    auto scope = scoped_canonicalize_options(
        CanonicalizeOptions::default_options().copy_and_set(
            container::set<Index>{Index{L"p_3"}}));
    FWickTheorem wick{input};
    wick.compute();
    auto make_term = [] {
      return ex<Tensor>(L"g", bra{L"p_3"}, ket{L"i_2"}) *
             ex<Tensor>(reserved::overlap_label(), bra{L"a_1"}, ket{L"a_2"});
    };
    auto product = make_term();
    wick.reduce(product);
    REQUIRE(product == make_term());
    auto sum = ex<Sum>(ExprPtrList{make_term()});
    wick.reduce(sum);
    REQUIRE(sum->is<Sum>());
    REQUIRE(sum->size() == 1);
    REQUIRE(*sum->begin() == product);
  }

  // an overlap between two noncovariant indices stands, unless it is a
  // Kronecker delta (unit metric, same protoindices) between indices that
  // are not both unpaired: the delta identifies the indices, through the
  // protoindices they are, so it is applied; between two unpaired dummies
  // (see the previous section) it stands, unlike a Kronecker delta
  SECTION("reduce applies a Kronecker-equivalent overlap") {
    const Index i1{L"i_1"}, a1{L"a_1", {i1}}, a2{L"a_2", {i1}};
    // a_1<i_1> and a_2<i_1> are paired and noncovariant (they carry i_1, which
    // is noncovariant as a protoindex): their overlap is applied
    auto product = ex<Tensor>(L"f", bra{i1}, ket{a1}) * make_overlap(a1, a2) *
                   ex<Tensor>(L"t", bra{a2}, ket{i1});
    FWickTheorem{product}.reduce(product);
    // the applied overlap is left as a factor 1
    REQUIRE(product->is<Product>());
    std::optional<Tensor> f, t;
    for (const auto& factor : product->as<Product>().factors()) {
      if (!factor->is<Tensor>()) continue;
      const auto& tensor = factor->as<Tensor>();
      REQUIRE(tensor.label() != reserved::overlap_label());
      (tensor.label() == L"f" ? f : t) = tensor;
    }
    REQUIRE(f);
    REQUIRE(t);
    REQUIRE(f->ket()[0] == t->bra()[0]);
    REQUIRE(f->ket()[0].proto_indices() == a1.proto_indices());
    // the same between paired indices of disjoint spaces, i_3<i_1> and
    // a_2<i_1>, is zero
    const Index i3{L"i_3", {i1}};
    product = ex<Tensor>(L"f", bra{i1}, ket{i3}) * make_overlap(i3, a2) *
              ex<Tensor>(L"t", bra{a2}, ket{i1});
    FWickTheorem{product}.reduce(product);
    REQUIRE(product == ex<Constant>(0));
  }

  // the external indices are deduced from the input, never from the
  // expression being reduced, whose Kronecker deltas double every external
  // index: reduce() agrees before and after compute()
  SECTION("reduce deduces the external indices from the input") {
    auto input = ex<Tensor>(L"f", bra{L"p_3"}, ket{L"a_1"}) *
                 ex<FNOperator>(cre({L"i_1"}), ann({L"a_1"}));
    // p_3 is external to the input but appears twice here
    auto make_term = [] {
      return ex<Tensor>(L"g", bra{L"p_3"}, ket{L"i_2"}) *
             ex<Tensor>(reserved::kronecker_label(), bra{L"i_2"}, ket{L"p_3"});
    };
    auto fresh = make_term();
    FWickTheorem{input->clone()}.reduce(fresh);
    REQUIRE(get_used_indices_with_counts(fresh).contains(Index{L"p_3"}));
    FWickTheorem wick{input->clone()};
    wick.full_contractions(false).compute();
    auto computed = make_term();
    wick.reduce(computed);
    REQUIRE(computed == fresh);

    // an expression input that is not expanded cannot be deduced from
    auto unexpanded = ex<Tensor>(L"f", bra{L"p_3"}, ket{L"a_1"}) *
                      (ex<FNOperator>(cre({L"i_1"}), ann({L"a_1"})) +
                       ex<FNOperator>(cre({L"i_2"}), ann({L"a_1"})));
    auto term = make_term();
    REQUIRE_THROWS_AS(FWickTheorem{unexpanded}.reduce(term), Exception);
    // nor can a Sum without a Product summand, which compute() accepts
    auto nops = ex<FNOperator>(cre({L"i_1"}), ann({L"a_1"})) +
                ex<FNOperator>(cre({L"i_2"}), ann({L"a_1"}));
    REQUIRE_THROWS_WITH(
        FWickTheorem{nops}.reduce(term),
        Catch::Matchers::ContainsSubstring("without a Product summand"));
    REQUIRE_NOTHROW(FWickTheorem{nops->clone()}.compute());
  }
  // a self-delta (a Kronecker delta between an index and itself) is 1 only if
  // its index is bound elsewhere: named, or in another slot of the term. If it
  // is the only occurrence of a dummy index it is the sum over it, i.e. the
  // extent of its space, and stands
  SECTION("self-delta on a dummy index") {
    const auto& ibr = get_default_context().index_basis_registry();
    auto self_deltas = [](const ExprPtr& expr) {
      container::svector<Tensor> result;
      expr->visit(
          [&result](const ExprPtr& ex) {
            if (!ex->is<Tensor>()) return;
            const auto& t = ex->as<Tensor>();
            if (t.label() != reserved::overlap_label() &&
                t.label() != reserved::kronecker_label())
              return;
            REQUIRE(t.bra()[0] == t.ket()[0]);
            result.push_back(t);
          },
          /* atoms_only = */ true);
      return result;
    };

    // the number of unoccupied orbitals, not 1
    auto count = ex<FNOperator>(cre({}), ann({L"p_1"})) *
                 ex<FNOperator>(cre({L"p_1"}), ann({}));
    auto result = FWickTheorem{count}.compute();
    REQUIRE(!result->is<Constant>());
    auto deltas = self_deltas(result);
    REQUIRE(deltas.size() == 1);
    REQUIRE(ibr->is_pure_unoccupied(deltas[0].bra()[0].space()));

    // the occupation of a named orbital is 1
    auto occupation = ex<FNOperator>(cre({L"i_1"}), ann({})) *
                      ex<FNOperator>(cre({}), ann({L"i_1"}));
    {
      auto scope = scoped_canonicalize_options(
          CanonicalizeOptions::default_options().copy_and_set(
              container::set<Index>{Index{L"i_1"}}));
      REQUIRE(FWickTheorem{occupation->clone()}.compute() == ex<Constant>(1));
    }
    // summed over the orbital it is the number of occupied orbitals
    result = FWickTheorem{occupation}.compute();
    deltas = self_deltas(result);
    REQUIRE(deltas.size() == 1);
    REQUIRE(ibr->is_pure_occupied(deltas[0].bra()[0].space()));

    // a dummy bound by a tensor: the trace of f over the unoccupied orbitals,
    // with no delta left
    auto trace = ex<Tensor>(L"f", bra{L"p_2"}, ket{L"p_1"}) *
                 ex<FNOperator>(cre({}), ann({L"p_1"})) *
                 ex<FNOperator>(cre({L"p_2"}), ann({}));
    result = FWickTheorem{trace}.compute();
    REQUIRE(self_deltas(result).empty());
    const auto f_indices = get_used_indices_with_counts(result);
    REQUIRE(f_indices.size() == 1);
    REQUIRE(f_indices.begin()->second.nonproto() == 2);
    REQUIRE(ibr->is_pure_unoccupied(f_indices.begin()->first.space()));

    // an index that the external indices of t depend on is external: the
    // occupation is 1 for each i_1, with no delta left
    auto proto_bound = ex<Tensor>(L"t", bra{Index(L"a_1", {L"i_1"})},
                                  ket{Index(L"a_2", {L"i_1"})}) *
                       ex<FNOperator>(cre({L"i_1"}), ann({})) *
                       ex<FNOperator>(cre({}), ann({L"i_1"}));
    result = FWickTheorem{proto_bound}.compute();
    REQUIRE(self_deltas(result).empty());
    REQUIRE(get_used_indices_with_counts(result).at(Index(L"i_1")).proto == 2);

    // the norm of a doubly-excited determinant summed over its orbitals:
    // n_o^2 n_v^2 - n_o n_v^2 - n_o^2 n_v + n_o n_v, each term a product of
    // self-deltas (and not 1 - 1 - 1 + 1 = 0)
    auto norm = ex<FNOperator>(cre({L"i_1", L"i_2"}), ann({L"a_1", L"a_2"})) *
                ex<FNOperator>(cre({L"a_1", L"a_2"}), ann({L"i_1", L"i_2"}));
    result = FWickTheorem{norm}.compute();
    REQUIRE(result->is<Sum>());
    REQUIRE(result->size() == 4);
    std::multiset<std::size_t> delta_counts;
    for (const auto& term : *result)
      delta_counts.insert(self_deltas(term).size());
    REQUIRE(delta_counts == std::multiset<std::size_t>{4, 3, 3, 2});
  }

  // an external index is in its own basis, and a dummy that has protoindices
  // cannot be rotated to it: their overlap stands
  SECTION("an overlap of an external and a noncovariant index stands") {
    const Index x(L"a_2", {L"i_1"});
    auto result = FWickTheorem{ex<Tensor>(L"T", bra{x}, ket{}) *
                               ex<FNOperator>(cre({}), ann({L"a_1"})) *
                               ex<FNOperator>(cre({x}), ann({}))}
                      .compute();
    REQUIRE_THAT(result,
                 EquivalentTo(L"T{a_2<i_1>;}:N-N-N s{a_1;a_2<i_1>}:N-C-S"));
    result = FWickTheorem{ex<Tensor>(L"T", bra{}, ket{x}) *
                          ex<FNOperator>(cre({}), ann({x})) *
                          ex<FNOperator>(cre({L"a_1"}), ann({}))}
                 .compute();
    REQUIRE_THAT(result,
                 EquivalentTo(L"T{;a_2<i_1>}:N-N-N s{a_2<i_1>;a_1}:N-C-S"));
  }

  // such an overlap is zero if the spaces are disjoint
  SECTION(
      "an overlap of an external and a noncovariant index is zero if "
      "their spaces are disjoint") {
    const Index x(L"a_2", {L"i_3"});
    FWickTheorem wick{ex<Tensor>(L"T", bra{x}, ket{}) *
                      ex<FNOperator>(cre({}), ann({L"i_1"})) *
                      ex<FNOperator>(cre({x}), ann({}))};
    auto term =
        make_overlap(Index{L"i_1"}, x) * ex<Tensor>(L"T", bra{x}, ket{});
    wick.reduce(term);
    REQUIRE(term == ex<Constant>(0));

    // also if the external index is the one that has protoindices
    const Index i2{L"i_2"}, e(L"a_1", {L"i_1"}), y(L"a_3", {i2});
    term = make_overlap(i2, e) * ex<Tensor>(L"U", bra{}, ket{i2}) *
           ex<Tensor>(L"T", bra{y}, ket{}) * ex<Tensor>(L"V", bra{}, ket{y});
    FWickTheorem{term->clone()}.reduce(term);
    REQUIRE(term == ex<Constant>(0));
  }

  // the reduction renames protoindices, so it checks that a label names one
  // index (see enforce_one_index_per_label())
  SECTION("reduce rejects indices of one label and different protoindices") {
    // SEQUANT_ENFORCE aborts if asserts do
    if (assert_behavior() != AssertBehavior::Abort) {
      const Index i1{L"i_1"}, i2{L"i_2"};
      const Index y1(L"a_1", {i1}), y2(L"a_1", {i2});
      auto term = make_kronecker(i1, i2) * ex<Tensor>(L"f", bra{y1}, ket{y2});
      REQUIRE_THROWS_WITH(FWickTheorem{term->clone()}.reduce(term),
                          Catch::Matchers::ContainsSubstring(
                              "have one label and different protoindices"));
    }
  }

  // a standing self-delta is an ordinary tensor to what follows Wick's theorem
  SECTION("a standing self-delta survives the passes after Wick") {
    // n_v
    auto count = FWickTheorem{ex<FNOperator>(cre({}), ann({L"p_1"})) *
                              ex<FNOperator>(cre({L"p_1"}), ann({}))}
                     .compute();
    REQUIRE_THAT(count, EquivalentTo(L"δ{e_1;e_1}"));
    auto simplified = count->clone();
    simplify(simplified);
    REQUIRE(simplified == count);
    REQUIRE(deserialize(serialize(count)) == count);
    // tracing out the spin doubles the number of orbitals
    REQUIRE_THAT(mbpt::spintrace(count), EquivalentTo(L"2 δ{e_1;e_1}"));
    REQUIRE_THAT(mbpt::closed_shell_spintrace(count),
                 EquivalentTo(L"2 δ{e_1;e_1}"));

    // n_o^2 n_v^2 - n_o n_v^2 - n_o^2 n_v + n_o n_v, spin-traced:
    // 16 n_o^2 n_v^2 - 8 n_o n_v^2 - 8 n_o^2 n_v + 4 n_o n_v
    auto norm =
        FWickTheorem{
            ex<FNOperator>(cre({L"i_1", L"i_2"}), ann({L"a_1", L"a_2"})) *
            ex<FNOperator>(cre({L"a_1", L"a_2"}), ann({L"i_1", L"i_2"}))}
            .compute();
    for (const auto& traced :
         {mbpt::spintrace(norm), mbpt::closed_shell_spintrace(norm)}) {
      REQUIRE(traced->is<Sum>());
      std::vector<std::pair<Product::scalar_type, std::size_t>> terms;
      for (const auto& term : *traced) {
        REQUIRE(term->is<Product>());
        terms.emplace_back(term->as<Product>().scalar(), term->size());
      }
      const std::vector<std::pair<Product::scalar_type, std::size_t>> expected{
          {16, 4}, {-8, 3}, {-8, 3}, {4, 2}};
      REQUIRE(std::ranges::is_permutation(terms, expected));
    }

    // in a spin-free basis the spin cycle of <E^i_a E^a_i> counts twice:
    // 2 n_o n_v
    auto sf_ctx = get_default_context();
    sf_ctx.set(SPBasis::Spinfree);
    auto sf_resetter = set_scoped_default_context(sf_ctx);
    REQUIRE_THAT(FWickTheorem{ex<FNOperator>(cre({L"i_1"}), ann({L"a_1"})) *
                              ex<FNOperator>(cre({L"a_1"}), ann({L"i_1"}))}
                     .compute(),
                 EquivalentTo(L"2 δ{a_1;a_1} * δ{i_1;i_1}"));
  }

  // a Kronecker delta (or Kronecker-equivalent overlap) between external
  // indices that reduce() leaves standing is real and idempotent, so one
  // between indices that other standing deltas already identify is redundant:
  // δ_ij δ_ji = δ_ij and δ_ij δ_jk δ_ki = δ_ij δ_jk
  SECTION("redundant Kronecker deltas are folded") {
    // the (bra, ket) pairs of the deltas and overlaps of a term
    auto deltas = [](const ExprPtr& expr) {
      container::svector<std::pair<Index, Index>> result;
      expr->visit(
          [&result](const ExprPtr& ex) {
            if (!ex->is<Tensor>()) return;
            const auto& t = ex->as<Tensor>();
            if (t.label() == reserved::overlap_label() ||
                t.label() == reserved::kronecker_label())
              result.emplace_back(t.bra()[0], t.ket()[0]);
          },
          /* atoms_only = */ true);
      return result;
    };
    // the norm of a doubly-excited determinant with named orbitals is
    // (1 - δ_ij)(1 - δ_ab) expanded: 1 - δ_ij - δ_ab + δ_ij δ_ab
    const Index i1{L"i_1"}, i2{L"i_2"}, a1{L"a_1"}, a2{L"a_2"};
    {
      auto scope = scoped_canonicalize_options(
          CanonicalizeOptions::default_options().copy_and_set(
              container::set<Index>{i1, i2, a1, a2}));
      auto norm = ex<FNOperator>(cre({i1, i2}), ann({a1, a2})) *
                  ex<FNOperator>(cre({a1, a2}), ann({i1, i2}));
      auto result = FWickTheorem{norm}.compute();
      REQUIRE(result->is<Sum>());
      REQUIRE(result->size() == 4);
      std::multiset<std::size_t> delta_counts;
      for (const auto& term : *result) {
        const auto term_deltas = deltas(term);
        delta_counts.insert(term_deltas.size());
        for (const auto& [bra, ket] : term_deltas)
          REQUIRE(bra.space() == ket.space());
      }
      REQUIRE(delta_counts == std::multiset<std::size_t>{0, 1, 1, 2});
    }

    // a chain of named indices keeps a spanning tree of its deltas
    {
      const Index i3{L"i_3"};
      auto scope = scoped_canonicalize_options(
          CanonicalizeOptions::default_options().copy_and_set(
              container::set<Index>{i1, i2, i3}));
      auto chain = make_overlap(i1, i2) * make_overlap(i2, i3) *
                   make_overlap(i3, i1) * ex<Tensor>(L"f", bra{i1}, ket{i1});
      FWickTheorem{chain}.reduce(chain);
      REQUIRE(deltas(chain).size() == 2);
    }

    // a genuine overlap is not idempotent, so it is never folded: here
    // between indices with different protoindices
    {
      const Index a1_i1{L"a_1", {i1}}, a2_i2{L"a_2", {i2}};
      auto scope = scoped_canonicalize_options(
          CanonicalizeOptions::default_options().copy_and_set(
              container::set<Index>{i1, i2, a1_i1, a2_i2}));
      auto product = make_overlap(a1_i1, a2_i2) * make_overlap(a2_i2, a1_i1);
      FWickTheorem{product}.reduce(product);
      REQUIRE(deltas(product).size() == 2);
    }
  }

  SECTION("a Kronecker delta is bra-ket symmetric") {
    // δ is 0 or 1, so canonicalization may swap its slots whatever the field:
    // the orientation of a delta between named indices is canonical
    const Index i1{L"i_1"}, i2{L"i_2"};
    auto scope = scoped_canonicalize_options(
        CanonicalizeOptions::default_options().copy_and_set(
            container::set<Index>{i1, i2}));
    auto f = [&] { return ex<Tensor>(L"f", bra{i1}, ket{i2}); };
    auto difference =
        f() * make_kronecker(i2, i1) - f() * make_kronecker(i1, i2);
    REQUIRE(simplify(difference) == ex<Constant>(0));
    // a deserialized delta carries the same symmetry
    REQUIRE(deserialize(L"δ{i_1;i_2}") == make_kronecker(i1, i2));
  }

  SECTION("multiproduct vacuum") {
    auto ctx = get_default_context();
    ctx.set(mbpt::make_mr_spaces());
    ctx.set(Vacuum::MultiProduct);
    auto ctx_resetter = set_scoped_default_context(ctx);

    // raw engine output: two active 1-body operators, partial contractions
    // = {a†_u1 a_u2}{a†_u3 a_u4}: 4 terms, with active pairs emitted as γ
    // (cre·ann) and η (ann·cre) rather than overlaps
    {
      auto opseq = ex<FNOperatorSeq>(FNOperator(cre({L"u_1"}), ann({L"u_2"})),
                                     FNOperator(cre({L"u_3"}), ann({L"u_4"})));
      auto wick = FWickTheorem{opseq};
      auto result = compute_contractions(wick.full_contractions(false));
      // = ã{u_2,u_4;u_1,u_3} - γ{u_4;u_1} ã{u_2;u_3} + η{u_2;u_3} ã{u_4;u_1}
      //   + γ{u_4;u_1} η{u_2;u_3}
      const Index u_1(L"u_1"), u_2(L"u_2"), u_3(L"u_3"), u_4(L"u_4");
      const auto expected =
          ex<FNOperator>(cre({u_1, u_3}), ann({u_2, u_4})) -
          density::make_rdm(u_4, u_1) * ex<FNOperator>(cre({u_3}), ann({u_2})) +
          density::make_hole_rdm(u_2, u_3) *
              ex<FNOperator>(cre({u_1}), ann({u_4})) +
          density::make_rdm(u_4, u_1) * density::make_hole_rdm(u_2, u_3);
      REQUIRE_THAT(result, EquivalentTo(expected));

      // the required-connectivity filter is not applied by the engine ...
      auto wick_connected = FWickTheorem{opseq};
      wick_connected.set_nop_connections({{0, 1}});
      REQUIRE(compute_contractions(wick_connected.full_contractions(false))
                  ->size() == 4);
      // ... but an avoided pair is rejected as soon as a contraction between
      // it is attempted, leaving only the contraction-free term
      auto wick_avoided = FWickTheorem{opseq};
      wick_avoided.set_nop_avoided_connections({{0, 1}});
      REQUIRE_THAT(
          compute_contractions(wick_avoided.full_contractions(false)),
          EquivalentTo(ex<FNOperator>(cre({u_1, u_3}), ann({u_2, u_4}))));
    }

    // general indices: the γ-type contraction is over R (core+active) and the
    // η-type over U (active+virtual); projections are spelled with δ as in
    // the SingleProduct case
    {
      auto opseq = ex<FNOperatorSeq>(FNOperator(cre({L"p_1"}), ann({L"p_2"})),
                                     FNOperator(cre({L"p_3"}), ann({L"p_4"})));
      auto wick = FWickTheorem{opseq};
      auto result = compute_contractions(wick);
      REQUIRE_THAT(result,
                   EquivalentTo(L"δ{p_4;M_1} * γ{M_1;M_2} * δ{M_2;p_1} * "
                                L"δ{p_2;E_1} * η{E_1;E_2} * δ{E_2;p_3}"));
    }

    // a protoindexed index may never reach the active space
    {
      const Index u1(L"u_1");
      const Index a_u1(L"a_1", {u1});  // a_1 depends on u_1, lives in virtual
      // fine: a virtual-only contraction does not reach the active space
      REQUIRE(FWickTheorem::can_contract(fann(a_u1), fcre(L"a_2")));
      REQUIRE_NOTHROW(FWickTheorem::contract(fann(a_u1), fcre(L"a_2")));
      // not fine: a general index with protoindices projected onto R∩U
      const Index p_u1(L"p_1", {u1});
      if (sequant::assert_behavior() == sequant::AssertBehavior::Throw) {
        REQUIRE_THROWS_AS(
            FWickTheorem::contract(
                Op<Statistics::FermiDirac>(p_u1, Action::Create), fann(L"u_2")),
            Exception);
      }
    }
  }  // SECTION("multiproduct vacuum")

  SECTION("Expression Reduction") {
    constexpr Vacuum V = Vacuum::SingleProduct;
    // default vacuum is already spin-orbital Fermi vacuum

    auto switch_to_spinfree_context = detail::NoDiscard([&]() {
      auto context_sf = get_default_context();
      context_sf.set(SPBasis::Spinfree);
      return set_scoped_default_context(context_sf);
    });

    // 2-body ^ 2-body
    SECTION("wick(H2*T2)") {
      auto opseq = ex<FNOperatorSeq>(
          FNOperator(cre({L"p_1", L"p_2"}), ann({L"p_3", L"p_4"})),
          FNOperator(cre({L"a_4", L"a_5"}), ann({L"i_4", L"i_5"})));
      auto wick = FWickTheorem{opseq};
      auto wick_result = wick.compute();
      REQUIRE(wick_result->is<Sum>());
      REQUIRE(wick_result->size() == 4);

      // multiply tensor factors and expand
      auto wick_result_2 = ex<Tensor>(L"g", bra{L"p_1", L"p_2"},
                                      ket{L"p_3", L"p_4"}, Symmetry::Antisymm) *
                           ex<Tensor>(L"t", bra{L"a_4", L"a_5"},
                                      ket{L"i_4", L"i_5"}, Symmetry::Antisymm) *
                           wick_result;
      expand(wick_result_2);
      // what used to be external indices now are dummy: every index is
      // a dummy
      {
        auto scope = scoped_canonicalize_options(
            CanonicalizeOptions::default_options().copy_and_set(
                container::set<Index>{}));
        wick.reduce(wick_result_2);
      }
      rapid_simplify(wick_result_2);
      {
        auto scope = scoped_canonicalize_options(
            CanonicalizeOptions::default_options().copy_and_set(
                CanonicalizationMethod::Complete));
        canonicalize(wick_result_2);
      }
      rapid_simplify(wick_result_2);

      // std::wcout << L"H2*T2 = " << to_latex(wick_result_2) << std::endl;
      REQUIRE(to_latex(wick_result_2) ==
              L"{{{4}}"
              L"{\\bar{g}^{{a_1}{a_2}}_{{i_1}{i_2}}}{\\bar{t}^{{i_1}{i_2}}_{{a_"
              L"1}{a_2}}}}");

      // spin-free case will produce 2 terms
      {
        auto raii_tmp = switch_to_spinfree_context();

        auto wick = FWickTheorem{opseq};
        auto wick_result = wick.compute();
        REQUIRE(wick_result->is<Sum>());
        REQUIRE(wick_result->size() == 4);

        // multiply tensor factors and expand
        auto wick_result_2 =
            ex<Tensor>(L"g", bra{L"p_1", L"p_2"}, ket{L"p_3", L"p_4"},
                       particle_symmetric) *
            ex<Tensor>(L"t", bra{L"a_4", L"a_5"}, ket{L"i_4", L"i_5"},
                       particle_symmetric) *
            wick_result;
        expand(wick_result_2);
        REQUIRE(wick_result_2->size() == 4);  // still 4 terms

        // what used to be external indices now are dummy: every index is
        // a dummy
        {
          auto scope = scoped_canonicalize_options(
              CanonicalizeOptions::default_options().copy_and_set(
                  container::set<Index>{}));
          wick.reduce(wick_result_2);
        }
        rapid_simplify(wick_result_2);
        canonicalize(wick_result_2);
        rapid_simplify(wick_result_2);
        REQUIRE(wick_result_2->size() == 2);  // now 2 terms

        REQUIRE_THAT(wick_result_2,
                     EquivalentTo("-4 * g{i1,i2;a1,a2} t{a1,a2;i2,i1} + 8 "
                                  "g{i1,i2;a1,a2} t{a1,a2;i1,i2}"));
      }
    }

    // 2-body ^ 1-body ^ 1-body, with/without using topology
    SECTION("wick(H2*T1*T1)") {
      for (auto&& use_nop_partitions : {false}) {
        for (auto&& use_op_partitions : {true, false}) {
          std::wostringstream oss;
          oss << "use_op_partitions=" << use_op_partitions << "}: H2*T1*T1 = ";

          auto opseq = ex<FNOperatorSeq>(
              FNOperator(cre({L"p_1", L"p_2"}), ann({L"p_3", L"p_4"})),
              FNOperator(cre({L"a_4"}), ann({L"i_4"})),
              FNOperator(cre({L"a_5"}), ann({L"i_5"})));
          auto wick = FWickTheorem{opseq};
          wick.use_topology(use_nop_partitions || use_op_partitions);
          // if (use_nop_partitions) wick.set_nop_partitions({{1, 2}});
          if (use_op_partitions) wick.set_op_partitions({{0, 1}, {2, 3}});
          auto wick_result = wick.compute();
          // print(oss.str() + L" (nopseq only) ", wick_result);
          if (use_op_partitions) {
            REQUIRE(wick_result->is<Product>());
            REQUIRE(wick_result->size() == 4 /* factors */);
          } else {
            REQUIRE(wick_result->is<Sum>());
            REQUIRE(wick_result->size() == 4 /* summands */);
          }

          // multiply tensor factors and expand
          auto wick_result_2 =
              ex<Tensor>(L"g", bra{L"p_1", L"p_2"}, ket{L"p_3", L"p_4"},
                         Symmetry::Antisymm) *
              ex<Tensor>(L"t", bra{L"a_4"}, ket{L"i_4"}, Symmetry::Antisymm) *
              ex<Tensor>(L"t", bra{L"a_5"}, ket{L"i_5"}, Symmetry::Antisymm) *
              wick_result;
          expand(wick_result_2);
          // what used to be external indices now are dummy: every index is
          // a dummy
          {
            auto scope = scoped_canonicalize_options(
                CanonicalizeOptions::default_options().copy_and_set(
                    container::set<Index>{}));
            wick.reduce(wick_result_2);
          }
          rapid_simplify(wick_result_2);
          {
            auto scope = scoped_canonicalize_options(
                CanonicalizeOptions::default_options().copy_and_set(
                    CanonicalizationMethod::Complete));
            canonicalize(wick_result_2);
          }
          rapid_simplify(wick_result_2);

          // std::wcout << wick_result_2.to_latex() << std::endl;
          REQUIRE(wick_result_2->size() == 3 /* factors */);
          REQUIRE(to_latex(wick_result_2) ==
                  L"{{{4}}"
                  L"{\\bar{g}^{{a_1}{a_2}}_{{i_1}{i_2}}}{t^{{i_1}}_{{a_1}}}{"
                  L"t^{{i_"
                  L"2}}_{{a_"
                  L"2}}}}");
        }  // use_op_partitions
      }    // use_nop_partitions
    }

    // 2-body ^ 1-body ^ 2-body with dependent (PNO) indices
    SECTION("wick(P2*H1*T2)") {
      auto opseq =
          ex<FNOperatorSeq>(FNOperator(cre({L"i_1", L"i_2"}),
                                       ann({Index(L"a_1", {L"i_1", L"i_2"}),
                                            Index(L"a_2", {L"i_1", L"i_2"})}),
                                       V),
                            FNOperator(cre({L"p_1"}), ann({L"p_2"})),
                            FNOperator(cre({Index(L"a_3", {L"i_3", L"i_4"}),
                                            Index(L"a_4", {L"i_3", L"i_4"})}),
                                       ann({L"i_3", L"i_4"})));
      auto wick = FWickTheorem{opseq};
      auto wick_result = wick.compute();
      REQUIRE(wick_result->is<Sum>());
      REQUIRE(wick_result->size() == 16);

      // multiply tensor factors and expand
      auto wick_result_2 =
          ex<Tensor>(reserved::antisymm_label(), bra{L"i_1", L"i_2"},
                     ket{Index{L"a_1", {L"i_1", L"i_2"}},
                         Index{L"a_2", {L"i_1", L"i_2"}}},
                     Symmetry::Antisymm) *
          ex<Tensor>(L"f", bra{L"p_1"}, ket{L"p_2"}, Symmetry::Antisymm) *
          ex<Tensor>(L"t",
                     bra{Index{L"a_3", {L"i_3", L"i_4"}},
                         Index{L"a_4", {L"i_3", L"i_4"}}},
                     ket{L"i_3", L"i_4"}, Symmetry::Antisymm) *
          wick_result;
      expand(wick_result_2);
      // what used to be external indices now are dummy: every index is
      // a dummy
      {
        auto scope = scoped_canonicalize_options(
            CanonicalizeOptions::default_options().copy_and_set(
                container::set<Index>{}));
        wick.reduce(wick_result_2);
      }
      rapid_simplify(wick_result_2);
      canonicalize(wick_result_2);
      rapid_simplify(wick_result_2);
    }

    // 2=body ^ 2-body ^ 2-body ^ 2-body with dependent (PNO) indices
    SECTION("wick(P2*H2*T2*T2)") {
      for (auto&& use_nop_partitions : {false}) {
        // use_op_partitions=false reduces/canonicalizes a 544-term sum
        // (vs. 7 for =true) and dominates this section's runtime; skip it
        // where long tests are skipped, keeping the =true path so the
        // partitioning and reduction pipeline are still exercised.
#ifdef SEQUANT_SKIP_LONG_TESTS
        for (auto&& use_op_partitions : {true}) {
#else
        for (auto&& use_op_partitions : {true, false}) {
#endif
          std::wostringstream oss;
          oss << "use_{nop,op}_partitions={" << use_nop_partitions << ","
              << use_op_partitions << "}: P2*H2*T2*T2(PNO) = ";

          auto opseq = ex<FNOperatorSeq>(
              FNOperator(cre({L"i_1", L"i_2"}),
                         ann({Index(L"a_1", {L"i_1", L"i_2"}),
                              Index(L"a_2", {L"i_1", L"i_2"})}),
                         V),
              FNOperator(cre({L"p_1", L"p_2"}), ann({L"p_3", L"p_4"})),
              FNOperator(cre({Index(L"a_3", {L"i_3", L"i_4"}),
                              Index(L"a_4", {L"i_3", L"i_4"})}),
                         ann({L"i_3", L"i_4"})),
              FNOperator(cre({Index(L"a_5", {L"i_5", L"i_6"}),
                              Index(L"a_6", {L"i_5", L"i_6"})}),
                         ann({L"i_5", L"i_6"})));
          auto wick = FWickTheorem{opseq};
          wick.set_nop_connections({{1, 2}, {1, 3}}).use_topology(true);

          if (use_nop_partitions) wick.set_nop_partitions({{2, 3}});
          if (use_op_partitions)
            wick.set_op_partitions({{0, 1},
                                    {2, 3},
                                    {4, 5},
                                    {6, 7},
                                    {8, 9},
                                    {10, 11},
                                    {12, 13},
                                    {14, 15}});
          auto wick_result = wick.compute();
          REQUIRE(wick_result->is<Sum>());
          if (use_op_partitions) {
            REQUIRE(wick_result->size() == 7);
          } else {
            REQUIRE(wick_result->size() == 544);
          }

          // multiply tensor factors and expand
          auto wick_result_2 =
              ex<Constant>(rational{1, 256}) *
              ex<Tensor>(reserved::antisymm_label(), bra{L"i_1", L"i_2"},
                         ket{Index{L"a_1", {L"i_1", L"i_2"}},
                             Index{L"a_2", {L"i_1", L"i_2"}}},
                         Symmetry::Antisymm) *
              ex<Tensor>(L"g", bra{L"p_1", L"p_2"}, ket{L"p_3", L"p_4"},
                         Symmetry::Antisymm) *
              ex<Tensor>(L"t",
                         bra{Index{L"a_3", {L"i_3", L"i_4"}},
                             Index{L"a_4", {L"i_3", L"i_4"}}},
                         ket{L"i_3", L"i_4"}, Symmetry::Antisymm) *
              ex<Tensor>(L"t",
                         bra{Index{L"a_5", {L"i_5", L"i_6"}},
                             Index{L"a_6", {L"i_5", L"i_6"}}},
                         ket{L"i_5", L"i_6"}, Symmetry::Antisymm) *
              wick_result;
          expand(wick_result_2);
          wick.reduce(wick_result_2);
          rapid_simplify(wick_result_2);
          canonicalize(wick_result_2);
          canonicalize(wick_result_2);
          canonicalize(wick_result_2);
          rapid_simplify(wick_result_2);

          //        std::wcout << oss.str() << to_latex_align(wick_result_2, 20)
          //                   << std::endl;
          REQUIRE(wick_result_2->is<Sum>());
          REQUIRE(wick_result_2->size() == 4);
        }  // use_op_partitions
      }    // use_nop_partitions
    }

#if 1
    // 3-body ^ 2-body ^ 2-body ^ 3-body
    SECTION("wick(P3*H2*T2*T3)") {
      constexpr bool connected_only = true;
      constexpr bool topology = true;
      auto P3 =
          ex<Constant>(rational{1, 36}) *
          ex<Tensor>(reserved::antisymm_label(), bra{L"i_1", L"i_2", L"i_3"},
                     ket{L"a_1", L"a_2", L"a_3"}, Symmetry::Antisymm) *
          ex<FNOperator>(cre{L"i_1", L"i_2", L"i_3"},
                         ann{L"a_1", L"a_2", L"a_3"});
      auto H2 = ex<Constant>(rational{1, 4}) *
                ex<Tensor>(L"g", bra{L"p_1", L"p_2"}, ket{L"p_3", L"p_4"},
                           Symmetry::Antisymm) *
                ex<FNOperator>(cre{L"p_1", L"p_2"}, ann{L"p_3", L"p_4"});
      auto T2 = ex<Constant>(rational{1, 4}) *
                ex<Tensor>(L"t", bra{L"a_4", L"a_5"}, ket{L"i_4", L"i_5"},
                           Symmetry::Antisymm) *
                ex<FNOperator>(cre{L"a_4", L"a_5"}, ann{L"i_4", L"i_5"});
      auto T3 = ex<Constant>(rational{1, 36}) *
                ex<Tensor>(L"t", bra{L"a_6", L"a_7", L"a_8"},
                           ket{L"i_6", L"i_7", L"i_8"}, Symmetry::Antisymm) *
                ex<FNOperator>(cre{L"a_6", L"a_7", L"a_8"},
                               ann{L"i_6", L"i_7", L"i_8"});
      FWickTheorem wick{P3 * H2 * T2 * T3};
      wick.use_topology(topology);
      if (connected_only) wick.set_nop_connections({{1, 2}, {1, 3}});
      auto wick_result = wick.compute();

      // std::wcout << "P3*H2*T2*T3 = " << to_latex_align(wick_result, 20)
      //            << std::endl;
      REQUIRE(wick_result->is<Sum>());
      REQUIRE(
          wick_result->size() ==
          (connected_only ? 7 : 9));  // 9 = 2 disconnected + 7 connected terms
    }
#endif

    // misc examples with diagonal operators
    SECTION("diagonals") {
      // example with "diagonal" operator from Nick Mayhall
      {
        // sequence of individual ops; p_1 appears twice, hence every index is
        // named to keep it external
        const auto ops = {fann("p_1"), fcre("p_2"), fcre("p_3"),
                          fann("p_5"), fann("p_4"), fcre("p_1")};
        FWickTheorem w(ops);
        ExprPtr wresult;
        {
          auto scope = scoped_canonicalize_options(
              CanonicalizeOptions::default_options().copy_and_set(
                  container::set<Index>{Index{L"p_1"}, Index{L"p_2"},
                                        Index{L"p_3"}, Index{L"p_4"},
                                        Index{L"p_5"}}));
          REQUIRE_NOTHROW(w.full_contractions(false).compute());
          wresult = FWickTheorem{ops}.full_contractions(false).compute();
        }

        auto result0 =
            wresult * ex<Constant>(ratio(1, 4)) *
            ex<Tensor>(L"v", bra{L"p_2", L"p_3"}, ket{L"p_4", L"p_5"},
                       Symmetry::Antisymm) *
            ex<Tensor>(L"w", bra{}, ket{}, aux{L"p_1"}, Symmetry::Nonsymm);
        // std::wcout << "before expand: op = " << to_latex(op) << std::endl;
        expand(result0);
        // std::wcout << "after expand: op = " << to_latex(op) << std::endl;

        {
          // what used to be external indices are now dummy indices: every
          // index is a dummy
          auto scope = scoped_canonicalize_options(
              CanonicalizeOptions::default_options().copy_and_set(
                  container::set<Index>{}));
          w.reduce(result0);
          // std::wcout << "after reduce: op = " << to_latex_align(result0,
          // 3) << std::endl;
          simplify(result0);
        }
        // sequant::wprintf(L"after simplify: op = ", to_latex_align(result0,
        // 3), L"\n");

        auto Ld_H2_L =
            ex<Constant>(ratio(1, 4)) *
            ex<Tensor>(L"v", bra{L"p_2", L"p_3"}, ket{L"p_4", L"p_5"},
                       Symmetry::Antisymm) *
            ex<Tensor>(L"w", bra{}, ket{}, aux{L"p_1"}, Symmetry::Nonsymm) *
            fannx("p_1") * fcrex("p_2") * fcrex("p_3") * fannx("p_5") *
            fannx("p_4") * fcrex("p_1");
        auto result1 = FWickTheorem{Ld_H2_L}.full_contractions(false).compute();
        {
          auto scope = scoped_canonicalize_options(
              CanonicalizeOptions::default_options().copy_and_set(
                  container::set<Index>{}));
          simplify(result1);
        }
        // sequant::wprintf(to_latex_align(Ld_H2_L), L" = \n",
        // to_latex_align(result1, 0, 2), L"\n");
        REQUIRE(result0 == result1);

        auto Ld_H2N_L =
            ex<Constant>(ratio(1, 4)) *
            ex<Tensor>(L"v", bra{L"p_2", L"p_3"}, ket{L"p_4", L"p_5"},
                       Symmetry::Antisymm) *
            ex<Tensor>(L"w", bra{}, ket{}, aux{L"p_1"}, Symmetry::Nonsymm) *
            fannx("p_1") *
            ex<FNOperator>(cre({L"p_2", L"p_3"}), ann({L"p_4", L"p_5"})) *
            fcrex("p_1");
        auto result2 =
            FWickTheorem{Ld_H2N_L}.full_contractions(false).compute();
        {
          auto scope = scoped_canonicalize_options(
              {.method = CanonicalizationMethod::Complete,
               .named_indices = container::set<Index>{}});
          simplify(result2);
        }
        // sequant::wprintf(to_latex_align(Ld_H2N_L), L" = \n",
        //                  to_latex_align(result2, 0, 2), L"\n");
        REQUIRE(result2.as<Sum>().size() == 5);
        // Sum-term ordering depends on the tensors' braket and column
        // symmetries; the canonical sort key for these ã·v̄·w terms reflects the
        // fixed (Context-independent) Tensor ctor defaults -- notably w, which
        // carries no bra/ket and so is column-Nonsymm by default -- and shifted
        // vs the previous (Context-Symm) ordering. The expression is
        // mathematically unchanged (same five terms, reordered).
        REQUIRE(
            result2.to_latex() ==
            L"{ \\bigl( - "
            L"{{{\\frac{1}{4}}}{\\tilde{a}^{{p_3}{p_4}{p_5}}_{{p_1}{p_2}{p_5}}}"
            L"{\\bar{v}^{{p_1}{p_2}}_{{p_3}{p_4}}}{w^{}_{}[{p_5}]}} - "
            L"{{{\\frac{1}{2}}}{\\tilde{a}^{{e_1}{p_3}}_{{p_1}{p_2}}}{\\bar{v}^"
            L"{{p_1}{p_2}}_{{e_1}{p_3}}}{w^{}_{}[{e_1}]}} + "
            L"{{{\\frac{1}{4}}}{\\tilde{a}^{{p_3}{p_4}}_{{p_1}{p_2}}}{\\bar{v}^"
            L"{{p_1}{p_2}}_{{p_3}{p_4}}}{w^{}_{}[{e_1}]}} + "
            L"{{\\tilde{a}^{{p_2}}_{{p_1}}}{\\bar{v}^{{e_1}{p_1}}_{{e_1}{p_2}}}"
            L"{w^{}_{}[{e_1}]}} - "
            L"{{{\\frac{1}{2}}}{\\tilde{a}^{{p_2}{p_3}}_{{e_1}{p_1}}}{\\bar{v}^"
            L"{{e_1}{p_1}}_{{p_2}{p_3}}}{w^{}_{}[{e_1}]}}\\bigr) }");
      }

      // simplified example with "diagonal" operator from the paper, inspired by
      // the last example
      {
        auto _ = set_scoped_default_context(
            get_default_context_snapshot().set(mbpt::make_min_sr_spaces()));

        auto input =
            fannx(Index{"p_1", {L"i_1"}}) *
            (ex<Tensor>(L"h", bra{}, ket{}, aux{L"p_3"}, Symmetry::Nonsymm) *
             ex<FNOperator>(cre({L"p_3"}), ann({L"p_3"}))) *
            fcrex(Index{"p_2", {L"i_2"}});
        auto result = FWickTheorem{input}.full_contractions(false).compute();
        simplify(result);
        REQUIRE(result.as<Sum>().size() == 5);

        // clang-format off
        // h is aux-only (no bra/ket particle columns) -> column-Nonsymm, like
        // the programmatic h in `input`; pin it so the parsed reference matches
        // the fixed-default programmatic ctor (overlaps/deltas stay Symm)
        auto expected = deserialize(
            "- h{;;p_3}:N-N-N ã{p_1<i_1>,p_3;p_2<i_2>,p_3}"
            "+ h{;;p_3}:N-N-N δ{p_1<i_1>;a_1<i_1>} δ{a_2<i_2>;p_2<i_2>} ã{p_3;p_3} s{a_1<i_1>;a_2<i_2>} "
            "- h{;;a_1}:N-N-N δ{a_2<i_2>;p_2<i_2>} ã{p_1<i_1>;a_1} s{a_1;a_2<i_2>} "
            "- h{;;a_2}:N-N-N δ{p_1<i_1>;a_1<i_1>} s{a_1<i_1>;a_2} ã{a_2;p_2<i_2>} "
            "+ h{;;a_3}:N-N-N δ{p_1<i_1>;a_1<i_1>} δ{a_2<i_2>;p_2<i_2>} s{a_1<i_1>;a_3} s{a_3;a_2<i_2>} ");
        // clang-format on
        simplify(expected);

        REQUIRE(result == expected);
      }

      // quasi-diagonal example, with some indices in covariant expression
      // fixed, as in the pair-specific densities used to produce PNOs
      {
        // Make all spaces Real so the deserialized ':A-C-S' Hermitian braket
        // trait resolves to Symm at *Tensor construction* time (via
        // base_field). This preserves master's pre-removal semantics of
        // `.set(BraKetSymmetry::Symm)` on the Context — which in master only
        // affected tensors *created after* the set; the t tensors below were
        // deserialized first and stored a Conjugate braket_symmetry_, but
        // vac_av's new intermediates inherited Symm from the Context. Putting
        // the t tensors themselves into Symm via `:A-C-S` overspecifies and
        // collapses canonical externals (i_1, i_2 internalize).
        auto sr_reg = std::make_shared<sequant::IndexBasisRegistry>(
            *get_default_context().index_basis_registry());
        std::vector<std::wstring> keys;
        for (auto const& s : *sr_reg) keys.push_back(s.base_key());
        for (auto const& k : keys)
          if (!k.empty()) sr_reg->field(k, Field::Real);
        auto resetter = sequant::set_scoped_default_context(
            Context(get_default_context())
                .set(sr_reg)
                .set(CanonicalizeOptions::default_options().copy_and_set(
                    container::set<Index>{L"i_1", L"i_2", L"a_1", L"a_2"})));
        auto expr = sequant::deserialize(
            L"1/8 t{i1,i2;a3,a4}:A-C-S * ã{a3,a4;i1,i2} * ã{;a1} * ã{a2} * "
            L"t{a5,a6;i3,i4}:A-C-S * ã{i3,i4;a5,a6}");
        // std::wcout << expr.to_latex() << "\n";
        auto rdm1_so = sequant::mbpt::tensor::vac_av(expr);
        // std::wcout << "SO RDM: " << rdm1_so.to_latex() << "\n";
        REQUIRE_THAT(
            rdm1_so,
            EquivalentTo(
                L"t{a_2,a_3;i_2,i_1}:A-C-S * t{i_2,i_1;a_1,a_3}:A-C-S"));

        // N.B. closed-shell spintrace expects ext groups to consist of pairs of
        // indices
        auto rdm1_sf = sequant::mbpt::spintrace(
            rdm1_so, {{L"a_1", L"a_2"}, {L"i_1"}, {L"i_2"}},
            /* spin-free = */ true);
        simplify(rdm1_sf);
        // std::wcout << "SF RDM: " << rdm1_sf.to_latex() << "\n";
        REQUIRE_THAT(
            rdm1_sf,
            EquivalentTo(
                L"4 t{i_1,i_2;a_1,a_3}:N-C-S * t{a_3,a_2;i_2,i_1}:N-C-S + 4 "
                L"t{i_1,i_2;a_3,a_1}:N-C-S * t{a_3,a_2;i_1,i_2}:N-C-S - 2 "
                L"t{i_1,i_2;a_1,a_3}:N-C-S * t{a_3,a_2;i_1,i_2}:N-C-S - 2 "
                L"t{i_1,i_2;a_3,a_1}:N-C-S * t{a_3,a_2;i_2,i_1}:N-C-S"));
      }

      // triples variant of the previous case
      {
        // Field::Real preprocessing: see doubles variant above.
        auto sr_reg = std::make_shared<sequant::IndexBasisRegistry>(
            *get_default_context().index_basis_registry());
        std::vector<std::wstring> keys;
        for (auto const& s : *sr_reg) keys.push_back(s.base_key());
        for (auto const& k : keys)
          if (!k.empty()) sr_reg->field(k, Field::Real);
        auto resetter = sequant::set_scoped_default_context(
            Context(get_default_context())
                .set(sr_reg)
                .set(CanonicalizeOptions::default_options().copy_and_set(
                    container::set<Index>{L"i_1", L"i_2", L"i_3", L"a_4",
                                          L"a_5"})));
        auto expr = sequant::deserialize(
            L"1/216 t{i1,i2,i3;a1,a2,a3}:A-C-S * ã{a1,a2,a3;i1,i2,i3} * "
            L"ã{;a4} * ã{a5} * "
            L"t{a6,a7,a8;i4,i5,i6}:A-C-S * ã{i4,i5,i6;a6,a7,a8}");
        // std::wcout << expr.to_latex() << "\n";
        auto rdm1_so = sequant::mbpt::tensor::vac_av(expr);
        // std::wcout << "SO RDM: " << rdm1_so.to_latex() << "\n";
        REQUIRE_THAT(rdm1_so,
                     EquivalentTo(L"1/2 t{a_1,a_2,a_5;i_3,i_2,i_1}:A-C-S * "
                                  L"t{i_3,i_2,i_1;a_1,a_2,a_4}:A-C-S"));

        // N.B. closed-shell spintrace expects ext groups to consist of pairs of
        // indices
        auto rdm1_sf = sequant::mbpt::spintrace(
            rdm1_so, {{L"a_4", L"a_5"}, {L"i_1"}, {L"i_2"}, {L"i_3"}},
            /* spin-free = */ true);
        simplify(rdm1_sf);
        // std::wcout << "ST RDM: " << rdm1_sf.to_latex() << "\n";

        const std::wstring expected =
            L"8 t{a_1,a_5,a_2;i_3,i_1,i_2}:N-C-S * "
            L"t{i_3,i_2,i_1;a_1,a_2,a_4}:N-C-S + 2 "
            L"t{a_1,a_2,a_5;i_1,i_3,i_2}:N-C-S * "
            L"t{i_3,i_2,i_1;a_1,a_2,a_4}:N-C-S - 4 "
            L"t{a_1,a_5,a_2;i_3,i_1,i_2}:N-C-S * "
            L"t{i_2,i_3,i_1;a_1,a_2,a_4}:N-C-S + 2 "
            L"t{a_1,a_2,a_5;i_3,i_1,i_2}:N-C-S * "
            L"t{i_1,i_2,i_3;a_1,a_2,a_4}:N-C-S - 4 "
            L"t{a_1,a_2,a_5;i_3,i_1,i_2}:N-C-S * "
            L"t{i_3,i_2,i_1;a_1,a_2,a_4}:N-C-S - 4 "
            L"t{a_1,a_5,a_2;i_3,i_1,i_2}:N-C-S * "
            L"t{i_3,i_1,i_2;a_1,a_2,a_4}:N-C-S + 2 "
            L"t{a_1,a_5,a_2;i_3,i_1,i_2}:N-C-S * "
            L"t{i_1,i_3,i_2;a_1,a_2,a_4}:N-C-S - 4 "
            L"t{a_1,a_2,a_5;i_1,i_3,i_2}:N-C-S * "
            L"t{i_3,i_1,i_2;a_1,a_2,a_4}:N-C-S + 8 "
            L"t{a_1,a_5,a_2;i_1,i_3,i_2}:N-C-S * "
            L"t{i_1,i_2,i_3;a_1,a_2,a_4}:N-C-S - 4 "
            L"t{a_1,a_2,a_5;i_1,i_3,i_2}:N-C-S * "
            L"t{i_1,i_2,i_3;a_1,a_2,a_4}:N-C-S + 8 "
            L"t{a_1,a_2,a_5;i_1,i_3,i_2}:N-C-S * "
            L"t{i_1,i_3,i_2;a_1,a_2,a_4}:N-C-S - 4 "
            L"t{a_1,a_5,a_2;i_3,i_1,i_2}:N-C-S * "
            L"t{i_1,i_2,i_3;a_1,a_2,a_4}:N-C-S - 4 "
            L"t{a_1,a_5,a_2;i_1,i_3,i_2}:N-C-S * "
            L"t{i_3,i_2,i_1;a_1,a_2,a_4}:N-C-S + 2 "
            L"t{a_1,a_5,a_2;i_3,i_1,i_2}:N-C-S * "
            L"t{i_2,i_1,i_3;a_1,a_2,a_4}:N-C-S - 4 "
            L"t{a_1,a_5,a_2;i_1,i_3,i_2}:N-C-S * "
            L"t{i_2,i_1,i_3;a_1,a_2,a_4}:N-C-S + 2 "
            L"t{a_1,a_5,a_2;i_1,i_3,i_2}:N-C-S * "
            L"t{i_3,i_1,i_2;a_1,a_2,a_4}:N-C-S + 2 "
            L"t{a_1,a_5,a_2;i_1,i_3,i_2}:N-C-S * "
            L"t{i_2,i_3,i_1;a_1,a_2,a_4}:N-C-S - 4 "
            L"t{a_1,a_5,a_2;i_1,i_3,i_2}:N-C-S * "
            L"t{i_1,i_3,i_2;a_1,a_2,a_4}:N-C-S";
        REQUIRE_THAT(rdm1_sf, EquivalentTo(expected));
      }
    }
  }
}
#endif

TEST_CASE("wick_nop_canonicalization", "[algorithms][wick]") {
  using namespace sequant;

  // a sum of products of normal operators whose partial contractions are a
  // delta times a normal operator
  auto make_input = [] {
    ExprPtr sum = ex<Constant>(0);
    for (int k = 0; k != 6; ++k) {
      auto i = [k](int n) { return L"i_" + std::to_wstring(4 * k + n); };
      sum += ex<FNOperator>(cre({i(4)}), ann({i(3)})) *
             ex<FNOperator>(cre({i(2)}), ann({i(1)}));
    }
    canonicalize(sum);
    REQUIRE(sum->is<Sum>());
    REQUIRE(sum->size() == 6);
    return sum;
  };
  auto terms = [](const ExprPtr& expr) {
    std::vector<std::wstring> result;
    if (expr->is<Sum>()) {
      for (auto&& term : *expr) result.push_back(term->to_latex());
    } else
      result.push_back(expr->to_latex());
    std::sort(result.begin(), result.end());
    return result;
  };

  // regression test for #651: per-summand WickTheorems run concurrently and
  // must neither enable nor disable normal operator canonicalization for each
  // other, so every term equals that of the summand computed on its own
  SECTION("per-summand computations") {
    // Wick spells a partial contraction as the delta followed by the
    // surviving normal operator; with the operator labels cardinal before the
    // delta, the lexicographic step of a complete canonicalization reorders
    // every such term, whatever the labels hash to (the graph step alone
    // orders by canonical vertex order, which depends on the label hashes)
    auto cardinal = set_scoped_modified_default_context([](Context& ctx) {
      container::vector<std::wstring> labels{reserved::antisymm_label(),
                                             reserved::symm_label(),
                                             reserved::transposition_label()};
      for (const auto& label : FNOperator::labels()) labels.push_back(label);
      labels.push_back(reserved::kronecker_label());
      ctx.set_cardinal_tensor_labels(std::move(labels));
      ctx.set(CanonicalizeOptions::default_options().copy_and_set(
          CanonicalizationMethod::Complete));
    });
    const auto input = make_input();
    std::vector<std::wstring> expected;
    // terms that canonicalization of their normal operators would change
    int reorderable_terms = 0;
    for (auto&& summand : *input) {
      const auto summand_result =
          FWickTheorem{summand->clone()}.full_contractions(false).compute(
              false, /* skip_input_canonicalization */ true);
      REQUIRE(summand_result->is<Sum>());
      for (auto&& term : *summand_result) {
        auto canonical_term = term->clone();
        canonicalize(canonical_term);
        if (canonical_term->to_latex() != term->to_latex()) ++reorderable_terms;
      }
      const auto summand_terms = terms(summand_result);
      expected.insert(expected.end(), summand_terms.begin(),
                      summand_terms.end());
    }
    std::sort(expected.begin(), expected.end());
    REQUIRE(reorderable_terms > 0);

    for (int rep = 0; rep != 4; ++rep) {
      CHECK(terms(FWickTheorem{input->clone()}
                      .full_contractions(false)
                      .compute()) == expected);
    }
    {
      const auto nthreads = num_threads();
      set_num_threads(1);
      auto restore_nthreads = sequant::detail::make_scope_exit(
          [nthreads] { set_num_threads(nthreads); });
      CHECK(terms(FWickTheorem{input->clone()}
                      .full_contractions(false)
                      .compute()) == expected);
    }
  }

  SECTION("user canonicalizer of a normal operator label survives") {
    const auto& label = FNOperator::labels()[1];
    const auto custom = std::make_shared<DefaultTensorCanonicalizer>();
    auto scoped = set_scoped_default_context(
        Context(get_default_context()).set_tensor_canonicalizer(label, custom));
    FWickTheorem{make_input()}.full_contractions(false).compute();
    CHECK(get_default_context().nondefault_tensor_canonicalizer_ptr(label) ==
          custom);
    CHECK(!get_default_context().nondefault_tensor_canonicalizer_ptr(
        FNOperator::labels()[0]));
  }

  // #651 as reported: the canonicalizer is registered process-wide
  SECTION("process-wide canonicalizer of a normal operator label survives") {
    const auto& label = FNOperator::labels()[1];
    const auto custom = std::make_shared<DefaultTensorCanonicalizer>();
    const auto initial_ctx = get_default_context();
    auto restore = sequant::detail::make_scope_exit(
        [&initial_ctx] { set_default_context(initial_ctx); });
    set_default_context(
        Context(initial_ctx).set_tensor_canonicalizer(label, custom));
    FWickTheorem{make_input()}.full_contractions(false).compute();
    CHECK(get_default_context().nondefault_tensor_canonicalizer_ptr(label) ==
          custom);
    CHECK(!get_default_context().nondefault_tensor_canonicalizer_ptr(
        FNOperator::labels()[0]));
  }
}

TEST_CASE("wick_input_canonicalization", "[algorithms][wick][valgrind_skip]") {
  using namespace sequant;

  // only Complete canonicalization marks its result
  auto complete_ctx = get_default_context();
  complete_ctx.set(
      CanonicalizeOptions{.method = CanonicalizationMethod::Complete});
  auto complete_resetter = set_scoped_default_context(complete_ctx);

  Index::reset_tmp_index();

  auto make_h2t2 = [] {
    return ex<Tensor>(L"g", bra{L"p_1", L"p_2"}, ket{L"p_3", L"p_4"},
                      Symmetry::Antisymm) *
           ex<FNOperator>(cre({L"p_1", L"p_2"}), ann({L"p_4", L"p_3"})) *
           ex<Tensor>(L"t", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"},
                      Symmetry::Antisymm) *
           ex<FNOperator>(cre({L"a_1", L"a_2"}), ann({L"i_1", L"i_2"}));
  };
  auto make_h1t1 = [] {
    return ex<Tensor>(L"f", bra{L"p_1"}, ket{L"p_2"}) *
           ex<FNOperator>(cre({L"p_1"}), ann({L"p_2"})) *
           ex<Tensor>(L"t", bra{L"a_1"}, ket{L"i_1"}) *
           ex<FNOperator>(cre({L"a_1"}), ann({L"i_1"}));
  };

  SECTION("a Product input is fully canonicalized") {
    // N.B. the input is canonicalized in place
    auto input = make_h2t2();
    ExprPtr result;
    const auto nrapid = count_product_canonicalizations(
        [&] { result = FWickTheorem{input}.compute(); },
        {CanonicalizationMethod::Rapid});
    REQUIRE(nrapid == 0);

    // and not at all if already canonical, with the same result
    auto canonical_input = make_h2t2();
    canonicalize(canonical_input);
    REQUIRE(canonical_input->is_canonical());
    auto noncanonical_input = make_h2t2();
    ExprPtr canonical_result;
    const auto ncanonical = count_product_canonicalizations(
        [&] { canonical_result = FWickTheorem{canonical_input}.compute(); });
    const auto nnoncanonical = count_product_canonicalizations(
        [&] { result = FWickTheorem{noncanonical_input}.compute(); });
    REQUIRE(ncanonical + 1 == nnoncanonical);
    REQUIRE(to_latex(canonical_result) == to_latex(result));
  }

  SECTION("a Sum input is fully canonicalized") {
    auto canonical_input = make_h2t2() + make_h1t1();
    canonicalize(canonical_input);
    REQUIRE(canonical_input->is_canonical());
    // its summands are left in the canonical form that summands of a Sum get
    const auto opts = CanonicalizeOptions::default_options();
    const auto summand_opts =
        opts.copy_and_set(opts.method | CanonicalizationMethod::Topological)
            .copy_and_set(CanonicalizeOptions::IgnoreNamedIndexLabel::No);
    REQUIRE(canonical_input->size() == 2);
    for (const auto& summand : *canonical_input)
      REQUIRE(summand->is_canonical(summand_opts));

    auto noncanonical_input = make_h2t2() + make_h1t1();
    ExprPtr canonical_result, result;
    const auto ncanonical = count_product_canonicalizations(
        [&] { canonical_result = FWickTheorem{canonical_input}.compute(); });
    const auto nnoncanonical = count_product_canonicalizations(
        [&] { result = FWickTheorem{noncanonical_input}.compute(); });
    // the rapid and the full pass over each summand are skipped
    REQUIRE(ncanonical + 4 == nnoncanonical);
    REQUIRE(to_latex(canonical_result) == to_latex(result));
  }

  // canonicalization replaces a Sum of at most one summand, or a Product of
  // one factor with a unit scalar, by that term
  SECTION("a Sum input whose summands cancel") {
    auto input = make_h1t1() - make_h1t1();
    REQUIRE(FWickTheorem{input}.compute()->is_zero());
  }

  SECTION("a Sum input left with one summand") {
    auto reference = FWickTheorem{ex<Constant>(2) * make_h1t1()}.compute();
    for (auto input : {make_h1t1() + make_h1t1(),
                       ex<Sum>(ExprPtrList{ex<Constant>(2) * make_h1t1()})}) {
      auto result = FWickTheorem{input}.compute();
      REQUIRE(simplify(result - reference)->is_zero());
    }
  }

  SECTION("a Product input of one normal operator") {
    auto nop = ex<FNOperator>(cre({L"a_1"}), ann({L"i_1"}));
    REQUIRE(FWickTheorem{ex<Product>(1, ExprPtrList{nop->clone()})}
                .compute()
                ->is_zero());
    auto result = FWickTheorem{ex<Product>(1, ExprPtrList{nop->clone()})}
                      .full_contractions(false)
                      .compute();
    REQUIRE(simplify(result - nop)->is_zero());
  }

  // relies on the tensor-network rule that a contraction of a symmetric with
  // an antisymmetric pair of slots is zero
  SECTION("symmetric amplitude times antisymmetric operator") {
    auto input = ex<Tensor>(L"t", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"},
                            Symmetry::Symm) *
                 ex<FNOperator>(cre({L"a_1", L"a_2"}), ann({L"i_1", L"i_2"}));
    auto result = FWickTheorem{input}
                      .full_contractions(false)
                      .use_topology(false)
                      .compute();
    REQUIRE(result->is_zero());
  }
}

TEST_CASE("wick_lone_operator", "[algorithms][wick]") {
  using namespace sequant;

  auto ctx = get_default_context();
  ctx.set(sequant::mbpt::make_sr_spaces());
  ctx.set(Vacuum::Physical);
  auto ctx_resetter = set_scoped_default_context(ctx);

  // an expression that is one operator is contracted like a product of one
  auto check = [](const ExprPtr& nop) {
    auto in_product = [&nop] { return ex<Product>(ExprPtrList{nop->clone()}); };
    if (nop->is<FNOperator>()) {
      REQUIRE(FWickTheorem{nop->clone()}.compute()->is_zero());
      REQUIRE(FWickTheorem{nop->clone()}.full_contractions(false).compute() ==
              FWickTheorem{in_product()}.full_contractions(false).compute());
    } else {
      REQUIRE(BWickTheorem{nop->clone()}.compute()->is_zero());
      REQUIRE(BWickTheorem{nop->clone()}.full_contractions(false).compute() ==
              BWickTheorem{in_product()}.full_contractions(false).compute());
    }
  };
  check(ex<FNOperator>(cre({L"p_1"}), ann({L"p_2"})));
  check(ex<FNOperator>(cre(), ann({L"p_2"})));
  check(ex<BNOperator>(cre({L"p_1"}), ann({L"p_2"})));
  check(ex<BNOperator>(cre({L"p_1"}), ann()));

  // one without operators is kept as it is
  REQUIRE(FWickTheorem{ex<FNOperator>()}.compute() == ex<FNOperator>());
}

TEST_CASE("wick_other_statistics", "[algorithms][wick]") {
  using namespace sequant;

  // fermions relative to the Fermi vacuum, bosons relative to the physical one
  auto fctx = get_default_context();
  fctx.set(sequant::mbpt::make_sr_spaces());
  fctx.set(Vacuum::SingleProduct);
  auto bctx = fctx;
  bctx.set(Vacuum::Physical);
  auto ctx_resetter = set_scoped_default_context(
      {{Statistics::Arbitrary, fctx}, {Statistics::BoseEinstein, bctx}});

  auto f_ann = [](const Index& i) {
    return ex<FNOperator>(cre<std::vector<FOp>>{}, ann{fann(i)});
  };
  auto f_cre = [](const Index& i) {
    return ex<FNOperator>(cre{fcre(i)}, ann<std::vector<FOp>>{});
  };
  auto b_ann = [](const Index& i) {
    return ex<BNOperator>(cre<std::vector<BOp>>{}, ann{bann(i)});
  };
  auto b_cre = [](const Index& i) {
    return ex<BNOperator>(cre{bcre(i)}, ann<std::vector<BOp>>{});
  };
  auto nops_of = [](const ExprPtr& product, auto is_nop) {
    return product->as<Product>().factors() | ranges::views::filter(is_nop) |
           ranges::to_vector;
  };
  auto is_fnop = [](const ExprPtr& f) { return f->is<FNOperator>(); };
  auto is_bnop = [](const ExprPtr& f) { return f->is<BNOperator>(); };

  const Index a1(L"a_1"), a2(L"a_2"), p1(L"p_1"), p2(L"p_2");

  SECTION("the operators of the other statistics are kept in their order") {
    // each of the two orders of the bosonic operators
    for (const bool ann_first : {true, false}) {
      const auto b_left = ann_first ? b_ann(p1) : b_cre(p2);
      const auto b_right = ann_first ? b_cre(p2) : b_ann(p1);
      const auto input = f_ann(a1) * b_left * f_cre(a2) * b_right;

      auto f_result = FWickTheorem{input->clone()}.compute();
      REQUIRE(f_result->is<Product>());
      REQUIRE(nops_of(f_result, is_fnop).empty());
      const auto bnops = nops_of(f_result, is_bnop);
      REQUIRE(bnops.size() == 2);
      REQUIRE(*bnops[0] == *b_left);
      REQUIRE(*bnops[1] == *b_right);

      auto b_result = BWickTheorem{input->clone()}.compute();
      const auto fnops =
          ann_first ? nops_of(b_result, is_fnop) : std::vector<ExprPtr>{};
      if (ann_first) {
        REQUIRE(nops_of(b_result, is_bnop).empty());
        REQUIRE(fnops.size() == 2);
        REQUIRE(*fnops[0] == *f_ann(a1));
        REQUIRE(*fnops[1] == *f_cre(a2));
      } else {
        REQUIRE(b_result->is_zero());
      }

      // contracting the operators of one statistics, then of the other
      auto fb_result = BWickTheorem{f_result}.compute();
      if (ann_first) {
        REQUIRE_THAT(fb_result, EquivalentTo(L"δ{a_1;a_2} * δ{p_1;p_2}"));
        REQUIRE_THAT(FWickTheorem{b_result}.compute(),
                     EquivalentTo(L"δ{a_1;a_2} * δ{p_1;p_2}"));
      } else {
        REQUIRE(fb_result->is_zero());
      }
    }
  }

  SECTION("partial contractions") {
    const auto input = f_ann(a1) * b_ann(p1) * f_cre(a2) * b_cre(p2);
    auto fb =
        BWickTheorem{
            FWickTheorem{input->clone()}.full_contractions(false).compute()}
            .full_contractions(false)
            .compute();
    auto bf =
        FWickTheorem{
            BWickTheorem{input->clone()}.full_contractions(false).compute()}
            .full_contractions(false)
            .compute();
    simplify(fb);
    simplify(bf);
    // (δ - ã)(δ + b)
    REQUIRE(fb->is<Sum>());
    REQUIRE(fb->size() == 4);
    REQUIRE(simplify(fb - bf)->is_zero());
  }

  SECTION("operators coupled by tensors") {
    // k-th deexcitation that annihilates a boson, or its adjoint
    auto coupling = [&](int k, bool deexcitation) {
      const auto suffix = std::to_wstring(k);
      const Index i(L"i_" + suffix), a(L"a_" + suffix), p(L"p_" + suffix);
      return deexcitation
                 ? ex<Tensor>(L"g", bra{i}, ket{a}, aux{p}) *
                       ex<FNOperator>(cre{fcre(i)}, ann{fann(a)}) * b_ann(p)
                 : ex<Tensor>(L"g", bra{a}, ket{i}, aux{p}) *
                       ex<FNOperator>(cre{fcre(a)}, ann{fann(i)}) * b_cre(p);
    };

    auto fb = [](const ExprPtr& input, bool use_topology) {
      auto result =
          BWickTheorem{
              FWickTheorem{input->clone()}.use_topology(use_topology).compute()}
              .use_topology(use_topology)
              .compute();
      simplify(result);
      return result;
    };
    auto bf = [](const ExprPtr& input) {
      auto result =
          FWickTheorem{BWickTheorem{input->clone()}.compute()}.compute();
      simplify(result);
      return result;
    };

    const auto x2 = coupling(1, true) * coupling(2, false);
    REQUIRE_THAT(fb(x2, true),
                 EquivalentTo(L"g{i_1;a_1;p_1}:N-N-N * g{a_1;i_1;p_1}:N-N-N"));

    // equivalent operators: 4 fermionic times 2 bosonic full contractions,
    // which pair up
    const auto x4 = coupling(1, true) * coupling(2, true) * coupling(3, false) *
                    coupling(4, false);
    const auto x4_ref = fb(x4, false);
    REQUIRE(x4_ref->is<Sum>());
    REQUIRE(x4_ref->size() == 4);
    for (const auto& term : *x4_ref) {
      const auto scalar = term->as<Product>().scalar();
      REQUIRE((scalar == 2 || scalar == -2));
    }
    REQUIRE(simplify(fb(x4, true) - x4_ref)->is_zero());
    REQUIRE(simplify(bf(x4) - x4_ref)->is_zero());

    // the same operators interleaved: one contraction of each statistics
    const auto x4i = coupling(1, true) * coupling(2, false) *
                     coupling(3, true) * coupling(4, false);
    REQUIRE_THAT(fb(x4i, true),
                 EquivalentTo(L"g{i_1;a_1;p_1}:N-N-N * g{a_1;i_1;p_1}:N-N-N * "
                              L"g{i_2;a_2;p_2}:N-N-N * g{a_2;i_2;p_2}:N-N-N"));
    REQUIRE(simplify(fb(x4i, false) - fb(x4i, true))->is_zero());
    REQUIRE(simplify(bf(x4i) - fb(x4i, true))->is_zero());
  }

  SECTION("under a MultiProduct vacuum") {
    auto mpctx = fctx;
    mpctx.set(Vacuum::MultiProduct);
    auto mp_resetter = set_scoped_default_context(
        {{Statistics::Arbitrary, mpctx}, {Statistics::BoseEinstein, bctx}});
    const auto f = ex<FNOperator>(cre{fcre(p1)}, ann{fann(p2)}) *
                   ex<FNOperator>(cre{fcre(L"p_3")}, ann{fann(L"p_4")});
    // a term without fermionic operators is kept
    REQUIRE(FWickTheorem{b_ann(a1)}.compute() == b_ann(a1));
    // the bosonic operators multiply the fermionic result, as they are
    for (const auto& bb : {b_ann(a1) * b_cre(a2), b_cre(a2) * b_ann(a1)}) {
      for (const bool fc : {true, false}) {
        auto contract = [fc](const ExprPtr& input) {
          return FWickTheorem{input->clone()}.full_contractions(fc).compute();
        };
        const auto f_result = contract(f);
        REQUIRE(!f_result->is_zero());
        auto expected = f_result * bb;
        expand(expected);
        REQUIRE(simplify(contract(f * bb) - expected)->is_zero());
      }
    }
  }
}

TEST_CASE("wick_arbitrary_statistics", "[algorithms][wick]") {
  using namespace sequant;
  using WickTheorem = sequant::WickTheorem<Statistics::Arbitrary>;

  // fermions relative to the Fermi vacuum, bosons relative to the physical one
  auto fctx = get_default_context();
  fctx.set(sequant::mbpt::make_sr_spaces());
  fctx.set(Vacuum::SingleProduct);
  auto bctx = fctx;
  bctx.set(Vacuum::Physical);
  auto ctx_resetter = set_scoped_default_context(
      {{Statistics::Arbitrary, fctx}, {Statistics::BoseEinstein, bctx}});

  auto b_ann = [](const Index& i) {
    return ex<BNOperator>(cre<std::vector<BOp>>{}, ann{bann(i)});
  };
  auto b_cre = [](const Index& i) {
    return ex<BNOperator>(cre{bcre(i)}, ann<std::vector<BOp>>{});
  };
  // k-th deexcitation that annihilates a boson, or its adjoint
  auto coupling = [&](int k, bool deexcitation) {
    const auto suffix = std::to_wstring(k);
    const Index i(L"i_" + suffix), a(L"a_" + suffix), p(L"p_" + suffix);
    return deexcitation
               ? ex<Tensor>(L"g", bra{i}, ket{a}, aux{p}) *
                     ex<FNOperator>(cre{fcre(i)}, ann{fann(a)}) * b_ann(p)
               : ex<Tensor>(L"g", bra{a}, ket{i}, aux{p}) *
                     ex<FNOperator>(cre{fcre(a)}, ann{fann(i)}) * b_cre(p);
  };
  const Index p1(L"p_1"), p2(L"p_2");

  SECTION("operators of one statistics") {
    const auto f = ex<FNOperator>(cre{fcre(L"i_1")}, ann{fann(L"a_1")}) *
                   ex<FNOperator>(cre{fcre(L"a_2")}, ann{fann(L"i_2")});
    const auto b = b_ann(p1) * b_cre(p2);
    for (const bool fc : {true, false}) {
      REQUIRE(WickTheorem{f->clone()}.full_contractions(fc).compute() ==
              FWickTheorem{f->clone()}.full_contractions(fc).compute());
      REQUIRE(WickTheorem{b->clone()}.full_contractions(fc).compute() ==
              BWickTheorem{b->clone()}.full_contractions(fc).compute());
    }
    REQUIRE(WickTheorem{f->clone()}.compute(/* count_only = */ true) ==
            ex<Constant>(1));
    // lone operators
    REQUIRE(WickTheorem{b_ann(p1)}.compute()->is_zero());
    REQUIRE(WickTheorem{b_cre(p1)}.compute()->is_zero());
    // no operators
    const auto t = ex<Tensor>(L"t", bra{L"a_1"}, ket{L"i_1"});
    REQUIRE(WickTheorem{t->clone()}.compute() == t);
  }

  SECTION("operators of both statistics") {
    auto contract = [](const ExprPtr& input, bool full_contractions = true) {
      auto wick = WickTheorem{input->clone()};
      auto result = wick.full_contractions(full_contractions).compute();
      simplify(result);
      return result;
    };
    // the fermionic theorem, then the bosonic one
    auto contract_fb = [](const ExprPtr& input, bool full_contractions = true) {
      auto result = BWickTheorem{FWickTheorem{input->clone()}
                                     .full_contractions(full_contractions)
                                     .compute()}
                        .full_contractions(full_contractions)
                        .compute();
      simplify(result);
      return result;
    };

    const auto x2 = coupling(1, true) * coupling(2, false);
    REQUIRE_THAT(contract(x2),
                 EquivalentTo(L"g{i_1;a_1;p_1}:N-N-N * g{a_1;i_1;p_1}:N-N-N"));
    {
      // the contractions of both statistics are counted
      auto f_wick = FWickTheorem{x2->clone()};
      auto b_wick = BWickTheorem{f_wick.compute()};
      b_wick.compute();
      auto wick = WickTheorem{x2->clone()};
      wick.compute();
      REQUIRE(f_wick.stats().num_attempted_contractions > 0);
      REQUIRE(b_wick.stats().num_attempted_contractions > 0);
      REQUIRE(wick.stats().num_attempted_contractions ==
              f_wick.stats().num_attempted_contractions +
                  b_wick.stats().num_attempted_contractions);
    }
    // the adjoint order has no full contractions
    REQUIRE(contract(coupling(2, false) * coupling(1, true))->is_zero());

    const auto x4 = coupling(1, true) * coupling(2, true) * coupling(3, false) *
                    coupling(4, false);
    REQUIRE(contract(x4)->size() == 4);
    REQUIRE(simplify(contract(x4) - contract_fb(x4))->is_zero());

    // a sum whose terms differ in the statistics of their operators
    const auto sum =
        x2 + ex<Tensor>(L"h", bra{p2}, ket{p1}) * b_ann(p1) * b_cre(p2) +
        ex<Tensor>(L"f", bra{L"i_1"}, ket{L"i_2"}) *
            ex<FNOperator>(cre{fcre(L"i_1")}, ann{fann(L"i_2")});
    REQUIRE(contract(sum)->size() == 2);
    for (const bool fc : {true, false})
      REQUIRE(simplify(contract(sum, fc) - contract_fb(sum, fc))->is_zero());
    REQUIRE(contract(sum, false)->size() > 2);

    // counting: of the terms of one statistics each
    REQUIRE_THROWS_AS(WickTheorem{x2->clone()}.compute(/* count_only = */ true),
                      Exception);
    {
      const auto f = ex<FNOperator>(cre{fcre(L"i_1")}, ann{fann(L"a_1")}) *
                     ex<FNOperator>(cre{fcre(L"a_2")}, ann{fann(L"i_2")});
      const auto b = ex<BNOperator>(cre<std::vector<BOp>>{},
                                    ann{bann(L"p_1"), bann(L"p_2")}) *
                     ex<BNOperator>(cre{bcre(L"p_3"), bcre(L"p_4")},
                                    ann<std::vector<BOp>>{});
      const auto f_count = FWickTheorem{f->clone()}.compute(true);
      const auto b_count = BWickTheorem{b->clone()}.compute(true);
      REQUIRE(f_count == ex<Constant>(1));
      REQUIRE(b_count == ex<Constant>(2));
      REQUIRE(WickTheorem{f->clone() + b->clone()}.compute(true) ==
              ex<Constant>(3));
    }
  }

  SECTION("connections are between operators of one statistics") {
    // the fermionic operators 0 and 1 are the bosonic operators 0 and 2
    const auto input =
        coupling(1, true) * b_ann(L"p_3") * coupling(2, false) * b_cre(L"p_4");
    auto contract = [&input](auto&& configure) {
      auto wick = WickTheorem{input->clone()};
      configure(wick);
      auto result = wick.compute();
      simplify(result);
      return result;
    };
    const auto unconstrained = contract([](auto&) {});
    // the bosonic contractions are {0,2}{1,3} and {0,3}{1,2}
    REQUIRE(unconstrained->size() == 2);
    REQUIRE(contract([](auto& wick) {
              wick.set_nop_connections({{0, 1}}, Statistics::FermiDirac);
            }) == unconstrained);
    REQUIRE(
        contract([](auto& wick) {
          wick.set_nop_avoided_connections({{0, 1}}, Statistics::FermiDirac);
        })->is_zero());
    const auto b02 = contract([](auto& wick) {
      wick.set_nop_connections({{0, 2}}, Statistics::BoseEinstein);
    });
    const auto b03 = contract([](auto& wick) {
      wick.set_nop_avoided_connections({{0, 2}}, Statistics::BoseEinstein);
    });
    REQUIRE(b02->is<Product>());
    REQUIRE(b03->is<Product>());
    REQUIRE(simplify(b02 + b03 - unconstrained)->is_zero());
    // an ordinal counts the operators of its statistics only
    REQUIRE_THROWS_AS(
        contract([](auto& wick) {
          wick.set_nop_connections({{0, 2}}, Statistics::FermiDirac);
        }),
        Exception);

    auto wick = WickTheorem{input->clone()};
    REQUIRE_THROWS_AS(wick.set_nop_connections({{0, 1}}, Statistics::Arbitrary),
                      Exception);
    REQUIRE_THROWS_AS(
        wick.set_nop_connections({{0, 1}, {0, 1}}, Statistics::FermiDirac),
        Exception);
    REQUIRE_THROWS_AS(
        wick.set_nop_avoided_connections({{-1, 1}}, Statistics::BoseEinstein),
        Exception);
  }

  SECTION("full contractions of the operators of one statistics") {
    const auto input = coupling(1, true) * coupling(2, false);
    auto has = [](const ExprPtr& expr, auto is_nop) {
      bool found = false;
      expr->visit([&](const ExprPtr& e) { found = found || is_nop(e); }, true);
      return found;
    };
    auto is_fnop = [](const ExprPtr& e) { return e->is<FNOperator>(); };
    auto is_bnop = [](const ExprPtr& e) { return e->is<BNOperator>(); };

    auto f_partial = WickTheorem{input->clone()}
                         .full_contractions(false, Statistics::FermiDirac)
                         .compute();
    REQUIRE(has(f_partial, is_fnop));
    REQUIRE(!has(f_partial, is_bnop));
    auto b_partial = WickTheorem{input->clone()}
                         .full_contractions(false, Statistics::BoseEinstein)
                         .compute();
    REQUIRE(!has(b_partial, is_fnop));
    REQUIRE(has(b_partial, is_bnop));
    REQUIRE_THROWS_AS(WickTheorem{input->clone()}.full_contractions(
                          false, Statistics::Arbitrary),
                      Exception);
  }

  SECTION("bosons are relative to the physical vacuum only") {
    // the bosonic context is the fermionic one
    auto f_resetter = set_scoped_default_context(fctx);
    // a pair that the engine would not try to contract, and one it would
    for (const auto* space : {L"i", L"a"}) {
      const Index idx1(std::wstring(space) + L"_1");
      const Index idx2(std::wstring(space) + L"_2");
      REQUIRE_THROWS_AS(BWickTheorem{b_ann(idx1) * b_cre(idx2)}.compute(),
                        Exception);
      REQUIRE_THROWS_AS(WickTheorem{b_ann(idx1) * b_cre(idx2)}.compute(),
                        Exception);
    }
    REQUIRE_THROWS_AS(WickTheorem{b_ann(L"i_1")}.compute(), Exception);
  }

  SECTION("under a MultiProduct fermionic vacuum") {
    auto mpctx = fctx;
    mpctx.set(Vacuum::MultiProduct);
    auto mp_resetter = set_scoped_default_context(
        {{Statistics::Arbitrary, mpctx}, {Statistics::BoseEinstein, bctx}});
    const auto f = ex<FNOperator>(cre{fcre(p1)}, ann{fann(p2)}) *
                   ex<FNOperator>(cre{fcre(L"p_3")}, ann{fann(L"p_4")});
    const auto bb = b_ann(L"p_5") * b_cre(L"p_6");
    auto nterms = [](const ExprPtr& e) { return e->is<Sum>() ? e->size() : 1; };
    for (const bool fc : {true, false}) {
      const auto f_result =
          FWickTheorem{f->clone()}.full_contractions(fc).compute();
      const auto b_result =
          BWickTheorem{bb->clone()}.full_contractions(fc).compute();
      REQUIRE(!f_result->is_zero());
      REQUIRE(!b_result->is_zero());
      // terms of one statistics each
      REQUIRE(simplify(WickTheorem{f->clone() + bb->clone()}
                           .full_contractions(fc)
                           .compute() -
                       f_result - b_result)
                  ->is_zero());
      // a term with operators of both: every fermionic term times every
      // bosonic one
      const auto result = WickTheorem{f * bb}.full_contractions(fc).compute();
      REQUIRE(nterms(result) == nterms(f_result) * nterms(b_result));
      if (fc) {
        auto expected = f_result * b_result;
        expand(expected);
        REQUIRE(simplify(result - expected)->is_zero());
      }
    }
    REQUIRE(
        WickTheorem{f * b_cre(L"p_6") * b_ann(L"p_5")}.compute()->is_zero());
  }
}
