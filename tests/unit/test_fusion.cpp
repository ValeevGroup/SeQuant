#include <catch2/catch_test_macros.hpp>

#include "catch2_sequant.hpp"
#include "equal_after_expansion.hpp"

#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/optimize/fusion.hpp>

#include <string>
#include <string_view>

using namespace sequant;

namespace {

/// Fuses @p input and checks that the value is unchanged. Sums are priced low
/// such that fusion pays off for these small examples.
opt::FusionStats check(std::wstring_view input) {
  const ExprPtr expr = deserialize(input);
  opt::FusionStats stats;
  const ExprPtr fused = opt::fuse(expr, {.sum_element_cost = 1}, &stats);
  CAPTURE(toUtf8(std::wstring(input)));
  CAPTURE(toUtf8(serialize(fused)));
  REQUIRE(equal_after_expansion(expr, fused));
  REQUIRE(stats.cost_after <= stats.cost_before);
  return stats;
}

}  // namespace

TEST_CASE("fusion", "[optimize][fusion]") {
  SECTION("a factor common to two terms") {
    for (std::wstring_view input :
         {L"1/2 f{i3;i1} t{a1,a2;i2,i3} "
          L"+ 1/2 (f{i3;a3} t{a3;i1}) t{a1,a2;i2,i3}",
          L"1/8 g{a1,a2;a3,a4} t{a3,a4;i1,i2} "
          L"+ 1/4 g{a1,a2;a3,a4} (t{a3;i1} t{a4;i2})",
          L"1/4 g{a1,a2;a3,a4} (t{a3;i1} t{a4;i2}) "
          L"+ 1/4 (g{i3,i4;a3,a4} t{a1;i3} t{a2;i4}) (t{a3;i1} t{a4;i2})",
          L"-1/8 (g{i3,i4;a3,a4} t{a1;i3} t{a2;i4}) t{a3,a4;i1,i2} "
          L"- 1/4 (g{i3,i4;a3,a4} t{a1;i3} t{a2;i4}) (t{a3;i1} t{a4;i2})"}) {
      const auto stats = check(input);
      REQUIRE(stats.groups == 1);
      REQUIRE(stats.terms_fused == 2);
      REQUIRE(stats.cost_after < stats.cost_before);
    }
  }

  SECTION("only operands of the last contraction are taken out") {
    // read left to right, g is not an operand of the root of the second term
    const auto stats = check(
        L"1/8 g{a1,a2;a3,a4} t{a3,a4;i1,i2} "
        L"+ 1/4 g{a1,a2;a3,a4} t{a3;i1} t{a4;i2}");
    REQUIRE(stats.groups == 0);
  }

  SECTION("dummy names and antisymmetry") {
    // the factor and the residual use different names, in different slots
    auto stats =
        check(L"g{i1,i2;a1,a2}:A t{a1;i3} + g{i1,i2;a3,a2}:A u{a3;i3}");
    REQUIRE(stats.terms_fused == 2);
    stats = check(
        L"g{i1,i2;a1,a2}:A t{a1,a2;i3,i4}:A "
        L"- g{i1,i2;a2,a1}:A u{a1,a2;i3,i4}:A");
    REQUIRE(stats.terms_fused == 2);
    stats = check(
        L"g{i1,i2;a1,a2}:A t{a1,a2;i3,i4}:A "
        L"+ g{i2,i1;a3,a4}:A u{a3,a4;i3,i4}:A");
    REQUIRE(stats.terms_fused == 2);
  }

  SECTION("dummies of a residual that the factor also uses") {
    const auto stats = check(
        L"(A{i1;a1} B{a1;i3}) C{i3;i2} "
        L"+ (A{i1;a2} B{a2;i4}) (D{i4;a1} E{a1;i2})");
    REQUIRE(stats.terms_fused == 2);
  }

  SECTION("variables stay with their term") {
    const auto stats = check(
        L"x A{i1;a1} B{a1;i2} + 2 y A{i1;a1} C{a1;i2} + A{i1;a1} D{a1;i2}");
    REQUIRE(stats.terms_fused == 3);
  }

  SECTION("several factors") {
    const auto stats = check(
        L"A{i1;a1} B{a1;i2} + A{i1;a1} C{a1;i2} + D{i1;a1} E{a1;i2} "
        L"+ F{i1;a1} E{a1;i2} + G{i1;a1} H{a1;i2}");
    REQUIRE(stats.groups == 2);
    REQUIRE(stats.terms_fused == 4);
    REQUIRE(stats.inexact_components == 0);
  }

  SECTION("a factor on the right") {
    const auto stats = check(L"B{i1;a1} A{a1;i2} + C{i1;a1} A{a1;i2}");
    REQUIRE(stats.terms_fused == 2);
  }

  SECTION("symmetrizers") {
    const auto stats = check(
        L"Ŝ{i1,i2;a1,a2} f{a1;a3} t{a3,a2;i1,i2} "
        L"+ Ŝ{i1,i2;a1,a2} g{a1;a3} t{a3,a2;i1,i2}");
    REQUIRE(stats.terms_fused == 2);
  }

  SECTION("composite indices") {
    const ExprPtr expr = deserialize(
        L"g{i1,i2;a1<i1,i2>,a2<i1,i2>} t{a1<i1,i2>;i3} "
        L"+ g{i1,i2;a3<i1,i2>,a2<i1,i2>} u{a3<i1,i2>;i3}");
    opt::FusionOptions options{.sum_element_cost = 1};
    options.inner_pow = [](const Index &, std::size_t k) {
      return std::pow(20.0, static_cast<double>(k));
    };
    opt::FusionStats stats;
    const ExprPtr fused = opt::fuse(expr, options, &stats);
    REQUIRE(stats.terms_fused == 2);
    REQUIRE(equal_after_expansion(expr, fused));
  }

  SECTION("a result keeps its indices") {
    const auto result = deserialize<ResultExpr>(
        L"R{i1;i2} = A{i1;a1} B{a1;i2} + A{i1;a1} C{a1;i2}");
    const ResultExpr fused = opt::fuse(result, {.sum_element_cost = 1});
    REQUIRE(fused.bra() == result.bra());
    REQUIRE(fused.ket() == result.ket());
    REQUIRE(fused.expression()->is<Product>());
  }

  SECTION("forming the sum has to pay off") {
    const ExprPtr expr = deserialize(L"A{i1;a1} B{a1;i2} + A{i1;a1} C{a1;i2}");
    // one contraction is saved, at the price of adding two small matrices
    REQUIRE(opt::fuse(expr) == expr);
    REQUIRE(opt::fuse(expr, {.sum_element_cost = 1})->is<Product>());
  }

  SECTION("nothing to do") {
    const ExprPtr expr = deserialize(L"A{i1;a1} B{a1;i2} + C{i1;i2}");
    REQUIRE(opt::fuse(expr) == expr);
  }
}
