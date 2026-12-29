#include <catch2/catch_test_macros.hpp>

#include "catch2_sequant.hpp"
#include "equal_after_expansion.hpp"

#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/op.hpp>
#include <SeQuant/core/optimize/factorize.hpp>
#include <SeQuant/core/optimize/fusion.hpp>
#include <SeQuant/core/optimize/fusion/sum_pool.hpp>
#include <SeQuant/core/optimize/optimize.hpp>

#include <algorithm>
#include <map>
#include <random>
#include <string>
#include <string_view>

using namespace sequant;

namespace {

/// @returns whether no index of the expansion of @p expr occurs more than
/// twice, i.e. whether no dummy name is used for two summations
bool dummies_are_distinct(const ExprPtr &expr) {
  ExprPtr expanded = expr->clone();
  expand(expanded);
  auto term_is_valid = [](const ExprPtr &term) {
    std::map<std::wstring, int> counts;
    term->visit(
        [&counts](const ExprPtr &atom) {
          if (!atom->is<Tensor>()) return;
          for (const Index &idx : atom->as<Tensor>().braketaux())
            if (idx.nonnull()) ++counts[std::wstring(idx.full_label())];
        },
        /*atoms_only=*/true);
    return std::ranges::all_of(counts,
                               [](const auto &c) { return c.second <= 2; });
  };
  if (!expanded->is<Sum>()) return term_is_valid(expanded);
  return std::ranges::all_of(expanded->as<Sum>().summands(), term_is_valid);
}

/// Fuses @p input and checks that the value is unchanged. Sums are priced low
/// such that fusion pays off for these small examples.
opt::FusionStats check(std::wstring_view input) {
  const ExprPtr expr = deserialize(input);
  opt::FusionStats stats;
  const ExprPtr fused =
      opt::fuse(expr, {.roofline = {.flops_per_element_access = 1}}, &stats);
  CAPTURE(toUtf8(std::wstring(input)));
  CAPTURE(toUtf8(serialize(fused)));
  REQUIRE(equal_after_expansion(expr, fused));
  REQUIRE(dummies_are_distinct(fused));
  REQUIRE(stats.cost_after >= 0);
  REQUIRE(stats.cost_after <= stats.cost_before);
  // looking ahead keeps the value and does not do worse
  for (std::size_t lookahead : {1, 2}) {
    opt::FusionStats ahead;
    const ExprPtr result = opt::fuse(
        expr,
        {.roofline = {.flops_per_element_access = 1}, .lookahead = lookahead},
        &ahead);
    CAPTURE(lookahead, toUtf8(serialize(result)));
    REQUIRE(equal_after_expansion(expr, result));
    REQUIRE(dummies_are_distinct(result));
    REQUIRE(ahead.cost_after <= stats.cost_after * (1 + 1e-12));
  }
  return stats;
}

/// @returns a sum of random products of two or three factors over few
/// tensors, such that many terms have factors in common
std::wstring random_sum(std::mt19937 &rng) {
  auto pick = [&rng](int lo, int hi) {
    return std::uniform_int_distribution<int>(lo, hi)(rng);
  };
  std::wstring result;
  for (int t = pick(2, 9); t > 0; --t) {
    // dummy names differ from term to term and are permuted within one
    int names[] = {1, 2, 3, 4, 5, 6};
    std::ranges::shuffle(names, rng);
    auto a = [&names](int k) { return L"a" + std::to_wstring(names[k]); };
    auto one_of = [&](std::initializer_list<const wchar_t *> labels) {
      return std::wstring(labels.begin()[pick(0, labels.size() - 1)]);
    };
    // antisymmetric in the contracted pair, which may be written either way
    auto pair = [&](int k, int l) {
      return pick(0, 1) ? a(k) + L"," + a(l) : a(l) + L"," + a(k);
    };
    const std::wstring left =
        one_of({L"g", L"h"}) + L"{i1,i2;" + pair(0, 1) + L"}:A";
    std::wstring right;
    if (pick(0, 2) == 0) {
      right = L"(" + one_of({L"p", L"q"}) + L"{" + a(0) + L";" + a(2) + L"} (" +
              one_of({L"r", L"s"}) + L"{" + a(1) + L";" + a(3) + L"} " +
              one_of({L"t", L"u"}) + L"{" + a(2) + L"," + a(3) + L";i3,i4}:A))";
    } else {
      right = one_of({L"t", L"u", L"v"}) + L"{" + pair(0, 1) + L";i3,i4}:A";
    }
    result += (pick(0, 1) ? L" + " : L" - ") + std::to_wstring(pick(1, 2)) +
              L" " + (pick(0, 7) == 0 ? L"x " : L"") + left + L" " + right;
  }
  return result;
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
    opt::FusionOptions options{.roofline = {.flops_per_element_access = 1}};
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
    const ResultExpr fused =
        opt::fuse(result, {.roofline = {.flops_per_element_access = 1}});
    REQUIRE(fused.bra() == result.bra());
    REQUIRE(fused.ket() == result.ket());
    REQUIRE(fused.expression()->is<Product>());
  }

  SECTION("data movement does not depend on the number of summands") {
    // one sum of 10^6 elements fits in the cache twice, but not five times
    opt::FusionOptions options;
    options.idx_to_extent = [](const Index &i) -> std::size_t {
      return i.space().base_key() == L"i" ? 20 : 1000;
    };
    opt::FusionStats stats;
    (void)opt::fuse(deserialize(L"A{i1;a1} B{a1;a2} + A{i1;a1} C{a1;a2} "
                                L"+ A{i1;a1} D{a1;a2} + A{i1;a1} E{a1;a2}"),
                    options, &stats);
    REQUIRE(stats.terms_fused == 4);
  }

  SECTION("look-ahead finds a product of sums") {
    // with 3x3 matrices neither A (B + C) nor (A + D) B pays off, but
    // (A + D) (B + C) does
    opt::FusionOptions options{.roofline = {.flops_per_element_access = 1}};
    options.idx_to_extent = [](const Index &) -> std::size_t { return 3; };
    const ExprPtr expr = deserialize(
        L"A{i1;a1} B{a1;i2} + A{i1;a1} C{a1;i2} "
        L"+ D{i1;a1} B{a1;i2} + D{i1;a1} C{a1;i2}");
    opt::FusionStats stats;
    (void)opt::fuse(expr, options, &stats);
    REQUIRE(stats.groups == 0);
    options.lookahead = 1;
    const ExprPtr fused = opt::fuse(expr, options, &stats);
    REQUIRE(equal_after_expansion(expr, fused));
    REQUIRE(fused->is<Product>());
    REQUIRE(stats.cost_after < stats.cost_before);
  }

  SECTION("look-ahead does not depend on which choice formed a sum first") {
    opt::FusionOptions options;
    options.idx_to_extent = [](const Index &i) -> std::size_t {
      return i.space().base_key() == L"i" ? 5 : 2;
    };
    const ExprPtr expr = deserialize(
        L"(A1{i1;a4} B0{a4;a6}) F0{a6;i2} + A0{i1;a1} (B0{a1;a7} F0{a7;i2}) "
        L"- 2 A0{i1;a4} (B0{a4;a1} F0{a1;i2}) "
        L"- (A1{i1;a6} B0{a6;a3}) F0{a3;i2} "
        L"- 2 A1{i1;a3} (B0{a3;a7} F0{a7;i2}) "
        L"- A1{i1;a7} (B1{a7;a6} F1{a6;i2}) "
        L"+ (A1{i1;a3} B0{a3;a7}) F0{a7;i2} "
        L"- 2 (A0{i1;a6} B0{a6;a5}) F0{a5;i2} "
        L"- A0{i1;a3} (B1{a3;a1} F1{a1;i2}) "
        L"+ A0{i1;a2} (B0{a2;a6} F0{a6;i2}) "
        L"+ (A1{i1;a1} B0{a1;a6}) F0{a6;i2} "
        L"+ 2 A0{i1;a6} (B0{a6;a3} F0{a3;i2}) "
        L"+ 2 A0{i1;a3} (B1{a3;a6} F1{a6;i2})");
    double previous = 0;
    for (std::size_t lookahead : {0, 1, 2}) {
      options.lookahead = lookahead;
      opt::FusionStats stats;
      const ExprPtr fused = opt::fuse(expr, options, &stats);
      CAPTURE(lookahead);
      REQUIRE(equal_after_expansion(expr, fused));
      if (lookahead > 0) REQUIRE(stats.cost_after <= previous);
      previous = stats.cost_after;
    }
  }

  SECTION("squares") {
    // the cross terms are split between the two factors
    for (const wchar_t *input :
         {L"K{;;x1} K{;;x1} + 2 K{;;x1} M{;;x1} + M{;;x1} M{;;x1}",
          L"-1/2 K{;;x1} K{;;x1} + K{;;x1} M{;;x1} - 1/2 M{;;x1} M{;;x1}",
          L"K{;;x1} K{;;x1} + 4 K{;;x1} M{;;x1} + 4 M{;;x1} M{;;x1}",
          L"K{;;x1} K{;;x1} + M{;;x1} M{;;x1} + N{;;x1} N{;;x1} "
          L"+ 2 K{;;x1} M{;;x1} - 2 K{;;x1} N{;;x1} - 2 N{;;x1} M{;;x1}",
          // factors with several open indices, whose canonical orders differ
          L"g{a1;a2} g{a2;a1} + 2 g{a1;a2} h{a2;a1} + h{a1;a2} h{a2;a1}",
          L"K{;;x1,x2} K{;;x1,x2} + 2 K{;;x1,x2} B{;;x1,x2} "
          L"+ B{;;x1,x2} B{;;x1,x2}",
          // antisymmetric factors wired with a sign
          L"g{a1,a2;a3,a4}:A g{a3,a4;a1,a2}:A "
          L"+ 2 g{a1,a2;a3,a4}:A h{a4,a3;a1,a2}:A "
          L"+ h{a1,a2;a3,a4}:A h{a3,a4;a1,a2}:A",
          L"(B{a1;i1;x1} t{i1;a1}) (B{a2;i2;x1} t{i2;a2}) "
          L"+ 2 (B{a1;i1;x1} t{i1;a1}) (C{a2;i2;x1} t{i2;a2}) "
          L"+ (C{a1;i1;x1} t{i1;a1}) (C{a2;i2;x1} t{i2;a2})"}) {
      const auto stats = check(input);
      CAPTURE(toUtf8(std::wstring(input)));
      REQUIRE(stats.groups == 1);
      REQUIRE(opt::fuse(deserialize(input),
                        {.roofline = {.flops_per_element_access = 1}})
                  ->is<Product>());
    }
    // not squares
    for (const wchar_t *input :
         {L"K{;;x1} K{;;x1} + K{;;x1} M{;;x1} + M{;;x1} M{;;x1}",
          L"K{;;x1} K{;;x1} + 2 K{;;x1} M{;;x1} - M{;;x1} M{;;x1}"}) {
      const ExprPtr fused = opt::fuse(
          deserialize(input), {.roofline = {.flops_per_element_access = 1}});
      CAPTURE(toUtf8(serialize(fused)));
      REQUIRE_FALSE(fused->is<Product>());
      (void)check(input);
    }
  }

  SECTION("a product of sums") {
    const auto stats = check(
        L"A{i1;a1} B{a1;i2} + A{i1;a1} C{a1;i2} "
        L"+ D{i1;a1} B{a1;i2} + D{i1;a1} C{a1;i2}");
    REQUIRE(stats.groups == 3);
    const ExprPtr fused =
        opt::fuse(deserialize(L"A{i1;a1} B{a1;i2} + A{i1;a1} C{a1;i2} "
                              L"+ D{i1;a1} B{a1;i2} + D{i1;a1} C{a1;i2}"),
                  {.roofline = {.flops_per_element_access = 1}});
    REQUIRE(fused->is<Product>());
    REQUIRE(fused->as<Product>().factors().size() == 2);
  }

  SECTION("sums that differ by a factor and by names are one sum") {
    // (A - D) (B + C)
    const std::wstring_view input =
        L"A{i1;a1} B{a1;i2} + A{i1;a2} C{a2;i2} "
        L"- D{i1;a3} B{a3;i2} - D{i1;a1} C{a1;i2}";
    check(input);
    REQUIRE(opt::fuse(deserialize(input),
                      {.roofline = {.flops_per_element_access = 1}})
                ->is<Product>());
  }

  SECTION("sums with the open indices in different slots") {
    const std::wstring_view input =
        L"A{i1,i2;a1,a2} B{a1,a2;i3,i4} + A{i1,i2;a1,a2} C{a1,a2;i3,i4} "
        L"+ D{i1,i2;a2,a1} B{a1,a2;i3,i4} + D{i1,i2;a2,a1} C{a1,a2;i3,i4}";
    check(input);
    REQUIRE(opt::fuse(deserialize(input),
                      {.roofline = {.flops_per_element_access = 1}})
                ->is<Product>());
  }

  SECTION("fusion inside a residual sum") {
    // F (G B + G C + H) -> F (G (B + C) + H)
    const auto stats = check(
        L"F{i1;a1} (G{a1;a2} B{a2;i2}) + F{i1;a3} (G{a3;a2} C{a2;i2}) "
        L"+ F{i1;a1} H{a1;i2}");
    REQUIRE(stats.groups == 2);
  }

  SECTION("summands that cancel") {
    const auto stats =
        check(L"A{i1;a1} B{a1;i2} - A{i1;a2} B{a2;i2} + C{i1;i2}");
    REQUIRE(stats.terms_fused == 2);
  }

  SECTION("dummies of the sums in a product of sums") {
    const std::wstring_view input =
        L"(A{i1;a1} P{a1;a2}) (B{a2;a3} Q{a3;i2}) "
        L"+ (A{i1;a1} P{a1;a2}) (C{a2;a3} R{a3;i2}) "
        L"+ (D{i1;a1} S{a1;a2}) (B{a2;a3} Q{a3;i2}) "
        L"+ (D{i1;a1} S{a1;a2}) (C{a2;a3} R{a3;i2})";
    check(input);
  }

  SECTION("random sums") {
    std::mt19937 rng(2026);
    std::size_t fused = 0;
    for (int trial = 0; trial < 300; ++trial)
      fused += check(random_sum(rng)).terms_fused;
    REQUIRE(fused > 300);  // the sums offer plenty to fuse
  }

  SECTION("dummies of nested sums in different factors") {
    check(
        L"(A{i1;a1} (G{a1;a3} C{a3;a6})) (U{a6;a2} V{a2;i2}) "
        L"+ (A{i1;a5} (G{a5;a4} B{a4;a2})) (M{a2;a3} (N{a3;a6} E{a6;i2})) "
        L"+ (A{i1;a4} (G{a4;a2} C{a2;a3})) (M{a3;a1} (N{a1;a5} D{a5;i2})) "
        L"+ (A{i1;a5} (G{a5;a2} C{a2;a6})) (M{a6;a4} (N{a4;a3} E{a3;i2})) "
        L"+ (H{i1;a5} J{a5;a3}) (M{a3;a1} (N{a1;a2} E{a2;i2})) "
        L"+ (A{i1;a1} (G{a1;a6} B{a6;a5})) (M{a5;a3} (N{a3;a2} D{a2;i2})) "
        L"+ (H{i1;a5} J{a5;a4}) (U{a4;a2} V{a2;i2}) "
        L"+ (H{i1;a6} J{a6;a4}) (M{a4;a3} (N{a3;a5} D{a5;i2})) "
        L"+ (A{i1;a3} (G{a3;a2} B{a2;a4})) (U{a4;a5} V{a5;i2})");
  }

  SECTION("volatile terms are weighted and kept apart") {
    const auto options = [](std::wstring volatile_label) {
      return opt::FusionOptions{.roofline = {.flops_per_element_access = 1},
                                .is_volatile_leaf =
                                    [volatile_label](const Tensor &t) {
                                      return t.label() == volatile_label;
                                    },
                                .volatile_weight = 10};
    };
    const ExprPtr expr = deserialize(
        L"F{i1;a1} A{a1;i2} + F{i1;a1} B{a1;i2} + F{i1;a1} T{a1;i2} + "
        L"F{i1;a1} U{a1;i2}");
    const auto fused_terms = [&](const opt::FusionOptions &o) {
      opt::FusionStats stats;
      const ExprPtr result = opt::fuse(expr, o, &stats);
      REQUIRE(equal_after_expansion(expr, result));
      return std::pair{stats, result};
    };
    // nothing volatile: one sum
    const auto [plain, one] = fused_terms(options(L"none"));
    REQUIRE(plain.groups == 1);
    // the common factor is volatile: every contraction with it is weighted
    const auto [weighted_factor, two] = fused_terms(options(L"F"));
    REQUIRE(weighted_factor.groups == 1);
    REQUIRE(weighted_factor.cost_before == 10 * plain.cost_before);
    // a volatile residual is not added to the constant ones
    const auto [weighted_residual, three] = fused_terms(options(L"T"));
    REQUIRE(weighted_residual.groups == 1);
    REQUIRE(weighted_residual.terms_fused == 3);
    REQUIRE(three->as<Sum>().size() == 2);
  }

  SECTION("as a step of optimize()") {
    const auto input = deserialize<ResultExpr>(
        L"R{i1;i2} = F{i1;a1} A{a1;i2} + F{i1;a3} C{a3;i2}");
    OptimizeOptions options{
        .idx_to_extent = [](const Index &idx) -> std::size_t {
          return idx.space().base_key() == L"i" ? 100 : 200;
        }};
    const ExprPtr plain = optimize_result(input, options).expr;
    REQUIRE(plain->as<Sum>().size() == 2);
    options.fuse = true;
    const ExprPtr fused = optimize_result(input, options).expr;
    REQUIRE(fused->is<Product>());
    REQUIRE(equal_after_expansion(input.expression(), fused));
  }

  SECTION("a residual with a symmetric tensor beside a product") {
    const auto input = deserialize<ResultExpr>(
        L"R{a3,a1;a8,i1} = "
        L"-1 B{a3;a4;x1}:N-S-S B{a5;a6;x1}:N-S-S t{a1,a6;a7,i1}:N-N-S "
        L"Y{a4,a7;a8,a5}:N-N-S"
        L" + B{a5;a3;x1}:N-S-S B{i2;a4;x1}:N-S-S t{a1,a7;i1,i2}:N-N-S "
        L"Y{a4,a5;a8,a7}:N-N-S"
        L" - B{i2;a5;x1}:N-S-S B{i3;a4;x1}:N-S-S s{a3;i2}:N-N-S "
        L"t{a1,a7;i1,i3}:N-N-S Y{a4,a5;a8,a7}:N-N-S"
        L" + B{a5;a6;x1}:N-S-S B{i2;a4;x1}:N-S-S s{a3;i2}:N-N-S "
        L"t{a1,a6;a7,i1}:N-N-S Y{a4,a7;a8,a5}:N-N-S");
    // a1 and a6 stand for the large space, the other a for a small one
    OptimizeOptions options{.idx_to_extent =
                                [](const Index &idx) -> std::size_t {
      const auto label = std::wstring(idx.full_label());
      if (idx.space().base_key() == L"i") return 80;
      if (idx.space().base_key() == L"x") return 1500;
      return label == L"a_1" || label == L"a_6" || label == L"a_2" ? 1000 : 5;
    }};
    options.fuse = true;
    const ExprPtr fused = optimize_result(input, options).expr;
    CAPTURE(toUtf8(serialize(fused)));
    REQUIRE(equal_after_expansion(input.expression(), fused));

    // factorize() starts from such a fusion
    options.fuse = false;
    const auto factored = opt::factorize({input}, options);
    CAPTURE(toUtf8(serialize(factored.at(0).expression())));
    REQUIRE(
        equal_after_expansion(input.expression(), factored.at(0).expression()));
  }

  SECTION("operators are left alone") {
    const ExprPtr a =
        ex<FNOperator>(cre({Index(L"a_1")}), ann({Index(L"i_1")}));
    for (const ExprPtr &expr :
         {a, ex<Tensor>(L"f", bra{L"i_1"}, ket{L"a_1"}) * a +
                 ex<Tensor>(L"g", bra{L"i_1"}, ket{L"a_1"}) * a})
      REQUIRE(opt::fuse(expr) == expr);
  }

  SECTION("tensors may be named like anything") {
    check(L"FSum0{i1;a1} B{a1;i2} + FSum0{i1;a1} C{a1;i2}");
  }

  SECTION("forming the sum has to pay off") {
    const ExprPtr expr = deserialize(L"A{i1;a1} B{a1;i2} + A{i1;a1} C{a1;i2}");
    // one contraction is saved, at the price of adding two small matrices
    REQUIRE(opt::fuse(expr) == expr);
    REQUIRE(opt::fuse(expr, {.roofline = {.flops_per_element_access = 1}})
                ->is<Product>());
  }

  SECTION("nothing to do") {
    const ExprPtr expr = deserialize(L"A{i1;a1} B{a1;i2} + C{i1;i2}");
    REQUIRE(opt::fuse(expr) == expr);
  }
}

TEST_CASE("a sum has one layout of its placeholder", "[optimize][fusion]") {
  using namespace sequant;
  using opt::fusion::SumPool;
  const auto terms = [](std::initializer_list<std::wstring_view> summands) {
    std::vector<opt::fusion::Term> result;
    for (const std::wstring_view summand : summands)
      result.push_back(opt::fusion::make_term(deserialize(summand)));
    return result;
  };
  const container::svector<Index> open{Index(L"a_3"), Index(L"a_5")};
  const std::wstring_view a = L"B{a5;a3;x1}:N-S-S u{x1}:N-N-N";
  const std::wstring_view b =
      L"-1 B{i3;a5;x1}:N-S-S s{a3;i3}:N-N-S u{x1}:N-N-N";

  SumPool pool{opt::fusion::IndexColors{}};
  REQUIRE(pool.intern(terms({L"D{a3;a9}:N-S-S E{a5;a9}:N-S-S"}), open));
  const auto first = pool.intern(terms({a, b}), open);
  // the same sum, with summands that cancel
  const auto second = pool.intern(terms({a, b, L"D{a3;a9}:N-S-S E{a5;a9}:N-S-S",
                                         L"-1 D{a3;a9}:N-S-S E{a5;a9}:N-S-S"}),
                                  open);
  REQUIRE(first);
  REQUIRE(second);
  CHECK(second->placeholder == first->placeholder);
}
