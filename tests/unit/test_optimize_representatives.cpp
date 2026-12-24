#include <catch2/catch_test_macros.hpp>

#include "catch2_sequant.hpp"
#include "equal_after_expansion.hpp"

#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/optimize/optimize.hpp>
#include <SeQuant/core/optimize/representatives.hpp>
#include <SeQuant/core/utility/expr.hpp>

#include <string>
#include <string_view>
#include <vector>

using namespace sequant;

namespace {

OptimizeOptions options() {
  return {.roofline = {.flops_per_element_access = 1}};
}

/// a permutation of external indices, given as (from, to) labels, and its sign
struct Permutation {
  std::vector<std::pair<std::wstring, std::wstring>> map;
  int sign = 1;
};

/// @returns the sum of the images of the expansion of @p expr, i.e. what the
/// symmetrizer with these permutations (identity not listed) makes of it
ExprPtr symmetrized(const ExprPtr &expr,
                    const std::vector<Permutation> &permutations) {
  ExprPtr expanded = expr->clone();
  expand(expanded);
  std::vector<ExprPtr> result{expanded};
  for (const Permutation &p : permutations) {
    container::map<Index, Index> map;
    for (const auto &[from, to] : p.map) map.emplace(Index{from}, Index{to});
    ExprPtr image = expanded->clone();
    image->visit(
        [&map](ExprPtr &f) {
          if (f->is<Tensor>()) f->as<Tensor>().transform_indices(map);
        },
        /*atoms_only=*/true);
    result.push_back(ex<Constant>(p.sign) * image);
  }
  return ex<Sum>(result.begin(), result.end());
}

const std::vector<Permutation> column_swap{
    {{{L"a_1", L"a_2"}, {L"a_2", L"a_1"}, {L"i_1", L"i_2"}, {L"i_2", L"i_1"}}}};

const std::vector<Permutation> antisymmetrizer{
    {{{L"a_1", L"a_2"}, {L"a_2", L"a_1"}}, -1},
    {{{L"i_1", L"i_2"}, {L"i_2", L"i_1"}}, -1},
    {{{L"a_1", L"a_2"}, {L"a_2", L"a_1"}, {L"i_1", L"i_2"}, {L"i_2", L"i_1"}},
     1}};

ExprPtr without_operator(ExprPtr expr) {
  return detail::without_symmetrizers(expr);
}

std::size_t n_terms(const ExprPtr &expr) {
  if (expr->is<Sum>()) return expr->size();
  if (expr->is<Product>())
    for (const ExprPtr &f : expr->as<Product>().factors())
      if (f->is<Sum>()) return f->size();
  return 1;
}

/// Selects representatives for @p rhs and checks that the value under the
/// symmetrizer with @p permutations is unchanged
ResultExpr check(std::wstring_view input,
                 const std::vector<Permutation> &permutations,
                 opt::RepresentativeStats *stats = nullptr,
                 const ExprPtr &symmetrizer = {}) {
  const ResultExpr expr = deserialize<ResultExpr>(input);
  const ResultExpr result = opt::select_representatives(
      expr, options(), {.restarts = 2}, symmetrizer, stats);
  CAPTURE(toUtf8(std::wstring(input)));
  CAPTURE(toUtf8(serialize(result.expression())));
  ExprPtr before = expr.expression()->clone(),
          after = result.expression()->clone();
  if (before->is<Product>()) {
    pop_symmetrizer(before);
    pop_symmetrizer(after);
  }
  REQUIRE(equal_after_expansion(
      symmetrized(without_operator(before), permutations),
      symmetrized(without_operator(after), permutations)));
  return result;
}

}  // namespace

TEST_CASE("select_representatives", "[optimize]") {
  SECTION("images of each other are added up") {
    for (const auto *input :
         {L"R{a1,a2;i1,i2} = Ŝ{i1,i2;a1,a2} f{a1;a3} t{a3,a2;i1,i2} + "
          L"Ŝ{i1,i2;a1,a2} f{a2;a3} t{a1,a3;i1,i2}",
          L"R{a1,a2;i1,i2} = Ŝ{i1,i2;a1,a2} (f{a1;a3} t{a3,a2;i1,i2} + "
          L"f{a2;a3} t{a1,a3;i1,i2})"}) {
      opt::RepresentativeStats stats;
      const ResultExpr result = check(input, column_swap, &stats);
      REQUIRE(stats.terms_with_choice == 2);
      REQUIRE(stats.cost_after < stats.cost_before);
      REQUIRE(n_terms(result.expression()) == 1);
    }
  }

  SECTION("a factor becomes common") {
    const ResultExpr result = check(
        L"R{a1,a2;i1,i2} = Ŝ{i1,i2;a1,a2} (f{a1;a3} t{a3,a2;i1,i2} + "
        L"h{a2;a3} t{a1,a3;i1,i2})",
        column_swap);
    ResultExpr fused = result.clone();
    pop_symmetrizer(fused);
    OptimizeOptions opts = options();
    opts.fuse = true;
    optimize(fused, opts);
    // (f + h) t
    REQUIRE(fused.expression()->is<Product>());
    REQUIRE(fused.expression()->as<Product>().factors().size() == 2);
  }

  SECTION("popped symmetrizer") {
    ResultExpr expr = deserialize<ResultExpr>(
        L"R{a1,a2;i1,i2} = Ŝ{i1,i2;a1,a2} (f{a1;a3} t{a3,a2;i1,i2} + "
        L"h{a2;a3} t{a1,a3;i1,i2})");
    const std::optional<ExprPtr> symmetrizer = pop_symmetrizer(expr);
    REQUIRE(symmetrizer.has_value());
    CAPTURE(toUtf8(serialize(expr.expression())));
    OptimizeOptions opts = options();
    opts.fuse = true;
    ResultExpr selected =
        opt::select_representatives(expr, opts, {}, symmetrizer.value());
    CAPTURE(toUtf8(serialize(selected.expression())));
    optimize(selected, opts);
    CAPTURE(toUtf8(serialize(selected.expression())));
    REQUIRE(selected.expression()->is<Product>());
    REQUIRE(selected.expression()->as<Product>().factors().size() == 2);
  }

  SECTION("antisymmetrizer") {
    const ResultExpr result = check(
        L"R{a1,a2;i1,i2} = Â{i1,i2;a1,a2} (f{a1;a3} t{a3,a2;i1,i2}:A + "
        L"f{a2;a3} t{a1,a3;i1,i2}:A)",
        antisymmetrizer);
    REQUIRE(n_terms(result.expression()) == 1);
  }

  SECTION("declared symmetrizer") {
    const ExprPtr symmetrizer = deserialize(L"Ŝ{i1,i2;a1,a2}");
    opt::RepresentativeStats stats;
    const ResultExpr result = check(
        L"R{a1,a2;i1,i2} = f{a1;a3} t{a3,a2;i1,i2} + f{a2;a3} t{a1,a3;i1,i2}",
        column_swap, &stats, symmetrizer);
    REQUIRE(n_terms(result.expression()) == 1);
    REQUIRE_FALSE(has_symmetrizer(result.expression()));
  }

  SECTION("nothing changes without a symmetrizer") {
    const ResultExpr expr = deserialize<ResultExpr>(
        L"R{a1,a2;i1,i2} = f{a1;a3} t{a3,a2;i1,i2} + f{a2;a3} t{a1,a3;i1,i2}");
    opt::RepresentativeStats stats;
    const ResultExpr result =
        opt::select_representatives(expr, options(), {}, {}, &stats);
    REQUIRE(result.expression() == expr.expression());
    REQUIRE(stats.terms_with_choice == 0);
  }

  SECTION("only summands under a symmetrizer change") {
    const ResultExpr result = check(
        L"R{a1,a2;i1,i2} = f{a1;a3} t{a3,a2;i1,i2} + f{a2;a3} t{a1,a3;i1,i2} "
        L"+ Ŝ{i1,i2;a1,a2} h{a2;a3} t{a1,a3;i1,i2}",
        {});
    REQUIRE(n_terms(result.expression()) == 3);
  }

  SECTION("a partial symmetrizer covers its columns only") {
    opt::RepresentativeStats stats;
    const ResultExpr expr = deserialize<ResultExpr>(
        L"R{a1,a2,a3;i1,i2,i3} = Ŝ{i1,i2;a1,a2} (f{a1;a4} "
        L"t{a4,a2,a3;i1,i2,i3} + f{a3;a4} t{a1,a2,a4;i1,i2,i3})");
    const ResultExpr result =
        opt::select_representatives(expr, options(), {}, {}, &stats);
    REQUIRE(result.expression() == expr.expression());
  }

  SECTION("indices of different spaces are not exchanged") {
    opt::RepresentativeStats stats;
    const ResultExpr expr = deserialize<ResultExpr>(
        L"R{a1,i3;i1,i2} = Ŝ{i1,i2;a1,i3} (f{a1;a4} t{a4,i3;i1,i2} + "
        L"f{i3;a4} t{a1,a4;i1,i2})");
    const ResultExpr result =
        opt::select_representatives(expr, options(), {}, {}, &stats);
    REQUIRE(stats.terms_with_choice == 0);
    REQUIRE(result.expression() == expr.expression());
  }

  SECTION("externals that a term uses twice keep their names") {
    const ResultExpr expr = deserialize<ResultExpr>(
        L"R{a1,a2;i1,i2;x5} = Ŝ{i1,i2;a1,a2} (B{a1;i1;x5} C{a2;i2;x5} + "
        L"B{a2;i2;x5} C{a1;i1;x5})");
    const ResultExpr result =
        opt::select_representatives(expr, options(), {.restarts = 2});
    const std::wstring written = serialize(result.expression());
    CAPTURE(toUtf8(written));
    REQUIRE(written.find(L"x_5") != std::wstring::npos);
    REQUIRE(written.find(L"x_1") == std::wstring::npos);
  }

  SECTION("a term with its own operator is kept apart") {
    const ExprPtr symmetrizer = deserialize(L"Ŝ{i1,i2;a1,a2}");
    for (const auto *input :
         {L"R{a1,a2;i1,i2} = f{a1;a3} t{a3,a2;i1,i2} + "
          L"Ŝ{i1,i2;a1,a2} f{a2;a3} t{a1,a3;i1,i2}",
          L"R{a1,a2;i1,i2} = Ŝ{i1,i2;a1,a2} f{a2;a3} t{a1,a3;i1,i2} + "
          L"f{a1;a3} t{a3,a2;i1,i2}"}) {
      const ResultExpr result =
          opt::select_representatives(deserialize<ResultExpr>(input), options(),
                                      {.restarts = 2}, symmetrizer);
      REQUIRE(n_terms(result.expression()) == 2);
    }
  }

  SECTION("a term that vanishes is left alone") {
    const ResultExpr expr = deserialize<ResultExpr>(
        L"R{a1,a2;i1,i2} = Ŝ{i1,i2;a1,a2} (g{i3,i4;a3,a4}:A "
        L"t{a3,a4;i3,i4}:S t{a1,a2;i1,i2} + f{a1;a3} t{a3,a2;i1,i2})");
    REQUIRE_NOTHROW(
        opt::select_representatives(expr, options(), {.restarts = 2}));
  }

  SECTION("equal seeds give equal results") {
    const ResultExpr expr = deserialize<ResultExpr>(
        L"R{a1,a2;i1,i2} = Ŝ{i1,i2;a1,a2} (f{a1;a3} t{a3,a2;i1,i2} + "
        L"h{a2;a3} t{a1,a3;i1,i2} + g{i3,a1;a3,i1} t{a3,a2;i3,i2} + "
        L"k{i3,a2;a3,i2} t{a3,a1;i3,i1})");
    const auto run = [&] {
      return serialize(opt::select_representatives(expr, options(),
                                                   {.restarts = 3, .seed = 7})
                           .expression());
    };
    REQUIRE(run() == run());
  }
}
