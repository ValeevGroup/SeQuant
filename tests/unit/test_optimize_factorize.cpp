#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "catch2_sequant.hpp"
#include "equal_after_expansion.hpp"

#include <SeQuant/core/export/export.hpp>
#include <SeQuant/core/export/expression_group.hpp>
#include <SeQuant/core/export/text_generator.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/optimize/common_subexpression_elimination.hpp>
#include <SeQuant/core/optimize/cost_model.hpp>
#include <SeQuant/core/optimize/factorize.hpp>
#include <SeQuant/core/optimize/factorize/recombine.hpp>
#include <SeQuant/core/optimize/global_options.hpp>
#include <SeQuant/core/optimize/optimize.hpp>
#include <SeQuant/core/optimize/permutations.hpp>
#include <SeQuant/core/runtime.hpp>
#include <SeQuant/core/utility/expr.hpp>
#include <SeQuant/domain/mbpt/convention.hpp>
#include <SeQuant/domain/mbpt/op.hpp>

#include <map>
#include <string>
#include <vector>

using namespace sequant;

namespace {

OptimizeOptions factorize_options() {
  return {.idx_to_extent = [](const Index &idx) -> std::size_t {
    return idx.space().base_key() == L"i" ? 80 : 600;
  }};
}

std::vector<ResultExpr> parse(const std::vector<std::wstring> &inputs) {
  std::vector<ResultExpr> results;
  for (const std::wstring &input : inputs)
    results.push_back(deserialize<ResultExpr>(input));
  return results;
}

/// @returns whether @p after equals @p before, both taken under the symmetrizer
/// of @p before, if it has one
bool same_value(const ResultExpr &before, const ResultExpr &after) {
  ResultExpr a = before.clone(), b = after.clone();
  const std::optional<ExprPtr> symmetrizer = pop_symmetrizer(a);
  pop_symmetrizer(b);
  std::vector<opt::detail::Image> images{{.map = {}, .sign = 1}};
  if (symmetrizer)
    images = opt::detail::images_of((*symmetrizer)->as<Tensor>());
  const auto sum_of_images = [&images](const ExprPtr &expr) {
    ExprPtr expanded = expr->clone();
    expand(expanded);
    std::vector<ExprPtr> summands;
    for (const opt::detail::Image &image : images)
      summands.push_back(ex<Constant>(image.sign) *
                         opt::detail::permuted(expanded, image));
    return ex<Sum>(summands.begin(), summands.end());
  };
  return equal_after_expansion(sum_of_images(a.expression()),
                               sum_of_images(b.expression()));
}

/// factorizes @p inputs and checks that no value changed
std::vector<ResultExpr> check(const std::vector<std::wstring> &inputs,
                              opt::FactorizationStats *stats = nullptr) {
  const std::vector<ResultExpr> before = parse(inputs);
  const std::vector<ResultExpr> after = opt::factorize(
      parse(inputs), factorize_options(), {.trials = 8, .moves = 200}, stats);
  REQUIRE(after.size() == before.size());
  for (std::size_t i = 0; i < before.size(); ++i) {
    CAPTURE(toUtf8(serialize(after[i].expression())));
    REQUIRE(same_value(before[i], after[i]));
  }
  return after;
}

/// the closed-shell CCSD residuals as derived, without single-term
/// optimization
const std::vector<std::wstring> ccsd{
    L"R{a_1;i_1}:N-N-N = Ŝ{i_1;a_1}:N-N-S * (-2 g{i_2,i_3;a_2,a_3}:N-C-S "
    L"* t{a_3;i_1}:N-N-S * t{a_1,a_2;i_3,i_2}:N-N-S + "
    L"g{i_2,i_3;a_2,a_3}:N-C-S * t{a_1;i_2}:N-N-S * t{a_2;i_3}:N-N-S * "
    L"t{a_3;i_1}:N-N-S + 2 g{i_2,a_1;a_2,i_1}:N-C-S * t{a_2;i_2}:N-N-S - "
    L"1 g{i_2,a_1;i_1,a_2}:N-C-S * t{a_2;i_2}:N-N-S - 2 "
    L"g{i_2,i_3;a_2,a_3}:N-C-S * t{a_2;i_3}:N-N-S * "
    L"t{a_1,a_3;i_1,i_2}:N-N-S - 2 g{i_2,i_3;a_2,a_3}:N-C-S * "
    L"t{a_1;i_3}:N-N-S * t{a_2,a_3;i_2,i_1}:N-N-S + f{a_1;i_1}:N-C-S + "
    L"g{i_2,i_3;a_2,a_3}:N-C-S * t{a_2;i_1}:N-N-S * "
    L"t{a_1,a_3;i_3,i_2}:N-N-S + g{i_2,i_3;i_1,a_2}:N-C-S * "
    L"t{a_1,a_2;i_3,i_2}:N-N-S - 2 g{i_2,i_3;i_1,a_2}:N-C-S * "
    L"t{a_1;i_2}:N-N-S * t{a_2;i_3}:N-N-S - 1 f{i_2;a_2}:N-C-S * "
    L"t{a_1;i_2}:N-N-S * t{a_2;i_1}:N-N-S - 2 g{i_2,i_3;i_1,a_2}:N-C-S * "
    L"t{a_1,a_2;i_2,i_3}:N-N-S + g{i_2,i_3;a_2,a_3}:N-C-S * "
    L"t{a_2;i_3}:N-N-S * t{a_1,a_3;i_2,i_1}:N-N-S + 4 "
    L"g{i_2,i_3;a_2,a_3}:N-C-S * t{a_3;i_3}:N-N-S * "
    L"t{a_1,a_2;i_1,i_2}:N-N-S - 1 f{i_2;i_1}:N-C-S * t{a_1;i_2}:N-N-S - "
    L"2 g{i_2,i_3;a_2,a_3}:N-C-S * t{a_1;i_3}:N-N-S * t{a_2;i_2}:N-N-S * "
    L"t{a_3;i_1}:N-N-S - 1 g{i_2,a_1;a_2,a_3}:N-C-S * t{a_2;i_1}:N-N-S * "
    L"t{a_3;i_2}:N-N-S - 1 f{i_2;a_2}:N-C-S * t{a_1,a_2;i_2,i_1}:N-N-S + "
    L"2 f{i_2;a_2}:N-C-S * t{a_1,a_2;i_1,i_2}:N-N-S + "
    L"g{i_2,i_3;i_1,a_2}:N-C-S * t{a_1;i_3}:N-N-S * t{a_2;i_2}:N-N-S + "
    L"g{i_2,i_3;a_2,a_3}:N-C-S * t{a_1;i_2}:N-N-S * "
    L"t{a_2,a_3;i_3,i_1}:N-N-S + 2 g{i_2,a_1;a_2,a_3}:N-C-S * "
    L"t{a_2,a_3;i_2,i_1}:N-N-S + f{a_1;a_2}:N-C-S * t{a_2;i_1}:N-N-S - 2 "
    L"g{i_2,i_3;a_2,a_3}:N-C-S * t{a_2;i_2}:N-N-S * "
    L"t{a_1,a_3;i_3,i_1}:N-N-S - 1 g{i_2,a_1;a_2,a_3}:N-C-S * "
    L"t{a_2,a_3;i_1,i_2}:N-N-S + 2 g{i_2,a_1;a_2,a_3}:N-C-S * "
    L"t{a_2;i_2}:N-N-S * t{a_3;i_1}:N-N-S)",
    L"R{a_1,a_2;i_1,i_2}:N-N-N = Ŝ{i_1,i_2;a_1,a_2}:N-N-S * "
    L"(g{i_3,i_4;a_3,a_4}:N-C-S * t{a_1;i_3}:N-N-S * t{a_2;i_4}:N-N-S * "
    L"t{a_3,a_4;i_1,i_2}:N-N-S - 4 g{i_3,i_4;a_3,a_4}:N-C-S * "
    L"t{a_1,a_3;i_4,i_3}:N-N-S * t{a_2,a_4;i_2,i_1}:N-N-S + 2 "
    L"g{i_3,i_4;i_2,a_3}:N-C-S * t{a_2;i_3}:N-N-S * "
    L"t{a_1,a_3;i_4,i_1}:N-N-S - 2 g{i_3,a_1;i_1,a_3}:N-C-S * "
    L"t{a_2,a_3;i_2,i_3}:N-N-S + 2 g{i_3,i_4;a_3,a_4}:N-C-S * "
    L"t{a_1;i_3}:N-N-S * t{a_3;i_4}:N-N-S * t{a_2,a_4;i_2,i_1}:N-N-S + "
    L"g{a_1,a_2;a_3,a_4}:N-C-S * t{a_3,a_4;i_1,i_2}:N-N-S - 4 "
    L"g{i_3,i_4;a_3,a_4}:N-C-S * t{a_1,a_2;i_1,i_4}:N-N-S * "
    L"t{a_3,a_4;i_3,i_2}:N-N-S + 2 g{i_3,i_4;a_3,a_4}:N-C-S * "
    L"t{a_1;i_3}:N-N-S * t{a_4;i_2}:N-N-S * t{a_2,a_3;i_4,i_1}:N-N-S - 2 "
    L"g{i_3,a_2;i_1,a_3}:N-C-S * t{a_1;i_3}:N-N-S * t{a_3;i_2}:N-N-S - 2 "
    L"g{i_3,a_1;i_2,i_1}:N-C-S * t{a_2;i_3}:N-N-S - 4 "
    L"g{i_3,i_4;i_2,a_3}:N-C-S * t{a_3;i_4}:N-N-S * "
    L"t{a_1,a_2;i_1,i_3}:N-N-S - 2 f{i_3;a_3}:N-C-S * t{a_3;i_2}:N-N-S * "
    L"t{a_1,a_2;i_1,i_3}:N-N-S + g{i_3,i_4;a_3,a_4}:N-C-S * "
    L"t{a_1,a_2;i_3,i_4}:N-N-S * t{a_3,a_4;i_1,i_2}:N-N-S - 2 "
    L"g{i_3,a_1;a_3,a_4}:N-C-S * t{a_3;i_2}:N-N-S * "
    L"t{a_2,a_4;i_3,i_1}:N-N-S - 4 g{i_3,i_4;a_3,a_4}:N-C-S * "
    L"t{a_1,a_3;i_1,i_3}:N-N-S * t{a_2,a_4;i_4,i_2}:N-N-S - 2 "
    L"g{i_3,a_1;a_3,i_1}:N-C-S * t{a_2;i_3}:N-N-S * t{a_3;i_2}:N-N-S + 4 "
    L"g{i_3,a_1;a_3,i_1}:N-C-S * t{a_2,a_3;i_2,i_3}:N-N-S + 2 "
    L"f{a_2;a_3}:N-C-S * t{a_1,a_3;i_1,i_2}:N-N-S + "
    L"g{i_3,i_4;a_3,a_4}:N-C-S * t{a_1,a_3;i_3,i_1}:N-N-S * "
    L"t{a_2,a_4;i_4,i_2}:N-N-S + 2 g{a_1,a_2;i_1,a_3}:N-C-S * "
    L"t{a_3;i_2}:N-N-S - 4 g{i_3,i_4;a_3,a_4}:N-C-S * t{a_1;i_4}:N-N-S * "
    L"t{a_3;i_3}:N-N-S * t{a_2,a_4;i_2,i_1}:N-N-S + 2 "
    L"g{i_3,i_4;i_2,a_3}:N-C-S * t{a_3;i_3}:N-N-S * "
    L"t{a_1,a_2;i_1,i_4}:N-N-S + 2 g{i_3,i_4;i_1,a_3}:N-C-S * "
    L"t{a_1;i_3}:N-N-S * t{a_2;i_4}:N-N-S * t{a_3;i_2}:N-N-S - 2 "
    L"f{i_3;a_3}:N-C-S * t{a_2;i_3}:N-N-S * t{a_1,a_3;i_1,i_2}:N-N-S - 2 "
    L"f{i_3;i_2}:N-C-S * t{a_1,a_2;i_1,i_3}:N-N-S - 2 "
    L"g{i_3,i_4;a_3,a_4}:N-C-S * t{a_1,a_4;i_1,i_3}:N-N-S * "
    L"t{a_2,a_3;i_2,i_4}:N-N-S + 2 g{i_3,i_4;a_3,a_4}:N-C-S * "
    L"t{a_1,a_2;i_1,i_3}:N-N-S * t{a_3,a_4;i_4,i_2}:N-N-S + "
    L"g{i_3,i_4;a_3,a_4}:N-C-S * t{a_1,a_3;i_4,i_2}:N-N-S * "
    L"t{a_2,a_4;i_3,i_1}:N-N-S - 2 g{i_3,a_2;a_3,a_4}:N-C-S * "
    L"t{a_4;i_3}:N-N-S * t{a_1,a_3;i_1,i_2}:N-N-S + "
    L"g{a_1,a_2;i_1,i_2}:N-C-S + 2 g{i_3,i_4;a_3,a_4}:N-C-S * "
    L"t{a_1;i_4}:N-N-S * t{a_3;i_1}:N-N-S * t{a_2,a_4;i_2,i_3}:N-N-S - 4 "
    L"g{i_3,i_4;i_2,a_3}:N-C-S * t{a_2;i_3}:N-N-S * "
    L"t{a_1,a_3;i_1,i_4}:N-N-S + 2 g{i_3,i_4;a_3,a_4}:N-C-S * "
    L"t{a_1;i_3}:N-N-S * t{a_3;i_1}:N-N-S * t{a_2,a_4;i_4,i_2}:N-N-S + 2 "
    L"g{i_3,i_4;i_1,a_3}:N-C-S * t{a_3;i_2}:N-N-S * "
    L"t{a_1,a_2;i_3,i_4}:N-N-S - 2 g{i_3,a_1;a_3,a_4}:N-C-S * "
    L"t{a_2;i_3}:N-N-S * t{a_3,a_4;i_2,i_1}:N-N-S + "
    L"g{i_3,i_4;a_3,a_4}:N-C-S * t{a_1;i_3}:N-N-S * t{a_2;i_4}:N-N-S * "
    L"t{a_3;i_1}:N-N-S * t{a_4;i_2}:N-N-S - 2 g{i_3,a_2;a_3,a_4}:N-C-S * "
    L"t{a_3;i_2}:N-N-S * t{a_1,a_4;i_1,i_3}:N-N-S + 2 "
    L"g{i_3,i_4;a_3,a_4}:N-C-S * t{a_3;i_2}:N-N-S * t{a_4;i_3}:N-N-S * "
    L"t{a_1,a_2;i_1,i_4}:N-N-S - 4 g{i_3,i_4;a_3,a_4}:N-C-S * "
    L"t{a_3;i_3}:N-N-S * t{a_4;i_2}:N-N-S * t{a_1,a_2;i_1,i_4}:N-N-S - 2 "
    L"g{i_3,a_2;a_3,a_4}:N-C-S * t{a_4;i_2}:N-N-S * "
    L"t{a_1,a_3;i_3,i_1}:N-N-S + g{a_1,a_2;a_3,a_4}:N-C-S * "
    L"t{a_3;i_1}:N-N-S * t{a_4;i_2}:N-N-S - 2 g{i_3,a_1;a_3,a_4}:N-C-S * "
    L"t{a_2;i_3}:N-N-S * t{a_3;i_2}:N-N-S * t{a_4;i_1}:N-N-S + 4 "
    L"g{i_3,a_1;a_3,a_4}:N-C-S * t{a_3;i_3}:N-N-S * "
    L"t{a_2,a_4;i_2,i_1}:N-N-S + 2 g{i_3,i_4;i_2,a_3}:N-C-S * "
    L"t{a_2;i_4}:N-N-S * t{a_1,a_3;i_1,i_3}:N-N-S + "
    L"g{i_3,i_4;i_1,i_2}:N-C-S * t{a_1;i_3}:N-N-S * t{a_2;i_4}:N-N-S + 4 "
    L"g{i_3,a_2;a_3,a_4}:N-C-S * t{a_4;i_2}:N-N-S * "
    L"t{a_1,a_3;i_1,i_3}:N-N-S + 2 g{i_3,i_4;i_1,a_3}:N-C-S * "
    L"t{a_2;i_4}:N-N-S * t{a_1,a_3;i_3,i_2}:N-N-S - 4 "
    L"g{i_3,i_4;a_3,a_4}:N-C-S * t{a_1;i_3}:N-N-S * t{a_3;i_1}:N-N-S * "
    L"t{a_2,a_4;i_2,i_4}:N-N-S + 2 g{i_3,i_4;a_3,a_4}:N-C-S * "
    L"t{a_1,a_3;i_3,i_4}:N-N-S * t{a_2,a_4;i_2,i_1}:N-N-S - 2 "
    L"g{i_3,a_1;a_3,i_1}:N-C-S * t{a_2,a_3;i_3,i_2}:N-N-S + 4 "
    L"g{i_3,i_4;a_3,a_4}:N-C-S * t{a_1,a_3;i_1,i_3}:N-N-S * "
    L"t{a_2,a_4;i_2,i_4}:N-N-S + 2 g{i_3,i_4;a_3,a_4}:N-C-S * "
    L"t{a_1,a_3;i_1,i_4}:N-N-S * t{a_2,a_4;i_3,i_2}:N-N-S + "
    L"g{i_3,i_4;a_3,a_4}:N-C-S * t{a_3;i_1}:N-N-S * t{a_4;i_2}:N-N-S * "
    L"t{a_1,a_2;i_3,i_4}:N-N-S - 2 g{i_3,a_1;i_2,a_3}:N-C-S * "
    L"t{a_2,a_3;i_3,i_1}:N-N-S + g{i_3,i_4;i_1,i_2}:N-C-S * "
    L"t{a_1,a_2;i_3,i_4}:N-N-S)"};

/// the same as factorized by hand, with its intermediates: PySCF's
/// cc/rccsd.py and cc/rintermediates.py (Apache-2.0), after Hirata et al.,
/// doi:10.1063/1.1637577. R2 is to be symmetrized.
const std::vector<std::wstring> ccsd_by_hand{
    L"Foo{i1;i2} = 2 g{i1,i4;a3,a5}:N-S-S t{a3,a5;i2,i4}:N-N-S - "
    L"g{i1,i4;a3,a5}:N-S-S t{a5,a3;i2,i4}:N-N-S + 2 g{i1,i4;a3,a5}:N-S-S "
    L"t{a3;i2}:N-N-S t{a5;i4}:N-N-S - g{i1,i4;a3,a5}:N-S-S "
    L"t{a5;i2}:N-N-S t{a3;i4}:N-N-S + f{i1;i2}:N-S-S",
    L"Fvv{a1;a2} = - 2 g{i3,i4;a2,a5}:N-S-S t{a1,a5;i3,i4}:N-N-S + "
    L"g{i3,i5;a4,a2}:N-S-S t{a1,a4;i3,i5}:N-N-S - 2 g{i3,i4;a2,a5}:N-S-S "
    L"t{a1;i3}:N-N-S t{a5;i4}:N-N-S + g{i3,i5;a4,a2}:N-S-S "
    L"t{a1;i3}:N-N-S t{a4;i5}:N-N-S + f{a1;a2}:N-S-S",
    L"Fov{i1;a2} = 2 g{i1,i3;a2,a4}:N-S-S t{a4;i3}:N-N-S - "
    L"g{i1,i4;a3,a2}:N-S-S t{a3;i4}:N-N-S + f{i1;a2}:N-S-S",
    L"Loo{i1;i2} = Foo{i1;i2}:N-S-N + f{i1;a3}:N-S-S t{a3;i2}:N-N-S + 2 "
    L"g{i3,i1;a4,i2}:N-S-S t{a4;i3}:N-N-S - g{i1,i4;a3,i2}:N-S-S "
    L"t{a3;i4}:N-N-S",
    L"Lvv{a1;a2} = Fvv{a1;a2}:N-S-N - f{i3;a2}:N-S-S t{a1;i3}:N-N-S + 2 "
    L"g{i3,a1;a4,a2}:N-S-S t{a4;i3}:N-N-S - g{i3,a1;a2,a4}:N-S-S "
    L"t{a4;i3}:N-N-S",
    L"Woooo{i1,i2;i3,i4} = g{i2,i1;a5,i3}:N-S-S t{a5;i4}:N-N-S + "
    L"g{i1,i2;a5,i4}:N-S-S t{a5;i3}:N-N-S + g{i1,i2;a5,a6}:N-S-S "
    L"t{a5,a6;i3,i4}:N-N-S + g{i1,i2;a5,a6}:N-S-S t{a5;i3}:N-N-S "
    L"t{a6;i4}:N-N-S + g{i1,i2;i3,i4}:N-S-S",
    L"Wvvvv{a1,a2;a3,a4} = - g{i5,a1;a4,a3}:N-S-S t{a2;i5}:N-N-S - "
    L"g{i5,a2;a3,a4}:N-S-S t{a1;i5}:N-N-S + g{a1,a2;a3,a4}:N-S-S",
    L"Wvoov{a1,i2;i3,a4} = g{i2,a1;a4,a5}:N-S-S t{a5;i3}:N-N-S - "
    L"g{i2,i5;a4,i3}:N-S-S t{a1;i5}:N-N-S + g{i2,a1;a4,i3}:N-S-S - 1/2 "
    L"g{i5,i2;a6,a4}:N-S-S t{a6,a1;i3,i5}:N-N-S - 1/2 "
    L"g{i5,i2;a4,a6}:N-S-S t{a1,a6;i3,i5}:N-N-S - g{i5,i2;a6,a4}:N-S-S "
    L"t{a6;i3}:N-N-S t{a1;i5}:N-N-S + g{i5,i2;a6,a4}:N-S-S "
    L"t{a1,a6;i3,i5}:N-N-S",
    L"Wvovo{a1,i2;a3,i4} = g{i2,a1;a5,a3}:N-S-S t{a5;i4}:N-N-S - "
    L"g{i5,i2;a3,i4}:N-S-S t{a1;i5}:N-N-S + g{i2,a1;i4,a3}:N-S-S - 1/2 "
    L"g{i5,i2;a3,a6}:N-S-S t{a6,a1;i4,i5}:N-N-S - g{i5,i2;a3,a6}:N-S-S "
    L"t{a6;i4}:N-N-S t{a1;i5}:N-N-S",
    L"tau{i1,i2;a3,a4} = t{a3,a4;i1,i2}:N-N-S + t{a3;i1}:N-N-S "
    L"t{a4;i2}:N-N-S",
    L"tmpa{a1,a2;i3,a4} = - g{i5,a2;i3,a4}:N-S-S t{a1;i5}:N-N-S + "
    L"g{i3,a4;a1,a2}:N-S-S",
    L"tmpb{a1,i2;i3,i4} = g{i2,a1;a5,i3}:N-S-S t{a5;i4}:N-N-S + "
    L"g{i3,i4;a1,i2}:N-S-S",
    L"R1{a1;i2} = - 2 f{i3;a4}:N-S-S t{a1;i3}:N-N-S t{a4;i2}:N-N-S + "
    L"Fvv{a1;a3}:N-S-N t{a3;i2}:N-N-S - Foo{i3;i2}:N-S-N t{a1;i3}:N-N-S "
    L"+ 2 Fov{i3;a4}:N-S-N t{a4,a1;i3,i2}:N-N-S - Fov{i3;a4}:N-S-N "
    L"t{a4,a1;i2,i3}:N-N-S + Fov{i3;a4}:N-S-N t{a4;i2}:N-N-S "
    L"t{a1;i3}:N-N-S + f{a1;i2}:N-S-S + 2 g{i3,a1;a4,i2}:N-S-S "
    L"t{a4;i3}:N-N-S - g{i3,a1;i2,a4}:N-S-S t{a4;i3}:N-N-S + 2 "
    L"g{i3,a1;a4,a5}:N-S-S t{a5,a4;i2,i3}:N-N-S - g{i3,a1;a4,a5}:N-S-S "
    L"t{a4,a5;i2,i3}:N-N-S + 2 g{i3,a1;a4,a5}:N-S-S t{a4;i3}:N-N-S "
    L"t{a5;i2}:N-N-S - g{i3,a1;a4,a5}:N-S-S t{a5;i3}:N-N-S "
    L"t{a4;i2}:N-N-S - 2 g{i3,i5;a4,i2}:N-S-S t{a1,a4;i5,i3}:N-N-S + "
    L"g{i3,i5;a4,i2}:N-S-S t{a1,a4;i3,i5}:N-N-S - 2 g{i3,i5;a4,i2}:N-S-S "
    L"t{a4;i3}:N-N-S t{a1;i5}:N-N-S + g{i3,i5;a4,i2}:N-S-S "
    L"t{a4;i5}:N-N-S t{a1;i3}:N-N-S",
    L"R2{a1,a2;i3,i4} = tmpa{a1,a2;i3,a5}:N-S-N t{a5;i4}:N-N-S - "
    L"tmpb{a1,i5;i3,i4}:N-S-N t{a2;i5}:N-N-S + 1/2 g{i3,i4;a1,a2}:N-S-S "
    L"+ 1/2 Woooo{i5,i6;i3,i4}:N-S-N tau{i5,i6;a1,a2}:N-S-N + 1/2 "
    L"Wvvvv{a1,a2;a5,a6}:N-S-N tau{i3,i4;a5,a6}:N-S-N + Lvv{a1;a5}:N-S-N "
    L"t{a5,a2;i3,i4}:N-N-S - Loo{i5;i3}:N-S-N t{a1,a2;i5,i4}:N-N-S + 2 "
    L"Wvoov{a1,i5;i3,a6}:N-S-N t{a6,a2;i5,i4}:N-N-S - "
    L"Wvovo{a1,i5;a6,i3}:N-S-N t{a6,a2;i5,i4}:N-N-S - "
    L"Wvoov{a1,i5;i3,a6}:N-S-N t{a2,a6;i5,i4}:N-N-S - "
    L"Wvovo{a2,i5;a6,i3}:N-S-N t{a1,a6;i5,i4}:N-N-S"};

/// the same as factorized by hand by D. A. Matthews and J. F. Stanton,
/// doi:10.1063/1.4907278, eqs. 29, 30, 33-40 and 43-49 without T3 and T4, with
/// the diagonal of the Fock matrix kept in the intermediates. R2 is to be
/// symmetrized.
const std::vector<std::wstring> ccsd_matthews{
    L"tau{a1,a2;i1,i2} = t{a1,a2;i1,i2}:N-N-S + t{a1;i1}:N-N-S "
    L"t{a2;i2}:N-N-S",
    L"Fme{i1;a1} = f{i1;a1}:N-C-S + (2 g{i6,i1;a6,a1}:N-C-S - "
    L"g{i1,i6;a6,a1}:N-C-S) t{a6;i6}:N-N-S",
    L"Fmi{i1;i2} = f{i1;i2}:N-C-S + Fme{i1;a5}:N-N-N t{a5;i2}:N-N-S + (2 "
    L"g{i6,i1;a6,a5}:N-C-S - g{i1,i6;a6,a5}:N-C-S) t{a6,a5;i6,i2}:N-N-S + "
    L"(2 g{i6,i1;a6,i2}:N-C-S - g{i1,i6;a6,i2}:N-C-S) t{a6;i6}:N-N-S",
    L"Fae{a1;a2} = f{a1;a2}:N-C-S - Fme{i5;a2}:N-N-N t{a1;i5}:N-N-S - (2 "
    L"g{i6,i5;a6,a2}:N-C-S - g{i5,i6;a6,a2}:N-C-S) t{a6,a1;i6,i5}:N-N-S + "
    L"(2 g{i5,a1;a6,a2}:N-C-S - g{a1,i5;a6,a2}:N-C-S) t{a6;i5}:N-N-S",
    L"Wmnej{i1,i2;a1,i3} = g{i1,i2;a1,i3}:N-C-S + g{i1,i2;a1,a6}:N-C-S "
    L"t{a6;i3}:N-N-S",
    L"Wamij{a1,i3;i1,i2} = g{a1,i3;i1,i2}:N-C-S + g{a1,i3;a5,i2}:N-C-S "
    L"t{a5;i1}:N-N-S + g{a1,i3;i1,a5}:N-C-S t{a5;i2}:N-N-S + "
    L"g{a1,i3;a5,a6}:N-C-S tau{a5,a6;i1,i2}:N-N-N",
    L"Wmaei{i1,a1;a2,i2} = g{i1,a1;a2,i2}:N-C-S - "
    L"Wmnej{i1,i6;a2,i2}:N-N-N t{a1;i6}:N-N-S + g{i1,a1;a2,a6}:N-C-S "
    L"t{a6;i2}:N-N-S + 1/4 (2 g{i6,i1;a6,a2}:N-C-S - "
    L"g{i1,i6;a6,a2}:N-C-S) (2 t{a6,a1;i6,i2}:N-N-S - "
    L"t{a1,a6;i6,i2}:N-N-S) - 1/4 g{i6,i1;a2,a6}:N-C-S "
    L"t{a6,a1;i2,i6}:N-N-S",
    L"Wmaie{i1,a1;i2,a2} = g{i1,a1;i2,a2}:N-C-S - "
    L"Wmnej{i6,i1;a2,i2}:N-N-N t{a1;i6}:N-N-S + g{i1,a1;a6,a2}:N-C-S "
    L"t{a6;i2}:N-N-S - 1/2 g{i6,i1;a2,a6}:N-C-S t{a6,a1;i2,i6}:N-N-S",
    L"Vmnij{i1,i2;i3,i4} = 1/2 g{i1,i2;i3,i4}:N-C-S + "
    L"g{i1,i2;i3,a5}:N-C-S t{a5;i4}:N-N-S + 1/2 g{i1,i2;a5,a6}:N-C-S "
    L"tau{a5,a6;i3,i4}:N-N-N",
    L"Wmnij{i1,i2;i3,i4} = Vmnij{i1,i2;i3,i4}:N-N-N + "
    L"Vmnij{i2,i1;i4,i3}:N-N-N",
    L"R1{a1;i1} = f{a1;i1}:N-C-S + f{a1;a5}:N-C-S t{a5;i1}:N-N-S - "
    L"Fmi{i5;i1}:N-N-N t{a1;i5}:N-N-S + (2 g{i5,a1;a5,i1}:N-C-S - "
    L"g{a1,i5;a5,i1}:N-C-S) t{a5;i5}:N-N-S + Fme{i5;a5}:N-N-N (2 "
    L"t{a5,a1;i5,i1}:N-N-S - t{a1,a5;i5,i1}:N-N-S) + g{i5,a1;a5,a6}:N-C-S "
    L"(2 tau{a5,a6;i5,i1}:N-N-N - tau{a6,a5;i5,i1}:N-N-N) - (2 "
    L"Wmnej{i5,i6;a5,i1}:N-N-N - Wmnej{i6,i5;a5,i1}:N-N-N) "
    L"t{a5,a1;i5,i6}:N-N-S",
    L"R2{a1,a2;i1,i2} = 1/2 g{a1,a2;i1,i2}:N-C-S + g{a1,a2;i1,a5}:N-C-S "
    L"t{a5;i2}:N-N-S - Wamij{a1,i5;i1,i2}:N-N-N t{a2;i5}:N-N-S + "
    L"Fae{a1;a5}:N-N-N t{a5,a2;i1,i2}:N-N-S - Fmi{i5;i1}:N-N-N "
    L"t{a1,a2;i5,i2}:N-N-S + 1/2 (2 Wmaei{i5,a1;a5,i1}:N-N-N - "
    L"Wmaie{i5,a1;i1,a5}:N-N-N) (2 t{a5,a2;i5,i2}:N-N-S - "
    L"t{a2,a5;i5,i2}:N-N-S) - 1/2 Wmaie{i5,a1;i1,a5}:N-N-N "
    L"t{a5,a2;i2,i5}:N-N-S - Wmaie{i5,a2;i1,a5}:N-N-N "
    L"t{a5,a1;i2,i5}:N-N-S + 1/2 Wmnij{i5,i6;i1,i2}:N-N-N "
    L"tau{a1,a2;i5,i6}:N-N-N + 1/2 g{a1,a2;a5,a6}:N-C-S "
    L"tau{a5,a6;i1,i2}:N-N-N"};

/// @returns @p expr with every tensor that @p intermediates defines replaced by
/// its definition, the dummies of which are numbered from @p next
ExprPtr inlined(const ExprPtr &expr,
                const std::map<std::wstring, ResultExpr> &intermediates,
                std::size_t &next) {
  if (expr->is<Sum>()) {
    // summands may reuse each other's names, which are limited in number
    std::vector<ExprPtr> summands;
    std::size_t end = next;
    for (const ExprPtr &s : *expr) {
      std::size_t own = next;
      summands.push_back(inlined(s, intermediates, own));
      end = std::max(end, own);
    }
    next = end;
    return ex<Sum>(summands.begin(), summands.end());
  }
  if (expr->is<Product>()) {
    auto product = std::make_shared<Product>();
    product->scale(expr->as<Product>().scalar());
    for (const ExprPtr &f : expr->as<Product>().factors())
      product->append(1, inlined(f, intermediates, next), Product::Flatten::No);
    return product;
  }
  if (!expr->is<Tensor>()) return expr->clone();
  const auto &tensor = expr->as<Tensor>();
  const auto it = intermediates.find(std::wstring(tensor.label()));
  if (it == intermediates.end()) return expr->clone();

  const ResultExpr &definition = it->second;
  container::map<Index, Index> map;
  for (std::size_t k = 0; k < definition.bra().size(); ++k)
    map.emplace(definition.bra()[k], tensor.bra()[k]);
  for (std::size_t k = 0; k < definition.ket().size(); ++k)
    map.emplace(definition.ket()[k], tensor.ket()[k]);
  ExprPtr result = definition.expression()->clone();
  result->visit(
      [&](ExprPtr &atom) {
        if (!atom->is<Tensor>()) return;
        for (const Index &idx : atom->as<Tensor>().const_braket_indices())
          if (!map.contains(idx))
            map.emplace(idx, Index(std::wstring(idx.space().base_key()) + L"_" +
                                   std::to_wstring(next++)));
      },
      /*atoms_only=*/true);
  result->visit(
      [&map](ExprPtr &atom) {
        if (atom->is<Tensor>()) atom->as<Tensor>().transform_indices(map);
      },
      /*atoms_only=*/true);
  return inlined(result, intermediates, next);
}

/// @returns the results among @p equations, which are those named R..., with
/// all intermediates inlined
std::vector<ResultExpr> inlined_results(
    const std::vector<std::wstring> &equations) {
  std::map<std::wstring, ResultExpr> intermediates;
  std::vector<ResultExpr> results;
  for (ResultExpr &equation : parse(equations))
    if (equation.label().starts_with(L"R"))
      results.push_back(std::move(equation));
    else
      intermediates.emplace(equation.label(), std::move(equation));
  for (ResultExpr &result : results) {
    std::size_t next = 10;
    result.expression() = inlined(result.expression(), intermediates, next);
  }
  return results;
}

}  // namespace

/// @returns the cost of the code exported for @p results with common
/// subexpressions eliminated, counted statement by statement
double exported_cost(const std::vector<ResultExpr> &results,
                     const OptimizeOptions &opts) {
  struct Counter : TextGenerator<TextGeneratorContext> {
    const OptimizeOptions &opts;
    double cost = 0;
    explicit Counter(const OptimizeOptions &opts) : opts(opts) {}

    void compute(const Expr &expression, const Variable &,
                 const TextGeneratorContext &) override {
      price(expression, nullptr);
    }

    void compute(const Expr &expression, const Tensor &result,
                 const TextGeneratorContext &) override {
      price(expression, &result);
    }

    /// @param result the tensor computed, unless the result is a scalar
    void price(const Expr &expression, const Tensor *result) {
      std::vector<const Tensor *> operands;
      const auto collect = [&](const auto &self, const Expr &expr) -> void {
        if (expr.is<Tensor>()) {
          operands.push_back(&expr.as<Tensor>());
        } else if (expr.is<Product>()) {
          for (const ExprPtr &f : expr.as<Product>().factors()) self(self, *f);
        } else {
          REQUIRE((expr.is<Constant>() || expr.is<Variable>()));
        }
      };
      collect(collect, expression);
      REQUIRE(operands.size() <= 2);

      std::vector<Index> all;
      double traffic = 0;
      const auto visit = [&](const Tensor &t) {
        double size = 1;
        for (const Index &idx : t.const_indices()) {
          size *= static_cast<double>(opts.idx_to_extent(idx));
          if (std::ranges::find(all, idx) == all.end()) all.push_back(idx);
        }
        traffic += size;
      };
      if (result)
        visit(*result);
      else
        traffic += 1;
      for (const Tensor *t : operands) visit(*t);
      // a scalar is one element to read
      if (operands.empty()) traffic += 1;
      double flops = 1;
      for (const Index &idx : all)
        flops *= static_cast<double>(opts.idx_to_extent(idx));
      cost +=
          opt::detail::roofline_op_cost(flops, traffic, traffic, opts.roofline);
    }
  };

  std::vector<ExportNode<>> trees;
  for (const ResultExpr &result : results) {
    ResultExpr bare = result.clone();
    pop_symmetrizer(bare);
    trees.push_back(to_export_tree(bare));
  }
  opt::eliminate_common_subexpressions(
      trees, [](const auto &expr) { return to_export_tree(expr); },
      opt::CSEOptions<ExportNode<>>{
          .filter_predicate = opt::min_usage_filter<ExportNode<>>(2)});

  Counter counter(opts);
  ExpressionGroup<> group(std::move(trees), "all");
  export_group(std::move(group), counter, TextGeneratorContext{});
  return counter.cost;
}

TEST_CASE("factorize keeps work on volatile tensors small", "[optimize]") {
  // x changes between replays, A to C don't
  const std::vector<std::wstring> inputs{
      L"R{a_1;i_1} = g{a_1;a_2} * f{a_2;a_3} * x{a_3;i_1} + "
      L"g{a_1;a_2} * h{a_2;a_3} * x{a_3;i_1} + "
      L"k{a_1;a_2} * f{a_2;a_3} * x{a_3;i_1}"};
  OptimizeOptions opts = factorize_options();
  opts.batch_policy.is_volatile_leaf = [](const Tensor &t) {
    return t.label() == L"x";
  };
  opts.volatile_weight = 100;

  const std::vector<ResultExpr> before = parse(inputs);
  const std::vector<ResultExpr> after =
      opt::factorize(parse(inputs), opts, {.trials = 8, .moves = 200});
  REQUIRE(after.size() == 1);
  CAPTURE(toUtf8(serialize(after[0].expression())));
  REQUIRE(same_value(before[0], after[0]));

  // the best: one contraction with x per iteration, none without
  const std::vector<ResultExpr> hoisted =
      parse({L"R{a_1;i_1} = (g{a_1;a_2} * (f{a_2;a_3} + h{a_2;a_3}) + "
             L"k{a_1;a_2} * f{a_2;a_3}) * x{a_3;i_1}"});
  CHECK(opt::detail::factorized_cost(after, opts) <=
        opt::detail::factorized_cost(hoisted, opts));
  // nor does the global optimization
  for (const opt::GlobalMethod &method :
       {opt::GlobalMethod{opt::CoordinateDescent{}},
        opt::GlobalMethod{opt::ProgressiveFreeze{}},
        opt::GlobalMethod{opt::Genetic{}}}) {
    OptimizeOptions global = opts;
    global.global = opt::GlobalOptimizationOptions{};
    global.global->fuse = true;
    global.global->method = method;
    const std::vector<ResultExpr> out = optimize(parse(inputs), global);
    CAPTURE(toUtf8(serialize(out[0].expression())));
    REQUIRE(same_value(before[0], out[0]));
    CHECK(opt::detail::factorized_cost(out, opts) <=
          opt::detail::factorized_cost(hoisted, opts));
  }

  // weighting only what involves x
  CHECK(opt::detail::factorized_cost(hoisted, opts) >
        opt::detail::factorized_cost(hoisted, factorize_options()));
}

TEST_CASE("factorize takes a result that cancels", "[optimize]") {
  for (const ResultExpr &result :
       check({L"R{a_1;i_1} = f{a_1;a_2} * x{a_2;i_1} - f{a_1;a_2} * x{a_2;i_1}",
              L"S{a_1;i_1} = f{a_1;a_2} * x{a_2;i_1}"}))
    CHECK_NOTHROW(binarize<EvalExpr>(result));
}

TEST_CASE("factorize", "[optimize]") {
  SECTION("a factor of a more expensive contraction order") {
    // A (B C) + A (B D) -> (A B) (C + D), but B C alone is cheapest as B (A C)
    const auto after =
        check({L"R{i1;i2} = A{i1;a1} B{a1;a2} C{a2;i2} + "
               L"A{i1;a1} B{a1;a2} D{a2;i2}"});
    REQUIRE(after[0].expression()->is<Product>());
  }

  SECTION("the nesting of the input does not matter") {
    const auto after =
        check({L"R{i1;i2} = A{i1;a1} (B{a1;a2} C{a2;i2}) + "
               L"A{i1;a1} (B{a1;a2} D{a2;i2})"});
    // (A B) (C + D)
    REQUIRE(after[0].expression()->is<Product>());
  }

  SECTION("a product of sums") {
    const auto after =
        check({L"R{i1;i2} = A{i1;a1} B{a1;i2} + A{i1;a1} C{a1;i2} + D{i1;a1} "
               L"B{a1;i2} + D{i1;a1} C{a1;i2}"});
    REQUIRE(after[0].expression()->is<Product>());
    REQUIRE(after[0].expression()->as<Product>().factors().size() == 2);
  }

  SECTION("sums contracted with sums") {
    // taking out single factors leaves two contractions, A + 2 B contracted
    // with C + D is one
    const std::vector<std::wstring> input{
        L"R{i1;i2} = A{i1;a1} C{a1;i2} + A{i1;a1} D{a1;i2} + "
        L"2 B{i1;a1} C{a1;i2} + 2 B{i1;a1} D{a1;i2}"};
    const auto after = check(input);
    REQUIRE(after[0].expression()->is<Product>());
    opt::FactorizationStats on, off;
    check(input, &on);
    (void)opt::factorize(parse(input), factorize_options(),
                         {.recombine = false}, &off);
    CHECK(on.cost <= off.cost);
  }

  SECTION("contractions placed differently") {
    const std::vector<std::wstring> input{
        L"R{a1,a2;i1,i2} = 2 t{a1,a3;i1,i3} g{i3,a2;a3,i2} + "
        L"t{a1,a3;i2,i3} g{i3,a2;a3,i1} + t{a1,a3;i2,i3} h{i3,a2;a3,i1} - "
        L"w{a1,a3;i2,i3} h{i3,a2;a3,i1}"};
    opt::FactorizationStats on, off;
    check(input, &on);
    (void)opt::factorize(parse(input), factorize_options(),
                         {.recombine = false}, &off);
    CHECK(on.cost <= off.cost);
  }

  SECTION("contractions with a factor that vanishes") {
    (void)check(
        {L"R{a_1;i_1} = P{a_1;a_3} A{a_4,a_5;}:A-N-S B{;a_4,a_5}:S-N-S "
         L"C{a_3;i_1} + Q{a_1;a_3} A{a_4,a_5;}:A-N-S B{;a_4,a_5}:S-N-S "
         L"C{a_3;i_1} + Q{a_1;a_3} D{a_3;i_1}"});
  }

  SECTION("indices of different basis instances stay apart") {
    std::vector<ResultExpr> input =
        parse({L"R{a1;i1} = P{a1;a3} C{a3;i1} + Q{a1;a4} C{a4;i1}"});
    ExprPtr sum = input[0].expression()->clone();
    const Index a3(L"a_3"), a4(L"a_4");
    for (const ExprPtr &summand : sum->as<Sum>().summands())
      for (const ExprPtr &factor : summand->as<Product>().factors())
        factor->as<Tensor>().transform_indices(
            container::map<Index, Index>{{a3, a3.replace_basis_instance(1)},
                                         {a4, a4.replace_basis_instance(2)}});
    input[0].expression() = sum;
    const auto after = opt::factorize(input, factorize_options());
    CHECK(same_value(input[0], after[0]));
  }

  SECTION("shares of terms with a sign") {
    check(
        {L"R{a_1,a_2;i_1,i_2}:N-N-N = -1/4 g{a_2,i_3;i_2,i_1}:A-C-S * "
         L"t{a_1;i_3}:N-N-S + g{a_1,i_3;i_2,i_1}:A-C-S * t{a_2;i_3}:N-N-S + "
         L"1/2 g{i_3,i_5;i_1,a_4}:A-C-S * t{a_1;i_3}:N-N-S * "
         L"t{a_4;i_2}:N-N-S * t{a_2;i_5}:N-N-S"});
  }

  SECTION("a permuted form under a symmetrizer") {
    const auto after = check(
        {L"R{a1,a2;i1,i2} = Ŝ{i1,i2;a1,a2} (f{a1;a3} t{a3,a2;i1,i2}:N-N-S + "
         L"h{a2;a3} t{a1,a3;i1,i2}:N-N-S)"});
    REQUIRE(has_symmetrizer(after[0].expression()));
  }

  SECTION("antisymmetrizer") {
    check(
        {L"R{a1,a2;i1,i2} = Â{i1,i2;a1,a2} (f{a1;a3} t{a3,a2;i1,i2}:A + "
         L"f{a2;a3} t{a1,a3;i1,i2}:A)"});
  }

  SECTION("other summands are kept") {
    check(
        {L"R{i1;i2} = f{i1;i2} + x A{i1;a1} B{a1;i2} + A{i1;a1} C{a1;i2} + "
         L"D{i1;a1} (B{a1;i2} + C{a1;i2})"});
    check({L"R{i1;i2} = A{i1;a1} B{a1;i2}"});
  }

  SECTION("results that vanish") {
    for (const wchar_t *input :
         {L"R{i1;i2} = 0", L"R{i1;i2} = A{i1;a1} B{a1;i2} - A{i1;a2} B{a2;i2}",
          L"R{a1,a2;i1,i2} = Ŝ{i1,i2;a1,a2} (f{a1;a3} t{a3,a2;i1,i2}:N-N-S "
          L"- f{a2;a3} t{a1,a3;i1,i2}:N-N-S)",
          L"R{a1,a2;i1,i2} = Â{i1,i2;a1,a2} (f{a1;a3} t{a3,a2;i1,i2}:A + "
          L"f{a1;a3} t{a2,a3;i1,i2}:A)"}) {
      CAPTURE(toUtf8(std::wstring(input)));
      check({input, L"S{i1;i2} = A{i1;a1} B{a1;i2} + A{i1;a1} C{a1;i2}"});
    }
  }

  SECTION("a scaled symmetrized sum") {
    const auto after =
        check({L"R{a1,a2;i1,i2} = 1/2 Ŝ{i1,i2;a1,a2} (f{a1;a3} "
               L"t{a3,a2;i1,i2}:N-N-S + h{a2;a3} t{a1,a3;i1,i2}:N-N-S)"});
    REQUIRE(has_symmetrizer(after[0].expression()));
    // Ŝ, 1/2 (f + h) and t
    REQUIRE(after[0].expression()->size() < 4);
  }

  SECTION("a symmetrizer on only some summands is rejected") {
    for (const wchar_t *input :
         {L"R{a1,a2;i1,i2} = g{a1,a2;i1,i2} + Ŝ{i1,i2;a1,a2} f{a1;a3} "
          L"t{a3,a2;i1,i2}",
          L"R{a1,a2;i1,i2} = Ŝ{i1,i2;a1,a2} f{a1;a3} t{a3,a2;i1,i2} + "
          L"g{a1,a2;i1,i2}"}) {
      CAPTURE(toUtf8(std::wstring(input)));
      REQUIRE_THROWS_AS(opt::factorize(parse({input}), factorize_options()),
                        Exception);
    }
  }

  SECTION("externals used twice keep their names") {
    check({L"R{i1;i2;x5} = A{i1;a1;x5} B{a1;i2;x5} + A{i1;a1;x5} C{a1;i2;x5}"});
  }

  SECTION("the input is not changed") {
    const std::vector<ResultExpr> input = parse(ccsd);
    const std::vector<std::wstring> before{serialize(input[0].expression()),
                                           serialize(input[1].expression())};
    (void)opt::factorize(input, factorize_options(),
                         {.trials = 2, .rounds = 1, .moves = 0});
    REQUIRE(serialize(input[0].expression()) == before[0]);
    REQUIRE(serialize(input[1].expression()) == before[1]);
  }

  SECTION("equal seeds give equal results") {
    const auto run = [] {
      std::vector<std::wstring> written;
      for (const ResultExpr &r :
           opt::factorize(parse(ccsd), factorize_options(),
                          {.trials = 8, .moves = 200, .seed = 3}))
        written.push_back(serialize(r.expression()));
      return written;
    };
    REQUIRE(run() == run());
  }

  SECTION("moves do not raise the cost") {
    opt::FactorizationStats without, with;
    (void)opt::factorize(parse(ccsd), factorize_options(),
                         {.trials = 2, .moves = 0}, &without);
    const std::vector<ResultExpr> after = opt::factorize(
        parse(ccsd), factorize_options(), {.trials = 2, .moves = 200}, &with);
    for (std::size_t i = 0; i < after.size(); ++i)
      REQUIRE(same_value(parse(ccsd)[i], after[i]));
    REQUIRE(with.cost <= without.cost);
  }

  SECTION("results do not depend on the number of threads") {
    const int threads = num_threads();
    const auto run = [](int n) {
      set_num_threads(n);
      std::vector<std::wstring> written;
      for (const ResultExpr &r : opt::factorize(
               parse(ccsd), factorize_options(), {.trials = 4, .moves = 100}))
        written.push_back(serialize(r.expression()));
      return written;
    };
    const auto one = run(1), four = run(4);
    set_num_threads(threads);
    REQUIRE(one == four);
  }

  SECTION("CCSD is no more expensive than by hand") {
    opt::FactorizationStats stats;
    check(ccsd, &stats);
    const double by_hand =
        opt::detail::factorized_cost(parse(ccsd_by_hand), factorize_options());
    CAPTURE(stats.cost, by_hand, stats.cost_single_term);
    REQUIRE(stats.cost < by_hand);
    REQUIRE(by_hand < stats.cost_single_term);
    // contracting sums with sums, with shares of terms, saves a contraction of
    // the ring terms
    opt::FactorizationStats off;
    (void)opt::factorize(parse(ccsd), factorize_options(), {.recombine = false},
                         &off);
    CHECK(stats.cost < 0.95 * off.cost);
  }

  SECTION("CCSD by Matthews and Stanton is our CCSD") {
    const std::vector<ResultExpr> ours = parse(ccsd),
                                  theirs = inlined_results(ccsd_matthews);
    REQUIRE(theirs.size() == ours.size());
    // our doubles residual is twice theirs
    const std::vector<int> scale{1, 2};
    for (std::size_t i = 0; i < ours.size(); ++i) {
      CAPTURE(i);
      ResultExpr scaled = theirs[i].clone();
      scaled.expression() = ex<Constant>(scale[i]) * scaled.expression();
      CHECK(same_value(ours[i], scaled));
    }
    const double by_them = opt::detail::factorized_cost(parse(ccsd_matthews),
                                                        factorize_options()),
                 by_hand = opt::detail::factorized_cost(parse(ccsd_by_hand),
                                                        factorize_options());
    CAPTURE(by_them, by_hand);
    CHECK(by_them < by_hand);
  }

  SECTION("a computed scalar multiplies within a contraction") {
    const auto cost = [](const std::wstring &input) {
      return opt::detail::factorized_cost(parse({input}), factorize_options());
    };
    const double scalar = cost(L"E = g{i1;a3} t{a3;i1}");
    const double contraction = cost(L"R{a1;a2} = u{a1;a4} v{a4;a2}");
    CHECK(cost(L"R{a1;a2} = ((g{i1;a3} t{a3;i1}) u{a1;a4}) v{a4;a2}") ==
          Catch::Approx(scalar + contraction));
    CHECK(cost(L"R{a1;a2} = (x + y) (u{a1;a4} v{a4;a2})") ==
          Catch::Approx(contraction));
  }

  SECTION("the cost is that of the exported code") {
    for (const std::vector<std::wstring> &inputs :
         {std::vector<std::wstring>{
              L"R{i1;a1} = f{i1;a2} t{a2;a1} + 2 g{i1,a2;a1,a3} t{a3;a2} - "
              L"f{i1;a1}"},
          // a value that is a term of one sum and a factor in another
          {L"R{i1;a1} = g{i1,a2;a1,a3} t{a3;a2} + f{i1;a1}",
           L"S{i1;a1} = (g{i1,a3;a2,a4} t{a4;a3}) t{a2;a1}",
           L"T{i1;a1} = 3 (g{i1,a2;a1,a3} t{a3;a2}) - f{i1;a1}"},
          // a term that is neither contracted nor summed
          {L"R{a1;a2} = h{a1;a2} + t⁺{a1;a2}"},
          {L"R{a1;a2} = t⁺{a1;a3} h{a3;a2}"},
          {L"R{a1;a2} = h{a1;a2} + t⁺{a1;a2}",
           L"S{a1;a2} = k{a1;a2} + t⁺{a1;a2}"},
          {L"R{a1;a2} = t⁺{a1;a3} h{a3;a2}", L"S{a1;a2} = t⁺{a1;a3} k{a3;a2}"},
          // a stored scalar multiplies within a contraction
          {L"R{a1;a2} = ((g{i1;a3} t{a3;i1}) u{a1;a4}) v{a4;a2}",
           L"S{a1;a2} = (g{i1;a3} t{a3;i1}) w{a1;a2}"},
          // variables as factors of tensors and of scalar results
          {L"R{i1;a1} = x (f{i1;a2} t{a2;a1}) + y (f{i1;a2} t{a2;a1}) + "
           L"f{i1;a1}",
           L"S{i1;a1} = x (f{i1;a2} t{a2;a1})"},
          {L"E = 2 x (g{i1,i2;a1,a2} t{a1,a2;i1,i2}) + y (f{i1;a1} t{a1;i1})",
           L"F = y (g{i1,i2;a1,a2} t{a1,a2;i1,i2}) + x (f{i1;a1} t{a1;i1})"},
          // equal sums, and sums with a partial sum in common
          {L"R{i1;a1} = f{i1;a2} t{a2;a1} + g{i1;a2} t{a2;a1}",
           L"S{i1;a1} = f{i1;a2} t{a2;a1} + g{i1;a2} t{a2;a1}"},
          {L"R{i1;a1} = f{i1;a2} t{a2;a1} + g{i1;a2} t{a2;a1} + h{i1;a1}",
           L"S{i1;a1} = f{i1;a2} t{a2;a1} + g{i1;a2} t{a2;a1} + k{i1;a1}"},
          // computed scalars as factors
          {L"R{i1;a1} = (g{i2,i3;a2,a3} t{a2,a3;i2,i3}) f{i1;a1}"},
          {L"E = (g{i1,i2;a1,a2} t{a1,a2;i1,i2}) (g{i3,i4;a3,a4} "
           L"t{a3,a4;i3,i4})",
           L"F = x (g{i1,i2;a1,a2} t{a1,a2;i1,i2})"},
          // a multiple by a computed scalar is computed by every user
          {L"R{a1;a2} = (g{i1;a3} t{a3;i1}) u{a1;a2}",
           L"S{a1;a2} = (g{i1;a3} t{a3;i1}) u{a1;a2}"},
          // variables among themselves are free
          {L"R{a1;a2} = x y t{a1;a2}", L"S{a1;a2} = y x u{a1;a2}"},
          ccsd,
          ccsd_by_hand,
          ccsd_matthews}) {
      CAPTURE(inputs.size());
      const std::vector<ResultExpr> input = parse(inputs);
      CHECK(opt::detail::factorized_cost(input, factorize_options()) ==
            Catch::Approx(exported_cost(input, factorize_options()))
                .epsilon(1e-12));
    }
    const std::vector<ResultExpr> output = opt::factorize(
        parse(ccsd), factorize_options(), {.trials = 2, .moves = 100});
    CHECK(opt::detail::factorized_cost(output, factorize_options()) ==
          Catch::Approx(exported_cost(output, factorize_options()))
              .epsilon(1e-12));
  }
}

namespace {

/// The products that \p expr distributes into, like ones not collected, as
/// ones that cancel have to be valid too
std::vector<ExprPtr> distributed(const ExprPtr &expr) {
  std::vector<ExprPtr> result;
  if (expr->is<Sum>()) {
    for (const ExprPtr &summand : expr->as<Sum>().summands()) {
      const auto own = distributed(summand);
      result.insert(result.end(), own.begin(), own.end());
    }
  } else if (expr->is<Product>()) {
    result.push_back(ex<Constant>(expr->as<Product>().scalar()));
    for (const ExprPtr &factor : expr->as<Product>().factors()) {
      std::vector<ExprPtr> next;
      for (const ExprPtr &a : result)
        for (const ExprPtr &b : distributed(factor))
          next.push_back(a->clone() * b);
      result = std::move(next);
    }
  } else {
    result.push_back(expr->clone());
  }
  return result;
}

}  // namespace

TEST_CASE("recombination keeps every contraction it forms valid",
          "[optimize]") {
  using namespace sequant;
  namespace factorization = opt::detail::factorization;
  // a table of rank 2 whose first choice of two sums of operands both contain
  // A B, with opposite signs; a1 is in a bra slot of A as of B, hence A B is no
  // contraction, unlike the symmetric S with either of them. Another choice
  // does without it
  const ExprPtr input = deserialize(
      L"S1{a1;a2;i1}:N-S-S S3{a1;a2;i2}:N-S-S"
      L" + A{a1;a2;i1}:N-N-S S3{a1;a2;i2}:N-S-S"
      L" + S2{a1;a2;i1}:N-S-S S4{a1;a2;i2}:N-S-S"
      L" + A{a1;a2;i1}:N-N-S S4{a1;a2;i2}:N-S-S"
      L" + S1{a1;a2;i1}:N-S-S B{a1;a2;i2}:N-N-S"
      L" - S2{a1;a2;i1}:N-S-S B{a1;a2;i2}:N-N-S");
  const factorization::Externals externals{Index(L"i_1"), Index(L"i_2")};
  const auto prices = factorization::Prices::of(
      {.idx_to_extent = [](const Index &) -> std::size_t { return 10; }});

  const auto result = factorization::recombined(input, externals, prices, {});
  REQUIRE(result);
  REQUIRE((*result)->is<Sum>());
  CHECK((*result)->as<Sum>().size() == 2);
  CAPTURE(toUtf8(serialize(*result)));
  for (ExprPtr &term : distributed(*result))
    CHECK_NOTHROW(canonicalize(term, CanonicalizeOptions::default_options()));
  CHECK_THAT(*result, EquivalentTo(input));

  // as is every other grouping
  for (std::size_t variant = 1; variant < 20; ++variant) {
    CAPTURE(variant);
    const auto other = factorization::recombined(input, externals, prices, {},
                                                 {}, {.variant = variant});
    if (!other) continue;
    CAPTURE(toUtf8(serialize(*other)));
    for (ExprPtr &term : distributed(*other))
      CHECK_NOTHROW(canonicalize(term, CanonicalizeOptions::default_options()));
    CHECK_THAT(*other, EquivalentTo(input));
  }
}

TEST_CASE("recombination keeps a sum within a product valid", "[optimize]") {
  using namespace sequant;
  namespace factorization = opt::detail::factorization;
  // the indices of G are open within the sum, and a pair of operands that
  // cancels in the sum must still fit G
  auto restore = set_scoped_default_context(
      {.index_basis_registry_shared_ptr = mbpt::make_mr_spaces(),
       .vacuum = Vacuum::SingleProduct,
       .spbasis = SPBasis::Spinor,
       .first_dummy_index_ordinal = 100,
       .canonicalization_options =
           CanonicalizeOptions::default_options().copy_and_set(
               CanonicalizationMethod::Topological),
       .cardinal_tensor_labels = mbpt::cardinal_tensor_labels()});
  const ExprPtr input = deserialize(
      L"G{i2;i1}:N-N-S (S1{i1;;a1}:N-S-S Q2{;i2;a1}:N-N-S"
      L" + S1{i2;;a1}:N-S-S T2{i1;;a1}:N-S-S"
      L" - S1{i1;;a1}:N-S-S T2{i2;;a1}:N-S-S"
      L" + S3{i1;;a1}:N-S-S Q2{;i2;a1}:N-N-S"
      L" - S2{i1;;a1}:N-S-S Q2{;i2;a1}:N-N-S"
      L" - S1{i2;;a1}:N-S-S D1{i1;;a1}:N-N-S)");
  const auto prices = factorization::Prices::of(
      {.idx_to_extent = [](const Index &) -> std::size_t { return 10; }});

  for (std::size_t variant = 0; variant < 20; ++variant) {
    CAPTURE(variant);
    const auto result = factorization::recombined(
        input, {Index(L"i_7")}, prices, {}, {}, {.variant = variant});
    if (!result) continue;
    CAPTURE(toUtf8(serialize(*result)));
    for (ExprPtr &term : distributed(*result))
      CHECK_NOTHROW(canonicalize(term, CanonicalizeOptions::default_options()));
    CHECK_THAT(*result, EquivalentTo(input));
  }
}

TEST_CASE("recombination names a summand by what its table has when it joins",
          "[optimize]") {
  using namespace sequant;
  namespace factorization = opt::detail::factorization;
  // the last summand shares no operand with the table when it is read, and
  // fits it under one of the two names of a1 and a2 only
  const ExprPtr input = deserialize(
      L"S2{a1,a2;;i1}:N-N-N T1{;a2,a1;i2}:N-N-N"
      L" + T0{;a1,a2;i2}:N-N-N S0{a1,a2;;i1}:N-N-N"
      L" + S2{a1,a2;;i1}:N-N-N T0{;a1,a2;i2}:N-N-N"
      L" + S0{a2,a1;;i1}:N-N-N T1{;a1,a2;i2}:N-N-N");
  const factorization::Externals externals{Index(L"i_1"), Index(L"i_2")};
  const auto prices = factorization::Prices::of(
      {.idx_to_extent = [](const Index &) -> std::size_t { return 10; }});

  const auto result = factorization::recombined(input, externals, prices, {});
  REQUIRE(result);
  CAPTURE(toUtf8(serialize(*result)));
  // (S2 + S0) (T1 + T0)
  CHECK((*result)->is<Product>());
  CHECK_THAT(*result, EquivalentTo(input));
}
