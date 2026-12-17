#include <catch2/catch_test_macros.hpp>

#include "catch2_sequant.hpp"

#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/permuted_factoring.hpp>

#include <algorithm>

using namespace sequant;

namespace {

ExprPtr parse(std::wstring_view str) { return deserialize(str); }

bool equal_after_expansion(const ExprPtr &lhs, const ExprPtr &rhs) {
  ExprPtr diff =
      ex<Sum>(ExprPtrList{lhs->clone(), ex<Product>(Constant::scalar_type{-1},
                                                    ExprPtrList{rhs->clone()},
                                                    Product::Flatten::No)});
  expand(diff);
  simplify(diff);
  return (diff->is<Constant>() && diff->as<Constant>().value() == 0) ||
         (diff->is<Sum>() && diff->as<Sum>().size() == 0);
}

std::size_t count_sum_factors(const Product &prod) {
  return std::ranges::count_if(prod.factors(),
                               [](const ExprPtr &f) { return f->is<Sum>(); });
}

}  // namespace

TEST_CASE("permuted_factoring", "[expressions][permuted_factoring]") {
  const ExprPtr pair = parse(
      L"4 g{i2,i1;a2,a1}:N-S-S * T1{a2;i2}:N-N-N"
      L" - 2 g{i1,i2;a2,a1}:N-S-S * T1{a2;i2}:N-N-N");

  SECTION("terms that differ by an index permutation of one tensor") {
    PermutedFactoringStats stats;
    ExprPtr factored = factor_permuted_terms(pair, &stats);

    REQUIRE(stats.groups == 1);
    REQUIRE(stats.terms_merged == 2);
    REQUIRE(stats.max_group_size == 2);

    // a single product of the amplitude with the sum of the permuted integrals
    REQUIRE(factored->is<Sum>());
    REQUIRE(factored->as<Sum>().size() == 1);
    const Product &prod = factored->as<Sum>().summand(0)->as<Product>();
    REQUIRE(prod.factors().size() == 2);
    REQUIRE(count_sum_factors(prod) == 1);
    REQUIRE(equal_after_expansion(pair, factored));
  }

  SECTION("other terms are kept") {
    ExprPtr expr = ex<Sum>(ExprPtrList{pair->as<Sum>().summand(0),
                                       pair->as<Sum>().summand(1),
                                       parse(L"f{a1;i1}:N-S-S")});
    PermutedFactoringStats stats;
    ExprPtr factored = factor_permuted_terms(expr, &stats);
    REQUIRE(stats.terms_merged == 2);
    REQUIRE(factored->as<Sum>().size() == 2);
    REQUIRE(equal_after_expansion(expr, factored));
  }

  SECTION("nothing to factor") {
    ExprPtr expr = parse(
        L"f{i2;a2}:N-S-S * T2{a1,a2;i1,i2}:N-N-N"
        L" + f{a1;i1}:N-S-S * Z{;}:N-N-N");
    PermutedFactoringStats stats;
    stats.groups = 42;
    REQUIRE(factor_permuted_terms(expr, &stats) == expr);
    REQUIRE(stats.groups == 0);
    // not a sum
    REQUIRE(factor_permuted_terms(pair->as<Sum>().summand(0)) ==
            pair->as<Sum>().summand(0));
  }

  SECTION("rejected groups are left untouched") {
    int asked = 0;
    ExprPtr result = factor_permuted_terms(pair, nullptr, [&](const ExprPtr &) {
      ++asked;
      return false;
    });
    REQUIRE(asked == 1);
    REQUIRE(result == pair);
  }
}
