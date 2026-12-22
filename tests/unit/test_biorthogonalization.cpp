#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "catch2_sequant.hpp"

#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/utility/expr.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <SeQuant/core/utility/string.hpp>

#include <SeQuant/domain/mbpt/biorthogonalization.hpp>
#include <SeQuant/domain/mbpt/convention.hpp>

#include <string>
#include <utility>
#include <vector>

TEST_CASE("biorthogonalization", "[Biorthogonalization]") {
  using namespace sequant;

  auto ctx = get_default_context();
  ctx.set(mbpt::make_mr_spaces());
  auto resetter = set_scoped_default_context(ctx);

  SECTION("plain ExprPtr") {
    // {input, expected output}
    const std::vector<std::pair<std::wstring, std::wstring>> rows = {
        {L"t{a1;i1}", L"1/2 t{a1;i1}"},
        {L"g{a1,a2;i1,i2}", L"1/6 (2 g{a1,a2;i1,i2} + g{a2,a1;i1,i2})"},
        // cmp. Wang & Knizia (2018), DOI: arXiv:1805.00565, Eq. (31): theirs
        // is normalized by 3!/rank(M) = 6/5 (1/120); this is the unnormalized
        // coefficient
        {L"t{i1,i2,i3;a1,a2,a3}",
         L"1/144 ("
         "-7 t{i_1,i_2,i_3;a_2,a_3,a_1}:N-N-S "
         "- 7 t{i_1,i_2,i_3;a_3,a_1,a_2}:N-N-S "
         "- t{i_1,i_2,i_3;a_2,a_1,a_3}:N-N-S "
         "- t{i_1,i_2,i_3;a_3,a_2,a_1}:N-N-S "
         "- t{i_1,i_2,i_3;a_1,a_3,a_2}:N-N-S "
         "+ 17t{i_1,i_2,i_3;a_1,a_2,a_3}:N-N-S)"},
    };

    for (const auto& [input, expected] : rows) {
      CAPTURE(toUtf8(input));

      ExprPtr input_expr = deserialize(input);

      auto externals = external_indices(input_expr);

      ExprPtr actual = mbpt::biorthogonal_transform(input_expr, externals);

      REQUIRE_THAT(actual, EquivalentTo(expected));
    }
  }

  SECTION("ResultExpr") {
    using Equations = std::vector<std::pair<std::wstring, std::wstring>>;
    // each row: {input, expected output} for all equations of one system
    const std::vector<Equations> rows = {
        {{L"R{a1;i1} = t{a1;i1}", L"R{a1;i1} = 1/2 t{a1;i1}"}},
        {{L"R{i1,i2;a1,a2} = g{a1,a2;i1,i2}",
          L"R{a1,a2;i1,i2} = 1/6 ( 2 g{a1,a2;i1,i2} + g{a2,a1;i1,i2} )"}},
        {{L"R{i1,u1;a1,a2} = g{i1,u1;a1,a2}",
          L"R{i1,u1;a1,a2} = 1/6 ( 2 g{i1,u1;a1,a2} + g{i1,u1;a2,a1} )"}},
        {{L"R{i1,i2;a1,u1} = g{i1,i2;a1,u1}",
          L"R{i1,i2;a1,u1} = 1/6 ( 2 g{i1,i2;a1,u1} + g{i2,i1;a1,u1} )"}},
        {{L"R{a1,a2;u1,i1} = 4 g{a1,a2;u2,i1} GAM0{u2;u1} "
          "- 2 g{a2,a1;u2,i1} GAM0{u2;u1}",
          L"R{a1,a2;u1,i1} = g{a1,a2;u2,i1} GAM0{u2;u1}"}},
        {{L"R{i1,u1;a1,u2} = X{i1,u1;a1,u2}",
          L"R{i1,u1;a1,u2} = 1/3 X{i1,u1;a1,u2} + 1/6 Y{u1,i1;a1,u2}"},
         {L"R{u1,i1;a1,u2} = Y{u1,i1;a1,u2}",
          L"R{u1,i1;a1,u2} = 1/3 Y{u1,i1;a1,u2} + 1/6 X{i1,u1;a1,u2}"}},
    };

    for (const Equations& row : rows) {
      std::string description;
      container::svector<ResultExpr> expressions;
      container::svector<ResultExpr> expected;
      for (const auto& [input, output] : row) {
        description += toUtf8(input) + "; ";
        expressions.push_back(deserialize<ResultExpr>(input));
        expected.push_back(deserialize<ResultExpr>(output));
      }
      CAPTURE(description);

      mbpt::biorthogonal_transform(expressions);

      REQUIRE(expected.size() == expressions.size());

      for (std::size_t k = 0; k < expected.size(); ++k) {
        CAPTURE(k);
        REQUIRE_THAT(expected.at(k), EquivalentTo(expressions.at(k)));
      }
    }
  }

  SECTION("hardcoded tables match the computed pseudoinverse") {
    using Catch::Matchers::WithinAbs;
    constexpr double tolerance = 1e-12;

    for (std::size_t n = 1; n <= 5; ++n) {
      CAPTURE(n);

      const auto hardcoded = mbpt::detail::hardcoded_biorthogonalizer_coeffs(n);
      const auto computed = mbpt::detail::compute_biorthogonalizer_coeffs(n);
      REQUIRE(hardcoded.size() == computed.size());
      for (std::size_t i = 0; i < hardcoded.size(); ++i) {
        CAPTURE(i);
        REQUIRE_THAT(hardcoded[i].convert_to<double>(),
                     WithinAbs(computed[i], tolerance));
      }

      const auto hardcoded_nns =
          mbpt::detail::hardcoded_singlet_nns_projector<double>(n);
      REQUIRE(hardcoded_nns.has_value());
      // asserts that the computed projector is idempotent
      const auto computed_nns = mbpt::detail::compute_nns_p_coeffs(n);
      REQUIRE(hardcoded_nns->size() == computed_nns.size());
      for (std::size_t i = 0; i < computed_nns.size(); ++i) {
        CAPTURE(i);
        REQUIRE_THAT((*hardcoded_nns)[i],
                     WithinAbs(computed_nns[i], tolerance));
      }
    }
  }

  SECTION("triplet") {
    SECTION("triplet NNS projector") {
      using Catch::Matchers::WithinAbs;
      constexpr double tolerance = 1e-12;

      for (std::size_t n = 2; n <= 3; ++n) {
        CAPTURE(n);
        const auto hardcoded_nns =
            mbpt::detail::hardcoded_triplet_nns_projector<double>(n);
        REQUIRE(hardcoded_nns.has_value());
        const auto computed_nns = mbpt::detail::compute_triplet_nns_p_coeffs(n);
        REQUIRE(hardcoded_nns->size() == computed_nns.size());
        for (std::size_t i = 0; i < computed_nns.size(); ++i) {
          CAPTURE(i);
          REQUIRE_THAT((*hardcoded_nns)[i],
                       WithinAbs(computed_nns[i], tolerance));
        }
      }

      // hardcoded does not have rank 4, so it falls back to the computed one
      const auto& weights4 =
          mbpt::detail::triplet_nns_projection_weights<double>(4);
      REQUIRE(weights4 == mbpt::detail::compute_triplet_nns_p_coeffs(4));
      REQUIRE_THROWS_AS(mbpt::detail::triplet_nns_projection_weights<double>(5),
                        Exception);
    }

    SECTION("triplet sparse biorthogonalizer coefficients") {
      // non-zero coefficients; the rest of the (n!)^2 row must be zero
      const std::vector<std::vector<std::pair<std::size_t, rational>>>
          nonzeros = {{{0, rational{1, 2}}},
                      {{0, rational{-1, 16}}, {3, rational{3, 16}}},
                      {{14, rational{-1, 160}},
                       {21, rational{-1, 160}},
                       {34, rational{1, 80}},
                       {35, rational{3, 80}}}};
      const std::vector<std::size_t> row_sizes = {1, 4, 36};
      for (std::size_t n = 1; n <= 3; ++n) {
        std::vector<rational> expected(row_sizes[n - 1], rational{0});
        for (const auto& [i, c] : nonzeros[n - 1]) expected[i] = c;
        REQUIRE(mbpt::detail::compute_triplet_sparse_biorthogonalizer_coeffs(
                    n) == expected);
      }
    }

    SECTION("triplet combined residual") {
      // {input, expected output}
      const std::vector<std::pair<std::wstring, std::wstring>> rows = {
          {L"f{a_2;a_1} R{i_1;a_2} - f{i_1;i_2} R{i_2;a_1}",
           L"1/2 (f{a_2;a_1} R{i_1;a_2} - f{i_1;i_2} R{i_2;a_1})"},
          {L"R{i_1,i_2;a_3,a_4}:N-N-N g{a_3,a_4;i_3,a_2} t{i_3;a_1}",
           L"3/16 R{i_1,i_2;a_3,a_4}:N-N-N g{a_3,a_4;i_3,a_2} t{i_3;a_1} "
           L"- 1/16 R{i_2,i_1;a_3,a_4}:N-N-N g{a_3,a_4;i_3,a_1} t{i_3;a_2}"},
          // a bare tensor is weighted like a Product
          {L"R{i_1,i_2;a_1,a_2}:N-N-N",
           L"3/16 R{i_1,i_2;a_1,a_2}:N-N-N - 1/16 R{i_2,i_1;a_2,a_1}:N-N-N"},
      };

      for (const auto& [input, expected] : rows) {
        CAPTURE(toUtf8(input));

        ExprPtr input_expr = deserialize(input);

        auto externals = external_indices(input_expr);

        ExprPtr actual = mbpt::triplet_combined_residual(input_expr, externals);

        REQUIRE_THAT(actual, EquivalentTo(expected));
      }
    }
  }
  SECTION("error") {
    const std::vector<std::vector<std::wstring>> inputs = {
        {L"R{i1,u1;a1,u2} = X{i1,u1;a1,u2}"},
    };

    for (const std::vector<std::wstring>& current_inputs : inputs) {
      std::string description;
      container::svector<ResultExpr> expressions;

      for (const std::wstring& str : current_inputs) {
        description += toUtf8(str) + "; ";
        expressions.push_back(deserialize<ResultExpr>(str));
      }
      CAPTURE(description);

      REQUIRE_THROWS_WITH(
          mbpt::biorthogonal_transform(expressions),
          Catch::Matchers::ContainsSubstring("Missing explicit expression"));
    }
  }
}
