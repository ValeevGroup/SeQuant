#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "canonicalize_step.hpp"
#include "dependency_step.hpp"
#include "optimization_step.hpp"
#include "read_input_step.hpp"
#include "simplify_step.hpp"
#include "to_export_tree_step.hpp"
#include "validate_step.hpp"

#include "test_extint.hpp"

#include <SeQuant/core/utility/exception.hpp>

#include <nlohmann/json.hpp>

#include <algorithm>
#include <cstddef>
#include <vector>

using namespace sequant;
using namespace sequant::util::extint;
using json = nlohmann::json;

TEST_CASE("canonicalize step", "[extint]") {
  ExecutionContext ctx;
  ctx.set_data("in", 0,
               ProcessingData{
                   test_support::expr_data({L"R1{a1;i1} = + f{a1;i1}:A-H-S"})});

  SECTION("produces an ExpressionData output") {
    CanonicalizeStep step;
    REQUIRE(step.run("canon", ctx, {"in.0"}) == 1);
    REQUIRE(ctx.has_data("canon.0"));
    auto out = ctx.get_data("canon.0");
    REQUIRE(out.size() == 1);
    REQUIRE_NOTHROW(convert_data<ExpressionData>(out.front().data.get()));
  }

  SECTION("propagates named input aliases onto the output") {
    ctx.add_data_alias("in.0", "in.energy");
    CanonicalizeStep step;
    REQUIRE(step.run("canon", ctx, {"in.0"}) == 1);
    REQUIRE(ctx.has_data("canon.0"));
    REQUIRE(ctx.has_data("canon.energy"));
  }

  SECTION("unchanged input is aliased if it is needed later") {
    ctx.set_needed_later_predicate([](std::string_view) { return true; });
    CanonicalizeStep step;
    REQUIRE(step.run("canon", ctx, {"in.0"}) == 1);
    REQUIRE(ctx.ids_are_equivalent("canon.0", "in.0"));
    REQUIRE_NOTHROW(ctx.get_data("in.0"));
  }

  SECTION("input is consumed if it is not needed later") {
    ctx.set_needed_later_predicate([](std::string_view) { return false; });
    CanonicalizeStep step;
    REQUIRE(step.run("canon", ctx, {"in.0"}) == 1);
    REQUIRE_FALSE(ctx.ids_are_equivalent("canon.0", "in.0"));
    REQUIRE_THROWS_AS(ctx.get_data("in.0"), Exception);
    REQUIRE_NOTHROW(ctx.get_data("canon.0"));
  }

  SECTION("rejects options") {
    CanonicalizeStep step;
    REQUIRE_THROWS_AS(step.set_options(json::object()), Exception);
  }

  SECTION("rejects ExportTree input") {
    ctx.set_data("tree", 0,
                 ProcessingData{test_support::tree_data(
                     {L"X{a1;i1} = + f{a1;i1}:A-H-S"})});
    CanonicalizeStep step;
    REQUIRE_THROWS_AS(step.run("canon", ctx, {"tree.0"}), Exception);
  }
}

TEST_CASE("validate step", "[extint]") {
  SECTION("valid expression passes") {
    ExecutionContext ctx;
    ctx.set_data("in", 0,
                 ProcessingData{test_support::expr_data(
                     {L"R1{a1;i1} = + f{a1;i1}:A-H-S"})});
    ValidateStep step;
    REQUIRE(step.run("v", ctx, {"in.0"}) == 0);
  }

  SECTION("inconsistent external indices are rejected") {
    ExecutionContext ctx;
    ctx.set_data("in", 0,
                 ProcessingData{test_support::expr_data(
                     {L"R1{a1;i1} = + f{a1;i1}:A-H-S - f{a1;a2}:A-H-S"})});
    ValidateStep step;
    REQUIRE_THROWS_AS(step.run("v", ctx, {"in.0"}), Exception);
  }
}

TEST_CASE("to_export_tree step", "[extint]") {
  ExecutionContext ctx;
  ctx.set_data("in", 0,
               ProcessingData{test_support::expr_data(
                   {L"R1{a1;i1} = + f{a1;i1}:A-H-S",
                    L"R2{a1;i1} = + f{i2;a2}:A-H-S T2{a1,a2;i1,i2}:A-H-S"})});

  ToExportTreeStep step;
  REQUIRE(step.run("tree", ctx, {"in.0"}) == 1);

  auto out = ctx.get_data("tree.0");
  REQUIRE(out.size() == 1);
  const ExportTreeData &data =
      convert_data<ExportTreeData>(out.front().data.get());
  REQUIRE(data.entries.size() == 2);
}

TEST_CASE("to_export_tree step input handling", "[extint]") {
  // The second expression carries a symmetrizer, which the step pops
  const std::initializer_list<std::wstring_view> definitions = {
      L"R1{a1;i1} = + f{a1;i1}:A-H-S",
      L"R2{a1;i1} = + Ŝ{i1;a1}:N-N-S f{a1;i1}:A-H-S"};

  ExecutionContext ctx;
  ctx.set_data("in", 0, ProcessingData{test_support::expr_data(definitions)});
  const ExpressionData expected = test_support::expr_data(definitions);

  ToExportTreeStep step;

  SECTION("input is left intact if it is needed later") {
    ctx.set_needed_later_predicate([](std::string_view) { return true; });
    REQUIRE(step.run("tree", ctx, {"in.0"}) == 1);
    REQUIRE(
        convert_data<ExpressionData>(ctx.get_data("in.0").front().data.get())
            .expressions == expected.expressions);
  }

  SECTION("input is consumed if it is not needed later") {
    ctx.set_needed_later_predicate([](std::string_view) { return false; });
    REQUIRE(step.run("tree", ctx, {"in.0"}) == 1);
    REQUIRE_THROWS_AS(ctx.get_data("in.0"), Exception);
  }

  SECTION("both variants yield the same trees") {
    ExecutionContext other;
    other.set_data("in", 0,
                   ProcessingData{test_support::expr_data(definitions)});
    other.set_needed_later_predicate([](std::string_view) { return false; });
    ctx.set_needed_later_predicate([](std::string_view) { return true; });

    REQUIRE(step.run("tree", ctx, {"in.0"}) == 1);
    ToExportTreeStep other_step;
    REQUIRE(other_step.run("tree", other, {"in.0"}) == 1);

    const auto &lhs =
        convert_data<ExportTreeData>(ctx.get_data("tree.0").front().data.get());
    const auto &rhs = convert_data<ExportTreeData>(
        other.get_data("tree.0").front().data.get());
    REQUIRE(lhs.entries.size() == rhs.entries.size());
    for (std::size_t i = 0; i < lhs.entries.size(); ++i) {
      REQUIRE(lhs.entries[i].tree->expr() == rhs.entries[i].tree->expr());
      REQUIRE(lhs.entries[i].symm_contribution_target ==
              rhs.entries[i].symm_contribution_target);
    }
  }
}

TEST_CASE("dependencies step", "[extint]") {
  SECTION("option validation") {
    DependencyStep step;
    REQUIRE_THROWS_AS(step.set_options(json::array()), Exception);
    REQUIRE_THROWS_WITH(step.set_options(json::object()),
                        Catch::Matchers::ContainsSubstring("at least one"));
    REQUIRE_THROWS_AS(step.set_options(json{{"unknown", true}}), Exception);
  }

  SECTION("autodetect records producer->consumer dependencies") {
    // Entry 0 produces X; entry 1 (R) consumes X as a leaf -> 1 depends on 0.
    ExecutionContext ctx;
    ctx.set_data("in", 0,
                 ProcessingData{test_support::tree_data(
                     {L"X{a1;i1} = + f{i2;a2}:A-H-S T2{a1,a2;i1,i2}:A-H-S",
                      L"R{a1;i1} = + X{a2;i1}:A-H-S f{a1;a2}:A-H-S"})});

    DependencyStep step;
    step.set_options(json{{"autodetect", true}});
    step.run("deps", ctx, {"in.0"});

    const ExportTreeData &data =
        convert_data<ExportTreeData>(ctx.get_data("in.0").front().data.get());
    REQUIRE(data.entries.size() == 2);

    const std::size_t producer_id = data.entries[0].tree->id();
    REQUIRE(data.entries[0].dependencies.empty());
    REQUIRE(std::ranges::find(data.entries[1].dependencies, producer_id) !=
            data.entries[1].dependencies.end());
  }
}

TEST_CASE("optimize step: factorize", "[extint]") {
  OptimizationStep step;
  step.set_options(
      json{{"factorize", {{"trials", 2u}, {"rounds", 1u}, {"report", false}}}});

  ExecutionContext ctx;
  ctx.set_data("in", 0,
               ProcessingData{test_support::expr_data(
                   {L"R{i1;i2} = A{i1;a1} B{a1;i2} + A{i1;a1} C{a1;i2} "
                    L"+ A{i1;a1} D{a1;i2} + A{i1;a1} E{a1;i2}"})});
  step.run("opt", ctx, {"in.0"});

  const ExpressionData &data =
      convert_data<ExpressionData>(ctx.get_data("opt.0").front().data.get());
  REQUIRE(data.expressions.size() == 1);
  REQUIRE(data.expressions[0].expression()->is<Product>());

  REQUIRE_THROWS_AS(
      step.set_options(json{{"factorize", true}, {"global", true}}), Exception);
  REQUIRE_THROWS_AS(
      OptimizationStep{}.set_options(json{{"factorize", {{"trials", -1}}}}),
      Exception);
  REQUIRE_THROWS_AS(
      OptimizationStep{}.set_options(json{{"factorize", {{"other", 1}}}}),
      Exception);
}

TEST_CASE("optimize step: options of the block moves", "[extint]") {
  const auto set = [](const json &block_moves) {
    OptimizationStep step;
    step.set_options(json{
        {"objective", "DenseFLOPs"},
        {"global",
         {{"method",
           {{"name", "coordinate_descent"}, {"block_moves", block_moves}}}}}});
  };

  REQUIRE_NOTHROW(set(true));
  REQUIRE_NOTHROW(set(false));
  REQUIRE_NOTHROW(set(json{{"subnetworks", "already_computed"}}));
  REQUIRE_NOTHROW(set(json{{"subnetworks", "all_shared"}}));
  REQUIRE_THROWS_AS(set(json{{"subnetworks", "all"}}), Exception);
  REQUIRE_THROWS_AS(set(json{{"nets", "all_shared"}}), Exception);
  REQUIRE_THROWS_AS(set("all_shared"), Exception);
}

TEST_CASE("optimize step: acceptance option of the global optimization",
          "[extint]") {
  const auto set = [](const json &acceptance) {
    OptimizationStep step;
    step.set_options(json{{"objective", "DenseFLOPs"},
                          {"global", {{"acceptance", acceptance}}}});
  };

  REQUIRE_NOTHROW(set("strict"));
  REQUIRE_NOTHROW(set("annealing"));
  REQUIRE_NOTHROW(set(json{{"name", "annealing"},
                           {"temperature", 5},
                           {"cooling", 0.5},
                           {"sweeps", 3u},
                           {"seed", 0u}}));
  REQUIRE_THROWS_AS(set("greedy"), Exception);
  REQUIRE_THROWS_AS(set(json{{"name", "strict"}, {"seed", 1}}), Exception);
  REQUIRE_THROWS_AS(set(json{{"name", "annealing"}, {"temperature", 0}}),
                    Exception);
  REQUIRE_THROWS_AS(set(json{{"name", "annealing"}, {"sweeps", -1}}),
                    Exception);
  REQUIRE_THROWS_AS(set(json{{"name", "annealing"}, {"heat", 1}}), Exception);
}
