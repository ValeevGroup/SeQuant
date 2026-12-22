#include "inputs.hpp"

#include <benchmark/benchmark.h>

#include <SeQuant/core/export/export.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/optimize/common_subexpression_elimination.hpp>
#include <SeQuant/core/optimize/optimize.hpp>

#include <algorithm>
#include <vector>

using namespace sequant;

// Contraction-order optimization of biorthogonal spin-free CC residuals
static void optimize_cc_result(benchmark::State &state,
                               ObjectiveFunction objective) {
  const ResultExpr &input =
      bench::biorthogonal_cc_result(state.range(0), state.range(1));

  for (auto _ : state) {
    ResultExpr result = input.clone();
    optimize(result, {.objective_function = objective});

    benchmark::DoNotOptimize(result);
  }
}

BENCHMARK_CAPTURE(optimize_cc_result, flops, ObjectiveFunction::DenseFLOPs)
    ->Apply(bench::cc_residual_args);
BENCHMARK_CAPTURE(optimize_cc_result, time_space,
                  ObjectiveFunction::DenseTimeSpace)
    ->Apply(bench::cc_residual_args);

// Common subexpression elimination across all residuals of a CC model
static void cse_cc_residuals(benchmark::State &state) {
  const std::size_t cc_rank = state.range(0);

  std::vector<ResultExpr> optimized;
  for (std::size_t p = 1; p <= cc_rank; ++p) {
    optimized.push_back(
        optimize(bench::biorthogonal_cc_result(cc_rank, p).clone()));
  }
  std::vector<ExportNode<>> trees;
  for (const ResultExpr &result : optimized) {
    trees.push_back(to_export_tree(result));
  }

  const auto to_tree = [](const auto &expr) { return to_export_tree(expr); };
  opt::CSEOptions<ExportNode<>> options;
  options.filter_predicate = opt::min_usage_filter<ExportNode<>>(2);

  for (auto _ : state) {
    std::vector<ExportNode<>> expressions = trees;
    auto positions =
        opt::eliminate_common_subexpressions(expressions, to_tree, options);

    benchmark::DoNotOptimize(positions);
    benchmark::DoNotOptimize(expressions);
  }
}

BENCHMARK(cse_cc_residuals)->DenseRange(2, bench::max_cc_rank);

// Optimizing the summands of all residuals of a CC model together
static void global_optimize_cc_residuals(benchmark::State &state,
                                         opt::GlobalMethod method) {
  const std::size_t cc_rank = state.range(0);

  std::vector<ResultExpr> residuals;
  for (std::size_t p = 1; p <= cc_rank; ++p) {
    residuals.push_back(bench::biorthogonal_cc_result(cc_rank, p));
  }

  const OptimizeOptions options{
      .objective_function = ObjectiveFunction::DenseTimeSpace,
      .reorder = ReorderSum::NoReorder,
      .global = opt::GlobalOptimizationOptions{.method = method}};

  opt::GlobalOptimizationReport report;
  for (auto _ : state) {
    // the input is left alone by the global optimization
    OptimizeResults optimized = optimize_result(residuals, options);
    report = optimized.global.value();

    benchmark::DoNotOptimize(optimized.results);
  }
  state.counters["cost_standalone"] =
      report.cost_standalone.convert_to<double>();
  state.counters["cost_global"] = report.cost_global.convert_to<double>();
}

BENCHMARK_CAPTURE(global_optimize_cc_residuals, coordinate_descent,
                  opt::GlobalMethod{opt::CoordinateDescent{}})
    ->DenseRange(2, std::min<int>(3, bench::max_cc_rank));
BENCHMARK_CAPTURE(global_optimize_cc_residuals, progressive_freeze,
                  opt::GlobalMethod{opt::ProgressiveFreeze{}})
    ->DenseRange(2, std::min<int>(3, bench::max_cc_rank));
BENCHMARK_CAPTURE(global_optimize_cc_residuals, genetic,
                  opt::GlobalMethod{opt::Genetic{.seed = 1}})
    ->DenseRange(2, std::min<int>(3, bench::max_cc_rank));
