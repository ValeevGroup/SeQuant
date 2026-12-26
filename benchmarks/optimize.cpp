#include "inputs.hpp"

#include <benchmark/benchmark.h>

#include <SeQuant/core/context.hpp>
#include <SeQuant/core/eval/eval_expr.hpp>
#include <SeQuant/core/export/export.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index_basis_registry.hpp>
#include <SeQuant/core/io/serialization/serialization.hpp>
#include <SeQuant/core/optimize/common_subexpression_elimination.hpp>
#include <SeQuant/core/optimize/factorize.hpp>
#include <SeQuant/core/optimize/fusion.hpp>
#include <SeQuant/core/optimize/optimize.hpp>
#include <SeQuant/core/utility/expr.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <SeQuant/domain/mbpt/convention.hpp>
#include <SeQuant/domain/mbpt/rules/df.hpp>
#include <SeQuant/domain/mbpt/rules/thc.hpp>

#include <algorithm>
#include <map>
#include <memory>
#include <random>
#include <string>
#include <vector>

using namespace sequant;

namespace {

/// Extents of a molecular calculation: the default registry gives every space
/// the same one, which makes the costs of most contraction orders tie
/// @note Kept trivial as the optimizer calls it in its inner loop
std::size_t extent(const Index &index) {
  switch (index.space().base_key().front()) {
    case L'i':
      return 20;
    case L'Κ':
    case L'L':
      return 600;
    default:
      return 200;
  }
}

/// Makes the auxiliary spaces of the factorizations known while in scope
auto with_factorization_spaces() {
  auto registry = std::make_shared<IndexBasisRegistry>(
      *get_default_context().index_basis_registry());
  mbpt::add_df_spaces(registry);
  mbpt::add_thc_spaces(registry);
  return set_scoped_default_context(
      get_default_context_snapshot().set(registry));
}

/// @returns a copy of the CC residual without its symmetrizer, which is split
/// off before optimizing in practice: it only has external indices, hence
/// makes every term a disconnected network
ResultExpr unsymmetrized_cc_result(std::size_t cc_rank,
                                   std::size_t projection) {
  ResultExpr result =
      bench::biorthogonal_cc_result(cc_rank, projection).clone();
  pop_symmetrizer(result);
  return result;
}

enum class Factorization { None, DF, THC };

/// @returns @p expr with its integrals factorized
ExprPtr factorize(const ExprPtr &expr, Factorization factorization) {
  if (factorization == Factorization::None) return expr->clone();
  const auto registry = get_default_context().index_basis_registry();
  return factorization == Factorization::DF
             ? mbpt::density_fit(expr->clone(), registry->retrieve_space(L"Κ"),
                                 L"g", L"B")
             : mbpt::tensor_hypercontract(expr->clone(),
                                          registry->retrieve_space(L"L"), L"g",
                                          L"X", L"Y");
}

ResultExpr make_term(const std::string &text, Factorization factorization) {
  ResultExpr term = io::serialization::from_string<ResultExpr>(
      text, {.def_perm_symm = Symmetry::Nonsymm,
             .def_braket_symm = BraKetSymmetry::Nonsymm,
             .def_col_symm = ColumnSymmetry::Nonsymm});
  term.expression() = factorize(term.expression(), factorization);
  return term;
}

/// @returns a matrix chain of @p n matrices with alternating index spaces
std::string chain(std::size_t n) {
  const auto index = [](std::size_t k) {
    return (k % 2 == 0 ? "a_" : "i_") + std::to_string(k + 1);
  };
  std::string term = "R{" + index(0) + ";" + index(n) + "} =";
  for (std::size_t k = 0; k < n; ++k) {
    term += " T" + std::to_string(k + 1) + "{" + index(k) + ";" + index(k + 1) +
            "}";
  }
  return term;
}

struct Term {
  std::string name;
  std::string text;
  Factorization factorization = Factorization::None;
};

/// Single terms of increasing size, far beyond those of CC residuals
std::vector<Term> large_terms() {
  std::vector<Term> terms;
  for (std::size_t n : {4, 6, 8, 10, 12}) {
    terms.push_back({"chain/" + std::to_string(n), chain(n)});
  }

  // Eqs. (38) and (39) of Pfeifer, Haegeman and Verstraete, Phys. Rev. E 90,
  // 033315 (2014)
  terms.push_back(
      {"mera/7",
       "R{a1,a2;a3,a4} = W1{a1;a5,a6,a8} W2{a2;a12,a15,a16} U{a8,a12;a9,a13} "
       "H{a6,a9;a7,a10} V{a10,a13;a11,a14} X1{a5,a7,a11;a3} "
       "X2{a14,a15,a16;a4}"});
  terms.push_back({"mera/11",
                   "R{a21,a22,a23;a18,a19,a20} = W1{a21;a1,a5} W2{a22;a9,a13} "
                   "W3{a23;a16,a17} U1{a5,a9;a4,a8} U2{a13,a16;a12,a15} "
                   "H{a4,a8,a12;a3,a7,a11} V1{a3,a7;a2,a6} V2{a11,a15;a10,a14} "
                   "X1{a1,a2;a18} X2{a6,a10;a19} X3{a14,a17;a20}"});

  const std::string g = "g{i_1,i_2;a_1,a_2}";
  const std::string t1s = " t{a_1;i_3} t{a_2;i_4} t{a_3;i_1} t{a_4;i_2}";
  const std::string g2 = g + " g{i_3,i_4;a_3,a_4}";
  terms.push_back({"df/4",
                   "R{i_3,i_4;i_1,i_2} = " + g + " t{a_1;i_3} t{a_2;i_4}",
                   Factorization::DF});
  terms.push_back(
      {"df/6", "R{a_3,a_4;i_3,i_4} = " + g + t1s, Factorization::DF});
  terms.push_back({"df/8",
                   "R{a_5,a_6;i_5,i_6} = " + g2 +
                       " t{a_1,a_5;i_1,i_5} t{a_3,a_6;i_3,i_6} t{a_2;i_4} "
                       "t{a_4;i_2}",
                   Factorization::DF});
  terms.push_back({"df/10",
                   "R{a_7,a_8;i_7,i_8} = " + g2 +
                       " g{i_5,i_6;a_5,a_6} t{a_1,a_3;i_3,i_1} "
                       "t{a_2,a_5;i_5,i_4} t{a_4,a_7;i_6,i_7} "
                       "t{a_6,a_8;i_2,i_8}",
                   Factorization::DF});
  terms.push_back({"df/12",
                   "R{i_9,a_8;i_8,a_9} = " + g2 +
                       " g{i_5,i_6;a_5,a_6} g{i_7,i_8;a_7,a_8} "
                       "t{a_1,a_3;i_1,i_3} t{a_2,a_5;i_2,i_5} "
                       "t{a_4,a_7;i_4,i_7} t{a_6,a_9;i_6,i_9}",
                   Factorization::DF});
  terms.push_back({"thc/6", "R{i_3,i_4;i_1,i_2} = " + g + " t{a_1,a_2;i_3,i_4}",
                   Factorization::THC});
  terms.push_back(
      {"thc/9", "R{a_3,a_4;i_3,i_4} = " + g + t1s, Factorization::THC});
  terms.push_back(
      {"thc/12",
       "R{i_2,i_4;i_5,i_6} = " + g2 + " t{a_1,a_3;i_1,i_3} t{a_2,a_4;i_5,i_6}",
       Factorization::THC});
  return terms;
}

/// The variants of the single-term optimization that are compared
struct Variant {
  const char *name;
  ObjectiveFunction objective = ObjectiveFunction::DenseFLOPs;
  bool connected = true;
  bool subnet_cse = false;
};

constexpr Variant variants[] = {
    {.name = "connected"},
    {.name = "all", .connected = false},
    {.name = "time_space", .objective = ObjectiveFunction::DenseTimeSpace},
    {.name = "cse", .subnet_cse = true}};

OptimizeOptions make_options(const Variant &variant) {
  return {.objective_function = variant.objective,
          .reorder = ReorderSum::NoReorder,
          .CSE = {.subnet = variant.subnet_cse},
          .idx_to_extent = extent,
          .prune_outer_products = variant.connected};
}

/// @returns the number of multiply-adds that evaluating @p node takes
double contraction_cost(const FullBinaryNode<EvalExpr> &node) {
  if (node.leaf()) return 0;
  double cost = 0;
  if (node->op_type() == EvalOp::Product) {
    IndexSet indices;
    for (const auto *n : {&node, &node.left(), &node.right()}) {
      indices.insert((*n)->canon_indices().begin(),
                     (*n)->canon_indices().end());
    }
    cost = 1;
    for (const Index &index : indices) cost *= extent(index);
  }
  return cost + contraction_cost(node.left()) + contraction_cost(node.right());
}

void optimize_input(benchmark::State &state, const ResultExpr &input,
                    const OptimizeOptions &options) {
  ResultExpr result = input.clone();
  for (auto _ : state) {
    result = input.clone();
    optimize(result, options);

    benchmark::DoNotOptimize(result);
  }
  state.counters["contraction_cost"] = contraction_cost(binarize(result));
}

void optimize_term(benchmark::State &state, const Term &term,
                   const Variant &variant) {
  const auto context_resetter = with_factorization_spaces();
  optimize_input(state, make_term(term.text, term.factorization),
                 make_options(variant));
}

/// Contraction-order optimization of CCSD residuals with factorized integrals
void optimize_factorized(benchmark::State &state, Factorization factorization,
                         const Variant &variant) {
  const auto context_resetter = with_factorization_spaces();
  ResultExpr input = unsymmetrized_cc_result(2, state.range(0));
  input.expression() = factorize(input.expression(), factorization);
  optimize_input(state, input, make_options(variant));
}

const bool registered = [] {
  for (const Variant &variant : variants) {
    for (const Term &term : large_terms()) {
      benchmark::RegisterBenchmark(
          "optimize_term/" + term.name + "/" + variant.name,
          [term, variant](benchmark::State &state) {
            optimize_term(state, term, variant);
          });
    }
    for (const auto &[name, factorization] :
         {std::pair{"df", Factorization::DF},
          std::pair{"thc", Factorization::THC}}) {
      benchmark::RegisterBenchmark(
          std::string("optimize_factorized/") + name + "/" + variant.name,
          [factorization, variant](benchmark::State &state) {
            optimize_factorized(state, factorization, variant);
          })
          ->DenseRange(1, 2);
    }
  }
  return true;
}();

}  // namespace

// Contraction-order optimization of biorthogonal spin-free CC residuals,
// including the reordering of the summands
static void optimize_cc_result(benchmark::State &state,
                               ObjectiveFunction objective, bool connected) {
  const ResultExpr input =
      unsymmetrized_cc_result(state.range(0), state.range(1));

  for (auto _ : state) {
    ResultExpr result = input.clone();
    optimize(result, {.objective_function = objective,
                      .idx_to_extent = extent,
                      .prune_outer_products = connected});

    benchmark::DoNotOptimize(result);
  }
}

BENCHMARK_CAPTURE(optimize_cc_result, flops, ObjectiveFunction::DenseFLOPs,
                  true)
    ->Apply(bench::cc_residual_args);
BENCHMARK_CAPTURE(optimize_cc_result, flops_all, ObjectiveFunction::DenseFLOPs,
                  false)
    ->Apply(bench::cc_residual_args);
BENCHMARK_CAPTURE(optimize_cc_result, time_space,
                  ObjectiveFunction::DenseTimeSpace, true)
    ->Apply(bench::cc_residual_args);

// Contraction-order optimization of multireference residuals, whose core,
// active and virtual spaces differ widely in size
static void optimize_nevpt2(benchmark::State &state) {
  const bench::Nevpt2 inputs;
  const std::size_t i = state.range(0);
  state.SetLabel(inputs.name(i));
  ExprPtr input = inputs.residual(i)->clone();
  pop_symmetrizer(input);
  const auto groups = get_unique_indices(input);
  const Tensor head(L"R", bra(groups.bra), ket(groups.ket), aux(groups.aux));

  for (auto _ : state) {
    ResultExpr result(head, input->clone());
    optimize(result);

    benchmark::DoNotOptimize(result);
  }
}

BENCHMARK(optimize_nevpt2)->DenseRange(0, bench::Nevpt2::size() - 1);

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
static void global_optimize(benchmark::State &state,
                            const std::vector<ResultExpr> &residuals,
                            opt::GlobalMethod method, bool fuse = false) {
  const OptimizeOptions options{
      .objective_function = ObjectiveFunction::DenseTimeSpace,
      .reorder = ReorderSum::NoReorder,
      .idx_to_extent = extent,
      .global = opt::GlobalOptimizationOptions{.method = method, .fuse = fuse}};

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
  state.counters["fused"] = static_cast<double>(report.n_fused_groups);
  state.counters["moves"] = static_cast<double>(report.n_fusion_moves);
}

static std::vector<ResultExpr> cc_residuals(std::size_t cc_rank) {
  std::vector<ResultExpr> residuals;
  for (std::size_t p = 1; p <= cc_rank; ++p) {
    residuals.push_back(unsymmetrized_cc_result(cc_rank, p));
  }
  return residuals;
}

static void global_optimize_cc_residuals(benchmark::State &state,
                                         opt::GlobalMethod method) {
  global_optimize(state, cc_residuals(state.range(0)), method);
}

static void global_optimize_df_cc_residuals(benchmark::State &state,
                                            opt::GlobalMethod method) {
  const auto context_resetter = with_factorization_spaces();
  std::vector<ResultExpr> residuals = cc_residuals(state.range(0));
  for (ResultExpr &residual : residuals) {
    residual.expression() = factorize(residual.expression(), Factorization::DF);
  }
  global_optimize(state, residuals, method);
}

static void global_fuse_cc_residuals(benchmark::State &state,
                                     opt::GlobalMethod method) {
  global_optimize(state, cc_residuals(state.range(0)), method, true);
}

BENCHMARK_CAPTURE(global_fuse_cc_residuals, coordinate_descent,
                  opt::GlobalMethod{opt::CoordinateDescent{}})
    ->DenseRange(2, std::min<int>(4, bench::max_cc_rank))
    ->Unit(benchmark::kMillisecond);
BENCHMARK_CAPTURE(global_fuse_cc_residuals, progressive_freeze,
                  opt::GlobalMethod{opt::ProgressiveFreeze{}})
    ->DenseRange(2, std::min<int>(4, bench::max_cc_rank))
    ->Unit(benchmark::kMillisecond);
BENCHMARK_CAPTURE(global_fuse_cc_residuals, genetic,
                  opt::GlobalMethod{opt::Genetic{.seed = 1}})
    ->DenseRange(2, std::min<int>(3, bench::max_cc_rank))
    ->Unit(benchmark::kMillisecond);

BENCHMARK_CAPTURE(global_optimize_cc_residuals, coordinate_descent,
                  opt::GlobalMethod{opt::CoordinateDescent{}})
    ->DenseRange(2, std::min<int>(3, bench::max_cc_rank));
BENCHMARK_CAPTURE(global_optimize_cc_residuals, progressive_freeze,
                  opt::GlobalMethod{opt::ProgressiveFreeze{}})
    ->DenseRange(2, std::min<int>(3, bench::max_cc_rank));
BENCHMARK_CAPTURE(global_optimize_cc_residuals, genetic,
                  opt::GlobalMethod{opt::Genetic{.seed = 1}})
    ->DenseRange(2, std::min<int>(3, bench::max_cc_rank));
BENCHMARK_CAPTURE(global_optimize_df_cc_residuals, progressive_freeze,
                  opt::GlobalMethod{opt::ProgressiveFreeze{}})
    ->Arg(2);

/// the residuals of a CC model, symmetrizers included, with their integrals
/// factorized. Requires with_factorization_spaces().
static std::vector<ResultExpr> symmetrized_cc_residuals(
    std::size_t cc_rank, Factorization factorization) {
  std::vector<ResultExpr> residuals;
  for (std::size_t p = 1; p <= cc_rank; ++p) {
    ResultExpr residual = bench::biorthogonal_cc_result(cc_rank, p).clone();
    const std::optional<ExprPtr> symmetrizer = pop_symmetrizer(residual);
    residual.expression() = factorize(residual.expression(), factorization);
    push_symmetrizer(residual, symmetrizer);
    residuals.push_back(std::move(residual));
  }
  return residuals;
}

// extents of a molecular calculation, at which costs are comparable to those of
// hand-written formulations
static OptimizeOptions molecular_options() {
  return {.objective_function = ObjectiveFunction::DenseTimeSpace,
          .idx_to_extent = [](const Index &index) -> std::size_t {
            switch (index.space().base_key().front()) {
              case L'i':
                return 80;
              case L'Κ':
                return 2000;
              default:
                return 600;
            }
          }};
}

// opt::factorize on all residuals of a CC model
static void factorize_cc_residuals(benchmark::State &state,
                                   Factorization factorization) {
  const auto context_resetter = with_factorization_spaces();
  const std::vector<ResultExpr> residuals =
      symmetrized_cc_residuals(state.range(0), factorization);
  const OptimizeOptions options = molecular_options();

  opt::FactorizationStats stats;
  for (auto _ : state) {
    benchmark::DoNotOptimize(opt::factorize(residuals, options, {}, &stats));
  }
  state.counters["cost_single_term"] = stats.cost_single_term;
  state.counters["cost"] = stats.cost;
}

/// How a baseline optimizes: by the global optimization if it names a method,
/// else by opt::factorize
struct Baseline {
  std::string name;
  std::optional<opt::GlobalMethod> method;
  /// see GlobalOptimizationOptions::fuse and FactorizationOptions::recombine
  bool fuse = false;
};

// What the optimizers reach on the same residuals, priced by the same function,
// as a reference for changes to them. Recorded with plain integrals / density
// fitting (methods of the global optimization agree to 0.2%):
//                                  CCSD           CCSDT          CCSDTQ
//   global, CSE only           3.10 / 2.42 P   142 / 98.7 E   8.44 / 5.62 Y
//   global with fusion         2.00 / 1.73 P  73.9 / 68.9 E   4.10 / 3.62 Y
//   factorize, no recombination 1.562 / 1.601 P 56.8 / 56.8 E 3.53 / 3.28 Y
//   factorize                  1.453 / 1.597 P 51.5 / 51.5 E 3.02 / 3.03 Y
// Matthews and Stanton's CCSD costs 1.425 P, see the test of factorize().
static void baseline_cc_residuals(benchmark::State &state,
                                  Factorization factorization,
                                  const Baseline &baseline) {
  const auto context_resetter = with_factorization_spaces();
  std::vector<ResultExpr> residuals =
      symmetrized_cc_residuals(state.range(0), factorization);
  OptimizeOptions options = molecular_options();
  if (baseline.method) {
    // the global optimization does not know symmetrizers
    for (ResultExpr &residual : residuals) pop_symmetrizer(residual);
    options.reorder = ReorderSum::NoReorder;
    options.global = opt::GlobalOptimizationOptions{.method = *baseline.method,
                                                    .fuse = baseline.fuse};
  }

  std::vector<ResultExpr> results;
  for (auto _ : state) {
    results = baseline.method ? optimize_result(residuals, options).results
                              : opt::factorize(residuals, options,
                                               {.recombine = baseline.fuse});
  }
  state.counters["cost"] = opt::detail::factorized_cost(results, options);
}

static const bool baselines_registered = [] {
  const std::pair<const char *, opt::GlobalMethod> methods[] = {
      {"coordinate_descent", opt::CoordinateDescent{}},
      {"progressive_freeze", opt::ProgressiveFreeze{}},
      {"genetic", opt::Genetic{.seed = 1}}};
  std::vector<Baseline> baselines{{"factorize_without_recombination", {}},
                                  {"factorize", {}, true}};
  for (const auto &[name, method] : methods) {
    baselines.push_back({std::string("global_cse_") + name, method});
    baselines.push_back({std::string("global_fuse_") + name, method, true});
  }
  for (const auto &[label, factorization] :
       {std::pair{"plain", Factorization::None},
        std::pair{"df", Factorization::DF}})
    for (const Baseline &baseline : baselines)
      benchmark::RegisterBenchmark(
          ("baseline_cc_residuals/" + std::string(label) + "/" + baseline.name)
              .c_str(),
          baseline_cc_residuals, factorization, baseline)
          ->DenseRange(2, std::min<int>(4, bench::max_cc_rank))
          ->Unit(benchmark::kMillisecond)
          ->Iterations(1);
  return true;
}();

BENCHMARK_CAPTURE(factorize_cc_residuals, plain, Factorization::None)
    ->DenseRange(2, std::min<int>(3, bench::max_cc_rank))
    ->Unit(benchmark::kMillisecond)
    ->Iterations(1);
BENCHMARK_CAPTURE(factorize_cc_residuals, df, Factorization::DF)
    ->DenseRange(2, std::min<int>(3, bench::max_cc_rank))
    ->Unit(benchmark::kMillisecond)
    ->Iterations(1);

namespace {

/// @returns @p n_terms contractions of random pairs of factors. There are few
/// enough factors that most of them occur in several terms, such that the
/// fusion graph is one large connected component.
ExprPtr fusible_sum(std::size_t n_terms) {
  std::mt19937 rng(2026);
  std::uniform_int_distribution<std::size_t> factor(0, n_terms / 8);
  auto sum = std::make_shared<Sum>();
  for (std::size_t t = 0; t < n_terms; ++t) {
    const Index a1(L"a_1"), a2(L"a_2");
    auto left = ex<Tensor>(L"g" + std::to_wstring(factor(rng)),
                           bra{Index(L"i_1"), Index(L"i_2")}, ket{a1, a2},
                           Symmetry::Antisymm);
    auto right =
        ex<Tensor>(L"t" + std::to_wstring(factor(rng)), bra{a1, a2},
                   ket{Index(L"i_3"), Index(L"i_4")}, Symmetry::Antisymm);
    sum->append(ex<Product>(ExprPtrList{left, right}));
  }
  return sum;
}

}  // namespace

// how the global optimization scales with the number of terms: chains of random
// factors, few enough that many terms share a contraction
static void global_optimize_random_terms(benchmark::State &state) {
  const std::size_t n_terms = state.range(0);
  std::mt19937 rng(2026);
  std::uniform_int_distribution<std::size_t> factor(0, n_terms / 64);
  const auto tensor = [&](const wchar_t *name, const Index &bra_index,
                          const Index &ket_index) {
    return ex<Tensor>(name + std::to_wstring(factor(rng)), bra{bra_index},
                      ket{ket_index});
  };
  const Index i1(L"i_1"), i2(L"i_2"), a1(L"a_1"), a2(L"a_2"), a3(L"a_3");
  auto sum = std::make_shared<Sum>();
  for (std::size_t t = 0; t < n_terms; ++t)
    sum->append(
        ex<Product>(ExprPtrList{tensor(L"g", i1, a1), tensor(L"t", a1, a2),
                                tensor(L"u", a2, a3), tensor(L"v", a3, i2)}));
  const std::vector<ResultExpr> results{
      ResultExpr(Tensor(L"R", bra{i1}, ket{i2}), ExprPtr(sum))};
  global_optimize(state, results, opt::CoordinateDescent{});
}

BENCHMARK(global_optimize_random_terms)
    ->ArgName("terms")
    ->RangeMultiplier(4)
    ->Range(1000, 64000)
    ->Unit(benchmark::kMillisecond)
    ->Iterations(1);

static void fuse_random_sum(benchmark::State &state) {
  const ExprPtr expr = fusible_sum(state.range(0));
  opt::FusionStats stats;
  const auto lookahead = static_cast<std::size_t>(state.range(1));
  for (auto _ : state) {
    benchmark::DoNotOptimize(opt::fuse(
        expr, {.idx_to_extent = extent, .lookahead = lookahead}, &stats));
  }
  state.counters["groups"] = static_cast<double>(stats.groups);
  state.counters["terms_fused"] = static_cast<double>(stats.terms_fused);
  state.counters["cost_ratio"] = stats.cost_after / stats.cost_before;
}

BENCHMARK(fuse_random_sum)
    ->ArgNames({"terms", "lookahead"})
    ->ArgsProduct({{1000, 10000, 100000}, {0, 1, 2}})
    ->Unit(benchmark::kMillisecond)
    ->Iterations(1);
