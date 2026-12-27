#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/optimize/global/detail.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/macros.hpp>

#include <cstdint>
#include <random>

namespace sequant::opt {

namespace {

void validate(const OptimizeOptions& opts) {
  const GlobalOptimizationOptions& options = *opts.global;
  if (!properties(opts.objective_function).additive) {
    throw Exception(
        "optimize: global optimization requires an additive objective function "
        "(the chosen one is not)");
  }
  if (opts.term_batch_axes || opts.pinned || opts.recording) {
    throw Exception(
        "optimize: global optimization does not support term_batch_axes, "
        "pinned or recording");
  }
  if (options.method.valueless_by_exception())
    throw Exception("optimize: unknown global optimization method");
  const auto* genetic = std::get_if<Genetic>(&options.method);
  if (genetic) {
    const auto percent = [](double x) { return x >= 0 && x <= 100; };
    const auto& initial = genetic->initial_states;
    if (!(genetic->population >= 2 && genetic->generations >= 1 &&
          genetic->reproduction >= 1 && genetic->tournament >= 1 &&
          genetic->beam_width >= 1 && percent(genetic->mutation) &&
          percent(genetic->min_mutation) && percent(genetic->exchange) &&
          percent(genetic->block_mutation) && percent(genetic->local_search) &&
          (!genetic->time_limit || *genetic->time_limit > 0) &&
          (initial.sequential || initial.coordinate_descent ||
           initial.progressive_freeze))) {
      throw Exception("optimize: invalid parameters of the genetic method");
    }
  }
  if (options.acceptance.valueless_by_exception())
    throw Exception("optimize: unknown acceptance criterion");
  const auto* annealing = std::get_if<Annealing>(&options.acceptance);
  if (annealing && !(annealing->temperature > 0 && annealing->cooling > 0 &&
                     annealing->cooling <= 1)) {
    throw Exception(
        "optimize: temperature must be positive and cooling in (0, 1]");
  }
}

std::uint64_t random_seed() {
  std::random_device device;
  return (static_cast<std::uint64_t>(device()) << 32) | device();
}

}  // namespace

}  // namespace sequant::opt

namespace sequant::opt::detail::global {

GlobalOptimizationReport optimize_jointly(
    std::vector<ExprPtr>& roots, const OptimizeOptions& opts,
    const std::vector<IndexSet>& externals,
    const std::vector<ExprPtr>& symmetrizers) {
  SEQUANT_ENFORCE(externals.size() == roots.size());
  SEQUANT_ASSERT(opts.global && opts.idx_to_extent);
  validate(opts);
  const GlobalOptimizationOptions& options = *opts.global;
  GlobalOptimizationReport report;

  Structure s;
  const std::vector<std::size_t> root_nodes =
      collect_structure(s, roots, externals, opts, symmetrizers);
  report.n_terms = s.terms.size();
  for (const Term& t : s.terms)
    if (t.flat) ++report.n_refactored;
  if (options.fuse || options.rewrite_sum) price_sum_factors(s, opts);

  // Stage 1
  SearchState state(s, opts, options.share_subexpressions, report);
  state.report_single_term();
  state.optimize_sequentially();
  report.cost_standalone = state.total().convert_to<sequant::intmax_t>();
  state.find_shared_nets();
  state.report_split_nets();

  // Stage 2: re-optimize each term against what all others compute. A switch
  // can shift cost onto other terms, so the total is not monotone; the best
  // state seen at the end of a sweep (stage 1 included) is what is returned.
  state.save_as_best();
  std::optional<std::uint64_t> method_seed;
  if (const auto* genetic = std::get_if<Genetic>(&options.method))
    method_seed = genetic->seed ? *genetic->seed : random_seed();
  report.seed = method_seed.value_or(0);
  if (const auto* annealing = std::get_if<Annealing>(&options.acceptance)) {
    const std::uint64_t seed = annealing->seed ? *annealing->seed
                               : method_seed   ? *method_seed
                                               : random_seed();
    state.acceptor().seed(seed);
    if (!method_seed) report.seed = seed;
  }
  cost_t cost = 0;
  if (const auto* genetic = std::get_if<Genetic>(&options.method)) {
    // runs the optimizers that provide its initial states itself
    std::mt19937_64 rng(report.seed);
    cost = genetic_search(state, *genetic, rng);
  } else {
    if (const auto* freeze = std::get_if<ProgressiveFreeze>(&options.method))
      progressive_freeze(state, *freeze);
    else
      coordinate_descent(state, std::get<CoordinateDescent>(options.method));
    state.restore_best();
    cost = state.best_total();
  }
  report.cost_global = cost.convert_to<sequant::intmax_t>();

  for (std::size_t a = 0; a < s.alternatives.size(); ++a)
    if (state.selected(a)) ++report.n_fused_groups;

  // Write back
  for (std::size_t r = 0; r < roots.size(); ++r)
    roots[r] = rebuild(s, root_nodes[r], s.root_externals[r]);

  return report;
}

}  // namespace sequant::opt::detail::global
