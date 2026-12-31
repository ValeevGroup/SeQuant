// The ORDERED executor SKELETON (see ordered_schedule.hpp's own doc comments
// for the OrderedSchedule IR). For a forest with NO batchable index (so
// build_ordered_schedule realizes ordered.root as a flat, topologically
// sorted sequence of BuildSteps -- no nested child ScopeBlock, since no axis
// type is ever realized), evaluate_ordered_schedule must reproduce the SAME
// numeric result the existing per-tree forest descent (sequant::evaluate(
// Nodes const&, ...)) produces.
//
// The equivalence check
// needs REAL numeric arithmetic (not just shape/size modeling under the
// zero-data DryRun backend), so this uses a minimal
// ScalarEvalExpr subclass (Constant/Variable leaves, Sum/Product internal
// nodes, no tensor backend) -- defined here (no
// shared test header exists between the two .cpp files) rather than
// factored out, per that file's own precedent for the DryRun witness
// fixtures.

#include "catch2_sequant.hpp"
#include "csv_test_utils.hpp"

#include <SeQuant/core/batch_policy.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/eval/backends/dryrun/cost_model_object.hpp>
#include <SeQuant/core/eval/backends/dryrun/eval_expr.hpp>
#include <SeQuant/core/eval/backends/dryrun/meter.hpp>
#include <SeQuant/core/eval/backends/dryrun/result.hpp>
#include <SeQuant/core/eval/backends/dryrun/size_regime.hpp>

#include <SeQuant/core/eval/cache_manager.hpp>
#include <SeQuant/core/eval/cell_table_builder.hpp>
#include <SeQuant/core/eval/dag_scope.hpp>
#include <SeQuant/core/eval/eval.hpp>
#include <SeQuant/core/eval/eval_expr.hpp>
#include <SeQuant/core/eval/legality.hpp>
#include <SeQuant/core/eval/node_batch_annotation.hpp>
#include <SeQuant/core/eval/op_counts.hpp>
#include <SeQuant/core/eval/ordered_executor.hpp>
#include <SeQuant/core/eval/ordered_schedule.hpp>
#include <SeQuant/core/eval/peak_monitor.hpp>
#include <SeQuant/core/eval/peak_profile.hpp>
#include <SeQuant/core/eval/result.hpp>
#include <SeQuant/core/eval/schedule_dag_record.hpp>
#include <SeQuant/core/eval/schedule_document.hpp>
#include <SeQuant/core/eval/slicing_signature.hpp>
#include <SeQuant/core/eval/value_node_map.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/expressions/result_expr.hpp>
#include <SeQuant/core/expressions/tensor.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/logger.hpp>
#include <SeQuant/core/optimize/optimize.hpp>
#include <SeQuant/core/optimize/options.hpp>
#include <SeQuant/core/optimize/schedule_pin.hpp>
#include <SeQuant/core/runtime.hpp>
#include <SeQuant/core/space.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/domain/mbpt/convention.hpp>
#include <SeQuant/domain/mbpt/space_qns.hpp>
#include <SeQuant/domain/mbpt/spin.hpp>
#include "csv_size_fixtures.hpp"
#include "tensor_power_fixtures.hpp"

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <ctime>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <variant>
#include <vector>

namespace {

using sequant::Constant;
using sequant::EvalExpr;
using sequant::EvalNode;
using sequant::ExprPtr;
using sequant::Index;
using sequant::ResultPtr;
using sequant::ResultScalar;
using sequant::Variable;
using sequant::eval::analyze_legality;
using sequant::eval::build_ordered_schedule;
using sequant::eval::compute_dag_boulevard;
using sequant::eval::evaluate_ordered_schedule;
using sequant::eval::OrderedSchedule;
using sequant::eval::RichSchedule;
using sequant::eval::dryrun::CostModel;
using sequant::eval::dryrun::SizeRegime;

///
/// \brief A minimal EvalExpr subclass whose only job is to satisfy \c
/// meta::can_evaluate (i.e. carry an annot() method) so a plain scalar
/// arithmetic forest (Constant/Variable leaves, Sum/Product internal nodes,
/// no tensor indices at all) can be run through \c evaluate_impl /
/// \c evaluate_ordered_schedule without pulling in a tensor backend.
/// A minimal scalar-only EvalExpr for the equivalence harness.
///
class ScalarEvalExpr final : public EvalExpr {
 public:
  using annot_t = int;

  template <typename... Args, typename = std::enable_if_t<
                                  std::is_constructible_v<EvalExpr, Args...>>>
  explicit ScalarEvalExpr(Args&&... args)
      : EvalExpr{std::forward<Args>(args)...} {}

  [[nodiscard]] annot_t annot() const noexcept { return 0; }
};

using ScalarNode = EvalNode<ScalarEvalExpr>;

static_assert(sequant::meta::eval_node<ScalarNode>);
static_assert(sequant::meta::can_evaluate<ScalarNode>);

///
/// \brief Leaf evaluator for the scalar forest: a Constant leaf yields its
/// own numeric value; a Variable leaf yields the value bound to its label in
/// \c values (every Variable used by the test forest must be bound).
/// The scalar-only leaf evaluator for the equivalence harness.
///
struct ScalarLeafEvaluator {
  std::map<std::wstring, double> values;

  [[nodiscard]] ResultPtr operator()(ScalarNode const& leaf) const {
    SEQUANT_ASSERT(leaf.leaf());
    ExprPtr const& xpr = leaf->expr();
    if (xpr->is<Constant>())
      return sequant::eval_result<ResultScalar<double>>(
          xpr->as<Constant>().value<double>());
    SEQUANT_ASSERT(xpr->is<Variable>());
    auto const it = values.find(std::wstring(xpr->as<Variable>().label()));
    SEQUANT_ASSERT(it != values.end() && "unbound scalar leaf in test forest");
    return sequant::eval_result<ResultScalar<double>>(it->second);
  }
};

// One scalar equation deserialized+binarized into a ScalarNode tree.
ScalarNode scalar_tree(std::wstring_view spec) {
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  return sequant::binarize<ScalarEvalExpr>(
      sequant::deserialize<ExprPtr>(std::wstring(spec)));
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
}

}  // namespace

TEST_CASE("ordered-vs-forest-unbatched", "[ordered-executor]") {
  // A two-root forest, a
  // nontrivial Sum-of-Products over named scalar Variables sharing a common
  // subexpression pattern (2*a*b appears in both roots' construction path
  // via 'a' and 'b'), exercising both EvalOp::Sum and EvalOp::Product inside
  // evaluate_impl plus the cross-root accumulation the combine step
  // reproduces.
  std::vector<ScalarNode> forest{scalar_tree(L"2 * a * b - c"),
                                 scalar_tree(L"a * a + 3 * b - 2 * c")};

  ScalarLeafEvaluator const yield{{{L"a", 2.0}, {L"b", -3.5}, {L"c", 7.25}}};

  // NO batchable index: build_ordered_schedule must realize a single root
  // block of plain BuildSteps (no child ScopeBlock) -- the shape the
  // skeleton handles. Default-constructed BatchPolicy declines every index in
  // both roles (is_batchable_contracted_index / is_batchable_external_index
  // both default to "false"), so this is the natural no-batching policy, not a
  // hand-suppressed one.
  sequant::BatchPolicy const policy;

  SizeRegime const regime;
  CostModel const cm{regime};
  auto const block_of = [](Index const&) -> std::size_t { return 1; };
  RichSchedule const rich = compute_dag_boulevard(forest, cm, block_of);
  auto const legality = analyze_legality(rich, forest, policy);
  OrderedSchedule const ordered =
      build_ordered_schedule(rich, legality, policy, {});

  // The precondition this test exists to exercise: a flat BuildStep sequence,
  // no nested loop block.
  for (auto const& step : ordered.root.steps)
    REQUIRE(std::holds_alternative<sequant::eval::BuildStep>(step.value));
  REQUIRE(!ordered.root.steps.empty());
  REQUIRE(ordered.num_values == rich.cells.size());

  // Reference: existing per-tree forest descent, own (fresh) cache.
  auto ref_cache = sequant::CacheManager<ScalarNode>::empty();
  ResultPtr const reference = sequant::evaluate(forest, yield, ref_cache);
  double const expected = reference->as<ResultScalar<double>>().value();

  // evaluate_ordered_schedule, its own (fresh) cache -- must match exactly.
  auto ordered_cache = sequant::CacheManager<ScalarNode>::empty();
  std::function<std::size_t(Index const&)> const target =
      [](Index const&) -> std::size_t { return 1; };
  ResultPtr const got = evaluate_ordered_schedule(forest, ordered, rich,
                                                  ScalarEvalExpr::annot_t{},
                                                  yield, ordered_cache, target);
  double const got_val = got->as<ResultScalar<double>>().value();

  // evaluate_ordered_schedule builds and validates a cell table first.
  CHECK(sequant::eval::detail::ordered_last_cell_table_size() > 0);

  // Hand-computed cross-check that the reference itself is right:
  //   p1 = 2*a*b - c = 2*2*(-3.5) - 7.25 = -14 - 7.25 = -21.25
  //   p2 = a*a + 3*b - 2*c = 4 + 3*(-3.5) - 2*7.25 = 4 - 10.5 - 14.5 = -21
  //   total = p1 + p2 = -42.25
  double const hand = -42.25;

  CHECK(expected == Catch::Approx(hand));
  CHECK(got_val == Catch::Approx(expected));
}

// The same equivalence, but reached through the BatchPolicy-gated dispatch
// entry (sequant::evaluate(Nodes const&, BatchPolicy const&, ...),
// ordered_executor.hpp) with policy.scheduler == BatchScheduler::ordered -- the
// actual caller-facing seam, rather than calling
// evaluate_ordered_schedule directly as the test above does.
TEST_CASE("ordered-dispatch-matches-forest", "[ordered-executor]") {
  std::vector<ScalarNode> forest{scalar_tree(L"2 * a * b - c"),
                                 scalar_tree(L"a * a + 3 * b - 2 * c")};
  ScalarLeafEvaluator const yield{{{L"a", 2.0}, {L"b", -3.5}, {L"c", 7.25}}};

  auto ref_cache = sequant::CacheManager<ScalarNode>::empty();
  ResultPtr const reference = sequant::evaluate(forest, yield, ref_cache);
  double const expected = reference->as<ResultScalar<double>>().value();

  sequant::BatchPolicy policy;
  policy.scheduler = sequant::BatchScheduler::ordered;

  auto cache = sequant::CacheManager<ScalarNode>::empty();
  ResultPtr const got = sequant::evaluate(
      forest, policy, ScalarEvalExpr::annot_t{}, yield, cache);
  double const got_val = got->as<ResultScalar<double>>().value();

  CHECK(got_val == Catch::Approx(expected));
  CHECK(got_val == Catch::Approx(-42.25));
}

// Flag-off byte-identical guard: with policy.scheduler left at its default
// (BatchScheduler::forest_descent), the BatchPolicy-gated dispatch entry must
// take the forest-descent arm (an unconditional forward to
// sequant::evaluate(Nodes const&, layout, leaf_evaluator, cache)) -- i.e.
// the ordered branch must not disturb it when the scheduler is not set to
// ordered.
TEST_CASE("scheduler-default-forest", "[ordered-executor]") {
  std::vector<ScalarNode> forest{scalar_tree(L"2 * a * b - c"),
                                 scalar_tree(L"a * a + 3 * b - 2 * c")};
  ScalarLeafEvaluator const yield{{{L"a", 2.0}, {L"b", -3.5}, {L"c", 7.25}}};

  sequant::BatchPolicy const policy;  // scheduler defaults to forest_descent
  CHECK(policy.scheduler == sequant::BatchScheduler::forest_descent);

  auto cache = sequant::CacheManager<ScalarNode>::empty();
  ResultPtr const got = sequant::evaluate(
      forest, policy, ScalarEvalExpr::annot_t{}, yield, cache);
  CHECK(got->as<ResultScalar<double>>().value() == Catch::Approx(-42.25));
}

// ===========================================================================
// The acceptance payoff. On the real water-20 CSV-CCSD doubles
// residual (DF/aux-only Κ batching), both executors -- forest descent and
// the ORDERED executor -- must model the SAME final result
// shape (this is a zero-data DryRun forest, so
// "numerical equivalence" here is result-shape/extent equivalence, NOT
// floating-point arithmetic; the real-FP equivalence of the ordered executor
// is already proven at small scale by the [ordered-executor] scalar tests
// above and the [eval][ordered-executor] real-TA tests). AND the Κ-free
// home={} composite (I(i,i;a,a)-shaped: a Reduction that sums Κ away at its
// own node yet is homed at the ROOT scope -- placed by build_ordered_schedule
// as a plain root-level BuildStep, never inside the {Κ} child block) must
// build EXACTLY ONCE under the ordered executor and under forest descent
// (CSE) -- eliminating the per-block rebuild of a root-homed composite that
// the whole ordered-scope effort exists to remove.
//
// A multi-second DryRun optimize+binarize of ~40
// residual terms. The fixture construction below is
// replicated (with an `orderedexec_` prefix) from
// test_ordered_schedule.cpp's water-20 fixture rather than shared via a header:
// the sibling test files already duplicate it deliberately under distinct
// prefixes to avoid a CMake UNITY_BUILD anonymous-namespace collision (see
// test_ordered_schedule.cpp's own note at its water-20 section), and a shared
// header consumed by only this new file would not reduce the existing two-file
// duplication without a risky behavior-changing refactor of both. The
// executor-DRIVE logic itself is NOT duplicated -- it lives in
// ordered_executor.hpp; only the forest/rich/policy construction is.
// ===========================================================================

namespace {

[[maybe_unused]] std::string orderedexec_witness_slurp(
    std::string const& path) {
  std::ifstream in(path);
  std::stringstream ss;
  ss << in.rdbuf();
  return ss.str();
}

// The water-20 / C60 problem sizes, their provenance and the occupancy
// adjustment live in csv_size_fixtures.hpp (a named namespace, so sharing it
// across files is unity-build safe); these aliases keep this file's names.
using OrderedExecWater20ProblemSize = sequant::tests::csv_sizes::CsvProblemSize;
[[maybe_unused]] inline constexpr auto const& kOrderedExecWater20_pVDZF12 =
    sequant::tests::csv_sizes::kWater20_pVDZF12;
[[maybe_unused]] inline constexpr auto const& kOrderedExecC60_pVDZF12 =
    sequant::tests::csv_sizes::kC60_pVDZF12;

[[maybe_unused]] sequant::eval::dryrun::SizeRegime
orderedexec_witness_df_regime(OrderedExecWater20ProblemSize const& p) {
  return sequant::tests::csv_sizes::df_size_regime(p);
}

// Peak budget for the w20 STRUCTURE tests below (cell kinds, escapes,
// produce-if-absent rebinding, scatter-destination sizing). Their budgets were
// chosen against the dense-occupancy regime (every ordered pair nonnull). The
// occupancy-adjusted moments shrink a one-cluster value by p and a two-cluster
// value by p^2, so the same absolute budget opens different loops and the cell
// kind a test probes may not arise. Each test therefore scales its dense
// budget by p^n, with n the smallest power that restores its probed schedule
// shape (the shape is not monotone in the budget, so n is per test).
// [[maybe_unused]]: every caller is a long test, compiled out under
// SEQUANT_SKIP_LONG_TESTS (the Debug CI configuration).
[[maybe_unused]] double orderedexec_structure_budget(
    double dense_budget, OrderedExecWater20ProblemSize const& p,
    int occupancy_power) {
  return dense_budget *
         std::pow(p.pno_occupancy, static_cast<double>(occupancy_power));
}

[[maybe_unused]] sequant::ExprPtr orderedexec_witness_flatten_product(
    sequant::ExprPtr const& e) {
  if (!e->is<sequant::Product>()) return e;
  auto const& p = e->as<sequant::Product>();
  return sequant::ex<sequant::Product>(p.scalar(), p.factors(),
                                       sequant::Product::Flatten::Yes);
}

// Total builds (summed over slices) of one specific node in a build tally
// (CacheManager::recompute_tally()) -- identical helper to the one every
// build-once witness in test_eval_dryrun.cpp defines locally.
template <typename Tally>
std::size_t orderedexec_builds_of(
    Tally const& tally, sequant::eval::dryrun::EvalNodeDryRun const& n) {
  auto it = tally.find(n);
  if (it == tally.end()) return 0;
  std::size_t b = 0;
  for (auto const& [sig, bc] : it->second.slices) b += bc.count;
  return b;
}

///
/// \brief A \c CellTableInputs::operands_of callback: the direct operand
/// value ids of a value WITH REPETITION, one per leg of its production tree.
///
/// \details Read off the canonical forest node's two children and resolved
/// back to value ids through their value keys (\c value_key_of). The dependency
/// graph
/// (\c ordered_schedule_dep_graph, and \c OrderedSchedule::operand_vids
/// copied from it) de-duplicates its operand lists, so a value contracted
/// with itself would otherwise contribute ONE read where the runtime performs
/// two home accesses.
/// \note Captures \p rich and \p vmap by reference: both must outlive the
/// returned callable. \p vmap holds non-owning pointers into the forest it was
/// built from (\c sequant::eval::ValueNodeMap), so that forest -- a local of
/// the test case, declared before both the map and this callable -- must
/// outlive the callable too.
///
template <typename NodeT>
std::function<sequant::container::svector<std::size_t>(std::size_t)>
orderedexec_per_leg_operands(sequant::eval::RichSchedule const& rich,
                             sequant::eval::ValueNodeMap<NodeT> const& vmap) {
  // Keyed by VALUE id (value_key_of): a child node resolves to the value it
  // is an occurrence of, not to the first value sharing its node hash.
  auto vid_of_key =
      std::make_shared<std::unordered_map<std::size_t, std::size_t>>();
  for (auto const& vc : rich.cells)
    vid_of_key->emplace(sequant::eval::value_key_of(vc), vc.value_id);
  return [&rich, &vmap, vid_of_key](
             std::size_t vid) -> sequant::container::svector<std::size_t> {
    sequant::container::svector<std::size_t> out;
    auto const it = vmap.find(sequant::eval::value_key_of(rich.cells[vid]));
    if (it == vmap.end() || it->second->leaf()) return out;
    auto const add = [&](NodeT const& child) {
      auto const f = vid_of_key->find(sequant::value_key_of(child));
      if (f != vid_of_key->end()) out.push_back(f->second);
    };
    add(it->second->left());
    add(it->second->right());
    return out;
  };
}

[[maybe_unused]] std::optional<std::size_t> orderedexec_index_of_build_step(
    sequant::eval::ScopeBlock const& block, std::size_t value_id) {
  for (std::size_t i = 0; i < block.steps.size(); ++i)
    if (auto const* b =
            std::get_if<sequant::eval::BuildStep>(&block.steps[i].value))
      if (b->value_id == value_id) return i;
  return std::nullopt;
}

}  // namespace

#ifndef SEQUANT_SKIP_LONG_TESTS
TEST_CASE("ordered-w20-aux-witness", "[ordered-executor-witness-water20]") {
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;
  using Node = EvalNodeDryRun;

  auto ctx_resetter = sequant::tests::scoped_csv_ccsd_context();

  auto const body =
      orderedexec_witness_slurp(std::string(SEQUANT_UNIT_TESTS_SOURCE_DIR) +
                                "/data/csv_ccsd_doubles_residual_df.txt");
  REQUIRE(!body.empty());
  std::string line = body;
  if (auto nl = line.find('\n'); nl != std::string::npos)
    line = line.substr(0, nl);
  auto expr = sequant::deserialize<sequant::ExprPtr>(line);
  REQUIRE(static_cast<bool>(expr));
  REQUIRE(expr->is<sequant::Sum>());
  auto const& summands = expr->as<sequant::Sum>().summands();
  REQUIRE(!summands.empty());

  std::size_t nterms = std::min<std::size_t>(summands.size(), 40);
  if (char const* nt = std::getenv("SEQUANT_UT_DRYRUN_NTERMS"))
    nterms = std::min<std::size_t>(summands.size(), std::atoll(nt));

  auto regime = orderedexec_witness_df_regime(kOrderedExecWater20_pVDZF12);
  auto cm = std::make_shared<sequant::eval::dryrun::CostModel const>(regime);

  // EXACT MPQC aux-only config (make_csv_batch_policy, aux_target=256): Κ is
  // the only batchable mode, contracted role.
  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = [](sequant::Index const& ix) {
    return ix.basis().base_key() == L"Κ";
  };
  policy.is_batchable_external_index = [](sequant::Index const&) {
    return false;
  };
  policy.batch_spectator_indices = false;
  policy.batch_target_size = [](sequant::Index const&) -> std::size_t {
    return 256;
  };
  policy.is_volatile_leaf = [](sequant::Tensor const& t) {
    return t.label() == L"t";
  };
  policy.accumulation_factor = 1.0;
  policy.persistent_only = false;
  policy.peak_threshold = 1e11;
  policy.infeasible_is_error = false;  // may be over budget

  auto axes_map = std::make_shared<std::unordered_map<
      sequant::Expr const*,
      sequant::container::vector<sequant::NodeBatchAnnotation>>>();
  sequant::OptimizeOptions opts;
  opts.objective_function = sequant::ObjectiveFunction::DenseTimeSpaceBatched;
  opts.idx_to_extent = regime.idx_to_extent();
  opts.inner_pow = regime.inner_pow_fn();
  opts.batch_policy = policy;
  opts.volatile_weight = 20.0;
  opts.roofline.machine_balance = 200.0;
  opts.roofline.fast_mem_elems = 1000000.0;
  opts.term_batch_axes = axes_map;

  std::vector<Node> forest;
  for (std::size_t s = 0; s < nterms; ++s) {
    sequant::ExprPtr const term =
        orderedexec_witness_flatten_product(summands[s]);
    if (!term) continue;
    sequant::ExprPtr optimized;
    try {
      optimized = sequant::optimize(term, opts);
    } catch (std::exception const&) {
      continue;
    }
    if (!optimized) continue;
    sequant::BinarizationOptions bopts;
    if (auto it = axes_map->find(optimized.get()); it != axes_map->end())
      bopts.node_batch_axes = it->second;
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    forest.push_back(sequant::binarize<EvalExprDryRun>(optimized, {}, bopts));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  }
  REQUIRE(!forest.empty());

  // ONE forest + ONE rich shared by all three pipelines.
  auto const block_of = [](sequant::Index const&) -> std::size_t {
    return 256;
  };
  auto const rich = sequant::eval::compute_dag_boulevard(forest, *cm, block_of);
  REQUIRE(!rich.cells.empty());

  // ---- Identify the Κ-free home={} composite (I(i,i;a,a)-shaped):
  // the composite that CONSUMES a Κ-reduction result (a non-leaf that
  // contracts Κ at its own node but does not carry Κ free) but does not
  // itself carry or contract Κ -- placed by build_ordered_schedule as a plain
  // root-level BuildStep. Same identification as test_ordered_schedule.cpp's
  // water-20 acceptance test (the Κ-contraction result -> its structural
  // parent).
  auto const is_K = [](sequant::Index const& ix) {
    return ix.basis().base_key() == L"Κ";
  };
  auto const carries_type = [&](auto const& v, auto const& pred) {
    return std::any_of(v.begin(), v.end(), pred);
  };
  auto const vmap = sequant::eval::build_value_node_map(forest);

  std::optional<std::size_t> mu_mu_hash;
  {
    auto const is_mu_mu_pair = [](auto const& carried) {
      return carried.size() == 2 &&
             std::all_of(carried.begin(), carried.end(),
                         [](sequant::Index const& ix) {
                           return ix.basis().base_key() == L"μ̃";
                         });
    };
    for (bool const require_mu_mu : {true, false}) {
      if (mu_mu_hash) break;
      for (auto const& vc : rich.cells) {
        auto const it = vmap.find(sequant::eval::value_key_of(vc));
        if (it == vmap.end() || it->second->leaf()) continue;
        if (carries_type(vc.carried, is_K)) continue;
        auto const contracted = sequant::contracted_indices(*it->second);
        if (std::find_if(contracted.begin(), contracted.end(), is_K) ==
            contracted.end())
          continue;
        if (require_mu_mu && !is_mu_mu_pair(vc.carried)) continue;
        mu_mu_hash = vc.hash;
        break;
      }
    }
  }
  REQUIRE(mu_mu_hash.has_value());

  std::optional<Node> parent;  // the Κ-free composite consuming the reduction
  {
    std::function<void(Node const&)> find_parent = [&](Node const& n) {
      if (parent || n.leaf()) return;
      if (n.left()->hash_value() == *mu_mu_hash ||
          n.right()->hash_value() == *mu_mu_hash) {
        parent = n;
        return;
      }
      find_parent(n.left());
      find_parent(n.right());
    };
    for (auto const& tree : forest) {
      find_parent(tree);
      if (parent) break;
    }
  }
  REQUIRE(parent.has_value());
  Node const I_node = *parent;
  auto const parent_hash = I_node->hash_value();
  auto const parent_cell =
      std::find_if(rich.cells.begin(), rich.cells.end(),
                   [&](auto const& vc) { return vc.hash == parent_hash; });
  REQUIRE(parent_cell != rich.cells.end());
  std::size_t const parent_value_id = parent_cell->value_id;

  // The composite must be Κ-free at its own node (no Κ carried, no Κ
  // contracted) -- i.e. genuinely home={} (root-homed), not a Κ-loop-local.
  CHECK_FALSE(carries_type(parent_cell->carried, is_K));
  {
    auto const pc = sequant::contracted_indices(I_node);
    CHECK(std::find_if(pc.begin(), pc.end(), is_K) == pc.end());
  }

  using annot_t = std::remove_cvref_t<decltype(forest.front()->annot())>;
  annot_t const layout{};
  sequant::eval::dryrun::DryRunLeafEvaluator const yield{cm};
  std::function<std::size_t(sequant::Index const&)> const target =
      [](sequant::Index const&) -> std::size_t { return 256; };

  auto& logger = sequant::Logger::instance();
  auto const prev_level = logger.eval.level;
  auto* const prev_stream = logger.eval.stream;
  logger.eval.level = 1;  // arms tally_build (DryRunOps::prod's runtime gate)

  auto aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);

  // ---- (1) ordered executor. ----
  auto const legality = sequant::eval::analyze_legality(rich, forest, policy);
  REQUIRE(legality.cells.size() == rich.cells.size());
  auto const ordered =
      sequant::eval::build_ordered_schedule(rich, legality, policy, {L"Κ"});
  REQUIRE(sequant::eval::well_formed(ordered));
  // Confirm the composite is a plain ROOT-level BuildStep (home={}), never
  // inside the {Κ} child block.
  REQUIRE(orderedexec_index_of_build_step(ordered.root, parent_value_id)
              .has_value());

  std::ostringstream ord_trace;
  logger.eval.stream = &ord_trace;
  auto ordered_cache = sequant::cache_manager(forest);
  ordered_cache.set_array_ops(&aops);
  ordered_cache.set_recompute_tally_enabled(true);
  // Install the hierarchy-wide PeakMonitor on the ROOT cache only; it
  // propagates to every per-batch scratch via peak_monitor()'s parent_
  // fallthrough (the scratch caches set_parent to this root), so note_working_
  // set() calls anywhere in the ordered walk fold into ONE high-water mark. No
  // executor wiring -- the install lives entirely here.
  sequant::eval::PeakMonitor ord_mon;
  ordered_cache.set_peak_monitor(&ord_mon);
  // The NODE-level lift of policy.is_volatile_leaf (mirrors
  // make_evaluator's is_volatile_node lift, eval.hpp): a leaf tensor labeled
  // "t" is volatile, every internal node non-volatile. Threaded into the
  // ordered executor so it classifies each root-homed composite
  // volatile-vs-persistent and eagerly releases the volatile ones -- the
  // reclaim this witness pins.
  std::function<bool(Node const&)> const is_volatile_node =
      [p = policy.is_volatile_leaf](Node const& n) -> bool {
    if (!n.leaf() || !n->is_tensor()) return false;
    return p && p(n->as_tensor());
  };
  ResultPtr ord_result;
  try {
    ord_result = sequant::eval::evaluate_ordered_schedule<sequant::Trace::On>(
        forest, ordered, rich, layout, yield, ordered_cache, target, {},
        is_volatile_node);
  } catch (std::exception const& e) {
    std::cerr << "[ordered-executor-witness-water20] ordered evaluate threw: "
              << e.what() << "\n";
  }

  // ---- (2) forest descent (reference), SAME forest, plain CSE cache. ----
  std::ostringstream fd_trace;
  logger.eval.stream = &fd_trace;
  auto fd_cache = sequant::cache_manager(forest);
  fd_cache.set_recompute_tally_enabled(true);
  // Reference peak too: forest descent also builds-once (CSE) and keeps shared
  // composites resident, so its realized peak is the natural build-once
  // baseline the ordered executor's peak should track (both keep the Kappa-free
  // composite resident once) -- reported alongside for context.
  sequant::eval::PeakMonitor fd_mon;
  fd_cache.set_peak_monitor(&fd_mon);
  ResultPtr fd_result;
  try {
    fd_result =
        sequant::evaluate<sequant::Trace::On>(forest, layout, yield, fd_cache);
  } catch (std::exception const& e) {
    std::cerr << "[ordered-executor-witness-water20] forest-descent evaluate "
                 "threw: "
              << e.what() << "\n";
  }

  logger.eval.level = prev_level;
  logger.eval.stream = prev_stream;

  std::size_t const ord_builds =
      orderedexec_builds_of(ordered_cache.recompute_tally(), I_node);
  std::size_t const fd_builds =
      orderedexec_builds_of(fd_cache.recompute_tally(), I_node);

  std::wcerr << L"\n=== [ordered-executor-witness-water20] water-20 aux-only, "
             << forest.size() << L" terms ===\n"
             << L"  ordered replay completed     = "
             << (ord_result ? L"yes" : L"NO") << L"\n"
             << L"  forest-descent replay done   = "
             << (fd_result ? L"yes" : L"NO") << L"\n"
             << L"  final result size (bytes): ordered = "
             << (ord_result ? double(ord_result->size_in_bytes()) : -1.0)
             << L", forest-descent = "
             << (fd_result ? double(fd_result->size_in_bytes()) : -1.0) << L"\n"
             << L"  Κ-free home={} composite builds: ordered = " << ord_builds
             << L", forest-descent = " << fd_builds << L"\n";

  // Systematic check over EVERY root-homed (root-level BuildStep), Κ-free
  // composite -- not just the single I_node above: the ordered executor homes
  // each at the root cache and builds it exactly once.
  std::size_t worst_ord = 0;
  for (auto const& vc : rich.cells) {
    auto const vit = vmap.find(sequant::eval::value_key_of(vc));
    if (vit == vmap.end() || vit->second->leaf()) continue;
    if (carries_type(vc.carried, is_K)) continue;
    auto const pc = sequant::contracted_indices(*vit->second);
    if (std::find_if(pc.begin(), pc.end(), is_K) != pc.end()) continue;
    if (!orderedexec_index_of_build_step(ordered.root, vc.value_id).has_value())
      continue;
    worst_ord = std::max(
        worst_ord,
        orderedexec_builds_of(ordered_cache.recompute_tally(), *vit->second));
  }
  std::wcerr << L"  worst build count over ALL root-homed Κ-free composites: "
             << L"ordered = " << worst_ord << L"\n";

  // ---- Both model the SAME final result shape. ----
  REQUIRE(ord_result);
  REQUIRE(fd_result);
  CHECK(ord_result->size_in_bytes() == fd_result->size_in_bytes());

  // ---- The build-count acceptance. The ordered executor
  // builds the Κ-free root-homed composite EXACTLY ONCE (home store/lookup
  // de-aliases it to the root scope), and forest descent builds it once too
  // (CSE) -- the sanity anchor. If ord_builds != 1, that is a REAL
  // ordered_executor.hpp bug to fix, NOT an assertion to weaken.
  CHECK(fd_builds == 1);   // reference: CSE build-once
  CHECK(ord_builds == 1);  // THE acceptance: ordered build-once

  // The build-once property holds for EVERY root-homed Κ-free composite (the
  // systematic form of the acceptance).
  CHECK(worst_ord == 1);

  // ---- Realized-peak monitoring. Both peaks are measured
  // the SAME way (a PeakMonitor on each executor's root cache, every run under
  // Trace::On, all on THIS shared forest), emitted for context.
  //
  // The peak assertion is vs the BUILD-ONCE baseline (forest descent, pure
  // CSE). Both build-once executors (forest descent and ordered) keep shared
  // composites resident across the whole walk -- the space/time tradeoff. The
  // right invariant is that ordered's build-once homing does not raise peak
  // over the build-once REFERENCE (forest descent), which it satisfies (and
  // here strictly improves on). Per-composite home-vs-rebuild peak control
  // (choosing which composites to home vs recompute to cap peak) is the
  // cost model's job; the executor runs whatever build_ordered_schedule
  // produces.
  std::wcerr << L"  realized peak (bytes): ordered = " << ord_mon.hwmark_bytes
             << L", forest-descent = " << fd_mon.hwmark_bytes << L"\n";
  INFO("realized peak (bytes): ordered = "
       << ord_mon.hwmark_bytes << ", forest-descent = " << fd_mon.hwmark_bytes);
  CAPTURE(ord_mon.hwmark_bytes, fd_mon.hwmark_bytes);
  // If the ordered high-water is 0, the ordered build path never called
  // note_working_set() where the reference does -- a real executor gap, not a
  // test artifact. Under Trace::On every evaluate_impl / combine step notes its
  // working set, so a nonzero mark confirms the monitor observes the ordered
  // walk.
  CHECK(ord_mon.hwmark_bytes > 0);
  CHECK(fd_mon.hwmark_bytes > 0);
  // The ordered executor's
  // build-once homing must not raise peak over forest descent's build-once CSE.
  CHECK(ord_mon.hwmark_bytes <= fd_mon.hwmark_bytes);

  // ---- THE PAYOFF: eager release of volatile homed values.
  //
  // With is_volatile_node threaded in, every root-homed composite whose subtree
  // carries a volatile ("t"-labeled) leaf is homed NON-persistent -- released
  // at its genuine last cross-block use instead of pinned resident for the
  // whole walk. That reclaim drops the realized ordered peak strictly below the
  // pinned baseline (988'732'399'293 == the peak WITHOUT eager release, the
  // number this same witness reports when is_volatile is NOT threaded), while
  // build-once (ord_builds == 1, worst_ord == 1, asserted above) and numerical/
  // shape equivalence (ord vs forest-descent, above) hold:
  // a value is released only after its true last use, never rebuilt.
  //
  // Attribute the reclaim: split the root-homed composites into the volatile
  // floor (released) and the persistent floor (held) by the SAME subtree_any
  // classification the executor applies at its homing sites, and sum each
  // group's modeled home footprint (cell_footprint, the peak-composition
  // metric this file already uses elsewhere).
  auto const foot = [&](sequant::eval::ValueCell const& vc) -> std::size_t {
    return sequant::eval::detail::cell_footprint(vc.carried, vc.home_modes, *cm,
                                                 block_of);
  };
  std::size_t vol_bytes = 0, persist_bytes = 0;
  std::size_t vol_count = 0, persist_count = 0;
  for (auto const& vc : rich.cells) {
    auto const vit = vmap.find(sequant::eval::value_key_of(vc));
    if (vit == vmap.end() || vit->second->leaf()) continue;
    // only the composites the ROOT walk actually homes (root-level BuildSteps)
    if (!orderedexec_index_of_build_step(ordered.root, vc.value_id).has_value())
      continue;
    if (sequant::subtree_any(*vit->second, is_volatile_node)) {
      ++vol_count;
      vol_bytes += foot(vc);
    } else {
      ++persist_count;
      persist_bytes += foot(vc);
    }
  }
  std::wcerr << L"  root-homed composites: volatile = " << vol_count << L" ("
             << vol_bytes << L" B), persistent = " << persist_count << L" ("
             << persist_bytes << L" B)\n";
  INFO("root-homed composites: volatile = "
       << vol_count << " (" << vol_bytes << " B); persistent = "
       << persist_count << " (" << persist_bytes << " B)");
  CAPTURE(vol_count, vol_bytes, persist_count, persist_bytes);
  // At least one composite must actually be classified volatile, else the
  // reclaim below is vacuous and the seed is not taking effect.
  CHECK(vol_count > 0);
  // THE acceptance: eager release drops the realized peak strictly below the
  // pinned no-eager-release baseline. If this FAILS at the baseline value, the
  // seed is not wired; if peak drops but ord_builds/worst_ord break, a home
  // value was released before its last use (a count bug to fix, NOT an
  // assertion to weaken).
  CHECK(ord_mon.hwmark_bytes < 988732399293ull);

  // ---- Test-side run-completeness cross-check, complementing
  // the SEQUANT_ASSERT inside evaluate_ordered_schedule (a no-op in this
  // IGNORE-assert release build; ACTIVE in cmake-build-debug, where the
  // executor-side `built` ledger -- set at every real production site, product
  // or sum -- is the AUTHORITATIVE completeness gate; it is proven to hold on
  // this witness in debug). This proxy cross-checks completeness from OUTSIDE
  // the executor against the forest-descent (pure-CSE) reference tally: the
  // ordered executor must build, at least once, every PRODUCT the reference
  // run builds at least once. Comparing to the reference tally (rather than
  // asserting >=1 outright) is the correct calibration -- a scheduled product
  // that CSE folds to a home/cache alias is built ONCE under some other cell's
  // identity and served as a dedup hit thereafter, so recompute_tally() shows
  // 0 for THAT vid under BOTH runs; that is not a gap. A vid the reference
  // builds but ordered does not (ord 0, fd >=1) WOULD be a real skip. (Only
  // products are compared: tally_build records only the contraction branch of
  // evaluate_impl -- a Sum-typed node is summed, never tallied.)
  {
    sequant::container::vector<std::size_t> prod_ids;
    sequant::eval::detail::collect_production_ids(ordered.root, prod_ids);
    std::size_t checked = 0, ord_missing_vs_fd = 0, dedup_alias = 0;
    for (std::size_t const vid : prod_ids) {
      REQUIRE(vid < ordered.num_values);
      auto const it = vmap.find(sequant::eval::value_key_of(rich.cells[vid]));
      REQUIRE(it != vmap.end());
      if (it->second->leaf()) continue;  // leaves are handed back, never built
      if (!(*it->second)->is_product()) continue;  // only products are tallied
      auto const ord_b =
          orderedexec_builds_of(ordered_cache.recompute_tally(), *it->second);
      auto const fd_b =
          orderedexec_builds_of(fd_cache.recompute_tally(), *it->second);
      if (fd_b >= 1) {
        ++checked;
        if (ord_b < 1) ++ord_missing_vs_fd;
      } else if (ord_b < 1) {
        ++dedup_alias;  // built by neither as a distinct product (CSE alias)
      }
    }
    std::wcerr << L"  completeness cross-check: " << checked
               << L" reference-built products, ordered-missing = "
               << ord_missing_vs_fd << L", CSE-alias (exempt) = " << dedup_alias
               << L"\n";
    CHECK(checked > 0);
    CHECK(ord_missing_vs_fd == 0);
  }

  // ---- Confirm the builder's build-time non-innermost forced-split tripwire
  // stands (ordered_schedule.hpp:839-860). That SEQUANT_ASSERT in
  // build_ordered_schedule prevents a non-innermost forced-split
  // OrderedSchedule from EVER being constructed, so evaluate_ordered_schedule
  // (which takes no `legality` and carries no runtime split marker) need not --
  // and cannot -- re-derive it; the executor's own loud guards (exhaustive
  // Step-variant, OutputKind, and BatchModeType dispatch, all
  // SEQUANT_ASSERT(false, ...) in ordered_executor.hpp) refuse any OTHER
  // unsupported construct. The schedule built here is well_formed (asserted
  // above) and executed to completion.
  CHECK(sequant::eval::well_formed(ordered));
}
#endif  // !defined(SEQUANT_SKIP_LONG_TESTS)

// ===========================================================================
// AUX+OCC dry-run WALK gate (default-on, NOT hidden): the MPQC water-20 CSV-CCk
// residual with occ batched as an EXTERNAL index (plus the K(aux) index
// contracted and spectator batching -- the exact
// make_csv_batch_policy(occ_target>0) config) builds a well_formed schedule,
// and WALKING it end to end with the zero-data DryRun backend now completes
// with no vanished home value. The dry-run walk exercises the identical
// run_ordered_contracted_block / evaluate_impl home-read + scatter logic as a
// wet run -- only the TA tile math is stubbed -- so it pins the multi-space,
// multi-instance schedule LOCALLY in seconds (no cluster round-trip).
//
// This began life as a reproducer for the use-induced slicing of whole-produced
// shared operands and the multi-level escape chain; both are built (see
// "Placement, escapes, and pass splits",
// doc/developer/batched_evaluation.rst), so the
// REQUIRE_NOTHROW below is now the ACCEPTANCE, not a reproduction. A failure
// here is a real
// regression in the schedule builder or the executor, not a known bug.
// ===========================================================================
namespace {
// SEQUANT_UT_SCHED_TREE: the block tree of an ordered schedule (depth, axis,
// kind, step count, escaped outputs), independent of whether the cell table
// later validates.
[[maybe_unused]] void ut_dump_sched_tree(
    sequant::eval::OrderedSchedule const& sched) {
  std::function<void(sequant::eval::ScopeBlock const&, int)> dump =
      [&](sequant::eval::ScopeBlock const& b, int depth) {
        std::size_t builds = 0, children = 0;
        for (auto const& st : b.steps) {
          if (std::get_if<sequant::eval::BuildStep>(&st.value)) ++builds;
          if (std::get_if<sequant::eval::ScopeBlock>(&st.value)) ++children;
        }
        std::wcerr << L"[sched-tree] " << std::wstring(2 * depth, L' ')
                   << L"depth=" << depth << L" axis="
                   << (b.axis ? b.axis.full_label() : L"<root>") << L" kind="
                   << (b.kind == sequant::BatchModeType::External
                           ? L"external"
                           : L"contracted")
                   << L" builds=" << builds << L"[";
        for (auto const& st : b.steps)
          if (auto const* bs = std::get_if<sequant::eval::BuildStep>(&st.value))
            std::wcerr << bs->value_id << L" ";
        std::wcerr << L"] children=" << children << L" outs=";
        for (auto const& [ovid, okind] : b.outputs)
          std::wcerr << ovid << L":"
                     << (okind == sequant::eval::OutputKind::AccumulateSum
                             ? L"sum"
                         : okind == sequant::eval::OutputKind::AccumulateScatter
                             ? L"scatter"
                             : L"other")
                     << L" ";
        std::wcerr << L"\n";
        for (auto const& st : b.steps)
          if (auto const* child =
                  std::get_if<sequant::eval::ScopeBlock>(&st.value))
            dump(*child, depth + 1);
      };
  dump(sched.root, 0);
}

// SEQUANT_UT_ROLE_DIAG=<vid>[,<vid>...]: per-axis legality roles and the loop
// identities (carried positions' loop_slot, reduced_slot, modes contracted in
// batches, loops opened), the operands and the consumer of every occurrence
// of those values.
[[maybe_unused]] void ut_dump_role_diag(
    sequant::eval::RichSchedule const& rich,
    sequant::eval::LegalitySchedule const& legality, char const* rd) {
  std::set<std::size_t> want;
  std::istringstream toks{rd};
  for (std::string tok; std::getline(toks, tok, ',');)
    if (!tok.empty()) want.insert(std::stoul(tok));
  auto role_name = [](sequant::eval::LoopRole r) -> wchar_t const* {
    switch (r) {
      case sequant::eval::LoopRole::LoopLocal:
        return L"LoopLocal";
      case sequant::eval::LoopRole::Reduction:
        return L"Reduction";
      case sequant::eval::LoopRole::LoopCarried:
        return L"LoopCarried";
      case sequant::eval::LoopRole::LoopInvariant:
        return L"LoopInvariant";
    }
    return L"?";
  };
  for (std::size_t v : want) {
    if (v >= rich.cells.size()) continue;
    auto const& cell = rich.cells[v];
    std::wcerr << L"[role-diag] vid=" << v << L" h=" << (cell.hash % 100000)
               << L" key=" << (sequant::eval::value_key_of(cell) % 100000)
               << L" same_hash_vids=";
    for (auto const& o : rich.cells)
      if (o.hash == cell.hash && o.value_id != v)
        std::wcerr << o.value_id << L",";
    std::wcerr << L" per_axis={";
    for (auto const& lc : legality.cells)
      if (lc.hash == sequant::eval::value_key_of(cell))
        for (auto const& ax : lc.per_axis)
          std::wcerr << ax.axis.full_label() << L":" << role_name(ax.role)
                     << L" ";
    std::wcerr << L"}\n";
    for (auto const& occ : cell.occurrences) {
      std::wcerr << L"[role-diag]   occ carried={";
      for (std::size_t p = 0; p < occ.carried.size(); ++p)
        std::wcerr << occ.carried[p].full_label() << L"#"
                   << (p < occ.loop_slot.size() ? occ.loop_slot[p] : -9)
                   << L" ";
      std::wcerr << L"} reduced_slot={";
      for (auto const& [ix, sl] : occ.reduced_slot)
        std::wcerr << ix.full_label() << L"#" << sl << L" ";
      std::wcerr << L"} contracted_batched={";
      for (auto const& ix : occ.contracted_batched)
        std::wcerr << ix.full_label() << L" ";
      std::wcerr << L"} opens={";
      for (auto const& [ix, k] : occ.opens)
        std::wcerr << ix.full_label()
                   << (k == sequant::BatchModeType::External ? L":E" : L":C")
                   << L" ";
      std::wcerr << L"} ectx={";
      for (auto const& [ix, rng] : occ.ectx)
        std::wcerr << ix.full_label() << L" ";
      std::wcerr << L"} home={";
      for (auto const& ix : occ.home) std::wcerr << ix.full_label() << L" ";
      std::wcerr << L"} point=" << occ.point << L" consumer_vid=";
      {
        bool found = false;
        for (std::size_t u = 0; u < rich.cells.size() && !found; ++u)
          for (auto const& co : rich.cells[u].occurrences)
            if (co.point == occ.consumer_point && co.point != occ.point) {
              std::wcerr << u << L"(h=" << (rich.cells[u].hash % 100000)
                         << L")";
              found = true;
              break;
            }
        if (!found) std::wcerr << L"<root>";
      }
      std::wcerr << L"\n";
      // Its operands: every occurrence (of any value) whose structural
      // consumer is this occurrence.
      for (std::size_t u = 0; u < rich.cells.size(); ++u)
        for (auto const& ch : rich.cells[u].occurrences) {
          if (ch.consumer_point != occ.point || ch.point == occ.point) continue;
          std::wcerr << L"[role-diag]     operand vid=" << u << L" h="
                     << (rich.cells[u].hash % 100000)
                     << (rich.cells[u].is_leaf ? L" leaf" : L"")
                     << L" carried={";
          for (std::size_t p = 0; p < ch.carried.size(); ++p)
            std::wcerr << ch.carried[p].full_label() << L"#"
                       << (p < ch.loop_slot.size() ? ch.loop_slot[p] : -9)
                       << L" ";
          std::wcerr << L"} home={";
          for (auto const& ix : ch.home) std::wcerr << ix.full_label() << L" ";
          std::wcerr << L"} ectx={";
          for (auto const& [ix, rng] : ch.ectx)
            std::wcerr << ix.full_label() << L" ";
          std::wcerr << L"}\n";
        }
    }
  }
}
}  // namespace

// Minutes-long under ASan/valgrind; see tests/unit/CMakeLists.txt.
#ifndef SEQUANT_SKIP_LONG_TESTS
TEST_CASE("ordered-w20-auxocc-dryrun", "[ordered][w20-auxocc-walk]") {
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;
  using Node = EvalNodeDryRun;

  auto ctx_resetter = sequant::tests::scoped_csv_ccsd_context();

  auto const body =
      orderedexec_witness_slurp(std::string(SEQUANT_UNIT_TESTS_SOURCE_DIR) +
                                "/data/csv_ccsd_doubles_residual_df.txt");
  REQUIRE(!body.empty());
  std::string line = body;
  if (auto nl = line.find('\n'); nl != std::string::npos)
    line = line.substr(0, nl);
  auto expr = sequant::deserialize<sequant::ExprPtr>(line);
  REQUIRE(static_cast<bool>(expr));
  REQUIRE(expr->is<sequant::Sum>());
  auto const& summands = expr->as<sequant::Sum>().summands();
  REQUIRE(!summands.empty());

  // FULL residual (all summands) to match the MPQC w20 run; overridable for
  // bisecting which term first breaks the walk.
  std::size_t nterms = summands.size();
  if (char const* nt = std::getenv("SEQUANT_UT_DRYRUN_NTERMS"))
    nterms = std::min<std::size_t>(summands.size(), std::atoll(nt));

  auto regime = orderedexec_witness_df_regime(kOrderedExecWater20_pVDZF12);
  auto cm = std::make_shared<sequant::eval::dryrun::CostModel const>(regime);

  // AUX+OCC: Κ batchable-contracted (aux), occ batchable-EXTERNAL; spectator
  // batching ON (make_csv_batch_policy, occ_target>0), so the DP opens the
  // external occ loop per node.
  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = [](sequant::Index const& ix) {
    return ix.basis().base_key() == L"Κ";
  };
  policy.is_batchable_external_index = [](sequant::Index const& ix) {
    auto const reg = sequant::get_default_context().index_basis_registry();
    return reg && ix.space() && reg->is_pure_occupied(ix.space());
  };
  policy.batch_spectator_indices = true;
  policy.batch_target_size = [](sequant::Index const& ix) -> std::size_t {
    return ix.basis().base_key() == L"Κ" ? 256 : 16;
  };
  policy.is_volatile_leaf = [](sequant::Tensor const& t) {
    return t.label() == L"t";
  };
  policy.accumulation_factor = 1.0;
  policy.persistent_only = false;
  policy.peak_threshold = 1e11;
  policy.infeasible_is_error = false;  // may be over budget
  // Mirror a specific MPQC input (z820 w20 csv-cck-diag.json: batch
  // peak_threshold 25e9, optimize objective dense_time_space) via env.
  if (char const* pt = std::getenv("SEQUANT_UT_PEAK_THRESHOLD"))
    policy.peak_threshold = std::atof(pt);
  policy.infeasible_is_error = false;  // may be over budget

  auto axes_map = std::make_shared<std::unordered_map<
      sequant::Expr const*,
      sequant::container::vector<sequant::NodeBatchAnnotation>>>();
  sequant::OptimizeOptions opts;
  opts.objective_function = sequant::ObjectiveFunction::DenseTimeSpaceBatched;
  if (char const* ob = std::getenv("SEQUANT_UT_OBJECTIVE")) {
    std::string const o{ob};
    if (o == "dense_time_space")
      opts.objective_function = sequant::ObjectiveFunction::DenseTimeSpace;
    else if (o == "dense_time_space_batched")
      opts.objective_function =
          sequant::ObjectiveFunction::DenseTimeSpaceBatched;
    else if (o == "dense_space_time")
      opts.objective_function = sequant::ObjectiveFunction::DenseSpaceTime;
    else if (o == "dense_space_time_batched")
      opts.objective_function =
          sequant::ObjectiveFunction::DenseSpaceTimeBatched;
  }
  opts.idx_to_extent = regime.idx_to_extent();
  opts.inner_pow = regime.inner_pow_fn();
  opts.batch_policy = policy;
  opts.volatile_weight = 20.0;
  opts.roofline.machine_balance = 200.0;
  opts.roofline.fast_mem_elems = 1000000.0;
  opts.term_batch_axes = axes_map;

  std::vector<Node> forest;
  for (std::size_t s = 0; s < nterms; ++s) {
    sequant::ExprPtr const term =
        orderedexec_witness_flatten_product(summands[s]);
    if (!term) continue;
    sequant::ExprPtr optimized;
    try {
      optimized = sequant::optimize(term, opts);
    } catch (std::exception const&) {
      continue;
    }
    if (!optimized) continue;
    sequant::BinarizationOptions bopts;
    if (auto it = axes_map->find(optimized.get()); it != axes_map->end())
      bopts.node_batch_axes = it->second;
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    forest.push_back(sequant::binarize<EvalExprDryRun>(optimized, {}, bopts));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  }
  REQUIRE(!forest.empty());

  auto const block_of = [](sequant::Index const& ix) -> std::size_t {
    return ix.basis().base_key() == L"Κ" ? 256 : 16;
  };
  auto const rich = sequant::eval::compute_dag_boulevard(forest, *cm, block_of);
  REQUIRE(!rich.cells.empty());

  auto const legality = sequant::eval::analyze_legality(rich, forest, policy);
  REQUIRE(legality.cells.size() == rich.cells.size());

  // MPQC passes an EMPTY mode_order (build_ordered_schedule derives the forced
  // split axes from the legality) -- match that.
  auto const ordered = sequant::eval::build_ordered_schedule(
      rich, legality, policy, std::initializer_list<std::wstring>{});
  if (std::getenv("SEQUANT_UT_SCHED_TREE")) ut_dump_sched_tree(ordered);
  if (char const* rd = std::getenv("SEQUANT_UT_ROLE_DIAG"))
    ut_dump_role_diag(rich, legality, rd);
  REQUIRE(sequant::eval::well_formed(ordered));

  if (std::getenv("SEQUANT_UT_SCHED_TREE")) {
    auto const vmap_dump = sequant::eval::build_value_node_map(forest);
    auto carried_str = [&](std::size_t vid) {
      std::string s;
      if (vid < rich.cells.size())
        for (auto const& x : rich.cells[vid].carried)
          s += sequant::toUtf8(x.full_label()) + " ";
      return s;
    };
    auto sliced_str = [&](std::size_t vid) {
      std::string s;
      if (vid < rich.cells.size()) {
        auto const it =
            vmap_dump.find(sequant::eval::value_key_of(rich.cells[vid]));
        if (it != vmap_dump.end())
          for (auto const& x : (*it->second)->sliced_modes())
            s += sequant::toUtf8(x.full_label()) + " ";
      }
      return s;
    };
    auto home_str = [&](std::size_t vid) {
      std::string s;
      if (vid < rich.cells.size())
        for (auto const& x : rich.cells[vid].home_modes)
          s += sequant::toUtf8(x.full_label()) + " ";
      return s;
    };
    std::function<void(sequant::eval::ScopeBlock const&, int)> dump =
        [&](sequant::eval::ScopeBlock const& b, int d) {
          std::string ind(2 * d, ' ');
          if (d > 0)
            std::cerr << ind
                      << "BLOCK axis=" << sequant::toUtf8(b.axis.full_label())
                      << " kind="
                      << (b.kind == sequant::BatchModeType::External ? "EXT"
                                                                     : "CON")
                      << " depth=" << b.level.depth
                      << " slot=" << b.level.loop_slot
                      << " lat=" << b.latitude_ordinal << "\n";
          for (auto const& s : b.steps) {
            if (auto const* bs =
                    std::get_if<sequant::eval::BuildStep>(&s.value))
              std::cerr << ind << "  build vid=" << bs->value_id
                        << " h=" << (rich.cells[bs->value_id].hash % 100000)
                        << " carried=[" << carried_str(bs->value_id)
                        << "] sliced=[" << sliced_str(bs->value_id) << "]\n";
            else
              dump(std::get<sequant::eval::ScopeBlock>(s.value), d + 1);
          }
          for (auto const& [ovid, ok] : b.outputs)
            std::cerr << ind << "  OUT vid=" << ovid
                      << " h=" << (rich.cells[ovid].hash % 100000) << " kind="
                      << (ok == sequant::eval::OutputKind::AccumulateScatter
                              ? "SCATTER"
                          : ok == sequant::eval::OutputKind::AccumulateSum
                              ? "SUM"
                              : "?")
                      << " carried=[" << carried_str(ovid) << "] sliced=["
                      << sliced_str(ovid) << "] home=[" << home_str(ovid)
                      << "]\n";
        };
    std::cerr << "=== ORDERED SCHEDULE TREE ===\n";
    dump(ordered.root, 0);
    std::cerr << "=== END TREE ===\n";

    // Children dump: SEQUANT_UT_CHILDREN=<hash%100000> prints the node's two
    // operands (hash, carried, leaf?) straight from the forest.
    if (char const* ch = std::getenv("SEQUANT_UT_CHILDREN")) {
      auto const want = std::strtoul(ch, nullptr, 10);
      for (auto const& [h, nd] : vmap_dump) {
        if ((h % 100000u) != want || nd->leaf()) continue;
        auto pr = [&](char const* tag, auto const& c) {
          std::cerr << "[children] " << tag
                    << " h=" << (c->hash_value() % 100000u)
                    << " leaf=" << (int)c.leaf() << " carried=[";
          for (auto const& x : c->canon_indices())
            std::cerr << sequant::toUtf8(x.full_label()) << " ";
          std::cerr << "] sliced=[";
          for (auto const& x : c->sliced_modes())
            std::cerr << sequant::toUtf8(x.full_label()) << " ";
          std::cerr << "]\n";
        };
        std::cerr << "[children] parent h=" << (h % 100000u) << "\n";
        pr("left ", nd->left());
        pr("right", nd->right());
      }
    }

    // Residency-consistency check (the sanity invariant): a value homed
    // inside a loop over physical mode m, that CARRIES m, must be SLICED on m.
    // A build is homed inside its enclosing block chain (incl. its own block);
    // an escape output is homed ONE LEVEL OUT (its own block excluded). A
    // carried-but-not-sliced mode means the value is placed inside a loop its
    // own residency says it is invariant to -- the vanish/scatter bug.
    std::vector<std::string> viol;
    auto label_set = [&](std::size_t vid, bool sliced) {
      std::vector<std::string> v;
      if (sliced) {
        auto const it =
            vmap_dump.find(sequant::eval::value_key_of(rich.cells[vid]));
        if (it != vmap_dump.end())
          for (auto const& x : (*it->second)->sliced_modes())
            v.push_back(sequant::toUtf8(x.full_label()));
      } else if (vid < rich.cells.size()) {
        for (auto const& x : rich.cells[vid].carried)
          v.push_back(sequant::toUtf8(x.full_label()));
      }
      return v;
    };
    auto check_value = [&](std::size_t vid,
                           std::vector<std::string> const& encl,
                           const char* what) {
      auto const carried = label_set(vid, /*sliced=*/false);
      auto const sliced = label_set(vid, /*sliced=*/true);
      for (auto const& m : encl) {
        bool const carries =
            std::find(carried.begin(), carried.end(), m) != carried.end();
        bool const is_sliced =
            std::find(sliced.begin(), sliced.end(), m) != sliced.end();
        if (carries && !is_sliced)
          viol.push_back(std::string(what) + " vid=" + std::to_string(vid) +
                         " h=" + std::to_string(rich.cells[vid].hash % 100000) +
                         " carries " + m +
                         " (enclosing loop) but is NOT sliced on it");
      }
    };
    std::function<void(sequant::eval::ScopeBlock const&,
                       std::vector<std::string>, int)>
        chk = [&](sequant::eval::ScopeBlock const& b,
                  std::vector<std::string> encl, int d) {
          // outputs escape one level out -> checked against encl (b excluded)
          for (auto const& [ovid, ok] : b.outputs)
            check_value(ovid, encl, "OUT");
          // builds & nested blocks live inside b -> b's own axis encloses them
          // (the root scope, d==0, opens no loop)
          if (d > 0) encl.push_back(sequant::toUtf8(b.axis.full_label()));
          for (auto const& s : b.steps) {
            if (auto const* bs =
                    std::get_if<sequant::eval::BuildStep>(&s.value))
              check_value(bs->value_id, encl, "build");
            else
              chk(std::get<sequant::eval::ScopeBlock>(s.value), encl, d + 1);
          }
        };
    chk(ordered.root, {}, 0);
    std::cerr << "=== RESIDENCY-CONSISTENCY: " << viol.size()
              << " violation(s) ===\n";
    for (auto const& v : viol) std::cerr << "  " << v << "\n";
    std::cerr << "=== END RESIDENCY-CONSISTENCY ===\n";

    // Occurrence trace: the meet stamps sliced=i_1 on a canonical node iff
    // EVERY forest occurrence has i_1 in its node_modes = (i_1 opened at/above
    // it) AND (it carries i_1). Record, per Κ-block member, each occurrence's
    // (i1_open_above, carries_i1) so a cross-occurrence intersection that kills
    // i_1 (some occurrence lacks the open) is visible directly.
    {
      std::unordered_map<std::size_t, std::string> tag;
      for (auto const& [vid, t] :
           std::initializer_list<std::pair<int, const char*>>{{43, "43"},
                                                              {44, "44"},
                                                              {80, "80"},
                                                              {81, "81"},
                                                              {106, "106"},
                                                              {107, "107"},
                                                              {45, "45=64060"},
                                                              {82, "82"},
                                                              {108, "108"},
                                                              {192, "192"}})
        tag[rich.cells[vid].hash] = t;
      // per target hash: list of "(open,carry)" occurrence strings
      std::unordered_map<std::size_t, std::vector<std::string>> occ;
      using NodeT = std::remove_cvref_t<decltype(forest.front())>;
      std::function<void(NodeT const&, bool)> ow = [&](NodeT const& n,
                                                       bool i1_open_above) {
        if (n.leaf()) return;
        bool opens_i1 = false;
        for (auto const& [ix, k] : n->batch_loops_opened_here())
          if (sequant::toUtf8(ix.full_label()) == "i_1") opens_i1 = true;
        bool const i1_here = i1_open_above || opens_i1;
        if (auto it = tag.find(n->hash_value()); it != tag.end()) {
          bool carries = false;
          for (auto const& x : n->canon_indices())
            if (sequant::toUtf8(x.full_label()) == "i_1") carries = true;
          occ[n->hash_value()].push_back(
              std::string("(open_above=") + (i1_open_above ? "Y" : "n") +
              " opens_here=" + (opens_i1 ? "Y" : "n") +
              " carries=" + (carries ? "Y" : "n") + " => node_modes has i_1: " +
              ((i1_here && carries) ? "YES" : "no") + ")");
        }
        ow(n.left(), i1_here);
        ow(n.right(), i1_here);
      };
      for (auto const& t : forest) ow(t, false);
      std::cerr << "=== OCCURRENCE TRACE (i_1) ===\n";
      for (auto const& [vid, t] :
           std::initializer_list<std::pair<int, const char*>>{{43, "43"},
                                                              {44, "44"},
                                                              {80, "80"},
                                                              {81, "81"},
                                                              {106, "106"},
                                                              {107, "107"},
                                                              {45, "45=64060"},
                                                              {82, "82"},
                                                              {108, "108"},
                                                              {192, "192"}}) {
        auto const& list = occ[rich.cells[vid].hash];
        std::cerr << "  " << t << " (h=" << (rich.cells[vid].hash % 100000)
                  << "): " << list.size() << " occurrence(s)\n";
        for (auto const& s : list) std::cerr << "      " << s << "\n";
      }
      std::cerr << "=== END OCCURRENCE TRACE ===\n";
    }

    // per_axis role + home_floor for the violators: confirm residency home.
    {
      auto role_name = [](sequant::eval::LoopRole r) -> const char* {
        switch (r) {
          case sequant::eval::LoopRole::LoopLocal:
            return "Local";
          case sequant::eval::LoopRole::Reduction:
            return "Reduction";
          case sequant::eval::LoopRole::LoopCarried:
            return "Carried";
          case sequant::eval::LoopRole::LoopInvariant:
            return "Invariant";
        }
        return "?";
      };
      std::unordered_map<std::size_t, std::size_t> cell_of;
      for (std::size_t i = 0; i < legality.cells.size(); ++i)
        cell_of[legality.cells[i].hash] = i;
      std::cerr << "=== PER_AXIS / HOME_FLOOR (violators + peers) ===\n";
      for (int vid : {43, 44, 80, 81, 106, 107, 45, 108, 82, 192}) {
        auto it = cell_of.find(rich.cells[vid].hash);
        if (it == cell_of.end()) continue;
        auto const& cl = legality.cells[it->second];
        std::cerr << "  vid=" << vid << " h=" << (rich.cells[vid].hash % 100000)
                  << " per_axis={";
        for (auto const& ac : cl.per_axis)
          std::cerr << sequant::toUtf8(ac.axis.full_label()) << ":"
                    << role_name(ac.role) << " ";
        std::cerr << "} home_floor={";
        for (auto const& x : cl.home_floor)
          std::cerr << sequant::toUtf8(x.full_label()) << " ";
        std::cerr << "}\n";
      }
      std::cerr << "=== END PER_AXIS / HOME_FLOOR ===\n";
    }
  }

  using annot_t = std::remove_cvref_t<decltype(forest.front()->annot())>;
  annot_t const layout{};
  sequant::eval::dryrun::DryRunLeafEvaluator const yield{cm};
  std::function<std::size_t(sequant::Index const&)> const target =
      [](sequant::Index const& ix) -> std::size_t {
    return ix.basis().base_key() == L"Κ" ? 256 : 16;
  };
  std::function<bool(Node const&)> const is_volatile_node =
      [p = policy.is_volatile_leaf](Node const& n) -> bool {
    if (!n.leaf() || !n->is_tensor()) return false;
    return p && p(n->as_tensor());
  };

  auto& logger = sequant::Logger::instance();
  auto const prev_level = logger.eval.level;
  logger.eval.level = 0;
  auto aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);
  auto ordered_cache = sequant::cache_manager(forest);
  ordered_cache.set_array_ops(&aops);

  // THE reproducer: the dry-run walk of the aux+occ schedule must run to
  // completion. It exercises the full ordered-executor runtime on the real w20
  // schedule AS-IS (no schedule rewrite): consumer-aware residency homing,
  // non-decrementing reuse, per-occurrence use-induced slicing with explicit
  // invariant facts, per-level scatter axis selection, and inner-scatter
  // destination sizing. Any regression in those surfaces here as a throw.
  // STRICT dry-run test-drive (2026-09-02): (1) the dry-run backend now
  // carries slice LOBOUNDS and throws on any shared-label range mismatch in
  // prod/sum/add_inplace/scatter (the analogue of TA's index-map and
  // is_range_set_congruent asserts, which Release elides); (2) cache-fill-once
  // is a hard error (a value cell stored twice without a reset = a consumer
  // missed the resident cell and rebuilt it, e.g. a frame-sensitive key);
  // (3) strict read-from-home is on in the ordered executor. Together these
  // make the walk catch, in seconds, the classes of defect that took
  // RelWithDebInfo wet runs to find on w20.
  {
    auto const sma =
        sequant::eval::compute_sliced_mode_assignment(ordered, rich);
    auto const vmap = sequant::eval::build_value_node_map(forest);
    sequant::eval::CellTableInputs in;
    in.ordered = &ordered;
    in.rich = &rich;
    in.sliced = &sma;
    in.sliced_modes_of = [&](std::size_t vid) {
      auto const it = vmap.find(sequant::eval::value_key_of(rich.cells[vid]));
      REQUIRE(it != vmap.end());
      return sequant::eval::detail::home_modes_in_cell_frame(rich, vid,
                                                             *it->second);
    };
    in.volatile_of = [&](std::size_t vid) {
      auto const it = vmap.find(sequant::eval::value_key_of(rich.cells[vid]));
      return it != vmap.end() &&
             sequant::subtree_any(*it->second, is_volatile_node);
    };
    in.operands_of = orderedexec_per_leg_operands(rich, vmap);
    auto const table = sequant::eval::build_cell_table(in);
    auto const violations =
        sequant::eval::validate_cell_table(table, ordered.root);
    // The report goes to stderr as well as to Catch2. MEASURED (Catch2 v3.9.1,
    // this build, console/compact reporters and --verbosity high): an
    // UNSCOPED_INFO emitted immediately before a failing REQUIRE in this
    // fixture is NOT printed with the failure, so the Catch2 messages alone
    // would leave the gate failing without naming a single cell. Both loops
    // are silent when the table is clean.
    for (auto const& v : violations) {
      UNSCOPED_INFO("[" << v.rule << "] " << v.what);
      std::cerr << "[" << v.rule << "] " << v.what << "\n";
    }
    // A sliced mode that matched no enclosing loop instance is recorded whole
    // -- a form the schedule may not produce; that list must be empty, exactly
    // like a violation.
    for (auto const& [cid, pos] : table.unresolved) {
      UNSCOPED_INFO("[unresolved] cell#" << cid << " position " << pos
                                         << " (value "
                                         << table.cells[cid].value_id << ")");
      std::cerr << "[unresolved] cell#" << cid << " position " << pos
                << " (value " << table.cells[cid].value_id << ")\n";
    }
    // SEQUANT_UT_READS_OF=<vid>: every table read whose consumer is a cell
    // of that value (source cell, source value, its scope depth and slices).
    if (char const* rv = std::getenv("SEQUANT_UT_READS_OF")) {
      std::size_t const want = std::strtoul(rv, nullptr, 10);
      for (auto const& r : table.reads) {
        if (table.cells[r.consumer].value_id != want) continue;
        auto const& sc = table.cells[r.source];
        std::cerr << "[reads-of] consumer cell#" << r.consumer << " (value "
                  << want << ") reads cell#" << r.source << " (value "
                  << sc.value_id << ", scope depth " << sc.scope.path.size()
                  << ", sliced=" << sc.sliced.size()
                  << ") slices=" << r.slice.size() << "\n";
      }
    }
    // The static gate, unconditional: EVERY configuration this fixture is run
    // under (the default one, or one mirrored from an input through the
    // environment overrides above) must derive a valid table before the walk
    // executes it.
    REQUIRE(violations.empty());
    REQUIRE(table.unresolved.empty());
  }

  // Per-instance override; see [block-skip]'s note on the env latch.
  ordered_cache.set_strict_fill_once(true);
  REQUIRE_NOTHROW(sequant::eval::evaluate_ordered_schedule<sequant::Trace::Off>(
      forest, ordered, rich, layout, yield, ordered_cache, target, {},
      is_volatile_node));

  logger.eval.level = prev_level;
}
#endif  // !defined(SEQUANT_SKIP_LONG_TESTS)

// ===========================================================================
// Explicit value cells: derive the cell table's productions
// (Build/Assemble/Leaf) from an ordered schedule already built above by the
// [w20-auxocc-walk] fixture. This checks structure only (one Build per
// BuildStep, one Assemble per block output entry, at least one Leaf, every
// Assemble strictly enclosing its source, every Build cell's sliced entries
// naming an enclosing loop instance of its own scope) -- reads are checked
// separately.
// ===========================================================================
// Minutes-long under ASan/valgrind; see tests/unit/CMakeLists.txt.
#ifndef SEQUANT_SKIP_LONG_TESTS
TEST_CASE("cell table: cells derived from the w20 default schedule",
          "[cell_table][ordered]") {
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;
  using Node = EvalNodeDryRun;
  // Same construction as the [w20-auxocc-walk] case up to the schedule.
  auto ctx_resetter = sequant::tests::scoped_csv_ccsd_context();

  auto const body =
      orderedexec_witness_slurp(std::string(SEQUANT_UNIT_TESTS_SOURCE_DIR) +
                                "/data/csv_ccsd_doubles_residual_df.txt");
  REQUIRE(!body.empty());
  std::string line = body;
  if (auto nl = line.find('\n'); nl != std::string::npos)
    line = line.substr(0, nl);
  auto expr = sequant::deserialize<sequant::ExprPtr>(line);
  REQUIRE(expr->is<sequant::Sum>());
  auto const& summands = expr->as<sequant::Sum>().summands();
  auto regime = orderedexec_witness_df_regime(kOrderedExecWater20_pVDZF12);
  auto cm = std::make_shared<sequant::eval::dryrun::CostModel const>(regime);
  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = [](sequant::Index const& ix) {
    return ix.basis().base_key() == L"Κ";
  };
  policy.is_batchable_external_index = [](sequant::Index const& ix) {
    auto const reg = sequant::get_default_context().index_basis_registry();
    return reg && ix.space() && reg->is_pure_occupied(ix.space());
  };
  policy.batch_spectator_indices = true;
  policy.batch_target_size = [](sequant::Index const& ix) -> std::size_t {
    return ix.basis().base_key() == L"Κ" ? 256 : 16;
  };
  policy.is_volatile_leaf = [](sequant::Tensor const& t) {
    return t.label() == L"t";
  };
  policy.accumulation_factor = 1.0;
  policy.persistent_only = false;
  policy.peak_threshold =
      orderedexec_structure_budget(1e11, kOrderedExecWater20_pVDZF12, 2);
  policy.infeasible_is_error = false;  // may be over budget
  auto axes_map = std::make_shared<std::unordered_map<
      sequant::Expr const*,
      sequant::container::vector<sequant::NodeBatchAnnotation>>>();
  sequant::OptimizeOptions opts;
  opts.objective_function = sequant::ObjectiveFunction::DenseTimeSpaceBatched;
  opts.idx_to_extent = regime.idx_to_extent();
  opts.inner_pow = regime.inner_pow_fn();
  opts.batch_policy = policy;
  opts.volatile_weight = 20.0;
  opts.roofline.machine_balance = 200.0;
  opts.roofline.fast_mem_elems = 1000000.0;
  opts.term_batch_axes = axes_map;
  std::vector<Node> forest;
  for (auto const& s : summands) {
    sequant::ExprPtr const term = orderedexec_witness_flatten_product(s);
    if (!term) continue;
    sequant::ExprPtr optimized;
    try {
      optimized = sequant::optimize(term, opts);
    } catch (std::exception const&) {
      continue;
    }
    if (!optimized) continue;
    sequant::BinarizationOptions bopts;
    if (auto it = axes_map->find(optimized.get()); it != axes_map->end())
      bopts.node_batch_axes = it->second;
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    forest.push_back(sequant::binarize<EvalExprDryRun>(optimized, {}, bopts));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  }
  REQUIRE(!forest.empty());
  auto const block_of = [](sequant::Index const& ix) -> std::size_t {
    return ix.basis().base_key() == L"Κ" ? 256 : 16;
  };
  auto const rich = sequant::eval::compute_dag_boulevard(forest, *cm, block_of);
  auto const legality = sequant::eval::analyze_legality(rich, forest, policy);
  auto const ordered = sequant::eval::build_ordered_schedule(
      rich, legality, policy, std::initializer_list<std::wstring>{});
  REQUIRE(sequant::eval::well_formed(ordered));
  auto const sma = sequant::eval::compute_sliced_mode_assignment(ordered, rich);
  auto const vmap = sequant::eval::build_value_node_map(forest);

  sequant::eval::CellTableInputs in;
  in.ordered = &ordered;
  in.rich = &rich;
  in.sliced = &sma;
  in.sliced_modes_of = [&](std::size_t vid) {
    auto const it = vmap.find(sequant::eval::value_key_of(rich.cells[vid]));
    REQUIRE(it != vmap.end());
    return sequant::eval::detail::home_modes_in_cell_frame(rich, vid,
                                                           *it->second);
  };
  in.volatile_of = [&](std::size_t vid) {
    auto const it = vmap.find(sequant::eval::value_key_of(rich.cells[vid]));
    return it != vmap.end() &&
           sequant::subtree_any(*it->second, [&](auto const& n) {
             return n.leaf() && n->is_tensor() &&
                    n->as_tensor().label() == L"t";
           });
  };
  in.operands_of = orderedexec_per_leg_operands(rich, vmap);
  auto const table = sequant::eval::build_cell_table(in);

  // Disk eligibility (eval::disk_eligible_cells) on a batched table: only a
  // whole, complete cell at the root scope that others read qualifies, never
  // one assembled by summation and never an amplitude.
  {
    auto const eligible =
        sequant::eval::disk_eligible_cells(table, [&](std::size_t vid) {
          auto it = vmap.find(rich.cells[vid].hash);
          return it != vmap.end() && it->second->leaf() &&
                 (*it->second)->is_tensor() &&
                 (*it->second)->as_tensor().label() == L"t";
        });
    REQUIRE(eligible.size() == table.cells.size());
    std::vector<char> read(table.cells.size(), 0);
    for (auto const& r : table.reads)
      if (r.source != r.consumer) read[r.source] = 1;
    std::size_t n_eligible = 0, n_leaf = 0, n_scatter = 0, n_build = 0;
    std::size_t n_sum_at_root = 0, n_in_loops = 0;
    bool all_whole_at_root = true, none_summed = true, all_read = true,
         no_amplitude = true;
    for (std::size_t c = 0; c < table.cells.size(); ++c) {
      auto const& cell = table.cells[c];
      using PK = sequant::eval::ProductionKind;
      bool const summed =
          cell.production.kind == PK::Assemble &&
          cell.production.assemble == sequant::eval::AssembleKind::Sum;
      if (!cell.scope.path.empty()) ++n_in_loops;
      if (summed && cell.scope.path.empty()) ++n_sum_at_root;
      if (!eligible[c]) continue;
      ++n_eligible;
      all_whole_at_root = all_whole_at_root && cell.scope.path.empty() &&
                          cell.sliced.empty() && cell.partial_over.empty();
      none_summed = none_summed && !summed;
      all_read = all_read && read[c];
      if (cell.production.kind == PK::Leaf) {
        ++n_leaf;
        auto it = vmap.find(rich.cells[cell.value_id].hash);
        no_amplitude =
            no_amplitude && !(it != vmap.end() && (*it->second)->is_tensor() &&
                              (*it->second)->as_tensor().label() == L"t");
      } else if (cell.production.kind == PK::Assemble)
        ++n_scatter;
      else
        ++n_build;
    }
    CHECK(all_whole_at_root);
    CHECK(none_summed);
    CHECK(all_read);
    CHECK(no_amplitude);
    CHECK(n_eligible > 0);
    CHECK(n_leaf > 0);
    // the table does have cells the rule must turn away
    CHECK(n_in_loops > 0);
    CHECK(n_eligible < table.cells.size());
    INFO("eligible " << n_eligible << " of " << table.cells.size()
                     << " cells: leaf " << n_leaf << ", built " << n_build
                     << ", scatter-assembled " << n_scatter
                     << "; sum-assembled at root (not eligible) "
                     << n_sum_at_root);
    CHECK(true);
  }

  // one Build cell per BuildStep, plus one implicit Build cell per output
  // entry (b, ovid) whose value has no BuildStep of its own in b and no
  // direct child block of b that already lists ovid among its own outputs
  // (a nested escape, whose own Build/Assemble already covers it); one
  // Assemble per output entry; Leaf cells.
  std::size_t builds = 0, outputs = 0, implicit = 0;
  std::size_t scatter_outputs = 0, blocks_with_sum_output = 0;
  std::function<void(sequant::eval::ScopeBlock const&)> count =
      [&](sequant::eval::ScopeBlock const& b) {
        std::unordered_set<std::size_t> own_builds, child_outputs;
        for (auto const& st : b.steps) {
          if (auto const* bs =
                  std::get_if<sequant::eval::BuildStep>(&st.value)) {
            ++builds;
            own_builds.insert(bs->value_id);
          } else {
            auto const& child = std::get<sequant::eval::ScopeBlock>(st.value);
            for (auto const& [cvid, ckind] : child.outputs)
              child_outputs.insert(cvid);
            count(child);
          }
        }
        outputs += b.outputs.size();
        bool has_sum_output = false;
        for (auto const& [ovid, okind] : b.outputs) {
          if (!own_builds.count(ovid) && !child_outputs.count(ovid)) ++implicit;
          if (okind == sequant::eval::OutputKind::AccumulateScatter)
            ++scatter_outputs;
          if (okind == sequant::eval::OutputKind::AccumulateSum)
            has_sum_output = true;
        }
        if (has_sum_output) ++blocks_with_sum_output;
      };
  count(ordered.root);
  std::size_t nb = 0, na = 0, nl = 0;
  for (auto const& c : table.cells) {
    if (c.production.kind == sequant::eval::ProductionKind::Build) ++nb;
    if (c.production.kind == sequant::eval::ProductionKind::Assemble) ++na;
    if (c.production.kind == sequant::eval::ProductionKind::Leaf) ++nl;
  }
  CHECK(nb == builds + implicit);
  CHECK(na == outputs);
  CHECK(nl > 0);
  // non-vacuous: the walk actually exercises sliced Build cells, Scatter
  // assembly with a real scatter map (when the tree has any Scatter output
  // at all), and partial-sum Build cells (at least one per block with a Sum
  // output).
  std::size_t n_sliced_builds = 0, n_scatter_with_map = 0,
              n_partial_over_builds = 0;
  for (auto const& c : table.cells) {
    if (c.production.kind == sequant::eval::ProductionKind::Build) {
      if (!c.sliced.empty()) ++n_sliced_builds;
      if (!c.partial_over.empty()) ++n_partial_over_builds;
    }
    if (c.production.kind == sequant::eval::ProductionKind::Assemble &&
        c.production.assemble == sequant::eval::AssembleKind::Scatter &&
        !c.production.scatter_map.empty())
      ++n_scatter_with_map;
  }
  CHECK(n_sliced_builds > 0);
  if (scatter_outputs > 0) CHECK(n_scatter_with_map > 0);
  CHECK(n_partial_over_builds >= blocks_with_sum_output);
  // A partial-sum Build exists iff the schedule realizes a batched reduction;
  // whether the DP slices a contracted mode here is its cost decision (the
  // bound-persistence weight, cost_model.hpp charge_bound_persistence, made
  // slicing a persistent subtree expensive), not this fixture's to pin.
  if (blocks_with_sum_output > 0) CHECK(n_partial_over_builds > 0);
  // every Assemble encloses its source strictly, assembles a form of its
  // OWN value, and (for a Sum) the source records the closing instance as
  // partial-summed over; every Build cell's sliced entries name enclosing
  // instances of its own scope.
  for (auto const& c : table.cells) {
    if (c.production.kind == sequant::eval::ProductionKind::Assemble) {
      auto const& s = table.cells[c.production.source];
      CHECK(c.scope.encloses(s.scope));
      // STRICT enclosure, not "exactly one level deeper": an escape chain may
      // SKIP a level the value is invariant to, so an Assemble's source can
      // sit more than one level inside it.
      CHECK(s.scope.path.size() > c.scope.path.size());
      CHECK(s.value_id == c.value_id);
      if (c.production.assemble == sequant::eval::AssembleKind::Sum) {
        auto const& closing = s.scope.path.back().first;
        bool found = false;
        for (auto const& k : s.partial_over)
          if (k.depth == closing.depth && k.loop_slot == closing.loop_slot)
            found = true;
        CHECK(found);
      }
    }
    if (c.production.kind == sequant::eval::ProductionKind::Build)
      for (auto const& [pos, k] : c.sliced) {
        bool enclosing = false;
        for (auto const& [pk, lat] : c.scope.path)
          if (pk.depth == k.depth && pk.loop_slot == k.loop_slot)
            enclosing = true;
        CHECK(enclosing);
      }
  }
  // every sliced mode resolved to an enclosing loop instance
  for (auto const& [cid, pos] : table.unresolved)
    UNSCOPED_INFO("[unresolved] cell#" << cid << " position " << pos
                                       << " (value "
                                       << table.cells[cid].value_id << ")");
  CHECK(table.unresolved.empty());

  // reads: exactly one per LEG of a consumer Build cell's production tree --
  // counted from the SAME per-leg source the builder consumed, so a consumer
  // whose two legs read one value contributes two. The de-duplicated
  // dependency graph is the lower bound: one read per distinct (consumer,
  // operand) pair.
  std::size_t edges = 0, distinct_pairs = 0, double_leg_consumers = 0;
  for (auto const& c : table.cells)
    if (c.production.kind == sequant::eval::ProductionKind::Build) {
      auto const ops = in.operands_of(c.value_id);
      edges += ops.size();
      std::unordered_set<std::size_t> distinct(ops.begin(), ops.end());
      distinct_pairs += distinct.size();
      if (distinct.size() < ops.size()) ++double_leg_consumers;
    }
  CHECK(table.reads.size() == edges);
  CHECK(table.reads.size() >= distinct_pairs);
  UNSCOPED_INFO("reads " << table.reads.size()
                         << ", distinct (consumer, "
                            "operand) pairs "
                         << distinct_pairs
                         << ", consumers reading one value "
                            "on both legs "
                         << double_leg_consumers);
  CHECK(double_leg_consumers > 0);
  for (auto const& r : table.reads) {
    REQUIRE(r.source < table.cells.size());
    CHECK(table.cells[r.source].value_id == r.operand_value_id);
    // a declared slice never binds an instance the source is already sliced by
    for (auto const& [p, k] : r.slice)
      for (auto const& [sp, sk] : table.cells[r.source].sliced)
        CHECK_FALSE(
            (sp == p && sk.depth == k.depth && sk.loop_slot == k.loop_slot));
  }
  // residency flags: both kinds occur, and each means what it says.
  //
  // Persistence is the FRONTIER of the invariant region (TableCell::
  // persistent, detail::apply_persistence_frontier): the CANDIDATES are the
  // cells carrying no volatile leaf and bound to no enclosing loop, and a
  // candidate stays persistent only if some CONSUMER of it is volatile, or it
  // has no consumer at all (a forest root). Consumers are counted by SOURCE
  // CELL -- the reads sourcing the cell, plus the Assembles sourcing it --
  // exactly the edge set the runtime's cache-halt closure walks.
  std::size_t const n_cells = table.cells.size();
  std::vector<char> has_consumer(n_cells, 0), has_volatile_consumer(n_cells, 0);
  {
    auto const note = [&](std::size_t source, std::size_t consumer) {
      has_consumer[source] = 1;
      if (in.volatile_of(table.cells[consumer].value_id))
        has_volatile_consumer[source] = 1;
    };
    for (auto const& r : table.reads) note(r.source, r.consumer);
    for (std::size_t c = 0; c < n_cells; ++c)
      if (table.cells[c].production.kind ==
          sequant::eval::ProductionKind::Assemble)
        note(table.cells[c].production.source, c);
  }
  std::size_t n_persistent_candidates = 0;
  for (auto const& c : table.cells)
    if (!in.volatile_of(c.value_id) &&
        sequant::eval::detail::bound_instances(c).empty())
      ++n_persistent_candidates;

  std::size_t n_persistent = 0, n_produce_if_absent = 0;
  for (std::size_t cid = 0; cid < n_cells; ++cid) {
    auto const& c = table.cells[cid];
    if (c.persistent) {
      ++n_persistent;
      // cross-evaluation invariance: bound to no loop instance, no volatile
      // leaf underneath
      CHECK(sequant::eval::detail::bound_instances(c).empty());
      CHECK_FALSE(in.volatile_of(c.value_id));
      // ... and a reader on a LATER evaluation: a volatile consumer, or no
      // consumer at all. Without this, a whole invariant sub-DAG whose every
      // consumer is itself skipped on the warm evaluation would be held in
      // the persistent value store for the life of the cache handle.
      CHECK((has_volatile_consumer[cid] || !has_consumer[cid]));
    }
    if (c.produce_if_absent) {
      ++n_produce_if_absent;
      // first-visit production only makes sense inside a loop
      CHECK_FALSE(c.scope.path.empty());
    }
    // a cell bound to the innermost loop of its own scope is rebuilt every
    // batch of that loop, never reused across visits
    if (c.production.kind == sequant::eval::ProductionKind::Build &&
        !c.scope.path.empty()) {
      bool bound_innermost = false;
      for (auto const& k : sequant::eval::detail::bound_instances(c))
        if (k.depth == c.scope.path.back().first.depth &&
            k.loop_slot == c.scope.path.back().first.loop_slot)
          bound_innermost = true;
      if (bound_innermost) CHECK_FALSE(c.produce_if_absent);
    }
  }
  CHECK(n_persistent > 0);
  CHECK(n_produce_if_absent > 0);
  // The frontier is a strict subset of the candidates on this fixture: the
  // invariant region really does run deeper than one level here, so the
  // demotion has something to do (and the numbers are reported so a change in
  // either is visible).
  WARN("persistent cells " << n_persistent << " of " << n_persistent_candidates
                           << " candidates (no volatile leaf, bound to no "
                              "enclosing loop), out of "
                           << n_cells << " cells");
  CHECK(n_persistent <= n_persistent_candidates);
  CHECK(n_persistent < n_persistent_candidates);

  // Validate the derived table once; reuse the same violations both for the
  // life-rule count and the final full-table check.
  auto const violations =
      sequant::eval::validate_cell_table(table, ordered.root);
  std::size_t life_violations = 0;
  for (auto const& v : violations)
    if (v.rule == "life") ++life_violations;
  CHECK(life_violations == 0);
  for (auto const& v : violations)
    UNSCOPED_INFO("[" << v.rule << "] " << v.what);
  REQUIRE(violations.empty());
}
#endif  // !defined(SEQUANT_SKIP_LONG_TESTS)

// ===========================================================================
// The configuration mirrored from a real input, set DIRECTLY here (no
// environment variable), uses a fixed peak budget of 25e9, distinct from the
// default structural case's occupancy-scaled budget. Two budget-sensitive
// schedule shapes of interest are:
//   (1) an escape chain that SKIPS a level the value is invariant to (the
//       Assemble's source sits more than one level deeper), and
//   (2) a member MATERIALIZED across the forced loop split: built in its home
//       block for its in-nest readers AND escaped out of it for the other
//       pass, so the value has a Build cell and an Assemble cell at a
//       strictly shallower scope.
// Their occurrence depends on the optimizer's loop placement and value
// identity; the diagnostics below report them rather than require both shapes.
// The dedicated [per-nest-split] fixtures pin mixed-pass materialization.
// The objective is the same enumerator the [w20-auxocc-walk] fixture's
// SEQUANT_UT_OBJECTIVE=dense_time_space_batched override selects
// (DenseTimeSpaceBatched -- also its default).
// This case derives and validates the cell table, then RUNS the strict
// dry-run executor.
// It exercises the mirrored configuration in every suite that enables long
// tests, without requiring the [w20-auxocc-walk] environment overrides.
// ===========================================================================
// Minutes-long under ASan/valgrind; see tests/unit/CMakeLists.txt.
#ifndef SEQUANT_SKIP_LONG_TESTS
TEST_CASE("ordered-mirrored-strict-walk", "[ordered][cell_table]") {
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;
  using Node = EvalNodeDryRun;
  auto ctx_resetter = sequant::tests::scoped_csv_ccsd_context();

  auto const body =
      orderedexec_witness_slurp(std::string(SEQUANT_UNIT_TESTS_SOURCE_DIR) +
                                "/data/csv_ccsd_doubles_residual_df.txt");
  REQUIRE(!body.empty());
  std::string line = body;
  if (auto nl = line.find('\n'); nl != std::string::npos)
    line = line.substr(0, nl);
  auto expr = sequant::deserialize<sequant::ExprPtr>(line);
  REQUIRE(expr->is<sequant::Sum>());
  auto const& summands = expr->as<sequant::Sum>().summands();
  auto regime = orderedexec_witness_df_regime(kOrderedExecWater20_pVDZF12);
  auto cm = std::make_shared<sequant::eval::dryrun::CostModel const>(regime);
  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = [](sequant::Index const& ix) {
    return ix.basis().base_key() == L"Κ";
  };
  policy.is_batchable_external_index = [](sequant::Index const& ix) {
    auto const reg = sequant::get_default_context().index_basis_registry();
    return reg && ix.space() && reg->is_pure_occupied(ix.space());
  };
  policy.batch_spectator_indices = true;
  policy.batch_target_size = [](sequant::Index const& ix) -> std::size_t {
    return ix.basis().base_key() == L"Κ" ? 256 : 16;
  };
  policy.is_volatile_leaf = [](sequant::Tensor const& t) {
    return t.label() == L"t";
  };
  policy.accumulation_factor = 1.0;
  policy.persistent_only = false;
  // THE mirrored setting (the walk fixture reads it from
  // SEQUANT_UT_PEAK_THRESHOLD; here it is set directly).
  policy.peak_threshold = 25e9;
  policy.infeasible_is_error = false;  // may be over budget
  auto axes_map = std::make_shared<std::unordered_map<
      sequant::Expr const*,
      sequant::container::vector<sequant::NodeBatchAnnotation>>>();
  sequant::OptimizeOptions opts;
  opts.objective_function = sequant::ObjectiveFunction::DenseTimeSpaceBatched;
  opts.idx_to_extent = regime.idx_to_extent();
  opts.inner_pow = regime.inner_pow_fn();
  opts.batch_policy = policy;
  opts.volatile_weight = 20.0;
  opts.roofline.machine_balance = 200.0;
  opts.roofline.fast_mem_elems = 1000000.0;
  opts.term_batch_axes = axes_map;
  std::vector<Node> forest;
  for (auto const& s : summands) {
    sequant::ExprPtr const term = orderedexec_witness_flatten_product(s);
    if (!term) continue;
    sequant::ExprPtr optimized;
    try {
      optimized = sequant::optimize(term, opts);
    } catch (std::exception const&) {
      continue;
    }
    if (!optimized) continue;
    sequant::BinarizationOptions bopts;
    if (auto it = axes_map->find(optimized.get()); it != axes_map->end())
      bopts.node_batch_axes = it->second;
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    forest.push_back(sequant::binarize<EvalExprDryRun>(optimized, {}, bopts));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  }
  REQUIRE(!forest.empty());
  auto const block_of = [](sequant::Index const& ix) -> std::size_t {
    return ix.basis().base_key() == L"Κ" ? 256 : 16;
  };
  auto const rich = sequant::eval::compute_dag_boulevard(forest, *cm, block_of);
  auto const legality = sequant::eval::analyze_legality(rich, forest, policy);
  auto const ordered = sequant::eval::build_ordered_schedule(
      rich, legality, policy, std::initializer_list<std::wstring>{});
  REQUIRE(sequant::eval::well_formed(ordered));
  auto const sma = sequant::eval::compute_sliced_mode_assignment(ordered, rich);
  auto const vmap = sequant::eval::build_value_node_map(forest);
  // Use the same real per-loop batch counts as the executor.
  auto aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);

  sequant::eval::CellTableInputs in;
  in.ordered = &ordered;
  in.rich = &rich;
  in.sliced = &sma;
  in.sliced_modes_of = [&](std::size_t vid) {
    auto const it = vmap.find(sequant::eval::value_key_of(rich.cells[vid]));
    REQUIRE(it != vmap.end());
    return sequant::eval::detail::home_modes_in_cell_frame(rich, vid,
                                                           *it->second);
  };
  in.volatile_of = [&](std::size_t vid) {
    auto const it = vmap.find(sequant::eval::value_key_of(rich.cells[vid]));
    return it != vmap.end() &&
           sequant::subtree_any(*it->second, [&](auto const& n) {
             return n.leaf() && n->is_tensor() &&
                    n->as_tensor().label() == L"t";
           });
  };
  in.operands_of = orderedexec_per_leg_operands(rich, vmap);
  auto const table = sequant::eval::build_cell_table(in);

  auto const violations2 =
      sequant::eval::validate_cell_table(table, ordered.root);
  for (auto const& v : violations2)
    UNSCOPED_INFO("[" << v.rule << "] " << v.what);
  for (auto const& [cid, pos] : table.unresolved)
    UNSCOPED_INFO("[unresolved] cell#" << cid << " position " << pos
                                       << " (value "
                                       << table.cells[cid].value_id << ")");
  REQUIRE(violations2.empty());
  REQUIRE(table.unresolved.empty());

  // (1) escape chains that SKIP a level: the Assemble's source sits two or
  // more levels deeper than the Assemble itself. Whether any exist is a
  // property of where the DP opens the external loops on this input (with
  // DP-chosen external opens there may be none), so report rather than
  // require.
  std::size_t level_skipping_chains = 0;
  for (auto const& c : table.cells)
    if (c.production.kind == sequant::eval::ProductionKind::Assemble &&
        table.cells[c.production.source].scope.path.size() >=
            c.scope.path.size() + 2)
      ++level_skipping_chains;
  WARN("level_skipping_chains = " << level_skipping_chains);

  // (2) at least one Build cell's value also has an Assemble cell at a strictly
  // shallower scope. This TABLE shape is necessary but not sufficient for a
  // member MATERIALIZED across the forced split, since the implicit per-batch
  // Build the builder synthesizes for an ordinary escape matches it too.
  std::size_t build_with_shallower_assemble = 0;
  for (auto const& b : table.cells) {
    if (b.production.kind != sequant::eval::ProductionKind::Build) continue;
    for (auto const& a : table.cells)
      if (a.production.kind == sequant::eval::ProductionKind::Assemble &&
          a.value_id == b.value_id &&
          a.scope.path.size() < b.scope.path.size()) {
        ++build_with_shallower_assemble;
        break;
      }
  }
  CHECK(build_with_shallower_assemble > 0);

  // The unambiguous witness is in the SCHEDULE: one block that BOTH holds a
  // BuildStep for a value AND lists that same value among its outputs. Only
  // the mixed-pass materialization emits that shape.
  std::size_t built_and_escaped_here = 0;
  std::function<void(sequant::eval::ScopeBlock const&)> scan =
      [&](sequant::eval::ScopeBlock const& b) {
        std::unordered_set<std::size_t> own;
        for (auto const& st : b.steps) {
          if (auto const* bs = std::get_if<sequant::eval::BuildStep>(&st.value))
            own.insert(bs->value_id);
          else
            scan(std::get<sequant::eval::ScopeBlock>(st.value));
        }
        for (auto const& [ovid, kind] : b.outputs) {
          (void)kind;
          if (own.count(ovid)) ++built_and_escaped_here;
        }
      };
  scan(ordered.root);
  // Under value identity ("Loop identity and value identity") the water-20
  // mirrored schedule no longer materializes a member across a split: the
  // later-pass reader of a nest-homed value was a merged-frame occurrence,
  // now its own value in its own nest. The mixed-pass shape stays pinned by
  // the [per-nest-split] fixtures; here it is reported, not required.
  WARN("built_and_escaped_here = " << built_and_escaped_here);

  // Explicit value cells: the input-mirrored configuration is EXECUTED, not
  // merely validated. The static gate above proves the table is well formed;
  // only a run proves the executor can walk the resulting schedule, including
  // level-skipping escape chains and materialized members when present.
  // Reuse the forest and schedule validated above (peak threshold 25e9 and
  // the batched time-then-space objective, set directly rather than through
  // the environment), then run the strict dry-run walk the default fixture
  // uses: range/lobound checks in the backend plus the cache-fill-once
  // tripwire. The [w20-auxocc-walk] fixture retains its environment-driven
  // mirroring; this case makes the mirrored RUN part of every suite enabling
  // long tests.
  using annot_t = std::remove_cvref_t<decltype(forest.front()->annot())>;
  annot_t const layout{};
  sequant::eval::dryrun::DryRunLeafEvaluator const yield{cm};
  std::function<std::size_t(sequant::Index const&)> const target =
      [](sequant::Index const& ix) -> std::size_t {
    return ix.basis().base_key() == L"Κ" ? 256 : 16;
  };
  std::function<bool(Node const&)> const is_volatile_node =
      [p = policy.is_volatile_leaf](Node const& n) -> bool {
    if (!n.leaf() || !n->is_tensor()) return false;
    return p && p(n->as_tensor());
  };

  auto& logger = sequant::Logger::instance();
  auto const prev_level = logger.eval.level;
  logger.eval.level = 0;
  auto ordered_cache = sequant::cache_manager(forest);
  ordered_cache.set_array_ops(&aops);

  // Per-instance override; see [block-skip]'s note on the env latch.
  ordered_cache.set_strict_fill_once(true);
  REQUIRE_NOTHROW(sequant::eval::evaluate_ordered_schedule<sequant::Trace::Off>(
      forest, ordered, rich, layout, yield, ordered_cache, target, {},
      is_volatile_node));

  logger.eval.level = prev_level;
}
#endif  // !defined(SEQUANT_SKIP_LONG_TESTS)

#ifndef SEQUANT_SKIP_LONG_TESTS
// ===========================================================================
// Diagnostic-only dump:
// characterize, on the mirrored w20 configuration, the values that the
// earlier table builder and schedule builder mis-handled -- where each is
// built or escaped, and who consumes it and where. Those gaps are FIXED: the
// mirrored configuration now derives a table that validates clean (see the
// unconditional gate block in the [w20-auxocc-walk] case, and the
// mirrored execution case, which asserts it without any environment variable).
// This case is kept as the shape characterization behind the fix.
// Run with the mirrored environment
// (SEQUANT_UT_PEAK_THRESHOLD=25e9,
// SEQUANT_UT_OBJECTIVE=dense_time_space_batched) to see the report on
// stderr. The watched value ids are only meaningful under that mirrored
// configuration.
// ===========================================================================
TEST_CASE("mirrored-w20-mixed-pass-dump",
          "[cell_table][ordered][mixed-pass-dump]") {
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;
  using Node = EvalNodeDryRun;

  auto ctx_resetter = sequant::tests::scoped_csv_ccsd_context();

  auto const body =
      orderedexec_witness_slurp(std::string(SEQUANT_UNIT_TESTS_SOURCE_DIR) +
                                "/data/csv_ccsd_doubles_residual_df.txt");
  REQUIRE(!body.empty());
  std::string line = body;
  if (auto nl = line.find('\n'); nl != std::string::npos)
    line = line.substr(0, nl);
  auto expr = sequant::deserialize<sequant::ExprPtr>(line);
  REQUIRE(static_cast<bool>(expr));
  REQUIRE(expr->is<sequant::Sum>());
  auto const& summands = expr->as<sequant::Sum>().summands();
  REQUIRE(!summands.empty());

  // FULL residual (all summands) to match the MPQC w20 run; overridable for
  // bisecting which term first breaks the walk.
  std::size_t nterms = summands.size();
  if (char const* nt = std::getenv("SEQUANT_UT_DRYRUN_NTERMS"))
    nterms = std::min<std::size_t>(summands.size(), std::atoll(nt));

  auto regime = orderedexec_witness_df_regime(kOrderedExecWater20_pVDZF12);
  auto cm = std::make_shared<sequant::eval::dryrun::CostModel const>(regime);

  // AUX+OCC: Κ batchable-contracted (aux), occ batchable-EXTERNAL; spectator
  // batching ON (make_csv_batch_policy, occ_target>0), so the DP opens the
  // external occ loop per node.
  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = [](sequant::Index const& ix) {
    return ix.basis().base_key() == L"Κ";
  };
  policy.is_batchable_external_index = [](sequant::Index const& ix) {
    auto const reg = sequant::get_default_context().index_basis_registry();
    return reg && ix.space() && reg->is_pure_occupied(ix.space());
  };
  policy.batch_spectator_indices = true;
  policy.batch_target_size = [](sequant::Index const& ix) -> std::size_t {
    return ix.basis().base_key() == L"Κ" ? 256 : 16;
  };
  policy.is_volatile_leaf = [](sequant::Tensor const& t) {
    return t.label() == L"t";
  };
  policy.accumulation_factor = 1.0;
  policy.persistent_only = false;
  policy.peak_threshold = 1e11;
  policy.infeasible_is_error = false;  // may be over budget
  // Mirror a specific MPQC input (z820 w20 csv-cck-diag.json: batch
  // peak_threshold 25e9, optimize objective dense_time_space) via env.
  if (char const* pt = std::getenv("SEQUANT_UT_PEAK_THRESHOLD"))
    policy.peak_threshold = std::atof(pt);
  policy.infeasible_is_error = false;  // may be over budget

  auto axes_map = std::make_shared<std::unordered_map<
      sequant::Expr const*,
      sequant::container::vector<sequant::NodeBatchAnnotation>>>();
  sequant::OptimizeOptions opts;
  opts.objective_function = sequant::ObjectiveFunction::DenseTimeSpaceBatched;
  if (char const* ob = std::getenv("SEQUANT_UT_OBJECTIVE")) {
    std::string const o{ob};
    if (o == "dense_time_space")
      opts.objective_function = sequant::ObjectiveFunction::DenseTimeSpace;
    else if (o == "dense_time_space_batched")
      opts.objective_function =
          sequant::ObjectiveFunction::DenseTimeSpaceBatched;
    else if (o == "dense_space_time")
      opts.objective_function = sequant::ObjectiveFunction::DenseSpaceTime;
    else if (o == "dense_space_time_batched")
      opts.objective_function =
          sequant::ObjectiveFunction::DenseSpaceTimeBatched;
  }
  opts.idx_to_extent = regime.idx_to_extent();
  opts.inner_pow = regime.inner_pow_fn();
  opts.batch_policy = policy;
  opts.volatile_weight = 20.0;
  opts.roofline.machine_balance = 200.0;
  opts.roofline.fast_mem_elems = 1000000.0;
  opts.term_batch_axes = axes_map;

  std::vector<Node> forest;
  for (std::size_t s = 0; s < nterms; ++s) {
    sequant::ExprPtr const term =
        orderedexec_witness_flatten_product(summands[s]);
    if (!term) continue;
    sequant::ExprPtr optimized;
    try {
      optimized = sequant::optimize(term, opts);
    } catch (std::exception const&) {
      continue;
    }
    if (!optimized) continue;
    sequant::BinarizationOptions bopts;
    if (auto it = axes_map->find(optimized.get()); it != axes_map->end())
      bopts.node_batch_axes = it->second;
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    forest.push_back(sequant::binarize<EvalExprDryRun>(optimized, {}, bopts));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  }
  REQUIRE(!forest.empty());

  auto const block_of = [](sequant::Index const& ix) -> std::size_t {
    return ix.basis().base_key() == L"Κ" ? 256 : 16;
  };
  auto const rich = sequant::eval::compute_dag_boulevard(forest, *cm, block_of);
  REQUIRE(!rich.cells.empty());

  auto const legality = sequant::eval::analyze_legality(rich, forest, policy);
  REQUIRE(legality.cells.size() == rich.cells.size());

  // MPQC passes an EMPTY mode_order (build_ordered_schedule derives the forced
  // split axes from the legality) -- match that.
  auto const ordered = sequant::eval::build_ordered_schedule(
      rich, legality, policy, std::initializer_list<std::wstring>{});
  REQUIRE(sequant::eval::well_formed(ordered));

  auto const g = sequant::eval::detail::ordered_schedule_dep_graph(rich);
  std::set<std::size_t> const watch = {45, 48, 197, 198};
  // (1) where each watched value is built or escaped
  std::function<void(sequant::eval::ScopeBlock const&, std::string)> walk =
      [&](sequant::eval::ScopeBlock const& b, std::string path) {
        path += "[d" + std::to_string(b.level.depth) + " s" +
                std::to_string(b.level.loop_slot) + " lat" +
                std::to_string(b.latitude_ordinal) + "]";
        for (auto const& st : b.steps) {
          if (auto const* bs =
                  std::get_if<sequant::eval::BuildStep>(&st.value)) {
            if (watch.count(bs->value_id))
              std::cerr << "BUILD v" << bs->value_id
                        << " hash=" << rich.cells[bs->value_id].hash % 100000u
                        << " at " << path << "\n";
          } else {
            walk(std::get<sequant::eval::ScopeBlock>(st.value), path);
          }
        }
        for (auto const& [ovid, kind] : b.outputs)
          if (watch.count(ovid))
            std::cerr << "OUTPUT v" << ovid
                      << " kind=" << static_cast<int>(kind) << " of " << path
                      << "\n";
      };
  walk(ordered.root, "");
  // (2) consumers of each watched value and where they are built
  std::unordered_map<std::size_t, std::string> built_at;
  std::function<void(sequant::eval::ScopeBlock const&, std::string)> index =
      [&](sequant::eval::ScopeBlock const& b, std::string path) {
        path += "[d" + std::to_string(b.level.depth) + " s" +
                std::to_string(b.level.loop_slot) + " lat" +
                std::to_string(b.latitude_ordinal) + "]";
        for (auto const& st : b.steps) {
          if (auto const* bs = std::get_if<sequant::eval::BuildStep>(&st.value))
            built_at[bs->value_id] = path;
          else
            index(std::get<sequant::eval::ScopeBlock>(st.value), path);
        }
        for (auto const& [ovid, kind] : b.outputs)
          built_at.try_emplace(ovid, path + "(output)");
      };
  index(ordered.root, "");
  for (std::size_t v : watch) {
    std::cerr << "v" << v << " hash=" << rich.cells[v].hash % 100000u
              << " leaf=" << rich.cells[v].is_leaf << " consumers:";
    if (auto it = g.consumers_of.find(v); it != g.consumers_of.end())
      for (std::size_t c : it->second)
        std::cerr << " v" << c << "@" << built_at[c];
    std::cerr << "\n  operands:";
    if (auto it = g.depends_on.find(v); it != g.depends_on.end())
      for (std::size_t o : it->second)
        std::cerr << " v" << o << "@" << built_at[o];
    std::cerr << "\n";
  }
  SUCCEED("characterization printed to stderr");
}
#endif  // !defined(SEQUANT_SKIP_LONG_TESTS)

// ===========================================================================
// Cache-halt across CC iterations: a Κ-free PERSISTENT composite (I(i,i;a,a),
// e.g. the 4-PNO-2-occ integral) built by contracting Κ between Κ-carrying
// prerequisites must be built ONCE (iteration 1) and reused thereafter, AND
// its Κ-carrying prerequisites (loop-local Transients of the {Κ} batch block
// that forms it) must NOT be re-formed on later iterations -- their only
// consumer, the composite, is already resident. This mirrors forest descent's
// "descent halts at a cache hit". The ordered executor's top-level needed_build
// gate already halts at resident nodes (excluding the prerequisites), but it
// was not threaded into run_ordered_contracted_block, so the batch block re-ran
// its Transients every iteration. Reuses the SAME water-20 fixture as the
// witness above.
// ===========================================================================
// Minutes-long under ASan/valgrind; see tests/unit/CMakeLists.txt.
#ifndef SEQUANT_SKIP_LONG_TESTS
TEST_CASE("ordered-cache-halt", "[ordered][cache-halt]") {
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;
  using Node = EvalNodeDryRun;

  auto ctx_resetter = sequant::tests::scoped_csv_ccsd_context();

  auto const body =
      orderedexec_witness_slurp(std::string(SEQUANT_UNIT_TESTS_SOURCE_DIR) +
                                "/data/csv_ccsd_doubles_residual_df.txt");
  REQUIRE(!body.empty());
  std::string firstline = body;
  if (auto nl = firstline.find('\n'); nl != std::string::npos)
    firstline = firstline.substr(0, nl);
  auto expr = sequant::deserialize<sequant::ExprPtr>(firstline);
  REQUIRE(static_cast<bool>(expr));
  REQUIRE(expr->is<sequant::Sum>());
  auto const& summands = expr->as<sequant::Sum>().summands();
  REQUIRE(!summands.empty());
  std::size_t nterms = std::min<std::size_t>(summands.size(), 40);
  if (char const* nt = std::getenv("SEQUANT_UT_DRYRUN_NTERMS"))
    nterms = std::min<std::size_t>(summands.size(), std::atoll(nt));

  auto regime = orderedexec_witness_df_regime(kOrderedExecWater20_pVDZF12);
  auto cm = std::make_shared<sequant::eval::dryrun::CostModel const>(regime);

  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = [](sequant::Index const& ix) {
    return ix.basis().base_key() == L"Κ";
  };
  policy.is_batchable_external_index = [](sequant::Index const&) {
    return false;
  };
  policy.batch_spectator_indices = false;
  policy.batch_target_size = [](sequant::Index const&) -> std::size_t {
    return 256;
  };
  policy.is_volatile_leaf = [](sequant::Tensor const& t) {
    return t.label() == L"t";
  };
  policy.accumulation_factor = 1.0;
  policy.persistent_only = false;
  policy.peak_threshold = 1e11;
  policy.infeasible_is_error = false;  // may be over budget

  auto axes_map = std::make_shared<std::unordered_map<
      sequant::Expr const*,
      sequant::container::vector<sequant::NodeBatchAnnotation>>>();
  sequant::OptimizeOptions opts;
  opts.objective_function = sequant::ObjectiveFunction::DenseTimeSpaceBatched;
  opts.idx_to_extent = regime.idx_to_extent();
  opts.inner_pow = regime.inner_pow_fn();
  opts.batch_policy = policy;
  opts.volatile_weight = 20.0;
  opts.roofline.machine_balance = 200.0;
  opts.roofline.fast_mem_elems = 1000000.0;
  opts.term_batch_axes = axes_map;

  std::vector<Node> forest;
  for (std::size_t s = 0; s < nterms; ++s) {
    sequant::ExprPtr const term =
        orderedexec_witness_flatten_product(summands[s]);
    if (!term) continue;
    sequant::ExprPtr optimized;
    try {
      optimized = sequant::optimize(term, opts);
    } catch (std::exception const&) {
      continue;
    }
    if (!optimized) continue;
    sequant::BinarizationOptions bopts;
    if (auto it = axes_map->find(optimized.get()); it != axes_map->end())
      bopts.node_batch_axes = it->second;
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    forest.push_back(sequant::binarize<EvalExprDryRun>(optimized, {}, bopts));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  }
  REQUIRE(!forest.empty());

  auto const block_of = [](sequant::Index const&) -> std::size_t {
    return 256;
  };
  auto const rich = sequant::eval::compute_dag_boulevard(forest, *cm, block_of);
  REQUIRE(!rich.cells.empty());
  auto const vmap = sequant::eval::build_value_node_map(forest);

  using annot_t = std::remove_cvref_t<decltype(forest.front()->annot())>;
  annot_t const layout{};
  sequant::eval::dryrun::DryRunLeafEvaluator const yield{cm};
  std::function<std::size_t(sequant::Index const&)> const target =
      [](sequant::Index const&) -> std::size_t { return 256; };

  auto& logger = sequant::Logger::instance();
  auto const prev_level = logger.eval.level;
  auto* const prev_stream = logger.eval.stream;
  logger.eval.level = 1;  // arms tally_build
  std::ostringstream sink;
  logger.eval.stream = &sink;

  auto const legality = sequant::eval::analyze_legality(rich, forest, policy);
  auto const ordered =
      sequant::eval::build_ordered_schedule(rich, legality, policy, {L"Κ"});
  REQUIRE(sequant::eval::well_formed(ordered));

  std::function<bool(Node const&)> const is_volatile_node =
      [p = policy.is_volatile_leaf](Node const& n) -> bool {
    if (!n.leaf() || !n->is_tensor()) return false;
    return p && p(n->as_tensor());
  };

  // The volatility-aware overload stamps the persistence classification the
  // executor reads when homing (MPQC's build_cache_manager path).
  auto cache = sequant::cache_manager(forest, is_volatile_node, 2);
  auto aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);
  cache.set_array_ops(&aops);
  cache.set_recompute_tally_enabled(true);

  auto run_iter = [&]() {
    try {
      (void)sequant::eval::evaluate_ordered_schedule<sequant::Trace::On>(
          forest, ordered, rich, layout, yield, cache, target, {},
          is_volatile_node);
    } catch (std::exception const& e) {
      FAIL("ordered evaluate threw: " << e.what());
    }
  };

  // Iteration 1 builds everything and homes persistent (Κ-invariant)
  // composites.
  run_iter();

  // Persistence is the TABLE's own classification (no volatile leaf,
  // bound to no loop instance) and lives in the cache handle's cross-call
  // PersistentValueStore, which the cell registry publishes to on every
  // production of such a cell and seeds itself from at the next call's entry.
  // So the composites that must not be re-formed are exactly the ones the
  // store now holds -- collect them and their iteration-1 build counts.
  auto const& store = cache.persistent_values();
  REQUIRE(store.size() > 0);  // iteration 1 actually filled the store
  // Node POINTERS (see ValueNodeMap): `forest` is a local of this test case
  // declared above and outlives this vector, so there is no reason to
  // deep-copy a subtree per entry.
  std::vector<std::pair<Node const*, std::size_t>> persistent_b1;
  for (auto const& vc : rich.cells) {
    auto const it = vmap.find(sequant::eval::value_key_of(vc));
    if (it == vmap.end() || it->second->leaf()) continue;
    if (!store.holds(vc.hash)) continue;
    persistent_b1.emplace_back(
        it->second,
        orderedexec_builds_of(cache.recompute_tally(), *it->second));
  }
  REQUIRE(
      !persistent_b1.empty());  // fixture actually has persistent composites
  {
    // One specific known-persistent value, held by its own canonical hash:
    // the composite is genuinely batch-invariant (carries no volatile leaf),
    // which is what makes it eligible to survive between evaluations at all.
    Node const& known = *persistent_b1.front().first;
    CHECK(store.holds(known->hash_value()));
    CHECK_FALSE(sequant::subtree_any(known, is_volatile_node));
  }

  cache.reset();
  // reset() leaves the persistent store alone by design -- that is what makes
  // the next evaluation's seeding (and so the cache-halt below) possible.
  CHECK(store.size() > 0);

  // Replicate the executor's cache-halt skip set (ordered_cache_halt_skip:
  // a cell is skipped when it is persistent and already held, or when every
  // consumer of its value is skipped) projected onto the value DAG, which is
  // what this fixture can observe: descend from the roots and halt at any
  // value the store holds -- a value the descent never reaches is one whose
  // every consumer chain was cut by a held persistent, i.e. skipped. A
  // NON-LEAF BuildStep inside a {Κ} ScopeBlock whose node is NOT in this set
  // is a DEAD prerequisite -- it must not be re-formed in iteration 2.
  sequant::container::set<std::size_t> needed;
  {
    // POINTERS into `forest` (a local declared above, which outlives this
    // walk): both the stack and `Node const n = stack.back()` deep-copied a
    // whole subtree per entry, which is O(nodes x subtree) for the walk.
    sequant::container::svector<Node const*> stack;
    sequant::container::set<std::size_t> visited;
    for (auto const& n : forest) stack.push_back(&n);
    while (!stack.empty()) {
      Node const& n = *stack.back();
      stack.pop_back();
      if (n.leaf()) continue;
      if (!visited.insert(n->hash_value()).second) continue;
      if (store.holds(n->hash_value())) continue;  // held: read, do not descend
      needed.insert(n->hash_value());
      stack.push_back(&n.left());
      stack.push_back(&n.right());
    }
  }
  // A pointer into `forest` (which outlives it), not a subtree copy.
  Node const* dead_transient = nullptr;  // a dead {Κ}-block Transient, if any
  std::size_t n_Kblocks = 0;
  {
    std::function<void(sequant::eval::ScopeBlock const&, bool)> scan =
        [&](sequant::eval::ScopeBlock const& b, bool inK) {
          bool const here = inK || b.axis.basis().base_key() == L"Κ";
          if (b.axis.basis().base_key() == L"Κ") ++n_Kblocks;
          if (here)
            for (auto const& s : b.steps)
              if (auto const* bs =
                      std::get_if<sequant::eval::BuildStep>(&s.value)) {
                auto const it2 = vmap.find(
                    sequant::eval::value_key_of(rich.cells[bs->value_id]));
                if (it2 != vmap.end() && !it2->second->leaf() &&
                    !needed.count(rich.cells[bs->value_id].hash) &&
                    !dead_transient)
                  dead_transient = it2->second;
              }
          for (auto const& s : b.steps)
            if (auto const* ch =
                    std::get_if<sequant::eval::ScopeBlock>(&s.value))
              scan(*ch, here);
        };
    scan(ordered.root, false);
  }
  std::size_t const b1_dead =
      dead_transient
          ? orderedexec_builds_of(cache.recompute_tally(), *dead_transient)
          : 0;

  // Iteration 2: resident persistents are reused; dead prerequisites skipped.
  run_iter();

  logger.eval.level = prev_level;
  logger.eval.stream = prev_stream;

  // SAFETY invariant (guards the fix): no persistent composite is re-formed in
  // iteration 2 -- its build count is frozen at the iteration-1 value.
  for (auto const& [node, b1] : persistent_b1) {
    std::size_t const b2 =
        orderedexec_builds_of(cache.recompute_tally(), *node);
    CHECK(b2 == b1);
  }

  // Every cell is let go where the schedule places its last reader, whether
  // or not that reader ran (see ReleasePlan): so when the walk is over, the
  // ONLY things the registry is still holding are the cells that are held ON
  // PURPOSE -- the persistent ones (they survive into the next evaluation)
  // and the forest roots (just handed to the caller as pre_results).
  // Anything else would be a non-persistent intermediate that pins its
  // memory for the rest of the evaluation.
  {
    auto const res = sequant::eval::detail::ordered_last_registry_residency();
    INFO("registry residency after iteration 2: live="
         << res.live << " persistent=" << res.persistent
         << " roots=" << res.roots);
    CHECK(res.persistent > 0);  // the fixture really does have persistents
    CHECK(res.live == res.persistent + res.roots);
  }

  WARN("Kblocks=" << n_Kblocks
                  << " dead_transient_found=" << (dead_transient != nullptr));
  if (dead_transient) {
    // IMPROVEMENT invariant: a batch-block prerequisite that feeds only a
    // now-resident persistent composite is NOT re-formed in iteration 2.
    std::size_t const b2_dead =
        orderedexec_builds_of(cache.recompute_tally(), *dead_transient);
    CHECK(b2_dead == b1_dead);
  }
}
#endif  // !defined(SEQUANT_SKIP_LONG_TESTS)

#ifndef SEQUANT_SKIP_LONG_TESTS
// ===========================================================================
// dryrun-2iter-report (a report, not a strict gate): a 2-ITERATION
// dry-run cost report -- iter 1 (cold cache) vs iter 2 (warm cache: persistent
// composites resident + the needed_build cache-halt active) -- of builds /
// FLOPs / peak, for BOTH forest descent and the ordered/DAG executor, at w20
// residual scale (ALL terms by default). Locally predicts the cache-halt fix's
// steady-state benefit without an Owl run.
//
// SEQUANT_UT_SCHEDULE_DOC=<path> also writes the schedule document of the run
// (schedule_document.hpp): every term is optimized through record_root, so
// `roots` pins exactly this forest, `dag` is record_dag of the ordered
// schedule, and `run` is what the ordered COLD iteration measured. Render it
// with `sequant-schedule view <path>`.
// ===========================================================================
TEST_CASE("dryrun-2iter-report", "[dryrun-2iter-report]") {
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;
  using Node = EvalNodeDryRun;

  auto ctx_resetter = sequant::tests::scoped_csv_ccsd_context();

  // SEQUANT_UT_DRYRUN_PROJECTION=K: the residual with the exchange (ov|ov)
  // integrals projected onto their own pair's integral basis (instance 1),
  // as MPQC's `projection: {terms: K}` produces it (project_integral_domains
  // runs before density fitting, so the projected residual is a fixture of
  // its own rather than a rewrite of the density-fitted one).
  bool const proj_K =
      std::getenv("SEQUANT_UT_DRYRUN_PROJECTION") &&
      std::string(std::getenv("SEQUANT_UT_DRYRUN_PROJECTION")) == "K";
  auto const body = orderedexec_witness_slurp(
      std::string(SEQUANT_UNIT_TESTS_SOURCE_DIR) +
      (proj_K ? "/data/csv_ccsd_doubles_residual_df_projK.txt"
              : "/data/csv_ccsd_doubles_residual_df.txt"));
  REQUIRE(!body.empty());
  std::string firstline = body;
  if (auto nl = firstline.find('\n'); nl != std::string::npos)
    firstline = firstline.substr(0, nl);
  auto expr = sequant::deserialize<sequant::ExprPtr>(firstline);
  REQUIRE(static_cast<bool>(expr));
  REQUIRE(expr->is<sequant::Sum>());
  auto const& summands = expr->as<sequant::Sum>().summands();
  REQUIRE(!summands.empty());
  // DEFAULT: ALL terms (no 40 cap) so the batched persistent-composite
  // structure has the best chance to appear.
  std::size_t nterms = summands.size();
  if (char const* nt = std::getenv("SEQUANT_UT_DRYRUN_NTERMS"))
    nterms = std::min<std::size_t>(summands.size(), std::atoll(nt));

  // SYSTEM selection (SEQUANT_UT_DRYRUN_SYSTEM = water20 [default] | c60).
  std::string system = "water20";
  if (char const* s = std::getenv("SEQUANT_UT_DRYRUN_SYSTEM")) system = s;
  auto regime = orderedexec_witness_df_regime(
      system == "c60" ? kOrderedExecC60_pVDZF12 : kOrderedExecWater20_pVDZF12);
  if (proj_K) {
    // exchange-integral basis of C60/cc-pVDZ-F12 at tpno 1e-5 (the amplitude
    // basis is at 1e-7): measured stored-cell power means M_1..M_4 and
    // occupancies; higher moments are not measured and repeat M_4.
    REQUIRE(system == "c60");
    using sequant::tests::csv_sizes::occupancy_adjusted_moments;
    sequant::eval::dryrun::MomentTable osv{1.0,
                                           44.741666666666667,
                                           45.142828887875424,
                                           45.54206015634395,
                                           45.933500413264127,
                                           45.933500413264127,
                                           45.933500413264127,
                                           45.933500413264127,
                                           45.933500413264127};
    sequant::eval::dryrun::MomentTable pno{1.0,
                                           15.654885057471265,
                                           22.016236171798617,
                                           26.916523552841184,
                                           30.643083300960047,
                                           30.643083300960047,
                                           30.643083300960047,
                                           30.643083300960047,
                                           30.643083300960047};
    auto& t = regime.csv_moment_by_instance[{L"a", 1}];
    t.osv = occupancy_adjusted_moments(osv, 1.0);
    t.pno = occupancy_adjusted_moments(pno, 0.725);
  }
  // The dry-run cost model carries the SAME roofline parameters the optimizer
  // ran with (opts.roofline above), so the sink's `exec` is the realized
  // roofline cost of the schedule (max(flops, beta*Q) per executed op at its
  // sliced extents), comparable with the DP's chosen_flops objective.
  auto cm = std::make_shared<sequant::eval::dryrun::CostModel const>(
      regime, sequant::RooflineParams{.machine_balance = 200.0,
                                      .fast_mem_elems = 1000000.0});

  // BATCH mode (SEQUANT_UT_DRYRUN_BATCH = none | aux [default] | aux_occ |
  // pao | aux_pao | aux_pao_occ). "pao" adds the μ̃ (PAO) contracted axis --
  // the lever that lets the factorizer contract K in the compact PAO basis and
  // slice μ̃, avoiding the aux-free 4-occ/2-PNO integrals entirely.
  std::string batch = "aux";
  if (char const* b = std::getenv("SEQUANT_UT_DRYRUN_BATCH")) batch = b;
  bool const batch_aux = (batch == "aux" || batch == "aux_occ" ||
                          batch == "aux_pao" || batch == "aux_pao_occ");
  bool const batch_pao =
      (batch == "pao" || batch == "aux_pao" || batch == "aux_pao_occ");
  bool const batch_occ = (batch == "aux_occ" || batch == "aux_pao_occ");
  // Block targets (SEQUANT_UT_DRYRUN_AUX_TS / OCC_TS / PAO_TS override the
  // defaults, e.g. to mirror a production input's batch:*_target_size).
  auto env_size = [](char const* k, std::size_t dflt) -> std::size_t {
    if (char const* v = std::getenv(k))
      return static_cast<std::size_t>(std::atoll(v));
    return dflt;
  };
  std::size_t const kAuxBlock = env_size("SEQUANT_UT_DRYRUN_AUX_TS", 256),
                    kOccBlock = env_size("SEQUANT_UT_DRYRUN_OCC_TS", 8),
                    kPaoBlock = env_size("SEQUANT_UT_DRYRUN_PAO_TS", 256);

  sequant::BatchPolicy policy;
  // SEQUANT_UT_DRYRUN_OCC_CONTRACTED=1: the occupied space is ALSO a batchable
  // CONTRACTED index (MPQC wires occupied batching for external indices only),
  // so a consumer that contracts an occupied pair can loop over it in batches
  // instead of reading the producer's whole assembled value.
  bool const occ_contracted =
      batch_occ && std::getenv("SEQUANT_UT_DRYRUN_OCC_CONTRACTED") != nullptr;
  policy.is_batchable_contracted_index =
      [batch_aux, batch_pao, occ_contracted](sequant::Index const& ix) {
        return (batch_aux && ix.basis().base_key() == L"Κ") ||
               (batch_pao && ix.basis().base_key() == L"μ̃") ||
               (occ_contracted && ix.basis().base_key() == L"i");
      };
  policy.is_batchable_external_index = [batch_occ](sequant::Index const& ix) {
    return batch_occ && ix.basis().base_key() == L"i";
  };
  policy.batch_spectator_indices = batch_occ;
  policy.batch_target_size =
      [batch_aux, batch_pao, batch_occ, kAuxBlock, kOccBlock,
       kPaoBlock](sequant::Index const& ix) -> std::size_t {
    if (batch_aux && ix.basis().base_key() == L"Κ") return kAuxBlock;
    if (batch_pao && ix.basis().base_key() == L"μ̃") return kPaoBlock;
    if (batch_occ && ix.basis().base_key() == L"i") return kOccBlock;
    return 1;
  };
  policy.is_volatile_leaf = [](sequant::Tensor const& t) {
    return t.label() == L"t";
  };
  policy.accumulation_factor = 1.0;
  policy.persistent_only = false;
  // Peak budget (SEQUANT_UT_DRYRUN_PEAK_THR_GB overrides; default 100 GB).
  policy.peak_threshold =
      (std::getenv("SEQUANT_UT_DRYRUN_PEAK_THR_GB")
           ? std::atof(std::getenv("SEQUANT_UT_DRYRUN_PEAK_THR_GB"))
           : 100.0) *
      1e9;
  // SEQUANT_UT_DRYRUN_INFEASIBLE_ERROR=1: a term with no schedule within the
  // budget is named with its smallest peak (PeakBudgetInfeasible) and left
  // out of the report, instead of being scheduled over budget
  policy.infeasible_is_error =
      std::getenv("SEQUANT_UT_DRYRUN_INFEASIBLE_ERROR") != nullptr;

  // SEQUANT_UT_DRYRUN_HOLD=1: the search may hold an amplitude-independent
  // operand outside the loop that slices its consumer; one of at least
  // SEQUANT_UT_DRYRUN_DISK_MIN_GB (default 1) lives on disk, free to hold,
  // with SEQUANT_UT_DRYRUN_DISK_READ / _WRITE the cost of moving one element
  // (FLOP-equivalents, default 0).
  // SEQUANT_UT_DRYRUN_INFEASIBLE_SLACK=<x>: BatchPolicy::infeasible_peak_slack
  if (char const* sl = std::getenv("SEQUANT_UT_DRYRUN_INFEASIBLE_SLACK"))
    policy.infeasible_peak_slack = std::atof(sl);
  if (std::getenv("SEQUANT_UT_DRYRUN_HOLD")) {
    auto const env_d = [](char const* k, double dflt) {
      return std::getenv(k) ? std::atof(std::getenv(k)) : dflt;
    };
    policy.hold.enabled = true;
    policy.hold.slow_min_bytes =
        env_d("SEQUANT_UT_DRYRUN_DISK_MIN_GB", 1.0) * 1e9;
    policy.hold.slow.residency_weight = 0.0;
    policy.hold.slow.read_cost = env_d("SEQUANT_UT_DRYRUN_DISK_READ", 0.0);
    policy.hold.slow.write_cost = env_d("SEQUANT_UT_DRYRUN_DISK_WRITE", 0.0);
  }

  auto axes_map = std::make_shared<std::unordered_map<
      sequant::Expr const*,
      sequant::container::vector<sequant::NodeBatchAnnotation>>>();
  sequant::OptimizeOptions opts;
  opts.objective_function = sequant::ObjectiveFunction::DenseTimeSpaceBatched;
  opts.idx_to_extent = regime.idx_to_extent();
  opts.inner_pow = regime.inner_pow_fn();
  opts.batch_policy = policy;
  // SEQUANT_UT_DRYRUN_VW overrides the volatile weight (default 20); a huge
  // value makes the optimizer keep amplitude-independent work out of the
  // per-iteration part at any cost.
  opts.volatile_weight = std::getenv("SEQUANT_UT_DRYRUN_VW")
                             ? std::atof(std::getenv("SEQUANT_UT_DRYRUN_VW"))
                             : 20.0;
  opts.roofline.machine_balance = 200.0;
  opts.roofline.fast_mem_elems = 1000000.0;
  opts.term_batch_axes = axes_map;

  // wall time of each stage, reported with the table below
  auto const tick = [] { return std::chrono::steady_clock::now(); };
  auto const secs = [](auto a, auto b) {
    return std::chrono::duration<double>(b - a).count();
  };
  auto const t_plan0 = tick();
  std::vector<Node> forest;
  // one root per tree: summand s is root "R<s>" with a single term
  std::vector<sequant::eval::schedule::RootRecord> roots;
  // SEQUANT_UT_DRYRUN_TERM=<k>[,<k>...]: only those summands
  char const* const only_term = std::getenv("SEQUANT_UT_DRYRUN_TERM");
  for (std::size_t s = 0; s < nterms; ++s) {
    if (only_term) {  // one summand, or a comma-separated list of them
      bool listed = false;
      std::stringstream list{std::string(only_term)};
      for (std::string k; std::getline(list, k, ',');)
        if (s == static_cast<std::size_t>(std::atoll(k.c_str()))) listed = true;
      if (!listed) continue;
    }
    sequant::ExprPtr const term =
        orderedexec_witness_flatten_product(summands[s]);
    if (!term) continue;
    sequant::opt::schedule::RecordedRoot recorded;
    try {
      recorded = sequant::opt::schedule::record_root("R" + std::to_string(s),
                                                     term, opts);
    } catch (std::exception const& e) {
      WARN("term " << s << " dropped: " << e.what());
      continue;
    }
    auto const& optimized = recorded.optimized;
    if (!optimized) continue;
    sequant::BinarizationOptions bopts;
    if (auto it = axes_map->find(optimized.get()); it != axes_map->end())
      bopts.node_batch_axes = it->second;
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    forest.push_back(sequant::binarize<EvalExprDryRun>(optimized, {}, bopts));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    roots.push_back(std::move(recorded.record));
  }
  REQUIRE(!forest.empty());

  auto const block_of = [](sequant::Index const&) -> std::size_t {
    return 256;
  };
  auto const t_sched0 = tick();
  auto const rich = sequant::eval::compute_dag_boulevard(forest, *cm, block_of);
  REQUIRE(!rich.cells.empty());
  auto const vmap = sequant::eval::build_value_node_map(forest);
  // SEQUANT_UT_NODE_ANNOT: every node of every tree with the loops it opens,
  // whether it is produced at the root scope, and its home
  if (std::getenv("SEQUANT_UT_NODE_ANNOT")) {
    std::function<void(Node const&, int)> dump = [&](Node const& n, int d) {
      std::wcerr << L"[node] " << std::wstring(2 * d, L' ')
                 << (n.leaf() ? L"leaf " : L"I ")
                 << sequant::toUtf16(n->label()) << L"(";
      for (auto const& x : n->canon_indices())
        std::wcerr << x.full_label() << L" ";
      std::wcerr << L")";
      if (!n.leaf()) {
        std::wcerr << L" opens[";
        for (auto const& [ix, k] : n->batch_loops_opened_here())
          std::wcerr << ix.full_label()
                     << (k == sequant::BatchModeType::External ? L":e "
                                                               : L":c ");
        std::wcerr << L"] home[";
        for (auto const& ix : n->occurrence_home())
          std::wcerr << ix.full_label() << L" ";
        std::wcerr << L"]" << (n->root_scope() ? L" ROOT-SCOPE" : L"");
        std::wcerr << L"\n";
        dump(n.left(), d + 1);
        dump(n.right(), d + 1);
      } else
        std::wcerr << L"\n";
    };
    for (auto const& t : forest) dump(t, 0);
  }

  using annot_t = std::remove_cvref_t<decltype(forest.front()->annot())>;
  annot_t const layout{};
  sequant::eval::dryrun::DryRunLeafEvaluator const yield{cm};
  // The executor slices each block's axis at THIS target; it must be the
  // policy's own per-axis target (the one the optimizer planned with) -- a
  // flat 256 left the 80-orbital occupied axis as ONE batch, so the occupied
  // loops were degenerate: loop structure (and lost persistence) without any
  // slicing.
  std::function<std::size_t(sequant::Index const&)> const target =
      policy.batch_target_size;

  auto& logger = sequant::Logger::instance();
  auto const prev_level = logger.eval.level;
  auto* const prev_stream = logger.eval.stream;
  std::ostringstream sink_os;
  logger.eval.level = 2;  // arms tally_build AND working_set_hwmark/PeakMonitor
  logger.eval.stream = &sink_os;

  auto const legality = sequant::eval::analyze_legality(rich, forest, policy);
  // Seed batch axes: {} none, {Κ} aux, {Κ,i} aux_occ. The ordered-schedule
  // builder may throw on some batch shapes (e.g. the occ+aux nested-batch-group
  // path has a known topo-sort assert); tolerate it so the FOREST rows and the
  // note still print.
  // Pure aux: Κ is the sole (hence innermost) axis. Otherwise an empty
  // mode_order matches production; the base-key sort nests the realized axes
  // by base_key. Contracted axes nest cleanly; an external occupied axis nests
  // OUTERMOST and forces a non-innermost split, which IS implemented
  // ("Placement, escapes, and pass splits" in
  // doc/developer/batched_evaluation.rst) -- the *_occ configurations are
  // headline gates, not expected failures. The catch below stays as a
  // report-fixture guard, not an expectation.
  bool const aux_only = batch_aux && !batch_pao && !batch_occ;
  // the same order, for the fingerprint (build_ordered_schedule takes an
  // initializer list)
  std::vector<std::wstring> const mode_order =
      aux_only ? std::vector<std::wstring>{L"Κ"} : std::vector<std::wstring>{};
  std::optional<sequant::eval::OrderedSchedule> ordered_opt;
  try {
    ordered_opt = aux_only ? sequant::eval::build_ordered_schedule(
                                 rich, legality, policy, {L"Κ"})
                           : sequant::eval::build_ordered_schedule(
                                 rich, legality, policy, {});
  } catch (std::exception const& e) {
    WARN("build_ordered_schedule failed for BATCH=" << batch << ": "
                                                    << e.what());
  }
  bool const ordered_ok = ordered_opt.has_value();
  if (ordered_ok) REQUIRE(sequant::eval::well_formed(*ordered_opt));
  if (ordered_ok && std::getenv("SEQUANT_UT_SCHED_TREE"))
    ut_dump_sched_tree(*ordered_opt);
  if (char const* rd = std::getenv("SEQUANT_UT_ROLE_DIAG"))
    ut_dump_role_diag(rich, legality, rd);
  auto const t_sched1 = tick();
  double t_cold = 0, t_warm = 0;

  std::function<bool(Node const&)> const is_volatile_node =
      [p = policy.is_volatile_leaf](Node const& n) -> bool {
    if (!n.leaf() || !n->is_tensor()) return false;
    return p && p(n->as_tensor());
  };

  // SEQUANT_UT_SCHEDULE_DOC=<path>: the schedule document of this run; the
  // ordered COLD iteration below fills its `run` section and writes it.
  char const* const doc_path = std::getenv("SEQUANT_UT_SCHEDULE_DOC");
  std::optional<sequant::eval::schedule::Document> doc;
  std::function<std::string(std::size_t)> value_id_of;
  if (doc_path && ordered_ok) {
    namespace sched = sequant::eval::schedule;
    doc.emplace();
    doc->producer_version = "unit_tests-sequant [dryrun-2iter-report]";
    {
      char date[16] = {};
      std::time_t const now = std::time(nullptr);
      std::strftime(date, sizeof date, "%Y-%m-%d", std::localtime(&now));
      doc->producer_date = date;
    }
    std::vector<std::string> labels;
    for (auto const& r : roots) labels.push_back(r.label);
    doc->fingerprint = sequant::opt::schedule::fingerprint_of(
        forest, std::move(labels), opts, mode_order);
    doc->roots = roots;
    doc->dag = sched::record_dag(rich, legality, *ordered_opt, forest, roots,
                                 is_volatile_node, cm.get(), block_of);
    value_id_of = [&doc](std::size_t vid) {
      return doc->dag->values.at(vid).id;
    };
    sched::RunRecord run;
    for (auto const& [space, extent] : regime.space_extent)
      run.extents[sequant::toUtf8(space)] = extent;
    if (batch_aux) run.batch_targets["Κ"] = kAuxBlock;
    if (batch_pao) run.batch_targets["μ̃"] = kPaoBlock;
    if (batch_occ) run.batch_targets["i"] = kOccBlock;
    run.planner = sequant::opt::schedule::planner_record(opts);
    run.planner["system"] = system;
    run.planner["batch"] = batch;
    doc->run = std::move(run);
  }

  // # of {Κ} ScopeBlocks the ordered schedule realized.
  std::size_t n_Kblocks = 0;
  {
    std::function<void(sequant::eval::ScopeBlock const&)> cnt =
        [&](sequant::eval::ScopeBlock const& b) {
          if (b.axis.basis().base_key() == L"Κ") ++n_Kblocks;
          for (auto const& s : b.steps)
            if (auto const* ch =
                    std::get_if<sequant::eval::ScopeBlock>(&s.value))
              cnt(*ch);
        };
    if (ordered_ok) cnt(ordered_opt->root);
  }

  auto const total_builds = [](auto const& tally) -> std::size_t {
    std::size_t b = 0;
    for (auto const& [n, t] : tally)
      for (auto const& [sig, bc] : t.slices) b += bc.count;
    return b;
  };

  // ONE CostSink on the shared model; per-iteration FLOPs = its delta.
  sequant::eval::dryrun::CostSink sink;
  cm->set_cost_sink(&sink);

  struct Row {
    std::size_t builds = 0;
    double flops = 0;
    double exec = 0;        // realized roofline cost (sink.exec)
    std::size_t n_ops = 0;  // executed product ops (per-batch, sink.n_ops)
    std::size_t peak = 0;
    sequant::eval::DiskSpill disk{};  // this run's disk accounting
  };
  Row f1, f2, o1, o2;
  // SEQUANT_UT_DRYRUN_DISK_MIN_GB=<x>: charge disk-eligible values of at
  // least x GB as kept on disk (eval::DiskSpill), ordered runs only.
  char const* const disk_min_gb = std::getenv("SEQUANT_UT_DRYRUN_DISK_MIN_GB");

  // Optional peak-liveset dump (SEQUANT_UT_PEAK_LIVESET) of the ordered COLD
  // run: what set of co-resident values realizes the peak, labeled by node-kind
  // and carried-index signature, flagging whether each carries Κ. Answers
  // whether the aux-only peak is dominated by aux-FREE (unsliceable) values.
  bool const dump_liveset = std::getenv("SEQUANT_UT_PEAK_LIVESET") != nullptr;
  // hash -> rich.cells index, for labeling a live entry by its carried
  // signature.
  std::unordered_map<std::size_t, std::size_t> hash_to_cell;
  for (std::size_t i = 0; i < rich.cells.size(); ++i)
    hash_to_cell.emplace(rich.cells[i].hash, i);
  auto const space_sig = [](auto const& v) -> std::wstring {
    std::wstring s;
    for (std::size_t i = 0; i < v.size(); ++i) {
      if (i) s += L",";
      s += std::wstring(v[i].basis().base_key());
    }
    return s;
  };
  auto const node_kind = [&](std::size_t hash) -> std::wstring {
    auto it = vmap.find(hash);
    if (it == vmap.end()) return L"<?>";
    if (it->second->leaf()) return L"leaf";
    return L"I";
  };
  // SEQUANT_UT_VALUE_LABELS: name every value of the ordered schedule
  // (value id, truncated hash, kind{carried-space signature}), so the
  // executor's [READ]/[BLOCK] diagnostics (which speak value ids) can be
  // read by label.
  if (std::getenv("SEQUANT_UT_VALUE_LABELS")) {
    std::wcerr << L"--- [value-labels] vid  h  label\n";
    for (std::size_t v = 0; v < rich.cells.size(); ++v)
      std::wcerr << L"  vid=" << v << L" h=" << (rich.cells[v].hash % 100000)
                 << L"  " << node_kind(rich.cells[v].hash) << L"{"
                 << space_sig(rich.cells[v].carried) << L"}\n";
  }

  // ---------- ORDERED / DAG executor, 2 iterations ----------
  if (ordered_ok) {
    auto cache = sequant::cache_manager(forest, is_volatile_node, 2);
    auto aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);
    cache.set_array_ops(&aops);
    cache.set_recompute_tally_enabled(true);
    sequant::eval::PeakMonitor mon;
    std::vector<sequant::eval::PeakLiveEntry> peak_live;
    std::size_t peak_total = 0;
    mon.on_peak_liveset =
        [&](std::size_t total,
            std::vector<sequant::eval::PeakLiveEntry> const& live) {
          if (total >= peak_total) {  // keep the largest-total co-resident set
            peak_total = total;
            peak_live = live;
          }
        };
    cache.set_peak_monitor(&mon);
    auto run = [&](Row& r, sequant::eval::schedule::RunRecord* record) {
      if (disk_min_gb) {
        r.disk.min_bytes =
            static_cast<std::size_t>(std::atof(disk_min_gb) * 1e9);
        r.disk.record_peak_on_disk = dump_liveset;
        cache.set_disk_spill(&r.disk);
      }
      double const f0 = sink.flops.load();
      double const e0 = sink.exec.load();
      std::size_t const n0 = sink.n_ops.load();
      std::size_t const b0 = total_builds(cache.recompute_tally());
      mon.hwmark_bytes = 0;
      try {
        (void)sequant::eval::evaluate_ordered_schedule<sequant::Trace::On>(
            forest, *ordered_opt, rich, layout, yield, cache, target, {},
            is_volatile_node, record, value_id_of);
      } catch (std::exception const& e) {
        WARN("ordered evaluate threw: " << e.what());
      }
      r.flops = sink.flops.load() - f0;
      r.exec = sink.exec.load() - e0;
      r.n_ops = sink.n_ops.load() - n0;
      r.builds = total_builds(cache.recompute_tally()) - b0;
      r.peak = mon.hwmark_bytes;
    };
    // SEQUANT_UT_PEAK_LIVESET=warm: one more evaluation first, so that the
    // live set dumped below is that of a steady iteration (and the "cold"
    // row a warm one)
    if (dump_liveset &&
        std::string(std::getenv("SEQUANT_UT_PEAK_LIVESET")) == "warm") {
      Row discard;
      run(discard, nullptr);
      peak_total = 0;
      peak_live.clear();
    }
    auto const t_run0 = tick();
    run(o1, doc ? &*doc->run : nullptr);  // COLD
    t_cold = secs(t_run0, tick());
    if (doc) {
      std::ofstream out(doc_path, std::ios::binary);
      REQUIRE(out.good());
      sequant::eval::schedule::write(*doc, out);
      std::wcerr << L"[dryrun-2iter-report] schedule document written: "
                 << sequant::toUtf16(
                        sequant::eval::schedule::summary_line(*doc))
                 << L" ";
    }

    if (dump_liveset) {
      // Label each co-resident entry; flag carriesΚ via its carried signature.
      struct LE {
        std::size_t bytes;
        bool carriesK;
        std::wstring label;
        std::size_t hash;
      };
      std::vector<LE> rows;
      std::size_t all_sum = 0, auxfree_sum = 0;
      for (auto const& e : peak_live) {
        std::wstring sig, kind = node_kind(e.hash);
        bool carriesK = false;
        if (auto hc = hash_to_cell.find(e.hash); hc != hash_to_cell.end()) {
          auto const& carried = rich.cells[hc->second].carried;
          sig = space_sig(carried);
          carriesK = sig.find(L"Κ") != std::wstring::npos;
        }
        all_sum += e.bytes;
        if (!carriesK) auxfree_sum += e.bytes;
        rows.push_back({e.bytes, carriesK, kind + L"{" + sig + L"}", e.hash});
      }
      std::sort(rows.begin(), rows.end(),
                [](LE const& a, LE const& b) { return a.bytes > b.bytes; });
      auto const GB = [](std::size_t b) { return double(b) / 1e9; };
      std::wcerr << L"\n--- [peak-liveset] ordered COLD peak co-resident set, "
                 << L"entries > 0.1 GB (peak_total=" << GB(peak_total)
                 << L" GB) ---\n";
      for (auto const& r : rows)
        if (GB(r.bytes) > 0.1) {
          std::wcerr << L"  " << GB(r.bytes) << L" GB  carriesΚ="
                     << (r.carriesK ? L"yes" : L"no ") << L"  h="
                     << (r.hash % 100000) << L"  " << r.label << L"  vids=";
          for (auto const& vc : rich.cells)
            if (vc.hash == r.hash) std::wcerr << vc.value_id << L",";
          std::wcerr << L"\n";
        }
      std::wcerr << L"  TOTAL co-resident = " << GB(all_sum)
                 << L" GB;  aux-FREE (no-Κ, aux-batching-immune) floor = "
                 << GB(auxfree_sum) << L" GB\n";
    }

    cache.reset();
    auto const t_run1 = tick();
    run(o2, nullptr);  // WARM
    t_warm = secs(t_run1, tick());
    // SEQUANT_UT_TOP_BUILDS=<N>: the N values built most often over the two
    // iterations (the recompute tally), with their labels and occurrence
    // counts -- where a fused chain's interposed loops rebuild a value.
    if (char const* tb = std::getenv("SEQUANT_UT_TOP_BUILDS")) {
      std::size_t const n_top = std::strtoul(tb, nullptr, 10);
      std::vector<std::tuple<std::size_t, std::size_t>> rows;  // builds, vid
      for (auto const& vc : rich.cells) {
        if (vc.is_leaf) continue;
        auto const it = vmap.find(sequant::eval::value_key_of(vc));
        if (it == vmap.end()) continue;
        rows.emplace_back(
            orderedexec_builds_of(cache.recompute_tally(), *it->second),
            vc.value_id);
      }
      std::sort(rows.begin(), rows.end(), [](auto const& a, auto const& b) {
        return std::get<0>(a) > std::get<0>(b);
      });
      std::wcerr << L"--- [top-builds] builds vid h label occurrences\n";
      for (std::size_t k = 0; k < rows.size() && k < n_top; ++k) {
        auto const [b, v] = rows[k];
        std::wcerr << L"  " << b << L"  vid=" << v << L" h="
                   << (rich.cells[v].hash % 100000) << L"  "
                   << node_kind(rich.cells[v].hash) << L"{"
                   << space_sig(rich.cells[v].carried) << L"}  occ="
                   << rich.cells[v].occurrences.size() << L"\n";
      }
    }
  }

  // Warm-iter needed_build skip count: replicate the executor's gate (BFS from
  // volatile roots halting at cache-alive) on a fresh warm cache, then count
  // the non-leaf BuildSteps inside {Κ} blocks that the gate would skip.
  std::size_t warm_skipped = 0;
  if (ordered_ok) {
    auto cache = sequant::cache_manager(forest, is_volatile_node, 2);
    auto aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);
    cache.set_array_ops(&aops);
    // prime persistents by one cold run, then reset (persistents stay resident)
    logger.eval.stream = &sink_os;
    try {
      (void)sequant::eval::evaluate_ordered_schedule<sequant::Trace::On>(
          forest, *ordered_opt, rich, layout, yield, cache, target, {},
          is_volatile_node);
    } catch (std::exception const&) {
    }
    cache.reset();
    sequant::container::set<std::size_t> needed;
    sequant::container::svector<Node> stack;
    sequant::container::set<std::size_t> visited;
    for (auto&& n : forest) stack.push_back(n);
    while (!stack.empty()) {
      Node const n = stack.back();
      stack.pop_back();
      if (n.leaf()) continue;
      if (!visited.insert(n->hash_value()).second) continue;
      if (cache.alive(n)) continue;
      needed.insert(n->hash_value());
      stack.push_back(n.left());
      stack.push_back(n.right());
    }
    std::function<void(sequant::eval::ScopeBlock const&, bool)> sc =
        [&](sequant::eval::ScopeBlock const& b, bool inK) {
          bool const here = inK || b.axis.basis().base_key() == L"Κ";
          if (here)
            for (auto const& s : b.steps)
              if (auto const* bs =
                      std::get_if<sequant::eval::BuildStep>(&s.value)) {
                auto const it = vmap.find(
                    sequant::eval::value_key_of(rich.cells[bs->value_id]));
                if (it != vmap.end() && !it->second->leaf() &&
                    !needed.count(rich.cells[bs->value_id].hash))
                  ++warm_skipped;
              }
          for (auto const& s : b.steps)
            if (auto const* ch =
                    std::get_if<sequant::eval::ScopeBlock>(&s.value))
              sc(*ch, here);
        };
    sc(ordered_opt->root, false);
  }

  // ---------- FOREST descent, 2 iterations ----------
  {
    auto cache = sequant::cache_manager(forest, is_volatile_node, 2);
    auto aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);
    cache.set_array_ops(&aops);
    cache.set_recompute_tally_enabled(true);
    sequant::eval::PeakMonitor mon;
    cache.set_peak_monitor(&mon);
    auto run = [&](Row& r) {
      double const f0 = sink.flops.load();
      double const e0 = sink.exec.load();
      std::size_t const n0 = sink.n_ops.load();
      std::size_t const b0 = total_builds(cache.recompute_tally());
      mon.hwmark_bytes = 0;
      std::atomic<double> peak{0.0};
      for (auto const& root : forest) {
        cache.set_custom_evaluator(sequant::make_evaluator(
            policy, yield, sequant::make_no_scope_guard{}, &peak));
        try {
          (void)sequant::evaluate<sequant::Trace::On>(root, yield, cache);
        } catch (std::exception const&) {
        }
      }
      r.flops = sink.flops.load() - f0;
      r.exec = sink.exec.load() - e0;
      r.n_ops = sink.n_ops.load() - n0;
      r.builds = total_builds(cache.recompute_tally()) - b0;
      r.peak = std::max<std::size_t>(
          mon.hwmark_bytes,
          std::max<std::size_t>(cache.working_set_hwmark(),
                                static_cast<std::size_t>(peak.load())));
      // DIAG: which of the three peak sources dominates
      std::wcerr << L"  [peak-components] monitor_hwmark=" << mon.hwmark_bytes
                 << L" cache_working_set_hwmark=" << cache.working_set_hwmark()
                 << L" sink_peak=" << static_cast<std::size_t>(peak.load())
                 << L"\n";
    };
    run(f1);
    cache.reset();
    run(f2);
    // SEQUANT_UT_TOP_BUILDS=<N>, forest side: the same tally over the
    // forest-descent evaluation, for the per-value forest-vs-ordered
    // comparison.
    if (char const* tb = std::getenv("SEQUANT_UT_TOP_BUILDS")) {
      std::size_t const n_top = std::strtoul(tb, nullptr, 10);
      std::vector<std::tuple<std::size_t, std::size_t>> rows;
      for (auto const& vc : rich.cells) {
        if (vc.is_leaf) continue;
        auto const it = vmap.find(sequant::eval::value_key_of(vc));
        if (it == vmap.end()) continue;
        rows.emplace_back(
            orderedexec_builds_of(cache.recompute_tally(), *it->second),
            vc.value_id);
      }
      std::sort(rows.begin(), rows.end(), [](auto const& a, auto const& b) {
        return std::get<0>(a) > std::get<0>(b);
      });
      std::wcerr << L"--- [top-builds-forest] builds vid h label occurrences\n";
      for (std::size_t k = 0; k < rows.size() && k < n_top; ++k) {
        auto const [b, v] = rows[k];
        std::wcerr << L"  " << b << L"  vid=" << v << L" h="
                   << (rich.cells[v].hash % 100000) << L"  "
                   << node_kind(rich.cells[v].hash) << L"{"
                   << space_sig(rich.cells[v].carried) << L"}  occ="
                   << rich.cells[v].occurrences.size() << L"\n";
      }
    }
  }

  cm->set_cost_sink(nullptr);
  logger.eval.level = prev_level;
  logger.eval.stream = prev_stream;

  auto pr = [](wchar_t const* tag, Row const& r) {
    std::wcerr << L"  " << tag << L"  builds=" << r.builds << L"  ops="
               << r.n_ops << L"  exec=" << r.exec << L"  FLOPs="
               << std::scientific << r.flops << L"  peak_bytes=" << r.peak
               << L"\n";
  };
  std::wcerr << L"\n=== [dryrun-2iter-report] SYSTEM="
             << std::wstring(system.begin(), system.end()) << L" BATCH="
             << std::wstring(batch.begin(), batch.end()) << L", "
             << forest.size() << L" terms, n_Kblocks=" << n_Kblocks
             << L", warm-iter needed_build-skipped {Κ}-block BuildSteps="
             << warm_skipped << L", peak_threshold=" << std::scientific
             << policy.peak_threshold << L" B, blocks aux/occ/pao=" << kAuxBlock
             << L"/" << kOccBlock << L"/" << kPaoBlock
             << (occ_contracted ? L", occ also CONTRACTED-batchable" : L"")
             << L" ===\n";
  std::wcerr << std::defaultfloat << L"  wall time, s: per-term optimization "
             << secs(t_plan0, t_sched0) << L", ordered schedule "
             << secs(t_sched0, t_sched1) << L", ordered dry run cold " << t_cold
             << L" warm " << t_warm << L"\n"
             << std::scientific;
  pr(L"forest  iter1 (cold)", f1);
  pr(L"forest  iter2 (warm)", f2);
  if (ordered_ok) {
    pr(L"ordered iter1 (cold)", o1);
    pr(L"ordered iter2 (warm)", o2);
    if (disk_min_gb) {
      auto const prd = [&](wchar_t const* tag, Row const& r) {
        std::wcerr << L"  " << tag << L"  [disk >= "
                   << double(r.disk.min_bytes) / 1e9 << L" GB]  resident_peak="
                   << double(r.peak) / 1e9 << L" GB  disk_peak="
                   << double(r.disk.peak_bytes_on_disk) / 1e9
                   << L" GB  written=" << double(r.disk.bytes_written) / 1e9
                   << L" GB in " << r.disk.n_writes << L"  read<="
                   << double(r.disk.bytes_read) / 1e9 << L" GB in "
                   << r.disk.n_reads << L"\n";
        auto on_disk = r.disk.peak_on_disk;
        std::sort(
            on_disk.begin(), on_disk.end(),
            [](auto const& a, auto const& b) { return a.second > b.second; });
        for (auto const& [h, bytes] : on_disk) {
          std::wstring sig;
          if (auto hc = hash_to_cell.find(h); hc != hash_to_cell.end())
            sig = space_sig(rich.cells[hc->second].carried);
          std::wcerr << L"    on disk at its peak: " << double(bytes) / 1e9
                     << L" GB  h=" << (h % 100000) << L"  " << node_kind(h)
                     << L"{" << sig << L"}\n";
        }
      };
      prd(L"ordered iter1 (cold)", o1);
      prd(L"ordered iter2 (warm)", o2);
    }
  } else {
    std::wcerr << L"  ordered: SCHEDULE BUILD FAILED for this batch mode "
                  L"(pre-existing build_ordered_schedule assert) -- forest "
                  L"rows only\n";
  }

  // Light sanity: warm iter never builds MORE than the cold iter.
  CHECK(f2.builds <= f1.builds);
  if (ordered_ok) CHECK(o2.builds <= o1.builds);
}
#endif  // !defined(SEQUANT_SKIP_LONG_TESTS)

#ifndef SEQUANT_SKIP_LONG_TESTS
// ===========================================================================
// Dry == wet schedule
// EQUIVALENCE for the ordered executor. This guards a real dry-run/wet-run
// fidelity bug in meter.hpp: the custom-evaluator install used to fire for
// BatchScheduler::ordered too (ordered was not distinguishable from
// forest_descent by that single negated check), routing
// the dry ordered replay's root-level BuildSteps through the FOREST custom
// evaluator instead of evaluate_ordered_schedule's own run_ordered_
// contracted_block -- a real WET/DRY divergence, since MPQC's wet ordered
// path installs NO custom
// evaluator at all. This test proves the fix: meter()'s ordered replay
// (routed through the SAME sequant::evaluate(Nodes const&, BatchPolicy
// const&, ...) driver entry MPQC's wet path drives) realizes the exact
// SAME peak as a directly-invoked evaluate_ordered_schedule call wired with
// its own PeakMonitor -- the "wet-style" invocation the witness TEST_CASE
// above uses. Reuses the SAME water-20 fixture (forest/policy/rich
// construction) as that witness -- its expensive optimize+binarize
// scaffold is not rebuilt from scratch elsewhere in this file, so it is
// duplicated here as-is, matching the file's own stated precedent for these
// fixtures (see the file-header note above the witness TEST_CASE).
// ===========================================================================
TEST_CASE("meter-replay-equals-direct", "[ordered-executor][meter]") {
  using sequant::eval::dryrun::CacheConfig;
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;
  using sequant::eval::dryrun::meter;
  using Node = EvalNodeDryRun;

  auto ctx_resetter = sequant::tests::scoped_csv_ccsd_context();

  auto const body =
      orderedexec_witness_slurp(std::string(SEQUANT_UNIT_TESTS_SOURCE_DIR) +
                                "/data/csv_ccsd_doubles_residual_df.txt");
  REQUIRE(!body.empty());
  std::string line = body;
  if (auto nl = line.find('\n'); nl != std::string::npos)
    line = line.substr(0, nl);
  auto expr = sequant::deserialize<sequant::ExprPtr>(line);
  REQUIRE(static_cast<bool>(expr));
  REQUIRE(expr->is<sequant::Sum>());
  auto const& summands = expr->as<sequant::Sum>().summands();
  REQUIRE(!summands.empty());

  std::size_t nterms = std::min<std::size_t>(summands.size(), 40);
  if (char const* nt = std::getenv("SEQUANT_UT_DRYRUN_NTERMS"))
    nterms = std::min<std::size_t>(summands.size(), std::atoll(nt));

  auto regime = orderedexec_witness_df_regime(kOrderedExecWater20_pVDZF12);
  auto cm = std::make_shared<sequant::eval::dryrun::CostModel const>(regime);

  // EXACT MPQC aux-only config (make_csv_batch_policy, aux_target=256), plus
  // the b0 enum-based scheduler selection: BatchScheduler::ordered.
  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = [](sequant::Index const& ix) {
    return ix.basis().base_key() == L"Κ";
  };
  policy.is_batchable_external_index = [](sequant::Index const&) {
    return false;
  };
  policy.batch_spectator_indices = false;
  policy.batch_target_size = [](sequant::Index const&) -> std::size_t {
    return 256;
  };
  policy.is_volatile_leaf = [](sequant::Tensor const& t) {
    return t.label() == L"t";
  };
  policy.accumulation_factor = 1.0;
  policy.persistent_only = false;
  policy.peak_threshold = 1e11;
  policy.infeasible_is_error = false;  // may be over budget
  policy.scheduler = sequant::BatchScheduler::ordered;

  auto axes_map = std::make_shared<std::unordered_map<
      sequant::Expr const*,
      sequant::container::vector<sequant::NodeBatchAnnotation>>>();
  sequant::OptimizeOptions opts;
  opts.objective_function = sequant::ObjectiveFunction::DenseTimeSpaceBatched;
  opts.idx_to_extent = regime.idx_to_extent();
  opts.inner_pow = regime.inner_pow_fn();
  opts.batch_policy = policy;
  opts.volatile_weight = 20.0;
  opts.roofline.machine_balance = 200.0;
  opts.roofline.fast_mem_elems = 1000000.0;
  opts.term_batch_axes = axes_map;

  std::vector<Node> forest;
  for (std::size_t s = 0; s < nterms; ++s) {
    sequant::ExprPtr const term =
        orderedexec_witness_flatten_product(summands[s]);
    if (!term) continue;
    sequant::ExprPtr optimized;
    try {
      optimized = sequant::optimize(term, opts);
    } catch (std::exception const&) {
      continue;
    }
    if (!optimized) continue;
    sequant::BinarizationOptions bopts;
    if (auto it = axes_map->find(optimized.get()); it != axes_map->end())
      bopts.node_batch_axes = it->second;
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    forest.push_back(sequant::binarize<EvalExprDryRun>(optimized, {}, bopts));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  }
  REQUIRE(!forest.empty());

  // ONE forest + ONE rich shared by both replays (mirrors the witness's own
  // shared-rich invariant -- meter() below builds its OWN internal rich from
  // the SAME forest/block_of, so this local `rich` is only used to build the
  // direct ordered schedule, not shared code with meter()).
  auto const block_of = [](sequant::Index const&) -> std::size_t {
    return 256;
  };
  auto const rich = sequant::eval::compute_dag_boulevard(forest, *cm, block_of);
  REQUIRE(!rich.cells.empty());

  using annot_t = std::remove_cvref_t<decltype(forest.front()->annot())>;
  annot_t const layout{};
  sequant::eval::dryrun::DryRunLeafEvaluator const yield{cm};
  std::function<std::size_t(sequant::Index const&)> const target =
      [](sequant::Index const&) -> std::size_t { return 256; };

  std::function<bool(Node const&)> const is_volatile_node =
      [p = policy.is_volatile_leaf](Node const& n) -> bool {
    if (!n.leaf() || !n->is_tensor()) return false;
    return p && p(n->as_tensor());
  };

  auto& logger = sequant::Logger::instance();
  auto const prev_level = logger.eval.level;
  auto* const prev_stream = logger.eval.stream;
  logger.eval.level = 1;  // arms tally_build (DryRunOps::prod's runtime gate)

  // ---- (A) direct evaluate_ordered_schedule replay, "wet-style": a fresh
  // cache + PeakMonitor, no custom evaluator installed (MPQC's wet ordered
  // path never installs one either).
  auto const legality = sequant::eval::analyze_legality(rich, forest, policy);
  REQUIRE(legality.cells.size() == rich.cells.size());
  auto const ordered =
      sequant::eval::build_ordered_schedule(rich, legality, policy, {L"Κ"});
  REQUIRE(sequant::eval::well_formed(ordered));

  std::ostringstream direct_trace;
  logger.eval.stream = &direct_trace;
  auto direct_cache = sequant::cache_manager(forest);
  auto aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);
  direct_cache.set_array_ops(&aops);
  direct_cache.set_recompute_tally_enabled(true);
  sequant::eval::PeakMonitor direct_mon;
  direct_cache.set_peak_monitor(&direct_mon);
  // This schedule is batched, so most samples are taken inside a batch loop
  // and the rest at the outermost scope: neither kind may leave out a value
  // that is alive when it is taken.
  std::size_t n_samples = 0, n_below_live = 0;
  direct_mon.on_sample =
      [&](std::size_t total, std::size_t,
          std::vector<sequant::eval::PeakLiveEntry> const& live) {
        std::size_t live_bytes = 0;
        for (auto const& e : live) live_bytes += e.bytes;
        ++n_samples;
        if (total < live_bytes) ++n_below_live;
      };
  ResultPtr direct_result;
  try {
    direct_result =
        sequant::eval::evaluate_ordered_schedule<sequant::Trace::On>(
            forest, ordered, rich, layout, yield, direct_cache, target, {},
            is_volatile_node);
  } catch (std::exception const& e) {
    std::cerr << "[b3-ordered-dry-wet-equivalence] direct evaluate threw: "
              << e.what() << "\n";
  }
  REQUIRE(direct_result);

  // ---- (B) meter()'s own ordered replay, on the SAME forest/policy/regime.
  // meter() builds its own internal cache (persistence-aware, is_volatile
  // matching policy.is_volatile_leaf via cfg.is_volatile below) and drives
  // the SAME driver entry (sequant::evaluate(Nodes const&, BatchPolicy
  // const&, ...), ordered_executor.hpp) that MPQC's wet ordered
  // path drives -- the point of this test.
  std::ostringstream meter_trace;
  logger.eval.stream = &meter_trace;
  CacheConfig cfg;
  cfg.is_volatile = is_volatile_node;
  cfg.min_repeats = 2;
  cfg.max_footprint = 0.;  // no footprint gate, matching the direct replay
  auto const meter_report = meter(forest, policy, regime, cfg);

  logger.eval.level = prev_level;
  logger.eval.stream = prev_stream;

  std::wcerr << L"\n=== [b3-ordered-dry-wet-equivalence] water-20 aux-only, "
             << forest.size() << L" terms ===\n"
             << L"  direct (wet-style) evaluate_ordered_schedule peak = "
             << direct_mon.hwmark_bytes << L" B ("
             << (double(direct_mon.hwmark_bytes) / 1e9) << L" GB)\n"
             << L"  meter() ordered replay peak                      = "
             << meter_report.peak_bytes << L" B ("
             << (meter_report.peak_bytes / 1e9) << L" GB)\n";
  INFO("direct (wet-style) peak = " << direct_mon.hwmark_bytes
                                    << " B; meter() peak = "
                                    << meter_report.peak_bytes << " B");
  CAPTURE(direct_mon.hwmark_bytes, meter_report.peak_bytes);

  CHECK(direct_mon.hwmark_bytes > 0);
  CHECK(n_samples > 0);
  CHECK(n_below_live == 0);
  CHECK(meter_report.peak_bytes > 0.0);
  CHECK(meter_report.scheduler == sequant::BatchScheduler::ordered);

  // THE payoff: dry (meter) == wet-style (direct) peak, exactly. If these
  // disagree, that is a REAL remaining dry/wet fidelity gap -- do not loosen
  // this to a tolerance to force a pass; a mismatch means b1's fix is
  // incomplete or another divergence exists.
  CHECK(meter_report.peak_bytes ==
        Catch::Approx(double(direct_mon.hwmark_bytes)).margin(1.0));
}
#endif  // !defined(SEQUANT_SKIP_LONG_TESTS)

#ifndef SEQUANT_SKIP_LONG_TESTS
// ===========================================================================
// ANALYSIS PROBE (uncommitted diagnostic): decompose the water-20 ORDERED
// executor dense-model peak into tier A (root-homed Κ-free composites) vs
// tier B (Κ-carrying aux-loop working set), and snapshot the co-resident set
// at the instant of realized high-water. Reuses the same fixture as the
// witness above. Run by name: [w20-peak-composition].
// ===========================================================================
TEST_CASE("w20-peak-composition", "[w20-peak-composition]") {
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;
  using Node = EvalNodeDryRun;

  auto ctx_resetter = sequant::tests::scoped_csv_ccsd_context();

  auto const body =
      orderedexec_witness_slurp(std::string(SEQUANT_UNIT_TESTS_SOURCE_DIR) +
                                "/data/csv_ccsd_doubles_residual_df.txt");
  REQUIRE(!body.empty());
  std::string line = body;
  if (auto nl = line.find('\n'); nl != std::string::npos)
    line = line.substr(0, nl);
  auto expr = sequant::deserialize<sequant::ExprPtr>(line);
  REQUIRE(expr->is<sequant::Sum>());
  auto const& summands = expr->as<sequant::Sum>().summands();

  std::size_t nterms = std::min<std::size_t>(summands.size(), 40);
  if (char const* nt = std::getenv("SEQUANT_UT_DRYRUN_NTERMS"))
    nterms = std::min<std::size_t>(summands.size(), std::atoll(nt));

  auto regime = orderedexec_witness_df_regime(kOrderedExecWater20_pVDZF12);
  auto cm = std::make_shared<sequant::eval::dryrun::CostModel const>(regime);

  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = [](sequant::Index const& ix) {
    return ix.basis().base_key() == L"Κ";
  };
  policy.is_batchable_external_index = [](sequant::Index const&) {
    return false;
  };
  policy.batch_spectator_indices = false;
  policy.batch_target_size = [](sequant::Index const&) -> std::size_t {
    return 256;
  };
  policy.is_volatile_leaf = [](sequant::Tensor const& t) {
    return t.label() == L"t";
  };
  policy.accumulation_factor = 1.0;
  policy.persistent_only = false;
  policy.peak_threshold = 1e11;
  policy.infeasible_is_error = false;  // may be over budget

  auto axes_map = std::make_shared<std::unordered_map<
      sequant::Expr const*,
      sequant::container::vector<sequant::NodeBatchAnnotation>>>();
  sequant::OptimizeOptions opts;
  opts.objective_function = sequant::ObjectiveFunction::DenseTimeSpaceBatched;
  opts.idx_to_extent = regime.idx_to_extent();
  opts.inner_pow = regime.inner_pow_fn();
  opts.batch_policy = policy;
  opts.volatile_weight = 20.0;
  opts.roofline.machine_balance = 200.0;
  opts.roofline.fast_mem_elems = 1000000.0;
  opts.term_batch_axes = axes_map;

  std::vector<Node> forest;
  for (std::size_t s = 0; s < nterms; ++s) {
    sequant::ExprPtr const term =
        orderedexec_witness_flatten_product(summands[s]);
    if (!term) continue;
    sequant::ExprPtr optimized;
    try {
      optimized = sequant::optimize(term, opts);
    } catch (std::exception const&) {
      continue;
    }
    if (!optimized) continue;
    sequant::BinarizationOptions bopts;
    if (auto it = axes_map->find(optimized.get()); it != axes_map->end())
      bopts.node_batch_axes = it->second;
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    forest.push_back(sequant::binarize<EvalExprDryRun>(optimized, {}, bopts));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  }
  REQUIRE(!forest.empty());

  auto const block_of = [](sequant::Index const&) -> std::size_t {
    return 256;
  };
  auto const rich = sequant::eval::compute_dag_boulevard(forest, *cm, block_of);
  REQUIRE(!rich.cells.empty());

  auto const legality = sequant::eval::analyze_legality(rich, forest, policy);
  auto const ordered =
      sequant::eval::build_ordered_schedule(rich, legality, policy, {L"Κ"});
  REQUIRE(sequant::eval::well_formed(ordered));

  auto const vmap = sequant::eval::build_value_node_map(forest);

  // hash -> ValueCell index
  std::unordered_map<std::size_t, std::size_t> hash_to_cell;
  for (auto const& vc : rich.cells) hash_to_cell.emplace(vc.hash, vc.value_id);
  // value_id -> cell index (identity here, but explicit)
  auto const cell_of_vid =
      [&](std::size_t vid) -> sequant::eval::ValueCell const& {
    return rich.cells[vid];
  };

  auto const is_K = [](sequant::Index const& ix) {
    return ix.basis().base_key() == L"Κ";
  };
  auto const space_sig = [](auto const& v) -> std::wstring {
    std::wstring s;
    for (std::size_t i = 0; i < v.size(); ++i) {
      if (i) s += L",";
      s += std::wstring(v[i].basis().base_key());
    }
    return s;
  };
  auto const foot = [&](sequant::eval::ValueCell const& vc) -> std::size_t {
    return sequant::eval::detail::cell_footprint(vc.carried, vc.home_modes, *cm,
                                                 block_of);
  };
  auto const node_kind = [&](std::size_t hash) -> std::wstring {
    auto it = vmap.find(hash);
    if (it == vmap.end()) return L"<?>";
    if (it->second->leaf()) return L"leaf:" + (*it->second)->to_latex();
    return L"I";
  };

  // ---------------- (1) TIER A: root-level BuildSteps ----------------
  std::vector<std::size_t> tierA_vids;
  for (auto const& step : ordered.root.steps)
    if (auto const* b = std::get_if<sequant::eval::BuildStep>(&step.value))
      tierA_vids.push_back(b->value_id);

  struct Row {
    std::size_t vid, bytes;
    std::wstring label;
  };
  std::vector<Row> tierA;
  std::size_t tierA_sum = 0;
  for (auto vid : tierA_vids) {
    auto const& vc = cell_of_vid(vid);
    std::size_t const b = foot(vc);
    tierA_sum += b;
    tierA.push_back(
        {vid, b, node_kind(vc.hash) + L"{" + space_sig(vc.carried) + L"}"});
  }
  std::sort(tierA.begin(), tierA.end(),
            [](Row const& a, Row const& b) { return a.bytes > b.bytes; });

  // ---------------- (2) TIER B: aux ScopeBlock nested steps ----------------
  std::vector<Row> tierB;
  std::size_t tierB_sum = 0;
  std::optional<Row> a1_row;
  std::function<void(sequant::eval::ScopeBlock const&)> walk_block =
      [&](sequant::eval::ScopeBlock const& blk) {
        auto record = [&](std::size_t vid, bool is_output,
                          sequant::eval::OutputKind kind) {
          auto const& vc = cell_of_vid(vid);
          std::size_t const b = foot(vc);
          tierB_sum += b;
          std::wstring tag =
              is_output ? (kind == sequant::eval::OutputKind::AccumulateSum
                               ? L" [out:Sum]"
                               : L" [out:Scatter]")
                        : L" [build]";
          Row r{vid, b,
                node_kind(vc.hash) + L"{" + space_sig(vc.carried) + L"}" + tag};
          tierB.push_back(r);
          // a1{i1,i2;mutilde1;K1}: the K1-carrying PPL prerequisite. Match any
          // Κ-carrying LoopLocal [build] cell (NOT an escape output -- those
          // are Κ-reductions that carry Κ only BELOW), pick the LARGEST
          // per-block.
          bool const carries_K =
              std::any_of(vc.carried.begin(), vc.carried.end(), is_K);
          if (!is_output && carries_K && (!a1_row || b > a1_row->bytes))
            a1_row = r;
        };
        for (auto const& step : blk.steps)
          if (auto const* b =
                  std::get_if<sequant::eval::BuildStep>(&step.value))
            record(b->value_id, false,
                   sequant::eval::OutputKind::AccumulateSum);
        for (auto const& [vid, kind] : blk.outputs) record(vid, true, kind);
        for (auto const& step : blk.steps)
          if (auto const* child =
                  std::get_if<sequant::eval::ScopeBlock>(&step.value))
            walk_block(*child);
      };
  // enumerate every root-level ScopeBlock (the aux Κ loop(s))
  for (auto const& step : ordered.root.steps)
    if (auto const* child = std::get_if<sequant::eval::ScopeBlock>(&step.value))
      walk_block(*child);
  std::sort(tierB.begin(), tierB.end(),
            [](Row const& a, Row const& b) { return a.bytes > b.bytes; });

  // ---------------- run the ordered executor with peak monitor ----------
  using annot_t = std::remove_cvref_t<decltype(forest.front()->annot())>;
  annot_t const layout{};
  sequant::eval::dryrun::DryRunLeafEvaluator const yield{cm};
  std::function<std::size_t(sequant::Index const&)> const target =
      [](sequant::Index const&) -> std::size_t { return 256; };

  auto& logger = sequant::Logger::instance();
  auto const prev_level = logger.eval.level;
  auto* const prev_stream = logger.eval.stream;
  std::ostringstream sink;
  logger.eval.level = 1;
  logger.eval.stream = &sink;

  auto ordered_cache = sequant::cache_manager(forest);
  auto aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);
  ordered_cache.set_array_ops(&aops);
  sequant::eval::PeakMonitor mon;
  std::size_t peak_total_snapshot = 0;
  std::size_t peak_clock = 0;
  std::vector<sequant::eval::PeakLiveEntry> peak_liveset;
  mon.on_peak_liveset =
      [&](std::size_t total,
          std::vector<sequant::eval::PeakLiveEntry> const& live) {
        peak_total_snapshot = total;  // last (== max) advance wins
        peak_liveset = live;
        // DIAGNOSTIC: timestamp THIS high-water in the access-clock timeline.
        // on_peak_liveset fires (in note_working_set) BEFORE observe advances
        // the mark, and only on a genuine new global high-water, so the FINAL
        // firing (max peak) captures the clock value at the peak instant. The
        // peak op's own operands were read just before this note_working_set
        // call, so their stamps are <= peak_clock.
        peak_clock = sequant::eval::AccessClock::now();
      };
  ordered_cache.set_peak_monitor(&mon);
  // DIAGNOSTIC: zero the access clock + last-read record for THIS measured run.
  sequant::eval::AccessClock::reset();
  ResultPtr ord_result;
  try {
    ord_result = sequant::eval::evaluate_ordered_schedule<sequant::Trace::On>(
        forest, ordered, rich, layout, yield, ordered_cache, target);
  } catch (std::exception const& e) {
    std::cerr << "[w20-peak-composition] ordered evaluate threw: " << e.what()
              << "\n";
  }
  logger.eval.level = prev_level;
  logger.eval.stream = prev_stream;

  // DIAGNOSTIC: hashes still ALIVE on the root cache AFTER the run == pinned
  // home entries (tier-A composites + block escape outputs the executor homes
  // at root). A genuinely use-counted (LoopLocal transient) value was
  // released at its last use and is NOT alive here. This
  // is the true discriminator for the tier-B sanity check: "dead-but-retained"
  // is EXPECTED for a pinned entry, but a NON-pinned (use-counted) entry that
  // looks dead-but-retained at peak signals a missed read path.
  std::unordered_set<std::size_t> pinned_now;
  ordered_cache.for_each_key([&](Node const& k) {
    if (ordered_cache.alive(k)) pinned_now.insert(k->hash_value());
  });

  auto const GB = [](std::size_t b) { return double(b) / 1e9; };
  auto const TB = [](std::size_t b) { return double(b) / 1e12; };

  std::wcerr << L"\n================= [w20-peak-composition] " << forest.size()
             << L" terms =================\n";
  std::wcerr << L"realized ordered peak (hwmark) = " << mon.hwmark_bytes
             << L" bytes (" << TB(mon.hwmark_bytes) << L" TB)\n";

  // ---- (1) tier A ----
  std::wcerr << L"\n--- TIER A: root-homed Κ-free composites (" << tierA.size()
             << L" BuildSteps), SUM = " << tierA_sum << L" bytes ("
             << TB(tierA_sum) << L" TB) ---\n";
  for (std::size_t i = 0; i < tierA.size() && i < 20; ++i)
    std::wcerr << L"  vid=" << tierA[i].vid << L"  " << GB(tierA[i].bytes)
               << L" GB  " << tierA[i].label << L"\n";

  // ---- (2) tier B ----
  std::wcerr << L"\n--- TIER B: Κ-carrying aux-loop working set ("
             << tierB.size() << L" steps), per-Κ-block SUM = " << tierB_sum
             << L" bytes (" << GB(tierB_sum) << L" GB) ---\n";
  for (std::size_t i = 0; i < tierB.size() && i < 25; ++i)
    std::wcerr << L"  vid=" << tierB[i].vid << L"  " << GB(tierB[i].bytes)
               << L" GB  " << tierB[i].label << L"\n";
  if (a1_row)
    std::wcerr << L"\n  a1{i1,i2;mutilde1;K1} LOCATED in aux block (tier B): "
               << L"vid=" << a1_row->vid << L"  per-block " << GB(a1_row->bytes)
               << L" GB  " << a1_row->label << L"\n";
  else
    std::wcerr << L"\n  a1{i1,i2;mutilde1;K1}: NOT FOUND among tier-B cells\n";

  // ---- (3) peak op ----
  std::wcerr << L"\n--- (3) PEAK OP: op_hash=" << mon.peak.op_hash
             << L"  bytes=" << mon.peak.bytes << L" (" << TB(mon.peak.bytes)
             << L" TB) ---\n";
  {
    auto it = vmap.find(mon.peak.op_hash);
    std::wstring where = L"unknown";
    bool in_tierA = std::any_of(tierA.begin(), tierA.end(), [&](Row const& r) {
      return cell_of_vid(r.vid).hash == mon.peak.op_hash;
    });
    bool in_tierB = std::any_of(tierB.begin(), tierB.end(), [&](Row const& r) {
      return cell_of_vid(r.vid).hash == mon.peak.op_hash;
    });
    if (in_tierA)
      where = L"TIER A (root-homed)";
    else if (in_tierB)
      where = L"TIER B (aux loop)";
    if (it != vmap.end()) {
      auto const hc = hash_to_cell.find(mon.peak.op_hash);
      std::wstring lab = hc != hash_to_cell.end()
                             ? node_kind(mon.peak.op_hash) + L"{" +
                                   space_sig(rich.cells[hc->second].carried) +
                                   L"}"
                             : (*it->second)->to_latex();
      std::wcerr << L"  peak op node = " << lab << L"   [" << where << L"]\n";
    } else {
      std::wcerr << L"  peak op_hash not in vmap (transient/leaf) [" << where
                 << L"]\n";
    }
  }

  // ---- (4) co-resident set at peak ----
  std::wstring const kA = L"A", kB = L"B", kLeaf = L"leaf/input", kOther = L"?";
  std::unordered_map<std::size_t, std::wstring> tierA_hashes, tierB_hashes;
  for (auto const& r : tierA) tierA_hashes[cell_of_vid(r.vid).hash] = r.label;
  for (auto const& r : tierB) tierB_hashes[cell_of_vid(r.vid).hash] = r.label;

  std::sort(peak_liveset.begin(), peak_liveset.end(),
            [](auto const& a, auto const& b) { return a.bytes > b.bytes; });
  std::size_t liveA = 0, liveB = 0, liveLeaf = 0, liveOther = 0, liveTotal = 0;
  std::wcerr << L"\n--- (4) CO-RESIDENT SET AT PEAK (total snapshot = "
             << peak_total_snapshot << L" bytes, " << TB(peak_total_snapshot)
             << L" TB; " << peak_liveset.size() << L" alive entries) ---\n";
  for (auto const& e : peak_liveset) {
    liveTotal += e.bytes;
    std::wstring tier, lab;
    if (auto it = tierA_hashes.find(e.hash); it != tierA_hashes.end()) {
      tier = kA;
      lab = it->second;
      liveA += e.bytes;
    } else if (auto it2 = tierB_hashes.find(e.hash);
               it2 != tierB_hashes.end()) {
      tier = kB;
      lab = it2->second;
      liveB += e.bytes;
    } else {
      auto vit = vmap.find(e.hash);
      if (vit != vmap.end() && vit->second->leaf()) {
        tier = kLeaf;
        lab = L"leaf:" + (*vit->second)->to_latex();
        liveLeaf += e.bytes;
      } else {
        tier = kOther;
        auto hc = hash_to_cell.find(e.hash);
        lab = hc != hash_to_cell.end()
                  ? node_kind(e.hash) + L"{" +
                        space_sig(rich.cells[hc->second].carried) + L"}"
                  : L"<not-in-rich>";
        liveOther += e.bytes;
      }
    }
    if (e.bytes > 1e8)  // only print entries > 0.1 GB to keep it readable
      std::wcerr << L"  [" << tier << L"] " << GB(e.bytes) << L" GB  " << lab
                 << L"\n";
  }
  std::wcerr << L"\n  co-resident totals: tierA = " << GB(liveA)
             << L" GB, tierB = " << GB(liveB) << L" GB, leaf/input = "
             << GB(liveLeaf) << L" GB, other = " << GB(liveOther)
             << L" GB ; SUM = " << GB(liveTotal) << L" GB\n";

  // ==================================================================
  // (6) EAGER-RELEASE RECLAIM: of the tier-A home floor alive at the
  //     realized peak, how much is DEAD-BUT-RETAINED -- its genuine last
  //     cache READ (AccessClock last_access) already happened BEFORE the
  //     peak instant (peak_clock) yet it stays pinned resident-until-reset.
  //     That sum is exactly the memory an eager release-at-last-use would
  //     reclaim on THIS peak.
  // ==================================================================
  auto const& lam = sequant::eval::AccessClock::last_access_map();
  std::size_t const total_ticks = sequant::eval::AccessClock::now();
  auto const last_access_of = [&](std::size_t h) -> std::size_t {
    auto it = lam.find(h);
    return it == lam.end() ? 0 : it->second;  // 0 == never cache-read
  };

  // forest-root hashes: their result buffer is ALSO pinned by the executor's
  // value_results vector until the final combine (after peak), so releasing
  // only the cache entry would not actually free them here -- reported as a
  // caveat, not subtracted from the primary metric (which is defined purely on
  // last_access < peak).
  std::unordered_set<std::size_t> root_hashes;
  for (auto&& n : forest) root_hashes.insert(n->hash_value());

  // which hashes are alive at the realized peak (the snapshot set).
  std::unordered_set<std::size_t> alive_at_peak;
  for (auto const& e : peak_liveset) alive_at_peak.insert(e.hash);

  // peak-liveset bytes per hash (the modeled size AT peak).
  std::unordered_map<std::size_t, std::size_t> peak_bytes_of;
  for (auto const& e : peak_liveset) peak_bytes_of[e.hash] = e.bytes;

  struct DR {
    std::size_t vid, bytes, last;
    bool is_root;
    std::wstring label;
  };
  std::vector<DR> dead_rows, live_rows;
  std::size_t reclaimable = 0, reclaimable_nonroot = 0;
  std::size_t neverread_bytes = 0;
  for (auto const& r : tierA) {
    std::size_t const h = cell_of_vid(r.vid).hash;
    if (!alive_at_peak.count(h)) continue;  // only floor ALIVE at peak
    std::size_t const la = last_access_of(h);
    std::size_t const bytes =
        peak_bytes_of.count(h) ? peak_bytes_of[h] : r.bytes;
    bool const is_root = root_hashes.count(h) != 0;
    DR row{r.vid, bytes, la, is_root, r.label};
    if (la < peak_clock) {  // dead-but-retained
      reclaimable += bytes;
      if (!is_root) reclaimable_nonroot += bytes;
      if (la == 0) neverread_bytes += bytes;
      dead_rows.push_back(row);
    } else {
      live_rows.push_back(row);
    }
  }
  std::sort(dead_rows.begin(), dead_rows.end(),
            [](DR const& a, DR const& b) { return a.bytes > b.bytes; });

  std::size_t const floor = tierA_sum;
  std::size_t const peak = mon.hwmark_bytes;
  std::wcerr << L"\n============ (6) EAGER-RELEASE RECLAIM ============\n";
  std::wcerr << L"  peak_clock = " << peak_clock << L" of " << total_ticks
             << L" total reads  ("
             << (total_ticks ? 100.0 * peak_clock / total_ticks : 0.0)
             << L"% through the walk => peak is "
             << (peak_clock * 2 < total_ticks ? L"EARLY" : L"LATE") << L")\n";
  std::wcerr << L"  peak op last cache-read clock = "
             << last_access_of(mon.peak.op_hash) << L" (op_hash="
             << mon.peak.op_hash << L")\n";
  std::wcerr << L"  tier-A home floor              = " << floor << L" B ("
             << TB(floor) << L" TB)\n";
  std::wcerr << L"  realized peak                  = " << peak << L" B ("
             << TB(peak) << L" TB)\n";
  std::wcerr << L"  DEAD-BUT-RETAINED (reclaimable)= " << reclaimable << L" B ("
             << TB(reclaimable) << L" TB)\n";
  std::wcerr << L"     = " << (floor ? 100.0 * reclaimable / floor : 0.0)
             << L"% of the 0.712 TB floor, "
             << (peak ? 100.0 * reclaimable / peak : 0.0)
             << L"% of the 0.99 TB peak\n";
  std::wcerr << L"     of which NEVER cache-read (last_access==0) = "
             << neverread_bytes << L" B (" << TB(neverread_bytes) << L" TB)\n";
  std::wcerr << L"     of which value_results-pinned forest ROOTS = "
             << (reclaimable - reclaimable_nonroot) << L" B; NON-root "
             << L"(truly free to drop here) = " << reclaimable_nonroot
             << L" B (" << TB(reclaimable_nonroot) << L" TB)\n";
  std::wcerr << L"  projected post-eager-release peak = "
             << (peak - reclaimable) << L" B (" << TB(peak - reclaimable)
             << L" TB)\n";
  std::wcerr << L"  (non-root-only projection         = "
             << (peak - reclaimable_nonroot) << L" B ("
             << TB(peak - reclaimable_nonroot) << L" TB))\n";

  std::wcerr
      << L"\n  -- top DEAD-BUT-RETAINED tier-A composites (by size) --\n";
  for (std::size_t i = 0; i < dead_rows.size() && i < 20; ++i)
    std::wcerr << L"    vid=" << dead_rows[i].vid << L"  "
               << GB(dead_rows[i].bytes) << L" GB  last_access="
               << dead_rows[i].last << L" < peak_clock=" << peak_clock
               << (dead_rows[i].is_root ? L"  [ROOT]" : L"") << L"  "
               << dead_rows[i].label << L"\n";

  // The specific big composites the analysis flags.
  std::wcerr << L"\n  -- fate of the BIG composites --\n";
  for (std::size_t vid :
       {std::size_t(88), std::size_t(163), std::size_t(115), std::size_t(87)}) {
    if (vid >= rich.cells.size()) continue;
    std::size_t const h = cell_of_vid(vid).hash;
    std::size_t const la = last_access_of(h);
    bool const alive = alive_at_peak.count(h) != 0;
    std::size_t const bytes =
        peak_bytes_of.count(h) ? peak_bytes_of[h] : foot(cell_of_vid(vid));
    std::wstring const verdict =
        !alive ? L"NOT alive at peak"
               : (la < peak_clock ? L"RECLAIMABLE (dead-but-retained)"
                                  : L"PENDING at peak (read >= peak_clock)");
    std::wcerr << L"    vid=" << vid << L"  " << GB(bytes)
               << L" GB  last_access=" << la << L" vs peak_clock=" << peak_clock
               << L"  " << node_kind(h) << L"{"
               << space_sig(cell_of_vid(vid).carried) << L"}  => " << verdict
               << L"\n";
  }

  // (7) SANITY CHECK (corrected classification): the probe's "tier-B" set
  //     (values enumerated inside aux ScopeBlocks) MIXES two kinds:
  //       (a) genuine LoopLocal transients ([build]) -- use-counted, released
  //           at last use, NOT alive post-run; and
  //       (b) block ESCAPE outputs ([out:Sum]/[out:Scatter]) -- which the
  //           executor HOMES at the root cache (pinned) on block close, so
  //           they behave exactly like tier-A.
  //     Only (a) is use-counted, so only (a) must have last_access >=
  //     peak_clock when alive at peak. Discriminate with pinned_now (alive on
  //     root post- run): a pinned entry that looks dead-but-retained is
  //     EXPECTED (it is just more pinned floor); a NON-pinned entry that looks
  //     dead is the real missed-read-path signal.
  std::size_t tierB_alive = 0, tierB_pending = 0;
  std::size_t tierB_pinned_dead = 0, tierB_pinned_dead_bytes = 0;
  std::size_t tierB_transient_dead = 0, tierB_transient_dead_bytes = 0;
  for (auto const& r : tierB) {
    std::size_t const h = cell_of_vid(r.vid).hash;
    if (!alive_at_peak.count(h)) continue;
    ++tierB_alive;
    std::size_t const la = last_access_of(h);
    std::size_t const bytes =
        peak_bytes_of.count(h) ? peak_bytes_of[h] : r.bytes;
    if (la >= peak_clock) {
      ++tierB_pending;
    } else if (pinned_now.count(h)) {
      ++tierB_pinned_dead;  // homed escape output: dead-but-retained EXPECTED
      tierB_pinned_dead_bytes += bytes;
    } else {
      ++tierB_transient_dead;  // genuine transient looking dead: the RED FLAG
      tierB_transient_dead_bytes += bytes;
    }
  }
  std::wcerr << L"\n============ (7) SANITY CHECK (tier-B, corrected) ======\n";
  std::wcerr << L"  tier-B alive at peak = " << tierB_alive << L"\n";
  std::wcerr << L"    pending (last>=peak, use-counted still-needed) = "
             << tierB_pending << L"\n";
  std::wcerr << L"    PINNED homed-output dead-but-retained (EXPECTED) = "
             << tierB_pinned_dead << L" (" << TB(tierB_pinned_dead_bytes)
             << L" TB)\n";
  std::wcerr << L"    NON-pinned transient looking dead (RED FLAG if >0) = "
             << tierB_transient_dead << L" (" << TB(tierB_transient_dead_bytes)
             << L" TB)\n";
  std::wcerr << L"  => "
             << (tierB_transient_dead == 0
                     ? L"PASS: every use-counted transient alive at peak is "
                       L"still-pending; instrumentation catches all reads"
                     : L"SUSPECT: a use-counted transient looks dead -- missed "
                       L"read path")
             << L"\n";

  // (8) The FULL pinned peak: tier-A floor + homed escape outputs are BOTH
  //     pinned-until-reset and BOTH mostly dead-but-retained at the peak.
  //     Report the combined reclaimable so the caller sees the whole pinned
  //     overhang.
  std::size_t const pinned_dead_total = reclaimable + tierB_pinned_dead_bytes;
  std::wcerr << L"\n============ (8) TOTAL PINNED DEAD-BUT-RETAINED ========\n";
  std::wcerr << L"  tier-A floor reclaimable          = " << reclaimable
             << L" B (" << TB(reclaimable) << L" TB)\n";
  std::wcerr << L"  + homed escape-output reclaimable = "
             << tierB_pinned_dead_bytes << L" B ("
             << TB(tierB_pinned_dead_bytes) << L" TB)\n";
  std::wcerr << L"  = TOTAL pinned dead-but-retained  = " << pinned_dead_total
             << L" B (" << TB(pinned_dead_total) << L" TB), "
             << (peak ? 100.0 * pinned_dead_total / peak : 0.0)
             << L"% of the realized peak\n";
  std::wcerr << L"  residual live at peak instant     = "
             << (peak - pinned_dead_total) << L" B ("
             << TB(peak - pinned_dead_total) << L" TB)\n";
  std::wcerr << L"  NOTE: releasing at last-use MOVES the global peak; this "
                L"residual is a LOWER BOUND on the post-release peak, and the "
                L"reclaim an UPPER BOUND on the saving at THIS instant.\n";

  std::wcerr << L"====================================================\n";
  CHECK(mon.hwmark_bytes > 0);
}
#endif  // !defined(SEQUANT_SKIP_LONG_TESTS)

// ===========================================================================
// A value MATERIALIZED across a forced loop split is built in its home block
// (its in-nest readers take the per-batch cell) and escapes from that same
// block outward (the other pass takes the assembled form). well_formed admits
// exactly that: every block listing the value in `outputs` either holds its
// BuildStep or is an ancestor of the block that does. Any other combination
// of build and escape sites is still duplicate production.
// ===========================================================================
TEST_CASE("well-formed-home-escape", "[ordered][escape-chain]") {
  using sequant::eval::BuildStep;
  using sequant::eval::OrderedSchedule;
  using sequant::eval::OutputKind;
  using sequant::eval::ScopeBlock;
  using sequant::eval::Step;
  using sequant::eval::well_formed;

  // outer loop { inner loop { build 1; escape 1 } escape 1 }
  auto const make = [](bool build_in_inner) {
    ScopeBlock inner;
    inner.axis = sequant::Index{L"i_2"};
    inner.latitude_ordinal = 0;
    if (build_in_inner) inner.steps.push_back(Step{BuildStep{1}});
    inner.outputs.push_back({1, OutputKind::AccumulateScatter});

    ScopeBlock sibling;
    sibling.axis = sequant::Index{L"i_2"};
    sibling.latitude_ordinal = 1;  // distinct ordinal: sibling, not a chain
    if (!build_in_inner) sibling.steps.push_back(Step{BuildStep{1}});

    ScopeBlock outer;
    outer.axis = sequant::Index{L"i_1"};
    outer.latitude_ordinal = 0;
    outer.steps.push_back(Step{std::move(inner)});
    outer.steps.push_back(Step{std::move(sibling)});
    outer.outputs.push_back({1, OutputKind::AccumulateScatter});

    OrderedSchedule sched;
    sched.root.steps.push_back(Step{std::move(outer)});
    sched.num_values = 2;
    return sched;
  };

  // built where it escapes; the outer escape is an ancestor of that block
  CHECK(well_formed(make(/*build_in_inner=*/true)));
  // the same escape chain, but the BuildStep moved to a SIBLING block: the
  // inner escape is neither the home block nor an ancestor of it
  CHECK_FALSE(well_formed(make(/*build_in_inner=*/false)));
}

// A plain (non-template) `requires(...) { c.f(); }` at namespace scope has no
// substitution to be SFINAE-safe over, so an absent member is a hard compile
// error there, not a `false` result -- exactly the failure this test wants to
// witness (a name lookup failure), so a template wrapper is needed to make
// the check itself well-formed.
namespace {
template <typename Cache>
concept has_loop_colored_slice_seam =
    requires(Cache& c) { c.loop_colored_slice_seam(); };
}  // namespace

TEST_CASE("ordered executor has no slice seam", "[ordered][cell_table]") {
  static_assert(!has_loop_colored_slice_seam<sequant::CacheManager<ScalarNode>>,
                "the loop-colored slice seam must be gone from the cache");
  SUCCEED();
}

// The value-keyed cache machinery (home slots, coloring,
// the release bridge) that only the ordered path used is gone now that the
// executor runs entirely on cells. Same SFINAE-friendly-lookup rationale as
// the slice-seam concept above: a plain out-of-line `requires` expression
// would be a hard compile error on a genuinely absent member, not a `false`
// result, so each check is wrapped in its own concept.
namespace {
template <typename Cache>
concept has_ensure_home_slot_1 =
    requires(Cache& c, typename Cache::cache_key_type const& k) {
      c.ensure_home_slot(k);
    };
template <typename Cache>
concept has_ensure_home_slot_3 =
    requires(Cache& c, typename Cache::cache_key_type const& k) {
      c.ensure_home_slot(k, std::size_t{1}, false);
    };
template <typename Cache>
concept has_release_at = requires(
    Cache& c, typename Cache::cache_key_type const& k) { c.release_at(k); };
template <typename Cache>
concept has_recolor = requires(
    Cache& c, typename Cache::cache_key_type const& k) { c.recolor(k); };
template <typename Schedule>
concept has_home_mode_depth = requires(Schedule& s) { s.home_mode_depth; };
// The residency/role inference machinery that no
// production path consults any more (verified zero-callers). Same
// SFINAE-friendly-lookup rationale as above.
template <typename Cache>
concept has_peek_at = requires(
    Cache& c, typename Cache::cache_key_type const& k) { c.peek_at(k); };
template <typename Cache>
concept has_entry_is_persistent =
    requires(Cache const& c, typename Cache::cache_key_type const& k) {
      c.entry_is_persistent(k);
    };
template <typename Cache>
concept has_dump_entries_for_hash =
    requires(Cache const& c) { c.dump_entries_for_hash(std::size_t{0}); };
template <typename Cache>
concept has_stored_this_eval =
    requires(Cache const& c, typename Cache::cache_key_type const& k) {
      c.stored_this_eval(k);
    };
template <typename M2L>
concept has_mode_of =
    requires(M2L const& m, sequant::DagScopeLevel const& l) { m.mode_of(l); };
// The value-id slice coloring is gone --
// CachedValue holds only the node.
template <typename CV>
concept has_coloring_member = requires(CV const& v) { v.coloring; };
}  // namespace

TEST_CASE("no-legacy-value-cache", "[ordered][cell_table]") {
  static_assert(!has_ensure_home_slot_1<sequant::CacheManager<ScalarNode>>,
                "ensure_home_slot(key) must be gone from the cache");
  static_assert(
      !has_ensure_home_slot_3<sequant::CacheManager<ScalarNode>>,
      "ensure_home_slot(key, use_count, persistent) must be gone from the "
      "cache");
  static_assert(!has_release_at<sequant::CacheManager<ScalarNode>>,
                "release_at must be gone from the cache");
  static_assert(!has_recolor<sequant::CacheManager<ScalarNode>>,
                "recolor must be gone from the cache");
  static_assert(!has_home_mode_depth<OrderedSchedule>,
                "home_mode_depth must be gone from the ordered schedule");
  static_assert(!has_peek_at<sequant::CacheManager<ScalarNode>>,
                "peek_at must be gone from the cache");
  static_assert(!has_entry_is_persistent<sequant::CacheManager<ScalarNode>>,
                "entry_is_persistent must be gone from the cache");
  static_assert(!has_dump_entries_for_hash<sequant::CacheManager<ScalarNode>>,
                "dump_entries_for_hash must be gone from the cache");
  static_assert(!has_stored_this_eval<sequant::CacheManager<ScalarNode>>,
                "stored_this_eval(key) must be gone from the cache");
  static_assert(!has_mode_of<sequant::ModeToLevel>,
                "ModeToLevel::mode_of must be gone");
  static_assert(
      !has_coloring_member<sequant::eval::CachedValue<ScalarNode>>,
      "CachedValue must hold only the node -- the value-id slice coloring "
      "must be gone");
  SUCCEED();
}

// ===========================================================================
// Explicit value cells, final round (C1): a LEAF's FIRST touch must be served
// through its Read, sliced. The read resolver defers a leaf whose cell has no
// result yet (nothing has recorded it), the leaf evaluator runs, and the leaf
// is recorded -- but the value handed to the consumer used to be the WHOLE
// leaf, with nothing left on that path to apply the Read's declared slice.
// So the first consumer of a leaf inside a batch loop got a whole
// operand where the schedule declares a batch slice, while every LATER
// consumer of the same leaf got the declared slice -- a silent
// whole-against-sliced pairing.
//
// Driven at the read path directly (a hand-built table + registry + resolver
// plus a cache carrying one batch-loop context) rather than through a whole
// derived schedule: the defect is entirely in which value the leaf leg
// resolves to, and this pins it without depending on a schedule shape that
// happens to touch some leaf first inside a loop.
// ===========================================================================
TEST_CASE("ordered-leaf-first-touch-read", "[ordered][cell_registry]") {
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;

  auto ctx0 = sequant::get_default_context_snapshot();
  ctx0.set_first_dummy_index_ordinal(1000000);
  auto ctx_resetter = sequant::set_scoped_default_context(std::move(ctx0));
  // X and P are real arrays (Symm), derivable only over a real basis
  auto real_basis = sequant::tests::scoped_real_basis();

  sequant::eval::dryrun::SizeRegime regime;
  regime.space_extent = {{L"i", 8}, {L"a", 4}};
  auto const cm =
      std::make_shared<sequant::eval::dryrun::CostModel const>(regime);

  // C = X(i_1) * P(a_1): X is the leaf whose Read declares a slice on the
  // enclosing loop; P is deliberately NOT a value of the table (a transient,
  // which the resolver reports as such and the caller evaluates in place).
  auto const mk = [](std::wstring const& label, sequant::Index const& ix) {
    return sequant::ex<sequant::Tensor>(
        label, sequant::bra(sequant::container::svector<sequant::Index>{ix}),
        sequant::ket{}, sequant::Symmetry::Nonsymm,
        sequant::BraKetSymmetry::Symm, sequant::ColumnSymmetry::Nonsymm);
  };
  auto const prod = sequant::ex<sequant::Product>(
      1,
      sequant::ExprPtrList{mk(L"X", sequant::Index{L"i_1"}),
                           mk(L"P", sequant::Index{L"a_1"})},
      sequant::Product::Flatten::No);
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  auto const node = sequant::binarize<EvalExprDryRun>(prod);
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  REQUIRE_FALSE(node.leaf());
  // Whichever leg carries i_1 is the table's leaf value; the other is the
  // transient.
  auto const carries_i = [](EvalNodeDryRun const& n) {
    for (auto const& ix : n->canon_indices())
      if (ix.label() == L"i_1") return true;
    return false;
  };
  REQUIRE(carries_i(node.left()) != carries_i(node.right()));
  std::size_t const x_hash = carries_i(node.left())
                                 ? node.left()->hash_value()
                                 : node.right()->hash_value();

  // The table: cell 0 = the Leaf (value 0); cell 1 = the consumer's Build
  // (value 1) at the loop's scope; one Read of value 0 declaring the slice of
  // position 0 by loop instance (1,0).
  sequant::eval::CellTable table;
  {
    sequant::eval::TableCell leaf;
    leaf.value_id = 0;
    leaf.production.kind = sequant::eval::ProductionKind::Leaf;
    table.cells.push_back(leaf);
    sequant::eval::TableCell build;
    build.value_id = 1;
    build.production.kind = sequant::eval::ProductionKind::Build;
    build.scope.path = {{sequant::eval::LoopKey{1, 0}, 0}};
    build.sliced = {{0, sequant::eval::LoopKey{1, 0}}};
    table.cells.push_back(build);
    table.reads.push_back(
        sequant::eval::Read{1, 0, 0, {{0, sequant::eval::LoopKey{1, 0}}}, {}});
  }
  sequant::eval::CellRegistry registry(table);
  sequant::eval::CellReadResolver resolver(
      registry, [x_hash](std::size_t h) -> std::optional<std::size_t> {
        if (h == x_hash) return std::size_t{0};
        return std::nullopt;  // the partner leg is a transient
      });
  auto cache = sequant::CacheManager<EvalNodeDryRun>::empty();
  auto aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);
  cache.set_array_ops(&aops);
  sequant::eval::BatchContext bctx;
  bctx.push_back({sequant::Index{L"i_1"},
                  sequant::eval::DagScopeLevel{1, L"i", 0, 0, 0},
                  {2, 4},
                  std::nullopt});
  cache.set_batch_context(bctx);

  // The executor's own compute step for cell#1 (it begins the consumer and
  // reads both legs itself).
  sequant::eval::dryrun::DryRunLeafEvaluator const yield{cm};
  sequant::ResultPtr const got =
      sequant::eval::detail::compute_cell<sequant::Trace::Off>(
          node, /* cell = */ 1, resolver, yield, cache, bctx);
  REQUIRE(got);

  // The leaf reached the contraction SLICED to [2,4): the product's own i_1
  // mode carries the batch extent and the absolute lower bound. Served whole
  // (the pre-fix behavior) the result has no override on that position at
  // all, and lobound 0.
  auto const idx = sequant::eval::dryrun::detail::indices_of(*got);
  auto const ov = sequant::eval::dryrun::detail::overrides_of(*got);
  auto const lob = sequant::eval::dryrun::detail::lobounds_of(*got);
  std::optional<std::size_t> i_pos;
  for (std::size_t p = 0; p < idx.size(); ++p)
    if (idx[p].label() == L"i_1") i_pos = p;
  REQUIRE(i_pos.has_value());
  REQUIRE(ov.count(*i_pos) == 1);
  CHECK(ov.at(*i_pos) == 2);
  REQUIRE(lob.count(*i_pos) == 1);
  CHECK(lob.at(*i_pos) == 2);

  // The Read was consumed exactly once by the two fetches the leg makes (the
  // deferring first touch left it unconsumed; the second served it), so the
  // consumer has no read of that value left.
  CHECK_THROWS(resolver.fetch(x_hash, bctx));
}

// ===========================================================================
// The last read of a cell takes its value over (CellRegistry::take); what it
// reads -- a slice, a time-reversal image -- is a view that keeps the whole
// value alive through the op that consumes it, as the TiledArray backend's
// view holds its parent. The working set of that op counts the whole value:
// P = X' * Y, X' the last read of X, flat and nested, whole and sliced.
// ===========================================================================
namespace {
struct DrainedRead {
  std::size_t sample = 0;    // the consuming product's working-set sample
  std::size_t expected = 0;  // the whole of X + Y + the result
};

// P = node = X' * Y computed for its cell by compute_cell, X' the last read
// of the non-persistent Leaf cell of X (sliced at X's canon position
// `slice_at` by the loop (1,0) over [2,4) on `axis`, if given), Y a
// transient leaf evaluated in place
DrainedRead drained_read(
    sequant::eval::dryrun::EvalNodeDryRun const& node, bool x_left,
    std::optional<std::size_t> slice_at, sequant::Index const& axis,
    std::shared_ptr<sequant::eval::dryrun::CostModel const> const& cm,
    bool x_in_table = true) {
  using namespace sequant::eval;
  auto const& x = x_left ? node.left() : node.right();
  auto const& y = x_left ? node.right() : node.left();
  std::size_t const x_hash = x->hash_value();
  CellTable table;
  {
    TableCell leaf;
    leaf.value_id = 0;
    leaf.production.kind = ProductionKind::Leaf;
    table.cells.push_back(leaf);
    TableCell build;
    build.value_id = 1;
    build.production.kind = ProductionKind::Build;
    if (slice_at) {
      std::optional<std::size_t> at;
      for (std::size_t p = 0; p < node->canon_indices().size(); ++p)
        if (node->canon_indices()[p] == axis) at = p;
      REQUIRE(at.has_value());
      build.scope.path = {{LoopKey{1, 0}, 0}};
      build.sliced = {{*at, LoopKey{1, 0}}};
    }
    table.cells.push_back(build);
    Read r{1, 0, 0, {}, {}};
    if (slice_at) r.slice = {{*slice_at, LoopKey{1, 0}}};
    table.reads.push_back(r);
  }
  CellRegistry registry(table);
  CellReadResolver resolver(
      registry,
      [x_hash, x_in_table](std::size_t h) -> std::optional<std::size_t> {
        if (h == x_hash && x_in_table) return std::size_t{0};
        return std::nullopt;  // Y (and X if not x_in_table): a transient
      });
  // the one Read is the last of its source: it takes the value over
  sequant::container::vector<char> const last_reads{1};
  resolver.set_last_reads(&last_reads);
  auto cache = sequant::CacheManager<dryrun::EvalNodeDryRun>::empty();
  auto aops = dryrun::make_dryrun_array_ops(cm);
  cache.set_array_ops(&aops);
  BatchContext bctx;
  if (slice_at)
    bctx.push_back(
        {axis,
         DagScopeLevel{1, std::wstring(axis.space().base_key()), 0, 0, 0},
         {2, 4},
         std::nullopt});
  cache.set_batch_context(bctx);
  PeakMonitor mon;
  std::size_t sample = 0;
  mon.on_sample = [&](std::size_t total, std::size_t op,
                      std::vector<PeakLiveEntry> const&) {
    if (op == node->hash_value()) sample = std::max(sample, total);
  };
  cache.set_peak_monitor(&mon);
  auto& logger = sequant::Logger::instance();
  auto const prev_level = logger.eval.level;
  auto* const prev_stream = logger.eval.stream;
  std::ostringstream trace_os;
  logger.eval.level = 1;  // arms the per-op working-set samples
  logger.eval.stream = &trace_os;
  dryrun::DryRunLeafEvaluator const yield{cm};
  sequant::ResultPtr got;
  std::size_t transient = 0;  // a copy the product made of an operand
  try {
    got = detail::compute_cell<sequant::Trace::On>(node, 1, resolver, yield,
                                                   cache, bctx);
    transient = detail::last_op_transient_bytes();
  } catch (...) {
    logger.eval.level = prev_level;
    logger.eval.stream = prev_stream;
    throw;
  }
  logger.eval.level = prev_level;
  logger.eval.stream = prev_stream;
  REQUIRE(got);
  // the read took X over, or X is no value of the table
  CHECK(resolver.operand_drained(x_hash));
  return {sample, yield(x)->size_in_bytes() + yield(y)->size_in_bytes() +
                      got->size_in_bytes() + transient};
}

// a tensor spelled `s`, time-reversal symmetric, with no other symmetry
sequant::ExprPtr trs_tensor(std::wstring_view s) {
  using namespace sequant;
  auto const t = deserialize(s, {.def_perm_symm = Symmetry::Nonsymm,
                                 .def_braket_symm = BraKetSymmetry::Nonsymm,
                                 .def_col_symm = ColumnSymmetry::Nonsymm})
                     ->as<Tensor>();
  return ex<Tensor>(t.label(), bra(t.bra()), ket(t.ket()), aux(t.aux()),
                    Symmetry::Nonsymm, BraKetSymmetry::Nonsymm,
                    ColumnSymmetry::Nonsymm, KramersSymmetry::TimeReversal);
}
}  // namespace

TEST_CASE("ordered: a last read keeps its whole source in the working set",
          "[ordered][cell_registry][time-reversal]") {
  using sequant::Index;
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;
  auto const carries = [](EvalNodeDryRun const& n, std::wstring const& l) {
    for (auto const& ix : n->canon_indices())
      if (ix.label() == l) return true;
    return false;
  };

  SECTION("sliced, flat and nested") {
    auto ctx0 = sequant::get_default_context_snapshot();
    ctx0.set_first_dummy_index_ordinal(1000000);
    auto ctx_resetter = sequant::set_scoped_default_context(std::move(ctx0));
    auto real_basis = sequant::tests::scoped_real_basis();
    sequant::eval::dryrun::SizeRegime regime;
    regime.space_extent = {{L"i", 8}, {L"a", 4}};
    regime.csv_osv_moment.fill(3.0);  // a<i> domains of 3
    auto const cm =
        std::make_shared<sequant::eval::dryrun::CostModel const>(regime);
    auto const mk = [](std::wstring const& label, sequant::Index const& b,
                       sequant::Index const& k) {
      return sequant::ex<sequant::Tensor>(
          label, sequant::bra(sequant::container::svector<sequant::Index>{b}),
          sequant::ket(sequant::container::svector<sequant::Index>{k}),
          sequant::Symmetry::Nonsymm, sequant::BraKetSymmetry::Nonsymm,
          sequant::ColumnSymmetry::Nonsymm);
    };
    Index const i1(L"i_1"), a1(L"a_1");
    for (bool const nested : {false, true}) {
      INFO("nested " << nested);
      // C = X(a_1, i_1) * Y(i_2, i_3), X nested over a_1<i_1> if `nested`
      Index const xa = nested ? Index(L"a_1", {i1}) : a1;
      auto const prod = sequant::ex<sequant::Product>(
          1,
          sequant::ExprPtrList{mk(L"X", xa, i1),
                               mk(L"Y", Index(L"i_2"), Index(L"i_3"))},
          sequant::Product::Flatten::No);
      SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
      auto const node = sequant::binarize<EvalExprDryRun>(prod);
      SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
      REQUIRE_FALSE(node.leaf());
      bool const x_left = carries(node.left(), L"i_1");
      REQUIRE(x_left != carries(node.right(), L"i_1"));
      auto const& x = x_left ? node.left() : node.right();
      std::optional<std::size_t> at;
      for (std::size_t p = 0; p < x->canon_indices().size(); ++p)
        if (x->canon_indices()[p] == i1) at = p;
      REQUIRE(at.has_value());
      auto const r = drained_read(node, x_left, at, i1, cm);
      CHECK(r.sample == r.expected);
    }
  }

  SECTION("whole, through a time reversal, flat and nested") {
    auto lax = sequant::tests::scoped_lax_braket_pairing();
    auto ctx0 = sequant::get_default_context_snapshot();
    ctx0.set_first_dummy_index_ordinal(1000000);
    auto isr =
        sequant::mbpt::make_min_sr_spaces(sequant::mbpt::SpinConvention::None);
    sequant::mbpt::add_fermi_spin(*isr);
    sequant::mbpt::add_df_spaces(isr);
    ctx0.set(isr);
    ctx0.set(sequant::CanonicalizeOptions{
        .fold_kramers_eval_leaves =
            sequant::CanonicalizeOptions::FoldKramersEvalLeaves::Yes});
    auto ctx_resetter = sequant::set_scoped_default_context(std::move(ctx0));
    sequant::eval::dryrun::SizeRegime regime;
    regime.space_extent = {{L"i↑", 4}, {L"i↓", 4}, {L"i", 8}, {L"a↑", 3},
                           {L"a↓", 3}, {L"a", 6},  {L"Κ", 5}};
    regime.csv_osv_moment.fill(3.0);  // a<i> domains of 3
    auto const cm =
        std::make_shared<sequant::eval::dryrun::CostModel const>(regime);
    sequant::BinarizationOptions const fold{.kramers_fold_intermediates = true};
    // X' = the leaf spelled with ↓ flavours, read as the time-reversal image
    // of its ↑ spelling: flat, the union mode i_1 exchanged with a sign;
    // nested, the union inner mode a_1<i↓_1> exchanged (a map), and with
    // flavoured modes only (a relabeling, which the dry run prices as an
    // array of its own, as it does any relabeling). Y = h over the DF space
    // alone.
    Index const id1(L"i↓_1");
    for (auto const& [xs, open] :
         {std::pair{std::wstring(L"g{i_1;i↓_2;Κ_1}"),
                    sequant::IndexSet{Index(L"i_1"), Index(L"i↓_2")}},
          std::pair{std::wstring(L"t{a_1<i↓_1>;i↓_1;Κ_1}"),
                    sequant::IndexSet{Index(L"a_1", {id1}), id1}},
          std::pair{std::wstring(L"t{a↓_1<i↓_1>;i↓_1;Κ_1}"),
                    sequant::IndexSet{Index(L"a↓_1", {id1}), id1}}}) {
      INFO(sequant::toUtf8(xs));
      auto const prod = sequant::ex<sequant::Product>(
          1, sequant::ExprPtrList{trs_tensor(xs), trs_tensor(L"h{;;Κ_1}")},
          sequant::Product::Flatten::No);
      SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
      auto const node = sequant::binarize<EvalExprDryRun>(prod, open, fold);
      SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
      REQUIRE_FALSE(node.leaf());
      bool const x_left =
          node.left()->canon_transform().time_reversed.has_value();
      auto const& x = x_left ? node.left() : node.right();
      REQUIRE(x->canon_transform().time_reversed.has_value());
      for (bool const in_table : {true, false}) {
        // X a value of the table, read last; or a leaf that is no table
        // value (fetched for this read alone, held by nobody else)
        INFO("X a value of the table: " << in_table);
        auto const r = drained_read(node, x_left, std::nullopt, Index(L"i_1"),
                                    cm, in_table);
        CHECK(r.sample == r.expected);
      }
    }
  }
}

namespace {
/// what a read through a non-trivial transform keeps beside itself
struct TransformedRead {
  std::size_t sample = 0;  // the consuming product's working-set sample
  std::size_t x = 0, x_read = 0, y = 0, p = 0;  // the bytes of the buffers
};

// P = node = X' * Y computed for its cell by compute_cell, X' a read of X's
// Leaf cell that is NOT its last read (so it takes nothing over), sliced at
// X's canon position `slice_at` by the loop (1,0) over [2,4) on `axis` if
// given; X counted as resident (the registry's value in the working set, as
// a cell kept in memory) or not (as a cell charged to disk); Y a transient
// leaf evaluated in place
TransformedRead transformed_read(
    sequant::eval::dryrun::EvalNodeDryRun const& node, bool x_left,
    std::optional<std::size_t> slice_at, sequant::Index const& axis,
    std::shared_ptr<sequant::eval::dryrun::CostModel const> const& cm,
    bool resident) {
  using namespace sequant::eval;
  auto const& x = x_left ? node.left() : node.right();
  auto const& y = x_left ? node.right() : node.left();
  std::size_t const x_hash = x->hash_value();
  CellTable table;
  std::optional<std::size_t> p_at;
  {
    TableCell leaf;
    leaf.value_id = 0;
    leaf.production.kind = ProductionKind::Leaf;
    table.cells.push_back(leaf);
    TableCell build;
    build.value_id = 1;
    build.production.kind = ProductionKind::Build;
    if (slice_at) {
      for (std::size_t p = 0; p < node->canon_indices().size(); ++p)
        if (node->canon_indices()[p] == axis) p_at = p;
      REQUIRE(p_at.has_value());
      build.scope.path = {{LoopKey{1, 0}, 0}};
      build.sliced = {{*p_at, LoopKey{1, 0}}};
    }
    table.cells.push_back(build);
    Read r{1, 0, 0, {}, {}};
    if (slice_at) r.slice = {{*slice_at, LoopKey{1, 0}}};
    table.reads.push_back(r);
  }
  CellRegistry registry(table);
  CellReadResolver resolver(
      registry, [x_hash](std::size_t h) -> std::optional<std::size_t> {
        if (h == x_hash) return std::size_t{0};
        return std::nullopt;  // Y: a transient
      });
  // the one Read is not the last of its source: the registry keeps X
  sequant::container::vector<char> const last_reads{0};
  resolver.set_last_reads(&last_reads);
  auto cache = sequant::CacheManager<dryrun::EvalNodeDryRun>::empty();
  auto aops = dryrun::make_dryrun_array_ops(cm);
  cache.set_array_ops(&aops);
  // the registry's live values, resident or not
  sequant::eval::ExternalStore const store{
      .bytes = [&registry, resident]() -> std::size_t {
        std::size_t b = 0;
        if (resident)
          registry.for_each_live([&](CellId, sequant::ResultPtr const& v) {
            b += v->size_in_bytes();
          });
        return b;
      },
      .for_each =
          [&registry, resident](
              std::function<void(std::size_t, std::size_t)> const& emit) {
            if (resident)
              registry.for_each_live(
                  [&](CellId c, sequant::ResultPtr const& v) {
                    emit(c, v->size_in_bytes());
                  });
          },
      .holds =
          [&registry, resident](sequant::ResultPtr const& v) {
            return resident && registry.holds(v);
          }};
  cache.set_external_store(&store);
  BatchContext bctx;
  if (slice_at)
    bctx.push_back(
        {axis,
         DagScopeLevel{1, std::wstring(axis.space().base_key()), 0, 0, 0},
         {2, 4},
         std::nullopt});
  cache.set_batch_context(bctx);
  PeakMonitor mon;
  std::size_t sample = 0;
  mon.on_sample = [&](std::size_t total, std::size_t op,
                      std::vector<PeakLiveEntry> const&) {
    if (op == node->hash_value()) sample = std::max(sample, total);
  };
  cache.set_peak_monitor(&mon);
  auto& logger = sequant::Logger::instance();
  auto const prev_level = logger.eval.level;
  auto* const prev_stream = logger.eval.stream;
  std::ostringstream trace_os;
  logger.eval.level = 1;  // arms the per-op working-set samples
  logger.eval.stream = &trace_os;
  dryrun::DryRunLeafEvaluator const yield{cm};
  sequant::ResultPtr got;
  try {
    got = detail::compute_cell<sequant::Trace::On>(node, 1, resolver, yield,
                                                   cache, bctx);
  } catch (...) {
    logger.eval.level = prev_level;
    logger.eval.stream = prev_stream;
    cache.set_external_store(nullptr);
    throw;
  }
  logger.eval.level = prev_level;
  logger.eval.stream = prev_stream;
  cache.set_external_store(nullptr);
  REQUIRE(got);
  // the read took nothing over: X is still the registry's
  CHECK_FALSE(resolver.operand_drained(x_hash));
  auto const whole = yield(x);
  auto const read =
      slice_at ? whole->slice_mode(*slice_at, 2, 4) : sequant::ResultPtr{};
  return {sample, whole->size_in_bytes(), read ? read->size_in_bytes() : 0,
          yield(y)->size_in_bytes(), got->size_in_bytes()};
}
}  // namespace

TEST_CASE("ordered: a read through a transform keeps what it reads",
          "[ordered][cell_registry][time-reversal]") {
  // A read through a non-trivial transform ({conj, swap} here: the adjoint
  // spelling C{a_2<i_1,i_2>;a_4} of the Hermitian leaf C{a_4;a_2<i_1,i_2>})
  // is a view of what the read serves. When the read is not the cell's last
  // it takes nothing over, and what it serves must still be in the op's
  // working set, as the TiledArray backend's view keeps it alive through the
  // op: the value loaded from disk (a cell not resident), or the slice of a
  // sliced read (which the dry run prices as an array of its own, as it does
  // the same read with no transform); a resident value is counted once.
  // Each case is priced exactly as the as-written spelling, whose read has
  // no transform. P = C' * G{a_4}, a_2<i_1,i_2> open.
  using sequant::Index;
  using sequant::eval::dryrun::EvalExprDryRun;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto ctx0 = sequant::get_default_context_snapshot();
  ctx0.set_first_dummy_index_ordinal(1000000);
  auto isr =
      sequant::mbpt::make_min_sr_spaces(sequant::mbpt::SpinConvention::None);
  sequant::mbpt::add_fermi_spin(*isr);
  ctx0.set(isr);
  ctx0.set(sequant::CanonicalizeOptions{
      .fold_kramers_eval_leaves =
          sequant::CanonicalizeOptions::FoldKramersEvalLeaves::Yes});
  auto ctx_resetter = sequant::set_scoped_default_context(std::move(ctx0));
  sequant::eval::dryrun::SizeRegime regime;
  regime.space_extent = {{L"i", 8}, {L"a", 6}};
  regime.csv_pno_moment.fill(3.0);  // a<ij> domains of 3
  auto const cm =
      std::make_shared<sequant::eval::dryrun::CostModel const>(regime);
  auto const tensor = [](std::wstring_view s, sequant::BraKetSymmetry bks) {
    auto const t = sequant::deserialize(
                       s, {.def_perm_symm = sequant::Symmetry::Nonsymm,
                           .def_braket_symm = sequant::BraKetSymmetry::Nonsymm,
                           .def_col_symm = sequant::ColumnSymmetry::Nonsymm})
                       ->as<sequant::Tensor>();
    return sequant::ex<sequant::Tensor>(
        t.label(), sequant::bra(t.bra()), sequant::ket(t.ket()),
        sequant::aux(t.aux()), sequant::Symmetry::Nonsymm, bks,
        sequant::ColumnSymmetry::Nonsymm,
        sequant::KramersSymmetry::TimeReversal);
  };
  Index const i1(L"i_1"), i2(L"i_2"), pns(L"a_2", {i1, i2});
  sequant::BinarizationOptions const fold{.kramers_fold_intermediates = true};
  for (auto const* c : {L"C{a_2<i_1,i_2>;a_4}", L"C{a_4;a_2<i_1,i_2>}"}) {
    bool const adjoint = std::wstring_view(c).starts_with(L"C{a_2");
    INFO((adjoint ? "the adjoint spelling" : "the as-written spelling"));
    auto const prod = sequant::ex<sequant::Product>(
        1,
        sequant::ExprPtrList{
            tensor(c, sequant::BraKetSymmetry::Conjugate),
            tensor(L"G{a_4;}", sequant::BraKetSymmetry::Nonsymm)},
        sequant::Product::Flatten::No);
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    auto const node =
        sequant::binarize<EvalExprDryRun>(prod, sequant::IndexSet{pns}, fold);
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    REQUIRE_FALSE(node.leaf());
    bool const x_left =
        node.left()->is_tensor() && node.left()->as_tensor().label() == L"C";
    auto const& x = x_left ? node.left() : node.right();
    REQUIRE(x->canon_transform().conj == adjoint);
    REQUIRE(x->canon_transform().braket_swap == adjoint);
    std::optional<std::size_t> at;
    for (std::size_t p = 0; p < x->canon_indices().size(); ++p)
      if (x->canon_indices()[p] == i1) at = p;
    REQUIRE(at.has_value());
    for (bool const resident : {false, true}) {
      INFO("C resident: " << resident);
      {
        INFO("whole");
        auto const r =
            transformed_read(node, x_left, std::nullopt, i1, cm, resident);
        // |C| = 8 * 8 * 6 * 3 elements, |G| = 6, |P| = 8 * 8 * 3, 16 bytes
        CHECK(r.x == 18432);
        CHECK(r.y == 96);
        CHECK(r.p == 3072);
        // C once: loaded beside the op, or resident
        CHECK(r.sample == 18432 + 96 + 3072);
      }
      {
        INFO("sliced on i_1 to [2,4)");
        auto const r = transformed_read(node, x_left, at, i1, cm, resident);
        CHECK(r.x_read == 4608);  // 2 * 8 * 6 * 3 elements
        CHECK(r.p == 768);        // 2 * 8 * 3
        // the slice read beside the op, and the whole C if it is resident
        CHECK(r.sample == (resident ? 18432 : 0) + 4608 + 96 + 768);
      }
    }
  }
}

TEST_CASE("ordered: a last read through a transform is priced as one with none",
          "[ordered][cell_registry][time-reversal]") {
  // E3 of review round 8: a last read (it takes its value over), whole or
  // sliced, and a read of a leaf that is no table value (fetched for this
  // read alone), through {conj, swap} -- the adjoint spelling
  // C{a_2<i_1,i_2>;a_4} of the Hermitian leaf -- and with no transform (C as
  // written). The value taken over is kept alive through the op; what is
  // read of it, the value or its slice (a lazy block of it), owns nothing
  // beside it, on both spellings. P = C' * G{a_4}, a_2<i_1,i_2> open.
  using sequant::Index;
  using sequant::eval::dryrun::EvalExprDryRun;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto ctx0 = sequant::get_default_context_snapshot();
  ctx0.set_first_dummy_index_ordinal(1000000);
  auto isr =
      sequant::mbpt::make_min_sr_spaces(sequant::mbpt::SpinConvention::None);
  sequant::mbpt::add_fermi_spin(*isr);
  ctx0.set(isr);
  ctx0.set(sequant::CanonicalizeOptions{
      .fold_kramers_eval_leaves =
          sequant::CanonicalizeOptions::FoldKramersEvalLeaves::Yes});
  auto ctx_resetter = sequant::set_scoped_default_context(std::move(ctx0));
  sequant::eval::dryrun::SizeRegime regime;
  regime.space_extent = {{L"i", 8}, {L"a", 6}};
  regime.csv_pno_moment.fill(3.0);  // a<ij> domains of 3
  auto const cm =
      std::make_shared<sequant::eval::dryrun::CostModel const>(regime);
  auto const tensor = [](std::wstring_view s, sequant::BraKetSymmetry bks) {
    auto const t = sequant::deserialize(
                       s, {.def_perm_symm = sequant::Symmetry::Nonsymm,
                           .def_braket_symm = sequant::BraKetSymmetry::Nonsymm,
                           .def_col_symm = sequant::ColumnSymmetry::Nonsymm})
                       ->as<sequant::Tensor>();
    return sequant::ex<sequant::Tensor>(
        t.label(), sequant::bra(t.bra()), sequant::ket(t.ket()),
        sequant::aux(t.aux()), sequant::Symmetry::Nonsymm, bks,
        sequant::ColumnSymmetry::Nonsymm,
        sequant::KramersSymmetry::TimeReversal);
  };
  Index const i1(L"i_1"), i2(L"i_2"), pns(L"a_2", {i1, i2});
  sequant::BinarizationOptions const fold{.kramers_fold_intermediates = true};
  for (auto const* c : {L"C{a_2<i_1,i_2>;a_4}", L"C{a_4;a_2<i_1,i_2>}"}) {
    bool const adjoint = std::wstring_view(c).starts_with(L"C{a_2");
    INFO((adjoint ? "the adjoint spelling" : "the as-written spelling"));
    auto const prod = sequant::ex<sequant::Product>(
        1,
        sequant::ExprPtrList{
            tensor(c, sequant::BraKetSymmetry::Conjugate),
            tensor(L"G{a_4;}", sequant::BraKetSymmetry::Nonsymm)},
        sequant::Product::Flatten::No);
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    auto const node =
        sequant::binarize<EvalExprDryRun>(prod, sequant::IndexSet{pns}, fold);
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    REQUIRE_FALSE(node.leaf());
    bool const x_left =
        node.left()->is_tensor() && node.left()->as_tensor().label() == L"C";
    auto const& x = x_left ? node.left() : node.right();
    REQUIRE(x->canon_transform().conj == adjoint);
    std::optional<std::size_t> at;
    for (std::size_t p = 0; p < x->canon_indices().size(); ++p)
      if (x->canon_indices()[p] == i1) at = p;
    REQUIRE(at.has_value());
    {
      INFO("the last read, whole");
      auto const r = drained_read(node, x_left, std::nullopt, i1, cm);
      // C (8 * 8 * 6 * 3 elements of 16 bytes) + G (6) + P (8 * 8 * 3)
      CHECK(r.sample == 18432 + 96 + 3072);
      CHECK(r.sample == r.expected);
    }
    {
      INFO("the last read, sliced on i_1 to [2,4)");
      auto const r = drained_read(node, x_left, at, i1, cm);
      // C, kept alive by its slice + G + P's block (2 * 8 * 3)
      CHECK(r.sample == 18432 + 96 + 768);
      CHECK(r.sample == r.expected);
    }
    {
      INFO("C no table value, whole");
      auto const r = drained_read(node, x_left, std::nullopt, i1, cm,
                                  /*x_in_table=*/false);
      CHECK(r.sample == 18432 + 96 + 3072);
      CHECK(r.sample == r.expected);
    }
  }
}

TEST_CASE(
    "forest: a sliced read of a value nobody holds is priced alike through a "
    "transform",
    "[eval][cache][time-reversal]") {
  // E3 of review round 8, the forest path (hold_read, its first branch): a
  // leaf no cache holds, read sliced to the block [2,4) of i_1 (an exact
  // axis), through {conj, swap} or with no transform: the leaf is kept alive
  // by what is read of it, which owns nothing beside it, on both spellings.
  // P = C' * G{a_4}.
  using sequant::Index;
  using sequant::eval::dryrun::EvalExprDryRun;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto ctx0 = sequant::get_default_context_snapshot();
  ctx0.set_first_dummy_index_ordinal(1000000);
  auto isr =
      sequant::mbpt::make_min_sr_spaces(sequant::mbpt::SpinConvention::None);
  sequant::mbpt::add_fermi_spin(*isr);
  ctx0.set(isr);
  ctx0.set(sequant::CanonicalizeOptions{
      .fold_kramers_eval_leaves =
          sequant::CanonicalizeOptions::FoldKramersEvalLeaves::Yes});
  auto ctx_resetter = sequant::set_scoped_default_context(std::move(ctx0));
  sequant::eval::dryrun::SizeRegime regime;
  regime.space_extent = {{L"i", 8}, {L"a", 6}};
  regime.csv_pno_moment.fill(3.0);
  auto const cm =
      std::make_shared<sequant::eval::dryrun::CostModel const>(regime);
  auto const tensor = [](std::wstring_view s, sequant::BraKetSymmetry bks) {
    auto const t = sequant::deserialize(
                       s, {.def_perm_symm = sequant::Symmetry::Nonsymm,
                           .def_braket_symm = sequant::BraKetSymmetry::Nonsymm,
                           .def_col_symm = sequant::ColumnSymmetry::Nonsymm})
                       ->as<sequant::Tensor>();
    return sequant::ex<sequant::Tensor>(
        t.label(), sequant::bra(t.bra()), sequant::ket(t.ket()),
        sequant::aux(t.aux()), sequant::Symmetry::Nonsymm, bks,
        sequant::ColumnSymmetry::Nonsymm,
        sequant::KramersSymmetry::TimeReversal);
  };
  Index const i1(L"i_1"), i2(L"i_2"), pns(L"a_2", {i1, i2});
  sequant::BinarizationOptions const fold{.kramers_fold_intermediates = true};
  sequant::eval::dryrun::DryRunLeafEvaluator const yield{cm};
  for (auto const* c : {L"C{a_2<i_1,i_2>;a_4}", L"C{a_4;a_2<i_1,i_2>}"}) {
    bool const adjoint = std::wstring_view(c).starts_with(L"C{a_2");
    INFO((adjoint ? "the adjoint spelling" : "the as-written spelling"));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    auto const p = sequant::binarize<EvalExprDryRun>(
        sequant::ex<sequant::Product>(
            1,
            sequant::ExprPtrList{
                tensor(c, sequant::BraKetSymmetry::Conjugate),
                tensor(L"G{a_4;}", sequant::BraKetSymmetry::Nonsymm)},
            sequant::Product::Flatten::No),
        sequant::IndexSet{pns}, fold);
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    REQUIRE_FALSE(p.leaf());
    bool const x_left =
        p.left()->is_tensor() && p.left()->as_tensor().label() == L"C";
    REQUIRE((x_left ? p.left() : p.right())->canon_transform().conj == adjoint);
    auto cache =
        sequant::CacheManager<sequant::eval::dryrun::EvalNodeDryRun>::empty();
    auto aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);
    cache.set_array_ops(&aops);
    sequant::eval::BatchContext bctx;
    bctx.push_back({i1,
                    sequant::eval::DagScopeLevel{
                        1, std::wstring(i1.space().base_key()), 0, 0, 0},
                    {2, 4},
                    i1});
    cache.set_batch_context(bctx);
    sequant::eval::PeakMonitor mon;
    std::optional<std::size_t> sample;
    mon.on_sample = [&](std::size_t total, std::size_t h,
                        std::vector<sequant::eval::PeakLiveEntry> const&) {
      if (h == p->hash_value() && !sample) sample = total;
    };
    cache.set_peak_monitor(&mon);
    auto& logger = sequant::Logger::instance();
    auto const prev_level = logger.eval.level;
    auto* const prev_stream = logger.eval.stream;
    std::ostringstream trace_os;
    logger.eval.level = 1;
    logger.eval.stream = &trace_os;
    try {
      (void)sequant::evaluate<sequant::Trace::On>(p, p->annot(), yield, cache);
    } catch (...) {
      logger.eval.level = prev_level;
      logger.eval.stream = prev_stream;
      throw;
    }
    logger.eval.level = prev_level;
    logger.eval.stream = prev_stream;
    REQUIRE(sample.has_value());
    // C (8 * 8 * 6 * 3 elements of 16 bytes), kept alive by its slice + G (6)
    // + P's block (2 * 8 * 3)
    CHECK(*sample == 18432 + 96 + 768);
  }
}

namespace {
/// (A * B)^+ * C with the adjoint an EvalOp::Adjoint node over the product
/// A * B, a computed transient (binarize mints no Adjoint node: an adjoint
/// leaf carries its state on its leaf transform), built by hand: A{i_1;a_1},
/// B{a_1;a_2}, C{a_2;i_3}; the node A * B under the adjoint read through
/// @p ab_read (its canon transform; the value of A * B is one hash either
/// way)
struct AdjointOverProduct {
  sequant::eval::dryrun::EvalNodeDryRun root, ab;
};
AdjointOverProduct adjoint_over_product(
    sequant::CanonTransform const& ab_read = {}) {
  using namespace sequant;
  using eval::dryrun::EvalExprDryRun;
  using eval::dryrun::EvalNodeDryRun;
  auto const mk = [](std::wstring const& label, Index const& b,
                     Index const& k) {
    return ex<Tensor>(label, bra(container::svector<Index>{b}),
                      ket(container::svector<Index>{k}), Symmetry::Nonsymm,
                      BraKetSymmetry::Nonsymm, ColumnSymmetry::Nonsymm);
  };
  Index const i1(L"i_1"), i3(L"i_3"), a1(L"a_1"), a2(L"a_2");
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  auto ab = binarize<EvalExprDryRun>(
      ex<Product>(1, ExprPtrList{mk(L"A", i1, a1), mk(L"B", a1, a2)},
                  Product::Flatten::No));
  auto c = binarize<EvalExprDryRun>(mk(L"C", a2, i3));
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  EvalNodeDryRun const sentinel{EvalExprDryRun{Constant{1}}};
  REQUIRE_FALSE(ab.leaf());
  REQUIRE(c.leaf());
  if (!ab_read.trivial())
    ab = EvalNodeDryRun{
        EvalExprDryRun{EvalOp::Product, ResultType::Tensor, ab->expr(),
                       ab->canon_indices(), ab_read, ab->hash_value(), nullptr},
        ab.left(), ab.right()};
  auto const ab_ixs = ab->canon_indices();
  EvalNodeDryRun adj{
      EvalExprDryRun{EvalOp::Adjoint, ResultType::Tensor, ab->expr(), ab_ixs,
                     CanonTransform{}, ab->hash_value() ^ 0x5bd1e995u, nullptr},
      ab, sentinel};
  EvalExpr::index_vector const p_ixs{i1, i3};
  EvalNodeDryRun root{
      EvalExprDryRun{EvalOp::Product, ResultType::Tensor,
                     ex<Tensor>(L"I", bra(container::svector<Index>{i1}),
                                ket(container::svector<Index>{i3})),
                     p_ixs, CanonTransform{}, adj->hash_value() ^ 0x27d4eb2du,
                     nullptr},
      adj, c};
  return {std::move(root), std::move(ab)};
}
}  // namespace

TEST_CASE("an adjoint of a computed transient keeps it through its consumer",
          "[eval][ordered][cache]") {
  // E2 of review round 8: an EvalOp::Adjoint node over a computed transient
  // (A * B) is a view of it (Result::apply_transform), which the TiledArray
  // backend keeps alive through the op that consumes the view. The working
  // set of that op, P = (A * B)^+ * C, counts A * B: on the forest path and on
  // the ordered one (P a cell computed by compute_cell, every operand a
  // transient of its production tree). Extents i 8, a 5, 16-byte elements:
  // A * B (i_1, a_2) 640 B, C 640 B, P (i_1, i_3) 1024 B.
  using namespace sequant::eval;
  auto ctx0 = sequant::get_default_context_snapshot();
  ctx0.set_first_dummy_index_ordinal(1000000);
  auto ctx_resetter = sequant::set_scoped_default_context(std::move(ctx0));
  dryrun::SizeRegime regime;
  regime.space_extent = {{L"i", 8}, {L"a", 5}};
  auto const cm = std::make_shared<dryrun::CostModel const>(regime);
  dryrun::DryRunLeafEvaluator const yield{cm};
  auto const aop = adjoint_over_product();
  auto const& root = aop.root;
  auto const& ab = aop.ab;
  REQUIRE(root.left()->op_type() == sequant::EvalOp::Adjoint);
  std::size_t const ab_bytes =
      dryrun::make_dryrun_result(
          sequant::container::svector<sequant::Index>(
              ab->canon_indices().begin(), ab->canon_indices().end()),
          cm)
          ->size_in_bytes();
  REQUIRE(ab_bytes == 640);
  auto const sampled = [&](auto&& run) {
    auto cache = sequant::CacheManager<dryrun::EvalNodeDryRun>::empty();
    auto aops = dryrun::make_dryrun_array_ops(cm);
    cache.set_array_ops(&aops);
    PeakMonitor mon;
    std::optional<std::size_t> sample;
    mon.on_sample = [&](std::size_t total, std::size_t h,
                        std::vector<PeakLiveEntry> const&) {
      if (h == root->hash_value() && !sample) sample = total;
    };
    cache.set_peak_monitor(&mon);
    auto& logger = sequant::Logger::instance();
    auto const prev_level = logger.eval.level;
    auto* const prev_stream = logger.eval.stream;
    std::ostringstream trace_os;
    logger.eval.level = 1;
    logger.eval.stream = &trace_os;
    try {
      run(cache);
    } catch (...) {
      logger.eval.level = prev_level;
      logger.eval.stream = prev_stream;
      throw;
    }
    logger.eval.level = prev_level;
    logger.eval.stream = prev_stream;
    REQUIRE(sample.has_value());
    return *sample;
  };
  SECTION("forest") {
    // evaluate without a layout: the layout overload traces the term through
    // to_expr, which spells no Adjoint node (none is minted)
    auto const s = sampled([&](auto& cache) {
      (void)sequant::evaluate<sequant::Trace::On>(root, yield, cache);
    });
    // A * B + C + P
    CHECK(s == 640 + 640 + 1024);
  }
  SECTION("ordered") {
    auto const s = sampled([&](auto& cache) {
      CellTable table;
      TableCell build;
      build.value_id = 0;
      build.production.kind = ProductionKind::Build;
      table.cells.push_back(build);
      CellRegistry registry(table);
      CellReadResolver resolver(
          registry, [](std::size_t) -> std::optional<std::size_t> {
            return std::nullopt;  // every operand a transient
          });
      sequant::container::vector<char> const last_reads{};
      resolver.set_last_reads(&last_reads);
      BatchContext bctx;
      cache.set_batch_context(bctx);
      auto const got = detail::compute_cell<sequant::Trace::On>(
          root, 0, resolver, yield, cache, bctx);
      REQUIRE(got);
    });
    CHECK(s == 640 + 640 + 1024);
  }
}

TEST_CASE("an adjoint of a value read through a holder keeps the value",
          "[eval][ordered][cache]") {
  // F1 of review round 9: the operand of an EvalOp::Adjoint node is itself
  // a holder -- a read through a non-trivial transform, which keeps what it
  // read; a sliced last read, which keeps the value it took over; or a read
  // of a stored value that is itself a holder (a view kept with its source).
  // The adjoint is a view of that operand, and through the op that consumes
  // it what the operand holds -- the value of A * B -- must stay counted, not
  // the operand's own 0 bytes. P = (A * B)^+ * C computed for its cell by
  // compute_cell, A * B a value of the table (cell 0) read by P's cell
  // (cell 1). Extents i 8, a 5, 16-byte elements: A * B (i_1, a_2) 640 B, C
  // 640 B, P (i_1, i_3) 1024 B, P's block [2,4) of i_1 256 B.
  using namespace sequant::eval;
  auto ctx0 = sequant::get_default_context_snapshot();
  ctx0.set_first_dummy_index_ordinal(1000000);
  auto ctx_resetter = sequant::set_scoped_default_context(std::move(ctx0));
  dryrun::SizeRegime regime;
  regime.space_extent = {{L"i", 8}, {L"a", 5}};
  auto const cm = std::make_shared<dryrun::CostModel const>(regime);
  dryrun::DryRunLeafEvaluator const yield{cm};
  sequant::Index const i1(L"i_1");
  // the working-set sample of P's op: A * B read (through @p read) by the
  // non-last or last Read of P's cell, sliced to [2,4) of i_1 if @p sliced,
  // the cell holding @p stored (the value, or a holder of it)
  auto const sample = [&](sequant::CanonTransform const& read, bool last,
                          bool sliced, bool stored_is_holder) {
    auto const aop = adjoint_over_product(read);
    auto const& root = aop.root;
    auto const& ab = aop.ab;
    auto const ab_annot = ab->annot();
    sequant::ResultPtr const value = dryrun::make_dryrun_result(
        sequant::container::svector<sequant::Index>(ab->canon_indices().begin(),
                                                    ab->canon_indices().end()),
        cm);
    REQUIRE(value->size_in_bytes() == 640);
    sequant::ResultPtr stored = value;
    if (stored_is_holder) {
      // a view of the value, keeping it (as a cell does that stores a view)
      std::array<std::any, 2> const ann{std::any{ab_annot}, std::any{ab_annot}};
      stored = sequant::holding_source_of(
          value->apply_transform(
              sequant::CanonTransform{.conj = true, .braket_swap = true}, ann),
          value);
      REQUIRE(stored->size_in_bytes() == 0);
      REQUIRE(stored->held_value() == value);
    }
    CellTable table;
    std::optional<std::size_t> p_at, ab_at;
    for (std::size_t p = 0; p < root->canon_indices().size(); ++p)
      if (root->canon_indices()[p] == i1) p_at = p;
    for (std::size_t p = 0; p < ab->canon_indices().size(); ++p)
      if (ab->canon_indices()[p] == i1) ab_at = p;
    REQUIRE(p_at.has_value());
    REQUIRE(ab_at.has_value());
    {
      TableCell abc;
      abc.value_id = 0;
      abc.production.kind = ProductionKind::Build;
      table.cells.push_back(abc);
      TableCell pc;
      pc.value_id = 1;
      pc.production.kind = ProductionKind::Build;
      if (sliced) {
        pc.scope.path = {{LoopKey{1, 0}, 0}};
        pc.sliced = {{*p_at, LoopKey{1, 0}}};
      }
      table.cells.push_back(pc);
      Read r{1, 0, 0, {}, {}};
      if (sliced) r.slice = {{*ab_at, LoopKey{1, 0}}};
      table.reads.push_back(r);
    }
    CellRegistry registry(table);
    registry.set(0, stored);
    std::size_t const ab_hash = ab->hash_value();
    CellReadResolver resolver(
        registry, [ab_hash](std::size_t h) -> std::optional<std::size_t> {
          if (h == ab_hash) return std::size_t{0};
          return std::nullopt;
        });
    sequant::container::vector<char> const last_reads{last ? char{1} : char{0}};
    resolver.set_last_reads(&last_reads);
    auto cache = sequant::CacheManager<dryrun::EvalNodeDryRun>::empty();
    auto aops = dryrun::make_dryrun_array_ops(cm);
    cache.set_array_ops(&aops);
    BatchContext bctx;
    if (sliced)
      bctx.push_back(
          {i1,
           DagScopeLevel{1, std::wstring(i1.space().base_key()), 0, 0, 0},
           {2, 4},
           std::nullopt});
    cache.set_batch_context(bctx);
    PeakMonitor mon;
    std::optional<std::size_t> s;
    mon.on_sample = [&](std::size_t total, std::size_t h,
                        std::vector<PeakLiveEntry> const&) {
      if (h == root->hash_value() && !s) s = total;
    };
    cache.set_peak_monitor(&mon);
    auto& logger = sequant::Logger::instance();
    auto const prev_level = logger.eval.level;
    auto* const prev_stream = logger.eval.stream;
    std::ostringstream trace_os;
    logger.eval.level = 1;
    logger.eval.stream = &trace_os;
    sequant::ResultPtr got;
    try {
      got = detail::compute_cell<sequant::Trace::On>(root, 1, resolver, yield,
                                                     cache, bctx);
    } catch (...) {
      logger.eval.level = prev_level;
      logger.eval.stream = prev_stream;
      throw;
    }
    logger.eval.level = prev_level;
    logger.eval.stream = prev_stream;
    REQUIRE(got);
    REQUIRE(s.has_value());
    return *s;
  };
  sequant::CanonTransform const adjoint_read{.conj = true, .braket_swap = true};
  SECTION("a non-last read through {conj, swap}") {
    // A * B (the registry's, kept by the read) + C + P
    CHECK(sample(adjoint_read, false, false, false) == 640 + 640 + 1024);
  }
  SECTION("a sliced last read") {
    // A * B, taken over and kept by its slice + C + P's block
    CHECK(sample({}, true, true, false) == 640 + 640 + 256);
  }
  SECTION("a non-last read of a stored holder, through {conj, swap}") {
    // A * B, which the stored view keeps + C + P
    CHECK(sample(adjoint_read, false, false, true) == 640 + 640 + 1024);
  }
}
TEST_CASE("forest: a sliced read through a transform keeps its slice",
          "[eval][cache][time-reversal]") {
  // The forest path (evaluate_impl) reads a cached value through its
  // transform and then slices it to the enclosing batch block (slice_to_use
  // after apply_phase) when the value was found up the scope chain. The dry
  // run prices the slice of a value as an array of its own; read through a
  // non-trivial transform the slice is that of a view, and it must be priced
  // as the same slice read with no transform is. P = C' * G, C' the adjoint
  // spelling C{a_2<i_1,i_2>;a_4} of the Hermitian leaf C (or C as written),
  // evaluated on a scratch cache in the batch block [2,4) of i_1 (an exact
  // axis), the leaf held persistent by the scratch's parent cache (so it is
  // read one scope up and sliced). P's sample: C resident (the parent's
  // entry) + its slice + G + P's block.
  using sequant::Index;
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto ctx0 = sequant::get_default_context_snapshot();
  ctx0.set_first_dummy_index_ordinal(1000000);
  auto isr =
      sequant::mbpt::make_min_sr_spaces(sequant::mbpt::SpinConvention::None);
  sequant::mbpt::add_fermi_spin(*isr);
  ctx0.set(isr);
  ctx0.set(sequant::CanonicalizeOptions{
      .fold_kramers_eval_leaves =
          sequant::CanonicalizeOptions::FoldKramersEvalLeaves::Yes});
  auto ctx_resetter = sequant::set_scoped_default_context(std::move(ctx0));
  sequant::eval::dryrun::SizeRegime regime;
  regime.space_extent = {{L"i", 8}, {L"a", 6}};
  regime.csv_pno_moment.fill(3.0);
  auto const cm =
      std::make_shared<sequant::eval::dryrun::CostModel const>(regime);
  auto const tensor = [](std::wstring_view s, sequant::BraKetSymmetry bks) {
    auto const t = sequant::deserialize(
                       s, {.def_perm_symm = sequant::Symmetry::Nonsymm,
                           .def_braket_symm = sequant::BraKetSymmetry::Nonsymm,
                           .def_col_symm = sequant::ColumnSymmetry::Nonsymm})
                       ->as<sequant::Tensor>();
    return sequant::ex<sequant::Tensor>(
        t.label(), sequant::bra(t.bra()), sequant::ket(t.ket()),
        sequant::aux(t.aux()), sequant::Symmetry::Nonsymm, bks,
        sequant::ColumnSymmetry::Nonsymm,
        sequant::KramersSymmetry::TimeReversal);
  };
  Index const i1(L"i_1"), i2(L"i_2"), pns(L"a_2", {i1, i2});
  sequant::BinarizationOptions const fold{.kramers_fold_intermediates = true};
  sequant::eval::dryrun::DryRunLeafEvaluator const yield{cm};
  for (auto const* c : {L"C{a_2<i_1,i_2>;a_4}", L"C{a_4;a_2<i_1,i_2>}"}) {
    bool const adjoint = std::wstring_view(c).starts_with(L"C{a_2");
    INFO((adjoint ? "the adjoint spelling" : "the as-written spelling"));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    auto const p = sequant::binarize<EvalExprDryRun>(
        sequant::ex<sequant::Product>(
            1,
            sequant::ExprPtrList{
                tensor(c, sequant::BraKetSymmetry::Conjugate),
                tensor(L"G{a_4;}", sequant::BraKetSymmetry::Nonsymm)},
            sequant::Product::Flatten::No),
        sequant::IndexSet{pns}, fold);
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    REQUIRE_FALSE(p.leaf());
    bool const x_left =
        p.left()->is_tensor() && p.left()->as_tensor().label() == L"C";
    auto const& x = x_left ? p.left() : p.right();
    REQUIRE(x->canon_transform().conj == adjoint);
    // the parent: C, persistent
    using hasher_t = sequant::TreeNodeHasher<EvalNodeDryRun>;
    using comp_t = sequant::TreeNodeEqualityComparator<EvalNodeDryRun>;
    std::unordered_map<EvalNodeDryRun, std::size_t, hasher_t, comp_t> reg;
    reg.emplace(x, std::numeric_limits<std::size_t>::max());
    sequant::CacheManager<EvalNodeDryRun> outer(
        std::move(reg), [](EvalNodeDryRun const&) { return true; });
    sequant::ResultPtr const value = yield(x);
    (void)outer.store_and_access(x, value);
    REQUIRE(outer.current_residency() == 18432);
    // the scratch, one batch loop in
    auto scratch = sequant::CacheManager<EvalNodeDryRun>::empty();
    scratch.set_parent(&outer);
    auto aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);
    scratch.set_array_ops(&aops);
    sequant::eval::BatchContext bctx;
    bctx.push_back({i1,
                    sequant::eval::DagScopeLevel{
                        1, std::wstring(i1.space().base_key()), 0, 0, 0},
                    {2, 4},
                    i1});
    scratch.set_batch_context(bctx);
    sequant::eval::PeakMonitor mon;
    std::optional<std::size_t> sample;
    mon.on_sample = [&](std::size_t total, std::size_t h,
                        std::vector<sequant::eval::PeakLiveEntry> const&) {
      if (h == p->hash_value() && !sample) sample = total;
    };
    scratch.set_peak_monitor(&mon);
    auto& logger = sequant::Logger::instance();
    auto const prev_level = logger.eval.level;
    auto* const prev_stream = logger.eval.stream;
    std::ostringstream trace_os;
    logger.eval.level = 1;
    logger.eval.stream = &trace_os;
    sequant::ResultPtr got;
    try {
      got =
          sequant::evaluate<sequant::Trace::On>(p, p->annot(), yield, scratch);
    } catch (...) {
      logger.eval.level = prev_level;
      logger.eval.stream = prev_stream;
      throw;
    }
    logger.eval.level = prev_level;
    logger.eval.stream = prev_stream;
    REQUIRE(got);
    REQUIRE(sample.has_value());
    // C (the parent's, 8 * 8 * 6 * 3 elements of 16 bytes) + its slice [2,4)
    // of i_1 (2 * 8 * 6 * 3) + G (6) + P's block (2 * 8 * 3)
    CHECK(*sample == 18432 + 4608 + 96 + 768);
    // the entry is still the parent's: nothing of the read stays
    CHECK(outer.alive(x));
  }
}

TEST_CASE(
    "forest: a last cached read keeps its whole source in the working set",
    "[eval][cache][time-reversal]") {
  // The forest path (evaluate_impl) as the ordered one: a cache entry read at
  // its last access is released, and what is served from it -- here the
  // time-reversal view of the stored value -- keeps it alive through the op
  // that consumes it. The leaf X = g{i_1;i↑_2;Κ_1} is one value with its image
  // X' = g{i_3;i↓_4;Κ_1}: cached for its two uses, released at the second.
  // (1) Two roots, X * h then X' * k: the second product's sample must hold
  // |X|. (2) One root X * X': the image's source is the other operand, counted
  // once.
  using sequant::Index;
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto ctx0 = sequant::get_default_context_snapshot();
  ctx0.set_first_dummy_index_ordinal(1000000);
  auto isr =
      sequant::mbpt::make_min_sr_spaces(sequant::mbpt::SpinConvention::None);
  sequant::mbpt::add_fermi_spin(*isr);
  sequant::mbpt::add_df_spaces(isr);
  ctx0.set(isr);
  ctx0.set(sequant::CanonicalizeOptions{
      .fold_kramers_eval_leaves =
          sequant::CanonicalizeOptions::FoldKramersEvalLeaves::Yes});
  auto ctx_resetter = sequant::set_scoped_default_context(std::move(ctx0));
  sequant::eval::dryrun::SizeRegime regime;
  regime.space_extent = {{L"i↑", 4}, {L"i↓", 4}, {L"i", 8}, {L"a↑", 3},
                         {L"a↓", 3}, {L"a", 6},  {L"Κ", 5}};
  auto const cm =
      std::make_shared<sequant::eval::dryrun::CostModel const>(regime);
  sequant::BinarizationOptions const fold{.kramers_fold_intermediates = true};
  auto const tree = [&](std::wstring_view l, std::wstring_view r,
                        sequant::IndexSet const& open) {
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    return sequant::binarize<EvalExprDryRun>(
        sequant::ex<sequant::Product>(
            1, sequant::ExprPtrList{trs_tensor(l), trs_tensor(r)},
            sequant::Product::Flatten::No),
        open, fold);
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  };
  sequant::eval::dryrun::DryRunLeafEvaluator const yield{cm};
  auto const bytes_of = [&](EvalNodeDryRun const& n) {
    auto const& ix = n->canon_indices();
    return sequant::eval::dryrun::make_dryrun_result(
               sequant::container::svector<Index>(ix.begin(), ix.end()), cm)
        ->size_in_bytes();
  };
  // the forest evaluated root by root through one cache: the working-set
  // sample of the op of interest (its first: the product's own, before the
  // root is laid out), and the op's transient copy
  auto const run = [&](std::vector<EvalNodeDryRun> const& forest,
                       std::size_t op) {
    auto cache = sequant::cache_manager(forest);
    auto aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);
    cache.set_array_ops(&aops);
    sequant::eval::PeakMonitor mon;
    std::optional<std::size_t> sample;
    mon.on_sample = [&](std::size_t total, std::size_t h,
                        std::vector<sequant::eval::PeakLiveEntry> const&) {
      if (h == op && !sample) sample = total;
    };
    cache.set_peak_monitor(&mon);
    auto& logger = sequant::Logger::instance();
    auto const prev_level = logger.eval.level;
    auto* const prev_stream = logger.eval.stream;
    std::ostringstream trace_os;
    logger.eval.level = 1;
    logger.eval.stream = &trace_os;
    std::size_t transient = 0;
    try {
      for (auto const& root : forest) {
        (void)sequant::evaluate<sequant::Trace::On>(root, root->annot(), yield,
                                                    cache);
        if (root->hash_value() == op)
          transient = sequant::eval::detail::last_op_transient_bytes();
      }
    } catch (...) {
      logger.eval.level = prev_level;
      logger.eval.stream = prev_stream;
      throw;
    }
    logger.eval.level = prev_level;
    logger.eval.stream = prev_stream;
    REQUIRE(sample.has_value());
    return std::pair{*sample, transient};
  };
  Index const i1(L"i_1"), iu2(L"i↑_2"), i3(L"i_3"), id4(L"i↓_4");

  SECTION("the image read last in another op") {
    auto const p1 =
        tree(L"g{i_1;i↑_2;Κ_1}", L"h{;;Κ_1}", sequant::IndexSet{i1, iu2});
    auto const p2 =
        tree(L"g{i_3;i↓_4;Κ_1}", L"k{;;Κ_1}", sequant::IndexSet{i3, id4});
    REQUIRE_FALSE(p2.leaf());
    bool const x_left = p2.left()->canon_transform().time_reversed.has_value();
    auto const& xp = x_left ? p2.left() : p2.right();
    auto const& k = x_left ? p2.right() : p2.left();
    REQUIRE(xp->canon_transform().time_reversed.has_value());
    auto const& x =
        p1.left()->hash_value() == xp->hash_value() ? p1.left() : p1.right();
    REQUIRE(x->hash_value() == xp->hash_value());
    auto const [sample, transient] = run({p1, p2}, p2->hash_value());
    CHECK(sample == bytes_of(x) + bytes_of(k) + bytes_of(p2) + transient);
  }
  SECTION("a held value is counted once in a working set") {
    // log::working_set_given counts the value a buffer keeps alive
    // (Result::held_value) once: not again when it is one of the op's
    // buffers itself (a product of a value with its own image), nor when two
    // buffers hold it. (Whether such an operand reaches the op as the value
    // itself or as the dry run's relabeling of it -- priced as an array of
    // its own, as every relabeling is -- is the executor's business.)
    auto const p = tree(L"g{i_1;i↑_2;Κ_1}", L"g{i_3;i↓_4;Κ_1}",
                        sequant::IndexSet{i1, iu2, i3, id4});
    REQUIRE_FALSE(p.leaf());
    bool const x_left = !p.left()->canon_transform().time_reversed.has_value();
    auto const& xn = x_left ? p.left() : p.right();
    auto const& xpn = x_left ? p.right() : p.left();
    REQUIRE(xpn->canon_transform().time_reversed.has_value());
    sequant::ResultPtr const x = yield(xn);
    auto cache = sequant::CacheManager<EvalNodeDryRun>::empty();
    auto aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);
    cache.set_array_ops(&aops);
    sequant::ResultPtr const view =
        sequant::apply_canon_transform<sequant::Trace::Off>(xpn, x, cache);
    REQUIRE(view->size_in_bytes() == 0);
    sequant::ResultPtr const held = sequant::holding_source_of(view, x);
    REQUIRE(held->held_value() == x);
    sequant::ResultPtr const res = sequant::eval::dryrun::make_dryrun_result(
        sequant::container::svector<Index>(p->canon_indices().begin(),
                                           p->canon_indices().end()),
        cm);
    sequant::ResultPtr const other = yield(p.left());
    auto& logger = sequant::Logger::instance();
    auto const prev_level = logger.eval.level;
    auto* const prev_stream = logger.eval.stream;
    std::ostringstream trace_os;
    logger.eval.level = 1;  // working_set_given counts under the trace only
    logger.eval.stream = &trace_os;
    auto const ws = [&](sequant::ResultPtr const& a,
                        sequant::ResultPtr const& b,
                        sequant::ResultPtr const& c) {
      return sequant::log::working_set_given(cache, 0, a, b, c);
    };
    std::size_t const with_x = ws(x, held, res), alone = ws(res, held, {}),
                      twice = ws(held, held, res),
                      copy = ws(held, held->clone(), res);
    logger.eval.level = prev_level;
    logger.eval.stream = prev_stream;
    std::size_t const bx = x->size_in_bytes(), br = res->size_in_bytes();
    CHECK(with_x == bx + br);    // the value itself one of the buffers
    CHECK(alone == bx + br);     // held only: counted through the view
    CHECK(twice == bx + br);     // one buffer twice
    CHECK(copy == 2 * bx + br);  // a clone owns its array, and holds nothing
    (void)other;
  }
}
// ===========================================================================
// An Assemble step's destination is sized from ITS OWN CELL'S FORM (the
// table), never inferred from where the escaped axis happens to sit on the
// node: the descriptor is the value's own canonical index list, narrowed by
// exactly the (position, loop instance) pairs the Assemble cell declares in
// its `sliced` -- which, at the root scope, is none at all, so the
// destination is the value's FULL extent with lobound 0 on every mode. The
// deleted alternative walked the enclosing batch context and narrowed by
// whatever positions matched a loop's space and fusion slot, which is a
// different (inferred) answer whenever the two disagree.
//
// The fixture is the aux+occ water-20 residual: aux (Κ) is batchable-
// contracted and occ is batchable-external, so the schedule nests loops of
// both kinds and a value reduced on an inner loop is carried (scattered) on
// an outer one -- the two-level shape this rule is about.
// ===========================================================================
// Minutes-long under ASan/valgrind; see tests/unit/CMakeLists.txt.
#ifndef SEQUANT_SKIP_LONG_TESTS
TEST_CASE("ordered-assemble-dest-size", "[ordered][assemble-dest]") {
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;
  using Node = EvalNodeDryRun;

  auto ctx_resetter = sequant::tests::scoped_csv_ccsd_context();

  auto const body =
      orderedexec_witness_slurp(std::string(SEQUANT_UNIT_TESTS_SOURCE_DIR) +
                                "/data/csv_ccsd_doubles_residual_df.txt");
  REQUIRE(!body.empty());
  std::string line = body;
  if (auto nl = line.find('\n'); nl != std::string::npos)
    line = line.substr(0, nl);
  auto expr = sequant::deserialize<sequant::ExprPtr>(line);
  REQUIRE(static_cast<bool>(expr));
  REQUIRE(expr->is<sequant::Sum>());
  auto const& summands = expr->as<sequant::Sum>().summands();
  REQUIRE(!summands.empty());

  auto regime = orderedexec_witness_df_regime(kOrderedExecWater20_pVDZF12);
  auto cm = std::make_shared<sequant::eval::dryrun::CostModel const>(regime);

  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = [](sequant::Index const& ix) {
    return ix.basis().base_key() == L"Κ";
  };
  policy.is_batchable_external_index = [](sequant::Index const& ix) {
    auto const reg = sequant::get_default_context().index_basis_registry();
    return reg && ix.space() && reg->is_pure_occupied(ix.space());
  };
  policy.batch_spectator_indices = true;
  policy.batch_target_size = [](sequant::Index const& ix) -> std::size_t {
    return ix.basis().base_key() == L"Κ" ? 256 : 16;
  };
  policy.is_volatile_leaf = [](sequant::Tensor const& t) {
    return t.label() == L"t";
  };
  policy.accumulation_factor = 1.0;
  policy.persistent_only = false;
  policy.peak_threshold =
      orderedexec_structure_budget(1e11, kOrderedExecWater20_pVDZF12, 2);
  policy.infeasible_is_error = false;  // may be over budget

  auto axes_map = std::make_shared<std::unordered_map<
      sequant::Expr const*,
      sequant::container::vector<sequant::NodeBatchAnnotation>>>();
  sequant::OptimizeOptions opts;
  opts.objective_function = sequant::ObjectiveFunction::DenseTimeSpaceBatched;
  opts.idx_to_extent = regime.idx_to_extent();
  opts.inner_pow = regime.inner_pow_fn();
  opts.batch_policy = policy;
  opts.volatile_weight = 20.0;
  opts.roofline.machine_balance = 200.0;
  opts.roofline.fast_mem_elems = 1000000.0;
  opts.term_batch_axes = axes_map;

  std::vector<Node> forest;
  for (auto const& s : summands) {
    sequant::ExprPtr const term = orderedexec_witness_flatten_product(s);
    if (!term) continue;
    sequant::ExprPtr optimized;
    try {
      optimized = sequant::optimize(term, opts);
    } catch (std::exception const&) {
      continue;
    }
    if (!optimized) continue;
    sequant::BinarizationOptions bopts;
    if (auto it = axes_map->find(optimized.get()); it != axes_map->end())
      bopts.node_batch_axes = it->second;
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    forest.push_back(sequant::binarize<EvalExprDryRun>(optimized, {}, bopts));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  }
  REQUIRE(!forest.empty());

  auto const block_of = [](sequant::Index const& ix) -> std::size_t {
    return ix.basis().base_key() == L"Κ" ? 256 : 16;
  };
  auto const rich = sequant::eval::compute_dag_boulevard(forest, *cm, block_of);
  auto const legality = sequant::eval::analyze_legality(rich, forest, policy);
  auto const ordered = sequant::eval::build_ordered_schedule(
      rich, legality, policy, std::initializer_list<std::wstring>{});
  REQUIRE(sequant::eval::well_formed(ordered));

  using annot_t = std::remove_cvref_t<decltype(forest.front()->annot())>;
  annot_t const layout{};
  sequant::eval::dryrun::DryRunLeafEvaluator const yield{cm};
  std::function<std::size_t(sequant::Index const&)> const target =
      [](sequant::Index const& ix) -> std::size_t {
    return ix.basis().base_key() == L"Κ" ? 256 : 16;
  };
  std::function<bool(Node const&)> const is_volatile_node =
      [p = policy.is_volatile_leaf](Node const& n) -> bool {
    if (!n.leaf() || !n->is_tensor()) return false;
    return p && p(n->as_tensor());
  };

  auto& logger = sequant::Logger::instance();
  auto const prev_level = logger.eval.level;
  logger.eval.level = 0;
  auto aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);

  // ---- The table the executor will run on, derived exactly as it derives
  // it, so the structural claims below are about the very same cells.
  auto const vmap = sequant::eval::build_value_node_map(forest);
  auto const sma = sequant::eval::compute_sliced_mode_assignment(ordered, rich);
  sequant::eval::CellTableInputs in;
  in.ordered = &ordered;
  in.rich = &rich;
  in.sliced = &sma;
  in.sliced_modes_of = [&](std::size_t vid) {
    auto const it = vmap.find(sequant::eval::value_key_of(rich.cells[vid]));
    REQUIRE(it != vmap.end());
    return sequant::eval::detail::home_modes_in_cell_frame(rich, vid,
                                                           *it->second);
  };
  in.volatile_of = [&](std::size_t vid) {
    auto const it = vmap.find(sequant::eval::value_key_of(rich.cells[vid]));
    return it != vmap.end() &&
           sequant::subtree_any(*it->second, is_volatile_node);
  };
  in.operands_of = orderedexec_per_leg_operands(rich, vmap);
  auto const table = sequant::eval::build_cell_table(in);
  REQUIRE(sequant::eval::validate_cell_table(table, ordered.root).empty());

  // (1) The two-level shape is present: a Scatter Assemble at the ROOT scope
  // whose per-batch source is itself a partial (reduced on an inner loop, or
  // assembled one level in), and at least one Assemble living INSIDE a loop
  // (whose destination therefore IS narrowed, by its own declared `sliced`).
  std::size_t n_root_scatter = 0, n_nested_assemble = 0, n_two_level = 0;
  for (sequant::eval::CellId c = 0; c < table.cells.size(); ++c) {
    auto const& a = table.cells[c];
    if (a.production.kind != sequant::eval::ProductionKind::Assemble) continue;
    if (!a.scope.path.empty()) ++n_nested_assemble;
    if (a.production.assemble != sequant::eval::AssembleKind::Scatter) continue;
    if (!a.scope.path.empty()) continue;
    ++n_root_scatter;
    auto const& src = table.cells[a.production.source];
    if (!src.partial_over.empty() ||
        src.production.kind == sequant::eval::ProductionKind::Assemble)
      ++n_two_level;
  }
  REQUIRE(n_root_scatter > 0);
  REQUIRE(n_nested_assemble > 0);
  REQUIRE(n_two_level > 0);

  // (1b) The NARROWED case is present too, and the narrowing is a real one:
  // a Scatter Assemble whose own `sliced` is non-empty is a destination that
  // lives INSIDE an enclosing loop, so it covers only that loop's current
  // batch of the sliced position. Assert the executor's own two steps --
  // make_zeros on the value's full index list, then slice_mode(pos, range) --
  // land exactly on that batch: extent = the batch's width, lobound = its
  // start. (Reproduced here on the very descriptor and range the executor
  // uses; the destination object itself is internal to the run.)
  {
    std::size_t n_narrowed = 0;
    for (sequant::eval::CellId c = 0; c < table.cells.size(); ++c) {
      auto const& a = table.cells[c];
      if (a.production.kind != sequant::eval::ProductionKind::Assemble ||
          a.production.assemble != sequant::eval::AssembleKind::Scatter ||
          a.sliced.empty())
        continue;
      auto const nit =
          vmap.find(sequant::eval::value_key_of(rich.cells[a.value_id]));
      if (nit == vmap.end()) continue;
      auto const [pos, key] = a.sliced.front();
      // The enclosing loop instance the position is narrowed by, and its own
      // batch partition (the same one the executor iterates).
      std::optional<sequant::Index> axis;
      std::function<void(sequant::eval::ScopeBlock const&)> find =
          [&](sequant::eval::ScopeBlock const& b) {
            if (!axis && sequant::eval::detail::same_key(b.level.key(), key))
              axis = b.axis;
            for (auto const& st : b.steps)
              if (auto const* ch =
                      std::get_if<sequant::eval::ScopeBlock>(&st.value))
                find(*ch);
          };
      find(ordered.root);
      REQUIRE(axis.has_value());  // the table names a loop the schedule has
      auto const batches = aops.axis_batches(*axis, target(*axis));
      REQUIRE(batches.size() > 1);  // a genuine narrowing, not the whole axis
      auto const [lo, hi] = batches.front();
      auto const full = aops.make_zeros((*nit->second)->canon_indices());
      auto const narrowed = full->slice_mode(pos, lo, hi);
      auto const ov = sequant::eval::dryrun::detail::overrides_of(*narrowed);
      auto const lb = sequant::eval::dryrun::detail::lobounds_of(*narrowed);
      REQUIRE(ov.count(pos) == 1);
      CHECK(ov.at(pos) == hi - lo);
      REQUIRE(lb.count(pos) == 1);
      CHECK(lb.at(pos) == lo);
      ++n_narrowed;
    }
    INFO("Scatter Assembles with a declared narrowing: " << n_narrowed);
    REQUIRE(n_narrowed > 0);
  }

  // (2) The sizing rule's own precondition, stated on the table: every
  // position an Assemble cell declares sliced names a loop instance that is
  // OPEN at that cell's scope (so the executor can bind it to a batch range),
  // and a root-scope Assemble declares none -- its destination is the value's
  // full extent.
  for (sequant::eval::CellId c = 0; c < table.cells.size(); ++c) {
    auto const& a = table.cells[c];
    if (a.production.kind != sequant::eval::ProductionKind::Assemble) continue;
    for (auto const& [pos, key] : a.sliced) {
      bool on_path = false;
      for (auto const& [pk, lat] : a.scope.path)
        if (sequant::eval::detail::same_key(pk, key)) on_path = true;
      INFO("cell#" << c << " (value " << a.value_id << ") slices position "
                   << pos << " on a loop instance not open at its scope");
      CHECK(on_path);
    }
    if (a.scope.path.empty()) {
      INFO("root-scope Assemble cell#" << c << " (value " << a.value_id
                                       << ") declares a narrowed form");
      CHECK(a.sliced.empty());
    }
  }

  // (3) Every destination the run allocates is created at the value's OWN
  // full index list, with no extent override and no lobound -- the narrowing,
  // where the table declares one, is applied on top of that afterwards and is
  // never baked into what make_zeros is asked for.
  // Snapshotted AT CREATION: the destination object itself is then narrowed
  // (where the table declares a narrowing) and scattered into, and
  // write_into_slice records that coverage ON it, so its state after the run
  // says nothing about how it was SIZED.
  struct MadeZeros {
    sequant::container::vector<sequant::Index> descriptor;
    sequant::eval::dryrun::ExtentOverrides overrides, lobounds;
  };
  std::vector<MadeZeros> zeros;
  auto const make_zeros_inner = aops.make_zeros;
  aops.make_zeros =
      [&](sequant::container::vector<sequant::Index> const& d) -> ResultPtr {
    auto r = make_zeros_inner(d);
    zeros.push_back(MadeZeros{d,
                              sequant::eval::dryrun::detail::overrides_of(*r),
                              sequant::eval::dryrun::detail::lobounds_of(*r)});
    return r;
  };

  auto ordered_cache = sequant::cache_manager(forest);
  ordered_cache.set_array_ops(&aops);
  // Per-instance override; see [block-skip]'s note on the env latch.
  ordered_cache.set_strict_fill_once(true);
  REQUIRE_NOTHROW(sequant::eval::evaluate_ordered_schedule<sequant::Trace::Off>(
      forest, ordered, rich, layout, yield, ordered_cache, target, {},
      is_volatile_node));
  logger.eval.level = prev_level;

  REQUIRE(!zeros.empty());  // the run really did assemble by scattering
  for (auto const& z : zeros) {
    // The descriptor is some escaping value's own canonical index list.
    bool matches_a_value = false;
    for (auto const& a : table.cells) {
      if (a.production.kind != sequant::eval::ProductionKind::Assemble ||
          a.production.assemble != sequant::eval::AssembleKind::Scatter)
        continue;
      auto const it =
          vmap.find(sequant::eval::value_key_of(rich.cells[a.value_id]));
      if (it == vmap.end()) continue;
      auto const& ci = (*it->second)->canon_indices();
      if (sequant::container::vector<sequant::Index>(ci.begin(), ci.end()) ==
          z.descriptor)
        matches_a_value = true;
    }
    CHECK(matches_a_value);
    // Full extent, lobound 0: the destination is created whole, on the
    // value's own index list -- no extent override and no lobound anywhere.
    CHECK(z.overrides.empty());
    CHECK(z.lobounds.empty());
  }
}
#endif  // !defined(SEQUANT_SKIP_LONG_TESTS)

// ===========================================================================
// A loop-invariant escape is not re-formed on later batches.
//
// The case: a block whose escape is loop-invariant to the loop its Assemble
// cell sits in -- the table marks that cell `produce_if_absent`, so it is
// assembled on the first visit and REUSED afterwards; the steps that feed it
// are then dead on every later visit. What this pins is the fill-once
// property this reuse depends on, not the whole-block skip machinery that
// (on THIS fixture) happens to implement it: with strictness enabled on the
// cache handle (`set_strict_fill_once`, the per-manager knob -- NOT the
// `SEQUANT_UT_STRICT_FILL_ONCE` environment variable, which is read only
// once, on the first `eval::strict_fill_once()` call anywhere in the
// process, so a later setenv in this translation unit has no effect on it),
// `CellRegistry::set` throws if a non-persistent cell is filled a second
// time while its prior fill is still live (see cell_registry.hpp's
// `CellRegistryHooks::strict_fill_once`, which
// `run_ordered_schedule_pre_results` now reads off the cache handle), so
// REQUIRE_NOTHROW over the whole evaluation is a direct proof that the
// invariant escape's cell is filled EXACTLY ONCE across the loop's batches, not
// once per batch. (An earlier version of this case instead checked
// `ordered_last_block_skips() > 0` -- the vestigial signal of the OLD builder's
// separate consumer-pass block, which the per-nest forced-split design no
// longer emits; the loop-invariant escape this case is actually about is
// rebuilt on every batch in both old and new code and needs the fill-once
// property above to be pinned at all.)
// ===========================================================================
// Minutes-long under ASan/valgrind; see tests/unit/CMakeLists.txt.
#ifndef SEQUANT_SKIP_LONG_TESTS
TEST_CASE("ordered-invariant-escape-once", "[ordered][block-skip]") {
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;
  using Node = EvalNodeDryRun;

  auto ctx_resetter = sequant::tests::scoped_csv_ccsd_context();

  auto const body =
      orderedexec_witness_slurp(std::string(SEQUANT_UNIT_TESTS_SOURCE_DIR) +
                                "/data/csv_ccsd_doubles_residual_df.txt");
  REQUIRE(!body.empty());
  std::string line = body;
  if (auto nl = line.find('\n'); nl != std::string::npos)
    line = line.substr(0, nl);
  auto expr = sequant::deserialize<sequant::ExprPtr>(line);
  REQUIRE(static_cast<bool>(expr));
  REQUIRE(expr->is<sequant::Sum>());
  auto const& summands = expr->as<sequant::Sum>().summands();
  REQUIRE(!summands.empty());

  auto regime = orderedexec_witness_df_regime(kOrderedExecWater20_pVDZF12);
  auto cm = std::make_shared<sequant::eval::dryrun::CostModel const>(regime);

  // aux+occ: Κ batchable-contracted, occ batchable-external -- nested loops,
  // which is what makes a block-inside-a-block (and so a loop-invariant
  // escape) possible at all.
  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = [](sequant::Index const& ix) {
    return ix.basis().base_key() == L"Κ";
  };
  policy.is_batchable_external_index = [](sequant::Index const& ix) {
    auto const reg = sequant::get_default_context().index_basis_registry();
    return reg && ix.space() && reg->is_pure_occupied(ix.space());
  };
  policy.batch_spectator_indices = true;
  policy.batch_target_size = [](sequant::Index const& ix) -> std::size_t {
    return ix.basis().base_key() == L"Κ" ? 256 : 16;
  };
  policy.is_volatile_leaf = [](sequant::Tensor const& t) {
    return t.label() == L"t";
  };
  policy.accumulation_factor = 1.0;
  policy.persistent_only = false;
  policy.peak_threshold =
      orderedexec_structure_budget(1e11, kOrderedExecWater20_pVDZF12, 2);
  policy.infeasible_is_error = false;  // may be over budget

  auto axes_map = std::make_shared<std::unordered_map<
      sequant::Expr const*,
      sequant::container::vector<sequant::NodeBatchAnnotation>>>();
  sequant::OptimizeOptions opts;
  opts.objective_function = sequant::ObjectiveFunction::DenseTimeSpaceBatched;
  opts.idx_to_extent = regime.idx_to_extent();
  opts.inner_pow = regime.inner_pow_fn();
  opts.batch_policy = policy;
  opts.volatile_weight = 20.0;
  opts.roofline.machine_balance = 200.0;
  opts.roofline.fast_mem_elems = 1000000.0;
  opts.term_batch_axes = axes_map;

  std::vector<Node> forest;
  for (auto const& s : summands) {
    sequant::ExprPtr const term = orderedexec_witness_flatten_product(s);
    if (!term) continue;
    sequant::ExprPtr optimized;
    try {
      optimized = sequant::optimize(term, opts);
    } catch (std::exception const&) {
      continue;
    }
    if (!optimized) continue;
    sequant::BinarizationOptions bopts;
    if (auto it = axes_map->find(optimized.get()); it != axes_map->end())
      bopts.node_batch_axes = it->second;
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    forest.push_back(sequant::binarize<EvalExprDryRun>(optimized, {}, bopts));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  }
  REQUIRE(!forest.empty());

  auto const block_of = [](sequant::Index const& ix) -> std::size_t {
    return ix.basis().base_key() == L"Κ" ? 256 : 16;
  };
  auto const rich = sequant::eval::compute_dag_boulevard(forest, *cm, block_of);
  auto const legality = sequant::eval::analyze_legality(rich, forest, policy);
  auto const ordered = sequant::eval::build_ordered_schedule(
      rich, legality, policy, std::initializer_list<std::wstring>{});
  REQUIRE(sequant::eval::well_formed(ordered));

  using annot_t = std::remove_cvref_t<decltype(forest.front()->annot())>;
  annot_t const layout{};
  sequant::eval::dryrun::DryRunLeafEvaluator const yield{cm};
  std::function<std::size_t(sequant::Index const&)> const target =
      [](sequant::Index const& ix) -> std::size_t {
    return ix.basis().base_key() == L"Κ" ? 256 : 16;
  };
  std::function<bool(Node const&)> const is_volatile_node =
      [p = policy.is_volatile_leaf](Node const& n) -> bool {
    if (!n.leaf() || !n->is_tensor()) return false;
    return p && p(n->as_tensor());
  };

  auto const vmap = sequant::eval::build_value_node_map(forest);
  auto aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);

  // Precondition: the table really does have a loop-invariant escape -- an
  // Assemble cell INSIDE a loop (non-root scope) that the builder marked
  // `produce_if_absent`, i.e. one whose value does not vary with the loop its
  // own scope sits in.
  {
    auto const sma =
        sequant::eval::compute_sliced_mode_assignment(ordered, rich);
    sequant::eval::CellTableInputs in;
    in.ordered = &ordered;
    in.rich = &rich;
    in.sliced = &sma;
    in.sliced_modes_of = [&](std::size_t vid) {
      auto const it = vmap.find(sequant::eval::value_key_of(rich.cells[vid]));
      REQUIRE(it != vmap.end());
      return sequant::eval::detail::home_modes_in_cell_frame(rich, vid,
                                                             *it->second);
    };
    in.volatile_of = [&](std::size_t vid) {
      auto const it = vmap.find(sequant::eval::value_key_of(rich.cells[vid]));
      return it != vmap.end() &&
             sequant::subtree_any(*it->second, is_volatile_node);
    };
    in.operands_of = orderedexec_per_leg_operands(rich, vmap);
    auto const table = sequant::eval::build_cell_table(in);
    std::size_t n_invariant_escapes = 0;
    for (auto const& c : table.cells)
      if (c.production.kind == sequant::eval::ProductionKind::Assemble &&
          !c.scope.path.empty() && c.produce_if_absent)
        ++n_invariant_escapes;
    INFO("loop-invariant escapes in the table: " << n_invariant_escapes);
    REQUIRE(n_invariant_escapes > 0);
  }

  auto ordered_cache = sequant::cache_manager(forest);
  ordered_cache.set_array_ops(&aops);
  // Deterministic per-instance override (cache_manager.hpp's
  // set_strict_fill_once), not the environment: SEQUANT_UT_STRICT_FILL_ONCE
  // is read once, via a function-local static latched on the first
  // eval::strict_fill_once() call anywhere in the process (already long
  // past by this point in the file), so a setenv here would have no effect
  // on it. This override is robust to that latch and to the assert
  // configuration alike.
  ordered_cache.set_strict_fill_once(true);
  // THE pinned property: the whole evaluation runs to completion under
  // strict fill-once, so the invariant escape's cell (and every other cell)
  // is filled EXACTLY ONCE while live -- a re-formed escape on a later batch
  // would throw here. (The recompute tally -- `set_recompute_tally_enabled`
  // -- was tried as a more targeted signal and dropped: MEASURED on this
  // fixture, the block that would be skipped whole holds no value whose
  // ONLY production site is inside it -- every one of them is also built by
  // a step of another block or another pass -- so no per-value build count
  // in the tally moves when the whole-block skip fires or not; it cannot
  // express this case's claim on this fixture, and REQUIRE_NOTHROW is the
  // pinned property instead.)
  REQUIRE_NOTHROW(sequant::eval::evaluate_ordered_schedule<sequant::Trace::Off>(
      forest, ordered, rich, layout, yield, ordered_cache, target, {},
      is_volatile_node));
}
#endif  // !defined(SEQUANT_SKIP_LONG_TESTS)

// ===========================================================================
// A `produce_if_absent` cell that is BOUND to an enclosing loop instance is
// re-produced on every batch of that loop.
//
// Such a cell is invariant to the loop it is homed in (that is what the flag
// says) but NOT to an outer one, so the outer loop's per-batch reset
// (CellRegistry::clear_bound_to) empties it, and the next visit has to build
// it again. The hazard is the per-visit skip set: it is computed once at a
// block's entry from the cells the registry then holds and is consulted
// across every batch of that block and inside every nested block, so a cell
// seeded there and cleared afterwards would be skipped while unproduced --
// its consumers would then read a value that is not there. Only cells that no
// clear can reach (bound to no loop instance at all) are seeded.
//
// The INPUT-MIRRORED configuration is the one whose schedule has such a cell
// (MEASURED: the default configuration's produce_if_absent cells are all
// unbound), so this case sets that configuration directly.
// ===========================================================================
// Minutes-long under ASan/valgrind; see tests/unit/CMakeLists.txt.
#ifndef SEQUANT_SKIP_LONG_TESTS
TEST_CASE("ordered-pia-bound-reproduced", "[ordered][pia-rebind]") {
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;
  using Node = EvalNodeDryRun;

  auto ctx_resetter = sequant::tests::scoped_csv_ccsd_context();

  auto const body =
      orderedexec_witness_slurp(std::string(SEQUANT_UNIT_TESTS_SOURCE_DIR) +
                                "/data/csv_ccsd_doubles_residual_df.txt");
  REQUIRE(!body.empty());
  std::string line = body;
  if (auto nl = line.find('\n'); nl != std::string::npos)
    line = line.substr(0, nl);
  auto expr = sequant::deserialize<sequant::ExprPtr>(line);
  REQUIRE(expr->is<sequant::Sum>());
  auto const& summands = expr->as<sequant::Sum>().summands();
  auto regime = orderedexec_witness_df_regime(kOrderedExecWater20_pVDZF12);
  auto cm = std::make_shared<sequant::eval::dryrun::CostModel const>(regime);
  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = [](sequant::Index const& ix) {
    return ix.basis().base_key() == L"Κ";
  };
  policy.is_batchable_external_index = [](sequant::Index const& ix) {
    auto const reg = sequant::get_default_context().index_basis_registry();
    return reg && ix.space() && reg->is_pure_occupied(ix.space());
  };
  policy.batch_spectator_indices = true;
  policy.batch_target_size = [](sequant::Index const& ix) -> std::size_t {
    return ix.basis().base_key() == L"Κ" ? 256 : 16;
  };
  policy.is_volatile_leaf = [](sequant::Tensor const& t) {
    return t.label() == L"t";
  };
  policy.accumulation_factor = 1.0;
  policy.persistent_only = false;
  policy.peak_threshold = orderedexec_structure_budget(
      25e9, kOrderedExecWater20_pVDZF12, 1);  // THE mirrored setting
  policy.infeasible_is_error = false;         // may be over budget
  auto axes_map = std::make_shared<std::unordered_map<
      sequant::Expr const*,
      sequant::container::vector<sequant::NodeBatchAnnotation>>>();
  sequant::OptimizeOptions opts;
  opts.objective_function = sequant::ObjectiveFunction::DenseTimeSpaceBatched;
  opts.idx_to_extent = regime.idx_to_extent();
  opts.inner_pow = regime.inner_pow_fn();
  opts.batch_policy = policy;
  opts.volatile_weight = 20.0;
  opts.roofline.machine_balance = 200.0;
  opts.roofline.fast_mem_elems = 1000000.0;
  opts.term_batch_axes = axes_map;
  std::vector<Node> forest;
  for (auto const& s : summands) {
    sequant::ExprPtr const term = orderedexec_witness_flatten_product(s);
    if (!term) continue;
    sequant::ExprPtr optimized;
    try {
      optimized = sequant::optimize(term, opts);
    } catch (std::exception const&) {
      continue;
    }
    if (!optimized) continue;
    sequant::BinarizationOptions bopts;
    if (auto it = axes_map->find(optimized.get()); it != axes_map->end())
      bopts.node_batch_axes = it->second;
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    forest.push_back(sequant::binarize<EvalExprDryRun>(optimized, {}, bopts));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  }
  REQUIRE(!forest.empty());

  auto const block_of = [](sequant::Index const& ix) -> std::size_t {
    return ix.basis().base_key() == L"Κ" ? 256 : 16;
  };
  auto const rich = sequant::eval::compute_dag_boulevard(forest, *cm, block_of);
  auto const legality = sequant::eval::analyze_legality(rich, forest, policy);
  auto const ordered = sequant::eval::build_ordered_schedule(
      rich, legality, policy, std::initializer_list<std::wstring>{});
  REQUIRE(sequant::eval::well_formed(ordered));

  using annot_t = std::remove_cvref_t<decltype(forest.front()->annot())>;
  annot_t const layout{};
  sequant::eval::dryrun::DryRunLeafEvaluator const yield{cm};
  std::function<std::size_t(sequant::Index const&)> const target =
      [](sequant::Index const& ix) -> std::size_t {
    return ix.basis().base_key() == L"Κ" ? 256 : 16;
  };
  std::function<bool(Node const&)> const is_volatile_node =
      [p = policy.is_volatile_leaf](Node const& n) -> bool {
    if (!n.leaf() || !n->is_tensor()) return false;
    return p && p(n->as_tensor());
  };
  auto const vmap = sequant::eval::build_value_node_map(forest);
  auto aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);

  // The cell this case is about, from the schedule's own derived table.
  auto const sma = sequant::eval::compute_sliced_mode_assignment(ordered, rich);
  sequant::eval::CellTableInputs in;
  in.ordered = &ordered;
  in.rich = &rich;
  in.sliced = &sma;
  in.sliced_modes_of = [&](std::size_t vid) {
    auto const it = vmap.find(sequant::eval::value_key_of(rich.cells[vid]));
    REQUIRE(it != vmap.end());
    return sequant::eval::detail::home_modes_in_cell_frame(rich, vid,
                                                           *it->second);
  };
  in.volatile_of = [&](std::size_t vid) {
    auto const it = vmap.find(sequant::eval::value_key_of(rich.cells[vid]));
    return it != vmap.end() &&
           sequant::subtree_any(*it->second, is_volatile_node);
  };
  auto const n_batches_of =
      sequant::eval::detail::ordered_n_batches_by_loop(ordered, target, &aops);
  in.operands_of = orderedexec_per_leg_operands(rich, vmap);
  auto const table = sequant::eval::build_cell_table(in);

  std::optional<sequant::eval::CellId> bound_pia;
  for (sequant::eval::CellId c = 0; c < table.cells.size() && !bound_pia; ++c) {
    auto const& tc = table.cells[c];
    if (!tc.produce_if_absent) continue;
    if (sequant::eval::detail::bound_instances(tc).empty()) continue;
    bound_pia = c;
  }
  REQUIRE(bound_pia.has_value());  // this configuration really has one
  auto const& pia = table.cells[*bound_pia];
  auto const bound_key = sequant::eval::detail::bound_instances(pia).front();
  // The loop it is bound to is a real, MULTI-batch loop of this schedule --
  // otherwise "once per batch of the enclosing loop" and "once" coincide and
  // the assertion below would be vacuous.
  std::size_t const n_bound_batches = n_batches_of(bound_key);
  INFO("produce_if_absent cell#"
       << *bound_pia << " (value " << pia.value_id << ", scope depth "
       << pia.scope.path.size() << ") is bound to a loop of " << n_bound_batches
       << " batches");
  REQUIRE(n_bound_batches > 1);

  auto ordered_cache = sequant::cache_manager(forest);
  ordered_cache.set_array_ops(&aops);
  ordered_cache.set_recompute_tally_enabled(true);
  auto& logger = sequant::Logger::instance();
  auto const prev_level = logger.eval.level;
  logger.eval.level = 1;  // arms the build tally
  std::ostringstream sink;
  auto* const prev_stream = logger.eval.stream;
  logger.eval.stream = &sink;
  // Per-instance override; see [block-skip]'s note on the env latch.
  ordered_cache.set_strict_fill_once(true);
  REQUIRE_NOTHROW(sequant::eval::evaluate_ordered_schedule<sequant::Trace::On>(
      forest, ordered, rich, layout, yield, ordered_cache, target, {},
      is_volatile_node));
  logger.eval.level = prev_level;
  logger.eval.stream = prev_stream;

  // The cell's own value is produced once per batch of the loop it is bound
  // to -- NOT once. (Its production is the per-batch form the Assemble folds,
  // which the executor evaluates through the same evaluate_impl the build
  // tally counts.)
  auto const nit =
      vmap.find(sequant::eval::value_key_of(rich.cells[pia.value_id]));
  REQUIRE(nit != vmap.end());
  std::size_t const builds =
      orderedexec_builds_of(ordered_cache.recompute_tally(), *nit->second);
  INFO("value " << pia.value_id << " built " << builds << " times; the loop it "
                << "is bound to has " << n_bound_batches << " batches");
  CHECK(builds >= n_bound_batches);
}
#endif  // !defined(SEQUANT_SKIP_LONG_TESTS)

// The rule that closes the hazard the case above characterizes, on a
// hand-built table so the two halves of it are visible side by side: a
// `produce_if_absent` cell BOUND to a loop instance loses its value when that
// loop advances, so it must never be marked skipped for a whole visit (the
// mark outlives the clear); an UNBOUND one is reachable by no clear and so may
// be. Before the fix the seeding rule was "produce_if_absent and currently
// held", which admits the bound cell and elides its re-production.
TEST_CASE("ordered-pia-unbound-seed", "[ordered][pia-rebind]") {
  using sequant::eval::CellRegistry;
  using sequant::eval::CellTable;
  using sequant::eval::LoopKey;
  using sequant::eval::ProductionKind;
  using sequant::eval::TableCell;

  LoopKey const outer{1, 0}, inner{2, 0};
  CellTable t;
  // cell 0: homed inside the INNER loop, sliced by the OUTER one -- invariant
  // to its own loop (so produce_if_absent) but not to the outer one.
  TableCell bound;
  bound.value_id = 0;
  bound.production.kind = ProductionKind::Build;
  bound.scope.path = {{outer, 0}, {inner, 0}};
  bound.sliced = {{0, outer}};
  bound.produce_if_absent = true;
  t.cells.push_back(bound);
  // cell 1: same home, bound to nothing at all.
  TableCell unbound;
  unbound.value_id = 1;
  unbound.production.kind = ProductionKind::Build;
  unbound.scope.path = {{outer, 0}, {inner, 0}};
  unbound.produce_if_absent = true;
  t.cells.push_back(unbound);

  CellRegistry reg(t);
  sequant::eval::dryrun::SizeRegime regime;
  regime.space_extent = {{L"i", 8}};
  auto cm = std::make_shared<sequant::eval::dryrun::CostModel const>(regime);
  sequant::ResultPtr const r =
      std::make_shared<sequant::eval::dryrun::ResultDryRun>(
          sequant::container::svector<sequant::Index>{sequant::Index{L"i_1"}},
          cm);
  reg.set(0, r);
  reg.set(1, r);

  // The inner loop's own batch boundary keeps both (that is what
  // produce_if_absent means); the OUTER loop's boundary empties the bound one.
  reg.clear_bound_to(inner);
  CHECK(reg.peek(0) == r);
  CHECK(reg.peek(1) == r);
  reg.clear_bound_to(outer);
  CHECK_FALSE(reg.peek(0));  // cleared: it must be produced again
  CHECK(reg.peek(1) == r);   // no clear can reach it

  // ... which is exactly what the seeding rule has to encode, since a
  // per-visit mark is decided before those clears and consulted after them.
  CHECK_FALSE(sequant::eval::detail::ordered_visit_skip_seedable(t.cells[0]));
  CHECK(sequant::eval::detail::ordered_visit_skip_seedable(t.cells[1]));
}

// ===========================================================================
// B-full: the ordered executor computes every cell ITSELF.
//
// The walk used to hand each Build production to the generic recursive
// evaluator (evaluate_impl, eval.hpp), which then resolved the operands back
// through a probe the executor had installed on the cache. The executor now
// computes a cell directly from its table reads (detail::compute_cell): the
// operands come from CellReadResolver::fetch and the op is apply_one_op. The
// property that pins this is negative and exact -- ZERO entries into
// evaluate_impl for a whole ordered evaluation (OrderedOpCounts::probes) --
// plus the positive count that every production really did go through
// compute_cell.
//
// Two fixtures: the flat unbatched scalar forest (where the build count is
// exactly the schedule's BuildStep count, since nothing is skipped and no
// loop repeats a step) and the batched water-20 residual (where the count is
// bracketed by the cell table -- at least one production per Build cell, at
// most one per batch of every loop on that cell's scope path -- and pinned
// exactly by re-running the identical schedule).
// ===========================================================================
// Minutes-long under ASan/valgrind; see tests/unit/CMakeLists.txt.
#ifndef SEQUANT_SKIP_LONG_TESTS
TEST_CASE("ordered executor computes cells through apply_one_op only",
          "[ordered-executor][b-full]") {
  SECTION("unbatched scalar forest: one build per BuildStep, zero probes") {
    std::vector<ScalarNode> forest{scalar_tree(L"2 * a * b - c"),
                                   scalar_tree(L"a * a + 3 * b - 2 * c")};
    ScalarLeafEvaluator const yield{{{L"a", 2.0}, {L"b", -3.5}, {L"c", 7.25}}};

    sequant::BatchPolicy const policy;
    SizeRegime const regime;
    CostModel const cm{regime};
    auto const block_of = [](Index const&) -> std::size_t { return 1; };
    RichSchedule const rich = compute_dag_boulevard(forest, cm, block_of);
    auto const legality = analyze_legality(rich, forest, policy);
    OrderedSchedule const ordered =
        build_ordered_schedule(rich, legality, policy, {});

    // No batchable index => a flat BuildStep sequence: every step is one
    // production, performed exactly once.
    std::size_t n_build_steps = 0;
    for (auto const& step : ordered.root.steps) {
      REQUIRE(std::holds_alternative<sequant::eval::BuildStep>(step.value));
      ++n_build_steps;
    }
    REQUIRE(n_build_steps > 0);

    auto cache = sequant::CacheManager<ScalarNode>::empty();
    std::function<std::size_t(Index const&)> const target =
        [](Index const&) -> std::size_t { return 1; };
    ResultPtr const got = evaluate_ordered_schedule(
        forest, ordered, rich, ScalarEvalExpr::annot_t{}, yield, cache, target);
    REQUIRE(got);
    // The numbers the equivalence case above pins, recomputed here: the
    // counts below are only meaningful for a run that is still correct.
    CHECK(got->as<ResultScalar<double>>().value() == Catch::Approx(-42.25));

    auto const counts = sequant::eval::detail::ordered_op_counts();
    CHECK(counts.probes == 0);
    CHECK(counts.builds == n_build_steps);
    CHECK(counts.assembles == 0);  // no batch loop => no Assemble step
  }

  SECTION("a result that another result reads, over repeated evaluations") {
    // The first root is an operand of the second. The caller reads both, so
    // the first is neither released after its reader nor left unproduced on
    // a later evaluation, when the second -- held from the first evaluation
    // -- no longer needs it.
    std::vector<ScalarNode> forest{scalar_tree(L"a * b"),
                                   scalar_tree(L"(a * b) * c")};
    ScalarLeafEvaluator const yield{{{L"a", 2.0}, {L"b", -3.5}, {L"c", 7.25}}};

    sequant::BatchPolicy const policy;
    SizeRegime const regime;
    CostModel const cm{regime};
    auto const block_of = [](Index const&) -> std::size_t { return 1; };
    RichSchedule const rich = compute_dag_boulevard(forest, cm, block_of);
    auto const legality = analyze_legality(rich, forest, policy);
    OrderedSchedule const ordered =
        build_ordered_schedule(rich, legality, policy, {});

    auto cache = sequant::CacheManager<ScalarNode>::empty();
    std::function<std::size_t(Index const&)> const target =
        [](Index const&) -> std::size_t { return 1; };
    for (int evaluation = 0; evaluation < 3; ++evaluation) {
      INFO("evaluation " << evaluation);
      ResultPtr const got = evaluate_ordered_schedule(forest, ordered, rich,
                                                      ScalarEvalExpr::annot_t{},
                                                      yield, cache, target);
      REQUIRE(got);
      // the roots are summed: a*b + (a*b)*c
      CHECK(got->as<ResultScalar<double>>().value() ==
            Catch::Approx(-7.0 - 50.75));
    }
  }

  SECTION("batched water-20 residual: assembles fire, still zero probes") {
    using sequant::eval::dryrun::EvalExprDryRun;
    using sequant::eval::dryrun::EvalNodeDryRun;
    using Node = EvalNodeDryRun;

    auto ctx_resetter = sequant::tests::scoped_csv_ccsd_context();

    auto const body =
        orderedexec_witness_slurp(std::string(SEQUANT_UNIT_TESTS_SOURCE_DIR) +
                                  "/data/csv_ccsd_doubles_residual_df.txt");
    REQUIRE(!body.empty());
    std::string line = body;
    if (auto nl = line.find('\n'); nl != std::string::npos)
      line = line.substr(0, nl);
    auto expr = sequant::deserialize<sequant::ExprPtr>(line);
    REQUIRE(static_cast<bool>(expr));
    REQUIRE(expr->is<sequant::Sum>());
    auto const& summands = expr->as<sequant::Sum>().summands();
    REQUIRE(!summands.empty());

    auto regime = orderedexec_witness_df_regime(kOrderedExecWater20_pVDZF12);
    auto cm = std::make_shared<sequant::eval::dryrun::CostModel const>(regime);

    sequant::BatchPolicy policy;
    policy.is_batchable_contracted_index = [](sequant::Index const& ix) {
      return ix.basis().base_key() == L"Κ";
    };
    policy.is_batchable_external_index = [](sequant::Index const& ix) {
      auto const reg = sequant::get_default_context().index_basis_registry();
      return reg && ix.space() && reg->is_pure_occupied(ix.space());
    };
    policy.batch_spectator_indices = true;
    policy.batch_target_size = [](sequant::Index const& ix) -> std::size_t {
      return ix.basis().base_key() == L"Κ" ? 256 : 16;
    };
    policy.is_volatile_leaf = [](sequant::Tensor const& t) {
      return t.label() == L"t";
    };
    policy.accumulation_factor = 1.0;
    policy.persistent_only = false;
    policy.peak_threshold = 1e11;
    policy.infeasible_is_error = false;  // may be over budget

    auto axes_map = std::make_shared<std::unordered_map<
        sequant::Expr const*,
        sequant::container::vector<sequant::NodeBatchAnnotation>>>();
    sequant::OptimizeOptions opts;
    opts.objective_function = sequant::ObjectiveFunction::DenseTimeSpaceBatched;
    opts.idx_to_extent = regime.idx_to_extent();
    opts.inner_pow = regime.inner_pow_fn();
    opts.batch_policy = policy;
    opts.volatile_weight = 20.0;
    opts.roofline.machine_balance = 200.0;
    opts.roofline.fast_mem_elems = 1000000.0;
    opts.term_batch_axes = axes_map;

    std::vector<Node> forest;
    for (auto const& s : summands) {
      sequant::ExprPtr const term = orderedexec_witness_flatten_product(s);
      if (!term) continue;
      sequant::ExprPtr optimized;
      try {
        optimized = sequant::optimize(term, opts);
      } catch (std::exception const&) {
        continue;
      }
      if (!optimized) continue;
      sequant::BinarizationOptions bopts;
      if (auto it = axes_map->find(optimized.get()); it != axes_map->end())
        bopts.node_batch_axes = it->second;
      SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
      forest.push_back(sequant::binarize<EvalExprDryRun>(optimized, {}, bopts));
      SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    }
    REQUIRE(!forest.empty());

    auto const block_of = [](sequant::Index const& ix) -> std::size_t {
      return ix.basis().base_key() == L"Κ" ? 256 : 16;
    };
    auto const rich =
        sequant::eval::compute_dag_boulevard(forest, *cm, block_of);
    auto const legality = sequant::eval::analyze_legality(rich, forest, policy);
    auto const ordered = sequant::eval::build_ordered_schedule(
        rich, legality, policy, std::initializer_list<std::wstring>{});
    REQUIRE(sequant::eval::well_formed(ordered));
    // The fixture really is batched: at least one realized loop block.
    {
      std::size_t n_blocks = 0;
      for (auto const& step : ordered.root.steps)
        if (std::holds_alternative<sequant::eval::ScopeBlock>(step.value))
          ++n_blocks;
      REQUIRE(n_blocks > 0);
    }

    using annot_t = std::remove_cvref_t<decltype(forest.front()->annot())>;
    annot_t const layout{};
    sequant::eval::dryrun::DryRunLeafEvaluator const yield{cm};
    std::function<std::size_t(sequant::Index const&)> const target =
        [](sequant::Index const& ix) -> std::size_t {
      return ix.basis().base_key() == L"Κ" ? 256 : 16;
    };
    std::function<bool(Node const&)> const is_volatile_node =
        [p = policy.is_volatile_leaf](Node const& n) -> bool {
      if (!n.leaf() || !n->is_tensor()) return false;
      return p && p(n->as_tensor());
    };

    auto& logger = sequant::Logger::instance();
    auto const prev_level = logger.eval.level;
    logger.eval.level = 0;
    auto aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);

    // The table the executor derives, built HERE with the same inputs (the
    // construction the [assemble-dest] case uses, validated below), so the
    // build-count bracket is stated on the very cells the run produces.
    auto const vmap = sequant::eval::build_value_node_map(forest);
    auto const sma =
        sequant::eval::compute_sliced_mode_assignment(ordered, rich);
    sequant::eval::CellTableInputs in;
    in.ordered = &ordered;
    in.rich = &rich;
    in.sliced = &sma;
    in.sliced_modes_of = [&](std::size_t vid) {
      auto const it = vmap.find(sequant::eval::value_key_of(rich.cells[vid]));
      REQUIRE(it != vmap.end());
      return sequant::eval::detail::home_modes_in_cell_frame(rich, vid,
                                                             *it->second);
    };
    in.volatile_of = [&](std::size_t vid) {
      auto const it = vmap.find(sequant::eval::value_key_of(rich.cells[vid]));
      return it != vmap.end() &&
             sequant::subtree_any(*it->second, is_volatile_node);
    };
    auto const n_batches_of = sequant::eval::detail::ordered_n_batches_by_loop(
        ordered, target, &aops);
    in.operands_of = orderedexec_per_leg_operands(rich, vmap);
    auto const table = sequant::eval::build_cell_table(in);
    REQUIRE(sequant::eval::validate_cell_table(table, ordered.root).empty());

    // EVERY build the executor performs is the production of a Build cell of
    // this table -- an "implicit" build (an Assemble step producing its own
    // per-batch source, no BuildStep of its own) included, since that source
    // IS a Build cell. So the count is bracketed exactly:
    //   lower -- one production per Build cell. On a COLD run (an empty
    //            persistent store, so the cache-halt seed is empty and its
    //            consumer closure adds nothing) no cell's production is
    //            elided outright; `produce_if_absent` only elides a REPEAT
    //            visit of a cell already produced once.
    //   upper -- a cell's production runs at most once per visit of its own
    //            scope, i.e. once per batch of every loop instance on its
    //            scope path.
    // The gap between the two is exactly what reuse (produce_if_absent) and
    // whole-block skipping save; pinning both ends is as exact as this can be
    // stated without re-implementing those two decisions here.
    std::size_t n_build_cells = 0, max_builds = 0;
    for (auto const& c : table.cells) {
      if (c.production.kind != sequant::eval::ProductionKind::Build) continue;
      ++n_build_cells;
      std::size_t reps = 1;
      for (auto const& [key, lat] : c.scope.path) {
        (void)lat;
        reps *= std::max<std::size_t>(1, n_batches_of(key));
      }
      max_builds += reps;
    }
    REQUIRE(n_build_cells > 0);
    REQUIRE(max_builds > n_build_cells);  // the fixture really does repeat

    // Assembles are bracketed the same way: one per Assemble cell at least
    // (every block output is folded on the visit that produces it), at most
    // one per batch of the assembling loop and of every loop enclosing it --
    // i.e. of the cell's own scope path plus the block's own loop, which the
    // source cell's scope path already names.
    std::size_t n_assemble_cells = 0, max_assembles = 0;
    for (auto const& c : table.cells) {
      if (c.production.kind != sequant::eval::ProductionKind::Assemble)
        continue;
      ++n_assemble_cells;
      std::size_t reps = 1;
      for (auto const& [key, lat] :
           table.cells[c.production.source].scope.path) {
        (void)lat;
        reps *= std::max<std::size_t>(1, n_batches_of(key));
      }
      max_assembles += reps;
    }
    REQUIRE(n_assemble_cells > 0);

    auto const run = [&]() {
      auto ordered_cache = sequant::cache_manager(forest);
      ordered_cache.set_array_ops(&aops);
      REQUIRE_NOTHROW(
          sequant::eval::evaluate_ordered_schedule<sequant::Trace::Off>(
              forest, ordered, rich, layout, yield, ordered_cache, target, {},
              is_volatile_node));
      return sequant::eval::detail::ordered_op_counts();
    };
    auto const counts = run();
    logger.eval.level = prev_level;

    INFO("builds = " << counts.builds << " (cells " << n_build_cells << ", max "
                     << max_builds << "), assembles = " << counts.assembles
                     << " (cells " << n_assemble_cells << ", max "
                     << max_assembles << "), probes = " << counts.probes);
    CHECK(counts.probes == 0);
    CHECK(counts.builds >= n_build_cells);
    CHECK(counts.builds <= max_builds);
    CHECK(counts.assembles >= n_assemble_cells);
    CHECK(counts.assembles <= max_assembles);

    // The walk is deterministic: a second run of the SAME schedule on a fresh
    // cache performs exactly the same productions, so the counts above are an
    // exact fingerprint of this schedule, not a sampled range.
    auto const again = run();
    CHECK(again.builds == counts.builds);
    CHECK(again.assembles == counts.assembles);
    CHECK(again.probes == 0);

    // Every cell is let go once the step holding its last reader is done,
    // including the cells read from inside batch loops, where no single read
    // is the last. On this cold run nothing is left in the registry but what
    // is held on purpose: the persistent cells and the forest's results.
    auto const res = sequant::eval::detail::ordered_last_registry_residency();
    INFO("registry residency: live=" << res.live
                                     << " persistent=" << res.persistent
                                     << " roots=" << res.roots);
    CHECK(res.live > 0);
    CHECK(res.live == res.persistent + res.roots);
  }
}
#endif  // !defined(SEQUANT_SKIP_LONG_TESTS)

// ===========================================================================
// SEMANTIC REFUSALS SURVIVE A NON-DEBUG BUILD.
//
// SEQUANT_ASSERT compiles to `do {} while(0)` unless the build sets
// SEQUANT_ASSERT_BEHAVIOR to ABORT or THROW (CMakeLists.txt does so only for
// CMAKE_BUILD_TYPE == Debug), so an assert is NOT a guard in the Release /
// RelWithDebInfo builds that run production work. Every refusal of an input
// the pipeline cannot express -- an unsupported step kind, an unsupported
// escape kind, a multi-position Assemble scatter, a null Assemble result, a
// missing backend -- is therefore a `throw sequant::Exception`, not an assert.
//
// This case pins one of them end to end in whatever build the suite is
// compiled with: a batched schedule handed no BackendArrayOps has no way to
// partition its axis, and must say so rather than proceed. If someone
// converts it back to a SEQUANT_ASSERT, this test fails in Release.
// ===========================================================================
TEST_CASE("ordered executor refuses a batched schedule with no backend ops",
          "[ordered][ordered-executor][refuse]") {
  using sequant::eval::BuildStep;
  using sequant::eval::OrderedSchedule;
  using sequant::eval::ScopeBlock;
  using sequant::eval::Step;

  // One realized batch loop holding one build: enough for
  // ordered_n_batches_by_loop to need the backend's axis chunking.
  OrderedSchedule sched;
  {
    ScopeBlock block;
    block.axis = sequant::Index{L"i_1"};
    block.latitude_ordinal = 0;
    block.steps.push_back(Step{BuildStep{0}});
    sched.root.steps.push_back(Step{std::move(block)});
    sched.num_values = 1;
  }
  std::function<std::size_t(sequant::Index const&)> const target =
      [](sequant::Index const&) -> std::size_t { return 4; };

  // No backend ops: a refusal, in EVERY build type.
  REQUIRE_THROWS_AS(
      sequant::eval::detail::ordered_n_batches_by_loop(sched, target, nullptr),
      sequant::Exception);

  // The same schedule with the ops installed is accepted, so the throw above
  // is the refusal and not an unrelated failure of the fixture.
  sequant::BackendArrayOps ops;
  ops.make_zeros = [](sequant::container::vector<sequant::Index> const&) {
    return sequant::ResultPtr{};
  };
  ops.axis_batches = [](sequant::Index const&, std::size_t)
      -> sequant::container::svector<std::pair<std::size_t, std::size_t>> {
    return {{0, 4}, {4, 8}};
  };
  std::function<std::size_t(sequant::eval::LoopKey const&)> n_batches;
  REQUIRE_NOTHROW(n_batches = sequant::eval::detail::ordered_n_batches_by_loop(
                      sched, target, &ops));
  auto const& block = std::get<ScopeBlock>(sched.root.steps.front().value);
  CHECK(n_batches(block.level.key()) == 2);
}

// ===========================================================================
// Kramers-blind values under loops of different flavour spaces: a value cell
// is ONE frame. Under Kramers-blind identity (kramers_blind.hpp) the
// t-independent CSV bracket of a doubles residual is one node id across the
// four flavour blocks (↑↑, ↑↓, ↓↑, ↓↓). With both occupied flavours batchable
// as external loops every block's occurrence is home-sliced on both pair
// positions, by an i↑ loop at a position in one block and by an i↓ loop at
// the same position in another. compute_dag_boulevard's cross-tree fold
// united the positions without looking at the space, and its value key spelt
// a sliced position as (position, within-space slot), so the four
// occurrences keyed to ONE cell whose frame fit only the first block: the
// cell table then read the bracket whole on a mode its partner leaf was
// sliced on, and the dry-run `prod` check threw "shared label i↑_2 realizes
// DIFFERENT ranges on the two operands: L[1]=[0,78) vs R[0]=[0,8)" (uranyl
// PNS-CCD ladder, 2026-10-01; TA's own congruence asserts are elided in
// Release, so the wet run has no equivalent guard). A loop iterates the
// batches of one space, so occurrences whose sliced positions sit in
// different spaces are different values.
// ===========================================================================
TEST_CASE(
    "compute_dag_boulevard: Kramers-blind values sliced by loops of different "
    "flavour spaces are one value per frame",
    "[ordered-executor][kramers-blind][dag-slicing]") {
  auto lax_braket = sequant::tests::scoped_lax_braket_pairing();
  using sequant::Index;
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;
  using Node = EvalNodeDryRun;

  // the default registry carries the Kramers flavours (i↑, i↓, a↑); add the
  // DF auxiliary space
  auto ctx = sequant::get_default_context_snapshot();
  ctx.set_first_dummy_index_ordinal(1000000);
  REQUIRE(ctx.index_basis_registry() != nullptr);
  auto isr = std::make_shared<sequant::IndexBasisRegistry>(
      *ctx.index_basis_registry());
  sequant::mbpt::add_df_spaces(isr);
  ctx.set(isr);
  auto ctx_resetter = sequant::set_scoped_default_context(std::move(ctx));

  // The ladder's CSV bracket [g C C], then the (non-blind) amplitude, in the
  // ↑↓ block and in its ↓↑ mirror, spelled as the CSV transform spells them:
  // the pair labels are the residual head's own slots, protos of the
  // projectors' composite slots (promoted to outer canon positions of every
  // node that carries them) and explicit slots of t. The brackets are
  // t-independent, so under the projector blindness below they share one
  // node id; the roots are pinned apart by t and by the head.
  auto const term = [](std::string const& i, std::string const& j) {
    std::string const ij = i + "," + j;
    return "R{" + ij + ";a\xe2\x86\x91_4<" + ij +
           ">} = ((g{a_1,a_2;\xce\x9a_1} * C{a_1;a\xe2\x86\x91_3<" + ij +
           ">}) * C{a_2;a\xe2\x86\x91_4<" + ij + ">}) * t{a\xe2\x86\x91_3<" +
           ij + ">;" + ij + ",\xce\x9a_1}";
  };
  // the four flavour blocks of a Kramers-restricted doubles residual
  std::string const up = "i\xe2\x86\x91", dn = "i\xe2\x86\x93";
  std::vector<std::string> const blocks{
      term(up + "_1", up + "_2"), term(up + "_1", dn + "_2"),
      term(dn + "_1", up + "_2"), term(dn + "_1", dn + "_2")};

  // MPQC's projector blindness (expression/sequant.cpp): C's pure-occupied
  // outer slots and the pair protos of its composite slot are flavour-blind;
  // ↑ is the representative flavour.
  sequant::eval::KramersBlindness const kb{
      .blind_slot =
          [reg = sequant::get_default_context().index_basis_registry()](
              sequant::Tensor const& t, std::size_t slot) {
            if (t.label() != L"C") return false;
            Index const& ix = *(t.const_slots().begin() + slot);
            if (!ix.has_proto_indices())
              return reg->is_pure_occupied(ix.space());
            bool blind = !ix.proto_indices().empty();
            for (auto const& p : ix.proto_indices())
              blind = blind && reg->is_pure_occupied(p.space());
            return blind;
          },
      .erase_space =
          [](sequant::IndexSpace const& s) {
            if ((s.qns().to_int32() &
                 sequant::mbpt::mask_v<sequant::mbpt::Spin>) == 0)
              return s;
            if (sequant::mbpt::to_spin(s.qns()) == sequant::mbpt::Spin::any)
              return s;
            return sequant::mbpt::make_spinalpha(sequant::Index(s, 1)).space();
          }};

  sequant::eval::dryrun::SizeRegime regime;
  regime.space_extent = {
      {L"i\x2191", 8u}, {L"i\x2193", 8u}, {L"a", 30u}, {L"\x39a", 20u}};
  for (std::size_t k = 0; k <= 4; ++k)
    regime.csv_pno_moment[k] = std::pow(4.0, double(k));
  regime.csv_osv_moment = regime.csv_pno_moment;
  auto cm = std::make_shared<sequant::eval::dryrun::CostModel const>(regime);

  auto const is_occ = [](Index const& ix) {
    auto const reg = sequant::get_default_context().index_basis_registry();
    return reg && ix.space() && reg->is_pure_occupied(ix.space()) &&
           !ix.has_proto_indices();
  };
  // Both occupied flavours batchable as external (spectator) loops, as
  // MPQC's batch:spaces:occ with the external role maps them.
  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = [](Index const&) { return false; };
  policy.is_batchable_external_index = is_occ;
  policy.batch_spectator_indices = true;
  policy.batch_target_size = [](Index const&) -> std::size_t { return 2; };
  policy.is_volatile_leaf = [](sequant::Tensor const& t) {
    return t.label() == L"t";
  };
  policy.accumulation_factor = 1.0;
  policy.persistent_only = false;
  policy.peak_threshold = 1e11;

  std::vector<Node> forest;
  for (auto const& spec : blocks) {
    auto res = sequant::deserialize<sequant::ResultExpr>(spec);
    sequant::BinarizationOptions bopts;
    bopts.kramers_blindness = kb;
    forest.push_back(sequant::binarize<EvalExprDryRun>(res, bopts));
  }
  REQUIRE(forest.size() == 4);

  // The schedule the batched DP produced on uranyl for this block (dry-run
  // trace, 2026-10-01): the root opens an external loop over each occupied
  // flavour, and every internal node carrying a flavour is sliced on it.
  for (auto& root : forest) {
    sequant::container::svector<std::pair<Index, sequant::BatchModeType>> opens;
    for (auto const& ix : root->canon_indices())
      if (is_occ(ix)) opens.push_back({ix, sequant::BatchModeType::External});
    REQUIRE(opens.size() == 2);
    auto stamp = [&](auto&& self, Node& n) -> void {
      if (n.leaf()) return;
      sequant::container::svector<std::pair<Index, sequant::BatchModeType>>
          mask;
      for (auto const& [ix, k] : opens)
        if (sequant::index_position(n, ix).has_value()) mask.push_back({ix, k});
      if (!mask.empty()) n->set_node_slice_mask(mask);
      self(self, n.left());
      self(self, n.right());
    };
    stamp(stamp, root);
    root->set_batch_loops_opened_here(opens);
  }

  // Precondition: the blindness folds the brackets -- some internal node id
  // occurs in every block -- while the roots stay apart.
  {
    auto hashes = [](Node const& root) {
      std::set<std::size_t> h;
      auto walk = [&](auto&& self, Node const& n) -> void {
        if (n.leaf()) return;
        h.insert(n->hash_value());
        self(self, n.left());
        self(self, n.right());
      };
      walk(walk, root);
      return h;
    };
    auto common = hashes(forest[0]);
    for (std::size_t b = 1; b < forest.size(); ++b) {
      auto const hb = hashes(forest[b]);
      std::set<std::size_t> both;
      for (auto h : common)
        if (hb.count(h)) both.insert(h);
      common = std::move(both);
    }
    INFO("internal node ids shared by all four blocks: " << common.size());
    REQUIRE(common.size() >= 1);
    std::set<std::size_t> roots;
    for (auto const& r : forest) roots.insert(r->hash_value());
    REQUIRE(roots.size() == 4);
  }

  auto const block_of = [](Index const&) -> std::size_t { return 2; };
  auto rich = sequant::eval::compute_dag_boulevard(forest, *cm, block_of);
  REQUIRE(!rich.cells.empty());

  // Precondition: both flavours are realized as loops somewhere in the
  // schedule (otherwise the fold under test never arises).
  {
    std::set<std::wstring> sliced_spaces;
    for (auto const& c : rich.cells)
      for (auto const& o : c.occurrences)
        for (std::size_t p = 0; p < o.loop_slot.size(); ++p)
          if (o.loop_slot[p] >= 0)
            sliced_spaces.insert(std::wstring{o.carried[p].space().base_key()});
    INFO("spaces sliced by some loop: " << sliced_spaces.size());
    REQUIRE(sliced_spaces.count(L"i\x2191") == 1);
    REQUIRE(sliced_spaces.count(L"i\x2193") == 1);
  }

  if (std::getenv("SEQUANT_UT_DAGSLICING_DEBUG"))
    for (auto const& c : rich.cells) {
      if (c.is_leaf) continue;
      std::cerr << "[dag-slicing] value " << c.value_id << " ("
                << c.occurrences.size() << " occ) carried:";
      for (auto const& ix : c.carried)
        std::cerr << " " << sequant::toUtf8(ix.full_label());
      std::cerr << "\n";
      for (auto const& o : c.occurrences) {
        std::cerr << "    occurrence:";
        for (std::size_t p = 0; p < o.carried.size(); ++p)
          std::cerr << " " << sequant::toUtf8(o.carried[p].full_label()) << "@"
                    << (p < o.loop_slot.size() ? o.loop_slot[p] : -9);
        std::cerr << "\n";
      }
    }

  // THE invariant: a value cell is one frame. Every occurrence's sliced
  // position lives in the same space as the cell's own carried index there.
  for (auto const& c : rich.cells)
    for (auto const& o : c.occurrences)
      for (std::size_t p = 0; p < o.loop_slot.size() && p < c.carried.size();
           ++p) {
        if (o.loop_slot[p] < 0) continue;
        INFO("value " << c.value_id << " position " << p << ": cell carries "
                      << sequant::toUtf8(c.carried[p].full_label())
                      << ", occurrence carries "
                      << sequant::toUtf8(o.carried[p].full_label()));
        REQUIRE(o.carried[p].space() == c.carried[p].space());
      }

  // End to end: the schedule builds, its cell table validates, and the
  // strict dry-run walk (shared-label range check in every prod) completes.
  auto const legality = sequant::eval::analyze_legality(rich, forest, policy);
  auto const ordered = sequant::eval::build_ordered_schedule(
      rich, legality, policy, std::initializer_list<std::wstring>{});
  REQUIRE(sequant::eval::well_formed(ordered));

  using annot_t = std::remove_cvref_t<decltype(forest.front()->annot())>;
  annot_t const layout{};
  sequant::eval::dryrun::DryRunLeafEvaluator const yield{cm};
  std::function<std::size_t(Index const&)> const target = block_of;
  std::function<bool(Node const&)> const is_volatile_node =
      [p = policy.is_volatile_leaf](Node const& n) -> bool {
    if (!n.leaf() || !n->is_tensor()) return false;
    return p && p(n->as_tensor());
  };
  auto aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);
  auto ordered_cache = sequant::cache_manager(forest);
  ordered_cache.set_array_ops(&aops);
  {
    auto const sma =
        sequant::eval::compute_sliced_mode_assignment(ordered, rich);
    auto const vmap = sequant::eval::build_value_node_map(forest);
    sequant::eval::CellTableInputs in;
    in.ordered = &ordered;
    in.rich = &rich;
    in.sliced = &sma;
    in.sliced_modes_of = [&](std::size_t vid) {
      auto const it = vmap.find(sequant::eval::value_key_of(rich.cells[vid]));
      REQUIRE(it != vmap.end());
      return sequant::eval::detail::home_modes_in_cell_frame(rich, vid,
                                                             *it->second);
    };
    in.volatile_of = [&](std::size_t vid) {
      auto const it = vmap.find(sequant::eval::value_key_of(rich.cells[vid]));
      return it != vmap.end() &&
             sequant::subtree_any(*it->second, is_volatile_node);
    };
    [[maybe_unused]] auto const n_batches_of =
        sequant::eval::detail::ordered_n_batches_by_loop(ordered, target,
                                                         &aops);
    in.operands_of = orderedexec_per_leg_operands(rich, vmap);
    auto const table = sequant::eval::build_cell_table(in);
    auto const violations =
        sequant::eval::validate_cell_table(table, ordered.root);
    for (auto const& v : violations)
      UNSCOPED_INFO("[" << v.rule << "] " << v.what);
    REQUIRE(violations.empty());
    REQUIRE(table.unresolved.empty());
  }
  ordered_cache.set_strict_fill_once(true);
  REQUIRE_NOTHROW(sequant::eval::evaluate_ordered_schedule<sequant::Trace::Off>(
      forest, ordered, rich, layout, yield, ordered_cache, target, {},
      is_volatile_node));
}

// ===========================================================================
// A Kramers-folded family under an external occupied loop. The time-reversal
// identity (BinarizationOptions::kramers_fold_intermediates, with the leaves
// oriented too) makes a down-majority term a member of the family of its
// image (the ↑ family of the pair-flavour block flipped) that reads the
// shared value as its time-reversal image, in its own spelling. The
// optimizer's batch annotations name the family's own (↓) indices, and the
// lifetime / home / peak-profile walks propagate the loops opened above a
// node by Index equality. Under the Kramers-blind loop fusion the ↑ and ↓
// loops are one loop, so the member is sliced on the same batches as its
// partner; otherwise its nodes bind no sliced mode, are built whole, and the
// strict dry run throws "a whole operand against a sliced partner" at the
// first product reading them beside a sliced leaf (HSeOH and uranyl-size PPL
// with occ batching, 2026-10-22, when the member was a KramersFlip wrapper).
// ===========================================================================
TEST_CASE(
    "ordered executor: a Kramers-folded family under an external occupied "
    "loop is sliced like its partner",
    "[ordered-executor][kramers-flip][dag-slicing]") {
  auto lax_braket = sequant::tests::scoped_lax_braket_pairing();
  using sequant::Index;
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;
  using Node = EvalNodeDryRun;

  auto ctx = sequant::get_default_context_snapshot();
  ctx.set_first_dummy_index_ordinal(1000000);
  // both Kramers flavours of the occupied and of the virtual space (the
  // default test registry pairs the occupied ones only), plus the DF
  // auxiliary space
  auto isr =
      sequant::mbpt::make_min_sr_spaces(sequant::mbpt::SpinConvention::None);
  sequant::mbpt::add_fermi_spin(*isr);
  sequant::mbpt::add_df_spaces(isr);
  ctx.set(isr);
  // the leaves are oriented as the intermediates are, as on MPQC's Kramers
  // path: the members of a family then share their operands' values too
  ctx.set(sequant::CanonicalizeOptions{
      .fold_kramers_eval_leaves =
          sequant::CanonicalizeOptions::FoldKramersEvalLeaves::Yes});
  auto ctx_resetter = sequant::set_scoped_default_context(std::move(ctx));

  // MPQC's projector blindness (expression/sequant.cpp): C's pure-occupied
  // outer slots and the pair protos of its composite slot are flavour-blind;
  // ↑ is the representative flavour
  sequant::eval::KramersBlindness const kb{
      .blind_slot =
          [reg = sequant::get_default_context().index_basis_registry()](
              sequant::Tensor const& t, std::size_t slot) {
            if (t.label() != L"C") return false;
            Index const& ix = *(t.const_slots().begin() + slot);
            if (!ix.has_proto_indices())
              return reg->is_pure_occupied(ix.space());
            bool blind = !ix.proto_indices().empty();
            for (auto const& p : ix.proto_indices())
              blind = blind && reg->is_pure_occupied(p.space());
            return blind;
          },
      .erase_space =
          [](sequant::IndexSpace const& s) {
            if ((s.qns().to_int32() &
                 sequant::mbpt::mask_v<sequant::mbpt::Spin>) == 0)
              return s;
            if (sequant::mbpt::to_spin(s.qns()) == sequant::mbpt::Spin::any)
              return s;
            return sequant::mbpt::make_spinalpha(sequant::Index(s, 1)).space();
          }};
  // the Kramers-blind loop fusion (MPQC's kramers_blind_loop_fusion): the ↑
  // and ↓ occupied loops are one loop; process-global, cleared on exit
  struct ErasureGuard {
    ~ErasureGuard() { sequant::eval::set_loop_space_erasure(nullptr); }
  } const erasure_guard;
  sequant::eval::set_loop_space_erasure(kb.erase_space);

  // every leaf time-reversal symmetric, as MPQC's CSV leaves are
  auto mk = [](std::wstring_view lbl, std::initializer_list<Index> b,
               std::initializer_list<Index> k) {
    return sequant::ex<sequant::Tensor>(
        lbl, sequant::bra(b), sequant::ket(k), sequant::Symmetry::Nonsymm,
        sequant::BraKetSymmetry::Nonsymm, sequant::ColumnSymmetry::Nonsymm,
        sequant::KramersSymmetry::TimeReversal);
  };
  Index const a1(L"a_1"), a2(L"a_2"), K(L"Κ_1");
  // R{i,j;a_4<ij>} = ((g{a_1,a_2;Κ_1} * C{a_1;a_3<ij>}) * C{a_2;a_4<ij>}) *
  // t{a_3<ij>;i,j,Κ_1} as the DP's nested products (one contraction per
  // node); the composites carry the block's virtual flavour, the pair labels
  // are blind on the projectors
  auto term = [&](Index const& i, Index const& j, wchar_t flavour) {
    std::wstring const l3 = std::wstring(L"a") + flavour + L"_3";
    std::wstring const l4 = std::wstring(L"a") + flavour + L"_4";
    Index const c3(l3, {i, j}), c4(l4, {i, j});
    // Flatten::No keeps the brackets: a flattened product has no nested
    // factor left to fold
    auto const keep = sequant::Product::Flatten::No;
    auto p1 = sequant::ex<sequant::Product>(
        sequant::ExprPtrList{mk(L"g", {a1, a2}, {K}), mk(L"C", {a1}, {c3})},
        keep);
    auto p2 = sequant::ex<sequant::Product>(
        sequant::ExprPtrList{p1, mk(L"C", {a2}, {c4})}, keep);
    auto p3 = sequant::ex<sequant::Product>(
        sequant::ExprPtrList{p2, mk(L"t", {c3}, {i, j, K})}, keep);
    return sequant::ResultExpr{
        sequant::Tensor(L"R", sequant::bra{i, j}, sequant::ket{c4}), p3};
  };

  // the optimizer's annotations for the DP's nodes, left-first post-order, in
  // the term's own spelling: every node carrying a pair label is sliced on it
  // (External), the term root opens both loops
  auto annotate = [&](Node const& root, Index const& i, Index const& j) {
    sequant::container::vector<sequant::NodeBatchAnnotation> out;
    auto walk = [&](auto&& self, Node const& n) -> void {
      if (n.leaf()) return;
      self(self, n.left());
      if (!n->is_unary_op()) self(self, n.right());
      if (!n->is_product()) return;
      sequant::NodeBatchAnnotation a;
      for (auto const& ix : {i, j})
        if (sequant::index_position(n, ix).has_value())
          a.axes.push_back({ix, sequant::BatchModeType::External});
      out.push_back(std::move(a));
    };
    walk(walk, root);
    REQUIRE(out.size() == 3);
    out.back().opened_here = out.back().axes;
    return out;
  };

  // the four pair-flavour blocks, each with the ↑ and the ↓ composite family:
  // the ↓ family folds onto the ↑ one
  std::vector<Node> forest;
  std::wstring const up = L"i↑", dn = L"i↓";
  for (auto const& [li, lj] :
       std::vector<std::pair<std::wstring, std::wstring>>{
           {up + L"_1", up + L"_2"},
           {up + L"_1", dn + L"_2"},
           {dn + L"_1", up + L"_2"},
           {dn + L"_1", dn + L"_2"}})
    for (wchar_t const flavour : {L'↑', L'↓'}) {
      Index const i(li), j(lj);
      auto res = term(i, j, flavour);
      sequant::BinarizationOptions plain;
      plain.kramers_blindness = kb;
      auto const axes =
          annotate(sequant::binarize<EvalExprDryRun>(res, plain), i, j);
      sequant::BinarizationOptions bopts;
      bopts.kramers_blindness = kb;
      bopts.kramers_fold_intermediates = true;
      bopts.node_batch_axes = axes;
      forest.push_back(sequant::binarize<EvalExprDryRun>(res, bopts));
    }
  REQUIRE(forest.size() == 8);
  // the ↓ family of a pair-flavour block is the time-reversal image of the ↑
  // family of the block with both pair flavours flipped (the pair labels are
  // in the amplitude's slots too, where they are not blind): one value, one
  // of the two roots reading it as its image
  for (std::size_t b = 0; b != 4; ++b) {
    auto const& dn = forest[2 * b + 1];
    auto const& up = forest[2 * (3 - b)];
    INFO("block " << b);
    REQUIRE(dn->hash_value() == up->hash_value());
    REQUIRE(dn->canon_transform().time_reversed.has_value() !=
            up->canon_transform().time_reversed.has_value());
  }

  sequant::eval::dryrun::SizeRegime regime;
  regime.space_extent = {
      {L"i\x2191", 8u}, {L"i\x2193", 8u}, {L"a", 30u}, {L"\x39a", 20u}};
  for (std::size_t k = 0; k <= 4; ++k)
    regime.csv_pno_moment[k] = std::pow(4.0, double(k));
  regime.csv_osv_moment = regime.csv_pno_moment;
  auto cm = std::make_shared<sequant::eval::dryrun::CostModel const>(regime);

  auto const is_occ = [](Index const& ix) {
    auto const reg = sequant::get_default_context().index_basis_registry();
    return reg && ix.space() && reg->is_pure_occupied(ix.space()) &&
           !ix.has_proto_indices();
  };
  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = [](Index const&) { return false; };
  policy.is_batchable_external_index = is_occ;
  policy.batch_spectator_indices = true;
  policy.batch_target_size = [](Index const&) -> std::size_t { return 2; };
  policy.is_volatile_leaf = [](sequant::Tensor const& t) {
    return t.label() == L"t";
  };
  policy.accumulation_factor = 1.0;
  policy.persistent_only = false;
  policy.peak_threshold = 1e11;

  auto const block_of = [](Index const&) -> std::size_t { return 2; };
  auto rich = sequant::eval::compute_dag_boulevard(forest, *cm, block_of);
  REQUIRE(!rich.cells.empty());
  auto const vmap = sequant::eval::build_value_node_map(forest);

  // a value cell is one frame: every occurrence's sliced position lives in
  // the same loop space as the cell's own carried index there -- under the
  // fusion the erased space, so a blind bracket is one value across the
  // flavour blocks, sliced by the one fused loop
  for (auto const& c : rich.cells)
    for (auto const& o : c.occurrences)
      for (std::size_t p = 0; p < o.loop_slot.size() && p < c.carried.size();
           ++p) {
        if (o.loop_slot[p] < 0) continue;
        INFO("value " << c.value_id << " position " << p);
        REQUIRE(sequant::eval::same_loop_space(o.carried[p], c.carried[p]));
      }
  // every value of a root is sliced on both pair positions in every
  // occurrence, the ↓ family's occurrences as the ↑ family's
  std::size_t roots = 0;
  for (auto const& c : rich.cells) {
    auto const it = vmap.find(sequant::eval::value_key_of(c));
    REQUIRE(it != vmap.end());
    if (std::ranges::none_of(forest, [&](Node const& r) {
          return r->hash_value() == (*it->second)->hash_value();
        }))
      continue;
    ++roots;
    for (auto const& o : c.occurrences) {
      std::size_t bound = 0;
      for (auto const s : o.loop_slot) bound += (s >= 0);
      INFO("root value " << c.value_id);
      CHECK(bound == 2);
    }
  }
  REQUIRE(roots >= 1);

  // end to end: the schedule builds, its cell table validates, and the strict
  // dry-run walk (shared-label range check in every prod) completes
  auto const legality = sequant::eval::analyze_legality(rich, forest, policy);
  auto const ordered = sequant::eval::build_ordered_schedule(
      rich, legality, policy, std::initializer_list<std::wstring>{});
  REQUIRE(sequant::eval::well_formed(ordered));

  using annot_t = std::remove_cvref_t<decltype(forest.front()->annot())>;
  annot_t const layout{};
  sequant::eval::dryrun::DryRunLeafEvaluator const yield{cm};
  std::function<std::size_t(Index const&)> const target = block_of;
  std::function<bool(Node const&)> const is_volatile_node =
      [p = policy.is_volatile_leaf](Node const& n) -> bool {
    if (!n.leaf() || !n->is_tensor()) return false;
    return p && p(n->as_tensor());
  };
  auto aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);
  auto ordered_cache = sequant::cache_manager(forest);
  ordered_cache.set_array_ops(&aops);
  {
    auto const sma =
        sequant::eval::compute_sliced_mode_assignment(ordered, rich);
    sequant::eval::CellTableInputs in;
    in.ordered = &ordered;
    in.rich = &rich;
    in.sliced = &sma;
    in.sliced_modes_of = [&](std::size_t vid) {
      auto const it = vmap.find(sequant::eval::value_key_of(rich.cells[vid]));
      REQUIRE(it != vmap.end());
      return sequant::eval::detail::home_modes_in_cell_frame(rich, vid,
                                                             *it->second);
    };
    in.volatile_of = [&](std::size_t vid) {
      auto const it = vmap.find(sequant::eval::value_key_of(rich.cells[vid]));
      return it != vmap.end() &&
             sequant::subtree_any(*it->second, is_volatile_node);
    };
    [[maybe_unused]] auto const n_batches_of =
        sequant::eval::detail::ordered_n_batches_by_loop(ordered, target,
                                                         &aops);
    in.operands_of = orderedexec_per_leg_operands(rich, vmap);
    auto const table = sequant::eval::build_cell_table(in);
    auto const violations =
        sequant::eval::validate_cell_table(table, ordered.root);
    if (std::getenv("SEQUANT_UT_FOLD_DUMP")) {
      sequant::eval::detail::dump_schedule_tree(ordered.root, 0);
      std::set<std::size_t> all;
      for (std::size_t vid = 0; vid < rich.cells.size(); ++vid) all.insert(vid);
      sequant::eval::detail::dump_cells_of(table, rich, all);
      sequant::eval::detail::dump_occs_of(table, rich, all);
    }
    for (auto const& v : violations)
      UNSCOPED_INFO("[" << v.rule << "] " << v.what);
    REQUIRE(violations.empty());
    REQUIRE(table.unresolved.empty());
  }
  ordered_cache.set_strict_fill_once(true);
  REQUIRE_NOTHROW(sequant::eval::evaluate_ordered_schedule<sequant::Trace::Off>(
      forest, ordered, rich, layout, yield, ordered_cache, target, {},
      is_volatile_node));
}

// ===========================================================================
// The same family with the bracket g C C held (BatchPolicy::hold): it is
// produced at the root scope, in batches of its own. A folded bracket reads
// the ↑ family's value as its image; each batch of the held value must slice
// its operands on the loops it opens (DCH 6-31G PNS-CCD with
// batch:disk:hold, 2026-11-15, when the bracket was a KramersFlip wrapper:
// the operand was read whole, 22 wide, into an 8-wide slice).
// ===========================================================================
TEST_CASE(
    "ordered executor: a held Kramers-folded bracket is built in batches of "
    "its own on the flipped operand's slices",
    "[ordered-executor][kramers-flip][dag-slicing][hold]") {
  auto lax_braket = sequant::tests::scoped_lax_braket_pairing();
  using sequant::Index;
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;
  using Node = EvalNodeDryRun;

  auto ctx = sequant::get_default_context_snapshot();
  ctx.set_first_dummy_index_ordinal(1000000);
  // both Kramers flavours of the occupied and of the virtual space (the
  // default test registry pairs the occupied ones only), plus the DF
  // auxiliary space
  auto isr =
      sequant::mbpt::make_min_sr_spaces(sequant::mbpt::SpinConvention::None);
  sequant::mbpt::add_fermi_spin(*isr);
  sequant::mbpt::add_df_spaces(isr);
  ctx.set(isr);
  // the leaves are oriented as the intermediates are, as on MPQC's Kramers
  // path: the members of a family then share their operands' values too
  ctx.set(sequant::CanonicalizeOptions{
      .fold_kramers_eval_leaves =
          sequant::CanonicalizeOptions::FoldKramersEvalLeaves::Yes});
  auto ctx_resetter = sequant::set_scoped_default_context(std::move(ctx));

  // MPQC's projector blindness (expression/sequant.cpp): C's pure-occupied
  // outer slots and the pair protos of its composite slot are flavour-blind;
  // ↑ is the representative flavour
  sequant::eval::KramersBlindness const kb{
      .blind_slot =
          [reg = sequant::get_default_context().index_basis_registry()](
              sequant::Tensor const& t, std::size_t slot) {
            if (t.label() != L"C") return false;
            Index const& ix = *(t.const_slots().begin() + slot);
            if (!ix.has_proto_indices())
              return reg->is_pure_occupied(ix.space());
            bool blind = !ix.proto_indices().empty();
            for (auto const& p : ix.proto_indices())
              blind = blind && reg->is_pure_occupied(p.space());
            return blind;
          },
      .erase_space =
          [](sequant::IndexSpace const& s) {
            if ((s.qns().to_int32() &
                 sequant::mbpt::mask_v<sequant::mbpt::Spin>) == 0)
              return s;
            if (sequant::mbpt::to_spin(s.qns()) == sequant::mbpt::Spin::any)
              return s;
            return sequant::mbpt::make_spinalpha(sequant::Index(s, 1)).space();
          }};
  // the Kramers-blind loop fusion (MPQC's kramers_blind_loop_fusion): the ↑
  // and ↓ occupied loops are one loop; process-global, cleared on exit
  struct ErasureGuard {
    ~ErasureGuard() { sequant::eval::set_loop_space_erasure(nullptr); }
  } const erasure_guard;
  sequant::eval::set_loop_space_erasure(kb.erase_space);

  // every leaf time-reversal symmetric, as MPQC's CSV leaves are
  auto mk = [](std::wstring_view lbl, std::initializer_list<Index> b,
               std::initializer_list<Index> k) {
    return sequant::ex<sequant::Tensor>(
        lbl, sequant::bra(b), sequant::ket(k), sequant::Symmetry::Nonsymm,
        sequant::BraKetSymmetry::Nonsymm, sequant::ColumnSymmetry::Nonsymm,
        sequant::KramersSymmetry::TimeReversal);
  };
  Index const a1(L"a_1"), a2(L"a_2"), K(L"Κ_1");
  // R{i,j;a_4<ij>} = ((g{a_1,a_2;Κ_1} * C{a_1;a_3<ij>}) * C{a_2;a_4<ij>}) *
  // t{a_3<ij>;i,j,Κ_1} as the DP's nested products (one contraction per
  // node); the composites carry the block's virtual flavour, the pair labels
  // are blind on the projectors
  auto term = [&](Index const& i, Index const& j, wchar_t flavour) {
    std::wstring const l3 = std::wstring(L"a") + flavour + L"_3";
    std::wstring const l4 = std::wstring(L"a") + flavour + L"_4";
    Index const c3(l3, {i, j}), c4(l4, {i, j});
    // Flatten::No keeps the brackets: a flattened product has no nested
    // factor left to fold
    auto const keep = sequant::Product::Flatten::No;
    auto p1 = sequant::ex<sequant::Product>(
        sequant::ExprPtrList{mk(L"g", {a1, a2}, {K}), mk(L"C", {a1}, {c3})},
        keep);
    auto p2 = sequant::ex<sequant::Product>(
        sequant::ExprPtrList{p1, mk(L"C", {a2}, {c4})}, keep);
    auto p3 = sequant::ex<sequant::Product>(
        sequant::ExprPtrList{p2, mk(L"t", {c3}, {i, j, K})}, keep);
    return sequant::ResultExpr{
        sequant::Tensor(L"R", sequant::bra{i, j}, sequant::ket{c4}), p3};
  };

  // the optimizer's annotations for the DP's nodes, left-first post-order, in
  // the term's own spelling: every node carrying a pair label is sliced on it
  // (External), the term root opens both loops
  auto annotate = [&](Node const& root, Index const& i, Index const& j) {
    sequant::container::vector<sequant::NodeBatchAnnotation> out;
    auto walk = [&](auto&& self, Node const& n) -> void {
      if (n.leaf()) return;
      self(self, n.left());
      if (!n->is_unary_op()) self(self, n.right());
      if (!n->is_product()) return;
      sequant::NodeBatchAnnotation a;
      for (auto const& ix : {i, j})
        if (sequant::index_position(n, ix).has_value())
          a.axes.push_back({ix, sequant::BatchModeType::External});
      out.push_back(std::move(a));
    };
    walk(walk, root);
    REQUIRE(out.size() == 3);
    out.back().opened_here = out.back().axes;
    // the DP holds the amplitude-independent bracket g C C outside its
    // consumer's loop (BatchPolicy::hold): produced at the root scope, in
    // batches of its own over the pair labels, and read in slices
    out[1].root_scope = true;
    out[1].opened_here = out[1].axes;
    return out;
  };

  // the four pair-flavour blocks, each with the ↑ and the ↓ composite family:
  // the ↓ family folds onto the ↑ one
  std::vector<Node> forest;
  std::wstring const up = L"i↑", dn = L"i↓";
  for (auto const& [li, lj] :
       std::vector<std::pair<std::wstring, std::wstring>>{
           {up + L"_1", up + L"_2"},
           {up + L"_1", dn + L"_2"},
           {dn + L"_1", up + L"_2"},
           {dn + L"_1", dn + L"_2"}})
    for (wchar_t const flavour : {L'↑', L'↓'}) {
      Index const i(li), j(lj);
      auto res = term(i, j, flavour);
      sequant::BinarizationOptions plain;
      plain.kramers_blindness = kb;
      auto const axes =
          annotate(sequant::binarize<EvalExprDryRun>(res, plain), i, j);
      sequant::BinarizationOptions bopts;
      bopts.kramers_blindness = kb;
      bopts.kramers_fold_intermediates = true;
      bopts.node_batch_axes = axes;
      forest.push_back(sequant::binarize<EvalExprDryRun>(res, bopts));
    }
  REQUIRE(forest.size() == 8);
  // the ↓ family of a pair-flavour block is the time-reversal image of the ↑
  // family of the block with both pair flavours flipped (the pair labels are
  // in the amplitude's slots too, where they are not blind): one value, one
  // of the two roots reading it as its image
  for (std::size_t b = 0; b != 4; ++b) {
    auto const& dn = forest[2 * b + 1];
    auto const& up = forest[2 * (3 - b)];
    INFO("block " << b);
    REQUIRE(dn->hash_value() == up->hash_value());
    REQUIRE(dn->canon_transform().time_reversed.has_value() !=
            up->canon_transform().time_reversed.has_value());
  }

  sequant::eval::dryrun::SizeRegime regime;
  regime.space_extent = {
      {L"i\x2191", 8u}, {L"i\x2193", 8u}, {L"a", 30u}, {L"\x39a", 20u}};
  for (std::size_t k = 0; k <= 4; ++k)
    regime.csv_pno_moment[k] = std::pow(4.0, double(k));
  regime.csv_osv_moment = regime.csv_pno_moment;
  auto cm = std::make_shared<sequant::eval::dryrun::CostModel const>(regime);

  auto const is_occ = [](Index const& ix) {
    auto const reg = sequant::get_default_context().index_basis_registry();
    return reg && ix.space() && reg->is_pure_occupied(ix.space()) &&
           !ix.has_proto_indices();
  };
  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = [](Index const&) { return false; };
  policy.is_batchable_external_index = is_occ;
  policy.batch_spectator_indices = true;
  policy.batch_target_size = [](Index const&) -> std::size_t { return 2; };
  policy.is_volatile_leaf = [](sequant::Tensor const& t) {
    return t.label() == L"t";
  };
  policy.accumulation_factor = 1.0;
  policy.persistent_only = false;
  policy.peak_threshold = 1e11;

  auto const block_of = [](Index const&) -> std::size_t { return 2; };
  auto rich = sequant::eval::compute_dag_boulevard(forest, *cm, block_of);
  REQUIRE(!rich.cells.empty());
  auto const vmap = sequant::eval::build_value_node_map(forest);

  // end to end: the schedule builds, its cell table validates, and the strict
  // dry-run walk (shared-label range check in every prod) completes
  auto const legality = sequant::eval::analyze_legality(rich, forest, policy);
  auto const ordered = sequant::eval::build_ordered_schedule(
      rich, legality, policy, std::initializer_list<std::wstring>{});
  REQUIRE(sequant::eval::well_formed(ordered));

  using annot_t = std::remove_cvref_t<decltype(forest.front()->annot())>;
  annot_t const layout{};
  sequant::eval::dryrun::DryRunLeafEvaluator const yield{cm};
  std::function<std::size_t(Index const&)> const target = block_of;
  std::function<bool(Node const&)> const is_volatile_node =
      [p = policy.is_volatile_leaf](Node const& n) -> bool {
    if (!n.leaf() || !n->is_tensor()) return false;
    return p && p(n->as_tensor());
  };
  auto aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);
  auto ordered_cache = sequant::cache_manager(forest);
  ordered_cache.set_array_ops(&aops);
  {
    auto const sma =
        sequant::eval::compute_sliced_mode_assignment(ordered, rich);
    sequant::eval::CellTableInputs in;
    in.ordered = &ordered;
    in.rich = &rich;
    in.sliced = &sma;
    in.sliced_modes_of = [&](std::size_t vid) {
      auto const it = vmap.find(sequant::eval::value_key_of(rich.cells[vid]));
      REQUIRE(it != vmap.end());
      return sequant::eval::detail::home_modes_in_cell_frame(rich, vid,
                                                             *it->second);
    };
    in.volatile_of = [&](std::size_t vid) {
      auto const it = vmap.find(sequant::eval::value_key_of(rich.cells[vid]));
      return it != vmap.end() &&
             sequant::subtree_any(*it->second, is_volatile_node);
    };
    [[maybe_unused]] auto const n_batches_of =
        sequant::eval::detail::ordered_n_batches_by_loop(ordered, target,
                                                         &aops);
    in.operands_of = orderedexec_per_leg_operands(rich, vmap);
    auto const table = sequant::eval::build_cell_table(in);
    auto const violations =
        sequant::eval::validate_cell_table(table, ordered.root);
    if (std::getenv("SEQUANT_UT_FOLD_DUMP")) {
      sequant::eval::detail::dump_schedule_tree(ordered.root, 0);
      std::set<std::size_t> all;
      for (std::size_t vid = 0; vid < rich.cells.size(); ++vid) all.insert(vid);
      sequant::eval::detail::dump_cells_of(table, rich, all);
      sequant::eval::detail::dump_occs_of(table, rich, all);
    }
    for (auto const& v : violations)
      UNSCOPED_INFO("[" << v.rule << "] " << v.what);
    REQUIRE(violations.empty());
    REQUIRE(table.unresolved.empty());
  }
  ordered_cache.set_strict_fill_once(true);
  REQUIRE_NOTHROW(sequant::eval::evaluate_ordered_schedule<sequant::Trace::Off>(
      forest, ordered, rich, layout, yield, ordered_cache, target, {},
      is_volatile_node));
}

// Issue #720: a shared, batched intermediate read by one term in lockstep
// inside its loop and by another term whole, at the root. W = g{i;i;K} g{a;a;K}
// is sliced on a_2 in both terms of a two-term DF doubles residual and the two
// occurrences fold into one value. Term 1 reads W inside the a_2 loop; in term
// 2 W opens the a_2 loop itself and W t2 reads it assembled. Legality must
// classify the two occurrences separately (lockstep / outside), the schedule
// must build W inside the loop (for term 1) and also scatter it out (for term
// 2), and the cell table must validate. Decided per recorded loop instance, not
// by basis key.
// ===========================================================================
TEST_CASE("ordered-lockstep-vs-whole-escape",
          "[ordered][cell_table][legality]") {
  using sequant::Index;
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;
  using Node = EvalNodeDryRun;

  auto ctx = sequant::get_default_context_snapshot();
  auto ibr = sequant::mbpt::make_sr_spaces();
  sequant::mbpt::add_df_spaces(ibr);
  // the `S` braket letters below are derivable over a real basis only
  sequant::tests::declare_real_basis(*ibr);
  ctx.set(sequant::Vacuum::SingleProduct)
      .set(sequant::SPBasis::Spinfree)
      .set(ibr);
  auto ctx_resetter = sequant::set_scoped_default_context(std::move(ctx));

  // R{a1,a2;i1,i2} = -g{i1;i3;Κ2} g{a3;a2;Κ2} t{a1;i3} t{a3;i2}
  //                 - 2 g{i1;i3;Κ2} g{a3;a2;Κ2} t{a1,a3;i3,i2}
  auto const rhs = sequant::deserialize<sequant::ExprPtr>(
      L"-1 g{i_1;i_3;Κ_2}:N-S-S * g{a_3;a_2;Κ_2}:N-S-S * t{a_1;i_3}:N-N-S "
      L"* t{a_3;i_2}:N-N-S "
      L"- 2 g{i_1;i_3;Κ_2}:N-S-S * g{a_3;a_2;Κ_2}:N-S-S "
      L"* t{a_1,a_3;i_3,i_2}:N-N-S");
  sequant::ResultExpr const res(
      sequant::Tensor(L"R", sequant::bra{L"a_1", L"a_2"},
                      sequant::ket{L"i_1", L"i_2"}),
      rhs);

  sequant::eval::dryrun::SizeRegime regime;
  regime.space_extent = {{L"i", 4}, {L"a", 8}, {L"Κ", 24}};

  // Slice the virtuals (external role) in blocks of 4 under a peak budget
  // tight enough that both occurrences of W are sliced the same way and
  // merge into one value.
  auto const is_a = [](Index const& ix) {
    return ix.space() && ix.basis().base_key() == L"a";
  };
  sequant::BatchPolicy policy;
  policy.is_batchable_external_index = is_a;
  policy.batch_spectator_indices = true;
  policy.batch_target_size = [is_a](Index const& ix) -> std::size_t {
    return is_a(ix) ? 4 : 0;
  };
  policy.is_volatile_leaf = [](sequant::Tensor const& t) {
    return t.label() == L"t";
  };
  policy.peak_threshold = 8000;
  policy.infeasible_is_error = false;  // may be over budget
  policy.scheduler = sequant::BatchScheduler::ordered;

  auto axes = std::make_shared<std::unordered_map<
      sequant::Expr const*,
      sequant::container::vector<sequant::NodeBatchAnnotation>>>();
  sequant::OptimizeOptions opts;
  opts.objective_function = sequant::ObjectiveFunction::DenseTimeSpaceBatched;
  opts.idx_to_extent = regime.idx_to_extent();
  opts.batch_policy = policy;
  opts.term_batch_axes = axes;
  opts.volatile_weight = 10;
  auto const optimized = sequant::optimize_result(res.expression(), opts).expr;
  sequant::BinarizationOptions bopts;
  if (auto it = axes->find(optimized.get()); it != axes->end())
    bopts.node_batch_axes = it->second;
  std::vector<Node> const forest{sequant::binarize<EvalExprDryRun>(
      sequant::ResultExpr(res.result_as_tensor(), optimized), bopts)};

  auto const target = policy.batch_target_size;
  auto const rich = sequant::eval::compute_dag_boulevard(
      forest,
      sequant::eval::dryrun::CostModel{sequant::eval::dryrun::SizeRegime{}},
      target);
  auto const legality = sequant::eval::analyze_legality(rich, forest, policy);

  // W is the only CSE-shared non-leaf value: two occurrences, one under an
  // enclosing a loop (term 1) and one with none (term 2, W opens the loop).
  // This pins the cost model's choice at this budget; if the optimizer ever
  // shares a second intermediate here, or none, the fixture no longer
  // produces the issue's shape and needs a new budget, not a new assertion.
  std::optional<std::size_t> w_vid;
  for (auto const& vc : rich.cells) {
    if (vc.is_leaf || vc.occurrences.size() != 2) continue;
    INFO("a second CSE-shared non-leaf value ("
         << vc.value_id << "): the fixture no longer isolates W");
    REQUIRE_FALSE(w_vid.has_value());
    w_vid = vc.value_id;
  }
  INFO(
      "no CSE-shared non-leaf value: the optimizer no longer shares W at "
      "this budget");
  REQUIRE(w_vid.has_value());
  auto const& w_cell = rich.cells[*w_vid];
  {
    bool one_enclosed = false, one_bare = false;
    for (auto const& occ : w_cell.occurrences)
      (occ.ectx.empty() ? one_bare : one_enclosed) = true;
    REQUIRE((one_enclosed && one_bare));
  }
  std::unordered_map<std::size_t, std::size_t> point_owner;
  for (auto const& vc : rich.cells)
    for (auto const& occ : vc.occurrences) point_owner[occ.point] = vc.value_id;
  // the term-1 reader of W, inside the loop
  std::optional<std::size_t> lockstep_reader;
  for (auto const& occ : w_cell.occurrences)
    if (!occ.ectx.empty()) lockstep_reader = point_owner.at(occ.consumer_point);
  REQUIRE(lockstep_reader.has_value());

  // Legality: one a axis, LoopLocal for the value (it has a lockstep reader),
  // with the two occurrences classified separately.
  auto const cl_it = std::find_if(
      legality.cells.begin(), legality.cells.end(), [&](auto const& cl) {
        return cl.hash == sequant::eval::value_key_of(w_cell);
      });
  REQUIRE(cl_it != legality.cells.end());
  REQUIRE(cl_it->per_axis.size() == 1);
  auto const& ac = cl_it->per_axis.front();
  CHECK(ac.axis.basis().base_key() == L"a");
  CHECK(ac.role == sequant::eval::LoopRole::LoopLocal);
  REQUIRE(ac.per_occurrence.size() == 2);
  {
    std::size_t n_lockstep = 0, n_outside = 0;
    for (auto const& o : ac.per_occurrence) {
      if (o.role == sequant::eval::OccurrenceRole::Lockstep) ++n_lockstep;
      if (o.role == sequant::eval::OccurrenceRole::Assembled) ++n_outside;
    }
    CHECK(n_lockstep == 1);
    CHECK(n_outside == 1);
  }
  CHECK(cl_it->home_floor.size() == 1);
  CHECK(cl_it->forced_split_axes.empty());

  // Schedule: W has a BuildStep in an a block that also scatters it out, and
  // its lockstep reader is built in that same block (same pass).
  sequant::eval::OrderedSchedule ordered;
  REQUIRE_NOTHROW(ordered = sequant::eval::build_ordered_schedule(
                      rich, legality, policy, {}));
  sequant::eval::ScopeBlock const* w_block = nullptr;
  std::function<void(sequant::eval::ScopeBlock const&)> const find_w =
      [&](sequant::eval::ScopeBlock const& b) {
        for (auto const& st : b.steps) {
          if (auto const* bs = std::get_if<sequant::eval::BuildStep>(&st.value);
              bs && bs->value_id == *w_vid)
            w_block = &b;
          if (auto const* child =
                  std::get_if<sequant::eval::ScopeBlock>(&st.value))
            find_w(*child);
        }
      };
  find_w(ordered.root);
  REQUIRE(w_block != nullptr);
  CHECK(w_block->level.depth == 1);
  CHECK(w_block->axis.basis().base_key() == L"a");
  CHECK(std::count_if(w_block->outputs.begin(), w_block->outputs.end(),
                      [&](auto const& o) {
                        return o.first == *w_vid &&
                               o.second ==
                                   sequant::eval::OutputKind::AccumulateScatter;
                      }) == 1);
  CHECK(std::any_of(
      w_block->steps.begin(), w_block->steps.end(), [&](auto const& st) {
        auto const* bs = std::get_if<sequant::eval::BuildStep>(&st.value);
        return bs && bs->value_id == *lockstep_reader;
      }));

  // The cell table is built and validated before any replay; then the
  // zero-data replay itself must run.
  auto const cm =
      std::make_shared<sequant::eval::dryrun::CostModel const>(regime);
  auto cache = sequant::cache_manager(forest);
  auto const aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);
  cache.set_array_ops(&aops);
  // While the a block runs, the destination W is scattered into (made at the
  // block's first Assemble, full size: W's whole occurrence has no enclosing
  // loop) is alive outside the registry until the block closes, so the
  // working set of every op of the block's later batches holds it: a sample
  // at a build of W's lockstep reader (built only inside the block) lists W
  // at its full size beside the cells (the per-batch W cells are half of it).
  // The block's own scratch cache has no custom evaluator of its own, so the
  // samples (PeakMonitor::on_sample, under the trace) are the probe.
  auto const vmap = sequant::eval::build_value_node_map(forest);
  auto const w_node = vmap.find(sequant::eval::value_key_of(w_cell));
  REQUIRE(w_node != vmap.end());
  auto const& w_ix = (*w_node->second)->canon_indices();
  std::size_t const w_full =
      sequant::eval::dryrun::make_dryrun_result(
          sequant::container::svector<Index>(w_ix.begin(), w_ix.end()), cm)
          ->size_in_bytes();
  std::size_t const w_hash = w_cell.hash;
  std::size_t const reader_hash = rich.cells[*lockstep_reader].hash;
  std::size_t n_reader_samples = 0, n_with_w_whole = 0;
  sequant::eval::PeakMonitor mon;
  mon.on_sample = [&](std::size_t, std::size_t op,
                      std::vector<sequant::eval::PeakLiveEntry> const& live) {
    if (op != reader_hash) return;
    ++n_reader_samples;
    for (auto const& e : live)
      if (e.hash == w_hash && e.bytes == w_full) {
        ++n_with_w_whole;
        break;
      }
  };
  cache.set_peak_monitor(&mon);
  auto& logger = sequant::Logger::instance();
  auto const prev_level = logger.eval.level;
  auto* const prev_stream = logger.eval.stream;
  std::ostringstream trace_os;
  logger.eval.level = 1;  // arms the per-op working-set samples
  logger.eval.stream = &trace_os;
  try {
    (void)sequant::eval::evaluate_ordered_multiroot<sequant::Trace::On>(
        forest, ordered, rich, {""},
        sequant::eval::dryrun::DryRunLeafEvaluator{cm}, cache, target);
  } catch (...) {
    logger.eval.level = prev_level;
    logger.eval.stream = prev_stream;
    throw;
  }
  logger.eval.level = prev_level;
  logger.eval.stream = prev_stream;
  REQUIRE(n_reader_samples > 0);
  CHECK(n_with_w_whole > 0);
}

// Two roots sharing the leaf D: root 1 reads it, root 2 raises it element-wise
// under a loop over i_1 its root contracts. The ordered multi-root executor
// fetches D once for both roots, builds the batched loop through the Power
// node, and assembles each root to the size of its unbatched evaluation.
TEST_CASE("ordered-multiroot-batched-power",
          "[ordered-executor][tensor-power]") {
  // a real-basis registry: the tensors here pin BraKetSymmetry::Symm, which
  // over the (default) complex basis no trait derives
  [[maybe_unused]] auto const real_basis_scope = scoped_real_field_context();
  using namespace sequant::tests::tensor_power;
  using sequant::eval::dryrun::CostModel;
  using sequant::eval::dryrun::DryRunLeafEvaluator;
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;
  auto _ = sequant::set_scoped_default_context(lax_braket_context());

  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  std::vector<EvalNodeDryRun> forest{
      sequant::binarize<EvalExprDryRun>(base_term()),
      sequant::binarize<EvalExprDryRun>(hadamard_power_term())};
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  REQUIRE(forest[1].right().right()->op_type() == sequant::EvalOp::Power);
  REQUIRE(forest[1].right().right().left()->hash_value() ==
          forest[0].right()->hash_value());
  stamp_occ_loop(forest[1]);
  auto const policy = occ_contracted_policy();

  sequant::eval::dryrun::SizeRegime regime;
  regime.space_extent = {{L"i", 10u}, {L"a", 20u}};
  auto const cm = std::make_shared<CostModel const>(regime);
  auto const rich = sequant::eval::compute_dag_boulevard(
      forest, *cm, policy.batch_target_size);
  auto const legality = sequant::eval::analyze_legality(rich, forest, policy);
  sequant::eval::OrderedSchedule ordered;
  REQUIRE_NOTHROW(ordered = sequant::eval::build_ordered_schedule(
                      rich, legality, policy, {}));

  // the i_1 loop is realized
  bool occ_block = false;
  std::function<void(sequant::eval::ScopeBlock const&)> const find_occ =
      [&](sequant::eval::ScopeBlock const& b) {
        if (b.axis.nonnull() && b.axis.space().base_key() == L"i")
          occ_block = true;
        for (auto const& st : b.steps)
          if (auto const* child =
                  std::get_if<sequant::eval::ScopeBlock>(&st.value))
            find_occ(*child);
      };
  find_occ(ordered.root);
  CHECK(occ_block);

  // leaf fetches by label
  DryRunLeafEvaluator const dry{cm};
  std::map<std::wstring, std::size_t> fetches;
  auto const yield = [&](EvalNodeDryRun const& n) -> sequant::ResultPtr {
    ++fetches[std::wstring{n->as_tensor().label()}];
    return dry(n);
  };
  auto cache = sequant::cache_manager(forest);
  auto const aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);
  cache.set_array_ops(&aops);
  sequant::container::svector<sequant::ResultPtr> res;
  REQUIRE_NOTHROW(res = sequant::eval::evaluate_ordered_multiroot(
                      forest, ordered, rich,
                      sequant::container::svector<std::string>(forest.size()),
                      yield, cache, policy.batch_target_size));
  auto const counts = sequant::eval::detail::ordered_op_counts();
  // D is fetched once for both roots; root 1 builds its one product, root 2
  // the power, the Hadamard product and the contraction once per batch of
  // i_1 (extent 10, batches of 1)
  CHECK(fetches.at(L"D") == 1);
  CHECK(counts.builds == 1 + 3 * 10);

  // each root's result has the size of its unbatched evaluate()
  REQUIRE(res.size() == forest.size());
  for (std::size_t r = 0; r < forest.size(); ++r) {
    CAPTURE(r);
    REQUIRE(res[r]);
    auto const ref = sequant::evaluate(forest[r], dry);
    REQUIRE(ref);
    REQUIRE(ref->size_in_bytes() == 10 * 10 * 8);  // E{i_3;i_2}
    // a root read through its transform is a view of the stored value (as
    // on the TiledArray backend); evaluate() hands up an array of its own
    CHECK(sequant::eval::dryrun::detail::owned_bytes_of(*res[r]) ==
          ref->size_in_bytes());
  }
}

TEST_CASE("record_dag prices values when given a cost model",
          "[ordered-executor][schedule-document]") {
  namespace sched = sequant::eval::schedule;
  // one tree, one term: the root record's single term key names the term
  std::vector<ScalarNode> forest{scalar_tree(L"2 * a * b")};
  sequant::BatchPolicy const policy;
  SizeRegime const regime;
  CostModel const cm{regime};
  std::function<std::size_t(Index const&)> const block_of =
      [](Index const&) -> std::size_t { return 1; };
  RichSchedule const rich = compute_dag_boulevard(forest, cm, block_of);
  auto const legality = analyze_legality(rich, forest, policy);
  OrderedSchedule const ordered =
      build_ordered_schedule(rich, legality, policy, {});
  std::vector<sched::RootRecord> roots(1);
  roots[0].label = "R";
  roots[0].terms.resize(1);
  roots[0].terms[0].key = "2 a b";
  // unpriced: every modeled field stays 0
  auto const bare = sched::record_dag(rich, legality, ordered, forest, roots);
  REQUIRE(bare.values.size() == rich.cells.size());
  for (auto const& v : bare.values) {
    CHECK(v.modeled_footprint == 0);
    CHECK(v.modeled_size == 0);
  }
  // priced: each value carries what the model says for its own cell
  auto const priced = sched::record_dag(rich, legality, ordered, forest, roots,
                                        {}, &cm, block_of);
  REQUIRE(priced.values.size() == rich.cells.size());
  for (std::size_t v = 0; v < rich.cells.size(); ++v) {
    auto const& c = rich.cells[v];
    CHECK(priced.values[v].modeled_footprint ==
          sequant::eval::detail::cell_footprint(c.carried, c.home_modes, cm,
                                                block_of));
    CHECK(priced.values[v].modeled_size ==
          cm.memsize(sequant::container::svector<sequant::Index>(
              c.carried.begin(), c.carried.end())));
  }
}

TEST_CASE("size audit sweeps the realized peak over the run's measured sizes",
          "[ordered-executor][schedule-document]") {
  namespace sched = sequant::eval::schedule;
  // 2 * a * b: a, b, their product, the constant and the scaled product; a
  // production's operands are live through its own point, so three scalars
  // are co-resident at the product (a, b, a*b) and again at the scaling
  // (a*b, 2, 2*a*b)
  std::vector<ScalarNode> forest{scalar_tree(L"2 * a * b")};
  ScalarLeafEvaluator const yield{{{L"a", 2.0}, {L"b", -3.5}}};
  sequant::BatchPolicy const policy;
  SizeRegime const regime;
  CostModel const cm{regime};
  std::function<std::size_t(Index const&)> const block_of =
      [](Index const&) -> std::size_t { return 1; };
  RichSchedule const rich = compute_dag_boulevard(forest, cm, block_of);
  auto const legality = analyze_legality(rich, forest, policy);
  OrderedSchedule const ordered =
      build_ordered_schedule(rich, legality, policy, {});
  sched::Document doc;
  doc.roots.resize(1);
  doc.roots[0].label = "R";
  doc.roots[0].terms.resize(1);
  doc.roots[0].terms[0].key = "2 a b";
  doc.dag = sched::record_dag(rich, legality, ordered, forest, doc.roots, {},
                              &cm, block_of);
  REQUIRE(doc.dag->values.size() == 5);
  auto cache = sequant::CacheManager<ScalarNode>::empty();
  sched::RunRecord run;
  std::function<std::string(std::size_t)> const id_of = [&doc](std::size_t v) {
    return doc.dag->values.at(v).id;
  };
  (void)sequant::eval::evaluate_ordered_multiroot(
      forest, ordered, rich,
      sequant::container::svector<std::string>(forest.size()), yield, cache,
      block_of, sequant::make_no_scope_guard{}, {}, &run, id_of);
  // every production of a scalar leaves sizeof(double) bytes; the leaves a,
  // b and 2 were fetched and measured, never built
  REQUIRE(run.footprint.size() == 2);
  for (auto const& [id, bytes] : run.footprint) CHECK(bytes == sizeof(double));
  REQUIRE(run.leaf_bytes.size() == 3);
  for (auto const& [id, bytes] : run.leaf_bytes) {
    CHECK(bytes == sizeof(double));
    CHECK(run.builds.count(id) == 0);
  }
  doc.run = std::move(run);
  std::string const table = sched::size_audit_table(doc);
  // three scalars at the product's point, which is the lower of the two
  // equal maxima; the realized peak is what the executor measured swept
  // over the dag's liveness, not what the cell registry happened to hold
  // (it gives a taken operand away before the production that reads it is
  // stored)
  std::string const live_at_peak = [&] {
    std::string s;
    for (std::size_t v = 0; v < 3; ++v) s += ' ' + doc.dag->values[v].id;
    return s;
  }();
  CAPTURE(table);
  CHECK(table.find("realized peak 24 B at static point 2") !=
        std::string::npos);
  CHECK(table.find("live at the realized peak:" + live_at_peak + "\n") !=
        std::string::npos);
}

TEST_CASE("run record times every build of the evaluation",
          "[ordered-executor][schedule-document]") {
  namespace sched = sequant::eval::schedule;
  std::vector<ScalarNode> forest{scalar_tree(L"2 * a * b")};
  ScalarLeafEvaluator const yield{{{L"a", 2.0}, {L"b", -3.5}}};
  sequant::BatchPolicy const policy;
  SizeRegime const regime;
  CostModel const cm{regime};
  std::function<std::size_t(Index const&)> const block_of =
      [](Index const&) -> std::size_t { return 1; };
  RichSchedule const rich = compute_dag_boulevard(forest, cm, block_of);
  auto const legality = analyze_legality(rich, forest, policy);
  OrderedSchedule const ordered =
      build_ordered_schedule(rich, legality, policy, {});
  auto cache = sequant::CacheManager<ScalarNode>::empty();
  sched::RunRecord run;
  (void)sequant::eval::evaluate_ordered_multiroot(
      forest, ordered, rich,
      sequant::container::svector<std::string>(forest.size()), yield, cache,
      block_of, sequant::make_no_scope_guard{}, {}, &run, {});
  REQUIRE_FALSE(run.builds.empty());
  // a time for every production, and none for a fetched leaf
  CHECK(run.seconds.size() == run.builds.size());
  for (auto const& [id, n] : run.builds) {
    REQUIRE(run.seconds.count(id) == 1);
    CHECK(run.seconds.at(id) >= 0.0);
  }
}

TEST_CASE("run record measures persistent values seeded from the previous run",
          "[ordered-executor][schedule-document]") {
  namespace sched = sequant::eval::schedule;
  // no leaf is volatile, so the root is persistent: the second evaluation on
  // the same cache seeds it from the store and builds nothing (every other
  // value's only consumer is skipped), yet the record must still price it
  std::vector<ScalarNode> forest{scalar_tree(L"2 * a * b")};
  ScalarLeafEvaluator const yield{{{L"a", 2.0}, {L"b", -3.5}}};
  sequant::BatchPolicy const policy;
  SizeRegime const regime;
  CostModel const cm{regime};
  std::function<std::size_t(Index const&)> const block_of =
      [](Index const&) -> std::size_t { return 1; };
  RichSchedule const rich = compute_dag_boulevard(forest, cm, block_of);
  auto const legality = analyze_legality(rich, forest, policy);
  OrderedSchedule const ordered =
      build_ordered_schedule(rich, legality, policy, {});
  std::vector<sched::RootRecord> roots(1);
  roots[0].label = "R";
  roots[0].terms.resize(1);
  roots[0].terms[0].key = "2 a b";
  auto const dag = sched::record_dag(rich, legality, ordered, forest, roots);
  auto cache = sequant::CacheManager<ScalarNode>::empty();
  std::function<std::string(std::size_t)> const id_of = [&dag](std::size_t v) {
    return dag.values.at(v).id;
  };
  auto const evaluate = [&](sched::RunRecord& run) {
    return sequant::eval::evaluate_ordered_multiroot(
        forest, ordered, rich,
        sequant::container::svector<std::string>(forest.size()), yield, cache,
        block_of, sequant::make_no_scope_guard{}, {}, &run, id_of);
  };
  sched::RunRecord first, second;
  auto const r1 = evaluate(first);
  auto const r2 = evaluate(second);
  REQUIRE(r1.size() == 1);
  REQUIRE(r2.size() == 1);
  CHECK(r1[0]->get<double>() == r2[0]->get<double>());
  REQUIRE(!first.builds.empty());
  CHECK(second.builds.empty());
  CHECK(second.leaf_bytes.empty());
  std::size_t persistent = 0;
  for (auto const& v : dag.values) {
    if (v.persistent) {
      ++persistent;
      // seeded: held at the bytes the first run measured, not built
      REQUIRE(second.footprint.count(v.id) == 1);
      CHECK(second.footprint.at(v.id) == first.footprint.at(v.id));
      CHECK(second.size.at(v.id) == first.size.at(v.id));
    } else {
      CHECK(second.footprint.count(v.id) == 0);
    }
  }
  CHECK(persistent == 1);
}

TEST_CASE("run record records a seeded persistent leaf as a leaf",
          "[ordered-executor][schedule-document]") {
  namespace sched = sequant::eval::schedule;
  // a * b with b volatile: a is a non-volatile leaf whose only consumer is
  // volatile, so its leaf cell stays persistent and the second evaluation
  // seeds it instead of fetching it; it is still a leaf, so its bytes go to
  // leaf_bytes, never to footprint
  std::vector<ScalarNode> forest{scalar_tree(L"a * b")};
  ScalarLeafEvaluator const yield{{{L"a", 2.0}, {L"b", -3.5}}};
  std::function<bool(ScalarNode const&)> const is_volatile =
      [](ScalarNode const& n) -> bool {
    return n.leaf() && n->expr()->is<sequant::Variable>() &&
           n->expr()->as<sequant::Variable>().label() == L"b";
  };
  sequant::BatchPolicy const policy;
  SizeRegime const regime;
  CostModel const cm{regime};
  std::function<std::size_t(Index const&)> const block_of =
      [](Index const&) -> std::size_t { return 1; };
  RichSchedule const rich = compute_dag_boulevard(forest, cm, block_of);
  auto const legality = analyze_legality(rich, forest, policy);
  OrderedSchedule const ordered =
      build_ordered_schedule(rich, legality, policy, {});
  std::vector<sched::RootRecord> roots(1);
  roots[0].label = "R";
  roots[0].terms.resize(1);
  roots[0].terms[0].key = "a b";
  auto const dag =
      sched::record_dag(rich, legality, ordered, forest, roots, is_volatile);
  auto cache = sequant::CacheManager<ScalarNode>::empty();
  std::function<std::string(std::size_t)> const id_of = [&dag](std::size_t v) {
    return dag.values.at(v).id;
  };
  auto const evaluate = [&](sched::RunRecord& run) {
    return sequant::eval::evaluate_ordered_multiroot(
        forest, ordered, rich,
        sequant::container::svector<std::string>(forest.size()), yield, cache,
        block_of, sequant::make_no_scope_guard{}, is_volatile, &run, id_of);
  };
  sched::RunRecord first, second;
  (void)evaluate(first);
  (void)evaluate(second);
  std::string a_id, b_id;
  for (auto const& v : dag.values)
    if (v.leaf) (v.persistent ? a_id : b_id) = v.id;
  REQUIRE(!a_id.empty());
  REQUIRE(!b_id.empty());
  CHECK(first.leaf_bytes.at(a_id) == sizeof(double));
  CHECK(second.leaf_bytes.at(a_id) == sizeof(double));
  CHECK(second.leaf_bytes.at(b_id) == sizeof(double));
  CHECK(second.footprint.count(a_id) == 0);
  CHECK(second.size.count(a_id) == 0);
  // the product is volatile: built again, not seeded
  CHECK(second.builds.size() == 1);
}

// ===========================================================================
// A doublet loop over a Kramers-union index, in the dry run: the regime
// declares the union occupied space i a doublet space
// (SizeRegime::doublet_spaces), so the dry-run ops declare it a doublet axis
// (BackendArrayOps::axis_doublet_shift). A batch is a block [lo, hi) of the
// up half, i↑, and a slice along it joins that block with its partner block
// of the down half: extent 2 (hi - lo), lobound lo; a value assembled over
// the loop is covered by the blocks of the up half. The two roots
// R{i_2;a_7} = p{i_2;i↑_1} q{i↑_1;a↑_5} r{a↑_5;a_7} and its time-reversal
// family member over i↓/a↓ are batched over i_2 (an external loop opened
// at the roots), in blocks of 4 elements of i, 2 doublets: 2 batches of the
// half 4.
// ===========================================================================
TEST_CASE("ordered executor: a doublet loop over a Kramers-union index",
          "[ordered-executor][kramers-flip][doublet]") {
  auto lax_braket = sequant::tests::scoped_lax_braket_pairing();
  using sequant::Index;
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;
  using sequant::eval::dryrun::ResultDryRun;
  using Node = EvalNodeDryRun;

  // both Kramers flavours of the occupied and of the virtual space, their
  // unions i and a; the leaves oriented as the intermediates are (@p fold)
  // or not
  auto isr =
      sequant::mbpt::make_min_sr_spaces(sequant::mbpt::SpinConvention::None);
  sequant::mbpt::add_fermi_spin(*isr);
  sequant::mbpt::add_df_spaces(isr);
  auto const context_of = [isr](bool fold) {
    auto ctx = sequant::get_default_context_snapshot();
    ctx.set_first_dummy_index_ordinal(1000000);
    ctx.set(isr);
    ctx.set(sequant::CanonicalizeOptions{
        .fold_kramers_eval_leaves =
            fold ? sequant::CanonicalizeOptions::FoldKramersEvalLeaves::Yes
                 : sequant::CanonicalizeOptions::FoldKramersEvalLeaves::No});
    return ctx;
  };
  auto ctx_resetter = sequant::set_scoped_default_context(context_of(true));

  sequant::eval::dryrun::SizeRegime plain;
  plain.space_extent = {{L"i\x2191", 4u}, {L"i\x2193", 4u}, {L"i", 8u},
                        {L"a\x2191", 3u}, {L"a\x2193", 3u}, {L"a", 6u},
                        {L"\x39a", 5u}};
  auto declared = plain;
  declared.doublet_spaces = {L"i"};
  auto const cm_plain =
      std::make_shared<sequant::eval::dryrun::CostModel const>(plain);
  auto const cm =
      std::make_shared<sequant::eval::dryrun::CostModel const>(declared);
  auto const aops_plain =
      sequant::eval::dryrun::make_dryrun_array_ops(cm_plain);
  auto const aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);
  Index const i2(L"i_2"), a7(L"a_7");
  using batches_t =
      sequant::container::svector<std::pair<std::size_t, std::size_t>>;

  SECTION("the doublet axis and its batches") {
    CHECK(aops.doublet_shift(i2) == 4);
    CHECK(aops.doublet_shift(a7) == 0);
    CHECK(aops.doublet_shift(Index(L"i\x2191_2")) == 0);
    CHECK(aops_plain.doublet_shift(i2) == 0);
    // blocks of the up half, target / 2 doublets each: half / (target / 2)
    // batches
    CHECK(aops.axis_batches(i2, 4) == batches_t{{0, 2}, {2, 4}});
    CHECK(aops.axis_batches(i2, 8) == batches_t{{0, 4}});
    CHECK(aops.axis_batches(i2, 6) == batches_t{{0, 3}, {3, 4}});
    CHECK(aops.axis_batches(i2, 1) ==
          batches_t{{0, 1}, {1, 2}, {2, 3}, {3, 4}});
    CHECK(aops_plain.axis_batches(i2, 4) == batches_t{{0, 4}, {4, 8}});
    // a recorded partition of the space is one of whole doublet blocks
    auto partitioned = declared;
    partitioned.space_slice_extents[L"i"] = {6, 2};
    auto const cm_part =
        std::make_shared<sequant::eval::dryrun::CostModel const>(partitioned);
    CHECK(sequant::eval::dryrun::make_dryrun_array_ops(cm_part).axis_batches(
              i2, 4) == batches_t{{0, 3}, {3, 4}});
  }

  SECTION("a doublet slice and its write-back") {
    auto const whole = sequant::eval::dryrun::make_dryrun_result({i2, a7}, cm);
    auto const s = whole->slice_mode_doublet(0, 1, 3, 4);
    auto const& t = s->as<ResultDryRun>();
    CHECK(t.overrides().at(0) == 4);
    CHECK(t.lobounds().at(0) == 1);
    CHECK(s->size_in_bytes() * 2 == whole->size_in_bytes());
    // assembled from the doublet blocks of the batches: covered by the up
    // half, the whole extent
    auto dest = sequant::eval::dryrun::make_dryrun_result({i2, a7}, cm);
    for (auto const& [lo, hi] : aops.axis_batches(i2, 4))
      dest->write_into_slice_doublet(*whole->slice_mode_doublet(0, lo, hi, 4),
                                     0, lo, hi, 4);
    auto const& d = dest->as<ResultDryRun>();
    CHECK(d.assembled_range(0) == std::pair<std::size_t, std::size_t>{0, 4});
    CHECK(d.overrides().at(0) == 8);
    CHECK(dest->size_in_bytes() == whole->size_in_bytes());
    // a block of another extent, and a gap, are refused
    auto gapped = sequant::eval::dryrun::make_dryrun_result({i2, a7}, cm);
    CHECK_THROWS(gapped->write_into_slice_doublet(
        *whole->slice_mode_doublet(0, 0, 1, 4), 0, 0, 2, 4));
    gapped->write_into_slice_doublet(*whole->slice_mode_doublet(0, 0, 1, 4), 0,
                                     0, 1, 4);
    CHECK_THROWS(gapped->write_into_slice_doublet(
        *whole->slice_mode_doublet(0, 2, 3, 4), 0, 2, 3, 4));
  }

  SECTION("an ordered run") {
    // every leaf time-reversal symmetric
    auto mk = [](std::wstring const& lbl, Index const& b, Index const& k) {
      return sequant::ex<sequant::Tensor>(
          lbl, sequant::bra{b}, sequant::ket{k}, sequant::Symmetry::Nonsymm,
          sequant::BraKetSymmetry::Nonsymm, sequant::ColumnSymmetry::Nonsymm,
          sequant::KramersSymmetry::TimeReversal);
    };
    auto const root = [&](std::wstring const& f, std::wstring const& r) {
      Index const i1(L"i" + f + L"_1"), a5(L"a" + f + L"_5");
      auto const keep = sequant::Product::Flatten::No;
      auto const V = sequant::ex<sequant::Product>(
          sequant::ExprPtrList{mk(L"p", i2, i1), mk(L"q", i1, a5)}, keep);
      return sequant::ResultExpr{
          sequant::Tensor(L"R", sequant::bra{i2}, sequant::ket{a7}),
          sequant::ex<sequant::Product>(sequant::ExprPtrList{V, mk(r, a5, a7)},
                                        keep)};
    };
    // the roots, every product carrying i_2 sliced on it, the roots opening
    // the loop
    auto const forest_of = [&](bool fold) {
      auto scope = sequant::set_scoped_default_context(context_of(fold));
      std::vector<Node> forest;
      for (auto const& [f, r] :
           {std::pair{L"\x2191", L"r"}, std::pair{L"\x2193", L"s"}}) {
        auto const res = root(f, r);
        sequant::BinarizationOptions opts{.kramers_fold_intermediates = fold};
        sequant::container::vector<sequant::NodeBatchAnnotation> axes;
        auto walk = [&](auto&& self, Node const& n) -> void {
          if (n.leaf()) return;
          self(self, n.left());
          self(self, n.right());
          sequant::NodeBatchAnnotation a;
          if (sequant::index_position(n, i2))
            a.axes.push_back({i2, sequant::BatchModeType::External});
          axes.push_back(std::move(a));
        };
        walk(walk, sequant::binarize<EvalExprDryRun>(res, opts));
        REQUIRE(axes.size() == 2);
        axes.back().opened_here = axes.back().axes;
        opts.node_batch_axes = axes;
        forest.push_back(sequant::binarize<EvalExprDryRun>(res, opts));
      }
      return forest;
    };
    sequant::BatchPolicy policy;
    policy.is_batchable_contracted_index = [](Index const&) { return false; };
    policy.is_batchable_external_index = [](Index const& ix) {
      return ix.space().base_key() == L"i";
    };
    policy.batch_target_size = [](Index const&) -> std::size_t { return 4; };
    std::function<std::size_t(Index const&)> const target =
        [](Index const&) -> std::size_t { return 4; };

    struct Run {
      std::size_t peak = 0;
      std::size_t n_batches = 0;
      /// the live entries of the samples in which the first root's value is
      /// alive as a per-batch partial, a slice along i_2 of half its extent
      /// (4 of 8 elements: 2 doublets) or of a quarter (an up block alone)
      std::size_t r_half = 0, r_quarter = 0;
      sequant::ResultPtr result;
    };
    // the ordered run of @p forest with the ops of @p cost
    auto const run =
        [&](std::vector<Node> const& forest,
            std::shared_ptr<sequant::eval::dryrun::CostModel const> const&
                cost) {
          auto const rich =
              sequant::eval::compute_dag_boulevard(forest, *cost, target);
          auto const legality =
              sequant::eval::analyze_legality(rich, forest, policy);
          auto const ordered = sequant::eval::build_ordered_schedule(
              rich, legality, policy, std::initializer_list<std::wstring>{});
          REQUIRE(sequant::eval::well_formed(ordered));
          auto const ops = sequant::eval::dryrun::make_dryrun_array_ops(cost);
          Run out;
          // the loop over i
          sequant::eval::ScopeBlock const* loop = nullptr;
          for (auto const& s : ordered.root.steps)
            if (auto const* b =
                    std::get_if<sequant::eval::ScopeBlock>(&s.value))
              if (b->axis.space().base_key() == L"i") loop = b;
          REQUIRE(loop);
          out.n_batches = sequant::eval::detail::ordered_n_batches_by_loop(
              ordered, target, &ops)(loop->level.key());
          auto const& R = forest[0];
          REQUIRE(sequant::index_position(R, i2));
          auto const& r_ix = R->canon_indices();
          std::size_t const r_bytes =
              sequant::eval::dryrun::make_dryrun_result(
                  sequant::container::svector<Index>(r_ix.begin(), r_ix.end()),
                  cost)
                  ->size_in_bytes();
          sequant::eval::PeakMonitor mon;
          mon.on_sample =
              [&](std::size_t, std::size_t,
                  std::vector<sequant::eval::PeakLiveEntry> const& live) {
                for (auto const& e : live)
                  if (e.hash == R->hash_value()) {
                    if (2 * e.bytes == r_bytes) ++out.r_half;
                    if (4 * e.bytes == r_bytes) ++out.r_quarter;
                  }
              };
          auto cache = sequant::cache_manager(forest);
          cache.set_array_ops(&ops);
          cache.set_peak_monitor(&mon);
          auto& logger = sequant::Logger::instance();
          auto const prev_level = logger.eval.level;
          auto* const prev_stream = logger.eval.stream;
          std::ostringstream trace_os;
          logger.eval.level = 1;  // arms the per-op working-set samples
          logger.eval.stream = &trace_os;
          try {
            out.result =
                sequant::eval::evaluate_ordered_schedule<sequant::Trace::On>(
                    forest, ordered, rich, forest[0]->annot(),
                    sequant::eval::dryrun::DryRunLeafEvaluator{cost}, cache,
                    target);
          } catch (...) {
            logger.eval.level = prev_level;
            logger.eval.stream = prev_stream;
            throw;
          }
          logger.eval.level = prev_level;
          logger.eval.stream = prev_stream;
          out.peak = mon.hwmark_bytes;
          return out;
        };

    // without the time-reversal identity, the doublet blocks and the
    // contiguous blocks of 4 elements are the same sizes: the same batch
    // count, the same metered peak
    auto const off = forest_of(false);
    auto const doublet = run(off, cm);
    auto const contiguous = run(off, cm_plain);
    CHECK(doublet.n_batches == 2);
    CHECK(contiguous.n_batches == 2);
    CHECK(doublet.r_half > 0);
    CHECK(doublet.r_quarter == 0);
    CHECK(doublet.peak > 0);
    CHECK(doublet.peak == contiguous.peak);
    // the result is assembled whole
    REQUIRE(doublet.result);
    CHECK(doublet.result->size_in_bytes() ==
          contiguous.result->size_in_bytes());

    // with the identity, the member reads the family's value as its image
    // inside the loop: a doublet block is the image of a block, a contiguous
    // block is refused
    auto const on = forest_of(true);
    REQUIRE(on[0].left()->hash_value() == on[1].left()->hash_value());
    REQUIRE(on[0].left()->canon_transform().time_reversed.has_value() !=
            on[1].left()->canon_transform().time_reversed.has_value());
    auto const folded = run(on, cm);
    CHECK(folded.n_batches == 2);
    CHECK(folded.r_half > 0);
    CHECK(folded.r_quarter == 0);
    CHECK(folded.peak > 0);
    CHECK_THROWS_AS(run(on, cm_plain), sequant::SlicedTimeReversalImage);
  }
}
