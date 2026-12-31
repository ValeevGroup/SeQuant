// Pins the
// OrderedSchedule IR (SeQuant/core/eval/ordered_schedule.hpp) -- an ORDERED
// tree of loop blocks and build steps -- plus its well_formed structural
// sanity check. No sequencer/executor here.
//
// The "[ordered-schedule]" water-20 acceptance test below pins
// build_ordered_schedule -- the deterministic sequencer that lowers the
// LegalitySchedule + the RichSchedule into an OrderedSchedule for the
// NON-SPLIT case.

#include "catch2_sequant.hpp"
#include "csv_test_utils.hpp"

#include <SeQuant/core/batch_policy.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/eval/backends/dryrun/cost_model_object.hpp>
#include <SeQuant/core/eval/backends/dryrun/eval_expr.hpp>
#include <SeQuant/core/eval/backends/dryrun/size_regime.hpp>

#include <SeQuant/core/eval/cell_table_builder.hpp>
#include <SeQuant/core/eval/eval.hpp>
#include <SeQuant/core/eval/eval_expr.hpp>
#include <SeQuant/core/eval/legality.hpp>
#include <SeQuant/core/eval/lifetime_mask.hpp>
#include <SeQuant/core/eval/ordered_executor.hpp>
#include <SeQuant/core/eval/ordered_schedule.hpp>
#include <SeQuant/core/eval/peak_profile.hpp>
#include <SeQuant/core/eval/release_plan.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/optimize/optimize.hpp>
#include <SeQuant/core/optimize/options.hpp>
#include <SeQuant/core/runtime.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/domain/mbpt/convention.hpp>
#include <SeQuant/domain/mbpt/space_qns.hpp>  // mbpt::Spin
#include "csv_size_fixtures.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <numeric>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <variant>
#include <vector>

using sequant::Index;
using sequant::eval::BuildStep;
using sequant::eval::OrderedSchedule;
using sequant::eval::OutputKind;
using sequant::eval::ScopeBlock;
using sequant::eval::Step;
using sequant::eval::well_formed;

TEST_CASE("well-formed-accepts-root-loop", "[ordered-schedule]") {
  Index const i1{L"i_1"};

  // value_id 1 is the per-iteration transient built inside the loop; value_id
  // 2 is the DISTINCT accumulator that the block's own AccumulateSum output
  // entry produces on close (its single production site IS that output
  // entry, not a BuildStep) -- giving both the same id would double-produce
  // value_id 1 (once as a BuildStep, again as an output), which the
  // single-producer invariant below correctly rejects.
  ScopeBlock child;
  child.axis = i1;
  child.latitude_ordinal = 0;
  child.steps.push_back(Step{BuildStep{1}});
  child.outputs.push_back({2, OutputKind::AccumulateSum});

  OrderedSchedule sched;
  sched.root.steps.push_back(Step{BuildStep{0}});
  sched.root.steps.push_back(Step{std::move(child)});
  sched.num_values = 3;

  CHECK(well_formed(sched));
}

// Non-innermost forced split: fork_subchain partitions an already-built
// inner sub-chain into a producer-side and a consumer-side copy by an
// in_consumer(value_id) predicate. A BuildStep goes wholly to one side; a
// nested loop block is forked (duplicated across both sides when its steps
// straddle the partition), with its steps and escape outputs partitioned and a
// side kept only when it has surviving steps.
TEST_CASE("fork_subchain forks an inner sub-chain by consumer-pass membership",
          "[ordered-schedule][fork]") {
  Index const ax{L"i_1"};

  // Inner sub-chain: BuildStep{0}, a nested Κ-loop whose two builds straddle
  // the split (1 producer, 2 consumer) and whose two AccumulateSum outputs
  // likewise straddle it (3 producer, 4 consumer), then BuildStep{5}.
  ScopeBlock inner;
  inner.axis = ax;
  inner.latitude_ordinal = 0;
  inner.kind = sequant::BatchModeType::Contracted;
  inner.steps.push_back(Step{BuildStep{1}});
  inner.steps.push_back(Step{BuildStep{2}});
  inner.outputs.push_back({3, OutputKind::AccumulateSum});
  inner.outputs.push_back({4, OutputKind::AccumulateSum});

  sequant::container::vector<Step> steps;
  steps.push_back(Step{BuildStep{0}});
  steps.push_back(Step{std::move(inner)});
  steps.push_back(Step{BuildStep{5}});

  // consumer side = {2, 4, 5}; producer side = {0, 1, 3}.
  std::function<bool(std::size_t)> const in_consumer = [](std::size_t v) {
    return v == 2 || v == 4 || v == 5;
  };

  auto const forked = sequant::eval::detail::fork_subchain(steps, in_consumer);

  auto const build_id = [](Step const& s) {
    return std::get<BuildStep>(s.value).value_id;
  };

  // Producer: BuildStep{0}, then a Κ-loop copy holding only BuildStep{1} and
  // its AccumulateSum output {3}.
  REQUIRE(forked.producer.size() == 2);
  CHECK(build_id(forked.producer[0]) == 0);
  auto const& p_loop = std::get<ScopeBlock>(forked.producer[1].value);
  CHECK(p_loop.axis == ax);
  CHECK(p_loop.latitude_ordinal == 0);
  REQUIRE(p_loop.steps.size() == 1);
  CHECK(build_id(p_loop.steps[0]) == 1);
  REQUIRE(p_loop.outputs.size() == 1);
  CHECK(p_loop.outputs[0].first == 3);

  // Consumer: a Κ-loop copy holding only BuildStep{2} and its output {4}, then
  // BuildStep{5}. Order among the surviving steps is preserved.
  REQUIRE(forked.consumer.size() == 2);
  auto const& c_loop = std::get<ScopeBlock>(forked.consumer[0].value);
  CHECK(c_loop.axis == ax);
  REQUIRE(c_loop.steps.size() == 1);
  CHECK(build_id(c_loop.steps[0]) == 2);
  REQUIRE(c_loop.outputs.size() == 1);
  CHECK(c_loop.outputs[0].first == 4);
  CHECK(build_id(forked.consumer[1]) == 5);
}

// A nested loop that lands entirely on one side is copied whole to that side
// and NOT emitted (empty) on the other.
TEST_CASE("fork_subchain drops the empty side of a one-sided nested loop",
          "[ordered-schedule][fork]") {
  Index const ax{L"i_1"};

  ScopeBlock inner;
  inner.axis = ax;
  inner.steps.push_back(Step{BuildStep{1}});
  inner.steps.push_back(Step{BuildStep{2}});
  inner.outputs.push_back({3, OutputKind::AccumulateSum});

  sequant::container::vector<Step> steps;
  steps.push_back(Step{std::move(inner)});

  // Whole nested loop is producer-side.
  std::function<bool(std::size_t)> const in_consumer = [](std::size_t) {
    return false;
  };

  auto const forked = sequant::eval::detail::fork_subchain(steps, in_consumer);

  REQUIRE(forked.producer.size() == 1);
  auto const& p_loop = std::get<ScopeBlock>(forked.producer[0].value);
  CHECK(p_loop.steps.size() == 2);
  CHECK(p_loop.outputs.size() == 1);
  CHECK(forked.consumer.empty());  // empty side dropped, no stranded output
}

// Multi-level escape chain: a value that reduces an inner axis AND is
// carried on an outer one escapes at BOTH -- AccumulateSum at the inner block,
// AccumulateScatter at the outer block. well_formed accepts the same value_id
// escaping at two blocks WHEN they nest (inner is a descendant of outer).
TEST_CASE("well_formed accepts a nested multi-level escape chain",
          "[ordered-schedule][escape-chain]") {
  Index const outer{L"i_1"};
  Index const inner{L"i_2"};

  // value_id 2 escapes: AccumulateSum on the inner block's close (partial ->
  // accumulator), then AccumulateScatter on the outer block's close (-> full).
  ScopeBlock inner_block;
  inner_block.axis = inner;
  inner_block.latitude_ordinal = 0;
  inner_block.steps.push_back(Step{BuildStep{1}});  // per-iteration partial
  inner_block.outputs.push_back({2, OutputKind::AccumulateSum});

  ScopeBlock outer_block;
  outer_block.axis = outer;
  outer_block.latitude_ordinal = 0;
  outer_block.steps.push_back(Step{std::move(inner_block)});
  outer_block.outputs.push_back({2, OutputKind::AccumulateScatter});

  OrderedSchedule sched;
  sched.root.steps.push_back(Step{std::move(outer_block)});
  sched.num_values = 3;

  CHECK(well_formed(sched));
}

// The same value escaping at two UNRELATED (sibling) blocks is NOT a chain --
// it is duplicate production, rejected.
TEST_CASE("well_formed rejects the same escape in two sibling blocks",
          "[ordered-schedule][escape-chain]") {
  Index const ax{L"i_2"};

  ScopeBlock a;
  a.axis = ax;
  a.latitude_ordinal = 0;
  a.steps.push_back(Step{BuildStep{1}});
  a.outputs.push_back({2, OutputKind::AccumulateSum});

  ScopeBlock b;
  b.axis = ax;
  b.latitude_ordinal =
      1;  // distinct ordinal: passes the same-axis-sibling ordinal check
  b.steps.push_back(Step{BuildStep{3}});
  b.outputs.push_back({2, OutputKind::AccumulateScatter});  // same value_id 2

  OrderedSchedule sched;
  sched.root.steps.push_back(Step{std::move(a)});
  sched.root.steps.push_back(Step{std::move(b)});
  sched.num_values = 4;

  CHECK_FALSE(well_formed(sched));
}

TEST_CASE("well_formed rejects an out-of-range BuildStep::value_id",
          "[ordered-schedule]") {
  OrderedSchedule sched;
  sched.root.steps.push_back(Step{BuildStep{5}});
  sched.num_values = 1;  // value_id 5 is out of range

  CHECK_FALSE(well_formed(sched));
}

TEST_CASE(
    "well_formed rejects duplicate ordinals among same-axis sibling blocks",
    "[ordered-schedule]") {
  Index const i1{L"i_1"};
  Index const i2{L"i_2"};  // same TYPE ("i") as i1, different physical label

  ScopeBlock child_a;
  child_a.axis = i1;
  child_a.latitude_ordinal = 0;
  child_a.steps.push_back(Step{BuildStep{0}});

  ScopeBlock child_b;
  child_b.axis = i2;
  child_b.latitude_ordinal =
      0;  // duplicate ordinal at the same axis TYPE as child_a
  child_b.steps.push_back(Step{BuildStep{1}});

  OrderedSchedule sched;
  sched.root.steps.push_back(Step{std::move(child_a)});
  sched.root.steps.push_back(Step{std::move(child_b)});
  sched.num_values = 2;

  CHECK_FALSE(well_formed(sched));
}

TEST_CASE("well_formed rejects an out-of-range output value_id",
          "[ordered-schedule]") {
  ScopeBlock child;
  child.axis = Index{L"i_1"};
  child.outputs.push_back({7, OutputKind::AccumulateScatter});

  OrderedSchedule sched;
  sched.root.steps.push_back(Step{std::move(child)});
  sched.num_values = 1;  // output value_id 7 is out of range

  CHECK_FALSE(well_formed(sched));
}

TEST_CASE("well-formed-rejects-double-producer", "[ordered-schedule]") {
  // Single-producer (SSA-like) invariant, checked WHOLE-SCHEDULE (not just
  // within one block): value_id 0 is built directly at the root AND is also
  // claimed as the accumulated output of an unrelated child loop -- two
  // production sites for the same value_id, which is never legal regardless
  // of how far apart in the tree they sit.
  ScopeBlock child;
  child.axis = Index{L"i_1"};
  child.outputs.push_back({0, OutputKind::AccumulateSum});

  OrderedSchedule sched;
  sched.root.steps.push_back(Step{BuildStep{0}});
  sched.root.steps.push_back(Step{std::move(child)});
  sched.num_values = 1;

  CHECK_FALSE(well_formed(sched));
}

// ===========================================================================
// build_ordered_schedule, validated on the real water-20 CSV-CCSD
// doubles residual (DF/aux-only batching) -- the exact fixture test_legality.
// cpp's "classify_axis / analyze_legality: four-way axis classification on
// the water-20 aux-only residual" test already exercises (same recipe,
// duplicated under an `orderedsched_` prefix per that file's own convention:
// no shared test header exists for these DryRun fixtures, and same-named
// anonymous-namespace helpers would collide under CMake UNITY_BUILD grouping).
// ===========================================================================

namespace {

std::string orderedsched_witness_slurp(std::string const& path) {
  std::ifstream in(path);
  std::stringstream ss;
  ss << in.rdbuf();
  return ss.str();
}

// Problem size, provenance and occupancy adjustment: csv_size_fixtures.hpp.
using OrderedSchedWater20ProblemSize =
    sequant::tests::csv_sizes::CsvProblemSize;
inline constexpr auto const& kOrderedSchedWater20_pVDZF12 =
    sequant::tests::csv_sizes::kWater20_pVDZF12;

sequant::eval::dryrun::SizeRegime orderedsched_witness_df_regime(
    OrderedSchedWater20ProblemSize const& p) {
  return sequant::tests::csv_sizes::df_size_regime(p);
}

sequant::ExprPtr orderedsched_witness_flatten_product(
    sequant::ExprPtr const& e) {
  if (!e->is<sequant::Product>()) return e;
  auto const& p = e->as<sequant::Product>();
  return sequant::ex<sequant::Product>(p.scalar(), p.factors(),
                                       sequant::Product::Flatten::Yes);
}

// Recursively count how many BuildStep/child-ScopeBlock steps sit inside
// `block`'s OWN steps list before the first step whose ScopeBlock axis TYPE
// is `axis_key` -- used to confirm relative ORDER (not just presence) among
// a block's steps.
std::optional<std::size_t> orderedsched_index_of_child_block(
    ScopeBlock const& block, std::wstring const& axis_key) {
  for (std::size_t i = 0; i < block.steps.size(); ++i) {
    if (auto const* child = std::get_if<ScopeBlock>(&block.steps[i].value))
      if (child->axis.basis().base_key() == axis_key) return i;
  }
  return std::nullopt;
}

}  // namespace

// ===========================================================================
// A single scalar sort key can place a child
// block BEFORE every value that reads its output (the direction water-20
// above already exercises), but it has NO corresponding guarantee that the
// block sorts AFTER every value ITS OWN content reads as an input -- water-
// 20's {Κ} block happens to be leaf-only, so that direction was never
// stressed. This is a small HAND-BUILT fixture (its helpers prefixed
// distinctly to avoid a UNITY_BUILD anonymous-namespace collision) exercising
// BOTH directions in one forest:
//   R{a_1;a_2}          -- Κ-INDEPENDENT leaf: carries/contracts no Κ at its
//                          own node, so it is ROOT-homed even though it sits
//                          structurally under a realized Κ loop.
//   G{Κ_1;a_1}, H{Κ_1;a_3} -- Κ-carrying leaves, lockstep with the enclosing
//                          Κ loop -> LoopLocal (BuildStep's inside {Κ}).
//   V{Κ_1;a_2} = G * R  -- Κ-local (LoopLocal): DIRECTLY READS R, the
//                          root-homed leaf above -- the "block follows its
//                          own input" direction.
//   W{a_2;a_3} = V * H, with Κ realized AT W (node_slice_mask) -- contracts Κ_1
//                          at its own node -> Reduction, AccumulateSum
//                          output of {Κ}.
//   Z{a_2;a_3}          -- unrelated Κ-free leaf, root-homed.
//   Top = W * Z          -- Κ-free at its own node (LoopInvariant) -> a
//                          root-level BuildStep that READS W, the {Κ}
//                          block's own output -- the "block precedes its
//                          consumer" direction (water-20's own shape).
// Expected root order: R (and G's/H's/Z's placement is unconstrained by any
// edge) before {Κ}, and {Κ} before Top.
// ===========================================================================

namespace {

sequant::EvalExpr orderedsched_eval_tensor(std::string_view tensor) {
  auto expr = sequant::deserialize<sequant::ExprPtr>(std::string(tensor));
  REQUIRE(static_cast<bool>(expr));
  return sequant::EvalExpr{expr->as<sequant::Tensor>()};
}

sequant::EvalNode<sequant::EvalExpr> orderedsched_leaf(
    std::string_view tensor) {
  return sequant::EvalNode<sequant::EvalExpr>{orderedsched_eval_tensor(tensor)};
}

// An internal node whose own result is `result`'s signature, formed as the
// PRODUCT of `l` and `r` (op_type stamped Product via EvalOpSetter, needed
// for contracted_indices()/is_product() -- build_site_of/analyze_legality
// consult them).
sequant::EvalNode<sequant::EvalExpr> orderedsched_inode(
    std::string_view result, sequant::EvalNode<sequant::EvalExpr> l,
    sequant::EvalNode<sequant::EvalExpr> r) {
  sequant::EvalExpr data = orderedsched_eval_tensor(result);
  sequant::EvalOpSetter{}.set(data, sequant::EvalOp::Product);
  return sequant::EvalNode<sequant::EvalExpr>{std::move(data), std::move(l),
                                              std::move(r)};
}

}  // namespace

// ===========================================================================
// A batched reduction always owns a
// loop identity, even when EVERY operand of the contraction is an INPUT --
// a leaf, or (as here) a value that is never itself home-sliced on the
// reduced mode -- so there is no home-sliced child for compute_dag_boulevard
// to union a loop component through. P{;a_9} = A{i_1;} * B{;i_1} contracts i_1
// at its own node (node_slice_mask stamped Contracted); A and B are LEAVES,
// so neither is ever home-sliced (stamp_lifetime_masks never stamps a leaf's
// sliced_modes -- see lifetime_mask.hpp's "leaves are not stamped"). Before
// the fix, compute_dag_boulevard's union-find seeded a reduction_node ONLY
// from a home-sliced child's edge, so this shape never got a component: P's
// occurrences carried no reduced_slot for i_1, fusion_slot(P, i_1) returned
// -1, and build_ordered_schedule's escape placement guessed loop_slot 0 --
// landing the AccumulateSum escape in whatever nest happened to own slot 0
// rather than the loop A/B are actually read under, so the per-batch read of
// A and B was never sliced on i_1 (every batch contracted the FULL leaf, and
// the sum over n batches overcounted P by n).
// ===========================================================================
TEST_CASE("boulevard-reduction-loop-identity",
          "[ordered-schedule][cell_table]") {
  Index const i1{L"i_1"};

  auto A = orderedsched_leaf("A{i_1;}");
  auto B = orderedsched_leaf("B{;i_1}");
  // a_9 is an inert filler free index (EvalExpr's Tensor ctor requires a
  // non-empty index list); it is never batchable, so it plays no role below.
  auto P = orderedsched_inode("P{;a_9}", A, B);  // contracts i_1
  P->set_node_slice_mask({{i1, sequant::BatchModeType::Contracted}});
  P->set_batch_loops_opened_here({{i1, sequant::BatchModeType::Contracted}});

  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = [](Index const& ix) {
    return ix.basis().base_key() == L"i";
  };

  sequant::eval::dryrun::SizeRegime regime;
  regime.space_extent = {{L"i", 6u}};
  auto cm = std::make_shared<sequant::eval::dryrun::CostModel const>(regime);

  std::vector<sequant::EvalNode<sequant::EvalExpr>> forest{P};
  auto const block_of = [](Index const&) -> std::size_t { return 3; };
  auto rich = sequant::eval::compute_dag_boulevard(forest, *cm, block_of);
  REQUIRE(rich.cells.size() == 3);  // A, B, P

  auto const value_id_of = [&](std::string_view tensor) -> std::size_t {
    auto const hash = orderedsched_eval_tensor(tensor).hash_value();
    auto const it =
        std::find_if(rich.cells.begin(), rich.cells.end(),
                     [&](auto const& vc) { return vc.hash == hash; });
    REQUIRE(it != rich.cells.end());
    return it->value_id;
  };
  std::size_t const a_id = value_id_of("A{i_1;}");
  std::size_t const b_id = value_id_of("B{;i_1}");
  std::size_t const p_id = value_id_of("P{;a_9}");

  // Fix item 1: P's occurrence must carry a reduced_slot entry for i_1 -- a
  // real component, numbered, even though neither A nor B was ever
  // home-sliced to union it through.
  REQUIRE(!rich.cells[p_id].occurrences.empty());
  auto const& p_occ = rich.cells[p_id].occurrences.front();
  auto const rs_it =
      std::find_if(p_occ.reduced_slot.begin(), p_occ.reduced_slot.end(),
                   [&](auto const& e) { return e.first == i1; });
  REQUIRE(rs_it != p_occ.reduced_slot.end());
  CHECK(rs_it->second >= 0);

  auto const legality = sequant::eval::analyze_legality(rich, forest, policy);
  REQUIRE(legality.cells.size() == rich.cells.size());

  // Fix item 2: build_ordered_schedule must NOT throw (fusion_slot resolves
  // now that reduced_slot is stamped) and places P as a single AccumulateSum
  // output of the {i} block, with no BuildStep anywhere (single production
  // site: the escape itself).
  sequant::eval::OrderedSchedule sched;
  REQUIRE_NOTHROW(sched = sequant::eval::build_ordered_schedule(
                      rich, legality, policy, {L"i"}));
  REQUIRE(well_formed(sched));

  auto const i_child_idx = orderedsched_index_of_child_block(sched.root, L"i");
  REQUIRE(i_child_idx.has_value());
  ScopeBlock const& i_block =
      std::get<ScopeBlock>(sched.root.steps[*i_child_idx].value);
  CHECK(i_block.axis.basis().base_key() == L"i");

  auto const p_out_it =
      std::find_if(i_block.outputs.begin(), i_block.outputs.end(),
                   [&](auto const& out) { return out.first == p_id; });
  REQUIRE(p_out_it != i_block.outputs.end());
  CHECK(p_out_it->second == OutputKind::AccumulateSum);

  // Exactly one AccumulateSum escape for P anywhere in the schedule (its only
  // production site).
  std::size_t p_sum_outputs = 0;
  std::function<void(ScopeBlock const&)> count_p = [&](ScopeBlock const& b) {
    for (auto const& [ovid, okind] : b.outputs)
      if (ovid == p_id && okind == OutputKind::AccumulateSum) ++p_sum_outputs;
    for (auto const& st : b.steps)
      if (auto const* child = std::get_if<ScopeBlock>(&st.value))
        count_p(*child);
  };
  count_p(sched.root);
  CHECK(p_sum_outputs == 1);

  // Fix item 3 (the actual overcounting bug): the cell table's Read of A and
  // of B, as operands of P's (synthesized) Build cell inside the {i} block,
  // must each carry a NON-EMPTY slice on i_1 -- each batch of the i-loop
  // reads only that batch's block of the leaf. An empty slice there is
  // exactly the pre-fix overcounting shape: the same FULL leaf read every
  // batch, summed n times instead of once.
  auto const sma = sequant::eval::compute_sliced_mode_assignment(sched, rich);
  auto const g = sequant::eval::detail::ordered_schedule_dep_graph(rich);
  sequant::eval::CellTableInputs in;
  in.ordered = &sched;
  in.rich = &rich;
  in.sliced = &sma;
  in.sliced_modes_of = [](std::size_t) {
    return sequant::container::svector<Index>{};
  };
  in.volatile_of = [](std::size_t) { return false; };
  in.operands_of = [&](std::size_t vid) {
    auto const it = g.depends_on.find(vid);
    return it == g.depends_on.end() ? sequant::container::svector<std::size_t>{}
                                    : it->second;
  };
  auto const table = sequant::eval::build_cell_table(in);
  auto const violations = sequant::eval::validate_cell_table(table, sched.root);
  CHECK(violations.empty());

  bool a_sliced = false, b_sliced = false;
  for (sequant::eval::Read const& r : table.reads) {
    if (r.operand_value_id == a_id && !r.slice.empty()) a_sliced = true;
    if (r.operand_value_id == b_id && !r.slice.empty()) b_sliced = true;
  }
  CHECK(a_sliced);
  CHECK(b_sliced);
}

// The seeding loop above must be SCOPED to
// modes legality::classify_axis would actually call Reduction for --
// classify_axis reaches Reduction only via its Q1 test (the value carries
// NO index of the SAME SPACE as the contracted mode). A value that
// contracts a batched mode while ALSO carrying another index of that same
// space (e.g. an occ-space contraction inside an occ-carrying result) takes
// the Q2b branch instead (LoopLocal/LoopCarried here, since nothing opens
// an enclosing loop of that space at the root) and must not gain a new
// realized loop depth: it should carry NO reduced_slot and the schedule
// should keep exactly the pre-fix slot-0-fallback shape (an
// AccumulateScatter escape, not a throw -- the throw is Reduction-only).
TEST_CASE("boulevard-no-reduction-identity", "[ordered-schedule]") {
  Index const i1{L"i_1"}, i2{L"i_2"}, i3{L"i_3"};

  // R{i_1;i_2} = A{i_1;i_3} * B{i_3;i_2}, contracting i_3 -- but R carries
  // i_1 AND i_2, both the SAME SPACE ("i") as the contracted i_3. A and B
  // are leaves, so neither is ever home-sliced (same as the companion test
  // above).
  auto A = orderedsched_leaf("A{i_1;i_3}");
  auto B = orderedsched_leaf("B{i_3;i_2}");
  auto R = orderedsched_inode("R{i_1;i_2}", A, B);  // contracts i_3
  R->set_node_slice_mask({{i3, sequant::BatchModeType::Contracted}});
  R->set_batch_loops_opened_here({{i3, sequant::BatchModeType::Contracted}});

  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = [](Index const& ix) {
    return ix.basis().base_key() == L"i";
  };

  sequant::eval::dryrun::SizeRegime regime;
  regime.space_extent = {{L"i", 6u}};
  auto cm = std::make_shared<sequant::eval::dryrun::CostModel const>(regime);

  std::vector<sequant::EvalNode<sequant::EvalExpr>> forest{R};
  auto const block_of = [](Index const&) -> std::size_t { return 3; };
  auto rich = sequant::eval::compute_dag_boulevard(forest, *cm, block_of);
  REQUIRE(rich.cells.size() == 3);  // A, B, R

  auto const value_id_of = [&](std::string_view tensor) -> std::size_t {
    auto const hash = orderedsched_eval_tensor(tensor).hash_value();
    auto const it =
        std::find_if(rich.cells.begin(), rich.cells.end(),
                     [&](auto const& vc) { return vc.hash == hash; });
    REQUIRE(it != rich.cells.end());
    return it->value_id;
  };
  std::size_t const r_id = value_id_of("R{i_1;i_2}");

  // R's occurrence carries a reduced_slot for i_3: the contracted mode owns a
  // loop identity even though R also carries other indices of the same space
  // (roles are per axis; the seeding no longer skips the same-space-carried
  // case).
  REQUIRE(!rich.cells[r_id].occurrences.empty());
  CHECK_FALSE(rich.cells[r_id].occurrences.front().reduced_slot.empty());

  auto const legality = sequant::eval::analyze_legality(rich, forest, policy);
  REQUIRE(legality.cells.size() == rich.cells.size());

  // R's only build-site axis is i_3 itself (the CONTRACTED-at-node test);
  // i_1/i_2 are plain untouched carried "spectator" indices (never in
  // R.sliced_modes(), since nothing opens an "i" loop enclosing the root).
  // Pin the classification directly: i_3 is a Reduction -- decided per axis,
  // the same-space carried i_1/i_2 do not change that.
  auto const r_legality_it = std::find_if(
      legality.cells.begin(), legality.cells.end(), [&](auto const& cl) {
        return cl.hash == sequant::eval::value_key_of(rich.cells[r_id]);
      });
  REQUIRE(r_legality_it != legality.cells.end());
  REQUIRE(r_legality_it->per_axis.size() == 1);
  CHECK(r_legality_it->per_axis.front().axis == i3);
  CHECK(r_legality_it->per_axis.front().role ==
        sequant::eval::LoopRole::Reduction);

  // build_ordered_schedule must NOT throw (the Reduction resolves to the
  // stamped reduced_slot) and places R as an AccumulateSum output.
  sequant::eval::OrderedSchedule sched;
  REQUIRE_NOTHROW(sched = sequant::eval::build_ordered_schedule(
                      rich, legality, policy, {L"i"}));
  REQUIRE(well_formed(sched));

  bool found_sum = false;
  std::function<void(ScopeBlock const&)> find_r = [&](ScopeBlock const& b) {
    for (auto const& [ovid, okind] : b.outputs)
      if (ovid == r_id && okind == OutputKind::AccumulateSum) found_sum = true;
    for (auto const& st : b.steps)
      if (auto const* child = std::get_if<ScopeBlock>(&st.value))
        find_r(*child);
  };
  find_r(sched.root);
  CHECK(found_sum);
}

// The escape-placement throw added alongside
// the seeding fix above. Through the real pipeline a Reduction axis always
// gets a reduced_slot now (that is the whole point of the fix), so this
// shape has to be built by hand: a value V reducing i_1 at its own node
// (Reduction role, no carried position for i_1) whose occurrence's
// reduced_slot is left EMPTY -- no loop identity at all, the exact
// precondition the throw guards, in the style of the existing hand-built
// rejection cases above ("outside its nest", "throws instead of silently
// mis-scheduling").
TEST_CASE("schedule-reduction-no-slot-throws", "[ordered-schedule]") {
  using sequant::eval::LoopRole;
  Index const i1{L"i_1"};

  sequant::eval::RichSchedule rich;
  {
    sequant::eval::ValueCell vc{};
    vc.value_id = 0;
    vc.hash = 8100;
    sequant::eval::OccurrenceRec o{};
    o.point = 0;
    o.consumer_point = 0;  // root
    // carried, loop_slot, and reduced_slot are all left default-empty: V
    // reduces i_1 (per the legality entry below) but has no slot recorded
    // for it anywhere.
    vc.occurrences.push_back(o);
    rich.cells.push_back(std::move(vc));
  }

  sequant::eval::LegalitySchedule legality;
  {
    sequant::eval::CellLegality cl;
    cl.hash = 8100;
    cl.per_axis.push_back({i1, LoopRole::Reduction});
    legality.cells.push_back(cl);
  }

  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = [](Index const& ix) {
    return ix.basis().base_key() == L"i";
  };

  REQUIRE_THROWS_WITH(
      sequant::eval::build_ordered_schedule(rich, legality, policy, {L"i"}),
      Catch::Matchers::ContainsSubstring("no loop identity"));
}

// Non-innermost forced split: a 2-axis fixture with occ
// OUTER and aux INNER. B{;i_3,i_4} = A{;i_3} * A{;i_4} forces the occ split
// (the outer product reads each A across occ-blocks); each A{;i} is itself
// formed by an aux (Κ) contraction, so it is LoopCarried on occ AND Reduction
// on aux -- the multi-level escape (aux sum, occ scatter) plus the
// non-innermost split. Axes are realized by hand-stamping (set_sliced_modes for
// the external occ, set_node_slice_mask Contracted for aux), the same way the
// aux-only fixtures above stamp Κ -- no optimize() run.
namespace {
// Stamp occ as EXTERNAL and aux (Κ) as Contracted in node_slice_mask, sourcing
// the Index identities from the node's OWN canon/contracted indices.
// sliced_modes is then DERIVED by stamp_lifetime_masks (the cross-occurrence
// meet), never hand-set -- that is how the real optimize()->binarize path
// realizes an axis.
void orderedsched_stamp_2axis(sequant::EvalNode<sequant::EvalExpr>& n) {
  using sequant::BatchModeType;
  sequant::container::svector<std::pair<Index, BatchModeType>> stamps;
  for (auto const& ix : n->canon_indices())
    if (ix.basis().base_key() == L"i")
      stamps.push_back({ix, BatchModeType::External});
  for (auto const& ix : sequant::contracted_indices(n))
    if (ix.basis().base_key() == L"Κ")
      stamps.push_back({ix, BatchModeType::Contracted});
  if (!stamps.empty()) n->set_node_slice_mask(stamps);
  // Loop-OPENS (peak_profile builds ectx from these): the aux (Κ) Contracted
  // loop opens at ITS contraction node -- this node, where contracted_indices
  // put it. The occ (i) External loop opens at the ROOT only (added below), not
  // at each carrying node, so it is NOT stamped here.
  sequant::container::svector<std::pair<Index, BatchModeType>> opens;
  for (auto const& [ix, kind] : stamps)
    if (kind == BatchModeType::Contracted) opens.push_back({ix, kind});
  if (!opens.empty()) n->set_batch_loops_opened_here(opens);
}

// Post-order walk stamping every node's node_slice_mask + Contracted opens,
// then the occ (External) loop-open at the ROOT only (external mode is on the
// final result, so the root is its outermost carrier).
void orderedsched_stamp_all(sequant::EvalNode<sequant::EvalExpr>& n) {
  using sequant::BatchModeType;
  std::function<void(sequant::EvalNode<sequant::EvalExpr>&)> post =
      [&](sequant::EvalNode<sequant::EvalExpr>& m) {
        if (!m.leaf()) {
          post(m.left());
          post(m.right());
        }
        orderedsched_stamp_2axis(m);
      };
  post(n);
  sequant::container::svector<std::pair<Index, BatchModeType>> opens(
      n->batch_loops_opened_here().begin(), n->batch_loops_opened_here().end());
  for (auto const& ix : n->canon_indices())
    if (ix.basis().base_key() == L"i")
      opens.push_back({ix, BatchModeType::External});
  n->set_batch_loops_opened_here(opens);
}

sequant::EvalNode<sequant::EvalExpr> orderedsched_2axis_forest_root() {
  auto P3 = orderedsched_leaf("P{Κ_1;i_3}");
  auto Q1 = orderedsched_leaf("Q{;Κ_1}");
  auto A3 =
      orderedsched_inode("A{;i_3}", P3, Q1);  // contracts Κ_1, carries i_3

  auto P4 = orderedsched_leaf("P{Κ_2;i_4}");
  auto Q2 = orderedsched_leaf("Q{;Κ_2}");
  auto A4 =
      orderedsched_inode("A{;i_4}", P4, Q2);  // contracts Κ_2, carries i_4

  auto B = orderedsched_inode("B{;i_3,i_4}", A3, A4);  // outer product on occ
  orderedsched_stamp_all(B);
  return B;
}
}  // namespace

namespace {
///
/// \brief Recurse through every non-root \c ScopeBlock reachable
/// from \p steps (which start at \p depth, the nesting depth of \p steps'
/// OWN blocks -- 1 for the root's direct children, 2 for their children,
/// etc.), asserting each block's \c level mirrors its \c axis/\c ordinal at
/// the correct nesting depth.
///
void orderedsched_check_levels(
    sequant::container::vector<sequant::eval::Step> const& steps,
    std::size_t depth) {
  for (auto const& step : steps) {
    auto const* block = std::get_if<ScopeBlock>(&step.value);
    if (!block) continue;
    CHECK(block->level.space == block->axis.basis().base_key());
    CHECK(block->level.latitude_ordinal == block->latitude_ordinal);
    CHECK(block->level.depth == depth);
    orderedsched_check_levels(block->steps, depth + 1);
  }
}
}  // namespace

TEST_CASE("schedule-block-level", "[ordered-schedule][sp2-noninner]") {
  auto ctx = sequant::get_default_context_snapshot();
  REQUIRE(ctx.index_basis_registry() != nullptr);
  auto ibr = std::make_shared<sequant::IndexBasisRegistry>(
      *ctx.index_basis_registry());
  sequant::mbpt::add_df_spaces(ibr);  // Κ (DF aux)
  ctx.set(ibr);
  auto ctx_resetter = sequant::set_scoped_default_context(std::move(ctx));

  auto B = orderedsched_2axis_forest_root();

  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = [](Index const& ix) {
    return ix.basis().base_key() == L"Κ";
  };
  policy.is_batchable_external_index = [](Index const& ix) {
    return ix.basis().base_key() == L"i";
  };
  policy.batch_spectator_indices = true;

  sequant::eval::dryrun::SizeRegime regime;
  regime.space_extent = {{L"i", 8u}, {L"Κ", 6u}};
  auto cm = std::make_shared<sequant::eval::dryrun::CostModel const>(regime);

  std::vector<sequant::EvalNode<sequant::EvalExpr>> forest{B};
  sequant::eval::stamp_lifetime_masks(forest);
  auto const block_of = [](Index const&) -> std::size_t { return 4; };
  auto rich = sequant::eval::compute_dag_boulevard(forest, *cm, block_of);
  REQUIRE(!rich.cells.empty());

  auto const legality = sequant::eval::analyze_legality(rich, forest, policy);
  REQUIRE(legality.cells.size() == rich.cells.size());

  auto const sched =
      sequant::eval::build_ordered_schedule(rich, legality, policy, {});
  REQUIRE(well_formed(sched));

  // The root block itself is the sentinel (default level{}) -- only its
  // reachable non-root descendants (starting at depth 1) are asserted.
  orderedsched_check_levels(sched.root.steps, /*depth=*/1);

  // Sanity: this fixture actually exercises TWO nesting depths (occ outer at
  // depth 1, aux inner at depth 2) -- confirm the recursion isn't vacuous.
  bool saw_depth_1 = false, saw_depth_2 = false;
  std::function<void(sequant::container::vector<sequant::eval::Step> const&)>
      scan = [&](sequant::container::vector<sequant::eval::Step> const& steps) {
        for (auto const& step : steps) {
          auto const* block = std::get_if<ScopeBlock>(&step.value);
          if (!block) continue;
          if (block->level.depth == 1) saw_depth_1 = true;
          if (block->level.depth == 2) saw_depth_2 = true;
          scan(block->steps);
        }
      };
  scan(sched.root.steps);
  CHECK(saw_depth_1);
  CHECK(saw_depth_2);
}

namespace {

// Record the kind of every loop instance the cells' stamps name, as
// compute_dag_boulevard does from the opens: a stamped carried position is
// an External instance, a reduced_slot entry a Contracted one. The first
// kind recorded for a slot wins (emplace): the boulevard forbids one
// instance with two kinds, but the same-depth fixture below deliberately
// gives a carried mode and a reduced mode one slot to probe the role
// dominance at one depth, and records that instance as External.
void orderedsched_record_loop_kinds(sequant::eval::RichSchedule& rich) {
  for (auto const& vc : rich.cells)
    for (auto const& occ : vc.occurrences) {
      for (std::size_t p = 0; p < occ.loop_slot.size(); ++p)
        if (occ.loop_slot[p] >= 0)
          rich.loop_kind.emplace(
              std::make_pair(std::wstring{occ.carried[p].basis().base_key()},
                             occ.loop_slot[p]),
              sequant::BatchModeType::External);
      for (auto const& [m, slot] : occ.reduced_slot)
        rich.loop_kind.emplace(
            std::make_pair(std::wstring{m.basis().base_key()}, slot),
            sequant::BatchModeType::Contracted);
    }
}

sequant::eval::ValueCell orderedsched_levels_cell(
    std::size_t id, std::size_t hash,
    std::vector<std::pair<std::size_t, std::size_t>> const& occs) {
  sequant::eval::ValueCell vc{};
  vc.value_id = id;
  vc.hash = hash;
  vc.first_use = 0;
  vc.last_use = 0;
  for (auto const& [p, cp] : occs) {
    sequant::eval::OccurrenceRec o{};
    o.point = p;
    o.consumer_point = cp;
    vc.occurrences.push_back(std::move(o));
  }
  return vc;
}

sequant::eval::CellLegality orderedsched_levels_legality(
    std::size_t hash, sequant::eval::LoopRole role) {
  sequant::Index const i{L"i_1"};
  sequant::eval::CellLegality cl;
  cl.hash = hash;
  sequant::eval::AxisClass ac;
  ac.axis = i;
  ac.role = role;
  cl.per_axis.push_back(ac);
  if (role == sequant::eval::LoopRole::LoopCarried)
    cl.forced_split_axes.push_back(i);
  return cl;
}

// forced_split_levels's `inside` predicate for a fixture with no Reduction
// role at all: no Reduction source exists, so it is never consulted; always
// false is the only well-defined answer.
// No reader is produced inside a source's reduced or assembled instance:
// the raw-levels tests below have no such edge, so both predicates are this.
bool orderedsched_never_inside(std::size_t, std::size_t) { return false; }

}  // namespace

// Chain: L0 (carried, no carried operand) -> C1 (carried, reads L0's full
// form) -> C2 (carried, reads C1) -> R (non-carried, reads C2). Passes must
// be 0, 1, 2, 3.
TEST_CASE("forced_split_levels: a carried chain gives consecutive passes",
          "[ordered-schedule][levels]") {
  using sequant::eval::LoopRole;
  sequant::eval::RichSchedule rich;
  // occurrence (point, consumer_point); consumer_point == point is a root
  rich.cells.push_back(orderedsched_levels_cell(0, 1000, {{0, 10}}));   // L0
  rich.cells.push_back(orderedsched_levels_cell(1, 1001, {{10, 20}}));  // C1
  rich.cells.push_back(orderedsched_levels_cell(2, 1002, {{20, 30}}));  // C2
  rich.cells.push_back(orderedsched_levels_cell(3, 1003, {{30, 30}}));  // R
  sequant::eval::LegalitySchedule legality;
  legality.cells.push_back(
      orderedsched_levels_legality(1000, LoopRole::LoopCarried));
  legality.cells.push_back(
      orderedsched_levels_legality(1001, LoopRole::LoopCarried));
  legality.cells.push_back(
      orderedsched_levels_legality(1002, LoopRole::LoopCarried));
  legality.cells.push_back(
      orderedsched_levels_legality(1003, LoopRole::LoopLocal));
  auto const g = sequant::eval::detail::ordered_schedule_dep_graph(rich);
  auto const lv = sequant::eval::detail::forced_split_levels(
      rich, legality, g, orderedsched_never_inside, orderedsched_never_inside);
  CHECK(lv.carried == std::unordered_set<std::size_t>{0, 1, 2});
  CHECK(lv.pass(0) == 0);
  CHECK(lv.pass(1) == 1);
  CHECK(lv.pass(2) == 2);
  CHECK(lv.pass(3) == 3);
  CHECK(lv.max_pass == 3);
}

// Lift: V (non-carried, base 0) is read only by A and B, both in pass 2
// (they read C1's full form, C1 carried at pass 1). V moves to pass 2.
// Straddle: W (non-carried, base 0) is read by A (pass 2) and by P (pass 0);
// W stays at 0. Edge property: every dependency edge points to an equal or
// earlier pass.
TEST_CASE("levels-lift-follows-readers", "[ordered-schedule][levels]") {
  using sequant::eval::LoopRole;
  sequant::eval::RichSchedule rich;
  rich.cells.push_back(
      orderedsched_levels_cell(0, 1000, {{0, 10}}));  // L0 carried
  rich.cells.push_back(orderedsched_levels_cell(
      1, 1001, {{10, 40}, {11, 50}}));  // C1 carried, -> A, B
  rich.cells.push_back(
      orderedsched_levels_cell(2, 1002, {{20, 40}, {21, 50}}));  // V -> A, B
  rich.cells.push_back(
      orderedsched_levels_cell(3, 1003, {{30, 40}, {31, 60}}));  // W -> A, P
  rich.cells.push_back(
      orderedsched_levels_cell(4, 1004, {{40, 40}}));  // A root
  rich.cells.push_back(
      orderedsched_levels_cell(5, 1005, {{50, 50}}));  // B root
  rich.cells.push_back(
      orderedsched_levels_cell(6, 1006, {{60, 60}}));  // P root
  sequant::eval::LegalitySchedule legality;
  legality.cells.push_back(
      orderedsched_levels_legality(1000, LoopRole::LoopCarried));
  legality.cells.push_back(
      orderedsched_levels_legality(1001, LoopRole::LoopCarried));
  for (std::size_t h : {1002u, 1003u, 1004u, 1005u, 1006u})
    legality.cells.push_back(
        orderedsched_levels_legality(h, LoopRole::LoopLocal));
  auto const g = sequant::eval::detail::ordered_schedule_dep_graph(rich);
  auto const lv = sequant::eval::detail::forced_split_levels(
      rich, legality, g, orderedsched_never_inside, orderedsched_never_inside);
  CHECK(lv.pass(0) == 0);  // L0
  CHECK(lv.pass(1) == 1);  // C1
  CHECK(lv.pass(4) == 2);  // A reads C1
  CHECK(lv.pass(5) == 2);  // B reads C1
  CHECK(lv.pass(6) == 0);  // P reads only W
  CHECK(lv.pass(2) == 2);  // V lifted to its readers' pass
  CHECK(lv.pass(3) == 0);  // W straddles passes 0 and 2: stays
  CHECK(lv.max_pass == 2);
  for (auto const& [v, ops] : g.depends_on)
    for (std::size_t o : ops) CHECK(lv.pass(o) <= lv.pass(v));
}

// ===========================================================================
// Acceptance + executor-shape validation.
//
// The builder below constructs the real water-20 CSV-CCSD doubles residual
// with AUX+OCC batching. The [w20-auxocc][levels] case checks schedule
// well-formedness, value-count agreement, and equivalence to the independent
// two-set producer/consumer partition on the SAME forest, legality analysis,
// and schedule, so those checks describe one configuration.
// Occupied-index batching gives this fixture LoopCarried values; the aux-only
// water-20 case and the synthetic forced-split cases above cover their own
// configurations separately, including deeper carried chains.
// ===========================================================================

namespace {

struct OrderedSchedFixture {
  std::vector<sequant::eval::dryrun::EvalNodeDryRun> forest;
  sequant::eval::RichSchedule rich;
  sequant::eval::LegalitySchedule legality;
  OrderedSchedule sched;
};

// Real water-20 CSV-CCSD doubles residual with AUX+OCC batching: Kappa is
// batchable-contracted and occupied indices are batchable-external, matching
// MPQC's make_csv_batch_policy with occ_target>0. Unlike an aux-only policy,
// this configuration carries values on occupied indices.
// This local dry-run fixture exercises the AUX+OCC schedule-build path of
// MPQC's water-20 CSV-CCk run without requiring MPI/MPQC. The schedule builder
// refuses an ill-formed result; set SEQUANT_DUMP_SCHEDULE=1 to dump the
// schedule before its structural self-check.
[[maybe_unused]] OrderedSchedFixture orderedsched_water20_auxocc_fixture() {
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;
  using Node = EvalNodeDryRun;

  auto ctx_resetter = sequant::tests::scoped_csv_ccsd_context();

  auto const body =
      orderedsched_witness_slurp(std::string(SEQUANT_UNIT_TESTS_SOURCE_DIR) +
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

  // Use the FULL residual (all summands) to match the MPQC w20 run -- a
  // truncated forest can miss the term interaction that produces the malformed
  // schedule. Overridable for bisecting which term first breaks well_formed.
  std::size_t nterms = summands.size();
  if (char const* nt = std::getenv("SEQUANT_UT_DRYRUN_NTERMS"))
    nterms = std::min<std::size_t>(summands.size(), std::atoll(nt));

  auto regime = orderedsched_witness_df_regime(kOrderedSchedWater20_pVDZF12);
  auto cm = std::make_shared<sequant::eval::dryrun::CostModel const>(regime);

  // AUX+OCC: Kappa batchable-contracted (aux), i batchable-EXTERNAL (occ).
  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = [](sequant::Index const& ix) {
    return ix.basis().base_key() == L"\x39a";
  };
  policy.is_batchable_external_index = [](sequant::Index const& ix) {
    auto const reg = sequant::get_default_context().index_basis_registry();
    return reg && ix.space() && reg->is_pure_occupied(ix.space());
  };
  // MATCH MPQC make_csv_batch_policy with occ_target>0: occ batching turns on
  // spectator batching, so the DP may open an external occ loop per node
  // (which changes the schedule structure -- occ-outer hoisting).
  policy.batch_spectator_indices = true;
  policy.batch_target_size = [](sequant::Index const& ix) -> std::size_t {
    return ix.basis().base_key() == L"\x39a" ? 256 : 16;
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
        orderedsched_witness_flatten_product(summands[s]);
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
    return ix.basis().base_key() == L"\x39a" ? 256 : 16;
  };
  auto rich = sequant::eval::compute_dag_boulevard(forest, *cm, block_of);
  REQUIRE(!rich.cells.empty());

  auto legality = sequant::eval::analyze_legality(rich, forest, policy);
  REQUIRE(legality.cells.size() == rich.cells.size());

  // MPQC passes an EMPTY mode_order (cck.ipp: the ordered driver
  // calls evaluate(..., std::initializer_list<std::wstring>{}, ...)), letting
  // build_ordered_schedule DERIVE the forced-split axes from the legality --
  // NOT an explicit {L"Κ", L"i"}. Match that.
  auto sched = sequant::eval::build_ordered_schedule(
      rich, legality, policy, std::initializer_list<std::wstring>{});

  return OrderedSchedFixture{std::move(forest), std::move(rich),
                             std::move(legality), std::move(sched)};
}

///
/// \brief Collects every value_id PRODUCED anywhere in \p block's subtree,
/// tagged by its production ROLE: \c std::nullopt for a plain \c BuildStep
/// (Transient, per \c build_ordered_schedule's own doc comment -- "Transient
/// is realized as produced-by-BuildStep-and-nothing-else", not as an explicit
/// \c outputs entry), or the stored \c OutputKind for a block \c outputs
/// entry. An independent, test-side mirror of \c
/// detail::collect_production_ids (kept internal to ordered_schedule.hpp),
/// walking only the PUBLIC IR (\c Step / \c BuildStep / \c ScopeBlock /
/// outputs) -- used below to hard-assert COMPLETENESS (every value_id in
/// [0, num_values) is produced at least once), which \c well_formed's own
/// single-producer check does not assert (it only rules out duplicates, not
/// gaps).
///
void orderedsched_collect_productions(
    ScopeBlock const& block,
    std::vector<std::pair<std::size_t, std::optional<OutputKind>>>& out) {
  for (Step const& step : block.steps) {
    if (auto const* build = std::get_if<BuildStep>(&step.value)) {
      out.push_back({build->value_id, std::nullopt});
    } else {
      orderedsched_collect_productions(std::get<ScopeBlock>(step.value), out);
    }
  }
  for (auto const& [vid, kind] : block.outputs) out.push_back({vid, kind});
}

}  // namespace

// Each value's DIRECT operand value_ids are persisted on the schedule, so the
// value-driven ordered executor can fetch each operand by its own cell id.
// The persisted edges are exactly the dep graph the topo-sort used (derived
// from every OccurrenceRec's consumer_point), and only computed (non-leaf)
// values carry operands.
TEST_CASE("schedule-operand-vids", "[ordered-schedule][value-id]") {
  auto ctx = sequant::get_default_context_snapshot();
  REQUIRE(ctx.index_basis_registry() != nullptr);
  auto ibr = std::make_shared<sequant::IndexBasisRegistry>(
      *ctx.index_basis_registry());
  sequant::mbpt::add_df_spaces(ibr);
  ctx.set(ibr);
  auto ctx_resetter = sequant::set_scoped_default_context(std::move(ctx));

  auto B = orderedsched_2axis_forest_root();

  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = [](Index const& ix) {
    return ix.basis().base_key() == L"\x39a";  // Kappa
  };
  policy.is_batchable_external_index = [](Index const& ix) {
    return ix.basis().base_key() == L"i";
  };
  policy.batch_spectator_indices = true;

  sequant::eval::dryrun::SizeRegime regime;
  regime.space_extent = {{L"i", 8u}, {L"\x39a", 6u}};
  auto cm = std::make_shared<sequant::eval::dryrun::CostModel const>(regime);

  std::vector<sequant::EvalNode<sequant::EvalExpr>> forest{B};
  sequant::eval::stamp_lifetime_masks(forest);
  auto const block_of = [](Index const&) -> std::size_t { return 4; };
  auto rich = sequant::eval::compute_dag_boulevard(forest, *cm, block_of);
  REQUIRE(!rich.cells.empty());
  auto const legality = sequant::eval::analyze_legality(rich, forest, policy);
  auto const sched =
      sequant::eval::build_ordered_schedule(rich, legality, policy, {L"i"});

  // Persisted edges == the dep graph the topo-sort consumes (its documented
  // source), and there is at least one computed value with operands.
  auto const g = sequant::eval::detail::ordered_schedule_dep_graph(rich);
  REQUIRE(!sched.operand_vids.empty());
  CHECK(sched.operand_vids == g.depends_on);

  for (auto const& [vid, ops] : sched.operand_vids) {
    REQUIRE(vid < rich.cells.size());
    CHECK_FALSE(rich.cells[vid].is_leaf);  // only computed values have operands
    CHECK_FALSE(ops.empty());
    for (auto const op : ops) {
      CHECK(op < rich.cells.size());
      CHECK(op != vid);  // no self-dependency
    }
  }
}

namespace {

// A test-local copy of the two-set producer/consumer partition function
// ordered_schedule.hpp used to build before the per-nest pass levels
// superseded it (now deleted from production code): the
// LoopCarried-on-axis set and its strict dependency-ancestor closure
// (upward, then the downward LoopLocal-member closure), verbatim. Kept ONLY
// to pin the equivalence this test checks -- that two pass levels (0 and 1)
// reproduce exactly this old two-set partition -- against the CURRENT
// `forced_split_levels`; it has no other caller and is not a claim about
// production behavior.
[[maybe_unused]] std::pair<std::unordered_set<std::size_t>,
                           std::unordered_set<std::size_t>>
orderedsched_old_partition(
    std::wstring const& axis_key,
    sequant::eval::LegalitySchedule const& legality,
    sequant::eval::detail::OrderedScheduleDepGraph const& g) {
  std::unordered_set<std::size_t> carried;
  std::unordered_set<std::size_t> consumer_pass;
  for (sequant::eval::CellLegality const& cl : legality.cells) {
    bool const carried_here =
        std::any_of(cl.per_axis.begin(), cl.per_axis.end(),
                    [&](sequant::eval::AxisClass const& ac) {
                      return ac.role == sequant::eval::LoopRole::LoopCarried &&
                             ac.axis.basis().base_key() == axis_key;
                    });
    if (!carried_here) continue;
    auto const it = g.value_id_of.find(cl.hash);
    if (it != g.value_id_of.end()) carried.insert(it->second);
  }

  // consumer_pass = strict dependency-ancestors of the carried set: walk UP
  // the consumer edges from each carried value.
  std::vector<std::size_t> stack;
  auto const push = [&](std::size_t v) {
    if (consumer_pass.insert(v).second) stack.push_back(v);
  };
  for (std::size_t c : carried) {
    auto const it = g.consumers_of.find(c);
    if (it != g.consumers_of.end())
      for (std::size_t p : it->second) push(p);
  }
  while (!stack.empty()) {
    std::size_t const v = stack.back();
    stack.pop_back();
    auto const it = g.consumers_of.find(v);
    if (it != g.consumers_of.end())
      for (std::size_t p : it->second) push(p);
  }
  // DOWNWARD closure: a LoopLocal member of this nest whose consumers ALL sit
  // in the consumer pass must move with them.
  for (bool grew = true; grew;) {
    grew = false;
    std::vector<std::size_t> members(consumer_pass.begin(),
                                     consumer_pass.end());
    for (std::size_t v : members) {
      auto const dit = g.depends_on.find(v);
      if (dit == g.depends_on.end()) continue;
      for (std::size_t op : dit->second) {
        if (consumer_pass.count(op) || carried.count(op)) continue;
        auto const cit = g.consumers_of.find(op);
        if (cit == g.consumers_of.end() || cit->second.empty()) continue;
        bool all_in = true;
        for (std::size_t c : cit->second)
          if (!consumer_pass.count(c)) {
            all_in = false;
            break;
          }
        if (all_in && consumer_pass.insert(op).second) grew = true;
      }
    }
  }
  return {std::move(carried), std::move(consumer_pass)};
}

}  // namespace

// Two-level equivalence on the real water-20 AUX+OCC fixture, which carries
// values on occupied indices.
// old.consumer_pass is exactly today's upward-plus-downward pass-1 set; the
// property this pins -- pass(v) >= 1 iff v is in old.consumer_pass -- holds
// for a carried chain of ANY depth, not just the depth-1 case this real
// fixture happens to produce (max_pass here is 1; deeper chains, where it
// would be > 1, are exercised by the two synthetic cases above).
// Minutes-long under ASan/valgrind; see tests/unit/CMakeLists.txt.
#ifndef SEQUANT_SKIP_LONG_TESTS
TEST_CASE("forced_split_levels: two levels reproduce the two-set partition",
          "[ordered-schedule][levels][w20-auxocc]") {
  auto const fx = orderedsched_water20_auxocc_fixture();
  CHECK(well_formed(fx.sched));
  CHECK(fx.sched.num_values == fx.rich.cells.size());
  auto const g = sequant::eval::detail::ordered_schedule_dep_graph(fx.rich);
  auto const [old_carried, old_consumer_pass] =
      orderedsched_old_partition(L"i", fx.legality, g);
  auto const lv = sequant::eval::detail::forced_split_levels(
      fx.rich, fx.legality, g, orderedsched_never_inside,
      orderedsched_never_inside);
  REQUIRE(!old_carried.empty());
  CHECK(lv.carried == old_carried);
  CHECK(lv.max_pass >= 1);
  for (std::size_t v = 0; v < fx.rich.cells.size(); ++v)
    CHECK((lv.pass(v) >= 1) == (old_consumer_pass.count(v) != 0));
}
#endif  // !defined(SEQUANT_SKIP_LONG_TESTS)

// ===========================================================================
// The one-forced-space
// assertion must count only GENUINE splits (a space whose levels reach
// pass >= 1 somewhere), not every space some cell happens to be
// LoopCarried on. Two spaces, "i" and "a", each carry exactly one value;
// only the "i" value has a reader (so only "i" is genuine -- "a"'s
// max_pass stays 0). build_ordered_schedule must not throw the
// more-than-one-forced-space assertion and must produce a well-formed
// schedule.
// ===========================================================================
TEST_CASE("schedule-two-carried-one-genuine", "[ordered-schedule][levels]") {
  using sequant::eval::LoopRole;
  sequant::Index const i1{L"i_1"};
  sequant::Index const a1{L"a_1"};

  sequant::eval::RichSchedule rich;
  // L_i (carried on "i"): produced at point 0, read by Reader_i at point 1.
  rich.cells.push_back(orderedsched_levels_cell(0, 9000, {{0, 1}}));
  // Reader_i: root (produced at point 1, no further consumer) -- makes
  // space "i" genuine (a real strict-ancestor reader of the carried value).
  rich.cells.push_back(orderedsched_levels_cell(1, 9001, {{1, 1}}));
  // L_a (carried on "a"): itself a root (point == consumer_point) -- no
  // reader at all, so "a" is LoopCarried but NOT genuine (max_pass == 0).
  rich.cells.push_back(orderedsched_levels_cell(2, 9002, {{2, 2}}));
  // The carried values' stamps: L_i sliced on i_1 by instance (i, 0), L_a
  // on a_1 by (a, 0) -- build_ordered_schedule places by recorded instance.
  for (auto* vc : {&rich.cells[0], &rich.cells[2]}) {
    sequant::Index const& m = vc->value_id == 0 ? i1 : a1;
    vc->carried = {m};
    for (auto& o : vc->occurrences) {
      o.carried = {m};
      o.home = {m};
      o.loop_slot = {0};
    }
  }
  orderedsched_record_loop_kinds(rich);

  sequant::eval::LegalitySchedule legality;
  {
    sequant::eval::CellLegality cl;
    cl.hash = 9000;
    cl.per_axis.push_back({i1, LoopRole::LoopCarried});
    cl.forced_split_axes.push_back(i1);
    legality.cells.push_back(cl);
  }
  {
    sequant::eval::CellLegality cl;  // Reader_i: root, no axis roles at all
    cl.hash = 9001;
    legality.cells.push_back(cl);
  }
  {
    sequant::eval::CellLegality cl;
    cl.hash = 9002;
    cl.per_axis.push_back({a1, LoopRole::LoopCarried});
    cl.forced_split_axes.push_back(a1);
    legality.cells.push_back(cl);
  }

  sequant::BatchPolicy policy;
  policy.is_batchable_external_index = [](sequant::Index const& ix) {
    return ix.basis().base_key() == L"i" || ix.basis().base_key() == L"a";
  };

  sequant::eval::OrderedSchedule sched;
  REQUIRE_NOTHROW(sched = sequant::eval::build_ordered_schedule(
                      rich, legality, policy, {L"i", L"a"}));
  CHECK(sequant::eval::well_formed(sched));
}

// ===========================================================================
// A LoopLocal-only value (no
// role-driven escape) that STRADDLES passes -- read by a same-pass reader
// (here, the carried value C it itself feeds) and by a LATER-pass reader
// homed OUTSIDE its nest (root-homed X) -- is neither materialized (its
// only same-nest reader, C, is not a LATER pass, so `later_same_nest_
// readers` is empty) nor silently accepted: legality promises an
// all-LoopLocal value has no reader outside its own nest, and the schedule
// must throw rather than build an inconsistent schedule.
//
// Nest: V is LoopLocal on BOTH i_1 (fusion slot 0) and i_2 (fusion slot 1),
// which anchors the two loop instances into one nest. V feeds C (LoopCarried
// on i_1) and is ALSO read directly by X, which is LoopLocal on i_3 (fusion
// slot 2) -- a slot that never co-occurs with slots 0/1 in any cell, so it
// forms its OWN, disjoint one-member nest: X's production site resolves
// CONFIDENTLY, and to a nest other than V's. (An earlier version of this
// fixture gave X no per_axis roles at all, so its production site did not
// resolve; production_depth now never guesses a nest for an unresolved
// reader, so an unresolved reader can no longer trip this
// tripwire -- the fixture must give the offending reader a mode that
// resolves, confidently, into a different nest, which is what this version
// does.) Passes (by hand, mirroring the [levels] lift/straddle test): C = 0
// (no carried operand); X = 1 (reads C's completed form, a strict
// ancestor); V's two consumers are C (pass 0) and X (pass 1) -- the
// straddle keeps V at its base pass 0 (no lift), so X (pass 1) is a genuine
// later-pass reader of V, produced in a sibling nest -- outside V's own.
// ===========================================================================
TEST_CASE("schedule-straddling-looplocal-throws",
          "[ordered-schedule][levels]") {
  using sequant::eval::LoopRole;
  sequant::Index const i1{L"i_1"};
  sequant::Index const i2{L"i_2"};
  sequant::Index const i3{L"i_3"};

  sequant::eval::RichSchedule rich;
  {
    sequant::eval::ValueCell vc{};
    vc.value_id = 0;
    vc.hash = 7000;
    sequant::eval::OccurrenceRec o1{};
    o1.point = 11;
    o1.consumer_point = 20;  // feeds C
    o1.carried = {i1, i2};
    o1.loop_slot = {0, 1};
    vc.occurrences.push_back(o1);
    sequant::eval::OccurrenceRec o2{};
    o2.point = 12;
    o2.consumer_point = 30;  // read directly by X
    o2.carried = {i1, i2};
    o2.loop_slot = {0, 1};
    vc.occurrences.push_back(o2);
    rich.cells.push_back(std::move(vc));
  }
  {
    sequant::eval::ValueCell vc{};
    vc.value_id = 1;
    vc.hash = 7001;
    sequant::eval::OccurrenceRec o{};
    o.point = 20;
    o.consumer_point = 30;  // read by X
    o.carried = {i1};
    o.loop_slot = {0};
    vc.occurrences.push_back(o);
    rich.cells.push_back(std::move(vc));
  }
  {
    sequant::eval::ValueCell vc{};  // X: LoopLocal on i_3 (fusion slot 2) --
                                    // a second, disjoint nest from V's
                                    // (slots 0, 1).
    vc.value_id = 2;
    vc.hash = 7002;
    sequant::eval::OccurrenceRec o{};
    o.point = 30;
    o.consumer_point = 30;  // root
    o.carried = {i3};
    o.loop_slot = {2};
    vc.occurrences.push_back(o);
    rich.cells.push_back(std::move(vc));
  }

  sequant::eval::LegalitySchedule legality;
  {
    sequant::eval::CellLegality cl;  // V
    cl.hash = 7000;
    cl.per_axis.push_back({i1, LoopRole::LoopLocal});
    cl.per_axis.push_back({i2, LoopRole::LoopLocal});
    legality.cells.push_back(cl);
  }
  {
    sequant::eval::CellLegality cl;  // C
    cl.hash = 7001;
    cl.per_axis.push_back({i1, LoopRole::LoopCarried});
    cl.forced_split_axes.push_back(i1);
    legality.cells.push_back(cl);
  }
  {
    sequant::eval::CellLegality cl;  // X: LoopLocal on i_3, its own nest
    cl.hash = 7002;
    cl.per_axis.push_back({i3, LoopRole::LoopLocal});
    legality.cells.push_back(cl);
  }

  sequant::BatchPolicy policy;
  policy.is_batchable_external_index = [](sequant::Index const& ix) {
    return ix.basis().base_key() == L"i";
  };

  REQUIRE_THROWS_WITH(
      sequant::eval::build_ordered_schedule(rich, legality, policy, {L"i"}),
      Catch::Matchers::ContainsSubstring("outside its nest"));
}

namespace {

// A value with modes `modes` on the batched space, every mode home-sliced,
// loop slots `slots` (parallel to modes), occurrences (point, consumer_point).
sequant::eval::ValueCell orderedsched_nest_cell(
    std::size_t id, std::size_t hash, std::vector<sequant::Index> const& modes,
    std::vector<int> const& slots,
    std::vector<std::pair<std::size_t, std::size_t>> const& occs) {
  sequant::eval::ValueCell vc{};
  vc.value_id = id;
  vc.hash = hash;
  vc.first_use = id;
  vc.last_use = id;
  for (auto const& [p, cp] : occs) {
    sequant::eval::OccurrenceRec o{};
    o.point = p;
    o.consumer_point = cp;
    o.carried.assign(modes.begin(), modes.end());
    o.home.assign(modes.begin(), modes.end());
    o.loop_slot.assign(slots.begin(), slots.end());
    vc.occurrences.push_back(std::move(o));
  }
  return vc;
}

// Legality: one AxisClass per mode with the given role (all the same role).
sequant::eval::CellLegality orderedsched_nest_legality(
    std::size_t hash, std::vector<sequant::Index> const& modes,
    sequant::eval::LoopRole role) {
  sequant::eval::CellLegality cl;
  cl.hash = hash;
  for (auto const& m : modes) {
    sequant::eval::AxisClass ac;
    ac.axis = m;
    ac.role = role;
    cl.per_axis.push_back(ac);
    if (role == sequant::eval::LoopRole::LoopCarried)
      cl.forced_split_axes.push_back(m);
  }
  return cl;
}

// Root-level blocks of the batched space, in schedule order.
std::vector<sequant::eval::ScopeBlock const*> orderedsched_root_blocks(
    sequant::eval::OrderedSchedule const& s) {
  std::vector<sequant::eval::ScopeBlock const*> out;
  for (auto const& st : s.root.steps)
    if (auto const* b = std::get_if<sequant::eval::ScopeBlock>(&st.value))
      out.push_back(b);
  return out;
}

// Derives the cell table of a hand-built per-nest fixture and returns it
// after asserting it validates clean. Pattern follows
// test_ordered_executor.cpp:1552 / :1905, minus the real-forest-derived
// callbacks (no EvalExpr node map exists for a hand-built schedule):
// sliced_modes_of and volatile_of read the fixture's own occurrence
// records / the fixture's own knowledge (nothing here is marked volatile),
// and operands_of is the dependency graph already recovered from rich.
sequant::eval::CellTable orderedsched_validated_table(
    sequant::eval::RichSchedule const& rich,
    sequant::eval::OrderedSchedule const& sched) {
  auto const g = sequant::eval::detail::ordered_schedule_dep_graph(rich);
  auto const sma = sequant::eval::compute_sliced_mode_assignment(sched, rich);
  sequant::eval::CellTableInputs in;
  in.ordered = &sched;
  in.rich = &rich;
  in.sliced = &sma;
  in.sliced_modes_of = [&](std::size_t vid) {
    auto const& home = rich.cells[vid].occurrences.front().home;
    return sequant::container::svector<sequant::Index>(home.begin(),
                                                       home.end());
  };
  in.volatile_of = [](std::size_t) { return false; };
  in.operands_of = [&](std::size_t vid) {
    auto const it = g.depends_on.find(vid);
    return it == g.depends_on.end() ? sequant::container::svector<std::size_t>{}
                                    : it->second;
  };
  auto const table = sequant::eval::build_cell_table(in);
  auto const violations = sequant::eval::validate_cell_table(table, sched.root);
  for (auto const& v : violations)
    UNSCOPED_INFO("[" << v.rule << "] " << v.what);
  for (auto const& [cid, pos] : table.unresolved)
    UNSCOPED_INFO("[unresolved] cell#" << cid << " position " << pos
                                       << " (value "
                                       << table.cells[cid].value_id << ")");
  REQUIRE(violations.empty());
  REQUIRE(table.unresolved.empty());
  return table;
}

struct OrderedSchedReductionInLoopFixture {
  sequant::eval::RichSchedule rich;
  sequant::eval::LegalitySchedule legality;
};

// V (id 0) is Reduction on i_1 (reduced
// instance slot 0), read by u (id 1, also Reduction on the same instance --
// produced inside it) and by w (id 2, a root reader with no per_axis at
// all, outside the instance). V and u have empty carried/home (a Reduction
// axis is contracted at the value, no carried position -- fusion_slot falls
// back to reduced_slot, exactly as the escape placement does); reduced_slot
// is patched onto orderedsched_nest_cell's occurrences after the fact since
// that helper only sets carried/home/loop_slot from `modes`.
OrderedSchedReductionInLoopFixture orderedsched_reduction_in_loop_fixture() {
  using sequant::eval::LoopRole;
  sequant::Index const i1{L"i_1"};

  OrderedSchedReductionInLoopFixture fx;
  auto v = orderedsched_nest_cell(0, 9300, {}, {}, {{110, 200}, {111, 300}});
  for (auto& occ : v.occurrences) occ.reduced_slot = {{i1, 0}};
  fx.rich.cells.push_back(std::move(v));

  auto u = orderedsched_nest_cell(1, 9301, {}, {}, {{200, 200}});
  for (auto& occ : u.occurrences) occ.reduced_slot = {{i1, 0}};
  fx.rich.cells.push_back(std::move(u));

  fx.rich.cells.push_back(
      orderedsched_nest_cell(2, 9302, {}, {}, {{300, 300}}));

  fx.legality.cells.push_back(
      orderedsched_nest_legality(9300, {i1}, LoopRole::Reduction));
  fx.legality.cells.push_back(
      orderedsched_nest_legality(9301, {i1}, LoopRole::Reduction));
  fx.legality.cells.push_back(
      orderedsched_nest_legality(9302, {}, LoopRole::LoopLocal));
  orderedsched_record_loop_kinds(fx.rich);
  return fx;
}

}  // namespace

// V reduced over the instance at depth 0 (Reduction on i_1, reduced_slot 0),
// read by u (also Reduction on i_1: produced inside the loop) and by w (no
// batched mode: root). pass(V)=0, pass(u)=1, pass(w)=0. This raw-levels test
// hand-rolls `inside` (the fixture has exactly one candidate bumping edge,
// V -> u); the per-nest-split test below exercises build_ordered_schedule's
// REAL `inside`, resolved from the loop chain (fusion_slot/depth_of_instance/
// production_depth/type_cluster) against the SAME fixture.
TEST_CASE("levels-reduction-reader-bumped", "[ordered-schedule][levels]") {
  auto const fx = orderedsched_reduction_in_loop_fixture();
  auto const g = sequant::eval::detail::ordered_schedule_dep_graph(fx.rich);
  auto const inside = [](std::size_t reader_vid, std::size_t source_vid) {
    return reader_vid == 1 && source_vid == 0;  // u inside V's instance
  };
  auto const lv = sequant::eval::detail::forced_split_levels(
      fx.rich, fx.legality, g, inside, orderedsched_never_inside);
  CHECK(lv.pass(0) == 0);  // V
  CHECK(lv.pass(1) == 1);  // u: bumped, produced inside V's reduced instance
  CHECK(lv.pass(2) == 0);  // w: root reader, not bumped
  CHECK(lv.pinned.count(0) == 1);  // V pinned: source of a bumping edge
}

TEST_CASE("per-nest-reduction-source-two-passes",
          "[ordered-schedule][per-nest-split]") {
  using sequant::eval::OutputKind;
  auto const fx = orderedsched_reduction_in_loop_fixture();

  sequant::BatchPolicy policy;
  policy.is_batchable_external_index = [](sequant::Index const& ix) {
    return ix.basis().base_key() == L"i";
  };
  auto const sched = sequant::eval::build_ordered_schedule(fx.rich, fx.legality,
                                                           policy, {L"i"});
  REQUIRE(well_formed(sched));

  // Two root blocks of the same loop (slot 0), latitudes 0 and 1.
  auto const roots = orderedsched_root_blocks(sched);
  REQUIRE(roots.size() == 2);
  sequant::eval::ScopeBlock const* b0 = nullptr;
  sequant::eval::ScopeBlock const* b1 = nullptr;
  for (auto const* b : roots) {
    CHECK(b->level.loop_slot == 0);
    if (b->latitude_ordinal == 0) b0 = b;
    if (b->latitude_ordinal == 1) b1 = b;
  }
  REQUIRE(b0 != nullptr);
  REQUIRE(b1 != nullptr);

  // Pass 0 lists V's AccumulateSum output; pass 1 holds u's production (also
  // an AccumulateSum output -- u has no BuildStep either, both values escape
  // by their own Reduction role; the per-nest realization is
  // latitude-blind to which of build_ids/outputs supplies the pass).
  std::vector<std::pair<std::size_t, std::optional<OutputKind>>> p0, p1;
  orderedsched_collect_productions(*b0, p0);
  orderedsched_collect_productions(*b1, p1);
  auto const has = [](auto const& v, std::size_t id,
                      std::optional<OutputKind> kind) {
    return std::any_of(v.begin(), v.end(), [&](auto const& e) {
      return e.first == id && e.second == kind;
    });
  };
  CHECK(has(p0, 0, OutputKind::AccumulateSum));  // V's sum, pass 0
  CHECK(has(p1, 1, OutputKind::AccumulateSum));  // u's production, pass 1
  CHECK_FALSE(has(p1, 0, OutputKind::AccumulateSum));
  CHECK_FALSE(has(p0, 1, OutputKind::AccumulateSum));

  // The derived cell table
  // validates clean -- the partial-sum check does not fire (it would
  // have thrown loudly inside build_ordered_schedule above, before this
  // point, had the levels failed to bump u).
  orderedsched_validated_table(fx.rich, sched);
}

namespace {
/// Two nests of one space: A over slots {0,1} (L id 0, R id 1) and B over
/// slots {2,3}, where C (id 2) is carried, V (id 3) is built per batch and
/// read by P (id 4) and by X (id 5), and X reads C complete, so X is in a
/// later pass than C. With \p p_read_by_x X also reads P complete, which
/// holds P in the pass before X; otherwise P is a forest root and nothing
/// holds it to a pass.
std::pair<sequant::eval::RichSchedule, sequant::eval::LegalitySchedule>
orderedsched_later_pass_fixture(bool p_read_by_x) {
  using sequant::eval::LoopRole;
  sequant::Index const i1{L"i_1"}, i2{L"i_2"}, i3{L"i_3"}, i4{L"i_4"};
  std::vector<sequant::Index> const ab{i1, i2}, cd{i3, i4};

  sequant::eval::RichSchedule rich;
  rich.cells.push_back(orderedsched_nest_cell(0, 2000, ab, {0, 1}, {{0, 10}}));
  rich.cells.push_back(orderedsched_nest_cell(1, 2001, ab, {0, 1}, {{10, 10}}));
  rich.cells.push_back(orderedsched_nest_cell(2, 2002, cd, {2, 3}, {{20, 50}}));
  rich.cells.push_back(
      orderedsched_nest_cell(3, 2003, cd, {2, 3}, {{30, 40}, {31, 50}}));
  rich.cells.push_back(orderedsched_nest_cell(4, 2004, cd, {2, 3},
                                              {{40, p_read_by_x ? 50u : 40u}}));
  rich.cells.push_back(orderedsched_nest_cell(5, 2005, cd, {2, 3}, {{50, 50}}));

  // ValueCell::carried (distinct from the per-occurrence carried
  // orderedsched_nest_cell already sets) is read directly by
  // cell_table_builder.hpp (slicing_instance) and by
  // compute_sliced_mode_assignment -- but never by build_ordered_schedule
  // itself, which only reads occ.carried. The cell-table derivation needs
  // it; fill it in from the same (per-value-consistent) modes the
  // occurrences already carry.
  for (auto& vc : rich.cells)
    if (!vc.occurrences.empty()) vc.carried = vc.occurrences.front().carried;
  orderedsched_record_loop_kinds(rich);

  sequant::eval::LegalitySchedule legality;
  legality.cells.push_back(
      orderedsched_nest_legality(2000, ab, LoopRole::LoopLocal));
  legality.cells.push_back(
      orderedsched_nest_legality(2001, ab, LoopRole::LoopCarried));
  legality.cells.push_back(
      orderedsched_nest_legality(2002, cd, LoopRole::LoopCarried));
  legality.cells.push_back(
      orderedsched_nest_legality(2003, cd, LoopRole::LoopLocal));
  legality.cells.push_back(
      orderedsched_nest_legality(2004, cd, LoopRole::LoopCarried));  // P
  legality.cells.push_back(
      orderedsched_nest_legality(2005, cd, LoopRole::LoopCarried));  // X
  return {std::move(rich), std::move(legality)};
}
}  // namespace

TEST_CASE("per-nest-later-pass-member", "[ordered-schedule][per-nest-split]") {
  using sequant::eval::LoopRole;
  using sequant::eval::OutputKind;
  auto const [rich, legality] =
      orderedsched_later_pass_fixture(/*p_read_by_x=*/true);

  sequant::BatchPolicy policy;
  policy.is_batchable_external_index = [](sequant::Index const& ix) {
    return ix.basis().base_key() == L"i";
  };
  auto const sched =
      sequant::eval::build_ordered_schedule(rich, legality, policy, {L"i"});
  REQUIRE(well_formed(sched));

  // Chain: four depths of one space (slots 0..3), two nests {0,1} and {2,3}.
  auto const roots = orderedsched_root_blocks(sched);
  REQUIRE(roots.size() == 3);  // nest A once, nest B twice (passes 0, 1)
  std::vector<int> lats;
  std::vector<int> slots;
  for (auto const* b : roots) {
    lats.push_back(b->latitude_ordinal);
    slots.push_back(b->level.loop_slot);
  }
  // Nest A (slot 0 outermost) is one block at latitude 0.
  auto const a_it = std::find(slots.begin(), slots.end(), 0);
  REQUIRE(a_it != slots.end());
  CHECK(lats[a_it - slots.begin()] == 0);
  CHECK(std::count(slots.begin(), slots.end(), 0) == 1);
  // Nest B (slot 2 outermost) is two blocks, latitudes 0 then 1, in order.
  std::vector<int> b_lats;
  for (std::size_t k = 0; k < roots.size(); ++k)
    if (slots[k] == 2) b_lats.push_back(lats[k]);
  CHECK(b_lats == std::vector<int>{0, 1});

  // V (id 3) is built in both of nest B's passes, at its inner depth: P (id
  // 4) reads it in pass 0 and X (id 5) in pass 1, and P cannot join X's pass
  // because X reads P complete -- X, though it has no
  // LoopLocal axis of its own (it is a fully LoopCarried forest root), is
  // still PRODUCED inside nest B (production_depth, not
  // local_home_depth, decides nest membership of a reader). V is never
  // scattered: no reader takes it outside the loops it is built in. C (id 2)
  // and P (id 4) are each scattered (no BuildStep) in latitude 0; X is
  // scattered (no BuildStep) in latitude 1.
  sequant::eval::ScopeBlock const* b0 = nullptr;
  sequant::eval::ScopeBlock const* b1 = nullptr;
  for (std::size_t k = 0; k < roots.size(); ++k) {
    if (slots[k] == 2 && lats[k] == 0) b0 = roots[k];
    if (slots[k] == 2 && lats[k] == 1) b1 = roots[k];
  }
  REQUIRE(b0 != nullptr);
  REQUIRE(b1 != nullptr);
  std::vector<std::pair<std::size_t, std::optional<OutputKind>>> p0, p1;
  orderedsched_collect_productions(*b0, p0);
  orderedsched_collect_productions(*b1, p1);
  auto const has = [](auto const& v, std::size_t id,
                      std::optional<OutputKind> kind) {
    return std::any_of(v.begin(), v.end(), [&](auto const& e) {
      return e.first == id && e.second == kind;
    });
  };
  CHECK(has(p0, 3, std::nullopt));  // V built in pass 0
  CHECK(has(p1, 3, std::nullopt));  // and again in pass 1
  CHECK_FALSE(has(p0, 3, OutputKind::AccumulateScatter));  // never assembled
  CHECK_FALSE(has(p1, 3, OutputKind::AccumulateScatter));
  CHECK(has(p0, 2, OutputKind::AccumulateScatter));  // C scattered
  CHECK_FALSE(has(p0, 2, std::nullopt));
  CHECK(has(p0, 4, OutputKind::AccumulateScatter));  // P scattered, pass 0
  CHECK_FALSE(has(p0, 4, std::nullopt));             // P has no BuildStep
  CHECK(has(p1, 5, OutputKind::AccumulateScatter));  // X scattered, pass 1
  CHECK_FALSE(has(p1, 5, std::nullopt));             // X has no BuildStep

  // The derived cell table validates clean, with zero
  // unresolved positions. R (id 1) and X (id 5) are each true
  // forest roots (no consumer anywhere in this fixture) delivered in full
  // over their own external batched index, so each is LoopCarried like C
  // rather than LoopLocal: a genuine forest root over a batched index does
  // need to escape that index to be delivered in full, which is also what
  // gives each of them a route to the table's root scope, satisfying the
  // life rule's "only at the ROOT scope is a zero-read cell legitimate"
  // (cell_table.hpp).
  auto const table = orderedsched_validated_table(rich, sched);

  // The value read in both passes (V, id 3) has one Build cell per pass, each
  // inside both of nest B's loops, and no assembled form.
  std::set<int> v_build_passes;
  for (auto const& c : table.cells) {
    if (c.value_id != 3) continue;
    CHECK(c.production.kind == sequant::eval::ProductionKind::Build);
    REQUIRE(c.scope.path.size() == 2);
    v_build_passes.insert(c.scope.path.front().second);
  }
  CHECK(v_build_passes == std::set<int>{0, 1});
}

TEST_CASE("per-nest-readers-share-a-pass",
          "[ordered-schedule][per-nest-split]") {
  using sequant::eval::OutputKind;
  // As per-nest-later-pass-member, but P is a forest root: nothing holds it
  // to pass 0, so it joins X, the other reader of V, in pass 1, and V is
  // built once.
  auto const [rich, legality] =
      orderedsched_later_pass_fixture(/*p_read_by_x=*/false);
  sequant::BatchPolicy policy;
  policy.is_batchable_external_index = [](sequant::Index const& ix) {
    return ix.basis().base_key() == L"i";
  };
  auto const sched =
      sequant::eval::build_ordered_schedule(rich, legality, policy, {L"i"});
  REQUIRE(well_formed(sched));

  sequant::eval::ScopeBlock const* b0 = nullptr;
  sequant::eval::ScopeBlock const* b1 = nullptr;
  for (auto const* b : orderedsched_root_blocks(sched)) {
    if (b->level.loop_slot != 2) continue;
    if (b->latitude_ordinal == 0) b0 = b;
    if (b->latitude_ordinal == 1) b1 = b;
  }
  REQUIRE(b0 != nullptr);
  REQUIRE(b1 != nullptr);
  std::vector<std::pair<std::size_t, std::optional<OutputKind>>> p0, p1;
  orderedsched_collect_productions(*b0, p0);
  orderedsched_collect_productions(*b1, p1);
  auto const has = [](auto const& v, std::size_t id,
                      std::optional<OutputKind> kind) {
    return std::any_of(v.begin(), v.end(), [&](auto const& e) {
      return e.first == id && e.second == kind;
    });
  };
  CHECK(has(p0, 2, OutputKind::AccumulateScatter));  // C, pass 0
  CHECK_FALSE(has(p0, 3, std::nullopt));             // V not built in pass 0
  CHECK(has(p1, 3, std::nullopt));                   // V built in pass 1
  CHECK_FALSE(has(p0, 3, OutputKind::AccumulateScatter));
  CHECK_FALSE(has(p1, 3, OutputKind::AccumulateScatter));
  CHECK_FALSE(has(p0, 4, OutputKind::AccumulateScatter));
  CHECK(has(p1, 4, OutputKind::AccumulateScatter));  // P, pass 1
  CHECK(has(p1, 5, OutputKind::AccumulateScatter));  // X, pass 1

  auto const table = orderedsched_validated_table(rich, sched);
  std::size_t v_cells = 0;
  for (auto const& c : table.cells)
    if (c.value_id == 3) {
      ++v_cells;
      CHECK(c.production.kind == sequant::eval::ProductionKind::Build);
    }
  CHECK(v_cells == 1);
}

TEST_CASE("per-nest split: a carried chain gives three pass blocks",
          "[ordered-schedule][per-nest-split]") {
  using sequant::eval::LoopRole;
  using sequant::eval::OutputKind;
  sequant::Index const i1{L"i_1"}, i2{L"i_2"};
  std::vector<sequant::Index> const ab{i1, i2};
  sequant::eval::RichSchedule rich;
  rich.cells.push_back(orderedsched_nest_cell(0, 3000, ab, {0, 1}, {{0, 10}}));
  rich.cells.push_back(orderedsched_nest_cell(1, 3001, ab, {0, 1}, {{10, 20}}));
  rich.cells.push_back(orderedsched_nest_cell(2, 3002, ab, {0, 1}, {{20, 20}}));
  orderedsched_record_loop_kinds(rich);
  sequant::eval::LegalitySchedule legality;
  legality.cells.push_back(
      orderedsched_nest_legality(3000, ab, LoopRole::LoopCarried));
  legality.cells.push_back(
      orderedsched_nest_legality(3001, ab, LoopRole::LoopCarried));
  legality.cells.push_back(
      orderedsched_nest_legality(3002, ab, LoopRole::LoopLocal));
  sequant::BatchPolicy policy;
  policy.is_batchable_external_index = [](sequant::Index const& ix) {
    return ix.basis().base_key() == L"i";
  };
  auto const sched =
      sequant::eval::build_ordered_schedule(rich, legality, policy, {L"i"});
  REQUIRE(well_formed(sched));
  auto const roots = orderedsched_root_blocks(sched);
  REQUIRE(roots.size() == 3);
  std::vector<int> lats;
  for (auto const* b : roots) lats.push_back(b->latitude_ordinal);
  CHECK(lats == std::vector<int>{0, 1, 2});
  std::vector<std::pair<std::size_t, std::optional<OutputKind>>> p[3];
  for (int k = 0; k < 3; ++k) orderedsched_collect_productions(*roots[k], p[k]);
  auto const has = [](auto const& v, std::size_t id,
                      std::optional<OutputKind> kind) {
    return std::any_of(v.begin(), v.end(), [&](auto const& e) {
      return e.first == id && e.second == kind;
    });
  };
  CHECK(has(p[0], 0, OutputKind::AccumulateScatter));
  CHECK(has(p[1], 1, OutputKind::AccumulateScatter));
  CHECK(has(p[2], 2, std::nullopt));
  CHECK_FALSE(has(p[0], 1, OutputKind::AccumulateScatter));
}

// V is loop-local on the inner loop of a two-loop nest (i_2, slot 1) and
// invariant to the outer one. It has a reader at root (P, which takes it
// assembled over i_2) and one inside the nest in a later pass (X, which
// follows the carried C). V is scattered only at the inner level it is
// loop-local on -- the outer level is skipped -- and that form resides at
// root, so X reads it too and V is not built again in X's pass. X is
// LoopCarried on both axes: a forest root with no consumer in this fixture,
// which the table validator's life rule admits only at root scope.
TEST_CASE("per-nest-inner-only-scatter", "[ordered-schedule][per-nest-split]") {
  using sequant::eval::LoopRole;
  sequant::Index const i1{L"i_1"}, i2{L"i_2"};
  std::vector<sequant::Index> const ab{i1, i2}, b{i2};
  sequant::eval::RichSchedule rich;
  rich.cells.push_back(orderedsched_nest_cell(0, 4000, ab, {0, 1}, {{0, 30}}));
  rich.cells.push_back(
      orderedsched_nest_cell(1, 4001, b, {1}, {{10, 20}, {11, 30}}));
  rich.cells.push_back(orderedsched_nest_cell(2, 4002, {}, {}, {{20, 20}}));
  rich.cells.push_back(orderedsched_nest_cell(3, 4003, ab, {0, 1}, {{30, 30}}));
  // ValueCell::carried (distinct from the per-occurrence carried
  // orderedsched_nest_cell already sets) is read by cell_table_builder.hpp
  // (slicing_instance) and compute_sliced_mode_assignment, never by
  // build_ordered_schedule itself; fill it in for orderedsched_validated_
  // table below (see the two-nest fixture above).
  for (auto& vc : rich.cells)
    if (!vc.occurrences.empty()) vc.carried = vc.occurrences.front().carried;
  orderedsched_record_loop_kinds(rich);
  sequant::eval::LegalitySchedule legality;
  legality.cells.push_back(
      orderedsched_nest_legality(4000, ab, LoopRole::LoopCarried));
  legality.cells.push_back(
      orderedsched_nest_legality(4001, b, LoopRole::LoopLocal));
  // P (the occurrence at point 10) sits at root, outside V's loop, and so
  // reads V assembled over it; X (point 11) reads it per batch.
  legality.cells.back().per_axis.front().per_occurrence = {
      {10, sequant::eval::OccurrenceRole::Assembled},
      {11, sequant::eval::OccurrenceRole::Lockstep}};
  legality.cells.push_back(
      orderedsched_nest_legality(4002, {}, LoopRole::LoopLocal));
  legality.cells.push_back(
      orderedsched_nest_legality(4003, ab, LoopRole::LoopCarried));
  sequant::BatchPolicy policy;
  policy.is_batchable_external_index = [](sequant::Index const& ix) {
    return ix.basis().base_key() == L"i";
  };
  auto const sched =
      sequant::eval::build_ordered_schedule(rich, legality, policy, {L"i"});
  REQUIRE(well_formed(sched));
  auto const roots = orderedsched_root_blocks(sched);
  REQUIRE(roots.size() == 2);  // one nest, passes 0 and 1
  std::vector<std::pair<std::size_t, std::optional<sequant::eval::OutputKind>>>
      p0;
  orderedsched_collect_productions(*roots[0], p0);
  // V (id 1) built in pass 0 and scattered exactly once (over the inner
  // instance; no escape at the outer one it is invariant to)
  CHECK(std::count_if(p0.begin(), p0.end(), [](auto const& e) {
          return e.first == 1 && e.second == std::nullopt;
        }) == 1);
  CHECK(std::count_if(p0.begin(), p0.end(), [](auto const& e) {
          return e.first == 1 &&
                 e.second == sequant::eval::OutputKind::AccumulateScatter;
        }) == 1);
  auto const table = orderedsched_validated_table(rich, sched);
  // V's Assemble cell resides at root and is formed once per outer batch
  bool found = false;
  for (auto const& c : table.cells)
    if (c.value_id == 1 &&
        c.production.kind == sequant::eval::ProductionKind::Assemble) {
      found = true;
      CHECK(sequant::eval::detail::residency_scope(c).path.empty());
      CHECK(c.produce_if_absent);
      CHECK_FALSE(c.scope.path.empty());  // produced inside the outer loop
    }
  CHECK(found);
}

// NOTE (fixture, not builder): same single-consumer-lift issue as above --
// with only X reading V, V's pass is lifted to exactly X's pass and no
// later-pass reader is ever detected. A same-pass second reader P is added
// for the same reason as in the invariant-outer fixture above. V is
// Reduction on i_2 (the inner instance, slot 1) and LoopLocal on i_1 (the
// outer instance, slot 0): the materialization rule leaves the already-summed
// inner instance as-is and adds a scatter at the outer one, chaining a sum
// then a scatter so V's assembled form reaches root. X is LoopCarried on
// both axes (not LoopLocal), for the same zero-consumer/root-residency
// reason as the invariant-outer fixture above.
TEST_CASE("per-nest-reduced-sum-scatter",
          "[ordered-schedule][per-nest-split]") {
  using sequant::eval::LoopRole;
  sequant::Index const i1{L"i_1"}, i2{L"i_2"};
  std::vector<sequant::Index> const ab{i1, i2};
  sequant::eval::RichSchedule rich;
  rich.cells.push_back(orderedsched_nest_cell(0, 5000, ab, {0, 1}, {{0, 30}}));
  rich.cells.push_back(
      orderedsched_nest_cell(1, 5001, {i1}, {0}, {{10, 20}, {11, 30}}));
  rich.cells.push_back(orderedsched_nest_cell(2, 5002, {}, {}, {{20, 20}}));
  rich.cells.push_back(orderedsched_nest_cell(3, 5003, ab, {0, 1}, {{30, 30}}));
  for (auto& occ : rich.cells[1].occurrences)
    occ.reduced_slot.push_back({i2, 1});
  // ValueCell::carried (distinct from the per-occurrence carried
  // orderedsched_nest_cell already sets) is read by cell_table_builder.hpp
  // (slicing_instance) and compute_sliced_mode_assignment, never by
  // build_ordered_schedule itself; fill it in for orderedsched_validated_
  // table below (see the two-nest fixture above). V's Reduction axis (i_2)
  // is not part of occ.carried (it is a reduced_slot mode, not a sliced
  // one), so this correctly leaves V's own carried set to just i_1.
  for (auto& vc : rich.cells)
    if (!vc.occurrences.empty()) vc.carried = vc.occurrences.front().carried;
  orderedsched_record_loop_kinds(rich);
  sequant::eval::LegalitySchedule legality;
  legality.cells.push_back(
      orderedsched_nest_legality(5000, ab, LoopRole::LoopCarried));
  {
    sequant::eval::CellLegality cl;
    cl.hash = 5001;
    sequant::eval::AxisClass a1;
    a1.axis = i1;
    a1.role = LoopRole::LoopLocal;
    sequant::eval::AxisClass a2;
    a2.axis = i2;
    a2.role = LoopRole::Reduction;
    cl.per_axis = {a1, a2};
    legality.cells.push_back(cl);
  }
  legality.cells.push_back(
      orderedsched_nest_legality(5002, {}, LoopRole::LoopLocal));
  legality.cells.push_back(
      orderedsched_nest_legality(5003, ab, LoopRole::LoopCarried));
  sequant::BatchPolicy policy;
  policy.is_batchable_external_index = [](sequant::Index const& ix) {
    return ix.basis().base_key() == L"i";
  };
  auto const sched =
      sequant::eval::build_ordered_schedule(rich, legality, policy, {L"i"});
  REQUIRE(well_formed(sched));
  auto const roots = orderedsched_root_blocks(sched);
  REQUIRE(roots.size() == 2);  // one nest, passes 0 and 1
  std::vector<std::pair<std::size_t, std::optional<sequant::eval::OutputKind>>>
      p0;
  orderedsched_collect_productions(*roots[0], p0);
  // V (id 1): a Reduction-kind escape (the sum over the inner instance) and
  // an AccumulateScatter escape (over the outer instance), and exactly one
  // BuildStep.
  CHECK(std::count_if(p0.begin(), p0.end(), [](auto const& e) {
          return e.first == 1 &&
                 e.second == sequant::eval::OutputKind::AccumulateSum;
        }) == 1);
  CHECK(std::count_if(p0.begin(), p0.end(), [](auto const& e) {
          return e.first == 1 &&
                 e.second == sequant::eval::OutputKind::AccumulateScatter;
        }) == 1);
  CHECK(std::count_if(p0.begin(), p0.end(), [](auto const& e) {
          return e.first == 1 && e.second == std::nullopt;
        }) == 1);
  auto const table = orderedsched_validated_table(rich, sched);
  // V's OUTERMOST Assemble cell (the end of the sum-then-scatter chain, at
  // the shallowest scope) resides at root; the inner Sum-kind Assemble
  // (still bound to the outer, i_1 instance) legitimately does not.
  bool found = false;
  sequant::eval::TableCell const* outermost = nullptr;
  for (auto const& c : table.cells)
    if (c.value_id == 1 &&
        c.production.kind == sequant::eval::ProductionKind::Assemble) {
      found = true;
      if (!outermost || c.scope.path.size() < outermost->scope.path.size())
        outermost = &c;
    }
  CHECK(found);
  REQUIRE(outermost != nullptr);
  CHECK(sequant::eval::detail::residency_scope(*outermost).path.empty());
}

// Review fix round 1, Important 1: a depth can legitimately carry BOTH a
// LoopLocal mode and a Reduction mode of the SAME value (a reduce+carry-style
// collapse at one depth -- the role loop's own comment at the escape
// emission above already contemplates this for a reduce+carry PAIR). Same
// shape as the inner-escape fixture above, except V's Reduction mode (i_2)
// resolves through reduced_slot to the SAME fusion slot as its own LoopLocal
// mode (i_1, slot 0) instead of a distinct inner slot, so both land at ONE
// depth. The materialization rule must upgrade that depth's escape from
// AccumulateSum (the role loop's own reduction escape) to AccumulateScatter:
// the loop-local mode's batches are disjoint, so summing them would silently
// combine values that must stay separate.
TEST_CASE("per-nest-shared-depth-upgrade",
          "[ordered-schedule][per-nest-split]") {
  using sequant::eval::LoopRole;
  sequant::Index const i1{L"i_1"}, i2{L"i_2"};
  std::vector<sequant::Index> const ab{i1, i2};
  sequant::eval::RichSchedule rich;
  rich.cells.push_back(orderedsched_nest_cell(0, 6000, ab, {0, 1}, {{0, 30}}));
  rich.cells.push_back(
      orderedsched_nest_cell(1, 6001, {i1}, {0}, {{10, 20}, {11, 30}}));
  rich.cells.push_back(orderedsched_nest_cell(2, 6002, {}, {}, {{20, 20}}));
  rich.cells.push_back(orderedsched_nest_cell(3, 6003, ab, {0, 1}, {{30, 30}}));
  for (auto& occ : rich.cells[1].occurrences)
    occ.reduced_slot.push_back({i2, 0});  // SAME slot as i_1: one depth
  for (auto& vc : rich.cells)
    if (!vc.occurrences.empty()) vc.carried = vc.occurrences.front().carried;
  orderedsched_record_loop_kinds(rich);
  sequant::eval::LegalitySchedule legality;
  legality.cells.push_back(
      orderedsched_nest_legality(6000, ab, LoopRole::LoopCarried));
  {
    sequant::eval::CellLegality cl;
    cl.hash = 6001;
    sequant::eval::AxisClass a1;
    a1.axis = i1;
    a1.role = LoopRole::LoopLocal;
    sequant::eval::AxisClass a2;
    a2.axis = i2;
    a2.role = LoopRole::Reduction;
    cl.per_axis = {a1, a2};
    legality.cells.push_back(cl);
  }
  legality.cells.push_back(
      orderedsched_nest_legality(6002, {}, LoopRole::LoopLocal));
  legality.cells.push_back(
      orderedsched_nest_legality(6003, ab, LoopRole::LoopCarried));
  sequant::BatchPolicy policy;
  policy.is_batchable_external_index = [](sequant::Index const& ix) {
    return ix.basis().base_key() == L"i";
  };
  auto const sched =
      sequant::eval::build_ordered_schedule(rich, legality, policy, {L"i"});
  REQUIRE(well_formed(sched));
  auto const roots = orderedsched_root_blocks(sched);
  REQUIRE(roots.size() == 2);
  std::vector<std::pair<std::size_t, std::optional<sequant::eval::OutputKind>>>
      p0;
  orderedsched_collect_productions(*roots[0], p0);
  // V (id 1): exactly one escape at the shared depth, and it is a Scatter,
  // not a Sum -- the dominance upgrade fired.
  CHECK(std::count_if(p0.begin(), p0.end(), [](auto const& e) {
          return e.first == 1 &&
                 e.second == sequant::eval::OutputKind::AccumulateScatter;
        }) == 1);
  CHECK(std::count_if(p0.begin(), p0.end(), [](auto const& e) {
          return e.first == 1 &&
                 e.second == sequant::eval::OutputKind::AccumulateSum;
        }) == 0);
}

// Review fix round 1, Important 2: the outside-nest tripwire fires only when
// the value has NO role-driven escape (checked BEFORE the materialization rule
// runs); a value that DOES have one is exempt, since that escape already
// assembles a full form with root residency that any later-pass reader, in any
// nest, can see. This pins the POSITIVE case (mirrors the existing [levels]
// "straddling passes" fixture, but checks the exact throw message under this
// task's own tag): V is LoopLocal only (no role escape) in nest A (i_4, i_5),
// feeds C (LoopCarried on i_4, same pass -- makes "i" genuine) and is ALSO read
// directly by X, LoopLocal on the disjoint i_6 (its own nest B), at a later
// pass -- V's own nest never opens for X, so legality and the schedule
// disagree.
TEST_CASE("per-nest-no-escape-throws", "[ordered-schedule][per-nest-split]") {
  using sequant::eval::LoopRole;
  sequant::Index const i4{L"i_4"}, i5{L"i_5"}, i6{L"i_6"};

  sequant::eval::RichSchedule rich;
  {
    sequant::eval::ValueCell vc{};
    vc.value_id = 0;
    vc.hash = 7100;
    sequant::eval::OccurrenceRec o1{};
    o1.point = 11;
    o1.consumer_point = 20;  // feeds C
    o1.carried = {i4, i5};
    o1.loop_slot = {0, 1};
    vc.occurrences.push_back(o1);
    sequant::eval::OccurrenceRec o2{};
    o2.point = 12;
    o2.consumer_point = 30;  // read directly by X
    o2.carried = {i4, i5};
    o2.loop_slot = {0, 1};
    vc.occurrences.push_back(o2);
    rich.cells.push_back(std::move(vc));
  }
  {
    sequant::eval::ValueCell vc{};
    vc.value_id = 1;
    vc.hash = 7101;
    sequant::eval::OccurrenceRec o{};
    o.point = 20;
    o.consumer_point = 30;  // read by X
    o.carried = {i4};
    o.loop_slot = {0};
    vc.occurrences.push_back(o);
    rich.cells.push_back(std::move(vc));
  }
  {
    sequant::eval::ValueCell vc{};  // X: LoopLocal on i_6, a disjoint nest
                                    // from V's own (slots 0, 1)
    vc.value_id = 2;
    vc.hash = 7102;
    sequant::eval::OccurrenceRec o{};
    o.point = 30;
    o.consumer_point = 30;  // root
    o.carried = {i6};
    o.loop_slot = {2};
    vc.occurrences.push_back(o);
    rich.cells.push_back(std::move(vc));
  }

  sequant::eval::LegalitySchedule legality;
  {
    sequant::eval::CellLegality cl;  // V
    cl.hash = 7100;
    cl.per_axis.push_back({i4, LoopRole::LoopLocal});
    cl.per_axis.push_back({i5, LoopRole::LoopLocal});
    legality.cells.push_back(cl);
  }
  {
    sequant::eval::CellLegality cl;  // C
    cl.hash = 7101;
    cl.per_axis.push_back({i4, LoopRole::LoopCarried});
    cl.forced_split_axes.push_back(i4);
    legality.cells.push_back(cl);
  }
  {
    sequant::eval::CellLegality cl;  // X: LoopLocal on i_6, its own nest
    cl.hash = 7102;
    cl.per_axis.push_back({i6, LoopRole::LoopLocal});
    legality.cells.push_back(cl);
  }

  sequant::BatchPolicy policy;
  policy.is_batchable_external_index = [](sequant::Index const& ix) {
    return ix.basis().base_key() == L"i";
  };

  REQUIRE_THROWS_WITH(
      sequant::eval::build_ordered_schedule(rich, legality, policy, {L"i"}),
      Catch::Matchers::ContainsSubstring("legality and the schedule disagree"));
}

// Re-review fix round 2 (residual gap in fix round 1's Important 2): the
// tripwire's precondition must be scoped to the SPECIFIC LoopLocal instance
// that would otherwise silently vanish, not to "any role escape anywhere in
// the nest" -- a value can have TWO instances of its own nest at DIFFERENT
// depths, one role-escaped and one not, and the unescaped one is exactly as
// invisible to an outside-nest later-pass reader as it would be if the value
// had no role escape at all. V has i_1 (LoopLocal, its own home) and i_2
// (Reduction, escaped via reduced_slot) at TWO DIFFERENT depths of one nest;
// X reads V from a disjoint nest at a later pass, with no same-nest later-
// pass reader to trigger the materialization rule for i_1's own instance -- so
// i_1's per-batch form is never delivered to root, and legality and the
// schedule disagree, even though i_2 IS role-escaped.
TEST_CASE("per-nest-partial-escape-throws",
          "[ordered-schedule][per-nest-split]") {
  using sequant::eval::LoopRole;
  sequant::Index const i1{L"i_1"}, i2{L"i_2"}, i3{L"i_3"};
  std::vector<sequant::Index> const ab{i1, i2};
  sequant::eval::RichSchedule rich;
  rich.cells.push_back(orderedsched_nest_cell(0, 8000, ab, {0, 1}, {{0, 30}}));
  rich.cells.push_back(
      orderedsched_nest_cell(1, 8001, {i1}, {0}, {{10, 20}, {11, 30}}));
  rich.cells.push_back(orderedsched_nest_cell(2, 8002, {}, {}, {{20, 20}}));
  rich.cells.push_back(orderedsched_nest_cell(3, 8003, {i3}, {2}, {{30, 30}}));
  for (auto& occ : rich.cells[1].occurrences)
    occ.reduced_slot.push_back({i2, 1});
  sequant::eval::LegalitySchedule legality;
  legality.cells.push_back(
      orderedsched_nest_legality(8000, ab, LoopRole::LoopCarried));
  {
    sequant::eval::CellLegality cl;  // V: i_1 LoopLocal (unescaped, its own
                                     // home), i_2 Reduction (escaped)
    cl.hash = 8001;
    sequant::eval::AxisClass a1;
    a1.axis = i1;
    a1.role = LoopRole::LoopLocal;
    sequant::eval::AxisClass a2;
    a2.axis = i2;
    a2.role = LoopRole::Reduction;
    cl.per_axis = {a1, a2};
    legality.cells.push_back(cl);
  }
  legality.cells.push_back(
      orderedsched_nest_legality(8002, {}, LoopRole::LoopLocal));
  legality.cells.push_back(  // X: LoopLocal on i_3, a disjoint nest from
                             // V's own (slots 0, 1)
      orderedsched_nest_legality(8003, {i3}, LoopRole::LoopLocal));
  sequant::BatchPolicy policy;
  policy.is_batchable_external_index = [](sequant::Index const& ix) {
    return ix.basis().base_key() == L"i";
  };
  REQUIRE_THROWS_WITH(
      sequant::eval::build_ordered_schedule(rich, legality, policy, {L"i"}),
      Catch::Matchers::ContainsSubstring("legality and the schedule disagree"));
}

// ===========================================================================
// A value read assembled by a consumer produced INSIDE its nest, above the
// instance it is assembled over: W{a_1,a_2} sliced by (a,0) at depth 1 and
// (a,1) at depth 2; R{a_1} = sum_{a_2} W X is built per a_1 batch and reads
// W over the whole a_2 range, and the root reads R whole. W is lockstep on
// (a,0) and assembled on (a,1) at its one occurrence; R is assembled at its
// one occurrence (LoopCarried, scattered out to the root). The depth-2
// block scatters W's a_2-assembled form, bound to the current a_1 iteration,
// and R is produced after it inside the depth-1 block: one traversal, no
// root-resident W, no pass split. (Bumping R to a later pass would
// re-traverse the a_1 loop and materialize all of W.)
// ===========================================================================
TEST_CASE("assembled-reader-same-pass", "[ordered-schedule]") {
  using sequant::Index;
  using sequant::eval::LoopRole;
  using sequant::eval::OccurrenceRole;
  using sequant::eval::OutputKind;
  Index const a1{L"a_1"}, a2{L"a_2"};

  sequant::eval::RichSchedule rich;
  // W: point 0, read by R (point 10); R: read by the root (point 20).
  rich.cells.push_back(
      orderedsched_nest_cell(0, 7000, {a1, a2}, {0, 1}, {{0, 10}}));
  rich.cells.push_back(orderedsched_nest_cell(1, 7001, {a1}, {0}, {{10, 20}}));
  rich.cells.push_back(orderedsched_nest_cell(2, 7002, {}, {}, {{20, 20}}));
  for (auto& vc : rich.cells)
    if (!vc.occurrences.empty()) vc.carried = vc.occurrences.front().carried;
  rich.loop_kind[{L"a", 0}] = sequant::BatchModeType::External;
  rich.loop_kind[{L"a", 1}] = sequant::BatchModeType::External;

  sequant::eval::LegalitySchedule legality;
  {
    sequant::eval::CellLegality cl;
    cl.hash = 7000;
    cl.per_axis.push_back(
        {a1, LoopRole::LoopLocal, {{0, OccurrenceRole::Lockstep}}});
    cl.per_axis.push_back(
        {a2, LoopRole::LoopLocal, {{0, OccurrenceRole::Assembled}}});
    cl.home_floor = {a1, a2};
    legality.cells.push_back(cl);
  }
  {
    sequant::eval::CellLegality cl;
    cl.hash = 7001;
    cl.per_axis.push_back(
        {a1, LoopRole::LoopCarried, {{10, OccurrenceRole::Assembled}}});
    cl.forced_split_axes = {a1};
    legality.cells.push_back(cl);
  }
  {
    sequant::eval::CellLegality cl;
    cl.hash = 7002;
    legality.cells.push_back(cl);
  }

  sequant::BatchPolicy policy;
  policy.is_batchable_external_index = [](Index const& ix) {
    return ix.basis().base_key() == L"a";
  };
  auto const sched =
      sequant::eval::build_ordered_schedule(rich, legality, policy, {L"a"});
  REQUIRE(well_formed(sched));

  // One traversal of the a_1 loop.
  auto const roots = orderedsched_root_blocks(sched);
  REQUIRE(roots.size() == 1);
  sequant::eval::ScopeBlock const& outer = *roots.front();
  CHECK(outer.level.depth == 1);
  // Only R leaves the a_1 loop; W is not delivered to root.
  REQUIRE(outer.outputs.size() == 1);
  CHECK(outer.outputs.front() ==
        std::make_pair(std::size_t{1}, OutputKind::AccumulateScatter));
  // Inside it: the depth-2 block builds W and scatters it.
  sequant::eval::ScopeBlock const* inner = nullptr;
  for (auto const& st : outer.steps)
    if (auto const* b = std::get_if<sequant::eval::ScopeBlock>(&st.value))
      inner = b;
  REQUIRE(inner != nullptr);
  CHECK(inner->level.depth == 2);
  CHECK(
      std::any_of(inner->steps.begin(), inner->steps.end(), [](auto const& st) {
        auto const* bs = std::get_if<sequant::eval::BuildStep>(&st.value);
        return bs && bs->value_id == 0;
      }));
  REQUIRE(inner->outputs.size() == 1);
  CHECK(inner->outputs.front() ==
        std::make_pair(std::size_t{0}, OutputKind::AccumulateScatter));
  orderedsched_validated_table(rich, sched);
}

// ===========================================================================
// The other side of the test above: an assembled reader produced INSIDE the
// instance it reads assembled over needs a later pass. W{a_1,a_2} is sliced
// by (a,0) at depth 1 and (a,1) at depth 2 and has two readers: L{a_1,a_2},
// which reads it in lockstep on both (built under both loops, scattered out
// as a carried value), and R{a_2}, which reads it in lockstep on a_2 only --
// its record names (a,1) but not (a,0) as enclosing -- while the chain places
// R at depth 2, inside (a,0). The traversal that builds W per batch can only
// hand R the current a_1 batch, so R is bumped to pass 1 (the predicate
// build_ordered_schedule resolves from the chain, not a hand-rolled one), W
// is materialized to a root-resident form for it, and the nest becomes two
// pass blocks. The table validates.
// ===========================================================================
TEST_CASE("assembled-reader-bumped", "[ordered-schedule][per-nest-split]") {
  using sequant::Index;
  using sequant::eval::LoopRole;
  using sequant::eval::OccurrenceRole;
  using sequant::eval::OutputKind;
  Index const a1{L"a_1"}, a2{L"a_2"};

  sequant::eval::RichSchedule rich;
  // W: point 0 read by L (point 10), point 1 read by R (point 20); L and R
  // are read by the root (point 30).
  rich.cells.push_back(
      orderedsched_nest_cell(0, 7100, {a1, a2}, {0, 1}, {{0, 10}, {1, 20}}));
  rich.cells.push_back(
      orderedsched_nest_cell(1, 7101, {a1, a2}, {0, 1}, {{10, 30}}));
  rich.cells.push_back(orderedsched_nest_cell(2, 7102, {a2}, {1}, {{20, 30}}));
  rich.cells.push_back(orderedsched_nest_cell(3, 7103, {}, {}, {{30, 30}}));
  for (auto& vc : rich.cells)
    if (!vc.occurrences.empty()) vc.carried = vc.occurrences.front().carried;
  rich.loop_kind[{L"a", 0}] = sequant::BatchModeType::External;
  rich.loop_kind[{L"a", 1}] = sequant::BatchModeType::External;

  sequant::eval::LegalitySchedule legality;
  {
    sequant::eval::CellLegality cl;  // W
    cl.hash = 7100;
    cl.per_axis.push_back(
        {a1,
         LoopRole::LoopLocal,
         {{0, OccurrenceRole::Lockstep}, {1, OccurrenceRole::Assembled}}});
    cl.per_axis.push_back(
        {a2,
         LoopRole::LoopLocal,
         {{0, OccurrenceRole::Lockstep}, {1, OccurrenceRole::Lockstep}}});
    cl.home_floor = {a1, a2};
    legality.cells.push_back(cl);
  }
  {
    sequant::eval::CellLegality cl;  // L
    cl.hash = 7101;
    cl.per_axis.push_back(
        {a1, LoopRole::LoopCarried, {{10, OccurrenceRole::Assembled}}});
    cl.per_axis.push_back(
        {a2, LoopRole::LoopCarried, {{10, OccurrenceRole::Assembled}}});
    cl.forced_split_axes = {a1, a2};
    legality.cells.push_back(cl);
  }
  {
    sequant::eval::CellLegality cl;  // R
    cl.hash = 7102;
    cl.per_axis.push_back(
        {a2, LoopRole::LoopCarried, {{20, OccurrenceRole::Assembled}}});
    cl.forced_split_axes = {a2};
    legality.cells.push_back(cl);
  }
  {
    sequant::eval::CellLegality cl;  // root
    cl.hash = 7103;
    legality.cells.push_back(cl);
  }

  sequant::BatchPolicy policy;
  policy.is_batchable_external_index = [](Index const& ix) {
    return ix.basis().base_key() == L"a";
  };
  auto const sched =
      sequant::eval::build_ordered_schedule(rich, legality, policy, {L"a"});
  REQUIRE(well_formed(sched));

  // Two passes of the a_1 loop: W and L in pass 0, R in pass 1.
  auto const roots = orderedsched_root_blocks(sched);
  REQUIRE(roots.size() == 2);
  std::vector<int> lats;
  for (auto const* b : roots) lats.push_back(b->latitude_ordinal);
  CHECK(lats == std::vector<int>{0, 1});
  std::vector<std::pair<std::size_t, std::optional<OutputKind>>> p[2];
  for (int k = 0; k < 2; ++k) orderedsched_collect_productions(*roots[k], p[k]);
  auto const has = [](auto const& v, std::size_t id,
                      std::optional<OutputKind> kind) {
    return std::any_of(v.begin(), v.end(), [&](auto const& e) {
      return e.first == id && e.second == kind;
    });
  };
  // pass 0 builds W per batch and scatters it out of both instances (the
  // root-resident form R reads), and produces L
  CHECK(has(p[0], 0, std::nullopt));
  CHECK(has(p[0], 0, OutputKind::AccumulateScatter));
  CHECK(has(p[1], 2, OutputKind::AccumulateScatter));
  CHECK_FALSE(has(p[1], 0, std::nullopt));
  CHECK_FALSE(has(p[0], 2, OutputKind::AccumulateScatter));
  CHECK(std::count_if(roots[0]->outputs.begin(), roots[0]->outputs.end(),
                      [](auto const& o) {
                        return o.first == 0 &&
                               o.second == OutputKind::AccumulateScatter;
                      }) == 1);
  orderedsched_validated_table(rich, sched);
}

namespace {

// A value read assembled over its inner loop by a reader in a later pass,
// which builds the value again. W{o,n} is sliced by the loop over o (slot 0
// of its space, outermost) and by the loop over n (slot \p inner of its
// space, inside it). L{o,m} reads W in lockstep on both loops and leaves
// both scattered (carried); its mode m is sliced by the loop over n. R{o}
// reads W assembled over the inner loop, from inside the outer one, and
// reads L complete, which puts R in pass 1. W stays in pass 0 with L, and is
// built again in pass 1 for R, which reads the form assembled there.
std::pair<sequant::eval::RichSchedule, sequant::eval::LegalitySchedule>
orderedsched_later_assembled_reader_fixture(sequant::Index const& o,
                                            sequant::Index const& n,
                                            sequant::Index const& m,
                                            int inner) {
  using sequant::eval::LoopRole;
  using sequant::eval::OccurrenceRole;
  sequant::eval::RichSchedule rich;
  // W: point 0 read by L (point 10), point 1 read by R (point 20); L read by
  // R; R a forest root
  rich.cells.push_back(
      orderedsched_nest_cell(0, 7300, {o, n}, {0, inner}, {{0, 10}, {1, 20}}));
  rich.cells.push_back(
      orderedsched_nest_cell(1, 7301, {o, m}, {0, inner}, {{10, 20}}));
  rich.cells.push_back(orderedsched_nest_cell(2, 7302, {o}, {0}, {{20, 20}}));
  for (auto& vc : rich.cells)
    if (!vc.occurrences.empty()) vc.carried = vc.occurrences.front().carried;
  rich.loop_kind[{sequant::eval::loop_space_key(o), 0}] =
      sequant::BatchModeType::External;
  rich.loop_kind[{sequant::eval::loop_space_key(n), inner}] =
      sequant::BatchModeType::External;

  sequant::eval::LegalitySchedule legality;
  {
    sequant::eval::CellLegality cl;  // W
    cl.hash = 7300;
    cl.per_axis.push_back(
        {o,
         LoopRole::LoopLocal,
         {{0, OccurrenceRole::Lockstep}, {1, OccurrenceRole::Lockstep}}});
    cl.per_axis.push_back(
        {n,
         LoopRole::LoopLocal,
         {{0, OccurrenceRole::Lockstep}, {1, OccurrenceRole::Assembled}}});
    cl.home_floor = {o, n};
    legality.cells.push_back(cl);
  }
  {
    sequant::eval::CellLegality cl;  // L
    cl.hash = 7301;
    cl.per_axis.push_back(
        {o, LoopRole::LoopCarried, {{10, OccurrenceRole::Assembled}}});
    cl.per_axis.push_back(
        {m, LoopRole::LoopCarried, {{10, OccurrenceRole::Assembled}}});
    cl.forced_split_axes = {o, m};
    legality.cells.push_back(cl);
  }
  {
    sequant::eval::CellLegality cl;  // R
    cl.hash = 7302;
    cl.per_axis.push_back(
        {o, LoopRole::LoopCarried, {{20, OccurrenceRole::Assembled}}});
    cl.forced_split_axes = {o};
    legality.cells.push_back(cl);
  }
  return {std::move(rich), std::move(legality)};
}

// The schedule of orderedsched_later_assembled_reader_fixture: the outer loop
// once per pass; W assembled only in pass 1, where R reads it; and a cell
// table that validates, every assembled form of W read.
void orderedsched_check_later_assembled_reader(
    sequant::eval::RichSchedule const& rich, OrderedSchedule const& sched) {
  using sequant::eval::ProductionKind;
  REQUIRE(well_formed(sched));
  auto const roots = orderedsched_root_blocks(sched);
  REQUIRE(roots.size() == 2);
  CHECK(roots[0]->latitude_ordinal == 0);
  CHECK(roots[1]->latitude_ordinal == 1);
  std::vector<std::pair<std::size_t, std::optional<OutputKind>>> p[2];
  for (int k = 0; k < 2; ++k) orderedsched_collect_productions(*roots[k], p[k]);
  auto const has = [](auto const& v, std::size_t id,
                      std::optional<OutputKind> kind) {
    return std::any_of(v.begin(), v.end(), [&](auto const& e) {
      return e.first == id && e.second == kind;
    });
  };
  // pass 0 builds W for L and scatters L; nothing in it reads W assembled
  CHECK(has(p[0], 0, std::nullopt));
  CHECK(has(p[0], 1, OutputKind::AccumulateScatter));
  CHECK_FALSE(has(p[0], 0, OutputKind::AccumulateScatter));
  // pass 1 builds W again, assembles it over the inner loop for R and
  // scatters R
  CHECK(has(p[1], 0, std::nullopt));
  CHECK(has(p[1], 0, OutputKind::AccumulateScatter));
  CHECK(has(p[1], 2, OutputKind::AccumulateScatter));
  CHECK_FALSE(has(p[1], 1, OutputKind::AccumulateScatter));

  // no cell is left unread at a non-root scope (the table's life rule)
  auto const table = orderedsched_validated_table(rich, sched);
  std::vector<char> read(table.cells.size(), 0);
  for (auto const& r : table.reads) read[r.source] = 1;
  for (auto const& c : table.cells)
    if (c.production.kind == ProductionKind::Assemble)
      read[c.production.source] = 1;
  std::size_t w_assembled = 0;
  for (std::size_t c = 0; c < table.cells.size(); ++c) {
    auto const& cell = table.cells[c];
    if (cell.value_id != 0 || cell.production.kind != ProductionKind::Assemble)
      continue;
    ++w_assembled;
    CHECK(read[c]);
    REQUIRE_FALSE(cell.scope.path.empty());
    CHECK(cell.scope.path.front().second == 1);  // the pass of the block
  }
  CHECK(w_assembled == 1);
  // and R reads that form
  CHECK(std::any_of(table.reads.begin(), table.reads.end(), [&](auto const& r) {
    return table.cells[r.consumer].value_id == 2 && r.operand_value_id == 0 &&
           table.cells[r.source].production.kind == ProductionKind::Assemble;
  }));
}

}  // namespace

// A value read assembled over its inner loop only by a reader of a later
// pass, which builds the value again: the pass of the value builds it per
// batch for its lockstep reader and must not assemble it, since nothing in
// that pass reads the assembled form (it would be a cell nobody reads, at a
// scope inside the outer loop). Both loops over one space.
TEST_CASE("assembled-reader-later-pass", "[ordered-schedule][per-nest-split]") {
  Index const i1{L"i_1"}, i2{L"i_2"};
  auto const [rich, legality] =
      orderedsched_later_assembled_reader_fixture(i1, i2, i2, 1);
  sequant::BatchPolicy policy;
  policy.is_batchable_external_index = [](Index const& ix) {
    return ix.basis().base_key() == L"i";
  };
  auto const sched =
      sequant::eval::build_ordered_schedule(rich, legality, policy, {L"i"});
  orderedsched_check_later_assembled_reader(rich, sched);
}

// As assembled-reader-later-pass, with the loop over a Kramers-union space
// outside one loop over both flavours of it, as the Kramers-blind loop fusion
// makes them: W is sliced by the union loop and the ↑ flavour of the inner
// one, L in lockstep with it by the union loop and the ↓ flavour.
TEST_CASE("assembled-reader-later-pass-doublet",
          "[ordered-schedule][per-nest-split][doublet]") {
  auto isr =
      sequant::mbpt::make_min_sr_spaces(sequant::mbpt::SpinConvention::None);
  sequant::mbpt::add_fermi_spin(*isr);
  auto ctx = sequant::get_default_context_snapshot();
  ctx.set(isr);
  auto ctx_resetter = sequant::set_scoped_default_context(std::move(ctx));
  Index const i1{L"i_1"}, up2{L"i↑_2"}, down2{L"i↓_2"};
  struct ErasureGuard {
    ~ErasureGuard() { sequant::eval::set_loop_space_erasure(nullptr); }
  } const erasure_guard;
  sequant::eval::set_loop_space_erasure(
      [up = up2.space(), down = down2.space()](sequant::IndexSpace const& sp) {
        return sp == down ? up : sp;
      });
  REQUIRE(sequant::eval::loop_space_key(down2) ==
          sequant::eval::loop_space_key(up2));
  REQUIRE(sequant::eval::loop_space_key(i1) !=
          sequant::eval::loop_space_key(up2));

  auto const [rich, legality] =
      orderedsched_later_assembled_reader_fixture(i1, up2, down2, 0);
  sequant::BatchPolicy policy;
  policy.is_batchable_external_index = [](Index const&) { return true; };
  auto const sched = sequant::eval::build_ordered_schedule(
      rich, legality, policy,
      {sequant::eval::loop_space_key(i1), sequant::eval::loop_space_key(up2)});
  orderedsched_check_later_assembled_reader(rich, sched);
}

// X is produced below O in one nest (its reduction closes at chain depth 2),
// O is built at depth 0 and reads X, and R, built at depth 1, reads O. O can
// only be built once the sub-chain below it has closed, and R is produced
// inside that sub-chain, so R takes a later pass and O is pinned; T, the
// root result, follows R. Every value is LoopLocal as far as the legality
// roles go, so no other bumping rule is in play.
TEST_CASE("levels-subchain-awaited-build", "[ordered-schedule][levels]") {
  using sequant::eval::LoopRole;
  using Site = sequant::eval::detail::ForcedSplitSite;
  sequant::eval::RichSchedule rich;
  rich.cells.push_back(orderedsched_levels_cell(0, 1000, {{0, 10}}));   // X
  rich.cells.push_back(orderedsched_levels_cell(1, 1001, {{10, 20}}));  // O
  rich.cells.push_back(orderedsched_levels_cell(2, 1002, {{20, 30}}));  // R
  rich.cells.push_back(orderedsched_levels_cell(3, 1003, {{30, 30}}));  // T
  sequant::eval::LegalitySchedule legality;
  for (std::size_t h : {1000u, 1001u, 1002u, 1003u})
    legality.cells.push_back(
        orderedsched_levels_legality(h, LoopRole::LoopLocal));
  auto const g = sequant::eval::detail::ordered_schedule_dep_graph(rich);
  auto const levels = [&](std::vector<std::optional<Site>> const& sites) {
    return sequant::eval::detail::forced_split_levels(
        rich, legality, g, orderedsched_never_inside, orderedsched_never_inside,
        [&](std::size_t vid) { return sites.at(vid); });
  };
  std::optional<Site> const x{Site{7, std::nullopt, 2}};
  std::optional<Site> const r{Site{7, 1, 1}};
  std::optional<Site> const root{};

  {  // O built above R, X produced below O: R is bumped
    auto const lv = levels({x, Site{7, 0, 0}, r, root});
    CHECK(lv.pass(0) == 0);
    CHECK(lv.pass(1) == 0);
    CHECK(lv.pass(2) == 1);
    CHECK(lv.pass(3) == 1);
    CHECK(lv.pinned.count(1) == 1);
    for (auto const& [v, ops] : g.depends_on)
      for (std::size_t o : ops) CHECK(lv.pass(o) <= lv.pass(v));
  }
  {  // O built at root, above the whole nest: the same
    auto const lv = levels({x, root, r, root});
    CHECK(lv.pass(1) == 0);
    CHECK(lv.pass(2) == 1);
    CHECK(lv.pinned.count(1) == 1);
  }
  {  // O built in another nest: the same
    auto const lv = levels({x, Site{8, 5, 5}, r, root});
    CHECK(lv.pass(2) == 1);
  }
  {  // X produced no deeper than O: one block order serves both
    auto const lv = levels({Site{7, std::nullopt, 0}, Site{7, 0, 0}, r, root});
    CHECK(lv.max_pass == 0);
  }
  {  // O built at or below R: R is not in a sub-chain O waits on
    auto const lv = levels({x, Site{7, 1, 1}, r, root});
    CHECK(lv.max_pass == 0);
  }
  {  // O leaves its loop by an escape: the reduction and assembly rules' case
    auto const lv = levels({x, Site{7, std::nullopt, 0}, r, root});
    CHECK(lv.max_pass == 0);
  }
  {  // no site information: the rule is off
    auto const lv = sequant::eval::detail::forced_split_levels(
        rich, legality, g, orderedsched_never_inside,
        orderedsched_never_inside);
    CHECK(lv.max_pass == 0);
  }
}

// The same shape through the builder. One nest of four loops over one space
// (slots 0 > 1 > 2 > 3 in the chain); every value is loop-local on slot 0,
// the enclosing loop. X is also loop-local on slot 1 and reduced over slot 3;
// O is loop-local on slot 1 and reads X; R is loop-local on slots 1 and 2 and
// reads O; T reduces R over all three. At slot 1's level O needs the inner
// block (X's reduction closes there) and the inner block needs O (R is built
// there): one pass has no order for the two. With R in a later pass the nest
// runs twice -- X and O first, then R and T. Slot 1 is an inner level of the
// nest, so it is sorted with both passes present and forked afterwards, and
// that sort must not order O against the block holding its later-pass
// reader.
TEST_CASE("per-nest-subchain-awaited-build",
          "[ordered-schedule][per-nest-split]") {
  using sequant::eval::LoopRole;
  using sequant::eval::OutputKind;
  sequant::Index const i1{L"i_1"}, i2{L"i_2"}, i3{L"i_3"}, i4{L"i_4"};

  sequant::eval::RichSchedule rich;
  {
    auto x = orderedsched_nest_cell(0, 9400, {i1, i2}, {0, 1}, {{100, 200}});
    for (auto& occ : x.occurrences) occ.reduced_slot = {{i4, 3}};
    rich.cells.push_back(std::move(x));
  }
  rich.cells.push_back(
      orderedsched_nest_cell(1, 9401, {i1, i2}, {0, 1}, {{200, 300}}));
  rich.cells.push_back(
      orderedsched_nest_cell(2, 9402, {i1, i2, i3}, {0, 1, 2}, {{300, 400}}));
  {
    auto t = orderedsched_nest_cell(3, 9403, {}, {}, {{400, 400}});
    for (auto& occ : t.occurrences)
      occ.reduced_slot = {{i1, 0}, {i2, 1}, {i3, 2}};
    rich.cells.push_back(std::move(t));
  }
  for (auto& vc : rich.cells)
    if (!vc.occurrences.empty()) vc.carried = vc.occurrences.front().carried;
  orderedsched_record_loop_kinds(rich);

  sequant::eval::LegalitySchedule legality;
  {
    sequant::eval::CellLegality cl;  // X
    cl.hash = 9400;
    cl.per_axis.push_back({i1, LoopRole::LoopLocal});
    cl.per_axis.push_back({i2, LoopRole::LoopLocal});
    cl.per_axis.push_back({i4, LoopRole::Reduction});
    legality.cells.push_back(cl);
  }
  legality.cells.push_back(
      orderedsched_nest_legality(9401, {i1, i2}, LoopRole::LoopLocal));
  legality.cells.push_back(
      orderedsched_nest_legality(9402, {i1, i2, i3}, LoopRole::LoopLocal));
  legality.cells.push_back(
      orderedsched_nest_legality(9403, {i1, i2, i3}, LoopRole::Reduction));

  sequant::BatchPolicy policy;
  policy.is_batchable_external_index = [](sequant::Index const& ix) {
    return ix.basis().base_key() == L"i";
  };
  auto const sched =
      sequant::eval::build_ordered_schedule(rich, legality, policy, {L"i"});
  REQUIRE(well_formed(sched));

  // One nest (slot 0 outermost), run twice.
  auto const roots = orderedsched_root_blocks(sched);
  REQUIRE(roots.size() == 2);
  std::vector<int> lats;
  for (auto const* b : roots) {
    CHECK(b->level.loop_slot == 0);
    lats.push_back(b->latitude_ordinal);
  }
  CHECK(lats == std::vector<int>{0, 1});
  std::vector<std::pair<std::size_t, std::optional<OutputKind>>> p[2];
  for (int k = 0; k < 2; ++k) orderedsched_collect_productions(*roots[k], p[k]);
  auto const has = [](auto const& v, std::size_t id,
                      std::optional<OutputKind> kind) {
    return std::any_of(v.begin(), v.end(), [&](auto const& e) {
      return e.first == id && e.second == kind;
    });
  };
  // pass 0: X's reduction, and O built per batch and scattered out for R
  CHECK(has(p[0], 0, OutputKind::AccumulateSum));
  CHECK(has(p[0], 1, std::nullopt));
  CHECK(has(p[0], 1, OutputKind::AccumulateScatter));
  CHECK_FALSE(has(p[0], 2, std::nullopt));
  // pass 1: R, and T's reductions
  CHECK(has(p[1], 2, std::nullopt));
  CHECK(has(p[1], 3, OutputKind::AccumulateSum));
  CHECK_FALSE(has(p[1], 1, std::nullopt));
  CHECK_FALSE(has(p[1], 0, OutputKind::AccumulateSum));

  orderedsched_validated_table(rich, sched);
}

// Only steps of one pass are ordered against each other. X is produced below
// O1 (its reduction closes at chain depth 3), O1 is built at depth 0 and reads
// X, and O2 (depth 1) reads O1, so O2 takes a later pass and O1 is pinned. O3
// (depth 2) reads O2, which depends on X only through O1: X and O1 belong to
// the earlier pass, whose blocks have closed, so in its own pass O2 needs
// nothing of the block that holds O3, and O3 shares that pass. As in the test
// above, the sites alone say where a value is produced; the legality roles
// only select which other rule, if any, bumps the first edge.
TEST_CASE("levels-steps-ordered-within-one-pass",
          "[ordered-schedule][levels]") {
  using sequant::eval::LoopRole;
  using Site = sequant::eval::detail::ForcedSplitSite;
  sequant::eval::RichSchedule rich;
  rich.cells.push_back(orderedsched_levels_cell(0, 1000, {{0, 10}}));   // X
  rich.cells.push_back(orderedsched_levels_cell(1, 1001, {{10, 20}}));  // O1
  rich.cells.push_back(orderedsched_levels_cell(2, 1002, {{20, 30}}));  // O2
  rich.cells.push_back(orderedsched_levels_cell(3, 1003, {{30, 40}}));  // O3
  rich.cells.push_back(orderedsched_levels_cell(4, 1004, {{40, 40}}));  // T
  auto const g = sequant::eval::detail::ordered_schedule_dep_graph(rich);
  std::vector<std::optional<Site>> const sites{Site{7, std::nullopt, 3},
                                               Site{7, 0, 0}, Site{7, 1, 1},
                                               Site{7, 2, 2}, std::nullopt};
  auto const site_of = [&](std::size_t vid) { return sites.at(vid); };

  SECTION("the first edge is bumped to break a cycle of steps") {
    sequant::eval::LegalitySchedule legality;
    for (std::size_t h : {1000u, 1001u, 1002u, 1003u, 1004u})
      legality.cells.push_back(
          orderedsched_levels_legality(h, LoopRole::LoopLocal));
    auto const lv = sequant::eval::detail::forced_split_levels(
        rich, legality, g, orderedsched_never_inside, orderedsched_never_inside,
        site_of);
    CHECK(lv.pass(0) == 0);
    CHECK(lv.pass(1) == 0);
    CHECK(lv.pass(2) == 1);
    CHECK(lv.pass(3) == 1);
    CHECK(lv.pass(4) == 1);
    CHECK(lv.pinned.count(1) == 1);
    CHECK(lv.pinned.count(2) == 0);
  }
  SECTION("the first edge bumps by another rule") {
    // X is loop-carried, so O1 is bumped past it; O2, below O1, is not
    // bumped again for the X that O1 read.
    sequant::eval::LegalitySchedule legality;
    legality.cells.push_back(
        orderedsched_levels_legality(1000, LoopRole::LoopCarried));
    for (std::size_t h : {1001u, 1002u, 1003u, 1004u})
      legality.cells.push_back(
          orderedsched_levels_legality(h, LoopRole::LoopLocal));
    auto const lv = sequant::eval::detail::forced_split_levels(
        rich, legality, g, orderedsched_never_inside, orderedsched_never_inside,
        site_of);
    CHECK(lv.pass(0) == 0);
    CHECK(lv.pass(1) == 1);
    CHECK(lv.pass(2) == 1);
    CHECK(lv.pass(3) == 1);
    CHECK(lv.max_pass == 1);
  }
  SECTION("a source in another nest whose awaited pass has closed") {
    // O1 is built in another nest and reads the loop-carried X of nest 7, so
    // it sits in the second pass. O2, in nest 7, reads O1 in that pass: nest
    // 7's second block needs the other nest's block, which needs only nest
    // 7's first block. No two steps of one pass need each other, so nothing
    // moves.
    sequant::eval::LegalitySchedule legality;
    legality.cells.push_back(
        orderedsched_levels_legality(1000, LoopRole::LoopCarried));
    for (std::size_t h : {1001u, 1002u, 1003u, 1004u})
      legality.cells.push_back(
          orderedsched_levels_legality(h, LoopRole::LoopLocal));
    std::vector<std::optional<Site>> const other{Site{7, std::nullopt, 3},
                                                 Site{8, 0, 0}, Site{7, 1, 1},
                                                 Site{7, 2, 2}, std::nullopt};
    auto const lv = sequant::eval::detail::forced_split_levels(
        rich, legality, g, orderedsched_never_inside, orderedsched_never_inside,
        [&](std::size_t vid) { return other.at(vid); });
    CHECK(lv.pass(1) == 1);
    CHECK(lv.pass(2) == 1);
    CHECK(lv.pass(3) == 1);
    CHECK(lv.max_pass == 1);
  }
}

// The second shape through the builder. One nest of two loops (slot 0 > 1).
// X is loop-local on slot 0 and carried on slot 1; O, loop-local on slot 0,
// reads X complete and so takes the second pass; R, loop-local on both, reads
// O; T reduces R. O reads nothing of its own pass from the slot-1 block, so R
// is built in O's pass, per batch of slot 0, and O is not materialized: the
// nest runs twice, not three times.
TEST_CASE("per-nest-carried-source-then-subchain-reader",
          "[ordered-schedule][per-nest-split]") {
  using sequant::eval::LoopRole;
  using sequant::eval::OutputKind;
  sequant::Index const i1{L"i_1"}, i2{L"i_2"};

  sequant::eval::RichSchedule rich;
  rich.cells.push_back(
      orderedsched_nest_cell(0, 9410, {i1, i2}, {0, 1}, {{100, 200}}));  // X
  rich.cells.push_back(
      orderedsched_nest_cell(1, 9411, {i1}, {0}, {{200, 300}}));  // O
  rich.cells.push_back(
      orderedsched_nest_cell(2, 9412, {i1, i2}, {0, 1}, {{300, 400}}));  // R
  {
    auto t = orderedsched_nest_cell(3, 9413, {}, {}, {{400, 400}});
    for (auto& occ : t.occurrences) occ.reduced_slot = {{i1, 0}, {i2, 1}};
    rich.cells.push_back(std::move(t));
  }
  for (auto& vc : rich.cells)
    if (!vc.occurrences.empty()) vc.carried = vc.occurrences.front().carried;
  orderedsched_record_loop_kinds(rich);

  sequant::eval::LegalitySchedule legality;
  {
    sequant::eval::CellLegality cl;  // X
    cl.hash = 9410;
    cl.per_axis.push_back({i1, LoopRole::LoopLocal});
    cl.per_axis.push_back({i2, LoopRole::LoopCarried});
    cl.forced_split_axes.push_back(i2);
    legality.cells.push_back(cl);
  }
  legality.cells.push_back(
      orderedsched_nest_legality(9411, {i1}, LoopRole::LoopLocal));
  legality.cells.push_back(
      orderedsched_nest_legality(9412, {i1, i2}, LoopRole::LoopLocal));
  legality.cells.push_back(
      orderedsched_nest_legality(9413, {i1, i2}, LoopRole::Reduction));

  sequant::BatchPolicy policy;
  policy.is_batchable_external_index = [](sequant::Index const& ix) {
    return ix.basis().base_key() == L"i";
  };
  auto const sched =
      sequant::eval::build_ordered_schedule(rich, legality, policy, {L"i"});
  REQUIRE(well_formed(sched));

  auto const roots = orderedsched_root_blocks(sched);
  REQUIRE(roots.size() == 2);
  CHECK(roots[0]->latitude_ordinal == 0);
  CHECK(roots[1]->latitude_ordinal == 1);
  std::vector<std::pair<std::size_t, std::optional<OutputKind>>> p[2];
  for (int k = 0; k < 2; ++k) orderedsched_collect_productions(*roots[k], p[k]);
  auto const has = [](auto const& v, std::size_t id,
                      std::optional<OutputKind> kind) {
    return std::any_of(v.begin(), v.end(), [&](auto const& e) {
      return e.first == id && e.second == kind;
    });
  };
  // pass 0: X, scattered out in full
  CHECK(has(p[0], 0, OutputKind::AccumulateScatter));
  CHECK_FALSE(has(p[0], 1, std::nullopt));
  // pass 1: O and R built per batch, O never assembled; T's reductions
  CHECK(has(p[1], 1, std::nullopt));
  CHECK_FALSE(has(p[1], 1, OutputKind::AccumulateScatter));
  CHECK(has(p[1], 2, std::nullopt));
  CHECK(has(p[1], 3, OutputKind::AccumulateSum));

  orderedsched_validated_table(rich, sched);
}

namespace {

struct OrderedSchedSkipLevelFixture {
  sequant::eval::RichSchedule rich;
  sequant::eval::LegalitySchedule legality;
};

// One nest of three loops (slot 0 > 1 > 2). U (value 0) is loop-local on
// slots 0 and 2 and invariant on slot 1, so its assembly over slot 2 is an
// output of the slot-2 block only; W (1), built at slot 0's level, reads it.
// Q (3) reduces P (2) over slots 1 and 2, which holds the slot-1 block back
// until P is built, and Z (5), carried on slot 1 and read by Z2 (6), gives
// the nest a second pass. Values 4 and 7 are the root results.
OrderedSchedSkipLevelFixture orderedsched_skip_level_fixture() {
  using sequant::eval::LoopRole;
  using sequant::eval::OccurrenceRole;
  sequant::Index const i1{L"i_1"}, i2{L"i_2"}, i3{L"i_3"};

  OrderedSchedSkipLevelFixture fx;
  auto& rich = fx.rich;
  rich.cells.push_back(
      orderedsched_nest_cell(0, 9420, {i1, i3}, {0, 2}, {{100, 200}}));  // U
  rich.cells.push_back(
      orderedsched_nest_cell(1, 9421, {i1}, {0}, {{200, 500}}));  // W
  rich.cells.push_back(
      orderedsched_nest_cell(2, 9422, {i1}, {0}, {{300, 400}}));  // P
  {
    auto q = orderedsched_nest_cell(3, 9423, {i1}, {0}, {{400, 500}});  // Q
    for (auto& occ : q.occurrences) occ.reduced_slot = {{i2, 1}, {i3, 2}};
    rich.cells.push_back(std::move(q));
  }
  rich.cells.push_back(orderedsched_nest_cell(4, 9424, {}, {}, {{500, 500}}));
  rich.cells.push_back(
      orderedsched_nest_cell(5, 9425, {i1, i2}, {0, 1}, {{600, 700}}));  // Z
  rich.cells.push_back(
      orderedsched_nest_cell(6, 9426, {i1}, {0}, {{700, 800}}));  // Z2
  rich.cells.push_back(orderedsched_nest_cell(7, 9427, {}, {}, {{800, 800}}));
  for (auto& vc : rich.cells)
    if (!vc.occurrences.empty()) vc.carried = vc.occurrences.front().carried;
  orderedsched_record_loop_kinds(rich);

  auto const add = [&](std::size_t hash,
                       std::vector<sequant::eval::AxisClass> axes) {
    sequant::eval::CellLegality cl;
    cl.hash = hash;
    for (auto& ac : axes) {
      if (ac.role == LoopRole::LoopCarried)
        cl.forced_split_axes.push_back(ac.axis);
      cl.per_axis.push_back(std::move(ac));
    }
    fx.legality.cells.push_back(std::move(cl));
  };
  add(9420, {{i1, LoopRole::LoopLocal},
             {i3, LoopRole::LoopLocal, {{100, OccurrenceRole::Assembled}}}});
  add(9421, {{i1, LoopRole::LoopLocal, {{200, OccurrenceRole::Assembled}}}});
  add(9422, {{i1, LoopRole::LoopLocal}});
  add(9423, {{i1, LoopRole::LoopLocal, {{400, OccurrenceRole::Assembled}}},
             {i2, LoopRole::Reduction},
             {i3, LoopRole::Reduction}});
  add(9424, {});
  add(9425, {{i1, LoopRole::LoopLocal}, {i2, LoopRole::LoopCarried}});
  add(9426, {{i1, LoopRole::LoopLocal, {{700, OccurrenceRole::Assembled}}}});
  add(9427, {});
  return fx;
}

}  // namespace

// A nest forked per pass orders each pass block's steps on what its child
// blocks make, at any depth (see the fixture): W must follow the slot-1
// block, which holds the block that assembles U.
TEST_CASE("per-nest-fork-orders-on-deeper-outputs",
          "[ordered-schedule][per-nest-split]") {
  auto const fx = orderedsched_skip_level_fixture();
  auto const& rich = fx.rich;
  auto const& legality = fx.legality;

  sequant::BatchPolicy policy;
  policy.is_batchable_external_index = [](sequant::Index const& ix) {
    return ix.basis().base_key() == L"i";
  };
  auto const sched =
      sequant::eval::build_ordered_schedule(rich, legality, policy, {L"i"});
  REQUIRE(well_formed(sched));

  auto const roots = orderedsched_root_blocks(sched);
  REQUIRE(roots.size() == 2);
  // In the first pass block, W's build follows the slot-1 block.
  std::optional<std::size_t> w_at, inner_at;
  for (std::size_t k = 0; k < roots[0]->steps.size(); ++k) {
    auto const& st = roots[0]->steps[k].value;
    if (auto const* b = std::get_if<sequant::eval::BuildStep>(&st)) {
      if (b->value_id == 1) w_at = k;
    } else {
      inner_at = k;
    }
  }
  REQUIRE(w_at.has_value());
  REQUIRE(inner_at.has_value());
  CHECK(*inner_at < *w_at);

  orderedsched_validated_table(rich, sched);
}

// Two nests whose blocks would need each other in one pass. Nests N (slot 0)
// and M (slot 1) share no value. X is reduced over N and read by Y, which is
// loop-local in M; O is reduced over M and read by V, which is loop-local in
// N; TY and TV reduce Y and V. No value depends on its own nest through
// another, yet one block per nest cannot be ordered: N's needs O of M's and
// M's needs X of N's. One of the nests runs twice instead.
TEST_CASE("per-nest-mutual-dependence-of-two-nests",
          "[ordered-schedule][per-nest-split]") {
  using sequant::eval::LoopRole;
  using sequant::eval::OutputKind;
  sequant::Index const i1{L"i_1"}, i2{L"i_2"};

  sequant::eval::RichSchedule rich;
  {
    auto x = orderedsched_nest_cell(0, 9430, {}, {}, {{10, 30}});  // X
    for (auto& occ : x.occurrences) occ.reduced_slot = {{i1, 0}};
    rich.cells.push_back(std::move(x));
  }
  {
    auto o = orderedsched_nest_cell(1, 9431, {}, {}, {{20, 40}});  // O
    for (auto& occ : o.occurrences) occ.reduced_slot = {{i2, 1}};
    rich.cells.push_back(std::move(o));
  }
  rich.cells.push_back(
      orderedsched_nest_cell(2, 9432, {i2}, {1}, {{30, 50}}));  // Y
  rich.cells.push_back(
      orderedsched_nest_cell(3, 9433, {i1}, {0}, {{40, 60}}));  // V
  {
    auto t = orderedsched_nest_cell(4, 9434, {}, {}, {{50, 50}});  // TY
    for (auto& occ : t.occurrences) occ.reduced_slot = {{i2, 1}};
    rich.cells.push_back(std::move(t));
  }
  {
    auto t = orderedsched_nest_cell(5, 9435, {}, {}, {{60, 60}});  // TV
    for (auto& occ : t.occurrences) occ.reduced_slot = {{i1, 0}};
    rich.cells.push_back(std::move(t));
  }
  for (auto& vc : rich.cells)
    if (!vc.occurrences.empty()) vc.carried = vc.occurrences.front().carried;
  orderedsched_record_loop_kinds(rich);

  sequant::eval::LegalitySchedule legality;
  legality.cells.push_back(
      orderedsched_nest_legality(9430, {i1}, LoopRole::Reduction));
  legality.cells.push_back(
      orderedsched_nest_legality(9431, {i2}, LoopRole::Reduction));
  legality.cells.push_back(
      orderedsched_nest_legality(9432, {i2}, LoopRole::LoopLocal));
  legality.cells.push_back(
      orderedsched_nest_legality(9433, {i1}, LoopRole::LoopLocal));
  legality.cells.push_back(
      orderedsched_nest_legality(9434, {i2}, LoopRole::Reduction));
  legality.cells.push_back(
      orderedsched_nest_legality(9435, {i1}, LoopRole::Reduction));

  sequant::BatchPolicy policy;
  policy.is_batchable_external_index = [](sequant::Index const& ix) {
    return ix.basis().base_key() == L"i";
  };
  auto const sched =
      sequant::eval::build_ordered_schedule(rich, legality, policy, {L"i"});
  REQUIRE(well_formed(sched));

  // Three root blocks; the nest that runs twice brackets the other.
  auto const roots = orderedsched_root_blocks(sched);
  REQUIRE(roots.size() == 3);
  CHECK(roots[0]->level.loop_slot == roots[2]->level.loop_slot);
  CHECK(roots[0]->level.loop_slot != roots[1]->level.loop_slot);
  CHECK(roots[0]->latitude_ordinal < roots[2]->latitude_ordinal);

  orderedsched_validated_table(rich, sched);
}

// A cell is let go where the schedule places its last reader, however often
// that reader's loops replay the read. X is built at root and read there by
// W, and inside 63 nested two-batch loops by A and B: 2^63 + 2^63 + 1 reads
// in all, a count that wraps to 1. X must outlive the nest.
TEST_CASE("release-plan-deep-nest", "[ordered-schedule][release-plan]") {
  using sequant::eval::CellId;
  using sequant::eval::LoopRole;
  using sequant::eval::ProductionKind;
  using sequant::eval::ScopeBlock;
  int const depth = 63;
  std::vector<sequant::Index> ix;
  std::vector<int> slots;
  for (int k = 0; k < depth; ++k) {
    ix.push_back(sequant::Index{L"i_" + std::to_wstring(k + 1)});
    slots.push_back(k);
  }
  sequant::eval::RichSchedule rich;
  rich.cells.push_back(orderedsched_nest_cell(
      0, 9500, {}, {}, {{10, 100}, {11, 200}, {12, 500}}));  // X
  rich.cells.push_back(
      orderedsched_nest_cell(1, 9501, ix, slots, {{100, 300}}));  // A
  rich.cells.push_back(
      orderedsched_nest_cell(2, 9502, ix, slots, {{200, 400}}));  // B
  for (std::size_t id : {3u, 4u}) {                               // TA, TB
    auto t =
        orderedsched_nest_cell(id, 9500 + id, {}, {}, {{id * 100, id * 100}});
    for (auto& occ : t.occurrences)
      for (int k = 0; k < depth; ++k) occ.reduced_slot.push_back({ix[k], k});
    rich.cells.push_back(std::move(t));
  }
  rich.cells.push_back(
      orderedsched_nest_cell(5, 9505, {}, {}, {{500, 500}}));  // W
  for (auto& vc : rich.cells)
    if (!vc.occurrences.empty()) vc.carried = vc.occurrences.front().carried;
  orderedsched_record_loop_kinds(rich);
  sequant::eval::LegalitySchedule legality;
  legality.cells.push_back(
      orderedsched_nest_legality(9500, {}, LoopRole::LoopLocal));
  legality.cells.push_back(
      orderedsched_nest_legality(9501, ix, LoopRole::LoopLocal));
  legality.cells.push_back(
      orderedsched_nest_legality(9502, ix, LoopRole::LoopLocal));
  legality.cells.push_back(
      orderedsched_nest_legality(9503, ix, LoopRole::Reduction));
  legality.cells.push_back(
      orderedsched_nest_legality(9504, ix, LoopRole::Reduction));
  legality.cells.push_back(
      orderedsched_nest_legality(9505, {}, LoopRole::LoopLocal));

  sequant::BatchPolicy policy;
  policy.is_batchable_external_index = [](sequant::Index const& i) {
    return i.basis().base_key() == L"i";
  };
  auto const sched =
      sequant::eval::build_ordered_schedule(rich, legality, policy, {L"i"});
  auto const table = orderedsched_validated_table(rich, sched);
  auto const plan = sequant::eval::build_release_plan(table, sched.root);

  // The root timeline: X, the nest, W, in some valid order.
  std::optional<std::size_t> x_at, nest_at, w_at;
  for (std::size_t k = 0; k < sched.root.steps.size(); ++k) {
    auto const& st = sched.root.steps[k].value;
    if (auto const* b = std::get_if<sequant::eval::BuildStep>(&st)) {
      if (b->value_id == 0) x_at = k;
      if (b->value_id == 5) w_at = k;
    } else {
      nest_at = k;
    }
  }
  REQUIRE((x_at && nest_at && w_at));
  auto const cell_of = [&](std::size_t vid, ProductionKind kind,
                           std::size_t scope_depth) {
    std::optional<CellId> found;
    for (CellId c = 0; c < table.cells.size(); ++c)
      if (table.cells[c].value_id == vid &&
          table.cells[c].production.kind == kind &&
          table.cells[c].scope.path.size() == scope_depth) {
        REQUIRE_FALSE(found.has_value());
        found = c;
      }
    REQUIRE(found.has_value());
    return *found;
  };
  auto const released_at = [&](ScopeBlock const& block, CellId c) {
    std::vector<std::size_t> at;
    for (std::size_t pos = 0; pos < block.steps.size() + block.outputs.size();
         ++pos)
      if (auto const* cells = plan.released_after(block, pos))
        if (std::find(cells->begin(), cells->end(), c) != cells->end())
          at.push_back(pos);
    return at;
  };

  // X: released once, after the later of the nest and W.
  CellId const x = cell_of(0, ProductionKind::Build, 0);
  CHECK(released_at(sched.root, x) ==
        std::vector<std::size_t>{std::max(*nest_at, *w_at)});
  // The reads of X inside the nest replay per batch: no one takes X there.
  // W reads it once; it takes X exactly when it is the last to read it.
  CellId const w = cell_of(5, ProductionKind::Build, 0);
  for (std::size_t r = 0; r < table.reads.size(); ++r) {
    if (table.reads[r].source != x) continue;
    bool const by_w = table.reads[r].consumer == w;
    CHECK(static_cast<bool>(plan.last_read[r]) == (by_w && *w_at > *nest_at));
  }
  // The results have no reader in the table and are never released.
  CHECK(released_at(sched.root, w).empty());
  CHECK(
      released_at(sched.root, cell_of(3, ProductionKind::Assemble, 0)).empty());

  // The innermost block: A is built per batch and read once, by TA's own
  // per-batch build at the block's close, which takes it.
  ScopeBlock const* inner =
      &std::get<ScopeBlock>(sched.root.steps[*nest_at].value);
  for (bool deeper = true; deeper;) {
    deeper = false;
    for (auto const& st : inner->steps)
      if (auto const* child = std::get_if<ScopeBlock>(&st.value)) {
        inner = child;
        deeper = true;
        break;
      }
  }
  CellId const a = cell_of(1, ProductionKind::Build, depth);
  CellId const ta = cell_of(3, ProductionKind::Build, depth);
  std::optional<std::size_t> ta_out;
  for (std::size_t k = 0; k < inner->outputs.size(); ++k)
    if (inner->outputs[k].first == 3) ta_out = inner->steps.size() + k;
  REQUIRE(ta_out.has_value());
  CHECK(released_at(*inner, a) == std::vector<std::size_t>{*ta_out});
  std::size_t taken = 0;
  for (std::size_t r = 0; r < table.reads.size(); ++r)
    if (table.reads[r].source == a) {
      CHECK(table.reads[r].consumer == ta);
      taken += plan.last_read[r] ? 1 : 0;
    }
  CHECK(taken == 1);
  // TA's per-batch partial has one reader, the Assemble that sums it.
  CHECK(released_at(*inner, ta) == std::vector<std::size_t>{*ta_out});
  CHECK(plan.last_assemble[cell_of(3, ProductionKind::Assemble, depth - 1)]);

  // A cell the caller asks to keep is not released.
  auto const kept = sequant::eval::build_release_plan(table, sched.root, {x});
  bool x_released = false;
  for (std::size_t pos = 0; pos < sched.root.steps.size(); ++pos)
    if (auto const* cells = kept.released_after(sched.root, pos))
      x_released |= std::find(cells->begin(), cells->end(), x) != cells->end();
  CHECK_FALSE(x_released);
}

// A cell's epoch is that of the loop that re-produces it, which need not be
// the innermost loop around it. In the skip-level fixture U's assembly over
// slot 2 sits inside the slot-1 loop, on which U is invariant: it is made on
// the first slot-1 batch and reused on the rest, so it is let go by the
// slot-0 block, after the step holding its last reader, W -- not by the
// slot-1 block, once per batch.
TEST_CASE("release-plan-epoch-of-invariant-cell",
          "[ordered-schedule][release-plan]") {
  using sequant::eval::CellId;
  using sequant::eval::ProductionKind;
  using sequant::eval::ScopeBlock;
  auto const fx = orderedsched_skip_level_fixture();
  sequant::BatchPolicy policy;
  policy.is_batchable_external_index = [](sequant::Index const& ix) {
    return ix.basis().base_key() == L"i";
  };
  auto const sched = sequant::eval::build_ordered_schedule(fx.rich, fx.legality,
                                                           policy, {L"i"});
  auto const table = orderedsched_validated_table(fx.rich, sched);
  auto const plan = sequant::eval::build_release_plan(table, sched.root);

  // U's assembled form: an Assemble two loops deep, invariant on the inner.
  std::optional<CellId> u;
  for (CellId c = 0; c < table.cells.size(); ++c)
    if (table.cells[c].value_id == 0 &&
        table.cells[c].production.kind == ProductionKind::Assemble &&
        table.cells[c].scope.path.size() == 2)
      u = c;
  REQUIRE(u.has_value());
  CHECK(table.cells[*u].produce_if_absent);
  CHECK(sequant::eval::detail::epoch_depth(table.cells[*u]) == 1);

  auto const roots = orderedsched_root_blocks(sched);
  REQUIRE(roots.size() == 2);
  ScopeBlock const& outer = *roots[0];  // slot 0, first pass
  std::optional<std::size_t> w_at;
  ScopeBlock const* slot1 = nullptr;
  for (std::size_t k = 0; k < outer.steps.size(); ++k) {
    auto const& st = outer.steps[k].value;
    if (auto const* b = std::get_if<sequant::eval::BuildStep>(&st)) {
      if (b->value_id == 1) w_at = k;
    } else {
      slot1 = &std::get<ScopeBlock>(st);
    }
  }
  REQUIRE((w_at && slot1));
  auto const* at_w = plan.released_after(outer, *w_at);
  REQUIRE(at_w != nullptr);
  CHECK(std::find(at_w->begin(), at_w->end(), *u) != at_w->end());
  for (std::size_t pos = 0; pos < slot1->steps.size() + slot1->outputs.size();
       ++pos)
    if (auto const* cells = plan.released_after(*slot1, pos))
      CHECK(std::find(cells->begin(), cells->end(), *u) == cells->end());

  // The plan is bound to the tree it was built on: a block of another tree
  // (a copy of this one, say) is refused, not answered with "nothing".
  if constexpr (sequant::assert_behavior() == sequant::AssertBehavior::Throw) {
    ScopeBlock const copy = outer;
    CHECK_THROWS(plan.released_after(copy, *w_at));
  }
}
