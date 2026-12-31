#include "test_eval_ta_fixtures.hpp"

#include <SeQuant/core/optimize/cost_model.hpp>

using namespace sequant::tests::eval_ta;

// Ordered executor (see ordered_schedule.hpp's own doc comments for the
// OrderedSchedule IR and
// ordered_executor.hpp's detail::run_ordered_contracted_block for the
// executor this test drives): EQUIVALENCE for a realized Contracted loop
// block (AccumulateSum reduction). A two-root forest sharing an aux-carrying
// composite S = g*h, both roots contracting the aux batch mode x_1 AT THEIR
// OWN ROOT, so each root itself is the block's AccumulateSum output -- "a
// reduction value consumed by a value built after the loop",
// realized here as the shared per-root combine step that runs after
// evaluate_ordered_schedule's loop-block walk closes -- driven through the
// pipeline (analyze_legality -> build_ordered_schedule ->
// evaluate_ordered_schedule). Real TA data at a small tractable size (the
// DryRun backend is zero-data and cannot witness a dropped/mis-accumulated
// batch).
// Numeric regression for the w8 aux-c/occ-e/occ-c loss (2026-09-11): the DP
// opens two External occ loops AND the Contracted occ loop at ONE node (the
// i_3-reducing node of g{i_3;i_1} * t{a_1,a_2;i_3,i_2}); the builder nests the
// contracted loop between the externals and the node's value is built inside
// all three, partial over the contracted loop, escaping scatter -> sum ->
// scatter. Ground truth = the unbatched evaluation.
TEST_CASE("ordered-mixed-open", "[eval][ordered-executor][mixed-open]") {
  using sequant::evaluate;
  using sequant::eval::analyze_legality;
  using sequant::eval::build_ordered_schedule;
  using sequant::eval::compute_dag_boulevard;
  using sequant::eval::evaluate_ordered_schedule;
  using sequant::eval::OrderedSchedule;
  using sequant::eval::RichSchedule;
  using TArrayD = TA::TSpArrayD;
  using node_t = sequant::FullBinaryNode<sequant::EvalExprTA>;

  auto& world = TA::get_default_world();
  // nocc 4 tiled by 2 -> two occ batches of one tile each.
  rand_tensor_yield<double, TA::SparsePolicy> yield_{world, 4, 6, 12};
  yield_.set_max_tile(2);
  auto const occ =
      sequant::get_default_context().index_basis_registry()->retrieve_space(
          L"i");

  auto const t1 = sequant::deserialize<sequant::ExprPtr>(
      L"g{i_3;i_1} * t{a_1,a_2;i_3,i_2}");
  std::vector<node_t> forest{eval_node(t1)};
  std::string target;
  for (auto const& ix : forest[0]->canon_indices()) {
    if (!target.empty()) target += ",";
    target += sequant::toUtf8(ix.full_label());
  }

  auto const ref = evaluate(forest, target, yield_)->get<TArrayD>();

  // The i_3-reducing root opens all three occ loops; its leaves carry the
  // externals they hold (the DP stamps External on every carrying node).
  auto const find = [&](std::wstring const& lbl) {
    for (auto const& ix : forest[0]->canon_indices())
      if (ix.full_label() == lbl) return ix;
    for (auto const& ix : forest[0].left()->canon_indices())
      if (ix.full_label() == lbl) return ix;
    for (auto const& ix : forest[0].right()->canon_indices())
      if (ix.full_label() == lbl) return ix;
    throw sequant::Exception{"index not found"};
  };
  auto const i1 = find(L"i_1"), i2 = find(L"i_2"), i3 = find(L"i_3");
  using sequant::BatchModeType;
  forest[0]->set_node_slice_mask({{i1, BatchModeType::External},
                                  {i2, BatchModeType::External},
                                  {i3, BatchModeType::Contracted}});
  forest[0]->set_batch_loops_opened_here({{i1, BatchModeType::External},
                                          {i2, BatchModeType::External},
                                          {i3, BatchModeType::Contracted}});
  for (auto* leaf : {&forest[0].left(), &forest[0].right()}) {
    sequant::container::svector<std::pair<sequant::Index, BatchModeType>> m;
    for (auto const& ix : (*leaf)->canon_indices())
      if (ix == i1 || ix == i2) m.push_back({ix, BatchModeType::External});
    if (!m.empty()) (*leaf)->set_node_slice_mask(m);
  }
  sequant::eval::stamp_lifetime_masks(forest);

  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = [occ](sequant::Index const& ix) {
    return ix.space() == occ;
  };
  policy.is_batchable_external_index = [occ](sequant::Index const& ix) {
    return ix.space() == occ;
  };

  sequant::eval::dryrun::SizeRegime const regime;
  sequant::eval::dryrun::CostModel const cm{regime};
  auto const block_of = [](sequant::Index const&) -> std::size_t { return 2; };
  RichSchedule rich = compute_dag_boulevard(forest, cm, block_of);
  // Force the culprit's nesting: External > Contracted > External. Same-node
  // opens carry no order of their own (the builder tie-breaks by slot), so
  // impose it through loop_order exactly as cross-term constraints did in
  // the w8 schedule.
  {
    std::vector<int> ext, con;
    for (auto const& [key, kind] : rich.loop_kind)
      if (key.first == L"i")
        (kind == BatchModeType::External ? ext : con).push_back(key.second);
    REQUIRE(ext.size() == 2);
    REQUIRE(con.size() == 1);
    std::pair<std::wstring, int> const a{L"i", ext[0]}, c{L"i", con[0]},
        b{L"i", ext[1]};
    rich.loop_order.emplace(std::make_pair(a, c), std::size_t{0});
    rich.loop_order.emplace(std::make_pair(c, b), std::size_t{0});
  }
  auto const legality = analyze_legality(rich, forest, policy);
  OrderedSchedule const ordered =
      build_ordered_schedule(rich, legality, policy, {L"i"});
  if (std::getenv("SEQUANT_UT_SCHED_TREE"))
    sequant::eval::detail::dump_schedule_tree(ordered.root, 0);

  auto cache = sequant::CacheManager<node_t>::empty();
  auto aops = yield_.array_ops();
  cache.set_array_ops(&aops);
  std::function<std::size_t(sequant::Index const&)> const target_batch =
      [](sequant::Index const&) -> std::size_t { return 2; };
  auto const got = evaluate_ordered_schedule(forest, ordered, rich, target,
                                             yield_, cache, target_batch)
                       ->get<TArrayD>();

  TArrayD diff;
  diff(target) = got(target) - ref(target);
  double const rel = TA::norm2(diff) / TA::norm2(ref);
  INFO("relative L2 diff = " << rel);
  CHECK(rel < 1e-10);
}

TEST_CASE("ordered-mixed-open-aux-sparse",
          "[eval][ordered-executor][mixed-open][mixed-open-pia-sparse]") {
  using sequant::evaluate;
  using sequant::eval::analyze_legality;
  using sequant::eval::build_ordered_schedule;
  using sequant::eval::compute_dag_boulevard;
  using sequant::eval::evaluate_ordered_schedule;
  using sequant::eval::OrderedSchedule;
  using sequant::eval::RichSchedule;
  using TArrayD = TA::DistArray<TA::Tensor<double>, TA::SparsePolicy>;
  using node_t = sequant::FullBinaryNode<sequant::EvalExprTA>;

  // The fixture's a_3 sits in the BRA of both h and t, which trips the
  // tensor-network canonicalizer's strict bra<->ket policy (an internal index
  // may appear at most once per side under Conjugate). This case is about the
  // array operations of a mixed same-node open, not about the canonicalizer's
  // covariance assumptions, so relax the policy for its scope -- the same
  // treatment the other multi-bra fixtures in this file already use.
  auto ctx_relaxed = sequant::get_default_context_snapshot();
  ctx_relaxed.set(sequant::AssertStrictBraKetSymmetry::No);
  auto const ctx_resetter =
      sequant::set_scoped_default_context(std::move(ctx_relaxed));
  auto& world = TA::get_default_world();
  // nocc 4 tiled by 2 -> two occ batches of one tile each.
  auto const envi = [](char const* k, std::size_t d) {
    char const* e = std::getenv(k);
    return e ? static_cast<std::size_t>(std::atol(e)) : d;
  };
  std::size_t const nocc = envi("SEQUANT_UT_FIX_NOCC", 4),
                    tile = envi("SEQUANT_UT_FIX_TILE", 2),
                    occblk = envi("SEQUANT_UT_FIX_OCCBLK", 2),
                    naux = envi("SEQUANT_UT_FIX_NAUX", 12),
                    auxblk = envi("SEQUANT_UT_FIX_AUXBLK", 4);
  rand_tensor_yield<double, TA::SparsePolicy> yield_{world, nocc, 6, naux};
  yield_.set_max_tile(tile);
  auto const occ =
      sequant::get_default_context().index_basis_registry()->retrieve_space(
          L"i");

  auto const t1 = sequant::deserialize<sequant::ExprPtr>(
      L"(g{i_3;i_1;x_1} * h{a_3;a_1;x_1}) * t{a_3,a_2;i_3,i_2}");
  std::vector<node_t> forest{eval_node(t1)};
  std::string target;
  for (auto const& ix : forest[0]->canon_indices()) {
    if (!target.empty()) target += ",";
    target += sequant::toUtf8(ix.full_label());
  }

  auto const ref = evaluate(forest, target, yield_)->get<TArrayD>();

  // The i_3-reducing root opens all three occ loops; its leaves carry the
  // externals they hold (the DP stamps External on every carrying node).
  auto const find = [&](std::wstring const& lbl) {
    std::optional<sequant::Index> out;
    forest[0].visit([&](node_t const& n) {
      for (auto const& ix : n->canon_indices())
        if (ix.full_label() == lbl) out = ix;
    });
    if (!out) throw sequant::Exception{"index not found"};
    return *out;
  };
  auto const i1 = find(L"i_1"), i2 = find(L"i_2"), i3 = find(L"i_3");
  using sequant::BatchModeType;
  forest[0]->set_node_slice_mask({{i1, BatchModeType::External},
                                  {i2, BatchModeType::External},
                                  {i3, BatchModeType::Contracted}});
  forest[0]->set_batch_loops_opened_here({{i1, BatchModeType::External},
                                          {i2, BatchModeType::External},
                                          {i3, BatchModeType::Contracted}});
  auto const aux =
      sequant::get_default_context().index_basis_registry()->retrieve_space(
          L"x");
  forest[0].visit([&](node_t const& cn) {
    if (&cn == &forest[0]) return;
    auto& n = const_cast<node_t&>(cn);
    sequant::container::svector<std::pair<sequant::Index, BatchModeType>> m;
    for (auto const& ix : n->canon_indices())
      if (ix == i1 || ix == i2) m.push_back({ix, BatchModeType::External});
    if (!n.leaf()) {
      // the x_1-contracting node opens the aux loop
      for (auto const& ix : n.left()->canon_indices())
        if (ix.space() == aux) {
          m.push_back({ix, BatchModeType::Contracted});
          n->set_batch_loops_opened_here({{ix, BatchModeType::Contracted}});
        }
    }
    if (!m.empty()) n->set_node_slice_mask(m);
  });
  sequant::eval::stamp_lifetime_masks(forest);

  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = [occ, aux](sequant::Index const& ix) {
    return ix.space() == occ || ix.space() == aux;
  };
  policy.is_batchable_external_index = [occ](sequant::Index const& ix) {
    return ix.space() == occ;
  };

  sequant::eval::dryrun::SizeRegime const regime;
  sequant::eval::dryrun::CostModel const cm{regime};
  auto const block_of = [occ, occblk,
                         auxblk](sequant::Index const& ix) -> std::size_t {
    return ix.space() == occ ? occblk : auxblk;
  };
  RichSchedule rich = compute_dag_boulevard(forest, cm, block_of);
  // Force the culprit's nesting: External > Contracted > External. Same-node
  // opens carry no order of their own (the builder tie-breaks by slot), so
  // impose it through loop_order exactly as cross-term constraints did in
  // the w8 schedule.
  {
    std::vector<int> ext, con;
    for (auto const& [key, kind] : rich.loop_kind)
      if (key.first == L"i")
        (kind == BatchModeType::External ? ext : con).push_back(key.second);
    REQUIRE(ext.size() == 2);
    REQUIRE(con.size() == 1);
    std::pair<std::wstring, int> const a{L"i", ext[0]}, c{L"i", con[0]},
        b{L"i", ext[1]};
    rich.loop_order.emplace(std::make_pair(a, c), std::size_t{0});
    rich.loop_order.emplace(std::make_pair(c, b), std::size_t{0});
  }
  auto const legality = analyze_legality(rich, forest, policy);
  OrderedSchedule const ordered =
      build_ordered_schedule(rich, legality, policy, {L"i", L"x"});
  if (std::getenv("SEQUANT_UT_SCHED_TREE"))
    sequant::eval::detail::dump_schedule_tree(ordered.root, 0);

  auto cache = sequant::CacheManager<node_t>::empty();
  auto aops = yield_.array_ops();
  cache.set_array_ops(&aops);
  std::function<std::size_t(sequant::Index const&)> const target_batch =
      [occ, occblk, auxblk](sequant::Index const& ix) -> std::size_t {
    return ix.space() == occ ? occblk : auxblk;
  };
  auto const got = evaluate_ordered_schedule(forest, ordered, rich, target,
                                             yield_, cache, target_batch)
                       ->get<TArrayD>();

  TArrayD diff;
  diff(target) = got(target) - ref(target);
  double const rel = TA::norm2(diff) / TA::norm2(ref);
  INFO("relative L2 diff = " << rel);
  CHECK(rel < 1e-10);
}

// Nested-array (ToT, pair composites) replica of the w8 aux-c/occ-e/occ-c
// culprit: the occupied-Fock-like CSV term with the amplitude t{a<i_2,i_3>,
// a<i_2,i_3>; i_3, i_2} read sliced on BOTH outer modes (external i_2,
// contracted i_3) inside external i_1 > contracted i_3 > external i_2, the
// reduction node N1 opening all three loops, the aux-contracted integral
// product invariant on the inner external loop. Ground truth = the unbatched
// evaluation.
TEST_CASE("ordered-tot-culprit",
          "[eval][ordered-executor][mixed-open][mixed-open-tot]") {
  using sequant::evaluate;
  using sequant::eval::analyze_legality;
  using sequant::eval::build_ordered_schedule;
  using sequant::eval::compute_dag_boulevard;
  using sequant::eval::evaluate_ordered_schedule;
  using sequant::eval::OrderedSchedule;
  using sequant::eval::RichSchedule;
  using ToTArray = TA::DistArray<tot_tile_t<double>, TA::SparsePolicy>;
  using node_t = sequant::FullBinaryNode<sequant::EvalExprTA>;
  using sequant::BatchModeType;

  // the rank-(2,2) non-symmetric amplitude trips the strict-braket assertion
  // of the tensor-network canonicalizer in Debug; the fixture is about the
  // array operations, so relax it here.
  auto ctx_relaxed = sequant::get_default_context_snapshot();
  ctx_relaxed.set(sequant::AssertStrictBraKetSymmetry::No);
  auto const ctx_resetter =
      sequant::set_scoped_default_context(std::move(ctx_relaxed));
  auto& world = TA::get_default_world();
  // nocc 4 tiled by 2 -> two occ batches; aux 8 tiled by 4 -> two aux batches.
  rand_tensor_yield<double, TA::SparsePolicy> yield_{world, 4, 4, 8};
  yield_.set_max_tile(2);
  auto const ibr = sequant::get_default_context().index_basis_registry();
  auto const occ = ibr->retrieve_space(L"i");
  auto const aux = ibr->retrieve_space(L"x");

  // P = g*h (K node) ; Q = (P*C)*C{a_1;m_1} (carries a_1<i_1,i_2>, so i_2
  // survives the i_3 reduction as in the MPQC tree) ; U = t*C ; N1 = Q*U
  // (reduces i_3, a_3) ; R = (N1*s)*C{m_4;a_2}.
  auto const t1 = sequant::deserialize<sequant::ExprPtr>(
      L"(((((g{i_3;i_1;x_1} * h{m_1;m_2;x_1}) * C{m_2;a_3<i_2,i_3>}) * "
      L"C{a_1<i_1,i_2>;m_1}) * "
      L"(t{a_3<i_2,i_3>,a_4<i_2,i_3>;i_3,i_2} * C{a_4<i_2,i_3>;m_3})) * "
      L"s{m_3;m_4}) * C{m_4;a_2<i_1,i_2>}");
  std::vector<node_t> forest{eval_node(t1)};
  std::string const target = forest.front()->annot();

  auto const ref = evaluate(forest, target, yield_)->get<ToTArray>();
  REQUIRE(TA::norm2(ref) > 0.0);

  auto const find = [&](std::wstring const& lbl) {
    std::optional<sequant::Index> out;
    forest[0].visit([&](node_t const& n) {
      for (auto const& ix : n->canon_indices())
        if (ix.full_label() == lbl) out = ix;
    });
    if (!out) throw sequant::Exception{"index not found"};
    return *out;
  };
  auto const i1 = find(L"i_1"), i2 = find(L"i_2"), i3 = find(L"i_3");
  // N1 = the node whose result carries no i_3 but whose children do.
  node_t* n1 = nullptr;
  forest[0].visit([&](node_t const& cn) {
    auto& n = const_cast<node_t&>(cn);
    if (n.leaf()) return;
    auto const has = [](node_t const& x, sequant::Index const& ix) {
      for (auto const& c : x->canon_indices())
        if (c == ix) return true;
      return false;
    };
    if (!has(n, i3) && has(n.left(), i3) && has(n.right(), i3)) n1 = &n;
  });
  REQUIRE(n1 != nullptr);
  (*n1)->set_node_slice_mask({{i1, BatchModeType::External},
                              {i2, BatchModeType::External},
                              {i3, BatchModeType::Contracted}});
  (*n1)->set_batch_loops_opened_here({{i1, BatchModeType::External},
                                      {i2, BatchModeType::External},
                                      {i3, BatchModeType::Contracted}});
  forest[0].visit([&](node_t const& cn) {
    auto& n = const_cast<node_t&>(cn);
    if (&n == n1) return;
    sequant::container::svector<std::pair<sequant::Index, BatchModeType>> m;
    for (auto const& ix : n->canon_indices())
      if (ix == i1 || ix == i2) m.push_back({ix, BatchModeType::External});
    if (!n.leaf()) {
      for (auto const& ix : n.left()->canon_indices())
        if (ix.space() == aux) {
          bool carried = false;
          for (auto const& c : n->canon_indices()) carried |= (c == ix);
          if (!carried) {
            m.push_back({ix, BatchModeType::Contracted});
            n->set_batch_loops_opened_here({{ix, BatchModeType::Contracted}});
          }
        }
    }
    if (!m.empty()) n->set_node_slice_mask(m);
  });
  sequant::eval::stamp_lifetime_masks(forest);

  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = [occ, aux](sequant::Index const& ix) {
    return !ix.has_proto_indices() && (ix.space() == occ || ix.space() == aux);
  };
  policy.is_batchable_external_index = [occ](sequant::Index const& ix) {
    return !ix.has_proto_indices() && ix.space() == occ;
  };

  sequant::eval::dryrun::SizeRegime const regime;
  sequant::eval::dryrun::CostModel const cm{regime};
  auto const block_of = [occ](sequant::Index const& ix) -> std::size_t {
    return ix.space() == occ ? 2 : 4;
  };
  RichSchedule rich = compute_dag_boulevard(forest, cm, block_of);
  {
    std::vector<int> ext, con;
    for (auto const& [key, kind] : rich.loop_kind)
      if (key.first == L"i")
        (kind == BatchModeType::External ? ext : con).push_back(key.second);
    REQUIRE(ext.size() == 2);
    REQUIRE(con.size() == 1);
    std::pair<std::wstring, int> const a{L"i", ext[0]}, c{L"i", con[0]},
        b{L"i", ext[1]};
    rich.loop_order.emplace(std::make_pair(a, c), std::size_t{0});
    rich.loop_order.emplace(std::make_pair(c, b), std::size_t{0});
  }
  auto const legality = analyze_legality(rich, forest, policy);
  OrderedSchedule const ordered =
      build_ordered_schedule(rich, legality, policy, {L"i", L"x"});
  if (std::getenv("SEQUANT_UT_SCHED_TREE"))
    sequant::eval::detail::dump_schedule_tree(ordered.root, 0);

  auto cache = sequant::CacheManager<node_t>::empty();
  auto aops = yield_.template array_ops<ToTArray>();
  cache.set_array_ops(&aops);
  std::function<std::size_t(sequant::Index const&)> const target_batch =
      [occ](sequant::Index const& ix) -> std::size_t {
    return ix.space() == occ ? 2 : 4;
  };
  auto const got = evaluate_ordered_schedule(forest, ordered, rich, target,
                                             yield_, cache, target_batch)
                       ->get<ToTArray>();

  ToTArray diff;
  diff(target) = got(target) - ref(target);
  double const rel =
      std::sqrt(diff(target).dot(diff(target)) / ref(target).dot(ref(target)));
  INFO("relative L2 diff = " << rel);
  if (std::getenv("SEQUANT_UT_REPLICA_DIAG"))
    std::cerr << "[replica] batched ordered vs forest: rel=" << rel
              << std::endl;

  // Control: the same DAG through the ordered executor with NO batching
  // (policy declines every index) must match the forest to FP noise; if it
  // does not, the discrepancy is in the ordered path itself, not in slicing.
  {
    sequant::BatchPolicy none;
    none.is_batchable_contracted_index = [](sequant::Index const&) {
      return false;
    };
    none.is_batchable_external_index = [](sequant::Index const&) {
      return false;
    };
    std::vector<node_t> forest2{eval_node(t1)};
    RichSchedule const rich2 = compute_dag_boulevard(forest2, cm, block_of);
    auto const legality2 = analyze_legality(rich2, forest2, none);
    OrderedSchedule const ordered2 =
        build_ordered_schedule(rich2, legality2, none, {});
    auto cache2 = sequant::CacheManager<node_t>::empty();
    cache2.set_array_ops(&aops);
    auto const got2 =
        evaluate_ordered_schedule(forest2, ordered2, rich2, target, yield_,
                                  cache2, target_batch)
            ->get<ToTArray>();
    ToTArray diff2;
    diff2(target) = got2(target) - ref(target);
    double const rel2 = std::sqrt(diff2(target).dot(diff2(target)) /
                                  ref(target).dot(ref(target)));
    if (std::getenv("SEQUANT_UT_REPLICA_DIAG"))
      std::cerr << "[replica] UNBATCHED ordered vs forest: rel=" << rel2
                << std::endl;
    CHECK(rel2 < 1e-10);
  }
  CHECK(rel < 1e-10);
}

TEST_CASE("ordered-vs-forest-contracted-block", "[eval][ordered-executor]") {
  using sequant::evaluate;
  using sequant::eval::analyze_legality;
  using sequant::eval::build_ordered_schedule;
  using sequant::eval::compute_dag_boulevard;
  using sequant::eval::evaluate_ordered_schedule;
  using sequant::eval::OrderedSchedule;
  using sequant::eval::RichSchedule;
  using sequant::eval::ScopeBlock;
  using TArrayD = TA::TSpArrayD;
  using node_t = sequant::FullBinaryNode<sequant::EvalExprTA>;

  auto& world = TA::get_default_world();
  // aux multi-tiled (naux 12 in tiles of 4 -> 3 tiles) so x_1 batches.
  rand_tensor_yield<double, TA::SparsePolicy> yield_{world, 4, 6, 12};
  yield_.set_max_tile(4);

  auto const aux =
      sequant::get_default_context().index_basis_registry()->retrieve_space(
          L"x");

  // Two summable roots sharing S = g*h (carries aux x_1, free at the child,
  // contracted at each root -- an AccumulateSum output of the x_1 block):
  //   F1 = (g{a2;i1;x1} * h{i3;a2}) * (p{a3;i2;x1} * q{i4;a3})
  //   F2 = (g{a2;i1;x1} * h{i3;a2}) * (r{a3;i2;x1} * w{i4;a3})
  // both contract x_1 (aux-aux) -> results over {i1,i2,i3,i4}.
  auto const t1 = sequant::deserialize<sequant::ExprPtr>(
      L"(g{a_2;i_1;x_1} * h{i_3;a_2}) * (p{a_3;i_2;x_1} * q{i_4;a_3})");
  auto const t2 = sequant::deserialize<sequant::ExprPtr>(
      L"(g{a_2;i_1;x_1} * h{i_3;a_2}) * (r{a_3;i_2;x_1} * w{i_4;a_3})");
  std::string const target = "i_1,i_2,i_3,i_4";
  std::vector<node_t> forest{eval_node(t1), eval_node(t2)};

  // Reference: unbatched forest descent (ground truth), taken BEFORE
  // node_slice_mask() is stamped below -- forest descent ignores it regardless
  // (no custom evaluator installed), but this keeps the reference call
  // manifestly independent of the annotation.
  auto const ref = evaluate(forest, target, yield_)->get<TArrayD>();

  // compute_dag_boulevard (peak_profile.hpp) builds each occurrence's
  // enclosing-loop context (OccurrenceRec::ectx) off node_slice_mask() during
  // its descent -- the SAME annotation the runtime batched evaluator consults,
  // and the one build_ordered_schedule's own fixture
  // (test_ordered_schedule.cpp's W/{Κ} forest) stamps on the node that REALIZES
  // the loop. Without it no occurrence has an enclosing x_1 loop, so
  // classify_axis's LoopLocal check (bound lockstep to an enclosing loop of the
  // SAME index) can never find one and every x_1-carrying value falls to
  // LoopCarried (AccumulateScatter) instead of Reduction/LoopLocal -- exactly
  // the wrong classification this test's own precondition check caught. Each
  // root itself is the node that contracts x_1 (batch_axis finds it as the
  // shared index between the root's two factors), so node_slice_mask() goes
  // there.
  auto accept_aux = [aux](sequant::Index const& ix) {
    return ix.space() == aux;
  };
  sequant::Index x1;
  for (auto& nd : forest) {
    auto const ax = sequant::batch_axis(nd, accept_aux);
    REQUIRE(ax.has_value());
    x1 = *ax;
    nd->set_node_slice_mask({{*ax, sequant::BatchModeType::Contracted}});
    // This node realizes (opens) the loop, so mirror the DP: peak_profile's
    // ectx is now built from batch_loops_opened_here, not node_slice_mask.
    nd->set_batch_loops_opened_here(
        {{*ax, sequant::BatchModeType::Contracted}});
  }
  REQUIRE(x1.space() == aux);

  // x_1 (the aux space) is the only batchable Contracted axis; no
  // External axis at all -- the natural fixture for a Contracted-only block.
  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = [aux](sequant::Index const& ix) {
    return ix.space() == aux;
  };
  policy.is_batchable_external_index = [](sequant::Index const&) {
    return false;
  };

  sequant::eval::dryrun::SizeRegime const regime;
  sequant::eval::dryrun::CostModel const cm{regime};
  auto const block_of = [](sequant::Index const&) -> std::size_t { return 4; };
  RichSchedule const rich = compute_dag_boulevard(forest, cm, block_of);
  auto const legality = analyze_legality(rich, forest, policy);
  OrderedSchedule const ordered =
      build_ordered_schedule(rich, legality, policy, {L"x"});

  // Precondition this test exists to exercise: a realized Contracted loop
  // block at the root, with at least one AccumulateSum output (the shared
  // reduction each root's own build resolves to) -- the shape the unbatched
  // tests do NOT produce.
  ScopeBlock const* x_block = nullptr;
  for (auto const& step : ordered.root.steps)
    if (auto const* b = std::get_if<ScopeBlock>(&step.value)) x_block = b;
  REQUIRE(x_block != nullptr);
  REQUIRE(x_block->kind == sequant::BatchModeType::Contracted);
  REQUIRE(!x_block->outputs.empty());
  for (auto const& [vid, kind] : x_block->outputs)
    REQUIRE(kind == sequant::eval::OutputKind::AccumulateSum);

  // The x_1 block must home the shared composite S as a plain BuildStep
  // (LoopLocal).
  std::size_t n_build_ids = 0;
  for (auto const& step : x_block->steps)
    if (std::holds_alternative<sequant::eval::BuildStep>(step.value))
      ++n_build_ids;
  REQUIRE(n_build_ids > 0);

  // evaluate_ordered_schedule over the single x_1 loop block.
  auto cache = sequant::CacheManager<node_t>::empty();
  auto aops = yield_.array_ops();
  cache.set_array_ops(&aops);
  std::function<std::size_t(sequant::Index const&)> const target_batch =
      [](sequant::Index const&) -> std::size_t { return 4; };
  auto const got = evaluate_ordered_schedule(forest, ordered, rich, target,
                                             yield_, cache, target_batch)
                       ->get<TArrayD>();

  // Agreement to within FP noise (the batched accumulation reorders the
  // x_1 contraction vs the unbatched reference).
  TArrayD diff;
  diff(target) = got(target) - ref(target);
  double const rel = TA::norm2(diff) / TA::norm2(ref);
  INFO("relative L2 diff = " << rel);
  CHECK(rel < 1e-10);
}

// Numerical equivalence of evaluate_ordered_schedule vs forest descent for an
// UNBATCHED flat forest: NO batch axis is stamped, so build_ordered_schedule
// emits only root-level BuildSteps and no ScopeBlock. This exercises the
// ordered executor's pure root-walk + combine_forest_roots + homing path with
// real TA data -- the path the water-8 CSV-CCk run diverges on even with
// batching OFF, and which the batched flat tests above never cover. If the
// ordered result disagrees with forest descent here, the bug is in that
// unbatched core, not in the batched loop path or in ToT tiles.
TEST_CASE("ordered-vs-forest-flat", "[eval][ordered-executor]") {
  using sequant::evaluate;
  using sequant::eval::analyze_legality;
  using sequant::eval::build_ordered_schedule;
  using sequant::eval::compute_dag_boulevard;
  using sequant::eval::evaluate_ordered_schedule;
  using sequant::eval::OrderedSchedule;
  using sequant::eval::RichSchedule;
  using TArrayD = TA::TSpArrayD;
  using node_t = sequant::FullBinaryNode<sequant::EvalExprTA>;

  auto& world = TA::get_default_world();
  rand_tensor_yield<double, TA::SparsePolicy> yield_{world, 4, 6, 12};
  yield_.set_max_tile(4);

  // Two summable roots sharing S = g*h, both contracting the aux x_1 (an
  // aux-aux edge), results over {i1,i2,i3,i4} -- same forest as the batched
  // Contracted test, but here NOT stamped node_slice_mask and NOT made
  // batchable, so the schedule is a flat sequence of BuildSteps (no loop
  // block).
  auto const t1 = sequant::deserialize<sequant::ExprPtr>(
      L"(g{a_2;i_1;x_1} * h{i_3;a_2}) * (p{a_3;i_2;x_1} * q{i_4;a_3})");
  auto const t2 = sequant::deserialize<sequant::ExprPtr>(
      L"(g{a_2;i_1;x_1} * h{i_3;a_2}) * (r{a_3;i_2;x_1} * w{i_4;a_3})");
  std::string const target = "i_1,i_2,i_3,i_4";
  std::vector<node_t> forest{eval_node(t1), eval_node(t2)};

  auto const ref = evaluate(forest, target, yield_)->get<TArrayD>();

  // Empty policy: nothing is batchable, so no node_slice_mask is consulted and
  // the schedule has no ScopeBlock.
  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = [](sequant::Index const&) {
    return false;
  };
  policy.is_batchable_external_index = [](sequant::Index const&) {
    return false;
  };

  sequant::eval::dryrun::SizeRegime const regime;
  sequant::eval::dryrun::CostModel const cm{regime};
  auto const block_of = [](sequant::Index const&) -> std::size_t { return 4; };
  RichSchedule const rich = compute_dag_boulevard(forest, cm, block_of);
  auto const legality = analyze_legality(rich, forest, policy);
  OrderedSchedule const ordered =
      build_ordered_schedule(rich, legality, policy, {});

  // Precondition: no ScopeBlock -- the schedule is flat root BuildSteps.
  for (auto const& step : ordered.root.steps)
    REQUIRE(!std::holds_alternative<sequant::eval::ScopeBlock>(step.value));

  auto cache = sequant::CacheManager<node_t>::empty();
  std::function<std::size_t(sequant::Index const&)> const target_batch =
      [](sequant::Index const&) -> std::size_t { return 4; };
  auto const got = evaluate_ordered_schedule(forest, ordered, rich, target,
                                             yield_, cache, target_batch)
                       ->get<TArrayD>();

  TArrayD diff;
  diff(target) = got(target) - ref(target);
  double const rel = TA::norm2(diff) / TA::norm2(ref);
  INFO("relative L2 diff (unbatched ordered vs forest descent) = " << rel);
  CHECK(rel < 1e-12);
}

// Numerical equivalence of evaluate_ordered_schedule vs forest descent for a
// ToT (Tensor-of-Tensor / composite-proto-index) forest, UNBATCHED. This is the
// CSV-CCk tile type: composite legs C{m;a<i,j>} make the result a nested ToT.
// The flat-tensor ordered tests (batched and unbatched) all pass, and the
// water-8 CSV-CCk run diverges even with batching OFF, so this reproduces that
// divergence in the fast unit suite: if the ordered ToT result disagrees with
// forest descent, the bug is in the ordered executor's ToT path (root-walk /
// combine_forest_roots / homing), independent of batching.
TEST_CASE("ordered-vs-forest-tot", "[eval][ordered-executor]") {
  using sequant::evaluate;
  using sequant::eval::analyze_legality;
  using sequant::eval::build_ordered_schedule;
  using sequant::eval::compute_dag_boulevard;
  using sequant::eval::evaluate_ordered_schedule;
  using sequant::eval::OrderedSchedule;
  using sequant::eval::RichSchedule;
  using node_t = sequant::FullBinaryNode<sequant::EvalExprTA>;
  using ToTArray = TA::DistArray<tot_tile_t<double>, TA::SparsePolicy>;

  auto& world = TA::get_default_world();
  rand_tensor_yield<double, TA::SparsePolicy> yield_{world, /*nocc=*/12,
                                                     /*nvirt=*/4, /*naux=*/8};
  yield_.set_max_tile(4);

  // Two summable ToT roots (composite proto occ a<i_1,i_2>), sharing the g leg;
  // both results carry the same outer occ target, so the root-combine sums
  // them -- exercising combine_forest_roots on ToT tiles too.
  auto const t1 = sequant::deserialize<sequant::ExprPtr>(
      L"(g{m_1;m_2} * C{m_2;a1<i_1,i_2>}) * C{a2<i_1,i_2>;m_1}");
  auto const t2 = sequant::deserialize<sequant::ExprPtr>(
      L"(g{m_1;m_2} * D{m_2;a1<i_1,i_2>}) * D{a2<i_1,i_2>;m_1}");
  std::vector<node_t> forest{eval_node(t1), eval_node(t2)};
  std::string const target = forest.front()->annot();

  auto const ref = evaluate(forest, target, yield_)->get<ToTArray>();
  REQUIRE(TA::norm2(ref) > 0.0);

  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = [](sequant::Index const&) {
    return false;
  };
  policy.is_batchable_external_index = [](sequant::Index const&) {
    return false;
  };

  sequant::eval::dryrun::SizeRegime const regime;
  sequant::eval::dryrun::CostModel const cm{regime};
  auto const block_of = [](sequant::Index const&) -> std::size_t { return 4; };
  RichSchedule const rich = compute_dag_boulevard(forest, cm, block_of);
  auto const legality = analyze_legality(rich, forest, policy);
  OrderedSchedule const ordered =
      build_ordered_schedule(rich, legality, policy, {});
  for (auto const& step : ordered.root.steps)
    REQUIRE(!std::holds_alternative<sequant::eval::ScopeBlock>(step.value));

  auto cache = sequant::CacheManager<node_t>::empty();
  std::function<std::size_t(sequant::Index const&)> const target_batch =
      [](sequant::Index const&) -> std::size_t { return 4; };
  auto const got = evaluate_ordered_schedule(forest, ordered, rich, target,
                                             yield_, cache, target_batch)
                       ->get<ToTArray>();

  ToTArray diff;
  diff(target) = got(target) - ref(target);
  double const rel =
      std::sqrt(diff(target).dot(diff(target)) / ref(target).dot(ref(target)));
  INFO("relative L2 diff (unbatched ToT ordered vs forest descent) = " << rel);
  CHECK(rel < 1e-12);
}

// CROSS-ITERATION equivalence of evaluate_ordered_schedule vs forest descent:
// the MPQC CC pattern -- ONE cache reused across iterations, cache.reset()
// between them, and a "volatile" amplitude leaf ('t') that changes each
// iteration while every other leaf (the integrals) stays fixed. The ordered
// executor's volatile-vs-persistent homing MUST drop 't'-dependent values on
// reset() (recompute them with the new 't') and keep the 't'-independent ones.
// The water-8 CSV-CCk run's ordered path is correct on iteration 1 but wrong on
// iteration 2 (energy -1.6028 == forest descent at iter 1, then diverges), so
// this reproduces that cross-iteration divergence in the fast unit suite. If
// the second ordered result disagrees with forest descent, the ordered homing
// leaks stale 't'-dependent state (or mutates a persistent buffer) across
// reset().
TEST_CASE("ordered-vs-forest-reset", "[eval][ordered-executor]") {
  using sequant::evaluate;
  using sequant::eval::analyze_legality;
  using sequant::eval::build_ordered_schedule;
  using sequant::eval::compute_dag_boulevard;
  using sequant::eval::evaluate_ordered_schedule;
  using sequant::eval::OrderedSchedule;
  using sequant::eval::RichSchedule;
  using TArrayD = TA::TSpArrayD;
  using node_t = sequant::FullBinaryNode<sequant::EvalExprTA>;

  auto& world = TA::get_default_world();
  rand_tensor_yield<double, TA::SparsePolicy> yield_{world, 8, 4, 8};
  yield_.set_max_tile(4);

  // Shared composite S = g*h (t-INDEPENDENT -> persistent, survives reset).
  // Root F1 = S * t   (contains 't' -> volatile, dropped+recomputed on reset).
  // Root F2 = S * u   (no 't'       -> persistent, kept across reset).
  // Both results over {i_1,i_2}; the root-combine sums them.
  auto const t1 = sequant::deserialize<sequant::ExprPtr>(
      L"(g{i_1;a_1} * h{a_1;i_3}) * t{i_3;i_2}");
  auto const t2 = sequant::deserialize<sequant::ExprPtr>(
      L"(g{i_1;a_1} * h{a_1;i_3}) * u{i_3;i_2}");
  std::string const target = "i_1,i_2";
  std::vector<node_t> forest{eval_node(t1), eval_node(t2)};

  // node-level volatility: leaf tensor labeled 't' (as MPQC lifts
  // policy.is_volatile_leaf).
  std::function<bool(node_t const&)> const is_vol = [](node_t const& n) {
    return n.leaf() && n->is_tensor() && n->as_tensor().label() == L"t";
  };
  auto const is_vol_leaf = [](node_t const& n) {
    return n.leaf() && n->is_tensor() && n->as_tensor().label() == L"t";
  };

  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = [](sequant::Index const&) {
    return false;
  };
  policy.is_batchable_external_index = [](sequant::Index const&) {
    return false;
  };
  sequant::eval::dryrun::SizeRegime const regime;
  sequant::eval::dryrun::CostModel const cm{regime};
  auto const block_of = [](sequant::Index const&) -> std::size_t { return 4; };
  RichSchedule const rich = compute_dag_boulevard(forest, cm, block_of);
  auto const legality = analyze_legality(rich, forest, policy);
  OrderedSchedule const ordered =
      build_ordered_schedule(rich, legality, policy, {});

  std::function<std::size_t(sequant::Index const&)> const target_batch =
      [](sequant::Index const&) -> std::size_t { return 4; };

  // ONE cache reused across both "iterations", persistence-classified by the
  // SAME volatile predicate MPQC uses (shared_cache_for wraps this).
  auto cache = sequant::cache_manager(forest, is_vol_leaf);

  // ---- iteration 1 (t = A) ----
  auto const ref1 = evaluate(forest, target, yield_)->get<TArrayD>();
  auto const got1 =
      evaluate_ordered_schedule(forest, ordered, rich, target, yield_, cache,
                                target_batch, {}, is_vol)
          ->get<TArrayD>();
  {
    TArrayD d;
    d(target) = got1(target) - ref1(target);
    double const rel1 = TA::norm2(d) / TA::norm2(ref1);
    INFO("iter-1 relative L2 diff = " << rel1);
    CHECK(rel1 < 1e-12);
  }

  // ---- between iterations: reset the cache and change ONLY 't' ----
  cache.reset();
  yield_.reset_label(L"t");

  // ---- iteration 2 (t = B, integrals unchanged) ----
  auto const ref2 = evaluate(forest, target, yield_)->get<TArrayD>();
  auto const got2 =
      evaluate_ordered_schedule(forest, ordered, rich, target, yield_, cache,
                                target_batch, {}, is_vol)
          ->get<TArrayD>();
  TArrayD d2;
  d2(target) = got2(target) - ref2(target);
  double const rel2 = TA::norm2(d2) / TA::norm2(ref2);
  INFO("iter-2 relative L2 diff (after reset + changed 't') = " << rel2);
  CHECK(rel2 < 1e-12);
}

// The water-8 intersection: a BATCHED (aux/Contracted) loop AND cross-iteration
// cache reuse with a changed volatile 't'. All prior ordered tests pass; the
// batched ones are single-eval and the cross-iteration one is unbatched, so
// this combines them -- the untested overlap where the batched homing / scratch
// might leak state across reset(). A shared composite S=g*h is persistent
// (survives reset); root F1 = S*(t*q) contracts aux x_1 AND contains 't' (so
// volatile, recomputed with the new 't'); root F2 = S*(p*q) has no 't'
// (persistent). If ordered disagrees with forest descent on iteration 2, the
// batched path leaks stale 't'-dependent state across reset.
//
// It runs once per cache reuse threshold (min_repeats): 1 registers every
// eligible internal node in the cache's node-keyed map, 2 only the repeated
// ones plus the persistent frontier, and 1000000 the frontier alone. The
// ordered executor takes values, lives and persistence from its cell table
// and the persistent store, not from that map, so its result must not depend
// on the threshold -- which is what lets MPQC hand it the same
// eval:cache:min_repeats (default 2) as forest descent.
// The ordered executor with values kept on disk (eval::DiskSpill) on the
// TiledArray backend: same numbers as forest descent, with the qualifying
// values really written to and read back from scratch files.
TEST_CASE("ordered-disk-spill-ta", "[eval][ordered-executor][disk]") {
  using sequant::evaluate;
  using sequant::eval::analyze_legality;
  using sequant::eval::build_ordered_schedule;
  using sequant::eval::compute_dag_boulevard;
  using sequant::eval::evaluate_ordered_schedule;
  using sequant::eval::OrderedSchedule;
  using sequant::eval::RichSchedule;
  using TArrayD = TA::TSpArrayD;
  using node_t = sequant::FullBinaryNode<sequant::EvalExprTA>;

  auto& world = TA::get_default_world();
  rand_tensor_yield<double, TA::SparsePolicy> yield_{world, 4, 6, 12};
  yield_.set_max_tile(4);
  auto const aux =
      sequant::get_default_context().index_basis_registry()->retrieve_space(
          L"x");

  // two roots sharing the aux-carrying intermediate g*h; x_1 is batched
  auto const t1 = sequant::deserialize<sequant::ExprPtr>(
      L"(g{a_2;i_1;x_1} * h{i_3;a_2}) * (t{a_3;i_2;x_1} * q{i_4;a_3})");
  auto const t2 = sequant::deserialize<sequant::ExprPtr>(
      L"(g{a_2;i_1;x_1} * h{i_3;a_2}) * (p{a_3;i_2;x_1} * q{i_4;a_3})");
  std::string const target = "i_1,i_2,i_3,i_4";
  std::vector<node_t> forest{eval_node(t1), eval_node(t2)};
  auto accept_aux = [aux](sequant::Index const& ix) {
    return ix.space() == aux;
  };
  for (auto& nd : forest) {
    auto const ax = sequant::batch_axis(nd, accept_aux);
    REQUIRE(ax.has_value());
    nd->set_node_slice_mask({{*ax, sequant::BatchModeType::Contracted}});
    nd->set_batch_loops_opened_here(
        {{*ax, sequant::BatchModeType::Contracted}});
  }
  std::function<bool(node_t const&)> const is_vol = [](node_t const& n) {
    return n.leaf() && n->is_tensor() && n->as_tensor().label() == L"t";
  };
  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = accept_aux;
  policy.is_batchable_external_index = [](sequant::Index const&) {
    return false;
  };
  sequant::eval::dryrun::SizeRegime const regime;
  sequant::eval::dryrun::CostModel const cm{regime};
  auto const block_of = [](sequant::Index const&) -> std::size_t { return 4; };
  RichSchedule const rich = compute_dag_boulevard(forest, cm, block_of);
  auto const legality = analyze_legality(rich, forest, policy);
  OrderedSchedule const ordered =
      build_ordered_schedule(rich, legality, policy, {L"x"});
  std::function<std::size_t(sequant::Index const&)> const target_batch =
      [](sequant::Index const&) -> std::size_t { return 4; };

  auto const ref = evaluate(forest, target, yield_)->get<TArrayD>();
  auto const rel_error = [&ref](TArrayD const& got) {
    TArrayD d;
    d(std::string("0,1,2,3")) =
        got(std::string("0,1,2,3")) - ref(std::string("0,1,2,3"));
    return TA::norm2(d) / TA::norm2(ref);
  };
  auto const disk_stats = [&world] {
    world.gop.fence();
    auto const s = TA::disk_io_stats();
    std::array<std::size_t, 2> n{s.tiles_written, s.tiles_read};
    world.gop.sum(n.data(), 2);
    return n;
  };

  auto cache = sequant::cache_manager(forest, is_vol, std::size_t{2});
  auto aops = yield_.array_ops();
  cache.set_array_ops(&aops);
  sequant::eval::DiskSpill spill;
  spill.min_bytes = 1;  // everything that qualifies
  cache.set_disk_spill(&spill);

  TA::reset_disk_io_stats();
  world.gop.fence();
  for (int iteration = 0; iteration < 2; ++iteration) {
    INFO("iteration " << iteration);
    auto const got =
        evaluate_ordered_schedule(forest, ordered, rich, target, yield_, cache,
                                  target_batch, {}, is_vol)
            ->get<TArrayD>();
    CHECK(rel_error(got) < 1e-12);
    cache.reset();
  }
  // values went to disk and came back
  CHECK(spill.n_writes > 0);
  CHECK(spill.n_reads > 0);
  auto const io = disk_stats();
  CHECK(io[0] > 0);  // tiles written
  CHECK(io[1] > 0);  // tiles read
}

// A value assembled by scattering the batches of a loop into disjoint blocks,
// and read after the loop, is assembled on disk block by block once its size
// is known from an earlier evaluation (DiskSpill::measured_bytes): it is
// never whole in memory.
TEST_CASE("ordered-disk-scatter-ta", "[eval][ordered-executor][disk]") {
  using sequant::evaluate;
  using sequant::eval::analyze_legality;
  using sequant::eval::build_ordered_schedule;
  using sequant::eval::compute_dag_boulevard;
  using sequant::eval::evaluate_ordered_schedule;
  using sequant::eval::OrderedSchedule;
  using sequant::eval::OutputKind;
  using sequant::eval::RichSchedule;
  using sequant::eval::ScopeBlock;
  using TArrayD = TA::TSpArrayD;
  using node_t = sequant::FullBinaryNode<sequant::EvalExprTA>;

  auto& world = TA::get_default_world();
  rand_tensor_yield<double, TA::SparsePolicy> yield_{world, 8, 6, 12};
  yield_.set_max_tile(4);
  auto const occ =
      sequant::get_default_context().index_basis_registry()->retrieve_space(
          L"i");

  // S = g*h carries i_1 and is built inside a loop over i_1 (opened at S);
  // the root reads S whole, after the loop. g is volatile, so S is rebuilt
  // by every evaluation rather than carried over from the previous one.
  auto const t = sequant::deserialize<sequant::ExprPtr>(
      L"(g{a_2;i_1} * h{a_3;a_2}) * q{i_1;a_5}");
  std::string const target = "a_3,a_5";
  std::vector<node_t> forest{eval_node(t)};
  auto const ref = evaluate(forest, target, yield_)->get<TArrayD>();

  sequant::Index const i1{L"i_1"};
  auto& S = const_cast<node_t&>(forest.front().left());
  REQUIRE(!S.leaf());
  S->set_node_slice_mask({{i1, sequant::BatchModeType::External}});
  S->set_batch_loops_opened_here({{i1, sequant::BatchModeType::External}});

  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = [](sequant::Index const&) {
    return false;
  };
  policy.is_batchable_external_index = [occ](sequant::Index const& ix) {
    return ix.space() == occ;
  };
  sequant::eval::dryrun::SizeRegime const regime;
  sequant::eval::dryrun::CostModel const cm{regime};
  auto const block_of = [](sequant::Index const&) -> std::size_t { return 4; };
  RichSchedule const rich = compute_dag_boulevard(forest, cm, block_of);
  auto const legality = analyze_legality(rich, forest, policy);
  OrderedSchedule const ordered =
      build_ordered_schedule(rich, legality, policy, {L"i"});
  ScopeBlock const* i_block = nullptr;
  for (auto const& step : ordered.root.steps)
    if (auto const* b = std::get_if<ScopeBlock>(&step.value)) i_block = b;
  REQUIRE(i_block != nullptr);
  REQUIRE(i_block->outputs.size() == 1);
  REQUIRE(i_block->outputs.front().second == OutputKind::AccumulateScatter);

  std::function<bool(node_t const&)> const is_vol = [](node_t const& n) {
    return n.leaf() && n->is_tensor() && n->as_tensor().label() == L"g";
  };
  auto cache = sequant::CacheManager<node_t>::empty();
  auto aops = yield_.array_ops();
  REQUIRE(static_cast<bool>(aops.make_zeros_on_disk));
  cache.set_array_ops(&aops);
  std::function<std::size_t(sequant::Index const&)> const target_batch =
      [](sequant::Index const&) -> std::size_t { return 4; };
  sequant::eval::DiskSpill spill;
  spill.min_bytes = 1;
  cache.set_disk_spill(&spill);

  auto const rel_error = [&](TArrayD const& got) {
    TArrayD d;
    d(target) = got(target) - ref(target);
    return TA::norm2(d) / TA::norm2(ref);
  };
  for (int iteration = 0; iteration < 3; ++iteration) {
    INFO("iteration " << iteration);
    auto const got =
        evaluate_ordered_schedule(forest, ordered, rich, target, yield_, cache,
                                  target_batch, {}, is_vol)
            ->get<TArrayD>();
    CHECK(rel_error(got) < 1e-12);
    // the first evaluation learns the value's size while assembling it in
    // memory; later ones assemble it on disk
    if (iteration == 0)
      CHECK(spill.n_assembled_on_disk == 0);
    else
      CHECK(spill.n_assembled_on_disk == static_cast<std::size_t>(iteration));
    cache.reset();
  }
  CHECK(spill.n_writes > 0);
  CHECK(spill.n_reads > 0);
}

TEST_CASE("ordered-vs-forest-reset-batched",
          "[eval][ordered-executor][ordered-crossiter-bug][cache_manager]") {
  using sequant::evaluate;
  using sequant::eval::analyze_legality;
  using sequant::eval::build_ordered_schedule;
  using sequant::eval::compute_dag_boulevard;
  using sequant::eval::evaluate_ordered_schedule;
  using sequant::eval::OrderedSchedule;
  using sequant::eval::RichSchedule;
  using TArrayD = TA::TSpArrayD;
  using node_t = sequant::FullBinaryNode<sequant::EvalExprTA>;

  auto& world = TA::get_default_world();
  rand_tensor_yield<double, TA::SparsePolicy> yield_{world, 4, 6, 12};
  yield_.set_max_tile(4);
  auto const aux =
      sequant::get_default_context().index_basis_registry()->retrieve_space(
          L"x");

  auto const t1 = sequant::deserialize<sequant::ExprPtr>(
      L"(g{a_2;i_1;x_1} * h{i_3;a_2}) * (t{a_3;i_2;x_1} * q{i_4;a_3})");
  auto const t2 = sequant::deserialize<sequant::ExprPtr>(
      L"(g{a_2;i_1;x_1} * h{i_3;a_2}) * (p{a_3;i_2;x_1} * q{i_4;a_3})");
  std::string const target = "i_1,i_2,i_3,i_4";
  std::vector<node_t> forest{eval_node(t1), eval_node(t2)};

  // stamp aux Contracted on each root (the node that contracts x_1).
  auto accept_aux = [aux](sequant::Index const& ix) {
    return ix.space() == aux;
  };
  for (auto& nd : forest) {
    auto const ax = sequant::batch_axis(nd, accept_aux);
    REQUIRE(ax.has_value());
    nd->set_node_slice_mask({{*ax, sequant::BatchModeType::Contracted}});
    // realizer node opens the loop; ectx is built from opens (peak_profile).
    nd->set_batch_loops_opened_here(
        {{*ax, sequant::BatchModeType::Contracted}});
  }

  std::function<bool(node_t const&)> const is_vol = [](node_t const& n) {
    return n.leaf() && n->is_tensor() && n->as_tensor().label() == L"t";
  };
  auto const is_vol_leaf = is_vol;

  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = [aux](sequant::Index const& ix) {
    return ix.space() == aux;
  };
  policy.is_batchable_external_index = [](sequant::Index const&) {
    return false;
  };
  sequant::eval::dryrun::SizeRegime const regime;
  sequant::eval::dryrun::CostModel const cm{regime};
  auto const block_of = [](sequant::Index const&) -> std::size_t { return 4; };
  RichSchedule const rich = compute_dag_boulevard(forest, cm, block_of);
  auto const legality = analyze_legality(rich, forest, policy);
  OrderedSchedule const ordered =
      build_ordered_schedule(rich, legality, policy, {L"x"});
  bool has_block = false;
  for (auto const& step : ordered.root.steps)
    if (std::holds_alternative<sequant::eval::ScopeBlock>(step.value))
      has_block = true;
  REQUIRE(has_block);

  std::function<std::size_t(sequant::Index const&)> const target_batch =
      [](sequant::Index const&) -> std::size_t { return 4; };
  auto const min_repeats =
      GENERATE(std::size_t{1}, std::size_t{2}, std::size_t{1000000});
  INFO("min_repeats = " << min_repeats);
  auto cache = sequant::cache_manager(forest, is_vol_leaf, min_repeats);
  auto aops = yield_.array_ops();
  cache.set_array_ops(&aops);

  // The threshold really changes what the map holds. At 1 it registers the two
  // roots; S, t*q and p*q carry the batched x_1 and are refused run-scope
  // residence whatever the threshold. Above 1 nothing qualifies, so the map is
  // empty and the ordered executor must manage on its cell table and
  // persistent store alone.
  auto const n_keys = [](auto const& c) {
    std::size_t n = 0;
    c.for_each_key([&n](node_t const&) { ++n; });
    return n;
  };
  auto const n_keys_at_1 =
      n_keys(sequant::cache_manager(forest, is_vol_leaf, std::size_t{1}));
  REQUIRE(n_keys_at_1 > 0);
  if (min_repeats > 1) CHECK(n_keys(cache) < n_keys_at_1);

  auto const ref1 = evaluate(forest, target, yield_)->get<TArrayD>();
  auto const got1 =
      evaluate_ordered_schedule(forest, ordered, rich, target, yield_, cache,
                                target_batch, {}, is_vol)
          ->get<TArrayD>();
  {
    TArrayD d;
    d(target) = got1(target) - ref1(target);
    double const r = TA::norm2(d) / TA::norm2(ref1);
    INFO("iter-1 rel diff = " << r);
    CHECK(r < 1e-10);
  }

  cache.reset();
  yield_.reset_label(L"t");

  auto const ref2 = evaluate(forest, target, yield_)->get<TArrayD>();
  auto const got2 =
      evaluate_ordered_schedule(forest, ordered, rich, target, yield_, cache,
                                target_batch, {}, is_vol)
          ->get<TArrayD>();
  TArrayD d2;
  d2(target) = got2(target) - ref2(target);
  double const r2 = TA::norm2(d2) / TA::norm2(ref2);
  INFO("iter-2 rel diff (batched, after reset + changed 't') = " << r2);
  CHECK(r2 < 1e-10);
}

// Ordered executor, the External counterpart of the Contracted-block test
// (see ordered_schedule.hpp's own doc comments for the
// OrderedSchedule IR and ordered_executor.hpp's
// detail::run_ordered_contracted_block for the executor this test drives):
// EQUIVALENCE for a realized External loop block (AccumulateScatter,
// loop-carried output). Mirrors the Contracted-block test's harness almost
// exactly (same shared-composite structure, same pipeline), but
// with the batch axis a SPECTATOR that survives into each root's own result
// (occ i_1) instead of one both roots reduce away: F1/F2 = S ⊗ T_k, an OUTER
// PRODUCT between the i_1-carrying shared composite S and an all-virtual
// factor T_k that shares no index with S at all, so i_1 is never contracted
// anywhere -- it is free on F1/F2's own result, which is exactly what makes
// build_ordered_schedule classify it LoopCarried (escaping as
// AccumulateScatter) rather than Reduction (AccumulateSum, the Contracted-block
// test's shape). Every i-space index anywhere in the forest is the SAME literal
// i_1 (every other free index is virtual, a different space entirely,
// deliberately kept out of the "i" axis TYPE's bucket) so the
// single-physical-label simplification run_ordered_contracted_block's own \note
// documents holds throughout -- see that \note for why a forest naming the occ
// TYPE under more than one physical Index in one block is out of scope here.
// Real TA data at a small tractable size (the DryRun backend is zero-data and
// cannot witness a dropped/double-written scatter slice).
TEST_CASE("ordered-vs-forest-external-block", "[eval][ordered-executor]") {
  using sequant::evaluate;
  using sequant::eval::analyze_legality;
  using sequant::eval::build_ordered_schedule;
  using sequant::eval::compute_dag_boulevard;
  using sequant::eval::evaluate_ordered_schedule;
  using sequant::eval::OrderedSchedule;
  using sequant::eval::OutputKind;
  using sequant::eval::RichSchedule;
  using sequant::eval::ScopeBlock;
  using TArrayD = TA::TSpArrayD;
  using node_t = sequant::FullBinaryNode<sequant::EvalExprTA>;

  auto& world = TA::get_default_world();
  // occ multi-tiled (nocc 8 in tiles of 4 -> 2 tiles) so i_1 batches into
  // more than one disjoint scatter slice.
  rand_tensor_yield<double, TA::SparsePolicy> yield_{world, 8, 6, 12};
  yield_.set_max_tile(4);

  auto const occ =
      sequant::get_default_context().index_basis_registry()->retrieve_space(
          L"i");

  // S = g*h carries i_1 (free, LoopLocal under the loop F1/F2 realize) and a
  // virtual spectator a_3 (contracts a_2). T1/T2 are ALL-virtual (no occ
  // index anywhere), so F_k = S ⊗ T_k is an OUTER PRODUCT: i_1 shares nothing
  // to contract against and survives whole into F_k's own result --
  // LoopCarried, not Reduction.
  //   S  = g{a_2;i_1} * h{a_3;a_2}
  //   T1 = p{a_4;a_5} * q{a_6;a_4}
  //   T2 = r{a_4;a_5} * w{a_6;a_4}
  //   F1 = S * T1, F2 = S * T2  ->  results over {i_1, a_3, a_5, a_6}
  auto const t1 = sequant::deserialize<sequant::ExprPtr>(
      L"(g{a_2;i_1} * h{a_3;a_2}) * (p{a_4;a_5} * q{a_6;a_4})");
  auto const t2 = sequant::deserialize<sequant::ExprPtr>(
      L"(g{a_2;i_1} * h{a_3;a_2}) * (r{a_4;a_5} * w{a_6;a_4})");
  std::string const target = "i_1,a_3,a_5,a_6";
  std::vector<node_t> forest{eval_node(t1), eval_node(t2)};

  // Reference: unbatched forest descent (ground truth), taken BEFORE
  // node_slice_mask() is stamped below -- forest descent ignores it regardless
  // (no custom evaluator installed), but this keeps the reference call
  // manifestly independent of the annotation.
  auto const ref = evaluate(forest, target, yield_)->get<TArrayD>();

  // compute_dag_boulevard (peak_profile.hpp) builds each occurrence's
  // enclosing-loop context (OccurrenceRec::ectx) off node_slice_mask() during
  // its descent (see the Contracted-block test's own comment for the full
  // mechanics). Both roots themselves realize the i_1 loop (mirroring the
  // Contracted-block test's own precedent of stamping node_slice_mask directly
  // on each forest root): descendants below them (S, g, h) see an enclosing i_1
  // loop and lock-step to it (LoopLocal); the roots' OWN occurrences have no
  // enclosing loop at all (nothing wraps a forest root) and still carry i_1 on
  // their own result, which is exactly the LoopCarried (AccumulateScatter)
  // shape this test exists to exercise.
  sequant::Index const i1{L"i_1"};
  for (auto& nd : forest) {
    nd->set_node_slice_mask({{i1, sequant::BatchModeType::External}});
    // each root realizes (opens) the i_1 loop; ectx is built from opens.
    nd->set_batch_loops_opened_here({{i1, sequant::BatchModeType::External}});
  }

  // i_1 (the occ space) is the only batchable index, marked
  // EXTERNAL (spectator) rather than contracted -- the natural fixture for
  // an External-only block.
  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = [](sequant::Index const&) {
    return false;
  };
  policy.is_batchable_external_index = [occ](sequant::Index const& ix) {
    return ix.space() == occ;
  };

  sequant::eval::dryrun::SizeRegime const regime;
  sequant::eval::dryrun::CostModel const cm{regime};
  auto const block_of = [](sequant::Index const&) -> std::size_t { return 4; };
  RichSchedule const rich = compute_dag_boulevard(forest, cm, block_of);
  auto const legality = analyze_legality(rich, forest, policy);
  OrderedSchedule const ordered =
      build_ordered_schedule(rich, legality, policy, {L"i"});

  // Precondition this test exists to exercise: a realized External loop
  // block at the root, with an AccumulateScatter output for EACH root (F1
  // and F2 each escape the loop on their own).
  ScopeBlock const* i_block = nullptr;
  for (auto const& step : ordered.root.steps)
    if (auto const* b = std::get_if<ScopeBlock>(&step.value)) i_block = b;
  REQUIRE(i_block != nullptr);
  REQUIRE(i_block->kind == sequant::BatchModeType::External);
  REQUIRE(i_block->outputs.size() == 2);
  for (auto const& [vid, kind] : i_block->outputs) {
    (void)vid;
    REQUIRE(kind == OutputKind::AccumulateScatter);
  }

  // The i_1 block must home the shared composite S as a plain BuildStep
  // (LoopLocal), exactly like the Contracted-block test's n_build_ids > 0
  // check.
  std::size_t n_build_ids = 0;
  for (auto const& step : i_block->steps)
    if (std::holds_alternative<sequant::eval::BuildStep>(step.value))
      ++n_build_ids;
  REQUIRE(n_build_ids > 0);

  // evaluate_ordered_schedule over the single i_1 loop block.
  auto cache = sequant::CacheManager<node_t>::empty();
  auto aops = yield_.array_ops();
  cache.set_array_ops(&aops);
  std::function<std::size_t(sequant::Index const&)> const target_batch =
      [](sequant::Index const&) -> std::size_t { return 4; };
  auto const got = evaluate_ordered_schedule(forest, ordered, rich, target,
                                             yield_, cache, target_batch)
                       ->get<TArrayD>();

  // Agreement to within FP noise (the batched scatter reassembles i_1 from
  // disjoint slices in a different order than the unbatched reference).
  TArrayD diff;
  diff(target) = got(target) - ref(target);
  double const rel = TA::norm2(diff) / TA::norm2(ref);
  INFO("relative L2 diff = " << rel);
  CHECK(rel < 1e-10);
}

TEST_CASE("ta_tot_kconjugation_end_to_end", "[eval]") {
  // The two core conjugation states on a tensor-of-tensors leaf, end to end.
  // Neither is a node shape: binarize serves a marked spelling as a plain leaf
  // whose CanonTransform carries the conjugation, and retrieval applies that
  // transform exactly once, so the engine hands back the elementwise conjugate
  // of what the yielder serves for the bare leaf.
  //
  // Both states land on that one reference. A '꙳' over a real basis with an
  // indefinite hermiticity is kept symbolically and decodes to a pure {conj}
  // with the slots in place; a '⁺' on a non-Hermitian tensor decodes to
  // {conj, braket_swap}, and a bra<->ket exchange is layout-invariant for a
  // ToT array because the outer/inner split is by proto indices, not by
  // bundle.
  using namespace sequant;
  auto& world = TA::get_default_world();
  size_t const nocc = 2, nvirt = 3;
  rand_tensor_yield<std::complex<double>, TA::DensePolicy> yield{world, nocc,
                                                                 nvirt};
  using ArrayToT = typename decltype(yield)::array_tot_type;

  // every element of a ToT array, in outer-then-inner traversal order
  auto const flatten = [](ArrayToT const& arr) {
    std::vector<std::complex<double>> out;
    for (auto it = arr.begin(); it != arr.end(); ++it) {
      auto const& outer = it->get();
      for (std::size_t o = 0; o < outer.size(); ++o) {
        auto const& inner = outer[o];
        for (std::size_t k = 0; k < inner.size(); ++k) out.push_back(inner[k]);
      }
    }
    return out;
  };

  // braket symmetry pinned explicitly (:C): the two orientations below are a
  // Conjugate (Hermitian) ToT leaf, independent of the ambient deserializer
  // defaults (which become conservative NonHermitian with the
  // default-tensor-symmetry rework, PR #596)
  auto const swapped =
      deserialize<sequant::ExprPtr>(L"t{i2,i3;a3<i2,i3>,a4<i2,i3>}:N-C-S");
  auto const canonical =
      deserialize<sequant::ExprPtr>(L"t{a3<i2,i3>,a4<i2,i3>;i2,i3}:N-C-S");

  // eval-boundary precondition: leaves keep their orientation (a Conjugate
  // tensor's bundles are never exchanged, no state) -- the two orientations
  // are distinct nodes
  EvalExpr const swapped_leaf{swapped->as<Tensor>()};
  EvalExpr const canon_leaf{canonical->as<Tensor>()};
  auto const is_conj = [](EvalExpr const& leaf) {
    return leaf.expr()->as<Tensor>().kconjugated();
  };
  REQUIRE_FALSE(is_conj(swapped_leaf));
  REQUIRE_FALSE(is_conj(canon_leaf));
  REQUIRE(swapped_leaf.hash_value() != canon_leaf.hash_value());

  SECTION("'꙳' over a real basis: a pure conjugation, slots in place") {
    // the same slot layout over a real basis, with parity None and an
    // indefinite hermiticity: there the '꙳' is kept and is a pure conjugation
    auto rsp = [](std::wstring_view label) {
      IndexSpace sp = Index(label).space();
      sp.field(Field::Real);
      return sp;
    };
    const Index i2(rsp(L"i_2"), 2);
    const Index i3(rsp(L"i_3"), 3);
    const Index a3(rsp(L"a_3"), 3, container::vector<Index>{i2, i3});
    const Index a4(rsp(L"a_4"), 4, container::vector<Index>{i2, i3});
    auto const real_canonical = ex<Tensor>(
        L"t", bra{a3, a4}, ket{i2, i3},
        TensorSymmetries{.perm = Symmetry::Nonsymm,
                         .hermiticity = Hermiticity::NonHermitian,
                         .conjugation_parity = ConjugationParity::None,
                         .column = ColumnSymmetry::Symm});
    REQUIRE(real_canonical->as<Tensor>().base_field() == Field::Real);

    auto conj_side = real_canonical->clone();
    REQUIRE(conj_side->as<Tensor>().kconjugate() == 1);
    REQUIRE(conj_side->as<Tensor>().kconjugated());
    // the slots stay in place: the conjugation is not the bundle exchange
    REQUIRE(conj_side->as<Tensor>().bra()[0].label() == L"a_3");
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    auto const node = binarize<EvalExprTA>(conj_side);
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    REQUIRE(node.leaf());
    REQUIRE(node->canon_transform() == CanonTransform{.conj = true});
    REQUIRE_FALSE(node->expr()->as<Tensor>().kconjugated());
    // the identity layout: the stored array's own modes
    REQUIRE(node->canon_indices() ==
            EvalExprTA{real_canonical->as<Tensor>()}.canon_indices());

    // the array served for the bare leaf, read before the evaluation so that
    // a kernel writing into it could not fake the comparison
    auto const served =
        flatten(yield(node->expr()->as<Tensor>())->get<ArrayToT>());
    REQUIRE_FALSE(served.empty());

    auto cache = CacheManager<FullBinaryNode<EvalExprTA>>::empty();
    auto const res = evaluate(node, node->annot(), yield, cache);
    auto const got = flatten(res->get<ArrayToT>());

    REQUIRE(got.size() == served.size());
    for (std::size_t n = 0; n < served.size(); ++n) {
      auto const expected = std::conj(served[n]);
      CHECK(got[n].real() == Catch::Approx(expected.real()));
      CHECK(got[n].imag() == Catch::Approx(expected.imag()));
    }
  }

  SECTION("'⁺' on a non-Hermitian leaf: {conj, braket_swap}") {
    // an indefinite hermiticity keeps the '⁺', which exchanges the bundles;
    // for a ToT array that exchange is the identity layout, so the served
    // values come back conjugated and in place
    auto const bare =
        deserialize<sequant::ExprPtr>(L"t{a3<i2,i3>,a4<i2,i3>;i2,i3}:N-N-S");
    auto adj_side = bare->clone();
    REQUIRE(adj_side->as<Tensor>().adjoint() == 1);
    REQUIRE(adj_side->as<Tensor>().adjointed());
    REQUIRE(adj_side->as<Tensor>().bra()[0].label() == L"i_2");
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    auto const node = binarize<EvalExprTA>(adj_side);
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    REQUIRE(node.leaf());
    REQUIRE(node->canon_transform() ==
            CanonTransform{.conj = true, .braket_swap = true});
    REQUIRE_FALSE(node->expr()->as<Tensor>().adjointed());
    // the exchange moves no ToT mode: the layout is the bare leaf's
    REQUIRE(node->canon_indices() ==
            EvalExprTA{bare->as<Tensor>()}.canon_indices());

    auto const served =
        flatten(yield(node->expr()->as<Tensor>())->get<ArrayToT>());
    REQUIRE_FALSE(served.empty());

    auto cache = CacheManager<FullBinaryNode<EvalExprTA>>::empty();
    auto const res = evaluate(node, node->annot(), yield, cache);
    auto const got = flatten(res->get<ArrayToT>());

    REQUIRE(got.size() == served.size());
    for (std::size_t n = 0; n < served.size(); ++n) {
      CHECK(got[n].real() == Catch::Approx(served[n].real()));
      CHECK(got[n].imag() == Catch::Approx(-served[n].imag()));
    }
  }
}
// ---------------------------------------------------------------------------
// External-placement correctness reproducer.
//
// Drives the FULL optimizer -> binarize -> stamp_lifetime_masks -> batched TA
// evaluate pipeline (unlike the eval_batched_* cases, which stamp batch modes
// by hand), so the External BatchModeType stamps come from the DP's own
// per-node external opens, not a fixture. This is the only case in which the
// External stamps are produced by the optimizer rather than hand-written.
// Compares the batched result against the plain unbatched reference (ground
// truth).
// ---------------------------------------------------------------------------
namespace {

// Copy the batch-annotation fields from a plain EvalExpr binarized tree
// onto the structurally-identical EvalExprTA tree (to_ta_node's tensor-branch
// reconstructor drops them). Both trees are built by the same binarize/
// transform_node post-order, so a lockstep walk aligns node-for-node.
void copy_batch_annotations(
    sequant::FullBinaryNode<sequant::EvalExpr> const& from,
    sequant::FullBinaryNode<sequant::EvalExprTA>& to) {
  const auto& mask = from->node_slice_mask();
  const_cast<sequant::EvalExprTA&>(*to).set_node_slice_mask(
      sequant::container::svector<
          std::pair<sequant::Index, sequant::BatchModeType>>(mask.begin(),
                                                             mask.end()));
  const auto& sliced = from->sliced_modes();
  const_cast<sequant::EvalExprTA&>(*to).set_sliced_modes(
      sequant::container::svector<sequant::Index>(sliced.begin(),
                                                  sliced.end()));
  const_cast<sequant::EvalExprTA&>(*to).set_batch_order_aware(
      from->batch_order_aware());
  const_cast<sequant::EvalExprTA&>(*to).set_batch_effective_count(
      from->batch_effective_count());
  if (!from.leaf()) {
    copy_batch_annotations(from.left(), to.left());
    copy_batch_annotations(from.right(), to.right());
  }
}

// Dump per-node annotations of a TA eval tree (result indices, node_slice_mask
// modes+kind, sliced_modes, order_aware) for eyeballing placement differences.
void dump_annotations(sequant::FullBinaryNode<sequant::EvalExprTA> const& n,
                      int depth = 0) {
  using sequant::BatchModeType;
  std::string pad(2 * depth, ' ');
  std::string res;
  for (auto const& ix : n->canon_indices()) {
    res += sequant::toUtf8(ix.full_label());
    res += ' ';
  }
  std::string bh;
  for (auto const& [ix, knd] : n->node_slice_mask()) {
    bh += sequant::toUtf8(ix.full_label());
    bh += (knd == BatchModeType::External ? ":ext " : ":con ");
  }
  std::string sm;
  for (auto const& ix : n->sliced_modes()) {
    sm += sequant::toUtf8(ix.full_label());
    sm += ' ';
  }
  std::string ident;
  try {
    ident = sequant::toUtf8(sequant::io::serialization::to_string(n->expr()));
  } catch (...) {
    ident = "?";
  }
  std::cerr << pad << (n.leaf() ? "LEAF " : "NODE ") << "res=[" << res
            << "] batched=[" << bh << "] sliced=[" << sm
            << "] oa=" << (n->batch_order_aware() ? 1 : 0)
            << " | expr=" << ident << "\n";
  if (!n.leaf()) {
    dump_annotations(n.left(), depth + 1);
    dump_annotations(n.right(), depth + 1);
  }
}

}  // namespace

TEST_CASE("dp_external_placement_correctness",
          "[eval][batched-external][node-placement]") {
  using namespace sequant;
  using TArrayD = TA::TSpArrayD;
  using node_t = FullBinaryNode<EvalExprTA>;
  using cache_t = CacheManager<node_t>;

  auto& world = TA::get_default_world();

  auto ibr = get_default_context().index_basis_registry();
  auto occ = ibr->retrieve_space(L"i");
  auto virt = ibr->retrieve_space(L"a");
  auto aux = ibr->retrieve_space(L"x");

  // Actual arrays: occ multi-tiled (40 in tiles of 4 -> 10 blocks) so the
  // external occ mode partitions into > 1 batch, and large vs virt/aux (4) so
  // an i_2-carrying intermediate (~i*i) is the peak and slicing i_2 lowers it,
  // forcing the DP to open i_2's external loop.
  rand_tensor_yield<double, TA::SparsePolicy> yield_{world, /*nocc=*/12,
                                                     /*nvirt=*/4, /*naux=*/4};
  yield_.set_max_tile(4);

  // Term with an external occ spectator (i_2, free on the result and carried on
  // internal nodes) plus a subtree invariant to it. Non-left-deep so the right
  // branch (w*p) carries NO i_2 (invariant), the left branch (g*h) carries i_2.
  // Flat 4-tensor product (no inner parens: those would parse as a nested
  // Product of sub-products, which optimize() treats as < 3 factors and leaves
  // unfactorized => no batch annotations). The optimizer factorizes it. i_2,i_6
  // are occ externals (free on the result, carried across internal nodes);
  // x_1,x_2 are contracted aux.
  // Particle-conserving ladder: virtuals alternate bra<->ket down the chain
  // (a_1: g ket / h bra, a_2: h ket / w bra, a_3: w ket / p bra) and the
  // contracted aux x_1,x_2 sit in the AUX slot (3-slot bra;ket;aux ->
  // Aux-origin, exempt from the strict-braket check). Topology, externals
  // (i_2,i_6) and per-space sizes are unchanged.
  std::string const expr_str =
      "g{i_2;a_1;x_1} * h{a_1;a_2;x_1} * w{a_2;a_3;x_2} * p{a_3;i_6;x_2}";
  std::string const target = "i_2,i_6";

  auto const is_occ = [occ](Index const& ix) { return ix.space() == occ; };
  auto const is_aux = [aux](Index const& ix) { return ix.space() == aux; };

  // idx_to_extent inflated so the modeled peak far exceeds peak_threshold and
  // the DP opens the external occ loop.
  std::function<std::size_t(Index const&)> idxsz =
      [occ, virt, aux](Index const& ix) -> std::size_t {
    if (ix.space() == occ) return 12;
    if (ix.space() == virt) return 4;
    if (ix.space() == aux) return 4;
    return 1;
  };
  std::function<std::size_t(Index const&)> bts =
      [occ](Index const& ix) -> std::size_t {
    return ix.space() == occ ? std::size_t{4} : std::size_t{60};
  };

  auto run = [&]() -> TArrayD {
    auto const expr =
        deserialize<ExprPtr>(std::wstring(expr_str.begin(), expr_str.end()));

    auto axes_map = std::make_shared<std::unordered_map<
        Expr const*, container::vector<NodeBatchAnnotation>>>();

    OptimizeOptions opts;
    opts.objective_function = ObjectiveFunction::DenseTimeSpaceBatched;
    opts.reorder = ReorderSum::NoReorder;
    opts.idx_to_extent = idxsz;
    opts.inner_pow = [](Index const&, std::size_t) -> double { return 1.0; };
    opts.batch_policy.is_batchable_contracted_index = is_aux;
    opts.batch_policy.is_batchable_external_index = is_occ;
    opts.batch_policy.batch_target_size = bts;
    opts.batch_policy.batch_spectator_indices = true;
    opts.batch_policy.peak_threshold = 1.0e3;  // tiny budget => force external
    opts.batch_policy.infeasible_is_error = false;  // may be over budget
    opts.term_batch_axes = axes_map;

    auto optimized = optimize(expr, opts);
    REQUIRE(optimized);
    auto it = axes_map->find(optimized.get());
    REQUIRE(it != axes_map->end());
    auto const& node_axes = it->second;
    std::cerr << "[diag] node_axes.size()=" << node_axes.size() << "\n";
    for (std::size_t j = 0; j < node_axes.size(); ++j) {
      std::cerr << "  node_axes[" << j << "] oa=" << node_axes[j].order_aware
                << " naxes=" << node_axes[j].axes.size() << " :";
      for (auto const& [ix, knd] : node_axes[j].axes)
        std::cerr << " " << toUtf8(ix.full_label())
                  << (knd == BatchModeType::External ? ":ext" : ":con");
      std::cerr << "\n";
    }

    BinarizationOptions bopts;
    bopts.node_batch_axes = node_axes;
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    auto enode = binarize(optimized, {}, bopts);
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END

    auto ta_node = to_ta_node(enode);
    copy_batch_annotations(enode, ta_node);

    // Populate sliced_modes from the External stamps (the real pipeline does
    // this inside CacheManager; the manual empty cache below does not).
    std::array<node_t, 1> forest{ta_node};
    sequant::eval::stamp_lifetime_masks(forest);
    ta_node = forest[0];

    std::cerr << "\n=== DP-opened external loops ===\n";
    dump_annotations(ta_node);

    auto accept = opts.batch_policy.is_batchable_index();
    auto cache = cache_t::empty();
    auto aops = yield_.array_ops();
    cache.set_array_ops(&aops);
    cache.set_custom_evaluator(make_batched_custom_evaluator(
        yield_, bts, accept, make_no_scope_guard{}, never_volatile{}));
    return evaluate(ta_node, target, yield_, cache)->get<TArrayD>();
  };

  // Ground truth: plain unbatched evaluation (no custom evaluator, batch
  // stamps ignored). Also fills yield_'s random leaf cache first.
  auto const ref_expr =
      deserialize<ExprPtr>(std::wstring(expr_str.begin(), expr_str.end()));
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  auto ref_node = to_ta_node(binarize(ref_expr));
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  auto const ref = evaluate(ref_node, target, yield_)->get<TArrayD>();
  REQUIRE(TA::norm2(ref) > 0.0);

  auto const res = run();

  TArrayD d;
  d("i,j") = ref("i,j") - res("i,j");
  double const err = TA::norm2(d);
  std::cerr << "\n[ext-placement] |ref| = " << TA::norm2(ref)
            << "  err = " << err << "\n";

  CHECK(err < 1e-10);
}

// A value whose canonicalization carries a PHASE (an antisymmetric tensor
// written with an odd permutation of its bra/ket: EvalExpr canonicalizes it
// in place and records canon_phase() == -1) must come out of the ordered
// executor with the same sign as it does out of forest descent.
//
// The orientation convention is the scope cache's, unchanged since before the
// cell table existed: the STORE holds the CANONICAL value and every READER
// applies the node's own phase once (eval.hpp's `cache.store_and_access(node,
// apply_phase(node, rb))` against the readers' `apply_phase`, and the root
// combine's `mult_by_phase`). Storage now lives in the cell registry, so its
// productions have to convert the same way -- evaluate_impl hands back the
// ORIENTED result and the phase is an involution, so a production multiplies
// it back in (ordered_executor.hpp's `canonical`, and eval.hpp's record_leaf).
// Store the oriented value instead and every read double-applies the phase:
// every value canonicalized through an odd permutation comes back with the
// wrong sign. Real TA data is required -- the DryRun backend carries no
// numbers and cannot witness a sign.
TEST_CASE("ordered-canon-phase-once", "[eval][ordered-executor]") {
  using sequant::evaluate;
  using sequant::eval::analyze_legality;
  using sequant::eval::build_ordered_schedule;
  using sequant::eval::compute_dag_boulevard;
  using sequant::eval::evaluate_ordered_schedule;
  using sequant::eval::OrderedSchedule;
  using sequant::eval::RichSchedule;
  using TArrayD = TA::TSpArrayD;
  using node_t = sequant::FullBinaryNode<sequant::EvalExprTA>;

  auto& world = TA::get_default_world();
  rand_tensor_yield<double, TA::SparsePolicy> yield_{world, 4, 6, 12};
  yield_.set_max_tile(4);

  // g is ANTISYMMETRIC and written with its two bra indices out of canonical
  // order, so its own leaf node canonicalizes to g{a_1,a_2;...} and carries
  // canon_phase() == -1; t is written canonically and carries +1.
  sequant::io::serialization::DeserializationOptions const antisymm{
      .def_perm_symm = sequant::Symmetry::Antisymm};
  auto const t1 = sequant::deserialize<sequant::ExprPtr>(
      L"g{a_2,a_1;i_3,i_4} * t{i_3,i_4;i_1,i_2}", antisymm);
  std::vector<node_t> forest{eval_node(t1)};
  std::string const target = "a_1,a_2,i_1,i_2";

  // Non-vacuous: at least one node of the forest really does carry a phase.
  std::size_t n_phased = 0;
  auto count_phases = [&](auto&& self, node_t const& n) -> void {
    if (n->canon_phase() != 1) ++n_phased;
    if (n.leaf()) return;
    self(self, n.left());
    self(self, n.right());
  };
  for (auto const& n : forest) count_phases(count_phases, n);
  // MEASURED on this fixture: the phase sits on the PRODUCT node (binarize
  // gives a contraction the phase of its canonicalized tensor operand), which
  // is this forest's root -- so it is the root production and the root
  // combine's own mult_by_phase that have to agree about the orientation the
  // registry holds. Undo the conversion at the root production and this case
  // fails with a relative difference of exactly 2, an outright sign flip.
  REQUIRE(n_phased > 0);

  auto const ref = evaluate(forest, target, yield_)->get<TArrayD>();

  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = [](sequant::Index const&) {
    return false;
  };
  policy.is_batchable_external_index = [](sequant::Index const&) {
    return false;
  };

  sequant::eval::dryrun::SizeRegime const regime;
  sequant::eval::dryrun::CostModel const cm{regime};
  auto const block_of = [](sequant::Index const&) -> std::size_t { return 4; };
  RichSchedule const rich = compute_dag_boulevard(forest, cm, block_of);
  auto const legality = analyze_legality(rich, forest, policy);
  OrderedSchedule const ordered =
      build_ordered_schedule(rich, legality, policy, {});

  auto cache = sequant::CacheManager<node_t>::empty();
  std::function<std::size_t(sequant::Index const&)> const target_batch =
      [](sequant::Index const&) -> std::size_t { return 4; };
  auto const got = evaluate_ordered_schedule(forest, ordered, rich, target,
                                             yield_, cache, target_batch)
                       ->get<TArrayD>();

  // Same sign, same values: a double-applied phase shows up here as a
  // relative difference of 2 (the sign flip), not as FP noise.
  TArrayD diff;
  diff(target) = got(target) - ref(target);
  double const rel = TA::norm2(diff) / TA::norm2(ref);
  INFO("relative L2 diff (ordered vs forest descent, phased value) = " << rel);
  CHECK(rel < 1e-12);
}

// The root results the ordered executor hands back must never ALIAS the
// storage it still holds. The root combine (forest_combine.hpp) accumulates
// the forest's roots IN PLACE into the first one, and a root cell that is
// persistent is also published to the cache handle's PersistentValueStore --
// so handing out the registry's own buffer leaves root0 + root1 in the store,
// and the NEXT evaluation of the same schedule (which cache-halt serves
// straight from the store) starts from the corrupted value.
//
// Only a DEFAULT-constructed layout exposes it: with a real layout the combine
// permutes each root first, which allocates a fresh buffer. Real TA data is
// required -- the DryRun backend carries no numbers and cannot witness a
// double-counted addend.
TEST_CASE("ordered-root-no-alias", "[eval][ordered]") {
  using sequant::evaluate;
  using sequant::eval::analyze_legality;
  using sequant::eval::build_ordered_schedule;
  using sequant::eval::compute_dag_boulevard;
  using sequant::eval::evaluate_ordered_schedule;
  using sequant::eval::OrderedSchedule;
  using sequant::eval::RichSchedule;
  using TArrayD = TA::TSpArrayD;
  using node_t = sequant::FullBinaryNode<sequant::EvalExprTA>;

  auto& world = TA::get_default_world();
  rand_tensor_yield<double, TA::SparsePolicy> yield_{world, 4, 6, 12};
  yield_.set_max_tile(4);

  // Two INDEPENDENT roots over the same externals {i_1,i_2}. Nothing here is
  // volatile, so each root cell is persistent -- a root has no consumer at
  // all, which is exactly the "constant term" case cache-halt must serve from
  // the store instead of recomputing.
  auto const t1 =
      sequant::deserialize<sequant::ExprPtr>(L"g{a_1;i_1} * h{i_2;a_1}");
  auto const t2 =
      sequant::deserialize<sequant::ExprPtr>(L"p{a_1;i_1} * q{i_2;a_1}");
  std::vector<node_t> forest{eval_node(t1), eval_node(t2)};
  REQUIRE(forest.front()->annot() == forest.back()->annot());
  std::string const annot = forest.front()->annot();
  // The stored value is the CANONICAL orientation; keeping both roots at
  // phase +1 lets the store's content be compared to the evaluated root
  // directly.
  REQUIRE(forest.front()->canon_phase() == 1);
  // DEFAULT layout: combine_forest_roots does not permute, so root 0's own
  // buffer IS the accumulator.
  std::string const layout{};

  // Ground truth by forest descent: the whole sum, and root 0 alone (the leaf
  // yield caches by label, so every evaluation below sees the same numbers).
  auto const ref_sum =
      TA::clone(evaluate(forest, layout, yield_)->get<TArrayD>());
  std::vector<node_t> const root0_only{forest.front()};
  auto const ref_root0 =
      TA::clone(evaluate(root0_only, layout, yield_)->get<TArrayD>());
  REQUIRE(TA::norm2(ref_root0) > 0.0);

  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = [](sequant::Index const&) {
    return false;
  };
  policy.is_batchable_external_index = [](sequant::Index const&) {
    return false;
  };

  sequant::eval::dryrun::SizeRegime const regime;
  sequant::eval::dryrun::CostModel const cm{regime};
  auto const block_of = [](sequant::Index const&) -> std::size_t { return 4; };
  RichSchedule const rich = compute_dag_boulevard(forest, cm, block_of);
  auto const legality = analyze_legality(rich, forest, policy);
  OrderedSchedule const ordered =
      build_ordered_schedule(rich, legality, policy, {});

  // ONE cache handle across both evaluations -- the persistent value store
  // lives on it, and is what carries a value from one evaluation to the next.
  auto cache = sequant::CacheManager<node_t>::empty();
  std::function<std::size_t(sequant::Index const&)> const target_batch =
      [](sequant::Index const&) -> std::size_t { return 4; };

  auto const first =
      TA::clone(evaluate_ordered_schedule(forest, ordered, rich, layout, yield_,
                                          cache, target_batch)
                    ->get<TArrayD>());
  {
    TArrayD diff;
    diff(annot) = first(annot) - ref_sum(annot);
    double const rel = TA::norm2(diff) / TA::norm2(ref_sum);
    INFO("relative L2 diff (ordered, first evaluation vs forest descent) = "
         << rel);
    CHECK(rel < 1e-12);
  }

  // The store still holds root 0 ALONE. With an aliased root result the
  // combine's add_inplace would have made this root0 + root1.
  auto const& store = cache.persistent_values();
  REQUIRE(store.holds(forest.front()->hash_value()));
  {
    auto const stored = store.get(forest.front()->hash_value());
    REQUIRE(stored);
    TArrayD diff;
    diff(annot) = stored->get<TArrayD>()(annot) - ref_root0(annot);
    double const rel = TA::norm2(diff) / TA::norm2(ref_root0);
    INFO(
        "relative L2 diff (persistent store's root 0 after the combine vs "
        "root 0 alone) = "
        << rel);
    CHECK(rel < 1e-12);
  }

  // The second evaluation is served from the store (both roots are persistent
  // and held, so cache-halt skips their production) and must reproduce the
  // first exactly -- with an aliased root 0 it would come out as
  // root0 + root1 + root1.
  auto const second =
      TA::clone(evaluate_ordered_schedule(forest, ordered, rich, layout, yield_,
                                          cache, target_batch)
                    ->get<TArrayD>());
  {
    TArrayD diff;
    diff(annot) = second(annot) - first(annot);
    double const rel = TA::norm2(diff) / TA::norm2(first);
    INFO("relative L2 diff (second evaluation vs first, one cache handle) = "
         << rel);
    CHECK(rel < 1e-12);
  }
}

namespace {

/// A forest in which a value is read assembled over its inner loop only by a
/// reader of a later pass. W{i_1,a_2} = p{i_1;a_3} q{a_3;a_2} is a term of two
/// scalars:
///   Y  = L z, L{i_1,a_2,i_5,a_5} = W s{i_5;a_5}, with a contracted loop over
///        i_1 opened at Y and an external loop over a_2 opened at L: W is
///        read by L inside both loops, and L, carried out of the loop over
///        a_2, is read complete by Y;
///   R' = R v, R{i_1,i_9} = W Y', Y'{a_2,i_9} = C w, C{i_4,a_2} = g h, with
///        a contracted loop over i_1 opened at R', an external loop over a_2
///        opened at W and one over i_4 opened at C: R reads W assembled over
///        the loop over a_2, inside the loop over i_1, and Y' reads C
///        complete.
/// The two loops over i_1 are one, and so are the two over a_2. Y and R land
/// in a later pass than L, which holds W in the first; W is built again in
/// the later pass and assembled there for R, and nothing in the first pass
/// reads W assembled.
struct LaterPassReaderForest {
  std::vector<sequant::FullBinaryNode<sequant::EvalExprTA>> forest;
  /// the node id of W
  std::size_t w_hash = 0;
};

/// the forest of LaterPassReaderForest; \p batched stamps its loops
LaterPassReaderForest later_pass_reader_forest(bool batched) {
  using node_t = sequant::FullBinaryNode<sequant::EvalExprTA>;
  using sequant::BatchModeType;
  using Mask =
      sequant::container::svector<std::pair<sequant::Index, BatchModeType>>;
  auto const ibr = sequant::get_default_context().index_basis_registry();
  auto const occ = ibr->retrieve_space(L"i");
  auto const virt = ibr->retrieve_space(L"a");
  LaterPassReaderForest out;
  for (auto const* t :
       {L"((p{i_1;a_3} * q{a_3;a_2}) * s{i_5;a_5}) * z{i_1,i_5;a_2,a_5}",
        L"((p{i_1;a_3} * q{a_3;a_2}) * ((g{i_4;i_6} * h{i_6;a_2}) * "
        L"w{i_4;i_9})) * v{i_1;i_9}"})
    out.forest.push_back(eval_node(sequant::deserialize<sequant::ExprPtr>(t)));

  // the label of a leaf
  auto const label = [](node_t const& n) -> std::wstring {
    if (!n.leaf() || !n->is_tensor()) return {};
    return std::wstring(n->expr()->as<sequant::Tensor>().label());
  };
  // the product of the leaves labeled l and r
  auto const leaves_are = [&](node_t const& n, std::wstring const& l,
                              std::wstring const& r) {
    if (n.leaf()) return false;
    auto const a = label(n.left()), b = label(n.right());
    return (a == l && b == r) || (a == r && b == l);
  };
  // the mode of n's result in the space sp
  auto const mode_in = [](node_t const& n, sequant::IndexSpace const& sp) {
    for (auto const& ix : n->canon_indices())
      if (ix.space() == sp) return ix;
    throw sequant::Exception("later_pass_reader_forest: no such mode");
  };
  auto const find = [](node_t const& root, auto const& pred) {
    node_t const* hit = nullptr;
    root.visit([&](node_t const& n) {
      if (pred(n)) hit = &n;
    });
    if (!hit) throw sequant::Exception("later_pass_reader_forest: no node");
    return const_cast<node_t*>(hit);
  };
  auto const is_w = [&](node_t const& n) { return leaves_are(n, L"p", L"q"); };
  out.w_hash = (*find(out.forest[0], is_w))->hash_value();
  if (!batched) return out;

  auto const stamp = [](node_t* n, Mask const& mask, Mask const& opened) {
    (*n)->set_node_slice_mask(mask);
    if (!opened.empty()) (*n)->set_batch_loops_opened_here(opened);
  };
  {  // Y
    node_t* w = find(out.forest[0], is_w);
    auto const i = mode_in(*w, occ), a = mode_in(*w, virt);
    node_t* l = find(out.forest[0], [&](node_t const& n) {
      return !n.leaf() && (label(n.left()) == L"s" || label(n.right()) == L"s");
    });
    stamp(w, {{i, BatchModeType::External}, {a, BatchModeType::External}}, {});
    stamp(l, {{i, BatchModeType::External}, {a, BatchModeType::External}},
          {{a, BatchModeType::External}});
    stamp(&out.forest[0], {{i, BatchModeType::Contracted}},
          {{i, BatchModeType::Contracted}});
  }
  {  // R'
    node_t* w = find(out.forest[1], is_w);
    auto const i = mode_in(*w, occ), a = mode_in(*w, virt);
    node_t* c = find(out.forest[1], [&](node_t const& n) {
      return leaves_are(n, L"g", L"h");
    });
    auto const k = mode_in(*c, occ);
    node_t* r = find(out.forest[1], [&](node_t const& n) {
      return !n.leaf() && (is_w(n.left()) || is_w(n.right()));
    });
    stamp(w, {{i, BatchModeType::External}, {a, BatchModeType::External}},
          {{a, BatchModeType::External}});
    stamp(c, {{k, BatchModeType::External}}, {{k, BatchModeType::External}});
    stamp(r, {{i, BatchModeType::External}}, {});
    stamp(&out.forest[1], {{i, BatchModeType::Contracted}},
          {{i, BatchModeType::Contracted}});
  }
  return out;
}

/// the policy of the loops of LaterPassReaderForest: the occupied and the
/// virtual spaces are batched
sequant::BatchPolicy later_pass_reader_policy() {
  auto const ibr = sequant::get_default_context().index_basis_registry();
  auto const occ = ibr->retrieve_space(L"i");
  auto const virt = ibr->retrieve_space(L"a");
  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = [occ, virt](sequant::Index const& ix) {
    return ix.space() == occ || ix.space() == virt;
  };
  policy.is_batchable_external_index = policy.is_batchable_contracted_index;
  return policy;
}

}  // namespace

// The plan of LaterPassReaderForest has the shape it is built for: W, one
// value, is built in two passes of the nest of the loops over i_1 and a_2,
// and the later pass assembles it over the loop over a_2. Whether the first
// pass does too is what ordered-assembled-reader-later-pass checks, through
// the cell table the run validates.
TEST_CASE("ordered-assembled-reader-later-pass-plan",
          "[eval][ordered-executor]") {
  using sequant::eval::analyze_legality;
  using sequant::eval::build_ordered_schedule;
  using sequant::eval::compute_dag_boulevard;
  using sequant::eval::OutputKind;
  using sequant::eval::ScopeBlock;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto const fx = later_pass_reader_forest(true);
  auto const policy = later_pass_reader_policy();
  sequant::eval::dryrun::SizeRegime const regime;
  sequant::eval::dryrun::CostModel const cm{regime};
  auto const block_of = [](sequant::Index const&) -> std::size_t { return 4; };
  auto const rich = compute_dag_boulevard(fx.forest, cm, block_of);
  auto const legality = analyze_legality(rich, fx.forest, policy);
  auto const ordered = build_ordered_schedule(rich, legality, policy, {});
  REQUIRE(sequant::eval::well_formed(ordered));
  std::vector<std::size_t> w_ids;
  for (auto const& c : rich.cells)
    if (c.hash == fx.w_hash) w_ids.push_back(c.value_id);
  REQUIRE(w_ids.size() == 1);
  std::size_t const w = w_ids.front();
  // per pass block: whether it builds W, and whether it assembles it
  std::map<int, std::pair<bool, bool>> w_in;
  std::function<void(ScopeBlock const&, int)> visit = [&](ScopeBlock const& b,
                                                          int pass) {
    for (auto const& st : b.steps) {
      if (auto const* bs = std::get_if<sequant::eval::BuildStep>(&st.value)) {
        if (bs->value_id == w) w_in[pass].first = true;
      } else {
        visit(std::get<ScopeBlock>(st.value), pass);
      }
    }
    for (auto const& [vid, kind] : b.outputs)
      if (vid == w && kind == OutputKind::AccumulateScatter)
        w_in[pass].second = true;
  };
  for (auto const& st : ordered.root.steps)
    if (auto const* b = std::get_if<ScopeBlock>(&st.value))
      visit(*b, b->latitude_ordinal);
  REQUIRE(w_in.size() == 2);
  REQUIRE(w_in.count(0) == 1);
  REQUIRE(w_in.count(1) == 1);
  CHECK(w_in.at(0).first);
  CHECK(w_in.at(1).first);
  CHECK(w_in.at(1).second);
}

// The batched runs of LaterPassReaderForest: the cell table validates (no
// form of W is assembled where nothing reads it), and the sum of the two
// scalars equals the unbatched one, with the occupied and virtual loops
// slicing contiguous blocks and doublet blocks.
TEST_CASE("ordered-assembled-reader-later-pass", "[eval][ordered-executor]") {
  using sequant::evaluate;
  using sequant::eval::analyze_legality;
  using sequant::eval::build_ordered_schedule;
  using sequant::eval::compute_dag_boulevard;
  using sequant::eval::evaluate_ordered_schedule;
  using node_t = sequant::FullBinaryNode<sequant::EvalExprTA>;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto& world = TA::get_default_world();
  // occupied and virtual extent 8 in tiles of 2: two batches of 4 per loop,
  // or of two doublets
  rand_tensor_yield<double, TA::SparsePolicy> yield_{world, 8, 8, 12};
  yield_.set_max_tile(2);
  auto const unbatched = later_pass_reader_forest(false);
  double const ref =
      evaluate(unbatched.forest, std::string{}, yield_)->get<double>();
  REQUIRE(std::abs(ref) > 1e-6);

  auto const fx = later_pass_reader_forest(true);
  auto const policy = later_pass_reader_policy();
  sequant::eval::dryrun::SizeRegime const regime;
  sequant::eval::dryrun::CostModel const cm{regime};
  std::function<std::size_t(sequant::Index const&)> const target_batch =
      [](sequant::Index const&) -> std::size_t { return 4; };
  auto const rich = compute_dag_boulevard(fx.forest, cm, target_batch);
  auto const legality = analyze_legality(rich, fx.forest, policy);
  auto const ordered = build_ordered_schedule(rich, legality, policy, {});
  REQUIRE(sequant::eval::well_formed(ordered));
  auto const ibr = sequant::get_default_context().index_basis_registry();
  auto const run = [&](std::set<std::wstring> const& doublets) {
    auto cache = sequant::CacheManager<node_t>::empty();
    auto aops = yield_.array_ops(doublets);
    cache.set_array_ops(&aops);
    return evaluate_ordered_schedule(fx.forest, ordered, rich, std::string{},
                                     yield_, cache, target_batch)
        ->get<double>();
  };
  SECTION("contiguous blocks") {
    double const got = run({});
    INFO("batched " << got << " unbatched " << ref);
    CHECK(std::abs(got - ref) < 1e-10 * std::abs(ref));
  }
  SECTION("doublet blocks") {
    double const got =
        run({std::wstring(ibr->retrieve_space(L"i").base_key()),
             std::wstring(ibr->retrieve_space(L"a").base_key())});
    INFO("batched " << got << " unbatched " << ref);
    CHECK(std::abs(got - ref) < 1e-10 * std::abs(ref));
  }
}

// HoldPolicy::amplitude_dependent, executed: W = sum_x g y, y = h t, is held
// by the root R = sum_i W v outside the root's loop over i_1, although it
// depends on the amplitude t. It is built in a loop over x_1 of its own, once
// per batch of x_1 and evaluation, read in slices by the loop over i_1, and
// built again in the next evaluation, whose t is another.
TEST_CASE("ordered-held-amplitude-dependent-value",
          "[eval][ordered-executor][hold]") {
  using namespace sequant;
  using sequant::eval::analyze_legality;
  using sequant::eval::build_ordered_schedule;
  using sequant::eval::compute_dag_boulevard;
  using sequant::eval::evaluate_ordered_schedule;
  using TArrayD = TA::TSpArrayD;
  using node_t = FullBinaryNode<EvalExprTA>;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto& world = TA::get_default_world();
  // i_1: 8 in tiles of 4, two batches; x_1: 12, three batches
  rand_tensor_yield<double, TA::SparsePolicy> yield_{world, 8, 4, 12};
  yield_.set_max_tile(4);
  auto const ibr = get_default_context().index_basis_registry();
  auto const occ = ibr->retrieve_space(L"i");
  auto const aux = ibr->retrieve_space(L"x");
  auto const virt = ibr->retrieve_space(L"a");
  auto const batched = [occ, aux](Index const& ix) {
    return ix.space() == occ || ix.space() == aux;
  };
  auto const is_t = [](Tensor const& t) { return t.label() == L"t"; };
  std::function<bool(node_t const&)> const is_vol = [is_t](node_t const& n) {
    return n.leaf() && n->is_tensor() && is_t(n->as_tensor());
  };

  auto const expr = deserialize<ExprPtr>(
      L"g{i_1;a_8,a_9;x_1} * h{a_1;a_2;x_1} * t{a_2,a_4;a_1} * "
      L"v{a_8,a_9;i_1,a_4,m_1}");
  // the extents the optimizer sees: v is too large to be read whole over i_1,
  // h over x_1
  auto axes_map = std::make_shared<std::unordered_map<
      Expr const*, container::vector<NodeBatchAnnotation>>>();
  OptimizeOptions opts;
  opts.objective_function = ObjectiveFunction::DenseTimeSpaceBatched;
  opts.reorder = ReorderSum::NoReorder;
  opts.idx_to_extent = [=](Index const& ix) -> std::size_t {
    if (!ix.nonnull()) return 1;
    return ix.space() == occ    ? 10
           : ix.space() == aux  ? 1000
           : ix.space() == virt ? 3
                                : 243;
  };
  opts.inner_pow = [](Index const&, std::size_t) -> double { return 1.0; };
  opts.batch_policy.is_batchable_contracted_index = batched;
  opts.batch_policy.batch_target_size = [](Index const&) -> std::size_t {
    return 1;
  };
  // 8000 elements
  opts.batch_policy.peak_threshold =
      8000.0 * sizeof(double) *
      opt::detail::field_cost_factors(
          opt::detail::tensors_field(expr->as<Product>().factors()))
          .elem_mult;
  opts.batch_policy.is_volatile_leaf = is_t;
  opts.batch_policy.hold.amplitude_dependent = true;
  opts.volatile_weight = 1.25;
  opts.term_batch_axes = axes_map;
  auto const optimized = optimize(expr, opts);
  auto const it = axes_map->find(optimized.get());
  REQUIRE(it != axes_map->end());
  auto const tree = [&](bool stamped) {
    BinarizationOptions bopts;
    if (stamped) bopts.node_batch_axes = it->second;
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    return std::vector<node_t>{binarize<EvalExprTA>(optimized, {}, bopts)};
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  };
  auto const forest = tree(true), unbatched = tree(false);

  // W is the root's internal child, held and opening the loop over x_1; the
  // root opens the one over i_1
  auto const& root = forest.front();
  auto const& w = root.left().leaf() ? root.right() : root.left();
  REQUIRE_FALSE(w.leaf());
  REQUIRE(subtree_any(w, is_vol));
  REQUIRE(root->batch_loops_opened_here().size() == 1);
  REQUIRE(root->batch_loops_opened_here().front().first.space() == occ);
  REQUIRE(w->root_scope());
  REQUIRE(w->batch_loops_opened_here().size() == 1);
  REQUIRE(w->batch_loops_opened_here().front().first.space() == aux);
  auto const& y = w.left().leaf() ? w.right() : w.left();
  REQUIRE_FALSE(y.leaf());

  std::function<std::size_t(Index const&)> const target_batch =
      [](Index const&) -> std::size_t { return 4; };
  sequant::eval::dryrun::SizeRegime const regime;
  sequant::eval::dryrun::CostModel const cm{regime};
  auto const rich = compute_dag_boulevard(forest, cm, target_batch);
  auto const legality = analyze_legality(rich, forest, opts.batch_policy);
  auto const ordered =
      build_ordered_schedule(rich, legality, opts.batch_policy, {});
  REQUIRE(sequant::eval::well_formed(ordered));
  auto const value_id = [&](node_t const& n) {
    std::vector<std::size_t> ids;
    for (auto const& c : rich.cells)
      if (c.hash == n->hash_value()) ids.push_back(c.value_id);
    REQUIRE(ids.size() == 1);
    return std::to_string(ids.front());
  };

  auto cache = sequant::cache_manager(forest, is_vol, std::size_t{1});
  auto aops = yield_.array_ops();
  cache.set_array_ops(&aops);
  std::string const layout = root->annot();
  auto const distance = [&layout](TArrayD const& a, TArrayD const& b) {
    TArrayD d;
    d(layout) = a(layout) - b(layout);
    return TA::norm2(d) / TA::norm2(b);
  };
  std::vector<TArrayD> refs;
  for (int evaluation = 0; evaluation != 2; ++evaluation) {
    INFO("evaluation " << evaluation);
    if (evaluation != 0) {
      cache.reset();
      // the next amplitudes
      root.visit([&](node_t const& n) {
        if (is_vol(n)) yield_.reset_label(tensor_to_key(n->as_tensor()));
      });
    }
    refs.push_back(
        TA::clone(evaluate(unbatched, layout, yield_)->get<TArrayD>()));
    sequant::eval::schedule::RunRecord run;
    auto const got =
        evaluate_ordered_schedule(forest, ordered, rich, layout, yield_, cache,
                                  target_batch, {}, is_vol, &run)
            ->get<TArrayD>();
    CHECK(distance(got, refs.back()) < 1e-12);
    // y and W once per batch of x_1, not again in every batch of i_1; the
    // root once per batch of i_1
    CHECK(run.builds.at(value_id(y)) == 3);
    CHECK(run.builds.at(value_id(w)) == 3);
    CHECK(run.builds.at(value_id(root)) == 2);
    // W is not kept for the next evaluation, nor is anything made of t
    auto const& kept = cache.persistent_values();
    CHECK_FALSE(kept.holds(w->hash_value()));
    CHECK_FALSE(kept.holds(y->hash_value()));
    CHECK_FALSE(kept.holds(root->hash_value()));
  }
  // the two evaluations had different amplitudes
  CHECK(distance(refs[1], refs[0]) > 1e-3);
}

// HoldPolicy::nested_products, executed: the term R = sum N t q reads the
// nested product N = c g d, which does not depend on the amplitudes t and q,
// inside a loop over x_1, a mode N carries and the term contracts. N is built
// outside that loop, whole, once for all evaluations, and read in slices. With
// a budget its own optimization cannot meet at once N opens a loop over x_1 of
// its own, an external one there, and is assembled by scatter; with the disk
// spill on it lives on disk.
TEST_CASE("ordered-nested-product-at-root-scope",
          "[eval][ordered-executor][hold][disk]") {
  using namespace sequant;
  using sequant::eval::analyze_legality;
  using sequant::eval::build_ordered_schedule;
  using sequant::eval::compute_dag_boulevard;
  using sequant::eval::evaluate_ordered_schedule;
  using TArrayD = TA::TSpArrayD;
  using node_t = FullBinaryNode<EvalExprTA>;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto& world = TA::get_default_world();
  // x_1: 12 in tiles of 4, three batches
  rand_tensor_yield<double, TA::SparsePolicy> yield_{world, 8, 4, 12};
  yield_.set_max_tile(4);
  auto const ibr = get_default_context().index_basis_registry();
  auto const aux = ibr->retrieve_space(L"x");
  auto const is_aux = [aux](Index const& ix) { return ix.space() == aux; };
  auto const is_t = [](Tensor const& t) {
    return t.label() == L"t" || t.label() == L"q";
  };
  std::function<bool(node_t const&)> const is_vol = [is_t](node_t const& n) {
    return n.leaf() && n->is_tensor() && is_t(n->as_tensor());
  };

  bool const own_loop = GENERATE(false, true);
  bool const disk = GENERATE(false, true);
  CAPTURE(own_loop, disk);

  auto const nested =
      deserialize<ExprPtr>(L"c{i_1;a_1} * g{a_1;a_2;x_1} * d{a_2;i_2}");
  auto const expr = ex<Product>(
      Product{1,
              ExprPtrList{nested, deserialize<ExprPtr>(L"t{i_2;i_3}"),
                          deserialize<ExprPtr>(L"q{i_4,a_3;i_1,a_4;x_1}")},
              Product::Flatten::No});
  auto axes_map = std::make_shared<std::unordered_map<
      Expr const*, container::vector<NodeBatchAnnotation>>>();
  OptimizeOptions opts;
  opts.objective_function = ObjectiveFunction::DenseTimeSpaceBatched;
  opts.reorder = ReorderSum::NoReorder;
  opts.idx_to_extent = [=](Index const& ix) -> std::size_t {
    if (!ix.nonnull()) return 1;
    return ix.space() == aux ? 1000 : 4;
  };
  opts.inner_pow = [](Index const&, std::size_t) -> double { return 1.0; };
  opts.batch_policy.is_batchable_contracted_index = is_aux;
  opts.batch_policy.is_batchable_external_index = is_aux;
  opts.batch_policy.batch_spectator_indices = true;
  opts.batch_policy.batch_target_size = [](Index const&) -> std::size_t {
    return 1;
  };
  // q has 256000 elements, N, g and their intermediate 16000 each
  opts.batch_policy.peak_threshold =
      (own_loop ? 20000.0 : 100000.0) * sizeof(double) *
      opt::detail::field_cost_factors(
          opt::detail::tensors_field(nested->as<Product>().factors()))
          .elem_mult;
  opts.batch_policy.infeasible_is_error = false;
  opts.batch_policy.is_volatile_leaf = is_t;
  opts.batch_policy.hold.nested_products = true;
  opts.volatile_weight = 10.0;
  opts.term_batch_axes = axes_map;
  auto const optimized = optimize(expr, opts);
  auto const it = axes_map->find(optimized.get());
  REQUIRE(it != axes_map->end());
  auto const tree = [&](bool stamped) {
    BinarizationOptions bopts;
    if (stamped) bopts.node_batch_axes = it->second;
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    return std::vector<node_t>{binarize<EvalExprTA>(optimized, {}, bopts)};
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  };
  auto const forest = tree(true), unbatched = tree(false);
  auto const& root = forest.front();

  // N is the one node produced at the root scope; the term contracts x_1 in a
  // loop of its own
  node_t const* n_node = nullptr;
  std::size_t n_contracted_loops = 0;
  root.visit_internal([&](node_t const& n) {
    if (n->root_scope()) {
      REQUIRE(n_node == nullptr);
      n_node = &n;
    }
    for (auto const& [ix, kind] : n->batch_loops_opened_here())
      if (kind == BatchModeType::Contracted) ++n_contracted_loops;
  });
  REQUIRE(n_node != nullptr);
  REQUIRE(n_contracted_loops == 1);
  auto const& N = *n_node;
  REQUIRE_FALSE(subtree_any(N, is_vol));
  REQUIRE(N->batch_loops_opened_here().size() == (own_loop ? 1 : 0));
  if (own_loop)
    REQUIRE(N->batch_loops_opened_here().front().second ==
            BatchModeType::External);

  std::function<std::size_t(Index const&)> const target_batch =
      [](Index const&) -> std::size_t { return 4; };
  sequant::eval::dryrun::SizeRegime const regime;
  sequant::eval::dryrun::CostModel const cm{regime};
  auto const rich = compute_dag_boulevard(forest, cm, target_batch);
  auto const legality = analyze_legality(rich, forest, opts.batch_policy);
  auto const ordered =
      build_ordered_schedule(rich, legality, opts.batch_policy, {});
  REQUIRE(sequant::eval::well_formed(ordered));
  std::vector<std::string> n_ids;  // the values N's node is
  for (auto const& c : rich.cells)
    if (c.hash == N->hash_value()) n_ids.push_back(std::to_string(c.value_id));
  REQUIRE(n_ids.size() == 1);

  auto cache = sequant::cache_manager(forest, is_vol, std::size_t{1});
  auto aops = yield_.array_ops();
  cache.set_array_ops(&aops);
  sequant::eval::DiskSpill spill;
  spill.min_bytes = 8 * 8 * 12 * sizeof(double);  // N is just large enough
  if (disk) cache.set_disk_spill(&spill);

  std::string const layout = root->annot();
  std::size_t n_builds = 0;
  std::vector<TArrayD> refs;
  for (int evaluation = 0; evaluation != 2; ++evaluation) {
    INFO("evaluation " << evaluation);
    if (evaluation != 0) {
      cache.reset();
      // the next amplitudes
      root.visit([&](node_t const& n) {
        if (is_vol(n)) yield_.reset_label(tensor_to_key(n->as_tensor()));
      });
    }
    refs.push_back(
        TA::clone(evaluate(unbatched, layout, yield_)->get<TArrayD>()));
    sequant::eval::schedule::RunRecord run;
    auto const got =
        evaluate_ordered_schedule(forest, ordered, rich, layout, yield_, cache,
                                  target_batch, {}, is_vol, &run)
            ->get<TArrayD>();
    TArrayD d;
    d(layout) = got(layout) - refs.back()(layout);
    CHECK(TA::norm2(d) < 1e-12 * TA::norm2(refs.back()));
    if (auto const b = run.builds.find(n_ids.front()); b != run.builds.end())
      n_builds += b->second;
    // N is kept for the next evaluation, whole
    auto const& kept = cache.persistent_values();
    CHECK(kept.holds(N->hash_value()));
  }
  // once per batch of its own loop, in the first evaluation only
  CHECK(n_builds == (own_loop ? 3 : 1));
  {
    TArrayD d;
    d(layout) = refs[1](layout) - refs[0](layout);
    CHECK(TA::norm2(d) > 1e-3 * TA::norm2(refs[0]));
  }
  if (disk) {
    // N is written once and read in slices by each evaluation's loop
    CHECK(spill.n_writes > 0);
    CHECK(spill.n_reads >= 6);
    CHECK(spill.measured_bytes.contains(N->hash_value()));
  }
}

// ===========================================================================
// The half relation of a value whose time-reversal image IS its own network
// (EvalExpr::self_image_identical): V = s F(V), F the time reversal of its
// mode signature, s its time_reversal_sign. Along a union mode m of V, the
// doublet block [up | down] of V has down = s σ F'(up), F' the time reversal
// with m not exchanged and σ = -1 if F exchanges m with a sign; for a union
// index m V's production contracts, the partial sum over the down block of
// m is s F(the partial sum over the up block). Checked as the executor
// would use it: the halves are those of the doublet slice
// (Result::slice_mode_doublet) and the image is the node's transform through
// the backend's time reversal (BackendArrayOps::time_reverse, these tests'
// image rule). Classes: a network without a flavoured index, one whose
// flavoured indices are Kramers-blind (held by the image), a self-image Sum,
// with a second union mode exchanged whole or sliced by a doublet block of
// its own; and, for contrast, a network whose image is only a renaming of
// it, for which the relation does not hold.
// ===========================================================================
TEST_CASE("trs_half_relation_of_identical_self_images",
          "[eval][ta][doublet][time-reversal]") {
  using namespace trs;
  using sequant::BinarizationOptions;
  using sequant::CanonTransform;
  using sequant::DoubletBlock;
  using sequant::HalfExchange;
  using sequant::Index;
  using sequant::ResultPtr;
  using sequant::container::svector;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto scope = sequant::set_scoped_default_context(context(true));
  BinarizationOptions on{.kramers_fold_intermediates = true};
  BinarizationOptions blind_on = on;
  blind_on.kramers_blindness = c_blindness();
  Leaves leaves;
  leaves.blind = [](std::wstring_view label, std::size_t slot) {
    return label == L"C" && slot < 2;
  };
  auto const aops = array_ops();

  /// the position of @p label among the modes of @p n
  auto const pos_of = [](Node const& n, std::wstring_view label) {
    auto const& ix = n->canon_indices();
    for (std::size_t k = 0; k != ix.size(); ++k)
      if (ix[k].label() == label) return k;
    FAIL("no mode " << sequant::toUtf8(label));
    return std::size_t{0};
  };
  /// the image of @p part, a value of @p n or a partial sum of it, with the
  /// mode at @p m (if any) not exchanged and its sign folded in, times
  /// @p extra
  auto const image =
      [&](Node const& n, ResultPtr const& part, std::optional<std::size_t> m,
          svector<std::size_t> const& sliced,
          svector<DoubletBlock> const& doublets, std::int8_t extra = 1) {
        auto const& sig = *n->mode_signature();
        CanonTransform tr{
            .phase = static_cast<std::int8_t>(n->time_reversal_sign() * extra),
            .time_reversed = sig};
        if (m) {
          (*tr.time_reversed)[*m] = HalfExchange::None;
          if (sig[*m] == HalfExchange::Signed)
            tr.phase = static_cast<std::int8_t>(-tr.phase);
        }
        return sequant::detail::transform_result(
            n, part, tr, &aops, {sliced.data(), sliced.size()},
            {doublets.data(), doublets.size()});
      };
  /// |a - b| (re-based), and |b|
  auto const diff = [](ResultPtr const& a, ResultPtr const& b) {
    auto const& x = a->get<ArrayZ>();
    auto const& y = b->get<ArrayZ>();
    return std::pair{rebased_diff(x, y), TA::norm2(y)};
  };
  /// the up blocks of a union space of @p shift doublets, one tile each
  auto const blocks = [](std::size_t shift) {
    return shift == 4
               ? svector<std::pair<std::size_t, std::size_t>>{{0, 2}, {2, 4}}
               : svector<std::pair<std::size_t, std::size_t>>{{0, 1}, {1, 2}};
  };
  /// checks the relation along the carried union mode @p label of @p n,
  /// the union mode @p other (if any) sliced by a doublet block of its own
  auto const check_carried = [&](Node const& n, std::wstring_view label,
                                 std::size_t shift,
                                 std::optional<std::wstring_view> other = {},
                                 std::size_t other_shift = 0) {
    INFO("along " << sequant::toUtf8(label));
    auto const v = own_value(n, leaves);
    auto const p = pos_of(n, label);
    REQUIRE((*n->mode_signature())[p] != HalfExchange::None);
    for (auto const& [lo, hi] : blocks(shift)) {
      ResultPtr base = v;
      svector<std::size_t> sliced{p};
      svector<DoubletBlock> doublets;
      if (other) {
        auto const q = pos_of(n, *other);
        auto const [olo, ohi] = blocks(other_shift).back();
        base = base->slice_mode_doublet(q, olo, ohi, other_shift);
        sliced.push_back(q);
        doublets.push_back(
            {.mode = q, .lo = olo, .hi = ohi, .shift = other_shift});
      }
      auto const joined = base->slice_mode_doublet(p, lo, hi, shift);
      auto const up = joined->slice_mode(p, lo, hi);
      auto const down = joined->slice_mode(p, hi, hi + (hi - lo));
      auto const [d, norm] = diff(image(n, up, p, sliced, doublets), down);
      INFO("block [" << lo << ", " << hi << "): |down - s σ F'(up)| = " << d
                     << ", |down| = " << norm);
      CHECK(norm > 0.1);
      CHECK(d < 1e-12 * norm);
      // the opposite sign does not hold
      auto const [bad, n2] = diff(image(n, up, p, sliced, doublets, -1), down);
      CHECK(bad > 0.5 * n2);
    }
  };
  /// checks the relation of the partial sums of @p n over the doublet
  /// blocks of its contracted union index @p label
  auto const check_contracted = [&](Node const& n, std::wstring_view label,
                                    std::size_t shift) {
    INFO("over " << sequant::toUtf8(label));
    REQUIRE(n->op_type() == sequant::EvalOp::Product);
    auto const l = own_value(n.left(), leaves);
    auto const r = own_value(n.right(), leaves);
    auto const ql = pos_of(n.left(), label), qr = pos_of(n.right(), label);
    std::array<std::any, 3> const ann{n.left()->annot(), n.right()->annot(),
                                      n->annot()};
    for (auto const& [lo, hi] : blocks(shift)) {
      auto const lj = l->slice_mode_doublet(ql, lo, hi, shift);
      auto const rj = r->slice_mode_doublet(qr, lo, hi, shift);
      auto const n_ = hi - lo;
      auto const up =
          lj->slice_mode(ql, lo, hi)
              ->prod(*rj->slice_mode(qr, lo, hi), ann, sequant::DeNest::False);
      auto const down = lj->slice_mode(ql, hi, hi + n_)
                            ->prod(*rj->slice_mode(qr, hi, hi + n_), ann,
                                   sequant::DeNest::False);
      auto const [d, norm] = diff(image(n, up, std::nullopt, {}, {}), down);
      INFO("block [" << lo << ", " << hi << "): |P(down) - s F(P(up))| = " << d
                     << ", |P(down)| = " << norm);
      CHECK(norm > 0.1);
      CHECK(d < 1e-12 * norm);
    }
  };

  SECTION("a network without a flavoured index") {
    auto const U = tree(P({L"g{i_1;i_3;Κ_1}", L"g{i_3;i_2;Κ_1}"}),
                        indices({L"i_1", L"i_2"}), on);
    REQUIRE(U->self_image_identical());
    check_carried(U, L"i_1", 4);
    check_carried(U, L"i_2", 4);
    // a second union mode sliced by a doublet block of its own
    check_carried(U, L"i_1", 4, L"i_2", 4);
    check_carried(U, L"i_2", 4, L"i_1", 4);
    check_contracted(U, L"i_3", 4);
  }

  SECTION("a network whose flavoured indices are Kramers-blind") {
    auto const W = tree(P({L"g{a_1;a_2}", L"C{i↑_1,i↓_2,a_1;a_3}"}),
                        indices({L"i↑_1", L"i↓_2", L"a_2", L"a_3"}), blind_on);
    INFO("W: " << sequant::toUtf8(W->label()));
    REQUIRE(W->self_image_identical());
    // it has flavoured modes, which the time reversal reads in place
    REQUIRE((*W->mode_signature())[pos_of(W, L"i↑_1")] == HalfExchange::None);
    check_carried(W, L"a_3", 2);
    check_carried(W, L"a_2", 2);
    check_carried(W, L"a_3", 2, L"a_2", 2);
    check_contracted(W, L"a_1", 2);
  }

  SECTION("a Sum") {
    auto const X =
        tree(sequant::ex<sequant::Sum>(sequant::ExprPtrList{
                 P({L"g{i_1;i_3;Κ_1}", L"g{i_3;i_2;Κ_1}"}), T(L"h{i_1;i_2}")}),
             indices({L"i_1", L"i_2"}), on);
    REQUIRE(X->op_type() == sequant::EvalOp::Sum);
    REQUIRE(X->self_image_identical());
    check_carried(X, L"i_1", 4);
    check_carried(X, L"i_1", 4, L"i_2", 4);
  }

  SECTION("a renaming of itself is no half relation") {
    // S1's image is S1 with i_1 and i_2 exchanged: along i_1 its down half
    // is not the image of its up half
    auto const S1 = tree(P({L"g{i_1;i↓_2;Κ_1}", L"g{i_2;i↑_1;Κ_1}"}),
                         indices({L"i_1", L"i_2", L"i↑_1", L"i↓_2"}), on);
    REQUIRE(S1->self_image());
    REQUIRE_FALSE(S1->self_image_identical());
    auto const v = own_value(S1, leaves);
    auto const p = pos_of(S1, L"i_1");
    auto const joined = v->slice_mode_doublet(p, 0, 2, 4);
    auto const [d, norm] =
        diff(image(S1, joined->slice_mode(p, 0, 2), p, {p}, {}),
             joined->slice_mode(p, 2, 4));
    CHECK(norm > 0.1);
    CHECK(d > 0.1 * norm);
  }
}

namespace {
namespace halving {

using namespace sequant::tests::eval_ta::trs;
using sequant::BatchModeType;
using sequant::Index;
using sequant::NodeBatchAnnotation;

/// the batch annotations of the binarization of @p e (open indices @p open,
/// options @p opts): @p f gives that of every product node, in the left-first
/// post-order binarize stamps them in
inline sequant::container::vector<NodeBatchAnnotation> annotate(
    sequant::ExprPtr const& e, sequant::IndexSet const& open,
    sequant::BinarizationOptions const& opts,
    std::function<NodeBatchAnnotation(Node const&)> const& f) {
  auto const plain = tree(e, open, opts);
  sequant::container::vector<NodeBatchAnnotation> out;
  auto walk = [&](auto&& self, Node const& n) -> void {
    if (n.leaf()) return;
    self(self, n.left());
    if (!n->is_unary_op()) self(self, n.right());
    if (n->is_product()) out.push_back(f(n));
  };
  walk(walk, plain);
  REQUIRE(!out.empty());
  return out;
}

/// the ordered run of @p forest laid out as @p layout, with the loops over
/// the indices @p batchable accepts in blocks of @p target elements, the
/// spaces labeled @p doublets declared doublet axes, and @p halving (if
/// given) installed; @p assembles receives the number of assemble steps
inline sequant::ResultPtr run(
    sequant::container::svector<Node> const& forest, std::string const& layout,
    Leaves const& leaves, std::function<bool(Index const&)> const& batchable,
    std::function<std::size_t(Index const&)> const& target,
    std::set<std::wstring> const& doublets,
    sequant::eval::SelfImageHalving* halving,
    std::size_t* assembles = nullptr) {
  using namespace sequant;
  BatchPolicy policy;
  policy.is_batchable_contracted_index = batchable;
  policy.is_batchable_external_index = batchable;
  policy.batch_target_size = target;
  eval::dryrun::SizeRegime regime;
  for (auto const& [k, e] : space_extents()) regime.space_extent[k] = e;
  eval::dryrun::CostModel const cm{regime};
  auto const rich = eval::compute_dag_boulevard(forest, cm, target);
  auto const legality = eval::analyze_legality(rich, forest, policy);
  auto const ordered = eval::build_ordered_schedule(
      rich, legality, policy, std::initializer_list<std::wstring>{});
  REQUIRE(eval::well_formed(ordered));
  auto const aops = array_ops(doublets);
  auto cache = CacheManager<Node>::empty();
  cache.set_array_ops(&aops);
  if (halving) cache.set_self_image_halving(halving);
  auto got = eval::evaluate_ordered_schedule(forest, ordered, rich, layout,
                                             leaves, cache, target);
  if (assembles) *assembles = eval::detail::ordered_op_counts().assembles;
  return got;
}

/// |a - b| / |b|
inline double rel_diff(ArrayZ const& a, ArrayZ const& b,
                       std::string const& layout) {
  ArrayZ d;
  d(layout) = a(layout) - b(layout);
  return TA::norm2(d) / TA::norm2(b);
}

}  // namespace halving
}  // namespace

// ===========================================================================
// The ordered executor's half builds of values that are their own
// time-reversal image (eval::SelfImageHalving): inside a loop over a doublet
// axis, such a value is computed for the up half of the loop's block and its
// down half (carried) or its down partial sum (contracted) rebuilt by the
// time reversal (these tests' image rule). Every run is checked against the
// unbatched evaluation without the time-reversal identity, and its counts of
// half builds; with the switch off nothing is halved and the numbers are
// those of a run without the switch, bit for bit. The leaves are random and
// time-reversal symmetric (trs::Leaves), the projector C's first two slots
// Kramers-blind.
// ===========================================================================
TEST_CASE("ordered_self_image_halving",
          "[eval][ordered-executor][doublet][time-reversal]") {
  using namespace halving;
  using sequant::BinarizationOptions;
  using sequant::index_position;
  using sequant::eval::SelfImageHalving;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto scope = sequant::set_scoped_default_context(context(true));
  Leaves leaves;
  leaves.blind = [](std::wstring_view label, std::size_t slot) {
    return label == L"C" && slot < 2;
  };
  BinarizationOptions on{.kramers_fold_intermediates = true};
  on.kramers_blindness = c_blindness();
  Index const i1(L"i_1"), i2(L"i_2"), i3(L"i_3"), K1(L"Κ_1"), a3(L"a_3"),
      iu1(L"i↑_1");
  auto const space_is = [](std::initializer_list<wchar_t const*> labels_) {
    std::vector<std::wstring> const labels(labels_.begin(), labels_.end());
    return [labels](Index const& ix) {
      auto const isr = sequant::get_default_context().index_basis_registry();
      for (auto const& l : labels)
        if (ix.space() == isr->retrieve_space(l)) return true;
      return false;
    };
  };
  // two doublets of i (a tile of each half) or one of a per batch, two
  // elements of a flavoured or the density-fitting space
  std::function<std::size_t(Index const&)> const target =
      [](Index const& ix) -> std::size_t {
    auto const isr = sequant::get_default_context().index_basis_registry();
    return ix.space() == isr->retrieve_space(L"i") ? 4 : 2;
  };
  /// the annotation of a node: the loops of @p axes that it carries (an
  /// external one) or contracts (the contracted ones, @p contracted)
  auto const sliced_on = [](std::initializer_list<Index> axes_,
                            std::initializer_list<Index> contracted_ = {}) {
    std::vector<Index> const axes(axes_), contracted(contracted_);
    return [axes, contracted](Node const& n) {
      NodeBatchAnnotation a;
      for (auto const& ix : axes)
        if (index_position(n, ix))
          a.axes.push_back({ix, BatchModeType::External});
      for (auto const& ix : contracted)
        if (!index_position(n, ix) &&
            (index_position(n.left(), ix) || index_position(n.right(), ix)))
          a.axes.push_back({ix, BatchModeType::Contracted});
      return a;
    };
  };
  /// opens the loops @p loops at the node of the annotations @p anns that
  /// carries or contracts them: the last one listing them
  auto const open_at = [](auto& anns, std::size_t node,
                          std::initializer_list<Index> loops) {
    for (auto const& ix : loops)
      for (auto const& [axis, kind] : anns.at(node).axes)
        if (axis == ix) anns.at(node).opened_here.push_back({axis, kind});
  };

  /// runs @p e (open indices @p open) with the annotations @p anns, batched
  /// over @p batchable with the spaces @p doublets declared doublet axes,
  /// against the unbatched evaluation without the identity; @return the
  /// counts of the half builds
  auto const check =
      [&](sequant::ExprPtr const& e, sequant::IndexSet const& open,
          sequant::container::vector<NodeBatchAnnotation> const& anns,
          std::function<bool(Index const&)> const& batchable,
          std::set<std::wstring> const& doublets,
          std::function<void(Node const&)> const& inspect = {}) {
        std::string layout;
        ArrayZ ref;
        {
          auto scope = sequant::set_scoped_default_context(context(false));
          auto const t = tree(e, open, BinarizationOptions{});
          layout = t->annot();
          ref = own_value(t, leaves)->get<ArrayZ>();
        }
        REQUIRE(TA::norm2(ref) > 0.1);
        auto opts = on;
        opts.node_batch_axes = anns;
        sequant::container::svector<Node> const forest{tree(e, open, opts)};
        if (inspect) inspect(forest[0]);
        SelfImageHalving h{.enabled = true};
        std::size_t assembles = 0;
        auto const got = run(forest, layout, leaves, batchable, target,
                             doublets, &h, &assembles)
                             ->get<ArrayZ>();
        CHECK(assembles > 0);
        auto const rel = rel_diff(got, ref, layout);
        INFO("halved: carried " << h.carried << " contracted " << h.contracted
                                << " full " << h.full
                                << "; |got - ref| / |ref| " << rel);
        CHECK(rel < 1e-12);
        // the switch off: no half build, and the numbers of a run without
        // it -- bit for bit on one thread of one rank (with more threads
        // TiledArray's sums are not reproducible from run to run)
        SelfImageHalving h_off;
        auto const off1 =
            run(forest, layout, leaves, batchable, target, doublets, &h_off)
                ->get<ArrayZ>();
        auto const off0 =
            run(forest, layout, leaves, batchable, target, doublets, nullptr)
                ->get<ArrayZ>();
        CHECK(h_off.carried == 0);
        CHECK(h_off.contracted == 0);
        CHECK(h_off.full == 0);
        ArrayZ d;
        d(layout) = off1(layout) - off0(layout);
        auto const d_norm = TA::norm2(d);
        CHECK(d_norm < 1e-14 * TA::norm2(off0));
        auto const pool = madness::ThreadPool::size();
        CAPTURE(pool);
        if (pool == 0 && TA::get_default_world().size() == 1)
          CHECK(d_norm == 0.0);
        CHECK(rel_diff(off0, ref, layout) < 1e-12);
        return h;
      };
  // U = g g, its root R = U y: no flavoured index
  auto const gg_y = P({L"g{i_1;i_3;Κ_1}", L"g{i_3;i_2;Κ_1}", L"y{i_2;a_4}"});
  auto const gg_y_open = indices({L"i_1", L"a_4"});
  // W = g C, the occupied slots of C blind, its root R = W z
  auto const gc_z = P({L"g{a_1;a_2}", L"C{i↑_1,i↓_2,a_1;a_3}", L"z{a_2;i↑_1}"});
  auto const gc_z_open = indices({L"i↓_2", L"a_3"});
  auto const self_images = [](Node const& root) {
    INFO("U " << sequant::toUtf8(root.left()->label()) << " R "
              << sequant::toUtf8(root->label()));
    REQUIRE(root.left()->self_image_identical());
  };

  SECTION("the loop's mode carried") {
    // an external loop over i_1, opened at the root: U and R built per
    // doublet block of i_1, both halved
    auto anns = annotate(gg_y, gg_y_open, on, sliced_on({i1}));
    open_at(anns, anns.size() - 1, {i1});
    auto const h = check(gg_y, gg_y_open, anns, space_is({L"i"}), {L"i"},
                         [&](Node const& root) {
                           self_images(root);
                           REQUIRE(root->self_image_identical());
                         });
    CHECK(h.carried == 4);
    CHECK(h.contracted == 0);
    CHECK(h.full == 0);
  }

  SECTION("the loop's mode contracted") {
    // a contracted loop over i_3 opened at U: U's partial sums over the
    // doublet blocks of i_3 halved, R built from the assembled U
    auto anns = annotate(gg_y, gg_y_open, on, sliced_on({}, {i3}));
    open_at(anns, 0, {i3});
    auto const h =
        check(gg_y, gg_y_open, anns, space_is({L"i"}), {L"i"}, self_images);
    CHECK(h.carried == 0);
    CHECK(h.contracted == 2);
    CHECK(h.full == 0);
  }

  SECTION("nested with a loop over the density-fitting index") {
    // the doublet loop over i_1 opened at the root, a contracted loop over
    // Κ_1 opened at U inside it: U halved along i_1 in every block of Κ_1
    auto anns = annotate(gg_y, gg_y_open, on, sliced_on({i1}, {K1}));
    open_at(anns, 0, {K1});
    open_at(anns, anns.size() - 1, {i1});
    auto const h = check(gg_y, gg_y_open, anns, space_is({L"i", L"Κ"}), {L"i"},
                         self_images);
    CHECK(h.carried == 2 * 2 + 2);
    CHECK(h.contracted == 0);
    CHECK(h.full == 0);
  }

  SECTION("Kramers-blind flavoured indices, the union loop outside") {
    // the doublet loop over a_3 opened at the root, an external loop over
    // the flavoured i↑_1 opened at W inside it: W halved along a_3
    auto anns = annotate(gc_z, gc_z_open, on, sliced_on({a3, iu1}));
    open_at(anns, 0, {iu1});
    open_at(anns, anns.size() - 1, {a3});
    auto const h = check(gc_z, gc_z_open, anns, space_is({L"a", L"i↑"}), {L"a"},
                         self_images);
    CHECK(h.carried == 2 * 2);
    CHECK(h.contracted == 0);
    CHECK(h.full == 0);
  }

  SECTION("Kramers-blind flavoured indices, the union loop inside") {
    // a contracted loop over i↑_1 opened at the root, the doublet loop over
    // a_3 opened at W inside it
    auto anns = annotate(gc_z, gc_z_open, on, sliced_on({a3, iu1}, {iu1}));
    anns.back().axes.clear();
    anns.back().axes.push_back({iu1, BatchModeType::Contracted});
    open_at(anns, anns.size() - 1, {iu1});
    open_at(anns, 0, {a3});
    auto const h = check(gc_z, gc_z_open, anns, space_is({L"a", L"i↑"}), {L"a"},
                         self_images);
    CHECK(h.carried == 2 * 2);
    CHECK(h.contracted == 0);
    CHECK(h.full == 0);
  }

  SECTION("nested doublet loops") {
    // U alone, the root, batched over both of its union modes: halved along
    // the inner loop, the outer one's block exchanged by the time reversal
    auto const gg = P({L"g{i_1;i_3;Κ_1}", L"g{i_3;i_2;Κ_1}"});
    auto const open = indices({L"i_1", L"i_2"});
    auto anns = annotate(gg, open, on, sliced_on({i1, i2}));
    open_at(anns, 0, {i1, i2});
    auto const h =
        check(gg, open, anns, space_is({L"i"}), {L"i"},
              [](Node const& root) { REQUIRE(root->self_image_identical()); });
    CHECK(h.carried == 2 * 2);
    CHECK(h.contracted == 0);
    CHECK(h.full == 0);
  }

  SECTION("a value that is its own image by a renaming is built in full") {
    // S1 = g{i_1;i↓_2;Κ_1} g{i_2;i↑_1;Κ_1} is its own image with i_1 and
    // i_2 exchanged; its root R = S1 t is no image of itself
    auto const e = P({L"g{i_1;i↓_2;Κ_1}", L"g{i_2;i↑_1;Κ_1}", L"t{i↑_1;a_4}"});
    auto const open = indices({L"i_1", L"i_2", L"i↓_2", L"a_4"});
    auto anns = annotate(e, open, on, sliced_on({i1}));
    open_at(anns, anns.size() - 1, {i1});
    auto const h =
        check(e, open, anns, space_is({L"i"}), {L"i"}, [](Node const& root) {
          REQUIRE(root.left()->self_image());
          REQUIRE_FALSE(root.left()->self_image_identical());
          REQUIRE_FALSE(root->self_image());
        });
    CHECK(h.carried == 0);
    CHECK(h.contracted == 0);
    CHECK(h.full == 2);
  }
}
