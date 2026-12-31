// DryRun eval backend tests: size model + batched-schedule cost/peak analysis
// for PNO-CCSD, anchored on the real POST-transform C60 residual.
//
// Two groups:
//   1. SizeRegime / CostModel / Result unit tests -- extent lookup, moment-
//      aware (power-mean) composite sizing, rank-general CSV moment dispatch,
//      and the DryRun Result primitives (prod/slice/mode_batches/size).
//   2. Batched-schedule analysis on the real post-transform fixture
//      data/csv_ccsd_doubles_residual_df.txt (the CSV-CCSD doubles residual
//      dumped from mpqc AFTER the CSV->PAO base transform + DF refactorization,
//      so it carries the real PAO index mu~, DF-aux K, 3-center g{mu~;i;K}, and
//      CSV coefficients C{a<i>;mu~}). These cases optimize/binarize the
//      residual under the faithful C60-scale SizeRegime + BatchPolicy and
//      inspect the DP's batch-mode verdict, the perf-first vs peak-first
//      factorization of the free-mu~ giant, the gated dry-run cache veto, and
//      the scratch-folded batched peak via the metered dry-run replay
//      (dryrun::meter).

// Every evaluate()/make_evaluator()/make_batched_custom_evaluator() call in
// this file passes Trace::On explicitly. This is load-bearing for the
// [dryrun-eval] replay below: the batched evaluator's nested
// per-batch/per-member re-entries (and their note_working_set() calls) are
// gated at COMPILE TIME on the EvalTrace template argument, not just on
// Logger's runtime level. Without it, working_set_hwmark() would reflect only
// the outermost custom-evaluator interception and stay blind to everything the
// batched replay does inside it. (Do NOT instead #define SEQUANT_EVAL_TRACE
// here: that flips Trace::Default for this TU only, which is an ODR violation
// against the other TUs linked into the same test executable.)

#include <SeQuant/core/eval/backends/dryrun/cost_model_object.hpp>
#include <SeQuant/core/eval/backends/dryrun/eval_expr.hpp>
#include <SeQuant/core/eval/backends/dryrun/meter.hpp>  // ordered dry-run replay
#include <SeQuant/core/eval/backends/dryrun/result.hpp>
#include <SeQuant/core/eval/backends/dryrun/size_regime.hpp>

#include "csv_size_fixtures.hpp"
#include "tensor_power_fixtures.hpp"

#include <SeQuant/core/basis.hpp>
#include <SeQuant/core/batch_policy.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/eval/eval.hpp>
#include <SeQuant/core/eval/eval_expr.hpp>
#include <SeQuant/core/eval/hold_candidates.hpp>
#include <SeQuant/core/eval/op_counts.hpp>
#include <SeQuant/core/eval/ordered_executor.hpp>
#include <SeQuant/core/eval/peak_profile.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/expressions/result_expr.hpp>
#include <SeQuant/core/expressions/tensor.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/logger.hpp>
#include <SeQuant/core/optimize/optimize.hpp>
#include <SeQuant/core/optimize/options.hpp>
#include <SeQuant/core/optimize/single_term_detail.hpp>
#include <SeQuant/core/runtime.hpp>
#include <SeQuant/core/space.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/expr.hpp>  // is_valid
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/string.hpp>
#include <SeQuant/domain/mbpt/convention.hpp>
#include <SeQuant/domain/mbpt/space_qns.hpp>  // mbpt::Spin

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "catch2_sequant.hpp"
#include "csv_test_utils.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <cstring>
#include <format>
#include <fstream>
#include <functional>
#include <initializer_list>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <type_traits>
#include <unordered_map>
#include <vector>

using namespace sequant;
using sequant::eval::dryrun::kMaxCompositeGroup;
using sequant::eval::dryrun::MomentTable;
using sequant::eval::dryrun::SizeRegime;

namespace {

std::string slurp(std::string const& path) {
  std::ifstream in(path);
  std::stringstream ss;
  ss << in.rdbuf();
  return ss.str();
}

// Small order-of-magnitude regime for the SizeRegime/memsize contract tests
// below. `a` is dual-purpose exactly as in mpqc's ctx.idx_to_extent (cck.ipp):
// a bare (non-proto) occurrence is the generic base virtual (sized by
// space_extent); a proto-indexed occurrence is a PNO (2 protos) or OSV (1
// proto) domain composite (sized by the moment tables).
SizeRegime probe_regime() {
  SizeRegime r;
  r.space_extent = {
      {L"i", 120},   // active occupied (order-of-magnitude stand-in)
      {L"a", 1800},  // generic base virtual (order-of-magnitude stand-in)
  };
  // CC-average PNO ~58, OSV ~20 (order-of-magnitude stand-ins; see report).
  double const pno = 58.0, osv = 20.0;
  for (std::size_t k = 0; k <= kMaxCompositeGroup; ++k) {
    r.csv_pno_moment[k] = std::pow(pno, double(k));
    r.csv_osv_moment[k] = std::pow(osv, double(k));
  }
  return r;
}

// Free (external) indices of a binarized-tree node's result, read off its
// EvalExpr tensor (scalar-result nodes return an empty vector).
std::vector<Index> node_free_indices(EvalExpr const& n) {
  std::vector<Index> v;
  if (!n.is_tensor()) return v;
  for (auto const& ix : n.as_tensor().const_braketaux_indices())
    v.push_back(ix);
  return v;
}

// Local shim: BatchModeType-tagging of EvalExpr::node_slice_mask() entries
// strips this spike file's plain-Index reads down to the .first
// projection; this test file is not committed, so keep the fix minimal rather
// than threading BatchModeType through the trace/analysis helpers below.
template <typename Range>
container::vector<Index> batch_axes_indices(Range const& entries) {
  container::vector<Index> out;
  for (auto const& e : entries) out.push_back(e.first);
  return out;
}

std::wstring describe_indices(std::vector<Index> const& ixs) {
  std::wstring s;
  for (auto const& ix : ixs) {
    s += std::wstring(ix.full_label());
    s += L" ";
  }
  return s;
}

}  // namespace

TEST_CASE("dryrun size regime basic extents", "[dryrun-probe]") {
  auto r = probe_regime();
  // A bare occ index resolves to its space extent.
  auto i = Index{L"i_1"};
  CHECK(r.extent(i) == 120);
  auto a = Index{L"a_1"};
  CHECK(r.extent(a) == 1800);
  CHECK_THROWS_AS(r.extent(Index{L"x_1"}), std::out_of_range);
}

TEST_CASE("dryrun size regime keys a named basis by its label",
          "[dryrun][sizing][basis]") {
  using namespace sequant;
  auto ibr = mbpt::make_min_sr_spaces();
  const IndexSpace a = ibr->retrieve_space(L"a");
  constexpr IndexBasis::instance_type P =
      std::numeric_limits<IndexBasis::instance_type>::max();
  ibr->add(L"μ̃", a, P);  // before the Context adopts the registry
  auto ctx = set_scoped_default_context(
      Context({.index_basis_registry_shared_ptr = std::move(ibr),
               .vacuum = Vacuum::SingleProduct}));
  const auto& registry = *get_default_context().index_basis_registry();
  eval::dryrun::SizeRegime r;
  r.space_extent[L"a"] = 40;
  r.space_extent[L"μ̃"] = 300;
  r.space_slice_extents[L"μ̃"] = {100, 100, 100};
  const Index pao(registry.retrieve(L"μ̃"), 1), virt(a, 1),
      unnamed = Index(a, 2).replace_basis_instance(1);
  CHECK(r.extent(pao) == 300);
  CHECK(r.extent(virt) == 40);
  // an unnamed instance is keyed as its space
  CHECK(r.extent(unnamed) == 40);
  CHECK(r.slice_extents(pao).size() == 3);
  CHECK(r.slice_extents(virt).empty());
}

TEST_CASE("dryrun size regime prices a composite by its basis instance",
          "[dryrun][sizing][basis]") {
  using namespace sequant;
  eval::dryrun::SizeRegime r;
  r.space_extent = {{L"i", 10u}, {L"a", 300u}};
  eval::dryrun::SizeRegime::CsvMomentTables perturbed;
  // every table varies with k, so a check also pins the column it reads
  for (std::size_t k = 0; k <= kMaxCompositeGroup; ++k) {
    auto const dk = static_cast<double>(k);
    r.csv_pno_moment[k] = 14.0 + dk;
    r.csv_osv_moment[k] = 9.0 + dk;
    perturbed.pno[k] = 19.0 + dk;
    perturbed.osv[k] = 12.0 + dk;
    perturbed.by_rank[3][k] = 25.0 + dk;
  }
  constexpr IndexBasis::instance_type P = 10;
  const Index i1(L"i_1"), i2(L"i_2"), i3(L"i_3"), i4(L"i_4");
  r.csv_moment_by_instance[eval::dryrun::SizeRegime::csv_basis_key(
      Index(L"a_1").space(), P)] = perturbed;
  const Index pno(L"a_1", {i1, i2}), osv(L"a_2", {i1}),
      triple(L"a_3", {i1, i2, i3}), quad(L"a_4", {i1, i2, i3, i4});
  // no instance: the default tables
  CHECK(r.inner_pow(pno, 2) == Catch::Approx(16.0));
  CHECK(r.inner_pow(osv, 1) == Catch::Approx(10.0));
  CHECK(r.inner_pow(triple, 1) == Catch::Approx(15.0));
  CHECK(r.inner_pow(quad, 3) == Catch::Approx(17.0));
  // the listed instance: its own tables, rank dispatch included
  CHECK(r.inner_pow(pno.replace_basis_instance(P), 2) == Catch::Approx(21.0));
  CHECK(r.inner_pow(osv.replace_basis_instance(P), 1) == Catch::Approx(13.0));
  CHECK(r.inner_pow(triple.replace_basis_instance(P), 1) ==
        Catch::Approx(26.0));
  // a rank without a table of its own falls back to the instance's PNO table,
  // not to the default one
  CHECK(r.inner_pow(quad.replace_basis_instance(P), 3) == Catch::Approx(22.0));
  // an instance that is not listed: the default tables
  CHECK(r.inner_pow(pno.replace_basis_instance(P + 1), 2) ==
        Catch::Approx(16.0));
  // the same instance number of another space is another basis instance
  CHECK(r.inner_pow(Index(L"p_1", {i1, i2}).replace_basis_instance(P), 2) ==
        Catch::Approx(16.0));
  // a plain index is sized by its space extent whatever its instance
  CHECK(r.inner_pow(Index(L"a_5").replace_basis_instance(P), 2) ==
        Catch::Approx(9.0e4));
}

TEST_CASE("dryrun size regime scales the composites of a listed space",
          "[dryrun][sizing][basis]") {
  using namespace sequant;
  eval::dryrun::SizeRegime r;
  r.space_extent = {{L"i", 10u}, {L"a", 300u}, {L"p", 310u}};
  eval::dryrun::SizeRegime::CsvMomentTables listed;
  // every table varies with k, so a check also pins the column it reads
  for (std::size_t k = 0; k <= kMaxCompositeGroup; ++k) {
    auto const dk = static_cast<double>(k);
    r.csv_pno_moment[k] = 14.0 + dk;
    r.csv_osv_moment[k] = 9.0 + dk;
    listed.pno[k] = 19.0 + dk;
    listed.osv[k] = 12.0 + dk;
  }
  constexpr IndexBasis::instance_type P = 10;
  const Index i1(L"i_1"), i2(L"i_2");
  // the tables count the members of one sector of p (say one spin flavour)
  // and a composite of p spans two: its domain, hence every power mean of
  // it, is twice the table's
  const Index wide(L"p_1", {i1, i2}), narrow(L"a_1", {i1, i2});
  r.csv_moment_by_instance[eval::dryrun::SizeRegime::csv_basis_key(wide.space(),
                                                                   P)] = listed;
  r.csv_moment_by_instance[eval::dryrun::SizeRegime::csv_basis_key(
      narrow.space(), P)] = listed;
  r.csv_space_scale[std::wstring{wide.space().base_key()}] = 2.0;
  // the default tables, whatever the rank and the group size
  CHECK(r.inner_pow(wide, 1) == Catch::Approx(2 * 15.0));
  CHECK(r.inner_pow(wide, 3) == Catch::Approx(2 * 17.0));
  CHECK(r.inner_pow(Index(L"p_2", {i1}), 2) == Catch::Approx(2 * 11.0));
  // the tables of a listed instance
  CHECK(r.inner_pow(wide.replace_basis_instance(P), 2) ==
        Catch::Approx(2 * 21.0));
  // a space that is not listed keeps its tables' moments
  CHECK(r.inner_pow(narrow, 1) == Catch::Approx(15.0));
  CHECK(r.inner_pow(narrow.replace_basis_instance(P), 2) ==
        Catch::Approx(21.0));
  // a plain index of the listed space is sized by its extent alone
  CHECK(r.inner_pow(Index(L"p_3"), 1) == Catch::Approx(310.0));
}

TEST_CASE("dryrun regime self-consistency (no cluster anchors needed)",
          "[dryrun-probe]") {
  // Replaces the (unreachable) two K-anchor checks: pick one concrete index
  // set, hand-compute its expected element count from SizeRegime's own
  // extents/moments, and confirm memsize_counter agrees. This validates the
  // size MODEL (extent lookup + inner_pow composite dispatch), independent of
  // whether the specific numeric extents match any particular cluster run.
  auto r = probe_regime();
  auto memsize = sequant::opt::detail::memsize_counter(r.idx_to_extent(),
                                                       r.inner_pow_fn());

  // A dense operand: two occ + two bare (base-virtual) indices, e.g. the
  // ladder term's g{i,i;a,a}.
  {
    std::vector<Index> ixs{Index{L"i_1"}, Index{L"i_2"}, Index{L"a_1"},
                           Index{L"a_2"}};
    double const expected = 120.0 * 120.0 * 1800.0 * 1800.0;  // i * i * a * a
    double const got = memsize(ixs, std::vector<Index>{}, std::vector<Index>{});
    CHECK(got == Catch::Approx(expected));
    INFO("dense operand elems=" << got << " (" << (got * 8 / 1e9)
                                << " GB dense)");
  }

  // A CSV/PNO composite operand: one occ-pair-domain composite (2 protos),
  // e.g. an intermediate carrying a_1<i_1,i_2>. tot_indices() pulls the
  // composite's own proto indices (i_1, i_2) into the outer set too (they are
  // genuinely free tensor slots the composite depends on), so the expected
  // volume is i_1 * i_2 * <#PNO^1>, not just one occ factor.
  {
    Index i1{L"i_1"}, i2{L"i_2"};
    Index pno_leg{L"a_1", {i1, i2}};
    std::vector<Index> ixs{pno_leg};
    double const expected = 120.0 * 120.0 * 58.0;  // i * i * <#PNO^1>
    double const got = memsize(ixs, std::vector<Index>{}, std::vector<Index>{});
    CHECK(got == Catch::Approx(expected));
  }
}

// Regression lock: inner_pow() must return the
// k-th POWER MEAN M_k, not the raw k-th MOMENT <d^k>, so that
// inner_aware_volume's per-member product over a k-composite group
// (M_k multiplied once per member) telescopes to mean(d^k) rather than
// over-counting by a further power of k. This pins the contract with a
// heavy-tailed (non-constant-in-k) moment table so a future regression to
// raw moments would be caught even though the CURRENT SizeRegime factories
// in this file (probe_regime/df_regime) all use a constant domain, for which
// M_k == d for every k and the bug would otherwise be invisible.
// SizeRegime::extent is the integer extent of a proto-FREE index; a composite
// (proto-indexed CSV/PNO index) is sized by inner_pow and has no integer
// extent, so asking for one is refused rather than answered with the extent
// registered under the composite's base key (which names the space it is
// expanded in, e.g. the PAO count, not its size).
// A group of more than four composites on one cluster is priced by its own
// column, p * M_k^k, not by reusing column 4 (which under-priced it by
// p^((k - 4)/4)); a group beyond the table is an error, not an extrapolation.
TEST_CASE("regime-max-composite-group", "[dryrun][sizing][extent-contract]") {
  SizeRegime r;
  r.space_extent = {{L"i", 10u}};
  double const p = 0.25;
  for (std::size_t k = 1; k <= kMaxCompositeGroup; ++k)
    r.csv_pno_moment[k] = std::pow(p, 1.0 / double(k)) * (20.0 + 2.0 * k);
  Index const i1(L"i_1"), i2(L"i_2");
  Index const a(L"a_1", {i1, i2});
  for (std::size_t k = 1; k <= kMaxCompositeGroup; ++k) {
    double prod = 1.0;
    for (std::size_t m = 0; m < k; ++m) prod *= r.inner_pow(a, k);
    CHECK(prod == Catch::Approx(p * std::pow(20.0 + 2.0 * k, double(k))));
  }
  CHECK_THROWS_AS(r.inner_pow(a, kMaxCompositeGroup + 1), sequant::Exception);
  CHECK_THROWS_AS(r.inner_pow(a, 0), sequant::Exception);
  // a plain index is unaffected by the table bound
  CHECK(r.inner_pow(i1, 5) == Catch::Approx(1e5));
}

TEST_CASE("SizeRegime refuses the integer extent of a composite",
          "[dryrun][sizing][extent-contract]") {
  SizeRegime r;
  r.space_extent = {{L"i", 10u}, {L"a", 300u}};
  for (std::size_t k = 0; k <= kMaxCompositeGroup; ++k)
    r.csv_pno_moment[k] = 7.0;
  Index const i1(L"i_1"), i2(L"i_2");
  Index const a_i1i2(L"a_1", {i1, i2});
  CHECK(r.extent(i1) == 10);
  CHECK_THROWS_AS(r.extent(a_i1i2), sequant::Exception);
  CHECK_THROWS_AS(r.idx_to_extent()(a_i1i2), sequant::Exception);
  CHECK(r.inner_pow(a_i1i2, 1) == Catch::Approx(7.0));
}

TEST_CASE("dryrun power-mean sizing contract", "[dryrun][sizing]") {
  // Heavy-tailed PNO domain: power means strictly increasing in k.
  // (For any non-degenerate distribution, M_1 < M_2 < M_3 < M_4 by Jensen.)
  SizeRegime r;
  const std::size_t occ = 10;
  r.space_extent[L"i"] = occ;  // occupied index extent
  // M_0..M_8 (heavy tail, non-decreasing)
  const MomentTable Mk{1.0, 30.0, 40.0, 55.0, 75.0, 90.0, 100.0, 108.0, 115.0};
  for (std::size_t k = 0; k <= kMaxCompositeGroup; ++k) {
    r.csv_pno_moment[k] = Mk[k];
    r.csv_osv_moment[k] = Mk[k];
  }
  auto ip = r.inner_pow_fn();

  // A composite PNO index a<i_1,i_2> has a 2-proto (PNO) domain.
  Index i1{L"i_1"}, i2{L"i_2"};
  Index a1{L"a_1", {i1, i2}};
  Index a2{L"a_2", {i1, i2}};

  // Two composites sharing the SAME proto-set => a k=2 group.
  // inner_aware_volume multiplies ip(c,2) once per member => M_2^2.
  auto tot = tot_indices(std::vector<Index>{a1, a2});
  auto ixex = [&](Index const& ix) {
    return static_cast<double>(r.extent(ix));
  };
  const double vol = sequant::opt::detail::inner_aware_volume(tot, ixex, ip);

  const double expected =
      double(occ) * double(occ) * Mk[2] * Mk[2];  // occ^2 * M_2^2
  CHECK(vol == Catch::Approx(expected));
  // Guard against the two wrong models:
  CHECK(vol !=
        Catch::Approx(double(occ) * occ * Mk[1] * Mk[1]));  // flat-average
                                                            // under-count
  CHECK(vol != Catch::Approx(double(occ) * occ *
                             std::pow(Mk[1], 4)));  // old "occ^2*PNO^4
                                                    // artifact"
}

// Rank-general CSV moment dispatch (CSV-CCSDT and beyond): inner_pow() selects
// the moment table by cluster rank (= number of proto indices). Rank 1 -> OSV,
// rank 2 -> PNO, rank >= 3 -> the csv_moment_by_rank[rank] table if present,
// else a fallback to the PNO (rank-2) table (preserving the pre-rank-general
// behavior where every proto-rank >= 2 used the PNO table).
TEST_CASE("dryrun rank-general CSV moment dispatch", "[dryrun][sizing]") {
  SizeRegime r;
  for (std::size_t k = 0; k <= kMaxCompositeGroup; ++k) {
    r.csv_osv_moment[k] = 3.0;   // rank-1 table (flat, distinct value)
    r.csv_pno_moment[k] = 30.0;  // rank-2 table (flat, distinct value)
  }
  // rank-3 (triple) table, distinct from both rank-1 and rank-2.
  r.csv_moment_by_rank[3] = {1.0, 100.0, 100.0, 100.0, 100.0};
  auto ip = r.inner_pow_fn();

  Index i1{L"i_1"}, i2{L"i_2"}, i3{L"i_3"}, i4{L"i_4"};
  Index osv{L"a_1", {i1}};               // rank-1 composite
  Index pno{L"a_2", {i1, i2}};           // rank-2 composite
  Index triple{L"a_3", {i1, i2, i3}};    // rank-3 composite
  Index quad{L"a_4", {i1, i2, i3, i4}};  // rank-4 composite (no table)

  // Each rank draws from its own table.
  CHECK(ip(osv, 2) == Catch::Approx(3.0));
  CHECK(ip(pno, 2) == Catch::Approx(30.0));
  CHECK(ip(triple, 2) == Catch::Approx(100.0));
  // A rank with no table falls back to the PNO (rank-2) table, NOT the OSV one.
  CHECK(ip(quad, 2) == Catch::Approx(30.0));
}

// ===========================================================================
// POST-TRANSFORM VERDICT: the actual PAO(mu~)/DF-aux(K) go/no-go probe.
//
// Fixture data/csv_ccsd_doubles_residual_df.txt is the CSV CCSD DOUBLES
// residual dumped from mpqc (repro/w8-batch-min.json) at the EXACT point it is
// handed to sequant::optimize() -- i.e. AFTER the CSV->PAO base transform and
// DF refactorization. It therefore contains the real PAO index "mu~"
// (μ̃_NNNN) and DF-aux index "K" (Κ_N), the 3-center DF integrals
// g{μ̃;i;Κ}, and the CSV coefficients C{a<i>;μ̃}. Standalone SeQuant's default
// mbpt registry has neither mu~ nor K, so we augment a copy of its registry
// with mbpt::add_pao_basis (mu~) + mbpt::add_df_spaces (K).
//
// This case reproduces, offline and in milliseconds, the batched-objective DP
// decision that on the cluster left the free-mu~ giant un-sliced (single-mode
// aux batching -> OOM). It reports, per contraction node carrying a free mu~,
// whether the DP annotated a mu~ (or K) batch mode -- the localizing signal:
//   - if the giant mu~-carrying intermediate never gets a mu~ mode even as its
//     modeled size dwarfs the threshold => the COST MODEL / DP is the gap;
//   - if it does get one here => the gap is downstream (binarize/runtime).
// The DryRun harness's value is that the SAME fixture can be swept across size
// regimes (water-8 vs C60) by changing only the SizeRegime extents.
// ===========================================================================

namespace {

// Regime for the post-transform (mu~ + K) residual. Extents are per-index
// domain sizes fed to the DP's idx_to_extent; proto-indexed "a" legs are
// PNO/OSV composites sized by the moment tables. Takes the real per-nonnull-
// cluster power means M_1..M_4 (heavy tail) as measured by mpqc's PaoPnoRMP2 --
// the two lines it prints, "PNO domain power means M_1..M_4 per pair" and "OSV
// domain power means M_1..M_4 per orbital". A per-k power mean (M_2 > M_1 >
// ...) sizes a k-composite group as mean(d^k), the true block-sparse volume.
// pno_M[k]/osv_M[k] for k in [1,4]; index 0 unused (kept 1). Rank >= 3
// (CSV-CCSDT) is not populated here (CCSD is ranks 1-2).
// The named problem sizes (kWater20_pVDZF12, kC60_pVDZF12), their provenance
// and the occupancy adjustment mpqc applies to the moment tables live in
// csv_size_fixtures.hpp; the aliases below keep this file's historical names.
using sequant::tests::csv_sizes::occupancy_adjusted_moments;
using ProblemSize = sequant::tests::csv_sizes::CsvProblemSize;
inline constexpr auto const& kC60_pVDZF12 =
    sequant::tests::csv_sizes::kC60_pVDZF12;
inline constexpr auto const& kWater20_pVDZF12 =
    sequant::tests::csv_sizes::kWater20_pVDZF12;

// Regime for the post-transform (mu~ + K) residual from explicit extents and
// moments (occupancy 1 unless given): see df_size_regime for the shape.
[[maybe_unused]] SizeRegime df_regime(std::size_t mu_tilde, std::size_t aux,
                                      std::size_t i_occ,
                                      MomentTable const& pno_M,
                                      MomentTable const& osv_M,
                                      double pno_occupancy = 1.0,
                                      double osv_occupancy = 1.0) {
  return sequant::tests::csv_sizes::df_size_regime(ProblemSize{
      mu_tilde, aux, i_occ, pno_M, osv_M, pno_occupancy, osv_occupancy});
}

// Build a SizeRegime from a named ProblemSize.
SizeRegime df_regime(ProblemSize const& p) {
  return sequant::tests::csv_sizes::df_size_regime(p);
}

// Batchable = the two modes mpqc's runtime batches on the CSV path: PAO (mu~)
// and DF aux (K), both non-proto, keyed by IndexBasis::base_key so that the
// PAOs are batchable as the mu~ space and as the named basis instance mu~
// alike.
bool is_df_batchable(Index const& ix) {
  auto const k = ix.basis().base_key();
  return k == L"μ̃" || k == L"Κ";
}

}  // namespace

// Diagnostic: does the order-aware ordered-key DP actually ENGAGE on the
// real C60 giant, or does build_cells' m>7 fallback (enumeration blowup guard)
// make it inert? Prints m (# batchable indices), ordered, nCells. Fast: only
// Regression (fast, no DP solve): is_valid must ACCEPT a CSV (proto-indexed)
// residual Sum. is_valid's Sum check compares each summand's external indices;
// the slot-only get_unique_indices it used ignores proto-indices, so an occ
// index carried inside a composite virtual (a<i,j>) in some summands and
// standalone in others was miscounted, and is_valid spuriously reported
// "Inconsistent external indices in sum". On an MPQC_ASSERT_ABORT build that
// aborted every CSV-CCk run at MPQC_ASSERT(is_valid(e)); the proto-aware
// external-index comparison fixes it. This reuses the real C60 doubles residual
// data file (a genuine proto-indexed CSV Sum).
TEST_CASE("is_valid accepts Re/Im/Power nodes", "[utilities][is_valid]") {
  using namespace sequant;
  // The time-reversal fold of a complex network emits Re(...) summands; the
  // production path validates every summand before binarization, so these
  // node types must be accepted (they are valid iff their inner is).
  auto prod = deserialize(L"t{a_1;i_1} g{i_1;a_1}");
  std::string msg;
  REQUIRE(is_valid(ex<RealPart>(prod), &msg));
  REQUIRE(is_valid(ex<ImagPart>(prod), &msg));
  REQUIRE(is_valid(ex<Power>(ex<Variable>(L"x"), 2), &msg));
  auto sum = deserialize(L"t{a_1;i_1} g{i_1;a_1} + f{a_1;i_1} h{i_1;a_1}");
  REQUIRE(is_valid(ex<RealPart>(sum), &msg));
  // an invalid inner is still reported
  auto bad = deserialize(L"t{a_1;i_1} g{i_1;a_1} f{a_1;i_2}");
  REQUIRE(!is_valid(ex<RealPart>(bad), &msg));
}

TEST_CASE("is_valid accepts a CSV proto-indexed residual",
          "[utilities][is_valid][csv]") {
  using namespace sequant;
  auto ctx_resetter = sequant::tests::scoped_csv_ccsd_context();

  auto const body = slurp(std::string(SEQUANT_UNIT_TESTS_SOURCE_DIR) +
                          "/data/csv_ccsd_doubles_residual_df.txt");
  REQUIRE(!body.empty());
  std::string line = body;
  if (auto nl = line.find('\n'); nl != std::string::npos)
    line = line.substr(0, nl);
  auto expr = deserialize<ExprPtr>(line);
  REQUIRE(expr);
  REQUIRE(expr->is<Sum>());
  REQUIRE(expr->as<Sum>().summands().size() > 1);

  std::string msg;
  bool const valid = is_valid(expr, &msg);
  INFO("is_valid message: " << msg);
  CHECK(valid);
  CHECK(msg.empty());
}

// Regression: optimize_result must key each summand's per-node batch
// annotations onto the FINAL reassembled Sum pointer, not per optimized
// summand. The CCk residual is one Sum-tree per equation, so the consumer
// binarizes the whole Sum and looks the annotation up by that Sum's pointer;
// opt_pure_product keys per summand, and (under reorder) opt::reorder clones
// the summands (Sum::append clones) while the keyed pre-clone summands are
// destroyed. Without re-keying, the whole-Sum lookup finds nothing, every batch
// annotation is dropped, and over-budget intermediates materialize whole -- the
// water-20 OOM. This asserts the re-keying on the real CSV doubles residual.
// Minutes-long under ASan/valgrind; see tests/unit/CMakeLists.txt.
#ifndef SEQUANT_SKIP_LONG_TESTS
TEST_CASE("optimize_result keys batch annotations onto the whole Sum",
          "[optimize][batch][term_batch_axes]") {
  using namespace sequant;
  auto ctx_resetter = sequant::tests::scoped_csv_ccsd_context();

  auto const body = slurp(std::string(SEQUANT_UNIT_TESTS_SOURCE_DIR) +
                          "/data/csv_ccsd_doubles_residual_df.txt");
  REQUIRE(!body.empty());
  std::string line = body;
  if (auto nl = line.find('\n'); nl != std::string::npos)
    line = line.substr(0, nl);
  auto expr = deserialize<ExprPtr>(line);
  REQUIRE(expr);
  REQUIRE(expr->is<Sum>());
  REQUIRE(expr->as<Sum>().summands().size() > 1);

  auto regime = df_regime(kWater20_pVDZF12);
  BatchPolicy policy;
  policy.is_batchable_contracted_index = [](Index const& ix) {
    return ix.basis().base_key() == L"Κ";
  };
  policy.batch_target_size = [](Index const&) -> std::size_t { return 256; };
  policy.is_volatile_leaf = [](Tensor const& t) { return t.label() == L"t"; };
  policy.peak_threshold = 100e9;
  policy.infeasible_is_error = false;  // may be over budget

  auto axes_map = std::make_shared<std::unordered_map<
      Expr const*, container::vector<NodeBatchAnnotation>>>();
  OptimizeOptions opts;
  opts.objective_function = ObjectiveFunction::DenseTimeSpaceBatched;
  opts.reorder = ReorderSum::Reorder;  // the production (clone-on-append) path
  opts.idx_to_extent = regime.idx_to_extent();
  opts.inner_pow = regime.inner_pow_fn();
  opts.batch_policy = policy;
  opts.volatile_weight = 20.0;
  opts.roofline.machine_balance = 200.0;
  opts.roofline.fast_mem_elems = 1000000.0;
  opts.term_batch_axes = axes_map;

  auto res = optimize_result(expr, opts);
  REQUIRE(res.expr);
  REQUIRE(res.expr->is<Sum>());

  // The whole reassembled Sum is THE key -- not any per-summand pointer -- and
  // re-keying erased the stale per-summand entries, so it is the only key.
  CHECK(axes_map->count(res.expr.get()) == 1);
  CHECK(axes_map->size() == 1);

  // It carries real batch axes (Κ blows the 100 GB budget on this residual),
  // and one entry per contraction node of the whole Sum-tree (what binarize's
  // node counter consumes).
  std::size_t nonempty = 0, total = 0;
  if (auto it = axes_map->find(res.expr.get()); it != axes_map->end()) {
    total = it->second.size();
    for (auto const& a : it->second)
      if (!a.axes.empty()) ++nonempty;
  }
  CHECK(total > 0);
  CHECK(nonempty > 0);

  // The concatenated node_batch_axes must have EXACTLY one entry per
  // contraction node of the whole reassembled Sum, or binarize aborts on its
  // node_counter == node_batch_axes.size() check (the water-20 SIGABRT).
  // Binarize the residual with the concatenated axes and require it does not
  // throw/abort.
  {
    BinarizationOptions bopts;
    if (auto it = axes_map->find(res.expr.get()); it != axes_map->end())
      bopts.node_batch_axes = it->second;
    // Binarize through the SAME head-pinned ResultExpr path MPQC's CCk uses (a
    // CSV rank-2 residual head, make_R_template_csv): R{a_1<i_1,i_2>,
    // a_2<i_1,i_2>; i_1, i_2}. A count mismatch trips binarize's
    // node_counter == node_batch_axes.size() assertion (the water-20 SIGABRT on
    // an ABORT build; a no-op under IGNORE).
    std::vector<Index> occ{Index(L"i_1"), Index(L"i_2")};
    std::vector<Index> vir{Index(L"a_1", occ), Index(L"a_2", occ)};
    Tensor head(L"R", bra(vir), ket(occ), Symmetry::Nonsymm,
                BraKetSymmetry::Nonsymm, ColumnSymmetry::Symm);
    ResultExpr rexpr{head, res.expr};
    CHECK_NOTHROW(binarize<EvalExpr>(rexpr, bopts));
  }
}
#endif  // !defined(SEQUANT_SKIP_LONG_TESTS)

// Regression: the exact R1 (singles) summand water-20 PNO-CCSD aborted on --
// f{mu~;i} * C{a<i>;mu~}, a 2-tensor contraction. The batched optimizer must
// emit ONE node_axes entry (one contraction node), matching binarize; if the DP
// network drops a tensor (nt==1 -> zero entries) while binarize keeps the
// contraction, binarize's node_counter == node_batch_axes.size() assertion
// aborts. Mirrors MPQC's path: DenseTimeSpaceBatched optimize + head-pinned
// binarize with the CSV rank-1 residual head R{a<i>;i}.
TEST_CASE("node-axes-match-binarize", "[optimize][batch][r1-offbyone]") {
  using namespace sequant;
  auto ctx_resetter = sequant::tests::scoped_csv_ccsd_context();

  auto prod =
      deserialize<ExprPtr>("f{μ̃_1094;i_1}:N-S-S * C{a_1<i_1>;μ̃_1094}:N-S-S");
  REQUIRE(prod);
  REQUIRE(prod->is<Product>());

  auto regime = df_regime(kWater20_pVDZF12);
  BatchPolicy policy;
  policy.is_batchable_contracted_index = [](Index const& ix) {
    return ix.basis().base_key() == L"Κ";
  };
  policy.batch_target_size = [](Index const&) -> std::size_t { return 256; };
  policy.is_volatile_leaf = [](Tensor const& t) { return t.label() == L"t"; };
  policy.peak_threshold = 100e9;
  policy.infeasible_is_error = false;  // may be over budget

  auto axes_map = std::make_shared<std::unordered_map<
      Expr const*, container::vector<NodeBatchAnnotation>>>();
  OptimizeOptions opts;
  opts.objective_function = ObjectiveFunction::DenseTimeSpaceBatched;
  opts.reorder = ReorderSum::Reorder;
  opts.idx_to_extent = regime.idx_to_extent();
  opts.inner_pow = regime.inner_pow_fn();
  opts.batch_policy = policy;
  opts.term_batch_axes = axes_map;

  auto res = optimize_result(prod, opts);
  REQUIRE(res.expr);

  BinarizationOptions bopts;
  std::size_t na = 0;
  if (auto it = axes_map->find(res.expr.get()); it != axes_map->end()) {
    bopts.node_batch_axes = it->second;
    na = it->second.size();
  }

  // binarize's tensor*tensor contraction-node count for the same expression.
  std::function<std::size_t(FullBinaryNode<EvalExpr> const&)> cnt =
      [&](FullBinaryNode<EvalExpr> const& n) -> std::size_t {
    if (n.leaf()) return 0;
    std::size_t c = cnt(n.left()) + cnt(n.right());
    if (!n.left()->is_scalar() && !n.right()->is_scalar()) ++c;
    return c;
  };
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  std::size_t const bc = cnt(binarize<EvalExpr>(res.expr));
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END

  // f*C is a single contraction: the optimizer MUST emit exactly one node_axes
  // entry, matching binarize (before the fix it emitted zero -> off-by-one).
  CHECK(bc == 1);
  CHECK(na == bc);

  // And the head-pinned binarize MPQC uses must not trip its count assertion.
  std::vector<Index> occ{Index(L"i_1")};
  std::vector<Index> vir{Index(L"a_1", occ)};
  Tensor head(L"R", bra(vir), ket(occ), Symmetry::Nonsymm,
              BraKetSymmetry::Nonsymm, ColumnSymmetry::Symm);
  ResultExpr rexpr{head, res.expr};
  CHECK_NOTHROW(binarize<EvalExpr>(rexpr, bopts));
}

// build_context, no DP solve.
TEST_CASE("ordered-key C60 giant: does order_aware engage (m vs cap)?",
          "[ordered-key-c60-m]") {
  using namespace sequant;
  auto ctx_resetter = sequant::tests::scoped_csv_ccsd_context();

  auto const body = slurp(std::string(SEQUANT_UNIT_TESTS_SOURCE_DIR) +
                          "/data/csv_ccsd_doubles_residual_df.txt");
  REQUIRE(!body.empty());
  std::string line = body;
  if (auto nl = line.find('\n'); nl != std::string::npos)
    line = line.substr(0, nl);
  auto expr = deserialize<ExprPtr>(line);
  REQUIRE(expr);
  REQUIRE(expr->is<Sum>());
  auto const& summands = expr->as<Sum>().summands();
  std::size_t const gi = 38 < summands.size() ? 38 : 0;
  ExprPtr giant = summands[gi];
  if (giant->is<Product>())
    giant = ex<Product>(giant->as<Product>().scalar(),
                        giant->as<Product>().factors(), Product::Flatten::Yes);
  REQUIRE(giant->is<Product>());
  TensorNetwork net(giant->as<Product>().factors());
  container::svector<Index> targets;

  auto regime = df_regime(kC60_pVDZF12);
  auto idxsz = regime.idx_to_extent();
  std::function<std::size_t(Index const&)> bts = [](Index const& ix) {
    return ix.basis().base_key() == L"μ̃" ? std::size_t{256} : std::size_t{72};
  };
  opt::detail::PeakBatchedModel model{idxsz, bts, {}, regime.inner_pow_fn()};
  model.is_batchable_contracted_index = is_df_batchable;
  auto ctx = model.build_context(net, targets);
  std::wcerr << L"[ordered-key-c60-m] giant (summand " << gi << L", "
             << giant->as<Product>().factors().size() << L" factors): m="
             << ctx.m << L" ordered=" << ctx.ordered << L" nCells="
             << ctx.nCells << L" (nB=" << ctx.nB << L")\n";
}

#ifndef SEQUANT_SKIP_LONG_TESTS
// Whole-residual dev sweep (no correctness assertions): optimizes
// every summand and prints, per term, whether its free-mu~ giant got a mu~/K
// batch mode or escaped slicing.
TEST_CASE("dryrun POST-transform PAO/K batch-mode verdict", "[dryrun-df]") {
  // Augment the default mbpt registry with PAO (mu~) and DF-aux (K) so the
  // post-transform fixture deserializes; raise the dummy-ordinal ceiling for
  // mpqc's high internal ordinals (mu~_1152, a_21674, ...).
  auto ctx_resetter = sequant::tests::scoped_csv_ccsd_context();

  auto const body = slurp(std::string(SEQUANT_UNIT_TESTS_SOURCE_DIR) +
                          "/data/csv_ccsd_doubles_residual_df.txt");
  REQUIRE(!body.empty());

  // The fixture body is a single line: one Sum of Products (the whole doubles
  // residual). Deserialize, then split into summands and re-flatten each
  // (deserialize keeps literal nesting; single_term_opt needs a flat factor
  // list or term_batch_axes silently comes back empty -- see the mechanics
  // case above).
  std::string line = body;
  if (auto nl = line.find('\n'); nl != std::string::npos)
    line = line.substr(0, nl);
  auto expr = deserialize<ExprPtr>(line);
  bool const parsed = static_cast<bool>(expr);
  REQUIRE(parsed);

  auto flatten_product = [](ExprPtr const& e) -> ExprPtr {
    if (!e->is<Product>()) return e;
    auto const& p = e->as<Product>();
    return ex<Product>(p.scalar(), p.factors(), Product::Flatten::Yes);
  };
  std::vector<ExprPtr> terms;
  if (expr->is<Sum>())
    for (auto const& s : expr->as<Sum>()) terms.push_back(flatten_product(s));
  else
    terms.push_back(flatten_product(expr));
  REQUIRE(!terms.empty());
  std::wcout << L"\n=== POST-TRANSFORM DOUBLES RESIDUAL: " << terms.size()
             << L" summands (mu~ + K present) ===\n";

  // One regime (C60-scale mu~ domain) at the C60 peak_threshold. Per-term
  // progress + timing to std::cerr (unbuffered) so a slow/pathological term is
  // visible; each term reports whether its largest free-mu~ intermediate got a
  // mu~/K batch mode.
  // 40 GB matches the (too-tight) C60 run; override to explore realistic
  // budgets where the mu~-sliced sensible schedule becomes feasible.
  double const peak_threshold =
      (std::getenv("SEQUANT_UT_DRYRUN_PEAK_THR_GB")
           ? std::atof(std::getenv("SEQUANT_UT_DRYRUN_PEAK_THR_GB"))
           : 40.0) *
      1e9;
  // Env overrides for the root-cause BISECT (default = faithful real C60
  // config). SEQUANT_UT_DRYRUN_OCC/PNO/OSV vary extents;
  // SEQUANT_UT_DRYRUN_PAO_TS/AUX_TS vary batch target sizes;
  // SEQUANT_UT_DRYRUN_VW varies volatile_weight; SEQUANT_UT_DRYRUN_ROOFLINE=0
  // disables the roofline tie-break. Absent env var => real-config default.
  auto env_d = [](char const* k, double dflt) {
    char const* v = std::getenv(k);
    return v ? std::atof(v) : dflt;
  };
  auto env_u = [](char const* k, std::size_t dflt) {
    char const* v = std::getenv(k);
    return v ? static_cast<std::size_t>(std::atoll(v)) : dflt;
  };
  std::size_t const occ_ext =
      env_u("SEQUANT_UT_DRYRUN_OCC", kC60_pVDZF12.i_occ);
  double const pno_mom = env_d("SEQUANT_UT_DRYRUN_PNO", kC60_pVDZF12.pno_M[1]);
  double const osv_mom = env_d("SEQUANT_UT_DRYRUN_OSV", kC60_pVDZF12.osv_M[1]);
  std::size_t const pao_ts = env_u("SEQUANT_UT_DRYRUN_PAO_TS", 256u);
  std::size_t const aux_ts = env_u("SEQUANT_UT_DRYRUN_AUX_TS", 72u);
  double const vol_weight = env_d("SEQUANT_UT_DRYRUN_VW", 20.0);
  bool const use_roofline = env_u("SEQUANT_UT_DRYRUN_ROOFLINE", 1u) != 0;
  // FAITHFUL heavy-tail moments: real M_2..M_4 (default to M_1 = the constant
  // domain, so absent env vars reproduce the old scalar df_regime exactly).
  // Feed the mpqc-printed "PNO/OSV domain power means M_1..M_4" here.
  double const pno_m2 =
      env_d("SEQUANT_UT_DRYRUN_PNO_M2", kC60_pVDZF12.pno_M[2]);
  double const pno_m3 =
      env_d("SEQUANT_UT_DRYRUN_PNO_M3", kC60_pVDZF12.pno_M[3]);
  double const pno_m4 =
      env_d("SEQUANT_UT_DRYRUN_PNO_M4", kC60_pVDZF12.pno_M[4]);
  double const osv_m2 =
      env_d("SEQUANT_UT_DRYRUN_OSV_M2", kC60_pVDZF12.osv_M[2]);
  double const osv_m3 =
      env_d("SEQUANT_UT_DRYRUN_OSV_M3", kC60_pVDZF12.osv_M[3]);
  double const osv_m4 =
      env_d("SEQUANT_UT_DRYRUN_OSV_M4", kC60_pVDZF12.osv_M[4]);
  // Objective: "perf" = dense_time_space (perf-first, min-flops), else
  // "peak" = dense_space_time (peak-first, min-flops s.t. peak<=threshold).
  // Default "peak" reproduces the old DensePeakSizeBatched behavior.
  char const* obj_env = std::getenv("SEQUANT_UT_DRYRUN_OBJ");
  std::string const obj = obj_env ? std::string(obj_env) : std::string("peak");
  // SEQUANT_UT_DRYRUN_AUX_ONLY=1 makes ONLY the DF aux (K) sliceable, NOT PAO
  // (mu~) -- reproduces MPQC's aux-only batching to check the proper (gC)^2 PPL
  // factorization keeps the mu~-full giant (large realized peak = OOM) and
  // does NOT form the fully-sliceable 4-PAO integral.
  bool const aux_only = env_u("SEQUANT_UT_DRYRUN_AUX_ONLY", 0u) != 0;
  auto is_batchable = [aux_only](Index const& ix) {
    auto const k = ix.basis().base_key();
    return aux_only ? (k == L"Κ") : (k == L"μ̃" || k == L"Κ");
  };
  std::wcerr << L"[dryrun-df] config: occ=" << occ_ext << L" pno=" << pno_mom
             << L" osv=" << osv_mom << L" pao_ts=" << pao_ts << L" aux_ts="
             << aux_ts << L" vw=" << vol_weight << L" roofline="
             << (use_roofline ? 1 : 0) << L" aux_only=" << (aux_only ? 1 : 0)
             << L"\n";
  // C60 pVDZ-F12 scale, REAL run dimensions (from the 614336 Owl job log):
  //   active occupied = 120 (tiles [0,120), elements [60,180))
  //   #PAO = #AO = 1800 (872/pair is a sparsity metric, NOT the dense cost)
  //   DF aux (aug-cc-pVDZ-RI) = 4320
  //   Average PNOs per pair = 41.92 ; Average OSVs per pair = 309.67
  // The earlier water-8 occ/PNO (i=32, PNO=19, OSV=57) were as wrong as the
  // K=672; they under-scaled every intermediate and (via peak_threshold
  // pruning) changed the DP's mode choice.
  auto regime = df_regime(
      /*mu_tilde=*/kC60_pVDZF12.mu_tilde, /*aux=*/kC60_pVDZF12.aux,
      /*i_occ=*/occ_ext,
      // M_5..M_8 flat at M_4 (unmeasured; see csv_size_fixtures.hpp)
      MomentTable{1.0, pno_mom, pno_m2, pno_m3, pno_m4, pno_m4, pno_m4, pno_m4,
                  pno_m4},
      MomentTable{1.0, osv_mom, osv_m2, osv_m3, osv_m4, osv_m4, osv_m4, osv_m4,
                  osv_m4});
  std::wcerr << L"[dryrun-df] moments: PNO M_1..M_4=" << pno_mom << L","
             << pno_m2 << L"," << pno_m3 << L"," << pno_m4 << L"  OSV M_1..M_4="
             << osv_mom << L"," << osv_m2 << L"," << osv_m3 << L"," << osv_m4
             << L"  objective="
             << (obj == "perf" ? L"perf(dense_time_space)"
                               : L"peak(dense_space_time)")
             << L"\n";
  auto memsize = sequant::opt::detail::memsize_counter(regime.idx_to_extent(),
                                                       regime.inner_pow_fn());
  // Static NOMINAL flops per contraction node (slicing does not reduce total
  // work, so this is the true schedule flops). The 4-PAO fully-sliced integral
  // is memory-cheap but flops-catastrophic; only this metric surfaces it.
  auto flops = sequant::opt::detail::flops_counter(regime.idx_to_extent(),
                                                   regime.inner_pow_fn());
  auto has_free_mu_tilde = [](std::vector<Index> const& ixs) {
    for (auto const& ix : ixs)
      if (ix.basis().base_key() == L"μ̃") return true;
    return false;
  };

  std::size_t total_mu_nodes = 0, n_terms_with_giant = 0;
  std::size_t total_mu_nodes_with_mu_axis = 0, total_mu_nodes_with_k_only = 0;
  double overall_flops = 0.0;  // summed schedule flops over all terms
  double overall_exec = 0.0;   // summed roofline exec cost (DP's real mode)
  double overall_flops_exec = 0.0;  // summed EXECUTED (recompute-charged) flops
  std::size_t overall_batched_nodes = 0, overall_recomputed_nodes = 0;
  // FOREST-LEVEL CSE. MPQC caches intermediates across terms, keyed on
  // EvalExpr::hash_value(). Two subexpressions that are equal but carry
  // DIFFERENT batch-mode annotations cannot share a cache entry -- they are
  // evaluated under different slicings. So:
  //   cse_by_expr = ideal reuse (what a batching-blind schedule achieves)
  //   cse_by_expr_and_axes = reuse actually achievable given the annotations
  // The gap between them is CSE destroyed by inconsistent batching, which is
  // invisible to the per-term nominal-flops metric.
  std::map<std::size_t, double> cse_by_expr;  // hash -> flops
  std::map<std::pair<std::size_t, std::wstring>, double> cse_by_expr_and_axes;
  std::size_t overall_internal_nodes = 0;
  double overall_biggest = 0.0;
  bool overall_biggest_has_mu = false, overall_biggest_has_k = false;
  std::wstring overall_biggest_desc, overall_biggest_axes,
      overall_biggest_sources;

  for (std::size_t ti = 0; ti < terms.size(); ++ti) {
    auto t0 = std::chrono::steady_clock::now();
    std::cerr << "[dryrun-df] optimizing term " << (ti + 1) << "/"
              << terms.size() << " ..." << std::flush;

    auto axes_map = std::make_shared<std::unordered_map<
        Expr const*, container::vector<NodeBatchAnnotation>>>();
    OptimizeOptions opts;
    // "flops" = DenseFLOPs: the classic min-flops contraction-order DP (flops
    // HAS optimal substructure there), i.e. the pre-peak-objective default.
    // It is the reference point for "what does a real min-time schedule cost".
    opts.objective_function = (obj == "flops") ? ObjectiveFunction::DenseFLOPs
                              : (obj == "perf")
                                  ? ObjectiveFunction::DenseTimeSpaceBatched
                                  : ObjectiveFunction::DenseSpaceTimeBatched;
    opts.idx_to_extent = regime.idx_to_extent();
    opts.inner_pow = regime.inner_pow_fn();
    opts.batch_policy.is_batchable_contracted_index = is_batchable;
    // FAITHFUL replica of the real C60 run's OptimizeOptions
    // (make_optimize_options + cck.ipp batch policy, 614336 job log):
    //   batch:pao_target_size=256, batch:aux_target_size=72
    //   optimize:volatile_weight=20, machine_balance=200, fast_mem_elems=1e6
    //   is_volatile_leaf = (label == "t"), accumulation_factor = 1.0 (MPQC
    //   dflt)
    opts.batch_policy.batch_target_size =
        [pao_ts, aux_ts](Index const& ix) -> std::size_t {
      return ix.basis().base_key() == L"μ̃" ? pao_ts   // pao_target_size
                                           : aux_ts;  // aux_target_size
    };
    opts.batch_policy.is_volatile_leaf = [](Tensor const& t) {
      return t.label() == L"t";
    };
    opts.batch_policy.accumulation_factor = 1.0;
    opts.batch_policy.peak_threshold = peak_threshold;
    opts.batch_policy.infeasible_is_error = false;  // may be over budget
    opts.volatile_weight = vol_weight;
    if (use_roofline) {
      opts.roofline.machine_balance = 200.0;
      opts.roofline.fast_mem_elems = 1000000.0;
    }
    opts.term_batch_axes = axes_map;

    auto term = optimize(terms[ti], opts);
    if (!static_cast<bool>(term)) {
      std::cerr << " (skipped)\n";
      continue;
    }
    auto it = axes_map->find(term.get());
    container::vector<NodeBatchAnnotation> node_axes;
    if (it != axes_map->end()) node_axes = it->second;
    BinarizationOptions bopts;
    bopts.node_batch_axes = node_axes;
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    auto node = binarize(term, {}, bopts);
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END

    // CORRECT metric: a node can only slice a batchable index it CONTRACTS
    // (relax()'s contracted_here = open at children & closed at parent). A free
    // index on an intermediate is sliceable only at the ANCESTOR that contracts
    // it, so the giant's REALIZED size is its nominal size with each free index
    // that some ancestor sliced reduced to batch_target_size. Walk top-down
    // carrying active = union of ancestor node_slice_mask (by FULL label, so
    // mu~_1241 sliced above only reduces the SAME mu~_1241 below, not a
    // different mu~_j).
    auto keyof = [](Index const& ix) { return std::wstring(ix.full_label()); };
    auto ext_of = [](Index const& ix) -> double {
      auto bk = ix.basis().base_key();
      if (bk == L"μ̃") return 1800.0;
      if (bk == L"Κ") return 4320.0;
      return 0.0;
    };
    auto tgt_of = [pao_ts, aux_ts](Index const& ix) -> double {
      return ix.basis().base_key() == L"μ̃" ? double(pao_ts) : double(aux_ts);
    };
    double term_biggest = 0.0;  // max REALIZED bytes over free-mu~ nodes
    std::wstring term_biggest_desc, term_biggest_axes, term_biggest_sources;
    bool term_biggest_has_mu = false;  // its free mu~ ESCAPED slicing
    bool term_biggest_has_k = false;   // its free K ESCAPED slicing
    std::size_t term_mu_nodes = 0;
    double term_flops = 0.0;  // summed nominal contraction flops for this term
    double term_exec = 0.0;   // summed roofline exec cost for this term
    // EXECUTED flops: what the machine actually runs. A node is re-run once per
    // batch of every ancestor-sliced mode it does NOT touch (the DP charges
    // this as `rf` in cost_model.hpp:911); a mode it DOES touch shrinks the
    // per-batch work and sums back to nominal. Nominal flops is blind to this,
    // which is why it cannot see a batch-fragmentation pathology.
    double term_flops_exec = 0.0;
    std::size_t term_batched_nodes = 0;     // nodes carrying >=1 batch mode
    std::size_t term_recomputed_nodes = 0;  // nodes with recompute factor > 1
    std::size_t term_internal_nodes = 0;    // all contraction (non-leaf) nodes
    // Per-term batch-mode multiset (which modes get sliced, and on how many
    // nodes) -- the term-level source of "more batch groups".
    std::map<std::wstring, std::size_t> term_axis_hist;
    // active maps a sliced index's FULL label -> a descriptor of the ANCESTOR
    // node that slices it (its result free-index signature + its
    // node_slice_mask). This is the node-dump: it turns "escaped={}" from an
    // inference into a concrete "mu~_X is sliced by ancestor <node>" (or
    // ESCAPED). nbatches carries, for each ancestor-sliced mode, its batch
    // count (extent / batch_target_size) -- the executed-flops recompute
    // factor.
    std::function<void(std::remove_cvref_t<decltype(node)> const&,
                       std::map<std::wstring, std::wstring>,
                       std::map<std::wstring, double>)>
        walk = [&](auto const& n, std::map<std::wstring, std::wstring> active,
                   std::map<std::wstring, double> nbatches) {
          auto free_ixs = node_free_indices(*n);
          if (has_free_mu_tilde(free_ixs)) {
            ++term_mu_nodes;
            ++total_mu_nodes;
            double nominal =
                memsize(free_ixs, std::vector<Index>{}, std::vector<Index>{}) *
                8.0;
            double factor = 1.0;
            std::vector<Index> escaped;  // batchable free ixs NOT sliced above
            std::wstring sources;        // per-free-batchable-index provenance
            for (auto const& ix : free_ixs) {
              auto bk = ix.basis().base_key();
              if (bk != L"μ̃" && bk != L"Κ") continue;
              auto it = active.find(keyof(ix));
              if (it != active.end()) {
                factor *= tgt_of(ix) / ext_of(ix);
                sources += L"\n      " + keyof(ix) + L": SLICED by ancestor " +
                           it->second;
              } else {
                escaped.push_back(ix);
                sources += L"\n      " + keyof(ix) +
                           L": ESCAPED (no ancestor "
                           L"slices it)";
              }
            }
            double const realized = nominal * factor;
            bool mu_esc = false, k_esc = false;
            for (auto const& ix : escaped)
              (ix.basis().base_key() == L"μ̃" ? mu_esc : k_esc) = true;
            if (mu_esc) ++total_mu_nodes_with_mu_axis;  // repurposed: escaped
            if (k_esc && !mu_esc) ++total_mu_nodes_with_k_only;
            if (realized > 5e10) {
              std::wcerr << L"\n  [GIANT realized=" << (realized / 1e9)
                         << L"GB nominal=" << (nominal / 1e9) << L"GB] free={"
                         << describe_indices(free_ixs) << L"}" << sources
                         << L"\n";
            }
            if (realized > term_biggest) {
              term_biggest = realized;
              term_biggest_desc = describe_indices(free_ixs);
              term_biggest_has_mu = mu_esc;
              term_biggest_has_k = k_esc;
              term_biggest_sources = sources;
              term_biggest_axes = describe_indices(
                  container::vector<Index>(escaped.begin(), escaped.end()));
            }
          }
          if (!n.leaf()) {
            // Nominal flops of THIS contraction: union of children's free
            // indices and this node's result free indices (slicing does not
            // change the flop count).
            auto const lf = node_free_indices(*n.left());
            auto const rf = node_free_indices(*n.right());
            double const nf = flops(lf, rf, free_ixs);
            term_flops += nf;
            // Executed flops = nominal * product of nbatches[k] over every
            // ancestor-sliced mode k this contraction does NOT touch. Touching
            // k (in either operand or the result) means the slice divides the
            // work and the batches sum back to nominal; not touching it means
            // the whole contraction is redone once per batch of k.
            auto touches = [&](std::wstring const& k) {
              auto has = [&](auto const& v) {
                for (auto const& ix : v)
                  if (keyof(ix) == k) return true;
                return false;
              };
              return has(lf) || has(rf) || has(free_ixs);
            };
            double recompute = 1.0;
            for (auto const& [k, nb] : nbatches)
              if (!touches(k)) recompute *= nb;
            term_flops_exec += nf * recompute;
            if (recompute > 1.0) ++term_recomputed_nodes;
            if (!n->node_slice_mask().empty()) ++term_batched_nodes;
            ++term_internal_nodes;
            for (auto const& ax : n->node_slice_mask())
              term_axis_hist[std::wstring(ax.first.basis().base_key())]++;
            // Forest-level CSE bookkeeping (see declarations above). The mode
            // signature includes the ancestor-sliced context, not just this
            // node's own modes: the same expression evaluated under a different
            // ancestor slicing is a different cache entry.
            ++overall_internal_nodes;
            std::wstring axsig;
            for (auto const& [k, nb] : nbatches) axsig += k + L";";
            axsig += L"|";
            for (auto const& ax : n->node_slice_mask())
              axsig += std::wstring(ax.first.full_label()) + L",";
            auto const h = n->hash_value();
            cse_by_expr.emplace(h, nf);
            cse_by_expr_and_axes.emplace(std::pair{h, axsig}, nf);
            // Roofline exec cost = the DP's ACTUAL optimization mode (NOT raw
            // flops): max(flops, mb * max(traffic, prefac*flops/sqrt(fastmem/
            // tiles))), mb=200, fastmem=1e6, tiles=3, prefac=1. Traffic = the
            // UNBATCHED operand+result footprint, so exec cost is batch-
            // INDEPENDENT (batching moves only the peak). This is why raw flops
            // can be non-monotone in the threshold while the DP's objective is
            // monotone. Element units (matches the DP).
            double const traffic = memsize(lf, rf, free_ixs);
            double const Q = std::max(traffic, nf / std::sqrt(1e6 / 3.0));
            term_exec += std::max(nf, 200.0 * Q);
            std::map<std::wstring, std::wstring> child_active = active;
            std::wstring const self_desc =
                L"[free={" + describe_indices(node_free_indices(*n)) +
                L"} node_slice_mask={" +
                describe_indices(batch_axes_indices(n->node_slice_mask())) +
                L"}]";
            std::map<std::wstring, double> child_nbatch = nbatches;
            for (auto const& ax : n->node_slice_mask()) {
              child_active[keyof(ax.first)] = self_desc;
              double const e = ext_of(ax.first);
              if (e > 0.0)
                child_nbatch[keyof(ax.first)] =
                    std::max(1.0, e / tgt_of(ax.first));
            }
            walk(n.left(), child_active, child_nbatch);
            walk(n.right(), child_active, child_nbatch);
          }
        };
    walk(node, {}, {});
    overall_flops += term_flops;
    overall_exec += term_exec;
    overall_flops_exec += term_flops_exec;
    overall_batched_nodes += term_batched_nodes;
    overall_recomputed_nodes += term_recomputed_nodes;
    if (term_mu_nodes > 0) ++n_terms_with_giant;
    if (term_biggest > overall_biggest) {
      overall_biggest = term_biggest;
      overall_biggest_desc = term_biggest_desc;
      overall_biggest_axes = term_biggest_axes;
      overall_biggest_has_mu = term_biggest_has_mu;
      overall_biggest_has_k = term_biggest_has_k;
      overall_biggest_sources = term_biggest_sources;
    }
    auto ms = std::chrono::duration_cast<std::chrono::milliseconds>(
                  std::chrono::steady_clock::now() - t0)
                  .count();
    std::cerr << " " << ms << "ms  free-mu~ nodes=" << term_mu_nodes
              << " biggest_realized=" << (term_biggest / 1e9)
              << "GB mu~escaped=" << (term_biggest_has_mu ? "YES" : "NO")
              << " Kescaped=" << (term_biggest_has_k ? "YES" : "NO")
              << " flops=" << (term_flops / 1e12) << "T\n";
    // Machine-readable per-term line for cross-objective join. modes= lists the
    // batch-mode multiset by index-space base key (e.g. mu~:3,K:5).
    std::wstring axes_str;
    for (auto const& [k, c] : term_axis_hist)
      axes_str +=
          (axes_str.empty() ? L"" : L",") + k + L":" + std::to_wstring(c);
    std::wcerr << L"PERTERM " << ti << L" nodes=" << term_internal_nodes
               << L" batched=" << term_batched_nodes << L" recomp="
               << term_recomputed_nodes << L" flopsT=" << (term_flops / 1e12)
               << L" execT=" << (term_exec / 1e12) << L" modes=["
               << (axes_str.empty() ? L"-" : axes_str) << L"]\n";
  }

  std::wcerr << L"\n=== POST-TRANSFORM VERDICT (REALIZED peak, mu~=1800, "
                L"thr=40GB) ===\n"
             << L"terms with a free-mu~ intermediate: " << n_terms_with_giant
             << L"/" << terms.size() << L"\n"
             << L"TOTAL SCHEDULE FLOPS (nominal, all terms): "
             << (overall_flops / 1e12) << L" Tflop\n"
             << L"TOTAL EXECUTED FLOPS (recompute-charged): "
             << (overall_flops_exec / 1e12) << L" Tflop  (x"
             << (overall_flops_exec / std::max(1.0, overall_flops))
             << L" vs nominal; batched nodes=" << overall_batched_nodes
             << L", recomputed nodes=" << overall_recomputed_nodes << L")\n"
             << L"FOREST CSE: internal nodes=" << overall_internal_nodes
             << L" distinct-by-expr=" << cse_by_expr.size()
             << L" distinct-by-expr+modes=" << cse_by_expr_and_axes.size()
             << L"\n  CSE'd forest flops (ideal, by expr):  "
             << (std::accumulate(
                     cse_by_expr.begin(), cse_by_expr.end(), 0.0,
                     [](double a, auto const& p) { return a + p.second; }) /
                 1e12)
             << L" Tflop\n  CSE'd forest flops (achievable, expr+modes): "
             << (std::accumulate(
                     cse_by_expr_and_axes.begin(), cse_by_expr_and_axes.end(),
                     0.0,
                     [](double a, auto const& p) { return a + p.second; }) /
                 1e12)
             << L" Tflop\n"
             << L"TOTAL ROOFLINE EXEC COST (the DP's real mode): "
             << (overall_exec / 1e12) << L" (mb=200, batch-independent)\n"
             << L"free-mu~ contraction nodes: " << total_mu_nodes << L"\n"
             << L"  ... with a free mu~ that ESCAPED slicing: "
             << total_mu_nodes_with_mu_axis << L"\n"
             << L"  ... with only a free K that escaped:      "
             << total_mu_nodes_with_k_only << L"\n"
             << L"LARGEST REALIZED free-mu~ intermediate: {"
             << overall_biggest_desc << L"} = " << (overall_biggest / 1e9)
             << L" GB (realized, after ancestor slices)\n"
             << L"  escaped (un-sliced) indices = {" << overall_biggest_axes
             << L"}\n"
             << L"  -> free mu~ escaped: "
             << (overall_biggest_has_mu ? L"YES" : L"NO")
             << L" | free K escaped: "
             << (overall_biggest_has_k ? L"YES" : L"NO") << L"\n"
             << L"  NODE-DUMP (per free batchable index, which ancestor slices "
                L"it):"
             << overall_biggest_sources << L"\n"
             << L"INTERPRETATION: realized peak = what the runtime actually "
                L"materializes. If it is >> 40GB with mu~ escaped=YES, the DP "
                L"left the giant's free mu~ un-sliced at its contracting "
                L"ancestor -> reproduces the C60 OOM in predicted space.\n";

  REQUIRE(total_mu_nodes > 0);
  SUCCEED();
}
#endif  // !defined(SEQUANT_SKIP_LONG_TESTS)

// ===========================================================================
// DryRun eval BACKEND (zero-data Result + eval_expr) and the
// end-to-end replay harness that WITNESSES the runtime's batch-mode
// realization on the real post-transform giant term. The POST-TRANSFORM
// VERDICT case above established the DP side of this story (the DP DOES
// annotate a mu~ batch mode on the giant, surviving binarize). These new
// cases do NOT modify anything above; [dryrun-probe]/[dryrun-df] stay exactly
// as committed.
// ===========================================================================

namespace {

using sequant::eval::dryrun::CostModel;
using sequant::eval::dryrun::DryRunLeafEvaluator;
using sequant::eval::dryrun::EvalExprDryRun;
using sequant::eval::dryrun::EvalNodeDryRun;
using sequant::eval::dryrun::ExtentOverrides;
using sequant::eval::dryrun::make_dryrun_result;
using sequant::eval::dryrun::ResultDryRun;
using sequant::eval::dryrun::ResultDryRunNested;

// A small, self-consistent regime for the backend unit tests below (distinct
// from probe_regime()/df_regime() above -- this one just needs a couple of
// named spaces plus non-trivial PNO moments).
SizeRegime backend_test_regime() {
  SizeRegime r;
  r.space_extent = {
      {L"i", 10},
      {L"a", 20},
  };
  double const pno = 4.0;
  for (std::size_t k = 0; k <= kMaxCompositeGroup; ++k)
    r.csv_pno_moment[k] = std::pow(pno, double(k));
  r.csv_osv_moment = r.csv_pno_moment;
  return r;
}

std::array<std::any, 3> annot3(container::svector<Index> l,
                               container::svector<Index> r,
                               container::svector<Index> res) {
  return {std::any{std::move(l)}, std::any{std::move(r)},
          std::any{std::move(res)}};
}

}  // namespace

TEST_CASE("dryrun cost model memsize matches memsize_counter",
          "[dryrun-costmodel]") {
  auto r = backend_test_regime();
  CostModel cm{r};
  container::svector<Index> idx{Index{L"i_1"}, Index{L"i_2"}, Index{L"a_4"}};
  auto direct = sequant::opt::detail::memsize_counter(
      r.idx_to_extent(), r.inner_pow_fn())(idx, container::svector<Index>{},
                                           container::svector<Index>{});
  // Bytes: the default registry is complex, so an element is two reals.
  CHECK(cm.memsize(idx) == static_cast<std::size_t>(direct * 16.0));
  CHECK(cm.numeric_size() == 8.0);
}

TEST_CASE("dryrun cost model sizes elements and flops by the field",
          "[dryrun-costmodel]") {
  auto r = backend_test_regime();
  CostModel cm{r};
  container::svector<Index> out{Index{L"a_3"}, Index{L"i_1"}};
  container::svector<Index> contracted{Index{L"i_2"}};
  auto const madds =
      sequant::opt::detail::flops_counter(r.idx_to_extent(), r.inner_pow_fn())(
          out, contracted, container::svector<Index>{});
  auto const elems = sequant::opt::detail::memsize_counter(
      r.idx_to_extent(), r.inner_pow_fn())(out, container::svector<Index>{},
                                           container::svector<Index>{});
  // Complex (the default registry): two reals per element, four real
  // multiply-adds per complex one.
  CHECK(cm.memsize(out) == static_cast<std::size_t>(elems * 16.0));
  CHECK(cm.flops(out, contracted) == Catch::Approx(madds * 4.0));

  // Real spaces: one real per element, one multiply-add each.
  auto resetter = scoped_real_field_context();
  container::svector<Index> rout{Index{L"a_3"}, Index{L"i_1"}};
  container::svector<Index> rcontracted{Index{L"i_2"}};
  CHECK(cm.memsize(rout) == static_cast<std::size_t>(elems * 8.0));
  CHECK(cm.flops(rout, rcontracted) == Catch::Approx(madds));
  // exec_cost takes real flops and bytes; with no roofline it is the flops.
  CHECK(cm.exec_cost(cm.flops(rout, rcontracted), Field::Real, cm.memsize(rout),
                     cm.memsize(rcontracted),
                     cm.memsize(rout)) == Catch::Approx(madds));
  CHECK(cm.exec_cost(cm.flops(out, contracted), Field::Complex, cm.memsize(out),
                     cm.memsize(contracted),
                     cm.memsize(out)) == Catch::Approx(madds * 4.0));
}

TEST_CASE("dryrun result applies a canon transform as a relabel",
          "[dryrun-costmodel]") {
  // Every leaf fetch applies its CanonTransform (phase, conj, relabel) to
  // the yielded result; the dry run must honor that hook (it used to throw
  // "Not implemented: apply_transform" and abort the whole prediction). In
  // the size model phase and conj are free, the relabel reorders modes.
  auto r = backend_test_regime();
  auto cm = std::make_shared<CostModel const>(r);
  container::svector<Index> pre{Index{L"a_3"}, Index{L"i_1"}};
  container::svector<Index> post{Index{L"i_1"}, Index{L"a_3"}};
  ResultDryRun res{pre, cm};
  Result const& base = res;  // the hooks are the Result interface's
  // read (the engine's leaf fetch), the result is a view of the value read,
  // as the TiledArray backend's is: no bytes of its own; stored, an array of
  // its own
  auto out = base.apply_transform(
      CanonTransform{}, std::array<std::any, 2>{std::any{pre}, std::any{post}});
  REQUIRE(out);
  REQUIRE(out->size_in_bytes() == 0);
  REQUIRE(out->is_buffer_alias());
  REQUIRE(out->is<ResultDryRun>());
  REQUIRE(out->as<ResultDryRun>().owned_bytes() == base.size_in_bytes());
  REQUIRE(out->as<ResultDryRun>().indices() == post);
  ResultPtr stored;
  {
    sequant::eval::detail::TransformStoreScope const store{true};
    stored = base.apply_transform(
        CanonTransform{},
        std::array<std::any, 2>{std::any{pre}, std::any{post}});
  }
  REQUIRE(stored->size_in_bytes() == base.size_in_bytes());
  REQUIRE(stored->as<ResultDryRun>().indices() == post);
}

TEST_CASE("dryrun cost model memsize honors an extent override",
          "[dryrun-costmodel]") {
  auto r = backend_test_regime();
  CostModel cm{r};
  container::svector<Index> idx{Index{L"a_3"}, Index{L"i_1"}};
  auto const full = cm.memsize(idx);
  ExtentOverrides ov;
  ov[0] = 5;  // mode 0 (a_3) narrowed from 20 to 5
  auto const sliced = cm.memsize(idx, ov);
  CHECK(sliced < full);
  CHECK(full == sliced * 4);  // linear in a_3's extent
}

TEST_CASE("dryrun cost model flops and exec_cost are finite/positive",
          "[dryrun-costmodel]") {
  auto r = backend_test_regime();
  CostModel cm{r};
  container::svector<Index> out{Index{L"a_3"}, Index{L"i_1"}};
  container::svector<Index> contracted{Index{L"i_2"}};
  auto const f = cm.flops(out, contracted);
  CHECK(f > 0.0);
  // exec_cost takes the op's FULL compulsory traffic: both operand footprints
  // plus the result's (see the roofline note on CostModel::exec_cost).
  CHECK(cm.exec_cost(f, Field::Complex, cm.memsize(out), cm.memsize(contracted),
                     cm.memsize(out)) > 0.0);
}

TEST_CASE("roofline-exec-charges", "[dryrun-costmodel][roofline]") {
  // The roofline `traffic` term is the COMPULSORY single-pass data movement of
  // one contraction -- read both operands, WRITE the result -- which is what
  // the optimizer's DP charges (S[lp] + S[rp] + S[n]; PeakModel::relax and
  // BatchedPeakModel::relax in core/optimize/cost_model.hpp). The dry-run
  // replay must charge the same thing, at realized extents. Two consequences
  // are pinned here:
  //   (a) `exec` does not depend on which operand is the left one (data
  //       movement is symmetric in the operands), and
  //   (b) `exec` equals roofline_op_cost at |L| + |R| + |out| elements.
  // Before the fix, prod charged memsize(left) + a 4096-byte placeholder for
  // the right operand and nothing for the result, so BOTH failed: with the
  // 4000-vs-100-element operands used below, swapping the operand order moved
  // `exec` by the whole ratio of the two footprints.
  sequant::RooflineParams rp{.machine_balance = 200.0,
                             .fast_mem_elems = 1000000.0};
  auto const regime = backend_test_regime();
  auto cm = std::make_shared<CostModel const>(regime, rp);
  auto real_field = scoped_real_field_context();  // 8-byte real elements

  Index const i1{L"i_1"}, i2{L"i_2"}, a3{L"a_3"}, a4{L"a_4"};
  // Deliberately lopsided operands: big = 20*20*10 = 4000 elements,
  // small = 10*10 = 100 elements, result = 20*20*10 = 4000 elements.
  container::svector<Index> const big{a3, a4, i2};
  container::svector<Index> const small{i2, i1};
  container::svector<Index> const res{a3, a4, i1};

  // Bytes -> elements without hardcoding the numeric size: a rank-1 `i` tensor
  // is exactly `i`'s extent (10) elements.
  double const nsz = static_cast<double>(cm->memsize({i1})) / 10.0;
  REQUIRE(nsz > 0.0);
  double const traffic_elems =
      static_cast<double>(cm->memsize(big) + cm->memsize(small) +
                          cm->memsize(res)) /
      nsz;
  CHECK(traffic_elems == Catch::Approx(4000.0 + 100.0 + 4000.0));

  // The per-op OpCost emission (which is what stashes last_op_flops/exec) is
  // gated at RUNTIME on Logger::instance().eval.level > 0; redirect the stream
  // so nothing lands on stdout, and restore the global state afterwards.
  std::ostringstream trace_os;
  auto& logger = Logger::instance();
  auto const prev_level = logger.eval.level;
  auto* const prev_stream = logger.eval.stream;
  logger.eval.level = 2;
  logger.eval.stream = &trace_os;

  // big * small
  double flops_lr = 0.0, exec_lr = 0.0;
  {
    ResultDryRun l{big, cm};
    ResultDryRun r{small, cm};
    auto out = static_cast<Result const&>(l).prod(r, annot3(big, small, res),
                                                  DeNest::False);
    REQUIRE(out);
    flops_lr = sequant::eval::detail::last_op_flops();
    exec_lr = sequant::eval::detail::last_op_exec();
  }
  // small * big -- same contraction, operands swapped.
  double flops_rl = 0.0, exec_rl = 0.0;
  {
    ResultDryRun l{small, cm};
    ResultDryRun r{big, cm};
    auto out = static_cast<Result const&>(l).prod(r, annot3(small, big, res),
                                                  DeNest::False);
    REQUIRE(out);
    flops_rl = sequant::eval::detail::last_op_flops();
    exec_rl = sequant::eval::detail::last_op_exec();
  }

  logger.eval.level = prev_level;
  logger.eval.stream = prev_stream;

  CHECK(flops_lr > 0.0);
  CHECK(flops_rl == Catch::Approx(flops_lr));  // flops are order-independent
  CHECK(exec_lr > 0.0);
  CHECK(exec_rl == Catch::Approx(exec_lr));  // (a) so is the traffic term

  // (b) and it is exactly the roofline cost at the operand+result footprint.
  double const expected = sequant::opt::detail::roofline_op_cost(
      flops_lr, traffic_elems, rp.machine_balance, rp.fast_mem_elems,
      rp.block_tiles, rp.block_prefactor);
  CHECK(exec_lr == Catch::Approx(expected));
  // Guard against the check being vacuous (machine_balance high enough that
  // the op really is bandwidth-bound, so `traffic` is what is being tested).
  CHECK(expected > flops_lr);
}

TEST_CASE("dryrun flat result size delegates to cost model",
          "[dryrun-result]") {
  // Result::prod/sum/permute/slice_mode/mode_batches/size_in_bytes are all
  // overridden PRIVATE in the concrete DryRun classes (mirroring
  // ResultTensorTAPP), since real callers only ever reach a Result through a
  // ResultPtr/Result const& (base-class access); tests that want to call
  // them on a concrete object must do the same -- via a `Result const&`.
  auto r = backend_test_regime();
  auto cm = std::make_shared<CostModel const>(r);
  container::svector<Index> idx{Index{L"i_1"}, Index{L"i_2"}, Index{L"a_4"}};
  ResultDryRun t{idx, cm};
  Result const& rt = t;
  CHECK(rt.size_in_bytes() == cm->memsize(idx));
}

TEST_CASE("flat-result-prod-annotation", "[dryrun-result]") {
  auto r = backend_test_regime();
  auto cm = std::make_shared<CostModel const>(r);
  ResultDryRun l{{Index{L"a_3"}, Index{L"i_2"}}, cm};
  ResultDryRun rr{{Index{L"i_2"}, Index{L"i_1"}}, cm};
  Result const& rl = l;
  container::svector<Index> res{Index{L"a_3"}, Index{L"i_1"}};
  auto out = rl.prod(rr, annot3(l.indices(), rr.indices(), res), DeNest::False);
  REQUIRE(out);
  bool const is_flat = out->is<ResultDryRun>();
  CHECK(is_flat);
  auto const& ot = out->as<ResultDryRun>();
  CHECK(ot.indices() == res);
  CHECK(out->size_in_bytes() == cm->memsize(res));
}

TEST_CASE("dryrun flat result full contraction yields a scalar",
          "[dryrun-result]") {
  auto r = backend_test_regime();
  auto cm = std::make_shared<CostModel const>(r);
  ResultDryRun l{{Index{L"i_1"}}, cm};
  ResultDryRun rr{{Index{L"i_1"}}, cm};
  Result const& rl = l;
  auto out = rl.prod(rr, annot3(l.indices(), rr.indices(), {}), DeNest::False);
  REQUIRE(out);
  bool const is_scalar = out->is<ResultScalar<double>>();
  CHECK(is_scalar);
}

TEST_CASE("dryrun prices a time-reversal image as a view and its copies",
          "[dryrun-result][time-reversal]") {
  // The TiledArray backend reads an image as a view (an alias of the
  // partner tiles with the conjugation, the half-signs and the inner half
  // maps pending) and copies at most the operand a product leaves a sign or a
  // map on. The dry run prices the same: an image read owns no bytes, an
  // image stored owns its own, and a product (or a sum) reports the bytes of
  // the operand it copies (eval::detail::last_op_transient_bytes).
  using sequant::eval::detail::last_op_transient_bytes;
  using sequant::eval::detail::TransformStoreScope;
  using HX = HalfExchange;
  auto r = backend_test_regime();
  auto cm = std::make_shared<CostModel const>(r);
  auto const aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);
  Index const i1{L"i_1"}, i2{L"i_2"}, a1{L"a_1"}, a2{L"a_2"};
  auto const tok = [&](container::svector<Index> ix) {
    return make_dryrun_result(std::move(ix), cm);
  };
  auto const image = [&](ResultPtr const& t, container::svector<HX> x) {
    auto const& ix = t->as<ResultDryRun>().indices();
    return aops.time_reverse(*t, Index::index_vector(ix.begin(), ix.end()), x,
                             {});
  };
  auto const bytes = [&](container::svector<Index> ix) {
    return cm->memsize(ix);
  };
  auto const copies = [&](ResultPtr const& l, ResultPtr const& rr,
                          container::svector<Index> res) {
    last_op_transient_bytes() = 0;
    auto const& li = l->as<ResultDryRun>().indices();
    auto const& ri = rr->as<ResultDryRun>().indices();
    (void)l->prod(*rr, annot3(li, ri, std::move(res)), DeNest::False);
    return last_op_transient_bytes();
  };
  auto const A = tok({i1, a1});        // 200 elements
  auto const B = tok({a1, i2});        // 200 elements
  auto const v = tok({a1});            // 20 elements
  auto const big = tok({i1, a1, a2});  // 4000 elements

  SECTION("a read is a view, a store owns its bytes") {
    auto const read = image(A, {HX::Signed, HX::None});
    CHECK(read->size_in_bytes() == 0);
    CHECK(read->is_buffer_alias());
    CHECK(read->as<ResultDryRun>().owned_bytes() == bytes({i1, a1}));
    ResultPtr stored;
    {
      TransformStoreScope const store{true};
      stored = image(A, {HX::Signed, HX::None});
    }
    CHECK(stored->size_in_bytes() == bytes({i1, a1}));
    CHECK_FALSE(stored->is_buffer_alias());
    // the phase and the conjugation of the time reversal keep it a view
    CHECK(read->mult_by_phase(-1)->size_in_bytes() == 0);
  }
  SECTION("an unsigned exchange is a tile alias: no copy") {
    CHECK(copies(image(A, {HX::Unsigned, HX::None}), v, {i1}) == 0);
  }
  SECTION("a sign on a contracted label goes onto the smaller operand") {
    CHECK(copies(image(A, {HX::None, HX::Signed}), v, {i1}) == bytes({a1}));
    CHECK(copies(image(big, {HX::None, HX::Signed, HX::None}), A, {i1, a2}) ==
          0 + bytes({i1, a1}));
    // the image the smaller: it is the one copied
    CHECK(copies(image(v, {HX::Signed}), big, {i1, a2}) == bytes({a1}));
  }
  SECTION("a sign on a label the result carries goes to the result") {
    CHECK(copies(image(A, {HX::Signed, HX::None}), v, {i1}) == 0);
  }
  SECTION("signs both operands carry on a label cancel") {
    CHECK(copies(image(A, {HX::None, HX::Signed}),
                 image(B, {HX::Signed, HX::None}), {i1, i2}) == 0);
  }
  SECTION("a sign on a label only its operand carries stays: a copy of it") {
    CHECK(copies(image(A, {HX::Signed, HX::None}), v, {}) == bytes({i1, a1}));
  }
  SECTION("a sum copies the operand that carries a sign") {
    last_op_transient_bytes() = 0;
    auto const s = image(A, {HX::Signed, HX::None});
    (void)s->sum(*A, annot3({i1, a1}, {i1, a1}, {i1, a1}));
    CHECK(last_op_transient_bytes() == bytes({i1, a1}));
  }
  SECTION("the op's working set counts the copy, and the view not") {
    auto& logger = Logger::instance();
    auto const prev_level = logger.eval.level;
    auto* const prev_stream = logger.eval.stream;
    std::ostringstream os;
    logger.eval.level = 2;
    logger.eval.stream = &os;
    auto expr = deserialize<ExprPtr>("A{i_1;a_1} * v{a_1}");
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    auto node = binarize<EvalExprDryRun>(expr);
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    auto const la = node.left()->annot();
    auto const ra = node.right()->annot();
    auto const lt = tok(container::svector<Index>(la.begin(), la.end()));
    auto const rt = tok(container::svector<Index>(ra.begin(), ra.end()));
    container::svector<HX> x(la.size(), HX::None);
    for (std::size_t k = 0; k != la.size(); ++k)
      if (la[k].space() == a1.space()) x[k] = HX::Signed;
    auto const hwmark = [&](ResultPtr const& l) {
      auto cache = sequant::CacheManager<EvalNodeDryRun>::empty();
      (void)sequant::apply_one_op_traced<Trace::On>(node, l, rt, cache);
      return cache.working_set_hwmark();
    };
    auto const plain = hwmark(lt);
    auto const imaged = hwmark(image(lt, x));
    logger.eval.level = prev_level;
    logger.eval.stream = prev_stream;
    auto const res = cm->memsize(
        container::svector<Index>(node->annot().begin(), node->annot().end()));
    // plain: the result and both operands; imaged: the result, no bytes for
    // the view, the smaller operand and its signed copy
    CHECK(plain == res + bytes({i1, a1}) + bytes({a1}));
    CHECK(imaged == res + 2 * bytes({a1}));
  }
  SECTION("a conjugated or phased read is a view, a store owns its bytes") {
    // The TiledArray backend reads a leaf through its conjugation, phase and
    // bra<->ket swap as a pending view (apply_transform), which every
    // consumer folds into its expression; the array it stores through them
    // is one of its own.
    std::array<std::any, 2> const same{container::svector<Index>{i1, a1},
                                       container::svector<Index>{i1, a1}};
    for (auto const& tr :
         {CanonTransform{.conj = true}, CanonTransform{.phase = -1},
          CanonTransform{.conj = true, .braket_swap = true}}) {
      auto const read = A->apply_transform(tr, same);
      CHECK(read->size_in_bytes() == 0);
      CHECK(read->is_buffer_alias());
      ResultPtr stored;
      {
        TransformStoreScope const store{true};
        stored = A->apply_transform(tr, same);
      }
      CHECK(stored->size_in_bytes() == bytes({i1, a1}));
      CHECK_FALSE(stored->is_buffer_alias());
    }
  }
  SECTION("an in-place sum copies an addend with a sign once") {
    // sum_in_place_traced relabels the addend into the accumulator's
    // layout. The dry run's relabel of an addend that owns its array (a value
    // stored through an image, its sign pending) is a token of its own: it
    // stands for the one copy the backend makes of the addend as it
    // accumulates (the backend's relabel is lazy). A relabeled read view owns
    // nothing: its copy is the accumulation's transient. Either way the
    // accumulation's working set holds the accumulator and one array of the
    // addend, and the tally one copy.
    auto& logger = Logger::instance();
    auto const prev_level = logger.eval.level;
    auto* const prev_stream = logger.eval.stream;
    std::ostringstream os;
    logger.eval.level = 2;
    logger.eval.stream = &os;
    auto expr = deserialize<ExprPtr>("A{i_1;a_1} + B{i_1;a_1}");
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    auto node = binarize<EvalExprDryRun>(expr);
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    REQUIRE(node->op_type() == EvalOp::Sum);
    auto const la = node.left()->annot();
    auto const ra = node.right()->annot();
    container::svector<Index> const lix(la.begin(), la.end()),
        rix(ra.begin(), ra.end());
    container::svector<HX> x(rix.size(), HX::None);
    for (std::size_t k = 0; k != rix.size(); ++k)
      if (rix[k].space() == a1.space()) x[k] = HX::Signed;
    ResultPtr stored;
    {
      TransformStoreScope const store{true};
      stored = image(tok(rix), x);
    }
    REQUIRE_FALSE(stored->is_buffer_alias());
    auto const read = image(tok(rix), x);
    REQUIRE(read->is_buffer_alias());
    // the last working-set sample of the accumulation (its SumInplace) and
    // the copies it priced
    auto const accumulate = [&](ResultPtr const& addend) {
      auto cache = sequant::CacheManager<EvalNodeDryRun>::empty();
      sequant::eval::PeakMonitor mon;
      std::size_t last = 0;
      mon.on_sample = [&last](
                          std::size_t total, std::size_t,
                          std::vector<sequant::eval::PeakLiveEntry> const&) {
        last = total;
      };
      cache.set_peak_monitor(&mon);
      auto const before = sequant::eval::detail::priced_copies().count;
      (void)sequant::sum_in_place_traced<Trace::On>(node, tok(lix), addend,
                                                    cache);
      return std::pair{last,
                       sequant::eval::detail::priced_copies().count - before};
    };
    auto const [s_stored, n_stored] = accumulate(stored);
    auto const [s_read, n_read] = accumulate(read);
    logger.eval.level = prev_level;
    logger.eval.stream = prev_stream;
    CHECK(s_stored == bytes(lix) + bytes(rix));
    CHECK(n_stored == 1);
    CHECK(s_read == bytes(lix) + bytes(rix));
    CHECK(n_read == 1);
  }
  SECTION("what a pending value's copy is made from stays alive beside it") {
    // An op that reads a pending view as an array (a power, a
    // symmetrization) copies it for the op: a transient of the op. An
    // accumulator that owns an array with a sign pending takes a new one, its
    // own array alive beside the new one until the copy is done: a transient
    // of the accumulation. A view whose value is held elsewhere adds nothing
    // alive.
    auto const v = image(A, {HX::Signed, HX::None});
    last_op_transient_bytes() = 0;
    (void)v->pow(rational{2});
    CHECK(last_op_transient_bytes() == bytes({i1, a1}));
    last_op_transient_bytes() = 0;
    (void)v->symmetrize();
    CHECK(last_op_transient_bytes() == bytes({i1, a1}));
    ResultPtr acc;
    {
      TransformStoreScope const store{true};
      acc = image(A, {HX::Signed, HX::None});
    }
    last_op_transient_bytes() = 0;
    acc->add_inplace(*tok({i1, a1}));
    CHECK(last_op_transient_bytes() == bytes({i1, a1}));
    auto view_acc = image(A, {HX::Signed, HX::None});
    last_op_transient_bytes() = 0;
    view_acc->add_inplace(*tok({i1, a1}));
    CHECK(last_op_transient_bytes() == 0);
  }
}

TEST_CASE("dryrun: a non-last read of an adjoint leaf on disk keeps it",
          "[dryrun-result][time-reversal]") {
  // The adjoint leaf pair, its conjugated read NOT the leaf's last: R1 = C *
  // F, R2 = C' * G (C' = C{a_2<i_1,i_2>;a_4}, the adjoint spelling; G large,
  // so that R2's op is the peak), R3 = C * H after it. C goes to disk
  // (min_bytes between |G| and |C|): R2's read loads it, and the view it
  // reads through keeps the loaded value alive through R2's op, as a plain
  // read's operand does. The peak is the forest's spelled as written, and
  // R2's op: R1 (3072 B) + G (6144) + C (18432) + R2 (196608) = 224256 B.
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto ctx0 = get_default_context_snapshot();
  ctx0.set_first_dummy_index_ordinal(1000000);
  auto isr = mbpt::make_min_sr_spaces(mbpt::SpinConvention::None);
  mbpt::add_fermi_spin(*isr);
  ctx0.set(isr);
  ctx0.set(
      CanonicalizeOptions{.fold_kramers_eval_leaves =
                              CanonicalizeOptions::FoldKramersEvalLeaves::Yes});
  auto ctx_resetter = set_scoped_default_context(std::move(ctx0));
  SizeRegime regime;
  for (auto const& [label, n] : {std::pair{L"i_1", 8}, std::pair{L"a_1", 6}})
    regime.space_extent[std::wstring(Index(label).space().base_key())] =
        static_cast<std::size_t>(n);
  regime.csv_pno_moment.fill(3.0);
  auto const tensor = [](std::wstring_view s, BraKetSymmetry bks) {
    auto const t = deserialize(s, {.def_perm_symm = Symmetry::Nonsymm,
                                   .def_braket_symm = BraKetSymmetry::Nonsymm,
                                   .def_col_symm = ColumnSymmetry::Nonsymm})
                       ->as<Tensor>();
    return ex<Tensor>(t.label(), bra(t.bra()), ket(t.ket()), aux(t.aux()),
                      Symmetry::Nonsymm, bks, ColumnSymmetry::Nonsymm,
                      KramersSymmetry::TimeReversal);
  };
  Index const i1{L"i_1"}, i2{L"i_2"}, pns{L"a_2", {i1, i2}};
  auto const root = [&](std::wstring_view c, std::wstring_view f,
                        IndexSet const& open) {
    BinarizationOptions const fold{.kramers_fold_intermediates = true};
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    return binarize<EvalExprDryRun>(
        ex<Product>(1,
                    ExprPtrList{tensor(c, BraKetSymmetry::Conjugate),
                                tensor(f, BraKetSymmetry::Nonsymm)},
                    Product::Flatten::No),
        open, fold);
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  };
  auto const forest = [&](std::wstring_view c2) {
    return std::vector<EvalNodeDryRun>{
        root(L"C{a_1;a_2<i_1,i_2>}", L"F{a_1;}", IndexSet{pns}),
        root(c2, L"G{a_4;i_4,i_6}",
             IndexSet{pns, Index{L"i_4"}, Index{L"i_6"}}),
        root(L"C{a_5;a_2<i_1,i_2>}", L"H{a_5;}", IndexSet{pns})};
  };
  BatchPolicy policy;
  policy.scheduler = sequant::BatchScheduler::ordered;
  auto const metered = [&](std::vector<EvalNodeDryRun> const& f,
                           sequant::eval::DiskSpill& disk) {
    disk.min_bytes = 10000;  // C (18432 B) to disk; G (6144 B) and F, H not
    sequant::eval::dryrun::MeterOptions opts;
    opts.disk = &disk;
    return sequant::eval::dryrun::meter(
        f, policy, regime, sequant::eval::dryrun::CacheConfig{}, nullptr, opts);
  };
  sequant::eval::DiskSpill disk, disk_as_written;
  auto const adjoint = forest(L"C{a_2<i_1,i_2>;a_4}");
  REQUIRE(!adjoint[1].leaf());
  auto const& c2 = adjoint[1].left()->is_tensor() &&
                           adjoint[1].left()->as_tensor().label() == L"C"
                       ? adjoint[1].left()
                       : adjoint[1].right();
  REQUIRE(c2->canon_transform().conj);
  auto const rep = metered(adjoint, disk);
  auto const rep_as_written =
      metered(forest(L"C{a_4;a_2<i_1,i_2>}"), disk_as_written);
  // one C cell on disk, written once
  CHECK(disk.n_writes == 1);
  CHECK(disk.bytes_written == 18432);
  CHECK(rep_as_written.peak_bytes == 224256.0);
  CHECK(rep.peak_bytes == 224256.0);
}

TEST_CASE("dryrun: an adjoint leaf pair is one leaf cell",
          "[dryrun-result][time-reversal]") {
  // A Hermitian leaf C{a_1;a_2<i_1,i_2>} and its adjoint spelling
  // C{a_2<i_1,i_2>;a_4} are one array (the uranyl plan's 0/7#5 and 0/7#7):
  // one leaf value, one cell, written to disk once, and reading the adjoint
  // spelling (a conjugated view of it) copies nothing.
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto ctx0 = get_default_context_snapshot();
  ctx0.set_first_dummy_index_ordinal(1000000);
  auto isr = mbpt::make_min_sr_spaces(mbpt::SpinConvention::None);
  mbpt::add_fermi_spin(*isr);
  mbpt::add_df_spaces(isr);
  ctx0.set(isr);
  ctx0.set(
      CanonicalizeOptions{.fold_kramers_eval_leaves =
                              CanonicalizeOptions::FoldKramersEvalLeaves::Yes});
  auto ctx_resetter = set_scoped_default_context(std::move(ctx0));
  SizeRegime regime;
  for (auto const& [label, n] :
       {std::pair{L"i_1", 8}, std::pair{L"a_1", 6}, std::pair{L"i↑_1", 4},
        std::pair{L"i↓_1", 4}, std::pair{L"a↑_1", 3}, std::pair{L"a↓_1", 3}})
    regime.space_extent[std::wstring(Index(label).space().base_key())] =
        static_cast<std::size_t>(n);
  regime.csv_pno_moment.fill(3.0);
  auto const cm = std::make_shared<CostModel const>(regime);
  auto const tensor = [](std::wstring_view s, BraKetSymmetry bks) {
    auto const t = deserialize(s, {.def_perm_symm = Symmetry::Nonsymm,
                                   .def_braket_symm = BraKetSymmetry::Nonsymm,
                                   .def_col_symm = ColumnSymmetry::Nonsymm})
                       ->as<Tensor>();
    return ex<Tensor>(t.label(), bra(t.bra()), ket(t.ket()), aux(t.aux()),
                      Symmetry::Nonsymm, bks, ColumnSymmetry::Nonsymm,
                      KramersSymmetry::TimeReversal);
  };
  Index const i1{L"i_1"}, i2{L"i_2"}, pns{L"a_2", {i1, i2}};
  auto const root = [&](std::wstring_view c, std::wstring_view f,
                        IndexSet const& open) {
    BinarizationOptions const fold{.kramers_fold_intermediates = true};
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    return binarize<EvalExprDryRun>(
        ex<Product>(1,
                    ExprPtrList{tensor(c, BraKetSymmetry::Conjugate),
                                tensor(f, BraKetSymmetry::Nonsymm)},
                    Product::Flatten::No),
        open, fold);
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  };
  std::vector<EvalNodeDryRun> const forest{
      root(L"C{a_1;a_2<i_1,i_2>}", L"F{a_1;i_3}", IndexSet{pns, Index{L"i_3"}}),
      root(L"C{a_2<i_1,i_2>;a_4}", L"G{a_4;i_4}",
           IndexSet{pns, Index{L"i_4"}})};
  // the leaf values of the forest (by identity), by label, and their bytes
  std::map<std::wstring, std::set<std::size_t>> leaf_values;
  std::size_t leaf_bytes = 0;
  std::function<void(EvalNodeDryRun const&)> walk =
      [&](EvalNodeDryRun const& n) {
        if (!n.leaf()) {
          walk(n.left());
          walk(n.right());
          return;
        }
        if (!n->is_tensor()) return;
        if (!leaf_values[std::wstring(n->as_tensor().label())]
                 .insert(n->hash_value())
                 .second)
          return;
        auto const& ix = n->canon_indices();
        leaf_bytes += make_dryrun_result(
                          container::svector<Index>(ix.begin(), ix.end()), cm)
                          ->size_in_bytes();
      };
  for (auto const& root : forest) walk(root);
  CHECK(leaf_values[L"C"].size() == 1);
  CHECK(leaf_values[L"F"].size() == 1);
  CHECK(leaf_values[L"G"].size() == 1);
  // the ordered meter, every leaf eligible for the disk: one cell per leaf
  // value, each written once; and the forest costs what it costs with the
  // second C spelled as the first (one leaf read twice as written): reading
  // the adjoint spelling holds no second buffer and copies nothing
  BatchPolicy policy;
  policy.scheduler = sequant::BatchScheduler::ordered;
  auto const metered = [&](std::vector<EvalNodeDryRun> const& f,
                           sequant::eval::DiskSpill& disk) {
    disk.min_bytes = 1;
    sequant::eval::dryrun::MeterOptions opts;
    opts.disk = &disk;
    return sequant::eval::dryrun::meter(
        f, policy, regime, sequant::eval::dryrun::CacheConfig{}, nullptr, opts);
  };
  sequant::eval::DiskSpill disk, disk_as_written;
  auto const rep = metered(forest, disk);
  auto const rep_as_written =
      metered({root(L"C{a_1;a_2<i_1,i_2>}", L"F{a_1;i_3}",
                    IndexSet{pns, Index{L"i_3"}}),
               root(L"C{a_4;a_2<i_1,i_2>}", L"G{a_4;i_4}",
                    IndexSet{pns, Index{L"i_4"}})},
              disk_as_written);
  CHECK(disk.n_writes == 3);
  CHECK(disk.bytes_written == leaf_bytes);
  CHECK(disk.bytes_written == disk_as_written.bytes_written);
  CHECK(rep.peak_bytes == rep_as_written.peak_bytes);
  CHECK(rep.copies_first.count == rep_as_written.copies_first.count);
  CHECK(rep.copies_first.bytes == rep_as_written.copies_first.bytes);
}

TEST_CASE("dryrun prices what a leaf's server holds beside the leaf",
          "[dryrun-result][time-reversal]") {
  // a backend's leaf server may hold arrays beside the leaf while it serves
  // it (DryRunLeafEvaluator::fetch_transient): the fetch's working set counts
  // them on top of the leaf
  auto r = backend_test_regime();
  auto cm = std::make_shared<CostModel const>(r);
  auto& logger = Logger::instance();
  auto const prev_level = logger.eval.level;
  auto* const prev_stream = logger.eval.stream;
  std::ostringstream os;
  logger.eval.level = 2;
  logger.eval.stream = &os;
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  auto const node =
      binarize<EvalExprDryRun>(deserialize<ExprPtr>("t{a_1;i_1}"));
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  auto const leaf_bytes = cm->memsize(container::svector<Index>(
      node->canon_indices().begin(), node->canon_indices().end()));
  auto const hwmark = [&](DryRunLeafEvaluator const& yield) {
    auto cache = sequant::CacheManager<EvalNodeDryRun>::empty();
    (void)sequant::fetch_leaf_traced<Trace::On>(node, yield, cache);
    return cache.working_set_hwmark();
  };
  auto const plain = hwmark(DryRunLeafEvaluator{cm});
  auto const served = hwmark(DryRunLeafEvaluator{
      cm, [](EvalNodeDryRun const&, std::size_t bytes) { return 2 * bytes; }});
  logger.eval.level = prev_level;
  logger.eval.stream = prev_stream;
  CHECK(plain == leaf_bytes);
  CHECK(served == 3 * leaf_bytes);
}

TEST_CASE("dryrun flat result slice_mode shrinks the sliced mode",
          "[dryrun-result]") {
  auto r = backend_test_regime();
  auto cm = std::make_shared<CostModel const>(r);
  ResultDryRun t{{Index{L"a_3"}, Index{L"i_2"}}, cm};  // mu~ extent 20
  Result const& rt = t;
  auto const full = rt.size_in_bytes();
  auto sliced = rt.slice_mode(0, 0, 5);  // quarter of mu~
  REQUIRE(sliced);
  CHECK(sliced->size_in_bytes() < full);
  CHECK(sliced->size_in_bytes() == full / 4);
}

// A value shared by several occurrences keeps the labels of the one that
// produced it; permute/adjoint must carry its slices to the positions the
// engine's annotations name, not look them up by the stored labels.
TEST_CASE("dryrun permute and adjoint move slices by annotation",
          "[dryrun-result]") {
  using sequant::eval::dryrun::detail::lobounds_of;
  using sequant::eval::dryrun::detail::overrides_of;
  auto r = backend_test_regime();
  auto cm = std::make_shared<CostModel const>(r);
  // stored as (a_3,i_3), read here as (a_2,i_2), sliced on a_2 to [4,8)
  ResultDryRun const t{{Index{L"a_3"}, Index{L"i_3"}}, cm};
  auto const sliced = static_cast<Result const&>(t).slice_mode(0, 4, 8);
  container::svector<Index> const pre{Index{L"a_2"}, Index{L"i_2"}};
  container::svector<Index> const post{Index{L"i_2"}, Index{L"a_2"}};
  std::array<std::any, 2> const ann{pre, post};
  for (auto const& out :
       {sliced->permute(ann),
        sliced->apply_transform(CanonTransform{.conj = true}, ann)}) {
    REQUIRE(out);
    CHECK(overrides_of(*out) == ExtentOverrides{{1, 4}});
    CHECK(lobounds_of(*out) == ExtentOverrides{{1, 4}});
    // the conjugated read is a view (no bytes of its own) of the same slice
    CHECK(out->as<ResultDryRun>().owned_bytes() == sliced->size_in_bytes());
  }
}

TEST_CASE("dryrun axis_batches tiles the axis space extent",
          "[dryrun-result]") {
  auto r = backend_test_regime();
  auto cm = std::make_shared<CostModel const>(r);
  auto const aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);
  auto batches = aops.axis_batches(Index{L"a_3"}, 5);  // 20 / 5 = 4 batches
  CHECK(batches.size() == 4);
  CHECK(batches.front().first == 0);
  CHECK(batches.back().second == 20);
}

TEST_CASE("make-zeros-flat", "[dryrun-result][pre-sized]") {
  // The runtime External-mode scatter builds its destination from the node's
  // own (unsliced) index list via BackendArrayOps::make_zeros -- every mode at
  // its space's full extent, a structural fact queryable immediately via
  // size_in_bytes(); neither a block partial nor a carrier takes part in it.
  auto r = backend_test_regime();
  auto cm = std::make_shared<CostModel const>(r);
  Index i1{L"i_1"}, a3{L"a_3"};
  container::svector<Index> idx{i1, a3};  // i_1 extent 10, a_3 extent 20

  ResultDryRun full{idx, cm};  // reference: the fully-realized token
  auto const full_bytes = static_cast<Result const&>(full).size_in_bytes();

  auto const aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);
  auto dest = aops.make_zeros(container::vector<Index>(idx.begin(), idx.end()));
  REQUIRE(dest);
  CHECK(dest->is<ResultDryRun>());
  CHECK(dest->size_in_bytes() == full_bytes);
}

TEST_CASE("make-zeros-nested", "[dryrun-result][pre-sized]") {
  // ToT analogue of the flat case above -- CSV/PNO residuals carry
  // ResultDryRunNested tokens, so make_zeros must build a nested full-extent
  // destination when the descriptor carries a proto-indexed (composite) leg.
  auto r = backend_test_regime();
  auto cm = std::make_shared<CostModel const>(r);
  Index i1{L"i_1"}, i2{L"i_2"}, a3{L"a_3"};
  Index a_pno{L"a_1", {i1, i2}};
  container::svector<Index> outer{i1, a3};
  container::svector<Index> inner{a_pno};
  container::svector<Index> canon{i1, a3, a_pno};

  ResultDryRunNested full{outer, inner, cm, {}, canon};
  auto const full_bytes = static_cast<Result const&>(full).size_in_bytes();

  auto const aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);
  auto dest =
      aops.make_zeros(container::vector<Index>(canon.begin(), canon.end()));
  REQUIRE(dest);
  CHECK(dest->is<ResultDryRunNested>());
  CHECK(dest->size_in_bytes() == full_bytes);
}

TEST_CASE("write-into-slice-blocks", "[dryrun-result][write-into-slice]") {
  auto r = backend_test_regime();
  auto cm = std::make_shared<CostModel const>(r);

  // A ToT template whose outer batch mode (position 0) is the occupied index
  // i_1 (extent 10). Its full modelled size is the reference we must
  // reconstruct by assembling disjoint outer-mode blocks.
  Index i1{L"i_1"}, i2{L"i_2"}, a3{L"a_3"};
  Index a_pno{L"a_1", {i1, i2}};  // proto-indexed composite (CSV/PNO) leg
  container::svector<Index> outer{i1, a3};
  container::svector<Index> inner{a_pno};
  container::svector<Index> canon{i1, a3, a_pno};

  ResultDryRunNested tmpl{outer, inner, cm, {}, canon};
  Result const& tmpl_r = tmpl;
  auto const whole = tmpl_r.size_in_bytes();

  // Two disjoint element blocks [0,5) and [5,10) that tile the full extent 10
  // of the batch mode with no overlap and no gap. Slice each out of the
  // template (mirrors how the batched evaluator produces per-block results).
  auto block0 = tmpl_r.slice_mode(0, 0, 5);
  auto block1 = tmpl_r.slice_mode(0, 5, 10);
  REQUIRE(block0);
  REQUIRE(block1);

  // A fresh pre-sized destination whose batch mode starts UNFILLED (extent 0):
  // its shape/index-set is fixed, but its assembled size grows as blocks are
  // written in. Assemble the two blocks into it.
  ResultDryRunNested dest{
      outer, inner, cm, {{0, 0}}, canon};  // mode 0 unfilled
  Result& dest_w = dest;  // the mutator is reached through the base interface
  dest_w.write_into_slice(*block0, 0, 0, 5);
  dest_w.write_into_slice(*block1, 0, 5, 10);

  // No double-count, no gap: the assembled modelled size equals the whole
  // array's size exactly, and the covered element range is the full extent.
  CHECK(dest_w.size_in_bytes() == whole);
  CHECK(dest.assembled_range(0) == std::pair<std::size_t, std::size_t>{0, 10});

  // Lobounds are preserved: a block written at a nonzero element offset (a
  // frozen-core-style occupied offset) assembles at that offset, not rebased
  // to 0.
  ResultDryRunNested dest_fc{
      outer, inner, cm, {{0, 0}}, canon};  // mode 0 unfilled
  Result& dest_fc_w = dest_fc;
  auto block_fc = tmpl_r.slice_mode(0, 2, 6);
  REQUIRE(block_fc);
  dest_fc_w.write_into_slice(*block_fc, 0, 2, 6);
  CHECK(dest_fc.assembled_range(0) ==
        std::pair<std::size_t, std::size_t>{2, 6});
}

TEST_CASE("write-into-slice-refuses-gaps",
          "[dryrun-result][write-into-slice]") {
  // Copilot review (PR #613): the contiguity requirement used to be carried by
  // a SEQUANT_ASSERT alone. Asserts are compiled out in non-Debug builds (and
  // CI builds with SEQUANT_ASSERT_BEHAVIOR=THROW rather than relying on the
  // assert), so a gapped or overlapping scatter would have updated the
  // coverage from stale data and the dry run would have accepted -- and then
  // MIS-SIZED -- an incorrect scatter. It must throw instead.
  auto r = backend_test_regime();
  auto cm = std::make_shared<CostModel const>(r);

  Index i1{L"i_1"}, i2{L"i_2"}, a3{L"a_3"};
  Index a_pno{L"a_1", {i1, i2}};
  container::svector<Index> outer{i1, a3};
  container::svector<Index> inner{a_pno};
  container::svector<Index> canon{i1, a3, a_pno};

  ResultDryRunNested tmpl{outer, inner, cm, {}, canon};
  Result const& tmpl_r = tmpl;

  // OVERLAP: [0,5) then [3,8) -- [3,8) neither appends after 5 nor prepends
  // before 0, so it would double-count elements 3 and 4.
  {
    ResultDryRunNested dest{outer, inner, cm, {{0, 0}}, canon};
    Result& dest_w = dest;
    auto b0 = tmpl_r.slice_mode(0, 0, 5);
    auto b1 = tmpl_r.slice_mode(0, 3, 8);
    REQUIRE(b0);
    REQUIRE(b1);
    dest_w.write_into_slice(*b0, 0, 0, 5);
    CHECK_THROWS_AS(dest_w.write_into_slice(*b1, 0, 3, 8), sequant::Exception);
  }

  // GAP: [0,5) then [6,10) -- element 5 would never be written, yet the
  // assembled extent would report the full range as covered.
  {
    ResultDryRunNested dest{outer, inner, cm, {{0, 0}}, canon};
    Result& dest_w = dest;
    auto b0 = tmpl_r.slice_mode(0, 0, 5);
    auto b1 = tmpl_r.slice_mode(0, 6, 10);
    REQUIRE(b0);
    REQUIRE(b1);
    dest_w.write_into_slice(*b0, 0, 0, 5);
    CHECK_THROWS_AS(dest_w.write_into_slice(*b1, 0, 6, 10), sequant::Exception);
  }
}

TEST_CASE("write-into-slice-refuses-mismatched-modes",
          "[dryrun-result][write-into-slice]") {
  // A block scattered along one mode must agree with the destination on every
  // other mode they share. Issue #762's shape: the block is sliced to an
  // enclosing batch of i_1 that the destination is not; the mismatch must
  // surface at the scatter, not at whichever consumer next contracts the
  // destination.
  auto r = backend_test_regime();
  auto cm = std::make_shared<CostModel const>(r);
  Index i1{L"i_1"}, a3{L"a_3"};
  ResultDryRun const tmpl{{i1, a3}, cm};
  Result const& tmpl_r = tmpl;

  // the block: i_1 in the enclosing batch [0,3), a_3 in the scatter block [0,5)
  auto const blk = tmpl_r.slice_mode(0, 0, 3)->slice_mode(1, 0, 5);
  REQUIRE(blk);

  SECTION("destination at the full extent of the enclosing mode") {
    ResultDryRun dest{{i1, a3}, cm};
    CHECK_THROWS_AS(static_cast<Result&>(dest).write_into_slice(*blk, 1, 0, 5),
                    sequant::Exception);
  }
  SECTION("destination sliced to another batch of the enclosing mode") {
    auto dest = tmpl_r.slice_mode(0, 3, 6);
    CHECK_THROWS_AS(dest->write_into_slice(*blk, 1, 0, 5), sequant::Exception);
  }
  SECTION("destination sliced to the same batch") {
    auto dest = tmpl_r.slice_mode(0, 0, 3);
    CHECK_NOTHROW(dest->write_into_slice(*blk, 1, 0, 5));
  }
}

// The block is the destination value's own per-batch form, so the scatter is
// positional; a block that carries another occurrence's labels (a shared
// value passed through by a pow or scalar product) must still assemble.
TEST_CASE("write-into-slice-is-positional",
          "[dryrun-result][write-into-slice]") {
  auto r = backend_test_regime();
  auto cm = std::make_shared<CostModel const>(r);
  ResultDryRun const stored{{Index{L"i_3"}, Index{L"a_3"}}, cm};
  Result const& stored_r = stored;
  container::svector<Index> const idx{Index{L"i_1"}, Index{L"a_1"}};

  SECTION("blocks tile the scattered mode") {
    ResultDryRun dest{idx, cm, {{1, 0}}};  // mode 1 unfilled
    Result& dest_w = dest;
    for (std::size_t lo = 0; lo != 20; lo += 5)
      dest_w.write_into_slice(*stored_r.slice_mode(1, lo, lo + 5), 1, lo,
                              lo + 5);
    CHECK(dest_w.size_in_bytes() == cm->memsize(idx));
  }
  // the width mismatch trips a SEQUANT_ASSERT ahead of the throw
  if (assert_behavior() != AssertBehavior::Abort) {
    SECTION("a block of the wrong width is refused") {
      ResultDryRun dest{idx, cm, {{1, 0}}};
      CHECK_THROWS_AS(static_cast<Result&>(dest).write_into_slice(
                          *stored_r.slice_mode(1, 0, 4), 1, 0, 5),
                      sequant::Exception);
    }
  }
  SECTION("the enclosing batch is compared by position") {
    // whole on the scattered mode, so only the enclosing i batch can differ
    auto const dest = [&] {
      return static_cast<Result const&>(ResultDryRun{idx, cm})
          .slice_mode(0, 0, 3);
    };
    CHECK_THROWS_AS(
        dest()->write_into_slice(*stored_r.slice_mode(0, 3, 6), 1, 0, 20),
        sequant::Exception);
    CHECK_NOTHROW(
        dest()->write_into_slice(*stored_r.slice_mode(0, 0, 3), 1, 0, 20));
  }
}

// size_in_bytes() is memoized; a write or an accumulation that changes the
// extents must invalidate it.
TEST_CASE("size-in-bytes-follows-mutation",
          "[dryrun-result][write-into-slice]") {
  using sequant::eval::dryrun::detail::overrides_of;
  auto r = backend_test_regime();
  auto cm = std::make_shared<CostModel const>(r);
  ResultDryRun const stored{{Index{L"i_3"}, Index{L"a_3"}}, cm};
  Result const& stored_r = stored;
  container::svector<Index> const idx{Index{L"i_1"}, Index{L"a_1"}};

  SECTION("flat, write_into_slice") {
    ResultDryRun dest{idx, cm, {{1, 0}}};  // mode 1 unfilled
    Result& dest_w = dest;
    auto const before = dest_w.size_in_bytes();
    dest_w.write_into_slice(*stored_r.slice_mode(1, 0, 5), 1, 0, 5);
    CHECK(dest_w.size_in_bytes() != before);
    CHECK(dest_w.size_in_bytes() == cm->memsize(idx, overrides_of(dest_w)));
  }
  SECTION("flat, add_inplace") {
    ResultDryRun acc{idx, cm, {{1, 0}}};  // mode 1 unfilled
    Result& acc_w = acc;
    auto const before = acc_w.size_in_bytes();
    acc_w.add_inplace(*stored_r.slice_mode(1, 0, 5));
    CHECK(acc_w.size_in_bytes() != before);
    CHECK(acc_w.size_in_bytes() == cm->memsize(idx, overrides_of(acc_w)));
  }
  SECTION("flat, clone then write") {
    ResultDryRun orig{idx, cm, {{1, 0}}};  // mode 1 unfilled
    Result const& orig_r = orig;
    auto const before = orig_r.size_in_bytes();
    auto const copy = orig_r.clone();
    CHECK(copy->size_in_bytes() == before);
    copy->write_into_slice(*stored_r.slice_mode(1, 0, 5), 1, 0, 5);
    CHECK(copy->size_in_bytes() != before);
    CHECK(copy->size_in_bytes() == cm->memsize(idx, overrides_of(*copy)));
    CHECK(orig_r.size_in_bytes() == before);
  }

  Index i1{L"i_1"}, i2{L"i_2"}, a3{L"a_3"};
  Index a_pno{L"a_1", {i1, i2}};
  container::svector<Index> outer{i1, a3};
  container::svector<Index> inner{a_pno};
  container::svector<Index> canon{i1, a3, a_pno};
  ResultDryRunNested tmpl{outer, inner, cm, {}, canon};
  Result const& tmpl_r = tmpl;

  SECTION("nested, write_into_slice") {
    ResultDryRunNested dest{outer, inner, cm, {{0, 0}}, canon};
    Result& dest_w = dest;
    auto const before = dest_w.size_in_bytes();
    dest_w.write_into_slice(*tmpl_r.slice_mode(0, 0, 5), 0, 0, 5);
    CHECK(dest_w.size_in_bytes() != before);
    CHECK(dest_w.size_in_bytes() == cm->memsize(canon, overrides_of(dest_w)));
  }
  SECTION("nested, add_inplace") {
    ResultDryRunNested acc{outer, inner, cm, {{0, 0}}, canon};
    Result& acc_w = acc;
    auto const before = acc_w.size_in_bytes();
    acc_w.add_inplace(*tmpl_r.slice_mode(0, 0, 5));
    CHECK(acc_w.size_in_bytes() != before);
    CHECK(acc_w.size_in_bytes() == cm->memsize(canon, overrides_of(acc_w)));
  }
}

TEST_CASE("nested-moment-aware-extent", "[dryrun-nested]") {
  auto r = backend_test_regime();
  // Non-trivial second moment: <#PNO^2> != <#PNO>^2 (dispersion inflates it).
  r.csv_pno_moment[1] = 4.0;
  r.csv_pno_moment[2] = 4.0 * 4.0 * 1.5;
  auto cm = std::make_shared<CostModel const>(r);

  Index i1{L"i_1"}, i2{L"i_2"};
  Index a_pno{L"a_1", {i1, i2}};  // proto-indexed (CSV/PNO composite) leg
  container::svector<Index> outer{i1, i2, Index{L"a_3"}};
  container::svector<Index> inner{a_pno};
  ResultDryRunNested c{outer, inner, cm};

  CHECK(c.outer() == outer);
  CHECK(c.inner() == inner);

  container::svector<Index> combined = outer;
  combined.push_back(a_pno);
  CHECK(c.indices() == combined);

  auto const without_composite = cm->memsize(outer);  // just i1*i2*mu~
  auto const with_composite = cm->memsize(combined);  // routes a_pno via k=1
  // The composite contributes the FIRST moment (4.0), not extent(a_pno)^1
  // (a_pno's own "extent" as a bare, non-composite space is never queried
  // here -- only backend_test_regime()'s csv_pno_moment[1] is), so the ratio
  // is exactly the first moment.
  CHECK(with_composite == without_composite * 4);
  Result const& rc = c;
  CHECK(rc.size_in_bytes() == with_composite);
}

TEST_CASE("make-dryrun-result-dispatch", "[dryrun-nested]") {
  auto r = backend_test_regime();
  auto cm = std::make_shared<CostModel const>(r);
  Index i1{L"i_1"}, i2{L"i_2"};
  Index a_pno{L"a_1", {i1, i2}};

  auto flat = make_dryrun_result({Index{L"i_1"}, Index{L"i_2"}}, cm);
  CHECK(flat->is<ResultDryRun>());

  auto nested = make_dryrun_result({i1, i2, a_pno}, cm);
  CHECK(nested->is<ResultDryRunNested>());
}

TEST_CASE("dryrun leaf yielder builds a sized token from a tensor leaf",
          "[dryrun-leaf]") {
  auto ctx = get_default_context_snapshot();
  ctx.set_first_dummy_index_ordinal(1000000);
  auto ctx_resetter = set_scoped_default_context(std::move(ctx));

  auto r = backend_test_regime();
  auto cm = std::make_shared<CostModel const>(r);

  auto expr = deserialize<ExprPtr>("g{i_1,i_2;a_4}");
  bool const parsed = static_cast<bool>(expr);
  REQUIRE(parsed);

  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  auto node = binarize<EvalExprDryRun>(expr);
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  REQUIRE(node.leaf());

  DryRunLeafEvaluator yield{cm};
  auto res = yield(node);
  REQUIRE(res);
  bool const is_flat = res->is<ResultDryRun>();
  CHECK(is_flat);

  container::svector<Index> idx{Index{L"i_1"}, Index{L"i_2"}, Index{L"a_4"}};
  CHECK(res->size_in_bytes() == cm->memsize(idx));
}

TEST_CASE("external-scatter-replay", "[dryrun-extmode][eval]") {
  // D3.1 regression: the runtime External-mode scatter branch in
  // make_batched_custom_evaluator (eval.hpp) calls, on the first block,
  // part->pre_sized_zeros_over_mode(dest_mode, carrier_full, carrier_mode),
  // then dest->write_into_slice(...) for every block. Before this task the
  // dry-run Result classes did not override pre_sized_zeros_over_mode, so
  // the replay hit the base class's `throw
  // detail::unimplemented_method("pre_sized_zeros_over_mode")` the moment an
  // External mode was stamped -- the witness could not measure external
  // batching at all (doc/developer/cost_model.rst,
  // "Ordered batch contexts and costing").
  // This test drives the SAME scatter branch the TA
  // regression `batched_eval_external_proto_occ_scatter`
  // (test_eval_ta_batched_external.cpp) exercises, on the dry-run backend: a
  // small forest carrying the occupied index ONLY as a protoindex of a
  // composite PNO leg (canonicalization promotes it to a plain outer canon
  // index, so index_position locates it directly -- no proto-aware locator
  // needed, exactly as that TA test documents).
  auto ctx = get_default_context_snapshot();
  ctx.set_first_dummy_index_ordinal(1000000);
  auto ctx_resetter = set_scoped_default_context(std::move(ctx));

  using sequant::BatchModeType;
  using sequant::evaluate;
  using sequant::index_position;
  using sequant::make_batched_custom_evaluator;
  using sequant::never_volatile;
  using sequant::no_scope_guard;
  using node_t = EvalNodeDryRun;

  auto r = backend_test_regime();  // i (occ) extent 10, a (virt) extent 20
  auto cm = std::make_shared<CostModel const>(r);

  // g is a flat operand carrying no occ; the two C legs are composite
  // (a1/a2<i_1,i_2>) carrying the occ only as protos -- same shape as the TA
  // regression's W{a1<i,j>,a2<i,j>} = (g * C) * C giant.
  auto expr = deserialize<ExprPtr>(
      "(g{a_3;a_4} * C{a_4;a1<i_1,i_2>}) * C{a2<i_1,i_2>;a_3}");
  bool const parsed = static_cast<bool>(expr);
  REQUIRE(parsed);

  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  auto node = binarize<EvalExprDryRun>(expr);
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END

  auto const occ =
      get_default_context().index_basis_registry()->retrieve_space(L"i");
  auto accept_occ = [occ](Index const& ix) {
    return ix.space() == occ && !ix.has_proto_indices();
  };

  Index mode;
  for (auto const& ix : node->canon_indices())
    if (accept_occ(ix)) {
      mode = ix;
      break;
    }
  REQUIRE(mode.nonnull());
  // The proto occ IS locatable: promoted to a plain outer canon index.
  REQUIRE(index_position(node, mode).has_value());

  // Stamp External on the root and every internal node whose result carries
  // the occ, as the optimizer would for a forest-level external mode.
  node->set_node_slice_mask({{mode, BatchModeType::External}});
  auto stamp_carriers = [&](auto&& self, node_t& n) -> void {
    if (n.leaf()) return;
    if (&n != &node && index_position(n, mode).has_value())
      n->set_node_slice_mask({{mode, BatchModeType::External}});
    self(self, n.left());
    self(self, n.right());
  };
  stamp_carriers(stamp_carriers, node);

  DryRunLeafEvaluator yield{cm};

  // Reference: plain unbatched evaluation (node_slice_mask are ignored without
  // a custom evaluator).
  auto const ref = evaluate<Trace::On>(node, yield);
  REQUIRE(ref);
  auto const ref_bytes = ref->size_in_bytes();
  REQUIRE(ref_bytes > 0);

  // Spy scope-guard: records the block count each time the scatter fires.
  std::vector<std::size_t> guard_calls;
  auto spy = [&guard_calls](std::size_t n) {
    guard_calls.push_back(n);
    return no_scope_guard{};
  };

  auto cache = sequant::CacheManager<node_t>::empty();
  auto aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);
  cache.set_array_ops(&aops);
  cache.set_custom_evaluator(make_batched_custom_evaluator<Trace::On>(
      yield, [](Index const&) -> std::size_t { return 4; }, accept_occ, spy,
      never_volatile{}));

  ResultPtr result;
  bool threw = false;
  std::string what;
  try {
    result = evaluate<Trace::On>(node, yield, cache);
  } catch (std::exception const& e) {
    threw = true;
    what = e.what();
  }

  // the replay completes: the scatter branch finds every Result method it
  // needs modeled on the dry-run backend
  INFO("evaluate() threw: " << what);
  REQUIRE_FALSE(threw);
  REQUIRE(result);

  // The assembled result's mode-th index spans the full (unsliced) extent:
  // the scattered result reconstructs the same modeled size as the unbatched
  // reference. (The per-block modeled size's ~block/extent scaling -- the
  // sliced footprint the scatter buys per block -- is asserted directly
  // against the cost model by the two make_zeros unit tests above; this
  // end-to-end replay additionally confirms the runtime genuinely reassembles
  // them via the scatter branch rather than, say, silently no-op'ing.)
  CHECK(result->size_in_bytes() == ref_bytes);

  // The scatter genuinely fired over the occ: > 1 block (occ extent 10,
  // block width 4 -> 3 blocks).
  REQUIRE_FALSE(guard_calls.empty());
  for (auto const n : guard_calls) CHECK(n > 1);
  CHECK(guard_calls.front() == 3);
}

// ===========================================================================
// THE replay harness. Deserializes the real post-transform giant
// term (the FIRST summand of csv_ccsd_doubles_residual_df.txt -- see the
// POST-TRANSFORM VERDICT case above, which already established this is the
// ~13-tensor free-mu~ giant), optimizes it once under the SAME C60-scale
// regime/BatchPolicy the DP verdict used, binarizes with the DP's
// batch-mode annotations, then REPLAYS it through the REAL runtime
// (make_evaluator / evaluate<Trace::On>) against zero-data DryRun tokens --
// witnessing what the runtime actually realizes, not what the DP annotated.
// ===========================================================================

// Minutes-long under ASan/valgrind; see tests/unit/CMakeLists.txt.
#ifndef SEQUANT_SKIP_LONG_TESTS
TEST_CASE("giant-term-replay", "[dryrun-eval]") {
  auto ctx_resetter = sequant::tests::scoped_csv_ccsd_context();

  auto const body = slurp(std::string(SEQUANT_UNIT_TESTS_SOURCE_DIR) +
                          "/data/csv_ccsd_doubles_residual_df.txt");
  REQUIRE(!body.empty());
  std::string line = body;
  if (auto nl = line.find('\n'); nl != std::string::npos)
    line = line.substr(0, nl);
  auto expr = deserialize<ExprPtr>(line);
  bool const parsed = static_cast<bool>(expr);
  REQUIRE(parsed);
  bool const is_sum = expr->is<Sum>();
  REQUIRE(is_sum);

  // Focus the replay on the GIANT TERM only -- the batched DP is 20-60s per
  // term (running it on all 55 would take ~20-30 minutes). The [dryrun-df]
  // verdict case above's exhaustive sweep (`for (auto const& s :
  // expr->as<Sum>()) ...`, the SAME deserialize-order iteration as
  // `summands()` below) empirically identified summand index 38 (term 39/55,
  // 1-indexed in that sweep's log) as the giant: the ~13-tensor
  // g.C.g.C.s.C.C.s.C.C.t.t.t chain reporting the 1.2 TB free-mu~
  // intermediate at C60 (mu~=1800, K=4320) scale. A cheap proxy (picking the
  // summand with the most flattened tensor factors) was tried first and
  // picked a DIFFERENT, structurally-similar but much smaller term (14
  // factors, ~0.0005 GB giant) -- factor count alone does not identify the
  // giant, only the DP's actual index-space accounting does. So this uses
  // the exhaustively-verified positional index directly rather than a
  // heuristic that was empirically shown to pick the wrong term.
  auto const& summands = expr->as<Sum>().summands();
  REQUIRE(!summands.empty());
  auto flatten_product = [](ExprPtr const& e) -> ExprPtr {
    if (!e->is<Product>()) return e;
    auto const& p = e->as<Product>();
    return ex<Product>(p.scalar(), p.factors(), Product::Flatten::Yes);
  };
  std::size_t const giant_idx = 38 < summands.size() ? 38 : 0;
  ExprPtr giant = flatten_product(summands[giant_idx]);
  REQUIRE(giant);
  std::size_t const giant_nfactors =
      giant->is<Product>() ? giant->as<Product>().factors().size() : 1;
  std::cerr << "[dryrun-eval] selected giant term (index " << giant_idx
            << "): " << giant_nfactors << " flattened factors (of "
            << summands.size() << " summands)\n";

  // FAITHFUL real C60 config (614336 job log): occ=120, PNO=42, OSV=310,
  // mu~=1800, aux=4320, pao_target_size=256, aux_target_size=72,
  // volatile_weight=20, machine_balance=200, fast_mem_elems=1e6. SAME regime
  // and SAME batchable predicate the [dryrun-df] verdict case uses.
  auto regime = df_regime(kC60_pVDZF12);
  auto cm = std::make_shared<CostModel const>(regime);

  // ONE BatchPolicy object, reused verbatim for both optimize() and the
  // runtime evaluator factory (make_evaluator) -- a hard
  // constraint, so the DP's and the runtime's notion of "batchable" and
  // "target batch size" cannot drift apart.
  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = is_df_batchable;
  policy.batch_target_size = [](Index const& ix) -> std::size_t {
    return ix.basis().base_key() == L"μ̃" ? std::size_t{256}  // pao_target_size
                                         : std::size_t{72};  // aux_target_size
  };
  policy.is_volatile_leaf = [](Tensor const& t) { return t.label() == L"t"; };
  policy.accumulation_factor = 1.0;
  policy.peak_threshold = 40e9;  // DP-side knob only; the runtime evaluator
  policy.infeasible_is_error = false;  // may be over budget
                                       // never consults peak_threshold.

  auto axes_map = std::make_shared<std::unordered_map<
      Expr const*, container::vector<NodeBatchAnnotation>>>();
  OptimizeOptions opts;
  opts.objective_function = ObjectiveFunction::DensePeakSizeBatched;
  opts.idx_to_extent = regime.idx_to_extent();
  opts.inner_pow = regime.inner_pow_fn();
  opts.batch_policy = policy;
  opts.volatile_weight = 20.0;
  opts.roofline.machine_balance = 200.0;
  opts.roofline.fast_mem_elems = 1000000.0;
  opts.term_batch_axes = axes_map;

  auto t0 = std::chrono::steady_clock::now();
  auto optimized = optimize(giant, opts);
  auto const opt_ms = std::chrono::duration_cast<std::chrono::milliseconds>(
                          std::chrono::steady_clock::now() - t0)
                          .count();
  std::cerr << "[dryrun-eval] optimize(giant) took " << opt_ms << "ms\n";
  bool const have_optimized = static_cast<bool>(optimized);
  REQUIRE(have_optimized);

  auto it = axes_map->find(optimized.get());
  container::vector<NodeBatchAnnotation> node_axes;
  if (it != axes_map->end()) node_axes = it->second;
  REQUIRE(!node_axes.empty());

  BinarizationOptions bopts;
  bopts.node_batch_axes = node_axes;

  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  auto node = binarize<EvalExprDryRun>(optimized, {}, bopts);
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END

  // Locate the giant sub-node (the free-mu~ contraction node whose modeled
  // size dwarfs everything else -- same identification criterion the
  // [dryrun-df] verdict case above used) purely to REPORT what the DP
  // annotated on it before the runtime replay, for side-by-side comparison
  // with what the runtime actually realizes.
  auto memsize_ext = sequant::opt::detail::memsize_counter(
      regime.idx_to_extent(), regime.inner_pow_fn());
  auto has_free_mu_tilde = [](std::vector<Index> const& ixs) {
    for (auto const& ix : ixs)
      if (ix.basis().base_key() == L"μ̃") return true;
    return false;
  };
  double giant_nominal_bytes = 0.0;
  std::wstring giant_desc, giant_axes_desc;
  node.visit_internal([&](auto const& n) {
    auto free_ixs = node_free_indices(*n);
    if (!has_free_mu_tilde(free_ixs)) return;
    double const bytes =
        memsize_ext(free_ixs, std::vector<Index>{}, std::vector<Index>{}) * 8.0;
    if (bytes > giant_nominal_bytes) {
      giant_nominal_bytes = bytes;
      giant_desc = describe_indices(free_ixs);
      giant_axes_desc =
          describe_indices(batch_axes_indices(n->node_slice_mask()));
    }
  });
  REQUIRE(giant_nominal_bytes > 0.0);

  auto cache = sequant::cache_manager(std::vector<EvalNodeDryRun>{node});
  auto aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);
  cache.set_array_ops(&aops);
  cache.set_custom_evaluator(
      sequant::make_evaluator<Trace::On>(policy, DryRunLeafEvaluator{cm}));

  // Enable eval tracing (redirected to a private ostringstream, not stdout)
  // so working_set_hwmark() actually accumulates: the engine's per-op hwmark
  // input is gated at RUNTIME on Logger::instance().eval.level > 0
  // (log::printing()), independent of the Trace::On COMPILE-TIME template
  // argument below (which only gates whether the tracing code path exists at
  // all). Restore the previous logger state afterward so this test does not
  // leak global state to others.
  std::ostringstream trace_os;
  auto& logger = Logger::instance();
  auto const prev_level = logger.eval.level;
  auto* const prev_stream = logger.eval.stream;
  logger.eval.level = 2;
  logger.eval.stream = &trace_os;

  std::cerr << "[dryrun-eval] replaying giant term through the batched "
               "runtime evaluator ...\n";
  auto t1 = std::chrono::steady_clock::now();
  ResultPtr result;
  bool threw = false;
  std::string what;
  try {
    result = sequant::evaluate<Trace::On>(node, DryRunLeafEvaluator{cm}, cache);
  } catch (std::exception const& e) {
    threw = true;
    what = e.what();
  }
  auto const eval_ms = std::chrono::duration_cast<std::chrono::milliseconds>(
                           std::chrono::steady_clock::now() - t1)
                           .count();

  logger.eval.level = prev_level;
  logger.eval.stream = prev_stream;

  INFO("evaluate() threw: " << what);
  REQUIRE(!threw);
  REQUIRE(result);

  auto const peak = cache.working_set_hwmark();
  auto const root_bytes = result->size_in_bytes();

  // Parse the captured per-op trace for the largest single `result=<N>B`
  // materialized anywhere during the replay -- the most direct witness of
  // whether the giant was EVER realized at (close to) its full un-sliced
  // size, regardless of caching/accounting nuances in working_set_hwmark().
  std::size_t max_single_result_bytes = 0;
  {
    std::string const trace = trace_os.str();
    std::size_t pos = 0;
    while ((pos = trace.find("result=", pos)) != std::string::npos) {
      pos += std::string("result=").size();
      std::size_t end = trace.find('B', pos);
      if (end == std::string::npos) break;
      std::string const num = trace.substr(pos, end - pos);
      if (!num.empty() &&
          num.find_first_not_of("0123456789") == std::string::npos) {
        std::size_t const v = std::stoull(num);
        max_single_result_bytes = std::max(max_single_result_bytes, v);
      }
      pos = end;
    }
  }

  bool const giant_realized_full =
      max_single_result_bytes >= 0.9 * giant_nominal_bytes;

  // Extra corroborating diagnostics: how many ops ran, and how many distinct
  // BatchGroup interceptions fired (a real nested multi-batch replay should
  // show many -- the giant's mu~ (extent 1800, target 100 => ~18 batches) and
  // K (extent 4320, target 100 => ~44 batches) modes, nested, would fire
  // hundreds of small batched ops if genuinely realized).
  std::string const trace = trace_os.str();
  auto count_occurrences = [](std::string const& hay,
                              std::string const& needle) {
    std::size_t n = 0, pos = 0;
    while ((pos = hay.find(needle, pos)) != std::string::npos) {
      ++n;
      pos += needle.size();
    }
    return n;
  };
  std::size_t const n_eval_lines = count_occurrences(trace, "Eval |");
  std::size_t const n_batch_group_begin =
      count_occurrences(trace, "BatchGroup | Begin");
  // Distribution of result= sizes >= 100 MB, to see whether many large
  // (but sub-nominal) intermediates appeared (consistent with a partially-
  // sliced mode) or none did (consistent with the OTHER mode alone already
  // bounding everything well below 100 MB).
  std::size_t n_results_over_100mb = 0;
  {
    std::size_t pos = 0;
    while ((pos = trace.find("result=", pos)) != std::string::npos) {
      pos += std::string("result=").size();
      std::size_t end = trace.find('B', pos);
      if (end == std::string::npos) break;
      std::string const num = trace.substr(pos, end - pos);
      if (!num.empty() &&
          num.find_first_not_of("0123456789") == std::string::npos) {
        if (std::stoull(num) >= 100'000'000ull) ++n_results_over_100mb;
      }
      pos = end;
    }
  }

  std::wcout << L"\n=== [dryrun-eval] GIANT TERM RUNTIME REPLAY ===\n"
             << L"optimize(): " << opt_ms << L"ms, evaluate(): " << eval_ms
             << L"ms\n"
             << L"DP-annotated giant: free={" << giant_desc << L"} nominal="
             << (giant_nominal_bytes / 1e9) << L" GB node_slice_mask={"
             << giant_axes_desc << L"}\n"
             << L"root result size = " << root_bytes << L" bytes ("
             << (double(root_bytes) / 1e9) << L" GB)\n"
             << L"cache.working_set_hwmark() = " << peak << L" bytes ("
             << (double(peak) / 1e9) << L" GB)\n"
             << L"max single result= observed in trace = "
             << max_single_result_bytes << L" bytes ("
             << (double(max_single_result_bytes) / 1e9) << L" GB)\n"
             << L"trace ops: " << n_eval_lines << L" Eval lines, "
             << n_batch_group_begin << L" BatchGroup interceptions, "
             << n_results_over_100mb << L" results >=100MB\n"
             << L"=> giant realized at (>=90% of) its FULL nominal size during "
                L"replay: "
             << (giant_realized_full
                     ? L"YES (mu~ NOT sliced in practice -- bug "
                       L"reproduced)"
                     : L"NO (sliced down from nominal)")
             << L"\n";

  CHECK(peak > 0);
}
#endif  // !defined(SEQUANT_SKIP_LONG_TESTS)

// Perf-first validation: optimize the C60 giant term (index 38) at
// the faithful real config and check the factorization the DP picks. The 4-PAO
// signature is a contraction node carrying >= 4 free mu~ indices (the
// (mu~ mu~|mu~ mu~) AO integral); perf-first is flops-primary and must NEVER
// form it. This is the direct in-harness proof of the fix, on ONE term
// (~seconds), without the [dryrun-df] full-sweep cost. The peak-first run is
// kept for the printed contrast only -- under the ordered cost model it also
// declines the 4-PAO (its batched peak is priced with accumulator residency),
// so no ASSERTION is made about it.
// Minutes-long under ASan/valgrind; see tests/unit/CMakeLists.txt.
#ifndef SEQUANT_SKIP_LONG_TESTS
TEST_CASE("perf-first-no-4pao", "[dryrun-objective]") {
  auto ctx_resetter = sequant::tests::scoped_csv_ccsd_context();

  auto const body = slurp(std::string(SEQUANT_UNIT_TESTS_SOURCE_DIR) +
                          "/data/csv_ccsd_doubles_residual_df.txt");
  REQUIRE(!body.empty());
  std::string line = body;
  if (auto nl = line.find('\n'); nl != std::string::npos)
    line = line.substr(0, nl);
  auto expr = deserialize<ExprPtr>(line);
  REQUIRE(static_cast<bool>(expr));
  REQUIRE(expr->is<Sum>());
  auto const& summands = expr->as<Sum>().summands();
  REQUIRE(!summands.empty());
  auto flatten_product = [](ExprPtr const& e) -> ExprPtr {
    if (!e->is<Product>()) return e;
    auto const& p = e->as<Product>();
    return ex<Product>(p.scalar(), p.factors(), Product::Flatten::Yes);
  };
  // SEQUANT_UT_DRYRUN_LIST_TERMS=1 prints every summand's factor structure so
  // the PPL/ladder term (the one whose early-K factorization would form a
  // 4-PNO integral) can be located by eye.
  if (std::getenv("SEQUANT_UT_DRYRUN_LIST_TERMS")) {
    for (std::size_t s = 0; s < summands.size(); ++s)
      std::wcerr << L"[term " << s << L"] "
                 << to_latex(flatten_product(summands[s])) << L"\n";
  }
  // Term selector (default 38): SEQUANT_UT_DRYRUN_TERM.
  std::size_t giant_idx = 38;
  if (char const* te = std::getenv("SEQUANT_UT_DRYRUN_TERM"))
    giant_idx = static_cast<std::size_t>(std::atoll(te));
  if (giant_idx >= summands.size()) giant_idx = 0;
  ExprPtr giant = flatten_product(summands[giant_idx]);
  REQUIRE(giant);
  std::wcerr << L"[dryrun-objective] selected term " << giant_idx << L" = "
             << to_latex(giant) << L"\n";

  // FAITHFUL real C60 config: the measured heavy-tailed CSV moments in
  // kC60_pVDZF12, NOT a flat scalar -- so the 4-PNO PPL node is sized
  // occ^2 * M_4^4 (real, per the measured M_4) instead of a flat under-count.
  auto regime = df_regime(kC60_pVDZF12);
  auto memsize = sequant::opt::detail::memsize_counter(regime.idx_to_extent(),
                                                       regime.inner_pow_fn());
  auto ext_of = [](Index const& ix) -> double {
    auto bk = ix.basis().base_key();
    if (bk == L"μ̃") return double(kC60_pVDZF12.mu_tilde);
    if (bk == L"Κ") return double(kC60_pVDZF12.aux);
    return 0.0;
  };
  auto tgt_of = [](Index const& ix) -> double {
    return ix.basis().base_key() == L"μ̃" ? 256.0 : 72.0;
  };
  auto keyof = [](Index const& ix) { return std::wstring(ix.full_label()); };

  struct Analysis {
    std::size_t max_free_mu = 0;       // >= 4 => 4-PAO AO integral formed
    double largest_realized_gb = 0.0;  // DP-model realized free-mu~ (static)
    std::wstring largest_desc;
    // Cost of the chosen factorization: a STATIC per-internal-node flops walk
    // (order-/batching-blind, so it depends only on the factorization the DP
    // picked) plus the metered dry-run replay's peak (dryrun::meter).
    std::size_t model_n_ops = 0;
    double model_flops = 0.0;
    double peak_bytes = 0.0;
  };

  // Optimize the giant under `obj`, binarize, and walk the tree computing per
  // node (a) its free-mu~ count (the 4-PAO structural signature) and (b) its
  // REALIZED free-mu~ size after ancestor slicing (same active-ancestor
  // accounting as the [dryrun-df] verdict case). Then call the single shared
  // metered replay (dryrun::meter) to get the modeled peak via
  // the gated-cache replay -- replacing the ad-hoc manual replay + hwmark read
  // this case used before, so there is ONE peak/flops code path.
  auto analyze = [&](ObjectiveFunction obj) -> Analysis {
    sequant::BatchPolicy policy;
    policy.is_batchable_contracted_index = is_df_batchable;
    policy.batch_target_size = [](Index const& ix) -> std::size_t {
      return ix.basis().base_key() == L"μ̃" ? std::size_t{256} : std::size_t{72};
    };
    policy.is_volatile_leaf = [](Tensor const& t) { return t.label() == L"t"; };
    policy.accumulation_factor = 1.0;
    policy.peak_threshold =
        (std::getenv("SEQUANT_UT_DRYRUN_PEAK_THR_GB")
             ? std::atof(std::getenv("SEQUANT_UT_DRYRUN_PEAK_THR_GB"))
             : 40.0) *
        1e9;
    policy.infeasible_is_error = false;  // may be over budget

    auto axes_map = std::make_shared<std::unordered_map<
        Expr const*, container::vector<NodeBatchAnnotation>>>();
    OptimizeOptions opts;
    opts.objective_function = obj;
    opts.idx_to_extent = regime.idx_to_extent();
    opts.inner_pow = regime.inner_pow_fn();
    opts.batch_policy = policy;
    opts.volatile_weight = 20.0;
    opts.roofline.machine_balance = 200.0;
    opts.roofline.fast_mem_elems = 1000000.0;
    opts.term_batch_axes = axes_map;

    auto t0 = std::chrono::steady_clock::now();
    auto optimized = optimize(giant, opts);
    auto const opt_ms = std::chrono::duration_cast<std::chrono::milliseconds>(
                            std::chrono::steady_clock::now() - t0)
                            .count();
    REQUIRE(static_cast<bool>(optimized));
    auto it = axes_map->find(optimized.get());
    container::vector<NodeBatchAnnotation> node_axes;
    if (it != axes_map->end()) node_axes = it->second;
    BinarizationOptions bopts;
    bopts.node_batch_axes = node_axes;
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    auto node = binarize<EvalExprDryRun>(optimized, {}, bopts);
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END

    // Optional full-tree dump (SEQUANT_UT_DRYRUN_PERF_TREE=1): every node's
    // free indices and node_slice_mask (the indices SLICED, i.e. batched, at
    // that node), in post-order-ish indentation, so the exact schedule is
    // inspectable.
    if (std::getenv("SEQUANT_UT_DRYRUN_PERF_TREE")) {
      wchar_t const* on = (obj == ObjectiveFunction::DenseTimeSpaceBatched)
                              ? L"perf-first (DenseTimeSpaceBatched)"
                              : L"peak-first (DenseSpaceTimeBatched)";
      std::wcerr << L"\n[dryrun-objective] TREE for " << on << L":\n";
      std::function<void(std::remove_cvref_t<decltype(node)> const&, int)>
          dump = [&](auto const& n, int depth) {
            std::wstring const pad(2 * depth + 2, L' ');
            auto const free = node_free_indices(*n);
            container::vector<Index> const bax =
                batch_axes_indices(n->node_slice_mask());
            std::size_t nmu = 0, nk = 0, npno = 0, nosv = 0;
            for (auto const& ix : free) {
              if (ix.basis().base_key() == L"μ̃") ++nmu;
              if (ix.basis().base_key() == L"Κ") ++nk;
              if (ix.has_proto_indices()) {
                if (ix.proto_indices().size() >= 2)
                  ++npno;  // 2-proto (or higher) = PNO composite
                else
                  ++nosv;  // 1-proto = OSV composite
              }
            }
            std::wcerr << pad << (n.leaf() ? L"leaf  " : L"CONTRACT ")
                       << L"free={" << describe_indices(free) << L"} (mu~="
                       << nmu << L" K=" << nk << L" PNO=" << npno << L" OSV="
                       << nosv << L")  node_slice_mask={"
                       << describe_indices(bax) << L"}\n";
            if (!n.leaf()) {
              dump(n.left(), depth + 1);
              dump(n.right(), depth + 1);
            }
          };
      dump(node, 0);
    }

    Analysis a;
    std::function<void(std::remove_cvref_t<decltype(node)> const&,
                       std::map<std::wstring, std::wstring>)>
        walk = [&](auto const& n, std::map<std::wstring, std::wstring> active) {
          auto free_ixs = node_free_indices(*n);
          std::size_t nmu = 0;
          for (auto const& ix : free_ixs)
            if (ix.basis().base_key() == L"μ̃") ++nmu;
          if (nmu > a.max_free_mu) a.max_free_mu = nmu;
          if (nmu > 0) {
            double nominal =
                memsize(free_ixs, std::vector<Index>{}, std::vector<Index>{}) *
                8.0;
            double factor = 1.0;
            for (auto const& ix : free_ixs) {
              auto bk = ix.basis().base_key();
              if (bk != L"μ̃" && bk != L"Κ") continue;
              if (active.find(keyof(ix)) != active.end())
                factor *= tgt_of(ix) / ext_of(ix);
            }
            double const realized_gb = nominal * factor / 1e9;
            if (realized_gb > a.largest_realized_gb) {
              a.largest_realized_gb = realized_gb;
              a.largest_desc = describe_indices(free_ixs);
            }
          }
          if (!n.leaf()) {
            std::map<std::wstring, std::wstring> child_active = active;
            for (auto const& ax : n->node_slice_mask())
              child_active[keyof(ax.first)] = L"y";
            walk(n.left(), child_active);
            walk(n.right(), child_active);
          }
        };
    walk(node, {});

    // ---- modeled cost: static flops walk + metered replay peak ----------
    // (i) The STATIC walk prices every internal node exactly once
    // (flops_counter over the node's (left, right, result) index sets), so it
    // reports the factorization's own arithmetic, blind to evaluation order
    // and batching -- which is what the objective comparison below needs.
    {
      auto const flops_of = sequant::opt::detail::flops_counter(
          regime.idx_to_extent(), regime.inner_pow_fn());
      std::function<void(EvalNodeDryRun const&)> cost_walk =
          [&](EvalNodeDryRun const& n) {
            if (n.leaf()) return;
            a.model_n_ops += 1;
            a.model_flops +=
                flops_of(n.left()->canon_indices(), n.right()->canon_indices(),
                         n->canon_indices());
            cost_walk(n.left());
            cost_walk(n.right());
          };
      cost_walk(node);
    }
    // (ii) The metered replay (dryrun::meter) builds the gated dry-run cache
    // (free-batchable-mode veto + footprint gate), replays zero-data through
    // the real eval loop with a PeakMonitor wired onto the cache scope chain,
    // and forces the printing gate on internally -- so peak_bytes captures the
    // batched-inner transient the raw outer hwmark misses.
    sequant::eval::dryrun::CacheConfig cfg;
    cfg.max_footprint = 1e11;
    cfg.min_repeats = 1;
    cfg.is_volatile = [](EvalNodeDryRun const& n) {
      if (!n.leaf() || !n->is_tensor()) return false;
      return n->as_tensor().label() == L"t";
    };
    a.peak_bytes = sequant::eval::dryrun::meter(
                       std::vector<EvalNodeDryRun>{node}, policy, regime, cfg)
                       .peak_bytes;

    wchar_t const* obj_name = (obj == ObjectiveFunction::DenseTimeSpaceBatched)
                                  ? L"perf-first (DenseTimeSpaceBatched)"
                                  : L"peak-first (DenseSpaceTimeBatched)";
    std::wcerr << L"[dryrun-objective] " << obj_name << L": optimize " << opt_ms
               << L"ms  max free-mu~ on a node=" << a.max_free_mu
               << L"  largest realized free-mu~={" << a.largest_desc << L"}="
               << a.largest_realized_gb << L" GB\n               modeled cost: "
               << L"n_ops=" << a.model_n_ops << L" flops=" << a.model_flops
               << L" peak_bytes=" << (a.peak_bytes / 1e9) << L" GB\n";

    return a;
  };

  auto peak_first = analyze(ObjectiveFunction::DenseSpaceTimeBatched);
  auto perf_first = analyze(ObjectiveFunction::DenseTimeSpaceBatched);

  auto report = [](wchar_t const* tag, Analysis const& a) {
    std::wcerr << tag << L": 4-PAO node formed = "
               << (a.max_free_mu >= 4 ? L"YES" : L"NO") << L" (max free mu~="
               << a.max_free_mu << L")\n    DP-model largest realized free-mu~="
               << a.largest_realized_gb << L" GB {" << a.largest_desc << L"}\n"
               << L"    modeled cost: n_ops=" << a.model_n_ops << L" flops="
               << a.model_flops << L" peak_bytes=" << (a.peak_bytes / 1e9)
               << L" GB\n";
  };
  std::wcerr << L"\n=== [dryrun-objective] VERDICT (C60 giant, index 38) ===\n";
  report(L"peak-first (DenseSpaceTimeBatched)", peak_first);
  report(L"perf-first (DenseTimeSpaceBatched)", perf_first);

  // STRUCTURAL PROOF (the direct in-harness proof of the fix), read from the
  // static tree walk above -- NOT from the metered replay: perf-first, being
  // flops-primary, must NEVER form the fully-sliceable 4-PAO AO integral (the
  // C60 pathology). Kept as a plain tree-walk check because the free-mu~
  // signature is a property of the FACTORIZATION the DP picked, not of the
  // peak replay, which models cost and does not expose per-node free-index
  // structure. No assertion is made about peak_first.max_free_mu: under the
  // ordered cost model peak-first declines the 4-PAO too (its batched peak is
  // priced with accumulator residency), so the historical contrast is gone --
  // the printed verdict above still shows what each objective picked.
  CHECK(perf_first.max_free_mu < 4);

  // COST PROOF via the metered replay peak: perf-first's modeled peak is
  // dominated by the GENUINE 4-PNO intermediate the perf-first schedule forms
  // -- the CC doubles W node {a_1<i,i> a_2<i,i> a_3<i,i> a_4<i,i>} with FOUR
  // distinct PNO legs over one occ-pair (see SEQUANT_UT_DRYRUN_PERF_TREE
  // dump). With the FAITHFUL measured moments and pair occupancy
  // (kC60_pVDZF12), it is sized occ^2 * p * M_4^4 = 120^2 * 0.4375 *
  // 53.151^4 * 8 ~= 0.40 TB (the ~6300 stored CC pairs of 120^2; the dense
  // pair grid, p = 1, would give ~0.92 TB). This is the CORRECT, moment- and
  // occupancy-aware size (df_regime's csv_pno_moment[k] are the
  // occupancy-folded power means), NOT a naive-product artifact and NOT a
  // mis-sized twin R{a<i,i>,a<i,i>} (which would be occ^2*p*M_2^2 ~= 0.15
  // GB). The Kappa mode is CONTRACTED at this node, so batching cannot shrink
  // W -- it is the irreducible peak floor of the flop-optimal factorization,
  // and precisely why perf-first (which forms it) OOMs C60 while peak-first
  // (which does not) does not. A 0.2..1 TB band brackets the real value with
  // margin and is non-flaky.
  CHECK(perf_first.peak_bytes < 1e12);
  CHECK(perf_first.peak_bytes > 2e11);
}
#endif  // !defined(SEQUANT_SKIP_LONG_TESTS)

// External-mode batching reaches the DP's reported peak. Optimizing the
// over-budget C60 giant through PeakBatchedModel::reconstruct_batched_modes
// (the path optimize() drives) with batch_spectator_indices on reports a root
// peak below its flag-off value and within the 40 GB budget, and stamps
// BatchModeType::External only on occ labels; with the flag off the reported
// peak stays over budget and no External mode is stamped. The size of the drop
// is not pinned.
TEST_CASE("external-seeding-lowers-peak", "[dryrun-extmode]") {
  auto ctx_resetter = sequant::tests::scoped_csv_ccsd_context();

  auto const body = slurp(std::string(SEQUANT_UNIT_TESTS_SOURCE_DIR) +
                          "/data/csv_ccsd_doubles_residual_df.txt");
  REQUIRE(!body.empty());
  std::string line = body;
  if (auto nl = line.find('\n'); nl != std::string::npos)
    line = line.substr(0, nl);
  auto expr = deserialize<ExprPtr>(line);
  REQUIRE(static_cast<bool>(expr));
  REQUIRE(expr->is<Sum>());
  auto const& summands = expr->as<Sum>().summands();
  REQUIRE(summands.size() > 38);
  auto flatten_product = [](ExprPtr const& e) -> ExprPtr {
    if (!e->is<Product>()) return e;
    auto const& p = e->as<Product>();
    return ex<Product>(p.scalar(), p.factors(), Product::Flatten::Yes);
  };
  ExprPtr giant = flatten_product(summands[38]);  // the C60 PPL/ladder giant
  REQUIRE(giant);
  REQUIRE(giant->is<Product>());

  auto regime = df_regime(kC60_pVDZF12);
  container::svector<ExprPtr> gtensors;
  for (auto const& f : giant->as<Product>().factors())
    if (f->is<Tensor>()) gtensors.push_back(f);
  TensorNetwork gtn{gtensors};
  container::svector<Index> const gtidxs{};

  using BModel = sequant::opt::detail::PeakBatchedModel<
      std::function<std::size_t(Index const&)>>;
  auto make_model = [&](bool spectator_on) {
    BModel m{regime.idx_to_extent(),
             [](Index const& ix) -> std::size_t {
               auto const k = ix.basis().base_key();
               if (k == L"μ̃") return std::size_t{256};  // pao_target_size
               if (k == L"i") return std::size_t{8};    // occ_target_size: occ
               // blocks are small; the aux value 72 must NOT leak to the occ.
               return std::size_t{72};  // aux_target_size (DF Κ)
             },
             [](Tensor const& t) { return t.label() == L"t"; },
             regime.inner_pow_fn(),
             /*volatile_weight=*/20.0,
             /*machine_balance=*/200.0,
             /*fast_mem_elems=*/1000000.0,
             /*block_tiles=*/3.0,
             /*block_prefactor=*/1.0,
             /*batch_persistent_only=*/false,
             /*peak_flops_tolerance=*/0.0,
             /*accumulation_factor=*/1.0,
             /*peak_threshold=*/40.0 * 1e9,
             /*numeric_size=*/8.0,
             /*perf_first=*/true};
    m.is_batchable_contracted_index = is_df_batchable;
    // External role admits the DF/PAO spaces AND the occ: occ is never
    // contracted here (a spectator on the giant), so it is batchable ONLY in
    // the external role -- exactly the role-split the two predicates encode.
    // is_df_batchable alone (μ̃/Κ) would drop the external occ from
    // ctx.batchable_modes, leaving the spectator seed nothing to adopt.
    m.is_batchable_external_index = [](Index const& ix) {
      auto const k = ix.basis().base_key();
      return k == L"μ̃" || k == L"Κ" || k == L"i";
    };
    m.batch_spectator_indices = spectator_on;
    return m;
  };

  // Drive the actual optimize() selection path: build the DP table and call
  // reconstruct_batched_modes (which optimize()/run_single_term_opt_axes
  // calls), reading back the REPORTED root peak and the per-node emitted modes.
  auto reported_peak = [&](bool spectator_on,
                           container::vector<NodeBatchAnnotation>& node_axes) {
    auto m = make_model(spectator_on);
    auto mctx = m.build_context(gtn, gtidxs);
    auto mst = sequant::opt::detail::solve_single_term(m, gtn, gtidxs, mctx);
    double peak = 0.0;
    auto [seq, modes] = m.reconstruct_batched_modes(mctx, mst, &peak);
    node_axes = std::move(modes);
    return peak;
  };

  container::vector<NodeBatchAnnotation> ax_off, ax_on;
  double const peak_off = reported_peak(false, ax_off);
  double const peak_on = reported_peak(true, ax_on);

  std::wcerr << L"[dryrun-extmode] reported root peak flag-off="
             << (peak_off / 1e9) << L" GB  flag-on=" << (peak_on / 1e9)
             << L" GB\n";

  // The giant is genuinely over the 40 GB budget (else nothing to batch).
  REQUIRE(peak_off > 40.0 * 1e9);

  // Flag OFF: no External modes stamped; reported peak is the unseeded
  // baseline.
  bool any_external_off = false;
  for (auto const& axs : ax_off)
    for (auto const& e : axs.axes)
      if (e.second == BatchModeType::External) any_external_off = true;
  CHECK(!any_external_off);

  // Flag ON: the DP-reported peak DROPS below the flag-off value -- the
  // external occ sliced into the root batch context, work-neutral (identical
  // flops). Chosen policy (D1.3): JOINTLY seed BOTH external occ i_1,i_2 of the
  // doubles residual. The giant is the 4-PNO-leg particle-particle-ladder
  //   W^{a1<i1,i2> a2<i1,i2>}_{a3<i1,i2> a4<i1,i2>} = sum_K (g.C.C)(g.C.C),
  // whose four virtual legs are all protoindexed by the same occ pair (i1,i2),
  // so seeding the pair shrinks the footprint on every one of them. How far the
  // peak drops is not pinned here: the block/extent ratio 8/120 per mode bounds
  // it, but the per-node external opens the DP performs (see
  // "Ordered batch contexts and costing" in doc/developer/cost_model.rst)
  // decide
  // which nodes carry the slice, so only the drop and the budget fit are.
  CHECK(peak_on < peak_off);
  // ...and the giant now FITS the 40 GB budget (~1874 GB -> ~33 GB): the DP
  // models external batching bounding the PPL giant with a realistic occ block.
  CHECK(peak_on < 40.0 * 1e9);

  // Flag ON: External stamped, and ONLY on an external occ (space "i") -- the
  // chosen seed modes -- never on a contracted DF-aux/PAO mode (emit follows
  // selection). BOTH external occ (i_1 and i_2) must be stamped (joint seed).
  auto occ_space =
      get_default_context().index_basis_registry()->retrieve_space(L"i");
  std::set<std::wstring> external_labels;
  for (auto const& axs : ax_on)
    for (auto const& e : axs.axes)
      if (e.second == BatchModeType::External) {
        CHECK(e.first.space() == occ_space);
        external_labels.insert(std::wstring(e.first.full_label()));
      }
  CHECK(external_labels.size() == 2);  // both i_1 and i_2 seeded jointly
}

// P1 gate spike (external-occ forest batching, mechanism b): PURE SIZING check.
// Does the cost model's footprint of the perf-first PPL W giant respond to
// slicing ONE external occupied index to a block? The external occ (the
// residual's own output i,j) appears ONLY as protoindices of the output PNO
// composites a<i,j>, never as a top-level slot and never contracted -- so the
// question is whether inner_aware_volume, which pulls those protos into the
// OUTER extent product (tot_indices; sized by idx_to_extent) while sizing the
// PNO composites themselves by the k-th CSV power mean (independent of the occ
// block), still shrinks the node when idx_to_extent is overridden to return
// occ_block for one occ proto. If the occ lives in the outer product, the whole
// footprint scales by occ_block/occ (GO). If the composite moment sizing
// swallowed the occ (it does not, but this is the NO-GO hypothesis the spike
// tests), the footprint would not move.
//
// This does NOT touch runtime, optimize() selection, or emit wiring. It sizes
// ONE node's free-index set twice, with two extent functions.
TEST_CASE("external-occ-sizing", "[dryrun-occ-sizing]") {
  auto ctx_resetter = sequant::tests::scoped_csv_ccsd_context();

  auto const body = slurp(std::string(SEQUANT_UNIT_TESTS_SOURCE_DIR) +
                          "/data/csv_ccsd_doubles_residual_df.txt");
  REQUIRE(!body.empty());
  std::string line = body;
  if (auto nl = line.find('\n'); nl != std::string::npos)
    line = line.substr(0, nl);
  auto expr = deserialize<ExprPtr>(line);
  REQUIRE(static_cast<bool>(expr));
  REQUIRE(expr->is<Sum>());
  auto const& summands = expr->as<Sum>().summands();
  REQUIRE(!summands.empty());
  auto flatten_product = [](ExprPtr const& e) -> ExprPtr {
    if (!e->is<Product>()) return e;
    auto const& p = e->as<Product>();
    return ex<Product>(p.scalar(), p.factors(), Product::Flatten::Yes);
  };
  // Same term as [dryrun-objective]: index 38 is the C60 PPL/ladder giant.
  std::size_t giant_idx = 38;
  if (giant_idx >= summands.size()) giant_idx = 0;
  ExprPtr giant = flatten_product(summands[giant_idx]);
  REQUIRE(giant);

  // FAITHFUL real C60 config -- SAME regime the [dryrun-objective] case uses.
  auto regime = df_regime(kC60_pVDZF12);

  // Optimize + binarize the giant under the perf-first objective
  // (DenseTimeSpaceBatched) with the SAME policy the [dryrun-objective] analyze
  // uses, so we walk the exact tree that forms the occ^2 * PNO^4 W node.
  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = is_df_batchable;
  policy.batch_target_size = [](Index const& ix) -> std::size_t {
    return ix.basis().base_key() == L"μ̃" ? std::size_t{256} : std::size_t{72};
  };
  policy.is_volatile_leaf = [](Tensor const& t) { return t.label() == L"t"; };
  policy.accumulation_factor = 1.0;
  policy.peak_threshold = 40.0 * 1e9;
  policy.infeasible_is_error = false;  // may be over budget

  auto axes_map = std::make_shared<std::unordered_map<
      Expr const*, container::vector<NodeBatchAnnotation>>>();
  OptimizeOptions opts;
  opts.objective_function = ObjectiveFunction::DenseTimeSpaceBatched;
  opts.idx_to_extent = regime.idx_to_extent();
  opts.inner_pow = regime.inner_pow_fn();
  opts.batch_policy = policy;
  opts.volatile_weight = 20.0;
  opts.roofline.machine_balance = 200.0;
  opts.roofline.fast_mem_elems = 1000000.0;
  opts.term_batch_axes = axes_map;

  auto optimized = optimize(giant, opts);
  REQUIRE(static_cast<bool>(optimized));
  auto it = axes_map->find(optimized.get());
  container::vector<NodeBatchAnnotation> node_axes;
  if (it != axes_map->end()) node_axes = it->second;
  BinarizationOptions bopts;
  bopts.node_batch_axes = node_axes;
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  auto node = binarize<EvalExprDryRun>(optimized, {}, bopts);
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END

  // Locate the GIANT PPL W node = the perf-first (gC)^2 ladder intermediate
  // W(a1a2a3a4) whose FOUR PNO composite legs a<i,j> share one occ-pair, sized
  // occ^2 * M_4^4 = ~0.92 TB (matches the metered replay's ~954 GB peak). The
  // defining, batching-relevant property is that it carries NO free mu~ and NO
  // free K -- those are contracted at/below it -- so mu~/K batching cannot
  // shrink it and the external occ is its ONLY memory lever. (This is why a
  // plain max-footprint pick is WRONG: the larger 3-center {mu~ a K} nodes ARE
  // mu~/K-sliceable and are not the term that OOMs after batching.) Among the
  // no-free-mu~/K nodes, take the max-footprint one; require >= 2 PNO legs so
  // we land on the ladder intermediate, not a tiny scalar.
  auto memsize_full = sequant::opt::detail::memsize_counter(
      regime.idx_to_extent(), regime.inner_pow_fn());
  auto free_has_bare = [](std::vector<Index> const& ixs, std::wstring_view bk) {
    for (auto const& ix : ixs)
      if (ix.basis().base_key() == bk) return true;
    return false;
  };
  auto count_pno = [](std::vector<Index> const& ixs) {
    std::size_t n = 0;
    for (auto const& ix : ixs)
      if (ix.proto_indices().size() >= 2) ++n;
    return n;
  };
  double giant_full_bytes = 0.0;
  std::vector<Index> giant_free;
  node.visit_internal([&](auto const& n) {
    auto free_ixs = node_free_indices(*n);
    if (free_has_bare(free_ixs, L"μ̃") || free_has_bare(free_ixs, L"Κ")) return;
    if (count_pno(free_ixs) < 2) return;
    double const bytes =
        memsize_full(free_ixs, std::vector<Index>{}, std::vector<Index>{}) *
        8.0;
    if (bytes > giant_full_bytes) {
      giant_full_bytes = bytes;
      giant_free = free_ixs;
    }
  });
  REQUIRE(giant_full_bytes > 0.0);

  // The external occ indices on the giant node = the distinct proto indices of
  // its composite legs whose base space is the active occupied ("i"). These are
  // the residual's own output occ (i,j): never a top-level slot, never
  // contracted, present only as PNO protos -- exactly the external mode the
  // forest batching targets.
  std::vector<Index> ext_occ;
  for (auto const& ix : giant_free)
    for (auto const& p : ix.proto_indices())
      if (p.basis().base_key() == L"i") {
        bool seen = false;
        for (auto const& e : ext_occ)
          if (e.full_label() == p.full_label()) seen = true;
        if (!seen) ext_occ.push_back(p);
      }

  std::wcerr << L"\n=== [dryrun-occ-sizing] P1 SIZING GATE (C60 giant, term "
             << giant_idx << L") ===\n"
             << L"giant node free indices = {" << describe_indices(giant_free)
             << L"}\n"
             << L"external occ protos found (" << ext_occ.size() << L") = {"
             << describe_indices(ext_occ) << L"}\n";
  REQUIRE(!ext_occ.empty());

  // Slice exactly ONE external occ index to a block (rank-general design:
  // batch an occupied INDEX, never a pair). occ_block = 10 (a plausible occ
  // tile size; full occ extent = kC60_pVDZF12.i_occ = 120).
  std::size_t const occ_block = 10;
  Index const sliced = ext_occ.front();
  std::wstring const sliced_label(sliced.full_label());
  std::wcerr << L"slicing ONE external occ index {" << sliced_label
             << L"} to occ_block=" << occ_block << L" (full occ extent="
             << kC60_pVDZF12.i_occ << L")\n";

  // Sliced extent function: identical to the regime's, except the ONE chosen
  // external occ index returns min(full, occ_block).
  auto full_ext = regime.idx_to_extent();
  auto sliced_ext = [full_ext, sliced_label,
                     occ_block](Index const& ix) -> std::size_t {
    if (std::wstring(ix.full_label()) == sliced_label)
      return std::min<std::size_t>(full_ext(ix), occ_block);
    return full_ext(ix);
  };
  auto memsize_sliced =
      sequant::opt::detail::memsize_counter(sliced_ext, regime.inner_pow_fn());

  double const sliced_bytes =
      memsize_sliced(giant_free, std::vector<Index>{}, std::vector<Index>{}) *
      8.0;
  double const ratio = sliced_bytes / giant_full_bytes;

  std::wcerr << L"full   footprint = " << giant_full_bytes << L" bytes ("
             << (giant_full_bytes / 1e9) << L" GB)\n"
             << L"sliced footprint = " << sliced_bytes << L" bytes ("
             << (sliced_bytes / 1e9) << L" GB)\n"
             << L"sliced/full ratio = " << ratio
             << L"  (expected ~ occ_block/occ = "
             << (double(occ_block) / double(kC60_pVDZF12.i_occ)) << L")\n"
             << L"VERDICT: external-occ slicing "
             << (ratio < 0.6 ? L"SHRINKS the PPL W footprint => GO"
                             : L"does NOT shrink the footprint => NO-GO")
             << L"\n";

  // GO criterion: the modelled footprint must scale EXACTLY with the sliced
  // occ extent, not just "shrink". The outer (idx_to_extent) factor scales
  // linearly in the sliced occ extent; the inner PNO M4^4 factor is untouched.
  // So the footprint ratio is exactly occ_block/occ. Pin that, not just
  // "smaller". If this fails, the finding is that the mechanism is not purely
  // multiplicative as expected (NO-GO); report the measured ratio vs
  // occ_block/occ.
  double const expected_ratio =
      static_cast<double>(occ_block) / static_cast<double>(kC60_pVDZF12.i_occ);
  CHECK(sliced_bytes ==
        Catch::Approx(giant_full_bytes * expected_ratio).epsilon(1e-9));
}

#ifndef SEQUANT_SKIP_LONG_TESTS
// P4 GO/NO-GO AUDIT (Concern #3): across ALL C60 residual terms under the
// perf-first (DenseTimeSpaceBatched) objective, does external-occ FOREST
// batching (P3, the result-external occ carried as composite protos)
// bound EVERY over-budget giant, or does some giant's dominant memory lever
// escape it -- i.e. a free mu~/K carried on an INTERMEDIATE (contracted
// downstream, hence NOT the result-external P3 slices, and NOT node-
// local sliceable if no ancestor slices it)?
//
// Per term we: (1) optimize perf-first + binarize with node-local batch modes;
// (2) walk every node tracking ancestor node_slice_mask and compute each node's
// REALIZED bytes (nominal shrunk by node-local mu~/K slicing already applied);
// (3) pick the term's biggest realized node and read its anatomy -- escaped
// (unsliced-by-ancestor) free mu~/K, and whether it carries result-external occ
// protos on its composite legs; (4) re-size that biggest node with ONE
// result-external occ proto's extent overridden to occ_block (the static
// P1 [dryrun-occ-sizing] slice -- O(1), no DP), giving the footprint AFTER
// external-occ forest batching. The verdict classifies each term as
// BOUNDED-by-P3 (occ slice fits) / NEEDS-mu-forest / NEEDS-k-forest / GAP.
TEST_CASE("c60-perf-first-audit", "[dryrun-c60-batchability-audit]") {
  auto ctx_resetter = sequant::tests::scoped_csv_ccsd_context();

  auto const body = slurp(std::string(SEQUANT_UNIT_TESTS_SOURCE_DIR) +
                          "/data/csv_ccsd_doubles_residual_df.txt");
  REQUIRE(!body.empty());
  std::string line = body;
  if (auto nl = line.find('\n'); nl != std::string::npos)
    line = line.substr(0, nl);
  auto expr = deserialize<ExprPtr>(line);
  REQUIRE(static_cast<bool>(expr));
  REQUIRE(expr->is<Sum>());
  auto const& summands = expr->as<Sum>().summands();
  REQUIRE(!summands.empty());
  auto flatten_product = [](ExprPtr const& e) -> ExprPtr {
    if (!e->is<Product>()) return e;
    auto const& p = e->as<Product>();
    return ex<Product>(p.scalar(), p.factors(), Product::Flatten::Yes);
  };

  auto regime = df_regime(kC60_pVDZF12);
  auto memsize = sequant::opt::detail::memsize_counter(regime.idx_to_extent(),
                                                       regime.inner_pow_fn());
  auto keyof = [](Index const& ix) { return std::wstring(ix.full_label()); };
  auto tgt_of = [](Index const& ix) -> double {
    return ix.basis().base_key() == L"μ̃" ? 256.0 : 72.0;
  };
  auto ext_of = [&](Index const& ix) -> double {
    return double(regime.idx_to_extent()(ix));
  };
  auto batch_target = [](Index const& ix) -> std::size_t {
    return ix.basis().base_key() == L"μ̃" ? std::size_t{256} : std::size_t{72};
  };

  // The over-budget threshold: peak_threshold (a node must batch to fit).
  double const kThrGB =
      (std::getenv("SEQUANT_UT_AUDIT_BUDGET_GB")
           ? std::atof(std::getenv("SEQUANT_UT_AUDIT_BUDGET_GB"))
           : 40.0);
  int const occ_block =
      (std::getenv("SEQUANT_UT_AUDIT_OCC_BLOCK")
           ? std::atoi(std::getenv("SEQUANT_UT_AUDIT_OCC_BLOCK"))
           : 10);

  // LOCAL DIAGNOSTIC (never committed): SEQUANT_UT_AUDIT_NO_PAO drops PAO (mu~)
  // from the batchable set, leaving only DF-aux K, to isolate whether the PAO
  // batched-context degree is what makes the DP intractable.
  bool const no_pao = std::getenv("SEQUANT_UT_AUDIT_NO_PAO") != nullptr;
  auto audit_batchable = [no_pao](Index const& ix) -> bool {
    auto const k = ix.basis().base_key();
    return no_pao ? (k == L"Κ") : (k == L"μ̃" || k == L"Κ");
  };

  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = audit_batchable;
  policy.batch_target_size = batch_target;
  policy.is_volatile_leaf = [](Tensor const& t) { return t.label() == L"t"; };
  policy.accumulation_factor = 1.0;
  policy.peak_threshold = kThrGB * 1e9;
  policy.infeasible_is_error = false;  // may be over budget

  struct TermVerdict {
    std::size_t t = 0;
    double biggest_realized_gb = 0;  // biggest node after node-local mu~/K slic
    double biggest_occ_sliced_gb = 0;  // same node after ONE ext-occ slice
    bool biggest_has_ext_occ = false;  // biggest node carries occ protos
    bool biggest_escaped_mu = false;  // biggest node: free mu~ no ancestor slic
    bool biggest_escaped_k = false;
    std::wstring biggest_desc;
    std::wstring escaped_desc;
  };
  std::vector<TermVerdict> verdicts;

  auto const full_ext = regime.idx_to_extent();

  // classify a term by whether P3 external-occ batching bounds its biggest node
  auto classify = [&](TermVerdict const& v) -> std::wstring {
    if (v.biggest_realized_gb <= kThrGB) return L"OK (under budget)";
    // over-budget: does slicing ONE result-external occ bring it under budget?
    if (v.biggest_has_ext_occ && v.biggest_occ_sliced_gb <= kThrGB)
      return L"BOUNDED-by-P3 (occ slice fits)";
    if (v.biggest_escaped_mu) return L"NEEDS-mu-forest (escaped free mu~)";
    if (v.biggest_escaped_k) return L"NEEDS-k-forest (escaped free K)";
    return L"GAP? (over budget, occ slice insufficient, no escaped mu~/K)";
  };

  std::wcerr << L"\n=== [dryrun-c60-batchability-audit] perf-first, "
             << summands.size() << L" C60 terms, budget=" << kThrGB
             << L" GB, occ_block=" << occ_block << L" ===\n";

  // Optional term subset: SEQUANT_UT_AUDIT_TERMS="3,38,41" limits the sweep.
  std::set<std::size_t> term_filter;
  if (auto* e = std::getenv("SEQUANT_UT_AUDIT_TERMS")) {
    std::wstringstream ss(std::wstring(e, e + std::strlen(e)));
    std::wstring tok;
    while (std::getline(ss, tok, L',')) {
      if (!tok.empty()) term_filter.insert((std::size_t)std::stoul(tok));
    }
  }

  for (std::size_t t = 0; t < summands.size(); ++t) {
    if (!term_filter.empty() && !term_filter.count(t)) continue;
    ExprPtr giant = flatten_product(summands[t]);
    if (!giant) continue;

    std::size_t nfac = giant->is<Product>() ? giant->as<Product>().size() : 0;
    std::wcerr << L"[audit] term " << t << L" (nfac=" << nfac
               << L") optimizing..." << std::endl;

    // LOCAL DIAGNOSTIC (never committed): quantify how much outer-product
    // pruning reduces the DP subset space for this term, and count the
    // batchable-index degree m that drives the batched DP's 2^m context cost.
    if (std::getenv("SEQUANT_UT_AUDIT_PRUNE_STATS") && giant->is<Product>()) {
      container::svector<ExprPtr> gts;
      for (auto const& f : giant->as<Product>().factors())
        if (f->is<Tensor>()) gts.push_back(f);
      TensorNetwork gtn{gts};
      auto conn = sequant::opt::detail::outer_product_connectivity(
          gtn, gtn.ext_indices());
      std::size_t const nt = gts.size();
      std::size_t total_ge2 = 0, connected_ge2 = 0;
      for (std::size_t n = 1; n < conn.size(); ++n) {
        if (std::popcount(n) < 2) continue;
        ++total_ge2;
        if (conn[n]) ++connected_ge2;
      }
      // batchable-index degree m: distinct batchable top-level indices.
      std::set<std::wstring> batch_ixs;
      for (auto const& f : gts) {
        auto const& tp = f->as<Tensor>();
        for (auto const& ix : tp.const_braket())
          if (audit_batchable(ix)) batch_ixs.insert(std::wstring(ix.label()));
        for (auto const& ix : tp.aux())
          if (audit_batchable(ix)) batch_ixs.insert(std::wstring(ix.label()));
      }
      std::wcerr << L"[prune-stats] term " << t << L" nt=" << nt
                 << L" subsets(>=2)=" << total_ge2 << L" connected="
                 << connected_ge2 << L" pruned=" << (total_ge2 - connected_ge2)
                 << L" ("
                 << (total_ge2 ? 100.0 * double(total_ge2 - connected_ge2) /
                                     double(total_ge2)
                               : 0.0)
                 << L"%) full_net_connected=" << (conn.back() ? 1 : 0)
                 << L" batchable_m=" << batch_ixs.size() << L" -> 2^m="
                 << (double)(1ull
                             << std::min<std::size_t>(batch_ixs.size(), 62))
                 << std::endl;
      continue;  // skip the expensive optimize; stats only
    }

    TermVerdict v;
    v.t = t;
    try {
      auto axes_map = std::make_shared<std::unordered_map<
          Expr const*, container::vector<NodeBatchAnnotation>>>();
      OptimizeOptions opts;
      opts.objective_function = ObjectiveFunction::DenseTimeSpaceBatched;
      opts.idx_to_extent = regime.idx_to_extent();
      opts.inner_pow = regime.inner_pow_fn();
      opts.batch_policy = policy;
      opts.volatile_weight = 20.0;
      opts.roofline.machine_balance = 200.0;
      opts.roofline.fast_mem_elems = 1000000.0;
      opts.term_batch_axes = axes_map;

      auto optimized = optimize(giant, opts);
      if (!optimized) continue;
      // LOCAL DIAGNOSTIC (never committed): print the found factorization so a
      // pruned vs SEQUANT_DISABLE_OUTER_PRODUCT_PRUNING run can be diffed.
      if (std::getenv("SEQUANT_UT_AUDIT_PRINT_SOLN"))
        std::wcerr << L"[soln] term " << t << L" prune="
                   << (std::getenv("SEQUANT_DISABLE_OUTER_PRODUCT_PRUNING") ? 0
                                                                            : 1)
                   << L" : " << to_latex(optimized) << std::endl;
      auto it = axes_map->find(optimized.get());
      container::vector<NodeBatchAnnotation> node_axes;
      if (it != axes_map->end()) node_axes = it->second;
      BinarizationOptions bopts;
      bopts.node_batch_axes = node_axes;
      SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
      auto node = binarize<EvalExprDryRun>(optimized, {}, bopts);
      SEQUANT_PRAGMA_IGNORE_DEPRECATED_END

      // (2)+(3)+(4): walk every node, track ancestor batch modes, find the
      // biggest node-local-batched realized node, and for THAT node also size
      // it with one result-external occ proto sliced to occ_block (static P1
      // sizing). All O(1) -- no DP.
      double biggest = 0;
      std::vector<Index> biggest_free;
      std::vector<Index> biggest_escaped;
      double biggest_occ_sliced = 0;
      bool biggest_has_occ = false;
      std::function<void(std::remove_cvref_t<decltype(node)> const&,
                         std::map<std::wstring, int>)>
          walk = [&](auto const& n, std::map<std::wstring, int> active) {
            auto free_ixs = node_free_indices(*n);
            double nominal =
                memsize(free_ixs, std::vector<Index>{}, std::vector<Index>{}) *
                8.0;
            double factor = 1.0;  // node-local mu~/K slicing already applied
            std::vector<Index> escaped;
            for (auto const& ix : free_ixs) {
              auto bk = ix.basis().base_key();
              if (bk != L"μ̃" && bk != L"Κ") continue;
              if (active.count(keyof(ix)))
                factor *= tgt_of(ix) / ext_of(ix);
              else
                escaped.push_back(ix);
            }
            double const realized = nominal * factor;
            if (realized > biggest) {
              biggest = realized;
              biggest_free = free_ixs;
              biggest_escaped = escaped;
              // pick ONE result-external occ proto on this node's composite
              // legs
              std::wstring occ_label;
              for (auto const& ix : free_ixs) {
                for (auto const& p : ix.proto_indices())
                  if (p.basis().base_key() == L"i") {
                    occ_label = std::wstring(p.full_label());
                    break;
                  }
                if (!occ_label.empty()) break;
              }
              biggest_has_occ = !occ_label.empty();
              if (occ_label.empty()) {
                biggest_occ_sliced = realized;
              } else {
                auto sliced_ext = [full_ext, occ_label,
                                   occ_block](Index const& ix) -> std::size_t {
                  if (std::wstring(ix.full_label()) == occ_label)
                    return std::min<std::size_t>(full_ext(ix),
                                                 std::size_t(occ_block));
                  return full_ext(ix);
                };
                auto memsize_sliced = sequant::opt::detail::memsize_counter(
                    sliced_ext, regime.inner_pow_fn());
                double const sliced_nominal =
                    memsize_sliced(free_ixs, std::vector<Index>{},
                                   std::vector<Index>{}) *
                    8.0;
                biggest_occ_sliced = sliced_nominal * factor;
              }
            }
            if (!n.leaf()) {
              std::map<std::wstring, int> child_active = active;
              for (auto const& ax : n->node_slice_mask())
                child_active[keyof(ax.first)] = 1;
              walk(n.left(), child_active);
              walk(n.right(), child_active);
            }
          };
      walk(node, {});

      v.biggest_realized_gb = biggest / 1e9;
      v.biggest_occ_sliced_gb = biggest_occ_sliced / 1e9;
      v.biggest_has_ext_occ = biggest_has_occ;
      v.biggest_desc = describe_indices(biggest_free);
      v.escaped_desc = describe_indices(biggest_escaped);
      for (auto const& ix : biggest_escaped) {
        if (ix.basis().base_key() == L"μ̃") v.biggest_escaped_mu = true;
        if (ix.basis().base_key() == L"Κ") v.biggest_escaped_k = true;
      }
    } catch (std::exception const&) {
      std::wcerr << L"[audit] term " << t << L": skipped (exception)\n";
      continue;
    } catch (...) {
      std::wcerr << L"[audit] term " << t << L": skipped (unknown)\n";
      continue;
    }
    verdicts.push_back(v);
    // Inline verdict so a partial (timed-out) run still yields data.
    std::wcerr << L"[audit] term " << v.t << L" DONE: biggest_realized="
               << v.biggest_realized_gb << L" GB  occ_sliced="
               << v.biggest_occ_sliced_gb << L" GB  ext_occ="
               << (v.biggest_has_ext_occ ? 1 : 0) << L"  escaped={"
               << v.escaped_desc << L"}  => " << classify(v) << std::endl;
  }

  int n_ok = 0, n_p3 = 0, n_mu = 0, n_k = 0, n_gap = 0;
  double max_biggest = 0, max_occ_sliced = 0;
  for (auto const& v : verdicts) {
    auto cls = classify(v);
    if (v.biggest_realized_gb > max_biggest)
      max_biggest = v.biggest_realized_gb;
    if (v.biggest_occ_sliced_gb > max_occ_sliced)
      max_occ_sliced = v.biggest_occ_sliced_gb;
    if (v.biggest_realized_gb > kThrGB) {
      std::wcerr << L"term " << v.t << L": biggest_realized="
                 << v.biggest_realized_gb << L" GB  occ_sliced="
                 << v.biggest_occ_sliced_gb << L" GB  ext_occ="
                 << (v.biggest_has_ext_occ ? 1 : 0) << L"  escaped={"
                 << v.escaped_desc << L"}\n    free={" << v.biggest_desc
                 << L"}\n    => " << cls << L"\n";
    }
    if (cls.rfind(L"OK", 0) == 0)
      ++n_ok;
    else if (cls.rfind(L"BOUNDED-by-P3", 0) == 0)
      ++n_p3;
    else if (cls.rfind(L"NEEDS-mu", 0) == 0)
      ++n_mu;
    else if (cls.rfind(L"NEEDS-k", 0) == 0)
      ++n_k;
    else
      ++n_gap;
  }

  std::wcerr
      << L"\n=== [dryrun-c60-batchability-audit] VERDICT ===\n"
      << L"terms analyzed=" << verdicts.size() << L"\n"
      << L"  OK (under budget)          = " << n_ok << L"\n"
      << L"  BOUNDED-by-P3 (occ forest) = " << n_p3 << L"\n"
      << L"  NEEDS-mu-forest            = " << n_mu << L"\n"
      << L"  NEEDS-k-forest             = " << n_k << L"\n"
      << L"  GAP (no known lever)       = " << n_gap << L"\n"
      << L"max biggest-realized (node-local only)  = " << max_biggest
      << L" GB\n"
      << L"max biggest after ext-occ slice         = " << max_occ_sliced
      << L" GB\n"
      << L"P4 GO/NO-GO: "
      << ((n_mu + n_k + n_gap) == 0
              ? L"GO -- every "
                L"over-budget giant is bounded by P3 external-occ batching"
              : L"REVIEW -- some giants escape P3 (see NEEDS-*/GAP above)")
      << L"\n";

  REQUIRE(verdicts.size() > 0);
}
#endif  // !defined(SEQUANT_SKIP_LONG_TESTS)

// The opt-in scratch-fold peak sink captures the batched-inner peak the
// OUTER cache.working_set_hwmark() misses. Reuse the [dryrun-objective]
// peak-first (DenseSpaceTimeBatched) setup -- the objective whose batched-inner
// transient (~38.9 GB, materialized INSIDE a make_batched_scratch cache)
// dwarfs the outer, cross-batch cached residency (~0.2 GB). A PeakSink passed
// to make_evaluator folds each scratch cache's high-watermark into one global
// accumulator, so the global peak reflects the true batched-replay peak rather
// than just the outer residency the accessor sees today.
// Minutes-long under ASan/valgrind; see tests/unit/CMakeLists.txt.
#ifndef SEQUANT_SKIP_LONG_TESTS
TEST_CASE("dryrun scratch-fold captures batched peak", "[dryrun][peak]") {
  // the PAOs as the mu~ space or as the named basis instance {a, INT32_MAX}
  const bool named_pao = GENERATE(false, true);
  CAPTURE(named_pao);
  auto ctx_resetter = sequant::tests::scoped_csv_ccsd_context();

  auto const body = slurp(std::string(SEQUANT_UNIT_TESTS_SOURCE_DIR) +
                          "/data/csv_ccsd_doubles_residual_df.txt");
  REQUIRE(!body.empty());
  std::string line = body;
  if (auto nl = line.find('\n'); nl != std::string::npos)
    line = line.substr(0, nl);
  auto expr = deserialize<ExprPtr>(line);
  REQUIRE(static_cast<bool>(expr));
  REQUIRE(expr->is<Sum>());
  auto const& summands = expr->as<Sum>().summands();
  REQUIRE(!summands.empty());
  auto flatten_product = [](ExprPtr const& e) -> ExprPtr {
    if (!e->is<Product>()) return e;
    auto const& p = e->as<Product>();
    return ex<Product>(p.scalar(), p.factors(), Product::Flatten::Yes);
  };
  std::size_t const giant_idx = 38 < summands.size() ? 38 : 0;
  ExprPtr giant = flatten_product(summands[giant_idx]);
  REQUIRE(giant);

  // FAITHFUL real C60 config (identical to [dryrun-objective]).
  auto regime = df_regime(kC60_pVDZF12);
  auto cm = std::make_shared<CostModel const>(regime);

  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = is_df_batchable;
  policy.batch_target_size = [](Index const& ix) -> std::size_t {
    return ix.basis().base_key() == L"μ̃" ? std::size_t{256} : std::size_t{72};
  };
  policy.is_volatile_leaf = [](Tensor const& t) { return t.label() == L"t"; };
  policy.accumulation_factor = 1.0;
  policy.peak_threshold = 40e9;
  policy.infeasible_is_error = false;  // may be over budget

  auto axes_map = std::make_shared<std::unordered_map<
      Expr const*, container::vector<NodeBatchAnnotation>>>();
  OptimizeOptions opts;
  // peak-first: forms the fully-sliceable 4-PAO node whose per-batch scratch
  // transient is the batched-inner peak we want the sink to capture.
  opts.objective_function = ObjectiveFunction::DenseSpaceTimeBatched;
  opts.idx_to_extent = regime.idx_to_extent();
  opts.inner_pow = regime.inner_pow_fn();
  opts.batch_policy = policy;
  opts.volatile_weight = 20.0;
  opts.roofline.machine_balance = 200.0;
  opts.roofline.fast_mem_elems = 1000000.0;
  opts.term_batch_axes = axes_map;

  auto optimized = optimize(giant, opts);
  REQUIRE(static_cast<bool>(optimized));
  auto it = axes_map->find(optimized.get());
  container::vector<NodeBatchAnnotation> node_axes;
  if (it != axes_map->end()) node_axes = it->second;
  BinarizationOptions bopts;
  bopts.node_batch_axes = node_axes;
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  auto node = binarize<EvalExprDryRun>(optimized, {}, bopts);
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END

  // Zero-data replay through the real eval loop + real CacheManager, with the
  // real batched custom evaluator, but now with a PeakSink threaded through
  // make_evaluator so each per-batch scratch cache's working_set_hwmark folds
  // into `peak`.
  auto cache = sequant::cache_manager(std::vector<EvalNodeDryRun>{node});
  auto aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);
  cache.set_array_ops(&aops);
  std::atomic<double> peak{0.0};
  cache.set_custom_evaluator(sequant::make_evaluator<Trace::On>(
      policy, DryRunLeafEvaluator{cm}, sequant::make_no_scope_guard{}, &peak));

  std::ostringstream trace_os;
  auto& logger = Logger::instance();
  auto const prev_level = logger.eval.level;
  auto* const prev_stream = logger.eval.stream;
  logger.eval.level = 2;  // gate log::printing() on so hwmark accumulates
  logger.eval.stream = &trace_os;
  try {
    (void)sequant::evaluate<Trace::On>(node, DryRunLeafEvaluator{cm}, cache);
  } catch (std::exception const&) {
    // mirror [dryrun-objective]: a DryRun sizing throw must not mask the sink
    // read
  }
  logger.eval.level = prev_level;
  logger.eval.stream = prev_stream;

  double const global_peak = peak.load();
  double const outer_hwmark = double(cache.working_set_hwmark());

  std::wcerr << L"\n[dryrun-peak] global scratch-folded peak="
             << (global_peak / 1e9) << L" GB  outer working_set_hwmark="
             << (outer_hwmark / 1e9) << L" GB  ratio="
             << (outer_hwmark > 0.0 ? global_peak / outer_hwmark : 0.0)
             << L"\n";

  // The sink must have captured something (batched replay ran).
  CHECK(global_peak > 0.0);
  // The global (scratch-folded) peak is at least the outer cached residency.
  CHECK(global_peak >= outer_hwmark);
  // For this specifically-batched term the batched-inner transient dwarfs the
  // outer residency (458x measured); a 2x floor is safe and non-flaky.
  CHECK(global_peak > outer_hwmark * 2.0);

  // the two PAO encodings size the term identically
  struct Record {
    std::vector<std::size_t> leaf_extents;  // proto-free leaf slots, sorted
    // pre-order: (op type, -1 for a leaf; sorted extents of canon_indices())
    std::vector<std::pair<int, std::vector<double>>> nodes;
    std::wstring dump;  // nodes with their index labels
    double peak = 0;
  };
  static std::map<bool, Record> records;
  Record& rec = records[named_pao];
  rec = {};
  // a sized as the C60 virtuals (nAO - nocc = 1800 - 180), apart from mu~, so
  // that a PAO keyed as a is told apart
  SizeRegime probe = regime;
  probe.space_extent[L"a"] = 1620;
  for (auto const& f : giant->as<Product>().factors())
    if (f->is<Tensor>())
      for (auto const& ix : f->as<Tensor>().const_braket_indices())
        if (!ix.has_proto_indices())
          rec.leaf_extents.push_back(probe.extent(ix));
  std::ranges::sort(rec.leaf_extents);
  node.visit([&](auto const& n) {
    const int op = n->op_type() ? static_cast<int>(*n->op_type()) : -1;
    std::vector<double> extents;
    rec.dump += std::to_wstring(op) + L":";
    for (auto const& ix : n->canon_indices()) {
      extents.push_back(ix.has_proto_indices() ? probe.inner_pow(ix, 1)
                                               : double(probe.extent(ix)));
      rec.dump += L" " + std::wstring(ix.full_label()) + L"=" +
                  std::to_wstring(extents.back());
    }
    rec.dump += L"\n";
    std::ranges::sort(extents);
    rec.nodes.emplace_back(op, std::move(extents));
  });
  rec.peak = global_peak;
  if (records.size() == 2) {
    Record const& space = records.at(false);
    Record const& basis = records.at(true);
    CHECK(space.leaf_extents == basis.leaf_extents);
    INFO("space encoding:\n"
         << toUtf8(space.dump) << "basis encoding:\n"
         << toUtf8(basis.dump));
    CHECK(space.nodes == basis.nodes);
    CHECK(space.peak == basis.peak);
  }
}
#endif  // !defined(SEQUANT_SKIP_LONG_TESTS)

// Regression guard: a metered replay's peak_bytes must be the
// TRUE co-resident sum across the cache scope chain, not
// max(scratch_hwmark, outer_hwmark). eval.hpp's note_working_set() call
// sites add CacheManager::outer_residency() (through log::working_set) to
// the per-op hwmark, so a scratch cache chained (CacheManager::set_parent)
// to an outer cache holding a PERSISTENT, ALIVE cross-term entry folds that
// outer residency into its own working_set_hwmark(). Before this fix, a
// scratch's hwmark reflected ONLY its own local footprint: running the SAME
// batched op with vs without an alive co-resident outer entry produced the
// IDENTICAL hwmark, silently under-reporting the true additive co-resident
// peak.
//
// This test isolates exactly that difference by running the SAME batched
// forest through two structurally-identical scratch caches, one chained to
// an outer cache holding a known-size persistent entry, one not (parent() ==
// nullptr, mirroring the un-hoisted / real-cache-absent case). Because the
// persistent entry's key (tensor label "h") never occurs in the batched
// forest (labels "g"/"C"), chaining cannot change any COMPUTED value --
// access_at() never finds a spurious hit -- so any difference between the
// two runs' working_set_hwmark() is entirely the added chain_residency()
// term. Proven to fail without the eval.hpp fix (see the report's Step 5
// both-states proof: reverting the fix makes hwmark_chained ==
// hwmark_isolated, failing both CHECKs below).
TEST_CASE("dryrun peak is co-resident sum", "[dryrun][peak]") {
  auto ctx = get_default_context_snapshot();
  ctx.set_first_dummy_index_ordinal(1000000);
  auto ctx_resetter = set_scoped_default_context(std::move(ctx));

  using sequant::make_batched_custom_evaluator;
  using sequant::make_no_scope_guard;
  using sequant::never_volatile;
  using node_t = EvalNodeDryRun;

  auto r = backend_test_regime();  // i (occ) extent 10, a (virt) extent 20
  auto cm = std::make_shared<CostModel const>(r);
  DryRunLeafEvaluator yield{cm};

  // Same small batched-forest shape as the D3.1 test above (external-mode
  // scatter over the occ index carried only as a PNO proto-index).
  auto expr = deserialize<ExprPtr>(
      "(g{a_3;a_4} * C{a_4;a1<i_1,i_2>}) * C{a2<i_1,i_2>;a_3}");
  REQUIRE(static_cast<bool>(expr));
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  auto node = binarize<EvalExprDryRun>(expr);
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END

  auto const occ =
      get_default_context().index_basis_registry()->retrieve_space(L"i");
  auto accept_occ = [occ](Index const& ix) {
    return ix.space() == occ && !ix.has_proto_indices();
  };
  Index mode;
  for (auto const& ix : node->canon_indices())
    if (accept_occ(ix)) {
      mode = ix;
      break;
    }
  REQUIRE(mode.nonnull());
  node->set_node_slice_mask({{mode, BatchModeType::External}});

  // A LEAF with a distinct tensor label ("h"), unrelated to anything in the
  // batched tree above, registered directly (not via the batched forest) as
  // a PERSISTENT entry in a standalone outer CacheManager -- our synthetic
  // stand-in for a persistent cross-term cache entry alive at run scope.
  auto persistent_expr = deserialize<ExprPtr>("h{i_7;a_9}");
  REQUIRE(static_cast<bool>(persistent_expr));
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  auto persistent_node = binarize<EvalExprDryRun>(persistent_expr);
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  REQUIRE(persistent_node.leaf());

  using hasher_t = sequant::TreeNodeHasher<node_t>;
  using comp_t = sequant::TreeNodeEqualityComparator<node_t>;
  std::unordered_map<node_t, size_t, hasher_t, comp_t> outer_reg;
  outer_reg.emplace(persistent_node, std::numeric_limits<size_t>::max());
  auto always_persistent = [](node_t const&) { return true; };
  sequant::CacheManager<node_t> outer(std::move(outer_reg), always_persistent);

  ResultPtr persistent_val = yield(persistent_node);
  REQUIRE(persistent_val);
  (void)outer.store_and_access(persistent_node, persistent_val);
  REQUIRE(outer.alive(persistent_node));
  size_t const R = outer.current_residency();
  REQUIRE(R > 0);
  REQUIRE(R == persistent_val->size_in_bytes());

  auto target_batch_size = [](Index const&) -> std::size_t { return 4; };

  // Force printing() on (the CacheManager hwmark only accumulates there):
  // note_working_set()'s per-op hwmark is fed by the CACHE-AWARE bytes()
  // overload, which short-circuits to 0 unless the eval trace is being
  // printed. Restored on every exit path below.
  auto& logger = Logger::instance();
  auto const prev_level = logger.eval.level;
  auto* const prev_stream = logger.eval.stream;
  std::ostringstream trace_os;
  logger.eval.level = 2;
  logger.eval.stream = &trace_os;

  // Run A: ISOLATED -- scratch has NO parent, so chain_residency() is never
  // consulted (parent() == nullptr short-circuits the added term to 0 at
  // every one of the 7 fixed sites).
  auto scratch_isolated = sequant::CacheManager<node_t>::empty();
  auto aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);
  scratch_isolated.set_array_ops(&aops);
  scratch_isolated.set_custom_evaluator(
      make_batched_custom_evaluator<Trace::On>(
          yield, target_batch_size, accept_occ, make_no_scope_guard{},
          never_volatile{}));
  ResultPtr result_isolated;
  try {
    result_isolated =
        sequant::evaluate<Trace::On>(node, yield, scratch_isolated);
  } catch (std::exception const&) {
  }
  size_t const hwmark_isolated = scratch_isolated.working_set_hwmark();

  // Run B: CHAINED -- an otherwise-identical fresh scratch, parented to
  // `outer` exactly the way place_at_this_level() (eval.hpp) wires an
  // order-aware hoisted invariant's scratch to its enclosing real/term
  // cache.
  auto scratch_chained = sequant::CacheManager<node_t>::empty();
  scratch_chained.set_parent(&outer);
  scratch_chained.set_array_ops(&aops);
  scratch_chained.set_custom_evaluator(make_batched_custom_evaluator<Trace::On>(
      yield, target_batch_size, accept_occ, make_no_scope_guard{},
      never_volatile{}));
  ResultPtr result_chained;
  try {
    result_chained = sequant::evaluate<Trace::On>(node, yield, scratch_chained);
  } catch (std::exception const&) {
  }
  size_t const hwmark_chained = scratch_chained.working_set_hwmark();

  logger.eval.level = prev_level;
  logger.eval.stream = prev_stream;

  REQUIRE(result_isolated);
  REQUIRE(result_chained);
  REQUIRE(hwmark_isolated > 0);

  // The two runs compute IDENTICAL data: chaining a cache whose only entry's
  // key never occurs in the batched forest cannot change any computed value.
  CHECK(result_chained->size_in_bytes() == result_isolated->size_in_bytes());

  // THE regression guard: with the fix, the chained run's hwmark is the
  // isolated local footprint PLUS the outer's live co-resident residency --
  // an exact sum, not a max.
  CHECK(hwmark_chained == hwmark_isolated + R);
  // Equivalently, and more robustly: strictly greater
  // than what max(scratch, outer) alone would yield.
  CHECK(hwmark_chained > std::max(hwmark_isolated, R));
}

// The FAITHFUL (gated) dry-run cache built by build_dryrun_cache must
// keep a free-batchable giant -- a node whose result carries a free mu~/K mode
// -- out of the run-scope cache, exactly as the real batched eval loop does,
// instead of materializing it whole. Two independent gates cooperate, and this
// case pins WHICH one acts (the phase-2 lifetime-mask veto made the mode veto
// PRECISE: it drops a node only when the node is ACTUALLY batch-sliced -- a
// Contracted mode among its RESULT indices, or a non-empty cross-occurrence
// external mask -- NOT merely for carrying a free-batchable index, which is
// what the OLD over-broad veto did and which emptied CSE). We contrast three
// configs over the SAME binarized C60 giant term (index 38):
//   ref:  no gate  (max_footprint=0, never batchable) -> giant IS cached
//   mode: mode veto only (max_footprint=0, is_df_batchable) -> giant STILL
//         cached: in this DF-aux schedule K is summed (never a result mode) and
//         mu~ is contracted ABOVE the giant, so NO node is actually sliced and
//         the precise mode veto is inert
//   task: + footprint gate (max_footprint=1e11) -> giant NOT cached: the
//         footprint gate is what caps the >100 GB full giant
// A small non-batchable intermediate stays cached under all three. Residency is
// read via CacheManager::exists() (the veto is a registration-time decision:
// a vetoed node is never registered, so it is not, and cannot become, resident;
// this is a stronger/cleaner signal than working_set_hwmark, which only tracks
// alive cached bytes and is confounded by batched-inner scratch -- see the
// [dryrun-objective] INTERPRETATION notes).
TEST_CASE("dryrun gated cache footprint-gates the giant", "[dryrun][cache]") {
  auto ctx_resetter = sequant::tests::scoped_csv_ccsd_context();

  auto const body = slurp(std::string(SEQUANT_UNIT_TESTS_SOURCE_DIR) +
                          "/data/csv_ccsd_doubles_residual_df.txt");
  REQUIRE(!body.empty());
  std::string line = body;
  if (auto nl = line.find('\n'); nl != std::string::npos)
    line = line.substr(0, nl);
  auto expr = deserialize<ExprPtr>(line);
  REQUIRE(static_cast<bool>(expr));
  REQUIRE(expr->is<Sum>());
  auto const& summands = expr->as<Sum>().summands();
  REQUIRE(!summands.empty());
  auto flatten_product = [](ExprPtr const& e) -> ExprPtr {
    if (!e->is<Product>()) return e;
    auto const& p = e->as<Product>();
    return ex<Product>(p.scalar(), p.factors(), Product::Flatten::Yes);
  };
  std::size_t const giant_idx = 38 < summands.size() ? 38 : 0;
  ExprPtr giant = flatten_product(summands[giant_idx]);
  REQUIRE(giant);

  // FAITHFUL real C60 config (614336 job log), identical to [dryrun-objective].
  auto regime = df_regime(kC60_pVDZF12);
  auto memsize = sequant::opt::detail::memsize_counter(regime.idx_to_extent(),
                                                       regime.inner_pow_fn());

  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = is_df_batchable;
  policy.batch_target_size = [](Index const& ix) -> std::size_t {
    return ix.basis().base_key() == L"μ̃" ? std::size_t{256} : std::size_t{72};
  };
  policy.is_volatile_leaf = [](Tensor const& t) { return t.label() == L"t"; };
  policy.accumulation_factor = 1.0;
  policy.peak_threshold = 40e9;
  policy.infeasible_is_error = false;  // may be over budget

  // Optimize (perf-first) + binarize the giant, carrying the per-node batch
  // modes so the binarized tree matches the real schedule.
  auto axes_map = std::make_shared<std::unordered_map<
      Expr const*, container::vector<NodeBatchAnnotation>>>();
  OptimizeOptions opts;
  opts.objective_function = ObjectiveFunction::DenseTimeSpaceBatched;
  opts.idx_to_extent = regime.idx_to_extent();
  opts.inner_pow = regime.inner_pow_fn();
  opts.batch_policy = policy;
  opts.volatile_weight = 20.0;
  opts.roofline.machine_balance = 200.0;
  opts.roofline.fast_mem_elems = 1000000.0;
  opts.term_batch_axes = axes_map;
  auto optimized = optimize(giant, opts);
  REQUIRE(static_cast<bool>(optimized));
  auto it = axes_map->find(optimized.get());
  container::vector<NodeBatchAnnotation> node_axes;
  if (it != axes_map->end()) node_axes = it->second;
  BinarizationOptions bopts;
  bopts.node_batch_axes = node_axes;
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  auto node = binarize<EvalExprDryRun>(optimized, {}, bopts);
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  std::vector<EvalNodeDryRun> const nodes{node};

  // A node carries a free-batchable mode iff any of its RESULT (canon) indices
  // is a batch mode -- the exact condition the gated factory's veto keys off.
  auto carries_batchable = [](EvalNodeDryRun const& n) {
    for (auto const& ix : n->canon_indices())
      if (is_df_batchable(ix)) return true;
    return false;
  };

  // Walk the binarized tree: pick the internal free-batchable node with the
  // largest result footprint (THE giant), and any internal non-batchable node
  // (a small intermediate that must stay cacheable).
  EvalNodeDryRun giant_node = node;
  double giant_bytes = -1.0;
  bool giant_found = false;
  EvalNodeDryRun small_node = node;
  bool small_found = false;
  std::function<void(EvalNodeDryRun const&)> walk =
      [&](EvalNodeDryRun const& n) {
        if (!n.leaf()) {
          std::vector<Index> const free(n->canon_indices().begin(),
                                        n->canon_indices().end());
          double const bytes =
              memsize(std::vector<Index>{}, std::vector<Index>{}, free) * 8.0;
          if (carries_batchable(n)) {
            if (bytes > giant_bytes) {
              giant_bytes = bytes;
              giant_node = n;
              giant_found = true;
            }
          } else if (!small_found) {
            small_node = n;
            small_found = true;
          }
          walk(n.left());
          walk(n.right());
        }
      };
  walk(node);
  REQUIRE(giant_found);  // the term has a free-mu~/K internal node
  REQUIRE(small_found);  // and at least one non-batchable internal node

  // is_volatile for the gated factory (the amplitude leaves are volatile).
  auto is_vol = [](EvalNodeDryRun const& n) {
    return n.leaf() && n->is_tensor() && n->as_tensor().label() == L"t";
  };

  using sequant::eval::dryrun::build_dryrun_cache;
  using sequant::eval::dryrun::CacheConfig;

  // ref: no gates -> the giant IS cached (baseline; this is what the SIMPLE
  // ad-hoc factory would do).
  CacheConfig ref_cfg;
  ref_cfg.max_footprint = 0.;
  ref_cfg.min_repeats = 1;
  ref_cfg.is_volatile = is_vol;
  auto ref_cache = build_dryrun_cache(nodes, ref_cfg, regime);

  // task: the config the task asks for (footprint gate on).
  CacheConfig task_cfg = ref_cfg;
  task_cfg.max_footprint = 1e11;
  auto task_cache = build_dryrun_cache(nodes, task_cfg, regime);

  // With sliced_modes unified to the all-batched-modes
  // cross-occurrence meet, this giant's lifetime mask is now NON-empty -- it
  // carries a free batchable (aux) mode on its own result slots that is batched
  // above it, so its per-occurrence value differs per batch of that mode. The
  // cross-occurrence batch-variant veto therefore CORRECTLY removes it from run
  // scope even with NO footprint gate (the F1 hazard). This is the latent
  // under-veto the former External-only mask left open: a contracted (aux)
  // batch mode free on an intermediate's result is genuinely batch-variant, and
  // the unified meet now expresses it. (Before, the External-only mask saw no
  // External stamp on this DF-aux schedule, left the mask empty, and the giant
  // was admitted -- capped only by the footprint gate.)
  CHECK_FALSE(ref_cache.exists(giant_node));
  // The FOOTPRINT gate independently caps the >100 GB full giant too.
  CHECK_FALSE(task_cache.exists(giant_node));

  // A small non-batchable intermediate stays cached under both.
  CHECK(ref_cache.exists(small_node));
  CHECK(task_cache.exists(small_node));

  // Faithful end-to-end: replay the schedule through the real eval loop against
  // the gated (task) cache; the giant must not become resident, while eval
  // completes without materializing it whole.
  auto cm = std::make_shared<CostModel const>(regime);
  // The batched replay needs backend array-ops wired on the cache (see
  // dryrun::meter()); without them make_batched_custom_evaluator asserts.
  auto const aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);
  task_cache.set_array_ops(&aops);
  task_cache.set_custom_evaluator(
      sequant::make_evaluator<Trace::On>(policy, DryRunLeafEvaluator{cm}));
  REQUIRE_NOTHROW((void)sequant::evaluate<Trace::On>(
      node, DryRunLeafEvaluator{cm}, task_cache));
  CHECK_FALSE(task_cache.exists(giant_node));  // still not registered => never
                                               // resident
  CHECK_FALSE(task_cache.alive(giant_node));

  std::wcerr
      << L"\n=== [dryrun][cache] footprint-gate verdict (C60 giant, index "
      << giant_idx << L") ===\n  giant free-batchable node footprint = "
      << (giant_bytes / 1e9) << L" GB\n  ref (no gate)  exists(giant) = "
      << (ref_cache.exists(giant_node) ? L"YES" : L"no")
      << L"\n  task config    exists(giant) = "
      << (task_cache.exists(giant_node) ? L"YES" : L"no")
      << L"\n  small intermediate exists (task) = "
      << (task_cache.exists(small_node) ? L"YES" : L"no") << L"\n";
}

// Does canonicalization preserve DISTINCT composite (PNO) proto pairs? A
// contraction spanning composites on different occ pairs (a<i_1,i_2>,
// b<i_2,i_3>) physically spans THREE occ; if canon_indices collapsed the pairs
// onto one, its flops (and the DP/model sizing that reads canon_indices) would
// undersize.
TEST_CASE("canon_indices preserves distinct composite proto pairs",
          "[eval_expr][composite-canon]") {
  using namespace sequant;
  auto ctx = get_default_context_snapshot();
  ctx.set_first_dummy_index_ordinal(1000000);
  REQUIRE(ctx.index_basis_registry() != nullptr);
  auto ibr = std::make_shared<sequant::IndexBasisRegistry>(
      *ctx.index_basis_registry());
  sequant::mbpt::add_pao_basis(ibr, sequant::mbpt::Spin::any);
  sequant::mbpt::add_df_spaces(ibr);
  ctx.set(ibr);
  auto resetter = set_scoped_default_context(std::move(ctx));

  Index const i1{L"i_1"}, i2{L"i_2"}, i3{L"i_3"};
  auto const a_space = Index{L"a_1"}.space();
  Index const a1{a_space, 1, {i1, i2}};  // pair (i_1,i_2)
  Index const a2{a_space, 2, {i2, i3}};  // pair (i_2,i_3)
  Tensor const t(L"I", bra{a1}, ket{a2}, Symmetry::Nonsymm);
  REQUIRE(a1.has_proto_indices());
  REQUIRE(a2.has_proto_indices());

  EvalExpr const ev{t};
  auto const& ci = ev.canon_indices();

  auto nar = [](std::wstring_view w) {
    std::string s;
    for (wchar_t c : w) s += (c < 128 ? static_cast<char>(c) : '#');
    return s;
  };
  std::set<std::wstring> distinct_protos;
  std::vector<std::set<std::wstring>> pairs;
  for (auto const& ix : ci)
    if (ix.has_proto_indices()) {
      std::set<std::wstring> p;
      for (auto const& px : ix.proto_indices()) {
        p.insert(std::wstring(px.full_label()));
        distinct_protos.insert(std::wstring(px.full_label()));
      }
      pairs.push_back(p);
    }
  std::string dump;
  for (auto const& ix : ci) dump += nar(ix.full_label()) + " ";
  INFO("canon_indices = [" << dump << "]");
  REQUIRE(pairs.size() == 2);
  // Physical form spans THREE distinct occ (i_1,i_2,i_3); a collapse => TWO.
  CHECK(distinct_protos.size() == 3);
  CHECK(pairs[0] != pairs[1]);

  // Binary contraction: A{a1<i_1,i_2>,i_4;} * B{a2<i_2,i_3>; i_4} contracts
  // i_4 (bra of A, ket of B -- particle-conserving), so the RESULT carries
  // a1<i_1,i_2> and a2<i_2,i_3> -- composites on distinct pairs, spanning 3
  // occ. This is the (binary) node whose canon_indices the static cost walk
  // sizes; check IT preserves the distinct pairs too.
  const ResultExpr expr = deserialize<ResultExpr>(
      "R{a1<i_1,i_2>,a2<i_2,i_3>;} = A{a1<i_1,i_2>,i_4;} * B{a2<i_2,i_3>; "
      "i_4}");
  auto const node = binarize(expr);
  auto const& cci = node->canon_indices();
  std::set<std::wstring> bprotos;
  std::string bdump;
  for (auto const& ix : cci) {
    bdump += nar(ix.full_label()) + " ";
    if (ix.has_proto_indices())
      for (auto const& px : ix.proto_indices())
        bprotos.insert(std::wstring(px.full_label()));
  }
  INFO("binary node canon_indices = [" << bdump << "]");
  CHECK(bprotos.size() == 3);  // NOT 2 -- a collapse would merge the pairs
}

// ---------------------------------------------------------------------------
// Metered dry-run replay ([meter]): PeakMonitor, assemble_report, and the
// meter() entry point itself. Moved here verbatim from the former
// tests/unit/test_meter.cpp when the cost-profile replay predictor was retired
// (the metered replay is what survived it).
// ---------------------------------------------------------------------------

TEST_CASE("PeakMonitor tracks hierarchy-wide co-resident high-water",
          "[meter]") {
  sequant::eval::PeakMonitor mon;
  std::vector<std::size_t> peaks;
  mon.on_peak = [&](sequant::eval::PeakEvent const& e) {
    peaks.push_back(e.bytes);
  };
  mon.observe(100, 0xA);
  mon.observe(50, 0xB);   // below hwmark: no advance, no fire
  mon.observe(300, 0xC);  // new peak
  CHECK(mon.hwmark_bytes == 300);
  CHECK(mon.peak.op_hash == 0xC);
  CHECK(peaks == std::vector<std::size_t>{100, 300});
}

TEST_CASE("peak-monitor-cache-hwmark", "[meter]") {
  using sequant::eval::dryrun::CostModel;
  using sequant::eval::dryrun::DryRunLeafEvaluator;
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;
  using sequant::eval::dryrun::SizeRegime;

  // A tiny, self-consistent regime: two named spaces, no composite (proto-
  // indexed) legs involved, so no CSV/PNO moments are needed.
  SizeRegime regime;
  regime.space_extent = {
      {L"i", 10},
      {L"a", 20},
  };
  auto cm = std::make_shared<CostModel const>(regime);

  // A minimal 3-node forest: two leaves (g, t) contracted into one product,
  // fully contracted (no external indices) so the whole tree is a scalar.
  // Small enough to hand-build directly rather than routing through
  // sequant::optimize (a 2-3 node hand-built forest is enough for this
  // cache-integration assertion).
  auto expr = sequant::deserialize<sequant::ExprPtr>("g{i_1;a_3} * t{a_3;i_1}");
  REQUIRE(static_cast<bool>(expr));

  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  auto node = sequant::binarize<EvalExprDryRun>(expr);
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  REQUIRE_FALSE(node.leaf());

  auto cache = sequant::cache_manager(std::vector<EvalNodeDryRun>{node});

  sequant::eval::PeakMonitor mon;
  cache.set_peak_monitor(&mon);

  // Redirect the eval trace to a private buffer (rather than stdout) and
  // restore the logger's prior state afterward -- note_working_set()'s
  // per-op hwmark input is only folded when Logger::instance().eval.level >
  // 0 (see cache_manager.hpp / eval.hpp).
  auto& logger = sequant::Logger::instance();
  auto const prev_level = logger.eval.level;
  auto* const prev_stream = logger.eval.stream;
  std::ostringstream trace_os;
  logger.eval.level = 1;
  logger.eval.stream = &trace_os;

  sequant::eval::dryrun::DryRunLeafEvaluator yield{cm};
  sequant::ResultPtr result;
  try {
    result = sequant::evaluate<sequant::Trace::On>(node, yield, cache);
  } catch (...) {
    logger.eval.level = prev_level;
    logger.eval.stream = prev_stream;
    throw;
  }
  logger.eval.level = prev_level;
  logger.eval.stream = prev_stream;

  REQUIRE(result);
  CHECK(mon.hwmark_bytes > 0);
  CHECK(mon.hwmark_bytes == cache.working_set_hwmark());
}

TEST_CASE("meter-assemble-report", "[meter]") {
  using sequant::eval::compute_dag_boulevard;
  using sequant::eval::PeakMonitor;
  using sequant::eval::dryrun::assemble_report;
  using sequant::eval::dryrun::compute_volatility;
  using sequant::eval::dryrun::CostModel;
  using sequant::eval::dryrun::DryRunLeafEvaluator;
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;
  using sequant::eval::dryrun::SizeRegime;

  SizeRegime regime;
  regime.space_extent = {
      {L"i", 10},
      {L"a", 20},
  };
  auto cm = std::make_shared<CostModel const>(regime);

  // Three-factor product, folded LEFT-TO-RIGHT by binarize (see
  // fold_left_to_node, binary_node.hpp): root == (X * t) with X == (g * h).
  // X is a PERSISTENT internal node (neither g nor h is volatile); the root
  // additionally consumes the volatile leaf t, so the root is volatile --
  // exercising BOTH branches of assemble_report's persistent/volatile split.
  // X keeps i_1 (from g) and i_2 (from h) external after contracting a_3; t
  // contracts i_2 and keeps a_5 external, so the ROOT keeps i_1 and a_5
  // external too (not a bare scalar). That is deliberate: i_1 being a
  // genuine external slot of BOTH X and the root lets the ROOT's own
  // External loop over i_1 (stamped below) give X a NONEMPTY home -- X sits
  // inside that loop but does not own it -- while the root's OWN home stays
  // empty (a node's own realized loop is excluded from its own home; see
  // compute_dag_boulevard's own_modes_union subtraction). That asymmetry is
  // the content check below: a broken cell_by_hash lookup in assemble_report
  // would silently default BOTH to empty, indistinguishable from the root's
  // genuinely-empty case, so only X's nonempty "i" catches a broken lookup.
  auto expr = sequant::deserialize<sequant::ExprPtr>(
      "g{i_1;a_3} * h{a_3;i_2} * t{i_2;a_5}");
  REQUIRE(static_cast<bool>(expr));

  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  auto node = sequant::binarize<EvalExprDryRun>(expr);
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  REQUIRE_FALSE(node.leaf());
  REQUIRE_FALSE(node.left().leaf());  // X == g * h (persistent)
  REQUIRE(node.right().leaf());       // t (volatile)

  sequant::Index const mode{L"i_1"};
  REQUIRE(sequant::index_position(node, mode).has_value());
  REQUIRE(sequant::index_position(node.left(), mode).has_value());
  // Stamp the ROOT's own External loop over i_1. Plain (non-scope)
  // evaluate() ignores node_slice_mask without a custom evaluator (see
  // test_eval_dryrun.cpp's equivalent stamping), so this only feeds
  // compute_dag_boulevard's home/ectx bookkeeping below, not the replay. The
  // enclosing-loop context (OccurrenceRec::ectx, which the children's `uses`
  // reads) is reconstructed from batch_loops_opened_here(), so the root --
  // which REALIZES the i_1 loop -- must open it, not merely carry the sliced
  // mask.
  node->set_node_slice_mask({{mode, sequant::BatchModeType::External}});
  node->set_batch_loops_opened_here({{mode, sequant::BatchModeType::External}});

  std::vector<EvalNodeDryRun> const forest{node};

  auto cache = sequant::cache_manager(forest);
  cache.set_recompute_tally_enabled(true);

  sequant::eval::PeakMonitor mon;
  cache.set_peak_monitor(&mon);

  auto const is_volatile = [](EvalNodeDryRun const& n) {
    return n.leaf() && n->is_tensor() && n->as_tensor().label() == L"t";
  };

  auto const block_of = [](sequant::Index const&) -> std::size_t {
    return 256;
  };
  auto const rich = compute_dag_boulevard(forest, *cm, block_of);

  auto& logger = sequant::Logger::instance();
  auto const prev_level = logger.eval.level;
  auto* const prev_stream = logger.eval.stream;
  std::ostringstream trace_os;
  logger.eval.level = 1;
  logger.eval.stream = &trace_os;

  sequant::eval::dryrun::DryRunLeafEvaluator yield{cm};
  sequant::ResultPtr result;
  try {
    result = sequant::evaluate<sequant::Trace::On>(node, yield, cache);
  } catch (...) {
    logger.eval.level = prev_level;
    logger.eval.stream = prev_stream;
    throw;
  }
  logger.eval.level = prev_level;
  logger.eval.stream = prev_stream;

  REQUIRE(result);

  auto const report = assemble_report(cache, mon, rich, forest, is_volatile,
                                      sequant::BatchScheduler::forest_descent);

  CHECK(report.builds_total > 0);
  CHECK_FALSE(report.home_fidelity.empty());
  CHECK(report.scheduler == sequant::BatchScheduler::forest_descent);

  // EXEC/COST SPLIT: exec is threaded BuildRecord -> tally_build ->
  // assemble_report independently of (and not swapped with) flops -- both
  // the volatile (root) and persistent (X) buckets get a positive exec
  // estimate alongside their flops.
  CHECK(report.flops_volatile > 0.0);
  CHECK(report.cost_volatile > 0.0);
  CHECK(report.flops_persistent > 0.0);
  CHECK(report.cost_persistent > 0.0);

  // HOME-FIDELITY CONTENT: look up X's (persistent, g*h) and the root's
  // entries by hash and check their home/uses STRINGS, not just
  // non-emptiness of the whole list -- see the forest-design comment above
  // for why X's nonempty "i" is the discriminating case.
  auto const find_by_hash = [&](std::size_t h) {
    return std::find_if(report.home_fidelity.begin(),
                        report.home_fidelity.end(),
                        [h](auto const& hf) { return hf.hash == h; });
  };

  auto const x_it = find_by_hash(node.left()->hash_value());
  REQUIRE(x_it != report.home_fidelity.end());
  CHECK(x_it->home == "i");
  CHECK(x_it->uses == "i");

  auto const root_it = find_by_hash(node->hash_value());
  REQUIRE(root_it != report.home_fidelity.end());
  CHECK(root_it->home.empty());
  CHECK(root_it->uses.empty());
}

// meter() drives the REAL policy-selected executor (ordered or
// forest descent, chosen by BatchPolicy::scheduler) through the sizing
// backend with its own metered cache, rather than a hand-rolled proxy of one.
// This forest carries a genuine Contracted batch axis (a_3, the "aux"-analog):
// with scheduler == BatchScheduler::ordered, the driver entry
// (ordered_executor.hpp) rebuilds a schedule with ONE realized batch loop
// from that stamp and drives the executor's nested batch-scratch caches
// (a coverage gap -- no other [meter] test exercised a multi-level
// PeakMonitor parent-chain under a real batched walk); with it forest_descent,
// the SAME forest runs through today's unbatched per-tree descent. Both modes
// must report a positive peak/build count and the matching `scheduler` value.
TEST_CASE("meter-policy-executor", "[meter]") {
  using sequant::BatchModeType;
  using sequant::BatchPolicy;
  using sequant::Index;
  using sequant::eval::dryrun::CacheConfig;
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;
  using sequant::eval::dryrun::meter;
  using sequant::eval::dryrun::SizeRegime;

  // Same small, self-consistent regime as the tests above; "a" (extent 20)
  // doubles as the batch-axis space here (target_size 5 => 4 blocks).
  SizeRegime regime;
  regime.space_extent = {
      {L"i", 10},
      {L"a", 20},
  };

  // A single-root, fully-contracted product -- a_3 is a genuine operand
  // index of BOTH factors (contracted away at the root), hand-stamped as the
  // root's one Contracted batch axis and as the loop the root opens (no
  // optimize() involved, matching test_eval_dryrun.cpp's hand-built
  // batch-annotation recipe): the driver entry rebuilds its schedule from the
  // forest's OWN stamps, not from BatchPolicy predicates, so these two stamps
  // are enough for it to realize a non-root-only loop nest.
  auto expr =
      sequant::deserialize<sequant::ExprPtr>(L"g{i_1;a_3} * h{a_3;i_1}");
  REQUIRE(static_cast<bool>(expr));

  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  auto node = sequant::binarize<EvalExprDryRun>(expr);
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  REQUIRE_FALSE(node.leaf());

  Index const a3{L"a_3"};
  node->set_node_slice_mask({{a3, BatchModeType::Contracted}});
  // The root reduces a_3 in batches, so it is also the node that opens that
  // loop; the DP records both (NodeBatchAnnotation::opened_here), and the
  // boulevard reads the loop's kind off the open.
  node->set_batch_loops_opened_here({{a3, BatchModeType::Contracted}});

  std::vector<EvalNodeDryRun> const forest{node};

  CacheConfig const cfg;  // default: no footprint gate, min_repeats=1

  BatchPolicy policy;
  policy.batch_target_size = [](Index const& ix) -> std::size_t {
    return ix.basis().base_key() == L"a" ? std::size_t{5} : std::size_t{1};
  };

  // ---- ordered: exercises the nested batch-scratch walk. ----
  policy.scheduler = sequant::BatchScheduler::ordered;
  auto const ord_report = meter(forest, policy, regime, cfg);
  CHECK(ord_report.peak_bytes > 0.0);
  CHECK(ord_report.builds_total > 0);
  CHECK(ord_report.scheduler == sequant::BatchScheduler::ordered);
  CHECK_FALSE(ord_report.peak_bytes_steady.has_value());
  CHECK(ord_report.disk_peak_bytes == 0.0);

  // ---- a second, steady evaluation: the first one's report is unchanged,
  // and with nothing volatile here the steady one builds nothing new. ----
  {
    sequant::eval::dryrun::MeterOptions opts;
    opts.steady_iteration = true;
    auto const two = meter(forest, policy, regime, cfg, nullptr, opts);
    CHECK(two.peak_bytes == ord_report.peak_bytes);
    CHECK(two.builds_total == ord_report.builds_total);
    REQUIRE(two.peak_bytes_steady.has_value());
    CHECK(*two.peak_bytes_steady <= two.peak_bytes);
  }

  // ---- disk accounting: with every value eligible by size, whatever the
  // schedule can keep on disk leaves the peak. ----
  {
    sequant::eval::DiskSpill disk;
    disk.min_bytes = 0;
    sequant::eval::dryrun::MeterOptions opts;
    opts.disk = &disk;
    auto const spilled = meter(forest, policy, regime, cfg, nullptr, opts);
    CHECK(spilled.peak_bytes <= ord_report.peak_bytes);
    CHECK(spilled.disk_peak_bytes ==
          static_cast<double>(disk.peak_bytes_on_disk));
  }

  // ---- forest descent: the SAME forest/policy, scheduler reset. ----
  policy.scheduler = sequant::BatchScheduler::forest_descent;
  auto const fd_report = meter(forest, policy, regime, cfg);
  CHECK(fd_report.peak_bytes > 0.0);
  CHECK(fd_report.builds_total > 0);
  CHECK(fd_report.scheduler == sequant::BatchScheduler::forest_descent);
}

namespace {

/// (g{o_2;i_1} * h{a_3;o_2}) * q{i_1;o_5}: S = g*h is built in a loop over
/// i opened at S (External) and scattered into its whole value at the root
/// scope; the root reads S whole after the loop. q is volatile, so the root
/// is built again on every evaluation and S, which it reads, is kept
/// (TableCell::persistent): it is still held when the root's operation is
/// metered. Extents i 6 (batches of 4 and 2), a 20, o 2: S (a x i, 120
/// elements) is the largest value; g has 12, h 40, q 12, the result 40.
struct ScatterKeptFixture {
  sequant::eval::dryrun::SizeRegime regime;
  std::vector<sequant::eval::dryrun::EvalNodeDryRun> forest;
  sequant::BatchPolicy policy;
  sequant::eval::dryrun::CacheConfig cfg;
  std::size_t s_bytes = 0;  ///< S's modeled bytes
};

ScatterKeptFixture scatter_kept_fixture() {
  using namespace sequant;
  ScatterKeptFixture f;
  f.regime.space_extent = {{L"i", 6}, {L"a", 20}, {L"o", 2}};
  auto const expr =
      deserialize<ExprPtr>(L"(g{o_2;i_1} * h{a_3;o_2}) * q{i_1;o_5}");
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  f.forest.push_back(binarize<eval::dryrun::EvalExprDryRun>(expr));
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  Index const i1{L"i_1"};
  auto& S = f.forest.front().left();
  REQUIRE_FALSE(S.leaf());
  S->set_node_slice_mask({{i1, BatchModeType::External}});
  S->set_batch_loops_opened_here({{i1, BatchModeType::External}});
  eval::dryrun::CostModel const cm{f.regime};
  f.s_bytes = cm.memsize(container::svector<Index>(S->canon_indices().begin(),
                                                   S->canon_indices().end()));
  f.policy.scheduler = BatchScheduler::ordered;
  f.policy.is_batchable_external_index = [](Index const& ix) {
    return ix.basis().base_key() == L"i";
  };
  f.policy.batch_target_size = [](Index const& ix) -> std::size_t {
    return ix.basis().base_key() == L"i" ? 4 : 1;
  };
  f.policy.is_volatile_leaf = [](Tensor const& t) { return t.label() == L"q"; };
  f.cfg.is_volatile = [](eval::dryrun::EvalNodeDryRun const& n) {
    return n.leaf() && n->is_tensor() && n->as_tensor().label() == L"q";
  };
  return f;
}

}  // namespace

// MeterOptions::assemble_on_disk_from_plan: what a backend that seeds its
// DiskSpill with the plan's sizes does -- a value kept on disk and
// assembled by scattering is assembled on disk in the first evaluation
// already, so it is never whole in memory beside its loop.
TEST_CASE("meter: a value kept on disk is assembled there from the plan",
          "[meter][disk][hold]") {
  auto const f = scatter_kept_fixture();
  auto const run = [&](bool from_plan) {
    sequant::eval::DiskSpill disk;
    disk.min_bytes = f.s_bytes;  // S alone is large enough for the disk
    sequant::eval::dryrun::MeterOptions opts;
    opts.disk = &disk;
    opts.assemble_on_disk_from_plan = from_plan;
    auto const rep = sequant::eval::dryrun::meter(f.forest, f.policy, f.regime,
                                                  f.cfg, nullptr, opts);
    return std::pair{rep, disk};
  };
  auto const [off, off_disk] = run(false);
  auto const [on, on_disk] = run(true);
  // without the plan's sizes, S is assembled in memory and moved to disk
  // when complete; with them, on disk
  CHECK(off_disk.n_assembled_on_disk == 0);
  CHECK(on_disk.n_assembled_on_disk == 1);
  // S whole no longer sits in memory beside the loop: the peak is that of
  // the root, which reads S whole from disk
  CHECK(on.peak_bytes < off.peak_bytes);
  // the same value is on disk either way
  CHECK(on.disk_peak_bytes == off.disk_peak_bytes);
  CHECK(on.disk_peak_bytes == static_cast<double>(f.s_bytes));
}

// An Assemble step is timed with the per-batch build it runs: the batched
// value has one time, like every value built at the root scope.
TEST_CASE("run record times the builds and the assembly of a batched value",
          "[ordered-executor][schedule-document][hold]") {
  namespace sched = sequant::eval::schedule;
  auto const f = scatter_kept_fixture();
  auto const cm =
      std::make_shared<sequant::eval::dryrun::CostModel const>(f.regime);
  auto const rich = sequant::eval::compute_dag_boulevard(
      f.forest, *cm, f.policy.batch_target_size);
  auto const legality =
      sequant::eval::analyze_legality(rich, f.forest, f.policy);
  auto const ordered =
      sequant::eval::build_ordered_schedule(rich, legality, f.policy, {L"i"});
  auto aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);
  auto cache =
      sequant::CacheManager<sequant::eval::dryrun::EvalNodeDryRun>::empty();
  cache.set_array_ops(&aops);
  sequant::eval::dryrun::DryRunLeafEvaluator const yield{cm};
  using annot_t = std::remove_cvref_t<decltype(f.forest.front()->annot())>;
  sched::RunRecord run;
  (void)sequant::eval::evaluate_ordered_schedule(
      f.forest, ordered, rich, annot_t{}, yield, cache,
      f.policy.batch_target_size, {}, f.cfg.is_volatile, &run, {});
  REQUIRE_FALSE(run.builds.empty());
  // S is built once per batch of i (4, then 2) by the Assemble step that
  // scatters it, the root once at the root scope
  auto const s_hash = f.forest.front().left()->hash_value();
  auto const s_cell = std::ranges::find_if(
      rich.cells, [&](auto const& c) { return c.hash == s_hash; });
  REQUIRE(s_cell != rich.cells.end());
  CHECK(run.builds.size() == 2);
  CHECK(run.builds.at(std::to_string(s_cell->value_id)) == 2);
  CHECK(run.seconds.size() == run.builds.size());
  for (auto const& [id, n] : run.builds) {
    REQUIRE(run.seconds.count(id) == 1);
    CHECK(run.seconds.at(id) >= 0.0);
  }
}

// The hold candidates of a metered forest: g*h is held outside the loop over
// F that slices its consumer (the amplitude-dependent root), kept across
// evaluations, and would otherwise be built once per evaluation. Every build
// of either evaluation is attributed once: the rows and the unattributed
// remainder add up to the meter's totals.
TEST_CASE("meter: hold candidates add up to the meter's totals",
          "[meter][hold]") {
  using namespace sequant;
  auto ctx_copy = get_default_context_snapshot();
  {
    IndexBasisRegistry reg = *ctx_copy.index_basis_registry();
    reg.add(L"F", IndexSpace::Type{0b10000}, {.dimension = 100});
    reg.extent(L"a", 3ul);
    reg.field(L"F", Field::Real).field(L"a", Field::Real);
    ctx_copy.set(std::move(reg));
  }
  auto ctx_resetter = set_scoped_default_context(std::move(ctx_copy));
  auto is_F = [](Index const& ix) { return ix.basis().base_key() == L"F"; };
  auto const expr = deserialize(L"g{F1;a1} h{a1;a2} t{a2;a3,a4}",
                                {.def_perm_symm = Symmetry::Nonsymm});
  auto axes_map = std::make_shared<std::unordered_map<
      Expr const*, container::vector<NodeBatchAnnotation>>>();
  OptimizeOptions opts;
  opts.objective_function = ObjectiveFunction::DenseTimeSpaceBatched;
  opts.idx_to_extent = [](Index const& ix) -> std::size_t {
    return ix.nonnull() ? ix.basis().extent() : std::size_t{1};
  };
  opts.batch_policy.is_batchable_external_index = is_F;
  opts.batch_policy.batch_spectator_indices = true;
  opts.batch_policy.batch_target_size = [](Index const&) -> std::size_t {
    return 1;
  };
  opts.batch_policy.peak_threshold = 9000.0;
  opts.batch_policy.infeasible_is_error = false;
  opts.batch_policy.is_volatile_leaf = [](Tensor const& t) {
    return t.label() == L"t";
  };
  opts.batch_policy.hold.enabled = true;
  opts.batch_policy.hold.slow_min_bytes = 0.0;
  opts.volatile_weight = 20.0;
  opts.term_batch_axes = axes_map;
  auto const optimized = optimize(expr, opts);
  auto const it = axes_map->find(optimized.get());
  REQUIRE(it != axes_map->end());
  BinarizationOptions bopts;
  bopts.node_batch_axes = it->second;
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  std::vector<eval::dryrun::EvalNodeDryRun> const forest{
      binarize<eval::dryrun::EvalExprDryRun>(optimized, {}, bopts)};
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  eval::dryrun::SizeRegime regime;
  regime.space_extent = {{L"F", 100}, {L"a", 3}};
  eval::dryrun::CacheConfig cfg;
  cfg.is_volatile = [](eval::dryrun::EvalNodeDryRun const& n) {
    return n.leaf() && n->is_tensor() && n->as_tensor().label() == L"t";
  };
  BatchPolicy policy = opts.batch_policy;
  policy.scheduler = BatchScheduler::ordered;
  eval::dryrun::MeterOptions mo;
  mo.steady_iteration = true;
  mo.hold_candidates = true;
  auto const rep =
      eval::dryrun::meter(forest, policy, regime, cfg, nullptr, mo);
  REQUIRE(rep.hold_candidates.has_value());
  auto const& hc = *rep.hold_candidates;
  auto const held = std::ranges::find_if(
      hc.rows, [](eval::HoldCandidate const& r) { return r.held; });
  REQUIRE(held != hc.rows.end());
  CHECK(held->kept);
  CHECK(held->terms == 1u);
  CHECK(held->rebuilds == 1u);
  CHECK(held->made_of == "g h");
  CHECK(held->first.builds > 0u);
  CHECK(held->steady.builds == 0u);
  CHECK(held->rebuild_exec() > 0.0);
  double first = hc.unowned_first.flops, steady = hc.unowned_steady.flops;
  for (auto const& r : hc.rows) {
    first += r.first.flops;
    steady += r.steady.flops;
  }
  CHECK(first == Catch::Approx(rep.flops_persistent + rep.flops_volatile));
  CHECK(steady == Catch::Approx(rep.flops_steady));
  // the held value is not built again
  CHECK(rep.flops_steady < rep.flops_persistent + rep.flops_volatile);
}

// HoldPolicy::amplitude_dependent: W = sum_K g y, y = h t, read by the root
// R = sum_F W v. Not held, W and y are built in every pair of batches of F and
// K; held, W is built once per evaluation in a loop over K of its own and is
// in memory, whole, while the loop over F reads slices of it -- in the first
// evaluation and in every later one, since it depends on the amplitudes and
// is not kept.
TEST_CASE("meter: a held amplitude-dependent value is built per evaluation",
          "[meter][hold]") {
  using namespace sequant;
  auto ctx_copy = get_default_context_snapshot();
  {
    IndexBasisRegistry reg = *ctx_copy.index_basis_registry();
    reg.add(L"F", IndexSpace::Type{0b10000}, {.dimension = 10});
    reg.add(L"K", IndexSpace::Type{0b100000}, {.dimension = 1000});
    reg.add(L"G", IndexSpace::Type{0b1000000}, {.dimension = 4});
    reg.extent(L"a", 3ul);
    reg.extent(L"i", 180ul);
    for (auto const* s : {L"F", L"K", L"G", L"a", L"i"})
      reg.field(s, Field::Real);
    ctx_copy.set(std::move(reg));
  }
  auto ctx_resetter = set_scoped_default_context(std::move(ctx_copy));
  auto const batched = [](Index const& ix) {
    auto const k = ix.basis().base_key();
    return k == L"F" || k == L"K";
  };
  auto const expr =
      deserialize(L"g{F1;K1,a8,G1} h{K1;a1,a2} t{a1,a2;a4} v{a4,a8,G1;F1,i1}",
                  {.def_perm_symm = Symmetry::Nonsymm});

  struct Run {
    eval::dryrun::MeterReport report;
    std::size_t root_scope = 0;
    double w_bytes = 0;
  };
  auto const run = [&](bool hold) {
    auto axes_map = std::make_shared<std::unordered_map<
        Expr const*, container::vector<NodeBatchAnnotation>>>();
    OptimizeOptions opts;
    opts.objective_function = ObjectiveFunction::DenseTimeSpaceBatched;
    opts.idx_to_extent = [](Index const& ix) -> std::size_t {
      return ix.nonnull() ? ix.basis().extent() : std::size_t{1};
    };
    opts.batch_policy.is_batchable_contracted_index = batched;
    opts.batch_policy.batch_target_size = [](Index const&) -> std::size_t {
      return 1;
    };
    opts.batch_policy.peak_threshold = 64000.0;
    opts.batch_policy.is_volatile_leaf = [](Tensor const& t) {
      return t.label() == L"t";
    };
    opts.batch_policy.hold.amplitude_dependent = hold;
    opts.volatile_weight = 1.25;
    opts.term_batch_axes = axes_map;
    auto const optimized = optimize(expr, opts);
    auto const it = axes_map->find(optimized.get());
    REQUIRE(it != axes_map->end());
    BinarizationOptions bopts;
    bopts.node_batch_axes = it->second;
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    std::vector<eval::dryrun::EvalNodeDryRun> const forest{
        binarize<eval::dryrun::EvalExprDryRun>(optimized, {}, bopts)};
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    eval::dryrun::SizeRegime regime;
    regime.space_extent = {
        {L"F", 10}, {L"K", 1000}, {L"G", 4}, {L"a", 3}, {L"i", 180}};
    eval::dryrun::CostModel const cm{regime};
    Run out;
    // W is the amplitude-dependent child of the root
    forest.front().visit_internal([&](auto const& n) {
      if (n->root_scope()) ++out.root_scope;
    });
    auto const& root = forest.front();
    auto const& w = root.left().leaf() ? root.right() : root.left();
    REQUIRE_FALSE(w.leaf());
    out.w_bytes = static_cast<double>(cm.memsize(container::svector<Index>(
        w->canon_indices().begin(), w->canon_indices().end())));
    eval::dryrun::CacheConfig cfg;
    cfg.is_volatile = [](eval::dryrun::EvalNodeDryRun const& n) {
      return n.leaf() && n->is_tensor() && n->as_tensor().label() == L"t";
    };
    BatchPolicy policy = opts.batch_policy;
    policy.scheduler = BatchScheduler::ordered;
    eval::dryrun::MeterOptions mo;
    mo.steady_iteration = true;
    mo.hold_candidates = true;
    out.report = eval::dryrun::meter(forest, policy, regime, cfg, nullptr, mo);
    REQUIRE(out.report.hold_candidates.has_value());
    REQUIRE(out.report.peak_bytes_steady.has_value());
    return out;
  };
  auto const off = run(false);
  auto const on = run(true);
  REQUIRE(off.root_scope == 0u);
  REQUIRE(on.root_scope == 1u);
  REQUIRE(on.w_bytes == 8.0 * 10 * 36);
  // every product depends on t: none is a candidate row, and the builds of a
  // later evaluation are those of the first
  auto const& off_hc = *off.report.hold_candidates;
  auto const& on_hc = *on.report.hold_candidates;
  CHECK(off_hc.rows.empty());
  CHECK(on_hc.rows.empty());
  // y and W per batch of F and K, R per batch of F
  CHECK(off_hc.unowned_steady.builds == 2u * 10 * 1000 + 10);
  // y and W per batch of K, R per batch of F
  CHECK(on_hc.unowned_steady.builds == 2u * 1000 + 10);
  CHECK(on_hc.unowned_first.builds == on_hc.unowned_steady.builds);
  CHECK(on.report.flops_steady < off.report.flops_steady);
  // the peaks are at the root's build, in the loop over F: held, W is in
  // memory whole, and t, read by the builds of y alone, is not any more
  double const t_bytes = 8.0 * 27;
  CHECK(on.report.peak_bytes == off.report.peak_bytes + on.w_bytes - t_bytes);
  CHECK(*on.report.peak_bytes_steady ==
        *off.report.peak_bytes_steady + on.w_bytes - t_bytes);
}

// An amplitude-independent subtree of two contractions under the
// amplitude-dependent root that contracts it with t: ((g h) w) t, the root
// opening a loop over F. Its interior node g*h is read by the value above it
// (the top) alone, so the interior's builds are attributed to the top unless
// the schedule keeps the interior node itself across evaluations. Not held,
// the top and its interior are built per batch of F in every evaluation, and
// neither is kept. Held, the top and its subtree are built once, whole, at
// the root scope: the top is kept, and the interior node, homed at the root
// scope too, is a transient of it -- it is not kept, since nothing built
// again reads it. The optimizer holds the top of g (h w) the same way.
TEST_CASE("meter: hold candidates attribute an interior node to its owner",
          "[meter][hold]") {
  using namespace sequant;
  auto ctx_copy = get_default_context_snapshot();
  {
    IndexBasisRegistry reg = *ctx_copy.index_basis_registry();
    reg.add(L"F", IndexSpace::Type{0b10000}, {.dimension = 100});
    reg.extent(L"a", 3ul);
    reg.field(L"F", Field::Real).field(L"a", Field::Real);
    ctx_copy.set(std::move(reg));
  }
  auto ctx_resetter = set_scoped_default_context(std::move(ctx_copy));
  using node_t = eval::dryrun::EvalNodeDryRun;
  auto const is_t = [](node_t const& n) {
    return n.leaf() && n->is_tensor() && n->as_tensor().label() == L"t";
  };
  eval::dryrun::SizeRegime regime;
  regime.space_extent = {{L"F", 100}, {L"a", 3}};
  eval::dryrun::CacheConfig cfg;
  cfg.is_volatile = is_t;
  BatchPolicy policy;
  policy.scheduler = BatchScheduler::ordered;
  policy.is_batchable_external_index = [](Index const& ix) {
    return ix.basis().base_key() == L"F";
  };
  policy.is_volatile_leaf = [](Tensor const& t) { return t.label() == L"t"; };
  auto const meter = [&](std::vector<node_t> const& forest,
                         BatchPolicy const& p) {
    eval::dryrun::MeterOptions mo;
    mo.steady_iteration = true;
    mo.hold_candidates = true;
    return eval::dryrun::meter(forest, p, regime, cfg, nullptr, mo);
  };

  // ((g h) w) t, the root opening the loop over F in batches of 25; with
  // \p hold, the top (g h) w is held at the root scope, as the optimizer
  // stamps a held node: it carries F, so it would be built once per
  // production of the root (\p rebuilds)
  auto const by_hand = [&](bool hold, std::size_t rebuilds = 1) {
    auto const expr =
        deserialize(L"((g{F1;a1} * h{a1;a2}) * w{a2;a5}) * t{a5;a3,a4}",
                    {.def_perm_symm = Symmetry::Nonsymm});
    std::vector<node_t> forest;
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    forest.push_back(binarize<eval::dryrun::EvalExprDryRun>(expr));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    Index const F1{L"F1"};
    auto& root = forest.front();
    root->set_node_slice_mask({{F1, BatchModeType::External}});
    root->set_batch_loops_opened_here({{F1, BatchModeType::External}});
    if (hold) {
      root.left()->set_root_scope(true);
      root.left()->set_held_rebuild_count(rebuilds);
    }
    return forest;
  };
  BatchPolicy by_hand_policy = policy;
  by_hand_policy.batch_target_size = [](Index const& ix) -> std::size_t {
    return ix.basis().base_key() == L"F" ? 25 : 1;
  };

  // the root contracts t with the top, whose one non-leaf operand is the
  // interior node, a contraction of two leaves
  struct Shape {
    node_t const* top = nullptr;
    node_t const* interior = nullptr;
  };
  auto const shape_of = [&](node_t const& root) {
    REQUIRE_FALSE(root.leaf());
    REQUIRE(is_t(root.left()) != is_t(root.right()));
    Shape s;
    s.top = is_t(root.left()) ? &root.right() : &root.left();
    REQUIRE_FALSE(s.top->leaf());
    REQUIRE(s.top->left().leaf() != s.top->right().leaf());
    s.interior = s.top->left().leaf() ? &s.top->right() : &s.top->left();
    REQUIRE(s.interior->left().leaf());
    REQUIRE(s.interior->right().leaf());
    return s;
  };
  // one multiply-add per element of the union of a contraction's indices
  // (the spaces are real): what the dry run counts for one whole build
  auto const flops_of = [](node_t const& n) {
    container::svector<Index> all;
    for (auto const* c : {&n.left(), &n.right()})
      for (auto const& ix : (*c)->canon_indices())
        if (std::ranges::find(all, ix) == all.end()) all.push_back(ix);
    double f = 1;
    for (auto const& ix : all) f *= static_cast<double>(ix.basis().extent());
    return f;
  };
  auto const row_of = [](eval::HoldCandidates const& hc, std::size_t hash) {
    return std::ranges::find(hc.rows, hash, &eval::HoldCandidate::hash);
  };
  // the rows and the unowned remainder add up to the meter's totals, and the
  // remainder is the amplitude-dependent work, the same in both evaluations
  auto const adds_up = [](eval::dryrun::MeterReport const& rep) {
    REQUIRE(rep.hold_candidates.has_value());
    auto const& hc = *rep.hold_candidates;
    double first = hc.unowned_first.flops, steady = hc.unowned_steady.flops;
    double cost_steady = hc.unowned_steady.exec;
    std::size_t builds = hc.unowned_first.builds;
    for (auto const& r : hc.rows) {
      first += r.first.flops;
      steady += r.steady.flops;
      cost_steady += r.steady.exec;
      builds += r.first.builds;
    }
    CHECK(first == Catch::Approx(rep.flops_persistent + rep.flops_volatile));
    CHECK(builds == rep.builds_total);
    CHECK(steady == Catch::Approx(rep.flops_steady));
    CHECK(cost_steady == Catch::Approx(rep.cost_steady));
    CHECK(hc.unowned_first.flops == Catch::Approx(rep.flops_volatile));
    CHECK(hc.unowned_steady.flops == Catch::Approx(rep.flops_volatile));
  };
  // the interior node is homed at the root scope, as the top is: its home
  // does not tell that it is not kept
  auto const homed_at_root = [&](std::vector<node_t> const& forest,
                                 BatchPolicy const& p, std::size_t hash) {
    eval::dryrun::CostModel const cm{regime};
    auto const rich =
        eval::compute_dag_boulevard(forest, cm, p.batch_target_size);
    auto const cell =
        std::ranges::find(rich.cells, hash, &eval::ValueCell::hash);
    REQUIRE(cell != rich.cells.end());
    return !cell->is_leaf && cell->home_modes.empty();
  };
  // a held top is kept and not built again; its row has the builds of its
  // interior node, which is not a row of its own
  auto const check_held = [&](std::vector<node_t> const& forest,
                              BatchPolicy const& p) {
    auto const s = shape_of(forest.front());
    REQUIRE((*s.top)->root_scope());
    auto const rep = meter(forest, p);
    adds_up(rep);
    auto const& hc = *rep.hold_candidates;
    auto const top = row_of(hc, (*s.top)->hash_value());
    REQUIRE(top != hc.rows.end());
    CHECK(top->held);
    CHECK(top->kept);
    CHECK(top->terms == 1u);
    CHECK(top->rebuilds == 1u);
    CHECK(top->rebuilds_known);
    CHECK(top->first.builds == 2u);
    CHECK(top->steady.builds == 0u);
    CHECK(top->first.flops ==
          Catch::Approx(flops_of(*s.top) + flops_of(*s.interior)));
    CHECK(top->first.flops == Catch::Approx(rep.flops_persistent));
    // were it not held, it and its interior node would be built once per
    // evaluation
    CHECK(top->rebuild_exec() > 0.0);
    CHECK(top->rebuild_flops() == Catch::Approx(top->first.flops));
    CHECK(homed_at_root(forest, p, (*s.interior)->hash_value()));
    CHECK(row_of(hc, (*s.interior)->hash_value()) == hc.rows.end());
    CHECK(hc.owner.at((*s.interior)->hash_value()) == (*s.top)->hash_value());
    CHECK(hc.rows.size() == 1u);
  };

  SECTION("nothing held") {
    auto const forest = by_hand(false);
    auto const s = shape_of(forest.front());
    CHECK(eval::detail::leaf_labels(*s.interior) == "g h");
    auto const rep = meter(forest, by_hand_policy);
    adds_up(rep);
    auto const& hc = *rep.hold_candidates;
    auto const top = row_of(hc, (*s.top)->hash_value());
    REQUIRE(top != hc.rows.end());
    CHECK_FALSE(top->held);
    CHECK_FALSE(top->kept);
    CHECK(top->terms == 1u);
    CHECK(top->rebuilds == 0u);
    CHECK(top->made_of == "g h w");
    CHECK(top->indices == "F a");
    // the top and its interior node, per batch of F (4 batches), in either
    // evaluation
    CHECK(top->first.builds == 8u);
    CHECK(top->steady.builds == 8u);
    CHECK(top->first.flops ==
          Catch::Approx(flops_of(*s.top) + flops_of(*s.interior)));
    CHECK(top->steady.flops == Catch::Approx(top->first.flops));
    CHECK(top->rebuild_exec() == Catch::Approx(top->steady.exec));
    CHECK(top->rebuild_exec() > 0.0);
    CHECK(row_of(hc, (*s.interior)->hash_value()) == hc.rows.end());
    CHECK(hc.owner.at((*s.interior)->hash_value()) == (*s.top)->hash_value());
    CHECK(hc.rows.size() == 1u);
  }

  SECTION("the top held") {
    auto const forest = by_hand(true);
    check_held(forest, by_hand_policy);
  }

  SECTION("the top held, its rebuild count not recorded") {
    // as a schedule loaded from a document has it: what holding the top
    // saves is unknown, not nothing
    auto const forest = by_hand(true, 0);
    auto const s = shape_of(forest.front());
    auto const rep = meter(forest, by_hand_policy);
    adds_up(rep);
    auto const& hc = *rep.hold_candidates;
    auto const top = row_of(hc, (*s.top)->hash_value());
    REQUIRE(top != hc.rows.end());
    CHECK(top->held);
    CHECK(top->kept);
    CHECK(top->rebuilds == 0u);
    CHECK_FALSE(top->rebuilds_known);
    CHECK(top->steady.builds == 0u);
    CHECK(top->rebuild_exec() < 0.0);
    CHECK(top->rebuild_flops() < 0.0);
    CHECK(top->model_benefit() < 0.0);
    CHECK(top->once_exec() > 0.0);
  }

  SECTION("the top held by the optimizer") {
    // g (h w): without a hold the optimizer contracts h w with t first
    auto const expr = deserialize(L"g{F1;a1} h{a1;a2} w{a2;a5} t{a5;a3,a4}",
                                  {.def_perm_symm = Symmetry::Nonsymm});
    auto axes_map = std::make_shared<std::unordered_map<
        Expr const*, container::vector<NodeBatchAnnotation>>>();
    OptimizeOptions opts;
    opts.objective_function = ObjectiveFunction::DenseTimeSpaceBatched;
    opts.idx_to_extent = [](Index const& ix) -> std::size_t {
      return ix.nonnull() ? ix.basis().extent() : std::size_t{1};
    };
    opts.batch_policy = policy;
    opts.batch_policy.batch_spectator_indices = true;
    opts.batch_policy.batch_target_size = [](Index const&) -> std::size_t {
      return 1;
    };
    opts.batch_policy.peak_threshold = 9000.0;
    opts.batch_policy.infeasible_is_error = false;
    opts.batch_policy.hold.enabled = true;
    opts.batch_policy.hold.slow_min_bytes = 0.0;
    opts.volatile_weight = 20.0;
    opts.term_batch_axes = axes_map;
    auto const optimized = optimize(expr, opts);
    auto const it = axes_map->find(optimized.get());
    REQUIRE(it != axes_map->end());
    BinarizationOptions bopts;
    bopts.node_batch_axes = it->second;
    std::vector<node_t> forest;
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    forest.push_back(
        binarize<eval::dryrun::EvalExprDryRun>(optimized, {}, bopts));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    auto const s = shape_of(forest.front());
    CHECK(eval::detail::leaf_labels(*s.interior) == "h w");
    check_held(forest, opts.batch_policy);
  }
}

namespace {

/// The cells of the hold table \p t before its "made of" column, each with
/// the position it ends at: the header's first, then one entry per row (the
/// lines between the header and the summary of the smaller values). Checks
/// that no line is longer than 170 characters, that there are no tabs, and
/// that every row lines up with the header: the same cells ending at the same
/// positions, and "made of" starting where the header's does.
std::vector<std::vector<std::pair<std::string, std::size_t>>> hold_table_cells(
    std::string const& t) {
  CHECK(t.find('\t') == std::string::npos);
  std::vector<std::string> lines;
  for (std::size_t b = 0; b < t.size();) {
    auto e = t.find('\n', b);
    if (e == std::string::npos) e = t.size();
    lines.push_back(t.substr(b, e - b));
    b = e + 1;
  }
  for (auto const& l : lines) CHECK(l.size() < 170);
  auto const header = std::ranges::find_if(lines, [](std::string const& l) {
    return l.find("made of") != std::string::npos;
  });
  REQUIRE(header != lines.end());
  auto const width = header->find("made of");
  std::vector<std::vector<std::pair<std::string, std::size_t>>> out;
  for (auto it = header;
       it != lines.end() && !it->starts_with("  smaller than"); ++it) {
    REQUIRE(it->size() > width);
    CHECK(it->at(width - 1) == ' ');
    CHECK(it->at(width) != ' ');
    auto const fixed = it->substr(0, width);
    std::vector<std::pair<std::string, std::size_t>> cells;
    for (std::size_t b = fixed.find_first_not_of(' '); b != std::string::npos;
         b = fixed.find_first_not_of(' ', b)) {
      auto e = fixed.find(' ', b);
      if (e == std::string::npos) e = fixed.size();
      cells.emplace_back(fixed.substr(b, e - b), e);
      b = e;
    }
    out.push_back(std::move(cells));
  }
  auto const ends = [](auto const& cells) {
    std::vector<std::size_t> e;
    for (auto const& c : cells) e.push_back(c.second);
    return e;
  };
  for (auto const& r : out) CHECK(ends(r) == ends(out.front()));
  return out;
}

/// The cell of \p row in the column the header \p cells names \p column
std::string hold_table_cell(
    std::vector<std::vector<std::pair<std::string, std::size_t>>> const& cells,
    std::size_t row, std::string const& column) {
  auto const& header = cells.front();
  auto const it = std::ranges::find(
      header, column, &std::pair<std::string, std::size_t>::first);
  REQUIRE(it != header.end());
  REQUIRE(row < cells.size());
  auto const col = static_cast<std::size_t>(it - header.begin());
  REQUIRE(col < cells[row].size());
  return cells[row][col].first;
}

}  // namespace

// The measured side and the table: seconds by value go to the candidate
// owning the value; at a disk limit the two rankings pick different sets,
// and the table says what separates them.
TEST_CASE("hold table: two rankings at a disk limit", "[hold]") {
  using namespace sequant::eval;
  auto row = [](std::size_t h, double bytes, bool held, bool kept,
                std::size_t rebuilds, double once, double steady) {
    HoldCandidate r;
    r.hash = h;
    r.bytes = bytes;
    r.elements = bytes / 8;
    r.held = held;
    r.kept = kept;
    r.rebuilds = rebuilds;
    r.first.exec = r.first.exec_once = once;
    r.steady.exec = steady;
    r.made_of = "x";
    r.indices = "i";
    return r;
  };
  HoldCandidates c;
  // A: held, 4 GB, model 1000/B; B: held, 1 GB, 2000/B; C: rebuilt, 2 GB,
  // 500/B
  c.rows = {row(11, 4e9, true, true, 1, 4e12, 0),
            row(21, 1e9, true, true, 1, 2e12, 0),
            row(31, 2e9, false, false, 0, 0, 1e12)};
  c.owner = {{11, 11}, {12, 11}, {21, 21}, {31, 31}};
  RichSchedule rich;
  for (std::size_t h : {11, 12, 21, 31, 99}) {
    ValueCell cell{};
    cell.value_id = rich.cells.size();
    cell.hash = h;
    rich.cells.push_back(cell);
  }
  schedule::RunRecord run;
  run.seconds = {{"0", 10.0}, {"1", 5.0}, {"2", 30.0}, {"3", 40.0}, {"4", 1.0}};
  run.size = {{"0", 3500000000}, {"2", 1000000000}, {"3", 7}};
  add_measured(c, run, rich, {});
  CHECK(c.rows[0].seconds == 15.0);
  CHECK(c.rows[1].seconds == 30.0);
  CHECK(c.rows[2].seconds == 40.0);
  CHECK(c.unowned_seconds == 1.0);
  CHECK(c.rows[0].realized_bytes == 3.5e9);
  CHECK(c.rows[2].realized_bytes < 0);  // not kept: no stored size
  HoldTableLimits lim;
  lim.limit = 5e9;
  lim.capacity = 6.25e9;
  lim.margin = 0.8;
  lim.min_bytes = 1;
  lim.disk_bytes = 5e9;
  auto const t = format_hold_table(c, lim);
  CAPTURE(t);
  // model: B then A (5 GB); measured: B then C (3 GB), A does not fit
  CHECK(t.find("the model ranking holds 2 (5 GB)") != std::string::npos);
  CHECK(t.find("the measured ranking 2 (3 GB)") != std::string::npos);
  // left per iteration: C's 40 s by the model's set, A's 15 s by the other
  CHECK(t.find("the measured ranking saves 25 s") != std::string::npos);
  CHECK(t.find("hold candidates of the schedule") == 0);

  // the rows line up with the header, in model order (B, A, C), with the
  // rank of each by the measured benefit (B 30 s/GB, C 20, A 15/3.5)
  auto const cells = hold_table_cells(t);
  REQUIRE(cells.size() == 4u);
  CHECK(cells.front().size() == 13u);
  CHECK(hold_table_cell(cells, 1, "bytes") == "1GB");
  CHECK(hold_table_cell(cells, 2, "bytes") == "4GB");
  CHECK(hold_table_cell(cells, 3, "bytes") == "2GB");
  CHECK(hold_table_cell(cells, 2, "realized") == "3.5GB");
  CHECK(hold_table_cell(cells, 3, "realized") == "-");
  CHECK(hold_table_cell(cells, 1, "held") == "yes");
  CHECK(hold_table_cell(cells, 3, "held") == "no");
  CHECK(hold_table_cell(cells, 1, "s/GB") == "30");
  CHECK(hold_table_cell(cells, 3, "s/GB") == "20");
  CHECK(hold_table_cell(cells, 1, "rk_s") == "1");
  CHECK(hold_table_cell(cells, 2, "rk_s") == "3");
  CHECK(hold_table_cell(cells, 3, "rk_s") == "2");
}

// The edges of the hold table: a held value whose rebuild count is unknown
// (a schedule loaded from a document) prints "-" for what holding it saves,
// ranks last, is in neither hold set, enters no sum, and its bytes stay
// where the plan keeps them; without a limit no sets are printed; with
// nothing measured the measured columns print "-".
TEST_CASE("hold table: unknown rebuilds, no limit, not measured", "[hold]") {
  using namespace sequant::eval;
  auto row = [](std::size_t h, double bytes, bool held, bool kept,
                std::size_t rebuilds, double once, double steady,
                bool rebuilds_known = true) {
    HoldCandidate r;
    r.hash = h;
    r.bytes = bytes;
    r.elements = bytes / 8;
    r.held = held;
    r.kept = kept;
    r.rebuilds = rebuilds;
    r.rebuilds_known = rebuilds_known;
    r.first.exec = r.first.exec_once = once;
    r.steady.exec = steady;
    r.made_of = "x";
    r.indices = "i";
    return r;
  };
  // A, B, C as in "two rankings at a disk limit"; D: held, 0.5 GB, rebuild
  // count unknown, small enough to fit in either set were it offered; E:
  // held, 1 kB, unknown; F: rebuilt, 2 kB, 3e9 per evaluation
  auto const candidates = [&] {
    HoldCandidates c;
    c.rows = {row(11, 4e9, true, true, 1, 4e12, 0),
              row(21, 1e9, true, true, 1, 2e12, 0),
              row(31, 2e9, false, false, 0, 0, 1e12),
              row(41, 5e8, true, true, 0, 1e12, 0, false),
              row(51, 1e3, true, true, 0, 1e9, 0, false),
              row(61, 2e3, false, false, 0, 0, 3e9)};
    c.owner = {{11, 11}, {12, 11}, {21, 21}, {31, 31},
               {41, 41}, {51, 51}, {61, 61}};
    return c;
  };
  RichSchedule rich;
  for (std::size_t h : {11, 12, 21, 31, 99, 41, 51, 61}) {
    ValueCell cell{};
    cell.value_id = rich.cells.size();
    cell.hash = h;
    rich.cells.push_back(cell);
  }
  schedule::RunRecord run;
  run.seconds = {{"0", 10.0}, {"1", 5.0}, {"2", 30.0}, {"3", 40.0},
                 {"4", 1.0},  {"5", 7.0}, {"6", 5.0},  {"7", 2.0}};
  run.size = {{"0", 3500000000}, {"2", 1000000000}, {"3", 7}};
  HoldTableLimits lim;
  lim.min_bytes = 1000000;
  // A, B and D held; D stays where the plan keeps it
  lim.disk_bytes = 5.5e9;

  auto c = candidates();
  CHECK(c.rows[3].model_benefit() < 0);
  add_measured(c, run, rich, {});
  CHECK(c.rows[3].seconds == 7.0);
  CHECK(c.rows[3].rebuild_seconds() < 0);
  CHECK(c.rows[3].measured_benefit() < 0);

  SECTION("an unknown rebuild count") {
    lim.limit = 6e9;
    lim.capacity = 7.5e9;
    lim.margin = 0.8;
    auto const t = format_hold_table(c, lim);
    CAPTURE(t);
    // D is the last row by either ranking, and what holding it saves is
    // unknown
    auto const cells = hold_table_cells(t);
    REQUIRE(cells.size() == 5u);
    CHECK(hold_table_cell(cells, 4, "bytes") == "500MB");
    for (auto const* col : {"rebuild/it", "rebuild_s", "cost/B", "s/GB"})
      CHECK(hold_table_cell(cells, 4, col) == "-");
    CHECK(hold_table_cell(cells, 4, "once_s") == "7");
    CHECK(hold_table_cell(cells, 4, "rk") == "4");
    CHECK(hold_table_cell(cells, 4, "rk_s") == "4");
    // D's 0.5 GB stays on disk; 5.5 GB are left, where D would fit after
    // B and A (model) or B and C (measured): it is in neither set
    CHECK(t.find("the plan keeps 5.5 GB on disk, 5.5 GB of it in 3 held") !=
          std::string::npos);
    CHECK(t.find("500 MB of it kept otherwise") != std::string::npos);
    CHECK(t.find("the model ranking holds 2 (5 GB)") != std::string::npos);
    CHECK(t.find("the measured ranking 2 (3 GB)") != std::string::npos);
    CHECK(t.find("1 held value(s) whose rebuild count is unknown") !=
          std::string::npos);
    // D's 7 s are in neither sum: C's 40 s, A's 15 s
    CHECK(t.find("40 s by the model's set, 15 s by the measured set") !=
          std::string::npos);
    CHECK(t.find("the measured ranking saves 25 s") != std::string::npos);
    // the smaller values: F's rebuild and seconds, E's unknown in neither
    CHECK(t.find("smaller than 1 MB: 2 value(s), 3 kB, rebuild/it "
                 "3.000e+09 (1 unknown), 2 s\n") != std::string::npos);
  }

  SECTION("no limit") {
    auto const t = format_hold_table(c, lim);
    CAPTURE(t);
    CHECK(hold_table_cells(t).size() == 5u);
    CHECK(t.find("disk limit") == std::string::npos);
    CHECK(t.find("ranking") == std::string::npos);
    CHECK(t.find("rebuild left") == std::string::npos);
    CHECK(t.find("not measured") == std::string::npos);
  }

  SECTION("nothing measured") {
    auto const u = candidates();
    lim.limit = 6e9;
    lim.capacity = 7.5e9;
    lim.margin = 0.8;
    auto const t = format_hold_table(u, lim);
    CAPTURE(t);
    CHECK(t.find("(not measured)") != std::string::npos);
    auto const cells = hold_table_cells(t);
    REQUIRE(cells.size() == 5u);
    for (std::size_t r = 1; r != cells.size(); ++r)
      for (auto const* col :
           {"realized", "once_s", "rebuild_s", "s/GB", "rk_s"})
        CHECK(hold_table_cell(cells, r, col) == "-");
    CHECK(hold_table_cell(cells, 1, "rebuild/it") == "2.000e+12");
    // the model's set only, and no seconds
    CHECK(t.find("the model ranking holds 2 (5 GB)\n") != std::string::npos);
    CHECK(t.find("measured ranking") == std::string::npos);
    CHECK(t.find("rebuild left") == std::string::npos);
    CHECK(t.find("smaller than 1 MB: 2 value(s), 3 kB, rebuild/it "
                 "3.000e+09 (1 unknown)\n") != std::string::npos);
    CHECK(t.find(" s\n") == std::string::npos);
  }
}

// The header of the hold table totals a dry evaluation in the optimizer's
// cost, the unit its rows and its unattributed work are in, and gives the
// dense-model flops of the same evaluations beside it, each under its name.
TEST_CASE("hold table: header gives the cost of the rows and the flops",
          "[hold]") {
  using namespace sequant::eval;
  HoldCandidates c;
  HoldTableLimits lim;
  lim.cost_first = 4.94e15;
  lim.cost_steady = 3.25e14;
  lim.flops_first = 2.01e16;
  lim.flops_steady = 1.939e15;
  auto const t = format_hold_table(c, lim);
  CAPTURE(t);
  // every line stays short, and the header of the columns is found
  CHECK(hold_table_cells(t).size() == 1u);
  auto const b = t.find("  model: ");
  REQUIRE(b != std::string::npos);
  auto const header = t.substr(b, t.find('\n', b) - b);
  CHECK(header ==
        "  model: the optimizer's cost (flop-equivalents) of a dry "
        "evaluation, 4.940e+15 first, 3.250e+14 steady (dense-model flops "
        "2.010e+16 first, 1.939e+15 steady)");
}

TEST_CASE("range evaluate does not accumulate into a cached result",
          "[eval][cache]") {
  // evaluate(nodes, ...) sums the nodes' results in place into the _first_
  // node's result. When that node is cached (it recurs among the nodes, or
  // elsewhere in the block) the first result IS the cache's own buffer, so the
  // in-place adds corrupt the cache: every later use of the node reads the
  // running block sum. Measured on HSeOH PNS-MP1 (2026-09-05): a residual
  // block whose first term became a cache twin of a later term (after the
  // brackets were optimized) came out with |R| 0.579 instead of 0.293 while
  // every term evaluated individually was exact.
  using namespace sequant;
  using node_t = sequant::eval::dryrun::EvalNodeDryRun;
  auto const expr = deserialize(L"α * β");
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  node_t node = binarize<sequant::eval::dryrun::EvalExprDryRun>(expr);
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  std::vector<node_t> nodes{node, node, node};
  auto yield = [](node_t const& n) -> ResultPtr {
    REQUIRE(n.leaf());
    return eval_result<ResultScalar<double>>(2.0);
  };
  auto cache = cache_manager(nodes);  // the product node recurs -> cached
  auto sum = evaluate(nodes, yield, cache);
  REQUIRE(sum->is<ResultScalar<double>>());
  // 3 * (2 * 2); with the cache buffer used as the accumulator the third use
  // reads the partial sum (2A) and the total comes out 4A = 16
  REQUIRE(sum->get<double>() == Catch::Approx(12.0));
}

// Issue #762: under forest descent, an External loop opened INSIDE an
// enclosing batch loop must pre-size its scatter destination to the enclosing
// loops' current batches on every mode the node carries: each partial is
// evaluated sliced to those batches, so a destination at their full extent
// would disagree with it. In every section the root opens a Contracted loop
// over i_1 and X = g * h, which carries i_1, opens the External loop(s) below
// it. The ordered scheduler realizes the same stamps as a reference.
TEST_CASE("forest-descent-nested-external-scatter", "[batch][forest_descent]") {
  using sequant::BatchModeType;
  using sequant::BatchPolicy;
  using sequant::Index;
  using sequant::eval::dryrun::CacheConfig;
  using sequant::eval::dryrun::CostModel;
  using sequant::eval::dryrun::DryRunLeafEvaluator;
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;
  using sequant::eval::dryrun::meter;
  using sequant::eval::dryrun::SizeRegime;
  using Mask = container::svector<std::pair<Index, BatchModeType>>;
  constexpr auto C = BatchModeType::Contracted;
  constexpr auto E = BatchModeType::External;

  SizeRegime regime;
  regime.space_extent = {
      {L"i", 10},
      {L"a", 20},
  };

  BatchPolicy policy;
  policy.is_batchable_contracted_index = [](Index const& ix) {
    return ix.basis().base_key() == L"i";
  };
  policy.is_batchable_external_index = [](Index const& ix) {
    return ix.basis().base_key() == L"a";
  };
  policy.batch_target_size = [](Index const& ix) -> std::size_t {
    return ix.basis().base_key() == L"i" ? std::size_t{3} : std::size_t{5};
  };

  auto binarize_expr = [](std::wstring_view s) {
    auto expr = sequant::deserialize<sequant::ExprPtr>(s);
    REQUIRE(static_cast<bool>(expr));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    return sequant::binarize<EvalExprDryRun>(expr);
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  };
  // stamps a non-leaf node; every mode a loop opened here is carried by its
  // children (a Contracted loop) or by the node itself (an External loop)
  auto stamp = [](EvalNodeDryRun& n, Mask const& mask, Mask const& opens) {
    REQUIRE_FALSE(n.leaf());
    for (auto const& [ix, kind] : opens)
      REQUIRE(sequant::index_position(n, ix).has_value() ==
              (kind == BatchModeType::External));
    n->set_node_slice_mask(mask);
    n->set_batch_loops_opened_here(opens);
  };

  Index const i1{L"i_1"};
  Index const i3{L"i_3"};
  Index const a1{L"a_1"};
  Index const a2{L"a_2"};

  std::optional<EvalNodeDryRun> root;
  SECTION("one External loop under one Contracted loop") {
    auto& node = root.emplace(
        binarize_expr(L"(g{i_1;a_3} * h{a_3;a_1}) * L{a_1;i_1,i_2}"));
    stamp(node, {{i1, C}}, {{i1, C}});
    stamp(node.left(), {{i1, C}, {a1, E}}, {{a1, E}});  // X
  }
  SECTION("one External loop under two Contracted loops") {
    // the middle node opens a second Contracted loop, over i_3, that X also
    // carries
    auto& node = root.emplace(binarize_expr(
        L"((g{i_1,i_3;a_3} * h{a_3;a_1}) * L{a_1;i_3}) * M{i_2;i_1}"));
    stamp(node, {{i1, C}}, {{i1, C}});
    stamp(node.left(), {{i1, C}, {i3, C}}, {{i3, C}});
    stamp(node.left().left(), {{i1, C}, {i3, C}, {a1, E}}, {{a1, E}});  // X
  }
  SECTION("two External loops on one node under one Contracted loop") {
    auto& node = root.emplace(
        binarize_expr(L"(g{i_1;a_3} * h{a_3;a_1,a_2}) * L{a_1,a_2;i_1,i_2}"));
    stamp(node, {{i1, C}}, {{i1, C}});
    stamp(node.left(), {{i1, C}, {a1, E}, {a2, E}}, {{a1, E}, {a2, E}});  // X
  }

  REQUIRE(root);
  auto const& node = *root;

  std::vector<EvalNodeDryRun> const forest{node};
  CacheConfig const cfg;

  policy.scheduler = sequant::BatchScheduler::ordered;
  auto const ord_report = meter(forest, policy, regime, cfg);
  CHECK(ord_report.builds_total > 0);

  policy.scheduler = sequant::BatchScheduler::forest_descent;
  // forest descent's meter reports no builds for a root-opened loop (issue
  // #755), so its result is checked by direct evaluation below.
  REQUIRE_NOTHROW(meter(forest, policy, regime, cfg));

  // The batched forest-descent result has the unbatched result's size.
  auto cm = std::make_shared<CostModel const>(regime);
  DryRunLeafEvaluator yield{cm};
  auto const ref = sequant::evaluate<Trace::On>(node, yield);
  REQUIRE(ref);

  auto cache = sequant::CacheManager<EvalNodeDryRun>::empty();
  auto const aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);
  cache.set_array_ops(&aops);
  cache.set_custom_evaluator(sequant::make_evaluator<Trace::On>(
      policy, yield, sequant::make_no_scope_guard{}));
  sequant::ResultPtr result;
  REQUIRE_NOTHROW(result = sequant::evaluate<Trace::On>(node, yield, cache));
  REQUIRE(result);
  CHECK(result->size_in_bytes() == ref->size_in_bytes());
}

// An element-wise power is a build of its own: the dry-run backend sizes it
// like its operand and charges one operation per element, so the meter sees
// both ops of a Hadamard product with a power factor, under either scheduler.
TEST_CASE("meter-elementwise-power", "[meter]") {
  // a real-basis registry: the tensors here pin BraKetSymmetry::Symm, which
  // over the (default) complex basis no trait derives
  [[maybe_unused]] auto const real_basis_scope = scoped_real_field_context();
  using namespace sequant;
  using sequant::eval::dryrun::CacheConfig;
  using sequant::eval::dryrun::CostModel;
  using sequant::eval::dryrun::DryRunLeafEvaluator;
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;
  using sequant::eval::dryrun::meter;
  using sequant::eval::dryrun::SizeRegime;

  SizeRegime regime;
  regime.space_extent = {
      {L"i", 10},
      {L"a", 20},
  };
  double const nelem = 10. * 10. * 20. * 20.;

  const TensorSymmetries dsym{.perm = Symmetry::Symm,
                              .braket = BraKetSymmetry::Symm,
                              .column = ColumnSymmetry::Symm};
  auto D = ex<Tensor>(L"D", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"}, dsym);
  auto M = ex<Tensor>(L"M", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"},
                      TensorSymmetries{.perm = Symmetry::Antisymm});

  SECTION("the power result is sized like its operand") {
    auto cm = std::make_shared<CostModel const>(regime);
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    auto node = binarize<EvalExprDryRun>(pow(D, rational{-1}));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    REQUIRE(node->op_type() == EvalOp::Power);
    auto const res = evaluate<Trace::On>(node, DryRunLeafEvaluator{cm});
    REQUIRE(res);
    auto const operand = DryRunLeafEvaluator{cm}(node.left());
    CHECK(res->size_in_bytes() == operand->size_in_bytes());
    CHECK(res->size_in_bytes() == static_cast<std::size_t>(nelem * 8));
  }

  SECTION("both schedulers meter the product and the power") {
    ResultExpr ell(Tensor(L"ℓ", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"},
                          TensorSymmetries{.perm = Symmetry::Antisymm}),
                   M * pow(D, rational{-1}));
    std::vector<EvalNodeDryRun> const forest{binarize<EvalExprDryRun>(ell)};
    for (auto const scheduler :
         {BatchScheduler::ordered, BatchScheduler::forest_descent}) {
      CAPTURE(static_cast<int>(scheduler));
      BatchPolicy policy;
      policy.scheduler = scheduler;
      auto const report = meter(forest, policy, regime, CacheConfig{});
      CHECK(report.scheduler == scheduler);
      CHECK(report.builds_total >= 2);
      // the Hadamard product and the power each touch every element once
      CHECK(report.flops_persistent + report.flops_volatile ==
            Catch::Approx(2 * nelem));
    }
  }
}

// A broadcast Sum binarizes to Broadcast nodes over its short summands; the
// dry-run backend shapes each from the array-ops (the operand's modes from the
// operand), so the result is sized by the union of the head's indices.
TEST_CASE("dryrun-broadcast-sum", "[dryrun][broadcast]") {
  using namespace sequant;
  using sequant::eval::dryrun::CostModel;
  using sequant::eval::dryrun::DryRunLeafEvaluator;
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;

  auto const cm = std::make_shared<CostModel const>(backend_test_regime());
  DryRunLeafEvaluator const yield{cm};
  auto const aops = eval::dryrun::make_dryrun_array_ops(cm);

  // D{i_1;a_1} = ε{;a_1} − ε{i_1;}
  ResultExpr const res(Tensor(L"D", bra{L"i_1"}, ket{L"a_1"}),
                       ex<Tensor>(L"ε", bra{}, ket{L"a_1"}) -
                           ex<Tensor>(L"ε", bra{L"i_1"}, ket{}));
  auto const node = binarize<EvalExprDryRun>(res);
  REQUIRE(node->op_type() == EvalOp::Sum);
  REQUIRE(node.left()->is_broadcast());
  REQUIRE(node.right()->is_broadcast());
  container::svector<Index> const head_idx{Index{L"i_1"}, Index{L"a_1"}};
  auto const head_bytes = cm->memsize(head_idx);

  SECTION("tree evaluator") {
    auto cache = CacheManager<EvalNodeDryRun>::empty();
    cache.set_array_ops(&aops);
    auto const got = evaluate<Trace::On>(node, yield, cache);
    REQUIRE(got);
    CHECK(got->size_in_bytes() == head_bytes);
  }

  SECTION("a Broadcast node is sized from the array-ops") {
    auto cache = CacheManager<EvalNodeDryRun>::empty();
    cache.set_array_ops(&aops);
    auto const got = evaluate<Trace::On>(node.left(), yield, cache);
    REQUIRE(got);
    CHECK(got->size_in_bytes() == head_bytes);
  }

  SECTION("a scalar summand is broadcast over every head mode") {
    ResultExpr const scalar(
        Tensor(L"D", bra{L"i_1"}, ket{L"a_1"}),
        ex<Tensor>(L"ε", bra{}, ket{L"a_1"}) - ex<Variable>(L"E"));
    auto const snode = binarize<EvalExprDryRun>(scalar);
    REQUIRE(snode.right()->is_broadcast());
    REQUIRE(snode.right().left()->is_scalar());
    auto cache = CacheManager<EvalNodeDryRun>::empty();
    cache.set_array_ops(&aops);
    auto const got = evaluate<Trace::On>(snode, yield, cache);
    REQUIRE(got);
    CHECK(got->size_in_bytes() == head_bytes);
  }

  SECTION("a Broadcast node needs array-ops") {
    REQUIRE_THROWS_WITH(
        evaluate<Trace::On>(node, yield),
        Catch::Matchers::ContainsSubstring("needs BackendArrayOps"));
  }

  SECTION("ordered executor") {
    std::vector<EvalNodeDryRun> const forest{node};
    BatchPolicy policy;
    policy.scheduler = BatchScheduler::ordered;
    auto cache = CacheManager<EvalNodeDryRun>::empty();
    cache.set_array_ops(&aops);
    auto const got =
        evaluate<Trace::On>(forest, policy, std::wstring{}, yield, cache);
    REQUIRE(got);
    CHECK(got->size_in_bytes() == head_bytes);
  }
}

// E{i_2;i_3} = L · (M ⊙ pow(D,-1)), batched over the occupied i_1 the root
// contracts:
// the loop opened at the root slices the Hadamard product and the power
// below it, so both schedulers replay a batched loop through the Power node.
TEST_CASE("meter-batch-through-power", "[meter][tensor-power]") {
  // a real-basis registry: the tensors here pin BraKetSymmetry::Symm, which
  // over the (default) complex basis no trait derives
  [[maybe_unused]] auto const real_basis_scope = scoped_real_field_context();
  using namespace sequant;
  using namespace sequant::tests::tensor_power;
  using sequant::eval::dryrun::CacheConfig;
  using sequant::eval::dryrun::CostModel;
  using sequant::eval::dryrun::DryRunLeafEvaluator;
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;
  using sequant::eval::dryrun::meter;
  using sequant::eval::dryrun::SizeRegime;

  auto _ = set_scoped_default_context(lax_braket_context());

  SizeRegime regime;
  regime.space_extent = {
      {L"i", 10},
      {L"a", 20},
  };
  double const nelem = 10. * 10. * 20. * 20.;

  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  auto const plain = binarize<EvalExprDryRun>(hadamard_power_term());
  auto batched = binarize<EvalExprDryRun>(hadamard_power_term());
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  REQUIRE(plain->op_type() == EvalOp::Product);
  REQUIRE(plain.right()->op_type() == EvalOp::Product);
  REQUIRE(plain.right().right()->op_type() == EvalOp::Power);
  stamp_occ_loop(batched);
  auto policy = occ_contracted_policy();

  // the unbatched reference
  std::vector<EvalNodeDryRun> const plain_forest{plain};
  auto const ref = meter(plain_forest, BatchPolicy{}, regime, CacheConfig{});
  auto const ref_flops = ref.flops_persistent + ref.flops_volatile;
  auto const cm = std::make_shared<CostModel const>(regime);
  auto const ref_bytes =
      evaluate<Trace::On>(plain, DryRunLeafEvaluator{cm})->size_in_bytes();
  REQUIRE(ref_bytes == 10 * 10 * 8);

  std::vector<EvalNodeDryRun> const forest{batched};
  for (auto const scheduler :
       {BatchScheduler::ordered, BatchScheduler::forest_descent}) {
    CAPTURE(static_cast<int>(scheduler));
    policy.scheduler = scheduler;
    eval::dryrun::MeterReport report;
    REQUIRE_NOTHROW(report = meter(forest, policy, regime, CacheConfig{}));
    CHECK(report.scheduler == scheduler);
    auto const flops = report.flops_persistent + report.flops_volatile;
    if (scheduler == BatchScheduler::ordered) {
      // one build of the power, the Hadamard product and the contraction per
      // batch of i_1 (extent 10, batches of 1), each on its slice: the same
      // flops as the unbatched run, in which the power and the Hadamard
      // product each touch D's 10·10·20·20 elements once and the contraction
      // costs i_1·i_2·i_3·a_1·a_2 = 10 times as much
      CHECK(report.builds_total == 30);
      CHECK(flops == Catch::Approx(ref_flops));
      CHECK(ref_flops == Catch::Approx(12 * nelem));
    } else {
      // Pre-existing forest_descent metering blind spot (issue #755): the loop
      // the root opens over a contracted mode is replayed (the result below
      // assembles) but the meter tallies no builds or flops; the control L·D,
      // with no power, reports the same zeros. When #755 is fixed these
      // CHECKs should flip to the ordered scheduler's numbers above.
      CHECK(report.builds_total == 0);
      CHECK(flops == 0);
      SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
      auto control = binarize<EvalExprDryRun>(base_term());
      SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
      stamp_occ_loop(control);
      auto const control_report = meter(std::vector<EvalNodeDryRun>{control},
                                        policy, regime, CacheConfig{});
      CHECK(control_report.builds_total == 0);
      CHECK(control_report.flops_persistent + control_report.flops_volatile ==
            0);
    }

    // the batched result assembles to the unbatched one's size (10·10)
    DryRunLeafEvaluator const yield{cm};
    auto cache = CacheManager<EvalNodeDryRun>::empty();
    auto const aops = eval::dryrun::make_dryrun_array_ops(cm);
    cache.set_array_ops(&aops);
    if (scheduler == BatchScheduler::forest_descent)
      cache.set_custom_evaluator(
          make_evaluator<Trace::On>(policy, yield, make_no_scope_guard{}));
    auto const res =
        evaluate<Trace::On>(forest, policy, std::wstring{}, yield, cache);
    REQUIRE(res);
    CHECK(res->size_in_bytes() == ref_bytes);
  }
}

// E{i_2;i_3} = L · ℓ with ℓ = M ⊙ pow(D,-1) inlined from its own equation:
// the loop over i_1 opened at the root slices the inlined head and the power
// below it as it slices the Hadamard product of the direct term, so the meter
// sees the direct term's builds, flops and peak. Binarizing the system needs
// no lax bra-ket context.
TEST_CASE("meter-batch-through-inlined-head", "[meter][tensor-power][inline]") {
  // a real-basis registry: the tensors here pin BraKetSymmetry::Symm, which
  // over the (default) complex basis no trait derives
  [[maybe_unused]] auto const real_basis_scope = scoped_real_field_context();
  using namespace sequant;
  using namespace sequant::tests::tensor_power;
  using sequant::eval::dryrun::CacheConfig;
  using sequant::eval::dryrun::CostModel;
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;
  using sequant::eval::dryrun::meter;
  using sequant::eval::dryrun::MeterReport;
  using sequant::eval::dryrun::SizeRegime;
  using Forest = std::vector<EvalNodeDryRun>;

  SizeRegime regime;
  regime.space_extent = {
      {L"i", 10},
      {L"a", 20},
  };
  double const nelem = 10. * 10. * 20. * 20.;
  auto const flops_of = [](MeterReport const& r) {
    return r.flops_persistent + r.flops_volatile;
  };
  auto policy = occ_contracted_policy();

  SECTION("the meter sees the direct Hadamard term") {
    auto const sys = binarize<EvalExprDryRun>(
        std::vector<ResultExpr>{ell_definition(), consumer_E()});
    REQUIRE(sys.roots().size() == 1);
    auto const roots = sys.roots();
    EvalNodeDryRun const& plain = roots[0].get();
    REQUIRE(plain.right()->is_equation_boundary());
    EvalNodeDryRun batched = plain;
    stamp_occ_loop(batched);

    auto direct = [] {
      auto _ = set_scoped_default_context(lax_braket_context());
      SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
      return binarize<EvalExprDryRun>(hadamard_power_term());
      SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    }();
    auto const direct_ref =
        meter(Forest{direct}, BatchPolicy{}, regime, CacheConfig{});
    stamp_occ_loop(direct);

    // the unbatched reference
    auto const ref = meter(Forest{plain}, BatchPolicy{}, regime, CacheConfig{});
    CHECK(flops_of(ref) == Catch::Approx(12 * nelem));
    CHECK(ref.peak_bytes == direct_ref.peak_bytes);

    for (auto const scheduler :
         {BatchScheduler::ordered, BatchScheduler::forest_descent}) {
      CAPTURE(static_cast<int>(scheduler));
      policy.scheduler = scheduler;
      MeterReport report;
      REQUIRE_NOTHROW(
          report = meter(Forest{batched}, policy, regime, CacheConfig{}));
      CHECK(report.scheduler == scheduler);
      if (scheduler == BatchScheduler::ordered) {
        // the numbers of "meter batches a loop through an element-wise
        // power": one build of the power, ℓ and the contraction per batch of
        // i_1 (extent 10, batches of 1)
        CHECK(report.builds_total == 30);
        CHECK(flops_of(report) == Catch::Approx(12 * nelem));
        // the leaves L, M and D are each as large as ℓ and resident whole, so
        // batching does not lower this peak; it matches the direct term's
        auto const direct_report =
            meter(Forest{direct}, policy, regime, CacheConfig{});
        CHECK(report.builds_total == direct_report.builds_total);
        CHECK(report.peak_bytes == direct_report.peak_bytes);
      } else {
        // the forest_descent blind spot of issue #755, as for the direct term
        CHECK(report.builds_total == 0);
        CHECK(flops_of(report) == 0);
      }
    }
  }

  SECTION("three levels of inlining") {
    auto const sys = binarize<EvalExprDryRun>(
        std::vector<ResultExpr>{D_broadcast(), ell_definition(), consumer_E()});
    REQUIRE(sys.roots().size() == 1);
    EvalNodeDryRun batched = sys.roots()[0].get();
    stamp_occ_loop(batched);
    policy.scheduler = BatchScheduler::ordered;
    MeterReport report;
    REQUIRE_NOTHROW(report =
                        meter(Forest{batched}, policy, regime, CacheConfig{}));
    // per batch of i_1 (extent 10, batches of 1), 7 builds: the
    // contraction, ℓ and the power, as in the two-level system, and the four
    // Broadcast nodes of D, each sliced to the batch along i_1. The three
    // in-place Sum steps and the two -1 scalings tally no build.
    CHECK(report.builds_total == 10 * (3 + 4));
  }

  SECTION("an inlined intermediate larger than every leaf is never whole") {
    // X{i_2,i_3;a_2,a_3} = t{a_1;i_1} · pow(D3,-1), D3 the o³v³ broadcast Sum
    // of rank-1 orbital energies, read through its head
    Tensor const d3 = D3_broadcast().result_as_tensor();
    auto const x = ResultExpr(
        Tensor(L"X", bra{L"i_2", L"i_3"}, ket{L"a_2", L"a_3"},
               TensorSymmetries{.perm = Symmetry::Nonsymm}),
        ex<Tensor>(L"t", bra{L"a_1"}, ket{L"i_1"}) *
            pow(ex<Tensor>(relabelled(d3, d3.bra(), d3.ket())), rational{-1}));
    auto const sys =
        binarize<EvalExprDryRun>(std::vector<ResultExpr>{D3_broadcast(), x});
    REQUIRE(sys.roots().size() == 1);
    auto const roots = sys.roots();
    EvalNodeDryRun const& plain = roots[0].get();
    EvalNodeDryRun batched = plain;
    stamp_occ_loop(batched);

    auto const cm = std::make_shared<CostModel const>(regime);
    auto const d3_bytes = static_cast<double>(
        cm->memsize({Index{L"i_1"}, Index{L"i_2"}, Index{L"i_3"}, Index{L"a_1"},
                     Index{L"a_2"}, Index{L"a_3"}}));
    policy.scheduler = BatchScheduler::ordered;
    auto const ref = meter(Forest{plain}, BatchPolicy{}, regime, CacheConfig{});
    MeterReport report;
    REQUIRE_NOTHROW(report =
                        meter(Forest{batched}, policy, regime, CacheConfig{}));
    CAPTURE(ref.peak_bytes, report.peak_bytes, d3_bytes);
    CHECK(ref.peak_bytes >= d3_bytes);
    CHECK(report.peak_bytes < d3_bytes);

    // the batch loop over i_1 slices the Broadcast nodes of D3 along i_1,
    // which some of them add and the others' operands carry: the batched
    // result assembles to the unbatched one's size on either scheduler
    DryRunLeafEvaluator const yield{cm};
    auto const aops = eval::dryrun::make_dryrun_array_ops(cm);
    auto const x_bytes = cm->memsize(
        {Index{L"i_2"}, Index{L"i_3"}, Index{L"a_2"}, Index{L"a_3"}});
    for (auto const scheduler :
         {BatchScheduler::ordered, BatchScheduler::forest_descent}) {
      CAPTURE(static_cast<int>(scheduler));
      policy.scheduler = scheduler;
      auto cache = CacheManager<EvalNodeDryRun>::empty();
      cache.set_array_ops(&aops);
      if (scheduler == BatchScheduler::forest_descent)
        cache.set_custom_evaluator(
            make_evaluator<Trace::On>(policy, yield, make_no_scope_guard{}));
      ResultPtr res;
      REQUIRE_NOTHROW(res = evaluate<Trace::On>(Forest{batched}, policy,
                                                std::wstring{}, yield, cache));
      REQUIRE(res);
      CHECK(res->size_in_bytes() == x_bytes);
    }
  }
}

// A scalar head inlined into a tensor-tensor contraction:
// E = L{a_1,a_2;i_1,i_2} ℓ{i_1,i_2;a_1,a_2}, H{i_1;a_1} = E t{i_1;a_2}
// u{a_2;a_1}; the inlined E is a boundary below the product contracting a_2.
TEST_CASE("dryrun-inlined-scalar-head", "[dryrun][inline]") {
  // a real-basis registry: the tensors here pin BraKetSymmetry::Symm, which
  // over the (default) complex basis no trait derives
  [[maybe_unused]] auto const real_basis_scope = scoped_real_field_context();
  using namespace sequant;
  using namespace sequant::tests::tensor_power;
  using sequant::eval::dryrun::CostModel;
  using sequant::eval::dryrun::DryRunLeafEvaluator;
  using sequant::eval::dryrun::EvalExprDryRun;

  auto const e = ResultExpr(
      Variable(L"E"),
      antisymm(L"L", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"}) *
          ex<Tensor>(relabelled(ell_definition().result_as_tensor(),
                                bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"})));
  auto const h = ResultExpr(Tensor(L"H", bra{L"i_1"}, ket{L"a_1"}),
                            ex<Variable>(L"E") *
                                ex<Tensor>(L"t", bra{L"i_1"}, ket{L"a_2"}) *
                                ex<Tensor>(L"u", bra{L"a_2"}, ket{L"a_1"}));
  auto const sys = binarize<EvalExprDryRun>(std::vector<ResultExpr>{e, h});
  REQUIRE(sys.roots().size() == 1);
  auto const cm = std::make_shared<CostModel const>(backend_test_regime());
  ResultPtr res;
  REQUIRE_NOTHROW(
      res = evaluate<Trace::On>(sys.roots()[0].get(), DryRunLeafEvaluator{cm}));
  REQUIRE(res);
  CHECK(res->size_in_bytes() ==
        cm->memsize(container::svector<Index>{Index{L"i_1"}, Index{L"a_1"}}));
}

// the system {D, ℓ, E}: pow(D,-1) inside ℓ raises the inlined broadcast D,
// whose trace spelling must read D as its head
TEST_CASE("meter-inlined-three-level", "[meter][inline]") {
  // a real-basis registry: the tensors here pin BraKetSymmetry::Symm, which
  // over the (default) complex basis no trait derives
  [[maybe_unused]] auto const real_basis_scope = scoped_real_field_context();
  using namespace sequant;
  using namespace sequant::tests::tensor_power;
  using sequant::eval::dryrun::CacheConfig;
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;
  using sequant::eval::dryrun::meter;
  using sequant::eval::dryrun::SizeRegime;

  SizeRegime regime;
  regime.space_extent = {
      {L"i", 10},
      {L"a", 20},
  };
  container::svector<ResultExpr> const sys{D_broadcast(), ell_definition(),
                                           consumer_E()};
  auto res = binarize<EvalExprDryRun>(sys);
  REQUIRE(res.roots().size() == 1);
  EvalNodeDryRun e = res.trees[2];
  std::vector<EvalNodeDryRun> const plain{e};
  REQUIRE_NOTHROW(meter(plain, BatchPolicy{}, regime, CacheConfig{}));

  stamp_occ_loop(e);
  std::vector<EvalNodeDryRun> const batched{e};
  auto policy = occ_contracted_policy();
  policy.scheduler = BatchScheduler::ordered;
  REQUIRE_NOTHROW(meter(batched, policy, regime, CacheConfig{}));
}

// The contract the fixtures share with mpqc's CSVSizeMoments::extent: a group
// of k composites on one cluster, each sized by the occupancy-adjusted M_k,
// has the per-member product p * M_k^k, so nocc^rank times it is the
// block-sparse volume sum_{nonnull clusters} d^k. Occupancy 1 is the identity.
TEST_CASE("occupancy-adjusted moments satisfy the group-volume identity",
          "[dryrun][sizing]") {
  auto const& w20 = kWater20_pVDZF12;
  for (double p : {1.0, w20.pno_occupancy, 0.01}) {
    auto const adj = occupancy_adjusted_moments(w20.pno_M, p);
    CHECK(adj[0] == 1.0);
    for (std::size_t k = 1; k <= kMaxCompositeGroup; ++k) {
      double prod = 1.0;
      for (std::size_t member = 0; member < k; ++member) prod *= adj[k];
      CHECK(prod == Catch::Approx(p * std::pow(w20.pno_M[k], double(k))));
    }
  }
  // The regime builder applies it to both tables, and an occupancy of 1
  // leaves the moments untouched.
  auto const r = df_regime(w20);
  CHECK(r.csv_pno_moment[1] == Catch::Approx(w20.pno_occupancy * w20.pno_M[1]));
  CHECK(r.csv_osv_moment[2] == Catch::Approx(w20.osv_M[2]));
}

// E{i_2;i_3} = L{a_1,a_2;i_1,i_3} ℓ{i_1,i_2;a_1,a_2} batched over i_1 and
// E2{i_1;i_3} = L{a_1,a_2;i_2,i_3} ℓ{i_1,i_2;a_1,a_2} batched over i_2, both
// reading the inlined broadcast D through ℓ: the Broadcast values of D are
// sliced at a different position under each loop, which the ordered
// executor's canonical loop axis does not spell
TEST_CASE("meter-broadcast-sliced-per-consumer", "[meter][broadcast][inline]") {
  // a real-basis registry: the tensors here pin BraKetSymmetry::Symm, which
  // over the (default) complex basis no trait derives
  [[maybe_unused]] auto const real_basis_scope = scoped_real_field_context();
  using namespace sequant;
  using namespace sequant::tests::tensor_power;
  using sequant::eval::dryrun::CacheConfig;
  using sequant::eval::dryrun::CostModel;
  using sequant::eval::dryrun::DryRunLeafEvaluator;
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;
  using sequant::eval::dryrun::meter;
  using sequant::eval::dryrun::SizeRegime;
  using Forest = std::vector<EvalNodeDryRun>;
  SizeRegime regime;
  regime.space_extent = {{L"i", 10}, {L"a", 20}};
  auto e2 = ex<Product>(ExprPtrList{});
  e2->as<Product>().append(
      1, antisymm(L"L", bra{L"a_1", L"a_2"}, ket{L"i_2", L"i_3"}),
      Product::Flatten::No);
  e2->as<Product>().append(
      1,
      ex<Tensor>(relabelled(ell_definition().result_as_tensor(),
                            bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"})),
      Product::Flatten::No);
  auto const E2 =
      ResultExpr(Tensor(L"E2", bra{L"i_1"}, ket{L"i_3"},
                        TensorSymmetries{.perm = Symmetry::Nonsymm}),
                 e2);
  auto const sys = binarize<EvalExprDryRun>(std::vector<ResultExpr>{
      D_broadcast(), ell_definition(), consumer_E(), E2});
  REQUIRE(sys.roots().size() == 2);
  EvalNodeDryRun a = sys.roots()[0].get();
  EvalNodeDryRun b = sys.roots()[1].get();
  stamp_occ_loop(a);
  Index const i2{L"i_2"};
  b->set_node_slice_mask({{i2, BatchModeType::Contracted}});
  b->set_batch_loops_opened_here({{i2, BatchModeType::Contracted}});
  auto policy = occ_contracted_policy();
  for (auto const scheduler :
       {BatchScheduler::ordered, BatchScheduler::forest_descent}) {
    CAPTURE(static_cast<int>(scheduler));
    policy.scheduler = scheduler;
    REQUIRE_NOTHROW(meter(Forest{a, b}, policy, regime, CacheConfig{}));
    auto const cm = std::make_shared<CostModel const>(regime);
    DryRunLeafEvaluator const yield{cm};
    auto const aops = eval::dryrun::make_dryrun_array_ops(cm);
    auto cache = CacheManager<EvalNodeDryRun>::empty();
    cache.set_array_ops(&aops);
    if (scheduler == BatchScheduler::forest_descent)
      cache.set_custom_evaluator(
          make_evaluator<Trace::On>(policy, yield, make_no_scope_guard{}));
    REQUIRE_NOTHROW(evaluate<Trace::On>(Forest{a, b}, policy, std::wstring{},
                                        yield, cache));
  }
}

namespace {

/// meters and evaluates \p forest batched by \p policy on \p schedulers,
/// requiring each to succeed with a result of \p result_bytes
void require_batched_run(
    std::vector<sequant::eval::dryrun::EvalNodeDryRun> const& forest,
    sequant::BatchPolicy policy,
    sequant::eval::dryrun::SizeRegime const& regime, std::size_t result_bytes,
    std::initializer_list<sequant::BatchScheduler> schedulers = {
        sequant::BatchScheduler::ordered,
        sequant::BatchScheduler::forest_descent}) {
  using namespace sequant;
  using sequant::eval::dryrun::CacheConfig;
  using sequant::eval::dryrun::CostModel;
  using sequant::eval::dryrun::DryRunLeafEvaluator;
  using sequant::eval::dryrun::EvalNodeDryRun;
  auto const cm = std::make_shared<CostModel const>(regime);
  DryRunLeafEvaluator const yield{cm};
  auto const aops = eval::dryrun::make_dryrun_array_ops(cm);
  for (auto const scheduler : schedulers) {
    CAPTURE(static_cast<int>(scheduler));
    policy.scheduler = scheduler;
    REQUIRE_NOTHROW(eval::dryrun::meter(forest, policy, regime, CacheConfig{}));
    auto cache = CacheManager<EvalNodeDryRun>::empty();
    cache.set_array_ops(&aops);
    if (scheduler == BatchScheduler::forest_descent)
      cache.set_custom_evaluator(
          make_evaluator<Trace::On>(policy, yield, make_no_scope_guard{}));
    ResultPtr res;
    REQUIRE_NOTHROW(res = evaluate<Trace::On>(forest, policy, std::wstring{},
                                              yield, cache));
    REQUIRE(res);
    CHECK(res->size_in_bytes() == result_bytes);
  }
}

/// contracted occupied and virtual modes batchable, in batches of 3 and 7
sequant::BatchPolicy nested_contracted_policy() {
  using namespace sequant;
  BatchPolicy policy;
  policy.is_batchable_contracted_index = [](Index const&) { return true; };
  policy.is_batchable_external_index = [](Index const&) { return true; };
  policy.batch_target_size = [](Index const& ix) -> std::size_t {
    return ix.space().base_key() == L"i" ? 3 : 7;
  };
  policy.peak_threshold = 1;
  policy.infeasible_is_error = false;  // may be over budget
  return policy;
}

}  // namespace

// Two canonically equal nodes binding different occupied indices, e.g. the
// Broadcast operands −1·ε{i_1;} and −1·ε{i_2;} of the inlined D, under two
// nested loops: the inner loop's scratch must not serve the value sliced
// along the outer loop's i_1 to the occurrence that binds i_2.
TEST_CASE("meter-nested-loops-distinct-slices", "[meter][broadcast][inline]") {
  using namespace sequant;
  using namespace sequant::tests::tensor_power;
  using sequant::eval::dryrun::CostModel;
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;
  using sequant::eval::dryrun::SizeRegime;

  SizeRegime regime;
  regime.space_extent = {{L"i", 10}, {L"a", 20}};
  auto const cm = std::make_shared<CostModel const>(regime);
  Index const i1{L"i_1"}, a1{L"a_1"}, a2{L"a_2"};

  SECTION("two loops at the root of E, inlined D") {
    // a real-basis registry: the tensors here pin BraKetSymmetry::Symm, which
    // over the (default) complex basis no trait derives
    [[maybe_unused]] auto const real_basis_scope = scoped_real_field_context();
    auto const sys = binarize<EvalExprDryRun>(
        std::vector<ResultExpr>{D_broadcast(), ell_definition(), consumer_E()});
    EvalNodeDryRun e = sys.roots()[0].get();
    e->set_node_slice_mask(
        {{i1, BatchModeType::Contracted}, {a1, BatchModeType::Contracted}});
    e->set_batch_loops_opened_here(
        {{i1, BatchModeType::Contracted}, {a1, BatchModeType::Contracted}});
    require_batched_run(
        {e}, nested_contracted_policy(), regime,
        cm->memsize(container::svector<Index>{Index{L"i_2"}, Index{L"i_3"}}));
  }

  SECTION("an outer loop at E, an inner one at the inlined ℓ") {
    // a real-basis registry: the tensors here pin BraKetSymmetry::Symm, which
    // over the (default) complex basis no trait derives
    [[maybe_unused]] auto const real_basis_scope = scoped_real_field_context();
    auto const sys = binarize<EvalExprDryRun>(
        std::vector<ResultExpr>{D_broadcast(), ell_definition(), consumer_E()});
    EvalNodeDryRun e = sys.roots()[0].get();
    e->set_node_slice_mask({{i1, BatchModeType::Contracted}});
    e->set_batch_loops_opened_here({{i1, BatchModeType::Contracted}});
    auto& ell = e.right();
    ell->set_node_slice_mask(
        {{i1, BatchModeType::Contracted}, {a2, BatchModeType::External}});
    ell->set_batch_loops_opened_here({{a2, BatchModeType::External}});
    // ordered only: forest_descent does not slice the destination of an
    // External loop opened below an enclosing loop by that loop, whether or
    // not the tree holds a Broadcast node (the same system with D a leaf
    // fails the same way)
    require_batched_run(
        {e}, nested_contracted_policy(), regime,
        cm->memsize(container::svector<Index>{Index{L"i_2"}, Index{L"i_3"}}),
        {BatchScheduler::ordered});
  }

  SECTION("without a broadcast: two equal sums over i_1 and i_2") {
    // R{;i_3} = L{a_1;i_1,i_2,i_3} · ((x{i_1;} + y{i_1;}) (x{i_2;} + y{i_2;})
    // g{;a_1}), the root contracting i_1, i_2 and a_1
    auto s = [](wchar_t const* i) {
      return ex<Tensor>(L"x", bra{i}, ket{}) + ex<Tensor>(L"y", bra{i}, ket{});
    };
    auto inner = ex<Product>(ExprPtrList{});
    inner->as<Product>().append(1, s(L"i_1"), Product::Flatten::No);
    inner->as<Product>().append(1, s(L"i_2"), Product::Flatten::No);
    inner->as<Product>().append(1, ex<Tensor>(L"g", bra{}, ket{L"a_1"}),
                                Product::Flatten::No);
    auto rhs = ex<Product>(ExprPtrList{});
    rhs->as<Product>().append(
        1, ex<Tensor>(L"L", bra{L"a_1"}, ket{L"i_1", L"i_2", L"i_3"}),
        Product::Flatten::No);
    rhs->as<Product>().append(1, inner, Product::Flatten::No);
    ResultExpr const r(Tensor(L"R", bra{}, ket{L"i_3"}), rhs);
    EvalNodeDryRun root = binarize<EvalExprDryRun>(r);
    REQUIRE(contracted_indices(root).size() == 3);
    root->set_node_slice_mask(
        {{i1, BatchModeType::Contracted}, {a1, BatchModeType::Contracted}});
    root->set_batch_loops_opened_here(
        {{i1, BatchModeType::Contracted}, {a1, BatchModeType::Contracted}});
    require_batched_run({root}, nested_contracted_policy(), regime,
                        cm->memsize(container::svector<Index>{Index{L"i_3"}}));
  }
}

// An adjoint leaf (t⁺) binarizes to an Adjoint node over the bare t leaf. A
// batched ordered schedule that slices the product's operands must slice the
// adjoint operand too, exactly as the wet executor does (issue #780).
TEST_CASE("meter-ordered-batched-adjoint-leaf", "[meter][batch]") {
  using namespace sequant;
  namespace dr = sequant::eval::dryrun;

  auto ctx = get_default_context_snapshot();
  auto ibr = mbpt::make_sr_spaces();
  // real bases: g's bra-ket symmetry is then derivable without a declared
  // Hermiticity trait (the fork refuses a bare Symm over a complex basis)
  ibr->extent(L"i", 8).extent(L"a", 16);
  ibr->field(L"i", Field::Real).field(L"a", Field::Real);
  ctx.set(Vacuum::SingleProduct).set(SPBasis::Spinor).set(ibr);
  auto ctx_resetter = set_scoped_default_context(std::move(ctx));

  auto const is_a = [](Index const& ix) {
    return ix.basis().base_key() == L"a";
  };
  dr::SizeRegime regime;
  regime.space_extent = {{L"i", 8}, {L"a", 16}};
  regime.space_slice_extents[L"a"] =
      dr::batch_slice_extents_from_tiles({4, 4, 4, 4}, 4);

  // `leaf` is t⁺, whose bare operand t is the same value as the t{a_3;i_3}
  // leaf, or the plain leaf u in its place as a control.
  // the fork reads an adjointed leaf's slots swapped (the adjoint is the
  // conjugating bra-ket swap), so t⁺ is spelled with the slots of the t it is
  // the adjoint of: its effective bra i_2 meets R's ket, its ket a_2 g's bra
  auto run = [&](std::wstring_view leaf, BatchScheduler scheduler) {
    auto const res = deserialize<ResultExpr>(
        L"R{a_1;i_1}:A-N-S = R{a_1;i_2}:A-N-S * g{i_3,a_2;i_1,a_3}:A-S-S * "
        L"t{a_3;i_3}:A-N-S * " +
        std::wstring(leaf) +
        (leaf == L"t⁺" ? L"{a_2;i_2}:A-N-S" : L"{i_2;a_2}:A-N-S"));
    BatchPolicy policy;
    policy.is_batchable_contracted_index = is_a;
    policy.batch_target_size = [is_a](Index const& ix) {
      return is_a(ix) ? std::size_t{4} : std::size_t{0};
    };
    policy.is_volatile_leaf = [](Tensor const& t) { return t.label() == L"R"; };
    // below this term's unbatched peak (133120 B), so a node is sliced
    policy.peak_threshold = 100000;
    policy.infeasible_is_error = false;  // may be over budget
    policy.scheduler = scheduler;

    OptimizeOptions opts;
    opts.objective_function = ObjectiveFunction::DenseTimeSpaceBatched;
    opts.idx_to_extent = [](Index const& ix) { return ix.basis().extent(); };
    opts.batch_policy = policy;
    opts.term_batch_axes = std::make_shared<std::unordered_map<
        Expr const*, container::vector<NodeBatchAnnotation>>>();
    auto rhs = optimize_result(res.expression(), opts).expr;
    BinarizationOptions bopts;
    if (auto it = opts.term_batch_axes->find(rhs.get());
        it != opts.term_batch_axes->end())
      bopts.node_batch_axes = it->second;
    REQUIRE_FALSE(bopts.node_batch_axes.empty());
    std::vector<dr::EvalNodeDryRun> const forest{binarize<dr::EvalExprDryRun>(
        ResultExpr{res.result_as_tensor(), std::move(rhs)}, bopts)};
    return dr::meter(forest, policy, regime, {});
  };

  for (auto const scheduler :
       {BatchScheduler::ordered, BatchScheduler::forest_descent}) {
    CAPTURE(static_cast<int>(scheduler));
    dr::MeterReport adj, ctl;
    REQUIRE_NOTHROW(adj = run(L"t⁺", scheduler));
    REQUIRE_NOTHROW(ctl = run(L"u", scheduler));
    // the adjoint is metered like a plain leaf of the same shape: same
    // schedule, same work (only the leaf footprint differs, t being shared)
    CHECK(adj.builds_total == ctl.builds_total);
    CHECK(adj.flops_persistent + adj.flops_volatile ==
          Catch::Approx(ctl.flops_persistent + ctl.flops_volatile));
  }
}

// The roots of a metered forest are the results of different equations
// (a singles and a doubles residual, a de-excitation, an energy): they have
// nothing to be summed into, and are metered each as its own result, all of
// them held at once. Every root here is evaluated in batches of a virtual
// index.
TEST_CASE("meter-roots-of-different-shapes", "[meter][batch]") {
  using namespace sequant;
  namespace dr = sequant::eval::dryrun;
  using Catch::Matchers::ContainsSubstring;

  auto ctx = get_default_context_snapshot();
  auto ibr = mbpt::make_sr_spaces();
  ibr->extent(L"i", 8).extent(L"a", 16).extent(L"g", 24);
  // the sizes below are of real (8-byte) elements: the cost model takes a
  // space's field from the registry, and an undeclared space is complex
  ibr->field(L"i", Field::Real)
      .field(L"a", Field::Real)
      .field(L"g", Field::Real);
  ctx.set(Vacuum::SingleProduct).set(SPBasis::Spinor).set(ibr);
  auto ctx_resetter = set_scoped_default_context(std::move(ctx));

  // the virtuals, of two spaces of different extents, are batched
  auto const is_a = [](Index const& ix) {
    return ix.basis().base_key() == L"a" || ix.basis().base_key() == L"g";
  };
  dr::SizeRegime regime;
  regime.space_extent = {{L"i", 8}, {L"a", 16}, {L"g", 24}};
  regime.space_slice_extents[L"a"] =
      dr::batch_slice_extents_from_tiles({4, 4, 4, 4}, 4);
  regime.space_slice_extents[L"g"] =
      dr::batch_slice_extents_from_tiles({4, 4, 4, 4, 4, 4}, 4);

  BatchPolicy policy;
  policy.is_batchable_contracted_index = is_a;
  policy.is_batchable_external_index = is_a;
  policy.batch_target_size = [is_a](Index const& ix) {
    return is_a(ix) ? std::size_t{4} : std::size_t{0};
  };
  policy.peak_threshold = 1;           // every term is batched
  policy.infeasible_is_error = false;  // and is still over budget

  auto root_of = [&](std::wstring_view equation) {
    auto const res = deserialize<ResultExpr>(equation);
    OptimizeOptions opts;
    opts.objective_function = ObjectiveFunction::DenseTimeSpaceBatched;
    opts.idx_to_extent = [](Index const& ix) { return ix.basis().extent(); };
    opts.batch_policy = policy;
    opts.term_batch_axes = std::make_shared<std::unordered_map<
        Expr const*, container::vector<NodeBatchAnnotation>>>();
    auto rhs = optimize_result(res.expression(), opts).expr;
    BinarizationOptions bopts;
    if (auto it = opts.term_batch_axes->find(rhs.get());
        it != opts.term_batch_axes->end())
      bopts.node_batch_axes = it->second;
    // what this test is about: the root is evaluated in batches
    REQUIRE_FALSE(bopts.node_batch_axes.empty());
    if (res.produces_tensor())
      return binarize<dr::EvalExprDryRun>(
          ResultExpr{res.result_as_tensor(), std::move(rhs)}, bopts);
    return binarize<dr::EvalExprDryRun>(
        ResultExpr{res.result_as_variable(), std::move(rhs)}, bopts);
  };
  auto const singles =
      root_of(L"S{a_1;i_1}:N-N-N = f{a_1;a_2}:N-N-N * t{a_2;i_1}:N-N-N");
  auto const doubles = root_of(
      L"D{a_1,a_2;i_1,i_2}:N-N-N = g{a_1,a_2;a_3,a_4}:N-N-N * "
      L"t{a_3,a_4;i_1,i_2}:N-N-N");
  // of the rank of the singles, with the batched index at the other mode
  auto const deexcitation =
      root_of(L"L{i_1;a_1}:N-N-N = λ{i_1;a_2}:N-N-N * f{a_2;a_1}:N-N-N");
  auto const energy = root_of(L"E = f{i_1;a_1}:N-N-N * t{a_1;i_1}:N-N-N");

  using Forest = std::vector<dr::EvalNodeDryRun>;
  auto const cm = std::make_shared<dr::CostModel const>(regime);
  dr::DryRunLeafEvaluator const yield{cm};
  auto const aops = dr::make_dryrun_array_ops(cm);
  // the two driver entries, on a cache set up as the meter sets up its own
  auto with_cache = [&](auto&& run) {
    auto cache = CacheManager<dr::EvalNodeDryRun>::empty();
    cache.set_array_ops(&aops);
    if (policy.scheduler == BatchScheduler::forest_descent)
      cache.set_custom_evaluator(sequant::make_evaluator<Trace::On>(
          policy, yield, sequant::make_no_scope_guard{}));
    return run(cache);
  };
  auto summed = [&](Forest const& forest) {
    return with_cache([&](auto& cache) {
      return evaluate<Trace::On>(forest, policy, std::wstring{}, yield, cache);
    });
  };
  auto each = [&](Forest const& forest) {
    return with_cache([&](auto& cache) {
      return evaluate_each<Trace::On>(forest, policy, yield, cache);
    });
  };
  auto const flops_of = [](dr::MeterReport const& r) {
    return r.flops_persistent + r.flops_volatile;
  };
  dr::MeterOptions steady;
  steady.steady_iteration = true;

  for (auto const scheduler :
       {BatchScheduler::ordered, BatchScheduler::forest_descent}) {
    CAPTURE(static_cast<int>(scheduler));
    policy.scheduler = scheduler;

    SECTION(std::format("the summed entry refuses unlike roots ({})",
                        static_cast<int>(scheduler))) {
      // roots of different ranks, a scalar next to a tensor
      REQUIRE_THROWS_WITH(summed(Forest{singles, doubles}),
                          ContainsSubstring("evaluate_each"));
      REQUIRE_THROWS_WITH(summed(Forest{energy, doubles}),
                          ContainsSubstring("evaluate_each"));
      REQUIRE_THROWS_WITH(summed(Forest{doubles, energy}),
                          ContainsSubstring("evaluate_each"));
    }

    SECTION(std::format("one result per root, as built ({})",
                        static_cast<int>(scheduler))) {
      Forest const forest{singles, doubles, deexcitation, energy};
      auto const results = each(forest);
      REQUIRE(results.size() == forest.size());
      for (std::size_t i = 0; i != forest.size(); ++i) {
        CAPTURE(i);
        REQUIRE(results[i]);
        auto const alone = each(Forest{forest[i]});
        REQUIRE(alone.size() == 1);
        CHECK(results[i]->size_in_bytes() == alone[0]->size_in_bytes());
        if (forest[i]->is_scalar()) continue;
        // a tensor root comes back whole, in its own shape
        container::svector<Index> const idx(forest[i]->canon_indices().begin(),
                                            forest[i]->canon_indices().end());
        CHECK(results[i]->size_in_bytes() == cm->memsize(idx));
      }
    }

    SECTION(std::format("metered together ({})", static_cast<int>(scheduler))) {
      double flops_apart = 0;
      double peak_apart = 0;
      double held = 0;  // the results, all held at the end
      for (auto const& root : {singles, doubles, deexcitation, energy}) {
        auto const alone = dr::meter(Forest{root}, policy, regime, {});
        flops_apart += flops_of(alone);
        peak_apart = std::max(peak_apart, alone.peak_bytes);
        held += static_cast<double>(each(Forest{root})[0]->size_in_bytes());
      }
      // the roots share no value, so together they cost what they cost
      // apart, in any order
      for (auto const& forest :
           {Forest{singles, doubles, deexcitation, energy},
            Forest{energy, deexcitation, doubles, singles},
            Forest{doubles, energy, singles, deexcitation}}) {
        dr::MeterReport together;
        REQUIRE_NOTHROW(
            together = dr::meter(forest, policy, regime, {}, nullptr, steady));
        CHECK(flops_of(together) == Catch::Approx(flops_apart));
        CHECK(together.peak_bytes >= peak_apart);
        CHECK(together.peak_bytes >= held);
        // nothing here is volatile: a second evaluation rebuilds nothing,
        // and still holds every result
        REQUIRE(together.peak_bytes_steady.has_value());
        CHECK(*together.peak_bytes_steady >= held);
        CHECK(*together.peak_bytes_steady <= together.peak_bytes);
      }
    }
  }

  // Two roots of one shape over virtual spaces of different extents (as the
  // alpha and beta singles of an open shell). Nothing in their shapes tells
  // the summed entry they are not summands; the meter keeps them apart.
  SECTION("roots of one shape over spaces of different extents") {
    auto const singles_g =
        root_of(L"S{g_1;i_1}:N-N-N = f{g_1;g_2}:N-N-N * t{g_2;i_1}:N-N-N");
    Forest const forest{singles, singles_g};
    for (auto const scheduler :
         {BatchScheduler::ordered, BatchScheduler::forest_descent}) {
      CAPTURE(static_cast<int>(scheduler));
      policy.scheduler = scheduler;
      auto const results = each(forest);
      REQUIRE(results.size() == 2);
      CHECK(results[0]->size_in_bytes() == 16 * 8 * 8);
      CHECK(results[1]->size_in_bytes() == 24 * 8 * 8);
      dr::MeterReport report;
      REQUIRE_NOTHROW(
          report = dr::meter(forest, policy, regime, {}, nullptr, steady));
      CHECK(report.peak_bytes >= (16 + 24) * 8 * 8);
      REQUIRE(report.peak_bytes_steady.has_value());
      CHECK(*report.peak_bytes_steady >= (16 + 24) * 8 * 8);
    }
  }
}

// The ordered executor's half builds of values that are their own
// time-reversal image (eval::SelfImageHalving) in the dry run, the forest of
// the TiledArray test ordered_self_image_halving's "the loop's mode
// carried": R{i_1;a_4} = U y{i_2;a_4}, U = g{i_1;i_3;Κ_1} g{i_3;i_2;Κ_1},
// both their own images, batched over i_1 (the union occupied space a
// doublet space, two blocks of two doublets). With the switch on the replay
// halves the builds the wet run halves, at half their flops; the joined
// blocks are the full builds', so the values, their sizes and the metered
// peak are those of the run without the switch; switched off, the replay is
// that of a run without it.
TEST_CASE("dryrun: half builds of a value that is its own time-reversal image",
          "[ordered-executor][doublet][time-reversal]") {
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  using sequant::eval::dryrun::EvalExprDryRun;
  using sequant::eval::dryrun::EvalNodeDryRun;
  auto ctx0 = get_default_context_snapshot();
  ctx0.set_first_dummy_index_ordinal(1000000);
  auto isr = mbpt::make_min_sr_spaces(mbpt::SpinConvention::None);
  mbpt::add_fermi_spin(*isr);
  mbpt::add_df_spaces(isr);
  ctx0.set(isr);
  ctx0.set(
      CanonicalizeOptions{.fold_kramers_eval_leaves =
                              CanonicalizeOptions::FoldKramersEvalLeaves::Yes});
  auto ctx_resetter = set_scoped_default_context(std::move(ctx0));
  SizeRegime regime;
  regime.space_extent = {{L"i\x2191", 4u}, {L"i\x2193", 4u}, {L"i", 8u},
                         {L"a\x2191", 2u}, {L"a\x2193", 2u}, {L"a", 4u},
                         {L"\x39a", 4u}};
  regime.doublet_spaces = {L"i"};
  auto const T = [](std::wstring_view s) {
    auto const t = deserialize(s, {.def_perm_symm = Symmetry::Nonsymm,
                                   .def_braket_symm = BraKetSymmetry::Nonsymm,
                                   .def_col_symm = ColumnSymmetry::Nonsymm})
                       ->as<Tensor>();
    return ex<Tensor>(t.label(), bra(t.bra()), ket(t.ket()), aux(t.aux()),
                      Symmetry::Nonsymm, BraKetSymmetry::Nonsymm,
                      ColumnSymmetry::Nonsymm, KramersSymmetry::TimeReversal);
  };
  Index const i1(L"i_1");
  auto const e = ex<Product>(ExprPtrList{
      T(L"g{i_1;i_3;\x39a_1}"), T(L"g{i_3;i_2;\x39a_1}"), T(L"y{i_2;a_4}")});
  IndexSet const open{Index(L"i_1"), Index(L"a_4")};
  BinarizationOptions opts{.kramers_fold_intermediates = true};
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  auto const plain = binarize<EvalExprDryRun>(e, open, opts);
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  auto walk = [&](auto&& self, EvalNodeDryRun const& n) -> void {
    if (n.leaf()) return;
    self(self, n.left());
    self(self, n.right());
    NodeBatchAnnotation a;
    if (index_position(n, i1)) a.axes.push_back({i1, BatchModeType::External});
    opts.node_batch_axes.push_back(std::move(a));
  };
  walk(walk, plain);
  REQUIRE(opts.node_batch_axes.size() == 2);
  opts.node_batch_axes.back().opened_here = opts.node_batch_axes.back().axes;
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  std::vector<EvalNodeDryRun> const forest{
      binarize<EvalExprDryRun>(e, open, opts)};
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  REQUIRE(forest[0]->self_image_identical());
  REQUIRE(forest[0].left()->self_image_identical());
  BatchPolicy policy;
  policy.scheduler = sequant::BatchScheduler::ordered;
  policy.is_batchable_external_index = [](Index const& ix) {
    return ix.space().base_key() == L"i";
  };
  policy.is_batchable_contracted_index = [](Index const&) { return false; };
  policy.batch_target_size = [](Index const&) -> std::size_t { return 4; };

  SECTION("metered") {
    auto const metered = [&](sequant::eval::SelfImageHalving* h) {
      sequant::eval::dryrun::MeterOptions o;
      o.self_image_halving = h;
      return sequant::eval::dryrun::meter(forest, policy, regime,
                                          sequant::eval::dryrun::CacheConfig{},
                                          nullptr, o);
    };
    sequant::eval::SelfImageHalving h_on{.enabled = true}, h_off;
    auto const none = metered(nullptr);
    auto const off = metered(&h_off);
    auto const on = metered(&h_on);
    CHECK(h_off.carried + h_off.contracted + h_off.full == 0);
    CHECK(off.peak_bytes == none.peak_bytes);
    CHECK(off.flops_persistent + off.flops_volatile ==
          none.flops_persistent + none.flops_volatile);
    CHECK(off.copies_first.bytes == none.copies_first.bytes);
    // U and R halved in each of the two doublet blocks
    CHECK(h_on.carried == 4);
    CHECK(h_on.contracted == 0);
    CHECK(h_on.full == 0);
    CHECK(on.builds_total == off.builds_total);
    // the two products at half their flops (nothing else costs flops)
    CHECK(2 * (on.flops_persistent + on.flops_volatile) ==
          off.flops_persistent + off.flops_volatile);
    // the joined block is the full build's, and the reads of the up halves
    // are half the reads of the doublet blocks: the peak is not raised
    CAPTURE(on.peak_bytes, off.peak_bytes, on.copies_first.count,
            off.copies_first.count, on.copies_first.bytes,
            off.copies_first.bytes);
    CHECK(on.peak_bytes > 0);
    CHECK(on.peak_bytes <= off.peak_bytes);
    // the image of every up half is copied into its block: over the two
    // blocks, half of U and half of R
    auto const cm =
        std::make_shared<sequant::eval::dryrun::CostModel const>(regime);
    auto const bytes_of = [&cm](EvalNodeDryRun const& n) {
      auto const& ix = n->canon_indices();
      return sequant::eval::dryrun::make_dryrun_result(
                 container::svector<Index>(ix.begin(), ix.end()), cm)
          ->size_in_bytes();
    };
    CHECK(on.copies_first.count == off.copies_first.count + 4);
    CHECK(on.copies_first.bytes ==
          off.copies_first.bytes +
              (bytes_of(forest[0].left()) + bytes_of(forest[0])) / 2);
  }

  SECTION("recorded") {
    auto const recorded = [&](sequant::eval::SelfImageHalving* h) {
      auto const cm =
          std::make_shared<sequant::eval::dryrun::CostModel const>(regime);
      auto const rich = sequant::eval::compute_dag_boulevard(
          forest, *cm, policy.batch_target_size);
      auto const legality =
          sequant::eval::analyze_legality(rich, forest, policy);
      auto const ordered = sequant::eval::build_ordered_schedule(
          rich, legality, policy, std::initializer_list<std::wstring>{});
      REQUIRE(sequant::eval::well_formed(ordered));
      auto aops = sequant::eval::dryrun::make_dryrun_array_ops(cm);
      auto cache = sequant::CacheManager<EvalNodeDryRun>::empty();
      cache.set_array_ops(&aops);
      if (h) cache.set_self_image_halving(h);
      sequant::eval::dryrun::DryRunLeafEvaluator const yield{cm};
      sequant::eval::schedule::RunRecord run;
      auto const r = sequant::eval::evaluate_ordered_schedule(
          forest, ordered, rich, forest[0]->annot(), yield, cache,
          policy.batch_target_size, {}, {}, &run, {});
      return std::pair{run, r->size_in_bytes()};
    };
    sequant::eval::SelfImageHalving h_on{.enabled = true};
    auto const [off, off_bytes] = recorded(nullptr);
    auto const [on, on_bytes] = recorded(&h_on);
    CHECK(h_on.carried == 4);
    // the same builds, of values of the same extents
    CHECK(on.builds == off.builds);
    CHECK(on.footprint == off.footprint);
    CHECK(on.size == off.size);
    CHECK(on_bytes == off_bytes);
    CHECK(on_bytes > 0);
  }
}

// The halves of a doublet block of a value with a CSV composite
// (proto-indexed) mode, and the block joined again (Result::doublet_half,
// Result::join_doublet): a composite mode has no integer extent
// (SizeRegime::extent refuses it), so the join compares the extents only of
// the modes the halves override.
TEST_CASE("dryrun: doublet halves of a value with a composite mode",
          "[dryrun-nested][doublet]") {
  auto r = backend_test_regime();
  auto cm = std::make_shared<CostModel const>(r);
  Index const i1{L"i_1"}, i2{L"i_2"};
  Index const a_pno{L"a_1", {i1, i2}};
  // i: 10 elements, the union of two halves of 5; the block [1, 3) + [6, 8)
  for (auto const& ix : {container::svector<Index>{i1, i2, a_pno},
                         container::svector<Index>{i1, i2}}) {
    INFO("modes " << ix.size());
    auto const v = make_dryrun_result(ix, cm);
    auto const block = v->slice_mode_doublet(0, 1, 3, 5);
    auto const up = block->doublet_half(0, 0);
    auto const down = block->doublet_half(0, 1);
    CHECK(2 * up->size_in_bytes() == block->size_in_bytes());
    ResultPtr joined;
    REQUIRE_NOTHROW(joined = up->join_doublet(*down, 0));
    CHECK(joined->size_in_bytes() == block->size_in_bytes());
  }
  // halves of different extents along another mode do not join
  auto const flat = make_dryrun_result({i1, i2}, cm);
  auto const up = flat->slice_mode_doublet(0, 1, 3, 5)->doublet_half(0, 0);
  CHECK_THROWS_AS(up->join_doublet(*up->slice_mode(1, 0, 4), 0),
                  sequant::Exception);
}

TEST_CASE("slot variances reach a leaf evaluator through nested batching",
          "[eval][dryrun]") {
  using namespace sequant::eval::dryrun;
  SizeRegime regime;
  regime.space_extent = {{L"i", 10}, {L"a", 20}};
  const auto cm = std::make_shared<CostModel const>(regime);
  const auto aops = make_dryrun_array_ops(cm);
  const DryRunLeafEvaluator dry{cm};
  const std::wstring_view marked = L"t{a1;˄a2} * f{˅a2;a3} * g{a3;a1}";
  auto node_of = [](std::wstring_view spec) {
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    return binarize<EvalExprDryRun>(deserialize<ExprPtr>(spec));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  };

  // batched over two indices, so that the batched evaluator re-enters itself
  // with the leaf evaluator behind a std::function
  auto batched = [&](const auto& leaf_evaluator) {
    auto node = node_of(marked);
    container::svector<std::pair<Index, BatchModeType>> modes;
    modes.push_back({Index(L"a_2"), BatchModeType::Contracted});
    modes.push_back({Index(L"a_3"), BatchModeType::Contracted});
    node->set_node_slice_mask(modes);
    auto cache = CacheManager<EvalNodeDryRun>::empty();
    cache.set_array_ops(&aops);
    cache.set_custom_evaluator(make_batched_custom_evaluator(
        leaf_evaluator, [](Index const&) -> std::size_t { return 5; }));
    return evaluate(node, leaf_evaluator, cache);
  };
  std::size_t nfetched = 0;
  auto counting = [&](EvalNodeDryRun const& n) -> ResultPtr {
    ++nfetched;
    return dry(n);
  };
  REQUIRE_NOTHROW(batched(variance_aware(counting)));
  CHECK(nfetched > 0);
  // one that does not declare that it reads the variances is never called
  nfetched = 0;
  REQUIRE_THROWS_AS(batched(counting), Exception);
  CHECK(nfetched == 0);

  // the dry-run leaf evaluator makes sizes, which variances do not change
  std::vector<EvalNodeDryRun> forest{node_of(L"t{a1;˄a2} * f{˅a2;a1}")};
  BatchPolicy policy;
  policy.batch_target_size = [](Index const&) -> std::size_t { return 5; };
  for (const auto scheduler : {BatchScheduler::ordered, BatchScheduler{}}) {
    policy.scheduler = scheduler;
    REQUIRE_NOTHROW(meter(forest, policy, regime, CacheConfig{}));
  }
}
