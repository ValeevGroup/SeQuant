//
// Wick's theorem on operator products whose legs carry a basis instance.
//

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "catch2_sequant.hpp"
#include "csv_test_utils.hpp"

#include <SeQuant/core/basis.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/wick.hpp>
#include <SeQuant/domain/mbpt/bernoulli.hpp>
#include <SeQuant/domain/mbpt/context.hpp>
#include <SeQuant/domain/mbpt/convention.hpp>
#include <SeQuant/domain/mbpt/op.hpp>
#include <SeQuant/domain/mbpt/vac_av.hpp>

#include <algorithm>
#include <cstddef>
#include <map>
#include <optional>

TEST_CASE("basis-wick-contractions", "[algorithms][wick][basis]") {
  using namespace sequant;
  using namespace sequant::mbpt;
  using sequant::tests::csv::message_contains;
  using sequant::tests::csv::standing_metrics;
  using sequant::tests::csv::tensors_labelled;
  using sequant::tests::csv::with_leg_instance;
  namespace t = op::tensor;

  const auto csv = GENERATE(CSV::Yes, CSV::No);
  const bool yes = csv == CSV::Yes;
  auto ctx = set_scoped_default_context(
      sequant::Context({.index_basis_registry_shared_ptr = make_min_sr_spaces(),
                        .vacuum = Vacuum::SingleProduct,
                        .spbasis = SPBasis::Spinor}));
  auto mbpt_ctx = set_scoped_default_mbpt_context(
      mbpt::Context({.csv = csv, .op_registry_ptr = make_minimal_registry()}));
  // one product: Wick runs on the calling thread, so a throw reaches the test
  auto vac_av = [](ExprPtr const& product) {
    Index::reset_tmp_index();
    return t::vac_av(product);
  };

  SECTION("K1: an integral leg meets a granted amplitude leg") {
    CHECK(serialize(vac_av(t::h(2) * with_leg_instance(t::t(2), 1))) ==
          (yes ? L"1/4 g{i_1,i_2;a_1<i_1,i_2;1>,a_2<i_1,i_2;1>}:A-C-S * "
                 L"t{a_1<i_1,i_2;1>,a_2<i_1,i_2;1>;i_1,i_2}:A-N-S"
               : L"1/4 g{i_1,i_2;a_1<;1>,a_2<;1>}:A-C-S * "
                 L"t{a_1<;1>,a_2<;1>;i_1,i_2}:A-N-S"));
  }

  SECTION("K2-projector-amplitude-legs") {
    CHECK(serialize(vac_av(with_leg_instance(t::P(nₚ(1)), 1) * t::h(1) *
                           with_leg_instance(t::t(2), 1))) ==
          (yes ? L"-1 Â{i_1;a_1<i_1;1>}:A-N-S * f{i_2;a_2<i_1,i_2;1>}:A-C-S * "
                 L"s{a_1<i_1;1>;a_3<i_1,i_2;1>}:N-C-S * "
                 L"t{a_2<i_1,i_2;1>,a_3<i_1,i_2;1>;i_1,i_2}:A-N-S"
               : L"Â{i_1;a_1<;1>}:A-N-S * f{i_2;a_2<;1>}:A-C-S * "
                 L"t{a_1<;1>,a_2<;1>;i_1,i_2}:A-N-S"));
  }

  SECTION("K3: λ and t legs of one family merge") {
    CHECK(serialize(vac_av(with_leg_instance(t::λ(2), 1) *
                           with_leg_instance(t::t(2), 1))) ==
          (yes ? L"1/4 t{a_1<i_1,i_2;1>,a_2<i_1,i_2;1>;i_1,i_2}:A-N-S * "
                 L"λ{i_1,i_2;a_1<i_1,i_2;1>,a_2<i_1,i_2;1>}:A-N-S"
               : L"1/4 t{a_1<;1>,a_2<;1>;i_1,i_2}:A-N-S * "
                 L"λ{i_1,i_2;a_1<;1>,a_2<;1>}:A-N-S"));
  }

  SECTION("K4: λ and t legs of two families leave the overlaps standing") {
    const auto r =
        vac_av(with_leg_instance(t::λ(2), 2) * with_leg_instance(t::t(2), 1));
    CHECK(serialize(r) ==
          (yes ? L"1/4 s{a_1<i_1,i_2;2>;a_2<i_1,i_2;1>}:N-C-S * "
                 L"s{a_3<i_1,i_2;2>;a_4<i_1,i_2;1>}:N-C-S * "
                 L"t{a_2<i_1,i_2;1>,a_4<i_1,i_2;1>;i_1,i_2}:A-N-S * "
                 L"λ{i_1,i_2;a_1<i_1,i_2;2>,a_3<i_1,i_2;2>}:A-N-S"
               : L"1/4 s{a_1<;2>;a_2<;1>}:N-C-S * s{a_3<;2>;a_4<;1>}:N-C-S * "
                 L"t{a_2<;1>,a_4<;1>;i_1,i_2}:A-N-S * "
                 L"λ{i_1,i_2;a_1<;2>,a_3<;2>}:A-N-S"));
    CHECK(standing_metrics(r) == 2);
  }

  SECTION("K5: ungranted legs next to granted ones take their instance") {
    const auto products = {t::λ(2) * with_leg_instance(t::t(2), 1),
                           with_leg_instance(t::λ(2), 1) * t::t(2)};
    for (auto const& product : products) {
      CHECK(serialize(vac_av(product)) ==
            (yes ? L"1/4 t{a_1<i_1,i_2;1>,a_2<i_1,i_2;1>;i_1,i_2}:A-N-S * "
                   L"λ{i_1,i_2;a_1<i_1,i_2;1>,a_2<i_1,i_2;1>}:A-N-S"
                 : L"1/4 t{a_1<;1>,a_2<;1>;i_1,i_2}:A-N-S * "
                   L"λ{i_1,i_2;a_1<;1>,a_2<;1>}:A-N-S"));
    }
  }

  SECTION("K6-general-space-overlap") {
    // neither leg is pure, so the contraction is δ{p_1<;1>;q<;1>}
    // s{q<;1>;q'<;2>} δ{q'<;2>;p_2<;2>}: a projection onto the quasiparticle
    // space keeps the instance of the leg it projects, and the overlap
    // between the two families stands
    const Index i1(L"i_1"), i2(L"i_2");
    const auto p1 = Index(L"p_1").replace_basis_instance(1);
    const auto p2 = Index(L"p_2").replace_basis_instance(2);
    {
      const auto c = FWickTheorem::contract(FOp(p1, Action::Annihilate),
                                            FOp(p2, Action::Create));
      for (auto const* t : tensors_labelled(c, reserved::kronecker_label()))
        CHECK(t->_bra()[0].basis().basis_instance() ==
              t->_ket()[0].basis().basis_instance());
      const auto metrics = tensors_labelled(c, reserved::overlap_label());
      REQUIRE(metrics.size() == 1);
      CHECK(metrics[0]->_bra()[0].basis().basis_instance() == 1);
      CHECK(metrics[0]->_ket()[0].basis().basis_instance() == 2);
    }
    // legs in one instance contract to a Kronecker delta
    {
      const auto c = FWickTheorem::contract(
          FOp(p1, Action::Annihilate),
          FOp(Index(L"p_2").replace_basis_instance(1), Action::Create));
      CHECK(tensors_labelled(c, reserved::overlap_label()).empty());
      CHECK(tensors_labelled(c, reserved::kronecker_label()).size() == 3);
    }
    // a generic leg contracts to an overlap: a delta of the input may yet
    // narrow it to an instance, so reduce() decides whether it is an identity
    for (auto const& [l, r] :
         {std::pair{Index(L"p_1"), Index(L"p_2")},
          std::pair{Index(L"p_1"), Index(L"p_2").replace_basis_instance(1)}}) {
      const auto c = FWickTheorem::contract(FOp(l, Action::Annihilate),
                                            FOp(r, Action::Create));
      CHECK(tensors_labelled(c, reserved::overlap_label()).size() == 1);
      CHECK(tensors_labelled(c, reserved::kronecker_label()).size() == 2);
    }
    // generic legs that the deltas of the input narrow to two instances
    // contract to the overlap between the instances, under either vacuum
    for (auto vacuum : {Vacuum::Physical, Vacuum::SingleProduct}) {
      auto vctx = get_default_context();
      vctx.set(vacuum);
      auto vctx_resetter = set_scoped_default_context(vctx);
      const auto a1 = Index(L"a_1").replace_basis_instance(1);
      const auto a2 = Index(L"a_2").replace_basis_instance(2);
      const Index q1(L"p_1"), q2(L"p_2");
      auto t = ex<Tensor>(L"t", bra{i1}, ket{a1}, Symmetry::Nonsymm);
      auto u = ex<Tensor>(L"u", bra{a2}, ket{i2}, Symmetry::Nonsymm);
      // both legs generic, or one generic and one specific
      for (auto const& expr :
           {t * make_kronecker(a1, q1) * ex<FNOperator>(cre{}, ann{q1}) *
                ex<FNOperator>(cre{q2}, ann{}) * make_kronecker(q2, a2) * u,
            t * make_kronecker(a1, q1) * ex<FNOperator>(cre{}, ann{q1}) *
                ex<FNOperator>(cre{a2}, ann{}) * u}) {
        ExprPtr r;
        REQUIRE_NOTHROW(r = FWickTheorem{expr->clone()}.compute());
        REQUIRE(r->is<Product>());
        CHECK(tensors_labelled(r, reserved::kronecker_label()).empty());
        const auto metrics = tensors_labelled(r, reserved::overlap_label());
        REQUIRE(metrics.size() == 1);
        CHECK(metrics[0]->_bra()[0] == a1);
        CHECK(metrics[0]->_ket()[0] == a2);
      }
    }
    const auto expr = ex<Tensor>(L"t", bra{i1}, ket{p1}, Symmetry::Nonsymm) *
                      ex<FNOperator>(cre{i1}, ann{p1}) *
                      ex<Tensor>(L"u", bra{p2}, ket{i2}, Symmetry::Nonsymm) *
                      ex<FNOperator>(cre{p2}, ann{i2});
    Index::reset_tmp_index();
    ExprPtr r;
    REQUIRE_NOTHROW(r = FWickTheorem{expr}.full_contractions(true).compute());
    CHECK(tensors_labelled(r, reserved::kronecker_label()).empty());
    const auto metrics = tensors_labelled(r, reserved::overlap_label());
    REQUIRE(metrics.size() == 1);
    container::svector<IndexBasis::optional_instance> instances;
    for (auto const& idx : metrics[0]->_slots())
      instances.push_back(idx.basis().basis_instance());
    CHECK(
        (instances == container::svector<IndexBasis::optional_instance>{1, 2} ||
         instances == container::svector<IndexBasis::optional_instance>{2, 1}));
  }

  SECTION("a projection resolves its instance to the registered name") {
    // a name belongs to one (space, instance) pair: the projection of a leg
    // in p̃ (p in instance 1) onto the particle space is in instance 1 of a,
    // i.e. in ã if that is registered, not in p̃
    auto ibr = make_min_sr_spaces();
    ibr->add(L"p̃", L"p", 1);
    ibr->add(L"ã", L"a", 1);
    auto nctx = get_default_context();
    nctx.set(std::move(ibr));
    auto nctx_resetter = set_scoped_default_context(nctx);
    const Index x(L"p̃_1");
    REQUIRE(x.basis().name() == L"p̃");
    const auto c = FWickTheorem::contract(
        FOp(x, Action::Annihilate),
        FOp(Index(L"p_2").replace_basis_instance(2), Action::Create));
    const auto deltas = tensors_labelled(c, reserved::kronecker_label());
    REQUIRE(deltas.size() == 2);
    std::size_t projected = 0;
    for (auto const* t : deltas)
      for (auto const& idx : t->_slots())
        if (idx.basis().basis_instance() == 1 && idx != x) {
          CHECK(idx.basis().name() == L"ã");
          ++projected;
        }
    CHECK(projected == 1);
  }

  SECTION("K0: no instance anywhere") {
    CHECK(serialize(vac_av(t::h(2) * t::t(2))) ==
          (yes ? L"1/4 g{i_1,i_2;a_1<i_1,i_2>,a_2<i_1,i_2>}:A-C-S * "
                 L"t{a_1<i_1,i_2>,a_2<i_1,i_2>;i_1,i_2}:A-N-S"
               : L"1/4 g{i_1,i_2;a_1,a_2}:A-C-S * t{a_1,a_2;i_1,i_2}:A-N-S"));
    CHECK(serialize(vac_av(t::P(nₚ(1)) * t::h(1) * t::t(2))) ==
          (yes ? L"-1 Â{i_1;a_1<i_1>}:A-N-S * f{i_2;a_2<i_1,i_2>}:A-C-S * "
                 L"s{a_1<i_1>;a_3<i_1,i_2>}:N-C-S * "
                 L"t{a_2<i_1,i_2>,a_3<i_1,i_2>;i_1,i_2}:A-N-S"
               : L"Â{i_1;a_1}:A-N-S * f{i_2;a_2}:A-C-S * "
                 L"t{a_1,a_2;i_1,i_2}:A-N-S"));
    CHECK(serialize(vac_av(t::λ(2) * t::t(2))) ==
          (yes ? L"1/4 t{a_1<i_1,i_2>,a_2<i_1,i_2>;i_1,i_2}:A-N-S * "
                 L"λ{i_1,i_2;a_1<i_1,i_2>,a_2<i_1,i_2>}:A-N-S"
               : L"1/4 t{a_1,a_2;i_1,i_2}:A-N-S * λ{i_1,i_2;a_1,a_2}:A-N-S"));
  }

  SECTION("K14: CSV mode without instances, legacy registry") {
    if (yes) {
      auto legacy_ctx = set_scoped_default_mbpt_context(mbpt::Context(
          {.csv = CSV::Yes, .op_registry_ptr = make_legacy_registry()}));
      Index::reset_tmp_index();
      CHECK(serialize(op::vac_av(op::H(1) * op::T(1))) ==
            L"f{i_1;a_1<i_1>}:A-C-S * t{a_1<i_1>;i_1}:A-N-S");
    }
  }
}

TEST_CASE("basis-wick-reduce", "[algorithms][wick][basis]") {
  using namespace sequant;
  using sequant::tests::csv::message_contains;
  using sequant::tests::csv::standing_metrics;
  using sequant::tests::csv::tensors_labelled;

  auto ctx = set_scoped_default_context(sequant::Context(
      {.index_basis_registry_shared_ptr = mbpt::make_min_sr_spaces(),
       .vacuum = Vacuum::SingleProduct,
       .spbasis = SPBasis::Spinor}));

  const Index p1(L"p_1"), q1(L"p_2"), a1(L"a_1"), a2(L"a_2"), i1(L"i_1"),
      i2(L"i_2");
  const auto a1_1 = a1.replace_basis_instance(1);
  const auto a2_1 = a2.replace_basis_instance(1);
  const auto a2_2 = a2.replace_basis_instance(2);
  // indices repeated in the product are dummy, the others external
  auto reduce = [](ExprPtr expr) {
    Index::reset_tmp_index();
    FWickTheorem(expr).reduce(expr);
    return expr;
  };
  auto g = [&](Index const& x, Index const& y) {
    return ex<Tensor>(L"g", bra{x, y}, ket{i1, i2}, Symmetry::Nonsymm);
  };
  auto instances = [](AbstractTensor const& t) {
    container::svector<IndexBasis::optional_instance> result;
    for (auto const& idx : t._slots())
      result.push_back(idx.basis().basis_instance());
    return result;
  };
  auto slots = [](AbstractTensor const& t) {
    container::svector<Index> result;
    for (auto const& idx : t._slots()) result.push_back(idx);
    return result;
  };

  SECTION("a generic index meeting a specific one takes its instance") {
    // s{p_1;a_1} s{p_1;a_2<;1>} g{a_1,a_2<;1>;i_1,i_2}: all three virtual
    // indices become one, in instance 1, whichever overlap comes first
    const auto s1 = make_overlap(p1, a1), s2 = make_overlap(p1, a2_1);
    for (auto const& product : {s1 * s2 * g(a1, a2_1), s2 * s1 * g(a1, a2_1)}) {
      const auto r = reduce(product);
      REQUIRE(tensors_labelled(r, reserved::overlap_label()).empty());
      const auto gs = tensors_labelled(r, L"g");
      REQUIRE(gs.size() == 1);
      const auto g_slots = slots(*gs[0]);
      CHECK(g_slots[0] == g_slots[1]);
      CHECK(instances(*gs[0]) ==
            container::svector<IndexBasis::optional_instance>{1, 1, {}, {}});
    }
  }

  SECTION("overlap-through-delta") {
    // s{p_1;a_1<;1>} δ{p_1;p_2} s{p_2;a_2<;2>} g{a_1<;1>,a_2<;2>;i_1,i_2}
    // = <a_1<;1>|a_2<;2>> g: one overlap between the two families stands
    const auto s1 = make_overlap(p1, a1_1), d = make_kronecker(p1, q1),
               s2 = make_overlap(q1, a2_2);
    for (auto const& product :
         {s1 * d * s2 * g(a1_1, a2_2), s2 * d * s1 * g(a1_1, a2_2)}) {
      const auto r = reduce(product);
      CHECK(tensors_labelled(r, reserved::kronecker_label()).empty());
      const auto metrics = tensors_labelled(r, reserved::overlap_label());
      REQUIRE(metrics.size() == 1);
      CHECK(standing_metrics(r) == 1);
      const auto gs = tensors_labelled(r, L"g");
      REQUIRE(gs.size() == 1);
      CHECK(instances(*gs[0]) ==
            container::svector<IndexBasis::optional_instance>{1, 2, {}, {}});
      // the overlap connects g's two virtual slots
      const auto g_slots = slots(*gs[0]);
      const auto m_slots = slots(*metrics[0]);
      CHECK(((m_slots[0] == g_slots[0] && m_slots[1] == g_slots[1]) ||
             (m_slots[0] == g_slots[1] && m_slots[1] == g_slots[0])));
    }
  }

  SECTION("an overlap between two generic indices is resolved last") {
    // δ{a_1<;1>;p_1} s{p_1;p_2} δ{p_2;a_2<;2>} g{a_1<;1>,a_2<;2>;i_1,i_2}: the
    // deltas identify p_1 and p_2 with indices of two families, so the overlap
    // between the generic indices is <a_1<;1>|a_2<;2>> and stands, whichever
    // factor comes first (Wick itself emits the overlap first)
    const auto d1 = make_kronecker(a1_1, p1), s = make_overlap(p1, q1),
               d2 = make_kronecker(q1, a2_2);
    for (auto const& product :
         {d1 * d2 * s * g(a1_1, a2_2), d1 * s * d2 * g(a1_1, a2_2),
          s * d1 * d2 * g(a1_1, a2_2)}) {
      INFO(toUtf8(serialize(product)));
      ExprPtr r;
      REQUIRE_NOTHROW(r = reduce(product));
      CHECK(tensors_labelled(r, reserved::kronecker_label()).empty());
      const auto metrics = tensors_labelled(r, reserved::overlap_label());
      REQUIRE(metrics.size() == 1);
      const auto gs = tensors_labelled(r, L"g");
      REQUIRE(gs.size() == 1);
      CHECK(instances(*gs[0]) ==
            container::svector<IndexBasis::optional_instance>{1, 2, {}, {}});
      const auto g_slots = slots(*gs[0]);
      const auto m_slots = slots(*metrics[0]);
      CHECK(((m_slots[0] == g_slots[0] && m_slots[1] == g_slots[1]) ||
             (m_slots[0] == g_slots[1] && m_slots[1] == g_slots[0])));
    }
  }

  SECTION("an overlap between two instances is not a Kronecker delta") {
    CHECK_FALSE(is_kronecker_equivalent(a1_1, a2_2));
    CHECK(is_kronecker_equivalent(a1_1, a2_1));
    CHECK(is_kronecker_equivalent(a1, a2_2));
    // f{i_1;a_1<;1>} s{a_1<;1>;a_2<;2>} t{a_2<;2>;i_1}: the overlap stands
    const auto r =
        reduce(ex<Tensor>(L"f", bra{i1}, ket{a1_1}) * make_overlap(a1_1, a2_2) *
               ex<Tensor>(L"t", bra{a2_2}, ket{i1}));
    const auto metrics = tensors_labelled(r, reserved::overlap_label());
    REQUIRE(metrics.size() == 1);
    CHECK(slots(*metrics[0]) == container::svector<Index>{a1_1, a2_2});
  }

  SECTION("an overlap inside a non-orthonormal basis stands") {
    // ã: a basis of a with a general metric; an overlap between two of its
    // functions is the metric, a Kronecker delta is still an identity
    auto ibr = mbpt::make_min_sr_spaces();
    ibr->add(L"ã", L"a", 1, {.metric = IndexBasisMetric::General});
    auto gctx = get_default_context();
    gctx.set(std::move(ibr));
    auto gctx_resetter = set_scoped_default_context(gctx);
    const Index x1(L"ã_1"), x2(L"ã_2"), x3(L"ã_3");
    REQUIRE(x1.basis().metric() == IndexBasisMetric::General);
    auto t = [&](Index const& x) { return ex<Tensor>(L"t", bra{i1}, ket{x}); };
    // int + ext and int + int: the overlap stands
    auto r = reduce(t(x1) * make_overlap(x1, x2));
    CHECK(tensors_labelled(r, reserved::overlap_label()).size() == 1);
    CHECK(slots(*tensors_labelled(r, L"t")[0])[1] == x1);
    r = reduce(t(x1) * make_overlap(x1, x3) *
               ex<Tensor>(L"g", bra{x3}, ket{i2}));
    CHECK(tensors_labelled(r, reserved::overlap_label()).size() == 1);
    // a Kronecker delta between its functions reduces
    r = reduce(t(x1) * make_kronecker(x1, x2));
    CHECK(tensors_labelled(r, reserved::kronecker_label()).empty());
    CHECK(slots(*tensors_labelled(r, L"t")[0])[1] == x2);
    // the same overlap in an orthonormal instance of a is an identity
    r = reduce(t(a1_1) * make_overlap(a1_1, a2_1));
    CHECK(tensors_labelled(r, reserved::overlap_label()).empty());
    CHECK(slots(*tensors_labelled(r, L"t")[0])[1] == a2_1);
  }

  SECTION("disjoint-zero") {
    const auto i1_1 = i1.replace_basis_instance(1);
    const auto a1_2 = a1.replace_basis_instance(2);
    auto t = [&] { return ex<Tensor>(L"t", bra{a1_2}, ket{i1_1}); };
    CHECK(reduce(make_overlap(i1_1, a1_2) * t()) == ex<Constant>(0));
    CHECK(reduce(make_kronecker(i1_1, a1_2) * t()) == ex<Constant>(0));
    // also when the spaces become disjoint through a rule
    CHECK(reduce(make_kronecker(p1, i1_1) * make_overlap(p1, a1_2) * t()) ==
          ex<Constant>(0));
    CHECK(reduce(make_overlap(p1, a1_2) * make_kronecker(p1, i1_1) * t()) ==
          ex<Constant>(0));
  }

  SECTION("a Kronecker delta between two instances is an error") {
    CHECK_THROWS_MATCHES(
        reduce(make_kronecker(a1_1, a2_2) * g(a1_1, a2_2)), Exception,
        message_contains("Kronecker delta between a_1<;1> and a_2<;2>") &&
            message_contains("different basis instances (1 and 2)"));
    // also when the instances meet through a generic index
    CHECK_THROWS_MATCHES(
        reduce(make_kronecker(p1, a1_1) * make_kronecker(p1, a2_2) *
               g(a1_1, a2_2)),
        Exception, message_contains("different basis instances (1 and 2)"));
  }

  SECTION("an external generic index never replaces a specific one") {
    // s{a_1;a_2<;1>} t{a_2<;1>;i_1}, a_1 external: a_2<;1> cannot become a_1,
    // the overlap stands
    {
      const auto r =
          reduce(make_overlap(a1, a2_1) * ex<Tensor>(L"t", bra{a2_1}, ket{i1}));
      const auto metrics = tensors_labelled(r, reserved::overlap_label());
      REQUIRE(metrics.size() == 1);
      const auto ts = tensors_labelled(r, L"t");
      REQUIRE(ts.size() == 1);
      const auto t_slots = slots(*ts[0]);
      CHECK(t_slots[0] != a1);
      CHECK(t_slots[0].basis().basis_instance() == 1);
      CHECK(slots(*metrics[0]) == container::svector<Index>{a1, t_slots[0]});
    }
    // s{a_1<;1>;a_2} t{a_2;i_1}, a_1<;1> external: a_2 becomes a_1<;1>
    {
      const auto r =
          reduce(make_overlap(a1_1, a2) * ex<Tensor>(L"t", bra{a2}, ket{i1}));
      CHECK(tensors_labelled(r, reserved::overlap_label()).empty());
      const auto ts = tensors_labelled(r, L"t");
      REQUIRE(ts.size() == 1);
      CHECK(slots(*ts[0]) == container::svector<Index>{a1_1, i1});
    }
  }
}

TEST_CASE("basis-wick-projection", "[algorithms][wick][basis]") {
  using namespace sequant;
  using sequant::tests::csv::tensors_labelled;
  // the AO basis μ is named over p and has no part in the occupied or the
  // unoccupied space, so an AO index is projected on their own bases:
  // <μ| Σ_m |m><m| = s(μ,m) <m|
  auto ibr = mbpt::make_sr_spaces();
  mbpt::add_ao_basis(ibr, mbpt::Spin::any);
  auto ctx = set_scoped_default_context(
      sequant::Context({.index_basis_registry_shared_ptr = std::move(ibr),
                        .vacuum = Vacuum::SingleProduct}));
  // <h{b1;k1} a†(b1) a(k1) t{b2;k2} a†(b2) a(k2)>
  auto vev = [](std::wstring_view b1, std::wstring_view k1,
                std::wstring_view b2, std::wstring_view k2) {
    Index::reset_tmp_index();
    const Index B1(b1), K1(k1), B2(b2), K2(k2);
    return serialize(FWickTheorem{
        ex<Tensor>(L"h", bra{B1}, ket{K1}) * ex<FNOperator>(cre{B1}, ann{K1}) *
        ex<Tensor>(L"t", bra{B2}, ket{K2}) * ex<FNOperator>(cre{B2}, ann{K2})}
                         .full_contractions(true)
                         .compute());
  };
  // against an MO index, which is narrowed as ever
  CHECK(vev(L"p_1", L"p_2", L"μ_1", L"μ_2") ==
        L"h{m_1;e_1}:N-N-N * s{e_1;μ_1}:N-C-S * s{μ_2;m_1}:N-C-S * "
        L"t{μ_1;μ_2}:N-N-N");
  CHECK(vev(L"μ_1", L"μ_2", L"a_1", L"i_1") ==
        L"h{μ_1;μ_2}:N-N-N * s{i_1;μ_1}:N-C-S * s{μ_2;a_1}:N-C-S * "
        L"t{a_1;i_1}:N-N-N");
  // against another AO index: the projector's index is summed over
  CHECK(vev(L"μ_1", L"μ_2", L"μ_3", L"μ_4") ==
        L"h{μ_1;μ_2}:N-N-N * s{m_1;μ_1}:N-C-S * s{e_1;μ_3}:N-C-S * "
        L"s{μ_2;e_1}:N-C-S * s{μ_4;m_1}:N-C-S * t{μ_3;μ_4}:N-N-N");

  SECTION("an orthonormal basis with no part in a subspace") {
    // X, like μ, is named over p only, but is orthonormal: its overlap with
    // an index of a subspace is still not an identity
    auto ibr = mbpt::make_sr_spaces();
    ibr->add(L"X", L"p", 7);
    auto x_ctx = set_scoped_default_context(
        sequant::Context({.index_basis_registry_shared_ptr = std::move(ibr),
                          .vacuum = Vacuum::SingleProduct}));
    const Index a1(L"a_1"), i1(L"i_1"), X1(L"X_1"), X2(L"X_2"), p1(L"p_1"),
        p2(L"p_2");
    CHECK_FALSE(is_kronecker_equivalent(a1, X2));
    // between two external indices it stands as an overlap
    ExprPtr r;
    REQUIRE_NOTHROW(r = FWickTheorem{ex<FNOperator>(cre{}, ann{a1}) *
                                     ex<FNOperator>(cre{X2}, ann{})}
                            .full_contractions(true)
                            .compute());
    CHECK(serialize(r) == L"s{a_1;X_2}:N-C-S");
    // and with an index that a delta has narrowed to the subspace
    REQUIRE_NOTHROW(r = FWickTheorem{ex<Tensor>(L"s", bra{p1}, ket{X1}) *
                                     ex<Tensor>(L"d", bra{X1}, ket{p2}) *
                                     ex<FNOperator>(cre{p1}, ann{p2}) *
                                     ex<Tensor>(L"t", bra{a1}, ket{i1}) *
                                     ex<FNOperator>(cre{a1}, ann{i1})}
                            .full_contractions(true)
                            .compute());
    INFO(toUtf8(serialize(r)));
    CHECK(tensors_labelled(r, reserved::overlap_label()).size() == 1);
    CHECK(tensors_labelled(r, reserved::kronecker_label()).empty());
  }
}

TEST_CASE("basis-wick-bernoulli-commutator", "[algorithms][wick][basis]") {
  using namespace sequant;
  using namespace sequant::mbpt;
  using sequant::tests::csv::instance_histogram;
  using sequant::tests::csv::tensors_labelled;
  using sequant::tests::csv::with_leg_instance;

  auto ctx = set_scoped_default_context(
      sequant::Context({.index_basis_registry_shared_ptr = make_min_sr_spaces(),
                        .vacuum = Vacuum::SingleProduct,
                        .spbasis = SPBasis::Spinor}));
  auto mbpt_ctx = set_scoped_default_mbpt_context(mbpt::Context(
      {.csv = CSV::No, .op_registry_ptr = make_minimal_registry()}));
  const auto& ibr = get_default_context().index_basis_registry();

  // one commutator [V, σ] of the Bernoulli UCC derivation
  const auto ab = bernoulli::detail::wick_commutator(
      op::tensor::h(2), with_leg_instance(op::tensor::t(2), 3));

  const auto ts = tensors_labelled(ab, L"t");
  REQUIRE(!ts.empty());
  std::size_t misses = 0;
  for (auto const* t : ts)
    for (Index const& idx : t->_slots())
      if (ibr->is_pure_unoccupied(idx.space()) &&
          idx.basis().basis_instance() != 3)
        ++misses;
  CHECK(misses == 0);
  CHECK(instance_histogram(ab) ==
        std::map<IndexBasis::optional_instance, std::size_t>{{std::nullopt, 60},
                                                             {3, 32}});
  REQUIRE(ab->is<Sum>());
  CHECK(ab->size() == 8);

  // the block of a general index is its part in the block's space, in the
  // same basis instance
  const IndexBasis general{ibr->retrieve_space(L"p"), 3};
  const Index p1(general, 1), p2(general, 2);
  const auto blocks = bernoulli::detail::expand_to_blocks(
      ex<Tensor>(L"f", bra{p1}, ket{p2}) * ex<FNOperator>(cre{p1}, ann{p2}));
  REQUIRE(blocks->is<Sum>());
  CHECK(blocks->size() == 4);
  CHECK(instance_histogram(blocks) ==
        std::map<IndexBasis::optional_instance, std::size_t>{{3, 16}});

  // the split is for orthonormal bases that have a part in each block: the
  // AO basis μ, named over p only, is neither
  auto ao_ibr = make_min_sr_spaces();
  add_ao_basis(ao_ibr, Spin::any);
  auto ao_ctx = set_scoped_default_context(
      sequant::Context({.index_basis_registry_shared_ptr = std::move(ao_ibr),
                        .vacuum = Vacuum::SingleProduct,
                        .spbasis = SPBasis::Spinor}));
  const Index m1(L"μ_1"), m2(L"μ_2");
  CHECK_THROWS_WITH(
      bernoulli::detail::expand_to_blocks(ex<Tensor>(L"f", bra{m1}, ket{m2}) *
                                          ex<FNOperator>(cre{m1}, ann{m2})),
      Catch::Matchers::ContainsSubstring("bernoulli:"));

  // an orthonormal basis named over p is split only once its part in each
  // block is registered
  const auto split_nu = [](bool with_parts) {
    auto nu_ibr = make_min_sr_spaces();
    nu_ibr->add(L"ν", L"p", 5);
    if (with_parts) {
      nu_ibr->add(L"ι", L"i", 5);
      nu_ibr->add(L"α", L"a", 5);
    }
    auto nu_ctx = set_scoped_default_context(
        sequant::Context({.index_basis_registry_shared_ptr = std::move(nu_ibr),
                          .vacuum = Vacuum::SingleProduct,
                          .spbasis = SPBasis::Spinor}));
    const Index n1(L"ν_1"), n2(L"ν_2");
    return bernoulli::detail::expand_to_blocks(
        ex<Tensor>(L"f", bra{n1}, ket{n2}) * ex<FNOperator>(cre{n1}, ann{n2}));
  };
  CHECK_THROWS_WITH(split_nu(false),
                    Catch::Matchers::ContainsSubstring("bernoulli:"));
  ExprPtr nu_blocks;
  REQUIRE_NOTHROW(nu_blocks = split_nu(true));
  CHECK(nu_blocks->size() == 4);
  CHECK(instance_histogram(nu_blocks) ==
        std::map<IndexBasis::optional_instance, std::size_t>{{5, 16}});
}

TEST_CASE("basis-wick-extended", "[algorithms][wick][basis]") {
  using namespace sequant;
  using sequant::tests::csv::standing_metrics;
  using sequant::tests::csv::tensors_labelled;

  auto ctx = get_default_context();
  ctx.set(mbpt::make_mr_spaces());
  ctx.set(Vacuum::MultiProduct);
  auto ctx_resetter = set_scoped_default_context(ctx);

  // a Kronecker delta between two indices in different basis instances
  // identifies functions of different bases, which is meaningless
  auto has_delta_across_instances = [](ExprPtr const& expr) {
    return std::ranges::any_of(
        tensors_labelled(expr, reserved::kronecker_label()), [](auto const* t) {
          return different_instances(t->_bra()[0].basis(),
                                     t->_ket()[0].basis());
        });
  };

  SECTION("contraction-overlap") {
    for (IndexBasis::instance_type ket_instance : {1, 2}) {
      CAPTURE(ket_instance);
      const auto p1 = Index(L"p_1").replace_basis_instance(1);
      const auto p2 = Index(L"p_2").replace_basis_instance(ket_instance);
      const auto expr = ex<Tensor>(L"h", bra{p1}, ket{p2}, Symmetry::Nonsymm) *
                        ex<FNOperator>(cre{p1}, ann{}) *
                        ex<FNOperator>(cre{}, ann{p2});
      ExprPtr r;
      REQUIRE_NOTHROW(r = FWickTheorem{expr}.compute());
      CHECK(!has_delta_across_instances(r));
      // the core term keeps one overlap between the two bases
      CHECK(standing_metrics(r) == (ket_instance == 1 ? 0 : 1));
    }
  }

  SECTION("η = δ - γ between two instances is an overlap minus γ") {
    for (IndexBasis::instance_type bra_instance : {1, 2}) {
      CAPTURE(bra_instance);
      const auto u1 = Index(L"u_1").replace_basis_instance(1);
      const auto u2 = Index(L"u_2").replace_basis_instance(bra_instance);
      const auto expr =
          ex<FNOperator>(cre{}, ann{u2}) * ex<FNOperator>(cre{u1}, ann{});
      FWickTheorem wick{expr};
      wick.eta_as_delta_minus_gamma(true);
      ExprPtr r;
      REQUIRE_NOTHROW(r = wick.compute());
      CHECK(!has_delta_across_instances(r));
      CHECK(standing_metrics(r) == (bra_instance == 1 ? 0 : 1));
      CHECK(tensors_labelled(r, reserved::rdm_label()).size() == 1);
    }
  }

  SECTION("η = δ - γ in a non-orthonormal basis is an overlap minus γ") {
    // ũ: a basis of the active space with a general metric
    auto ibr = mbpt::make_mr_spaces();
    ibr->add(L"ũ", L"u", 1, {.metric = IndexBasisMetric::General});
    auto metric_ctx = get_default_context();
    metric_ctx.set(std::move(ibr));
    auto metric_resetter = set_scoped_default_context(metric_ctx);
    const Index u1(L"ũ_1"), u2(L"ũ_2");
    REQUIRE(u1.basis().metric() == IndexBasisMetric::General);
    const auto expr =
        ex<FNOperator>(cre{}, ann{u2}) * ex<FNOperator>(cre{u1}, ann{});
    FWickTheorem wick{expr};
    wick.eta_as_delta_minus_gamma(true);
    ExprPtr r;
    REQUIRE_NOTHROW(r = wick.compute());
    CHECK(tensors_labelled(r, reserved::kronecker_label()).empty());
    CHECK(tensors_labelled(r, reserved::overlap_label()).size() == 1);
    CHECK(tensors_labelled(r, reserved::rdm_label()).size() == 1);
  }

  SECTION("a named basis of a space that straddles the active space") {
    // Ã: a named basis of A = u + a; a contraction of its operators is split
    // into the parts over u and over a, which must be registered
    auto ibr = mbpt::make_mr_spaces();
    ibr->add(L"Ã", L"A", 1);
    auto named_ctx = get_default_context();
    const auto make_expr = [] {
      const Index p1(L"p_1"), p2(L"p_2"), A1(L"Ã_1"), A2(L"Ã_2");
      return ex<Tensor>(L"h", bra{p1}, ket{p2}) *
             ex<FNOperator>(cre{p1}, ann{p2}) *
             ex<Tensor>(L"t", bra{A1}, ket{A2}) *
             ex<FNOperator>(cre{A1}, ann{A2});
    };
    {
      // unregistered, they are not bases: Ã is projected on the own bases of
      // u and of a, and the overlaps with them stand
      named_ctx.set(std::make_shared<IndexBasisRegistry>(*ibr));
      auto named_resetter = set_scoped_default_context(named_ctx);
      ExprPtr r;
      REQUIRE_NOTHROW(
          r = FWickTheorem{make_expr()}.full_contractions(true).compute());
      INFO(toUtf8(serialize(r)));
      CHECK(tensors_labelled(r, reserved::kronecker_label()).empty());
      const auto overlaps = tensors_labelled(r, reserved::overlap_label());
      CHECK(!overlaps.empty());
      for (const auto* s : overlaps) {
        const Index &b = s->_bra()[0], &k = s->_ket()[0];
        const Index& named = b.basis().has_name() ? b : k;
        const Index& own = b.basis().has_name() ? k : b;
        CHECK(named.basis().name() == L"Ã");
        CHECK(named.space() ==
              named_ctx.index_basis_registry()->retrieve_space(L"A"));
        CHECK_FALSE(own.basis().has_basis_instance());
      }
    }
    {
      // an overlap of the input is not a projection the theorem made: the
      // operators that s{u_1;Ã_9} s{Ã_9;u_2} joins are not connected by it
      named_ctx.set(std::make_shared<IndexBasisRegistry>(*ibr));
      auto named_resetter = set_scoped_default_context(named_ctx);
      const Index u1(L"u_1"), u2(L"u_2"), u3(L"u_3"), u4(L"u_4"), A9(L"Ã_9");
      auto terms = [&](std::wstring_view second) {
        FWickTheorem wick{ex<Tensor>(L"s", bra{u1}, ket{A9}) *
                          ex<Tensor>(second, bra{A9}, ket{u2}) *
                          ex<Tensor>(L"g", bra{u4}, ket{u3}) *
                          ex<FNOperator>(cre{u1}, ann{u3}) *
                          ex<FNOperator>(cre{u4}, ann{u2})};
        wick.full_contractions(false).set_nop_connections(
            std::vector<std::pair<std::size_t, std::size_t>>{{0, 1}});
        auto r = wick.compute();
        simplify(r);
        return r->is<Sum>() ? r->as<Sum>().size() : std::size_t(1);
      };
      CHECK(terms(L"s") == terms(L"W"));
    }
    ibr->add(L"ũ", L"u", 1).add(L"ã", L"a", 1);
    named_ctx.set(std::move(ibr));
    auto named_resetter = set_scoped_default_context(named_ctx);
    ExprPtr r;
    REQUIRE_NOTHROW(
        r = FWickTheorem{make_expr()}.full_contractions(true).compute());
    INFO(toUtf8(serialize(r)));
    CHECK(tensors_labelled(r, reserved::kronecker_label()).empty());
    CHECK(tensors_labelled(r, reserved::overlap_label()).empty());
  }
}
