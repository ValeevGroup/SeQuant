#include <SeQuant/core/container.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/deriv/deriv.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/utility/string.hpp>
#include <SeQuant/domain/mbpt/op.hpp>
#include <SeQuant/domain/mbpt/taylor_series.hpp>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "contexts.hpp"
#include "evaluator.hpp"
#include "numerical_check.hpp"
#include "response.hpp"

#include <algorithm>
#include <cstddef>
#include <functional>
#include <string>
#include <string_view>

using namespace sequant;

namespace {

using deriv::test::frequency;
using deriv::test::max_slots;
using deriv::test::products_by_degree;
using deriv::test::require_different;
using deriv::test::require_same;
using deriv::test::slots_per_product;
using deriv::test::strength_at;
using deriv::test::strength_derivative;
using deriv::test::with_batching_spaces;
using deriv::test::with_leaves_replaced;
using deriv::test::with_scalar_frequency;
using deriv::test::z_indices;

/// the tensor leaves of @p e labelled @p label
container::svector<ExprPtr> leaves_of(const ExprPtr& e,
                                      std::wstring_view label) {
  container::svector<ExprPtr> result;
  e->visit(
      [&](const ExprPtr& leaf) {
        if (leaf->is<Tensor>() && leaf->as<Tensor>().label() == label)
          result.push_back(leaf);
      },
      /*atoms_only=*/true);
  return result;
}

/// the time derivative written with the engine (deriv::diff): @p e with the
/// m-th tensor labelled @p leaf replaced by ε{;;u} ω{;;u,w} ∂/∂ε{;;w} of the
/// Taylor series in @p strength of that leaf labelled @p label , through
/// orders[m] (the last of @p orders for later leaves); u, w are z_(61+2m),
/// z_(62+2m), exchanged in ω if @p exchanged , and ω has the label and flags
/// of @p frequency
ExprPtr engine_time_derivative(const ExprPtr& e, std::wstring_view leaf,
                               std::wstring_view label, const ExprPtr& strength,
                               const ExprPtr& frequency,
                               const container::svector<std::size_t>& orders,
                               bool exchanged = false) {
  std::size_t m = 0;
  return with_leaves_replaced(e, leaf, [&](const Tensor& t) {
    const auto order = orders[std::min(m, orders.size() - 1)];
    const auto u = 61 + 2 * static_cast<int>(m), w = u + 1;
    ++m;
    const auto& frequency_tensor = frequency->as<Tensor>();
    const Index zu(L"z_" + std::to_wstring(u)), zw(L"z_" + std::to_wstring(w));
    const auto omega = mbpt::detail::tensor_like(
        frequency_tensor, frequency_tensor.label(), {}, {},
        exchanged ? container::svector<Index>{zw, zu}
                  : container::svector<Index>{zu, zw});
    const auto p = mbpt::detail::tensor_like(
        t, label, {t.bra().begin(), t.bra().end()},
        {t.ket().begin(), t.ket().end()}, {t.aux().begin(), t.aux().end()});
    return strength_at(u) * omega *
           deriv::diff(mbpt::taylor_series(p, label, strength, order),
                       {strength_at(w)});
  });
}

}  // namespace

TEST_CASE("deriv/taylor-series", "[deriv][taylor-series]") {
  using Catch::Matchers::StartsWith;
  using deriv::at_zero;
  using deriv::diff;
  const auto T = [](std::wstring_view s) { return deserialize(s); };
  const auto eps = ex<Variable>(L"ε");

  SECTION("scalar strength") {
    const auto E = T(L"f{i_1;a_1}:N-C-S κ̂{a_1;i_1}:N-N-N");
    const auto S = mbpt::taylor_series(E, L"f", eps, 2);
    require_same(S, T(L"(f{i_1;a_1}:N-C-S + ε f¹{i_1;a_1}:N-C-S + "
                      L"1/2 ε^(2) f²{i_1;a_1}:N-C-S) κ̂{a_1;i_1}:N-N-N"));
    const auto& f = E->at(0)->as<Tensor>();
    for (const auto* label : {L"f¹", L"f²"}) {
      const auto leaves = leaves_of(S, label);
      REQUIRE(leaves.size() == 1);
      const auto& c = leaves.front()->as<Tensor>();
      REQUIRE(c.symmetry() == f.symmetry());
      REQUIRE(c.braket_symmetry() == f.braket_symmetry());
      REQUIRE(c.column_symmetry() == f.column_symmetry());
      REQUIRE(c.bra() == f.bra());
      REQUIRE(c.ket() == f.ket());
      REQUIRE(c.aux().empty());
    }
  }

  SECTION("Taylor property") {
    const auto E =
        T(L"1/2 g{i_1,i_2;a_1,a_2}:A-C-S t{a_1;i_1}:N-N-N t{a_2;i_2}:N-N-N");
    const auto S = mbpt::taylor_series(E, L"t", eps, 2);
    require_same(at_zero(S, {eps}), E);
    require_same(at_zero(diff(S, {eps}), {eps}),
                 T(L"g{i_1,i_2;a_1,a_2}:A-C-S t¹{a_1;i_1}:N-N-N "
                   L"t{a_2;i_2}:N-N-N"));
    require_same(at_zero(diff(S, {eps, eps}), {eps}),
                 T(L"g{i_1,i_2;a_1,a_2}:A-C-S t¹{a_1;i_1}:N-N-N "
                   L"t¹{a_2;i_2}:N-N-N + g{i_1,i_2;a_1,a_2}:A-C-S "
                   L"t²{a_1;i_1}:N-N-N t{a_2;i_2}:N-N-N"));
  }

  SECTION("third order") {
    const auto E = T(L"f{i_1;a_1}:N-C-S κ̂{a_1;i_1}:N-N-N");
    require_same(
        at_zero(diff(mbpt::taylor_series(E, L"f", eps, 3), {eps, eps, eps}),
                {eps}),
        T(L"f³{i_1;a_1}:N-C-S κ̂{a_1;i_1}:N-N-N"));
    const auto scope = with_batching_spaces();
    const auto strength = T(L"ε{;;z_1}:N-N-N");
    const Index z3(L"z_3"), z4(L"z_4"), z5(L"z_5");
    const auto S = mbpt::taylor_series(T(L"h{p_1;p_2}:N-C-S D{p_2;p_1}:N-N-N"),
                                       L"h", strength, 3);
    std::wstring expected;
    for (const auto* z : {L"z_3,z_4,z_5", L"z_3,z_5,z_4", L"z_4,z_3,z_5",
                          L"z_4,z_5,z_3", L"z_5,z_3,z_4", L"z_5,z_4,z_3"})
      expected += (expected.empty() ? L"" : L" + ") +
                  std::wstring(L"1/6 h³{p_1;p_2;") + z +
                  L"}:N-C-S D{p_2;p_1}:N-N-N";
    require_same(at_zero(diff(S, {T(L"ε{;;z_3}:N-N-N"), T(L"ε{;;z_4}:N-N-N"),
                                  T(L"ε{;;z_5}:N-N-N")}),
                         {strength}),
                 T(expected), {z3, z4, z5});
  }

  SECTION("label match") {
    const auto E =
        T(L"t{a_1;i_1}:N-N-N f{i_1;a_1}:N-C-S + "
          L"1/4 t{a_1,a_2;i_1,i_2}:A-N-S g{i_1,i_2;a_1,a_2}:A-C-S + "
          L"t²{a_1;i_1}:N-N-N w{i_1;a_1}:N-N-N");
    const auto S = mbpt::taylor_series(E, L"t", eps, 1);
    REQUIRE(leaves_of(S, L"t¹").size() == 2);
    REQUIRE(leaves_of(S, L"t²¹").empty());
    REQUIRE(leaves_of(S, L"f¹").empty());
    require_same(at_zero(S, {eps}), E);
    require_same(at_zero(diff(S, {eps}), {eps}),
                 T(L"t¹{a_1;i_1}:N-N-N f{i_1;a_1}:N-C-S + "
                   L"1/4 t¹{a_1,a_2;i_1,i_2}:A-N-S g{i_1,i_2;a_1,a_2}:A-C-S"));
  }

  SECTION("every block") {
    const auto E =
        T(L"f{i_1;i_1}:N-C-S + f{i_1;a_1}:N-C-S κ̂{a_1;i_1}:N-N-N + "
          L"f{a_1;a_2}:N-C-S X{a_2;a_1}:N-N-N");
    require_same(
        at_zero(diff(mbpt::taylor_series(E, L"f", eps, 1), {eps}), {eps}),
        T(L"f¹{i_1;i_1}:N-C-S + f¹{i_1;a_1}:N-C-S κ̂{a_1;i_1}:N-N-N "
          L"+ f¹{a_1;a_2}:N-C-S X{a_2;a_1}:N-N-N"));
  }

  SECTION("adjoint") {
    const auto kappa_adjoint = adjoint(T(L"κ̂{a_1;i_1}:N-N-N"));
    const auto E = kappa_adjoint * T(L"f{a_1;i_1}:N-C-S");
    const auto S = mbpt::taylor_series(E, L"κ̂", eps, 1);
    const auto zeroth = leaves_of(S, kappa_adjoint->as<Tensor>().label());
    REQUIRE(zeroth.size() == 1);
    REQUIRE(*zeroth.front() == *kappa_adjoint);
    const auto coefficient = adjoint(T(L"κ̂¹{a_1;i_1}:N-N-N"));
    const auto leaves = leaves_of(S, coefficient->as<Tensor>().label());  // κ̂¹⁺
    REQUIRE(leaves.size() == 1);
    REQUIRE(*leaves.front() == *coefficient);
    require_same(at_zero(diff(S, {eps}), {eps}),
                 coefficient * T(L"f{a_1;i_1}:N-C-S"));
  }

  SECTION("strength tensor") {
    const auto scope = with_batching_spaces();
    const auto strength = T(L"ε{;;z_1}:N-N-N");
    const auto e3 = T(L"ε{;;z_3}:N-N-N"), e4 = T(L"ε{;;z_4}:N-N-N");
    const Index z3(L"z_3"), z4(L"z_4");
    const auto S = mbpt::taylor_series(T(L"h{p_1;p_2}:N-C-S D{p_2;p_1}:N-N-N"),
                                       L"h", strength, 2);
    require_same(at_zero(diff(S, {e3}), {strength}),
                 T(L"h¹{p_1;p_2;z_3}:N-C-S D{p_2;p_1}:N-N-N"), {z3});
    require_same(at_zero(diff(S, {e3, e4}), {strength}),
                 T(L"1/2 h²{p_1;p_2;z_3,z_4}:N-C-S D{p_2;p_1}:N-N-N + "
                   L"1/2 h²{p_1;p_2;z_4,z_3}:N-C-S D{p_2;p_1}:N-N-N"),
                 {z3, z4});
  }

  SECTION("two leaves, strength tensor") {
    const auto scope = with_batching_spaces();
    const auto strength = T(L"ε{;;z_1}:N-N-N");
    const auto e3 = T(L"ε{;;z_3}:N-N-N"), e4 = T(L"ε{;;z_4}:N-N-N");
    const Index z3(L"z_3"), z4(L"z_4");
    const auto S = mbpt::taylor_series(T(L"h{p_1;p_2}:N-C-S h{p_2;p_1}:N-C-S"),
                                       L"h", strength, 1);
    require_same(at_zero(diff(S, {e3, e4}), {strength}),
                 T(L"h¹{p_1;p_2;z_3}:N-C-S h¹{p_2;p_1;z_4}:N-C-S + "
                   L"h¹{p_1;p_2;z_4}:N-C-S h¹{p_2;p_1;z_3}:N-C-S"),
                 {z3, z4});
  }

  SECTION("two series in one term") {
    const auto scope = with_batching_spaces();
    const auto strength = T(L"ε{;;z_1}:N-N-N");
    const auto e3 = T(L"ε{;;z_3}:N-N-N"), e4 = T(L"ε{;;z_4}:N-N-N");
    const Index z3(L"z_3"), z4(L"z_4");
    const auto h12 = T(L"h{p_1;p_2}:N-C-S"), h21 = T(L"h{p_2;p_1}:N-C-S");
    const auto S = mbpt::taylor_series(h12, L"h", strength, 1) *
                   mbpt::taylor_series(h21, L"h", strength, 1);
    require_same(S, mbpt::taylor_series(h12 * h21, L"h", strength, 1));
    require_same(at_zero(diff(S, {e3, e4}), {strength}),
                 T(L"h¹{p_1;p_2;z_3}:N-C-S h¹{p_2;p_1;z_4}:N-C-S + "
                   L"h¹{p_1;p_2;z_4}:N-C-S h¹{p_2;p_1;z_3}:N-C-S"),
                 {z3, z4});
  }

  SECTION("a summed index named like the strength's") {
    const auto scope = with_batching_spaces();
    const auto strength = T(L"ε{;;z_1}:N-N-N");
    const Index z1(L"z_1");
    Index::reset_tmp_index();
    const auto S = mbpt::taylor_series(
        T(L"h{p_1;p_2}:N-C-S h{p_3;p_3}:N-C-S B{p_2;p_1;z_1}:N-N-N "
          L"C{;;z_1}:N-N-N"),
        L"h", strength, 1);
    require_same(at_zero(diff(S, {strength}), {strength}),
                 T(L"h¹{p_1;p_2;z_1}:N-C-S h{p_3;p_3}:N-C-S "
                   L"B{p_2;p_1;z_2}:N-N-N C{;;z_2}:N-N-N + "
                   L"h{p_1;p_2}:N-C-S h¹{p_3;p_3;z_1}:N-C-S "
                   L"B{p_2;p_1;z_2}:N-N-N C{;;z_2}:N-N-N"),
                 {z1});
  }

  SECTION("a name in use") {
    const auto scope = with_batching_spaces();
    const auto strength = T(L"ε{;;z_1}:N-N-N");
    const auto e3 = T(L"ε{;;z_3}:N-N-N");
    const Index z3(L"z_3");
    // the first temporary index of z, then the counter back at it
    Index::reset_tmp_index();
    const auto z_tmp = Index::make_tmp_index(z3.basis());
    Index::reset_tmp_index();
    const auto B = ex<Tensor>(L"B", bra{Index(L"p_2")}, ket{Index(L"p_1")},
                              aux{z_tmp}, Symmetry::Nonsymm,
                              BraKetSymmetry::Nonsymm, ColumnSymmetry::Symm);
    const auto S =
        mbpt::taylor_series(T(L"h{p_1;p_2}:N-C-S") * B, L"h", strength, 1);
    require_same(at_zero(diff(S, {e3}), {strength}),
                 T(L"h¹{p_1;p_2;z_3}:N-C-S") * B, {z3, z_tmp});
  }

  SECTION("a leaf with an auxiliary index") {
    const auto scope = with_batching_spaces();
    const auto strength = T(L"ε{;;z_1}:N-N-N");
    const auto e3 = T(L"ε{;;z_3}:N-N-N");
    const Index z3(L"z_3"), z9(L"z_9");
    const auto S = mbpt::taylor_series(
        T(L"B{p_1;p_2;z_9}:N-N-N D{p_2;p_1}:N-N-N"), L"B", strength, 1);
    const auto leaves = leaves_of(S, L"B¹");
    REQUIRE(leaves.size() == 1);
    const auto& aux = leaves.front()->as<Tensor>().aux();
    REQUIRE(aux.size() == 2);
    REQUIRE(aux[0] == z9);
    REQUIRE(aux[1].space() == z9.space());
    require_same(at_zero(diff(S, {e3}), {strength}),
                 T(L"B¹{p_1;p_2;z_9,z_3}:N-N-N D{p_2;p_1}:N-N-N"), {z3, z9});
  }

  SECTION("rejections") {
    const auto scope = with_batching_spaces();
    const auto E = T(L"h{p_1;p_2}:N-C-S D{p_2;p_1}:N-N-N");
    for (const auto& strength :
         {T(L"ε{p_1;p_2}:N-N-N"), T(L"ε{;;z_1,z_2}:N-N-N"), ex<Constant>(2)}) {
      INFO(deriv::test::text_of(strength));
      REQUIRE_THROWS_WITH(mbpt::taylor_series(E, L"h", strength, 1),
                          StartsWith("mbpt::taylor_series: "));
    }
    REQUIRE_THROWS_WITH(mbpt::taylor_series(E, L"h", eps, 10),
                        StartsWith("mbpt::taylor_series: "));
    REQUIRE_NOTHROW(mbpt::taylor_series(E, L"h", eps, 9));
    const auto rejects = [&](const ExprPtr& e, std::wstring_view label,
                             const ExprPtr& strength, std::size_t order = 1) {
      REQUIRE_THROWS_WITH(mbpt::taylor_series(e, label, strength, order),
                          StartsWith("mbpt::taylor_series: "));
    };
    rejects(nullptr, L"h", eps);
    rejects(E, L"h", nullptr);
    rejects(E, L"", eps);
    rejects(E, L"h⁺", eps);
    rejects(E, L"h", adjoint(eps));
    rejects(E, L"h", T(L"ε{;;z_1<p_1>}:N-N-N"));
    // a strength labelled like the leaves or a coefficient
    rejects(E, L"h", T(L"h{;;z_1}:N-N-N"));
    rejects(E * T(L"ε{;;z_2}:N-N-N"), L"ε", T(L"ε{;;z_1}:N-N-N"));
    rejects(E, L"h", T(L"h¹{;;z_1}:N-N-N"));
    rejects(E, L"h", ex<Variable>(L"h"));
    rejects(E, L"h", ex<Variable>(L"h²"), 2);
    // input taylor_series() would return unchanged: operators, a Variable of
    // the label
    REQUIRE_THROWS_WITH(mbpt::taylor_series(mbpt::op::t(1), L"t", eps, 1),
                        "mbpt::taylor_series: the expression holds operators; "
                        "expand its tensor form");
    rejects(ex<Variable>(L"h") * E, L"h", eps);
    rejects(ex<Power>(ex<Variable>(L"h"), 2) * E, L"h", eps);
    REQUIRE_THROWS_WITH(
        mbpt::taylor_series(
            ex<TensorPower>(T(L"t{a_1;i_1}:N-N-N"), 2) * T(L"f{i_1;a_1}:N-C-S"),
            L"t", eps, 1),
        "mbpt::taylor_series: a tensor to expand stands under a power");
    // a coefficient label already in use: two meanings of h¹ (h²⁺)
    rejects(E + T(L"h¹{p_1;p_2}:N-C-S W{p_2;p_1}:N-N-N"), L"h", eps);
    const auto h2_adjoint = adjoint(T(L"h²{p_1;p_2}:N-N-N"));
    rejects(E + h2_adjoint * T(L"W{p_1;p_2}:N-N-N"), L"h", eps, 2);
    REQUIRE_NOTHROW(mbpt::taylor_series(E + h2_adjoint * T(L"W{p_1;p_2}:N-N-N"),
                                        L"h", eps, 1));
  }
}

// mbpt::taylor_series_time_derivative against the derivative that diff takes
// of the Taylor series (engine_time_derivative), the indices of ω exchanged
// as the control, and its rejected input
TEST_CASE("deriv/taylor-series/time-derivative", "[deriv][taylor-series]") {
  using Catch::Matchers::StartsWith;
  using deriv::diff;
  using deriv::test::externals_of;
  using mbpt::taylor_series_time_derivative;
  const auto T = [](std::wstring_view s) { return deserialize(s); };
  const auto scope = with_batching_spaces();
  const auto eps = strength_at(9);
  const auto omega = frequency();
  const auto X =
      T(L"g{i_1,i_2;a_1,a_2}:A-C-S y{a_1;i_1}:A-N-S t{a_2;i_2}:N-N-N");
  // the highest order compared with the engine
#ifdef SEQUANT_SKIP_LONG_TESTS
  constexpr std::size_t top = 2;
#else
  constexpr std::size_t top = 3;
#endif

  SECTION("equals the engine's form") {
    for (const auto* flags : {L"N-N-N", L"N-S-N"}) {
      const auto w = T(std::wstring(L"ω{;;z_91,z_92}:") + flags);
      for (std::size_t n = 1; n <= top; ++n) {
        INFO("ω:" << toUtf8(flags) << ", order " << n);
        const auto R = taylor_series_time_derivative(X, L"y", L"t", eps, w, n);
        const auto E = engine_time_derivative(X, L"y", L"t", eps, w, {n});
        const auto exchanged =
            engine_time_derivative(X, L"y", L"t", eps, w, {n}, true);
        for (std::size_t m = 1; m <= n; ++m) {
          INFO("derivative " << m);
          const auto dR = strength_derivative(R, eps, m);
          require_same(dR, strength_derivative(E, eps, m), z_indices(m));
          require_different(dR, strength_derivative(exchanged, eps, m),
                            z_indices(m));
        }
        require_different(
            strength_derivative(R, eps, n),
            strength_derivative(
                engine_time_derivative(X, L"y", L"t", eps, w, {n - 1}), eps, n),
            z_indices(n));
      }
    }
    // the coefficient has the slots and symmetries of the leaf y
    const auto R = taylor_series_time_derivative(X, L"y", L"t", eps, omega, 1);
    const auto& y = X->at(1)->as<Tensor>();
    const auto coefficients = leaves_of(R, L"t¹");
    REQUIRE(coefficients.size() == 1);
    const auto& c = coefficients.front()->as<Tensor>();
    REQUIRE(c.symmetry() == y.symmetry());
    REQUIRE(c.bra() == y.bra());
    REQUIRE(c.ket() == y.ket());
    REQUIRE(c.aux().size() == 1);
  }

  SECTION("a leaf with an auxiliary index of its own") {
    const auto Y =
        T(L"g{i_1,i_2;a_1,a_2}:A-C-S y{a_1;i_1;z_5}:A-N-S t{a_2;i_2}:N-N-N");
    const Index z5(L"z_5");
    for (const auto* flags : {L"N-N-N", L"N-S-N"}) {
      INFO("ω:" << toUtf8(flags));
      const auto w = T(std::wstring(L"ω{;;z_91,z_92}:") + flags);
      const auto R = taylor_series_time_derivative(Y, L"y", L"t", eps, w, top);
      for (const auto& counts : slots_per_product(R)) {
        REQUIRE(counts.at(z5) == 1);
        for (const auto& [i, k] : counts) REQUIRE(k <= 2);
      }
      const auto E = engine_time_derivative(Y, L"y", L"t", eps, w, {top});
      const auto exchanged =
          engine_time_derivative(Y, L"y", L"t", eps, w, {top}, true);
      for (std::size_t m = 1; m <= top; ++m) {
        INFO("derivative " << m);
        auto free = z_indices(m);
        free.insert(z5);
        const auto dR = strength_derivative(R, eps, m);
        require_same(dR, strength_derivative(E, eps, m), free);
        require_different(dR, strength_derivative(exchanged, eps, m), free);
        if (m == top)
          require_different(
              dR,
              strength_derivative(
                  engine_time_derivative(Y, L"y", L"t", eps, w, {top - 1}), eps,
                  m),
              free);
      }
    }
  }

  SECTION("eigenvalue of a diagonal frequency") {
    // ω{;;u,z} = ω δ{u;z}: the part of order k is k ω times that of
    // taylor_series()
    const auto w = T(L"ω{;;z_91,z_92}:N-N-N");
    const auto scalar = ex<Variable>(L"ω");
    for (const auto* text :
         {L"y{a_1;i_1}:A-N-S",
          L"g{i_1,i_2;a_1,a_2}:A-C-S y{a_1;i_1}:A-N-S x{a_2;i_2}:N-N-N"}) {
      const auto Y = T(text);
      const auto Yt = with_leaves_replaced(Y, L"y", [](const Tensor& t) {
        return mbpt::detail::tensor_like(t, L"t",
                                         {t.bra().begin(), t.bra().end()},
                                         {t.ket().begin(), t.ket().end()}, {});
      });
      const auto free = externals_of(Y);
      for (std::size_t k = 1; k <= top; ++k) {
        INFO(toUtf8(text) << ", order " << k);
        const auto part = with_scalar_frequency(taylor_series_time_derivative(
                              Y, L"y", L"t", eps, w, k)) -
                          with_scalar_frequency(taylor_series_time_derivative(
                              Y, L"y", L"t", eps, w, k - 1));
        const auto series_part = mbpt::taylor_series(Yt, L"t", eps, k) -
                                 mbpt::taylor_series(Yt, L"t", eps, k - 1);
        require_same(part, ex<Constant>(k) * scalar * series_part, free);
        require_different(part, ex<Constant>(k + 1) * scalar * series_part,
                          free);
      }
    }
  }

  SECTION("the leaf is the label") {
    const auto Y = T(L"λ{i_1;a_1}:A-N-S t{a_1;i_1}:A-N-S");
    const auto time_derivative_of_series = [&](std::size_t n) {
      return strength_at(61) *
             mbpt::detail::tensor_like(omega->as<Tensor>(), L"ω", {}, {},
                                       {Index(L"z_61"), Index(L"z_62")}) *
             diff(mbpt::taylor_series(Y, L"λ", eps, n), {strength_at(62)});
    };
    const auto R = taylor_series_time_derivative(Y, L"λ", L"λ", eps, omega, 2);
    require_same(R, time_derivative_of_series(2));
    require_different(R, time_derivative_of_series(1));

    // the input as diff() returns it from L, holding only λ
    REQUIRE_NOTHROW(taylor_series_time_derivative(T(L"-1 λ{i_1;a_1}:A-N-S"),
                                                  L"λ", L"λ", eps, omega, 1));
    REQUIRE_NOTHROW(taylor_series_time_derivative(
        T(L"-1 Â{a_1,a_2;i_1,i_2}:A-N-S λ{i_1,i_2;a_1,a_2}:A-N-S"), L"λ", L"λ",
        eps, omega, 1));
    // after taylor_series() of λ, only the zeroth-order λ would be replaced
    REQUIRE_THROWS_WITH(
        taylor_series_time_derivative(mbpt::taylor_series(Y, L"λ", eps, 2),
                                      L"λ", L"λ", eps, omega, 2),
        "mbpt::taylor_series_time_derivative: the leaf is the label and the "
        "expression holds its coefficient λ¹");
    const auto rejects = [&](const ExprPtr& e, std::size_t order) {
      REQUIRE_THROWS_WITH(
          taylor_series_time_derivative(e, L"λ", L"λ", eps, omega, order),
          StartsWith("mbpt::taylor_series_time_derivative: "));
    };
    rejects(
        Y + adjoint(T(L"λ¹{i_1;a_1;z_1}:A-N-S")) * T(L"W{a_1;i_1;z_1}:N-N-N"),
        1);
    rejects(Y + T(L"λ²{i_1;a_1;z_1,z_2}:A-N-S W{a_1;i_1;z_1,z_2}:N-N-N"), 1);
    // a coefficient of another label is no coefficient of λ
    REQUIRE_NOTHROW(taylor_series_time_derivative(
        mbpt::taylor_series(Y, L"t", eps, 1), L"λ", L"λ", eps, omega, 1));
    // the leaf is not the label: taylor_series() of the label comes first,
    // through the same order
    REQUIRE_NOTHROW(taylor_series_time_derivative(
        mbpt::taylor_series(X, L"t", eps, 2), L"y", L"t", eps, omega, 2));
    REQUIRE_THROWS_WITH(
        taylor_series_time_derivative(mbpt::taylor_series(X, L"t", eps, 2),
                                      L"y", L"t", eps, omega, 1),
        "mbpt::taylor_series_time_derivative: the expression holds "
        "coefficients of t "
        "through order 2, the order given is 1");
    REQUIRE_THROWS_WITH(
        taylor_series_time_derivative(mbpt::taylor_series(X, L"t", eps, 1),
                                      L"y", L"t", eps, omega, 2),
        "mbpt::taylor_series_time_derivative: the expression holds "
        "coefficients of t "
        "through order 1, the order given is 2");
  }

  SECTION("two leaves in one product") {
    const auto Y =
        T(L"g{i_1,i_2;a_1,a_2}:A-C-S y{a_1;i_1}:A-N-S y{a_2;i_2}:A-N-S");
    for (std::size_t n = 1; n <= 2; ++n) {
      INFO("order " << n);
      const auto R =
          taylor_series_time_derivative(Y, L"y", L"t", eps, omega, n);
      REQUIRE(max_slots(R) == 2);
      require_same(R, engine_time_derivative(Y, L"y", L"t", eps, omega, {n}));
      // at n = 1 the second leaf at order n − 1 is zero: ω exchanged instead
      require_different(R, n == 1 ? engine_time_derivative(Y, L"y", L"t", eps,
                                                           omega, {n}, true)
                                  : engine_time_derivative(Y, L"y", L"t", eps,
                                                           omega, {n, n - 1}));
    }
  }

  SECTION("a coefficient and a summed z_1 in the expression") {
    // a term of the Taylor series of t through order 1, its perturbation index
    // named z_1, also the index of the first strength derivative
    const auto Y =
        T(L"g{i_1,i_2;a_1,a_2}:A-C-S y{a_1;i_1}:A-N-S "
          L"t¹{a_2;i_2;z_1}:A-N-S ε{;;z_1}:N-N-N");
    const Index z1(L"z_1");
    const auto R = taylor_series_time_derivative(Y, L"y", L"t", eps, omega, 1);
    for (const auto& counts : slots_per_product(R)) {
      REQUIRE(counts.at(z1) == 2);
      for (const auto& [i, k] : counts) REQUIRE(k <= 2);
    }
    const auto E = engine_time_derivative(Y, L"y", L"t", eps, omega, {1});
    // the controls exchange the indices of ω
    const auto exchanged =
        engine_time_derivative(Y, L"y", L"t", eps, omega, {1}, true);
    require_same(R, E);
    require_different(R, exchanged);
    const auto d2R = strength_derivative(R, eps, 2);
    require_same(d2R, strength_derivative(E, eps, 2), z_indices(2));
    require_different(d2R, strength_derivative(exchanged, eps, 2),
                      z_indices(2));
  }

  SECTION("order 0") {
    REQUIRE(
        simplify(taylor_series_time_derivative(X, L"y", L"t", eps, omega, 0))
            ->is_zero());
    // taylor_series() at order 0 keeps the leaf
    const auto ft = T(L"f{i_1;a_1}:N-C-S t{a_1;i_1}:N-N-N");
    const auto R = simplify(
        taylor_series_time_derivative(X + ft, L"y", L"t", eps, omega, 0));
    require_same(R, ft);
    require_different(R, mbpt::taylor_series(X + ft, L"y", eps, 0));
  }

  SECTION("wrong order of steps") {
    REQUIRE_THROWS_WITH(
        mbpt::taylor_series(
            taylor_series_time_derivative(X, L"y", L"t", eps, omega, 1), L"t",
            eps, 1),
        "mbpt::taylor_series: the expression already holds a tensor labelled "
        "t¹");
  }

  SECTION("rejections") {
    REQUIRE_NOTHROW(
        taylor_series_time_derivative(X, L"y", L"t", eps, omega, 9));
    const auto rejects = [&](const ExprPtr& e, std::wstring_view leaf,
                             std::wstring_view label, const ExprPtr& strength,
                             const ExprPtr& frequency, std::size_t order = 1) {
      const auto text = [](const ExprPtr& x) {
        return x ? deriv::test::text_of(x) : std::string("null");
      };
      INFO(text(e) << "; " << toUtf8(leaf) << ", " << toUtf8(label) << ", "
                   << text(strength) << ", " << text(frequency) << ", order "
                   << order);
      REQUIRE_THROWS_WITH(taylor_series_time_derivative(
                              e, leaf, label, strength, frequency, order),
                          StartsWith("mbpt::taylor_series_time_derivative: "));
    };
    // null arguments
    rejects(nullptr, L"y", L"t", eps, omega);
    rejects(X, L"y", L"t", nullptr, omega);
    rejects(X, L"y", L"t", eps, nullptr);
    // the leaf and the label
    rejects(X, L"", L"t", eps, omega);
    rejects(adjoint(T(L"y{a_1;i_1}:A-N-S")), L"y⁺", L"t", eps, omega);
    rejects(X, L"y", L"", eps, omega);
    rejects(X, L"y", L"t⁺", eps, omega);
    rejects(X, L"ω", L"t", eps, omega);
    const auto rejects_leaf = [&](const ExprPtr& e, std::wstring_view leaf) {
      INFO(toUtf8(leaf));
      REQUIRE_THROWS_WITH(
          taylor_series_time_derivative(e, leaf, L"t", eps, omega, 1),
          "mbpt::taylor_series_time_derivative: the leaf must be labelled "
          "unlike the strength and the coefficients of the label");
    };
    rejects_leaf(eps * X, L"ε");
    rejects_leaf(mbpt::taylor_series(X, L"t", eps, 1), L"t¹");
    rejects_leaf(X, L"t²");
    // the strength
    rejects(X, L"y", L"t", ex<Variable>(L"ε"), omega);
    rejects(X, L"y", L"t", T(L"ε{;;z_9<i_1>}:N-N-N"), omega);
    rejects(X, L"y", L"t", T(L"ε{;;z_8,z_9}:N-N-N"), omega);
    rejects(X, L"y", L"t", adjoint(ex<Variable>(L"ε")), omega);
    rejects(X, L"y", L"t", T(L"t¹{;;z_9}:N-N-N"), omega);
    // the frequency
    rejects(X, L"y", L"t", eps, ex<Variable>(L"ω"));
    rejects(X, L"y", L"t", eps, T(L"ω{;;z_91}:N-S-N"));
    rejects(X, L"y", L"t", eps, T(L"ω{i_1;;z_91,z_92}:N-S-N"));
    rejects(X, L"y", L"t", eps, T(L"ω{;;i_91,i_92}:N-S-N"));
    for (const auto* label : {L"ε", L"t", L"t¹", L"y"})
      rejects(X, L"y", L"t", eps,
              T(std::wstring(label) + L"{;;z_91,z_92}:N-S-N"));
    // the order, also where the expression holds no leaf
    rejects(X, L"y", L"t", eps, omega, 10);
    rejects(T(L"t{a_1;i_1}:N-N-N f{i_1;a_1}:N-C-S"), L"y", L"t", eps, omega,
            10);
    // the expression
    rejects(adjoint(T(L"y{a_1;i_1}:A-N-S")) * T(L"y{a_1;i_1}:A-N-S"), L"y",
            L"t", eps, omega);
    rejects(ex<Variable>(L"y") * X, L"y", L"t", eps, omega);
    rejects(ex<TensorPower>(T(L"y{a_1;i_1}:A-N-S"), 2) * T(L"f{i_1;a_1}:N-C-S"),
            L"y", L"t", eps, omega);
    rejects(mbpt::op::t(1), L"t", L"t", eps, omega);
    rejects(mbpt::op::t(1), L"y", L"t", eps, omega);
  }
}

// mbpt::truncate_taylor_series: the strength derivatives through the degree
// against those of the untruncated Taylor series, the products kept, and its
// rejected input
TEST_CASE("deriv/taylor-series/truncate", "[deriv][taylor-series]") {
  using Catch::Matchers::StartsWith;
  using mbpt::truncate_taylor_series;
  using Degrees = container::map<std::size_t, std::size_t>;
  const auto T = [](std::wstring_view s) { return deserialize(s); };
  const auto scope = with_batching_spaces();
  const auto eps = strength_at(9);
  const auto E =
      T(L"1/2 g{i_1,i_2;a_1,a_2}:A-C-S t{a_1;i_1}:N-N-N t{a_2;i_2}:N-N-N");

  SECTION("derivatives up to the degree") {
    const auto S = mbpt::taylor_series(E, L"t", eps, 3);
    for (std::size_t N = 0; N <= 3; ++N) {
      const auto C = truncate_taylor_series(S, eps, N);
      for (std::size_t n = 0; n <= N + 1; ++n) {
        INFO("degree " << N << ", derivative " << n);
        const auto dC = strength_derivative(C, eps, n);
        const auto dS = strength_derivative(S, eps, n);
        if (n <= N)
          require_same(dC, dS, z_indices(n));
        else
          require_different(dC, dS, z_indices(n));
      }
    }
  }

  SECTION("products of the degree survive") {
    const auto S = mbpt::taylor_series(E, L"t", eps, 2);
    const auto degrees = products_by_degree(S);
    REQUIRE(degrees == Degrees{{0, 1}, {1, 2}, {2, 3}, {3, 2}, {4, 1}});
    const std::size_t kept[] = {1, 3, 6, 8, 9};
    for (std::size_t N = 0; N <= 4; ++N) {
      INFO("degree " << N);
      Degrees expected;
      for (const auto& [d, n] : degrees)
        if (d <= N) expected[d] = n;
      const auto truncated =
          products_by_degree(truncate_taylor_series(S, eps, N));
      REQUIRE(truncated == expected);
      std::size_t total = 0;
      for (const auto& [d, n] : truncated) total += n;
      REQUIRE(total == kept[N]);
    }
    // one product kept: the product, not a sum of one
    const auto C = truncate_taylor_series(S, eps, 0);
    REQUIRE(C->is<Product>());
    require_same(C, E);
  }

  SECTION("ω and h¹ are not counted") {
    const auto Y =
        T(L"ε{;;z_1}:N-N-N ω{;;z_1,z_2}:N-S-N h¹{i_1;a_1;z_2}:N-C-S "
          L"t{a_1;i_1}:N-N-N");
    const auto C = truncate_taylor_series(Y, eps, 1);
    REQUIRE(C->is<Product>());
    REQUIRE(*C == *Y);
    const auto zero = truncate_taylor_series(Y, eps, 0);
    REQUIRE(zero->is<Constant>());
    REQUIRE(zero->is_zero());
    const auto Y2 =
        T(L"ε{;;z_1}:N-N-N ε{;;z_3}:N-N-N ω{;;z_1,z_2}:N-S-N "
          L"h¹{i_1;a_1;z_2}:N-C-S t¹{a_1;i_1;z_3}:N-N-N");
    REQUIRE(truncate_taylor_series(Y2, eps, 1)->is_zero());
    REQUIRE(*truncate_taylor_series(Y2, eps, 2) == *Y2);
    // a power of the strength tensor counts with its exponent
    const auto Y3 = ex<TensorPower>(T(L"ε{;;z_1}:N-N-N"), 2) *
                    T(L"X{;;z_1}:N-N-N t{a_1;i_1}:N-N-N");
    REQUIRE(truncate_taylor_series(Y3, eps, 1)->is_zero());
    REQUIRE(*truncate_taylor_series(Y3, eps, 2) == *Y3);
  }

  SECTION("scalar strength") {
    const auto e = ex<Variable>(L"ε");
    const auto S = mbpt::taylor_series(E, L"t", e, 3);
    for (std::size_t N = 0; N <= 3; ++N) {
      const auto C = truncate_taylor_series(S, e, N);
      for (std::size_t n = 0; n <= N + 1; ++n) {
        INFO("degree " << N << ", derivative " << n);
        const auto dC = strength_derivative(C, e, n);
        const auto dS = strength_derivative(S, e, n);
        if (n <= N)
          require_same(dC, dS);
        else
          require_different(dC, dS);
      }
    }
    // ε^2 ε t has degree 3
    const auto P = ex<Power>(e, 2) * e * T(L"t{a_1;i_1}:N-N-N");
    const container::set<Index> free{Index(L"a_1"), Index(L"i_1")};
    REQUIRE(truncate_taylor_series(P, e, 2)->is_zero());
    require_same(truncate_taylor_series(P, e, 3), P, free);
  }

  SECTION("rejections") {
    const auto e = ex<Variable>(L"ε");
    const auto rejects = [&](const ExprPtr& x, const ExprPtr& strength) {
      const auto text = [](const ExprPtr& y) {
        return y ? deriv::test::text_of(y) : std::string("null");
      };
      INFO(text(x) << "; " << text(strength));
      REQUIRE_THROWS_WITH(truncate_taylor_series(x, strength, 1),
                          StartsWith("mbpt::truncate_taylor_series: "));
    };
    rejects(nullptr, eps);
    rejects(E, nullptr);
    // strengths that taylor_series() rejects
    for (const auto& strength :
         {T(L"ε{p_1;p_2}:N-N-N"), T(L"ε{;;z_1,z_2}:N-N-N"), ex<Constant>(2),
          adjoint(e), T(L"ε{;;z_1<p_1>}:N-N-N")}) {
      REQUIRE_THROWS(mbpt::taylor_series(E, L"t", strength, 1));
      rejects(E, strength);
    }
    // the adjoint of the strength
    rejects(adjoint(T(L"ε{;;z_1}:N-N-N")) * T(L"X{;;z_1}:N-N-N") * E, eps);
    rejects(adjoint(e) * E, e);
    rejects(adjoint(ex<Power>(e, 2)) * E, e);
    rejects(ex<Power>(adjoint(e), 2) * E, e);
    REQUIRE_NOTHROW(
        truncate_taylor_series(adjoint(ex<Variable>(L"x")) * E, e, 1));
    // a power that is not natural
    rejects(ex<Power>(e, rational(1, 2)) * E, e);
    rejects(ex<Power>(e, -1) * E, e);
    rejects(
        ex<TensorPower>(T(L"ε{;;z_1}:N-N-N"), -1) * T(L"X{;;z_1}:N-N-N") * E,
        eps);
  }
}
