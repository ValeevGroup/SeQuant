#include <SeQuant/core/context.hpp>
#include <SeQuant/core/deriv/deriv.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/reserved.hpp>
#include <SeQuant/domain/mbpt/op.hpp>
#include <SeQuant/domain/mbpt/op_registry.hpp>
#include <SeQuant/domain/mbpt/taylor_series.hpp>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "contexts.hpp"
#include "evaluator.hpp"
#include "numerical_check.hpp"

#include <cstddef>
#include <string>
#include <string_view>

using namespace sequant;

namespace {

using deriv::test::require_same;
using deriv::test::with_batching_spaces;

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

}  // namespace

TEST_CASE("deriv/taylor-series", "[deriv][taylor-series][mbpt]") {
  using Catch::Matchers::StartsWith;
  using deriv::test::at_zero;
  using deriv::test::differentiate;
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

  SECTION("the coefficients keep the variances of the slots") {
    const auto E = T(L"w{i_1;˅a_1}:N-N-N t{˄a_1;i_1}:N-N-N");
    const auto S = mbpt::taylor_series(E, L"t", eps, 1);
    const auto leaves = leaves_of(S, L"t¹");
    REQUIRE(leaves.size() == 1);
    REQUIRE(leaves.front()->as<Tensor>().slot_variances() ==
            E->at(1)->as<Tensor>().slot_variances());
    REQUIRE(leaves.front()->as<Tensor>().slot_variances().specified());
  }

  SECTION("Taylor property") {
    const auto E =
        T(L"1/2 g{i_1,i_2;a_1,a_2}:A-C-S t{a_1;i_1}:N-N-N t{a_2;i_2}:N-N-N");
    const auto S = mbpt::taylor_series(E, L"t", eps, 2);
    require_same(at_zero(S, {eps}), E);
    require_same(at_zero(differentiate(S, {eps}), {eps}),
                 T(L"g{i_1,i_2;a_1,a_2}:A-C-S t¹{a_1;i_1}:N-N-N "
                   L"t{a_2;i_2}:N-N-N"));
    require_same(at_zero(differentiate(S, {eps, eps}), {eps}),
                 T(L"g{i_1,i_2;a_1,a_2}:A-C-S t¹{a_1;i_1}:N-N-N "
                   L"t¹{a_2;i_2}:N-N-N + g{i_1,i_2;a_1,a_2}:A-C-S "
                   L"t²{a_1;i_1}:N-N-N t{a_2;i_2}:N-N-N"));
  }

  SECTION("third order") {
    const auto E = T(L"f{i_1;a_1}:N-C-S κ̂{a_1;i_1}:N-N-N");
    require_same(at_zero(differentiate(mbpt::taylor_series(E, L"f", eps, 3),
                                       {eps, eps, eps}),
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
    require_same(
        at_zero(differentiate(S, {T(L"ε{;;z_3}:N-N-N"), T(L"ε{;;z_4}:N-N-N"),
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
    require_same(at_zero(differentiate(S, {eps}), {eps}),
                 T(L"t¹{a_1;i_1}:N-N-N f{i_1;a_1}:N-C-S + "
                   L"1/4 t¹{a_1,a_2;i_1,i_2}:A-N-S g{i_1,i_2;a_1,a_2}:A-C-S"));
  }

  SECTION("every block") {
    const auto E =
        T(L"f{i_1;i_1}:N-C-S + f{i_1;a_1}:N-C-S κ̂{a_1;i_1}:N-N-N + "
          L"f{a_1;a_2}:N-C-S X{a_2;a_1}:N-N-N");
    require_same(
        at_zero(differentiate(mbpt::taylor_series(E, L"f", eps, 1), {eps}),
                {eps}),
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
    require_same(at_zero(differentiate(S, {eps}), {eps}),
                 coefficient * T(L"f{a_1;i_1}:N-C-S"));
  }

  SECTION("strength tensor") {
    const auto scope = with_batching_spaces();
    const auto strength = T(L"ε{;;z_1}:N-N-N");
    const auto e3 = T(L"ε{;;z_3}:N-N-N"), e4 = T(L"ε{;;z_4}:N-N-N");
    const Index z3(L"z_3"), z4(L"z_4");
    const auto S = mbpt::taylor_series(T(L"h{p_1;p_2}:N-C-S D{p_2;p_1}:N-N-N"),
                                       L"h", strength, 2);
    require_same(at_zero(differentiate(S, {e3}), {strength}),
                 T(L"h¹{p_1;p_2;z_3}:N-C-S D{p_2;p_1}:N-N-N"), {z3});
    require_same(at_zero(differentiate(S, {e3, e4}), {strength}),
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
    require_same(at_zero(differentiate(S, {e3, e4}), {strength}),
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
    require_same(at_zero(differentiate(S, {e3, e4}), {strength}),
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
    require_same(at_zero(differentiate(S, {strength}), {strength}),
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
    require_same(at_zero(differentiate(S, {e3}), {strength}),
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
    require_same(at_zero(differentiate(S, {e3}), {strength}),
                 T(L"B¹{p_1;p_2;z_9,z_3}:N-N-N D{p_2;p_1}:N-N-N"), {z3, z9});
  }

  SECTION("rejections") {
    const auto scope = with_batching_spaces();
    const auto E = T(L"h{p_1;p_2}:N-C-S D{p_2;p_1}:N-N-N");
    const auto rejects = [&](const ExprPtr& e, std::wstring_view label,
                             const ExprPtr& strength, const std::string& text,
                             std::size_t order = 1) {
      REQUIRE_THROWS_WITH(mbpt::taylor_series(e, label, strength, order),
                          "taylor_series: " + text);
    };
    const std::string not_a_strength =
        "the strength must be a Variable or a tensor with one auxiliary "
        "index and no other slot";
    for (const auto& strength :
         {T(L"ε{p_1;p_2}:N-N-N"), T(L"ε{;;z_1,z_2}:N-N-N"), ex<Constant>(2)}) {
      INFO(deriv::test::text_of(strength));
      rejects(E, L"h", strength, not_a_strength);
    }
    rejects(E, L"h", eps, "the order must be at most 9, not 10", 10);
    REQUIRE_NOTHROW(mbpt::taylor_series(E, L"h", eps, 9));
    rejects(nullptr, L"h", eps, "null argument");
    rejects(E, L"h", nullptr, "null argument");
    const std::string not_a_label =
        "the label must be nonempty and not an adjoint label";
    rejects(E, L"", eps, not_a_label);
    rejects(E, L"h⁺", eps, not_a_label);
    // a Kronecker delta and a symmetrizer do not depend on the strength
    for (const auto& label :
         {reserved::kronecker_label(), reserved::antisymm_label(),
          reserved::symm_label()})
      rejects(E, label, eps,
              "the label must not be that of a Kronecker delta or of a "
              "symmetrizer, which do not depend on the strength");
    rejects(E, L"h", adjoint(eps), "the strength must not be conjugated");
    rejects(E, L"h", T(L"ε{;;z_1<p_1>}:N-N-N"),
            "the index of the strength must not carry protoindices");
    // a strength labelled like the leaves or a coefficient
    const std::string like_a_tensor =
        "the strength must not be labelled like a tensor to expand or a "
        "coefficient";
    rejects(E, L"h", T(L"h{;;z_1}:N-N-N"), like_a_tensor);
    rejects(E * T(L"ε{;;z_2}:N-N-N"), L"ε", T(L"ε{;;z_1}:N-N-N"),
            like_a_tensor);
    rejects(E, L"h", T(L"h¹{;;z_1}:N-N-N"), like_a_tensor);
    rejects(E, L"h", ex<Variable>(L"h"), like_a_tensor);
    rejects(E, L"h", ex<Variable>(L"h²"), like_a_tensor, 2);
    // input taylor_series() would return unchanged: operators, a Variable of
    // the label
    // the arguments are checked first
    rejects(mbpt::op::t(1), L"", eps, not_a_label);
    REQUIRE_THROWS_WITH(mbpt::taylor_series(mbpt::op::t(1), L"t", eps, 1),
                        "mbpt::taylor_series: the expression holds operators; "
                        "expand its tensor form");
    rejects(ex<Variable>(L"h") * E, L"h", eps,
            "the expression holds a Variable labelled h");
    rejects(ex<Power>(ex<Variable>(L"h"), 2) * E, L"h", eps,
            "the expression holds a Variable labelled h");
    REQUIRE_THROWS_WITH(
        mbpt::taylor_series(
            ex<TensorPower>(T(L"t{a_1;i_1}:N-N-N"), 2) * T(L"f{i_1;a_1}:N-C-S"),
            L"t", eps, 1),
        "taylor_series: a tensor to expand stands under a power");
    // a coefficient label already in use: two meanings of h¹ (h²⁺)
    rejects(E + T(L"h¹{p_1;p_2}:N-C-S W{p_2;p_1}:N-N-N"), L"h", eps,
            "the expression already holds a tensor labelled h¹");
    const auto h2_adjoint = adjoint(T(L"h²{p_1;p_2}:N-N-N"));
    rejects(E + h2_adjoint * T(L"W{p_1;p_2}:N-N-N"), L"h", eps,
            "the expression already holds a tensor labelled h²⁺", 2);
    REQUIRE_NOTHROW(mbpt::taylor_series(E + h2_adjoint * T(L"W{p_1;p_2}:N-N-N"),
                                        L"h", eps, 1));
  }

  SECTION("the labels of the coefficients") {
    const auto E = T(L"h{p_1;p_2}:N-C-S D{p_2;p_1}:N-N-N");
    // by default, those of mbpt's perturbation operators: mbpt adds only the
    // rejection of its operators
    require_same(deriv::taylor_series(E, L"h", eps, 2),
                 mbpt::taylor_series(E, L"h", eps, 2));
    for (std::size_t k = 1; k <= 9; ++k) {
      const auto label =
          mbpt::detail::decorate_with_pert_order(L"h", static_cast<int>(k));
      require_same(at_zero(differentiate(deriv::taylor_series(E, L"h", eps, k),
                                         container::svector<ExprPtr>(k, eps)),
                           {eps}),
                   T(label + L"{p_1;p_2}:N-C-S D{p_2;p_1}:N-N-N"));
    }
    REQUIRE_NOTHROW(deriv::taylor_series(mbpt::op::t(1), L"t", eps, 1));

    // the caller's, of any order
    const deriv::TaylorCoefficientLabel named = [](std::wstring_view label,
                                                   std::size_t k) {
      return std::wstring(label) + L"_" + std::to_wstring(k);
    };
    const auto S = deriv::taylor_series(E, L"h", eps, 2, named);
    require_same(at_zero(differentiate(S, {eps, eps}), {eps}),
                 T(L"h_2{p_1;p_2}:N-C-S D{p_2;p_1}:N-N-N"));
    REQUIRE_NOTHROW(deriv::taylor_series(E, L"h", eps, 12, named));
    // the adjoint of a leaf has the adjoint of the coefficient
    require_same(at_zero(differentiate(deriv::taylor_series(
                                           adjoint(T(L"h{p_1;p_2}:N-N-N")) *
                                               T(L"D{p_1;p_2}:N-N-N"),
                                           L"h", eps, 1, named),
                                       {eps}),
                         {eps}),
                 adjoint(T(L"h_1{p_1;p_2}:N-N-N")) * T(L"D{p_1;p_2}:N-N-N"));
    // a coefficient label in use, and labels that do not tell the
    // coefficients apart
    REQUIRE_THROWS_WITH(
        deriv::taylor_series(E + T(L"h_1{p_1;p_2}:N-C-S W{p_2;p_1}:N-N-N"),
                             L"h", eps, 1, named),
        "taylor_series: the expression already holds a tensor labelled h_1");
    const std::string not_labels =
        "taylor_series: the labels of the coefficients must be nonempty, "
        "distinct, not adjoint labels, and unlike the label and the reserved "
        "labels";
    using Label = deriv::TaylorCoefficientLabel;
    for (const Label& bad :
         {Label([](std::wstring_view l, std::size_t) {
            return std::wstring(l) + L"x";
          }),
          Label(
              [](std::wstring_view l, std::size_t) { return std::wstring(l); }),
          Label([](std::wstring_view, std::size_t) { return std::wstring(); }),
          Label([](std::wstring_view, std::size_t k) {
            return k == 1 ? std::wstring(L"x")
                          : std::wstring(reserved::kronecker_label());
          }),
          Label([](std::wstring_view, std::size_t k) {
            return k == 1 ? std::wstring(L"x")
                          : std::wstring(reserved::antisymm_label());
          }),
          Label([](std::wstring_view, std::size_t k) {
            return k == 1 ? std::wstring(L"x")
                          : std::wstring(reserved::overlap_label());
          }),
          Label([](std::wstring_view, std::size_t k) {
            return k == 1 ? std::wstring(L"x")
                          : std::wstring(reserved::rdm_label());
          }),
          Label([](std::wstring_view l, std::size_t k) {
            auto c = std::wstring(l) + std::to_wstring(k);
            toggle_adjoint_label(c);
            return c;
          })})
      REQUIRE_THROWS_WITH(deriv::taylor_series(E, L"h", eps, 2, bad),
                          not_labels);
  }
}
