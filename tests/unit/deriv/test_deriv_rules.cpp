#include <SeQuant/core/context.hpp>
#include <SeQuant/core/deriv/deriv.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/expressions/result_expr.hpp>
#include <SeQuant/core/expressions/tensor_power.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/rational.hpp>
#include <SeQuant/domain/mbpt/op.hpp>
#include <SeQuant/domain/mbpt/spin.hpp>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "catch2_sequant.hpp"
#include "contexts.hpp"
#include "numerical_check.hpp"

#include <string>
#include <string_view>
#include <tuple>
#include <utility>

using namespace sequant;

using sequant::deriv::test::real_spaces;

TEST_CASE("deriv/rules/scalars", "[deriv][rules]") {
  const auto differentiate = [](const ExprPtr& E, const ExprPtr& x) {
    return sequant::deriv::test::differentiate(E, {x});
  };
  auto T = [](std::wstring_view s) { return deserialize(s); };
  const auto x = ex<Variable>(L"x");
  const auto x_star = adjoint(x);

  REQUIRE(differentiate(ex<Constant>(3), x)->is_zero());
  REQUIRE(differentiate(T(L"y z"), x)->is_zero());
  REQUIRE_THAT(differentiate(x, x), EquivalentTo(L"1"));
  REQUIRE_THAT(differentiate(T(L"3 x^(2) y + x"), x),
               EquivalentTo(L"6 x y + 1"));
  REQUIRE_THAT(differentiate(T(L"x y x"), x), EquivalentTo(L"2 x y"));
  REQUIRE_THAT(differentiate(T(L"x^(1/2)"), x), EquivalentTo(L"1/2 x^(-1/2)"));
  REQUIRE_THAT(differentiate(T(L"x^(-1)"), x), EquivalentTo(L"-1 x^(-2)"));
  // x and x^* are independent
  REQUIRE_THAT(differentiate(x * x_star, x), EquivalentTo(x_star));
  REQUIRE_THAT(differentiate(x * x_star, x_star), EquivalentTo(x));
  // a conjugated power is a power of x^*
  auto p = ex<Power>(x, rational(3));
  p->adjoint();
  auto q = ex<Power>(x, rational(2));
  q->adjoint();
  REQUIRE(differentiate(p, x)->is_zero());
  REQUIRE_THAT(differentiate(p, x_star), EquivalentTo(ex<Constant>(3) * q));
  REQUIRE_THAT(differentiate(q, x_star),
               EquivalentTo(ex<Constant>(2) * x_star));
  // a power of x^* is one too
  const auto r = ex<Power>(x_star, rational(3));
  REQUIRE(differentiate(r, x)->is_zero());
  REQUIRE_THAT(differentiate(r, x_star),
               EquivalentTo(ex<Constant>(3) * ex<Power>(x_star, rational(2))));
  // a nested product with its own scalar
  REQUIRE_THAT(
      differentiate(
          ex<Product>(2,
                      ExprPtrList{x, ex<Product>(3, ExprPtrList{x, T(L"y")})}),
          x),
      EquivalentTo(L"12 x y"));
  // a deeper nested sum
  REQUIRE_THAT(differentiate(x * (T(L"y") + x * (x + T(L"z"))), x),
               EquivalentTo(L"y + 3 x^(2) + 2 x z"));
  // tensors are constants
  REQUIRE_THAT(differentiate(T(L"x^(3) f{i_1;a_1}:N-N-N t{a_1;i_1}:N-N-N"), x),
               EquivalentTo(L"3 x^(2) f{i_1;a_1}:N-N-N t{a_1;i_1}:N-N-N"));
  // an input that is not expanded
  REQUIRE_THAT(differentiate((x + T(L"y")) * (x + T(L"z")), x),
               EquivalentTo(L"2 x + y + z"));
  // any order, left to right; with no differentiation variable, the function
  // itself
  const auto y = ex<Variable>(L"y");
  REQUIRE_THAT(
      sequant::deriv::test::differentiate(T(L"x^(3) y^(2)"), {x, x, y}),
      EquivalentTo(L"12 x y"));
  REQUIRE_THAT(sequant::deriv::test::differentiate(T(L"x^(3) y^(2)"), {}),
               EquivalentTo(L"x^(3) y^(2)"));
  // summands that are equal as written are one, under the sum of their
  // scalars
  REQUIRE(differentiate(T(L"x x^(2)"), x) == T(L"3 x^(2)"));
}

TEST_CASE("deriv/rules/tensors", "[deriv][rules][valgrind_skip]") {
  using sequant::deriv::test::check_rule;
  const auto differentiate = [](const ExprPtr& E, const ExprPtr& x) {
    return sequant::deriv::test::differentiate(E, {x});
  };
  auto T = [](std::wstring_view s) { return deserialize(s); };
  const auto R = [](std::wstring_view f, std::wstring_view x,
                    std::wstring_view expected) { check_rule(f, x, expected); };

  // a contracted leaf: the rest of the term under x's names
  R(L"f{i_1;a_1}:N-N-N t{a_1;i_1}:N-N-N", L"t{a_2;i_2}:N-N-N",
    L"f{i_2;a_2}:N-N-N");
  // a leaf by itself: both slots are external, the Kronecker deltas stay
  R(L"t{a_1;i_1}:N-N-N", L"t{a_2;i_2}:N-N-N",
    L"δ{a_1;a_2}:N-S-S δ{i_2;i_1}:N-S-S");
  // the product rule
  R(L"1/2 g{i_1,i_2;a_1,a_2}:N-N-N t{a_1;i_1}:N-N-N t{a_2;i_2}:N-N-N",
    L"t{a_3;i_3}:N-N-N",
    L"1/2 g{i_3,i_2;a_3,a_2}:N-N-N t{a_2;i_2}:N-N-N + "
    L"1/2 g{i_1,i_3;a_1,a_3}:N-N-N t{a_1;i_1}:N-N-N");
  // summands that are equal as written are one, under the sum of their
  // scalars, with the names they are written with; none if those cancel
  for (const auto& [f, x, expected] :
       {std::tuple{L"B{p_1;p_2;i_1}:N-N-N B{p_2;p_1;i_1}:N-N-N",
                   L"B{p_3;p_4;i_3}:N-N-N", L"2 B{p_4;p_3;i_3}:N-N-N"},
        std::tuple{L"A{p_1;p_2}:N-N-N B{p_2;p_1}:N-N-N - "
                   L"B{p_2;p_1}:N-N-N A{p_1;p_2}:N-N-N",
                   L"A{p_3;p_4}:N-N-N", L"0"}}) {
    R(f, x, expected);
    REQUIRE(differentiate(T(f), T(x)) == T(expected));
  }
  // index names: x written with names E sums over
  R(L"g{i_1,i_2;a_1,a_2}:N-N-N t{a_1;i_1}:N-N-N t{a_2;i_2}:N-N-N",
    L"t{a_1;i_1}:N-N-N",
    L"g{i_1,i_3;a_1,a_3}:N-N-N t{a_3;i_3}:N-N-N + "
    L"g{i_3,i_1;a_3,a_1}:N-N-N t{a_3;i_3}:N-N-N");
  // ... and E holds the names make_tmp_index mints next
  {
    const auto occupied = Index(L"i_1").basis();
    Index::reset_tmp_index();
    const auto i_a = Index::make_tmp_index(occupied);
    const auto i_b = Index::make_tmp_index(occupied);
    const auto loop = [](const Index& i) {
      return ex<Tensor>(L"C", bra{i}, ket{}) * ex<Tensor>(L"Q", bra{}, ket{i});
    };
    Index::reset_tmp_index();
    check_rule(T(L"w{i_1;a_1}:N-N-N t{a_1;i_1}:N-N-N") * loop(i_a) * loop(i_b),
               T(L"t{a_1;i_1}:N-N-N"),
               T(L"w{i_1;a_1}:N-N-N") * loop(i_a) * loop(i_b));
  }
  // another block of the same symbol is a constant
  R(L"f{i_1;a_1}:N-N-N t{a_1;i_1}:N-N-N + w{a_1;i_1}:N-N-N t{i_1;a_1}:N-N-N",
    L"t{a_2;i_2}:N-N-N", L"f{i_2;a_2}:N-N-N");
  // a leaf of the same symbol with other ranks is another object, whatever
  // symmetries it declares
  R(L"f{i_1;a_1}:N-N-N t{a_1;i_1}:N-N-N + "
    L"1/4 g{i_1,i_2;a_1,a_2}:A-N-S t{a_1,a_2;i_1,i_2}:A-N-S",
    L"t{a_3;i_3}:N-N-N", L"f{i_3;a_3}:N-N-N");
  // E does not hold x
  REQUIRE(differentiate(T(L"f{i_1;a_1}:N-N-N u{a_1;i_1}:N-N-N"),
                        T(L"t{a_2;i_2}:N-N-N"))
              ->is_zero());
  // E with its own Â: its external indices are not renamed
  R(L"Â{i_1;a_1}:A-N-S v{a_1,i_2;i_1,a_2}:N-N-N t{a_2;i_2}:N-N-N",
    L"t{a_3;i_3}:N-N-N", L"Â{i_1;a_1}:A-N-S v{a_1,i_3;i_1,a_3}:N-N-N");
  // trace: a leaf that holds one index in two slots
  R(L"h{p_1;p_1}:N-N-N", L"h{p_2;p_3}:N-N-N", L"δ{p_3;p_2}:N-S-S");
  // ... by an x whose slots run over disjoint spaces: no element of it is on
  // the diagonal
  R(L"h{p_1;p_1}:N-N-N", L"h{i_3;a_4}:N-N-N", L"0");
  // a free index that appears only as a protoindex is external: it keeps its
  // name
  R(L"w{;a_5<i_2>}:N-N-N v{a_5<i_2>;}:N-N-N f{i_1;a_1}:N-N-N t{a_1;i_1}:N-N-N",
    L"t{a_3;i_3}:N-N-N",
    L"w{;a_5<i_2>}:N-N-N v{a_5<i_2>;}:N-N-N f{i_3;a_3}:N-N-N");
  // unexpanded input
  check_rule((T(L"f{i_1;a_1}:N-N-N") + T(L"w{i_1;a_1}:N-N-N")) *
                 T(L"t{a_1;i_1}:N-N-N"),
             T(L"t{a_2;i_2}:N-N-N"), T(L"f{i_2;a_2}:N-N-N + w{i_2;a_2}:N-N-N"));
  // a scalar factor passes through
  R(L"x^(2) f{i_1;a_1}:N-N-N t{a_1;i_1}:N-N-N", L"t{a_2;i_2}:N-N-N",
    L"x^(2) f{i_2;a_2}:N-N-N");
  // an aux slot
  check_rule(ex<Tensor>(L"B", bra{Index(L"a_1")}, ket{Index(L"i_1")},
                        aux{Index(L"p_1")}) *
                 ex<Tensor>(L"C", bra{Index(L"i_1")}, ket{Index(L"a_1")},
                            aux{Index(L"p_1")}),
             ex<Tensor>(L"B", bra{Index(L"a_2")}, ket{Index(L"i_2")},
                        aux{Index(L"p_2")}),
             ex<Tensor>(L"C", bra{Index(L"i_2")}, ket{Index(L"a_2")},
                        aux{Index(L"p_2")}));
  // protoindices that are x's own slots
  R(L"f{i_1;a_1<i_1>}:N-N-N t{a_1<i_1>;i_1}:N-N-N", L"t{a_2<i_2>;i_2}:N-N-N",
    L"f{i_2;a_2<i_2>}:N-N-N");
  // a leaf and x on different pairs: Kronecker deltas on every label, never an
  // overlap
  check_rule(T(L"t{a_1<i_1>;i_1}:N-N-N"), T(L"t{a_2<i_2>;i_2}:N-N-N"),
             make_kronecker(Index(L"a_1", {L"i_1"}), Index(L"a_2", {L"i_2"})) *
                 make_kronecker(Index(L"i_2"), Index(L"i_1")));
  // labels that are not slots: a per-pair rotation; its pair has no order, so
  // both orders appear
  R(L"u{;i_1,i_2}:N-N-N M{a_3<i_1,i_2>;a_1<i_1,i_2>}:N-N-N "
    L"k{a_1<i_1,i_2>;a_3<i_1,i_2>}:N-N-N v{i_1,i_2;}:N-N-N",
    L"k{a_2<i_5,i_6>;a_4<i_5,i_6>}:N-N-N",
    L"u{;i_5,i_6}:N-N-N M{a_4<i_5,i_6>;a_2<i_5,i_6>}:N-N-N v{i_5,i_6;}:N-N-N + "
    L"u{;i_6,i_5}:N-N-N M{a_4<i_5,i_6>;a_2<i_5,i_6>}:N-N-N v{i_6,i_5;}:N-N-N");
  // a single label: one term
  R(L"u{;i_1}:N-N-N M{a_3<i_1>;a_1<i_1>}:N-N-N k{a_1<i_1>;a_3<i_1>}:N-N-N "
    L"v{i_1;}:N-N-N",
    L"k{a_2<i_5>;a_4<i_5>}:N-N-N",
    L"u{;i_5}:N-N-N M{a_4<i_5>;a_2<i_5>}:N-N-N v{i_5;}:N-N-N");
  // overlapping spaces: the leaf runs over the union space, x over a block:
  // renamed
  R(L"W{i_1;p_1}:N-N-N k{p_1;i_1}:N-N-N", L"k{a_2;i_2}:N-N-N",
    L"W{i_2;a_2}:N-N-N");
  // the reverse: the leaf's summed indices run over less than x's, so the
  // deltas stay
  R(L"W{i_1;a_1}:N-N-N k{a_1;i_1}:N-N-N", L"k{p_2;p_3}:N-N-N",
    L"δ{a_1;p_2}:N-S-S δ{p_3;i_1}:N-S-S W{i_1;a_1}:N-N-N");
  // a block of a pair density from amplitudes over the full space
  R(L"v{p_3;a_1}:N-N-N u{a_1,p_1;i_1,i_2}:N-N-N w{i_1,i_2;p_3,p_1}:N-N-N",
    L"u{p_5,p_6;i_5,i_6}:N-N-N",
    L"δ{a_1;p_5}:N-S-S v{p_3;a_1}:N-N-N w{i_5,i_6;p_3,p_6}:N-N-N");
  // the derivative by the adjoint t⁺ (complex field: t and t⁺ are
  // independent)
  R(L"f{i_1;a_1}:N-N-N t{a_1;i_1}:N-N-N + w{a_1;i_1}:N-N-N t⁺{i_1;a_1}:N-N-N",
    L"t{a_2;i_2}:N-N-N", L"f{i_2;a_2}:N-N-N");
  R(L"f{i_1;a_1}:N-N-N t{a_1;i_1}:N-N-N + w{a_1;i_1}:N-N-N t⁺{i_1;a_1}:N-N-N",
    L"t⁺{i_2;a_2}:N-N-N", L"w{a_2;i_2}:N-N-N");
  // a Kronecker delta follows a rename that a later label of the leaf decides
  R(L"h{a_1;a_1}:N-N-N", L"h{p_2;a_3}:N-N-N", L"δ{a_3;p_2}:N-S-S");
  R(L"W{i_1;a_1<i_1>}:N-N-N k{a_1<i_1>;i_1}:N-N-N", L"k{e_2<i_2>;i_2}:N-N-N",
    L"W{i_2;a_1<i_2>}:N-N-N δ{a_1<i_2>;e_2<i_2>}:N-S-S");
  const auto R_nonzero = [&](std::wstring_view f, std::wstring_view x) {
    check_rule(f, x, L"");
    REQUIRE_FALSE(differentiate(T(f), T(x))->is_zero());
  };
  R_nonzero(
      L"u{;i_1}:N-N-N W{;a_1<i_1>}:N-N-N k{a_1<i_1>;}:N-N-N "
      L"v{i_1;}:N-N-N",
      L"k{e_2<i_2>;}:N-N-N");
  R_nonzero(
      L"u{;i_1,i_2}:N-N-N M{a_3<i_1,i_2>;a_1<i_1,i_2>}:N-N-N "
      L"k{a_1<i_1,i_2>;a_3<i_1,i_2>}:N-N-N v{i_1,i_2;}:N-N-N",
      L"k{e_2<i_5,i_6>;a_4<i_5,i_6>}:N-N-N");
  R_nonzero(L"W{;i_1}:N-N-N h{a_1<i_1>;a_1<i_1>}:N-N-N V{i_1;}:N-N-N",
            L"h{e_2<i_2>;a_3<i_2>}:N-N-N");
  // two slots with different pair labels: the orders are taken per list
  R_nonzero(
      L"Y{;i_3,i_4}:N-N-N W{a_3<i_3>;a_4<i_4>}:N-N-N "
      L"s{a_4<i_4>;a_3<i_3>}:N-N-N Z{i_3,i_4;}:N-N-N",
      L"s{a_5<i_5>;a_6<i_6>}:N-N-N");
  R_nonzero(
      L"u{;i_1,i_2,i_3,i_4}:N-N-N M{a_3<i_3,i_4>;a_1<i_1,i_2>}:N-N-N "
      L"k{a_1<i_1,i_2>;a_3<i_3,i_4>}:N-N-N v{i_1,i_2,i_3,i_4;}:N-N-N",
      L"k{a_2<i_5,i_6>;a_4<i_7,i_8>}:N-N-N");
}

TEST_CASE("deriv/rules/symmetry", "[deriv][rules][valgrind_skip]") {
  using sequant::deriv::test::check_rule;
  const auto differentiate = [](const ExprPtr& E, const ExprPtr& x) {
    return sequant::deriv::test::differentiate(E, {x});
  };
  auto T = [](std::wstring_view s) { return deserialize(s); };
  const auto R = [](std::wstring_view f, std::wstring_view x,
                    std::wstring_view expected) { check_rule(f, x, expected); };

  // antisymmetric: 4 Â on the gradient; Â g = g here
  R(L"1/4 g{i_1,i_2;a_1,a_2}:A-C-S t{a_1,a_2;i_1,i_2}:A-N-S",
    L"t{a_3,a_4;i_3,i_4}:A-N-S",
    L"Â{a_3,a_4;i_3,i_4}:A-N-S g{i_3,i_4;a_3,a_4}:A-C-S");
  // a leaf by itself
  R(L"t{a_1,a_2;i_1,i_2}:A-N-S", L"t{a_3,a_4;i_3,i_4}:A-N-S",
    L"4 Â{a_3,a_4;i_3,i_4}:A-N-S δ{a_1;a_3}:N-S-S δ{a_2;a_4}:N-S-S "
    L"δ{i_3;i_1}:N-S-S δ{i_4;i_2}:N-S-S");
  // column symmetry: 2 Ŝ
  R(L"g{i_1,i_2;a_1,a_2}:N-C-S t{a_1,a_2;i_1,i_2}:N-N-S",
    L"t{a_3,a_4;i_3,i_4}:N-N-S",
    L"2 Ŝ{a_3,a_4;i_3,i_4}:N-N-S g{i_3,i_4;a_3,a_4}:N-C-S");
  // mixed spaces: one Â over the slots of both, whose Kronecker deltas vanish
  // in every image but the one that keeps the block; the leaf is written the
  // other way in E
  R(L"W{i_1,a_1;a_2,i_2}:N-N-N g{a_2,i_2;i_1,a_1}:A-C-S",
    L"g{i_3,a_3;i_4,a_4}:A-C-S",
    L"-4 Â{i_3,a_3;i_4,a_4}:A-N-S * W{i_1,a_1;a_2,i_2}:N-N-N * "
    L"δ{a_2;a_3}:N-S-S * δ{i_2;i_3}:N-S-S * δ{i_4;i_1}:N-S-S * "
    L"δ{a_4;a_1}:N-S-S");
  // the ket slots alone share a space: the Kronecker deltas vanish in the
  // images of Â that permute the bra slots
  R(L"W{i_1,i_2;i_3,a_1}:N-N-N g{i_3,a_1;i_1,i_2}:A-C-S",
    L"g{i_4,a_4;i_5,i_6}:A-C-S",
    L"4 Â{i_4,a_4;i_5,i_6}:A-N-S * W{i_5,i_6;i_3,a_1}:N-N-N * "
    L"δ{i_3;i_4}:N-S-S * δ{a_1;a_4}:N-S-S");
  // complex Hermitian over two spaces: the other block is the conjugate, a
  // constant
  R(L"1/4 W{i_1,i_2;a_1,a_2}:A-N-S g{a_1,a_2;i_1,i_2}:A-C-S + 1/4 "
    L"V{a_1,a_2;i_1,i_2}:A-N-S g{i_1,i_2;a_1,a_2}:A-C-S",
    L"g{a_3,a_4;i_3,i_4}:A-C-S",
    L"Â{a_3,a_4;i_3,i_4}:A-N-S W{i_3,i_4;a_3,a_4}:A-N-S");
  // complex Hermitian over one space: every element is independent
  R(L"G{p_2;p_1}:N-N-N h{p_1;p_2}:N-C-N", L"h{p_3;p_4}:N-C-N",
    L"G{p_4;p_3}:N-N-N");
  // a CSV amplitude
  R(L"1/4 g{i_1,i_2;a_1<i_1,i_2>,a_2<i_1,i_2>}:A-C-S "
    L"t{a_1<i_1,i_2>,a_2<i_1,i_2>;i_1,i_2}:A-N-S",
    L"t{a_3<i_3,i_4>,a_4<i_3,i_4>;i_3,i_4}:A-N-S",
    L"Â{a_3<i_3,i_4>,a_4<i_3,i_4>;i_3,i_4}:A-N-S "
    L"g{i_3,i_4;a_3<i_3,i_4>,a_4<i_3,i_4>}:A-C-S");
  // pair labels that are not slots under the projector of x: labels of its
  // free indices, so free (the numerical check alone decides, and the
  // result is not zero)
  const std::pair<std::wstring_view, std::wstring_view> pair_labels[]{
      {L"u{;i_1,i_2}:N-N-N "
       L"M{a_3<i_1,i_2>,a_4<i_1,i_2>;a_1<i_1,i_2>,a_2<i_1,i_2>}:N-N-N "
       L"U{a_1<i_1,i_2>,a_2<i_1,i_2>;a_3<i_1,i_2>,a_4<i_1,i_2>}:A-N-S "
       L"v{i_1,i_2;}:N-N-N",
       L"U{a_5<i_5,i_6>,a_6<i_5,i_6>;a_7<i_5,i_6>,a_8<i_5,i_6>}:A-N-S"},
      {L"u{;i_1,i_2}:N-N-N "
       L"M{a_3<i_1,i_2>,a_4<i_1,i_2>;a_1<i_1,i_2>,a_2<i_1,i_2>}:N-N-N "
       L"U{a_1<i_1,i_2>,a_2<i_1,i_2>;a_3<i_1,i_2>,a_4<i_1,i_2>}:A-S-S "
       L"v{i_1,i_2;}:N-N-N",
       L"U{a_5<i_5,i_6>,a_6<i_5,i_6>;a_7<i_5,i_6>,a_8<i_5,i_6>}:A-S-S"},
      {L"u{;i_1}:N-N-N M{a_3;a_1<i_1>,a_2<i_1>}:N-N-N "
       L"U{a_1<i_1>,a_2<i_1>;a_3}:A-N-S v{i_1;}:N-N-N",
       L"U{a_5<i_5>,a_6<i_5>;a_7}:A-N-S"},
      {L"u{;i_1,i_2}:N-N-N "
       L"M{a_3<i_2>,a_4<i_2>;a_1<i_1>,a_2<i_1>}:N-N-N "
       L"U{a_1<i_1>,a_2<i_1>;a_3<i_2>,a_4<i_2>}:N-N-S v{i_1,i_2;}:N-N-N",
       L"U{a_5<i_5>,a_6<i_5>;a_7<i_6>,a_8<i_6>}:N-N-S"},
      {L"u{;i_1,i_2}:N-N-N "
       L"M{a_3<i_2>,a_4<i_2>;a_1<i_1>,a_2<i_1>}:N-N-N "
       L"U{a_1<i_1>,a_2<i_1>;a_3<i_2>,a_4<i_2>}:A-S-S v{i_1,i_2;}:N-N-N",
       L"U{a_5<i_5>,a_6<i_5>;a_7<i_6>,a_8<i_6>}:A-S-S"}};
  for (const auto& [f, x] : pair_labels) {
    check_rule(f, x, L"");
    REQUIRE_FALSE(differentiate(T(f), T(x))->is_zero());
  }
  // ... differentiated again by a leaf that holds the pair labels
  for (const auto& [k, x2] : {std::pair{0, L"u{;i_9,i_10}:N-N-N"},
                              std::pair{3, L"v{i_9,i_10;}:N-N-N"}}) {
    const auto& [f, x] = pair_labels[k];
    const auto first = differentiate(T(f), T(x));
    check_rule(first, T(x2), nullptr);
    REQUIRE_FALSE(differentiate(first, T(x2))->is_zero());
  }
  // a group that is part of a side: the two occupied bra slots and the two
  // unoccupied ket slots of a rank-3 tensor (the numerical check alone decides,
  // and the result is not zero)
  check_rule(
      T(L"W{a_2,a_3,i_3;i_1,i_2,a_1}:N-N-N w{i_1,i_2,a_1;a_2,a_3,i_3}:A-N-S"),
      T(L"w{i_4,i_5,a_4;a_5,a_6,i_6}:A-N-S"), nullptr);
  REQUIRE_FALSE(differentiate(T(L"W{a_2,a_3,i_3;i_1,i_2,a_1}:N-N-N "
                                L"w{i_1,i_2,a_1;a_2,a_3,i_3}:A-N-S"),
                              T(L"w{i_4,i_5,a_4;a_5,a_6,i_6}:A-N-S"))
                    ->is_zero());
  // a leaf over the union space by an x whose related slots are
  // interchangeable: the operations that keep the block are all its
  // arrangements
  R(L"1/4 W{p_3,p_4;p_1,p_2}:N-N-N g{p_1,p_2;p_3,p_4}:A-N-S",
    L"g{i_5,i_6;a_5,a_6}:A-N-S",
    L"Â{i_5,i_6;a_5,a_6}:A-N-S W{a_5,a_6;i_5,i_6}:N-N-N");
  R(L"1/4 W{i_1,i_2;p_1,p_2}:N-N-N t{p_1,p_2;i_1,i_2}:A-N-S",
    L"t{a_3,a_4;i_3,i_4}:A-N-S",
    L"Â{a_3,a_4;i_3,i_4}:A-N-S W{i_3,i_4;a_3,a_4}:N-N-N");
  // E with its own Â, x with a projector: both stay as factors
  check_rule(T(L"Â{i_1,i_2;a_1,a_2}:A-N-S g{a_1,a_2;i_1,i_2}:A-C-S"),
             T(L"g{a_3,a_4;i_3,i_4}:A-C-S"), nullptr);
  // second derivatives commute
  {
    const auto E =
        T(L"1/2 w{i_1,i_2,i_3;a_1,a_2,a_3}:N-N-N t{a_1,a_2;i_1,i_2}:A-N-S "
          L"t{a_3;i_3}:N-N-N");
    const auto x2 = T(L"t{a_51,a_52;i_51,i_52}:A-N-S"),
               x1 = T(L"t{a_71;i_71}:N-N-N");
    REQUIRE_THAT(differentiate(differentiate(E, x2), x1),
                 EquivalentTo(differentiate(differentiate(E, x1), x2)));
    REQUIRE_THAT(sequant::deriv::test::differentiate(E, {x2, x1}),
                 EquivalentTo(differentiate(differentiate(E, x2), x1)));
    REQUIRE_THAT(differentiate(differentiate(E, x2), x1),
                 EquivalentTo(L"2 Â{a_51,a_52;i_51,i_52}:A-N-S "
                              L"w{i_51,i_52,i_71;a_51,a_52,a_71}:N-N-N"));
  }
}

TEST_CASE("deriv/rules/bra-ket-symmetric", "[deriv][rules]") {
  namespace t = sequant::deriv::test;
  const auto R = [](std::wstring_view f, std::wstring_view x,
                    std::wstring_view expected, const t::Data& data) {
    t::check_rule(f, x, expected, data);
  };
  // a Symm tensor's data is exchange-symmetric
  const t::Data sym{.real = {L"h", L"g"}};

  // bra-ket symmetric over one space: G + Gᵀ, whatever the field and whatever
  // G is
  R(L"G{p_2;p_1}:N-N-N h{p_1;p_2}:N-S-N", L"h{p_3;p_4}:N-S-N",
    L"G{p_4;p_3}:N-N-N + G{p_3;p_4}:N-N-N", sym);
  // the same spaces in another order: core keeps both equivalent forms, E holds
  // the other one
  R(L"W{i_1,a_1;a_2,i_2}:N-N-N g{a_2,i_2;i_1,a_1}:N-S-N",
    L"g{i_3,a_3;a_4,i_4}:N-S-N", L"W{i_3,a_3;a_4,i_4}:N-N-N", sym);
  // a leaf over the union space holds both equivalent forms
  R(L"W{p_3,p_4;p_1,p_2}:N-N-N g{p_1,p_2;p_3,p_4}:N-S-N",
    L"g{i_3,a_3;a_4,i_4}:N-S-N",
    L"W{a_4,i_4;i_3,a_3}:N-N-N + W{i_3,a_3;a_4,i_4}:N-N-N", sym);
  // unequal bra and ket ranks: the exchange is no operation, and a leaf
  // written either way holds the elements of x, whichever way x is written
  for (const auto x : {L"g{;a_5}:N-S-N", L"g{a_5;}:N-S-N"}) {
    R(L"W{a_1;}:N-N-N g{;a_1}:N-S-N", x, L"W{a_5;}:N-N-N", sym);
    R(L"W{a_1;}:N-N-N g{;a_1}:N-S-N + V{;a_1}:N-N-N g{a_1;}:N-S-N", x,
      L"W{a_5;}:N-N-N + V{;a_5}:N-N-N", sym);
  }
  for (const auto x : {L"g{i_5;a_5,a_6}:N-S-N", L"g{a_5,a_6;i_5}:N-S-N"}) {
    R(L"W{a_1,a_2;i_1}:N-N-N g{i_1;a_1,a_2}:N-S-N", x, L"W{a_5,a_6;i_5}:N-N-N",
      sym);
    R(L"W{a_1,a_2;i_1}:N-N-N g{i_1;a_1,a_2}:N-S-N + "
      L"V{i_1;a_1,a_2}:N-N-N g{a_1,a_2;i_1}:N-S-N",
      x, L"W{a_5,a_6;i_5}:N-N-N + V{i_5;a_5,a_6}:N-N-N", sym);
  }
  for (const auto x : {L"g{i_5;a_5,a_6}:A-S-S", L"g{a_5,a_6;i_5}:A-S-S"})
    R(L"W{a_1,a_2;i_1}:N-N-N g{i_1;a_1,a_2}:A-S-S + "
      L"V{i_1;a_1,a_2}:N-N-N g{a_1,a_2;i_1}:A-S-S",
      x,
      L"2 Â{;a_5,a_6}:A-N-S W{a_5,a_6;i_5}:N-N-N + "
      L"2 Â{a_5,a_6;}:A-N-S V{i_5;a_5,a_6}:N-N-N",
      sym);
  // ... and with an aux slot
  R(L"W{a_1;;p_3}:N-N-N B{;a_1;p_3}:N-S-N", L"B{;a_5;p_6}:N-S-N",
    L"W{a_5;;p_6}:N-N-N", {});
}

TEST_CASE("deriv/rules/real", "[deriv][rules][valgrind_skip]") {
  namespace t = sequant::deriv::test;
  const auto R = [](std::wstring_view f, std::wstring_view x,
                    std::wstring_view expected, const t::Data& data) {
    t::check_rule(f, x, expected, data);
  };
  // every space real
  const auto resetter = real_spaces();
  const t::Data real{.real = {L"t", L"f", L"w", L"g", L"G", L"K", L"h", L"W",
                              L"V", L"v", L"s", L"u", L"Y", L"Z"}};

  // a real t: t⁺ holds the same elements
  R(L"f{i_1;a_1}:N-N-N t{a_1;i_1}:N-N-N + w{a_1;i_1}:N-N-N t⁺{i_1;a_1}:N-N-N",
    L"t{a_2;i_2}:N-N-N", L"f{i_2;a_2}:N-N-N + w{a_2;i_2}:N-N-N", real);
  R(L"t⁺{i_1;a_1}:N-N-N g{a_1,i_2;i_1,a_2}:N-N-N t{a_2;i_2}:N-N-N",
    L"t{a_3;i_3}:N-N-N",
    L"t⁺{i_1;a_1}:N-N-N g{a_1,i_3;i_1,a_3}:N-N-N + "
    L"g{a_3,i_2;i_3,a_2}:N-N-N t{a_2;i_2}:N-N-N",
    real);
  // each term carries the projector in the layout of its own equivalent form
  R(L"1/4 g{a_1,a_2;i_1,i_2}:A-N-S t⁺{i_1,i_2;a_1,a_2}:A-N-S + 1/4 "
    L"w{i_1,i_2;a_1,a_2}:A-N-S t{a_1,a_2;i_1,i_2}:A-N-S",
    L"t{a_3,a_4;i_3,i_4}:A-N-S",
    L"Â{a_3,a_4;i_3,i_4}:A-N-S w{i_3,i_4;a_3,a_4}:A-N-S + "
    L"Â{i_3,i_4;a_3,a_4}:A-N-S g{a_3,a_4;i_3,i_4}:A-N-S",
    real);
  // bra-ket symmetric over one space: G + Gᵀ
  R(L"G{p_2;p_1}:N-N-N h{p_1;p_2}:N-S-N", L"h{p_3;p_4}:N-S-N",
    L"G{p_4;p_3}:N-N-N + G{p_3;p_4}:N-N-N", real);
  // bra-ket symmetric over two spaces: one equivalent form, no second term
  R(L"G{i_1;a_1}:N-N-N h{a_1;i_1}:N-S-N + K{a_1;i_1}:N-N-N h{i_1;a_1}:N-S-N",
    L"h{a_2;i_2}:N-S-N", L"G{i_2;a_2}:N-N-N + K{a_2;i_2}:N-N-N", real);
  // bra-ket symmetric over one space, with a projector
  R(L"1/4 W{p_3,p_4;p_1,p_2}:N-N-N g{p_1,p_2;p_3,p_4}:A-S-S",
    L"g{p_5,p_6;p_7,p_8}:A-S-S",
    L"Â{p_5,p_6;p_7,p_8}:A-N-S W{p_7,p_8;p_5,p_6}:N-N-N + "
    L"Â{p_7,p_8;p_5,p_6}:A-N-S W{p_5,p_6;p_7,p_8}:N-N-N",
    real);
  // a leaf over the union space: it holds both equivalent forms of a Hermitian
  // x over two spaces, and one of an x without bra-ket symmetry
  R(L"G{p_2;p_1}:N-N-N h{p_1;p_2}:N-C-N", L"h{i_3;a_4}:N-C-N",
    L"G{a_4;i_3}:N-N-N + G{i_3;a_4}:N-N-N", real);
  R(L"W{p_2;p_1}:N-N-N t{p_1;p_2}:N-N-N", L"t{a_3;i_3}:N-N-N",
    L"W{i_3;a_3}:N-N-N", real);
  // a bra-ket symmetric x with a union-space slot, the leaf written
  // otherwise
  R(L"W{a_3,i_4;p_1,a_2}:N-N-N g{p_1,a_2;a_3,i_4}:N-S-S",
    L"g{p_5,a_6;a_7,i_8}:N-S-S",
    L"2 Ŝ{a_6,p_5;i_8,a_7}:N-N-S * W{a_3,i_4;p_5,a_2}:N-N-N * "
    L"δ{a_2;a_6}:N-S-S * δ{a_7;a_3}:N-S-S * δ{i_8;i_4}:N-S-S + 2 "
    L"Ŝ{i_8,a_7;a_6,p_5}:N-N-S * W{a_3,i_4;i_8,a_2}:N-N-N * "
    L"δ{a_2;a_7}:N-S-S * δ{a_6;a_3}:N-S-S * δ{p_5;i_4}:N-S-S",
    real);
  // Hermitian over real spaces: the adjoint holds the same elements
  R(L"G{p_2;p_1}:N-N-N h{p_1;p_2}:N-C-N", L"h{p_3;p_4}:N-C-N",
    L"G{p_4;p_3}:N-N-N + G{p_3;p_4}:N-N-N", real);
  R(L"W{i_1,a_1;a_2,i_2}:N-N-N g{a_2,i_2;i_1,a_1}:N-C-N + "
    L"V{a_1,i_1;i_2,a_2}:N-N-N g{i_2,a_2;a_1,i_1}:N-C-N",
    L"g{i_3,a_3;a_4,i_4}:N-C-N",
    L"V{a_4,i_4;i_3,a_3}:N-N-N + W{i_3,a_3;a_4,i_4}:N-N-N", real);
  // bra-ket symmetric with unequal bra and ket ranks: a leaf written either
  // way holds the elements of x
  R(L"W{a_1,a_2;i_1}:N-N-N g{i_1;a_1,a_2}:N-S-N", L"g{i_5;a_5,a_6}:N-S-N",
    L"W{a_5,a_6;i_5}:N-N-N", real);
  R(L"W{a_1,a_2;i_1}:N-N-N g{i_1;a_1,a_2}:N-S-N + "
    L"V{i_1;a_1,a_2}:N-N-N g{a_1,a_2;i_1}:N-S-N",
    L"g{i_5;a_5,a_6}:N-S-N", L"W{a_5,a_6;i_5}:N-N-N + V{i_5;a_5,a_6}:N-N-N",
    real);
  // a CSV amplitude with t⁺ leaves
  R(L"1/4 g{a_1<i_1,i_2>,a_2<i_1,i_2>;i_1,i_2}:A-N-S "
    L"t⁺{i_1,i_2;a_1<i_1,i_2>,a_2<i_1,i_2>}:A-N-S + "
    L"1/4 w{i_1,i_2;a_1<i_1,i_2>,a_2<i_1,i_2>}:A-N-S "
    L"t{a_1<i_1,i_2>,a_2<i_1,i_2>;i_1,i_2}:A-N-S",
    L"t{a_3<i_3,i_4>,a_4<i_3,i_4>;i_3,i_4}:A-N-S",
    L"Â{a_3<i_3,i_4>,a_4<i_3,i_4>;i_3,i_4}:A-N-S "
    L"w{i_3,i_4;a_3<i_3,i_4>,a_4<i_3,i_4>}:A-N-S + "
    L"Â{i_3,i_4;a_3<i_3,i_4>,a_4<i_3,i_4>}:A-N-S "
    L"g{a_3<i_3,i_4>,a_4<i_3,i_4>;i_3,i_4}:A-N-S",
    real);
  // a second derivative by a real tensor
  {
    const auto E = deserialize(
        L"t⁺{i_1;a_1}:N-N-N g{a_1,i_2;i_1,a_2}:N-N-N t{a_2;i_2}:N-N-N");
    const auto x1 = deserialize(L"t{a_3;i_3}:N-N-N"),
               x2 = deserialize(L"t{a_5;i_5}:N-N-N");
    const auto first = sequant::deriv::test::differentiate(E, {x1});
    t::check_rule(first, x2,
                  deserialize(L"g{a_3,i_5;i_3,a_5}:N-N-N + "
                              L"g{a_5,i_3;i_5,a_3}:N-N-N"),
                  real);
    REQUIRE_THAT(
        sequant::deriv::test::differentiate(E, {x1, x2}),
        EquivalentTo(sequant::deriv::test::differentiate(first, {x2})));
  }
  // a scalar in the term is left as it is
  R(L"ε w{a_1;i_1}:N-N-N t⁺{i_1;a_1}:N-N-N + ε^(2) f{i_1;a_1}:N-N-N "
    L"t{a_1;i_1}:N-N-N",
    L"t{a_2;i_2}:N-N-N", L"ε w{a_2;i_2}:N-N-N + ε^(2) f{i_2;a_2}:N-N-N", real);
  // a residual with its own Â
  R(L"Â{i_1;a_1}:A-N-S w{a_1,a_2;i_1,i_2}:N-N-N t⁺{i_2;a_2}:N-N-N + "
    L"Â{i_1;a_1}:A-N-S v{a_1,i_2;i_1,a_2}:N-N-N t{a_2;i_2}:N-N-N",
    L"t{a_3;i_3}:N-N-N",
    L"Â{i_1;a_1}:A-N-S v{a_1,i_3;i_1,a_3}:N-N-N + "
    L"Â{i_1;a_1}:A-N-S w{a_1,a_3;i_1,i_3}:N-N-N",
    real);
  // no bra-ket symmetry: the adjoint is another label, so no slots of x are
  // related (the numerical check alone decides, and the result is not zero)
  for (const auto& [f, x] :
       {std::pair{L"Y{;i_3,i_4}:N-N-N W{a_3<i_3>;a_4<i_4>}:N-N-N "
                  L"s{a_4<i_4>;a_3<i_3>}:N-N-N Z{i_3,i_4;}:N-N-N",
                  L"s{a_5<i_5>;a_6<i_6>}:N-N-N"},
        std::pair{L"W{i_1,i_2;p_1,p_2}:N-N-N u{p_1,p_2;i_1,i_2}:N-N-N",
                  L"u{p_5,p_6;i_5,i_6}:N-N-N"},
        std::pair{
            L"W{i_2,a_2;i_1,a_1<i_1>}:N-N-N w{i_1,a_1<i_1>;i_2,a_2}:N-N-N",
            L"w{i_3,a_3<i_3>;i_4,a_4}:N-N-N"}}) {
    R(f, x, L"", real);
    REQUIRE_FALSE(
        sequant::deriv::test::differentiate(deserialize(f), {deserialize(x)})
            ->is_zero());
  }
}

TEST_CASE("deriv/rules/equivalent-forms", "[deriv][rules][valgrind_skip]") {
  namespace t = sequant::deriv::test;
  const auto differentiate = [](const ExprPtr& E, const ExprPtr& x) {
    return sequant::deriv::test::differentiate(E, {x});
  };
  auto T = [](std::wstring_view s) { return deserialize(s); };
  const auto R = [](std::wstring_view f, std::wstring_view x,
                    std::wstring_view expected, const t::Data& data = {}) {
    t::check_rule(f, x, expected, data);
  };

  // a leaf over a union space matches several equivalent forms of x: those
  // that the permutations of its slots give are the images of one projector,
  // without Kronecker deltas; a bra-ket exchange gives a term of its own
  R(L"G{p_2;p_1}:N-N-N h{p_1;p_2}:N-S-N", L"h{i_3;a_4}:N-S-N",
    L"G{i_3;a_4}:N-N-N + G{a_4;i_3}:N-N-N");
  R(L"1/4 W{p_3,p_4;p_1,p_2}:N-N-N g{p_1,p_2;p_3,p_4}:A-N-S",
    L"g{i_5,a_5;i_6,a_6}:A-N-S",
    L"Â{i_5,a_5;i_6,a_6}:A-N-S * W{i_6,a_6;i_5,a_5}:N-N-N");
  R(L"W{i_1,i_2;p_1,p_2}:N-N-N g{p_1,p_2;i_1,i_2}:N-N-S",
    L"g{a_3,i_5;i_3,i_4}:N-N-S",
    L"2 Ŝ{i_5,a_3;i_4,i_3}:N-N-S * W{i_4,i_3;i_5,a_3}:N-N-N");
  R(L"W{p_3,p_4;p_1,p_2}:N-N-N g{p_1,p_2;p_3,p_4}:N-C-S",
    L"g{i_3,a_3;a_4,i_4}:N-C-S",
    L"2 Ŝ{i_3,a_3;a_4,i_4}:N-N-S * W{a_4,i_4;i_3,a_3}:N-N-N");
  R(L"W{p_3,p_4;p_1,p_2}:N-N-N g{p_1,p_2;p_3,p_4}:N-S-S",
    L"g{i_3,a_3;a_4,i_4}:N-S-S",
    L"2 Ŝ{i_3,a_3;a_4,i_4}:N-N-S * W{a_4,i_4;i_3,a_3}:N-N-N + 2 "
    L"Ŝ{a_4,i_4;i_3,a_3}:N-N-S * W{i_3,a_3;a_4,i_4}:N-N-N");
  // a leaf that matches one equivalent form, not the one x is written in:
  // the Kronecker deltas vanish in the images that it does not match
  R(L"W{p_2,a_2;p_1,a_1}:N-N-N g{p_1,a_1;p_2,a_2}:A-N-S",
    L"g{i_5,a_5;i_6,a_6}:A-N-S",
    L"4 Â{i_5,a_5;i_6,a_6}:A-N-S * W{i_6,a_2;i_5,a_1}:N-N-N * "
    L"δ{a_1;a_5}:N-S-S * δ{a_6;a_2}:N-S-S");
  R(L"G{a_1;p_1}:N-N-N h{p_1;a_1}:N-S-N", L"h{i_3;a_3}:N-S-N",
    L"G{a_3;i_3}:N-N-N");
  // differentiation variables whose operations relate slots of different
  // spaces or protoindices
  for (const auto x :
       {L"t{a_1<i_1>,a_2<i_2>;i_1,i_2}:A-N-S", L"h{p_1;i_1}:N-S-N",
        L"t{p_1,i_1;a_1,a_2}:A-N-S", L"t{a_1<i_1>,a_2<i_1>;i_1,i_2}:A-N-S"})
    R(L"f{i_1;a_1}:N-N-N t{a_1;i_1}:N-N-N", x, L"0");
  R(L"1/4 W{a_1,a_2;p_1,p_2}:N-N-N t{p_1,p_2;a_1,a_2}:A-N-S",
    L"t{p_3,i_3;a_3,a_4}:A-N-S",
    L"-1 Â{i_3,p_3;a_3,a_4}:A-N-S * W{a_3,a_4;i_3,p_3}:N-N-N");
  // a bra-ket symmetric x with a union-space slot, the leaf written
  // otherwise (over real spaces in deriv/rules/real)
  R(L"W{a_3,i_4;p_1,a_2}:N-N-N g{p_1,a_2;a_3,i_4}:N-S-S",
    L"g{p_5,a_6;a_7,i_8}:N-S-S",
    L"2 Ŝ{a_6,p_5;i_8,a_7}:N-N-S * W{a_3,i_4;p_5,a_2}:N-N-N * "
    L"δ{a_2;a_6}:N-S-S * δ{a_7;a_3}:N-S-S * δ{i_8;i_4}:N-S-S + 2 "
    L"Ŝ{i_8,a_7;a_6,p_5}:N-N-S * W{a_3,i_4;i_8,a_2}:N-N-N * "
    L"δ{a_2;a_7}:N-S-S * δ{a_6;a_3}:N-S-S * δ{p_5;i_4}:N-S-S",
    {.real = {L"g", L"W"}});
  // a bra-ket exchange with interchangeable slots on both sides
  R(L"W{a_4,a_5;i_1,i_2}:N-N-N g{i_1,i_2;a_4,a_5}:A-S-S",
    L"g{a_12,a_13;i_14,i_15}:A-S-S",
    L"4 Â{i_14,i_15;a_12,a_13}:A-N-S W{a_12,a_13;i_14,i_15}:N-N-N");
  // a three-slot cycle: the numerical check alone decides
  R(L"W{p_4;p_1,p_2,p_3}:N-N-N g{p_1,p_2,p_3;p_4}:A-N-S",
    L"g{i_5,a_6,p_7;a_8}:A-N-S", L"");
  // a leaf that holds a summed index over a union space twice, by an x with
  // interchangeable slots of two spaces
  for (const auto f : {L"W{i_2;p_2}:N-N-N g{p_2,p_1;p_1,i_2}:A-N-S",
                       L"W{i_2;p_2}:N-N-N g{p_1,p_2;p_1,i_2}:A-N-S"})
    R(f, L"g{i_3,a_3;i_4,i_5}:A-N-S", L"");
  for (const auto f : {L"W{i_2;p_2}:N-N-N g{p_2,p_1;i_2,p_1}:N-N-S",
                       L"W{i_2;p_2}:N-N-N g{p_1,p_2;p_1,i_2}:N-N-S"})
    R(f, L"g{i_3,a_3;i_4,i_5}:N-N-S", L"");
  // a union-space leaf with free indices
  R(L"h{p_1;p_2}:N-S-N", L"h{i_3;a_4}:N-S-N",
    L"δ{p_1;i_3}:N-S-S δ{a_4;p_2}:N-S-S + δ{p_1;a_4}:N-S-S δ{i_3;p_2}:N-S-S");
  // an x with a union-space slot: first and second derivative
  const t::Data h_data{.real = {L"h"}};
  R(L"G{p_2;p_1}:N-N-N h{p_1;p_2}:N-S-N", L"h{p_3;i_4}:N-S-N",
    L"G{i_4;p_3}:N-N-N + G{p_3;i_4}:N-N-N", h_data);
  {
    const auto E = T(L"1/2 h{p_1;p_2}:N-S-N h{p_2;p_1}:N-S-N");
    const auto x1 = T(L"h{p_3;i_3}:N-S-N"), x2 = T(L"h{p_5;i_5}:N-S-N");
    t::check_rule(E, x1, T(L"h{i_3;p_3}:N-S-N + h{p_3;i_3}:N-S-N"), h_data);
    const auto first = differentiate(E, x1);
    t::check_rule(first, x2, nullptr, h_data);
    REQUIRE_FALSE(sequant::deriv::test::differentiate(E, {x1, x2})->is_zero());
  }
  // the equivalent forms that differ by a permutation of interchangeable
  // slots are not enumerated: rank 7 has (7!)² of them, in one form
  {
    std::wstring a, i, a_x, i_x;
    for (int k = 1; k <= 7; ++k) {
      const std::wstring sep = k > 1 ? L"," : L"";
      a += sep + L"a_" + std::to_wstring(k);
      i += sep + L"i_" + std::to_wstring(k);
      a_x += sep + L"a_" + std::to_wstring(k + 10);
      i_x += sep + L"i_" + std::to_wstring(k + 10);
    }
    const auto r = differentiate(
        T(L"G{" + i + L";" + a + L"}:A-N-S t{" + a + L";" + i + L"}:A-N-S"),
        T(L"t{" + a_x + L";" + i_x + L"}:A-N-S"));
    REQUIRE(r->is<Product>());
    REQUIRE(r->as<Product>().scalar() == 5040 * 5040);
    REQUIRE(r->as<Product>().factors().size() == 2);
  }
}

TEST_CASE("deriv/rules/mixed-field", "[deriv][rules]") {
  namespace t = sequant::deriv::test;
  // the occupied space real, the others complex
  const auto resetter = real_spaces({L"i"});
  const t::Data data{.real = {L"h"}};
  const auto E =
      L"f{i_2;i_1}:N-N-N h{i_1;i_2}:N-N-N + w{i_1;i_2}:N-N-N h⁺{i_1;i_2}:N-N-N "
      L"+ g{i_1;a_1}:N-N-N t{a_1;i_1}:N-N-N + v{a_1;i_1}:N-N-N "
      L"t⁺{i_1;a_1}:N-N-N";
  // over real spaces only: the adjoint holds the same elements
  t::check_rule(E, L"h{i_3;i_4}:N-N-N", L"f{i_4;i_3}:N-N-N + w{i_4;i_3}:N-N-N",
                data);
  // over a complex space: t and t⁺ are independent
  t::check_rule(E, L"t{a_2;i_2}:N-N-N", L"g{i_2;a_2}:N-N-N", data);
}

TEST_CASE("deriv/rules/rejections", "[deriv][rules]") {
  using sequant::deriv::test::check_rule;
  const auto differentiate = [](const ExprPtr& E, const ExprPtr& x) {
    return sequant::deriv::test::differentiate(E, {x});
  };
  auto T = [](std::wstring_view s) { return deserialize(s); };
  const auto X = [&](const ExprPtr& E, const ExprPtr& x, std::string text) {
    REQUIRE_THROWS_WITH(differentiate(E, x),
                        Catch::Matchers::ContainsSubstring(std::move(text)));
  };

  const auto E = T(L"f{i_1;a_1}:N-N-N t{a_1;i_1}:N-N-N");
  X(E, T(L"x + y"),
    "deriv::differentiate: the differentiation variable is not a Variable or a "
    "tensor leaf");
  X(E, T(L"Â{i_1;a_1}:A-N-S"),
    "the differentiation variable is not a Variable or a tensor leaf");
  X(E, make_kronecker(Index(L"a_2"), Index(L"a_3")),
    "the differentiation variable is not a Variable or a tensor leaf");
  // (core itself refuses an index repeated within the bra or within the ket)
  X(E, T(L"h{p_1;p_1}:N-N-N"), "the differentiation variable repeats an index");
  X(E, T(L"x{a_1<i_1,i_2>;i_1}:N-N-N"),
    "an index of the differentiation variable mixes protoindices that are its "
    "slots with others");
  X(E, T(L"x{a_1<i_1,i_2>;a_2<i_2,i_3>}:N-N-N"),
    "the protoindex lists of the differentiation variable's slots share some "
    "but not all labels");
  X(E, T(L"t{a_1,a_2;i_1,i_2}:S-N-S"),
    "a differentiation variable with Symmetry::Symm is not supported");
  // slots that differ in their variance are not interchangeable; those that
  // differ only in their space are
  X(E, T(L"w{˄i_1,˄i_2,˅i_5,˅i_6;i_3,i_4,i_7,i_8}:A-N-S"),
    "the differentiation variable has two groups of interchangeable slots");
  REQUIRE(differentiate(E, T(L"w{i_1,i_2,a_1,a_2;i_3,i_4,a_3,a_4}:A-N-S"))
              ->is_zero());
  X(mbpt::op::H(1), T(L"t{a_2;i_2}:N-N-N"), "the function holds operators");
  REQUIRE_THROWS_WITH(
      sequant::deriv::test::at_zero(mbpt::op::H(1), {T(L"t{a_2;i_2}:N-N-N")}),
      Catch::Matchers::ContainsSubstring(
          "deriv::at_zero: the function holds operators"));
  X(E, ex<Tensor>(L"t", bra{Index()}, ket{L"i_2"}, Symmetry::Nonsymm),
    "the differentiation variable has no label or an empty slot");
  // a hyperindex, by the scalar rule (by a tensor: deriv/rules/hadamard)
  REQUIRE_THAT(
      differentiate(
          T(L"x^(2) B{a_1;i_1;i_3}:N-N-N C{i_1;a_1;i_3}:N-N-N D{;;i_3}:N-N-N"),
          ex<Variable>(L"x")),
      EquivalentTo(
          L"2 x B{a_1;i_1;i_3}:N-N-N C{i_1;a_1;i_3}:N-N-N D{;;i_3}:N-N-N"));
  X(nullptr, ex<Variable>(L"x"), "deriv::differentiate: null argument");
  X(E, nullptr, "deriv::differentiate: null argument");
  REQUIRE_THROWS_WITH(
      sequant::deriv::test::at_zero(nullptr, {ex<Variable>(L"x")}),
      Catch::Matchers::ContainsSubstring("deriv::at_zero: null argument"));
  REQUIRE_THROWS_WITH(
      sequant::deriv::test::at_zero(E, {nullptr}),
      Catch::Matchers::ContainsSubstring("deriv::at_zero: null argument"));
  X(T(L"t{a_1,a_2;i_1,i_2}:N-N-S"), T(L"t{a_3,a_4;i_3,i_4}:A-N-S"),
    "a leaf declares other symmetries than the differentiation variable");
  // the leaf's own symmetry writes it in another slot order than the
  // differentiation variable's
  for (const auto& [f, v] :
       {std::pair{L"W{a_1;i_1}:N-N-N f{i_1;a_1}:N-N-N + "
                  L"V{a_1;i_1}:N-N-N f{i_1;a_1}:N-S-N",
                  L"f{i_3;a_3}:N-N-N"},
        std::pair{L"W{a_1;i_1}:N-N-N h{i_1;a_1}:N-S-N", L"h{i_3;a_3}:N-N-N"},
        std::pair{L"W{a_1;i_1}:N-N-N h{i_1;a_1}:N-N-N", L"h{a_3;i_3}:N-S-N"},
        std::pair{L"W{i_1;a_1}:N-N-N h{a_1;i_1}:N-S-N", L"h{i_3;a_3}:N-N-N"},
        std::pair{L"g{a_1,i_1;a_2,i_2}:N-N-N", L"g{a_3,i_3;a_4,i_4}:A-N-S"},
        std::pair{L"g{a_1,i_1;a_2,i_2}:A-N-S", L"g{a_3,i_3;a_4,i_4}:N-N-N"}})
    X(T(f), T(v),
      "a leaf declares other symmetries than the differentiation variable");
  // the leaf's pair labels are not its slots, x's are
  X(T(L"g{i_1,i_2;a_1<i_3,i_4>,a_2<i_3,i_4>}:N-N-N "
      L"t{a_1<i_3,i_4>,a_2<i_3,i_4>;i_1,i_2}:N-N-N"),
    T(L"t{a_5<i_5,i_6>,a_6<i_5,i_6>;i_5,i_6}:N-N-N"),
    "a leaf's protoindices do not follow its slots as the differentiation "
    "variable's do");
  // x names one pair where the leaf has two
  X(T(L"u{;i_1,i_2,i_3,i_4}:N-N-N M{a_3<i_3,i_4>;a_1<i_1,i_2>}:N-N-N "
      L"k{a_1<i_1,i_2>;a_3<i_3,i_4>}:N-N-N v{i_1,i_2,i_3,i_4;}:N-N-N"),
    T(L"k{a_2<i_5,i_6>;a_4<i_5,i_6>}:N-N-N"),
    "a leaf's protoindices do not follow its slots as the differentiation "
    "variable's do");
  // ket slots in different protoindex lists are not interchangeable: the
  // exchange of x's ket slots is an equivalent form the leaf matches
  X(T(L"W{i_1,i_2;a_1<i_1>,a_2<i_1,i_2>}:N-N-N "
      L"t{a_1<i_1>,a_2<i_1,i_2>;i_1,i_2}:A-N-S"),
    T(L"t{a_5<i_5>,a_6<i_5,i_6>;i_5,i_6}:A-N-S"),
    "a leaf's protoindices do not follow its slots as the differentiation "
    "variable's do");
  X(T(L"Â{i_1;a_1}:A-N-S v{a_1,i_2;i_1,a_2}:N-N-N t{a_2;i_2}:N-N-N"),
    T(L"t{a_1;i_1}:N-N-N"),
    "the differentiation variable names an external index of the function");
  // x written the same way twice: the first result has x's indices as
  // external
  const auto x = T(L"t{a_2;i_2}:N-N-N");
  X(differentiate(
        T(L"g{i_1,i_2;a_1,a_2}:N-N-N t{a_1;i_1}:N-N-N t{a_2;i_2}:N-N-N"), x),
    x, "the differentiation variable names an external index of the function");
  // a free index that appears only as a protoindex is external, too
  X(T(L"w{;a_5<i_2>}:N-N-N v{a_5<i_2>;}:N-N-N f{i_1;a_1}:N-N-N "
      L"t{a_1;i_1}:N-N-N"),
    x, "the differentiation variable names an external index of the function");
  // a pair label of a leaf of x that is not summed, or summed over less than
  // x's label runs over
  for (const auto& [f, v] :
       {std::pair{L"Y{;i_1}:N-N-N W{;a_1<i_1>}:N-N-N k{a_1<i_1>;}:N-N-N",
                  L"k{e_2<i_2>;}:N-N-N"},
        std::pair{L"h{a_1<i_1>;a_1<i_1>}:N-N-N", L"h{e_2<i_2>;a_3<i_4>}:N-N-N"},
        std::pair{L"k{a_1<i_1,i_2>;a_3<i_1,i_2>}:N-N-N "
                  L"Z{a_3<i_1,i_2>;a_1<i_1,i_2>}:N-N-N",
                  L"k{a_2<i_5,i_6>;a_4<i_7,i_8>}:N-N-N"},
        std::pair{L"Y{;i_1}:N-N-N W{;a_1<i_1>}:N-N-N k{a_1<i_1>;}:N-N-N "
                  L"Z{i_1;}:N-N-N",
                  L"k{a_2<m_2>;}:N-N-N"}})
    X(T(f), T(v),
      "a protoindex label of a leaf of the differentiation variable must be "
      "summed over the space of the differentiation variable's label");
  // protoindex patterns the symmetry of x would not keep
  const Index o1(L"i_1"), o2(L"i_2");
  const Index a1(Index(L"a_1"), {o1, o2}, false),
      a2(Index(L"a_2"), {o1, o2}, false);
  X(E, ex<Tensor>(L"t", bra{a1, a2}, ket{o1, o2}, Symmetry::Antisymm),
    "ordered protoindices are not supported");
  // ordered lists that share some labels
  X(E,
    ex<Tensor>(L"x", bra{a1},
               ket{Index(Index(L"a_2"), {o2, Index(L"i_3")}, false)}),
    "ordered protoindices are not supported");
  X(E, T(L"r{a_1;i_1,i_2,i_3}:N-N-S"),
    "a column-symmetric differentiation variable with unequal ranks is not "
    "supported");
  // with at most one slot per side there is nothing to permute
  REQUIRE_THAT(sequant::deriv::test::differentiate(
                   T(L"e{;a_1}:N-N-S + e{i_1;}:N-N-S"), {T(L"e{;a_2}:N-N-S")}),
               EquivalentTo(L"δ{a_2;a_1}"));
  // the layout is checked against every equivalent form of x the leaf
  // matches: here the one with the bra slots exchanged
  X(T(L"W{i_1,i_2;a_1<i_1>,a_2<i_2>}:N-N-N "
      L"t{a_1<i_1>,a_2<i_2>;i_1,i_2}:A-N-S"),
    T(L"t{a_5<i_5>,a_6<i_6>;i_5,i_6}:A-N-S"),
    "a leaf's protoindices do not follow its slots as the differentiation "
    "variable's do");

  // what is accepted: a TensorPower of another tensor is a constant
  check_rule(ex<TensorPower>(T(L"D{i_1;a_1}:N-N-N"), rational(-1)) *
                 T(L"r{a_1;i_1}:N-N-N"),
             T(L"r{a_2;i_2}:N-N-N"),
             ex<TensorPower>(T(L"D{i_2;a_2}:N-N-N"), rational(-1)));
  // columns related only where both their bra and their ket spaces overlap
  check_rule(T(L"W{a_1,i_2;p_1,i_1}:N-N-N w{p_1,i_1;a_1,i_2}:N-N-S"),
             T(L"w{p_2,i_3;a_2,i_4}:N-N-S"), nullptr);
  REQUIRE_FALSE(
      differentiate(T(L"W{a_1,i_2;p_1,i_1}:N-N-N w{p_1,i_1;a_1,i_2}:N-N-S"),
                    T(L"w{p_2,i_3;a_2,i_4}:N-N-S"))
          ->is_zero());
  // the slots of x carry different pair labels, the leaf's one
  check_rule(T(L"W{;i_1}:N-N-N h{a_1<i_1>;a_1<i_1>}:N-N-N V{i_1;}:N-N-N"),
             T(L"h{e_2<i_2>;a_3<i_4>}:N-N-N"), nullptr);
  // neither the order of x's pair labels nor the name of a summed
  // index decides whether a pair label is renamed
  const auto R_nonzero = [&](const ExprPtr& f, const ExprPtr& x,
                             const ExprPtr& expected) {
    check_rule(f, x, expected);
    REQUIRE_FALSE(differentiate(f, x)->is_zero());
  };
  R_nonzero(T(L"W{;i_1}:N-N-N h{a_1<i_1>;a_1<i_1>}:N-N-N V{i_1;}:N-N-N"),
            T(L"h{e_2<i_2>;a_3<m_4>}:N-N-N"), nullptr);
  R_nonzero(T(L"W{;i_1}:N-N-N h{a_1<i_1>;a_1<i_1>}:N-N-N V{i_1;}:N-N-N"),
            T(L"h{e_2<m_2>;a_3<i_4>}:N-N-N"),
            T(L"W{;i_4}:N-N-N V{i_4;}:N-N-N δ{a_3<i_4>;e_2<m_2>} δ{i_4;m_2}"));
  R_nonzero(T(L"W{;i_2}:N-N-N h{a_1<i_2>;a_1<i_2>}:N-N-N V{i_2;}:N-N-N"),
            T(L"h{e_2<i_2>;a_3<m_4>}:N-N-N"), nullptr);
  // a protoindex label of an external index may stand in more than two slots,
  // as in this first derivative, which is differentiated again
  {
    const auto F =
        T(L"λ{i_1;a_5<i_1>}:N-N-N s{a_5<i_1>;a_6<i_1,i_2>}:N-N-N "
          L"t{a_6<i_1,i_2>;i_1,i_2}:N-N-N u{i_2;}:N-N-N");
    const auto x1 = T(L"s{a_51<i_51>;a_52<i_52,i_53>}:N-N-N");
    const auto first = differentiate(F, x1);
    for (const auto& x2 :
         {T(L"u{i_71;}:N-N-N"), T(L"λ{i_71;a_71<i_71>}:N-N-N")}) {
      R_nonzero(first, x2, nullptr);
      REQUIRE_THAT(sequant::deriv::test::differentiate(F, {x1, x2}),
                   EquivalentTo(differentiate(first, x2)));
    }
  }
  // bra and ket with different pair labels, bra-ket symmetric: the exchanged
  // element is written the other way: the term of the adjoint
  check_rule(T(L"Y{;i_3,i_4}:N-N-N W{a_3<i_3>;a_4<i_4>}:N-N-N "
               L"h{a_4<i_4>;a_3<i_3>}:N-S-N Z{i_3,i_4;}:N-N-N"),
             T(L"h{a_5<i_5>;a_6<i_6>}:N-S-N"), nullptr,
             sequant::deriv::test::Data{.real = {L"h"}});
  REQUIRE_FALSE(
      differentiate(T(L"Y{;i_3,i_4}:N-N-N W{a_3<i_3>;a_4<i_4>}:N-N-N "
                      L"h{a_4<i_4>;a_3<i_3>}:N-S-N Z{i_3,i_4;}:N-N-N"),
                    T(L"h{a_5<i_5>;a_6<i_6>}:N-S-N"))
          ->is_zero());
}

TEST_CASE("deriv/rules/powers-and-definitions", "[deriv][rules]") {
  using sequant::deriv::test::compare_tangents;
  using sequant::deriv::test::differentiate;
  using sequant::deriv::test::require_same;
  auto T = [](std::wstring_view s) { return deserialize(s); };
  const auto P = [&](std::wstring_view s, int e) {
    return pow(T(s), rational(e));
  };
  // an elementwise derivative is a Hadamard product: its free indices stand
  // in two slots, which core's strict bra-ket check rejects
  auto ctx = get_default_context();
  ctx.set(AssertStrictBraKetSymmetry::No);
  const auto scope = set_scoped_default_context(ctx);
  // the head d{i;a} of a definition, nonsymmetric
  const auto d = [](std::wstring_view i, std::wstring_view a) {
    return Tensor(L"d", bra{i}, ket{a}, Symmetry::Nonsymm);
  };
  // d{i;a} = e{;a} - e{i;}, a broadcast sum
  const container::svector<ResultExpr> defs{
      ResultExpr(d(L"i_9", L"a_9"), T(L"e{;a_9}:N-N-S - e{i_9;}:N-N-S"))};

  SECTION("power rule") {
    // elementwise: d(X^e)/dX = e X^(e-1), at the element of x; checked
    // against the evaluator, as check_rule() does, but for the slot counts of
    // a Hadamard product
    const auto R = [](const ExprPtr& f, const ExprPtr& x,
                      const ExprPtr& expected) {
      const auto r = differentiate(f, {x});
      if (expected) REQUIRE_THAT(r, EquivalentTo(expected));
      const auto c = compare_tangents(f, r, x, {}, {.count = 256, .seed = 1});
      INFO(c.difference);
      REQUIRE(c.difference.empty());
      REQUIRE(c.nonzero != 0);
    };
    R(P(L"X{i_1;a_1}:N-N-N", -1) * T(L"r{a_1;i_1}:N-N-N"),
      T(L"X{i_2;a_2}:N-N-N"),
      ex<Constant>(-1) * P(L"X{i_2;a_2}:N-N-N", -2) * T(L"r{a_2;i_2}:N-N-N"));
    R(P(L"X{i_1;a_1}:N-N-N", 3) * T(L"r{a_1;i_1}:N-N-N"),
      T(L"X{i_2;a_2}:N-N-N"),
      ex<Constant>(3) * P(L"X{i_2;a_2}:N-N-N", 2) * T(L"r{a_2;i_2}:N-N-N"));
    // an antisymmetric base: the equivalent forms of x are summed by Â
    R(P(L"t{a_1,a_2;i_1,i_2}:A-N-S", 2) * T(L"r{i_1,i_2;a_1,a_2}:N-N-N"),
      T(L"t{a_3,a_4;i_3,i_4}:A-N-S"), nullptr);
    // a free index of the function stays free in the second derivative,
    // where the first holds it in more than one slot
    REQUIRE_THAT(
        differentiate(P(L"t{a_1;i_1}:N-N-N", 3),
                      {T(L"t{a_3;i_3}:N-N-N"), T(L"t{a_4;i_4}:N-N-N")}),
        EquivalentTo(L"6 t{a_1;i_1}:N-N-N δ{a_1;a_3}:N-S-S δ{i_3;i_1}:N-S-S "
                     L"δ{a_1;a_4}:N-S-S δ{i_4;i_1}:N-S-S"));
    REQUIRE_THAT(
        differentiate(T(L"D{a_1;i_1}:N-N-N"),
                      {T(L"e{a_3;}:N-N-N"), T(L"t{a_4;i_4}:N-N-N")},
                      {ResultExpr(T(L"D{a_9;i_9}:N-N-N")->as<Tensor>(),
                                  T(L"e{a_9;}:N-N-N t{a_9;i_9}:N-N-N"))}),
        EquivalentTo(L"δ{a_1;a_3}:N-S-S δ{a_1;a_4}:N-S-S δ{i_4;i_1}:N-S-S"));
  }

  SECTION("chain rule through a definition") {
    // a leaf defined alone: as the expression substituted for it
    const auto x = T(L"X{a_1;i_1}:N-N-N");
    require_same(
        differentiate(x * T(L"d{i_1;a_1}:N-N-N"), {T(L"e{;a_2}:N-N-S")}, defs),
        differentiate(x * T(L"e{;a_1}:N-N-S - e{i_1;}:N-N-S"),
                      {T(L"e{;a_2}:N-N-S")}),
        {Index(L"a_2")}, {});
    // under a TensorPower: e d^(e-1) times the derivative of the definition
    REQUIRE_THAT(differentiate(x * P(L"d{i_1;a_1}:N-N-N", -1),
                               {T(L"e{;a_2}:N-N-S")}, defs),
                 EquivalentTo(ex<Constant>(-1) * T(L"X{a_2;i_1}:N-N-N") *
                              P(L"d{i_1;a_2}:N-N-N", -2)));
    REQUIRE_THAT(
        differentiate(x * P(L"d{i_1;a_1}:N-N-N", -1), {T(L"e{i_2;}:N-N-S")},
                      defs),
        EquivalentTo(T(L"X{a_1;i_2}:N-N-N") * P(L"d{i_2;a_1}:N-N-N", -2)));
    // the leaf's own tensor is not reached through the definition
    REQUIRE_THAT(differentiate(x * P(L"d{i_1;a_1}:N-N-N", -1),
                               {T(L"X{a_2;i_2}:N-N-N")}, defs),
                 EquivalentTo(P(L"d{i_2;a_2}:N-N-N", -1)));
    // without the definition, d is a constant
    REQUIRE(differentiate(x * P(L"d{i_1;a_1}:N-N-N", -1), {T(L"e{;a_2}:N-N-S")})
                ->is_zero());
    // definitions nest: c{i;a} = s d{i;a}, by the Variable s through both
    const container::svector<ResultExpr> nested{
        defs.front(),
        ResultExpr(Tensor(L"c", bra{L"i_8"}, ket{L"a_8"}, Symmetry::Nonsymm),
                   ex<Variable>(L"s") * T(L"d{i_8;a_8}:N-N-N"))};
    REQUIRE_THAT(differentiate(x * P(L"c{i_1;a_1}:N-N-N", 2),
                               {T(L"e{;a_2}:N-N-S")}, nested),
                 EquivalentTo(ex<Constant>(2) * T(L"X{a_2;i_1}:N-N-N") *
                              T(L"c{i_1;a_2}:N-N-N") * ex<Variable>(L"s")));
    REQUIRE_THAT(
        differentiate(x * T(L"c{i_1;a_1}:N-N-N"), {ex<Variable>(L"s")}, nested),
        EquivalentTo(x * T(L"d{i_1;a_1}:N-N-N")));
  }

  SECTION("the summed indices of a nested definition") {
    // A = B, B{i;a} = g{i;a} c{a_7;i_7} d{i_7;a_7}: the summed indices of B
    // are named apart from those of the term that holds A, whatever temporary
    // indices that term is written with
    const ResultExpr A(
        Tensor(L"A", bra{L"i_9"}, ket{L"a_9"}, Symmetry::Nonsymm),
        T(L"B{i_9;a_9}:N-N-N"));
    const ResultExpr B(
        Tensor(L"B", bra{L"i_8"}, ket{L"a_8"}, Symmetry::Nonsymm),
        T(L"g{i_8;a_8}:N-N-N c{a_7;i_7}:N-N-N d{i_7;a_7}:N-N-N"));
    const auto ibr = get_default_context().index_basis_registry();
    for (int skip = 0; skip != 40; ++skip) {
      Index::reset_tmp_index();
      for (int k = 0; k != skip; ++k)
        (void)Index::make_tmp_index(ibr->retrieve(L"a"));
      const auto i = Index::make_tmp_index(ibr->retrieve(L"i"));
      const auto a = Index::make_tmp_index(ibr->retrieve(L"a"));
      const auto E = T(L"A{i_1;a_1}:N-N-N X{a_1;i_1}:N-N-N") *
                     ex<Tensor>(L"w", bra{a}, ket{i}, Symmetry::Nonsymm) *
                     ex<Tensor>(L"v", bra{i}, ket{a}, Symmetry::Nonsymm);
      Index::reset_tmp_index();
      const auto r = differentiate(E, {T(L"g{i_2;a_2}:N-N-N")}, {A, B});
      for (const auto& [index, count] : get_used_indices_with_counts(r))
        REQUIRE(count.nonproto() <= 2);
      REQUIRE_THAT(r, EquivalentTo(L"X{a_2;i_2}:N-N-N c{a_3;i_3}:N-N-N "
                                   L"d{i_3;a_3}:N-N-N w{a_4;i_4}:N-N-N "
                                   L"v{i_4;a_4}:N-N-N"));
    }
  }

  SECTION("the adjoint of a tensor with a definition") {
    // c{i;a} = z t{a;i}, so c⁺{a;i} = z^* t⁺{i;a}
    const auto z = ex<Variable>(L"z");
    const ResultExpr def(T(L"c{i_9;a_9}:N-N-N")->as<Tensor>(),
                         z * T(L"t{a_9;i_9}:N-N-N"));
    const auto w = T(L"w{i_1;a_1}:N-N-N");
    const auto F = adjoint(T(L"c{i_1;a_1}:N-N-N")) * w;
    const auto t = T(L"t{a_2;i_2}:N-N-N");
    const auto t_adjoint = adjoint(t);
    // t and t⁺, z and z^* are independent
    REQUIRE_THAT(differentiate(F, {t_adjoint}, {def}),
                 EquivalentTo(adjoint(z) * T(L"w{i_2;a_2}:N-N-N")));
    REQUIRE(differentiate(F, {t}, {def})->is_zero());
    REQUIRE_THAT(differentiate(F, {adjoint(z)}, {def}),
                 EquivalentTo(adjoint(T(L"t{a_1;i_1}:N-N-N")) * w));
    REQUIRE(differentiate(F, {z}, {def})->is_zero());
    // as with the definition written in
    REQUIRE_THAT(
        differentiate(F, {t_adjoint}, {def}),
        EquivalentTo(differentiate(
            adjoint(z) * adjoint(T(L"t{a_1;i_1}:N-N-N")) * w, {t_adjoint})));
    // a definition of the adjoint that is given is the one used
    REQUIRE_THAT(
        differentiate(
            F, {t_adjoint},
            {def,
             ResultExpr(adjoint(T(L"c{i_9;a_9}:N-N-N"))->as<Tensor>(),
                        ex<Constant>(3) * adjoint(T(L"t{a_9;i_9}:N-N-N")))}),
        EquivalentTo(L"3 w{i_2;a_2}:N-N-N"));
    // the adjoint of the head is no differentiation variable either
    REQUIRE_THROWS_WITH(
        differentiate(F, {adjoint(T(L"c{i_2;a_2}:N-N-N"))}, {def}),
        "deriv::differentiate: a definition's head has the label of the "
        "differentiation variable or of its adjoint");
    // a symmetrizer of the definition is that of its adjoint: as for
    // R W by g, with the slots of W those of the adjoint
    {
      const ResultExpr R(
          T(L"R{a_8,a_9;i_8,i_9}:A-N-S")->as<Tensor>(),
          T(L"Â{i_8,i_9;a_8,a_9}:A-N-S g{a_8,a_9;i_8,i_9}:N-N-N"));
      REQUIRE_THAT(
          differentiate(T(L"R{a_1,a_2;i_1,i_2}:A-N-S W{i_1,i_2;a_1,a_2}:N-N-N"),
                        {T(L"g{a_3,a_4;i_3,i_4}:N-N-N")}, {R}),
          EquivalentTo(L"Â{i_3,i_4;a_3,a_4}:A-N-S W{i_3,i_4;a_3,a_4}:N-N-N"));
      REQUIRE_THAT(
          differentiate(adjoint(T(L"R{a_1,a_2;i_1,i_2}:A-N-S")) *
                            T(L"W{a_1,a_2;i_1,i_2}:N-N-N"),
                        {adjoint(T(L"g{a_3,a_4;i_3,i_4}:N-N-N"))}, {R}),
          EquivalentTo(L"Â{i_3,i_4;a_3,a_4}:A-N-S W{a_3,a_4;i_3,i_4}:N-N-N"));
    }
    // t⁺ holds the elements of a real t
    const auto resetter = real_spaces();
    REQUIRE_THAT(
        differentiate(adjoint(T(L"c{i_1;a_1}:N-N-N")) * T(L"w{i_1;a_1}:N-N-N"),
                      {T(L"t{a_2;i_2}:N-N-N")},
                      {ResultExpr(T(L"c{i_9;a_9}:N-N-N")->as<Tensor>(),
                                  T(L"t{a_9;i_9}:N-N-N"))}),
        EquivalentTo(L"w{i_2;a_2}:N-N-N"));
  }

  SECTION("definitions written like the function") {
    const auto E = T(L"X{a_1;i_1}:N-N-N") * P(L"d{i_1;a_1}:N-N-N", -1);
    const auto expected =
        ex<Constant>(-1) * T(L"X{a_2;i_1}:N-N-N") * P(L"d{i_1;a_2}:N-N-N", -2);
    // the head named like the differentiation variable: its names are dummies
    REQUIRE_THAT(
        differentiate(E, {T(L"e{;a_2}:N-N-S")},
                      {ResultExpr(d(L"i_2", L"a_2"),
                                  T(L"e{;a_2}:N-N-S - e{i_2;}:N-N-S"))}),
        EquivalentTo(expected));
    // an expression that is not expanded
    auto twice = ex<Product>(ExprPtrList{});
    twice->as<Product>().append(2, T(L"e{;a_9}:N-N-S - e{i_9;}:N-N-S"),
                                Product::Flatten::No);
    REQUIRE_THAT(differentiate(E, {T(L"e{;a_2}:N-N-S")},
                               {ResultExpr(d(L"i_9", L"a_9"), twice)}),
                 EquivalentTo(ex<Constant>(2) * expected));
    // a summed index of the expression whose protoindex is a slot of the head
    REQUIRE_THAT(
        differentiate(
            T(L"X{a_1;i_1}:N-N-N d{i_1;a_1}:N-N-N"), {ex<Variable>(L"s")},
            {ResultExpr(d(L"i_9", L"a_9"),
                        T(L"s h{i_9;a_8<i_9>}:N-N-N k{a_8<i_9>;a_9}:N-N-N"))}),
        EquivalentTo(T(L"X{a_1;i_1}:N-N-N h{i_1;a_8<i_1>}:N-N-N "
                       L"k{a_8<i_1>;a_1}:N-N-N")));
  }

  SECTION("rejected definitions") {
    REQUIRE_THROWS_WITH(
        differentiate(T(L"X{a_1<i_1>;i_1}:N-N-N Z{i_1;}:N-N-N") *
                          P(L"d{i_1;a_1<i_1>}:N-N-N", -1),
                      {T(L"e{;a_2<i_2>}:N-N-S")}, defs),
        "deriv::differentiate: a leaf with a definition has protoindices");
    const auto E = T(L"X{a_1;i_1}:N-N-N") * P(L"d{i_1;a_1}:N-N-N", -1);
    const auto e = T(L"e{;a_2}:N-N-S");
    const auto rejects = [&](const container::svector<ResultExpr>& defs,
                             std::string text) {
      REQUIRE_THROWS_WITH(differentiate(E, {e}, defs),
                          "deriv::differentiate: " + text);
    };
    rejects({ResultExpr(d(L"i_9", L"a_9"), T(L"e{;a_9}:N-N-S")),
             ResultExpr(d(L"i_8", L"a_8"), T(L"e{i_8;}:N-N-S"))},
            "two definitions have one head");
    rejects(
        {ResultExpr(d(L"i_9", L"a_9"), T(L"c{i_9;a_9}:N-N-N")),
         ResultExpr(Tensor(L"c", bra{L"i_8"}, ket{L"a_8"}, Symmetry::Nonsymm),
                    T(L"d{i_8;a_8}:N-N-N"))},
        "a definition depends on itself");
    rejects(
        {ResultExpr(Tensor(L"e", bra{}, ket{L"a_9"}, Symmetry::Nonsymm),
                    T(L"d{i_9;a_9}:N-N-N"))},
        "a definition's head has the label of the differentiation variable or "
        "of its adjoint");
    rejects({ResultExpr(Variable(L"z"), T(L"e{;a_9}:N-N-S"))},
            "a definition's head is not a labeled tensor with indices");
    rejects(
        {ResultExpr(Tensor(L"d", bra{L"i_9"}, ket{L"i_9"}, Symmetry::Nonsymm),
                    T(L"e{i_9;}:N-N-S"))},
        "a definition's head repeats an index");
    rejects({ResultExpr(d(L"i_9", L"a_9"), T(L"e{;a_8}:N-N-S"))},
            "a definition's expression has a free index its head lacks");
    rejects({ResultExpr(d(L"i_9", L"a_9"), T(L"d{i_9;a_9}:N-N-N"))},
            "a definition depends on itself");
    rejects({ResultExpr(T(L"d{i_9;a_9<i_9>}:N-N-N")->as<Tensor>(),
                        T(L"e{i_9;}:N-N-S"))},
            "a definition's head has protoindices");
    rejects({ResultExpr(d(L"i_9", L"a_9"), mbpt::op::H(1))},
            "a definition holds operators");
    // a head without a label, as a derivative has, wherever it stands
    const auto unlabeled = sequant::deriv::differentiate(
        ResultExpr(Tensor(L"c", bra{L"i_7"}, ket{L"a_7"}, Symmetry::Nonsymm),
                   T(L"e{;a_7}:N-N-S")),
        {ex<Variable>(L"s")});
    REQUIRE_FALSE(unlabeled.has_label());
    const ResultExpr labeled(d(L"i_9", L"a_9"), T(L"e{;a_9}:N-N-S"));
    for (const auto& list :
         {container::svector<ResultExpr>{labeled, unlabeled},
          container::svector<ResultExpr>{unlabeled, labeled}})
      rejects(list, "a definition's head is not a labeled tensor with indices");
  }

  SECTION("a definition holds for the block of its head") {
    const container::svector<ResultExpr> f_def{
        ResultExpr(d(L"i_9", L"a_9"), T(L"f{i_9;a_9}:N-N-N"))};
    const auto x = T(L"f{i_3;a_3}:N-N-N");
    for (const auto* E : {L"w{p_2;p_1}:N-N-N d{p_1;p_2}:N-N-N",
                          L"w{i_1;a_1}:N-N-N d{a_1;i_1}:N-N-N"})
      REQUIRE_THROWS_WITH(
          differentiate(T(E), {x}, f_def),
          Catch::Matchers::ContainsSubstring(
              "deriv::differentiate: a leaf with a definition has a slot "
              "outside the basis of the slot of the definition's head"));
  }

  SECTION("a head index in several slots of the definition") {
    // the slots of the leaf are external in the definition's expression,
    // also where one stands in several slots: as a protoindex of a leaf of
    // the variable it is then not summed, which is rejected whatever the
    // function
    const auto x = T(L"t{a_3<i_4>;i_3}:N-N-N");
    const container::svector<ResultExpr> D{ResultExpr(
        Tensor(L"D", bra{L"i_9"}, ket{}, Symmetry::Nonsymm),
        T(L"t{a_1<i_9>;i_1}:N-N-N w{i_1;a_1<i_9>}:N-N-N c{i_9;}:N-N-N "
          L"d{i_9;}:N-N-N"))};
    for (const auto* E : {L"u{;i_5}:N-N-N D{i_5;}:N-N-N", L"D{i_5;}:N-N-N"})
      REQUIRE_THROWS_WITH(
          differentiate(T(E), {x}, D),
          Catch::Matchers::ContainsSubstring(
              "deriv::differentiate: a protoindex label of a leaf of the "
              "differentiation variable must be summed"));
  }
}

TEST_CASE("deriv/rules/hadamard", "[deriv][rules]") {
  using sequant::deriv::test::differentiate;
  using sequant::deriv::test::group_order;
  using sequant::deriv::test::require_same;
  auto T = [](std::wstring_view s) { return deserialize(s); };
  auto ctx = get_default_context();
  ctx.set(AssertStrictBraKetSymmetry::No);
  const auto scope = set_scoped_default_context(ctx);
  // f homogeneous of @p degree in x, every index summed:
  // Euler's identity, r = differentiate(f, x) contracted with x is degree times
  // f times the number of operations of x; the evaluator reads an index in
  // three slots as free, so the arrays are compared with their free labels
  // given (none)
  const auto R = [&](const ExprPtr& f, const ExprPtr& x,
                     const ExprPtr& expected, int degree = 1) {
    const auto r = differentiate(f, {x});
    if (expected) REQUIRE_THAT(r, EquivalentTo(expected));
    require_same(r * x,
                 ex<Constant>(degree * static_cast<int>(group_order(x))) * f,
                 {}, {});
  };
  // an index in three slots is summed: a Hadamard product under a contraction
  R(T(L"B{a_1;i_1;i_3}:N-N-N C{i_1;a_1;i_3}:N-N-N D{;;i_3}:N-N-N"),
    T(L"B{a_2;i_2;i_4}:N-N-N"), T(L"C{i_2;a_2;i_4}:N-N-N D{;;i_4}:N-N-N"));
  // the shape of a perturbative correction, L ⊙ D⁻² · R, every index summed
  // over three slots (nonsymmetric: the evaluator applies no symmetrizer to
  // a Hadamard product)
  R(T(L"L{i_1,i_2;a_1,a_2}:N-N-N R{a_1,a_2;i_1,i_2}:N-N-N") *
        pow(T(L"D{i_1,i_2;a_1,a_2}:N-N-N"), -2),
    T(L"R{a_3,a_4;i_3,i_4}:N-N-N"),
    T(L"L{i_3,i_4;a_3,a_4}:N-N-N") * pow(T(L"D{i_3,i_4;a_3,a_4}:N-N-N"), -2));
  R(T(L"L{i_1,i_2;a_1,a_2}:N-N-N R{a_1,a_2;i_1,i_2}:N-N-N") *
        pow(T(L"D{i_1,i_2;a_1,a_2}:N-N-N"), -2),
    T(L"D{i_3,i_4;a_3,a_4}:N-N-N"),
    ex<Constant>(-2) * T(L"L{i_3,i_4;a_3,a_4}:N-N-N R{a_3,a_4;i_3,i_4}:N-N-N") *
        pow(T(L"D{i_3,i_4;a_3,a_4}:N-N-N"), -3),
    -2);
  // antisymmetric: the equivalent forms of x are summed by Â
  REQUIRE_THAT(
      differentiate(T(L"L{i_1,i_2;a_1,a_2}:A-S-S R{a_1,a_2;i_1,i_2}:A-S-S") *
                        pow(T(L"D{i_1,i_2;a_1,a_2}:N-N-N"), -2),
                    {T(L"R{a_3,a_4;i_3,i_4}:A-S-S")}),
      EquivalentTo(ex<Constant>(4) * T(L"Â{a_3,a_4;i_3,i_4}:A-N-S") *
                   T(L"L{i_3,i_4;a_3,a_4}:A-S-S") *
                   pow(T(L"D{i_3,i_4;a_3,a_4}:N-N-N"), -2)));
  // a residual under Â whose indices stand in two other slots each: they are
  // its external indices, kept with Kronecker deltas
  REQUIRE_THAT(
      differentiate(T(L"Â{i_1,i_2;a_1,a_2}:A-N-S t{a_1,a_2;i_1,i_2}:A-S-S") *
                        pow(T(L"D{i_1,i_2;a_1,a_2}:N-N-N"), -1),
                    {T(L"t{a_3,a_4;i_3,i_4}:A-S-S")}),
      EquivalentTo(ex<Constant>(4) * T(L"Â{a_3,a_4;i_3,i_4}:A-N-S") *
                   T(L"Â{i_1,i_2;a_1,a_2}:A-N-S") *
                   pow(T(L"D{i_1,i_2;a_1,a_2}:N-N-N"), -1) *
                   T(L"δ{i_1;i_3}:N-S-S δ{i_2;i_4}:N-S-S "
                     L"δ{a_3;a_1}:N-S-S δ{a_4;a_2}:N-S-S")));
  // the indices of the differentiation variable stay free in a second
  // derivative, though the
  // first holds them in two slots
  const auto f = pow(T(L"X{i_1;a_1}:N-N-N"), -1) * T(L"r{a_1;i_1}:N-N-N");
  REQUIRE_THAT(
      differentiate(f, {T(L"X{i_2;a_2}:N-N-N"), T(L"X{i_3;a_3}:N-N-N")}),
      EquivalentTo(ex<Constant>(2) * pow(T(L"X{i_2;a_2}:N-N-N"), -3) *
                   T(L"r{a_2;i_2}:N-N-N") * T(L"δ{i_2;i_3}:N-S-S") *
                   T(L"δ{a_3;a_2}:N-S-S")));
  REQUIRE_THAT(
      differentiate(f, {T(L"r{a_2;i_2}:N-N-N"), T(L"X{i_3;a_3}:N-N-N")}),
      EquivalentTo(ex<Constant>(-1) * pow(T(L"X{i_2;a_2}:N-N-N"), -2) *
                   T(L"δ{i_2;i_3}:N-S-S") * T(L"δ{a_3;a_2}:N-S-S")));
  // a separate call is not the same: the first derivative holds the indices
  // of R{a_2;i_2} in two slots, which the second call reads as summed
  const auto g = T(L"L{i_1;a_1}:N-N-N R{a_1;i_1}:N-N-N D{i_1;a_1}:N-N-N");
  const auto r = T(L"R{a_2;i_2}:N-N-N"), l = T(L"L{i_3;a_3}:N-N-N");
  const auto one_call = differentiate(g, {r, l});
  REQUIRE_THAT(one_call, EquivalentTo(L"D{i_2;a_2}:N-N-N δ{i_2;i_3}:N-S-S "
                                      L"δ{a_3;a_2}:N-S-S"));
  REQUIRE_THAT(differentiate(differentiate(g, {r}), {l}),
               EquivalentTo(L"D{i_3;a_3}:N-N-N"));
  // the numerical check takes one differentiation variable, so the one call is
  // checked against the other order of its mixed partials, and the separate
  // call by the numerical check
  require_same(one_call, differentiate(g, {l, r}),
               {Index(L"i_2"), Index(L"a_2"), Index(L"i_3"), Index(L"a_3")},
               {});
  sequant::deriv::test::check_rule(differentiate(g, {r}), l,
                                   T(L"D{i_3;a_3}:N-N-N"));
  // told that the indices of R{a_2;i_2} are free, the separate call gives the
  // result of the one call
  REQUIRE_THAT(differentiate(differentiate(g, {r}), {l}, {},
                             {Index(L"a_2"), Index(L"i_2")}),
               EquivalentTo(one_call));

  SECTION("the free indices of the function are those of its result") {
    const auto D = [](const ResultExpr& E,
                      const container::svector<ExprPtr>& diff_vars) {
      return sequant::deriv::differentiate(E, diff_vars);
    };
    using Indices = ResultExpr::IndexContainer;
    // an amplitude, t = g ⊙ D⁻¹: its indices stand in two slots. A result
    // without them reads them as summed
    const auto t = T(L"g{a_1;i_1}:N-N-N") * pow(T(L"D{a_1;i_1}:N-N-N"), -1);
    const auto x = T(L"g{a_2;i_2}:N-N-N");
    REQUIRE_THAT(D(ResultExpr(Variable(L"E"), t), {x}).expression(),
                 EquivalentTo(pow(T(L"D{a_2;i_2}:N-N-N"), -1)));
    // a result with them keeps them, with Kronecker deltas
    const auto expected = pow(T(L"D{a_1;i_1}:N-N-N"), -1) *
                          T(L"δ{a_1;a_2}:N-S-S δ{i_2;i_1}:N-S-S");
    const ResultExpr named(
        Tensor(L"t", bra{L"a_1"}, ket{L"i_1"}, Symmetry::Nonsymm), t);
    const auto by_x = D(named, {x});
    REQUIRE_THAT(by_x.expression(), EquivalentTo(expected));
    // the slots of the derivative: those of the function, then the ket slots
    // of x in the bra and its bra slots in the ket; no label
    REQUIRE(by_x.bra() == Indices{Index(L"a_1"), Index(L"i_2")});
    REQUIRE(by_x.ket() == Indices{Index(L"i_1"), Index(L"a_2")});
    REQUIRE(by_x.aux().empty());
    REQUIRE_FALSE(by_x.has_label());
    REQUIRE_FALSE(by_x.slot_variances().specified());
    // also in the later derivatives of one call
    const auto y = T(L"D{a_3;i_3}:N-N-N");
    const auto by_xy = D(named, {x, y});
    REQUIRE_THAT(
        by_xy.expression(),
        EquivalentTo(ex<Constant>(-1) * pow(T(L"D{a_1;i_1}:N-N-N"), -2) *
                     T(L"δ{a_1;a_2}:N-S-S δ{i_2;i_1}:N-S-S "
                       L"δ{a_1;a_3}:N-S-S δ{i_3;i_1}:N-S-S")));
    REQUIRE(by_xy.bra() ==
            Indices{Index(L"a_1"), Index(L"i_2"), Index(L"i_3")});
    REQUIRE(by_xy.ket() ==
            Indices{Index(L"i_1"), Index(L"a_2"), Index(L"a_3")});
    // a derivative is a function: the separate calls are the one call
    const auto by_x_then_y = D(by_x, {y});
    REQUIRE_THAT(by_x_then_y.expression(), EquivalentTo(by_xy.expression()));
    REQUIRE(ResultExpr::ResultCmp{}(by_x_then_y, by_xy));
    // the two orders of the mixed partials are one array over the six free
    // labels
    require_same(by_xy.expression(), D(named, {y, x}).expression(),
                 {Index(L"a_1"), Index(L"i_1"), Index(L"a_2"), Index(L"i_2"),
                  Index(L"a_3"), Index(L"i_3")},
                 {});
    // a sum with a term that holds them in one slot each
    const ResultExpr sum(
        Tensor(L"t", bra{L"a_1"}, ket{L"i_1"}, Symmetry::Nonsymm),
        T(L"f{a_1;i_1}:N-N-N") + t);
    REQUIRE_THAT(D(D(sum, {x}), {y}).expression(),
                 EquivalentTo(D(sum, {x, y}).expression()));
    REQUIRE_THAT(D(sum, {x, y}).expression(), EquivalentTo(by_xy.expression()));
    // a slot of x enters with the opposite variance
    const auto dual =
        D(ResultExpr(Variable(L"E"), T(L"f{i_1;a_1}:N-N-N t{˅a_1;i_1}:N-N-N")),
          {T(L"t{˅a_2;i_2}:N-N-N")});
    REQUIRE(dual.ket() == Indices{Index(L"a_2")});
    REQUIRE(dual.slot_variances() ==
            SlotVariances{.ket = {SlotVariance::Contravariant}});
    // a scalar differentiation variable adds no slot: the symmetries of the
    // function stay, a tensor one leaves none
    const ResultExpr antisymmetric(
        Tensor(L"R", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"},
               Symmetry::Antisymm),
        T(L"z v{a_1,a_2;i_1,i_2}:A-N-S"));
    const auto by_z = D(antisymmetric, {ex<Variable>(L"z")});
    REQUIRE(by_z.symmetry() == Symmetry::Antisymm);
    REQUIRE(by_z.bra() == antisymmetric.bra());
    REQUIRE(by_z.ket() == antisymmetric.ket());
    REQUIRE_FALSE(by_z.has_label());
    REQUIRE(D(antisymmetric, {T(L"u{a_5;i_5}:N-N-N")}).symmetry() ==
            Symmetry::Nonsymm);
    // no differentiation variable: the function as it is, unchecked
    const ResultExpr unchecked(Variable(L"E"), T(L"r{a_1;i_1}:N-N-N"));
    REQUIRE_THAT(D(unchecked, {}).expression(),
                 EquivalentTo(L"r{a_1;i_1}:N-N-N"));
    REQUIRE(D(unchecked, {}).label() == L"E");
    // an open hyperindex in three slots
    const auto thc =
        T(L"X{i_1;;a_5}:N-N-N Y{a_1;;a_5}:N-N-N t{a_1;i_1}:N-N-N "
          L"Z{;;a_5}:N-N-N");
    const auto z = T(L"Z{;;a_6}:N-N-N");
    REQUIRE_THAT(D(ResultExpr(Variable(L"E"), thc), {z}).expression(),
                 EquivalentTo(L"X{i_1;;a_6}:N-N-N Y{a_1;;a_6}:N-N-N "
                              L"t{a_1;i_1}:N-N-N"));
    const auto open =
        D(ResultExpr(Tensor(L"I", bra{}, ket{}, aux{L"a_5"}, Symmetry::Nonsymm),
                     thc),
          {z});
    REQUIRE_THAT(
        open.expression(),
        EquivalentTo(L"X{i_1;;a_5}:N-N-N Y{a_1;;a_5}:N-N-N t{a_1;i_1}:N-N-N "
                     L"δ{a_5;a_6}:N-S-S"));
    REQUIRE(open.aux() == Indices{Index(L"a_5"), Index(L"a_6")});
    // a scalar result has no free index
    REQUIRE_THAT(D(ResultExpr(Variable(L"E"), g), {r}).expression(),
                 EquivalentTo(differentiate(g, {r})));
    REQUIRE_THROWS_WITH(D(unchecked, {r}),
                        Catch::Matchers::ContainsSubstring(
                            "the function has a free index its result lacks"));
    REQUIRE_THROWS_WITH(
        D(ResultExpr(Tensor(L"t", bra{L"a_1"}, ket{}, Symmetry::Nonsymm),
                     T(L"g{a_1;i_1}:N-N-N")),
          {x}),
        Catch::Matchers::ContainsSubstring(
            "the function has a free index its result lacks"));
    // x under the name of a free index, also of one that no term holds: of
    // a derivative that is zero, of a function that does not depend on x,
    // and of a broadcast scalar
    const auto names_external = Catch::Matchers::ContainsSubstring(
        "the differentiation variable names an external index of the "
        "function");
    const ResultExpr no_x(Variable(L"E"),
                          T(L"f{i_1;a_1}:N-N-N u{a_1;i_1}:N-N-N"));
    REQUIRE(D(no_x, {x}).expression()->is_zero());
    REQUIRE_THROWS_WITH(D(D(no_x, {x}), {x}), names_external);
    REQUIRE_THROWS_WITH(D(no_x, {x, x}), names_external);
    REQUIRE_THROWS_WITH(
        D(ResultExpr(Tensor(L"R", bra{L"a_2"}, ket{L"i_2"}, Symmetry::Nonsymm),
                     ex<Variable>(L"z")),
          {x}),
        names_external);
    // a result without an expression
    REQUIRE_THROWS_WITH(D(ResultExpr(Variable(L"E"), nullptr), {x}),
                        Catch::Matchers::ContainsSubstring(
                            "deriv::differentiate: null argument"));
  }
}

TEST_CASE("deriv/rules/open-shell", "[deriv][rules]") {
  using sequant::deriv::test::check_rule;
  const auto differentiate = [](const ExprPtr& E, const ExprPtr& x) {
    return sequant::deriv::test::differentiate(E, {x});
  };
  auto T = [](std::wstring_view s) { return deserialize(s); };
  // spin blocks of one label declare different symmetries; a block whose
  // spins are not those of x is a constant (the numerical check alone
  // decides, and the result is not zero)
  const auto same = T(L"t{a↑3,a↑4;i↑3,i↑4}:A-N-S"),
             opposite = T(L"t{a↑3,a↓4;i↑3,i↓4}:N-N-S");
  const auto R_nonzero = [&](const ExprPtr& f, const ExprPtr& x) {
    check_rule(f, x, nullptr);
    REQUIRE_FALSE(differentiate(f, x)->is_zero());
  };
  for (const auto& x : {same, opposite})
    R_nonzero(T(L"1/4 g{i↑1,i↑2;a↑1,a↑2}:A-N-S t{a↑1,a↑2;i↑1,i↑2}:A-N-S + "
                L"g{i↑1,i↓1;a↑1,a↓1}:N-N-S t{a↑1,a↓1;i↑1,i↓1}:N-N-S"),
              x);
  // the spin-orbital CCSD energy, open-shell spin-traced
  auto context = get_default_context();
  context.set(CanonicalizeOptions{.method = CanonicalizationMethod::Complete});
  const auto scope = set_scoped_default_context(context);
  const auto energy = mbpt::open_shell_CC_spintrace(deserialize(
      L"f{i_1;a_1} t{a_1;i_1} + 1/4 g{i_1,i_2;a_1,a_2} t{a_1,a_2;i_1,i_2} + "
      L"1/2 g{i_1,i_2;a_1,a_2} t{a_1;i_1} t{a_2;i_2}",
      {.def_perm_symm = Symmetry::Antisymm}));
  REQUIRE(energy.size() == 1);
  for (const auto& x : {same, opposite}) R_nonzero(energy[0], x);
}

TEST_CASE("deriv/rules/basis-instances", "[deriv][rules]") {
  using sequant::deriv::test::check_rule;
  using sequant::deriv::test::require_same;
  const auto differentiate = [](const ExprPtr& E, const ExprPtr& x) {
    return sequant::deriv::test::differentiate(E, {x});
  };
  auto T = [](std::wstring_view s) { return deserialize(s); };
  const auto t1 = T(L"t{a_7<;1>;i_7}:N-N-N"), t2 = T(L"t{a_7<;2>;i_7}:N-N-N");
  const auto E = T(L"w{i_1;a_1<;1>}:N-N-N t{a_1<;1>;i_1}:N-N-N");

  SECTION("one instance: a Kronecker delta") {
    REQUIRE_THAT(differentiate(E, t1), EquivalentTo(L"w{i_7;a_7<;1>}:N-N-N"));
  }

  SECTION("another instance: the overlap of the two bases") {
    // t{a<1>;i} = Σ s{a<1>;b<2>} t{b<2>;i}
    REQUIRE_THAT(
        differentiate(E, t2),
        EquivalentTo(L"w{i_7;a_1<;1>}:N-N-N s{a_1<;1>;a_7<;2>}:N-C-S"));
    // t{i;a<1>} = Σ t{i;b<2>} s{b<2>;a<1>}
    REQUIRE_THAT(
        differentiate(T(L"w{a_1<;1>;i_1}:N-N-N t{i_1;a_1<;1>}:N-N-N"),
                      T(L"t{i_7;a_7<;2>}:N-N-N")),
        EquivalentTo(L"w{a_1<;1>;i_7}:N-N-N s{a_7<;2>;a_1<;1>}:N-C-S"));
    // an external index of the function keeps its overlap too
    REQUIRE_THAT(differentiate(T(L"t{a_1<;1>;i_1}:N-N-N"), t2),
                 EquivalentTo(L"s{a_1<;1>;a_7<;2>}:N-C-S δ{i_7;i_1}:N-S-S"));
    // a leaf without a basis instance stands for any basis of its space, so
    // it is taken in that of the variable
    REQUIRE_THAT(differentiate(T(L"t{a_1;i_1}:N-N-N g{i_1;a_1}:N-N-N"), t2),
                 EquivalentTo(L"g{i_7;a_7<;2>}:N-N-N"));
    // the reverse is rejected: the variable does not name the basis
    for (const auto* f :
         {L"w{i_1;a_1<;1>}:N-N-N t{a_1<;1>;i_1}:N-N-N", L"t{a_1<;1>;i_1}:N-N-N",
          L"u{i_1;a_1}:N-N-N t{a_1;i_1}:N-N-N + "
          L"w{i_1;a_1<;1>}:N-N-N t{a_1<;1>;i_1}:N-N-N"})
      REQUIRE_THROWS_WITH(
          differentiate(T(f), T(L"t{a_7;i_7}:N-N-N")),
          Catch::Matchers::ContainsSubstring(
              "deriv::differentiate: a leaf in a basis instance cannot be "
              "differentiated by a differentiation variable without one"));
    // every leaf counts: that of the variable's instance, that of another,
    // and that without an instance
    REQUIRE_THAT(
        differentiate(E + T(L"v{i_1;a_1<;2>}:N-N-N t{a_1<;2>;i_1}:N-N-N + "
                            L"u{i_1;a_1}:N-N-N t{a_1;i_1}:N-N-N"),
                      t2),
        EquivalentTo(L"w{i_7;a_1<;1>}:N-N-N s{a_1<;1>;a_7<;2>}:N-C-S + "
                     L"v{i_7;a_7<;2>}:N-N-N + u{i_7;a_7<;2>}:N-N-N"));
  }

  SECTION("the leaf written out in the basis of the variable") {
    // the derivative of a function is that of the function with each leaf
    // of another instance transformed, by hand, to the variable's
    const auto same = [&](std::wstring_view f, std::wstring_view transformed,
                          std::wstring_view x) {
      const auto variable = T(x);
      const auto r = differentiate(T(f), variable);
      const auto expected = differentiate(T(transformed), variable);
      REQUIRE_FALSE(r->is_zero());
      REQUIRE_THAT(r, EquivalentTo(expected));
      container::set<Index> free;
      for (const auto& i : variable->as<Tensor>().braketaux()) free.insert(i);
      require_same(r, expected, free, {.projectors = true});
    };
    same(L"w{i_1;a_1<;1>}:N-N-N t{a_1<;1>;i_1}:N-N-N",
         L"w{i_1;a_1<;1>}:N-N-N s{a_1<;1>;a_2<;2>}:N-C-S t{a_2<;2>;i_1}:N-N-N",
         L"t{a_7<;2>;i_7}:N-N-N");
    // both slots
    same(L"G{p_2<;1>;p_1<;1>}:N-N-N f{p_1<;1>;p_2<;1>}:N-N-N",
         L"G{p_2<;1>;p_1<;1>}:N-N-N s{p_1<;1>;p_3<;2>}:N-C-S "
         L"f{p_3<;2>;p_4<;2>}:N-N-N s{p_4<;2>;p_2<;1>}:N-C-S",
         L"f{p_7<;2>;p_8<;2>}:N-N-N");
    // a leaf over more than the variable
    same(L"G{i_1;p_1<;1>}:N-N-N f{p_1<;1>;i_1}:N-N-N",
         L"G{i_1;p_1<;1>}:N-N-N s{p_1<;1>;p_3<;2>}:N-C-S f{p_3<;2>;i_1}:N-N-N",
         L"f{a_7<;2>;i_7}:N-N-N");
    // an antisymmetric leaf
    same(L"W{i_1,i_2;a_1<;1>,a_2<;1>}:N-N-N t{a_1<;1>,a_2<;1>;i_1,i_2}:A-N-S",
         L"W{i_1,i_2;a_1<;1>,a_2<;1>}:N-N-N s{a_1<;1>;a_3<;2>}:N-C-S "
         L"s{a_2<;1>;a_4<;2>}:N-C-S t{a_3<;2>,a_4<;2>;i_1,i_2}:A-N-S",
         L"t{a_7<;2>,a_8<;2>;i_7,i_8}:A-N-S");
  }

  SECTION("a leaf over less than the variable") {
    // the two instances span one space, so the overlap selects the leaf's
    REQUIRE_THAT(
        differentiate(T(L"G{i_1;a_1<;1>}:N-N-N f{a_1<;1>;i_1}:N-N-N"),
                      T(L"f{p_7<;2>;i_7}:N-N-N")),
        EquivalentTo(L"G{i_7;a_1<;1>}:N-N-N s{a_1<;1>;p_7<;2>}:N-C-S"));
    REQUIRE(differentiate(T(L"G{i_1;a_1<;1>}:N-N-N f{a_1<;1>;i_1}:N-N-N"),
                          T(L"f{i_8<;2>;i_7}:N-N-N"))
                ->is_zero());
  }

  SECTION("through a definition and under a power") {
    const container::svector<ResultExpr> defs{
        ResultExpr(T(L"D{a_9<;1>;i_9}:N-N-N")->as<Tensor>(),
                   T(L"2 t{a_9<;1>;i_9}:N-N-N"))};
    REQUIRE_THAT(
        sequant::deriv::test::differentiate(
            T(L"w{i_1;a_1<;1>}:N-N-N D{a_1<;1>;i_1}:N-N-N"), {t2}, defs),
        EquivalentTo(L"2 w{i_7;a_1<;1>}:N-N-N s{a_1<;1>;a_7<;2>}:N-C-S"));
    // the power is elementwise in the basis of the leaf
    container::set<Index> free;
    for (const auto& i : t2->as<Tensor>().braketaux()) free.insert(i);
    require_same(
        differentiate(
            T(L"w{i_1;a_1<;1>}:N-N-N") * pow(T(L"t{a_1<;1>;i_1}:N-N-N"), 2),
            t2),
        ex<Constant>(2) * T(L"w{i_7;a_1<;1>}:N-N-N") *
            T(L"t{a_1<;1>;i_7}:N-N-N") * T(L"s{a_1<;1>;a_7<;2>}:N-C-S"),
        free);
  }

  SECTION("rejections") {
    // a dependent basis in another instance
    REQUIRE_THROWS_WITH(
        differentiate(T(L"w{i_1,i_2;a_1<i_1,i_2;1>}:N-N-N "
                        L"t{a_1<i_1,i_2;1>;i_1,i_2}:N-N-N"),
                      T(L"t{a_7<i_7,i_8;2>;i_7,i_8}:N-N-N")),
        Catch::Matchers::ContainsSubstring(
            "deriv::differentiate: a leaf with protoindices in another basis "
            "instance than the differentiation variable's is not supported"));
    // also where the leaf is held through a definition
    REQUIRE_THROWS_WITH(
        sequant::deriv::test::differentiate(
            T(L"w{;i_1<;1>}:N-N-N D{i_1<;1>}:N-N-N"),
            {T(L"t{a_7<i_7<;2>>;i_7<;2>}:N-N-N")},
            {ResultExpr(T(L"D{i_9}:N-N-N")->as<Tensor>(),
                        T(L"u{;a_8<i_9>}:N-N-N t{a_8<i_9>;i_9}:N-N-N"))}),
        Catch::Matchers::ContainsSubstring(
            "deriv::differentiate: a leaf with protoindices in another basis "
            "instance than the differentiation variable's is not supported"));
    // a basis with a general metric
    auto registry = mbpt::make_sr_spaces();
    registry->add(L"ã", L"a", 2, {.metric = IndexBasisMetric::General});
    auto context = get_default_context();
    context.set(registry);
    const auto scope = set_scoped_default_context(context);
    REQUIRE_THROWS_WITH(
        differentiate(T(L"w{i_1;a_1<;1>}:N-N-N t{a_1<;1>;i_1}:N-N-N"),
                      T(L"t{ã_7;i_7}:N-N-N")),
        Catch::Matchers::ContainsSubstring(
            "deriv::differentiate: a leaf in another basis instance than the "
            "differentiation variable's, one of the two bases with a general "
            "metric, needs the variances of the slots"));
    const auto general =
        "deriv::differentiate: a leaf in another basis instance than the "
        "differentiation variable's, one of the two bases with a general "
        "metric, needs the variances of the slots";
    // through a definition whose head is over other bases than its use
    REQUIRE_THROWS_WITH(sequant::deriv::test::differentiate(
                            T(L"w{i_1;a_1<;1>}:N-N-N D{a_1<;1>;i_1}:N-N-N"),
                            {T(L"t{ã_7;i_7}:N-N-N")},
                            {ResultExpr(T(L"D{a_9;i_9}:N-N-N")->as<Tensor>(),
                                        T(L"2 t{a_9;i_9}:N-N-N"))}),
                        Catch::Matchers::ContainsSubstring(general));
    // between two slots of the variable, in a trace
    REQUIRE_THROWS_WITH(
        differentiate(T(L"t{a_1;a_1}:N-N-N"), T(L"t{ã_7;a_8<;1>}:N-N-N")),
        Catch::Matchers::ContainsSubstring(general));
    REQUIRE_THAT(
        differentiate(T(L"t{a_1;a_1}:N-N-N"), T(L"t{a_7<;1>;a_8<;3>}:N-N-N")),
        EquivalentTo(L"s{a_8<;3>;a_7<;1>}:N-C-S"));
    // within one instance a general metric changes nothing
    REQUIRE_THAT(differentiate(T(L"w{i_1;ã_1}:N-N-N t{ã_1;i_1}:N-N-N"),
                               T(L"t{ã_7;i_7}:N-N-N")),
                 EquivalentTo(L"w{i_7;ã_7}:N-N-N"));
    // a slot with a variance and one without, over a general metric
    for (const auto& [f, x] :
         {std::pair{L"w{i_1;ã_1}:N-N-N t{ã_1;i_1}:N-N-N", L"t{˄ã_7;i_7}:N-N-N"},
          std::pair{L"w{i_1;˅ã_1}:N-N-N t{˄ã_1;i_1}:N-N-N",
                    L"t{ã_7;i_7}:N-N-N"}})
      REQUIRE_THROWS_WITH(
          differentiate(T(f), T(x)),
          Catch::Matchers::ContainsSubstring(
              "deriv::differentiate: over a basis with a general metric a "
              "slot of a leaf and that of the differentiation variable have "
              "both a variance or neither"));
  }

  SECTION("slot variances over a general metric") {
    // ã: instance 2 of a, with a general metric
    auto registry = mbpt::make_sr_spaces();
    registry->add(L"ã", L"a", 2, {.metric = IndexBasisMetric::General});
    auto context = get_default_context();
    context.set(registry);
    const auto scope = set_scoped_default_context(context);
    // one variance: a Kronecker delta, summed away
    check_rule(T(L"w{i_1;˅ã_1}:N-N-N t{˄ã_1;i_1}:N-N-N"),
               T(L"t{˄ã_7;i_7}:N-N-N"), T(L"w{i_7;˅ã_7}:N-N-N"));
    // kept for an external index: its slots have opposite variances
    check_rule(T(L"t{˄ã_1;i_1}:N-N-N"), T(L"t{˄ã_7;i_7}:N-N-N"),
               T(L"δ{˄ã_1;˅ã_7}:N-S-S δ{i_7;i_1}:N-S-S"));
    // the covariant elements by the contravariant ones: the metric,
    // t{˅a;i} = Σ_b s{˅a;˅b} t{˄b;i}; the reverse: its inverse
    check_rule(T(L"w{i_1;˄ã_1}:N-N-N t{˅ã_1;i_1}:N-N-N"),
               T(L"t{˄ã_7;i_7}:N-N-N"),
               T(L"w{i_7;˄ã_1}:N-N-N s{˅ã_1;˅ã_7}:N-C-S"));
    check_rule(T(L"w{i_1;˅ã_1}:N-N-N t{˄ã_1;i_1}:N-N-N"),
               T(L"t{˅ã_7;i_7}:N-N-N"),
               T(L"w{i_7;˅ã_1}:N-N-N s{˄ã_1;˄ã_7}:N-C-S"));
    // a ket slot: the index of the variable is in the bra of the metric
    check_rule(T(L"w{˄ã_1;i_1}:N-N-N t{i_1;˅ã_1}:N-N-N"),
               T(L"t{i_7;˄ã_7}:N-N-N"),
               T(L"w{˄ã_1;i_7}:N-N-N s{˅ã_7;˅ã_1}:N-C-S"));
    // two slots, and an external one: by the evaluator alone
    check_rule(T(L"w{˄ã_1;˄ã_2}:N-N-N t{˅ã_2;˅ã_1}:N-N-N"),
               T(L"t{˄ã_7;˄ã_8}:N-N-N"), nullptr);
    check_rule(T(L"t{˅ã_1;i_1}:N-N-N"), T(L"t{˄ã_7;i_7}:N-N-N"), nullptr);
    // another basis instance: the overlap of its dual with the variable's
    // basis, t{˄a<1>;i} = Σ_b s{˄a<1>;˅b} t{˄b;i}
    REQUIRE_THAT(
        differentiate(T(L"w{i_1;˅a_1<;1>}:N-N-N t{˄a_1<;1>;i_1}:N-N-N"),
                      T(L"t{˄ã_7;i_7}:N-N-N")),
        EquivalentTo(L"w{i_7;˅a_1<;1>}:N-N-N s{˄a_1<;1>;˅ã_7}:N-C-S"));
    // a definition gives its head in the variances the head is written in
    {
      const auto E = T(L"w{i_1;˅ã_1}:N-N-N D{˄ã_1;i_1}:N-N-N");
      const container::svector<ExprPtr> x{T(L"t{˄ã_7;i_7}:N-N-N")};
      REQUIRE_THAT(sequant::deriv::test::differentiate(
                       E, x,
                       {ResultExpr(T(L"D{˄ã_9;i_9}:N-N-N")->as<Tensor>(),
                                   T(L"2 t{˄ã_9;i_9}:N-N-N"))}),
                   EquivalentTo(L"2 w{i_7;˅ã_7}:N-N-N"));
      REQUIRE_THROWS_WITH(
          sequant::deriv::test::differentiate(
              E, x,
              {ResultExpr(T(L"D{˅ã_9;i_9}:N-N-N")->as<Tensor>(),
                          T(L"2 t{˅ã_9;i_9}:N-N-N"))}),
          Catch::Matchers::ContainsSubstring(
              "deriv::differentiate: over a basis with a general metric a "
              "slot of a leaf with a definition has the variance of the slot "
              "of the definition's head"));
    }
    // the exchange of bra and ket takes the variance of each slot along:
    // f{˄a;˅b} = f{˅b;˄a}, whose slots differ in variance from the leaf's
    REQUIRE_THAT(differentiate(T(L"G{˄ã_2;˅ã_1}:N-N-N f{˄ã_1;˅ã_2}:N-S-N"),
                               T(L"f{˄ã_7;˅ã_8}:N-S-N")),
                 EquivalentTo(L"G{˄ã_8;˅ã_7}:N-N-N + G{˄ã_2;˅ã_1}:N-N-N "
                              L"s{˄ã_1;˄ã_8}:N-C-S s{˅ã_7;˅ã_2}:N-C-S"));
    // so does a permutation of slots, and slots of two variances are not
    // interchangeable
    REQUIRE_THAT(
        differentiate(T(L"W{i_1,i_2;˅ã_1,˄ã_2}:N-N-N "
                        L"t{˄ã_1,˅ã_2;i_1,i_2}:A-N-S"),
                      T(L"t{˄ã_7,˅ã_8;i_7,i_8}:A-N-S")),
        EquivalentTo(L"2 Â{;i_7,i_8}:A-N-S W{i_7,i_8;˅ã_7,˄ã_8}:N-N-N - "
                     L"2 Â{;i_7,i_8}:A-N-S W{i_7,i_8;˅ã_1,˄ã_2}:N-N-N "
                     L"s{˄ã_1;˄ã_8}:N-C-S s{˅ã_2;˅ã_7}:N-C-S"));
  }
}

TEST_CASE("deriv/rules/metric", "[deriv][rules]") {
  using Catch::Matchers::ContainsSubstring;
  using sequant::deriv::test::check_rule;
  auto T = [](std::wstring_view s) { return deserialize(s); };
  // ã: instance 2 of a, with a general metric
  auto registry = mbpt::make_sr_spaces();
  registry->add(L"ã", L"a", 2, {.metric = IndexBasisMetric::General});
  registry->add(L"ĩ", L"i", 2, {.metric = IndexBasisMetric::General});
  registry->add(L"p̃", L"p", 2, {.metric = IndexBasisMetric::General});
  auto context = get_default_context();
  context.set(registry);
  const auto scope = set_scoped_default_context(context);
  const auto s = T(L"s{˅ã_7;˅ã_8}:N-C-S"), s_inverse = T(L"s{˄ã_7;˄ã_8}:N-C-S");

  SECTION("the evaluator's metric") {
    using sequant::deriv::test::require_same;
    // the overlap of two contravariant slots is the inverse of that of two
    // covariant ones
    require_same(T(L"s{˄ã_1;˄ã_3}:N-C-S s{˅ã_3;˅ã_2}:N-C-S"),
                 T(L"δ{˄ã_1;˅ã_2}:N-S-S"), {Index(L"ã_1"), Index(L"ã_2")});
    require_same(T(L"s{˅ã_1;˅ã_3}:N-C-S s{˄ã_3;˄ã_2}:N-C-S"),
                 T(L"δ{˅ã_1;˄ã_2}:N-S-S"), {Index(L"ã_1"), Index(L"ã_2")});
  }

  SECTION("the variable is the metric or its inverse") {
    // the metric by itself
    check_rule(T(L"w{˄ã_1;˄ã_2}:N-N-N s{˅ã_2;˅ã_1}:N-C-S"), s,
               T(L"w{˄ã_8;˄ã_7}:N-N-N"));
    // its inverse: -Σ s⁻¹ ∂s s⁻¹
    check_rule(T(L"w{˅ã_1;˅ã_2}:N-N-N s{˄ã_2;˄ã_1}:N-C-S"), s,
               T(L"-1 w{˅ã_1;˅ã_2}:N-N-N s{˄ã_2;˄ã_7}:N-C-S "
                 L"s{˄ã_8;˄ã_1}:N-C-S"));
    // the metric by its inverse
    check_rule(T(L"w{˄ã_1;˄ã_2}:N-N-N s{˅ã_2;˅ã_1}:N-C-S"), s_inverse,
               T(L"-1 w{˄ã_1;˄ã_2}:N-N-N s{˅ã_2;˅ã_7}:N-C-S "
                 L"s{˅ã_8;˅ã_1}:N-C-S"));
    check_rule(T(L"w{˅ã_1;˅ã_2}:N-N-N s{˄ã_2;˄ã_1}:N-C-S"), s_inverse,
               T(L"w{˅ã_8;˅ã_7}:N-N-N"));
    // an external index, a product of the two, and a power
    check_rule(T(L"s{˄ã_1;˄ã_2}:N-C-S"), s, nullptr);
    check_rule(T(L"w{˅ã_1;˄ã_4}:N-N-N s{˄ã_2;˄ã_1}:N-C-S s{˅ã_4;˅ã_3}:N-C-S "
                 L"u{˄ã_3;˅ã_2}:N-N-N"),
               s, nullptr);
    // an elementwise power: its derivative is a Hadamard product, whose slot
    // counts check_rule() does not read
    {
      const auto f =
          T(L"w{˅ã_1;˅ã_2}:N-N-N") * pow(T(L"s{˄ã_2;˄ã_1}:N-C-S"), rational(2));
      const auto r = sequant::deriv::test::differentiate(f, {s});
      const auto c = sequant::deriv::test::compare_tangents(
          f, r, s, {}, {.count = 256, .seed = 1});
      INFO(c.difference);
      REQUIRE(c.difference.empty());
      REQUIRE(c.nonzero != 0);
    }
  }

  SECTION("a real metric: the exchange of its slots is an operation") {
    const sequant::deriv::test::Data real{.real = {L"s"}};
    const auto s_real = T(L"s{˅ã_7;˅ã_8}:N-S-S");
    check_rule(T(L"w{˅ã_1;˅ã_2}:N-N-N s{˄ã_2;˄ã_1}:N-S-S"), s_real,
               T(L"-1 w{˅ã_1;˅ã_2}:N-N-N s{˄ã_2;˄ã_7}:N-S-S "
                 L"s{˄ã_8;˄ã_1}:N-S-S - w{˅ã_1;˅ã_2}:N-N-N "
                 L"s{˄ã_2;˄ã_8}:N-S-S s{˄ã_7;˄ã_1}:N-S-S"),
               real);
    // the factors of a derivative are leaves of the variable, with the
    // symmetries it declares: the second derivative
    check_rule(sequant::deriv::test::differentiate(
                   T(L"w{˅ã_1;˅ã_2}:N-N-N s{˄ã_2;˄ã_1}:N-S-S"), {s_real}),
               T(L"s{˅ã_5;˅ã_6}:N-S-S"), nullptr, real);
  }

  SECTION("a Kronecker delta of the metric does not depend on it") {
    for (const auto* delta :
         {L"s{˄ã_1;˅ã_2}:N-C-S", L"s{˅ã_1;˄ã_2}:N-C-S", L"δ{˄ã_1;˅ã_2}:N-S-S"})
      REQUIRE(sequant::deriv::test::differentiate(
                  T(L"w{˅ã_1;˄ã_2}:N-N-N") * T(delta), {s})
                  ->is_zero());
  }

  SECTION("the other tensors are held fixed as they are written") {
    check_rule(T(L"w{˄ã_1;˄ã_2}:N-N-N s{˅ã_2;˅ã_3}:N-C-S t{˄ã_3;˅ã_1}:N-N-N"),
               s, T(L"w{˄ã_1;˄ã_7}:N-N-N t{˄ã_8;˅ã_1}:N-N-N"));
    REQUIRE(sequant::deriv::test::differentiate(
                T(L"w{i_1;˄ã_1}:N-N-N t{˅ã_1;i_1}:N-N-N"), {s})
                ->is_zero());
    // a tensor in two variances: one of the two depends on the metric
    const auto twice =
        T(L"w{i_1;˄ã_1}:N-N-N t{˅ã_1;i_1}:N-N-N + "
          L"u{i_1;˅ã_1}:N-N-N t{˄ã_1;i_1}:N-N-N");
    REQUIRE_THROWS_WITH(
        sequant::deriv::test::differentiate(twice, {s}),
        ContainsSubstring("deriv::differentiate: a tensor is written in two "
                          "variances in a slot over the basis of the metric"));
    // a permutation of the slots of an antisymmetric tensor takes their
    // variances along: one tensor in one set of variances
    REQUIRE_NOTHROW(sequant::deriv::test::differentiate(
        T(L"w{i_1,i_2;˅ã_1,˄ã_2}:N-N-N t{˄ã_1,˅ã_2;i_1,i_2}:A-N-S + "
          L"u{i_1,i_2;˄ã_1,˅ã_2}:N-N-N t{˅ã_1,˄ã_2;i_1,i_2}:A-N-S"),
        {s}));
    // another differentiation variable holds the independent elements
    const auto E = T(L"w{i_1;˄ã_1}:N-N-N t{˅ã_1;i_1}:N-N-N");
    const auto t = T(L"t{˄ã_9;i_9}:N-N-N");
    REQUIRE_THAT(sequant::deriv::test::differentiate(E, {t, s}),
                 EquivalentTo(L"w{i_9;˄ã_7}:N-N-N δ{˄ã_8;˅ã_9}:N-S-S"));
    REQUIRE_THROWS_WITH(
        sequant::deriv::test::differentiate(E, {s, t}),
        ContainsSubstring("deriv::differentiate: a tensor is written in two "
                          "variances in a slot over the basis of the metric"));
    // so does a leaf over the space without a basis instance: it is taken
    // in the basis of the variable
    REQUIRE_THROWS_WITH(
        sequant::deriv::test::differentiate(
            T(L"w{i_1;˄a_1}:N-N-N t{˅a_1;i_1}:N-N-N"), {s, t}),
        ContainsSubstring("deriv::differentiate: a tensor is written in two "
                          "variances in a slot over the basis of the metric"));
    // the adjoint of a Hermitian tensor holds its elements, conjugated
    REQUIRE_NOTHROW(sequant::deriv::test::differentiate(
        T(L"f{˅ã_1;˄ã_2}:N-C-N D{˄ã_1;˅ã_2}:N-N-N + "
          L"f{˄ã_1;˅ã_2}:N-C-N G{˅ã_1;˄ã_2}:N-N-N"),
        {s}));
    // two blocks of one tensor hold no common element
    REQUIRE_NOTHROW(sequant::deriv::test::differentiate(
        T(L"t{˅ã_1;i_1}:N-N-N w{i_1;˄ã_1}:N-N-N + "
          L"t{˄ã_1;ã_2}:N-N-N u{ã_2;˅ã_1}:N-N-N"),
        {s}));
  }

  SECTION("rejected") {
    const auto E = T(L"w{˄ã_1;˄ã_2}:N-N-N s{˅ã_2;˅ã_1}:N-C-S");
    // a Kronecker delta is no variable
    for (const auto* x : {L"s{˄ã_7;˅ã_8}:N-C-S", L"s{˅ã_7;˅ĩ_8}:N-C-S"})
      REQUIRE_THROWS_WITH(
          sequant::deriv::test::differentiate(E, {T(x)}),
          ContainsSubstring("deriv::differentiate: an overlap within one "
                            "basis instance with a slot that has a variance"));
    // the inverse over a larger space is not that of the metric
    REQUIRE_THROWS_WITH(
        sequant::deriv::test::differentiate(
            T(L"w{˅p̃_1;˅p̃_2}:N-N-N s{˄p̃_2;˄p̃_1}:N-C-S"), {s}),
        ContainsSubstring("deriv::differentiate: the inverse of the metric "
                          "over another basis"));
    // an overlap between two basis instances is a tensor like any other
    REQUIRE_THAT(sequant::deriv::test::differentiate(
                     T(L"w{˅ã_2;˄a_1<;1>}:N-N-N s{˄a_1<;1>;˅ã_2}:N-C-S"),
                     {T(L"s{˄a_7<;1>;˅ã_8}:N-C-S")}),
                 EquivalentTo(L"w{˅ã_8;˄a_7<;1>}:N-N-N"));
    // an overlap of the basis of the metric with another basis
    REQUIRE_THROWS_WITH(
        sequant::deriv::test::differentiate(
            T(L"w{˄a_1<;1>;˄ã_2}:N-N-N s{˅ã_2;˅a_1<;1>}:N-C-S"), {s}),
        ContainsSubstring("deriv::differentiate: an overlap between two basis "
                          "instances cannot be differentiated by the metric"));
  }
}

TEST_CASE("deriv/rules/at-zero", "[deriv][rules]") {
  using sequant::deriv::test::at_zero;
  const auto differentiate = [](const ExprPtr& E, const ExprPtr& x) {
    return sequant::deriv::test::differentiate(E, {x});
  };
  auto T = [](std::wstring_view s) { return deserialize(s); };
  const auto x = ex<Variable>(L"x"), eps = ex<Variable>(L"ε");
  const auto t1 = T(L"t{a_2;i_2}:N-N-N");
  REQUIRE_THAT(at_zero(T(L"2 x + x y + y"), {x}), EquivalentTo(L"y"));
  REQUIRE_THAT(at_zero(T(L"x^(2) y + y"), {x}), EquivalentTo(L"y"));
  REQUIRE_THAT(at_zero(adjoint(x) * T(L"y") + T(L"y"), {x}),
               EquivalentTo(L"y"));
  REQUIRE(at_zero(T(L"x y"), {x})->is_zero());
  REQUIRE_THAT(at_zero(T(L"x y + z"), {x, ex<Variable>(L"z")}),
               EquivalentTo(ex<Constant>(0)));
  REQUIRE(at_zero(T(L"x y + z"), {x, ex<Variable>(L"z")})->is_zero());
  REQUIRE(at_zero(ex<Constant>(0), {x})->is_zero());
  // summands that are equal as written are one
  REQUIRE(at_zero(T(L"y (z + x) + y z"), {x}) == T(L"2 y z"));
  // E without x or t1: E itself, not a Sum of one term
  {
    const auto E = T(L"f{i_1;a_1}:N-N-N u{a_1;i_1}:N-N-N");
    const auto r = at_zero(E, {x, t1});
    REQUIRE_THAT(r, EquivalentTo(E));
    REQUIRE(r->is<Product>());
  }
  // a tensor: its block and its adjoint vanish, another block stays
  REQUIRE_THAT(
      at_zero(T(L"f{i_1;a_1}:N-N-N t{a_1;i_1}:N-N-N + f{i_1;a_1}:N-N-N "
                L"u{a_1;i_1}:N-N-N"),
              {t1}),
      EquivalentTo(L"f{i_1;a_1}:N-N-N u{a_1;i_1}:N-N-N"));
  REQUIRE_THAT(at_zero(T(L"w{a_1;i_1}:N-N-N t⁺{i_1;a_1}:N-N-N + "
                         L"f{i_1;a_1}:N-N-N u{a_1;i_1}:N-N-N"),
                       {t1}),
               EquivalentTo(L"f{i_1;a_1}:N-N-N u{a_1;i_1}:N-N-N"));
  REQUIRE_THAT(at_zero(T(L"w{a_1;i_1}:N-N-N t{i_1;a_1}:N-N-N"), {t1}),
               EquivalentTo(L"w{a_1;i_1}:N-N-N t{i_1;a_1}:N-N-N"));
  // a leaf that lies inside the zeroed tensor vanishes; one that also holds
  // elements outside it does not
  REQUIRE(
      at_zero(T(L"W{i_1;a_1}:N-N-N k{a_1;i_1}:N-N-N"), {T(L"k{p_2;i_2}:N-N-N")})
          ->is_zero());
  REQUIRE_THROWS_WITH(
      at_zero(T(L"W{i_1;p_1}:N-N-N k{p_1;i_1}:N-N-N"),
              {T(L"k{a_2;i_2}:N-N-N")}),
      Catch::Matchers::ContainsSubstring(
          "deriv::at_zero: a leaf holds elements of a zeroed tensor and lies "
          "inside none of the zeroed tensors"));
  // a leaf over another basis instance holds the zeroed tensor's elements,
  // transformed: it vanishes if its space lies inside the zeroed tensor's
  for (const auto* x :
       {L"k{a_2<;2>;i_2}:N-N-N", L"k{p_2<;2>;i_2}:N-N-N", L"k{a_2;i_2}:N-N-N"})
    REQUIRE_THAT(
        at_zero(T(L"W{i_1;a_1<;1>}:N-N-N k{a_1<;1>;i_1}:N-N-N + y"), {T(x)}),
        EquivalentTo(L"y"));
  for (const auto* x : {L"k{a_2<;2>;i_2}:N-N-N", L"k{a_2<;1>;i_2}:N-N-N"})
    REQUIRE_THROWS_WITH(
        at_zero(T(L"W{i_1;p_1<;1>}:N-N-N k{p_1<;1>;i_1}:N-N-N"), {T(x)}),
        Catch::Matchers::ContainsSubstring(
            "deriv::at_zero: a leaf holds elements of a zeroed tensor and lies "
            "inside none of the zeroed tensors"));
  // a leaf without a basis instance stands for any basis of its space, that
  // of the zeroed tensor among them
  for (const auto* x : {L"k{a_2<;2>;i_2}:N-N-N", L"k{p_2<;2>;i_2}:N-N-N"})
    REQUIRE_THAT(at_zero(T(L"W{i_1;a_1}:N-N-N k{a_1;i_1}:N-N-N + y"), {T(x)}),
                 EquivalentTo(L"y"));
  REQUIRE_THROWS_WITH(
      at_zero(T(L"W{i_1;p_1}:N-N-N k{p_1;i_1}:N-N-N"),
              {T(L"k{a_2<;2>;i_2}:N-N-N")}),
      Catch::Matchers::ContainsSubstring(
          "deriv::at_zero: a leaf holds elements of a zeroed tensor and lies "
          "inside none of the zeroed tensors"));
  // the same for each equivalent form of the zeroed tensor: a leaf inside one
  // vanishes; one that matches some and lies inside none throws
  REQUIRE(
      at_zero(T(L"G{i_2;p_1}:N-N-N h{p_1;i_2}:N-S-N"), {T(L"h{p_3;i_3}:N-S-N")})
          ->is_zero());
  REQUIRE_THAT(
      at_zero(T(L"W{i_3,a_3;a_1,i_1}:N-N-N g{a_1,i_1;i_3,a_3}:A-N-S + y"),
              {T(L"g{i_5,a_5;i_6,a_6}:A-N-S")}),
      EquivalentTo(L"y"));
  // several zeroed tensors: a leaf inside one of them vanishes; one that lies
  // inside their union only throws
  {
    const container::svector<ExprPtr> xs{T(L"k{m_2;i_2}:N-N-N"),
                                         T(L"k{e_3;i_3}:N-N-N")};
    REQUIRE_THAT(at_zero(T(L"W{i_1;a_1}:N-N-N k{a_1;i_1}:N-N-N + y"), xs),
                 EquivalentTo(L"y"));
    REQUIRE_THROWS_WITH(
        at_zero(T(L"W{i_1;p_1}:N-N-N k{p_1;i_1}:N-N-N"), xs),
        Catch::Matchers::ContainsSubstring(
            "deriv::at_zero: a leaf holds elements of a zeroed tensor and lies "
            "inside none of the zeroed tensors"));
  }
  // bra-ket symmetric with unequal bra and ket ranks: a leaf written either
  // way vanishes
  for (const auto f : {L"W{a_1,a_2;i_1}:N-N-N g{i_1;a_1,a_2}:N-S-N + y",
                       L"V{i_1;a_1,a_2}:N-N-N g{a_1,a_2;i_1}:N-S-N + y"})
    REQUIRE_THAT(at_zero(T(f), {T(L"g{i_5;a_5,a_6}:N-S-N")}),
                 EquivalentTo(L"y"));
  for (const auto& [f, v] :
       {std::pair{L"G{p_2;p_1}:N-N-N h{p_1;p_2}:N-S-N", L"h{p_3;i_3}:N-S-N"},
        std::pair{L"W{p_2,a_2;p_1,a_1}:N-N-N g{p_1,a_1;p_2,a_2}:A-N-S",
                  L"g{i_5,a_5;i_6,a_6}:A-N-S"},
        std::pair{L"G{a_1;p_1}:N-N-N h{p_1;a_1}:N-S-N", L"h{i_3;a_3}:N-S-N"}})
    REQUIRE_THROWS_WITH(
        at_zero(T(f), {T(v)}),
        Catch::Matchers::ContainsSubstring(
            "deriv::at_zero: a leaf holds elements of a zeroed tensor and lies "
            "inside none of the zeroed tensors"));
  // a leaf whose protoindices do not follow its slots as x's do, as in
  // differentiate: only its elements with i_2 = i_3 are those of x
  {
    const auto E =
        T(L"W{i_3;a_2<i_2>}:N-N-N V{i_2;}:N-N-N t{a_2<i_2>;i_3}:N-N-N");
    const auto x = T(L"t{a_1<i_1>;i_1}:N-N-N");
    const std::string text =
        "a leaf's protoindices do not follow its slots as the ";
    REQUIRE_THROWS_WITH(
        differentiate(E, x),
        Catch::Matchers::ContainsSubstring("deriv::differentiate: " + text +
                                           "differentiation variable's do"));
    REQUIRE_THROWS_WITH(at_zero(E, {x}),
                        Catch::Matchers::ContainsSubstring(
                            "deriv::at_zero: " + text + "zeroed tensor's do"));
  }
  // a leaf of the zeroed tensor's block that declares other symmetries, as in
  // differentiate
  REQUIRE_THROWS_WITH(
      at_zero(T(L"W{i_1,i_2;a_1,a_2}:N-N-N t{a_1,a_2;i_1,i_2}:N-N-S"),
              {T(L"t{a_3,a_4;i_3,i_4}:A-N-S")}),
      Catch::Matchers::ContainsSubstring(
          "deriv::at_zero: a leaf declares other symmetries than the zeroed "
          "tensor"));
  // the response pattern: differentiate in the strength, then set it to zero
  REQUIRE_THAT(at_zero(differentiate(T(L"ε^(2) y + 3 ε z + w"), eps), {eps}),
               EquivalentTo(L"3 z"));
  // the checks on each zeroed tensor alone, as in differentiate
  for (const auto& [v, text] :
       {std::pair{
            T(L"Â{i_1;a_1}:A-N-S"),
            "the zeroed tensor or scalar is not a Variable or a tensor leaf"},
        std::pair{
            make_kronecker(Index(L"a_2"), Index(L"a_3")),
            "the zeroed tensor or scalar is not a Variable or a tensor leaf"},
        std::pair{T(L"h{p_1;p_1}:N-N-N"), "the zeroed tensor repeats an index"},
        std::pair{T(L"x{a_1<i_1,i_2>;i_1}:N-N-N"),
                  "an index of the zeroed tensor mixes protoindices that are "
                  "its slots with others"},
        std::pair{T(L"t{a_1,a_2;i_1,i_2}:S-N-S"),
                  "a zeroed tensor with Symmetry::Symm is not supported"}})
    REQUIRE_THROWS_WITH(at_zero(T(L"f{i_1;a_1}:N-N-N t{a_1;i_1}:N-N-N"), {v}),
                        Catch::Matchers::ContainsSubstring(
                            std::string("deriv::at_zero: ") + text));
  // a zeroed scalar or tensor under a non-positive power
  REQUIRE_THROWS_WITH(
      at_zero(T(L"x^(-1) y"), {x}),
      Catch::Matchers::ContainsSubstring(
          "deriv::at_zero: a zeroed tensor or scalar stands under a "
          "non-positive power"));
  REQUIRE_THROWS_WITH(
      at_zero(ex<TensorPower>(T(L"t{a_1;i_1}:N-N-N"), rational(-1)) *
                  T(L"r{i_1;a_1}:N-N-N"),
              {t1}),
      Catch::Matchers::ContainsSubstring(
          "a zeroed tensor or scalar stands under a non-positive power"));
}
