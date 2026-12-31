#include <SeQuant/core/expressions/complex.hpp>
#include <SeQuant/domain/mbpt/convention.hpp>
#include <SeQuant/domain/mbpt/spin.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "catch2_sequant.hpp"
#include "tensor_power_fixtures.hpp"

#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/eval/eval_expr.hpp>
#include <SeQuant/core/eval/eval_node_compare.hpp>
#include <SeQuant/core/eval/kramers_blind.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/tensor_canonicalizer.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/expr.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/domain/mbpt/convention.hpp>

#include <algorithm>
#include <array>
#include <cstddef>
#include <initializer_list>
#include <iostream>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <string_view>

#include <range/v3/algorithm/any_of.hpp>
#include <range/v3/algorithm/equal.hpp>
#include <range/v3/range/conversion.hpp>
#include <range/v3/view/transform.hpp>

namespace sequant {
Tensor parse_tensor(
    std::wstring_view tnsr,
    const io::serialization::DeserializationOptions& options = {}) {
  return deserialize(tnsr, options)->as<Tensor>();
}

Constant parse_constant(std::wstring_view c) {
  return deserialize(c)->as<Constant>();
}

EvalExpr result_expr(EvalExpr const& left, EvalExpr const& right, EvalOp op) {
  SEQUANT_ASSERT(op == EvalOp::Product || op == EvalOp::Sum);
  auto xpr = op == EvalOp::Product ? left.expr() * right.expr()
                                   : left.expr() + right.expr();
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  return *binarize(xpr);
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
}

}  // namespace sequant

namespace {
/// an Index whose space carries the given field (the default field is Complex)
sequant::Index idx(std::wstring_view label, sequant::Field field) {
  sequant::Index i(label);
  sequant::IndexSpace sp = i.space();
  sp.field(field);
  return sequant::Index(label, sp);
}
}  // namespace

// a summand with an empty slot: the Sum's placeholder keeps the slot (and
// hence the summand's layout) rather than dropping it with the null index
TEST_CASE("eval_expr_sum_keeps_empty_slots", "[EvalExpr]") {
  using namespace sequant;
  auto make = [](std::wstring_view label) {
    return ex<Tensor>(label, bra{Index{L"a_1"}, Index{L"a_2"}},
                      ket{Index{L"i_1"}, Index{}}, Symmetry::Nonsymm,
                      BraKetSymmetry::Nonsymm, ColumnSymmetry::Symm);
  };
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  auto node = binarize(make(L"X") + make(L"Y"));
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  REQUIRE(node->is_sum());
  auto const& t = node->as_tensor();
  REQUIRE(t.bra().size() == 2);
  REQUIRE(t.ket().size() == 2);
  REQUIRE(t.ket_net_rank() == 1);
}

// Re/Im are evaluated for scalar results only, so a wrapper over a
// tensor-valued expression is refused where the eval node is built
TEST_CASE("eval_expr_re_im_tensor_valued", "[EvalExpr][re-im]") {
  using namespace sequant;
  auto t = ex<Tensor>(L"t", bra{L"a_1"}, ket{L"i_1"});
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  REQUIRE_THROWS_AS(binarize(real_part(t->clone())), Exception);
  REQUIRE_THROWS_AS(binarize(imaginary_part(t->clone())), Exception);
  // a scalar-valued one is fine
  auto s = ex<Tensor>(L"g", bra{L"i_1"}, ket{L"a_1"}) * t->clone();
  REQUIRE_NOTHROW(binarize(real_part(s)));
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
}

TEST_CASE("eval_expr", "[EvalExpr]") {
  using namespace std::string_literals;
  using sequant::EvalExpr;
  using namespace sequant;

  SECTION("Constructors") {
    auto t1 = parse_tensor(L"t_{i1, i2}^{a1, a2}");
    REQUIRE_NOTHROW(EvalExpr{t1});
    REQUIRE(!EvalExpr{t1}.op_type());

    auto p1 = deserialize(L"g_{i3,a1}^{i1,i2} * t_{a2}^{a3}");
    REQUIRE(!EvalExpr{p1->at(0)->as<Tensor>()}.op_type());
    REQUIRE(!EvalExpr{p1->at(1)->as<Tensor>()}.op_type());

    REQUIRE(!EvalExpr{Variable{L"λ"}}.op_type());

    REQUIRE(!EvalExpr{Constant{1}}.op_type());
    REQUIRE(!EvalExpr{deserialize(L"1/2")->as<Constant>()}.op_type());

    REQUIRE(!EvalExpr{Power(ex<Constant>(rational{1, 2}), rational{1, 2})}
                 .op_type());
    REQUIRE(!EvalExpr{Power(ex<Variable>(L"x"), rational{3, 1})}.op_type());
  }

  SECTION("ResultType types") {
    auto T = [](std::wstring_view xpr) { return EvalExpr{parse_tensor(xpr)}; };

    auto C = [](std::wstring_view xpr) {
      return EvalExpr{parse_constant(xpr)};
    };

    auto result_type = [](EvalExpr const& left,   //
                          EvalExpr const& right,  //
                          EvalOp op) -> ResultType {
      return result_expr(left, right, op).result_type();
    };

    REQUIRE(result_type(         //
                T(L"X{i1;a1}"),  //
                T(L"Y{i1;a1}"),  //
                EvalOp::Sum      //
                ) == ResultType::Tensor);

    REQUIRE(result_type(         //
                T(L"X{i1;a1}"),  //
                T(L"Y{a1;i1}"),  //
                EvalOp::Product  //
                ) == ResultType::Scalar);

    REQUIRE(result_type(                //
                T(L"X{i1,i2; a3,a4}"),  //
                T(L"Y{a3,a4; a1,a2}"),  //
                EvalOp::Product         //
                ) == ResultType::Tensor);

    REQUIRE(result_type(         //
                T(L"X{i1;a1}"),  //
                C(L"2.5"),       //
                EvalOp::Product  //
                ) == ResultType::Tensor);

    REQUIRE(result_type(         //
                C(L"1.5"),       //
                C(L"2.5"),       //
                EvalOp::Product  //
                ) == ResultType::Scalar);

    REQUIRE(result_type(     //
                C(L"1.5"),   //
                C(L"2.5"),   //
                EvalOp::Sum  //
                ) == ResultType::Scalar);
  }

  SECTION("result expr") {
    ExprPtr expr = deserialize(L"2 var");
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    ExprPtr root_expr = binarize(expr)->expr();
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    REQUIRE(root_expr->is<Variable>());
    REQUIRE(*root_expr != *expr);

    expr = deserialize(L"2 t{a1;i1}");
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    root_expr = binarize(expr)->expr();
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    REQUIRE(root_expr->is<Tensor>());
    REQUIRE(*root_expr != *expr);

    // The binarized tree shall respect the label of the ResultExpr
    ResultExpr res =
        deserialize<ResultExpr>(L"E = g{i1,i2;a1,a2} t{a1,a2;i1,i2}");
    root_expr = binarize(res)->expr();
    REQUIRE(root_expr.is<Variable>());
    REQUIRE(root_expr.as<Variable>().label() == L"E");

    // The binarized tree shall respect the indexing of the ResultExpr
    // (the result's `S` braket letter is derivable only over a real basis)
    auto real_basis = sequant::tests::scoped_real_basis();
    res = deserialize<ResultExpr>(
        L"Result{a2;i2}:A-S-S = g{i1,i2;a1,a2} t{a1;i1}");
    root_expr = binarize(res)->expr();
    REQUIRE(root_expr.is<Tensor>());
    REQUIRE(root_expr.as<Tensor>() ==
            Tensor(L"Result", bra(IndexList{L"a_2"}), ket(IndexList{L"i_2"}),
                   Symmetry::Antisymm, BraKetSymmetry::Symm,
                   ColumnSymmetry::Symm));

    // continued ->  check that changing indexing in result changes indexing in
    // tree
    res = deserialize<ResultExpr>(
        L"Result{i2;a2}:A-S-S = g{i1,i2;a1,a2} t{a1;i1}");
    root_expr = binarize(res)->expr();
    REQUIRE(root_expr.is<Tensor>());
    REQUIRE(root_expr.as<Tensor>() ==
            Tensor(L"Result", bra(IndexList{L"i_2"}), ket(IndexList{L"a_2"}),
                   Symmetry::Antisymm, BraKetSymmetry::Symm,
                   ColumnSymmetry::Symm));

    // The name-respecting property shall also hold for terminals
    res = deserialize<ResultExpr>(L"Other = Var");
    root_expr = binarize(res)->expr();
    REQUIRE(root_expr.is<Variable>());
    REQUIRE(root_expr.as<Variable>().label() == L"Other");

    res = deserialize<ResultExpr>(L"Amplitude{i1;a1} = t{a1;i1}");
    root_expr = binarize(res)->expr();
    REQUIRE(root_expr.is<Tensor>());
    // the deserialized ResultExpr's Amplitude picks up the Context's column
    // symmetry (Symm), so the programmatic reference must request it too --
    // programmatic ctors are Context-independent (see Tensor::Defaults)
    REQUIRE(root_expr.as<Tensor>() ==
            Tensor(L"Amplitude", bra(IndexList{L"i_1"}), ket(IndexList{L"a_1"}),
                   TensorSymmetries{.column = ColumnSymmetry::Symm}));
  }

  SECTION("scalar-tensor-canon-phase") {
    // Regression: binarize(Product) hardcoded canon_phase=1 for scalar*tensor
    // nodes instead of inheriting the tensor operand's real phase.
    // Subexpression reuse relies on that phase to reconcile sign-differing
    // duplicates, so the wrong phase silently produced a wrong result.
    auto check_phase_inheritance = [](std::wstring_view expr_str) {
      auto res = deserialize<ResultExpr>(
          std::wstring{L"Result{a3;i1,i2} = "} + std::wstring{expr_str},
          {.def_perm_symm = Symmetry::Antisymm});
      auto root = binarize(res);
      auto const& tensor_operand =
          root.left()->is_tensor() ? root.left() : root.right();
      // Sanity: this contraction must exercise phase=-1, else the CHECK
      // below would pass trivially even with the bug reintroduced.
      REQUIRE((int)tensor_operand->canon_phase() == -1);
      CHECK((int)root->canon_phase() == (int)tensor_operand->canon_phase());
    };
    check_phase_inheritance(
        L"1/2 R{a2;i1,i3} g{i3,a3;i2,a2}");  // numeric scalar
    check_phase_inheritance(
        L"R{a2;i1,i3} g{i3,a3;i2,a2} λ");  // Variable scalar
  }

  SECTION("K-conjugated non-Hermitian leaves over a complex basis") {
    // The parity trait normalizes a '꙳' basis-independently: under Even it
    // clears, under None it stays. A kept '꙳' over a complex basis is a
    // different operator's matrix, its own array: a plain leaf whose hash
    // differs from the unmarked twin's.
    Tensor t(L"t", bra{L"a_1"}, ket{L"i_1"},
             TensorSymmetries{.hermiticity = Hermiticity::NonHermitian,
                              .conjugation_parity = ConjugationParity::None});
    REQUIRE(t.base_field() == Field::Complex);

    // Even parity: the star leaves nothing behind, the leaf is the bare one
    Tensor e(L"t", bra{L"a_1"}, ket{L"i_1"});
    Tensor e_star = e;
    REQUIRE(e_star.kconjugate() == 1);
    REQUIRE_FALSE(e_star.kconjugated());
    REQUIRE(EvalExpr{e}.hash_value() == EvalExpr{e_star}.hash_value());

    Tensor t_star = t;
    REQUIRE(t_star.kconjugate() == 1);
    REQUIRE(t_star.kconjugated());
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    auto t_star_tree = binarize(ex<Tensor>(t_star));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    REQUIRE(t_star_tree.leaf());
    REQUIRE(t_star_tree->as_tensor().kconjugated());

    // a directly-constructed EvalExpr must not alias t and t꙳ onto one cache
    // slot
    REQUIRE(EvalExpr{t}.hash_value() != EvalExpr{t_star}.hash_value());

    // t and t⁺ share the bare array's slot: '⁺' decodes to {conj,
    // braket_swap} over the unmarked spelling, one provider array for both
    Tensor t_adj = t;
    REQUIRE(t_adj.adjoint() == 1);
    REQUIRE(t_adj.adjointed());
    REQUIRE(EvalExpr{t}.hash_value() == EvalExpr{t_adj}.hash_value());
    Tensor t_adj_star = t;
    REQUIRE(t_adj_star.adjoint() == 1);
    REQUIRE(t_adj_star.kconjugate() == 1);
    REQUIRE(t_adj_star.adjointed());
    REQUIRE(t_adj_star.kconjugated());
    REQUIRE(EvalExpr{t}.hash_value() != EvalExpr{t_adj_star}.hash_value());
    REQUIRE(EvalExpr{t_adj}.hash_value() != EvalExpr{t_adj_star}.hash_value());

    // both states: the '꙳' leaf is its own array and the adjoint channel
    // rides its transform
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    auto both = binarize(ex<Tensor>(t_adj_star));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    REQUIRE(both.leaf());
    REQUIRE_FALSE(both->as_tensor().adjointed());
    REQUIRE(both->as_tensor().kconjugated());
    REQUIRE(both->as_tensor().bra().at(0).label() == L"a_1");
    REQUIRE(both->hash_value() == t_star_tree->hash_value());
  }
  SECTION("an adjointed leaf in a binarized term") {
    // Regression: a tensor leaf can carry the '⁺' state without having been
    // produced by Tensor::adjoint() — e.g. when built from a label string
    // ending in '⁺' (the constructor adopts the mark into the bits).
    //
    // The leaf ctor keys off that state to strip it into the bare spelling
    // plus a {conj, braket_swap} transform, and that path must tolerate a
    // leaf that never went through Tensor::adjoint().
    auto expr = deserialize(L"1/2 g{i_1,i_2;a_1,a_2} t⁺{a_1;i_1} t{a_2;i_2}",
                            {.def_braket_symm = BraKetSymmetry::Nonsymm});
    REQUIRE(expr->is<Product>());

    bool has_adjointed_leaf = false;
    for (auto const& factor : expr->as<Product>().factors())
      has_adjointed_leaf |=
          factor->is<Tensor>() && factor->as<Tensor>().adjointed();
    REQUIRE(has_adjointed_leaf);

    // binarize() must not throw on this term:
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    REQUIRE_NOTHROW(binarize(expr));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  }

  SECTION("Power op") {
    // a real-basis registry: the tensors here pin BraKetSymmetry::Symm, which
    // over the (default) complex basis no trait derives
    [[maybe_unused]] auto const real_basis_scope = scoped_real_field_context();
    const TensorSymmetries dsym{.perm = Symmetry::Symm,
                                .braket = BraKetSymmetry::Symm,
                                .column = ColumnSymmetry::Symm};
    auto D = ex<Tensor>(L"D", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"}, dsym);
    auto p = pow(D, rational{-1});
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    auto tree = binarize(p);
    auto base_tree = binarize(D);
    auto p2_tree = binarize(pow(D, rational{-2}));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    REQUIRE_FALSE(tree.leaf());
    REQUIRE(tree->op_type() == EvalOp::Power);
    REQUIRE(tree->is_elementwise_power());
    REQUIRE(tree->is_tensor());
    REQUIRE(tree.left().leaf());
    REQUIRE(tree.left()->is_tensor());
    REQUIRE(tree.left()->as_tensor().label() == L"D");
    REQUIRE(tree.right().leaf());
    REQUIRE(tree.right()->is_constant());
    REQUIRE(power_exponent(tree) == rational{-1});
    CHECK(ranges::equal(tree->canon_indices(), tree.left()->canon_indices()));
    CHECK(tree->hash_value() != base_tree->hash_value());
    CHECK(tree->hash_value() != p2_tree->hash_value());
    // round trip, modulo the block canonicalization of the D leaf (its Symm
    // bra-ket symmetry lets it swap bra and ket)
    CHECK(*to_expr(tree) == *pow(to_expr(base_tree), rational{-1}));

    // power of an adjoint-marked base: Power over the bare leaf (no Adjoint
    // node, see EvalExpr(Tensor const&)); over this real basis the adjoint is
    // the exchange of the slots, so the leaf spells it as written and the
    // round trip below is exact
    Tensor t(L"t", bra{L"a_1"}, ket{L"i_1"}, Symmetry::Nonsymm,
             BraKetSymmetry::Nonsymm, ColumnSymmetry::Nonsymm);
    Tensor t_adj = t;
    (void)t_adj.adjoint();
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    auto pa = binarize(pow(ex<Tensor>(t_adj), rational{2}));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    REQUIRE(pa->op_type() == EvalOp::Power);
    REQUIRE(pa.left().leaf());
    CHECK(*to_expr(pa) == *pow(ex<Tensor>(t_adj), rational{2}));

    // a product containing a power binarizes; the power's slots are the base's
    auto M = ex<Tensor>(L"M", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"},
                        TensorSymmetries{.perm = Symmetry::Antisymm});
    auto ell = ResultExpr(Tensor(L"ℓ", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"},
                                 TensorSymmetries{.perm = Symmetry::Antisymm}),
                          M * p);
    REQUIRE_NOTHROW(binarize(ell));
    auto ell_tree = binarize(ell);
    REQUIRE(ell_tree->op_type() == EvalOp::Product);
    CHECK((ell_tree.left()->is_elementwise_power() ||
           ell_tree.right()->is_elementwise_power()));

    // the node phase is the base's canonicalization phase raised to the
    // exponent
    auto const asym = TensorSymmetries{.perm = Symmetry::Antisymm};
    auto A = ex<Tensor>(L"D", bra{L"a_1", L"i_1"}, ket{L"i_2", L"a_2"}, asym);
    auto A_sorted =
        ex<Tensor>(L"D", bra{L"i_1", L"a_1"}, ket{L"i_2", L"a_2"}, asym);
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    auto a2 = binarize(pow(A, rational{2}));
    auto a2_sorted = binarize(pow(A_sorted, rational{2}));
    auto am1 = binarize(pow(A, rational{-1}));
    auto half = binarize(pow(D, rational{1, 2}));
    auto third = binarize(pow(D, rational{1, 3}));
    auto zeroth = binarize(pow(D, rational{0}));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    REQUIRE(a2.left()->canon_phase() == -1);
    CHECK(a2->canon_phase() == 1);
    CHECK(am1->canon_phase() == -1);
    CHECK(a2->hash_value() == a2_sorted->hash_value());
    CHECK(a2_sorted->canon_phase() == 1);

    // fractional exponents are told apart; a zero exponent is still a node
    CHECK(half->hash_value() != third->hash_value());
    REQUIRE(zeroth->op_type() == EvalOp::Power);
    CHECK(power_exponent(zeroth) == rational{0});
  }

  SECTION("external hyperindices") {
    // t{i1,i2;a1,a3} T2{a2,a3;i1,i2}: i1,i2 appear in bra of t and ket of
    // T2 (multiply-appearing), a3 also multiply-appearing
    auto expr = deserialize(L"t{i1,i2;a1,a3} T2{a2,a3;i1,i2}");

    SECTION("without external indices") {
      // i1,i2,a3 are all contracted; result has only {a1,a2}
      SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
      auto tree = binarize(expr);
      SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
      REQUIRE(tree->is_tensor());
      auto const& ixs = tree->as_tensor().const_braket() |
                        ranges::views::transform(&Index::label) |
                        ranges::to<container::set<std::wstring_view>>;
      auto expected = std::initializer_list<std::wstring_view>{L"a_1", L"a_2"} |
                      ranges::to<container::set<std::wstring_view>>;
      REQUIRE(ixs == expected);
    }

    SECTION("with external indices") {
      // external={i1,i2}: only a3 is contracted; result has {a1,a2,i1,i2}
      // with i1,i2 in aux
      IndexSet ext;
      ext.emplace(Index{L"i_1"});
      ext.emplace(Index{L"i_2"});
      SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
      auto tree = binarize(expr, ext);
      SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
      REQUIRE(tree->is_tensor());
      auto const& t = tree->as_tensor();
      auto all_labels = t.const_indices() |
                        ranges::views::transform(&Index::label) |
                        ranges::to<container::set<std::wstring_view>>;
      auto expected = std::initializer_list<std::wstring_view>{L"a_1", L"a_2",
                                                               L"i_1", L"i_2"} |
                      ranges::to<container::set<std::wstring_view>>;
      REQUIRE(all_labels == expected);
      // hyperindices should be in aux (they appear in multiple slots)
      auto aux_labels = t.aux() | ranges::views::transform(&Index::label) |
                        ranges::to<container::set<std::wstring_view>>;
      REQUIRE(aux_labels.contains(L"i_1"));
      REQUIRE(aux_labels.contains(L"i_2"));
    }
  }

  SECTION("Sequant expression") {
    const auto& str_t1 = L"g_{a1,a2}^{a3,a4}";
    const auto& str_t2 = L"t_{a3,a4}^{i1,i2}";
    const auto& t1 = deserialize(str_t1);

    const auto& t2 = deserialize(str_t2);

    const auto& x1 = EvalExpr{t1->as<Tensor>()};
    const auto& x2 = EvalExpr{t2->as<Tensor>()};

    REQUIRE(*t1 == x1.expr()->as<Tensor>());
    REQUIRE(*t2 == x2.expr()->as<Tensor>());

    const auto& x3 = result_expr(x1, x2, EvalOp::Product);

    REQUIRE_NOTHROW(x3.expr()->as<Tensor>());

    const auto& prod_indices =
        x3.expr()->as<Tensor>().const_braket() |
        ranges::views::transform([](const auto& x) { return x.label(); }) |
        ranges::to<container::set<std::wstring_view>>;

    const auto& expected_indices =
        std::initializer_list<std::wstring_view>{L"i_1", L"i_2", L"a_1",
                                                 L"a_2"} |
        ranges::to<container::set<std::wstring_view>>;

    REQUIRE(x3.op_type() == EvalOp::Product);

    REQUIRE(prod_indices == expected_indices);

    const auto t4 = parse_tensor(L"g_{i3,i4}^{a3,a4}");
    const auto t5 = parse_tensor(L"I_{a1,a2,a3,a4}^{i1,i2,i3,i4}");

    const auto& x45 = result_expr(EvalExpr{t4}, EvalExpr{t5}, EvalOp::Product);
    const auto& x54 = result_expr(EvalExpr{t5}, EvalExpr{t4}, EvalOp::Product);

    REQUIRE(x45.to_latex() == deserialize(L"I_{a1,a2}^{i1,i2}")->to_latex());
    REQUIRE(x45.to_latex() == x54.to_latex());
  }

  SECTION("Hash value") {
    const auto t1 =
        parse_tensor(L"t_{i1}^{a1}", {.def_perm_symm = Symmetry::Antisymm});
    const auto t2 =
        parse_tensor(L"t_{i2}^{a2}", {.def_perm_symm = Symmetry::Antisymm});
    const auto t3 = parse_tensor(L"t_{i1,i2}^{a1,a2}",
                                 {.def_perm_symm = Symmetry::Antisymm});

    const auto& x1 = EvalExpr{t1};
    const auto& x2 = EvalExpr{t2};

    const auto& x12 = result_expr(x1, x2, EvalOp::Product);
    const auto& x21 = result_expr(x2, x1, EvalOp::Product);

    REQUIRE(x1.hash_value() == x2.hash_value());
    REQUIRE(x12.hash_value() == x21.hash_value());

    const auto& x3 = EvalExpr{t3};

    REQUIRE_FALSE(x1.hash_value() == x3.hash_value());
    REQUIRE_FALSE(x12.hash_value() == x3.hash_value());
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    auto tree1 = binarize(deserialize(L"A C"));
    auto tree2 = binarize(deserialize(L"A t{a1;i1}"));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END

    REQUIRE(tree1->hash_value() != tree2->hash_value());
  }

  SECTION("Symmetry of product") {
    // whole bra <-> ket contraction between two antisymmetric tensors
    const auto t1 = parse_tensor(L"g_{i3,i4}^{i1,i2}",
                                 {.def_perm_symm = Symmetry::Antisymm});
    const auto t2 = parse_tensor(L"t_{a1,a2}^{i3,i4}",
                                 {.def_perm_symm = Symmetry::Antisymm});

    const auto x12 = result_expr(EvalExpr{t1}, EvalExpr{t2}, EvalOp::Product);

    // todo:
    // REQUIRE(x12.expr()->as<Tensor>().symmetry() == Symmetry::Antisymm);
    REQUIRE(x12.expr()->as<Tensor>().symmetry() == Symmetry::Nonsymm);

    // whole bra <-> ket contraction between two symmetric tensors
    const auto t3 =
        deserialize(L"g_{i3,i4}^{i1,i2}", {.def_perm_symm = Symmetry::Symm})
            ->as<Tensor>();
    const auto t4 =
        deserialize(L"t_{a1,a2}^{i3,i4}", {.def_perm_symm = Symmetry::Symm})
            ->as<Tensor>();

    const auto x34 = result_expr(EvalExpr{t3}, EvalExpr{t4}, EvalOp::Product);

    // todo:
    // REQUIRE(x34.expr()->as<Tensor>().symmetry() == Symmetry::Symm);
    REQUIRE(x34.expr()->as<Tensor>().symmetry() == Symmetry::Nonsymm);

    // outer product of the same tensor
    const auto t5 =
        deserialize(L"f_{i1}^{a1}", {.def_perm_symm = Symmetry::Nonsymm})
            ->as<Tensor>();
    const auto t6 =
        deserialize(L"f_{i2}^{a2}", {.def_perm_symm = Symmetry::Nonsymm})
            ->as<Tensor>();

    const auto& x56 = result_expr(EvalExpr{t5}, EvalExpr{t6}, EvalOp::Product);

    // todo:
    // REQUIRE(x56.expr()->as<Tensor>().symmetry() == Symmetry::Antisymm);
    REQUIRE(x56.expr()->as<Tensor>().symmetry() == Symmetry::Nonsymm);

    // contraction of some indices from a bra to a ket
    const auto t7 = parse_tensor(L"g_{a1,a2}^{i1,a3}",
                                 {.def_perm_symm = Symmetry::Antisymm});
    const auto t8 =
        parse_tensor(L"t_{a3}^{i2}", {.def_perm_symm = Symmetry::Antisymm});

    const auto x78 = result_expr(EvalExpr{t7}, EvalExpr{t8}, EvalOp::Product);
    REQUIRE(x78.expr()->as<Tensor>().symmetry() == Symmetry::Nonsymm);

    // whole bra <-> ket contraction between symmetric and antisymmetric tensors
    auto const t9 =
        deserialize(L"g_{a1,a2}^{a3,a4}", {.def_perm_symm = Symmetry::Antisymm})
            ->as<Tensor>();
    auto const t10 =
        deserialize(L"t_{a3,a4}^{i1,i2}", {.def_perm_symm = Symmetry::Symm})
            ->as<Tensor>();
    auto const x910 = result_expr(EvalExpr{t9}, EvalExpr{t10}, EvalOp::Product);
    // todo:
    // REQUIRE(x910.expr()->as<Tensor>().symmetry() == Symmetry::Symm);
    REQUIRE(x910.expr()->as<Tensor>().symmetry() == Symmetry::Nonsymm);
  }

  SECTION("Debug") {
    auto t1 = EvalExpr{deserialize(L"O{a_1<i_1,i_2>;a_3<i_3,i_2>}",
                                   {.def_perm_symm = Symmetry::Nonsymm})
                           ->as<Tensor>()};
    auto t2 = EvalExpr{deserialize(L"O{a_2<i_1,i_2>;a_4<i_3,i_2>}",
                                   {.def_perm_symm = Symmetry::Nonsymm})
                           ->as<Tensor>()};

    REQUIRE_NOTHROW(result_expr(t1, t2, EvalOp::Product));
  }
}

TEST_CASE("leaf lowering of the core states", "[eval_expr]") {
  using namespace sequant;
  auto ctx = set_scoped_default_context(
      Context{get_default_context()}.set(AssertStrictBraKetSymmetry::No));
  SECTION("adjointed leaf: {conj, braket_swap} over the bare array") {
    Tensor t(L"t", bra{L"a_1"}, ket{L"i_1"});  // NonHermitian by default
    Tensor t_adj = t;
    REQUIRE(t_adj.adjoint() == 1);
    REQUIRE(t_adj.adjointed());
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    auto tree = binarize(ex<Tensor>(t_adj));
    auto bare = binarize(ex<Tensor>(t));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    REQUIRE(tree.leaf());
    REQUIRE_FALSE(tree->as_tensor().adjointed());  // the bare array
    REQUIRE(tree->as_tensor().bra()[0].label() == L"a_1");
    REQUIRE(tree->canon_transform().conj);
    REQUIRE(tree->canon_transform().braket_swap);
    REQUIRE(tree->hash_value() == bare->hash_value());  // one slot
    REQUIRE(bare->canon_transform().trivial());
    // the decoder is an involution on a leaf: the denoted spelling is what
    // was written
    REQUIRE(*tree->denoted_expr() == t_adj);
  }
  SECTION("adjointed leaf moved onto a real basis: it arrives normalized") {
    // transform_indices re-normalizes the states over the new slots' field, so
    // the decoder never sees a '⁺' over a real basis: the coset rule has
    // already traded it for a '꙳' on the slots as written, which the parity
    // keeps (None) or consumes (the default)
    container::map<Index, Index> to_real{
        {Index{L"a_1"}, idx(L"a_1", Field::Real)},
        {Index{L"i_1"}, idx(L"i_1", Field::Real)}};
    auto moved_onto_real = [&to_real](ConjugationParity parity) {
      Tensor t(L"t", bra{L"a_1"}, ket{L"i_1"},
               TensorSymmetries{.conjugation_parity = parity});
      REQUIRE(t.adjoint() == 1);
      REQUIRE(t.adjointed());
      REQUIRE(t.transform_indices(to_real));
      REQUIRE(t.base_field() == Field::Real);
      REQUIRE_FALSE(t.adjointed());
      REQUIRE(t.bra()[0].label() == L"a_1");
      return t;
    };

    // the default parity consumes the star: a stateless leaf, no transform
    Tensor even = moved_onto_real(ConjugationParity::Even);
    REQUIRE_FALSE(even.kconjugated());
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    auto even_tree = binarize(ex<Tensor>(even));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    REQUIRE(even_tree.leaf());
    REQUIRE_FALSE(even_tree->op_type().has_value());
    REQUIRE(even_tree->canon_transform().trivial());
    REQUIRE(even_tree->as_tensor().bra()[0].label() == L"a_1");

    // an indefinite parity keeps it: the conjugation rides the transform,
    // over the identity layout
    Tensor none = moved_onto_real(ConjugationParity::None);
    REQUIRE(none.kconjugated());
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    auto none_tree = binarize(ex<Tensor>(none));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    REQUIRE(none_tree.leaf());
    REQUIRE(none_tree->canon_transform().conj);
    REQUIRE_FALSE(none_tree->canon_transform().braket_swap);
    REQUIRE_FALSE(none_tree->as_tensor().adjointed());
    REQUIRE_FALSE(none_tree->as_tensor().kconjugated());
    REQUIRE(none_tree->as_tensor().bra()[0].label() == L"a_1");
  }
  SECTION("K-conjugated leaf over a real basis: {conj}, identity layout") {
    // a real-basis '꙳' survives only where the hermiticity is indefinite:
    // a definite one reduces it through the coset rule
    Index a = idx(L"a_1", Field::Real), i = idx(L"i_1", Field::Real);
    Tensor t(L"t", bra{a}, ket{i},
             TensorSymmetries{.conjugation_parity = ConjugationParity::None});
    Tensor tk = t;
    REQUIRE(tk.kconjugate() == 1);
    REQUIRE(tk.kconjugated());
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    auto tree = binarize(ex<Tensor>(tk));
    auto bare = binarize(ex<Tensor>(t));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    REQUIRE(tree.leaf());
    REQUIRE_FALSE(tree->as_tensor().kconjugated());
    REQUIRE(tree->canon_transform() == CanonTransform{.conj = true});
    REQUIRE(tree->hash_value() == bare->hash_value());
    REQUIRE(tree->canon_indices() == bare->canon_indices());  // identity layout
    REQUIRE(*tree->denoted_expr() == tk);
  }
  SECTION("K-conjugated leaf over a complex basis: its own array") {
    Tensor t(L"t", bra{L"a_1"}, ket{L"i_1"},
             TensorSymmetries{.conjugation_parity = ConjugationParity::None});
    Tensor tk = t;
    REQUIRE(tk.kconjugate() == 1);
    REQUIRE(tk.kconjugated());
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    auto a = binarize(ex<Tensor>(t)), b = binarize(ex<Tensor>(tk));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    REQUIRE(b.leaf());
    REQUIRE(b->as_tensor().kconjugated());    // the state stays on the array
    REQUIRE(b->canon_transform().trivial());  // no transform serves it
    REQUIRE(a->hash_value() != b->hash_value());
    REQUIRE(*b->denoted_expr() == tk);
  }
  SECTION("adjointed and K-conjugated over a complex basis compose") {
    Tensor t(L"t", bra{L"a_1"}, ket{L"i_1"},
             TensorSymmetries{.conjugation_parity = ConjugationParity::None});
    Tensor tk = t;
    REQUIRE(tk.kconjugate() == 1);
    Tensor both = tk;
    REQUIRE(both.adjoint() == 1);
    REQUIRE(both.adjointed());
    REQUIRE(both.kconjugated());
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    auto tree = binarize(ex<Tensor>(both)), star = binarize(ex<Tensor>(tk));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    REQUIRE(tree.leaf());
    // the array is t꙳, the transform the adjoint channel
    REQUIRE(tree->as_tensor().kconjugated());
    REQUIRE_FALSE(tree->as_tensor().adjointed());
    REQUIRE(tree->canon_transform().conj);
    REQUIRE(tree->canon_transform().braket_swap);
    REQUIRE(tree->hash_value() == star->hash_value());
    REQUIRE(*tree->denoted_expr() == both);
  }
  SECTION("the parity keys an imaginary leaf apart over a real basis") {
    // Over a real basis an Odd-parity array is imaginary while the Even one is
    // real, so the two are different arrays and the leaf hash separates them.
    // Even and None both leave the hash alone, so they key alike.
    Index i = idx(L"i_1", Field::Real), j = idx(L"i_2", Field::Real);
    auto leaf_hash = [&i, &j](ConjugationParity parity) {
      Tensor p(L"p", bra{i}, ket{j},
               TensorSymmetries{.conjugation_parity = parity});
      SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
      auto tree = binarize(ex<Tensor>(p));
      SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
      REQUIRE(tree.leaf());
      return tree->hash_value();
    };
    REQUIRE(leaf_hash(ConjugationParity::Even) !=
            leaf_hash(ConjugationParity::Odd));
    REQUIRE(leaf_hash(ConjugationParity::Even) ==
            leaf_hash(ConjugationParity::None));
  }
}

TEST_CASE("no eval op performs a conjugation", "[eval_expr]") {
  using namespace sequant;
  auto ctx = set_scoped_default_context(
      Context{get_default_context()}.set(AssertStrictBraKetSymmetry::No));
  // The IR's conjugation-bearing ops are the projections Re and Im, which are
  // not invertible and so cannot ride in a CanonTransform. Every invertible
  // conjugation channel does ride there: an adjointed factor lowers to a leaf
  // over the bare array carrying {conj, braket_swap}, not to an op of its own.
  Tensor t(L"t", bra{L"a_1"}, ket{L"i_1"});
  Tensor t_adj = t;
  REQUIRE(t_adj.adjoint() == 1);
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  auto node =
      binarize(ex<Tensor>(t_adj) * ex<Tensor>(L"w", bra{L"a_1"}, ket{L"i_1"}));
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  REQUIRE(node->op_type() == EvalOp::Product);
  std::size_t leaves = 0;
  std::size_t conjugating_leaves = 0;
  node.visit([&leaves, &conjugating_leaves](auto const& n) {
    if (n.leaf()) {
      ++leaves;
      if (n->canon_transform().conj) {
        ++conjugating_leaves;
        // the adjoint channel: a bra-ket exchange over an array the provider
        // serves unconjugated
        REQUIRE(n->canon_transform().braket_swap);
        REQUIRE_FALSE(n->as_tensor().adjointed());
        REQUIRE_FALSE(n->as_tensor().kconjugated());
      }
      return;
    }
    REQUIRE((n->op_type() == EvalOp::Product || n->op_type() == EvalOp::Sum ||
             n->op_type() == EvalOp::RealPart ||
             n->op_type() == EvalOp::ImagPart));
  });
  REQUIRE(leaves == 2);  // no sentinel child
  REQUIRE(conjugating_leaves == 1);
}

TEST_CASE("eval_expr_node_slice_mask_typed", "[EvalExpr][batched-here]") {
  using namespace sequant;
  auto const tnsr =
      parse_tensor(L"g{i_1,a_1;i_2,a_2}", {.def_perm_symm = Symmetry::Nonsymm});
  EvalExpr node{tnsr};
  container::svector<std::pair<Index, BatchModeType>> modes{
      {Index{L"a_1"}, BatchModeType::Contracted},
      {Index{L"i_1"}, BatchModeType::External}};
  node.set_node_slice_mask(modes);
  REQUIRE(node.node_slice_mask().size() == 2);
  REQUIRE(node.node_slice_mask()[0].second == BatchModeType::Contracted);
  REQUIRE(node.node_slice_mask()[1].second == BatchModeType::External);
}

// The cases below build eval trees straight from expressions: the head layout
// is irrelevant to what they check (slot identity, transforms, phases), so
// the deprecated binarize(ExprPtr) is used on purpose.
SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
TEST_CASE("eval_expr_conjugation_state_identity",
          "[EvalExpr][conjugate-state]") {
  // The Gram overlap of a Hermitian C is spelled with the adjoint (a
  // Conjugate tensor's bundles are not interchangeable, so a ket-ket
  // contraction is not a spelling of it): C{a_1;p} C⁺{p;a_2} and
  // C⁺{p;a_1} C{a_2;p} are one tensor S up to the named relabeling
  // a_1 <-> a_2 (its slots are "index of the unconjugated factor" and "index
  // of the conjugated factor"), so they may share one eval-node hash and
  // cache slot -- but only if their canonical layouts put the unconjugated
  // factor's index in the same slot. Were the two spellings the same coloured
  // graph with an automorphism exchanging the factors, bliss would pin the
  // slot order by the index labels alone, and the same buffer would be read
  // as S by one occurrence and as S^T* by the other (identical only for real
  // C). Regression for the Kramers-restricted CSV inter-pair overlap.
  using namespace sequant;

  auto C = [](std::wstring_view ext) {
    return ex<Tensor>(L"C", bra{Index{ext}}, ket{Index{L"p_1"}},
                      Symmetry::Nonsymm, BraKetSymmetry::Conjugate,
                      ColumnSymmetry::Symm);
  };
  // the adjoint of a Hermitian C is the bra/ket exchange, no state left
  auto Cadj = [&C](std::wstring_view ext) {
    auto t = C(ext);
    REQUIRE(t->as<Tensor>().adjoint() == 1);
    REQUIRE_FALSE(t->as<Tensor>().adjointed());
    REQUIRE(t->as<Tensor>().bra()[0].label() == L"p_1");
    return t;
  };

  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  auto A = binarize(C(L"a_1") * Cadj(L"a_2"));  // S(a_1, a_2)
  auto B = binarize(Cadj(L"a_1") * C(L"a_2"));  // S(a_2, a_1)
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  REQUIRE(!A.leaf());
  REQUIRE(!B.leaf());
  REQUIRE(A->canon_indices().size() == 2);
  REQUIRE(B->canon_indices().size() == 2);

  // slot of the unconjugated factor's index in the canonical layout
  auto unconj_slot = [](auto const& node, Index const& unconj_idx) {
    auto const& ci = node->canon_indices();
    return std::distance(ci.begin(),
                         std::find(ci.begin(), ci.end(), unconj_idx));
  };
  auto const slot_A = unconj_slot(A, Index{L"a_1"});
  auto const slot_B = unconj_slot(B, Index{L"a_2"});
  REQUIRE(slot_A < 2);
  REQUIRE(slot_B < 2);

  // same value up to relabeling: one identity ...
  REQUIRE(A->hash_value() == B->hash_value());
  // ... and a layout that agrees on which slot is the unconjugated one
  REQUIRE(slot_A == slot_B);

  // a genuinely different tensor is kept apart: for a non-Hermitian C the
  // '⁺' stays, and C{a_1;p} C⁺{p;a_2} (an adjointed leaf inside the product)
  // is not C{a_1;p} C{p;a_2}
  auto N = [](std::wstring_view b, std::wstring_view k) {
    return ex<Tensor>(L"C", bra{Index{b}}, ket{Index{k}},
                      TensorSymmetries{.hermiticity = Hermiticity::NonHermitian,
                                       .column = ColumnSymmetry::Symm});
  };
  auto Nadj = N(L"a_2", L"p_1");
  REQUIRE(Nadj->as<Tensor>().adjoint() == 1);
  REQUIRE(Nadj->as<Tensor>().adjointed());
  REQUIRE(Nadj->as<Tensor>().bra()[0].label() == L"p_1");
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  auto D = binarize(N(L"a_1", L"p_1") * Nadj);
  auto E = binarize(N(L"a_1", L"p_1") * N(L"p_1", L"a_2"));
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  REQUIRE(D.right().leaf());
  REQUIRE(D->hash_value() != E->hash_value());
}

TEST_CASE("kramers_leaf_slot_identity", "[eval_expr][kramers]") {
  // a down-first Kramers leaf occupies the SAME eval slot as its up-first
  // partner and reads it as its time-reversal image (all modes flavoured: the
  // conjugate, read at the partner spaces) with the sign of its down slots
  using namespace sequant;
  auto isr = mbpt::make_min_sr_spaces(mbpt::SpinConvention::None);
  mbpt::add_fermi_spin(*isr);
  Context ctx = get_default_context();
  ctx.set(isr);
  auto mk = [](std::wstring_view b, std::wstring_view k, BraKetSymmetry bks) {
    return Tensor(L"C", bra{Index(b)}, ket{Index(k)}, Symmetry::Nonsymm, bks,
                  ColumnSymmetry::Nonsymm, KramersSymmetry::TimeReversal);
  };
  // the transform taking the value of y to that of x, both read from one
  // stored value
  auto relation = [](EvalExpr const& x, EvalExpr const& y) {
    return compose(x.canon_transform(), inverse(y.canon_transform()));
  };
  using modes = container::svector<HalfExchange>;
  CanonTransform const flip{.time_reversed =
                                modes{HalfExchange::None, HalfExchange::None}};
  // OFF by default: the leaf provider serves as_tensor()'s spelling and the
  // transform's labels must match the sibling's, which a flavor flip breaks
  // unless the provider itself aliases the partner block (serving-level
  // aliasing); so the leaf fold is an explicit opt-in
  {
    auto resetter = set_scoped_default_context(ctx);
    EvalExpr eu{mk(L"a↑_1", L"a↓_2", BraKetSymmetry::Nonsymm)};
    EvalExpr ed{mk(L"a↓_1", L"a↑_2", BraKetSymmetry::Nonsymm)};
    REQUIRE(eu.hash_value() != ed.hash_value());
    REQUIRE(ed.canon_transform().trivial());
  }
  ctx.set(
      CanonicalizeOptions{.fold_kramers_eval_leaves =
                              CanonicalizeOptions::FoldKramersEvalLeaves::Yes});
  auto resetter = set_scoped_default_context(ctx);
  for (auto bks : {BraKetSymmetry::Nonsymm, BraKetSymmetry::Conjugate}) {
    // C(down,up) = -conj(C(up,down)) read at the partner spaces: one slot
    // flipped from down. A Hermitian C reads it the same way: the
    // time-reversal orientation comes before the up-row bra<->ket exchange
    // (decided on the representative's labels), so the two partners are one
    // stored spelling, related by the time reversal (C{a↓;a↑} = conj
    // C{a↑;a↓} swapped holds as well, but is not the route taken)
    EvalExpr eu{mk(L"a↑_1", L"a↓_2", bks)};
    EvalExpr ed{mk(L"a↓_1", L"a↑_2", bks)};
    REQUIRE(eu.hash_value() == ed.hash_value());
    REQUIRE(relation(ed, eu) == compose(CanonTransform{.phase = -1}, flip));
    // C(down,down) = +conj(C(up,up)): two slots flipped from down
    EvalExpr euu{mk(L"a↑_1", L"a↑_2", bks)};
    EvalExpr edd{mk(L"a↓_1", L"a↓_2", bks)};
    REQUIRE(euu.hash_value() == edd.hash_value());
    REQUIRE(relation(edd, euu) == flip);
    // distinct families stay distinct
    REQUIRE(eu.hash_value() != euu.hash_value());
    // expr() is the STORED spelling -- what a leaf provider fetches -- while
    // canon_indices() carries the as-written labels (the parent contracts by
    // label; TA matches annotations, not spellings), so the served array
    // read through the transform denotes the as-written value. (For a
    // Conjugate tensor the braket fold may swap bra and ket, so label SETS
    // are the invariant, not slot positions.)
    auto const& ed_t = ed.expr()->as<Tensor>();
    REQUIRE(!ed_t.kconjugated());
    REQUIRE(!ed_t.adjointed());
    auto has_label = [&](std::wstring_view lbl) {
      return ranges::any_of(ed.canon_indices(), [&](Index const& i) {
        return i.full_label() == lbl;
      });
    };
    REQUIRE(has_label(L"a↓_1"));
    REQUIRE(has_label(L"a↑_2"));
  }
  // a product over a down-flavored dummy still contracts: the folded leaf
  // shares the slot of its image while its labels keep matching the sibling
  {
    auto f_dn = Tensor(L"f", bra{Index(L"a↓_1")}, ket{Index(L"i↑_1")},
                       Symmetry::Nonsymm, BraKetSymmetry::Nonsymm,
                       ColumnSymmetry::Nonsymm, KramersSymmetry::TimeReversal);
    auto f_up = Tensor(L"f", bra{Index(L"a↑_1")}, ket{Index(L"i↓_1")},
                       Symmetry::Nonsymm, BraKetSymmetry::Nonsymm,
                       ColumnSymmetry::Nonsymm, KramersSymmetry::TimeReversal);
    auto t = Tensor(L"t", bra{Index(L"i↑_1")}, ket{Index(L"a↓_1")},
                    Symmetry::Nonsymm, BraKetSymmetry::Nonsymm,
                    ColumnSymmetry::Nonsymm, KramersSymmetry::TimeReversal);
    auto root = binarize(ex<Tensor>(f_dn) * ex<Tensor>(t));
    REQUIRE(root->result_type() == ResultType::Scalar);
    REQUIRE(root->canon_indices().empty());
    auto const& f_leaf =
        root.left()->as_tensor().label() == L"f" ? root.left() : root.right();
    REQUIRE(f_leaf->hash_value() == EvalExpr{f_up}.hash_value());
    REQUIRE(f_leaf->canon_transform().time_reversed);
    REQUIRE(f_leaf->canon_transform().phase == -1);
  }
}

TEST_CASE("sum_placeholder_is_spelled_in_its_layout", "[eval_expr][sum]") {
  auto lax_braket = sequant::tests::scoped_lax_braket_pairing();
  // A sum hands up its FIRST summand's canonical layout, and the tensor that
  // stands for it in an enclosing network has its slots in the order of that
  // layout (factor_in_canonical_layout in eval_expr.cpp; the sum's own
  // expr() has them sorted by label). Two relabeled copies of one sum share
  // a slot (their hashes are label-blind) while their values are transposes
  // of each other: here the column symmetry of g lets a_1 and a_2 trade bra
  // slots, and the ket slots (a_3 vs p_1) pin which column is which. Were
  // the network to see the label-sorted expr() instead, the two would
  // coincide, an enclosing product would get ONE slot with ONE layout for
  // both, and a cache would serve one value for the other untransposed
  // (HSeOH PNS-CCD, (vv|vv) ladder kept 4-center, 2026-09-04).
  using namespace sequant;
  auto const bracket = [](std::wstring const& cs) {
    return ex<Sum>(ExprPtrList{deserialize(L"g{a_5,a_6;a_7,a_8}:N-C-S" + cs),
                               deserialize(L"h{a_5,a_6;a_7,a_8}:N-C-S" + cs)});
  };
  auto const product = [](ExprPtr const& sum) {
    return ex<Product>(
        ExprPtrList{sum, deserialize(L"t{a_3,p_1;i_1,i_2}:A-N-S")});
  };
  auto const PA = binarize(product(
      bracket(L" * C{a_5;a_1} * C{a_6;a_2} * C{a_7;a_3} * C{a_8;p_1}")));
  auto const PB = binarize(product(
      bracket(L" * C{a_5;a_2} * C{a_6;a_1} * C{a_7;a_3} * C{a_8;p_1}")));
  auto const swap12 = [](Index::index_vector v) {
    for (auto& ix : v) {
      if (ix.label() == L"a_1")
        ix = Index(L"a_2");
      else if (ix.label() == L"a_2")
        ix = Index(L"a_1");
    }
    return v;
  };
  auto const labels = [](Index::index_vector const& v) {
    std::wstring out;
    for (auto const& ix : v) out += std::wstring(ix.full_label()) + L" ";
    return toUtf8(out);
  };
  auto const& SA = *PA.left();
  auto const& SB = *PB.left();
  REQUIRE(SA.op_type() == EvalOp::Sum);
  REQUIRE(SB.op_type() == EvalOp::Sum);
  INFO("SA layout " << labels(SA.canon_indices()) << " placeholder "
                    << toUtf8(to_latex(SA.expr())));
  INFO("SB layout " << labels(SB.canon_indices()) << " placeholder "
                    << toUtf8(to_latex(SB.expr())));
  // relabeled copies of one sum: one slot, transposed layouts
  REQUIRE(SA.hash_value() == SB.hash_value());
  REQUIRE(SB.canon_indices() == swap12(SA.canon_indices()));
  // ... and the enclosing products share a slot with transposed layouts too,
  // whatever order the sums' own placeholders spell their slots in
  INFO("PA layout " << labels(PA->canon_indices()));
  INFO("PB layout " << labels(PB->canon_indices()));
  REQUIRE(PA->hash_value() == PB->hash_value());
  CHECK(PB->canon_indices() == swap12(PA->canon_indices()));
  // The two products ARE one cache slot: the buffer of one, read under the
  // other's labels, is the other's value (plain externals)
  using node_t = std::remove_cvref_t<decltype(PA)>;
  TreeNodeEqualityComparator<node_t> same;
  REQUIRE(same(PA, PA));
  REQUIRE(same(PA, PB));
}

TEST_CASE("twins_whose_composites_carry_the_swapped_externals_are_one_value",
          "[eval_expr][cache]") {
  auto lax_braket = sequant::tests::scoped_lax_braket_pairing();
  // CSV/PNS composites carry their pair as proto indices, so the inner tile
  // at outer position (p,q) is the pair-(p,q) block. Two relabeled twins that
  // lay the pair out as (i_1,i_2) and (i_2,i_1) are one value: each lists its
  // own labels in the stored (canonical) order, position by position, so the
  // twin reads the stored array at the positions of its own labels, and the
  // inner tile it finds at (p,q) is the pair-(q,p) block of the other, the
  // same block, a pair space being the same for both orders of its labels.
  // (A measurement of 2026-09-05, HSeOH PNS-MP1, found |R| 0.579 instead of
  // 0.293 with twins served for each other; the measurements behind the
  // time-reversal identity, 2026-12-02, find the twins equal to 3e-17.)
  using namespace sequant;
  auto const X = binarize(ex<Product>(
      ExprPtrList{deserialize(L"f{i_1;i_3}:N-N-N"),
                  deserialize(L"t{a_1<i_1,i_2>,a_2<i_1,i_2>;i_3,i_2}:N-N-N")}));
  auto const Y = binarize(ex<Product>(
      ExprPtrList{deserialize(L"f{i_2;i_3}:N-N-N"),
                  deserialize(L"t{a_1<i_1,i_2>,a_2<i_1,i_2>;i_3,i_1}:N-N-N")}));
  auto const labels = [](Index::index_vector const& v) {
    std::wstring out;
    for (auto const& ix : v) out += std::wstring(ix.full_label()) + L" ";
    return toUtf8(out);
  };
  // Y is X with i_1 and i_2 exchanged
  auto const exchanged = [](Index::index_vector const& v) {
    auto const swap = [](Index const& ix) {
      return ix.label() == L"i_1"   ? Index(L"i_2")
             : ix.label() == L"i_2" ? Index(L"i_1")
                                    : ix;
    };
    Index::index_vector out;
    for (auto const& ix : v) {
      if (!ix.has_proto_indices()) {
        out.push_back(swap(ix));
        continue;
      }
      container::vector<Index> protos;
      for (auto const& p : ix.proto_indices()) protos.push_back(swap(p));
      out.push_back(Index(std::wstring(ix.label()), std::move(protos)));
    }
    return out;
  };
  INFO("X layout " << labels(X->canon_indices()));
  INFO("Y layout " << labels(Y->canon_indices()));
  REQUIRE(X->hash_value() == Y->hash_value());  // one value
  CHECK(Y->canon_indices() == exchanged(X->canon_indices()));
  using node_t = std::remove_cvref_t<decltype(X)>;
  TreeNodeEqualityComparator<node_t> same;
  REQUIRE(same(X, X));
  REQUIRE(same(X, Y));
}

SEQUANT_PRAGMA_IGNORE_DEPRECATED_END

// binarize(Sum const&, ...)'s make_sum
// lambda used to capture its prefix-hash range (imed_hashes(hvals)) as a
// LAZY, stateful view; ranges::at(hs, ++i) re-begin()s that view on every
// access, which re-drives inits' internal mutable `++n` counter and
// silently drops the LAST summand from the running hash -- so two Sums
// differing only in their last summand collided on hash_value(). The
// Product path in this same file already materializes its prefix-hash
// range eagerly (`auto const hs = imed_hashes(hvals) | ranges::to_vector;`)
// and was unaffected.
TEST_CASE("Sum-node hash is sensitive to every summand",
          "[eval][binarize][hash]") {
  using namespace sequant;

  auto const root = [](std::wstring_view s) {
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    return binarize(deserialize(s));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  };

  auto const last_a = root(L"(a * b) + c");  // differ in LAST summand
  auto const last_b = root(L"(a * b) - c");
  auto const first_a = root(L"c + (a * b)");  // differ in FIRST summand
  auto const first_b = root(L"d + (a * b)");  // (already worked pre-fix)

  CHECK(last_a->hash_value() != last_b->hash_value());
  CHECK(first_a->hash_value() != first_b->hash_value());
  // (a*b)+c and c+(a*b) are the same multiset of summands -> same hash.
  CHECK(last_a->hash_value() == first_a->hash_value());
}

TEST_CASE("a Sum factor places the proto-indices of its slots",
          "[eval][binarize][hash]") {
  using namespace sequant;

  auto const root = [](std::wstring const& s) {
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    return binarize(
        deserialize<ExprPtr>(s, {.def_perm_symm = Symmetry::Nonsymm,
                                 .def_braket_symm = BraKetSymmetry::Nonsymm,
                                 .def_col_symm = ColumnSymmetry::Nonsymm}));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  };
  // the sum over the dummies a7, a8 that depend on i, contracted with T
  auto const product = [&root](std::wstring const& i, std::wstring const& t) {
    return root(L"(P{a1<i1,i2>;a7<" + i + L">} * Q{a7<" + i +
                L">;a3<i1,i2>} + K{a1<i1,i2>;a8<" + i + L">} * L{a8<" + i +
                L">;a3<i1,i2>}) * T{a3<i1,i2>;a5<" + t + L">}");
  };

  // the two sums are relabelings of each other, i1 <-> i2, and one value
  REQUIRE(product(L"i1", L"i1").left()->hash_value() ==
          product(L"i2", L"i1").left()->hash_value());
  // ... each laying out its own labels in the stored order: the second reads
  // the stored value by position with i1 and i2 exchanged
  {
    auto const exchanged = [](Index::index_vector v) {
      for (auto& ix : v) {
        auto const swap = [](Index const& x) {
          return x.label() == L"i_1"   ? Index(L"i_2")
                 : x.label() == L"i_2" ? Index(L"i_1")
                                       : x;
        };
        if (!ix.has_proto_indices()) {
          ix = swap(ix);
          continue;
        }
        container::vector<Index> protos;
        for (auto const& p : ix.proto_indices()) protos.push_back(swap(p));
        ix = Index(std::wstring(ix.label()), std::move(protos));
      }
      return v;
    };
    CHECK(product(L"i2", L"i1").left()->canon_indices() ==
          exchanged(product(L"i1", L"i1").left()->canon_indices()));
  }
  // which of the two T depends on tells the products of one sum apart
  CHECK(product(L"i1", L"i1")->hash_value() !=
        product(L"i1", L"i2")->hash_value());
  // as it does the products of the two sums with one T
  CHECK(product(L"i1", L"i1")->hash_value() !=
        product(L"i2", L"i1")->hash_value());
  // the products that are relabelings of each other are one value
  CHECK(product(L"i1", L"i1")->hash_value() ==
        product(L"i2", L"i2")->hash_value());
  CHECK(product(L"i1", L"i2")->hash_value() ==
        product(L"i2", L"i1")->hash_value());
}

TEST_CASE("an index of two slots may also be a proto-index of a Sum factor",
          "[eval][binarize]") {
  using namespace sequant;

  auto const parse = [](std::wstring const& s) {
    return deserialize<ExprPtr>(s, {.def_perm_symm = Symmetry::Nonsymm,
                                    .def_braket_symm = BraKetSymmetry::Nonsymm,
                                    .def_col_symm = ColumnSymmetry::Nonsymm});
  };
  // i3 connects a slot of f with a slot of t and stays open, since the result
  // depends on it through a4<i2,i3>. The modes of the sum depend on it too,
  // so the tensor that stands for the sum in the network of the product
  // carries it in an aux slot: a third slot, which is no slot of a vector
  // space. The term that couples the pairs of a PNS-MP2 residual over
  // localized occupied spinors has this shape.
  auto const expr = parse(
      L"f{i3;i1} * ((P{a1<i1,i2>;a7} * Q{a7;a3<i2,i3>} + "
      L"K{a1<i1,i2>;a8} * L{a8;a3<i2,i3>}) * "
      L"t{a3<i2,i3>,a4<i2,i3>;i3,i2})");
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  auto const root = binarize(expr);
  REQUIRE(root->is_tensor());
  auto const open = [&root](std::wstring_view label) {
    return std::ranges::any_of(
        root->canon_indices(),
        [&label](Index const& ix) { return ix.label() == label; });
  };
  CHECK(open(L"i_1"));
  CHECK(open(L"i_2"));
  CHECK(open(L"i_3"));

  // an open index in more than two slots of vector spaces is still refused
  IndexSet kept;
  kept.emplace(Index{L"i_1"});
  REQUIRE_THROWS_WITH(
      binarize(parse(L"T{a1;i1} * U{a2;i1} * V{a3;i1}"), kept),
      Catch::Matchers::ContainsSubstring("hyperindices are not supported"));
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
}

TEST_CASE("a Sum factor leaves the open indices of a product as a leaf does",
          "[eval][binarize]") {
  using namespace sequant;

  // the indices of the result of a product, none if it is a scalar
  auto const open = [](std::wstring const& s) {
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    auto const root = binarize(
        deserialize<ExprPtr>(s, {.def_perm_symm = Symmetry::Nonsymm,
                                 .def_braket_symm = BraKetSymmetry::Nonsymm,
                                 .def_col_symm = ColumnSymmetry::Nonsymm}));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    std::set<std::wstring> labels;
    if (root->is_tensor())
      for (auto const& ix : root->canon_indices())
        labels.emplace(ix.full_label());
    return labels;
  };

  // i1 is in one slot, of X, and the other factor depends on it through
  // a1<i1,i2>: i1 is open whether that factor is a leaf or a sum. The tensor
  // that stands for the sum in the network of the product carries i1 in an
  // aux slot, to place it, and that slot makes no contracted index of i1.
  auto const leaf = open(L"X{i1;a1<i1,i2>} * K{a1<i1,i2>;a2<i2>}");
  REQUIRE(leaf.contains(L"i_1"));
  REQUIRE(leaf.contains(L"i_2"));
  CHECK(open(L"X{i1;a1<i1,i2>} * (K{a1<i1,i2>;a2<i2>} + "
             L"L{a1<i1,i2>;a2<i2>})") == leaf);

  // likewise i1 and i2 that are in no slot at all, on which two sums depend
  auto const pair = open(L"K{a1<i1,i2>;a2<i1,i2>} * M{a2<i1,i2>;a1<i1,i2>}");
  REQUIRE(pair == std::set<std::wstring>{L"i_1", L"i_2"});
  CHECK(open(L"(K{a1<i1,i2>;a2<i1,i2>} + L{a1<i1,i2>;a2<i1,i2>}) * "
             L"(M{a2<i1,i2>;a1<i1,i2>} + N{a2<i1,i2>;a1<i1,i2>})") == pair);

  // an index in a slot of each of two tensors is contracted in either form
  auto const contracted =
      open(L"X{i1;a1<i1,i2>} * K{a1<i1,i2>;a2<i2>} * Y{a2<i2>;i1}");
  REQUIRE(contracted == std::set<std::wstring>{L"i_2"});
  CHECK(open(L"X{i1;a1<i1,i2>} * (K{a1<i1,i2>;a2<i2>} + "
             L"L{a1<i1,i2>;a2<i2>}) * Y{a2<i2>;i1}") == contracted);
}

TEST_CASE("proto-index-liveness", "[eval]") {
  using namespace sequant;

  // the `S` braket default below is derivable only over a real basis
  auto real_basis = tests::scoped_real_basis();
  // an energy term with proto-carrying indices: past g, i_2 appears only in
  // the proto tuples of a_3 and a_4, so it must stay live on the g * (...) node
  auto const expr = deserialize<ExprPtr>(
      L"(((("
      L"g{a5,a6;i1,i2}"
      L" * (C{a3<i1,i2>;a5}"
      L"    * ((C{a1<i2>;a7} * t{a1<i2>;i2}) * C{a7;a3<i1,i2>})))"
      L" * C{a4<i1,i2>;a6})"
      L" * C{a8;a4<i1,i2>})"
      L" * C{a2<i1>;a8})"
      L" * t{a2<i1>;i1}",
      // fixture contracts bra-with-bra, so tensors must be bra-ket symmetric
      {.def_braket_symm = BraKetSymmetry::Symm});

  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  auto const root = sequant::binarize(expr);
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END

  // root = (((((g * B) * C) * C) * C) * t); descend to the g * B node.
  auto const& g_node = root.left().left().left().left();
  REQUIRE(g_node.left()->is_tensor());
  CHECK(g_node.left()->as_tensor().label() == L"g");

  auto const has_label = [](auto const& ixs, std::wstring_view lbl) {
    return ranges::any_of(ixs,
                          [lbl](auto const& ix) { return ix.label() == lbl; });
  };
  // i_1 is a slot index of the trailing t; i_2 is live only via proto tuples.
  CHECK(has_label(g_node->canon_indices(), L"i_1"));
  CHECK(has_label(g_node->canon_indices(), L"i_2"));
}

TEST_CASE("canon_transform_algebra", "[EvalExpr][conj-transform]") {
  using sequant::CanonTransform;
  CanonTransform id{};
  REQUIRE(id.trivial());
  REQUIRE(id.phase == 1);
  REQUIRE_FALSE(id.conj);
  REQUIRE_FALSE(id.braket_swap);

  CanonTransform c{.phase = 1, .conj = true, .braket_swap = false};
  CanonTransform s{.phase = -1, .conj = false, .braket_swap = true};
  REQUIRE_FALSE(c.trivial());

  // composition: phases multiply, conj/swap are Z2 (xor)
  auto cs = compose(c, s);
  REQUIRE(cs.phase == -1);
  REQUIRE(cs.conj);
  REQUIRE(cs.braket_swap);
  REQUIRE(compose(c, c).trivial());  // involution
  // structural salt: conj/swap enter, phase does _not_ (hoistable)
  REQUIRE(CanonTransform{.phase = -1}.structural_salt() ==
          CanonTransform{}.structural_salt());
  REQUIRE(c.structural_salt() != CanonTransform{}.structural_salt());
  REQUIRE(c.structural_salt() != s.structural_salt());
  REQUIRE(c.structural_salt() != cs.structural_salt());
}

TEST_CASE("canon_transform_time_reversal", "[EvalExpr][time-reversal]") {
  // The time-reversal channel (mpqc
  // doc/dev/specs/2026-12-02-time-reversal-unique-values-design.md, part B):
  // the value a node denotes is phase * [conj] [F] of the stored array, mode
  // by mode, where F = conj o S and S exchanges the up and the down half of
  // every Kramers-union mode, with a sign (the down half takes -) for a
  // Signed entry and without one for an Unsigned entry, and reads a flavoured
  // (None) mode in place. S is real, so F commutes with the phase and the
  // conjugation; F o F = (-1)^(number of Signed entries). The mode order is
  // no channel: every member of a family lists its own labels in the stored
  // order.
  using namespace sequant;
  using HX = HalfExchange;
  using modes = container::svector<HalfExchange>;
  CanonTransform const id{};
  CanonTransform const R{.time_reversed =
                             modes{HX::Signed, HX::Unsigned, HX::None}};
  CanonTransform const R2{.time_reversed = modes{HX::Signed, HX::Signed}};
  CanonTransform const R0{.time_reversed = modes{HX::Unsigned, HX::None}};

  SECTION("a time reversal is a transform, and no salt of the parent's") {
    CHECK_FALSE(R.trivial());
    CHECK_FALSE(R0.trivial());
    // a reversed scalar has no mode, and is still the conjugate
    CHECK_FALSE(CanonTransform{.time_reversed = modes{}}.trivial());
    CHECK(R != id);
    CHECK(R != R0);
    CHECK(R.structural_salt() == id.structural_salt());
    CHECK(CanonTransform{.conj = true, .time_reversed = R.time_reversed}
              .structural_salt() ==
          CanonTransform{.conj = true}.structural_salt());
  }

  SECTION("composition with the identity") {
    CHECK(compose(R, id) == R);
    CHECK(compose(id, R) == R);
  }

  SECTION("F o F = -1 per mode signed in both, nothing else") {
    CHECK(compose(R, R) == CanonTransform{.phase = -1});
    CHECK(compose(R2, R2) == id);
    CHECK(compose(R0, R0) == id);
  }

  SECTION("the Z2 flags and the phase compose alongside") {
    CanonTransform const cR{
        .phase = -1, .conj = true, .time_reversed = R.time_reversed};
    CHECK(compose(cR, R) == CanonTransform{.phase = 1, .conj = true});
    CHECK(compose(CanonTransform{.phase = -1, .braket_swap = true}, R) ==
          CanonTransform{.phase = -1,
                         .braket_swap = true,
                         .time_reversed = R.time_reversed});
    CHECK(compose(CanonTransform{.conj = true}, R2) ==
          CanonTransform{.conj = true, .time_reversed = R2.time_reversed});
  }

  SECTION("inverse") {
    CHECK(inverse(id) == id);
    CHECK(inverse(CanonTransform{.phase = -1, .conj = true}) ==
          CanonTransform{.phase = -1, .conj = true});
    // F^-1 = (-1)^(number of Signed entries) F
    CHECK(inverse(R) ==
          CanonTransform{.phase = -1, .time_reversed = R.time_reversed});
    CHECK(inverse(R2) == R2);
    CHECK(inverse(R0) == R0);
    CanonTransform const cR{
        .phase = -1, .conj = true, .time_reversed = R.time_reversed};
    for (auto const& t : {id, R, R2, R0, cR}) {
      CHECK(compose(t, inverse(t)).trivial());
      CHECK(compose(inverse(t), t).trivial());
      CHECK(inverse(inverse(t)) == t);
    }
  }

  SECTION("associativity") {
    CanonTransform const c{.conj = true};
    CanonTransform const m{.phase = -1};
    for (auto const& a : {R, c, m})
      for (auto const& b : {R, c, m, id})
        for (auto const& d : {R, m})
          CHECK(compose(a, compose(b, d)) == compose(compose(a, b), d));
  }

  SECTION("two time reversals of different mode signatures do not compose") {
    // a mode signed by one and exchanged without a sign by the other leaves a
    // sign on one half only, which no transform carries
    CHECK_THROWS_AS(
        compose(R2, CanonTransform{.time_reversed =
                                       modes{HX::Signed, HX::Unsigned}}),
        Exception);
    CHECK_THROWS_AS(compose(R, R2), Exception);
  }
}

TEST_CASE("eval_expr_carries_canon_transform", "[EvalExpr][conj-transform]") {
  using namespace sequant;
  Tensor t(L"t", bra{L"i_1"}, ket{L"a_1"}, Symmetry::Nonsymm,
           BraKetSymmetry::Nonsymm, ColumnSymmetry::Nonsymm);
  EvalExpr ee{t};
  REQUIRE(ee.canon_transform().trivial());
  REQUIRE(ee.canon_phase() == ee.canon_transform().phase);  // compat accessor
}

TEST_CASE("leaf_transform_channels", "[EvalExpr][conj-transform]") {
  using namespace sequant;
  // The channel table of the leaf decoder, one block per arm.

  // A Hermitian core has no state to decode: its two orientations are stored
  // as written and no transform serves either. They share one slot, because
  // one provider array serves both -- a leaf's slot identity is label-blind,
  // and it is the annotation that wires each mode to its contraction
  // partner. The spellings they denote differ, and so do the annotations.
  Tensor g(L"g", bra{L"p_1", L"p_2"}, ket{L"p_3", L"p_4"}, Symmetry::Nonsymm,
           BraKetSymmetry::Conjugate, ColumnSymmetry::Symm);
  Tensor g_swapped = g;
  REQUIRE(g_swapped.kconjugate() == 1);  // the Even parity consumes the star
  REQUIRE_FALSE(g_swapped.kconjugated());
  REQUIRE(g_swapped.adjoint() == 1);  // a Hermitian core: a bundle exchange
  REQUIRE_FALSE(g_swapped.adjointed());
  REQUIRE(g_swapped.bra()[0].label() == L"p_3");
  EvalExpr eg{g}, egs{g_swapped};
  REQUIRE(eg.canon_transform().trivial());
  REQUIRE(egs.canon_transform().trivial());
  REQUIRE(egs.as_tensor().bra()[0].label() == L"p_3");  // stored as written
  REQUIRE(eg.hash_value() == egs.hash_value());         // one slot
  REQUIRE_FALSE(eg.denoted_expr()->as<Tensor>() ==
                egs.denoted_expr()->as<Tensor>());
  REQUIRE(eg.indices_annot() != egs.indices_annot());

  // '⁺' over a NonHermitian core: the bare array plus {conj, swap}
  Tensor t(L"t", bra{L"a_1"}, ket{L"i_1"}, Symmetry::Nonsymm,
           BraKetSymmetry::Nonsymm, ColumnSymmetry::Nonsymm);
  Tensor t_adj = t;
  REQUIRE(t_adj.adjoint() == 1);
  EvalExpr et{t}, eta{t_adj};
  REQUIRE(et.hash_value() == eta.hash_value());
  REQUIRE(eta.canon_transform().conj);
  REQUIRE(eta.canon_transform().braket_swap);
  REQUIRE(eta.as_tensor().decorated_label() == L"t");  // bare spelling

  // '⁺' over a kept '꙳': an indefinite parity leaves the star on the array
  // over a complex basis, and the adjoint channel rides the transform
  Tensor n(L"n", bra{L"a_1"}, ket{L"i_1"},
           TensorSymmetries{.conjugation_parity = ConjugationParity::None});
  REQUIRE(n.base_field() == Field::Complex);
  Tensor n_star = n;
  REQUIRE(n_star.kconjugate() == 1);
  REQUIRE(n_star.kconjugated());
  Tensor n_adj_star = n_star;
  REQUIRE(n_adj_star.adjoint() == 1);
  REQUIRE(n_adj_star.adjointed());
  EvalExpr en{n}, ens{n_star}, enas{n_adj_star};
  REQUIRE(ens.hash_value() != en.hash_value());    // an array of its own
  REQUIRE(enas.hash_value() == ens.hash_value());  // served from that array
  REQUIRE(ens.canon_transform().trivial());
  REQUIRE(enas.as_tensor().kconjugated());
  REQUIRE_FALSE(enas.as_tensor().adjointed());
  REQUIRE(enas.canon_transform().conj);
  REQUIRE(enas.canon_transform().braket_swap);

  // an Even-parity star is consumed by the trait, so the decoder never meets
  // it: the starred spelling is the plain one
  Tensor s(L"s", bra{L"i_1"}, ket{L"a_1"},
           TensorSymmetries{.conjugation_parity = ConjugationParity::Even});
  Tensor s_star = s;
  REQUIRE(s_star.kconjugate() == 1);
  REQUIRE_FALSE(s_star.kconjugated());
  REQUIRE(EvalExpr{s_star}.canon_transform() == EvalExpr{s}.canon_transform());

  // ToT: the same decoder runs before canonicalize_slots
  auto ct = deserialize(L"C{a_1<i_1>;i_1}:N-N-S")->as<Tensor>();
  REQUIRE(ranges::any_of(ct.const_indices(), &Index::has_proto_indices));
  Tensor ct_adj = ct;
  REQUIRE(ct_adj.adjoint() == 1);
  REQUIRE(ct_adj.adjointed());
  EvalExpr ec{ct}, eca{ct_adj};
  REQUIRE(ec.hash_value() == eca.hash_value());  // one slot
  REQUIRE_FALSE(eca.as_tensor().adjointed());
  REQUIRE(eca.canon_transform().conj);
  REQUIRE(eca.canon_transform().braket_swap);
}

// The hash contract stated directly: a leaf's slot hash is the hash of the
// array it stores -- label, slots, the state byte of the stored spelling, and
// the AntiSymm conjugation-symmetry term, nothing else (hash_terminal_tensor).
// leaf_transform_channels above exercises the same channels through
// binarize(); this pins the contract at EvalExpr construction directly.
TEST_CASE("leaf_slot_identity_is_the_stored_array",
          "[EvalExpr][conj-transform]") {
  using namespace sequant;
  auto ctx = set_scoped_default_context(
      Context{get_default_context()}.set(AssertStrictBraKetSymmetry::No));
  auto hash_of = [](Tensor const& t) { return EvalExpr{t}.hash_value(); };

  // the two transform cases share the bare array's slot
  Tensor t(L"t", bra{L"a_1"}, ket{L"i_1"});
  Tensor t_adj = t;
  REQUIRE(t_adj.adjoint() == 1);
  REQUIRE(hash_of(t_adj) == hash_of(t));

  Index ra = idx(L"a_1", Field::Real), ri = idx(L"i_1", Field::Real);
  Tensor r(L"r", bra{ra}, ket{ri},
           TensorSymmetries{.conjugation_parity = ConjugationParity::None});
  Tensor rk = r;
  REQUIRE(rk.kconjugate() == 1);
  REQUIRE(hash_of(rk) == hash_of(r));

  // the complex-basis K-conjugate is its own array
  Tensor c(L"c", bra{L"a_1"}, ket{L"i_1"},
           TensorSymmetries{.conjugation_parity = ConjugationParity::None});
  Tensor ck = c;
  REQUIRE(ck.kconjugate() == 1);
  REQUIRE(hash_of(ck) != hash_of(c));

  // the two orientations of a Conjugate (Hermitian) tensor sharing one
  // provider array's slot is pinned by leaf_transform_channels above.

  // an Odd-parity real-basis array keying apart from the Even one is pinned
  // by "the parity keys an imaginary leaf apart over a real basis" above.
}

TEST_CASE("conj_hoisting_structural_identity", "[EvalExpr][conj-transform]") {
  using namespace sequant;
  auto ctx = set_scoped_default_context(
      Context{get_default_context()}.set(AssertStrictBraKetSymmetry::No));
  // over a real basis with an indefinite parity the conjugate of a matrix
  // element is the K-conjugate with the slots in place, so every factor
  // decodes to {conj} and the conjugation is a whole-node transform
  auto rx = [](std::wstring_view l) { return idx(l, Field::Real); };
  auto rt = [&rx](std::wstring_view lbl, std::wstring_view b,
                  std::wstring_view k) {
    return ex<Tensor>(
        lbl, bra{rx(b)}, ket{rx(k)},
        TensorSymmetries{.conjugation_parity = ConjugationParity::None});
  };

  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  auto AB = binarize(rt(L"A", L"i_1", L"a_1") * rt(L"B", L"a_1", L"i_2"));
  auto ABc =
      binarize(conjugate(rt(L"A", L"i_1", L"a_1") * rt(L"B", L"a_1", L"i_2")));
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  REQUIRE(AB->hash_value() == ABc->hash_value());  // uniform {conj} hoists
  REQUIRE(ABc->canon_transform() == CanonTransform{.conj = true});
  REQUIRE_FALSE(AB->canon_transform().conj);

  // mixed marks salt
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  auto CD = binarize(rt(L"C", L"i_1", L"a_1") * rt(L"D", L"a_1", L"i_2"));
  auto CDc =
      binarize(rt(L"C", L"i_1", L"a_1") * conjugate(rt(L"D", L"a_1", L"i_2")));
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  REQUIRE(CD->hash_value() != CDc->hash_value());

  // a uniformly conjugated sum hoists the same way
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  auto S = binarize(rt(L"D", L"i_1", L"a_1") + rt(L"E", L"i_1", L"a_1"));
  auto Sc =
      binarize(conjugate(rt(L"D", L"i_1", L"a_1") + rt(L"E", L"i_1", L"a_1")));
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  REQUIRE(S->hash_value() == Sc->hash_value());
  REQUIRE(Sc->canon_transform().conj);

  SECTION("the adjoint of a contraction gets its own slot") {
    // over a complex basis the conjugate is the adjoint: every factor's
    // transform carries the bundle exchange, which respells the node's own
    // result, so the conjugation is not hoisted and the adjointed network
    // keeps its own slot
    auto X = ex<Tensor>(L"X", bra{L"i_1"}, ket{L"a_1"});
    auto Y = ex<Tensor>(L"Y", bra{L"a_1"}, ket{L"i_2"});
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    auto XY = binarize(X->clone() * Y->clone());
    auto XYc = binarize(conjugate(X->clone() * Y->clone()));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    REQUIRE(XY->hash_value() != XYc->hash_value());
    REQUIRE_FALSE(XYc->canon_transform().conj);

    // the sum site reads the same rule: the adjoint of a sum salts
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    auto SXY = binarize(X->clone() + Y->clone());
    auto SXYc = binarize(conjugate(X->clone() + Y->clone()));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    REQUIRE(SXY->hash_value() != SXYc->hash_value());
    REQUIRE_FALSE(SXYc->canon_transform().conj);
  }
}

TEST_CASE("conjugated_scalar_leaves", "[EvalExpr][conj-transform]") {
  using namespace sequant;
  Variable x{L"x"};
  Variable xs = x;
  xs.conjugate();
  REQUIRE(EvalExpr{x}.hash_value() == EvalExpr{xs}.hash_value());
  REQUIRE(EvalExpr{xs}.canon_transform().conj);
  REQUIRE(EvalExpr{x}.canon_transform().trivial());

  // conj(b^n) = conj(b)^n for integer n: the marker rides the transform
  auto pw = Power{ex<Variable>(L"y"), 2};
  auto pws = pw;
  pws.conjugate();
  REQUIRE(EvalExpr{pw}.hash_value() == EvalExpr{pws}.hash_value());
  REQUIRE(EvalExpr{pws}.canon_transform().conj);
  REQUIRE(EvalExpr{pw}.canon_transform().trivial());
}

// these cases drive binarize(ExprPtr) on purpose: the head layout they
// assert is exactly the one that overload derives from the source factors
SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
TEST_CASE("re_im_eval_nodes", "[EvalExpr][re-im]") {
  using namespace sequant;
  auto ctx_resetter = set_scoped_default_context(
      Context(get_default_context())
          .set_tensor_canonicalizer(
              L"", std::make_shared<DefaultTensorCanonicalizer>()));

  // The fold emission shape: Constant(2) * RealPart(s), s a
  // closed-contraction scalar network.
  auto g = deserialize(L"g{i_1;a_1}:N");
  auto t = deserialize(L"t{a_1;i_1}:N");
  auto s_expr = g->clone() * t->clone();

  auto two_re = ex<Constant>(2) * real_part(s_expr->clone());
  auto node = binarize(two_re);

  // locate the RealPart unary node in the scalar-wrapped root
  auto const& re = node.left()->op_type() ? node.left() : node.right();
  REQUIRE(re->op_type() == EvalOp::RealPart);
  REQUIRE(re->result_type() == ResultType::Scalar);
  REQUIRE_FALSE(re->is_primary());
  // Constant{1} sentinel right child; inner subtree on the left
  REQUIRE(re.right()->is_constant());
  REQUIRE(re.left()->is_product());

  // the inner subtree occupies the _same_ slot as an independent binarize of s
  auto inner_alone = binarize(s_expr->clone());
  REQUIRE(re.left()->hash_value() == inner_alone->hash_value());

  // Re, Im, and the bare inner all hash to distinct slots
  auto two_im = ex<Constant>(2) * imaginary_part(s_expr->clone());
  auto node_im = binarize(two_im);
  auto const& im = node_im.left()->op_type() ? node_im.left() : node_im.right();
  REQUIRE(im->op_type() == EvalOp::ImagPart);
  REQUIRE(re->hash_value() != im->hash_value());
  REQUIRE(re->hash_value() != inner_alone->hash_value());
  REQUIRE(im->hash_value() != inner_alone->hash_value());
}

TEST_CASE("tot_leaf_canonical_spelling_and_phase", "[eval_expr][tot][phase]") {
  // A tensor-of-tensors leaf is block-canonicalized in place like a flat
  // leaf: the stored spelling (what a leaf provider serves) and
  // canon_indices() carry the canonical slot order, the antisymmetric
  // reorder phase is the retrieval transform's byproduct, and the two
  // spellings share one slot. (HSeOH PNS sign regression, 2026-09-02: the
  // phase was recorded against an un-reordered spelling.)
  using namespace sequant;
  auto isr = mbpt::make_min_sr_spaces(mbpt::SpinConvention::None);
  mbpt::add_fermi_spin(*isr);
  Context ctx = get_default_context();
  ctx.set(isr);
  auto resetter = set_scoped_default_context(ctx);
  const Index i1(L"i↑_1"), i2(L"i↓_1");
  const Index a2(L"a↑_2", {i1, i2}), a3(L"a↑_3", {i1, i2});
  auto mk = [&](Index const& x, Index const& y) {
    return Tensor(L"t", bra{x, y}, ket{i1, i2}, Symmetry::Antisymm,
                  BraKetSymmetry::Nonsymm, ColumnSymmetry::Symm);
  };
  EvalExpr e23{mk(a2, a3)}, e32{mk(a3, a2)};
  // both store the canonical spelling ...
  REQUIRE(e23.as_tensor().bra()[0].label() == e32.as_tensor().bra()[0].label());
  auto const& ci = e32.canon_indices();
  auto pos = [&](std::wstring_view l) {
    return std::find_if(ci.begin(), ci.end(),
                        [&](Index const& ix) { return ix.label() == l; }) -
           ci.begin();
  };
  REQUIRE(pos(e32.as_tensor().bra()[0].label()) <
          pos(e32.as_tensor().bra()[1].label()));
  // ... share one slot, and differ by the reorder phase only
  REQUIRE(e23.hash_value() == e32.hash_value());
  REQUIRE(e23.canon_transform().phase * e32.canon_transform().phase == -1);
  REQUIRE_FALSE(e23.canon_transform().conj);
  REQUIRE_FALSE(e32.canon_transform().conj);
  // a _mixed_-flavor bundle is stored space-major (up before down: the named
  // canonical order), whichever way it was written -- the raw canonical
  // vertex order sorts colors by their hash, which a provider cannot follow
  const Index b3(L"a↓_3", {i1, i2});
  EvalExpr eud{mk(a2, b3)}, edu{mk(b3, a2)};
  REQUIRE(eud.as_tensor().bra()[0].label() == L"a↑_2");
  REQUIRE(edu.as_tensor().bra()[0].label() == L"a↑_2");
  REQUIRE(eud.hash_value() == edu.hash_value());
  REQUIRE(eud.canon_transform().phase * edu.canon_transform().phase == -1);
}

TEST_CASE("leaf_reorder_phase_hoists_into_parents", "[eval_expr][tot][phase]") {
  // Products and sums that differ only by the slot order of an antisymmetric
  // ToT leaf: the leaf's reorder parity is a child _transform_ (its hash is
  // phase-blind). Products occupy _one_ slot and carry the parity in their
  // own transforms (phases hoist multiplicatively); a sum has phase 1, and
  // its hash includes the parity of each summand -- otherwise one slot
  // would hold sign-different values for the two spellings.
  using namespace sequant;
  auto isr = mbpt::make_min_sr_spaces(mbpt::SpinConvention::None);
  mbpt::add_fermi_spin(*isr);
  Context ctx = get_default_context();
  ctx.set(isr);
  auto resetter = set_scoped_default_context(ctx);
  const Index i1(L"i↑_1"), i2(L"i↓_1");
  const Index a2(L"a↑_2", {i1, i2}), a3(L"a↑_3", {i1, i2});
  auto t = [&](Index const& x, Index const& y) {
    return ex<Tensor>(L"t", bra{x, y}, ket{i1, i2}, Symmetry::Antisymm,
                      BraKetSymmetry::Nonsymm, ColumnSymmetry::Symm);
  };
  auto g = [&](std::wstring_view lbl) {
    return ex<Tensor>(lbl, bra{i1, i2}, ket{a2, a3}, Symmetry::Nonsymm,
                      BraKetSymmetry::Nonsymm, ColumnSymmetry::Symm);
  };
  auto prod = [&](std::wstring_view lbl, Index const& x, Index const& y) {
    return ex<Product>(ExprPtrList{g(lbl), t(x, y)});
  };

  auto p23 = binarize(prod(L"g", a2, a3));
  auto p32 = binarize(prod(L"g", a3, a2));
  // the leaves share a slot and differ by the reorder parity ...
  REQUIRE(p23.right()->hash_value() == p32.right()->hash_value());
  REQUIRE(p23.right()->canon_phase() * p32.right()->canon_phase() == -1);
  // ... and so do the products, the parity hoisted into their transforms
  REQUIRE(p23->hash_value() == p32->hash_value());
  REQUIRE(p23->canon_phase() * p32->canon_phase() == -1);

  auto sum = [&](ExprPtr a, ExprPtr b) {
    return binarize(ex<Sum>(ExprPtrList{std::move(a), std::move(b)}));
  };
  auto s23 = sum(prod(L"g", a2, a3), prod(L"h", a2, a3));
  auto s32 = sum(prod(L"g", a3, a2), prod(L"h", a3, a2));
  auto s_mixed = sum(prod(L"g", a2, a3), prod(L"h", a3, a2));
  // a sum has phase 1 whatever the parities of its summands, which are part
  // of what identifies it: the three sums are three slots
  REQUIRE(s23->canon_phase() == 1);
  REQUIRE(s32->canon_phase() == 1);
  REQUIRE(s_mixed->canon_phase() == 1);
  REQUIRE(s23->hash_value() != s32->hash_value());
  REQUIRE(s_mixed->hash_value() != s23->hash_value());
  REQUIRE(s_mixed->hash_value() != s32->hash_value());
}

TEST_CASE("sum_slot_identity_covers_every_summand", "[eval_expr][sum]") {
  // a sum's slot depends on _all_ its summands: A + B and A + C are different
  // values; A + B and B + A are one value (the summand hash multiset is
  // order-blind) unless the leading summand's _layout_ differs
  using namespace sequant;
  auto sum_of = [](std::wstring_view a, std::wstring_view b) {
    return binarize(ex<Sum>(ExprPtrList{deserialize(a), deserialize(b)}));
  };
  auto const ab = sum_of(L"f{i_1;a_1}", L"g{i_1;a_1}");
  auto const ac = sum_of(L"f{i_1;a_1}", L"h{i_1;a_1}");
  auto const ba = sum_of(L"g{i_1;a_1}", L"f{i_1;a_1}");
  auto const ab2 = sum_of(L"f{i_2;a_2}", L"g{i_2;a_2}");
  REQUIRE(ab->hash_value() != ac->hash_value());
  // same summands, same layout, another order: one slot; a relabeled copy of
  // the same sum shares it too
  REQUIRE(ab->hash_value() == ba->hash_value());
  REQUIRE(ab->hash_value() == ab2->hash_value());
  // the result layout is the _first_ summand's: the same summands in another
  // order with a different leading layout are a different slot (the cached
  // array would be served in the wrong mode order otherwise)
  // (NonHermitian f keeps its written orientation, so the two leaves have
  // different layouts)
  auto const nonherm = [](std::wstring_view spec) {
    return deserialize<ExprPtr>(spec,
                                {.def_braket_symm = Hermiticity::NonHermitian});
  };
  auto const tf = binarize(
      ex<Sum>(ExprPtrList{nonherm(L"t{a_1;i_1}"), nonherm(L"f{i_1;a_1}")}));
  auto const ft = binarize(
      ex<Sum>(ExprPtrList{nonherm(L"f{i_1;a_1}"), nonherm(L"t{a_1;i_1}")}));
  REQUIRE(tf->canon_indices().front() != ft->canon_indices().front());
  REQUIRE(tf->hash_value() != ft->hash_value());
  // three summands: the _last_ one must count too
  auto const abc = binarize(ex<Sum>(ExprPtrList{deserialize(L"f{i_1;a_1}"),
                                                deserialize(L"g{i_1;a_1}"),
                                                deserialize(L"h{i_1;a_1}")}));
  auto const abd = binarize(ex<Sum>(ExprPtrList{deserialize(L"f{i_1;a_1}"),
                                                deserialize(L"g{i_1;a_1}"),
                                                deserialize(L"k{i_1;a_1}")}));
  REQUIRE(abc->hash_value() != abd->hash_value());
}

SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
TEST_CASE("denoted_expr_is_the_parent_network_spelling",
          "[eval_expr][denoted]") {
  // the denoted spelling is the leaf decoder's inverse: the {conj, swap}
  // channel is re-materialized as the '⁺' state of the stored array, a bare
  // {conj} as its '꙳'. The parent network sees the spelling as written, and
  // its states color the graph.
  using namespace sequant;

  // '⁺' over a NonHermitian core: stored bare + {conj, swap}; denoted is the
  // adjoint of the stored spelling
  Tensor w(L"F", bra{L"i_2"}, ket{L"a_1"});  // NonHermitian by default
  REQUIRE(w.adjoint() == 1);
  REQUIRE(w.adjointed());
  EvalExpr e{w};
  REQUIRE(e.canon_transform().conj);
  REQUIRE(e.canon_transform().braket_swap);
  REQUIRE_FALSE(e.as_tensor().adjointed());
  REQUIRE(e.denoted_expr()->as<Tensor>() == w);

  // a real-basis '꙳' kept by an indefinite parity: stored bare + {conj};
  // denoted is the stored spelling K-conjugated, slots in place
  Tensor s(L"F", bra{idx(L"i_1", Field::Real)}, ket{idx(L"a_1", Field::Real)},
           TensorSymmetries{.conjugation_parity = ConjugationParity::None});
  REQUIRE(s.kconjugate() == 1);
  REQUIRE(s.kconjugated());
  EvalExpr es{s};
  REQUIRE(es.canon_transform().conj);
  REQUIRE_FALSE(es.canon_transform().braket_swap);
  REQUIRE(es.denoted_expr()->as<Tensor>() == s);

  // a '꙳' over a complex basis is an array of its own: the state stays on
  // the stored spelling and there is nothing to re-materialize
  Tensor c(L"F", bra{L"i_1"}, ket{L"a_1"},
           TensorSymmetries{.conjugation_parity = ConjugationParity::None});
  REQUIRE(c.kconjugate() == 1);
  EvalExpr ec{c};
  REQUIRE(ec.canon_transform().trivial());
  REQUIRE(ec.denoted_expr()->as<Tensor>() == c);

  // an internal node inherits its tensor child's transform, but its
  // placeholder is built from the child's denoted spelling already, so
  // denoted_expr() hands it back untouched
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  auto const scaled = binarize(ex<Variable>(L"x") * ex<Tensor>(w));
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  REQUIRE(scaled->op_type().has_value());
  REQUIRE(scaled->is_tensor());
  REQUIRE(scaled->canon_transform().conj);
  REQUIRE(scaled->canon_transform().braket_swap);
  REQUIRE(scaled->denoted_expr()->as<Tensor>() == scaled->as_tensor());
}

TEST_CASE("tot_leaf_annotation_is_slot_faithful", "[eval_expr][tot]") {
  // A ToT leaf's canon_indices() is the layout the provider serves for the
  // _stored_ spelling: pure proto indices first (the pair labels of
  // C{mu;a<ij>}, laid out i,j,mu), then the plain slots in slot order, then
  // the proto-carrying slots. The occupied kets of t{a<ij>,b<ij>;j,i} are
  // both plain slots and proto indices; they take their slot position, since
  // the array's outer mode k pairs with inner mode k as a column -- read
  // i,j;a,b (the proto order) the same array would serve t^{ab}_{ij} for
  // t^{ab}_{ji} (nonrel PNO CSV-CCD exchange energy, 2026-09-11).
  using namespace sequant;
  const Index i1(L"i_1"), i2(L"i_2"), mu(L"a_1");
  const Index a(L"a_2", {i1, i2}), b(L"a_4", {i1, i2});
  auto t = [&](Index const& k0, Index const& k1) {
    return Tensor(L"t", bra{a, b}, ket{k0, k1}, Symmetry::Nonsymm,
                  BraKetSymmetry::Nonsymm, ColumnSymmetry::Symm);
  };
  auto labels = [](EvalExpr const& e) {
    std::vector<std::wstring> out;
    for (auto const& ix : e.canon_indices()) out.emplace_back(ix.label());
    return out;
  };
  using L = std::vector<std::wstring>;
  REQUIRE(labels(EvalExpr{t(i1, i2)}) == L{L"i_1", L"i_2", L"a_2", L"a_4"});
  REQUIRE(labels(EvalExpr{t(i2, i1)}) == L{L"i_2", L"i_1", L"a_2", L"a_4"});
  REQUIRE(EvalExpr{t(i2, i1)}.indices_annot() == "i_2,i_1;a_2i_1i_2,a_4i_1i_2");
  // the two ket orders are different values (t^{ab}_{ji} vs t^{ab}_{ij});
  // their slot identity is label-blind (one provider array serves both), so
  // it is the annotation alone that tells the array's modes apart
  REQUIRE(EvalExpr{t(i1, i2)}.indices_annot() !=
          EvalExpr{t(i2, i1)}.indices_annot());
  // a CSV coefficient in either orientation: pair labels, expansion slot,
  // then the CSV slot
  Tensor const c_ket(L"C", bra{mu}, ket{a}, Symmetry::Nonsymm,
                     BraKetSymmetry::Conjugate, ColumnSymmetry::Nonsymm);
  Tensor const c_bra(L"C", bra{a}, ket{mu}, Symmetry::Nonsymm,
                     BraKetSymmetry::Conjugate, ColumnSymmetry::Nonsymm);
  REQUIRE(labels(EvalExpr{c_ket}) == L{L"i_1", L"i_2", L"a_1", L"a_2"});
  REQUIRE(labels(EvalExpr{c_bra}) == L{L"i_1", L"i_2", L"a_1", L"a_2"});
  REQUIRE(EvalExpr{c_ket}.indices_annot() == "i_1,i_2,a_1;a_2i_1i_2");
}

// The symbolic spelling of an eval tree is the expression it denotes: a leaf
// stores the bare array with its states and its canonicalization sign on the
// transform, and to_expr puts both back.
TEST_CASE("to_expr_denotes_the_leaf", "[EvalExpr][conj-transform]") {
  using namespace sequant;
  auto ctx = set_scoped_default_context(
      Context{get_default_context()}.set(AssertStrictBraKetSymmetry::No));

  SECTION("an adjointed leaf") {
    Tensor t(L"t", bra{L"a_1"}, ket{L"i_1"});
    REQUIRE(t.adjoint() == 1);
    REQUIRE(t.adjointed());
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    auto node = binarize(ex<Tensor>(t));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    // the leaf stores the bare array under the adjoint channel ...
    REQUIRE_FALSE(node->as_tensor().adjointed());
    REQUIRE(node->canon_transform() ==
            CanonTransform{.conj = true, .braket_swap = true});
    // ... and denotes the spelling as written
    REQUIRE(*to_expr(node) == t);
  }

  SECTION("a K-conjugated leaf over a real basis") {
    auto rx = [](std::wstring_view l) { return idx(l, Field::Real); };
    auto r = ex<Tensor>(
        L"r", bra{rx(L"a_1")}, ket{rx(L"i_1")},
        TensorSymmetries{.conjugation_parity = ConjugationParity::None});
    auto rc = conjugate(r);
    REQUIRE(rc->as<Tensor>().kconjugated());
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    auto node = binarize(rc);
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    REQUIRE_FALSE(node->as_tensor().kconjugated());
    REQUIRE(node->canon_transform() == CanonTransform{.conj = true});
    REQUIRE(*to_expr(node) == *rc);
  }

  SECTION("a conjugated scalar leaf") {
    auto x = ex<Variable>(L"x");
    x->as<Variable>().conjugate();
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    auto node = binarize(x);
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    REQUIRE_FALSE(node->as_variable().conjugated());
    REQUIRE(*to_expr(node) == *x);
  }

  SECTION("a leaf reordered with a sign") {
    // the block canonicalizer stores the mixed-space bra as i_3,a_1 with the
    // antisymmetric reorder's sign on the transform
    auto t = ex<Tensor>(L"t", bra{Index{L"a_1"}, Index{L"i_3"}},
                        ket{Index{L"i_1"}, Index{L"i_2"}}, Symmetry::Antisymm,
                        BraKetSymmetry::Nonsymm, ColumnSymmetry::Symm);
    auto v = ex<Tensor>(L"v", bra{L"i_1", L"i_2"}, ket{L"a_1", L"i_3"});
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    auto leaf = binarize(t);
    auto prod = binarize(t * v);
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    REQUIRE(leaf->canon_phase() == -1);
    auto const stored = leaf->as_tensor();
    REQUIRE(stored.bra()[0].label() == L"i_3");

    auto e = to_expr(leaf);
    REQUIRE(e->is<Product>());
    REQUIRE(e->as<Product>().scalar() == -1);
    REQUIRE(e->as<Product>().size() == 1);
    REQUIRE(*e->as<Product>().factor(0) == stored);

    auto pe = to_expr(prod);
    REQUIRE(pe->is<Product>());
    REQUIRE(pe->as<Product>().scalar() == -1);
    REQUIRE(pe->as<Product>().size() == 2);
    REQUIRE(*pe->as<Product>().factor(0) == stored);
    REQUIRE(*pe->as<Product>().factor(1) == *v);
  }
}

TEST_CASE("kramers_blind_erasure_helpers", "[eval_expr][kramers-blind]") {
  using namespace sequant;
  using namespace sequant::eval;
  auto isr = mbpt::make_min_sr_spaces(mbpt::SpinConvention::None);
  mbpt::add_fermi_spin(*isr);
  Context ctx = get_default_context();
  ctx.set(isr);
  auto resetter = set_scoped_default_context(ctx);
  auto parse = [](std::wstring_view s) {
    return deserialize(s, {.def_perm_symm = Symmetry::Nonsymm,
                           .def_braket_symm = Hermiticity::NonHermitian});
  };
  // C(i↓_1,i↓_2,a_1; a↑_1<i↓_1 i↓_2>): outer pair slots blind, inner not
  // (↑ is the representative flavour, so ↓ labels are what gets erased)
  auto C = parse(L"C{i↓_1,i↓_2,a_1;a↑_1<i↓_1,i↓_2>}")->as<Tensor>();
  auto g = parse(L"g{i↓_1,a_2;a_1}")->as<Tensor>();
  KramersBlindness kb{.blind_slot =
                          [](Tensor const& t, std::size_t slot) {
                            return t.label() == L"C" && slot < 2;
                          },
                      .erase_space =
                          [](IndexSpace const& s) {
                            if (mbpt::to_spin(s.qns()) == mbpt::Spin::any)
                              return s;
                            return mbpt::make_spinalpha(Index(s, 1)).space();
                          }};
  SECTION("erasable set of a blind leaf") {
    auto er = erasable_indices(std::array{ExprPtr(ex<Tensor>(C))}, kb);
    REQUIRE(er.size() == 2);
    REQUIRE(er.count(Index(L"i↓_1")) == 1);
    REQUIRE(er.count(Index(L"i↓_2")) == 1);
  }
  SECTION("a non-blind occurrence pins the index") {
    auto er = erasable_indices(
        std::array{ExprPtr(ex<Tensor>(C)), ExprPtr(ex<Tensor>(g))}, kb);
    REQUIRE(er.size() == 1);
    REQUIRE(er.count(Index(L"i↓_2")) == 1);
  }
  SECTION("erased clone: spaces spin-free, protos rewritten, inner kept") {
    auto m = erasure_map(std::array{ExprPtr(ex<Tensor>(C))}, kb);
    REQUIRE(m.size() == 2);
    auto Ce = erase_indices(C, m);
    auto slots = Ce.const_slots() | ranges::to<std::vector<Index>>;
    REQUIRE(slots[0].space() == Index(L"i↑_1").space());
    // placeholders are fresh temporaries minted in first-occurrence order
    REQUIRE(*slots[0].ordinal() >= Index::min_tmp_index());
    REQUIRE(*slots[1].ordinal() > *slots[0].ordinal());
    REQUIRE(slots[2].space() == Index(L"a_1").space());
    auto const& inner = slots[3];
    REQUIRE(inner.space() == Index(L"a↑_1").space());  // component kept
    REQUIRE(inner.proto_indices().size() == 2);
    REQUIRE(inner.proto_indices()[0].space() == Index(L"i↑_1").space());
    // the original is untouched
    REQUIRE((C.const_slots() | ranges::to<std::vector<Index>>)[0].space() ==
            Index(L"i↓_1").space());
  }
  SECTION("empty hook erases nothing") {
    auto er = erasable_indices(std::array{ExprPtr(ex<Tensor>(C))},
                               KramersBlindness{});
    REQUIRE(er.empty());
  }
  SECTION("a blind composite slot nominates its protos (CSV spelling)") {
    // the CSV transform spells the projector C{a~; a<ij>}: the pair labels
    // occur only as protos of the PNS composite
    auto Cp = parse(L"C{a_1;a↑_1<i↓_1,i↓_2>}")->as<Tensor>();
    KramersBlindness kbp{
        .blind_slot =
            [](Tensor const& t, std::size_t slot) {
              Index const& ix = *(t.const_slots().begin() + slot);
              return t.label() == L"C" && ix.has_proto_indices();
            },
        .erase_space = kb.erase_space};
    auto er = erasable_indices(std::array{ExprPtr(ex<Tensor>(Cp))}, kbp);
    REQUIRE(er.size() == 2);
    auto m = erasure_map(std::array{ExprPtr(ex<Tensor>(Cp))}, kbp);
    REQUIRE(m.size() == 2);
    auto Ce = erase_indices(Cp, m);
    auto slots = Ce.const_slots() | ranges::to<std::vector<Index>>;
    REQUIRE(slots[1].proto_indices()[0].space() == Index(L"i↑_1").space());
    REQUIRE(*slots[1].proto_indices()[0].ordinal() >= Index::min_tmp_index());
    REQUIRE(*slots[1].proto_indices()[1].ordinal() >
            *slots[1].proto_indices()[0].ordinal());
    // a non-blind composite (an amplitude) pins the protos
    auto t = parse(L"t{a↑_1<i↓_1,i↓_2>;a_2}")->as<Tensor>();
    auto er2 = erasable_indices(
        std::array{ExprPtr(ex<Tensor>(Cp)), ExprPtr(ex<Tensor>(t))}, kbp);
    REQUIRE(er2.empty());
    // a non-leaf factor is neutral
    auto er3 = erasable_indices(
        std::array{ExprPtr(ex<Tensor>(Cp)), ExprPtr(ex<Tensor>(t))}, kbp,
        container::svector<bool>{true, false});
    REQUIRE(er3.size() == 2);
  }
}

TEST_CASE("kramers_blind_leaf_identity", "[eval_expr][kramers-blind]") {
  using namespace sequant;
  using namespace sequant::eval;
  auto isr = mbpt::make_min_sr_spaces(mbpt::SpinConvention::None);
  mbpt::add_fermi_spin(*isr);
  Context ctx = get_default_context();
  ctx.set(isr);
  auto resetter = set_scoped_default_context(ctx);
  auto parse = [](std::wstring_view s) {
    return deserialize(s, {.def_perm_symm = Symmetry::Nonsymm,
                           .def_braket_symm = Hermiticity::NonHermitian});
  };
  KramersBlindness kb{.blind_slot =
                          [](Tensor const& t, std::size_t slot) {
                            return t.label() == L"C" && slot < 2;
                          },
                      .erase_space =
                          [](IndexSpace const& s) {
                            if (mbpt::to_spin(s.qns()) == mbpt::Spin::any)
                              return s;
                            return mbpt::make_spinalpha(Index(s, 1)).space();
                          }};
  auto leaf = [&](std::wstring_view s, KramersBlindness const* k) {
    return EvalExpr(parse(s)->as<Tensor>(), k);
  };
  auto Cuu = leaf(L"C{i↑_1,i↑_2,a_1;a↑_1<i↑_1,i↑_2>}", &kb);
  auto Cud = leaf(L"C{i↑_2,i↓_1,a_1;a↑_2<i↑_2,i↓_1>}", &kb);
  auto Cdd = leaf(L"C{i↓_1,i↓_2,a_1;a↑_1<i↓_1,i↓_2>}", &kb);
  auto Cuu_dn = leaf(L"C{i↑_1,i↑_2,a_1;a↓_1<i↑_1,i↑_2>}", &kb);
  using Node = FullBinaryNode<EvalExpr>;
  TreeNodeEqualityComparator<Node> eq;
  // pair flavours are one identity
  REQUIRE(Cuu.hash_value() == Cud.hash_value());
  REQUIRE(Cuu.hash_value() == Cdd.hash_value());
  REQUIRE(eq(Node{Cuu}, Node{Cud}));
  REQUIRE(eq(Node{Cuu}, Node{Cdd}));
  // the PNS component stays value-distinctive
  REQUIRE(Cuu.hash_value() != Cuu_dn.hash_value());
  REQUIRE(!eq(Node{Cuu}, Node{Cuu_dn}));
  // labels / spelling untouched: the as-written flavours survive
  auto has_label = [](EvalExpr const& e, std::wstring_view lbl) {
    return ranges::any_of(
               e.canon_indices(),
               [&](Index const& i) { return i.full_label() == lbl; }) &&
           ranges::any_of(
               e.expr()->as<Tensor>().const_slots(),
               [&](Index const& i) { return i.full_label() == lbl; });
  };
  REQUIRE(has_label(Cud, L"i↓_1"));
  REQUIRE(has_label(Cud, L"i↑_2"));
  // without the hook nothing changes, and identities equal the hook-less ctor
  auto Cuu0 = leaf(L"C{i↑_1,i↑_2,a_1;a↑_1<i↑_1,i↑_2>}", nullptr);
  auto Cud0 = leaf(L"C{i↑_2,i↓_1,a_1;a↑_2<i↑_2,i↓_1>}", nullptr);
  REQUIRE(Cuu0.hash_value() != Cud0.hash_value());
  REQUIRE(Cuu0.hash_value() ==
          EvalExpr(parse(L"C{i↑_1,i↑_2,a_1;a↑_1<i↑_1,i↑_2>}")->as<Tensor>())
              .hash_value());
  // an inert hook (no blind slot) is the hook-less identity
  KramersBlindness inert{
      .blind_slot = [](Tensor const&, std::size_t) { return false; },
      .erase_space = kb.erase_space};
  REQUIRE(leaf(L"C{i↑_1,i↑_2,a_1;a↑_1<i↑_1,i↑_2>}", &inert).hash_value() ==
          Cuu0.hash_value());
}

TEST_CASE("kramers_blind_product_identity", "[eval_expr][kramers-blind]") {
  using namespace sequant;
  using namespace sequant::eval;
  auto lax_braket = sequant::tests::scoped_lax_braket_pairing();
  auto isr = mbpt::make_min_sr_spaces(mbpt::SpinConvention::None);
  mbpt::add_fermi_spin(*isr);
  Context ctx = get_default_context();
  ctx.set(isr);
  auto resetter = set_scoped_default_context(ctx);
  auto parse = [](std::wstring_view s) {
    return deserialize(s, {.def_perm_symm = Symmetry::Nonsymm,
                           .def_braket_symm = Hermiticity::NonHermitian});
  };
  BinarizationOptions opts{
      .kramers_blindness = {
          .blind_slot =
              [](Tensor const& t, std::size_t slot) {
                return t.label() == L"C" && slot < 2;
              },
          .erase_space =
              [](IndexSpace const& s) {
                if ((s.qns().to_int32() & mbpt::mask_v<mbpt::Spin>) == 0)
                  return s;
                if (mbpt::to_spin(s.qns()) == mbpt::Spin::any) return s;
                return mbpt::make_spinalpha(Index(s, 1)).space();
              }}};
  auto tree = [&](std::wstring_view head, std::wstring_view rhs,
                  BinarizationOptions const& o) {
    return binarize(ResultExpr{parse(head)->as<Tensor>(), parse(rhs)}, o);
  };
  using Node = FullBinaryNode<EvalExpr>;
  TreeNodeEqualityComparator<Node> eq;
  // PPL-like half projection (a_3 plays the aux index): one identity across
  // the pair flavours, spelled as the union residual blocks spell them
  auto Puu = tree(L"I{i↑_2,i↑_1,a_2,a_3;a↑_1<i↑_1,i↑_2>}",
                  L"g{a_1,a_2,a_3} * C{i↑_1,i↑_2,a_1;a↑_1<i↑_1,i↑_2>}", opts);
  auto Pud = tree(L"I{i↑_2,i↓_1,a_2,a_3;a↑_2<i↑_2,i↓_1>}",
                  L"g{a_1,a_2,a_3} * C{i↑_2,i↓_1,a_1;a↑_2<i↑_2,i↓_1>}", opts);
  auto Pdd = tree(L"I{i↓_2,i↓_1,a_2,a_3;a↑_1<i↓_1,i↓_2>}",
                  L"g{a_1,a_2,a_3} * C{i↓_1,i↓_2,a_1;a↑_1<i↓_1,i↓_2>}", opts);
  REQUIRE(Puu->hash_value() == Pud->hash_value());
  REQUIRE(Puu->hash_value() == Pdd->hash_value());
  REQUIRE(eq(Puu, Pud));
  REQUIRE(eq(Puu, Pdd));
  // the result keeps its as-written labels
  REQUIRE(ranges::any_of(Pud->canon_indices(), [](Index const& i) {
    return i.full_label() == L"i↓_1";
  }));
  // a flavoured non-blind leaf pins the index: g(i↑,..) vs g(i↓,..) differ
  auto Quu = tree(L"I{i↑_2,i↑_1,a_3;a↑_1<i↑_1,i↑_2>}",
                  L"g{a_1,i↑_1,a_3} * C{i↑_1,i↑_2,a_1;a↑_1<i↑_1,i↑_2>}", opts);
  auto Qdd = tree(L"I{i↓_2,i↓_1,a_3;a↑_1<i↓_1,i↓_2>}",
                  L"g{a_1,i↓_1,a_3} * C{i↓_1,i↓_2,a_1;a↑_1<i↓_1,i↓_2>}", opts);
  REQUIRE(Quu->hash_value() != Qdd->hash_value());
  REQUIRE(!eq(Quu, Qdd));
  // the PNS component stays distinctive
  auto Puu_dn =
      tree(L"I{i↑_2,i↑_1,a_2,a_3;a↓_1<i↑_1,i↑_2>}",
           L"g{a_1,a_2,a_3} * C{i↑_1,i↑_2,a_1;a↓_1<i↑_1,i↑_2>}", opts);
  REQUIRE(Puu->hash_value() != Puu_dn->hash_value());
  // hook off: nothing shared, identical to a hook-less binarize
  auto Puu0 = tree(L"I{i↑_2,i↑_1,a_2,a_3;a↑_1<i↑_1,i↑_2>}",
                   L"g{a_1,a_2,a_3} * C{i↑_1,i↑_2,a_1;a↑_1<i↑_1,i↑_2>}", {});
  auto Pud0 = tree(L"I{i↑_2,i↓_1,a_2,a_3;a↑_2<i↑_2,i↓_1>}",
                   L"g{a_1,a_2,a_3} * C{i↑_2,i↓_1,a_1;a↑_2<i↑_2,i↓_1>}", {});
  REQUIRE(Puu0->hash_value() != Pud0->hash_value());
  REQUIRE(
      Puu0->hash_value() ==
      binarize(ResultExpr{
                   parse(L"I{i↑_2,i↑_1,a_2,a_3;a↑_1<i↑_1,i↑_2>}")->as<Tensor>(),
                   parse(L"g{a_1,a_2,a_3} * "
                         L"C{i↑_1,i↑_2,a_1;a↑_1<i↑_1,i↑_2>}")})
          ->hash_value());
  // the CSV spelling C{a~; a<ij>} (pair labels only as protos): blind on
  // the composite slot; f pins one pair label through a plain slot
  BinarizationOptions optsp{
      .kramers_blindness = {
          .blind_slot =
              [](Tensor const& t, std::size_t slot) {
                Index const& ix = *(t.const_slots().begin() + slot);
                return t.label() == L"C" && ix.has_proto_indices();
              },
          .erase_space =
              [](IndexSpace const& s) {
                if ((s.qns().to_int32() & mbpt::mask_v<mbpt::Spin>) == 0)
                  return s;
                if (mbpt::to_spin(s.qns()) == mbpt::Spin::any) return s;
                return mbpt::make_spinalpha(Index(s, 1)).space();
              }}};
  auto Cuu_p = tree(L"I{a_2,a_3;a↑_1<i↑_1,i↑_2>}",
                    L"g{a_1,a_2,a_3} * C{a_1;a↑_1<i↑_1,i↑_2>}", optsp);
  auto Cud_p = tree(L"I{a_2,a_3;a↑_2<i↑_2,i↓_1>}",
                    L"g{a_1,a_2,a_3} * C{a_1;a↑_2<i↑_2,i↓_1>}", optsp);
  auto Cdd_p = tree(L"I{a_2,a_3;a↑_1<i↓_1,i↓_2>}",
                    L"g{a_1,a_2,a_3} * C{a_1;a↑_1<i↓_1,i↓_2>}", optsp);
  REQUIRE(Cuu_p->hash_value() == Cud_p->hash_value());
  REQUIRE(Cuu_p->hash_value() == Cdd_p->hash_value());
  REQUIRE(eq(Cuu_p, Cud_p));
  auto Fuu_p =
      tree(L"I{i↑_1,a_3;a↑_1<i↑_1,i↑_2>}",
           L"g{a_1,a_2,a_3} * C{a_1;a↑_1<i↑_1,i↑_2>} * f{a_2;i↑_1}", optsp);
  auto Fdd_p =
      tree(L"I{i↓_1,a_3;a↑_1<i↓_1,i↓_2>}",
           L"g{a_1,a_2,a_3} * C{a_1;a↑_1<i↓_1,i↓_2>} * f{a_2;i↓_1}", optsp);
  REQUIRE(Fuu_p->hash_value() != Fdd_p->hash_value());
  // a sum of two blind products is one identity across the pair flavours
  auto Suu = tree(L"I{i↑_2,i↑_1,a_2,a_3;a↑_1<i↑_1,i↑_2>}",
                  L"g{a_1,a_2,a_3} * C{i↑_1,i↑_2,a_1;a↑_1<i↑_1,i↑_2>} + "
                  L"f{a_1,a_2,a_3} * C{i↑_1,i↑_2,a_1;a↑_1<i↑_1,i↑_2>}",
                  opts);
  auto Sud = tree(L"I{i↑_2,i↓_1,a_2,a_3;a↑_2<i↑_2,i↓_1>}",
                  L"g{a_1,a_2,a_3} * C{i↑_2,i↓_1,a_1;a↑_2<i↑_2,i↓_1>} + "
                  L"f{a_1,a_2,a_3} * C{i↑_2,i↓_1,a_1;a↑_2<i↑_2,i↓_1>}",
                  opts);
  REQUIRE(Suu->hash_value() == Sud->hash_value());
  REQUIRE(eq(Suu, Sud));
}

TEST_CASE("kramers_blind_guards", "[eval_expr][kramers-blind]") {
  using namespace sequant;
  using namespace sequant::eval;
  auto lax_braket = sequant::tests::scoped_lax_braket_pairing();
  auto isr = mbpt::make_min_sr_spaces(mbpt::SpinConvention::None);
  mbpt::add_fermi_spin(*isr);
  Context ctx = get_default_context();
  ctx.set(isr);
  auto resetter = set_scoped_default_context(ctx);
  auto parse = [](std::wstring_view s) {
    return deserialize(s, {.def_perm_symm = Symmetry::Nonsymm,
                           .def_braket_symm = Hermiticity::NonHermitian});
  };
  auto erase = [](IndexSpace const& s) {
    if ((s.qns().to_int32() & mbpt::mask_v<mbpt::Spin>) == 0) return s;
    if (mbpt::to_spin(s.qns()) == mbpt::Spin::any) return s;
    return mbpt::make_spinalpha(Index(s, 1)).space();
  };
  auto C = parse(L"C{i↓_1,i↓_2,a↓_1;a↑_1<i↓_1,i↓_2>}")->as<Tensor>();
  SECTION("a blind slot must be pure occupied") {
    KramersBlindness bad{
        .blind_slot = [](Tensor const&, std::size_t s) { return s == 2; },
        .erase_space = erase};
    REQUIRE_THROWS_AS(erasable_indices(std::array{ExprPtr(ex<Tensor>(C))}, bad),
                      std::invalid_argument);
  }
  SECTION("a blind composite slot must be indexed by pure-occupied protos") {
    auto D = parse(L"D{a_1;a↑_1<a↓_2>}")->as<Tensor>();
    KramersBlindness bad{
        .blind_slot = [](Tensor const&, std::size_t s) { return s == 1; },
        .erase_space = erase};
    REQUIRE_THROWS_AS(erasable_indices(std::array{ExprPtr(ex<Tensor>(D))}, bad),
                      std::invalid_argument);
    // with the pair labels also in plain slots, the plain slots govern: a
    // blind composite alone erases nothing here (its protos follow the
    // non-blind plain slots), and it is not a violation
    KramersBlindness ok{
        .blind_slot = [](Tensor const&, std::size_t s) { return s == 3; },
        .erase_space = erase};
    REQUIRE(erasable_indices(std::array{ExprPtr(ex<Tensor>(C))}, ok).empty());
  }
  SECTION("an index blind in one slot and not in another of one leaf") {
    auto D = parse(L"D{i↓_1,i↓_2;i↓_1}")->as<Tensor>();
    KramersBlindness bad{
        .blind_slot = [](Tensor const&, std::size_t s) { return s < 2; },
        .erase_space = erase};
    REQUIRE_THROWS_AS(erasable_indices(std::array{ExprPtr(ex<Tensor>(D))}, bad),
                      std::invalid_argument);
  }
  SECTION("inert hook == hook-less identity, leaf and tree") {
    BinarizationOptions inert{
        .kramers_blindness = {
            .blind_slot = [](Tensor const&, std::size_t) { return false; },
            .erase_space = erase}};
    auto e = parse(L"g{a_1,a_2,a_3} * C{i↑_1,i↑_2,a_1;a↑_1<i↑_1,i↑_2>}");
    auto head = parse(L"I{i↑_2,i↑_1,a_2,a_3;a↑_1<i↑_1,i↑_2>}")->as<Tensor>();
    auto t0 = binarize(ResultExpr{head, e}, {});
    auto t1 = binarize(ResultExpr{head, e}, inert);
    REQUIRE(t0->hash_value() == t1->hash_value());
    REQUIRE(!t1->has_identity_erasure());
    REQUIRE(t1->identity_tensor() == nullptr);
    using Node = FullBinaryNode<EvalExpr>;
    REQUIRE(TreeNodeEqualityComparator<Node>{}(t0, t1));
  }
}

#include <SeQuant/core/eval/eval_node.hpp>

TEST_CASE("kramers_fold_batch_annotations",
          "[eval_expr][time-reversal][batched-here]") {
  auto lax_braket = sequant::tests::scoped_lax_braket_pairing();
  // The optimizer's per-node batch annotations
  // (BinarizationOptions::node_batch_axes) name the term's own indices. A
  // member of a family that reads the shared value as its time-reversal
  // image is binarized in its own spelling, so it consumes its annotations as
  // given, like the representative.
  using namespace sequant;
  using namespace sequant::eval;
  auto isr = mbpt::make_min_sr_spaces(mbpt::SpinConvention::None);
  mbpt::add_fermi_spin(*isr);
  Context ctx = get_default_context();
  ctx.set(isr);
  ctx.set(
      CanonicalizeOptions{.fold_kramers_eval_leaves =
                              CanonicalizeOptions::FoldKramersEvalLeaves::Yes});
  auto resetter = set_scoped_default_context(ctx);
  const Index i1(L"i↑_1"), i2(L"i↑_2");
  const Index au(L"a↑_1", {i1, i2}), ad(L"a↓_1", {i1, i2});
  const Index a1(L"a_1"), a2(L"a_2"), a3(L"a_3");
  auto mk = [](std::wstring_view lbl, std::initializer_list<Index> b,
               std::initializer_list<Index> k) {
    return ex<Tensor>(lbl, bra(b), ket(k), Symmetry::Nonsymm,
                      BraKetSymmetry::Nonsymm, ColumnSymmetry::Nonsymm,
                      KramersSymmetry::TimeReversal);
  };
  BinarizationOptions opts{
      .kramers_blindness = {
          .blind_slot =
              [](Tensor const& t, std::size_t slot) {
                return t.label() == L"C" && slot == 1;
              },
          .erase_space =
              [](IndexSpace const& s) {
                if (mbpt::to_spin(s.qns()) == mbpt::Spin::any) return s;
                return mbpt::make_spinalpha(Index(s, 1)).space();
              }},
      .kramers_fold_intermediates = true};
  // one DP node, I{a_2,a_3;a<i,i>} = g{a_1;a_2,a_3} * C{a_1;a<i,i>}: sliced
  // on the pair label i↑_1 (External, opened here) and on a_1 (Contracted:
  // its reduction is here)
  using axes_t = container::svector<std::pair<Index, BatchModeType>>;
  NodeBatchAnnotation ann;
  ann.axes =
      axes_t{{i1, BatchModeType::External}, {a1, BatchModeType::Contracted}};
  ann.opened_here = ann.axes;
  ann.effective_count = 3;
  ann.order_aware = true;
  opts.node_batch_axes = {ann};
  auto rhs = [&](Index const& comp) {
    return ex<Product>(
        ExprPtrList{mk(L"g", {a1}, {a2, a3}), mk(L"C", {a1}, {comp})});
  };
  auto bin = [](ExprPtr const& e, IndexSet const& ext,
                BinarizationOptions const& o) {
    std::size_t counter = 0;
    auto node = impl::binarize(e, ext, o, counter);
    REQUIRE(counter == o.node_batch_axes.size());
    return node;
  };
  // the representative keeps its annotation as given
  auto up = bin(rhs(au), IndexSet{au, a2, a3}, opts);
  REQUIRE(up->op_type() == EvalOp::Product);
  CHECK_FALSE(up->canon_transform().time_reversed);
  CHECK(up->node_slice_mask() == ann.axes);
  CHECK(up->batch_loops_opened_here() == ann.opened_here);

  // the down member: the same value, read as its image, and the same
  // annotation, in its own spelling
  auto dn = bin(rhs(ad), IndexSet{ad, a2, a3}, opts);
  REQUIRE(dn->op_type() == EvalOp::Product);
  CHECK(dn->canon_transform().time_reversed);
  CHECK(dn->hash_value() == up->hash_value());
  CHECK(dn->node_slice_mask() == ann.axes);
  CHECK(dn->batch_loops_opened_here() == ann.opened_here);
  CHECK(dn->batch_effective_count() == 3);
  CHECK(dn->batch_order_aware());
}

namespace {
/// Fixtures of the time-reversal identity tests (mpqc
/// doc/dev/specs/2026-12-02-time-reversal-unique-values-design.md, part A and
/// test 2). The networks are those of the HSeOH PNS-CCSD diagnostic of
/// 2026-12-02, whose measured relations (X = eps * [conj] P S Y, S the half
/// exchanges) are the expectations here. A partner X of Y = ΘX satisfies
/// value(X) = (-1)^n F(value(Y)), n the number of down-flavoured slots of
/// the tensors of X (blind slots aside), F = conj o S, S signed on a union
/// mode carried by an odd number of slots and unsigned otherwise; the
/// transforms of two members that read one stored value therefore satisfy
/// compose(T_X, inverse(T_Y)) == {(-1)^n, S}, whichever of the two is the
/// representative, and so do the canonical phases of both (which the
/// diagnostic needed to get 78 of 78 signs right).
namespace trs_identity {
using namespace sequant;
using HX = HalfExchange;
using Node = FullBinaryNode<EvalExpr>;
using kinds_t = std::map<std::wstring, HalfExchange>;
using renaming_t = std::map<std::wstring, std::wstring>;

/// the minimal SR spaces with the spin flavours registered as Kramers
/// partners (i↑/i↓ and a↑/a↓, whose unions are i and a) and the
/// density-fitting space Κ, which has no flavour; leaves orient as the
/// intermediates do
Context context() {
  auto isr = mbpt::make_min_sr_spaces(mbpt::SpinConvention::None);
  mbpt::add_fermi_spin(*isr);
  mbpt::add_df_spaces(isr);
  Context ctx = get_default_context();
  ctx.set(isr);
  ctx.set(
      CanonicalizeOptions{.fold_kramers_eval_leaves =
                              CanonicalizeOptions::FoldKramersEvalLeaves::Yes});
  return ctx;
}

/// the tensor spelled @p s, with no symmetry but the Kramers one @p ks
ExprPtr T(std::wstring_view s,
          KramersSymmetry ks = KramersSymmetry::TimeReversal) {
  auto const t = deserialize(s, {.def_perm_symm = Symmetry::Nonsymm,
                                 .def_braket_symm = BraKetSymmetry::Nonsymm,
                                 .def_col_symm = ColumnSymmetry::Nonsymm})
                     ->as<Tensor>();
  return ex<Tensor>(t.label(), bra(t.bra()), ket(t.ket()), aux(t.aux()),
                    Symmetry::Nonsymm, BraKetSymmetry::Nonsymm,
                    ColumnSymmetry::Nonsymm, ks);
}

/// the product of the tensors spelled @p factors, time-reversal symmetric
ExprPtr P(std::initializer_list<std::wstring_view> factors) {
  container::svector<ExprPtr> fs;
  for (auto f : factors) fs.push_back(T(f));
  return ex<Product>(fs);
}

/// the head tensor spelled @p s (its symmetries do not matter)
Tensor head(std::wstring_view s) {
  return deserialize(s, {.def_perm_symm = Symmetry::Nonsymm,
                         .def_braket_symm = BraKetSymmetry::Nonsymm,
                         .def_col_symm = ColumnSymmetry::Nonsymm})
      ->as<Tensor>();
}

/// the indices spelled @p specs (an index with proto indices is spelled as
/// in a tensor, `a↑_1<i↑_1,i↑_2>`)
IndexSet indices(std::initializer_list<std::wstring_view> specs) {
  IndexSet result;
  for (auto s : specs)
    result.insert(
        deserialize(L"X{" + std::wstring(s) + L"}")->as<Tensor>().bra()[0]);
  return result;
}

/// the pair labels of a composite slot of a projector C are Kramers-blind
/// (the PNS spelling C{a~;a<ij>}, see kramers_blind.hpp)
eval::KramersBlindness pair_labels_blind() {
  return {.blind_slot =
              [](Tensor const& t, std::size_t slot) {
                Index const& ix = *(t.const_slots().begin() + slot);
                return t.label() == L"C" && ix.has_proto_indices();
              },
          .erase_space =
              [](IndexSpace const& s) {
                if ((s.qns().to_int32() & mbpt::mask_v<mbpt::Spin>) == 0)
                  return s;
                if (mbpt::to_spin(s.qns()) == mbpt::Spin::any) return s;
                return mbpt::make_spinalpha(Index(s, 1)).space();
              }};
}

/// the options of the Kramers CSV path: the time-reversal identity on, with
/// the blindness @p kb
BinarizationOptions options(eval::KramersBlindness kb = pair_labels_blind()) {
  return {.kramers_blindness = std::move(kb),
          .kramers_fold_intermediates = true};
}

/// the evaluation tree of @p e with the indices @p open kept open, as an
/// enclosing expression binarizes its factors
Node bin(ExprPtr const& e, IndexSet const& open,
         BinarizationOptions const& o = options()) {
  std::size_t counter = 0;
  return impl::binarize(e, open, o, counter);
}

/// the expected exchange kind of each of @p ixs, looked up by its label
container::svector<HalfExchange> kinds(Index::index_vector const& ixs,
                                       kinds_t const& by_label) {
  container::svector<HalfExchange> result;
  for (auto const& ix : ixs) {
    auto const it = by_label.find(std::wstring(ix.label()));
    if (it == by_label.end())
      FAIL("no expected exchange kind for " << toUtf8(ix.full_label()));
    result.push_back(it->second);
  }
  return result;
}

/// @p ix with its label and those of its proto indices renamed by @p ren
Index renamed(Index const& ix, renaming_t const& ren) {
  std::wstring lbl(ix.label());
  if (auto const it = ren.find(lbl); it != ren.end()) lbl = it->second;
  if (!ix.has_proto_indices()) return Index(lbl);
  container::vector<Index> protos;
  for (auto const& p : ix.proto_indices()) protos.push_back(renamed(p, ren));
  return Index(lbl, std::move(protos));
}

Index::index_vector renamed(Index::index_vector const& ixs,
                            renaming_t const& ren) {
  Index::index_vector result;
  for (auto const& ix : ixs) result.push_back(renamed(ix, ren));
  return result;
}

bool reversed(Node const& n) {
  return n->canon_transform().time_reversed.has_value();
}

/// the transform that takes the value of @p y to the value of @p x, both
/// read from one stored value through their own transforms
CanonTransform relation(Node const& x, Node const& y) {
  return compose(x->canon_transform(), inverse(y->canon_transform()));
}

/// the time reversal with phase @p phase over the modes @p ixs, whose
/// exchange kinds @p by_label gives
CanonTransform reversal(std::int8_t phase, Index::index_vector const& ixs,
                        kinds_t const& by_label) {
  return {.phase = phase, .time_reversed = kinds(ixs, by_label)};
}

std::string str(Index::index_vector const& ixs) {
  std::wstring out;
  for (auto const& ix : ixs) out += std::wstring(ix.full_label()) + L" ";
  return toUtf8(out);
}

std::string str(CanonTransform const& t) {
  std::string s = "{phase " + std::to_string(int(t.phase));
  if (t.conj) s += ", conj";
  if (t.braket_swap) s += ", swap";
  if (t.time_reversed) {
    s += ", TR [";
    for (auto h : *t.time_reversed)
      s += h == HX::None ? 'N' : h == HX::Unsigned ? 'U' : 'S';
    s += "]";
  }
  return s + "}";
}

std::string str(Node const& n) {
  return "layout " + str(n->canon_indices()) + "transform " +
         str(n->canon_transform()) + " hash " + std::to_string(n->hash_value());
}

/// @p x and @p y are one value: one hash, equal for the comparator, and
/// value(x) = @p expected (value(y))
void check_one_value(Node const& x, Node const& y,
                     CanonTransform const& expected) {
  INFO("x: " << str(x));
  INFO("y: " << str(y));
  INFO("expected x <- y: " << str(expected));
  CHECK(x->hash_value() == y->hash_value());
  CHECK(TreeNodeEqualityComparator<Node>{}(x, y));
  CHECK(relation(x, y) == expected);
}

/// the mode signature of @p n is the exchange kinds @p by_label gives
void check_signature(Node const& n, kinds_t const& by_label) {
  INFO(str(n));
  REQUIRE(n->mode_signature().has_value());
  CHECK(*n->mode_signature() == kinds(n->canon_indices(), by_label));
}

/// the flavours of the flavoured modes of @p ixs, in order
std::wstring flavours(Index::index_vector const& ixs) {
  std::wstring out;
  for (auto const& ix : ixs)
    for (wchar_t c : ix.label())
      if (c == L'↑' || c == L'↓') out += c;
  return out;
}

}  // namespace trs_identity
}  // namespace

TEST_CASE("trs_identity_partner_with_free_pair_index",
          "[eval_expr][time-reversal]") {
  // RESULTS 2, partnerUC_v224_v845: the pair-to-pair overlap with a free
  // pair-basis (composite union) index, which the KramersFlip fold skipped.
  // X = C{a↑_2<i↑_1,i↑_2>;a_1} C{a_1;a_3<i↑_2,i_1>} and its partner with a↓
  // (the pair labels are blind on C, so they are not flipped): X = +conj(S Y)
  // with a signed exchange on the inner union mode a_3 (one slot) and an
  // unsigned one on the outer mode i_1 (a pair label, no slot); the node
  // phases were +1, +1, the outer and inner permutations the identity.
  using namespace trs_identity;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto scope = set_scoped_default_context(context());
  auto const X = bin(P({L"C{a↑_2<i↑_1,i↑_2>;a_1}", L"C{a_1;a_3<i↑_2,i_1>}"}),
                     indices({L"a↑_2<i↑_1,i↑_2>", L"a_3<i↑_2,i_1>"}));
  auto const Y = bin(P({L"C{a↓_2<i↑_1,i↑_2>;a_1}", L"C{a_1;a_3<i↑_2,i_1>}"}),
                     indices({L"a↓_2<i↑_1,i↑_2>", L"a_3<i↑_2,i_1>"}));
  kinds_t const k{{L"i↑_1", HX::None},    {L"i↑_2", HX::None},
                  {L"i_1", HX::Unsigned}, {L"a↑_2", HX::None},
                  {L"a↓_2", HX::None},    {L"a_3", HX::Signed}};
  INFO("X: " << str(X));
  INFO("Y: " << str(Y));
  REQUIRE(X->op_type() == EvalOp::Product);
  REQUIRE(Y->op_type() == EvalOp::Product);
  // the up spelling has fewer down-first tensors (0 against 1): it is the
  // representative
  CHECK_FALSE(reversed(X));
  CHECK(reversed(Y));
  // each lists its own labels in the stored order
  CHECK(Y->canon_indices() ==
        renamed(X->canon_indices(), {{L"a↑_2", L"a↓_2"}}));
  check_one_value(X, Y, reversal(+1, X->canon_indices(), k));
  check_signature(X, k);
  check_signature(Y, k);
  CHECK_FALSE(X->self_image());
  CHECK_FALSE(Y->self_image());
}

TEST_CASE("trs_identity_mixed_flavours", "[eval_expr][time-reversal]") {
  // RESULTS 2, the four-member family {v687, v688, v711, v712}: v687 = N1
  // below, v711 its partner, v688 / v712 their KramersFlip wrappers. Today
  // two values in transposed layouts; here one value. N1 = -conj(P S N2)
  // with signed exchanges on the union modes i_1, i_2 (one slot each) and
  // the measured outer permutation [0,1,3,2]: the partner lists the two
  // flavoured modes in the other order. N3 and N4 are relabelings of N1
  // and N2 that also exchange the roles of i_1 and i_2 (twins: X = T).
  using namespace trs_identity;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto scope = set_scoped_default_context(context());
  auto const N1 = bin(P({L"C{a_4;a_5<i↑_1>}", L"t{a_5<i↑_1>;i↑_1}",
                         L"g{i_1;i↓_2;Κ_1}", L"g{i_2;a_4;Κ_1}"}),
                      indices({L"i_1", L"i_2", L"i↑_1", L"i↓_2"}));
  auto const N2 = bin(P({L"C{a_4;a_5<i↓_1>}", L"t{a_5<i↓_1>;i↓_1}",
                         L"g{i_1;i↑_2;Κ_1}", L"g{i_2;a_4;Κ_1}"}),
                      indices({L"i_1", L"i_2", L"i↓_1", L"i↑_2"}));
  auto const N3 = bin(P({L"C{a_6;a_7<i↑_3>}", L"t{a_7<i↑_3>;i↑_3}",
                         L"g{i_2;i↓_4;Κ_2}", L"g{i_1;a_6;Κ_2}"}),
                      indices({L"i_1", L"i_2", L"i↑_3", L"i↓_4"}));
  auto const N4 = bin(P({L"C{a_6;a_7<i↓_3>}", L"t{a_7<i↓_3>;i↓_3}",
                         L"g{i_2;i↑_4;Κ_2}", L"g{i_1;a_6;Κ_2}"}),
                      indices({L"i_1", L"i_2", L"i↓_3", L"i↑_4"}));
  kinds_t const k{{L"i_1", HX::Signed}, {L"i_2", HX::Signed},
                  {L"i↑_1", HX::None},  {L"i↓_1", HX::None},
                  {L"i↑_2", HX::None},  {L"i↓_2", HX::None},
                  {L"i↑_3", HX::None},  {L"i↓_3", HX::None},
                  {L"i↑_4", HX::None},  {L"i↓_4", HX::None}};
  INFO("N1: " << str(N1));
  INFO("N2: " << str(N2));
  INFO("N3: " << str(N3));
  INFO("N4: " << str(N4));
  // one of the two orientations is the representative, which one the
  // label-free rule decides
  CHECK(reversed(N1) != reversed(N2));
  CHECK(reversed(N3) == reversed(N1));
  CHECK(reversed(N4) == reversed(N2));
  // the members list their own labels position by position (the network has
  // no automorphism, so the correspondence is unique)
  CHECK(N2->canon_indices() ==
        renamed(N1->canon_indices(), {{L"i↑_1", L"i↓_1"}, {L"i↓_2", L"i↑_2"}}));
  CHECK(N3->canon_indices() ==
        renamed(N1->canon_indices(), {{L"i_1", L"i_2"},
                                      {L"i_2", L"i_1"},
                                      {L"i↑_1", L"i↑_3"},
                                      {L"i↓_2", L"i↓_4"}}));
  CHECK(N4->canon_indices() ==
        renamed(N1->canon_indices(), {{L"i_1", L"i_2"},
                                      {L"i_2", L"i_1"},
                                      {L"i↑_1", L"i↓_3"},
                                      {L"i↓_2", L"i↑_4"}}));
  // the partner has the two flavoured modes in the other order
  CHECK(flavours(N1->canon_indices()) != flavours(N2->canon_indices()));
  check_one_value(N1, N2, reversal(-1, N1->canon_indices(), k));
  check_one_value(N3, N4, reversal(-1, N3->canon_indices(), k));
  check_one_value(N1, N4, reversal(-1, N1->canon_indices(), k));
  check_one_value(N1, N3, CanonTransform{});
  check_one_value(N2, N4, CanonTransform{});
  for (auto const* n : {&N1, &N2, &N3, &N4}) {
    check_signature(*n, k);
    CHECK_FALSE((*n)->self_image());
  }
}

TEST_CASE("trs_identity_self_image", "[eval_expr][time-reversal]") {
  // RESULTS 2, self_v659_v659: g{i_1;i↓_2;Κ_1} g{i_2;i↑_1;Κ_1} is its own
  // partner (X = -conj(P S X), P = [1,0,3,2]): its image
  // g{i_1;i↑_2;Κ_1} g{i_2;i↓_1;Κ_1} is a renaming of it. Marked, not
  // reversed, one value with that spelling as a twin.
  using namespace trs_identity;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto scope = set_scoped_default_context(context());
  auto const S1 = bin(P({L"g{i_1;i↓_2;Κ_1}", L"g{i_2;i↑_1;Κ_1}"}),
                      indices({L"i_1", L"i_2", L"i↑_1", L"i↓_2"}));
  auto const S2 = bin(P({L"g{i_1;i↑_2;Κ_1}", L"g{i_2;i↓_1;Κ_1}"}),
                      indices({L"i_1", L"i_2", L"i↑_2", L"i↓_1"}));
  kinds_t const k{{L"i_1", HX::Signed}, {L"i_2", HX::Signed},
                  {L"i↑_1", HX::None},  {L"i↓_1", HX::None},
                  {L"i↑_2", HX::None},  {L"i↓_2", HX::None}};
  INFO("S1: " << str(S1));
  INFO("S2: " << str(S2));
  CHECK(S1->self_image());
  CHECK(S2->self_image());
  CHECK_FALSE(reversed(S1));
  CHECK_FALSE(reversed(S2));
  // S2 is S1 renamed (i_1 <-> i_2, i↑_1 -> i↑_2, i↓_2 -> i↓_1)
  CHECK(S2->canon_indices() ==
        renamed(S1->canon_indices(), {{L"i_1", L"i_2"},
                                      {L"i_2", L"i_1"},
                                      {L"i↑_1", L"i↑_2"},
                                      {L"i↓_2", L"i↓_1"}}));
  check_one_value(S1, S2, CanonTransform{});
  check_signature(S1, k);
  check_signature(S2, k);
  // a network without a flavoured index is its own image (nothing to
  // replace)
  auto const U =
      bin(P({L"g{i_1;i_3;Κ_1}", L"g{i_3;i_2;Κ_1}"}), indices({L"i_1", L"i_2"}));
  CHECK(U->self_image());
  CHECK_FALSE(reversed(U));
  check_signature(U, {{L"i_1", HX::Signed}, {L"i_2", HX::Signed}});
}

TEST_CASE("trs_identity_leaf_pair", "[eval_expr][time-reversal]") {
  // RESULTS 2/3, leaf_v40_v658: X = g{i_1;i↑_1;Κ_1}, Y = g{i_1;i↓_2;Κ_1},
  // X = +conj(S Y), signed exchange of the union slot i_1; node phases +1,
  // +1. Leaves with a union slot were exempt from the leaf fold.
  using namespace trs_identity;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto scope = set_scoped_default_context(context());
  auto const X = bin(T(L"g{i_1;i↑_1;Κ_1}"), {});
  auto const Y = bin(T(L"g{i_1;i↓_2;Κ_1}"), {});
  REQUIRE(X.leaf());
  REQUIRE(Y.leaf());
  kinds_t const k{{L"i_1", HX::Signed},
                  {L"i↑_1", HX::None},
                  {L"i↓_2", HX::None},
                  {L"Κ_1", HX::None}};
  CHECK_FALSE(reversed(X));
  CHECK(reversed(Y));
  CHECK(Y->canon_indices() ==
        renamed(X->canon_indices(), {{L"i↑_1", L"i↓_2"}}));
  check_one_value(X, Y, reversal(+1, X->canon_indices(), k));
  check_signature(X, k);
  check_signature(Y, k);
  // a reversed leaf is fetched as its image (what a leaf provider serves)
  // and denotes itself (the spelling an enclosing network is built from)
  CHECK(Y->expr()->as<Tensor>() == T(L"g{i_1;i↑_2;Κ_1}")->as<Tensor>());
  CHECK(Y->denoted_expr()->as<Tensor>() == T(L"g{i_1;i↓_2;Κ_1}")->as<Tensor>());
  // ... and names its canonical indices as the stored spelling does,
  // position by position
  CHECK(X->stored_indices() == X->canon_indices());
  CHECK(Y->stored_indices() ==
        renamed(Y->canon_indices(), {{L"i↓_2", L"i↑_2"}}));

  // the nested leaf pair of RESULTS 2, leaf_v198_v773 (partner + blind:
  // the pair labels of the projector are blind): the shape of
  // C{a↑_1<i↑_1,i↑_2>;a_2} / C{a↓_1<i↑_1,i↑_2>;a_2}, X - conjT vanishing,
  // a signed exchange on outer mode 2, the union slot a_2; the sign by the
  // rule of RESULTS 3, n = 0
  auto const M1 = bin(T(L"C{a↑_1<i↑_1,i↑_2>;a_2}"), {});
  auto const M2 = bin(T(L"C{a↓_1<i↑_1,i↑_2>;a_2}"), {});
  kinds_t const km{{L"i↑_1", HX::None},
                   {L"i↑_2", HX::None},
                   {L"a_2", HX::Signed},
                   {L"a↑_1", HX::None},
                   {L"a↓_1", HX::None}};
  CHECK_FALSE(reversed(M1));
  CHECK(reversed(M2));
  CHECK(M2->canon_indices() ==
        renamed(M1->canon_indices(), {{L"a↑_1", L"a↓_1"}}));
  check_one_value(M1, M2, reversal(+1, M1->canon_indices(), km));
  check_signature(M1, km);
  check_signature(M2, km);
}

TEST_CASE("trs_identity_sum_and_root_down", "[eval_expr][time-reversal]") {
  // The summands of a Sum and the root of a ResultExpr were exempt from the
  // fold. In the down orientation every summand is reversed alike, so the
  // reversal hoists to the Sum, and a down root is reversed: one value with
  // the up spelling, value(down) = (-1)^1 F(value(up)) (one down composite,
  // the phase of the KramersFlip test before), signed on the union legs a_2,
  // a_3; the blind pair labels and the composite are read in place.
  using namespace trs_identity;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto scope = set_scoped_default_context(context());
  auto const sum = [](std::wstring const& c) {
    return ex<Sum>(ExprPtrList{P({L"g{a_1;a_2,a_3}", L"C{a_1;" + c + L"}"}),
                               P({L"h{a_1;a_2,a_3}", L"C{a_1;" + c + L"}"})});
  };
  kinds_t const k{{L"a_2", HX::Signed}, {L"a_3", HX::Signed},
                  {L"a↑_1", HX::None},  {L"a↓_1", HX::None},
                  {L"i↑_1", HX::None},  {L"i↑_2", HX::None}};
  renaming_t const flip{{L"a↑_1", L"a↓_1"}};
  SECTION("a Sum root") {
    auto const up = binarize(ResultExpr{head(L"I{a_2,a_3;a↑_1<i↑_1,i↑_2>}"),
                                        sum(L"a↑_1<i↑_1,i↑_2>")},
                             options());
    auto const dn = binarize(ResultExpr{head(L"I{a_2,a_3;a↓_1<i↑_1,i↑_2>}"),
                                        sum(L"a↓_1<i↑_1,i↑_2>")},
                             options());
    INFO("up: " << str(up));
    INFO("dn: " << str(dn));
    REQUIRE(up->op_type() == EvalOp::Sum);
    REQUIRE(dn->op_type() == EvalOp::Sum);
    CHECK_FALSE(reversed(up));
    CHECK(reversed(dn));
    CHECK(dn->canon_indices() == renamed(up->canon_indices(), flip));
    check_one_value(dn, up, reversal(-1, dn->canon_indices(), k));
    check_signature(up, k);
    check_signature(dn, k);
    // each summand in the down orientation, a reversed member of the up one
    for (auto const which : {0, 1}) {
      auto const& s_up = which == 0 ? up.left() : up.right();
      auto const& s_dn = which == 0 ? dn.left() : dn.right();
      CHECK_FALSE(reversed(s_up));
      CHECK(reversed(s_dn));
      check_one_value(s_dn, s_up, reversal(-1, s_dn->canon_indices(), k));
    }
  }
  SECTION("a Product root") {
    auto const rhs = [](std::wstring const& c) {
      return P({L"g{a_1;a_2,a_3}", L"C{a_1;" + c + L"}"});
    };
    auto const up = binarize(ResultExpr{head(L"I{a_2,a_3;a↑_1<i↑_1,i↑_2>}"),
                                        rhs(L"a↑_1<i↑_1,i↑_2>")},
                             options());
    auto const dn = binarize(ResultExpr{head(L"I{a_2,a_3;a↓_1<i↑_1,i↑_2>}"),
                                        rhs(L"a↓_1<i↑_1,i↑_2>")},
                             options());
    REQUIRE(up->op_type() == EvalOp::Product);
    REQUIRE(dn->op_type() == EvalOp::Product);
    CHECK_FALSE(reversed(up));
    CHECK(reversed(dn));
    CHECK(dn->canon_indices() == renamed(up->canon_indices(), flip));
    check_one_value(dn, up, reversal(-1, dn->canon_indices(), k));
  }
}

TEST_CASE("trs_identity_sum_hoist_or_salt", "[eval_expr][time-reversal]") {
  // A Sum has no network of its own. A = f{a_2;a↑_1} k{a↑_1;a_3} and
  // B = m{a_2;a↑_1} n{a↑_1;a_3} are representatives (no down slot), ΘA and
  // ΘB their reversed partners (two down slots each, so value(ΘA) =
  // +F(value(A)), signed on the union modes a_2, a_3). A + B and ΘA + ΘB
  // are one value (the reversal hoists), and so are A + ΘB and ΘA + B (each
  // the image of the other: the Sum takes one orientation by a label-free
  // rule); the two families are distinct values, which a Sum that ignored
  // the reversal of its summands would confuse.
  using namespace trs_identity;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto scope = set_scoped_default_context(context());
  auto const A = [](std::wstring const& x) {
    return P({L"f{a_2;" + x + L"}", L"k{" + x + L";a_3}"});
  };
  auto const B = [](std::wstring const& x) {
    return P({L"m{a_2;" + x + L"}", L"n{" + x + L";a_3}"});
  };
  auto const S = [&](std::wstring const& xa, std::wstring const& xb) {
    return binarize(
        ResultExpr{head(L"I{a_2;a_3}"), ex<Sum>(ExprPtrList{A(xa), B(xb)})},
        options());
  };
  auto const S1 = S(L"a↑_1", L"a↑_1");
  auto const S2 = S(L"a↑_1", L"a↓_1");
  auto const S3 = S(L"a↓_1", L"a↑_1");
  auto const S4 = S(L"a↓_1", L"a↓_1");
  kinds_t const k{{L"a_2", HX::Signed}, {L"a_3", HX::Signed}};
  INFO("S1: " << str(S1));
  INFO("S2: " << str(S2));
  INFO("S3: " << str(S3));
  INFO("S4: " << str(S4));
  for (auto const* s : {&S1, &S2, &S3, &S4})
    REQUIRE((*s)->op_type() == EvalOp::Sum);
  CHECK_FALSE(reversed(S1));
  CHECK(reversed(S4));
  CHECK(reversed(S2) != reversed(S3));
  CHECK(S4->canon_indices() == S1->canon_indices());
  CHECK(S3->canon_indices() == S2->canon_indices());
  check_one_value(S4, S1, reversal(+1, S4->canon_indices(), k));
  check_one_value(S2, S3, reversal(+1, S2->canon_indices(), k));
  CHECK(S1->hash_value() != S2->hash_value());
  for (auto const* s : {&S1, &S2, &S3, &S4}) check_signature(*s, k);
}

TEST_CASE("trs_identity_sum_factor_stand_in", "[eval_expr][time-reversal]") {
  // The tensor that stands for a Sum in an enclosing network carries the
  // Sum's orientation, and its sign under a reversal of that network follows
  // from the Sum's orientation and exchange kinds, not from its down slots.
  using namespace trs_identity;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto scope = set_scoped_default_context(context());
  SECTION("a Sum with a flavoured slot") {
    // (g C + h C) Y and its image: value(down) = (-1)^1 F(value(up)) (the
    // composite a↓_1; the pair labels inside it are no slots), signed on
    // the free union leg a_4. No blindness here: the erasure of an
    // enclosing network reads its leaves only, so pair labels that only the
    // tensor standing for a Sum carries are not blind there, and the image
    // flips them.
    auto const prod = [](std::wstring const& c) {
      auto const s =
          ex<Sum>(ExprPtrList{P({L"g{a_1;a_2,a_3}", L"C{a_1;" + c + L"}"}),
                              P({L"h{a_1;a_2,a_3}", L"C{a_1;" + c + L"}"})});
      return ex<Product>(Product{1, ExprPtrList{s, T(L"Y{a_2,a_3;a_4}")},
                                 Product::Flatten::No});
    };
    auto const no_blindness = options(eval::KramersBlindness{});
    auto const up = bin(prod(L"a↑_1<i↑_1,i↑_2>"),
                        indices({L"a_4", L"a↑_1<i↑_1,i↑_2>"}), no_blindness);
    auto const dn = bin(prod(L"a↓_1<i↓_1,i↓_2>"),
                        indices({L"a_4", L"a↓_1<i↓_1,i↓_2>"}), no_blindness);
    kinds_t const k{{L"a_4", HX::Signed}, {L"a↑_1", HX::None},
                    {L"a↓_1", HX::None},  {L"i↑_1", HX::None},
                    {L"i↑_2", HX::None},  {L"i↓_1", HX::None},
                    {L"i↓_2", HX::None}};
    INFO("up: " << str(up));
    INFO("dn: " << str(dn));
    REQUIRE(up->op_type() == EvalOp::Product);
    REQUIRE(dn->op_type() == EvalOp::Product);
    CHECK_FALSE(reversed(up));
    CHECK(reversed(dn));
    CHECK(
        dn->canon_indices() ==
        renamed(up->canon_indices(),
                {{L"a↑_1", L"a↓_1"}, {L"i↑_1", L"i↓_1"}, {L"i↑_2", L"i↓_2"}}));
    check_one_value(dn, up, reversal(-1, dn->canon_indices(), k));
    check_signature(up, k);
    check_signature(dn, k);
    // the Sums themselves: one value, the down one reversed as a whole
    REQUIRE(up.left()->op_type() == EvalOp::Sum);
    REQUIRE(dn.left()->op_type() == EvalOp::Sum);
    CHECK(reversed(dn.left()));
    check_one_value(dn.left(), up.left(),
                    reversal(-1, dn.left()->canon_indices(),
                             {{L"a_2", HX::Signed},
                              {L"a_3", HX::Signed},
                              {L"a↑_1", HX::None},
                              {L"a↓_1", HX::None},
                              {L"i↑_1", HX::None},
                              {L"i↑_2", HX::None},
                              {L"i↓_1", HX::None},
                              {L"i↓_2", HX::None}}));
  }
  SECTION("a Sum without a flavoured slot") {
    // (A + B) Y and (ΘA + ΘB) Y with A, B of trs_identity_sum_hoist_or_salt:
    // the reversed Sum looks like the other one, slot for slot, so only the
    // orientation its stand-in carries makes the second product the
    // (reversed) image of the first rather than the same spelling;
    // value((ΘA + ΘB) Y) = (-1)^2 F(value((A + B) Y)), signed on a_2, a_4.
    // Likewise (A + ΘB) Y and (ΘA + B) Y.
    auto const prod = [](std::wstring const& xa, std::wstring const& xb) {
      auto const s = ex<Sum>(
          ExprPtrList{P({L"f{a_2;" + xa + L"}", L"k{" + xa + L";a_3}"}),
                      P({L"m{a_2;" + xb + L"}", L"n{" + xb + L";a_3}"})});
      return bin(ex<Product>(Product{1, ExprPtrList{s, T(L"Y{a_3;a_4}")},
                                     Product::Flatten::No}),
                 indices({L"a_2", L"a_4"}));
    };
    auto const Q1 = prod(L"a↑_1", L"a↑_1");
    auto const Q2 = prod(L"a↑_1", L"a↓_1");
    auto const Q3 = prod(L"a↓_1", L"a↑_1");
    auto const Q4 = prod(L"a↓_1", L"a↓_1");
    kinds_t const k{{L"a_2", HX::Signed}, {L"a_4", HX::Signed}};
    INFO("Q1: " << str(Q1));
    INFO("Q2: " << str(Q2));
    INFO("Q3: " << str(Q3));
    INFO("Q4: " << str(Q4));
    for (auto const* q : {&Q1, &Q2, &Q3, &Q4})
      REQUIRE((*q)->op_type() == EvalOp::Product);
    CHECK_FALSE(reversed(Q1));
    CHECK(reversed(Q4));
    CHECK(reversed(Q2) != reversed(Q3));
    check_one_value(Q4, Q1, reversal(+1, Q4->canon_indices(), k));
    check_one_value(Q2, Q3, reversal(+1, Q2->canon_indices(), k));
    CHECK(Q1->hash_value() != Q2->hash_value());
    for (auto const* q : {&Q1, &Q2, &Q3, &Q4}) check_signature(*q, k);
  }
}

TEST_CASE("trs_identity_blind_placeholders_held",
          "[eval_expr][time-reversal]") {
  // The orientation is decided on the Kramers-blind (erased) network and the
  // blind indices are their own images. With the plain occupied slots of the
  // projector blind (the spelling of kramers_blind_product_identity), the
  // three networks below are one value: Hd and Hd' differ in the flavour of
  // a blind label only (one stored value already today) and both are the
  // image of Hu. value(Hd) = (-1)^n F(value(Hu)) with n = 1 (the composite
  // a↓_1): a blind slot carries no sign -- counting the blind i↓_2 of Hd
  // would give +1 for Hd and -1 for Hd', which read one stored value.
  using namespace trs_identity;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto scope = set_scoped_default_context(context());
  auto kb = pair_labels_blind();
  kb.blind_slot = [](Tensor const& t, std::size_t slot) {
    return t.label() == L"C" && slot < 2;
  };
  auto const tree = [&kb](std::wstring const& i1, std::wstring const& i2,
                          std::wstring const& c) {
    auto const comp = c + L"<" + i1 + L"," + i2 + L">";
    return binarize(
        ResultExpr{head(L"I{" + i1 + L"," + i2 + L",a_2,a_3;" + comp + L"}"),
                   P({L"g{a_1,a_2,a_3}",
                      L"C{" + i1 + L"," + i2 + L",a_1;" + comp + L"}"})},
        options(kb));
  };
  auto const Hu = tree(L"i↑_1", L"i↓_2", L"a↑_1");
  auto const Hd = tree(L"i↑_1", L"i↓_2", L"a↓_1");
  auto const Hd2 = tree(L"i↑_1", L"i↑_2", L"a↓_1");
  kinds_t const k{{L"i↑_1", HX::None},  {L"i↓_2", HX::None},
                  {L"i↑_2", HX::None},  {L"a_2", HX::Signed},
                  {L"a_3", HX::Signed}, {L"a↑_1", HX::None},
                  {L"a↓_1", HX::None}};
  INFO("Hu: " << str(Hu));
  INFO("Hd: " << str(Hd));
  INFO("Hd': " << str(Hd2));
  CHECK_FALSE(reversed(Hu));
  CHECK(reversed(Hd));
  CHECK(reversed(Hd2));
  CHECK(Hd->canon_indices() ==
        renamed(Hu->canon_indices(), {{L"a↑_1", L"a↓_1"}}));
  check_one_value(Hd, Hu, reversal(-1, Hd->canon_indices(), k));
  check_one_value(Hd2, Hu, reversal(-1, Hd2->canon_indices(), k));
  check_signature(Hu, k);
  check_signature(Hd, k);
  // the projector leaf of Hd is stored as its image, its blind indices (and
  // the pair labels of its composite) as written
  auto const& C = Hd.left()->is_tensor() && Hd.left().leaf() &&
                          Hd.left()->as_tensor().label() == L"C"
                      ? Hd.left()
                      : Hd.right();
  REQUIRE(C.leaf());
  REQUIRE(C->as_tensor().label() == L"C");
  CHECK(C->kramers_folded());
  CHECK(C->stored_indices() ==
        renamed(C->canon_indices(), {{L"a↓_1", L"a↑_1"}}));
}

TEST_CASE("trs_identity_pinned", "[eval_expr][time-reversal]") {
  // No image, the node pinned in its own spelling: two values, nothing
  // reversed, no mode signature
  using namespace trs_identity;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto scope = set_scoped_default_context(context());
  auto const pinned = [](Node const& x, Node const& y) {
    INFO("x: " << str(x));
    INFO("y: " << str(y));
    CHECK(x->hash_value() != y->hash_value());
    CHECK_FALSE(reversed(x));
    CHECK_FALSE(reversed(y));
  };
  SECTION("a leaf that is not time-reversal symmetric") {
    auto const prod = [](std::wstring const& c) {
      return ex<Product>(
          ExprPtrList{T(L"g{a_1;a_2,a_3}"),
                      T(L"C{a_1;" + c + L"}", KramersSymmetry::Nonsymm)});
    };
    auto const up = bin(prod(L"a↑_1<i↑_1,i↑_2>"),
                        indices({L"a_2", L"a_3", L"a↑_1<i↑_1,i↑_2>"}));
    auto const dn = bin(prod(L"a↓_1<i↑_1,i↑_2>"),
                        indices({L"a_2", L"a_3", L"a↓_1<i↑_1,i↑_2>"}));
    pinned(up, dn);
    CHECK_FALSE(up->mode_signature().has_value());
    CHECK_FALSE(dn->mode_signature().has_value());
  }
  SECTION("a contracted union index carried by an odd number of slots") {
    // a_1 in the aux slots of three tensors: the signs of its three
    // exchanges do not cancel
    auto const prod = [](std::wstring const& f) {
      return P({L"X{a" + f + L"_2;;a_1}", L"Y{a" + f + L"_3;;a_1}",
                L"Z{a" + f + L"_4;;a_1}"});
    };
    auto const up = bin(prod(L"↑"), indices({L"a↑_2", L"a↑_3", L"a↑_4"}));
    auto const dn = bin(prod(L"↓"), indices({L"a↓_2", L"a↓_3", L"a↓_4"}));
    pinned(up, dn);
    CHECK_FALSE(up->mode_signature().has_value());
  }
  SECTION("a scalar factor not known to be real") {
    auto const gc = [](std::wstring const& c) {
      return P({L"g{a_1;a_2,a_3}", L"C{a_1;" + c + L"}"});
    };
    auto const open_up = indices({L"a_2", L"a_3", L"a↑_1<i↑_1,i↑_2>"});
    auto const open_dn = indices({L"a_2", L"a_3", L"a↓_1<i↑_1,i↑_2>"});
    kinds_t const k{{L"a_2", HX::Signed}, {L"a_3", HX::Signed},
                    {L"a↑_1", HX::None},  {L"a↓_1", HX::None},
                    {L"i↑_1", HX::None},  {L"i↑_2", HX::None}};
    // a real scalar commutes with F: still one value
    {
      auto const two = ex<Constant>(2);
      auto const up = bin(two * gc(L"a↑_1<i↑_1,i↑_2>"), open_up);
      auto const dn = bin(two * gc(L"a↓_1<i↑_1,i↑_2>"), open_dn);
      CHECK(reversed(dn));
      check_one_value(dn, up, reversal(-1, dn->canon_indices(), k));
    }
    // an imaginary one does not (F(i x) = -i F(x)): the product with the
    // scalar is pinned, the product without it is still one value
    {
      auto const imag = ex<Constant>(Constant::scalar_type{0, 1});
      auto const up = bin(imag * gc(L"a↑_1<i↑_1,i↑_2>"), open_up);
      auto const dn = bin(imag * gc(L"a↓_1<i↑_1,i↑_2>"), open_dn);
      pinned(up, dn);
      REQUIRE_FALSE(up.leaf());
      REQUIRE_FALSE(dn.leaf());
      check_one_value(dn.left(), up.left(),
                      reversal(-1, dn.left()->canon_indices(), k));
    }
    // a Variable, of unknown reality, stepped over in a contraction or
    // multiplying a contraction
    for (bool const first : {true, false}) {
      auto const prod = [first](std::wstring const& c) {
        auto const x = ex<Variable>(L"x");
        auto const g = T(L"g{a_1;a_2,a_3}");
        auto const C = T(L"C{a_1;" + c + L"}");
        return first ? ex<Product>(ExprPtrList{x, g, C})
                     : ex<Product>(ExprPtrList{g, C, x});
      };
      INFO("the Variable " << (first ? "first" : "last"));
      pinned(bin(prod(L"a↑_1<i↑_1,i↑_2>"), open_up),
             bin(prod(L"a↓_1<i↑_1,i↑_2>"), open_dn));
    }
  }
  SECTION("a scalar-valued product") {
    auto const up = bin(P({L"f{i↑_1;a_1}", L"t{a_1;i↑_1}"}), {});
    auto const dn = bin(P({L"f{i↓_1;a_1}", L"t{a_1;i↓_1}"}), {});
    REQUIRE(up->is_scalar());
    pinned(up, dn);
  }
  SECTION("an imaginary scale below an enclosing network") {
    // X = g C scaled by i, one and two levels below the parent: (i X) Y and
    // ((i X) Y) Z, both orientations. Every network that steps over the
    // scale is pinned (two values); X itself is still one value.
    auto const keep = Product::Flatten::No;
    Constant::scalar_type const i{0, 1};
    auto const X = [](std::wstring const& c) {
      return P({L"g{a_1;a_2,a_3}", L"C{a_1;" + c + L"}"});
    };
    auto const iX = [&](std::wstring const& c) {
      return ex<Product>(Product{i, ExprPtrList{X(c)}, keep});
    };
    auto const iXY = [&](std::wstring const& c) {
      return ex<Product>(
          Product{1, ExprPtrList{iX(c), T(L"Y{a_3;a_4}")}, keep});
    };
    auto const iXYZ = [&](std::wstring const& c) {
      return ex<Product>(
          Product{1, ExprPtrList{iXY(c), T(L"Z{a_4;a_5}")}, keep});
    };
    kinds_t const k{{L"a_2", HX::Signed}, {L"a_3", HX::Signed},
                    {L"a↑_1", HX::None},  {L"a↓_1", HX::None},
                    {L"i↑_1", HX::None},  {L"i↑_2", HX::None}};
    std::wstring const cu = L"a↑_1<i↑_1,i↑_2>", cd = L"a↓_1<i↑_1,i↑_2>";
    {
      INFO("(i X) Y");
      auto const up = bin(iXY(cu), indices({L"a_2", L"a_4", cu}));
      auto const dn = bin(iXY(cd), indices({L"a_2", L"a_4", cd}));
      REQUIRE(up->op_type() == EvalOp::Product);
      pinned(up, dn);
      // the scaled node
      REQUIRE_FALSE(up.left().leaf());
      pinned(up.left(), dn.left());
      // X
      REQUIRE(up.left().left()->op_type() == EvalOp::Product);
      CHECK(reversed(dn.left().left()));
      check_one_value(dn.left().left(), up.left().left(),
                      reversal(-1, dn.left().left()->canon_indices(), k));
    }
    {
      INFO("((i X) Y) Z");
      auto const up = bin(iXYZ(cu), indices({L"a_2", L"a_5", cu}));
      auto const dn = bin(iXYZ(cd), indices({L"a_2", L"a_5", cd}));
      pinned(up, dn);
      pinned(up.left(), dn.left());
      pinned(up.left().left(), dn.left().left());
      check_one_value(
          dn.left().left().left(), up.left().left().left(),
          reversal(-1, dn.left().left().left()->canon_indices(), k));
    }
    {
      // i g C Y: the scale prefixes a product of three tensors, whose
      // contractions are still one value
      INFO("i g C Y");
      auto const prod = [&](std::wstring const& c) {
        return ex<Product>(
            Product{i, ExprPtrList{T(L"g{a_1;a_2,a_3}"),
                                   T(L"C{a_1;" + c + L"}"), T(L"Y{a_3;a_4}")}});
      };
      auto const up = bin(prod(cu), indices({L"a_2", L"a_4", cu}));
      auto const dn = bin(prod(cd), indices({L"a_2", L"a_4", cd}));
      pinned(up, dn);
      REQUIRE(up.left()->op_type() == EvalOp::Product);
      CHECK(reversed(dn.left()));
      CHECK(dn.left()->hash_value() == up.left()->hash_value());
      CHECK(TreeNodeEqualityComparator<Node>{}(dn.left(), up.left()));
    }
  }
}

TEST_CASE("trs_identity_free_union_composite_with_erased_pair_label",
          "[eval_expr][time-reversal]") {
  // RESULTS 1, v315 / v1123 / v1358: a free union composite a_3 whose pair
  // labels are blind on the projector. In v1358 one pair label, i↓_1, is
  // erased (its blind placeholder is of the ↑ space), so the network's named
  // composite carries the placeholder; the parity of its slots must still be
  // found. X = +conj(S Y), signed on the inner union mode a_3 (one slot);
  // node phases +1, +1.
  using namespace trs_identity;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto scope = set_scoped_default_context(context());
  auto const net = [](std::wstring const& c, std::wstring const& pair) {
    return bin(
        P({L"C{" + c + L"<" + pair + L">;a_1}", L"C{a_1;a_4<i_1>}",
           L"t{a_4<i_1>;i_1}", L"C{a_2;a_3<" + pair + L">}", L"f{i_1;a_2}"}),
        indices({c + L"<" + pair + L">", L"a_3<" + pair + L">"}));
  };
  auto const v315 = net(L"a↑_1", L"i↑_1,i↑_2");
  auto const v1123 = net(L"a↓_1", L"i↑_1,i↑_2");
  auto const v1358 = net(L"a↓_1", L"i↑_2,i↓_1");
  kinds_t const k{{L"a↑_1", HX::None},  {L"a↓_1", HX::None},
                  {L"a_3", HX::Signed}, {L"i↑_1", HX::None},
                  {L"i↑_2", HX::None},  {L"i↓_1", HX::None}};
  INFO("v315: " << str(v315));
  INFO("v1123: " << str(v1123));
  INFO("v1358: " << str(v1358));
  CHECK_FALSE(reversed(v315));
  CHECK(reversed(v1123));
  CHECK(reversed(v1358));
  check_one_value(v315, v1123, reversal(+1, v315->canon_indices(), k));
  check_one_value(v315, v1358, reversal(+1, v315->canon_indices(), k));
  check_signature(v315, k);
  check_signature(v1358, k);
}

TEST_CASE("trs_identity_hermitian_leaf_partners",
          "[eval_expr][time-reversal]") {
  // The two partners of a Hermitian leaf end on ONE stored spelling: the
  // time-reversal orientation is decided before the up-row bra<->ket
  // exchange, so the exchange (when it fires) sees the representative's
  // labels for both. With the exchange first, f{i↓_1;a_2} was stored as
  // f{a_2;i↑_1} and its partner f{i↑_1;a_2} as written: two leaves, and
  // every product holding one missed its partner (the C of the family
  // v315 / v1123 of RESULTS 1, measured as two values in the HSeOH run).
  using namespace trs_identity;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto scope = set_scoped_default_context(context());
  // a time-reversal symmetric Hermitian tensor (BraKetSymmetry::Conjugate)
  auto const H = [](std::wstring_view s) {
    auto const t = T(s)->as<Tensor>();
    return ex<Tensor>(t.label(), bra(t.bra()), ket(t.ket()), aux(t.aux()),
                      Symmetry::Nonsymm, BraKetSymmetry::Conjugate,
                      ColumnSymmetry::Nonsymm, KramersSymmetry::TimeReversal);
  };
  // the Fock leaf, its flavoured slot in the bra and in the ket (RESULTS 1,
  // v118 / v195 is the ket case): X = +conj(S Y), S signed on the union slot
  kinds_t const kf{
      {L"i↑_1", HX::None}, {L"i↓_1", HX::None}, {L"a_2", HX::Signed}};
  for (auto const& [up, dn] : {std::pair{L"f{i↑_1;a_2}", L"f{i↓_1;a_2}"},
                               std::pair{L"f{a_2;i↑_1}", L"f{a_2;i↓_1}"}}) {
    auto const X = bin(H(up), {});
    auto const Y = bin(H(dn), {});
    INFO(toUtf8(up) << " / " << toUtf8(dn));
    REQUIRE(X.leaf());
    REQUIRE(Y.leaf());
    CHECK_FALSE(reversed(X));
    CHECK(reversed(Y));
    CHECK(Y->expr()->as<Tensor>() == X->expr()->as<Tensor>());
    check_one_value(X, Y, reversal(+1, X->canon_indices(), kf));
  }
  // the projector C{a f_1<i↑_1,i↑_2>;a_1}, its pair labels blind: the ↓
  // composite is the image of the ↑ one, signed on the union slot a_1
  kinds_t const kc{{L"i↑_1", HX::None},
                   {L"i↑_2", HX::None},
                   {L"a_1", HX::Signed},
                   {L"a↑_1", HX::None},
                   {L"a↓_1", HX::None}};
  auto const M1 = bin(H(L"C{a↑_1<i↑_1,i↑_2>;a_1}"), {});
  auto const M2 = bin(H(L"C{a↓_1<i↑_1,i↑_2>;a_1}"), {});
  CHECK_FALSE(reversed(M1));
  CHECK(reversed(M2));
  CHECK(M2->expr()->as<Tensor>() == M1->expr()->as<Tensor>());
  check_one_value(M1, M2, reversal(+1, M1->canon_indices(), kc));
}

namespace {
namespace trs_identity {
/// a time-reversal symmetric tensor spelled @p s with the bra<->ket symmetry
/// @p bks and no other symmetry
ExprPtr TB(std::wstring_view s, BraKetSymmetry bks) {
  auto const t = T(s)->as<Tensor>();
  return ex<Tensor>(t.label(), bra(t.bra()), ket(t.ket()), aux(t.aux()),
                    Symmetry::Nonsymm, bks, ColumnSymmetry::Nonsymm,
                    KramersSymmetry::TimeReversal);
}
}  // namespace trs_identity
}  // namespace

TEST_CASE("trs_identity_hermitian_adjoint_leaf_pair",
          "[eval_expr][time-reversal]") {
  // A Hermitian leaf (BraKetSymmetry::Conjugate) with its composite
  // (proto-carrying) slot in the ket, and its adjoint spelling with the
  // composite in the bra, are one array: C{a<ij>;a} = conj C{a;a<ij>}
  // element by element (the uranyl plan's 0/7#5 and 0/7#7, 73.3 GB each).
  // The adjoint is stored in the ket spelling and read through {conj, swap}:
  // one hash, the layouts (i,j,a,a<ij>), and the as-written spelling back
  // from denoted_expr().
  using namespace trs_identity;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto scope = set_scoped_default_context(context());
  auto const H = [](std::wstring_view s) {
    return TB(s, BraKetSymmetry::Conjugate);
  };
  auto const x_written = H(L"C{a_9;a_10<i_1,i_2>}");
  auto const y_written = H(L"C{a_10<i_1,i_2>;a_7}");
  auto const X = bin(x_written, {});
  auto const Y = bin(y_written, {});
  REQUIRE(X.leaf());
  REQUIRE(Y.leaf());
  INFO("X: " << str(X));
  INFO("Y: " << str(Y));
  CHECK(X->hash_value() == Y->hash_value());
  CHECK(X->canon_transform().trivial());
  CHECK(Y->canon_transform() ==
        CanonTransform{.conj = true, .braket_swap = true});
  CHECK_FALSE(reversed(Y));
  Index const i1(L"i_1"), i2(L"i_2"), pns(L"a_10", {i1, i2});
  CHECK(X->canon_indices() == Index::index_vector{i1, i2, Index(L"a_9"), pns});
  CHECK(Y->canon_indices() == Index::index_vector{i1, i2, Index(L"a_7"), pns});
  // the stored spelling has the composite in the ket
  auto const& ys = Y->expr()->as<Tensor>();
  REQUIRE(ys.bra_rank() == 1);
  CHECK_FALSE(ys.bra().at(0).has_proto_indices());
  CHECK(ys.ket().at(0).has_proto_indices());
  CHECK(*Y->denoted_expr() == *y_written);
  CHECK(*X->denoted_expr() == *x_written);
}

TEST_CASE("trs_identity_hermitian_adjoint_leaf_pair_flavoured_orbit",
          "[eval_expr][time-reversal]") {
  // The flavoured spellings of the adjoint pair: the ↑ composite, its
  // adjoint, their time-reversal images (↓ composite, ↑ plain row). All
  // four land on one stored spelling, related by the adjoint (ADJ), the time
  // reversal (TR) and both.
  using namespace trs_identity;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto scope = set_scoped_default_context(context());
  auto const H = [](std::wstring_view s) {
    return TB(s, BraKetSymmetry::Conjugate);
  };
  auto const X0 = bin(H(L"C{a↓_1;a↑_2<i↑_1>}"), {});
  auto const X1 = bin(H(L"C{a↑_2<i↑_1>;a↓_1}"), {});
  auto const X2 = bin(H(L"C{a↑_1;a↓_2<i↓_1>}"), {});
  auto const X3 = bin(H(L"C{a↓_2<i↓_1>;a↑_1}"), {});
  INFO("X0: " << str(X0));
  INFO("X1: " << str(X1));
  INFO("X2: " << str(X2));
  INFO("X3: " << str(X3));
  CHECK(X0->hash_value() == X1->hash_value());
  CHECK(X0->hash_value() == X2->hash_value());
  CHECK(X0->hash_value() == X3->hash_value());
  // the relative transforms: X1 the adjoint of X0, X2 its image, X3 both
  auto const r1 = relation(X1, X0), r2 = relation(X2, X0),
             r3 = relation(X3, X0);
  INFO("X1 <- X0: " << str(r1));
  INFO("X2 <- X0: " << str(r2));
  INFO("X3 <- X0: " << str(r3));
  CHECK((r1.conj && r1.braket_swap && !r1.time_reversed));
  CHECK((!r2.conj && !r2.braket_swap && r2.time_reversed));
  CHECK((r3.conj && r3.braket_swap && r3.time_reversed));
}

TEST_CASE("trs_identity_hermitian_adjoint_leaf_pair_rule_scope",
          "[eval_expr][time-reversal]") {
  // The scope of the adjoint rule (green before it, a guard): it fires on a
  // Hermitian leaf whose bra carries more composite slots than its ket, and
  // on nothing else. Each tensor below keeps its as-written spelling and no
  // conj/swap transform: a non-Hermitian amplitude with its composite in the
  // bra, a non-Hermitian pair-basis g, a Hermitian tensor with a composite
  // on both sides, an anti-Hermitian composite-in-bra tensor, a flat
  // Hermitian f and a flat g.
  using namespace trs_identity;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto scope = set_scoped_default_context(context());
  for (auto const& [s, bks] :
       {std::pair{std::wstring(L"t{a_1<i_1>;i_1}"), BraKetSymmetry::Nonsymm},
        std::pair{std::wstring(L"g{a_1<i_1,i_2>;a_2<i_1,i_2>;Κ_1}"),
                  BraKetSymmetry::Nonsymm},
        std::pair{std::wstring(L"C{a_1<i_1>;a_2<i_1,i_2>}"),
                  BraKetSymmetry::Conjugate},
        std::pair{std::wstring(L"C{a_1<i_1,i_2>;a_2}"),
                  BraKetSymmetry::AntiConjugate},
        std::pair{std::wstring(L"f{i_1;a_2}"), BraKetSymmetry::Conjugate},
        std::pair{std::wstring(L"g{i_1;a_2;Κ_1}"), BraKetSymmetry::Nonsymm}}) {
    INFO(toUtf8(s));
    auto const written = TB(s, bks);
    auto const N = bin(written, {});
    REQUIRE(N.leaf());
    INFO(str(N));
    CHECK_FALSE(N->canon_transform().conj);
    CHECK_FALSE(N->canon_transform().braket_swap);
    CHECK(*N->denoted_expr() == *written);
  }
}

TEST_CASE("trs_identity_antihermitian_uprow_partner",
          "[eval_expr][time-reversal]") {
  // An anti-Hermitian Kramers leaf (BraKetSymmetry::AntiConjugate) whose bra
  // carries a down-flavoured plain slot and whose ket carries a composite,
  // and its up-row partner (the bundles exchanged), are one value: the up-row
  // exchange brings the one onto the other through {-1, conj, swap},
  // whatever the composite counts. The composite rule is for Hermitian
  // leaves only, so its guard on the up-row exchange must be too. And the
  // leaf as written comes back from its stored spelling (denoted_expr(),
  // to_expr): re-marking the stored spelling consumes the -1 of the
  // anti-Hermitian adjoint, which is the leaf's own sign.
  using namespace trs_identity;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto scope = set_scoped_default_context(context());
  auto const A = [](std::wstring_view s) {
    return TB(s, BraKetSymmetry::AntiConjugate);
  };
  auto const X = bin(A(L"C{a↓_1;a↑_2<i↑_1>}"), {});
  auto const Y = bin(A(L"C{a↑_2<i↑_1>;a↓_1}"), {});
  REQUIRE(X.leaf());
  REQUIRE(Y.leaf());
  INFO("X: " << str(X));
  INFO("Y: " << str(Y));
  CHECK(X->hash_value() == Y->hash_value());
  auto const r = relation(X, Y);
  INFO("X <- Y: " << str(r));
  CHECK((r.conj && r.braket_swap));
  CHECK(r.phase == -1);
  for (auto const& [n, written] : {std::pair{&X, A(L"C{a↓_1;a↑_2<i↑_1>}")},
                                   std::pair{&Y, A(L"C{a↑_2<i↑_1>;a↓_1}")}}) {
    INFO("written " << toUtf8(to_latex(written)));
    ExprPtr denoted;
    REQUIRE_NOTHROW(denoted = (*n)->denoted_expr());
    INFO("denoted " << toUtf8(to_latex(denoted)) << ", leaf phase "
                    << int((*n)->leaf_phase()));
    CHECK(*to_expr(*n) == *written);
  }
}

TEST_CASE("trs_identity_hermitian_family_v315", "[eval_expr][time-reversal]") {
  // RESULTS 1, v315 / v1123 / v1358 with the symmetries MPQC gives the
  // tensors (C and f Hermitian, `N-H-S-E-T` / `A-H-S-E-T`; t `A-N-S-E-T`),
  // in the tree shape of the HSeOH run, (C·(C t))·(C f), and flat: one hash
  using namespace trs_identity;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto scope = set_scoped_default_context(context());
  auto const D = [](std::wstring const& s) { return deserialize(s); };
  auto const C = [&](std::wstring const& s) { return D(s + L":N-H-S-E-T"); };
  auto const f = D(L"f{i_1;a_2}:A-H-S-E-T");
  auto const t = D(L"t{a_4<i_1>;i_1}:A-N-S-E-T");
  auto const keep = Product::Flatten::No;
  auto const nested = [&](std::wstring const& c, std::wstring const& pair) {
    auto const Ct = ex<Product>(ExprPtrList{C(L"C{a_1;a_4<i_1>}"), t}, keep);
    auto const CCt = ex<Product>(
        ExprPtrList{C(L"C{" + c + L"<" + pair + L">;a_1}"), Ct}, keep);
    auto const Cf =
        ex<Product>(ExprPtrList{C(L"C{a_2;a_3<" + pair + L">}"), f}, keep);
    return bin(ex<Product>(ExprPtrList{CCt, Cf}, keep),
               indices({c + L"<" + pair + L">", L"a_3<" + pair + L">"}));
  };
  auto const flat = [&](std::wstring const& c, std::wstring const& pair) {
    return bin(ex<Product>(ExprPtrList{C(L"C{" + c + L"<" + pair + L">;a_1}"),
                                       C(L"C{a_1;a_4<i_1>}"), t,
                                       C(L"C{a_2;a_3<" + pair + L">}"), f}),
               indices({c + L"<" + pair + L">", L"a_3<" + pair + L">"}));
  };
  using shape_t = std::function<Node(std::wstring const&, std::wstring const&)>;
  for (shape_t const& shape : {shape_t{nested}, shape_t{flat}}) {
    auto const v315 = shape(L"a↑_1", L"i↑_1,i↑_2");
    auto const v1123 = shape(L"a↓_1", L"i↑_1,i↑_2");
    auto const v1358 = shape(L"a↓_1", L"i↑_2,i↓_1");
    INFO("v315: " << str(v315));
    INFO("v1123: " << str(v1123));
    INFO("v1358: " << str(v1358));
    CHECK(v315->hash_value() == v1123->hash_value());
    CHECK(v315->hash_value() == v1358->hash_value());
    CHECK(reversed(v315) != reversed(v1123));
    // and so is the left factor of each (in the nested shape C·(C t), the
    // node that split the family in the run)
    REQUIRE(!v315.leaf());
    CHECK(v315.left()->hash_value() == v1123.left()->hash_value());
    CHECK(v315.left()->hash_value() == v1358.left()->hash_value());
  }
}

TEST_CASE("trs_identity_image_is_a_bijection", "[eval_expr][time-reversal]") {
  // The image of a network renames its indices; two indices that it would
  // map onto one label (here the blind, held i↑_1 of the projector and the
  // image of the non-blind i↓_1 of g) make no network: refused
  using namespace trs_identity;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto scope = set_scoped_default_context(context());
  CHECK_THROWS_AS(bin(P({L"g{i↓_1;a_1}", L"C{a_1;a↑_2<i↑_1>}"}),
                      indices({L"i↓_1", L"a↑_2<i↑_1>"})),
                  sequant::Exception);
  // without the clash the network is oriented as usual
  CHECK_NOTHROW(bin(P({L"g{i↓_3;a_1}", L"C{a_1;a↑_2<i↑_1>}"}),
                    indices({L"i↓_3", L"a↑_2<i↑_1>"})));
}

TEST_CASE("trs_identity_subexpression_identity", "[eval_expr][time-reversal]") {
  // A symbolic common subexpression is the spelling it denotes: a node read
  // as the time-reversal image of the value it shares with its
  // representative is another intermediate (as a conjugated one is)
  using namespace trs_identity;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto scope = set_scoped_default_context(context());
  auto const X = bin(P({L"C{a↑_2<i↑_1,i↑_2>;a_1}", L"C{a_1;a_3<i↑_2,i_1>}"}),
                     indices({L"a↑_2<i↑_1,i↑_2>", L"a_3<i↑_2,i_1>"}));
  auto const Y = bin(P({L"C{a↓_2<i↑_1,i↑_2>;a_1}", L"C{a_1;a_3<i↑_2,i_1>}"}),
                     indices({L"a↓_2<i↑_1,i↑_2>", L"a_3<i↑_2,i_1>"}));
  REQUIRE(reversed(Y));
  REQUIRE(TreeNodeHasher<Node>{}(X) == TreeNodeHasher<Node>{}(Y));
  REQUIRE(TreeNodeEqualityComparator<Node>{}(X, Y));
  CHECK(SubexpressionHasher<Node>{}(X) != SubexpressionHasher<Node>{}(Y));
  CHECK_FALSE(SubexpressionEqualityComparator<Node>{}(X, Y));
  CHECK(SubexpressionEqualityComparator<Node>{}(X, X));
}

namespace {
/// the tensor spelled @p s, antisymmetric in its bra and in its ket, with the
/// time-reversal symmetry
sequant::ExprPtr TA(std::wstring_view s) {
  using namespace sequant;
  auto const t = deserialize(s, {.def_perm_symm = Symmetry::Nonsymm,
                                 .def_braket_symm = BraKetSymmetry::Nonsymm,
                                 .def_col_symm = ColumnSymmetry::Nonsymm})
                     ->as<Tensor>();
  return ex<Tensor>(t.label(), bra(t.bra()), ket(t.ket()), aux(t.aux()),
                    Symmetry::Antisymm, BraKetSymmetry::Nonsymm,
                    ColumnSymmetry::Symm, KramersSymmetry::TimeReversal);
}

/// the sign of the permutation that takes @p from to @p to (two orderings of
/// one set), or 0 if they are not
int permutation_parity(sequant::Index::index_vector const& from,
                       sequant::Index::index_vector const& to) {
  if (from.size() != to.size()) return 0;
  std::vector<std::size_t> p;
  for (auto const& ix : to) {
    auto const it = std::ranges::find(from, ix);
    if (it == from.end()) return 0;
    p.push_back(static_cast<std::size_t>(std::distance(from.begin(), it)));
  }
  int sign = 1;
  for (std::size_t a = 0; a != p.size(); ++a)
    for (std::size_t b = a + 1; b != p.size(); ++b)
      if (p[a] > p[b]) sign = -sign;
  return sign;
}
}  // namespace

TEST_CASE("trs_identity_canonical_path_families",
          "[eval_expr][time-reversal]") {
  // The canonical Kramers-traced path (dense CCk, no CSV): every index
  // flavoured, no union index, no blindness. A network and its image, both
  // as written, are one value, the down-majority one reversed, every entry of
  // the signature None, and value(image) = s p F(value(network)) with s =
  // (-1)^(down slots of the image, each tensor counted) and p the parity of
  // the antisymmetric slot reorder by which the image is spelled; a
  // relabeling is the same value read in its own labels. The relation is
  // composed from the two nodes' canonical transforms, so both canonical
  // phases are in it.
  using namespace trs_identity;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto scope = set_scoped_default_context(context());
  auto const PA = [](std::initializer_list<std::wstring_view> factors) {
    container::svector<ExprPtr> fs;
    for (auto f : factors) fs.push_back(TA(f));
    return ex<Product>(fs);
  };
  auto const none = [](Node const& n) {
    INFO(str(n));
    REQUIRE(n->mode_signature().has_value());
    CHECK(std::ranges::all_of(*n->mode_signature(),
                              [](HX h) { return h == HX::None; }));
  };
  // value(y) = phase F(value(x)) read position by position, the labels of y
  // the images of those of x under @p image, up to a permutation of
  // antisymmetric positions, whose parity the phase takes
  auto const family = [&](Node const& x, Node const& y, int s,
                          renaming_t const& image) {
    INFO("x: " << str(x));
    INFO("y: " << str(y));
    CHECK_FALSE(reversed(x));
    CHECK(reversed(y));
    auto const p = permutation_parity(renamed(x->canon_indices(), image),
                                      y->canon_indices());
    REQUIRE(p != 0);
    container::svector<HX> nones(x->canon_indices().size(), HX::None);
    check_one_value(y, x,
                    CanonTransform{.phase = static_cast<std::int8_t>(s * p),
                                   .time_reversed = nones});
    none(x);
    none(y);
  };
  // y is x relabeled by @p ren and multiplied by @p sign (the parity of the
  // slot reorders by which it is spelled)
  auto const relabeling = [&](Node const& x, Node const& y,
                              renaming_t const& ren, int sign) {
    INFO("x: " << str(x));
    INFO("y: " << str(y));
    CHECK(reversed(x) == reversed(y));
    auto const p = permutation_parity(renamed(x->canon_indices(), ren),
                                      y->canon_indices());
    REQUIRE(p != 0);
    check_one_value(
        y, x, CanonTransform{.phase = static_cast<std::int8_t>(sign * p)});
  };
  renaming_t const flip_ext{{L"a↑_1", L"a↓_1"}, {L"a↑_2", L"a↓_2"},
                            {L"a↓_2", L"a↑_2"}, {L"i↑_1", L"i↓_1"},
                            {L"i↑_2", L"i↓_2"}, {L"i↓_2", L"i↑_2"}};
  SECTION("g t, four down externals in the image") {
    // the particle-particle ladder of a doubles residual block
    auto const open = indices({L"a↑_1", L"a↑_2", L"i↑_1", L"i↑_2"});
    auto const open_d = indices({L"a↓_1", L"a↓_2", L"i↓_1", L"i↓_2"});
    auto const X =
        bin(PA({L"g{a↑_1,a↑_2;a↑_3,a↓_4}", L"t{a↑_3,a↓_4;i↑_1,i↑_2}"}), open);
    // its image as written, s = (-1)^(3 + 3)
    auto const Y =
        bin(PA({L"g{a↓_1,a↓_2;a↓_3,a↑_4}", L"t{a↓_3,a↑_4;i↓_1,i↓_2}"}), open_d);
    // the image with the bra of g reordered, p = -1
    auto const Y2 =
        bin(PA({L"g{a↓_2,a↓_1;a↓_3,a↑_4}", L"t{a↓_3,a↑_4;i↓_1,i↓_2}"}), open_d);
    family(X, Y, +1, flip_ext);
    family(X, Y2, -1, flip_ext);
    // relabelings: the externals and the dummies renamed, the dummies of
    // the second also reordered in both tensors (+1)
    auto const Xr =
        bin(PA({L"g{a↑_5,a↑_6;a↑_7,a↓_8}", L"t{a↑_7,a↓_8;i↑_5,i↑_6}"}),
            indices({L"a↑_5", L"a↑_6", L"i↑_5", L"i↑_6"}));
    auto const Yr =
        bin(PA({L"g{a↓_5,a↓_6;a↑_8,a↓_7}", L"t{a↑_8,a↓_7;i↓_5,i↓_6}"}),
            indices({L"a↓_5", L"a↓_6", L"i↓_5", L"i↓_6"}));
    renaming_t const r{{L"a↑_1", L"a↑_5"},
                       {L"a↑_2", L"a↑_6"},
                       {L"i↑_1", L"i↑_5"},
                       {L"i↑_2", L"i↑_6"}};
    renaming_t const rd{{L"a↓_1", L"a↓_5"},
                        {L"a↓_2", L"a↓_6"},
                        {L"i↓_1", L"i↓_5"},
                        {L"i↓_2", L"i↓_6"}};
    relabeling(X, Xr, r, +1);
    relabeling(Y, Yr, rd, +1);
    renaming_t flip_r;
    for (auto const& [from, to] : flip_ext)
      flip_r.emplace(r.contains(from) ? r.at(from) : from,
                     rd.contains(to) ? rd.at(to) : to);
    family(Xr, Yr, +1, flip_r);
  }
  SECTION("g t, three down externals in the image") {
    auto const X =
        bin(PA({L"g{a↑_1,a↓_2;a↑_3,a↓_4}", L"t{a↑_3,a↓_4;i↑_1,i↑_2}"}),
            indices({L"a↑_1", L"a↓_2", L"i↑_1", L"i↑_2"}));
    auto const Y =
        bin(PA({L"g{a↓_1,a↑_2;a↓_3,a↑_4}", L"t{a↓_3,a↑_4;i↓_1,i↓_2}"}),
            indices({L"a↓_1", L"a↑_2", L"i↓_1", L"i↓_2"}));
    auto const Y2 =
        bin(PA({L"g{a↑_2,a↓_1;a↓_3,a↑_4}", L"t{a↓_3,a↑_4;i↓_2,i↓_1}"}),
            indices({L"a↓_1", L"a↑_2", L"i↓_1", L"i↓_2"}));
    family(X, Y, -1, flip_ext);
    family(X, Y2, -1, flip_ext);  // two reorders, p = +1
  }
  SECTION("g t t, three down externals in the image") {
    // a quadratic (hole-hole ladder) term
    auto const X = bin(PA({L"g{i↑_3,i↓_4;a↑_5,a↓_6}", L"t{a↑_5,a↓_6;i↑_1,i↓_2}",
                           L"t{a↑_1,a↑_2;i↑_3,i↓_4}"}),
                       indices({L"a↑_1", L"a↑_2", L"i↑_1", L"i↓_2"}));
    auto const Y = bin(PA({L"g{i↓_3,i↑_4;a↓_5,a↑_6}", L"t{a↓_5,a↑_6;i↓_1,i↑_2}",
                           L"t{a↓_1,a↓_2;i↓_3,i↑_4}"}),
                       indices({L"a↓_1", L"a↓_2", L"i↓_1", L"i↑_2"}));
    family(X, Y, -1, flip_ext);
    auto const Xr =
        bin(PA({L"g{i↑_7,i↓_8;a↑_9,a↓_10}", L"t{a↑_9,a↓_10;i↑_5,i↓_6}",
                L"t{a↑_6,a↑_5;i↑_7,i↓_8}"}),
            indices({L"a↑_5", L"a↑_6", L"i↑_5", L"i↓_6"}));
    // the amplitude's bra reordered: -1
    relabeling(X, Xr,
               {{L"a↑_1", L"a↑_5"},
                {L"a↑_2", L"a↑_6"},
                {L"i↑_1", L"i↑_5"},
                {L"i↓_2", L"i↓_6"}},
               -1);
  }
}

TEST_CASE("binarize-broadcast-sum", "[EvalExpr][broadcast]") {
  using namespace sequant;
  using Node = FullBinaryNode<EvalExpr>;

  // the summands of the Sum chain at root, in order
  auto summands_of = [](Node const& root) {
    container::svector<Node const*> result;
    Node const* n = &root;
    while (!n->leaf() && (*n)->op_type() == EvalOp::Sum) {
      result.push_back(&n->right());
      n = &n->left();
    }
    result.push_back(n);
    std::ranges::reverse(result);
    return result;
  };
  auto indices_of = [](ResultExpr const& res) {
    return res.indices() | ranges::to<EvalExpr::index_vector>;
  };
  // n is a Broadcast node over the head of res
  auto broadcasts_over = [&indices_of](Node const& n, ResultExpr const& res) {
    if (n.leaf() || !n->is_broadcast()) return false;
    REQUIRE(n->op_type() == EvalOp::Broadcast);
    REQUIRE(n.right()->is_constant());
    REQUIRE(n->canon_indices() == indices_of(res));
    auto const& t = n->as_tensor();
    auto const head = res.result_as_tensor();
    REQUIRE(t.symmetry() == Symmetry::Nonsymm);
    REQUIRE(t.braket_symmetry() == BraKetSymmetry::Nonsymm);
    return std::ranges::equal(t.bra(), head.bra()) &&
           std::ranges::equal(t.ket(), head.ket()) &&
           std::ranges::equal(t.aux(), head.aux());
  };

  const ResultExpr d4 = deserialize<ResultExpr>(
      L"D{i_1,i_2;a_1,a_2} = ε{;a_1} + ε{;a_2} - ε{i_1;} - ε{i_2;}");

  SECTION("a Sum chain over Broadcast nodes of the summands") {
    auto const tree = binarize(d4);
    REQUIRE(tree->op_type() == EvalOp::Sum);
    REQUIRE(tree->as_tensor() == d4.result_as_tensor());
    auto const summands = summands_of(tree);
    REQUIRE(summands.size() == 4);
    auto const& eps = d4.expression()->as<Sum>().summands();
    for (std::size_t s = 0; s != 4; ++s) {
      CAPTURE(s);
      Node const& b = *summands[s];
      REQUIRE(broadcasts_over(b, d4));
      Node const& operand = b.left();
      if (s < 2) {
        // ε{;a_k}
        REQUIRE(operand.leaf());
        REQUIRE(*operand->expr() == *eps[s]);
      } else {
        // −1·ε{i_k;}
        REQUIRE(operand->op_type() == EvalOp::Product);
        REQUIRE(operand.left().leaf());
        REQUIRE(*operand.left()->expr() == *eps[s]->as<Product>().factor(0));
        REQUIRE(operand.right()->is_constant());
        REQUIRE(operand.right()->as_constant().value() == -1);
      }
      REQUIRE(b->canon_phase() == operand->canon_phase());
    }
  }

  SECTION("to_expr spells the broadcast summands as written") {
    auto const tree = binarize(d4);
    REQUIRE(*to_expr(tree) == *d4.expression());
  }

  SECTION("bra-ket-swapped supply counts as present") {
    const ResultExpr res =
        deserialize<ResultExpr>(L"D{i_1;a_1} = ε{a_1;} - ε{i_1;}");
    auto const summands_tree = binarize(res);
    auto const summands = summands_of(summands_tree);
    REQUIRE(summands.size() == 2);
    for (Node const* b : summands) REQUIRE(broadcasts_over(*b, res));
    // ε{a_1;} lacks i_1 only, ε{i_1;} lacks a_1 only
    REQUIRE(summands[0]->left()->canon_indices() ==
            EvalExpr::index_vector{Index{L"a_1"}});
    REQUIRE(summands[1]->left()->canon_indices() ==
            EvalExpr::index_vector{Index{L"i_1"}});
  }

  SECTION("scalar summands") {
    const ResultExpr res =
        deserialize<ResultExpr>(L"D{i_1;a_1} = ε{;a_1} - ε{i_1;} - E");
    auto const summands_tree = binarize(res);
    auto const summands = summands_of(summands_tree);
    REQUIRE(summands.size() == 3);
    Node const& e = *summands[2];
    REQUIRE(broadcasts_over(e, res));
    // −1·E, a scalar
    REQUIRE(e.left()->is_scalar());
    REQUIRE(e.left()->op_type() == EvalOp::Product);
    REQUIRE(e.left().left()->is_variable());
    REQUIRE(e.left().left()->as_variable() == Variable(L"E"));

    // a Constant summand
    const ResultExpr c = deserialize<ResultExpr>(L"R{a_1} = 2 + t{a_1}");
    auto const csummands_tree = binarize(c);
    auto const csummands = summands_of(csummands_tree);
    REQUIRE(csummands.size() == 2);
    auto const n_bcast = std::ranges::count_if(
        csummands, [&](Node const* n) { return broadcasts_over(*n, c); });
    REQUIRE(n_bcast == 1);
  }

  SECTION("a summand supplying every head index is not wrapped") {
    const ResultExpr complete = deserialize<ResultExpr>(
        L"R{i_1;a_1} = f{i_1;a_1} + g{i_1;i_2} t{i_2;a_1}");
    auto const complete_tree = binarize(complete);
    REQUIRE(std::ranges::none_of(summands_of(complete_tree), [](Node const* n) {
      return !n->leaf() && (*n)->is_broadcast();
    }));
    // a head index used twice (a Hadamard product) is supplied
    const ResultExpr hadamard = deserialize<ResultExpr>(
        L"R{i_1;a_1} = f{i_1;a_1} + M{i_1;a_1} D{a_1;i_1}");
    REQUIRE(is_valid(hadamard));
    auto const hadamard_tree = binarize(hadamard);
    REQUIRE(std::ranges::none_of(summands_of(hadamard_tree), [](Node const* n) {
      return !n->leaf() && (*n)->is_broadcast();
    }));
  }

  SECTION("a non-Sum rhs is not wrapped") {
    const ResultExpr res =
        deserialize<ResultExpr>(L"R{i_1;a_1} = 2 g{i_1;i_2} t{i_2;a_1}");
    auto const tree = binarize(res);
    REQUIRE(tree->op_type() == EvalOp::Product);
    tree.visit(
        [](Node const& n) { REQUIRE((n.leaf() || !n->is_broadcast())); });
  }

  SECTION("a non-Sum right-hand side cannot broadcast") {
    for (std::wstring_view spec :
         {L"D{i_1;a_1} = ε{;a_1}", L"D{i_1;a_1} = 2 ε{;a_1}", L"D{i_1;a_1} = E",
          L"D{i_1;a_1} = ε{;a_1} ε{;a_1}"}) {
      CAPTURE(toUtf8(spec));
      const ResultExpr res = deserialize<ResultExpr>(spec);
      REQUIRE_FALSE(is_valid(res));
      REQUIRE_THROWS_WITH(
          binarize(res),
          Catch::Matchers::ContainsSubstring("lacks head indices i_1") &&
              Catch::Matchers::ContainsSubstring(
                  "broadcast is only defined for a Sum under a head"));
    }
  }

  SECTION("a broadcast summand carrying a non-head index") {
    const ResultExpr res =
        deserialize<ResultExpr>(L"D{i_1;a_1} = ε{;a_1} + f{i_1,i_2;i_2}");
    REQUIRE_FALSE(is_valid(res));
    REQUIRE_THROWS_WITH(
        binarize(res),
        Catch::Matchers::ContainsSubstring("carries index i_2") &&
            Catch::Matchers::ContainsSubstring(
                "that is not an index of the result"));
  }

  SECTION("is_valid agrees with binarize on Hadamard products and traces") {
    for (std::wstring_view spec : {
             L"R{a_1;i_1} = f{a_1;i_1} g{i_1;}",
             L"R{a_1;i_1} = f{a_1;i_1} g{i_1;} + k{a_1;}",
             L"R{a_1;i_1} = f{a_1;i_1} g{i_1;} + k{a_1;i_2} m{i_2;}",
             L"R{i_1;a_1} = f{i_1;a_1} + h{i_2;i_2}",
             L"R{i_1;a_1} = f{i_1;a_1} + x h{i_2;i_2}",
             L"R{i_1;a_1} = f{a_1;} + g{i_1;} h{i_2;i_2}",
         }) {
      CAPTURE(toUtf8(spec));
      const ResultExpr res = deserialize<ResultExpr>(spec);
      bool binarizes = true;
      try {
        (void)binarize(res);
      } catch (const Exception&) {
        binarizes = false;
      }
      REQUIRE(is_valid(res) == binarizes);
    }
  }

  SECTION("a nested Sum broadcasts at the top level only") {
    const ResultExpr res = deserialize<ResultExpr>(
        L"R{i_1;a_1} = (f{i_1;} + g{i_1;}) c + h{i_1;a_1}");
    auto const summands_tree = binarize(res);
    auto const summands = summands_of(summands_tree);
    REQUIRE(summands.size() == 2);
    REQUIRE(broadcasts_over(*summands[0], res));
    REQUIRE(summands[0]->left()->canon_indices() ==
            EvalExpr::index_vector{Index{L"i_1"}});
    REQUIRE(summands[1]->leaf());
  }

  SECTION("a symmetrizer supplies its indices") {
    // the binarized summand carries the symmetrizer's indices, so a Broadcast
    // node would add no mode
    auto const no_broadcast = [](Node const& root) {
      bool found = false;
      root.visit([&](Node const& n) {
        if (!n.leaf() && n->is_broadcast()) found = true;
      });
      return !found;
    };
    const ResultExpr top = deserialize<ResultExpr>(
        L"R{a1,a2;i1,i2} = Â{i1,i2;a1,a2} t{a1;i1} ε{a2;} + g{a1,a2;i1,i2}");
    REQUIRE(no_broadcast(binarize(top)));
    const ResultExpr nested = deserialize<ResultExpr>(
        L"R{a1,a2;i1,i2} = c (Â{i1,i2;a1,a2} t{a1;i1} ε{a2;} + "
        L"Â{i1,i2;a1,a2} t{a2;i1} ε{a1;}) + g{a1,a2;i1,i2}");
    REQUIRE(no_broadcast(binarize(nested)));
  }

  SECTION("aux index cannot be broadcast") {
    const ResultExpr res =
        deserialize<ResultExpr>(L"R{i_1;;a_2} = f{i_1;;a_2} + g{i_1;}");
    REQUIRE_FALSE(is_valid(res));
    REQUIRE_THROWS_AS(binarize(res), Exception);

    // a summand that carries the aux index may lack a bra/ket head index
    const ResultExpr ok =
        deserialize<ResultExpr>(L"R{i_1,i_2;;a_2} = f{i_1;;a_2} + g{i_2;;a_2}");
    REQUIRE(is_valid(ok));
    auto const summands_tree = binarize(ok);
    auto const summands = summands_of(summands_tree);
    REQUIRE(summands.size() == 2);
    for (Node const* b : summands) REQUIRE(broadcasts_over(*b, ok));
  }

  SECTION("hash: the operand and its placement in the result") {
    auto const tree = binarize(d4);
    auto const summands = summands_of(tree);
    // ε{;a_1} and ε{;a_2} are one value, broadcast to different modes
    REQUIRE(summands[0]->left()->hash_value() ==
            summands[1]->left()->hash_value());
    REQUIRE((*summands[0])->hash_value() != (*summands[1])->hash_value());

    // the same operand broadcast alike: one value
    auto const first_bcast = [&summands_of](ResultExpr const& res) {
      auto const tree = binarize(res);
      return (*summands_of(tree).front())->hash_value();
    };
    auto const d = deserialize<ResultExpr>(L"D{i_1;a_1} = ε{;a_1} - ε{i_1;}");
    auto const f =
        deserialize<ResultExpr>(L"F{i_1;a_1} = ε{;a_1} + t{i_1;a_1}");
    REQUIRE(first_bcast(d) == first_bcast(f));
    // ... over a different set of modes: different values
    auto const g =
        deserialize<ResultExpr>(L"G{i_1,i_2;a_1} = ε{;a_1} + t{i_1,i_2;a_1}");
    REQUIRE(first_bcast(d) != first_bcast(g));
  }
}

TEST_CASE("binarize-system", "[EvalExpr][inline]") {
  // a real-basis registry: the tensors here pin BraKetSymmetry::Symm, which
  // over the (default) complex basis no trait derives
  [[maybe_unused]] auto const real_basis_scope = scoped_real_field_context();
  using namespace sequant;
  using namespace sequant::tests::tensor_power;
  using Catch::Matchers::ContainsSubstring;
  using Node = FullBinaryNode<EvalExpr>;
  using System = container::svector<ResultExpr>;
  using Flags = container::svector<bool>;
  auto _ = set_scoped_default_context(lax_braket_context());

  // the nodes of the subtree at root satisfying pred, in pre-order
  // (FullBinaryNode::visit walks a whole tree, not a subtree)
  auto find_all = [](Node const& root, auto pred) {
    container::svector<Node const*> result;
    auto descend = [&](auto& self, Node const& n) -> void {
      if (pred(n)) result.push_back(&n);
      if (n.leaf()) return;
      self(self, n.left());
      self(self, n.right());
    };
    descend(descend, root);
    return result;
  };
  auto find = [&find_all](Node const& root, auto pred) -> Node const* {
    auto const all = find_all(root, pred);
    return all.empty() ? nullptr : all.front();
  };
  auto labelled = [](std::wstring_view label, bool leaf) {
    return [label, leaf](Node const& n) {
      return n.leaf() == leaf && n->is_tensor() &&
             n->as_tensor().label() == label;
    };
  };
  auto variable = [](std::wstring_view label, bool leaf) {
    return [label, leaf](Node const& n) {
      return n.leaf() == leaf && n->expr()->is<Variable>() &&
             n->expr()->as<Variable>().label() == label;
    };
  };
  auto leaf_labels = [](Node const& root) {
    std::multiset<std::string> result;
    root.visit_leaf([&](Node const& n) { result.insert(n->label()); });
    return result;
  };
  // x equals tensor y, or y with bra and ket swapped (a leaf of a bra-ket
  // symmetric tensor may hold either)
  auto same_tensor = [](ExprPtr const& x, ExprPtr const& y) {
    auto const& t = y->as<Tensor>();
    return *x == *y ||
           *x == Tensor(t.label(), bra(t.ket()), ket(t.bra()), aux(t.aux()),
                        TensorSymmetries{.perm = t.symmetry(),
                                         .braket = t.braket_symmetry(),
                                         .column = t.column_symmetry()});
  };
  // x is m ⊙ pow(d,-1)
  auto is_hadamard_power = [&same_tensor](ExprPtr const& x, ExprPtr const& m,
                                          ExprPtr const& d) {
    if (!x->is<Product>() || x->as<Product>().factors().size() != 2)
      return false;
    auto const& f = x->as<Product>().factors();
    return same_tensor(f[0], m) && f[1]->is<TensorPower>() &&
           f[1]->as<TensorPower>().exponent() == rational{-1} &&
           same_tensor(f[1]->as<TensorPower>().base(), d);
  };
  auto antisymm_ell = [](auto b, auto k) {
    return ex<Tensor>(relabelled(ell_definition().result_as_tensor(),
                                 std::move(b), std::move(k)));
  };

  SECTION("a definition becomes one factor of its consumer") {
    System const sys{ell_definition(), consumer_E()};
    auto const res = binarize(sys);
    REQUIRE(res.trees.size() == 2);
    REQUIRE(res.consumed == Flags{true, false});
    REQUIRE(res.roots().size() == 1);
    Node const& e = res.trees[1];
    REQUIRE(&res.roots()[0].get() == &e);
    REQUIRE(e->op_type() == EvalOp::Product);

    Node const& ell = e.right();
    REQUIRE_FALSE(ell.leaf());
    REQUIRE(ell->as_tensor() == relabelled(ell_definition().result_as_tensor(),
                                           bra{L"i_1", L"i_2"},
                                           ket{L"a_1", L"a_2"}));
    REQUIRE(find(ell, labelled(L"M", true)));
    REQUIRE(find(ell, labelled(L"D", true)));
    REQUIRE(
        find(ell, [](Node const& n) { return n->op_type() == EvalOp::Power; }));

    // the leaves and the Hadamard subtree of the Hadamard term; the root
    // contracts L with the head ℓ instead of with M and pow(D,-1)
    auto const ref = binarize(hadamard_power_term());
    REQUIRE(ell->hash_value() == ref.right()->hash_value());
    REQUIRE(leaf_labels(e) == leaf_labels(ref));
    REQUIRE(ref.right()->as_tensor().label() != L"ℓ");

    // the inlined root alone is an equation boundary
    REQUIRE(ell->is_equation_boundary());
    REQUIRE_FALSE(e->is_equation_boundary());
    REQUIRE(find_all(ell.left(), [](Node const& n) {
              return n->is_equation_boundary();
            }).empty());
    REQUIRE(find_all(ell.right(), [](Node const& n) {
              return n->is_equation_boundary();
            }).empty());
  }

  SECTION("definitions inline recursively, in any order") {
    System const sys{D_broadcast(), ell_definition(), consumer_E()};
    auto const fwd = binarize(sys);
    REQUIRE(fwd.consumed == Flags{true, true, false});
    Node const& e = fwd.trees[2];
    REQUIRE_FALSE(find(e, labelled(L"D", true)));
    Node const* d = find(e, labelled(L"D", false));
    REQUIRE(d);
    REQUIRE((*d)->op_type() == EvalOp::Sum);
    REQUIRE((*d)->as_tensor() == power_base()->as<Tensor>());
    REQUIRE(find_all(*d, [](Node const& n) {
              return !n.leaf() && n->is_broadcast();
            }).size() == 4);

    // to_expr keeps the inlined equations below a node opaque
    auto product_of = [](ExprPtr const& l, ExprPtr const& r) {
      Product p;
      p.append(1, l, Product::Flatten::No);
      p.append(1, r, Product::Flatten::No);
      return ex<Product>(std::move(p));
    };
    REQUIRE(*to_expr(e) ==
            *product_of(contractor(), antisymm_ell(bra{L"i_1", L"i_2"},
                                                   ket{L"a_1", L"a_2"})));
    REQUIRE(is_hadamard_power(
        to_expr(e.right()),
        antisymm(L"M", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"}),
        power_base()));
    Node const* power =
        find(e, [](Node const& n) { return n->op_type() == EvalOp::Power; });
    REQUIRE(power);
    REQUIRE(*to_expr(*power) == *pow(power_base(), rational{-1}));
    // a boundary node itself expands to its rhs
    REQUIRE(to_expr(*d)->is<Sum>());

    System const rsys{consumer_E(), ell_definition(), D_broadcast()};
    auto const rev = binarize(rsys);
    REQUIRE(rev.consumed == Flags{false, true, true});
    for (std::size_t k = 0; k != 3; ++k) {
      CAPTURE(k);
      Node const& f = fwd.trees[k];
      Node const& r = rev.trees[2 - k];
      REQUIRE(f->hash_value() == r->hash_value());
      REQUIRE(f.size() == r.size());
      REQUIRE(leaf_labels(f) == leaf_labels(r));
    }
  }

  SECTION("a leaf of another shape stays a leaf") {
    auto const rank = ResultExpr(
        Tensor(L"R", bra{L"i_1"}, ket{L"a_1"}),
        ex<Constant>(2) * ex<Tensor>(L"ℓ", bra{L"i_1"}, ket{L"a_1"}));
    // spaces that match neither as written nor with bra and ket swapped
    auto const spaces =
        ResultExpr(Tensor(L"R", bra{L"i_1", L"a_2"}, ket{L"a_1", L"i_2"}),
                   ex<Constant>(2) *
                       antisymm_ell(bra{L"i_1", L"a_2"}, ket{L"a_1", L"i_2"}));
    for (auto const& consumer : {rank, spaces}) {
      System const sys{ell_definition(), consumer};
      auto const res = binarize(sys);
      REQUIRE(res.consumed == Flags{false, false});
      REQUIRE(find(res.trees[1], labelled(L"ℓ", true)));
      REQUIRE_FALSE(find(res.trees[1], labelled(L"ℓ", false)));
    }
  }

  SECTION("a bra-ket-swapped use of a head") {
    // E{i_2;i_3} = L{a_1,a_2;i_3,i_1} ℓ{a_1,a_2;i_2,i_1}, ℓ as canonicalize()
    // spells it: bra and ket swapped, which names the bra-ket symmetric ℓ
    auto const L = antisymm(L"L", bra{L"a_1", L"a_2"}, ket{L"i_3", L"i_1"});
    auto const swapped = ResultExpr(
        head(L"E"), L * antisymm_ell(bra{L"a_1", L"a_2"}, ket{L"i_2", L"i_1"}));
    System const sys{ell_definition(), swapped};
    auto const res = binarize(sys);
    REQUIRE(res.consumed == Flags{true, false});
    Node const* ell = find(res.trees[1], labelled(L"ℓ", false));
    REQUIRE(ell);
    // the head's bra takes the leaf's ket and vice versa
    REQUIRE((*ell)->as_tensor() ==
            relabelled(ell_definition().result_as_tensor(), bra{L"i_2", L"i_1"},
                       ket{L"a_1", L"a_2"}));
    Node const* m = find(*ell, labelled(L"M", true));
    REQUIRE(m);
    REQUIRE(same_tensor((*m)->expr(), antisymm(L"M", bra{L"i_2", L"i_1"},
                                               ket{L"a_1", L"a_2"})));
    // the same tree as the use spelled like the head
    auto const plain = ResultExpr(
        head(L"E"), L * antisymm_ell(bra{L"i_2", L"i_1"}, ket{L"a_1", L"a_2"}));
    System const psys{ell_definition(), plain};
    REQUIRE(binarize(psys).trees[1]->hash_value() ==
            res.trees[1]->hash_value());

    // the canonicalized consumer_E() inlines too
    auto const canon = ResultExpr(
        head(L"E"), canonicalize(consumer_E().expression()->clone()));
    System const csys{ell_definition(), canon};
    auto const cres = binarize(csys);
    REQUIRE(cres.consumed == Flags{true, false});
    REQUIRE(find(cres.trees[1], labelled(L"ℓ", false)));

    // K{i_1;a_1} = t{i_1;a_1}, read as K{a_1;i_1}
    auto k_system = [](BraKetSymmetry bk) {
      TensorSymmetries const syms{.perm = Symmetry::Nonsymm, .braket = bk};
      return System{
          ResultExpr(Tensor(L"K", bra{L"i_1"}, ket{L"a_1"}, syms),
                     ex<Tensor>(L"t", bra{L"i_1"}, ket{L"a_1"})),
          ResultExpr(Tensor(L"R", bra{L"i_1"}, ket{L"a_1"}),
                     ex<Constant>(2) *
                         ex<Tensor>(L"K", bra{L"a_1"}, ket{L"i_1"}, syms))};
    };
    // a conjugate-symmetric head read swapped is its conjugate
    REQUIRE_THROWS_WITH(
        binarize(k_system(BraKetSymmetry::Conjugate)),
        ContainsSubstring("inline: bra-ket-swapped use of the "
                          "conjugate-symmetric head K is not supported"));
    // a head without bra-ket symmetry read swapped is another object
    auto const nonsymm = binarize(k_system(BraKetSymmetry::Nonsymm));
    REQUIRE(nonsymm.consumed == Flags{false, false});

    // a leaf names a head only if its slots have the head's variances; one
    // that differs in a variance, or has none, is another block of the tensor
    auto v_system = [](SlotVariances head, SlotVariances leaf) {
      return System{
          ResultExpr(Tensor(L"K", bra{L"i_1"}, ket{L"a_1"},
                            TensorSymmetries{.variance = head}),
                     ex<Tensor>(L"t", bra{L"i_1"}, ket{L"a_1"})),
          ResultExpr(Tensor(L"R", bra{L"i_1"}, ket{L"a_1"}),
                     ex<Constant>(2) *
                         ex<Tensor>(L"K", bra{L"i_1"}, ket{L"a_1"},
                                    TensorSymmetries{.variance = leaf}))};
    };
    const SlotVariances xc{.bra = SlotVariance::Contravariant,
                           .ket = SlotVariance::Covariant};
    REQUIRE(binarize(v_system(xc, xc)).consumed == Flags{true, false});
    for (const auto& leaf :
         {SlotVariances{}, SlotVariances{.bra = SlotVariance::Covariant,
                           .ket = SlotVariance::Covariant}})
      REQUIRE(binarize(v_system(xc, leaf)).consumed == Flags{false, false});

    // a bra-ket symmetric head read swapped: the variances swap with the slots
    auto swapped_v_system = [](SlotVariances head, SlotVariances leaf) {
      auto syms = [](SlotVariances v) {
        return TensorSymmetries{.perm = Symmetry::Nonsymm,
                                .braket = BraKetSymmetry::Symm,
                                .variance = v};
      };
      return System{
          ResultExpr(Tensor(L"K", bra{L"i_1"}, ket{L"a_1"}, syms(head)),
                     ex<Tensor>(L"t", bra{L"i_1"}, ket{L"a_1"})),
          ResultExpr(Tensor(L"R", bra{L"i_1"}, ket{L"a_1"}),
                     ex<Constant>(2) * ex<Tensor>(L"K", bra{L"a_1"},
                                                  ket{L"i_1"}, syms(leaf)))};
    };
    const SlotVariances cx{.bra = SlotVariance::Covariant,
                           .ket = SlotVariance::Contravariant};
    REQUIRE(binarize(swapped_v_system(xc, cx)).consumed == Flags{true, false});
    REQUIRE(binarize(swapped_v_system(xc, xc)).consumed == Flags{false, false});
    // with bra and ket in one space the variances alone tell the swapped
    // spelling
    auto same_space_system = [](SlotVariances leaf) {
      auto syms = [](SlotVariances v) {
        return TensorSymmetries{.perm = Symmetry::Nonsymm,
                                .braket = BraKetSymmetry::Symm,
                                .variance = v};
      };
      const SlotVariances head{.bra = SlotVariance::Contravariant,
                               .ket = SlotVariance::Covariant};
      return System{
          ResultExpr(Tensor(L"K", bra{L"i_1"}, ket{L"i_2"}, syms(head)),
                     ex<Tensor>(L"t", bra{L"i_1"}, ket{L"i_2"})),
          ResultExpr(Tensor(L"R", bra{L"i_1"}, ket{L"i_2"}),
                     ex<Constant>(2) * ex<Tensor>(L"K", bra{L"i_1"},
                                                  ket{L"i_2"}, syms(leaf)))};
    };
    REQUIRE(binarize(same_space_system(xc)).consumed == Flags{true, false});
    REQUIRE(binarize(same_space_system(cx)).consumed == Flags{true, false});
    REQUIRE(binarize(same_space_system(SlotVariances{})).consumed ==
            Flags{false, false});
    REQUIRE(find(nonsymm.trees[1], labelled(L"K", true)));

    // heads that differ in the variance of a slot are definitions of
    // different blocks, and a leaf names the one with its variances
    {
      const SlotVariances cc{.bra = SlotVariance::Covariant,
                             .ket = SlotVariance::Covariant};
      auto head = [](SlotVariances v) {
        return Tensor(L"K", bra{L"i_1"}, ket{L"a_1"},
                      TensorSymmetries{.variance = v});
      };
      const System blocks{
          ResultExpr(head(xc), ex<Tensor>(L"t", bra{L"i_1"}, ket{L"a_1"})),
          ResultExpr(head(cc), ex<Tensor>(L"u", bra{L"i_1"}, ket{L"a_1"})),
          ResultExpr(Tensor(L"R", bra{L"i_1"}, ket{L"a_1"}),
                     ex<Constant>(2) * ex<Tensor>(head(cc)))};
      auto const inlined = binarize(blocks);
      REQUIRE(inlined.consumed == Flags{false, true, false});
      REQUIRE(find(inlined.trees[2], labelled(L"u", true)));
      REQUIRE_THROWS_WITH(binarize(System{blocks[0], blocks[0]}),
                          ContainsSubstring("duplicate definition"));
    }

    // a head matching as written wins over one matching swapped: with the
    // conjugate X{a_1;i_1} = s{a_1;i_1} defined next to X{i_1;a_1} =
    // t{i_1;a_1}, X{a_1;i_1} reads the former, in either order
    auto x_pair = [](BraKetSymmetry bk) {
      TensorSymmetries const syms{.perm = Symmetry::Nonsymm, .braket = bk};
      return std::array{ResultExpr(Tensor(L"X", bra{L"i_1"}, ket{L"a_1"}, syms),
                                   ex<Tensor>(L"t", bra{L"i_1"}, ket{L"a_1"})),
                        ResultExpr(Tensor(L"X", bra{L"a_1"}, ket{L"i_1"}, syms),
                                   ex<Tensor>(L"s", bra{L"a_1"}, ket{L"i_1"}))};
    };
    TensorSymmetries const conj{.perm = Symmetry::Nonsymm,
                                .braket = BraKetSymmetry::Conjugate};
    auto const r = ResultExpr(
        Tensor(L"R", bra{L"a_1"}, ket{L"i_1"}),
        ex<Constant>(2) * ex<Tensor>(L"X", bra{L"a_1"}, ket{L"i_1"}, conj));
    auto const [x, x_conj] = x_pair(BraKetSymmetry::Conjugate);
    for (auto const& [sys, flags] :
         {std::pair{System{x, x_conj, r}, Flags{false, true, false}},
          std::pair{System{x_conj, x, r}, Flags{true, false, false}}}) {
      std::optional<InlinedSystem<EvalExpr>> cres;
      REQUIRE_NOTHROW(cres.emplace(binarize(sys)));
      REQUIRE(cres->consumed == flags);
      Node const* xn = find(cres->trees[2], labelled(L"X", false));
      REQUIRE(xn);
      REQUIRE((*xn)->as_tensor() == x_conj.result_as_tensor());
      REQUIRE(find(*xn, labelled(L"s", true)));
      REQUIRE_FALSE(find(*xn, labelled(L"t", true)));
    }
    // a bra-ket symmetric head and its swapped spelling are one tensor
    auto const symm_pair = x_pair(BraKetSymmetry::Symm);
    REQUIRE_THROWS_WITH(binarize(System{symm_pair[0], symm_pair[1]}),
                        ContainsSubstring("inline: duplicate definition of X"));
  }

  SECTION("a matching leaf with other symmetries throws") {
    auto const e =
        ResultExpr(head(L"E"),
                   contractor() * ex<Tensor>(L"ℓ", bra{L"i_1", L"i_2"},
                                             ket{L"a_1", L"a_2"}, symmetric()));
    System const sys{ell_definition(), e};
    REQUIRE_THROWS_WITH(binarize(sys),
                        ContainsSubstring("declares different symmetries"));
  }

  SECTION("definition dummies stay distinct from the consumer's indices") {
    auto nonsymm = [](std::wstring_view label, auto b, auto k) {
      return ex<Tensor>(label, std::move(b), std::move(k),
                        TensorSymmetries{.perm = Symmetry::Nonsymm});
    };
    // λ{i_1,i_2;a_1,a_2} = M{i_1,i_2;a_3,a_2} X{a_3;a_1}
    auto const lambda = ResultExpr(
        nonsymm(L"λ", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"})->as<Tensor>(),
        nonsymm(L"M", bra{L"i_1", L"i_2"}, ket{L"a_3", L"a_2"}) *
            nonsymm(L"X", bra{L"a_3"}, ket{L"a_1"}));
    // E{i_2;i_3} = L{a_3,a_4;i_1,i_3} λ{i_1,i_2;a_3,a_4}
    auto const e = ResultExpr(
        head(L"E"),
        antisymm(L"L", bra{L"a_3", L"a_4"}, ket{L"i_1", L"i_3"}) *
            ex<Tensor>(relabelled(lambda.result_as_tensor(),
                                  bra{L"i_1", L"i_2"}, ket{L"a_3", L"a_4"})));
    System const sys{lambda, e};
    auto const res = binarize(sys);
    REQUIRE(res.consumed == Flags{true, false});
    Node const& root = res.trees[1];
    Node const* l = find(root, labelled(L"λ", false));
    REQUIRE(l);
    Node const* m = find(*l, labelled(L"M", true));
    Node const* x = find(*l, labelled(L"X", true));
    REQUIRE(m);
    REQUIRE(x);
    Tensor const& mt = (*m)->as_tensor();
    Tensor const& xt = (*x)->as_tensor();
    REQUIRE(mt.bra()[0] == Index{L"i_1"});
    REQUIRE(mt.bra()[1] == Index{L"i_2"});
    REQUIRE(mt.ket()[1] == Index{L"a_4"});
    REQUIRE(xt.ket()[0] == Index{L"a_3"});
    // the dummy is contracted between M and X and is no other index of the
    // system
    Index const& dummy = xt.bra()[0];
    REQUIRE(mt.ket()[0] == dummy);
    for (auto label : {L"i_1", L"i_2", L"i_3", L"a_1", L"a_2", L"a_3", L"a_4"})
      REQUIRE(dummy != Index{label});
  }

  SECTION("a proto-indexed dummy keeps its space and follows the head") {
    Index const a2i1(L"a_2", {L"i_1"});
    // X{i_1;a_1} = S{a_1;a_2<i_1>} t{i_1;a_2<i_1>}
    auto const x = ResultExpr(Tensor(L"X", bra{L"i_1"}, ket{L"a_1"}),
                              ex<Tensor>(L"S", bra{L"a_1"}, ket{a2i1}) *
                                  ex<Tensor>(L"t", bra{L"i_1"}, ket{a2i1}));
    // F{i_3;a_1} = 2 X{i_3;a_1}
    auto const f = ResultExpr(
        Tensor(L"F", bra{L"i_3"}, ket{L"a_1"}),
        ex<Constant>(2) * ex<Tensor>(L"X", bra{L"i_3"}, ket{L"a_1"}));
    System const sys{x, f};
    auto const res = binarize(sys);
    REQUIRE(res.consumed == Flags{true, false});
    Node const* xn = find(res.trees[1], labelled(L"X", false));
    REQUIRE(xn);
    Node const* sn = find(*xn, labelled(L"S", true));
    Node const* tn = find(*xn, labelled(L"t", true));
    REQUIRE(sn);
    REQUIRE(tn);
    Index const& dummy = (*sn)->as_tensor().ket()[0];
    REQUIRE((*tn)->as_tensor().ket()[0] == dummy);
    REQUIRE((*tn)->as_tensor().bra()[0] == Index{L"i_3"});
    REQUIRE(dummy.label() != a2i1.label());
    REQUIRE(dummy.space() == a2i1.space());
    REQUIRE(dummy.proto_indices().size() == 1);
    REQUIRE(dummy.proto_indices()[0] == Index{L"i_3"});
  }

  SECTION("a proto-indexed slot matches only a proto-indexed slot") {
    Index const a1i1(L"a_1", {L"i_1"});
    Index const a3i2(L"a_3", {L"i_2"});
    // X{i_1;a_1} = t{i_1;a_1}: a CSV use X{i_2;a_3<i_2>} is another tensor
    auto const plain_x = ResultExpr(Tensor(L"X", bra{L"i_1"}, ket{L"a_1"}),
                                    ex<Tensor>(L"t", bra{L"i_1"}, ket{L"a_1"}));
    // X{i_1;a_1<i_1>} = t{i_1;a_1<i_1>}
    auto const csv_x = ResultExpr(Tensor(L"X", bra{L"i_1"}, ket{a1i1}),
                                  ex<Tensor>(L"t", bra{L"i_1"}, ket{a1i1}));
    // R{i_2;a_3<i_2>} = 2 X{i_2;a_3<i_2>}
    auto const r =
        ResultExpr(Tensor(L"R", bra{L"i_2"}, ket{a3i2}),
                   ex<Constant>(2) * ex<Tensor>(L"X", bra{L"i_2"}, ket{a3i2}));
    System const mismatch{plain_x, r};
    auto const res = binarize(mismatch);
    REQUIRE(res.consumed == Flags{false, false});
    REQUIRE(find(res.trees[1], labelled(L"X", true)));

    System const match{csv_x, r};
    auto const mres = binarize(match);
    REQUIRE(mres.consumed == Flags{true, false});
    Node const* t = find(mres.trees[1], labelled(L"t", true));
    REQUIRE(t);
    REQUIRE((*t)->as_tensor().ket()[0] == a3i2);
  }

  SECTION("two uses of one definition share a hash") {
    // G{i_2;i_3} = L{a_1,a_2;i_1,i_3} ℓ{i_1,i_2;a_1,a_2}
    //            + K{a_1,a_2;i_1,i_2} ℓ{i_1,i_3;a_1,a_2}
    auto const g = ResultExpr(
        head(L"G"),
        contractor() * antisymm_ell(bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"}) +
            antisymm(L"K", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"}) *
                antisymm_ell(bra{L"i_1", L"i_3"}, ket{L"a_1", L"a_2"}));
    System const sys{ell_definition(), g};
    auto const res = binarize(sys);
    REQUIRE(res.consumed == Flags{true, false});
    auto const uses = find_all(res.trees[1], labelled(L"ℓ", false));
    REQUIRE(uses.size() == 2);
    REQUIRE((*uses[0])->hash_value() == (*uses[1])->hash_value());
    REQUIRE((*uses[0])->as_tensor().bra()[1] !=
            (*uses[1])->as_tensor().bra()[1]);
    // each use expands to the definition's rhs over its own indices
    for (auto const* use : uses) {
      Tensor const& head = (*use)->as_tensor();
      REQUIRE(is_hadamard_power(
          to_expr(*use), antisymm(L"M", bra(head.bra()), ket(head.ket())),
          ex<Tensor>(L"D", bra(head.bra()), ket(head.ket()), symmetric())));
    }
  }

  SECTION("a Sum chain keeps an inlined Sum opaque") {
    auto t = [](std::wstring_view label) {
      return ex<Tensor>(label, bra{L"i_1"}, ket{L"a_1"});
    };
    // X{i_1;a_1} = f{i_1;a_1} + g{i_1;a_1}
    auto const x =
        ResultExpr(Tensor(L"X", bra{L"i_1"}, ket{L"a_1"}), t(L"f") + t(L"g"));
    // R{i_1;a_1} = X{i_1;a_1} + h{i_1;a_1} + k{i_1;a_1}, X at either end of
    // the chain
    for (bool x_first : {true, false}) {
      auto const rhs = x_first
                           ? ex<Sum>(ExprPtrList{t(L"X"), t(L"h"), t(L"k")})
                           : ex<Sum>(ExprPtrList{t(L"h"), t(L"k"), t(L"X")});
      auto const r = ResultExpr(Tensor(L"R", bra{L"i_1"}, ket{L"a_1"}), rhs);
      // the definition listed before and after its consumer
      for (bool def_first : {true, false}) {
        CAPTURE(x_first, def_first);
        System const sys = def_first ? System{x, r} : System{r, x};
        auto const res = binarize(sys);
        REQUIRE(res.roots().size() == 1);
        auto const expr = to_expr(res.roots()[0].get());
        REQUIRE(expr->is<Sum>());
        auto const& summands = expr->as<Sum>().summands();
        REQUIRE(summands.size() == 3);
        for (auto label : {L"X", L"h", L"k"})
          REQUIRE(std::ranges::count_if(summands, [&](ExprPtr const& s) {
                    return *s == *t(label);
                  }) == 1);
      }
    }
  }

  SECTION("a cyclic definition throws") {
    auto const x = ResultExpr(Tensor(L"X", bra{L"i_1"}, ket{L"a_1"}),
                              ex<Tensor>(L"Y", bra{L"i_1"}, ket{L"a_1"}));
    auto const y = ResultExpr(
        Tensor(L"Y", bra{L"i_1"}, ket{L"a_1"}),
        ex<Constant>(2) * ex<Tensor>(L"X", bra{L"i_1"}, ket{L"a_1"}));
    System const cycle{x, y};
    REQUIRE_THROWS_WITH(binarize(cycle),
                        ContainsSubstring("inline: cyclic definition of"));

    auto const self = ResultExpr(
        Tensor(L"X", bra{L"i_1"}, ket{L"a_1"}),
        ex<Tensor>(L"X", bra{L"i_1"}, ket{L"a_1"}) * ex<Variable>(L"c"));
    System const selfref{self};
    REQUIRE_THROWS_WITH(binarize(selfref),
                        ContainsSubstring("inline: cyclic definition of"));
  }

  SECTION("scalar heads inline into Variable leaves") {
    // E = L{a_1,a_2;i_1,i_2} ℓ{i_1,i_2;a_1,a_2}
    auto const e =
        ResultExpr(Variable(L"E"),
                   antisymm(L"L", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"}) *
                       antisymm_ell(bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"}));
    // F{i_1;a_1} = E t{i_1;a_1}
    auto const f = ResultExpr(
        Tensor(L"F", bra{L"i_1"}, ket{L"a_1"}),
        ex<Variable>(L"E") * ex<Tensor>(L"t", bra{L"i_1"}, ket{L"a_1"}));
    System const sys{e, f};
    auto const res = binarize(sys);
    REQUIRE(res.consumed == Flags{true, false});
    REQUIRE_FALSE(find(res.trees[1], variable(L"E", true)));
    Node const* inlined = find(res.trees[1], variable(L"E", false));
    REQUIRE(inlined);
    REQUIRE((*inlined)->op_type() == EvalOp::Product);
    REQUIRE(find(*inlined, labelled(L"L", true)));

    auto const self =
        ResultExpr(Variable(L"E"), ex<Constant>(2) * ex<Variable>(L"E"));
    System const selfref{self};
    REQUIRE_THROWS_WITH(binarize(selfref),
                        ContainsSubstring("inline: cyclic definition of"));

    // a conjugated use of a scalar head is not inlined silently
    auto e_conj = ex<Variable>(L"E");
    e_conj->as<Variable>().conjugate();
    auto const fc =
        ResultExpr(Tensor(L"F", bra{L"i_1"}, ket{L"a_1"}),
                   e_conj * ex<Tensor>(L"t", bra{L"i_1"}, ket{L"a_1"}));
    System const conj{e, fc};
    REQUIRE_THROWS_WITH(
        binarize(conj),
        ContainsSubstring("inline: conjugated use of head E is not supported"));

    // a scalar head inside a scalar power is neither a leaf nor inlined
    auto const gp = ResultExpr(Tensor(L"G", bra{L"i_1"}, ket{L"a_1"}),
                               ex<Power>(ex<Variable>(L"E"), 2) *
                                   ex<Tensor>(L"t", bra{L"i_1"}, ket{L"a_1"}));
    System const powered{e, gp};
    REQUIRE_THROWS_WITH(binarize(powered),
                        ContainsSubstring("inline: head E cannot be used "
                                          "inside a scalar power"));

    // c has no definition
    auto const g = ResultExpr(
        Tensor(L"G", bra{L"i_1"}, ket{L"a_1"}),
        ex<Variable>(L"c") * ex<Tensor>(L"t", bra{L"i_1"}, ket{L"a_1"}));
    System const undefined{e, g};
    auto const ures = binarize(undefined);
    REQUIRE(ures.consumed == Flags{false, false});
    REQUIRE(find(ures.trees[1], variable(L"c", true)));
  }

  SECTION("a scalar head feeds a tensor-tensor contraction") {
    // E = L{a_1,a_2;i_1,i_2} ℓ{i_1,i_2;a_1,a_2}
    auto const e =
        ResultExpr(Variable(L"E"),
                   antisymm(L"L", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"}) *
                       antisymm_ell(bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"}));
    // H{i_1;a_1} = E t{i_1;a_2} u{a_2;a_1}
    auto const h = ResultExpr(Tensor(L"H", bra{L"i_1"}, ket{L"a_1"}),
                              ex<Variable>(L"E") *
                                  ex<Tensor>(L"t", bra{L"i_1"}, ket{L"a_2"}) *
                                  ex<Tensor>(L"u", bra{L"a_2"}, ket{L"a_1"}));
    System const sys{e, h};
    auto const res = binarize(sys);
    REQUIRE(res.consumed == Flags{true, false});
    Node const& root = res.trees[1];
    REQUIRE(root->op_type() == EvalOp::Product);
    REQUIRE(contracted_indices(root) == Index::index_vector{Index{L"a_2"}});
    // the inlined E is a boundary in the operand that carries a_2
    Node const* inlined = find(root, variable(L"E", false));
    REQUIRE(inlined);
    REQUIRE((*inlined)->is_equation_boundary());
    REQUIRE((*inlined)->op_type() == EvalOp::Product);
    Node const& operand =
        find(root.left(), variable(L"E", false)) ? root.left() : root.right();
    REQUIRE(find(operand, labelled(L"t", true)));
  }

  SECTION("a scalar Power in a definition is inlined") {
    auto const c2 = ex<Power>(ex<Variable>(L"c"), 2);
    // X{i_1;a_1} = c^2 t{i_1;a_1}
    auto const x = ResultExpr(Tensor(L"X", bra{L"i_1"}, ket{L"a_1"}),
                              c2 * ex<Tensor>(L"t", bra{L"i_1"}, ket{L"a_1"}));
    // F{i_2;a_2} = 2 X{i_2;a_2}
    auto const f = ResultExpr(
        Tensor(L"F", bra{L"i_2"}, ket{L"a_2"}),
        ex<Constant>(2) * ex<Tensor>(L"X", bra{L"i_2"}, ket{L"a_2"}));
    // E = c^-1, G{i_1;a_1} = E t{i_1;a_1}
    auto const e =
        ResultExpr(Variable(L"E"), ex<Power>(ex<Variable>(L"c"), -1));
    auto const g = ResultExpr(
        Tensor(L"G", bra{L"i_1"}, ket{L"a_1"}),
        ex<Variable>(L"E") * ex<Tensor>(L"t", bra{L"i_1"}, ket{L"a_1"}));
    System const sys{x, f, e, g};
    auto const res = binarize(sys);
    REQUIRE(res.consumed == Flags{true, false, true, false});
    Node const* xn = find(res.trees[1], labelled(L"X", false));
    REQUIRE(xn);
    Node const* t = find(*xn, labelled(L"t", true));
    REQUIRE(t);
    REQUIRE((*t)->as_tensor().bra()[0] == Index{L"i_2"});
    REQUIRE((*t)->as_tensor().ket()[0] == Index{L"a_2"});
    REQUIRE(find(*xn, [](Node const& n) { return n->is_power(); }));
    Node const* en = find(res.trees[3], variable(L"E", false));
    REQUIRE(en);
    REQUIRE(find(*en, [](Node const& n) { return n->is_power(); }));
  }

  SECTION("batch-axis stamping is applied to the returned trees") {
    System const sys{ell_definition(), consumer_E()};
    // one annotation list cannot describe several equations
    auto const opts = BinarizationOptions{
        .node_batch_axes = {NodeBatchAnnotation{
            .axes = {{batched_occ(), BatchModeType::Contracted}}}}};
    REQUIRE_THROWS_WITH(
        binarize(sys, opts),
        ContainsSubstring("node_batch_axes cannot describe several equations"));

    auto res = binarize(sys);
    Node& e = res.trees[1];
    stamp_occ_loop(e);
    REQUIRE(e->node_slice_mask().size() == 1);
    REQUIRE(e->batch_loops_opened_here().size() == 1);
    REQUIRE(find_all(e.right(), [](Node const& n) {
              return !n->node_slice_mask().empty();
            }).empty());
  }
}

TEST_CASE("binarize-system-strict-braket", "[EvalExpr][inline]") {
  // a real-basis registry: the tensors here pin BraKetSymmetry::Symm, which
  // over the (default) complex basis no trait derives
  [[maybe_unused]] auto const real_basis_scope = scoped_real_field_context();
  using namespace sequant;
  using namespace sequant::tests::tensor_power;
  using Node = FullBinaryNode<EvalExpr>;
  // E's factors are L and the head ℓ, not the Hadamard chain L, M, pow(D,-1)
  // the strict bra-ket rule rejects
  container::svector<ResultExpr> const sys{ell_definition(), consumer_E()};
  std::optional<InlinedSystem<EvalExpr>> strict;
  REQUIRE_NOTHROW(strict.emplace(binarize(sys)));
  REQUIRE_THROWS_AS(binarize(hadamard_power_term()), Exception);

  auto lax = [&] {
    auto _ = set_scoped_default_context(lax_braket_context());
    return binarize(sys);
  }();
  Node const& e = strict->trees[1];
  Node const& e_lax = lax.trees[1];
  REQUIRE(e->hash_value() == e_lax->hash_value());
  REQUIRE(e.size() == e_lax.size());
  REQUIRE(e.right()->is_equation_boundary());
  REQUIRE(e.right()->hash_value() == e_lax.right()->hash_value());
}

TEST_CASE("an intermediate has the slot variances of its factors",
          "[EvalExpr]") {
  using namespace sequant;
  constexpr auto U = SlotVariance::Unspecified;
  constexpr auto C = SlotVariance::Covariant;
  constexpr auto X = SlotVariance::Contravariant;
  auto root = [](std::wstring_view expr, BinarizationOptions opts = {}) {
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    return binarize(deserialize(expr), {}, opts)->as_tensor();
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  };
  auto labels = [](const auto& indices) {
    std::wstring result;
    for (const Index& index : indices) result += index.label();
    return result;
  };

  // each index of the result brings the variance of its slot in a factor,
  // wherever sorting the indices of the intermediate puts it
  auto t = root(L"t{˅a_2,˄a_1;i_1,˄i_2}:N-N-N * g{˅i_1,˅i_2;a_3,˄a_4}:N-N-N");
  REQUIRE(labels(t.bra()) == L"a_1a_2");
  REQUIRE(labels(t.ket()) == L"a_3a_4");
  REQUIRE(t.slot_variances() == SlotVariances{.bra = {X, C}, .ket = {U, X}});

  // also through a scalar factor, a sum and a power
  for (const auto* expr :
       {L"2 t{˅a_2,˄a_1;i_1,˄i_2}:N-N-N",
        L"t{˅a_2,˄a_1;i_1,˄i_2}:N-N-N + u{˅a_2,˄a_1;i_1,˄i_2}:N-N-N",
        L"t{˅a_2,˄a_1;i_1,˄i_2}:N-N-N^(2)"}) {
    CAPTURE(toUtf8(std::wstring(expr)));
    t = root(expr);
    REQUIRE(labels(t.bra()) == L"a_1a_2");
    REQUIRE(t.slot_variances() == SlotVariances{.bra = {X, C}, .ket = {U, X}});
  }

  // with all indices merged into the aux slots
  t = root(L"t{˅a_2;˄i_1}:N-N-N * g{i_1;˄a_1}:N-N-N",
           BinarizationOptions{.merge_indices = true});
  REQUIRE(labels(t.aux()) == L"a_1a_2");
  REQUIRE(t.slot_variances() == SlotVariances{.aux = {X, C}});

  // an index that the factors hold in slots of different variance has none
  // in the intermediate, whatever the order of the factors
  for (const auto* expr : {L"t{i_1;˄a_1}:N-N-N * g{i_2;˅a_1}:N-N-N",
                           L"g{i_2;˅a_1}:N-N-N * t{i_1;˄a_1}:N-N-N"}) {
    CAPTURE(toUtf8(std::wstring(expr)));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    t = binarize(deserialize(expr), IndexSet{Index{L"a_1"}})->as_tensor();
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    REQUIRE(labels(t.aux()) == L"a_1");
    REQUIRE(!t.slot_variances().specified());
  }

  // also if one of those slots is of the type of the intermediate's slot
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  t = binarize(deserialize(L"t{i_1;;˄a_1}:N-N-N * g{i_2;˅a_1}:N-N-N"),
               IndexSet{Index{L"a_1"}})
          ->as_tensor();
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  REQUIRE(labels(t.aux()) == L"a_1");
  REQUIRE(!t.slot_variances().specified());

  // so does a slot of a sum whose summands differ in its variance, whatever
  // their order; a summand without a variance in the slot does not count
  for (const auto* expr :
       {L"t{˅a_1;˄i_1}:N-N-N + u{˄a_1;˄i_1}:N-N-N + w{a_1;˄i_1}:N-N-N",
        L"w{a_1;˄i_1}:N-N-N + u{˄a_1;˄i_1}:N-N-N + t{˅a_1;˄i_1}:N-N-N"}) {
    CAPTURE(toUtf8(std::wstring(expr)));
    REQUIRE(root(expr).slot_variances() == SlotVariances{.ket = {X}});
  }
  for (const auto* expr :
       {L"t{˅a_1;˄i_1}:N-N-N + u{˄a_1;˄i_1}:N-N-N + v{˅a_1;˄i_1}:N-N-N",
        L"t{˅a_1;˄i_1}:N-N-N + v{˅a_1;˄i_1}:N-N-N + u{˄a_1;˄i_1}:N-N-N"}) {
    CAPTURE(toUtf8(std::wstring(expr)));
    REQUIRE(root(expr).slot_variances() == SlotVariances{.ket = {X}});
  }
  for (const auto* expr : {L"t{˅a_1;˄i_1}:N-N-N + w{a_1;i_1}:N-N-N",
                           L"w{a_1;i_1}:N-N-N + t{˅a_1;˄i_1}:N-N-N"}) {
    CAPTURE(toUtf8(std::wstring(expr)));
    REQUIRE(root(expr).slot_variances() ==
            SlotVariances{.bra = {C}, .ket = {X}});
  }

  // tensors without variances make intermediates without
  REQUIRE(!root(L"t{a_2;i_1} * g{i_1;a_1}").slot_variances().specified());
}

TEST_CASE("to_expr of a leaf written out of canonical order", "[EvalExpr]") {
  using namespace sequant;
  // the canonical order of the bra is i_3, a_1: the leaf as written is the
  // negative of its node's expression
  const TensorSymmetries antisymm{.perm = Symmetry::Antisymm};
  auto const written =
      ex<Tensor>(L"t", bra{L"a_1", L"i_3"}, ket{L"i_1", L"i_2"}, antisymm);
  auto const sorted =
      ex<Tensor>(L"t", bra{L"i_3", L"a_1"}, ket{L"i_1", L"i_2"}, antisymm);
  auto const W = ex<Tensor>(L"W", bra{L"i_1", L"i_2"}, ket{L"a_1", L"i_3"},
                            TensorSymmetries{.perm = Symmetry::Nonsymm});
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  auto const tree_of = [](ExprPtr const& expr) { return binarize(expr); };
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  auto const minus = [](ExprPtr const& expr) {
    return ex<Constant>(-1) * expr;
  };

  REQUIRE(tree_of(written)->canon_phase() == -1);
  REQUIRE(*tree_of(written)->expr() == *sorted);
  REQUIRE(*to_expr(tree_of(sorted)) == *sorted);
  REQUIRE(*to_expr(tree_of(written)) == *minus(sorted));

  auto const product = to_expr(tree_of(written * W));
  REQUIRE(product->is<Product>());
  // the sign is in the scalar of the product
  REQUIRE(product->as<Product>().scalar() == -1);
  REQUIRE(product->as<Product>().size() == 2);
  REQUIRE(*product->as<Product>().factor(0) == *sorted);
  REQUIRE(*product->as<Product>().factor(1) == *W);

  // an odd power keeps the sign, an even one does not
  REQUIRE(*to_expr(tree_of(pow(written, rational{-1}))) ==
          *minus(pow(sorted, rational{-1})));
  REQUIRE(*to_expr(tree_of(pow(written, rational{2}))) ==
          *pow(sorted, rational{2}));

  // a scalar factor multiplies the sign, whatever it scales
  REQUIRE(*to_expr(tree_of(ex<Constant>(2) * written)) ==
          *(ex<Constant>(-2) * sorted));
  REQUIRE(*to_expr(tree_of(ex<Constant>(2) * pow(written, rational{-1}))) ==
          *(ex<Constant>(-2) * pow(sorted, rational{-1})));
  REQUIRE(*to_expr(tree_of(ex<Constant>(2) * written * W)) ==
          *(ex<Constant>(-2) * sorted * W));
  auto const Y = ex<Tensor>(L"Y", bra{L"i_1", L"i_2"}, ket{L"a_1", L"i_3"},
                            TensorSymmetries{.perm = Symmetry::Nonsymm});
  auto const scaled_sum = to_expr(tree_of(ex<Constant>(2) * (W + Y)));
  REQUIRE(scaled_sum->is<Product>());
  REQUIRE(scaled_sum->as<Product>().scalar() == 2);
  REQUIRE(scaled_sum->as<Product>().size() == 1);
  REQUIRE(*scaled_sum->as<Product>().factor(0) == *(W + Y));

  // a leaf under a head is wrapped in a Product node made from the head, which
  // has no leaf phase however the head is spelled
  auto const head = written->as<Tensor>();
  auto const root = binarize(ResultExpr(head, written));
  REQUIRE(root->op_type() == EvalOp::Product);
  REQUIRE(root->leaf_phase() == 1);
  REQUIRE(root.left()->leaf_phase() == -1);
}
