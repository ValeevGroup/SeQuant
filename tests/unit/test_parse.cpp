#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "catch2_sequant.hpp"

#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/complex.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/expressions/complex.hpp>
#include <SeQuant/core/expressions/tensor_power.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/rational.hpp>

#include <SeQuant/domain/mbpt/convention.hpp>
#include <SeQuant/domain/mbpt/spin.hpp>

#include <algorithm>
#include <cstddef>
#include <locale>
#include <memory>
#include <sstream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace Catch {
template <>
struct StringMaker<sequant::io::serialization::SerializationError> {
  static std::string convert(
      const sequant::io::serialization::SerializationError& error) {
    return "io::serialization::SerializationError{offset: " +
           std::to_string(error.offset) +
           ", length: " + std::to_string(error.length) + ", what(): '" +
           error.what() + "'}";
  }
};
}  // namespace Catch

struct SerializationErrorMatcher
    : Catch::Matchers::MatcherBase<
          sequant::io::serialization::SerializationError> {
  std::size_t offset;
  std::size_t length;
  std::string messageFragment;

  SerializationErrorMatcher(std::size_t offset, std::size_t length,
                            std::string messageFragment = "")
      : offset(offset),
        length(length),
        messageFragment(std::move(messageFragment)) {}

  bool match(const sequant::io::serialization::SerializationError& exception)
      const override {
    if (exception.offset != offset) {
      return false;
    }
    if (exception.length != length) {
      return false;
    }
    if (!messageFragment.empty()) {
      std::string message(exception.what());
      auto iter = message.find(messageFragment);

      return iter != std::string::npos;
    }
    return true;
  }

  std::string describe() const override {
    return "-- expected {offset: " + std::to_string(offset) +
           ", length: " + std::to_string(length) +
           (messageFragment.empty()
                ? std::string("}")
                : ", what() references '" + messageFragment + "'}");
  }
};

SerializationErrorMatcher serializationErrorMatches(
    std::size_t offset, std::size_t length, std::string messageFragment = "") {
  return SerializationErrorMatcher{offset, length, std::move(messageFragment)};
}

TEST_CASE("serialization", "[serialization]") {
  SECTION("deserialize<ExprPtr>") {
    using namespace sequant;

    auto ctx = get_default_context();
    ctx.set(mbpt::make_sr_spaces());
    auto ctx_resetter = set_scoped_default_context(ctx);

    SECTION("default symmetries follow the Context") {
      // the deserializer sources unspecified tensor symmetries from the active
      // Context (unlike the programmatic Tensor ctor, which uses fixed
      // defaults -- see test_tensor "programmatic ctor defaults are
      // Context-independent"). Flip the Context column-symmetry default and
      // confirm parsed tensors follow it.
      auto ctx_symm = get_default_context();
      ctx_symm.set(ColumnSymmetry::Symm);
      {
        auto resetter = set_scoped_default_context(ctx_symm);
        REQUIRE(deserialize<ExprPtr>(L"t{i1,i2;a1,a2}")
                    ->as<Tensor>()
                    .column_symmetry() == ColumnSymmetry::Symm);
      }
      auto ctx_nonsymm = get_default_context();
      ctx_nonsymm.set(ColumnSymmetry::Nonsymm);
      {
        auto resetter = set_scoped_default_context(ctx_nonsymm);
        REQUIRE(deserialize<ExprPtr>(L"t{i1,i2;a1,a2}")
                    ->as<Tensor>()
                    .column_symmetry() == ColumnSymmetry::Nonsymm);
      }
    }

    SECTION("Scalar tensor") {
      auto expr = deserialize<ExprPtr>(L"t{}");
      REQUIRE(expr->is<Tensor>());
      REQUIRE(expr->as<Tensor>().bra().empty());
      REQUIRE(expr->as<Tensor>().ket().empty());
      REQUIRE(expr->as<Tensor>().aux().empty());

      REQUIRE(expr == deserialize<ExprPtr>(L"t{;}"));
      REQUIRE(expr == deserialize<ExprPtr>(L"t{;;}"));
      REQUIRE(expr == deserialize<ExprPtr>(L"t^{}_{}"));
      REQUIRE(expr == deserialize<ExprPtr>(L"t_{}^{}"));
    }
    SECTION("Tensor") {
      auto expr = deserialize<ExprPtr>(L"t{i1;a1}");
      REQUIRE(expr->is<Tensor>());
      REQUIRE(expr->as<Tensor>().label() == L"t");
      REQUIRE(expr->as<Tensor>().bra().size() == 1);
      REQUIRE(expr->as<Tensor>().bra().at(0).label() == L"i_1");
      REQUIRE(expr->as<Tensor>().ket().size() == 1);
      REQUIRE(expr->as<Tensor>().ket().at(0) == L"a_1");
      REQUIRE(expr->as<Tensor>().aux().empty());

      REQUIRE(expr == deserialize<ExprPtr>(L"t_{i1}^{a1}"));
      REQUIRE(expr == deserialize<ExprPtr>(L"t^{a1}_{i1}"));
      REQUIRE(expr == deserialize<ExprPtr>(L"t{i_1; a_1}"));
      REQUIRE(expr == deserialize<ExprPtr>(L"t{i_1; a_1;}"));
      REQUIRE(expr == deserialize<ExprPtr>(L"t_{i_1}^{a_1}"));

      expr = deserialize<ExprPtr>(L"t{i1,i2;a1,a2}");
      REQUIRE(expr->as<Tensor>().bra().size() == 2);
      REQUIRE(expr->as<Tensor>().bra().at(0).label() == L"i_1");
      REQUIRE(expr->as<Tensor>().bra().at(1).label() == L"i_2");
      REQUIRE(expr->as<Tensor>().ket().size() == 2);
      REQUIRE(expr->as<Tensor>().ket().at(0).label() == L"a_1");
      REQUIRE(expr->as<Tensor>().ket().at(1).label() == L"a_2");
      REQUIRE(expr->as<Tensor>().aux().empty());

      REQUIRE(expr == deserialize<ExprPtr>(L"+t{i1, i2; a1, a2}"));
      REQUIRE(deserialize<ExprPtr>(L"-t{i1;a1}")->is<Product>());
      REQUIRE(expr == deserialize<ExprPtr>(L"t{\ti1, \ti2; \na1,\t a2 \t}"));

      // Tensor labels including underscores
      REQUIRE(deserialize<ExprPtr>(L"T_1{i_1;a_1}")->as<Tensor>().label() ==
              L"T_1");

      // "Non-standard" tensor labels
      REQUIRE(deserialize<ExprPtr>(L"α{a1;i1}")->as<Tensor>().label() == L"α");
      REQUIRE(deserialize<ExprPtr>(L"γ_1{a1;i1}")->as<Tensor>().label() ==
              L"γ_1");
      REQUIRE(deserialize<ExprPtr>(L"t⁔1{a1;i1}")->as<Tensor>().label() ==
              L"t⁔1");
      REQUIRE(deserialize<ExprPtr>(L"t¹{a1;i1}")->as<Tensor>().label() ==
              L"t¹");
      REQUIRE(deserialize<ExprPtr>(L"t⁸{a1;i1}")->as<Tensor>().label() ==
              L"t⁸");
      REQUIRE(deserialize<ExprPtr>(L"t⁻{a1;i1}")->as<Tensor>().label() ==
              L"t⁻");
      REQUIRE(deserialize<ExprPtr>(L"tₐ{a1;i1}")->as<Tensor>().label() ==
              L"tₐ");
      REQUIRE(deserialize<ExprPtr>(L"t₋{a1;i1}")->as<Tensor>().label() ==
              L"t₋");
      REQUIRE(deserialize<ExprPtr>(L"t₌{a1;i1}")->as<Tensor>().label() ==
              L"t₌");
      REQUIRE(deserialize<ExprPtr>(L"t↓{a1;i1}")->as<Tensor>().label() ==
              L"t↓");
      REQUIRE(deserialize<ExprPtr>(L"t↑{a1;i1}")->as<Tensor>().label() ==
              L"t↑");

      // "Non-standard" index names
      auto expr1 = deserialize<ExprPtr>(L"t{a↓1;i↑1}");
      REQUIRE(expr1->as<Tensor>().bra().at(0).label() == L"a↓_1");
      REQUIRE(expr1->as<Tensor>().ket().at(0).label() == L"i↑_1");

      // Auxiliary indices
      expr = deserialize<ExprPtr>(L"t{;;i1}");
      REQUIRE(expr->is<Tensor>());
      REQUIRE(expr->as<Tensor>().bra().empty());
      REQUIRE(expr->as<Tensor>().ket().empty());
      REQUIRE(expr->as<Tensor>().aux().size() == 1);
      REQUIRE(expr->as<Tensor>().aux()[0].label() == L"i_1");

      // All index groups at once
      expr = deserialize<ExprPtr>(L"t{i1,i2;a1;x1,x2}");
      REQUIRE(expr->is<Tensor>());
      REQUIRE(expr->as<Tensor>().bra().size() == 2);
      REQUIRE(expr->as<Tensor>().bra().at(0).label() == L"i_1");
      REQUIRE(expr->as<Tensor>().bra().at(1).label() == L"i_2");
      REQUIRE(expr->as<Tensor>().ket().size() == 1);
      REQUIRE(expr->as<Tensor>().ket().at(0).label() == L"a_1");
      REQUIRE(expr->as<Tensor>().aux().size() == 2);
      REQUIRE(expr->as<Tensor>().aux().at(0).label() == L"x_1");
      REQUIRE(expr->as<Tensor>().aux().at(1).label() == L"x_2");
    }

    SECTION("Tensor with symmetry annotation") {
      auto expr1 = deserialize<ExprPtr>(L"t{a1;i1}:A");
      auto expr2 = deserialize<ExprPtr>(L"t{a1;i1}:S-C");
      // the `S` braket letter is derivable only over a real basis
      REQUIRE_THROWS_AS(deserialize<ExprPtr>(L"t{a1;i1}:N-S-N"),
                        io::serialization::SerializationError);
      ExprPtr expr3;
      {
        auto real_basis = tests::scoped_real_basis();
        expr3 = deserialize<ExprPtr>(L"t{a1;i1}:N-S-N");
      }
      auto expr4 = deserialize<ExprPtr>(L"t{a1;i1}:N-H-N");
      auto expr5 = deserialize<ExprPtr>(L"t{a1;i1}:N-A-N");
      auto expr6 = deserialize<ExprPtr>(L"t{a1;i1}:N-N-N");

      const Tensor& t1 = expr1->as<Tensor>();
      const Tensor& t2 = expr2->as<Tensor>();
      const Tensor& t3 = expr3->as<Tensor>();
      const Tensor& t4 = expr4->as<Tensor>();
      const Tensor& t5 = expr5->as<Tensor>();
      const Tensor& t6 = expr6->as<Tensor>();

      REQUIRE(t1.symmetry() == Symmetry::Antisymm);

      REQUIRE(t2.symmetry() == Symmetry::Symm);
      REQUIRE(t2.braket_symmetry() == BraKetSymmetry::Conjugate);

      REQUIRE(t3.symmetry() == Symmetry::Nonsymm);
      REQUIRE(t3.braket_symmetry() == BraKetSymmetry::Symm);
      REQUIRE(t3.column_symmetry() == ColumnSymmetry::Nonsymm);

      REQUIRE(t4.hermiticity() == Hermiticity::Hermitian);
      REQUIRE(t5.hermiticity() == Hermiticity::AntiHermitian);
      REQUIRE(t6.hermiticity() == Hermiticity::NonHermitian);
    }

    SECTION("Tensor with Kramers symmetry") {
      // a time-reversal-symmetric tensor spells its Kramers symmetry as a
      // fifth letter, `T`, after its parity letter; a tensor without the
      // symmetry is spelled as before
      auto plain = deserialize<ExprPtr>(L"g{a1;i1}:N-H-N");
      REQUIRE(plain->as<Tensor>().kramers_symmetry() ==
              KramersSymmetry::Nonsymm);
      auto tr = plain->clone();
      tr->as<Tensor>().set_kramers_symmetry(KramersSymmetry::TimeReversal);
      REQUIRE(*tr != *plain);

      const auto plain_str = serialize(plain, {.annot_symm = true});
      const auto tr_str = serialize(tr, {.annot_symm = true});
      REQUIRE(plain_str == L"g{a_1;i_1}:N-H-N");
      REQUIRE(tr_str == L"g{a_1;i_1}:N-H-N-E-T");

      auto back = deserialize<ExprPtr>(tr_str);
      REQUIRE(back->as<Tensor>().kramers_symmetry() ==
              KramersSymmetry::TimeReversal);
      REQUIRE(*back == *tr);
      REQUIRE(back->hash_value() == tr->hash_value());
      // the letters before it mean what they mean without it
      REQUIRE(back->as<Tensor>().hermiticity() == Hermiticity::Hermitian);
      REQUIRE(back->as<Tensor>().conjugation_parity() ==
              plain->as<Tensor>().conjugation_parity());

      // `N` spells the absence out
      REQUIRE(*deserialize<ExprPtr>(L"g{a1;i1}:N-H-N-E-N") == *plain);
      // within a product, with proto indices and a state mark
      auto prod = deserialize<ExprPtr>(
          L"1/2 g{a1;i1}:N-H-N-E-T * C{a2<i1,i2>;a1}:N-N-N-N-T");
      REQUIRE(*deserialize<ExprPtr>(serialize(prod, {.annot_symm = true})) ==
              *prod);
      for (const auto& factor : prod->as<Product>().factors())
        REQUIRE(factor->as<Tensor>().kramers_symmetry() ==
                KramersSymmetry::TimeReversal);

      REQUIRE_THROWS_MATCHES(deserialize<ExprPtr>(L"g{a1;i1}:N-H-N-E-X"),
                             io::serialization::SerializationError,
                             serializationErrorMatches(
                                 17, 1, "Invalid Kramers symmetry specifier"));
    }

    SECTION("NormalOperator") {
      {
        using NOp = FNOperator;
        auto expr = deserialize<ExprPtr>(L"a{i1;a1}");
        REQUIRE(expr->is<NOp>());
        REQUIRE(expr->as<NOp>().label() == NOp::labels()[0]);
        REQUIRE(expr->as<NOp>().creators().size() == 1);
        REQUIRE(expr->as<NOp>().creators().at(0).index().label() == L"a_1");
        REQUIRE(expr->as<NOp>().annihilators().size() == 1);
        REQUIRE(expr->as<NOp>().annihilators().at(0).index() == L"i_1");
        REQUIRE(expr->as<NOp>().vacuum() == Vacuum::Physical);
      }
      {
        using NOp = FNOperator;
        auto expr = deserialize<ExprPtr>(L"ã{i1;}");
        REQUIRE(expr->is<NOp>());
        REQUIRE(expr->as<NOp>().label() == NOp::labels()[1]);
        REQUIRE(expr->as<NOp>().creators().size() == 0);
        REQUIRE(expr->as<NOp>().annihilators().size() == 1);
        REQUIRE(expr->as<NOp>().annihilators().at(0).index() == L"i_1");
        REQUIRE(expr->as<NOp>().vacuum() == Vacuum::SingleProduct);
      }

      {
        using NOp = BNOperator;
        auto expr = deserialize<ExprPtr>(L"b{i1;a1}");
        REQUIRE(expr->is<NOp>());
        REQUIRE(expr->as<NOp>().label() == NOp::labels()[0]);
        REQUIRE(expr->as<NOp>().creators().size() == 1);
        REQUIRE(expr->as<NOp>().creators().at(0).index().label() == L"a_1");
        REQUIRE(expr->as<NOp>().annihilators().size() == 1);
        REQUIRE(expr->as<NOp>().annihilators().at(0).index() == L"i_1");
        REQUIRE(expr->as<NOp>().vacuum() == Vacuum::Physical);
      }
      {
        using NOp = BNOperator;
        auto expr = deserialize<ExprPtr>(L"b̃{;a1}");
        REQUIRE(expr->is<NOp>());
        REQUIRE(expr->as<NOp>().label() == NOp::labels()[1]);
        REQUIRE(expr->as<NOp>().creators().size() == 1);
        REQUIRE(expr->as<NOp>().creators().at(0).index().label() == L"a_1");
        REQUIRE(expr->as<NOp>().annihilators().size() == 0);
        REQUIRE(expr->as<NOp>().vacuum() == Vacuum::SingleProduct);
      }
      {
        // a tilde operator takes the Context's (non-Physical) vacuum
        auto ctx_mp = get_default_context();
        ctx_mp.set(Vacuum::MultiProduct);
        auto resetter = set_scoped_default_context(ctx_mp);
        REQUIRE(deserialize<ExprPtr>(L"ã{i1;i2}")->as<FNOperator>().vacuum() ==
                Vacuum::MultiProduct);
        REQUIRE(deserialize<ExprPtr>(L"b̃{i1;i2}")->as<BNOperator>().vacuum() ==
                Vacuum::MultiProduct);
      }
      {
        auto ctx_phys = get_default_context();
        ctx_phys.set(Vacuum::Physical);
        auto resetter = set_scoped_default_context(ctx_phys);
        REQUIRE(deserialize<ExprPtr>(L"ã{i1;i2}")->as<FNOperator>().vacuum() ==
                Vacuum::SingleProduct);
        REQUIRE(deserialize<ExprPtr>(L"b̃{i1;i2}")->as<BNOperator>().vacuum() ==
                Vacuum::SingleProduct);
      }
    }

    SECTION("Constant") {
      REQUIRE(deserialize<ExprPtr>(L"1/2")->is<Constant>());
      REQUIRE(deserialize<ExprPtr>(L"0/2")->is<Constant>());
      REQUIRE(deserialize<ExprPtr>(L"-1/2")->is<Constant>());
      REQUIRE(deserialize<ExprPtr>(L"-0/2")->is<Constant>());
      REQUIRE(deserialize<ExprPtr>(L"1")->is<Constant>());
      REQUIRE(deserialize<ExprPtr>(L"123")->is<Constant>());
      REQUIRE(deserialize<ExprPtr>(L"1.")->is<Constant>());
      REQUIRE(deserialize<ExprPtr>(L"01.00")->is<Constant>());
      REQUIRE(deserialize<ExprPtr>(L"0 / 10")->is<Constant>());
      REQUIRE(deserialize<ExprPtr>(L"0.5/0.25")->is<Constant>());
      REQUIRE(deserialize<ExprPtr>(L".4")->is<Constant>());

      // several written summands that fold are the value they denote, not a
      // degenerate container -- a one-summand Sum, or an empty one
      REQUIRE(deserialize<ExprPtr>(L"1 + 2")->is<Constant>());
      REQUIRE(deserialize<ExprPtr>(L"1 + 2")->as<Constant>().value() == 3);
      REQUIRE(deserialize<ExprPtr>(L"1 - 1")->as<Constant>().value() == 0);
      // ... and a parenthesized constant factor joins the product's scalar,
      // where a bare one already did
      auto scaled = deserialize<ExprPtr>(L"(3) x");
      REQUIRE(scaled->is<Product>());
      REQUIRE(scaled->as<Product>().scalar() == rational{3});
      REQUIRE(scaled->as<Product>().size() == 1);
      REQUIRE(scaled->as<Product>().factor(0)->is<Variable>());
    }

    SECTION("Complex constant") {
      using scalar_type = Constant::scalar_type;

      SECTION("an imaginary literal is a rational with an abutting i") {
        REQUIRE(deserialize<ExprPtr>(L"2i")->as<Constant>().value() ==
                scalar_type{0, 2});
        REQUIRE(deserialize<ExprPtr>(L"-3i")->as<Constant>().value() ==
                scalar_type{0, -3});
        REQUIRE(deserialize<ExprPtr>(L"1/2i")->as<Constant>().value() ==
                scalar_type{0, rational{1, 2}});
        for (const auto& spelling : {L"2i", L"-3i", L"1/2i"}) {
          REQUIRE(serialize(deserialize<ExprPtr>(spelling)) == spelling);
        }
      }

      SECTION("a bare or detached i is still a variable") {
        REQUIRE(deserialize<ExprPtr>(L"i")->is<Variable>());
        REQUIRE(deserialize<ExprPtr>(L"i")->as<Variable>().label() == L"i");
        // a space between the digits and the `i` makes it a product
        auto detached = deserialize<ExprPtr>(L"2 i");
        REQUIRE(detached->is<Product>());
        REQUIRE(detached->as<Product>().scalar() == rational{2});
        REQUIRE(detached->as<Product>().factor(0)->is<Variable>());
        // ... and an `i` that opens a longer name is part of that name
        auto indexed = deserialize<ExprPtr>(L"2i_1");
        REQUIRE(indexed->is<Product>());
        REQUIRE(indexed->as<Product>().scalar() == rational{2});
        REQUIRE(indexed->as<Product>().factor(0)->as<Variable>().label() ==
                L"i_1");
        // ... as is a state mark, which is part of the name without being a
        // word component
        auto conjugated = deserialize<ExprPtr>(L"2i꙳");
        REQUIRE(conjugated->is<Product>());
        REQUIRE(conjugated->as<Product>().scalar() == rational{2});
        REQUIRE(conjugated->as<Product>().factor(0)->is<Variable>());
        REQUIRE(conjugated->as<Product>().factor(0)->as<Variable>().label() ==
                L"i");
        REQUIRE(
            conjugated->as<Product>().factor(0)->as<Variable>().conjugated());
      }

      SECTION(
          "a number abutting a tensor named i is not an imaginary literal") {
        // to_string writes a Product's scalar right against its first factor
        auto two_i =
            ex<Constant>(2) * ex<Tensor>(L"i", bra{L"a_1"}, ket{L"i_1"});
        REQUIRE(*deserialize<ExprPtr>(serialize(two_i)) == *two_i);
        auto parsed = deserialize<ExprPtr>(L"2i{a_1;i_1}");
        REQUIRE(parsed->is<Product>());
        REQUIRE(parsed->as<Product>().scalar() == 2);
        REQUIRE(parsed->as<Product>().factor(0)->as<Tensor>().label() == L"i");
        auto caret = deserialize<ExprPtr>(L"2i^{i_1}_{a_1}");
        REQUIRE(*caret == *parsed);
      }

      SECTION("a general complex constant is a real plus an imaginary term") {
        auto c = deserialize<ExprPtr>(L"1 + 2i");
        REQUIRE(c->is<Constant>());
        REQUIRE(c->as<Constant>().value() == scalar_type{1, 2});
        REQUIRE(serialize(c) == L"1 + 2i");

        auto d = deserialize<ExprPtr>(L"1 - 2i");
        REQUIRE(d->is<Constant>());
        REQUIRE(d->as<Constant>().value() == scalar_type{1, -2});
        REQUIRE(serialize(d) == L"1 - 2i");

        auto e = deserialize<ExprPtr>(L"-1/2 - 3/4i");
        REQUIRE(e->is<Constant>());
        REQUIRE(e->as<Constant>().value() ==
                scalar_type{rational{-1, 2}, rational{-3, 4}});
        REQUIRE(serialize(e) == L"-1/2 - 3/4i");
      }

      SECTION("as a coefficient of a product") {
        // a purely imaginary coefficient is one token, a composite one is
        // parenthesized: juxtaposition binds tighter than `+`
        for (const auto& spelling :
             {L"2i x", L"-3i x", L"(1 + 2i) x", L"(1 - 2i) x * y"}) {
          auto prod = deserialize<ExprPtr>(spelling);
          REQUIRE(prod->is<Product>());
          REQUIRE(prod->as<Product>().factor(0)->is<Variable>());
          REQUIRE(serialize(prod) == spelling);
          REQUIRE(*deserialize<ExprPtr>(serialize(prod)) == *prod);
        }
        REQUIRE(deserialize<ExprPtr>(L"(1 + 2i) x")->as<Product>().scalar() ==
                scalar_type{1, 2});
      }

      SECTION("as a summand") {
        for (const auto& spelling :
             {L"a + 2i", L"a - 2i", L"a + 1 + 2i", L"a + 2i b"}) {
          auto sum = deserialize<ExprPtr>(spelling);
          REQUIRE(serialize(sum) == spelling);
          REQUIRE(*deserialize<ExprPtr>(serialize(sum)) == *sum);
        }
      }

      SECTION("nested in Re[] / Im[]") {
        // a composite scalar is not hoisted out of a wrapper, so it stays
        // inside the brackets
        const auto wrapped = L"Re[(1 + 2i) x]";
        auto re = deserialize<ExprPtr>(wrapped);
        REQUIRE(re->is<RealPart>());
        REQUIRE(serialize(re) == wrapped);
        REQUIRE(*deserialize<ExprPtr>(serialize(re)) == *re);
        // ... while a purely imaginary one rotates the projection
        REQUIRE(*deserialize<ExprPtr>(L"Im[2i x]") ==
                *deserialize<ExprPtr>(L"2 Re[x]"));
      }

      SECTION("an imaginary exponent is refused") {
        REQUIRE_THROWS_MATCHES(
            deserialize<ExprPtr>(L"x^(2i)"),
            io::serialization::SerializationError,
            serializationErrorMatches(0, 6, "Power exponent"));
      }
    }

    SECTION("Variable") {
      // SeQuant variable is just a label followed by an optional ꙳
      // to denote if the variable is conjugated
      REQUIRE(deserialize<ExprPtr>(L"a")->is<Variable>());
      REQUIRE(deserialize<ExprPtr>(L"α")->is<Variable>());
      REQUIRE(deserialize<ExprPtr>(L"β")->is<Variable>());
      REQUIRE(deserialize<ExprPtr>(L"γ")->is<Variable>());
      REQUIRE(deserialize<ExprPtr>(L"λ")->is<Variable>());
      REQUIRE(deserialize<ExprPtr>(L"δ")->is<Variable>());
      REQUIRE(deserialize<ExprPtr>(L"a꙳")->is<Variable>());
      REQUIRE(deserialize<ExprPtr>(L"α꙳")->is<Variable>());
      REQUIRE(deserialize<ExprPtr>(L"β꙳")->is<Variable>());
      REQUIRE(deserialize<ExprPtr>(L"b꙳")->is<Variable>());
      REQUIRE(deserialize<ExprPtr>(L"b꙳")->as<Variable>().conjugated());
      REQUIRE(deserialize<ExprPtr>(L"b꙳")->as<Variable>().label() == L"b");
    }

    SECTION("Conjugated tensor") {
      // a tensor label followed by ꙳ carries the K-conjugated state (the
      // spelling the serializer emits for Tensor::kconjugated()); the state
      // survives only where the parity leaves it standing, hence the
      // spelled-out parity letter `N`
      const auto tstar_str = L"t꙳{i_1;a_1}:N-N-N-N";
      auto tstar = deserialize<ExprPtr>(tstar_str);
      REQUIRE(tstar->is<Tensor>());
      REQUIRE(tstar->as<Tensor>().kconjugated());
      REQUIRE(tstar->as<Tensor>().label() == L"t");
      {  // round-trip through the serializer
        REQUIRE(serialize(tstar, {.annot_symm = true}) == tstar_str);
        auto respelled =
            deserialize<ExprPtr>(serialize(tstar, {.annot_symm = true}));
        REQUIRE(respelled->as<Tensor>().kconjugated());
        REQUIRE(*respelled == *tstar);
      }
      // an unmarked spelling parses without the state
      REQUIRE(!deserialize<ExprPtr>(L"t{i_1;a_1}")->as<Tensor>().kconjugated());
    }

    SECTION("Power") {
      auto half = deserialize<ExprPtr>(L"2^(1/2)");
      REQUIRE(half->is<Power>());
      REQUIRE(half->as<Power>().base()->is<Constant>());
      REQUIRE(half->as<Power>().base()->as<Constant>().value() == rational{2});
      REQUIRE(half->as<Power>().exponent() == rational{1, 2});

      auto x_square = deserialize<ExprPtr>(L"x^(2)");
      REQUIRE(x_square->is<Power>());
      REQUIRE(x_square->as<Power>().base()->is<Variable>());
      REQUIRE(x_square->as<Power>().base()->as<Variable>().label() == L"x");
      REQUIRE(x_square->as<Power>().exponent() == rational{2});

      // whitespace
      REQUIRE(deserialize<ExprPtr>(L"x ^ ( 1/2 )") ==
              deserialize<ExprPtr>(L"x^(1/2)"));

      // Power composes inside Products
      auto prod = deserialize<ExprPtr>(L"3 * x^(1/2) * t{i1;a1}");
      REQUIRE(prod->is<Product>());
      REQUIRE(prod->as<Product>().scalar() == rational{3});
      REQUIRE(prod->as<Product>().factor(0)->is<Power>());
      REQUIRE(prod->as<Product>().factor(1)->is<Tensor>());

      auto neg_half = ex<Power>(ex<Constant>(rational{-2}), rational{1, 2});
      const auto neg_half_str = L"(-2)^(1/2)";
      REQUIRE(serialize(neg_half) == neg_half_str);
      REQUIRE(deserialize<ExprPtr>(L"(-2)^(1/2)") == neg_half);

      auto frac_half = ex<Power>(ex<Constant>(rational{3, 2}), rational{1, 2});
      const auto frac_half_str = L"(3/2)^(1/2)";
      REQUIRE(serialize(frac_half) == frac_half_str);
      REQUIRE(deserialize<ExprPtr>(L"(3/2)^(1/2)") == frac_half);

      // conjugated Variable base must be parenthesized
      auto conj_var = ex<Variable>(L"x");
      conj_var->as<Variable>().conjugate();
      auto pw_conj_var = ex<Power>(conj_var, rational{2});
      const auto pw_conj_var_str = L"(x꙳)^(2)";
      REQUIRE(serialize(pw_conj_var) == pw_conj_var_str);
      REQUIRE(deserialize<ExprPtr>(pw_conj_var_str) == pw_conj_var);

      // conjugated power with conjugated Variable base: ((x꙳)^(2))^*
      auto pw_conj_var_conj = pw_conj_var->clone();
      pw_conj_var_conj->as<Power>().conjugate();
      const auto pw_conj_var_conj_str = L"((x꙳)^(2))^*";
      REQUIRE(serialize(pw_conj_var_conj) == pw_conj_var_conj_str);
      REQUIRE(deserialize<ExprPtr>(pw_conj_var_conj_str) == pw_conj_var_conj);
    }

    SECTION("Real and imaginary parts") {
      // `Re[...]` / `Im[...]` wrap a whole expression; the brackets keep the
      // spelling apart from a tensor or a variable of the same name
      SECTION("over a scalar product") {
        const auto re_str = L"Re[h{i_1;a_1}:N-N-N * t{a_1;i_1}:N-N-N]";
        auto re = deserialize<ExprPtr>(re_str);
        REQUIRE(re->is<RealPart>());
        REQUIRE(re->as<RealPart>().inner()->is<Product>());
        REQUIRE(re->as<RealPart>().inner()->as<Product>().size() == 2);
        REQUIRE(serialize(re) == re_str);
        REQUIRE(*deserialize<ExprPtr>(serialize(re)) == *re);

        const auto im_str = L"Im[h{i_1;a_1}:N-N-N * t{a_1;i_1}:N-N-N]";
        auto im = deserialize<ExprPtr>(im_str);
        REQUIRE(im->is<ImagPart>());
        REQUIRE(serialize(im) == im_str);
        REQUIRE(*deserialize<ExprPtr>(serialize(im)) == *im);
      }

      SECTION("over a sum") {
        const auto re_str = L"Re[a + b]";
        auto re = deserialize<ExprPtr>(re_str);
        REQUIRE(re->is<RealPart>());
        REQUIRE(re->as<RealPart>().inner()->is<Sum>());
        REQUIRE(serialize(re) == re_str);
        REQUIRE(*deserialize<ExprPtr>(serialize(re)) == *re);

        const auto im_str = L"Im[a - b]";
        auto im = deserialize<ExprPtr>(im_str);
        REQUIRE(im->is<ImagPart>());
        REQUIRE(im->as<ImagPart>().inner()->is<Sum>());
        REQUIRE(serialize(im) == im_str);
        REQUIRE(*deserialize<ExprPtr>(serialize(im)) == *im);
      }

      SECTION("nested in a product with a coefficient") {
        const auto str = L"-1/2 Re[a + b] * c";
        auto prod = deserialize<ExprPtr>(str);
        REQUIRE(prod->is<Product>());
        REQUIRE(prod->as<Product>().scalar() == rational{-1, 2});
        REQUIRE(prod->as<Product>().factor(0)->is<RealPart>());
        REQUIRE(prod->as<Product>().factor(1)->is<Variable>());
        REQUIRE(serialize(prod) == str);
        REQUIRE(*deserialize<ExprPtr>(serialize(prod)) == *prod);
      }

      SECTION("the eager rules apply on deserialization") {
        // a second projection is the identity on `Re`-of and annihilates on
        // `Im`-of, a real scalar prefactor hoists out, and a Constant is
        // evaluated -- exactly as real_part()/imaginary_part() do
        REQUIRE(*deserialize<ExprPtr>(L"Re[Re[x]]") ==
                *deserialize<ExprPtr>(L"Re[x]"));
        REQUIRE(*deserialize<ExprPtr>(L"Im[Im[x]]") == *ex<Constant>(0));
        REQUIRE(*deserialize<ExprPtr>(L"Im[Re[x]]") == *ex<Constant>(0));
        auto hoisted = deserialize<ExprPtr>(L"Re[1/2 x]");
        REQUIRE(hoisted->is<Product>());
        REQUIRE(hoisted->as<Product>().scalar() == rational{1, 2});
        REQUIRE(hoisted->as<Product>().factor(0)->is<RealPart>());
        REQUIRE(serialize(hoisted) == L"1/2 Re[x]");
        // the hoist strips the scalar down to the bare factor, so the two
        // spellings are one expression and the round trip is a fixed point
        REQUIRE(*hoisted == *deserialize<ExprPtr>(L"1/2 Re[x]"));
        REQUIRE(*deserialize<ExprPtr>(serialize(hoisted)) == *hoisted);
        REQUIRE(*deserialize<ExprPtr>(L"Im[3]") == *ex<Constant>(0));
        REQUIRE(*deserialize<ExprPtr>(L"Re[3]") == *ex<Constant>(3));
      }

      SECTION("a name spelling Re or Im is not a wrapper") {
        REQUIRE(deserialize<ExprPtr>(L"Re")->is<Variable>());
        REQUIRE(deserialize<ExprPtr>(L"Im")->is<Variable>());
        REQUIRE(deserialize<ExprPtr>(L"Real")->is<Variable>());
        REQUIRE(deserialize<ExprPtr>(L"Re{i_1;a_1}")->is<Tensor>());
        REQUIRE(deserialize<ExprPtr>(L"Re{i_1;a_1}")->as<Tensor>().label() ==
                L"Re");
        REQUIRE(deserialize<ExprPtr>(L"Im^(2)")->is<Power>());
      }

      SECTION("a malformed spelling is reported with a position") {
        // an unclosed bracket is an expectation failure at the offset the
        // closing bracket was expected at
        REQUIRE_THROWS_MATCHES(deserialize<ExprPtr>(L"Re[a"),
                               io::serialization::SerializationError,
                               serializationErrorMatches(4, 1, "expected"));
        REQUIRE_THROWS_MATCHES(deserialize<ExprPtr>(L"2 * Im[a + b"),
                               io::serialization::SerializationError,
                               serializationErrorMatches(12, 1, "expected"));
        // ... and an empty pair of brackets wraps no expression
        REQUIRE_THROWS_MATCHES(deserialize<ExprPtr>(L"Re[]"),
                               io::serialization::SerializationError,
                               serializationErrorMatches(3, 1, "expected"));
      }
    }

    SECTION("Product") {
      auto expr = deserialize<ExprPtr>(L"-1/2 g{i2,i3; i1,a2} t{a1,a2; i2,i3}");
      REQUIRE(expr->is<Product>());

      auto const& prod = expr->as<Product>();
      REQUIRE(prod.scalar() == rational{-1, 2});
      REQUIRE(prod.factor(0) ==
              deserialize<ExprPtr>(L"g_{i_2, i_3}^{i_1, a_2}"));
      REQUIRE(prod.factor(1) == deserialize<ExprPtr>(L"t^{i2, i3}_{a1, a2}"));
      REQUIRE(deserialize<ExprPtr>(L"-1/2 * δ * t{i1;a1}") ==
              deserialize<ExprPtr>(L"-1/2  δ  t{i1;a1}"));
      auto const prod2 =
          deserialize<ExprPtr>(L"-1/2 * δ * γ * t{i1;a1}")->as<Product>();
      REQUIRE(prod2.scalar() == rational{-1, 2});
      REQUIRE(prod2.factor(0) == ex<Variable>(L"δ"));
      REQUIRE(prod2.factor(1) == ex<Variable>(L"γ"));
      REQUIRE(prod2.factor(2)->is<Tensor>());
    }

    SECTION("TensorPower") {
      auto p = deserialize<ExprPtr>(L"D{i_1,i_2;a_1,a_2}^(-1)");
      REQUIRE(p->is<TensorPower>());
      CHECK(p->as<TensorPower>().exponent() == rational{-1});
      CHECK(*p->as<TensorPower>().base() ==
            *deserialize<ExprPtr>(L"D{i_1,i_2;a_1,a_2}"));
      auto half = deserialize<ExprPtr>(L"D{i_1,i_2;a_1,a_2}^(1/2)");
      CHECK(half->as<TensorPower>().exponent() == rational{1, 2});
      // scalar powers are unchanged
      CHECK(deserialize<ExprPtr>(L"x^(2)")->is<Power>());
      CHECK(deserialize<ExprPtr>(L"2^(1/2)")->is<Power>());
      // in a product, with a prefactor
      auto prod = deserialize<ExprPtr>(
          L"2 * D{i_1,i_2;a_1,a_2}^(-1) * t{a_1,a_2;i_1,i_2}");
      REQUIRE(prod->is<Product>());
      CHECK(prod->as<Product>().factors().size() == 2);
      CHECK(*deserialize<ExprPtr>(serialize(prod)) == *prod);
      CHECK(*deserialize<ExprPtr>(serialize(p)) == *p);
      REQUIRE_THROWS_AS(deserialize<ExprPtr>(L"D{i_1,i_2;a_1,a_2}:A^(1/2)"),
                        io::serialization::SerializationError);
      REQUIRE_THROWS_AS(deserialize<ExprPtr>(L"0^(-1)"),
                        io::serialization::SerializationError);
      REQUIRE_THROWS_AS(deserialize<ExprPtr>(L"(D{i_1;a_1}^(2))^*"),
                        io::serialization::SerializationError);
      // malformed input surfaces as a SerializationError, too
      for (std::wstring_view bad :
           {L"D{i_1;a_1}^(1/0)", L"x^(1/0)", L"1/0", L"1/0 t{i_1;a_1}",
            L"D{i_1;a_1}^(1e30)", L"D{i_1;a_1}^(1/1e30)", L"inf", L"1/nan",
            L"1e200/1e-200", L"2 inf t{i_1;a_1}"}) {
        CAPTURE(toUtf8(bad));
        REQUIRE_THROWS_AS(deserialize<ExprPtr>(bad),
                          io::serialization::SerializationError);
      }
      REQUIRE_THROWS_AS(deserialize<ExprPtr>(std::string_view("t{i_1;\xff}")),
                        io::serialization::SerializationError);
      REQUIRE_THROWS_AS(toUtf16(std::string_view("\xc3")), Exception);
      // the offset of the error is a position in the wide string
      try {
        (void)deserialize<ExprPtr>(std::string_view("α{i_1;\xff}"));
        FAIL("expected a SerializationError");
      } catch (const io::serialization::SerializationError& e) {
        REQUIRE(e.offset == std::wstring_view(L"α{i_1;").size());
      }
    }

    SECTION("Sum") {
      auto expr1 = deserialize<ExprPtr>(
          L"f{a1;i1}"
          "- 1/2*g{i2,a1; a2,a3}t{a2,a3; i1,i2}");
      REQUIRE(expr1->is<Sum>());

      auto const& sum1 = expr1->as<Sum>();
      REQUIRE(sum1.summand(0) == deserialize<ExprPtr>(L"f{a1;i1}"));
      REQUIRE(
          sum1.summand(1) ==
          deserialize<ExprPtr>(L"- 1/2 * g{i2,a1; a2,a3} * t{a2,a3; i1,i2}"));

      auto expr2 = deserialize<ExprPtr>(L"a - 4");
      REQUIRE(expr2->is<Sum>());

      auto const& sum2 = expr2->as<Sum>();
      REQUIRE(sum2.summand(0) == deserialize<ExprPtr>(L"a"));
      REQUIRE(sum2.summand(1) == deserialize<ExprPtr>(L"-4"));
    }

    SECTION("Parentheses") {
      auto expr1 = deserialize<ExprPtr>(
          L"-1/2 g{i2,i3; a2,a3} * ( t{a1,a3; i2,i3} * t{a2;i1} )");
      REQUIRE(expr1->is<Product>());

      auto const& prod1 = expr1->as<Product>();
      REQUIRE(prod1.size() == 2);
      REQUIRE(prod1.scalar() == rational{-1, 2});
      REQUIRE(prod1.factor(0)->is<Tensor>());
      REQUIRE(prod1.factor(1)->is<Product>());
      REQUIRE(prod1.factor(1)->size() == 2);

      auto expr2 = deserialize<ExprPtr>(
          L"(-1/2) ( g{i2,i3; a2,a3} * t{a1,a3; i2,i3} ) * (t{a2;i1})");
      REQUIRE(expr2->is<Product>());

      auto const& prod2 = expr2->as<Product>();
      REQUIRE(prod2.size() == 2);
      REQUIRE(prod2.scalar() == rational{-1, 2});
      REQUIRE(prod2.factor(0)->is<Product>());
      REQUIRE(prod2.factor(0)->at(0) ==
              deserialize<ExprPtr>(L"g{i2,i3; a2,a3}"));
      REQUIRE(prod2.factor(0)->at(1) ==
              deserialize<ExprPtr>(L"t{a1,a3; i2,i3}"));
      REQUIRE(prod2.factor(1) == deserialize<ExprPtr>(L"t{a2;i1}"));

      auto expr3 = deserialize<ExprPtr>(
          L"(-1/2) ( g{i2,i3; a2,a3} * t{a1,a3; i2,i3} ) * (1/2) * "
          L"((t{a2;i1}))");
      REQUIRE(expr3->is<Product>());

      auto const& prod3 = expr3->as<Product>();
      REQUIRE(prod3.size() == 2);
      REQUIRE(prod3.scalar() == rational{-1, 4});
      REQUIRE(prod3.factor(0)->is<Product>());
      REQUIRE(prod3.factor(0)->at(0) ==
              deserialize<ExprPtr>(L"g{i2,i3; a2,a3}"));
      REQUIRE(prod3.factor(0)->at(1) ==
              deserialize<ExprPtr>(L"t{a1,a3; i2,i3}"));
      REQUIRE(prod3.factor(1) == deserialize<ExprPtr>(L"t{a2;i1}"));

      auto expr4 = deserialize<ExprPtr>(L"1/2 (a + b) * c");
      REQUIRE(expr4->is<Product>());

      const auto& prod4 = expr4->as<Product>();
      REQUIRE(prod4.size() == 2);
      REQUIRE(prod4.scalar() == rational{1, 2});
      REQUIRE(prod4.factor(1)->is<Variable>());
      REQUIRE(prod4.factor(1)->as<Variable>().label() == L"c");
      REQUIRE(prod4.factor(0)->is<Sum>());
      const auto& nestedSum = prod4.factor(0)->as<Sum>();
      REQUIRE(nestedSum.size() == 2);
      REQUIRE(nestedSum.summand(0)->is<Variable>());
      REQUIRE(nestedSum.summand(0)->as<Variable>().label() == L"a");
      REQUIRE(nestedSum.summand(1)->is<Variable>());
      REQUIRE(nestedSum.summand(1)->as<Variable>().label() == L"b");
    }

    SECTION("Mixed") {
      auto expr = deserialize<ExprPtr>(
          L"0.25 g{a1,a2; i1,i2}"
          "+ 1/4 g{i3,i4; a3,a4} (t{a3;i1} * t{a4;i2}) * (t{a1;i3} * "
          "t{a2;i4})");
      REQUIRE(expr->is<Sum>());
      auto const& sum = expr->as<Sum>();

      REQUIRE(sum.size() == 2);

      REQUIRE(sum.summand(0)->is<Product>());
      REQUIRE(sum.summand(0)->as<Product>().scalar() == rational{1, 4});
      REQUIRE(sum.summand(0)->size() == 1);
      REQUIRE(sum.summand(0)->at(0) ==
              deserialize<ExprPtr>(L"g{a1,a2; i1,i2}"));

      REQUIRE(sum.summand(1)->is<Product>());
      auto const& prod = sum.summand(1)->as<Product>();

      REQUIRE(prod.scalar() == rational{1, 4});
      REQUIRE(prod.size() == 3);
      REQUIRE(prod.factor(0) == deserialize<ExprPtr>(L"g{i3,i4; a3,a4}"));

      REQUIRE(prod.factor(1)->is<Product>());
      REQUIRE(prod.factor(1)->at(0) == deserialize<ExprPtr>(L"t{a3;i1}"));
      REQUIRE(prod.factor(1)->at(1) == deserialize<ExprPtr>(L"t{a4;i2}"));

      REQUIRE(prod.factor(2)->is<Product>());
      REQUIRE(prod.factor(2)->at(0) == deserialize<ExprPtr>(L"t{a1;i3}"));
      REQUIRE(prod.factor(2)->at(1) == deserialize<ExprPtr>(L"t{a2;i4}"));
    }

    SECTION("Empty input") { REQUIRE(deserialize<ExprPtr>(L"") == nullptr); }

    // every registered space label is an index space name of the grammar
    SECTION("Index in a primed space") {
      auto f12 = get_default_context();
      f12.set(mbpt::make_F12_sr_spaces());
      auto f12_resetter = set_scoped_default_context(f12);
      const auto expr = deserialize<ExprPtr>(L"t{α'_1;i_1}");
      REQUIRE(expr->is<Tensor>());
      REQUIRE(
          expr->as<Tensor>().bra().at(0).space() ==
          get_default_context().index_basis_registry()->retrieve_space(L"α'"));
      REQUIRE(*deserialize<ExprPtr>(serialize(expr)) == *expr);
    }

    SECTION("Error handling") {
      SECTION("Exception type") {
        std::vector<std::wstring> inputs = {L"t^", L"a + + b", L"1/t",
                                            L"T^{i1}{a1}"};

        for (const std::wstring& current : inputs) {
          CAPTURE(toUtf8(current));
          REQUIRE_THROWS_AS(deserialize<ExprPtr>(current),
                            io::serialization::SerializationError);
        }
      }

      SECTION("Invalid index") {
        REQUIRE_THROWS_MATCHES(deserialize<ExprPtr>(L"t{i1<az1>;}"),
                               io::serialization::SerializationError,
                               serializationErrorMatches(5, 3, "proto"));
        REQUIRE_THROWS_MATCHES(
            deserialize<ExprPtr>(L"t{i1;az3}"),
            io::serialization::SerializationError,
            serializationErrorMatches(5, 3, "Unknown index space"));
      }

      SECTION("Invalid symmetry") {
        REQUIRE_THROWS_MATCHES(
            deserialize<ExprPtr>(L"t{i1;a3}:P"),
            io::serialization::SerializationError,
            serializationErrorMatches(9, 1, "Invalid symmetry specifier"));
      }

      SECTION("an overlap or Kronecker delta is between two indices") {
        // rejected by the Tensor ctor
        for (const wchar_t* bad : {L"s{i1,i2;a1,a2}", L"δ{i1,i2;a1,a2}",
                                   L"s{;i1}", L"δ{i1;}", L"s{i1;a1;x}"})
          REQUIRE_THROWS_AS(deserialize<ExprPtr>(bad), Exception);
        REQUIRE_NOTHROW(deserialize<ExprPtr>(L"s{i1;a1} * δ{i2;a2}"));
      }

      SECTION("(anti)symmetrization operators reject braket symmetry") {
        // a reserved (anti)symmetrizer must be braket-Nonsymm; an explicit
        // non-Nonsymm braket spec is rejected by the Tensor ctor
        REQUIRE_THROWS(deserialize<ExprPtr>(L"Ŝ{i1,i2;a1,a2}:N-C-S"));
        REQUIRE_THROWS(deserialize<ExprPtr>(L"Â{i1,i2;a1,a2}:A-C-S"));
        // the default (braket-Nonsymm) form is accepted
        REQUIRE_NOTHROW(deserialize<ExprPtr>(L"Ŝ{i1,i2;a1,a2}"));
        REQUIRE_NOTHROW(deserialize<ExprPtr>(L"Â{i1,i2;a1,a2}"));
        // ... and stays accepted even when the Context defaults to Hermitian:
        // reserved (anti)symmetrizers must not inherit the Context braket
        // default (which would otherwise derive a non-Nonsymm braket and throw)
        {
          auto ctx = get_default_context();
          ctx.set(Hermiticity::Hermitian);
          auto resetter = set_scoped_default_context(ctx);
          REQUIRE_NOTHROW(deserialize<ExprPtr>(L"Ŝ{i1,i2;a1,a2}"));
          REQUIRE_NOTHROW(deserialize<ExprPtr>(L"Â{i1,i2;a1,a2}"));
        }
      }

      SECTION("(anti)symmetrization operators reject contradicting perm") {
        // an explicitly spelled perm symmetry that contradicts the reserved
        // label's defining one is rejected rather than silently overwritten,
        // as for the braket and column specs
        REQUIRE_THROWS(deserialize<ExprPtr>(L"Ŝ{i1,i2;a1,a2}:A-N-S"));
        REQUIRE_THROWS(deserialize<ExprPtr>(L"Â{i1,i2;a1,a2}:N-N-S"));
        // the matching spellings stay accepted
        REQUIRE_NOTHROW(deserialize<ExprPtr>(L"Ŝ{i1,i2;a1,a2}:N-N-S"));
        REQUIRE_NOTHROW(deserialize<ExprPtr>(L"Â{i1,i2;a1,a2}:A-N-S"));
      }

      SECTION("(anti)symmetrization operators have fixed perm symmetry") {
        // the defining bra/ket permutational symmetry of a reserved
        // (anti)symmetrizer is not a free parameter either, so it must not be
        // inherited from the Context; a parsed operator must match the one
        // built by make_(anti)symmetrizer()
        auto ctx = get_default_context();
        ctx.set(Symmetry::Antisymm);
        auto resetter = set_scoped_default_context(ctx);
        const auto S = deserialize<ExprPtr>(L"Ŝ{i1,i2;a1,a2}");
        REQUIRE(S->as<Tensor>().symmetry() == Symmetry::Nonsymm);
        REQUIRE(S == make_symmetrizer(bra{Index(L"i_1"), Index(L"i_2")},
                                      ket{Index(L"a_1"), Index(L"a_2")}));
        const auto A = deserialize<ExprPtr>(L"Â{i1,i2;a1,a2}");
        REQUIRE(A->as<Tensor>().symmetry() == Symmetry::Antisymm);
        REQUIRE(A == make_antisymmetrizer(bra{Index(L"i_1"), Index(L"i_2")},
                                          ket{Index(L"a_1"), Index(L"a_2")}));
      }

      SECTION("(anti)symmetrization operators are always column symmetric") {
        // ... including under a Context whose column default is the library
        // default Nonsymm: the deserializer must supply Symm rather than pass
        // the (contradicting) Context default to the Tensor ctor
        auto ctx = get_default_context();
        ctx.set(ColumnSymmetry::Nonsymm);
        auto resetter = set_scoped_default_context(ctx);
        for (const auto& input :
             {L"Ŝ{i1,i2;a1,a2}", L"Â{i1,i2;a1,a2}", L"Ŝ{i1,i2;a1,a2}:N-N-S",
              L"Â{i1,i2;a1,a2}:A-N-S"}) {
          ExprPtr expr;
          REQUIRE_NOTHROW(expr = deserialize<ExprPtr>(input));
          REQUIRE(expr->as<Tensor>().column_symmetry() == ColumnSymmetry::Symm);
        }
        // a *spelled-out* column symmetry that contradicts the defining one is
        // rejected, exactly as the equivalent programmatic ctor call is --
        // only a defaulted one is silently replaced above
        REQUIRE_THROWS(deserialize<ExprPtr>(L"Ŝ{i1,i2;a1,a2}:N-N-N"));
        REQUIRE_THROWS(deserialize<ExprPtr>(L"Â{i1,i2;a1,a2}:A-N-N"));
      }

      SECTION("(anti)symmetric bra/ket implies column symmetry") {
        // an unspecified column symmetry follows the implication rather than
        // the Context default, ...
        auto ctx = get_default_context();
        ctx.set(ColumnSymmetry::Nonsymm);
        auto resetter = set_scoped_default_context(ctx);
        for (const auto& input : {L"t{i1,i2;a1,a2}:A", L"t{i1,i2;a1,a2}:S"}) {
          ExprPtr expr;
          REQUIRE_NOTHROW(expr = deserialize<ExprPtr>(input));
          REQUIRE(expr->as<Tensor>().column_symmetry() == ColumnSymmetry::Symm);
        }
        // ... while a spelled-out one that contradicts it is rejected
        REQUIRE_THROWS(deserialize<ExprPtr>(L"t{i1,i2;a1,a2}:A-N-N"));
        REQUIRE_THROWS(deserialize<ExprPtr>(L"t{i1,i2;a1,a2}:S-N-N"));
        // a Nonsymm bra/ket implies nothing, so the Context default stands
        REQUIRE(deserialize<ExprPtr>(L"t{i1,i2;a1,a2}:N")
                    ->as<Tensor>()
                    .column_symmetry() == ColumnSymmetry::Nonsymm);
      }
    }
  }

  SECTION("deserialize<ResultExpr>") {
    using namespace sequant;

    SECTION("constant") {
      ResultExpr result = deserialize<ResultExpr>(L"A = 3");

      REQUIRE(result.has_label());
      REQUIRE(result.label() == L"A");
      REQUIRE(result.bra().empty());
      REQUIRE(result.ket().empty());
      REQUIRE(result.symmetry() == Symmetry::Nonsymm);
      REQUIRE(result.braket_symmetry() == BraKetSymmetry::Nonsymm);
      REQUIRE(result.column_symmetry() == ColumnSymmetry::Nonsymm);

      REQUIRE(result.expression().is<Constant>());
      REQUIRE(result.expression().as<Constant>().value<int>() == 3);
    }
    SECTION("contraction") {
      ResultExpr result = deserialize<ResultExpr>(
          L"R{i1,i2;e1,e2}:A = f{e2;e3} t{e1,e3;i1,i2}");

      REQUIRE(result.has_label());
      REQUIRE(result.label() == L"R");
      REQUIRE(result.bra().size() == 2);
      REQUIRE(result.bra()[0].full_label() == L"i_1");
      REQUIRE(result.bra()[1].full_label() == L"i_2");
      REQUIRE(result.ket().size() == 2);
      REQUIRE(result.ket()[0].full_label() == L"e_1");
      REQUIRE(result.ket()[1].full_label() == L"e_2");
      REQUIRE(result.symmetry() == Symmetry::Antisymm);
      REQUIRE(result.braket_symmetry() == BraKetSymmetry::Nonsymm);
      // This column symmetry is implicit with Symmetry::Antisymm
      REQUIRE(result.column_symmetry() == ColumnSymmetry::Symm);

      REQUIRE(result.expression().is<Product>());
      const Product& prod = result.expression().as<Product>();
      REQUIRE(prod.size() == 2);
      REQUIRE(prod.factor(0).is<Tensor>());
      REQUIRE(prod.factor(0).as<Tensor>().label() == L"f");
      REQUIRE(prod.factor(1).is<Tensor>());
      REQUIRE(prod.factor(1).as<Tensor>().label() == L"t");
    }
  }

  SECTION("serialize") {
    using namespace sequant;

    // the `S` braket letters below are derivable only over a real basis
    auto real_basis = tests::scoped_real_basis();

    // {spelling, what serializing what it parses to gives back}: a definite
    // hermiticity is spelled with its trait letter, so the pinned `C` and `S`
    // braket letters come back as `H`, together with the fourth letter where
    // the traits they stand for include a parity other than Even
    std::vector<std::pair<std::wstring, std::wstring>> expressions = {
        {L"t{a_1,a_2;a_3,a_4}:N-C-S", L"t{a_1,a_2;a_3,a_4}:N-H-S-N"},
        {L"42", L"42"},
        {L"1/2", L"1/2"},
        {L"-1/4 t{a_1,i_1<a_1>;a_2,i_2}:S-N-S",
         L"-1/4 t{a_1,i_1<a_1>;a_2,i_2}:S-N-S"},
        {L"a + b - 4 specialVariable", L"a + b - 4 specialVariable"},
        {L"variable + A{a_1;i_1}:N-N-S * B{i_1;a_1}:A-C-S",
         L"variable + A{a_1;i_1}:N-N-S * B{i_1;a_1}:A-H-S-N"},
        {L"1/2 (a + b) * c", L"1/2 (a + b) * c"},
        {L"T1{}:N-N-N + T2{;;x_1}:N-N-N * T3{;;x_1}:N-N-N "
         L"+ T4{a_1;;x_2}:S-C-S * T5{;a_1;x_2}:S-S-S",
         L"T1{}:N-N-N + T2{;;x_1}:N-N-N * T3{;;x_1}:N-N-N "
         L"+ T4{a_1;;x_2}:S-H-S-N * T5{;a_1;x_2}:S-H-S"},
        {L"q1 * q2꙳ * q3", L"q1 * q2꙳ * q3"},
        {L"1/2 ã{i_1;i_2} * b̃{i_3;i_4}", L"1/2 ã{i_1;i_2} * b̃{i_3;i_4}"}};

    for (const auto& [current, serialized] : expressions) {
      CAPTURE(toUtf8(current));
      ExprPtr expression = deserialize<ExprPtr>(current);

      REQUIRE(serialize(expression, {.annot_symm = true}) == serialized);

      // what the serializer emits is a fixed point of the round-trip
      ExprPtr respelled = deserialize<ExprPtr>(serialized);
      REQUIRE(*respelled == *expression);
      REQUIRE(serialize(respelled, {.annot_symm = true}) == serialized);
    }

    SECTION("nested Sum") {
      Sum::summands_type summands{
          ex<Variable>(L"a"),
          ex<Sum>(ExprPtrList{ex<Variable>(L"b"), ex<Variable>(L"c")})};
      auto nested = ex<Sum>(std::move(summands), Sum::move_only_tag{});
      REQUIRE(serialize(nested) == L"a + (b + c)");
    }

    SECTION("result_expressions") {
      std::vector<std::wstring> expressions = {
          L"A = 5",
          L"A = g{i_1,i_2;e_1,e_2}:S-N-S * t{e_1,e_2;i_1,i_2}:N-N-S",
          L"R{i_1,i_2;e_1,e_2}:A-N-S = f{e_2;e_3}:A-N-S * "
          L"t{e_1,e_3;i_1,i_2}:A-N-S + "
          L"g{i_1,i_2;e_1,e_2}:A-N-S",
      };

      for (const std::wstring& current : expressions) {
        CAPTURE(toUtf8(current));
        ResultExpr result = deserialize<ResultExpr>(current);

        REQUIRE(serialize(result, {.annot_symm = true}) == current);
      }
    }
  }

  SECTION("serialize a folded conjugate pair") {
    using namespace sequant;

    // over a complex basis simplify() folds `A + conjugate(A)` into
    // `2 Re[A]` when asked to (CanonicalizeOptions::FoldConjugatePairs), so
    // the wrappers reach the serializer through the ordinary simplification
    // path
    Context ctx = get_default_context();
    ctx.set(mbpt::make_min_sr_spaces(mbpt::SpinConvention::None));
    ctx.set(AssertStrictBraKetSymmetry::No);
    ctx.set(CanonicalizeOptions::default_options().copy_and_set(
        CanonicalizeOptions::FoldConjugatePairs::Yes));
    auto resetter = set_scoped_default_context(ctx);

    auto term = deserialize<ExprPtr>(L"1/2 h{i_1;a_1}:N-C-S t{a_1;i_1}:N-C-S");

    // the sum pair folds to `2 Re[A]`, the difference to `2i Im[A]`; the
    // second carries a purely imaginary coefficient, so it round-trips only
    // if the grammar spells one
    for (const auto& [difference, marker] :
         {std::pair{false, std::wstring_view{L"Re["}},
          std::pair{true, std::wstring_view{L"Im["}}}) {
      ExprPtr conjugated = conjugate(term->clone());
      ExprPtr folded = difference
                           ? term->clone() + ex<Constant>(-1) * conjugated
                           : term->clone() + conjugated;
      simplify(folded);

      bool wrapped = folded->is<RealPart>() || folded->is<ImagPart>();
      folded->visit(
          [&wrapped](const ExprPtr& node) {
            if (node->is<RealPart>() || node->is<ImagPart>()) wrapped = true;
          },
          /* atoms_only = */ false);
      REQUIRE(wrapped);

      std::wstring serialized;
      REQUIRE_NOTHROW(serialized = serialize(folded, {.annot_symm = true}));
      REQUIRE(serialized.find(marker) != std::wstring::npos);

      ExprPtr respelled = deserialize<ExprPtr>(serialized);
      REQUIRE(*respelled == *folded);
      REQUIRE(serialize(respelled, {.annot_symm = true}) == serialized);
    }
  }

  SECTION("serialize a scaled wrapper") {
    using namespace sequant;

    Context ctx = get_default_context();
    ctx.set(mbpt::make_min_sr_spaces(mbpt::SpinConvention::None));
    ctx.set(AssertStrictBraKetSymmetry::No);
    auto resetter = set_scoped_default_context(ctx);

    // a wrapper built directly around a scaled product: canonicalization
    // re-applies the eager hoist, so the scalar leaves the brackets and the
    // emitted spelling is a fixed point of the round trip
    ExprPtr folded = ex<RealPart>(
        deserialize<ExprPtr>(L"1/2 h{i_1;a_1}:N-C-S t{a_1;i_1}:N-C-S"));
    simplify(folded);
    REQUIRE(folded->is<Product>());
    REQUIRE(folded->as<Product>().scalar() == rational{1, 2});
    REQUIRE(folded->as<Product>().factor(0)->is<RealPart>());

    const auto serialized = serialize(folded, {.annot_symm = true});
    REQUIRE(serialized.find(L"Re[1/2") == std::wstring::npos);

    ExprPtr respelled = deserialize<ExprPtr>(serialized);
    REQUIRE(*respelled == *folded);
    REQUIRE(serialize(respelled, {.annot_symm = true}) == serialized);

    // a wrapper that reached the serializer by neither the builders nor
    // canonicalization spells the same way: the serializer hoists too
    ExprPtr raw = ex<RealPart>(
        deserialize<ExprPtr>(L"1/2 h{i_1;a_1}:N-C-S t{a_1;i_1}:N-C-S"));
    const auto raw_serialized = serialize(raw, {.annot_symm = true});
    REQUIRE(raw_serialized.find(L"Re[1/2") == std::wstring::npos);
    REQUIRE(raw_serialized.starts_with(L"1/2 Re[h"));

    ExprPtr raw_respelled = deserialize<ExprPtr>(raw_serialized);
    REQUIRE(raw_respelled->is<Product>());
    REQUIRE(raw_respelled->as<Product>().scalar() == rational{1, 2});
    REQUIRE(raw_respelled->as<Product>().factor(0)->is<RealPart>());
    REQUIRE(serialize(raw_respelled, {.annot_symm = true}) == raw_serialized);
  }
}

TEST_CASE("deserialize rejects what it cannot spell", "[parse]") {
  using namespace sequant;
  using sequant::io::serialization::SerializationError;
  // an operator carries no aux indices and no annotation beyond its defining
  // symmetries; neither is dropped silently
  REQUIRE_THROWS_AS(deserialize<ExprPtr>(L"ã{i_1;i_2;x_1}"),
                    SerializationError);
  REQUIRE_THROWS_AS(deserialize<ExprPtr>(L"ã{i_1;i_2}:A-S-S-O"),
                    SerializationError);
  REQUIRE_THROWS_AS(deserialize<ExprPtr>(L"ã{i_1;i_2}:S"), SerializationError);
  REQUIRE_THROWS_AS(deserialize<ExprPtr>(L"ã{i_1;i_2}:A-S"),
                    SerializationError);
  REQUIRE_NOTHROW(deserialize<ExprPtr>(L"ã{i_1;i_2}:A-N-S"));
  // a number is finite with a nonzero denominator
  REQUIRE_THROWS_AS(deserialize<ExprPtr>(L"1/0 t{a_1;i_1}"),
                    SerializationError);
  REQUIRE_THROWS_AS(deserialize<ExprPtr>(L"inf t{a_1;i_1}"),
                    SerializationError);
  REQUIRE_THROWS_AS(deserialize<ExprPtr>(L"nan"), SerializationError);
  // Re/Im wrap c-number content only
  REQUIRE_THROWS_AS(deserialize<ExprPtr>(L"Re[ã{i_1;i_2}]"),
                    SerializationError);
}
