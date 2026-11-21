#include <SeQuant/core/context.hpp>
#include <SeQuant/core/deriv/deriv.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/rational.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/string.hpp>
#include <SeQuant/domain/mbpt/context.hpp>
#include <SeQuant/domain/mbpt/convention.hpp>
#include <SeQuant/domain/mbpt/models/cc.hpp>
#include <SeQuant/domain/mbpt/op.hpp>

#include <string>
#include <vector>

int main() {
  // start-snippet-0
  using namespace sequant;
  using deriv::at_zero;
  using deriv::diff;
  set_default_context(
      {.index_basis_registry_shared_ptr = mbpt::make_min_sr_spaces(),
       .vacuum = Vacuum::SingleProduct});
  mbpt::set_default_mbpt_context(
      {.op_registry_ptr = mbpt::make_legacy_registry()});

  // throws unless the two expressions have the same canonical form; the names
  // of external indices count, except those a symmetrizer carries, which
  // simplify renames
  const auto require_equivalent = [](ExprPtr result, ExprPtr expected) {
    auto context = get_default_context();
    context.set(CanonicalizeOptions::default_options().copy_and_set(
        CanonicalizeOptions::IgnoreNamedIndexLabel::No));
    const auto scope = set_scoped_default_context(context);
    simplify(result);
    simplify(expected);
    if (!(*result == *expected))
      throw Exception("unexpected result: " + toUtf8(serialize(result)));
  };
  // end-snippet-0

  {
    // start-snippet-1
    const auto x = ex<Variable>(L"x");
    const auto E = deserialize(L"3 x^(2) y + x");
    require_equivalent(diff(E, {x}), deserialize(L"6 x y + 1"));
    // a second derivative: differentiation variables are taken left to right
    require_equivalent(diff(E, {x, x}), deserialize(L"6 y"));
    // x and its adjoint x^* are independent
    const auto x_star = adjoint(x);
    require_equivalent(diff(x * x_star, {x}), x_star);
    require_equivalent(diff(x * x_star, {x_star}), x);
    // end-snippet-1
  }

  {
    // start-snippet-2
    // the rest of the term, under the index names of the differentiation
    // variable
    const auto t1 = deserialize(L"t{a_2;i_2}:N-N-N");
    const auto E1 = deserialize(L"f{i_1;a_1}:N-N-N t{a_1;i_1}:N-N-N");
    const auto expected1 = deserialize(L"f{i_2;a_2}:N-N-N");
    require_equivalent(diff(E1, {t1}), expected1);
    // the external indices of the function stay: Kronecker deltas
    const auto E2 = deserialize(L"t{a_1;i_1}:N-N-N");
    const auto expected2 = deserialize(L"δ{a_1;a_2}:N-S-S δ{i_2;i_1}:N-S-S");
    require_equivalent(diff(E2, {t1}), expected2);
    // an antisymmetric differentiation variable: SeQuant's antisymmetrizer on
    // the result
    const auto t2 = deserialize(L"t{a_3,a_4;i_3,i_4}:A-N-S");
    const auto E3 = deserialize(L"t{a_1,a_2;i_1,i_2}:A-N-S");
    const auto expected3 = deserialize(
        L"4 Â{a_3,a_4;i_3,i_4}:A-N-S δ{a_1;a_3}:N-S-S "
        L"δ{a_2;a_4}:N-S-S δ{i_3;i_1}:N-S-S δ{i_4;i_2}:N-S-S");
    require_equivalent(diff(E3, {t2}), expected3);
    const auto E4 =
        deserialize(L"1/4 g{i_1,i_2;a_1,a_2}:A-C-S t{a_1,a_2;i_1,i_2}:A-N-S");
    const auto expected4 =
        deserialize(L"Â{a_3,a_4;i_3,i_4}:A-N-S g{i_3,i_4;a_3,a_4}:A-C-S");
    require_equivalent(diff(E4, {t2}), expected4);
    // end-snippet-2
  }

  {
    // start-snippet-3
    // h over all orbitals holds the elements of h{i_3;a_4} in both slot
    // orders: one term per order
    const auto h = deserialize(L"h{i_3;a_4}:N-S-N");
    const auto E = deserialize(L"G{p_2;p_1}:N-N-N h{p_1;p_2}:N-S-N");
    const auto expected = deserialize(L"G{a_4;i_3}:N-N-N + G{i_3;a_4}:N-N-N");
    require_equivalent(diff(E, {h}), expected);
    // end-snippet-3
  }

  {
    // start-snippet-4
    // the coupled-cluster singles and doubles Lagrangian <0|(1 + Λ) H̄|0>
    mbpt::CC cc{2};
    const auto L = mbpt::op::ref_av((1 + mbpt::op::Λ(2)) * cc.hbar(),
                                    {.connect = cc.hbar_connections()});
    // the doubles multipliers and amplitudes
    const auto λ2 = deserialize(L"λ{i_1,i_2;a_1,a_2}:A-N-S");
    const auto t2 = deserialize(L"t{a_1,a_2;i_1,i_2}:A-N-S");
    require_equivalent(diff(L, {λ2}), cc.t()[2]);
    require_equivalent(diff(L, {t2}), cc.λ()[2]);
    // end-snippet-4
  }

  {
    // start-snippet-5
    // complex index spaces (the default): t and t⁺ are independent
    const auto E =
        L"f{i_1;a_1}:N-N-N t{a_1;i_1}:N-N-N + "
        L"w{a_1;i_1}:N-N-N t⁺{i_1;a_1}:N-N-N";
    const auto t = L"t{a_2;i_2}:N-N-N";
    require_equivalent(diff(deserialize(E), {deserialize(t)}),
                       deserialize(L"f{i_2;a_2}:N-N-N"));
    // real index spaces: t⁺ holds the elements of t
    auto registry = mbpt::make_min_sr_spaces();
    std::vector<std::wstring> keys;
    for (const auto& space : *registry) keys.push_back(space.base_key());
    for (const auto& key : keys)
      if (!key.empty()) registry->field(key, Field::Real);
    auto context = get_default_context();
    context.set(registry);
    const auto real = set_scoped_default_context(context);
    require_equivalent(diff(deserialize(E), {deserialize(t)}),
                       deserialize(L"f{i_2;a_2}:N-N-N + w{a_2;i_2}:N-N-N"));
    // a bra-ket symmetric tensor over one space, in any field: G + Gᵀ
    const auto h = deserialize(L"h{p_3;p_4}:N-S-N");
    const auto G_h = deserialize(L"G{p_2;p_1}:N-N-N h{p_1;p_2}:N-S-N");
    const auto G_plus_GT = deserialize(L"G{p_4;p_3}:N-N-N + G{p_3;p_4}:N-N-N");
    require_equivalent(diff(G_h, {h}), G_plus_GT);
    // end-snippet-5
  }

  {
    // start-snippet-6
    // a function of the strength ε of a perturbation u of the amplitudes t
    const auto ε = ex<Variable>(L"ε");
    const auto E = deserialize(
        L"f{i_1;a_1}:N-N-N (t{a_1;i_1}:N-N-N + ε u{a_1;i_1}:N-N-N) + "
        L"1/2 g{i_1,i_2;a_1,a_2}:A-C-S "
        L"(t{a_1;i_1}:N-N-N + ε u{a_1;i_1}:N-N-N) "
        L"(t{a_2;i_2}:N-N-N + ε u{a_2;i_2}:N-N-N)");
    // the first- and second-order responses: differentiate, then set ε = 0
    require_equivalent(at_zero(diff(E, {ε}), {ε}),
                       deserialize(L"f{i_1;a_1}:N-N-N u{a_1;i_1}:N-N-N + "
                                   L"g{i_1,i_2;a_1,a_2}:A-C-S t{a_1;i_1}:N-N-N "
                                   L"u{a_2;i_2}:N-N-N"));
    require_equivalent(at_zero(diff(E, {ε, ε}), {ε}),
                       deserialize(L"g{i_1,i_2;a_1,a_2}:A-C-S u{a_1;i_1}:N-N-N "
                                   L"u{a_2;i_2}:N-N-N"));
    // end-snippet-6
  }

  {
    // start-snippet-7
    // a variable under an inverse: D⁻¹ r by D
    const auto E =
        ex<TensorPower>(deserialize(L"D{i_1;a_1}:N-N-N"), rational(-1)) *
        deserialize(L"r{a_1;i_1}:N-N-N");
    std::string message;
    try {
      (void)diff(E, {deserialize(L"D{i_2;a_2}:N-N-N")});
    } catch (const Exception& error) {
      message = error.what();
    }
    if (message != "deriv::diff: the variable stands under a TensorPower")
      throw Exception("unexpected message: " + message);
    // at_zero: a leaf over all orbitals, with the zeroed tensor over the
    // virtual ones, would be neither zero nor unchanged
    message.clear();
    try {
      (void)at_zero(deserialize(L"W{i_1;p_1}:N-N-N k{p_1;i_1}:N-N-N"),
                    {deserialize(L"k{a_2;i_2}:N-N-N")});
    } catch (const Exception& error) {
      message = error.what();
    }
    if (message !=
        "deriv::at_zero: a leaf holds elements of a zeroed tensor and lies "
        "inside none of the zeroed tensors")
      throw Exception("unexpected message: " + message);
    // end-snippet-7
  }

  return 0;
}
