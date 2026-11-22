#include <SeQuant/core/context.hpp>
#include <SeQuant/core/deriv/deriv.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/reserved.hpp>
#include <SeQuant/core/utility/string.hpp>
#include <SeQuant/domain/mbpt/context.hpp>
#include <SeQuant/domain/mbpt/convention.hpp>
#include <SeQuant/domain/mbpt/models/hf.hpp>
#include <SeQuant/domain/mbpt/op_registry.hpp>
#include <SeQuant/domain/mbpt/spin.hpp>
#include <SeQuant/domain/mbpt/taylor_series.hpp>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "contexts.hpp"
#include "evaluator.hpp"
#include "numerical_check.hpp"

#include <string>
#include <string_view>

using namespace sequant;

namespace {

/// @p text with O and V written as the labels @p occupied and @p unoccupied
ExprPtr with_labels(std::wstring text, std::wstring_view occupied,
                    std::wstring_view unoccupied) {
  for (auto& c : text)
    if (c == L'O' || c == L'V') {
      const auto& label = c == L'O' ? occupied : unoccupied;
      REQUIRE(label.size() == 1);
      c = label.front();
    }
  return deserialize(text);
}

using deriv::test::require_same;

/// the checks over complex spaces, the rotation running from the space
/// labelled @p o to that labelled @p v
void check_complex(std::wstring_view o, std::wstring_view v) {
  using deriv::at_zero;
  using deriv::diff;
  const auto T = [&](std::wstring_view s) {
    return with_labels(std::wstring(s), o, v);
  };
  const auto index = [](std::wstring_view label, int ordinal) {
    return Index(std::wstring(label) + L"_" + std::to_wstring(ordinal));
  };
  const auto o1 = index(o, 1), o2 = index(o, 2), v1 = index(v, 1),
             v2 = index(v, 2);
  const auto x = T(L"κ̂{V_1;O_1}:A-N-S"), y = T(L"κ̂{V_2;O_2}:A-N-S");

  REQUIRE(mbpt::hf::rotated_energy(0)->is_zero());
  require_same(
      mbpt::hf::rotated_energy(1),
      T(L"f{O_1;V_1}:A-C-S") * x + adjoint(x) * T(L"f{V_1;O_1}:A-C-S"));
  const auto E = mbpt::hf::rotated_energy(2);
  require_same(at_zero(diff(E, {x}), {x}), T(L"f{O_1;V_1}:A-C-S"), {o1, v1});
  require_same(diff(E, {x, adjoint(y)}),
               T(L"f{V_2;V_1}:A-C-S δ{O_1;O_2}:N-S-S - "
                 L"f{O_1;O_2}:A-C-S δ{V_2;V_1}:N-S-S + "
                 L"g{O_1,V_2;V_1,O_2}:A-C-S"),
               {o1, v1, o2, v2});
  require_same(diff(E, {x, y}), T(L"g{O_1,O_2;V_1,V_2}:A-C-S"),
               {o1, v1, o2, v2});
  require_same(diff(E, {adjoint(x), adjoint(y)}),
               T(L"g{V_1,V_2;O_1,O_2}:A-C-S"), {o1, v1, o2, v2});

  const auto closed_shell = mbpt::closed_shell_spintrace(E, {});
  const auto x_cs = T(L"κ̂{V_1;O_1}:N-N-S");
  require_same(at_zero(diff(closed_shell, {x_cs}), {x_cs}),
               T(L"2 f{O_1;V_1}:N-C-S"), {o1, v1});
}

}  // namespace

TEST_CASE("deriv/hf/orbital-rotation", "[deriv][hf]") {
  using Catch::Matchers::StartsWith;
  using deriv::at_zero;
  using deriv::diff;
  const auto T = [](std::wstring_view s) { return deserialize(s); };
  const Index m1(L"m_1"), m2(L"m_2"), e1(L"e_1"), e2(L"e_2");

  SECTION("registration") {
    // κ̂ is registered for the duration of the call only
    const auto x = T(L"κ̂{e_1;m_1}:A-N-S");
    for (const auto& registry :
         {mbpt::make_legacy_registry(), mbpt::make_minimal_registry()}) {
      REQUIRE_FALSE(registry->contains(L"κ̂"));
      const auto before = registry->clone();
      const mbpt::Context context({.op_registry_ptr = registry});
      const auto scope = mbpt::set_scoped_default_mbpt_context(context);
      require_same(
          mbpt::hf::rotated_energy(1),
          T(L"f{m_1;e_1}:A-C-S") * x + adjoint(x) * T(L"f{e_1;m_1}:A-C-S"));
      REQUIRE(mbpt::get_default_mbpt_context() == context);
      REQUIRE(mbpt::get_default_mbpt_context().op_registry() == registry);
      REQUIRE(*registry == before);
    }
    // a κ̂ the caller registered as the rotation needs it is kept
    auto registry = mbpt::make_minimal_registry();
    registry->add(L"κ̂", mbpt::OpClass::Ex);
    const auto before = registry->clone();
    const auto scope = mbpt::set_scoped_default_mbpt_context(
        mbpt::Context({.op_registry_ptr = registry}));
    REQUIRE_NOTHROW(mbpt::hf::rotated_energy(1));
    REQUIRE(*registry == before);
    REQUIRE(adjoint(x)->as<Tensor>().label() == L"κ̂⁺");
  }

  SECTION("label") {
    REQUIRE(L"κ̂" != reserved::cumulant_label());
    REQUIRE(reserved::is_nonreserved(L"κ̂"));
    for (const auto* text : {L"κ̂{a_1;i_1}:A-N-S", L"κ̂¹{a_1;i_1}:A-N-S",
                             L"κ̂⁺{i_1;a_1}:A-N-S", L"κ̂¹⁺{i_1;a_1}:A-N-S"})
      REQUIRE(serialize(T(text)) == text);
    // the rotation, its adjoint and their first-order series coefficients
    const auto latex = [](const ExprPtr& e, std::wstring_view label) {
      std::wstring result;
      e->visit(
          [&](const ExprPtr& leaf) {
            if (leaf->is<Tensor>() && leaf->as<Tensor>().label() == label)
              result = leaf->to_latex();
          },
          /*atoms_only=*/true);
      REQUIRE_THAT(toUtf8(result),
                   Catch::Matchers::ContainsSubstring("\\hat{\\kappa}"));
      REQUIRE(result.find(L'κ') == std::wstring::npos);
      return result;
    };
    const auto E = mbpt::hf::rotated_energy(1);
    REQUIRE(latex(E, L"κ̂") == L"{\\hat{\\kappa}^{{m_1}}_{{e_1}}}");
    latex(E, L"κ̂⁺");
    const auto S = mbpt::taylor_series(E, L"κ̂", ex<Variable>(L"ε"), 1);
    latex(S, L"κ̂¹");
    latex(S, L"κ̂¹⁺");
  }

  SECTION("complex spaces") { check_complex(L"m", L"e"); }

  SECTION("minimal context") {
    auto context = get_default_context();
    context.set(mbpt::make_min_sr_spaces());
    const auto scope = set_scoped_default_context(context);
    const auto mbpt_scope = mbpt::set_scoped_default_mbpt_context(
        mbpt::Context({.op_registry_ptr = mbpt::make_minimal_registry()}));
    check_complex(L"i", L"a");
  }

  SECTION("real spaces") {
    const auto scope = deriv::test::real_spaces();
    const deriv::test::Data real{.real = {L"f", L"g", L"κ̂"}};
    const auto x = T(L"κ̂{e_1;m_1}:A-N-S"), y = T(L"κ̂{e_2;m_2}:A-N-S");
    const auto E = mbpt::hf::rotated_energy(2);
    require_same(at_zero(diff(E, {x}), {x}), T(L"2 f{e_1;m_1}:A-S-S"), {m1, e1},
                 real);
    const auto hessian =
        T(L"2 δ{m_1;m_2}:N-S-S f{e_1;e_2}:A-S-S - "
          L"2 δ{e_1;e_2}:N-S-S f{m_1;m_2}:A-S-S + "
          L"2 g{m_1,m_2;e_1,e_2}:A-S-S + 2 g{e_1,m_2;m_1,e_2}:A-S-S");
    require_same(diff(E, {x, y}), hessian, {m1, e1, m2, e2}, real);
    require_same(diff(E, {x, adjoint(y)}), hessian, {m1, e1, m2, e2}, real);
  }

  SECTION("closed shell") {
    // the differentiation variables are written over the real spaces
    const auto scope = deriv::test::real_spaces();
    const auto x = T(L"κ̂{e_1;m_1}:N-N-S"), y = T(L"κ̂{e_2;m_2}:N-N-S");
    const deriv::test::Data real{.real = {L"f", L"g", L"κ̂"}};
    const auto E =
        mbpt::closed_shell_spintrace(mbpt::hf::rotated_energy(2), {});
    require_same(at_zero(diff(E, {x}), {x}), T(L"4 f{e_1;m_1}:N-S-S"), {m1, e1},
                 real);
    require_same(diff(E, {x, y}),
                 T(L"8 g{m_1,m_2;e_1,e_2}:N-S-S - 4 g{m_2,m_1;e_1,e_2}:N-S-S "
                   L"- 4 g{m_2,e_1;m_1,e_2}:N-S-S + 8 g{e_1,m_2;m_1,e_2}:N-S-S "
                   L"+ 4 δ{m_1;m_2}:N-S-S f{e_1;e_2}:N-S-S - "
                   L"4 δ{e_1;e_2}:N-S-S f{m_1;m_2}:N-S-S"),
                 {m1, e1, m2, e2}, real);
  }

  SECTION("rejections") {
    const auto rejects = [] {
      REQUIRE_THROWS_WITH(mbpt::hf::rotated_energy(1),
                          StartsWith("mbpt::hf::rotated_energy: "));
    };
    // κ̂ registered other than as the rotation needs it
    for (int how = 0; how != 3; ++how) {
      auto registry = mbpt::make_legacy_registry();
      if (how == 0) registry->add(L"κ̂", mbpt::OpClass::Gen);
      if (how == 1)
        registry->add(L"κ̂", mbpt::OpClass::Ex, Hermiticity::Hermitian);
      if (how == 2)
        registry->add(L"κ̂", mbpt::OpClass::Ex)
            .grant_basis(L"κ̂",
                         get_default_context()
                             .index_basis_registry()
                             ->vacuum_unoccupied_space(mbpt::Spin::any),
                         1);
      const auto scope = mbpt::set_scoped_default_mbpt_context(
          mbpt::Context({.op_registry_ptr = registry}));
      REQUIRE_THROWS_WITH(
          mbpt::hf::rotated_energy(1),
          StartsWith("mbpt::hf::rotated_energy: ") &&
              Catch::Matchers::ContainsSubstring("κ̂ is registered"));
    }
    {
      // the reference is not the Wick vacuum
      auto context = get_default_context();
      context.set(mbpt::make_min_mr_spaces());
      const auto scope = set_scoped_default_context(context);
      rejects();
    }
    {
      auto context = get_default_context();
      context.set(Vacuum::Physical);
      const auto scope = set_scoped_default_context(context);
      rejects();
    }
    {
      auto context = get_default_context();
      context.set(mbpt::make_legacy_spaces());
      const auto scope = set_scoped_default_context(context);
      REQUIRE_THROWS_WITH(
          mbpt::hf::rotated_energy(1),
          StartsWith("mbpt::hf::rotated_energy: ") &&
              Catch::Matchers::ContainsSubstring("unoccupied space"));
    }
    {
      // pair-specific orbitals
      const auto scope = mbpt::set_scoped_default_mbpt_context(
          mbpt::Context({.csv = mbpt::CSV::Yes,
                         .op_registry_ptr = mbpt::make_legacy_registry()}));
      REQUIRE_THROWS_WITH(
          mbpt::hf::rotated_energy(1),
          StartsWith("mbpt::hf::rotated_energy: ") &&
              Catch::Matchers::ContainsSubstring("pair-specific"));
    }
  }
}
