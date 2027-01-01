#include <SeQuant/core/container.hpp>
#include <SeQuant/core/deriv/deriv.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/utility/string.hpp>
#include <SeQuant/domain/mbpt/taylor_series.hpp>
#include <catch2/catch_test_macros.hpp>
#include "evaluator.hpp"
#include "identities.hpp"
#include "numerical_check.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <optional>
#include <sstream>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>

using namespace sequant;
namespace t = sequant::deriv::test;
using V = container::svector<ExprPtr>;

namespace {

ExprPtr T(std::wstring_view text) { return deserialize(text); }

/// the seed of the pair (@p variant , @p equation , @p x )
std::uint64_t seed_of(const t::CCVariant& variant, std::wstring_view equation,
                      const ExprPtr& x) {
  return t::stable_hash(t::name_of(variant) + toUtf8(equation) + t::text_of(x));
}

bool is_g(const ExprPtr& x) {
  return x->is<Tensor>() && x->as<Tensor>().label() == L"g";
}

/// how many equations, differentiation variables and amplitudes a CC variant
/// has, and how many pairs each identity checked
struct Counts {
  std::size_t equations = 0, diff_vars = 0, amplitudes = 0;
  /// I1 and I6 pairs
  std::size_t pairs = 0;
  /// I3 and I4 pairs
  std::size_t taylor = 0, schwarz = 0;
  /// the I1, I3 and I4 pairs that read a nonzero element
  std::size_t pairs_read = 0, taylor_read = 0, schwarz_read = 0;
  /// the differentiation variables differentiate rejects, by the text of the
  /// rejection
  container::map<std::string, std::size_t> rejected;
  bool operator==(const Counts&) const = default;
};

/// the pins of the CC variants of t::cc_variants(), after requiring those to
/// be the five pinned ones: of one marked reduced from @p reduced , and none if
/// @p reduced is not given (the test leaves it out); of any other from
/// @p expected
template <typename Map>
Map of_variants(const Map& expected,
                const std::optional<std::type_identity_t<Map>>& reduced = {}) {
  const container::svector<std::string> pinned{
      "CC{2} canonical spin-orbital", "CC{2} canonical traced",
      "CC{2} CSV spin-orbital", "CC{2} CSV traced", "CC{2} open-shell"};
  container::svector<std::string> variants;
  for (const auto& m : t::cc_variants()) variants.push_back(t::name_of(m));
  REQUIRE(variants.size() == pinned.size());
  REQUIRE(variants == pinned);
  Map result;
  for (const auto& m : t::cc_variants()) {
    const auto name = t::name_of(m);
    if (m.reduced_stride == 0)
      result.emplace(name, expected.at(name));
    else if (reduced) {
      INFO(name << ": marked reduced, its reduced part not pinned");
      REQUIRE(reduced->contains(name));
      result.emplace(name, reduced->at(name));
    }
  }
  return result;
}

}  // namespace

TEST_CASE("deriv/identities/over-the-cc-variants",
          "[deriv][identities][valgrind_skip]") {
  // I1 and I6 over every equation of every CC variant by every checked
  // differentiation variable, I3 and I4 by every amplitude; a CC variant
  // marked reduced, by its amplitudes on t::reduced_pairs() only
  const auto differentiate = [](const ExprPtr& E, const ExprPtr& x) {
    return sequant::deriv::test::differentiate(E, {x});
  };
  container::map<std::string, Counts> counts;
  // the texts of the sampled differentiation variables other than amplitudes
  container::map<std::string, container::svector<std::string>> sampled;
  // what each CC variant rejected and checked, shown if the pinned counts
  // differ
  std::ostringstream listing;
  for (const auto& m : t::cc_variants())
    t::with_variant_equations(m, [&](const t::VariantEquations& f) {
      auto& c = counts[t::name_of(m)];
      const bool reduced = m.reduced_stride != 0;
      t::CheckedDiffVars checked;
      if (reduced)
        std::ranges::copy_if(f.diff_vars, std::back_inserter(checked.diff_vars),
                             t::is_amplitude);
      else
        checked = t::checked_diff_vars(f);
      const auto& xs = checked.diff_vars;
      V amplitudes;
      for (const auto& x : xs)
        if (t::is_amplitude(x)) amplitudes.push_back(x);
      c.equations = f.equations.size();
      c.diff_vars = xs.size();
      c.amplitudes = amplitudes.size();
      for (const auto& x : xs)
        if (!t::is_amplitude(x))
          sampled[t::name_of(m)].push_back(t::text_of(x));
      if (!reduced) {
        INFO(t::name_of(m));
        // open-shell samples an antisymmetric g over more than one space
        if (m.open_shell)
          REQUIRE(std::ranges::any_of(xs, [](const ExprPtr& x) {
            if (!is_g(x) || x->as<Tensor>().symmetry() != Symmetry::Antisymm)
              return false;
            const auto slots = x->as<Tensor>().const_braketaux();
            return !std::ranges::all_of(slots, [&](const Index& i) {
              return i.space() == slots.begin()->space();
            });
          }));
        // closed-shell samples a g of the symmetries N-C-S
        if (m.traced)
          REQUIRE(std::ranges::any_of(xs, [](const ExprPtr& x) {
            if (!is_g(x)) return false;
            const auto& g = x->as<Tensor>();
            return g.symmetry() == Symmetry::Nonsymm &&
                   g.braket_symmetry() == BraKetSymmetry::Conjugate &&
                   g.column_symmetry() == ColumnSymmetry::Symm;
          }));
      }
      for (const auto& [text, rejected] : checked.rejected) {
        c.rejected[text] = rejected.size();
        listing << t::name_of(m) << ": rejected " << rejected.size() << " by \""
                << text << "\":";
        for (const auto& x : rejected) listing << " " << t::text_of(x);
        listing << "\n";
        // the engine accepts every amplitude SeQuant generates
        for (const auto& x : rejected) {
          INFO(t::name_of(m) << ": " << t::text_of(x) << ": " << text);
          REQUIRE_FALSE(t::is_amplitude(x));
        }
      }
      container::set<std::pair<std::size_t, std::size_t>> chosen;
      if (reduced)
        for (const auto& p : t::reduced_pairs(m, f, xs)) chosen.insert(p);
      for (std::size_t k = 0; k != f.equations.size(); ++k) {
        const auto& [name, e] = f.equations[k];
        INFO(t::name_of(m) << ", " << toUtf8(name));
        for (std::size_t l = 0; l != xs.size(); ++l) {
          if (reduced && !chosen.contains({k, l})) continue;
          const auto& x = xs[l];
          if (reduced)
            listing << t::name_of(m) << ": checked " << toUtf8(name) << " by "
                    << t::text_of(x) << "\n";
          INFO("by " << t::text_of(x));
          const auto seed = seed_of(m, name, x);
          const auto r = differentiate(e, x);
          ++c.pairs;
          const auto i1 = t::definition(e, x, r, seed);
          INFO("I1: " << i1.difference);
          REQUIRE(i1.difference.empty());
          REQUIRE((i1.nonzero != 0 || r->is_zero()));
          c.pairs_read += i1.nonzero != 0;
          const auto i6 = t::validity(e, x, r);
          INFO("I6: " << i6);
          REQUIRE(i6.empty());
          if (!t::is_amplitude(x)) continue;
          const auto i3 = t::taylor(e, x, seed);
          ++c.taylor;
          INFO("I3: " << i3.difference);
          REQUIRE(i3.difference.empty());
          c.taylor_read += i3.nonzero != 0;
          const auto& y = t::schwarz_partner(r, x, amplitudes);
          INFO("and " << t::text_of(y));
          const auto i4 = t::schwarz(e, x, y, seed);
          ++c.schwarz;
          INFO("I4: " << i4.difference);
          REQUIRE(i4.difference.empty());
          c.schwarz_read += i4.nonzero != 0;
        }
      }
      INFO(t::name_of(m));
      if (reduced) {
        // each chosen pair by every identity
        REQUIRE(c.pairs == chosen.size());
        REQUIRE(c.taylor == chosen.size());
        REQUIRE(c.schwarz == chosen.size());
        return;
      }
      // every equation by every checked differentiation variable, I3 and I4 by
      // every amplitude
      REQUIRE(c.pairs == c.equations * c.diff_vars);
      REQUIRE(c.taylor == c.equations * c.amplitudes);
      REQUIRE(c.schwarz == c.equations * c.amplitudes);
      // the CC variants without CSV reject nothing; the CSV ones leave some out
      REQUIRE(c.rejected.empty() == !m.csv);
    });
  for (const auto& [variant, c] : counts)
    listing << variant << ": " << c.equations << " equations, " << c.diff_vars
            << " differentiation variables, " << c.amplitudes << " amplitudes, "
            << c.pairs << " pairs, " << c.taylor << " taylor, " << c.schwarz
            << " schwarz; nonzero read by " << c.pairs_read << " pairs, "
            << c.taylor_read << " taylor, " << c.schwarz_read << " schwarz\n";
  for (const auto& [variant, texts] : sampled) {
    listing << variant << ": sampled";
    for (const auto& x : texts) listing << " " << x;
    listing << "\n";
  }
  INFO(listing.str());
  // the differentiation variables other than amplitudes cannot change
  // unnoticed
  REQUIRE(
      sampled ==
      of_variants(container::map<std::string, container::svector<std::string>>{
          {"CC{2} CSV spin-orbital",
           {"h¹{i_51;i_52}:A-C-S", "f{i_51;i_52}:A-C-S",
            "g{i_51,a_51<i_52,i_53>;i_52,i_53}:A-C-S",
            "f{a_51<i_51>;i_51}:A-C-S"}},
          {"CC{2} CSV traced",
           {"h¹{i_51;i_52}:N-C-S", "g{i_51,a_51<i_52,i_53>;i_53,i_52}:N-C-S",
            "g{i_51,a_51<i_52>;i_52,a_52<i_51>}:N-C-S",
            "g{i_51,a_51<i_52,i_53>;i_52,i_53}:N-C-S"}},
          {"CC{2} canonical spin-orbital",
           {"h¹{i_51;i_52}:A-C-S", "g{a_51,a_52;i_51,i_52}:A-C-S",
            "f{i_51;i_52}:A-C-S", "f{a_51;i_51}:A-C-S"}},
          {"CC{2} canonical traced",
           {"h¹{a_51;i_51}:N-C-S", "h¹{i_51;i_52}:N-C-S",
            "g{i_51,a_51;a_52,i_52}:N-C-S", "f{a_51;a_52}:N-C-S"}},
          {"CC{2} open-shell",
           {"h¹{i↓_51;i↓_52}:N-C-S", "g{i↑_51,a↑_51;i↑_52,i↑_53}:A-C-S",
            "g{i↑_51,a↑_51;i↑_52,a↑_52}:A-C-S",
            "g{i↓_51,i↓_52;i↓_53,a↓_51}:A-C-S"}}}));
  // neither the set of CC variants (of_variants() pins it) nor the work done
  // for each can shrink
  const std::string mixes =
      "an index of the differentiation variable mixes protoindices that are "
      "its slots with others";
  const std::string not_followed =
      "a leaf's protoindices do not follow its slots as the differentiation "
      "variable's do";
  const std::string partly_shared =
      "the protoindex lists of the differentiation variable's slots share some "
      "but not all labels";
  const std::string not_summed =
      "a protoindex label of a leaf of the differentiation variable must be "
      "summed over the space of the differentiation variable's label";
  const container::map<std::string, std::size_t> csv_rejected{
      {mixes, 20}, {not_followed, 25}, {partly_shared, 5}, {not_summed, 11}};
  const container::map<std::string, std::size_t> csv_traced_rejected{
      {mixes, 27}, {not_followed, 27}, {partly_shared, 7}, {not_summed, 11}};
  // a CC variant marked reduced: equations, amplitudes, amplitudes; the pairs
  // of t::reduced_pairs(), each by I1, I3 and I4; those that read a nonzero
  // element; no rejections
  const container::map<std::string, Counts> reduced{
      {"CC{2} CSV traced", {12, 13, 13, 3, 3, 3, 3, 3, 3, {}}},
      {"CC{2} canonical traced", {12, 10, 10, 12, 12, 12, 12, 12, 10, {}}},
      {"CC{2} open-shell", {21, 20, 20, 21, 21, 21, 20, 21, 17, {}}}};
  // equations, differentiation variables, amplitudes; pairs of I1, I3, I4;
  // those that read a nonzero element; rejections
  REQUIRE(
      counts ==
      of_variants(
          container::map<std::string, Counts>{
              {"CC{2} CSV spin-orbital",
               {12, 14, 10, 168, 120, 120, 71, 120, 41, csv_rejected}},
              {"CC{2} CSV traced",
               {12, 17, 13, 204, 156, 156, 86, 156, 58, csv_traced_rejected}},
              {"CC{2} canonical spin-orbital",
               {12, 14, 10, 168, 120, 120, 68, 120, 41, {}}},
              {"CC{2} canonical traced",
               {12, 14, 10, 168, 120, 120, 73, 120, 44, {}}},
              {"CC{2} open-shell",
               {21, 24, 20, 504, 420, 420, 248, 420, 178, {}}}},
          reduced));
}

TEST_CASE("deriv/identities/reference-equations",
          "[deriv][identities][valgrind_skip]") {
  // I2: the equations SeQuant generates are the derivatives that give them,
  // element by element, with constant 1; a CC variant marked reduced too
#ifdef SEQUANT_SKIP_LONG_TESTS
  // of each equation, a sample of its elements
  const t::Sampling sampling{.count = 2, .seed = 1};
#else
  const t::Sampling sampling{};
#endif
  container::map<std::string, std::size_t> compared;
  for (const auto& m : t::cc_variants())
    t::with_variant_equations(m, [&](const t::VariantEquations& f) {
      for (const auto& c : t::reference_equations(f)) {
        INFO(t::name_of(m) << ", " << toUtf8(c.name));
        const auto same = t::compare_arrays(c.generated, c.expected, c.free,
                                            {.projectors = true}, sampling);
        INFO(same.difference);
        CHECK(same.difference.empty());
        CHECK(same.nonzero != 0);
        ++compared[t::name_of(m)];
      }
    });
  // t[k], λ[k], tʼ[k], λʼ[k] for k = 1, 2; open-shell, each spin case
  const container::map<std::string, std::size_t> pinned{
      {"CC{2} CSV spin-orbital", 8},
      {"CC{2} CSV traced", 8},
      {"CC{2} canonical spin-orbital", 8},
      {"CC{2} canonical traced", 8},
      {"CC{2} open-shell", 20}};
  REQUIRE(compared == of_variants(pinned, pinned));
}

TEST_CASE("deriv/taylor-series/cc-lagrangian",
          "[deriv][taylor-series][mbpt][valgrind_skip]") {
  // ℒ with t and λ replaced by their series in ε is ℒ at ε = 0, and the
  // derivatives of that by λ and t are the t and λ equations SeQuant
  // generates; its first ε-derivative at 0 is checked against tʼ and λʼ by
  // reference_equations(); a CC variant marked reduced is left out
  const auto eps = ex<Variable>(L"ε");
  container::map<std::string, std::size_t> compared;
  for (const auto& m : t::cc_variants()) {
    if (m.reduced_stride != 0) continue;
    t::with_variant_equations(m, [&](const t::VariantEquations& f) {
      const std::wstring name = m.open_shell ? L"ℒ case 0" : L"ℒ";
      const auto L = t::equation_named(f, name);
      for (const std::size_t order : {1, 2}) {
        INFO(t::name_of(m) << ", order " << order);
        const auto L0 = deriv::test::at_zero(
            mbpt::taylor_series(mbpt::taylor_series(L, L"t", eps, order), L"λ",
                                eps, order),
            {eps});
        const auto same = t::compare_arrays(L0, L, {}, {.projectors = true});
        INFO(same.difference);
        CHECK(same.difference.empty());
        CHECK(same.nonzero != 0);
        t::VariantEquations at_zero{.variant = m};
        for (const auto& [n, e] : f.equations)
          if (n == name)
            at_zero.equations.emplace_back(n, L0);
          else if (n.starts_with(L"t[") || n.starts_with(L"λ["))
            at_zero.equations.emplace_back(n, e);
        for (const auto& c : t::reference_equations(at_zero)) {
          INFO(toUtf8(c.name));
          const auto reference = t::compare_arrays(
              c.generated, c.expected, c.free, {.projectors = true});
          INFO(reference.difference);
          CHECK(reference.difference.empty());
          CHECK(reference.nonzero != 0);
          ++compared[t::name_of(m)];
        }
      }
    });
  }
  // t[k], λ[k] for k = 1, 2 at each order; open-shell, each spin case
  REQUIRE(compared == of_variants(container::map<std::string, std::size_t>{
                          {"CC{2} CSV spin-orbital", 8},
                          {"CC{2} CSV traced", 8},
                          {"CC{2} canonical spin-orbital", 8},
                          {"CC{2} canonical traced", 8},
                          {"CC{2} open-shell", 20}}));
}

TEST_CASE("deriv/identities/each-identity-can-fail",
          "[deriv][identities][valgrind_skip]") {
  // one deliberately wrong result per identity, each caught, on ℒ by t₂ of
  // the canonical spin-orbital CC variant
  const auto differentiate = [](const ExprPtr& E, const ExprPtr& x) {
    return sequant::deriv::test::differentiate(E, {x});
  };
  t::with_variant_equations({}, [&](const t::VariantEquations& f) {
    const auto L = t::equation_named(f, L"ℒ");
    const auto t2 = T(L"t{a_51,a_52;i_51,i_52}:A-N-S"),
               l2 = T(L"λ{i_51,i_52;a_51,a_52}:A-N-S");
    const auto r = differentiate(L, t2);
    // I1: twice the derivative; the derivative without its Â
    REQUIRE(t::definition(L, t2, r, 1).difference.empty());
    REQUIRE_FALSE(
        t::definition(L, t2, ex<Constant>(2) * r, 1).difference.empty());
    const auto unprojected =
        t::without_projectors_over(r, t::indices_of_leaf(t2));
    REQUIRE(*unprojected != *r);
    REQUIRE_FALSE(t::definition(L, t2, unprojected, 1).difference.empty());
    // I6: the derivative written with other indices than x's
    REQUIRE(t::validity(L, t2, r).empty());
    REQUIRE_FALSE(
        t::validity(L, t2, differentiate(L, t::renamed_apart(t2, 10))).empty());
    // I3: 1 for the number of operations that keep t₂'s block (4)
    REQUIRE(t::block_order(t2) == 4);
    REQUIRE(t::taylor(L, t2, 1).difference.empty());
    REQUIRE_FALSE(t::taylor(L, t2, 1, 1).difference.empty());
    // I4: one side doubled
    REQUIRE(t::schwarz(L, t2, l2, 1).difference.empty());
    REQUIRE_FALSE(t::schwarz(L, t2, l2, 1, 2).difference.empty());
    // I2: the constant 2
    const auto reference = t::reference_equations(f);
    const auto t2_it = std::ranges::find_if(
        reference,
        [](const t::ReferenceEquation& c) { return c.name == L"t[2]"; });
    REQUIRE(t2_it != reference.end());
    const auto& t2_eq = *t2_it;
    REQUIRE(t::compare_arrays(t2_eq.generated, t2_eq.expected, t2_eq.free,
                              {.projectors = true})
                .difference.empty());
    REQUIRE_FALSE(t::compare_arrays(t2_eq.generated,
                                    ex<Constant>(2) * t2_eq.expected,
                                    t2_eq.free, {.projectors = true})
                      .difference.empty());
  });
}
