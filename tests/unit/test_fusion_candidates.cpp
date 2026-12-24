#include <catch2/catch_test_macros.hpp>

#include "catch2_sequant.hpp"
#include "equal_after_expansion.hpp"

#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/optimize/fusion.hpp>
#include <SeQuant/core/utility/indices.hpp>

#include <algorithm>

using namespace sequant;

namespace {

/// Every alternative adds up to the summands it replaces
void check(const ExprPtr &sum, const std::vector<opt::SumAlternative> &found) {
  for (const auto &alternative : found) {
    REQUIRE(alternative.summands.size() >= 2);
    REQUIRE(std::ranges::is_sorted(alternative.summands));
    std::vector<ExprPtr> replaced;
    for (std::size_t s : alternative.summands)
      replaced.push_back(sum->as<Sum>().summand(s)->clone());
    REQUIRE(equal_after_expansion(ex<Sum>(replaced.begin(), replaced.end()),
                                  alternative.replacement));
  }
}

std::vector<opt::SumAlternative> candidates(
    const ExprPtr &sum, const opt::FusionCandidateOptions &options = {}) {
  const IndexGroups<> groups = get_unique_indices(sum->as<Sum>().summand(0));
  IndexSet externals;
  for (const auto *group : {&groups.bra, &groups.ket, &groups.aux})
    externals.insert(group->begin(), group->end());
  auto found = opt::fusion_candidates(sum, externals, options);
  check(sum, found);
  return found;
}

}  // namespace

TEST_CASE("fusion_candidates", "[optimize][fusion]") {
  const ExprPtr pair = deserialize(
      L"4 g{i2,i1;a2,a1}:N-S-S * T1{a2;i2}:N-N-N"
      L" - 2 g{i1,i2;a2,a1}:N-S-S * T1{a2;i2}:N-N-N");

  SECTION("terms that differ by an index permutation of one tensor") {
    for (bool permutations_only : {false, true}) {
      const auto found =
          candidates(pair, {.permutations_only = permutations_only});
      REQUIRE(found.size() == 1);
      REQUIRE(found.front().summands == std::vector<std::size_t>{0, 1});
    }
  }

  SECTION("a common factor anywhere in the term") {
    // f is in the middle of both terms: as they are written neither has it as
    // an operand of its last contraction
    const ExprPtr sum = deserialize(
        L"g{a1,a2;a3,a4}:N-N-N f{a3;a5}:N-N-N t{a5,a4;i1,i2}:N-N-N"
        L" + h{a1,a2;a6,a4}:N-N-N f{a6;a7}:N-N-N u{a7,a4;i1,i2}:N-N-N");
    const auto found = candidates(sum);
    REQUIRE(found.size() == 1);
    // not one tensor times another one
    REQUIRE(candidates(sum, {.permutations_only = true}).empty());
  }

  SECTION("phases and scalars") {
    const ExprPtr sum = deserialize(
        L"x g{a1,a2;a3,a4}:A t{a3,a4;i1,i2}:N-N-N f{i1;i3}:N-N-N"
        L" - 2 g{a1,a2;a4,a3}:A u{a3,a4;i1,i2}:N-N-N f{i1;i3}:N-N-N");
    REQUIRE(!candidates(sum).empty());
  }

  SECTION("the number of alternatives of a summand is limited") {
    std::wstring input;
    for (std::wstring_view term :
         {L"f{a1;a2} t{a2;a3} v{a3;i1}", L"f{a1;a4} u{a4;a5} v{a5;i1}",
          L"f{a1;a6} t{a6;a7} w{a7;i1}", L"h{a1;a8} u{a8;a9} v{a9;i1}"}) {
      if (!input.empty()) input += L" + ";
      input += term;
    }
    const ExprPtr sum = deserialize(input);
    const auto all = candidates(sum, {.max_per_term = 0});
    const auto one = candidates(sum, {.max_per_term = 1});
    REQUIRE(all.size() > one.size());
    std::vector<std::size_t> uses(4, 0);
    for (const auto &alternative : one)
      for (std::size_t s : alternative.summands) ++uses[s];
    REQUIRE(std::ranges::all_of(uses, [](std::size_t n) { return n <= 1; }));
  }

  SECTION("Horner schemes") {
    // A (B (C + D) + E F), all of it in one proposal
    const ExprPtr sum = deserialize(
        L"A{i1;a1} B{a1;a2} C{a2;i2} + A{i1;a3} B{a3;a4} D{a4;i2}"
        L" + A{i1;a5} E{a5;a6} F{a6;i2}");
    const auto found = candidates(sum, {.horner = true});
    REQUIRE(found.size() > candidates(sum).size());
    REQUIRE(std::ranges::any_of(found, [](const opt::SumAlternative &a) {
      const auto &rest = a.replacement->as<Product>().factors().back();
      return a.summands.size() == 3 && rest->as<Sum>().size() == 2;
    }));
  }

  SECTION("terms under a symmetrizer") {
    const ExprPtr sum = deserialize(
        L"Ŝ{i1,i2;a1,a2} g{i3,i4;a3,a4} t{a1,a3;i1,i3} t{a2,a4;i2,i4}"
        L" + Ŝ{i1,i2;a1,a2} g{i3,i4;a3,a4} t{a1,a3;i1,i3} t{a2,a4;i4,i2}");
    const auto found = candidates(sum, {.permutations_only = true});
    REQUIRE(!found.empty());
    const auto &factors = found.front().replacement->as<Product>().factors();
    REQUIRE(factors.front()->as<Tensor>().label() == L"Ŝ");
  }

  SECTION("nothing to propose") {
    REQUIRE(candidates(deserialize(L"f{a1;i1} + h{a1;i1}")).empty());
    REQUIRE(candidates(deserialize(L"f{a1;a2} t{a2;i1} + g{a1;a3} u{a3;i1}"))
                .empty());
    REQUIRE(opt::fusion_candidates(deserialize(L"f{a1;i1}"), {}).empty());
  }
}
