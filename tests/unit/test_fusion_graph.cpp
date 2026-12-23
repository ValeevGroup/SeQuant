#include <catch2/catch_test_macros.hpp>

#include "catch2_sequant.hpp"

#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/optimize/fusion/graph.hpp>

#include <algorithm>
#include <string_view>
#include <vector>

using namespace sequant;
using namespace sequant::opt::fusion;

namespace {

FusionGraph graph_of(std::initializer_list<std::wstring_view> summands,
                     std::initializer_list<std::wstring_view> externals) {
  std::vector<Term> terms;
  for (std::wstring_view s : summands) {
    terms.push_back(make_term(deserialize(s)));
  }
  container::set<Index> open;
  for (std::wstring_view label : externals) open.insert(Index(label));
  return make_fusion_graph(terms, open);
}

/// @returns whether the two terms share the factor on the given side
bool share(const FusionGraph &graph, std::size_t side) {
  REQUIRE(graph.edges.size() == 2);
  return graph.edges[0].side[side].vertex == graph.edges[1].side[side].vertex;
}

}  // namespace

TEST_CASE("fusion_graph", "[optimize][fusion]") {
  SECTION("terms") {
    const Term term = make_term(deserialize(L"1/2 x A{i1;a1} B{a1;i2}"));
    REQUIRE(term.coefficient == rational{1, 2});
    REQUIRE(term.scalars.size() == 1);
    REQUIRE(term.root);
    REQUIRE(term.root->left->tensors.size() == 1);

    // a flat product is evaluated left to right
    const Term flat = make_term(deserialize(L"A{i1;a1} B{a1;a2} C{a2;i2}"));
    REQUIRE(flat.root->left->tensors.size() == 2);
    const Term nested = make_term(deserialize(L"A{i1;a1} (B{a1;a2} C{a2;i2})"));
    REQUIRE(nested.root->right->tensors.size() == 2);
  }

  SECTION("common factor up to dummy names") {
    auto graph = graph_of({L"A{i1;a1} B{a1;i2}", L"A{i1;a3} C{a3;i2}"},
                          {L"i_1", L"i_2"});
    REQUIRE(share(graph, 0));
    REQUIRE_FALSE(share(graph, 1));
  }

  SECTION("factors that carry different externals differ") {
    auto graph = graph_of({L"A{i1;a1} B{a1;i2}", L"A{i2;a1} B{a1;i1}"},
                          {L"i_1", L"i_2"});
    REQUIRE_FALSE(share(graph, 0));
    REQUIRE_FALSE(share(graph, 1));
  }

  SECTION("spaces matter") {
    auto graph = graph_of({L"A{i1;a1} B{a1;i2}", L"A{i1;i3} B{i3;i2}"},
                          {L"i_1", L"i_2"});
    REQUIRE_FALSE(share(graph, 0));
  }

  SECTION("residuals need the same interface") {
    // the second residual lacks x_1, so the two cannot be added
    auto graph =
        graph_of({L"F{a1;;x1} R{;a1;x1}", L"F{a1;;x1} S{;a1}"}, {L"x_1"});
    REQUIRE_FALSE(share(graph, 0));
  }

  SECTION("the order of contraction is part of a factor") {
    auto graph = graph_of(
        {L"(A{i1;a1} B{a1;a2}) C{a2;i2}", L"(A{i1;a1} B{a1;a2}) D{a2;i2}"},
        {L"i_1", L"i_2"});
    REQUIRE(share(graph, 0));

    auto reordered = graph_of({L"(A{i1;a1} B{a1;a2}) C{a2;i2}",
                               L"(A{i1;a1} (B{a1;a2} E{a2;a3})) D{a3;i2}"},
                              {L"i_1", L"i_2"});
    REQUIRE_FALSE(share(reordered, 0));

    auto bracketing = graph_of({L"((A{i1;a1} B{a1;a2}) C{a2;a3}) D{a3;i2}",
                                L"(A{i1;a1} (B{a1;a2} C{a2;a3})) D{a3;i2}"},
                               {L"i_1", L"i_2"});
    REQUIRE_FALSE(share(bracketing, 0));
    REQUIRE(share(bracketing, 1));
  }

  SECTION("antisymmetry goes into the phase") {
    auto graph = graph_of({L"g{i1,i2;a1,a2}:A t{a1;i3} u{a2;i4}",
                           L"g{i1,i2;a2,a1}:A t{a1;i3} v{a2;i4}"},
                          {L"i_1", L"i_2", L"i_3", L"i_4"});
    REQUIRE(graph.edges.size() == 2);

    auto pair = graph_of({L"g{i1,i2;a1,a2}:A t{a1,a2;i3,i4}:A",
                          L"g{i1,i2;a2,a1}:A u{a1,a2;i3,i4}:A"},
                         {L"i_1", L"i_2", L"i_3", L"i_4"});
    REQUIRE(share(pair, 0));
    // contracted slots are interchangeable: the swap shows in their order ...
    const Occurrence &first = pair.edges[0].side[0];
    const Occurrence &second = pair.edges[1].side[0];
    REQUIRE(first.phase == second.phase);
    auto position = [](const Occurrence &o, std::wstring_view label) {
      return std::ranges::find(o.slots, Index(label)) - o.slots.begin();
    };
    REQUIRE(position(first, L"a_1") == position(second, L"a_2"));

    // ... while externals are not, so swapping them changes the phase
    auto external = graph_of({L"g{i1,i2;a1,a2}:A t{a1,a2;i3,i4}:A",
                              L"g{i2,i1;a1,a2}:A u{a1,a2;i3,i4}:A"},
                             {L"i_1", L"i_2", L"i_3", L"i_4"});
    REQUIRE(share(external, 0));
    REQUIRE(external.edges[0].side[0].phase ==
            -external.edges[1].side[0].phase);
  }

  SECTION("proto indices are part of a factor") {
    auto graph =
        graph_of({L"A{i3;a1<i1>} B{a1<i1>;i4}", L"A{i3;a1<i1>} C{a1<i1>;i4}",
                  L"A{i3;a1<i2>} B{a1<i2>;i4}"},
                 {L"i_1", L"i_2", L"i_3", L"i_4"});
    REQUIRE(graph.edges.size() == 3);
    REQUIRE(graph.edges[0].side[0].vertex == graph.edges[1].side[0].vertex);
    REQUIRE(graph.edges[0].side[0].vertex != graph.edges[2].side[0].vertex);
  }

  SECTION("both operands may be the same factor") {
    auto graph = graph_of({L"X{a1;a2} X{a2;a1}"}, {});
    REQUIRE(graph.edges.size() == 1);
    REQUIRE(graph.edges[0].side[0].vertex == graph.edges[0].side[1].vertex);
  }

  SECTION("single tensors have no edge") {
    auto graph = graph_of({L"A{i1;i2}", L"2 B{i1;i2}"}, {L"i_1", L"i_2"});
    REQUIRE(graph.edges.empty());
  }
}
