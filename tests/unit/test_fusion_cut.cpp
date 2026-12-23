#include <catch2/catch_test_macros.hpp>

#include <SeQuant/core/optimize/fusion/cut.hpp>

#include <algorithm>
#include <map>
#include <random>
#include <vector>

using sequant::opt::detail::cost_t;
using namespace sequant::opt::fusion;

namespace {

/// @returns the cost of fusing edge e on side[e] (-1: not at all)
cost_t cost_of(const std::vector<cost_t> &vertex_cost,
               const std::vector<CutEdge> &edges,
               const std::vector<int> &side) {
  cost_t total{0};
  std::map<std::size_t, bool> open;
  for (std::size_t e = 0; e < edges.size(); ++e) {
    if (side[e] < 0) {
      total += edges[e].alone;
      continue;
    }
    total += edges[e].summand[side[e]];
    open[edges[e].vertex[side[e]]] = true;
  }
  for (const auto &[v, _] : open) total += vertex_cost[v];
  return total;
}

/// the optimum over all assignments of the edges
cost_t exhaustive(const std::vector<cost_t> &vertex_cost,
                  const std::vector<CutEdge> &edges) {
  std::vector<int> side(edges.size(), -1);
  cost_t best = cost_of(vertex_cost, edges, side);
  while (true) {
    std::size_t e = 0;
    while (e < side.size() && side[e] == 1) side[e++] = -1;
    if (e == side.size()) return best;
    ++side[e];
    best = std::min(best, cost_of(vertex_cost, edges, side));
  }
}

}  // namespace

TEST_CASE("fusion_cut", "[optimize][fusion]") {
  std::mt19937 rng(2026);
  auto pick = [&rng](int lo, int hi) {
    return std::uniform_int_distribution<int>(lo, hi)(rng);
  };

  SECTION("a factor common to two terms is taken out") {
    const std::vector<cost_t> vertex_cost(3, cost_t{10});
    const std::vector<CutEdge> edges{
        {.vertex = {0, 1}, .alone = 10, .summand = {1, 1}},
        {.vertex = {0, 2}, .alone = 10, .summand = {1, 1}}};
    const CutResult result = choose_fusions(vertex_cost, edges);
    REQUIRE(result.side == std::vector<int>{0, 0});
    REQUIRE(result.inexact_components == 0);
  }

  SECTION("random graphs against exhaustive search") {
    for (bool bipartite : {true, false}) {
      for (int trial = 0; trial < 3000; ++trial) {
        const int left = pick(1, 4), right = pick(1, 4);
        std::vector<cost_t> vertex_cost;
        for (int v = 0; v < left + right; ++v)
          vertex_cost.emplace_back(pick(1, 12));
        std::vector<CutEdge> edges;
        for (int e = pick(1, 7); e > 0; --e) {
          const std::size_t u =
              pick(0, bipartite ? left - 1 : left + right - 1);
          const std::size_t v =
              bipartite ? left + pick(0, right - 1) : pick(0, left + right - 1);
          // loops also occur in bipartite graphs
          const std::size_t end = pick(0, 9) == 0 ? u : v;
          const cost_t alone =
              std::min(vertex_cost[u], vertex_cost[end]) - cost_t{pick(0, 1)};
          edges.push_back({.vertex = {u, end},
                           .alone = alone,
                           .summand = {pick(0, 15), pick(0, 15)}});
        }
        const CutResult result = choose_fusions(vertex_cost, edges);
        CAPTURE(bipartite, trial);
        REQUIRE(result.inexact_components == 0);
        REQUIRE(cost_of(vertex_cost, edges, result.side) ==
                exhaustive(vertex_cost, edges));
      }
    }
  }

  SECTION("large graphs that are not bipartite are bounded from above") {
    const std::size_t n = 41;  // an odd ring
    const std::vector<cost_t> vertex_cost(n, cost_t{10});
    std::vector<CutEdge> edges;
    for (std::size_t v = 0; v < n; ++v)
      edges.push_back(
          {.vertex = {v, (v + 1) % n}, .alone = 10, .summand = {1, 1}});
    const CutResult result = choose_fusions(vertex_cost, edges);
    REQUIRE(result.inexact_components == 1);
    REQUIRE(cost_of(vertex_cost, edges, result.side) <
            cost_t{10} * cost_t{static_cast<int>(n)});
  }
}
