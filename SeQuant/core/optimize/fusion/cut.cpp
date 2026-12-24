#include <SeQuant/core/optimize/fusion/cut.hpp>

#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/macros.hpp>

#include <algorithm>
#include <cstdint>
#include <limits>
#include <optional>

// Opening a vertex (taking its factor out) is a binary variable. An edge costs
// alone, summand[0], summand[1] or the smaller of the latter two, depending on
// which of its vertices are open. With summand <= alone, and one part of a
// bipartite graph complemented, this is submodular, hence a minimum s-t cut:
// J.-C. Picard, H. D. Ratliff, Networks 5, 357 (1975),
// doi:10.1002/net.3230050405; V. Kolmogorov, R. Zabih, IEEE TPAMI 26, 147
// (2004), doi:10.1109/TPAMI.2004.1262177

namespace sequant::opt::fusion {

namespace {

using detail::cost_t;

constexpr std::size_t none = std::numeric_limits<std::size_t>::max();

/// Components that are not bipartite are solved by enumeration up to this many
/// vertices
constexpr std::size_t max_enumerated = 16;

/// Maximum flow after E. A. Dinic, Soviet Math. Dokl. 11, 1277 (1970)
class MaxFlow {
 public:
  explicit MaxFlow(std::size_t n) : arcs_(n) {}

  void add(std::size_t from, std::size_t to, cost_t capacity) {
    if (capacity == cost_t{0}) return;
    arcs_[from].push_back({to, arcs_[to].size(), capacity});
    arcs_[to].push_back({from, arcs_[from].size() - 1, cost_t{0}});
  }

  void run(std::size_t source, std::size_t sink) {
    while (layer(source), level_[sink] != none) {
      next_.assign(arcs_.size(), 0);
      while (augment(source, sink)) {
      }
    }
    layer(source);
  }

  /// @returns whether @p v is on the source side of the minimum cut with the
  /// smallest source side
  bool on_source_side(std::size_t v) const { return level_[v] != none; }

  /// @returns per vertex whether @p sink can be reached from it, i.e. whether
  /// it is on the sink side of the minimum cut with the largest source side
  std::vector<char> reaching(std::size_t sink) const {
    std::vector<char> result(arcs_.size(), 0);
    result[sink] = 1;
    std::vector<std::size_t> queue{sink};
    for (std::size_t i = 0; i < queue.size(); ++i) {
      for (const Arc &a : arcs_[queue[i]]) {
        // the reverse of this arc leads from a.to to queue[i]
        if (!result[a.to] && arcs_[a.to][a.reverse].capacity != cost_t{0}) {
          result[a.to] = 1;
          queue.push_back(a.to);
        }
      }
    }
    return result;
  }

 private:
  struct Arc {
    std::size_t to, reverse;
    cost_t capacity;
  };

  /// distances from the source in the residual graph
  void layer(std::size_t source) {
    level_.assign(arcs_.size(), none);
    level_[source] = 0;
    std::vector<std::size_t> queue{source};
    for (std::size_t i = 0; i < queue.size(); ++i) {
      for (const Arc &a : arcs_[queue[i]]) {
        if (a.capacity != cost_t{0} && level_[a.to] == none) {
          level_[a.to] = level_[queue[i]] + 1;
          queue.push_back(a.to);
        }
      }
    }
  }

  /// augments along one shortest path, found without recursion: paths can be
  /// as long as the graph is large
  bool augment(std::size_t source, std::size_t sink) {
    std::vector<std::size_t> path{source};
    while (!path.empty()) {
      const std::size_t v = path.back();
      if (v == sink) {
        std::optional<cost_t> flow;
        for (std::size_t i = 0; i + 1 < path.size(); ++i) {
          const cost_t c = arcs_[path[i]][next_[path[i]]].capacity;
          if (!flow || c < *flow) flow = c;
        }
        for (std::size_t i = 0; i + 1 < path.size(); ++i) {
          Arc &a = arcs_[path[i]][next_[path[i]]];
          a.capacity -= *flow;
          arcs_[a.to][a.reverse].capacity += *flow;
        }
        return true;
      }
      bool advanced = false;
      for (std::size_t &i = next_[v]; i < arcs_[v].size(); ++i) {
        const Arc &a = arcs_[v][i];
        if (a.capacity != cost_t{0} && level_[a.to] == level_[v] + 1) {
          path.push_back(a.to);
          advanced = true;
          break;
        }
      }
      if (advanced) continue;
      level_[v] = none;  // dead end
      path.pop_back();
      if (!path.empty()) ++next_[path.back()];
    }
    return false;
  }

  std::vector<std::vector<Arc>> arcs_;
  std::vector<std::size_t> level_, next_;
};

/// A connected component, with vertices numbered from 0
struct Component {
  std::vector<std::size_t> vertices;  // global ids
  std::vector<std::size_t> edges;     // global ids
  std::vector<int> part;              // 0 or 1 if bipartite
  bool bipartite = true;
};

class Solver {
 public:
  Solver(std::span<const cost_t> vertex_cost, std::span<const CutEdge> edges)
      : vertex_cost_(vertex_cost),
        edges_(edges),
        local_(vertex_cost.size(), none),
        open_(vertex_cost.size(), 0),
        incident_(vertex_cost.size()) {
    for (std::size_t e = 0; e < edges.size(); ++e) {
      for ([[maybe_unused]] std::size_t v : edges[e].vertex)
        SEQUANT_ASSERT(edges[e].alone <= vertex_cost[v]);
      incident_[edges[e].vertex[0]].push_back(e);
      if (edges[e].vertex[1] != edges[e].vertex[0])
        incident_[edges[e].vertex[1]].push_back(e);
    }
  }

  CutResult run(bool with_alternatives) {
    CutResult result;
    result.side.assign(edges_.size(), -1);
    result.component.assign(edges_.size(), 0);
    if (with_alternatives)
      result.alternatives.assign(3, std::vector<int>(edges_.size(), -1));
    for (std::size_t v = 0; v < vertex_cost_.size(); ++v) {
      if (local_[v] != none || incident_[v].empty()) continue;
      const Component c = component(v);
      for (std::size_t id : c.edges)
        result.component[id] = result.num_components;
      ++result.num_components;
      if (c.bipartite) {
        std::vector<char> largest = cut(c);
        if (with_alternatives) {
          assign(c, result.side);
          for (std::size_t a = 0; a < result.alternatives.size(); ++a) {
            for (std::size_t i = 0; i < c.vertices.size(); ++i)
              open_[c.vertices[i]] =
                  a == 0 ? largest[i] : c.part[i] == static_cast<int>(a - 1);
            assign(c, result.alternatives[a]);
          }
          continue;
        }
      } else {
        if (c.vertices.size() <= max_enumerated)
          enumerate(c);
        else {
          greedy(c);
          ++result.inexact_components;
        }
      }
      assign(c, result.side);
    }
    return result;
  }

 private:
  /// the cost of using the summand side @p s of an edge, never more than
  /// leaving the edge alone
  cost_t summand(const CutEdge &e, std::size_t s) const {
    return std::min(e.summand[s], e.alone);
  }

  cost_t edge_cost(const CutEdge &e) const {
    const bool first = open_[e.vertex[0]], second = open_[e.vertex[1]];
    if (first && second) return std::min(summand(e, 0), summand(e, 1));
    if (first) return summand(e, 0);
    if (second) return summand(e, 1);
    return e.alone;
  }

  cost_t total(const Component &c) const {
    cost_t result{0};
    for (std::size_t v : c.vertices)
      if (open_[v]) result += vertex_cost_[v];
    for (std::size_t e : c.edges) result += edge_cost(edges_[e]);
    return result;
  }

  Component component(std::size_t root) {
    Component c;
    local_[root] = 0;
    c.vertices.push_back(root);
    c.part.push_back(0);
    std::vector<char> seen_edge;
    for (std::size_t i = 0; i < c.vertices.size(); ++i) {
      const std::size_t v = c.vertices[i];
      for (std::size_t e : incident_[v]) {
        const auto &ends = edges_[e].vertex;
        const std::size_t other = ends[0] == v ? ends[1] : ends[0];
        // an edge is listed once, by its first end (or, if a loop, only end)
        if (ends[0] == v) c.edges.push_back(e);
        if (other == v) continue;
        if (local_[other] == none) {
          local_[other] = c.vertices.size();
          c.vertices.push_back(other);
          c.part.push_back(1 - c.part[i]);
        } else if (c.part[local_[other]] == c.part[i]) {
          c.bipartite = false;
        }
      }
    }
    return c;
  }

  /// The vertices of part 0 are open on the sink side of the cut, those of
  /// part 1 on the source side. A loop only involves one variable.
  /// @returns the open vertices of the minimum cut with the largest source
  /// side, those of the smallest one being left in open_
  std::vector<char> cut(const Component &c) {
    const std::size_t n = c.vertices.size(), source = n, sink = n + 1;
    MaxFlow flow(n + 2);
    for (std::size_t i = 0; i < n; ++i) {
      const cost_t cost = vertex_cost_[c.vertices[i]];
      if (c.part[i] == 0)
        flow.add(source, i, cost);
      else
        flow.add(i, sink, cost);
    }
    for (std::size_t id : c.edges) {
      const CutEdge &e = edges_[id];
      std::size_t u = local_[e.vertex[0]], v = local_[e.vertex[1]];
      if (u == v) {
        const cost_t open = std::min(summand(e, 0), summand(e, 1));
        if (c.part[u] == 0)
          flow.add(u, sink, e.alone - open);
        else
          flow.add(source, u, e.alone - open);
        continue;
      }
      cost_t p = summand(e, 0), q = summand(e, 1);
      if (c.part[u] != 0) {
        std::swap(u, v);
        std::swap(p, q);
      }
      // u is in part 0, v in part 1
      if (p <= q)
        flow.add(u, sink, q - p);
      else
        flow.add(source, v, p - q);
      flow.add(u, v, e.alone - std::max(p, q));
    }
    flow.run(source, sink);
    const std::vector<char> sink_side = flow.reaching(sink);
    std::vector<char> largest(n);
    for (std::size_t i = 0; i < n; ++i) {
      open_[c.vertices[i]] = flow.on_source_side(i) == (c.part[i] == 1);
      largest[i] = !sink_side[i] == (c.part[i] == 1);
    }
    return largest;
  }

  void enumerate(const Component &c) {
    std::uint32_t best_mask = 0;
    std::optional<cost_t> best;
    for (std::uint32_t mask = 0; mask < (1u << c.vertices.size()); ++mask) {
      for (std::size_t i = 0; i < c.vertices.size(); ++i)
        open_[c.vertices[i]] = (mask >> i) & 1;
      const cost_t cost = total(c);
      if (!best || cost < *best) {
        best = cost;
        best_mask = mask;
      }
    }
    for (std::size_t i = 0; i < c.vertices.size(); ++i)
      open_[c.vertices[i]] = (best_mask >> i) & 1;
  }

  /// opens the vertex that gains the most until none gains
  void greedy(const Component &c) {
    auto around = [&](std::size_t v) {
      cost_t cost = open_[v] ? vertex_cost_[v] : cost_t{0};
      for (std::size_t e : incident_[v]) cost += edge_cost(edges_[e]);
      return cost;
    };
    auto gain = [&](std::size_t v) {
      const cost_t closed = around(v);
      open_[v] = 1;
      const cost_t open = around(v);
      open_[v] = 0;
      return open < closed ? closed - open : cost_t{0};
    };
    // gains only shrink as other vertices open, so a stale queue entry is an
    // upper bound
    std::vector<std::pair<cost_t, std::size_t>> queue;
    for (std::size_t v : c.vertices) queue.emplace_back(gain(v), v);
    std::ranges::make_heap(queue);
    while (!queue.empty()) {
      std::ranges::pop_heap(queue);
      const std::size_t v = queue.back().second;
      queue.pop_back();
      const cost_t now = gain(v);
      if (now == cost_t{0}) continue;
      if (!queue.empty() && now < queue.front().first) {
        queue.emplace_back(now, v);
        std::ranges::push_heap(queue);
        continue;
      }
      open_[v] = 1;
    }
  }

  /// turns the open vertices into sides of edges, dropping vertices that would
  /// get a single edge
  void assign(const Component &c, std::vector<int> &side) {
    std::vector<std::size_t> size(c.vertices.size(), 0);
    auto pick = [&](std::size_t id) {
      const CutEdge &e = edges_[id];
      const bool first = open_[e.vertex[0]], second = open_[e.vertex[1]];
      int s = first ? 0 : second ? 1 : -1;
      if (first && second) s = summand(e, 1) < summand(e, 0) ? 1 : 0;
      // the cut clamps a summand cost to that of the term on its own
      return s >= 0 && e.summand[s] <= e.alone ? s : -1;
    };
    for (bool changed = true; changed;) {
      changed = false;
      std::ranges::fill(size, 0);
      for (std::size_t id : c.edges) {
        side[id] = pick(id);
        if (side[id] >= 0) ++size[local_[edges_[id].vertex[side[id]]]];
      }
      for (std::size_t i = 0; i < c.vertices.size(); ++i) {
        if (size[i] == 1) {
          open_[c.vertices[i]] = 0;
          changed = true;
        }
      }
    }
  }

  std::span<const cost_t> vertex_cost_;
  std::span<const CutEdge> edges_;
  std::vector<std::size_t> local_;
  std::vector<char> open_;
  std::vector<std::vector<std::size_t>> incident_;
};

}  // namespace

CutResult choose_fusions(std::span<const cost_t> vertex_cost,
                         std::span<const CutEdge> edges,
                         bool with_alternatives) {
  return Solver(vertex_cost, edges).run(with_alternatives);
}

}  // namespace sequant::opt::fusion
