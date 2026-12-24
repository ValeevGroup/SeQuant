#include <SeQuant/core/optimize/fusion.hpp>

#include <SeQuant/core/optimize/cost_model.hpp>
#include <SeQuant/core/optimize/fusion/cut.hpp>
#include <SeQuant/core/optimize/fusion/graph.hpp>
#include <SeQuant/core/optimize/fusion/sum_pool.hpp>
#include <SeQuant/core/optimize/single_term_detail.hpp>
#include <SeQuant/core/optimize/sum_cost.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/expr.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <SeQuant/core/utility/macros.hpp>

#include <algorithm>
#include <map>
#include <numeric>
#include <set>
#include <utility>
#include <vector>

namespace sequant::opt {

namespace {

using detail::cost_t;
using fusion::fresh_names;
using fusion::indices_of;
using IndexMap = container::map<Index, Index>;

/// Squares are only looked for among this many factors: checking one takes a
/// quadratic number of products
constexpr std::size_t max_square_factors = 16;

using NodePtr = std::shared_ptr<const fusion::Node>;

/// @returns @p node with its indices replaced according to @p map
NodePtr renamed(const fusion::Node &node, const IndexMap &map) {
  if (node.left)
    return fusion::make_node(renamed(*node.left, map),
                             renamed(*node.right, map));
  ExprPtr tensor = node.tensors.front()->clone();
  tensor->as<Tensor>().transform_indices(map);
  return fusion::make_node(tensor);
}

/// The operand of the root of @p term on side @p side
const NodePtr &operand(const fusion::Term &term, int side) {
  return side == 0 ? term.root->left : term.root->right;
}

/// A term taken out of which is its operand on side `side`
struct Member {
  const fusion::Edge *edge;
  int side;
};

/// @returns the other operand of @p member, renamed to go with the factor of
/// @p rep
NodePtr residual_of(const Member &member, const Member &rep,
                    const std::vector<fusion::Term> &terms,
                    const IndexSet &externals) {
  const fusion::Occurrence &mine = member.edge->side[member.side];
  const fusion::Occurrence &theirs = rep.edge->side[rep.side];
  const fusion::Node &residual =
      *operand(terms[member.edge->term], 1 - member.side);
  return renamed(
      residual,
      fusion::residual_renaming(
          mine, theirs, residual.tensors,
          operand(terms[rep.edge->term], rep.side)->tensors, externals));
}

/// The terms of a sum, fused as far as it pays off
struct Solved {
  std::vector<fusion::Term> terms;
  /// parallel to terms: the summand the term is, if it is one of the input
  std::vector<ExprPtr> originals;
  bool fused = false;
  /// the number of factors taken out, of terms they were taken out of, and
  /// what that changes the cost by
  std::size_t groups = 0, terms_fused = 0;
  double change = 0;
};

class Fuser {
 public:
  Fuser(container::set<Index> externals, const FusionOptions &options,
        FusionStats &stats)
      : externals_(std::move(externals)),
        options_(options),
        stats_(stats),
        extent_(options.idx_to_extent ? options.idx_to_extent
                                      : [](const Index &idx) -> std::size_t {
          return idx.basis().extent();
        }),
        sums_(colored(externals_)) {}

  /// @returns the fused sum, or null if nothing pays off
  ExprPtr run(const Sum &sum) {
    Solved input;
    for (const ExprPtr &summand : sum.summands()) {
      input.terms.push_back(fusion::make_term(summand));
      input.originals.push_back(summand);
    }
    for (const fusion::Term &term : input.terms) {
      if (term.root)
        stats_.cost_before += tree_cost(*term.root, *term.root, externals_);
    }
    stats_.cost_after = stats_.cost_before;
    const Solved result =
        solve(std::move(input), externals_, options_.lookahead,
              /*top_level=*/true);
    if (!result.fused) return nullptr;
    count(result);
    IndexSet taken;
    return express(result, taken);
  }

 private:
  static fusion::IndexColors colored(const container::set<Index> &indices) {
    fusion::IndexColors colors;
    for (const Index &idx : indices) colors.emplace(idx, colors.size() + 1);
    return colors;
  }

  void count(const Solved &sum) {
    stats_.groups += sum.groups;
    stats_.terms_fused += sum.terms_fused;
    stats_.cost_after += sum.change;
  }

  /// fuses the terms of one sum over and over until nothing is gained: taking
  /// out a factor forms sums, which can be factors again
  Solved solve(Solved sum, const container::set<Index> &externals,
               std::size_t lookahead, bool top_level) {
    for (bool first = true;
         round(sum, externals, lookahead, top_level && first); first = false) {
    }
    return sum;
  }

  /// the summands of a sum of the pool, fused. A choice is priced with the
  /// result that is written out, hence with the full look-ahead.
  const Solved &solved(const fusion::SumPool::Entry &entry) {
    auto it = solved_.find(&entry);
    if (it == solved_.end()) {
      Solved summands;
      summands.terms = entry.summands;
      summands.originals.resize(entry.summands.size());
      summands =
          solve(std::move(summands),
                container::set<Index>(entry.slots.begin(), entry.slots.end()),
                options_.lookahead, false);
      it = solved_.emplace(&entry, std::move(summands)).first;
    }
    return it->second;
  }

  /// adds the sums that @p node uses to @p result
  void sums_of(const fusion::Node &node,
               std::set<const fusion::SumPool::Entry *> &result) const {
    if (node.left) {
      sums_of(*node.left, result);
      sums_of(*node.right, result);
    } else if (const auto *entry =
                   sums_.find(node.tensors.front()->as<Tensor>())) {
      result.insert(entry);
    }
  }

  /// @returns what fusing changes the cost of @p sum by, including what can be
  /// fused within the sums it uses, directly or within another one, each
  /// counted once
  double value(const Solved &sum) {
    std::set<const fusion::SumPool::Entry *> used;
    for (const fusion::Term &term : sum.terms)
      if (term.root) sums_of(*term.root, used);
    double result = sum.change;
    std::vector<const fusion::SumPool::Entry *> queue(used.begin(), used.end());
    for (std::size_t i = 0; i < queue.size(); ++i) {
      const Solved &summands = solved(*queue[i]);
      result += summands.change;
      std::set<const fusion::SumPool::Entry *> inner;
      for (const fusion::Term &term : summands.terms)
        if (term.root) sums_of(*term.root, inner);
      for (const fusion::SumPool::Entry *entry : inner)
        if (used.insert(entry).second) queue.push_back(entry);
    }
    return result;
  }

  /// @returns the cost of the contraction forming @p node, a value of @p term
  cost_t contraction_cost(const fusion::Node &node, const fusion::Node &term,
                          const container::set<Index> &externals) {
    // open in a value: external, or also on a tensor outside of it
    auto open = [&](const fusion::Node &value) {
      container::svector<Index> result;
      for (const Index &idx : indices_of(value.tensors)) {
        auto uses = [&idx](const ExprPtr &t) {
          return indices_of({t}).contains(idx);
        };
        if (externals.contains(idx) ||
            std::ranges::count_if(term.tensors, uses) >
                std::ranges::count_if(value.tensors, uses))
          result.push_back(idx);
      }
      return result;
    };
    const auto left = open(*node.left);
    const auto right = open(*node.right);
    auto both = left;
    both.insert(both.end(), right.begin(), right.end());
    return weighted(
        detail::roofline_op_cost_as<cost_t>(
            volume(both), volume(left) + volume(right) + volume(open(node)),
            options_.roofline),
        is_volatile(node));
  }

  /// whether @p node depends on a volatile tensor, directly or through a sum
  bool is_volatile(const fusion::Node &node) {
    if (!options_.is_volatile_leaf) return false;
    for (const ExprPtr &expr : node.tensors) {
      const auto &tensor = expr->as<Tensor>();
      const fusion::SumPool::Entry *entry = sums_.find(tensor);
      if (!entry) {
        if (options_.is_volatile_leaf(tensor)) return true;
        continue;
      }
      auto it = volatile_.find(entry);
      if (it == volatile_.end())
        it = volatile_
                 .emplace(entry, std::ranges::any_of(
                                     entry->summands,
                                     [this](const fusion::Term &summand) {
                                       return is_volatile(*summand.root);
                                     }))
                 .first;
      if (it->second) return true;
    }
    return false;
  }

  cost_t weighted(const cost_t &cost, bool is_volatile_value) const {
    if (!is_volatile_value || options_.volatile_weight == 1) return cost;
    return detail::cost_scaled<cost_t>(cost, options_.volatile_weight);
  }

  /// what forming the sum @p entry costs, @p summed being its summands as
  /// products and @p size its number of elements
  cost_t sum_price(const fusion::SumPool::Entry &entry, const cost_t &size,
                   const std::vector<ExprPtr> &summed) {
    const bool volatile_sum = std::ranges::any_of(
        entry.summands, [this](const fusion::Term &summand) {
          return is_volatile(*summand.root);
        });
    return weighted(detail::sum_cost(size, summed, options_.roofline),
                    volatile_sum);
  }

  /// @returns the cost of all contractions of @p node, a value of @p term
  double tree_cost(const fusion::Node &node, const fusion::Node &term,
                   const container::set<Index> &externals) {
    if (!node.left) return 0;
    const cost_t cost = contraction_cost(node, term, externals);
    return (cost.is_representable() ? cost.convert_to<double>() : 0.) +
           tree_cost(*node.left, term, externals) +
           tree_cost(*node.right, term, externals);
  }

  /// the factors to take out of a sum: per factor the terms to fuse on it
  using Groups = std::map<std::size_t, std::vector<Member>>;

  static Groups groups_of(const std::vector<int> &side,
                          const std::vector<std::size_t> &edges,
                          const std::vector<fusion::CutEdge> &cuts,
                          const std::vector<const fusion::Edge *> &origin) {
    Groups groups;
    for (std::size_t e : edges) {
      if (side[e] >= 0)
        groups[cuts[e].vertex[side[e]]].push_back({origin[e], side[e]});
    }
    return groups;
  }

  /// takes out the factors that pay off
  /// @returns false if there is none
  bool round(Solved &sum, const container::set<Index> &externals,
             std::size_t lookahead, bool top_level) {
    fusion::FusionGraph graph = fusion::make_fusion_graph(sum.terms, externals);
    // first, as the other choices would take a square apart
    const bool squared = take_squares(sum, externals, graph);
    if (squared) graph = fusion::make_fusion_graph(sum.terms, externals);

    // A vertex is a common factor of terms with residuals that are all
    // volatile or all not.
    std::map<std::pair<std::size_t, bool>, std::size_t> vertices;
    std::vector<cost_t> vertex_cost;
    std::vector<fusion::CutEdge> edges;
    std::vector<const fusion::Edge *> origin;
    for (const fusion::Edge &edge : graph.edges) {
      const fusion::Node &root = *sum.terms[edge.term].root;
      const cost_t alone = contraction_cost(root, root, externals);
      if (!alone.is_representable()) continue;
      fusion::CutEdge cut{.vertex = {}, .alone = alone, .summand = {}};
      for (int s = 0; s < 2; ++s) {
        const fusion::Node &residual = *operand(sum.terms[edge.term], 1 - s);
        const bool volatile_residual = is_volatile(residual);
        cut.vertex[s] =
            vertices
                .try_emplace({edge.side[s].vertex, volatile_residual},
                             vertices.size())
                .first->second;
        // a bare tensor is loaded once however often it is added
        const std::size_t tensors = residual.left ? 1 : 0;
        cut.summand[s] =
            weighted(detail::sum_cost(volume(edge.side[1 - s].slots), 1,
                                      tensors, options_.roofline),
                     volatile_residual);
        vertex_cost.resize(vertices.size(), cost_t{0});
        vertex_cost[cut.vertex[s]] = alone;
      }
      edges.push_back(cut);
      origin.push_back(&edge);
    }

    const fusion::CutResult choice =
        fusion::choose_fusions(vertex_cost, edges, lookahead > 0);
    if (top_level) stats_.inexact_components = choice.inexact_components;

    if (lookahead > 0)
      return look_ahead(sum, externals, lookahead, choice, edges, origin) ||
             squared;

    std::vector<std::size_t> all(edges.size());
    std::iota(all.begin(), all.end(), std::size_t{0});
    return apply(sum, groups_of(choice.side, all, edges, origin), externals,
                 /*only_profitable=*/true) ||
           squared;
  }

  /// replaces every connected component of the graph that is the square of a
  /// sum, `X X + 2 X Y + Y Y -> (X + Y)(X + Y)`, by that. This splits the
  /// cross terms between the two factors, which the distributive law alone does
  /// not do.
  /// @returns false if there is none
  bool take_squares(Solved &sum, const container::set<Index> &externals,
                    const fusion::FusionGraph &graph) {
    // a square has a term X X for each of its factors X
    std::vector<char> has_square_term(graph.num_vertices, 0);
    bool any_loop = false;
    for (const fusion::Edge &edge : graph.edges)
      if (edge.side[0].vertex == edge.side[1].vertex)
        any_loop = has_square_term[edge.side[0].vertex] = 1;
    if (!any_loop) return false;

    std::vector<std::size_t> parent(graph.num_vertices);
    std::iota(parent.begin(), parent.end(), std::size_t{0});
    auto find = [&parent](std::size_t v) {
      while (parent[v] != v) v = parent[v] = parent[parent[v]];
      return v;
    };
    for (const fusion::Edge &edge : graph.edges)
      parent[find(edge.side[0].vertex)] = find(edge.side[1].vertex);
    std::map<std::size_t, std::vector<const fusion::Edge *>> components;
    for (const fusion::Edge &edge : graph.edges)
      components[find(edge.side[0].vertex)].push_back(&edge);

    std::vector<std::optional<fusion::Term>> fused(sum.terms.size());
    std::vector<char> gone(sum.terms.size(), 0);
    bool any = false;
    for (const auto &[root, edges] : components) {
      // one term X X per factor
      std::map<std::size_t, const fusion::Edge *> diagonal;
      bool possible = true;
      for (const fusion::Edge *edge : edges) {
        const fusion::Term &term = sum.terms[edge->term];
        possible &= term.scalars.empty() && !term.symmetrizer &&
                    has_square_term[edge->side[0].vertex] &&
                    has_square_term[edge->side[1].vertex];
        if (edge->side[0].vertex == edge->side[1].vertex)
          possible &= diagonal.emplace(edge->side[0].vertex, edge).second;
      }
      const std::size_t n = diagonal.size();
      if (!possible || n < 2 || n > max_square_factors ||
          edges.size() < n * (n + 1) / 2)
        continue;
      if (take_square(sum.terms, sum, externals, edges, diagonal, fused, gone))
        any = true;
    }
    if (any) replace(sum, fused, gone);
    return any;
  }

  /// @param edges the terms of one component of the fusion graph
  /// @param diagonal per factor X the term X X
  bool take_square(const std::vector<fusion::Term> &terms, Solved &solved_sum,
                   const container::set<Index> &externals,
                   const std::vector<const fusion::Edge *> &edges,
                   const std::map<std::size_t, const fusion::Edge *> &diagonal,
                   std::vector<std::optional<fusion::Term>> &fused,
                   std::vector<char> &gone) {
    // With X the first factor, lambda S S' has lambda X X and 2 lambda X b Y
    // for every other factor Y, so that S is read off the terms of X: they
    // share a factor, whose slots thereby correspond. Whether the other terms
    // fit is checked by expanding.
    const auto &[vertex, first] = *diagonal.begin();
    const Constant::scalar_type lambda = terms[first->term].coefficient;
    if (lambda == Constant::scalar_type{0}) return false;

    const Member rep{first, 0};
    const IndexSet open(externals.begin(), externals.end());
    std::vector<fusion::Term> summands;
    std::set<std::size_t> found;
    for (const fusion::Edge *edge : edges) {
      const int side = edge->side[0].vertex == vertex ? 0 : 1;
      if (edge->side[side].vertex != vertex) continue;
      const fusion::Term &term = terms[edge->term];
      fusion::Term summand;
      summand.coefficient =
          term.coefficient *
          static_cast<int>(edge->side[side].phase * first->side[0].phase);
      if (edge != first)
        summand.coefficient =
            summand.coefficient / (Constant::scalar_type{2} * lambda);
      else
        summand.coefficient = 1;
      summand.root = residual_of({edge, side}, rep, terms, open);
      summands.push_back(std::move(summand));
      found.insert(edge->side[1 - side].vertex);
    }
    if (found.size() != diagonal.size()) return false;

    // S has the open indices of the right factor of the first term, the other
    // copy those of the left one
    const fusion::Occurrence &left = first->side[0], &right = first->side[1];
    SEQUANT_ASSERT(left.slots.size() == right.slots.size());
    IndexMap to_left;
    for (std::size_t i = 0; i < left.slots.size(); ++i)
      if (left.slots[i] != right.slots[i])
        to_left.emplace(right.slots[i], left.slots[i]);

    if (!is_square(terms, edges, summands, to_left, left.slots, lambda))
      return false;

    const auto sum = sums_.intern(std::move(summands), right.slots);
    if (!sum) return false;
    const auto *entry = sums_.find(sum->placeholder->as<Tensor>());
    SEQUANT_ASSERT(entry);
    std::vector<ExprPtr> summed;
    for (const fusion::Term &summand : entry->summands)
      summed.push_back(product_of(summand.root->tensors));
    const cost_t formed = sum_price(*entry, volume(right.slots), summed);

    ExprPtr other = sum->placeholder->clone();
    other->as<Tensor>().transform_indices(to_left);
    fusion::Term term;
    term.coefficient = lambda * sum->scale * sum->scale;
    term.root = fusion::make_node(fusion::make_node(other),
                                  fusion::make_node(sum->placeholder));

    double separate = 0;
    for (const fusion::Edge *edge : edges) {
      const fusion::Node &root = *terms[edge->term].root;
      separate +=
          contraction_cost(root, root, externals).template convert_to<double>();
    }
    const double change =
        (contraction_cost(*term.root, *term.root, externals) + formed)
            .template convert_to<double>() -
        separate;
    if (!(change < 0)) return false;

    formed_.try_emplace(entry, formed.convert_to<double>());
    ++solved_sum.groups;
    solved_sum.terms_fused += edges.size();
    solved_sum.change += change;
    for (const fusion::Edge *edge : edges) gone[edge->term] = 1;
    fused[first->term] = std::move(term);
    return true;
  }

  /// whether `scale S' S` expands to the terms of @p edges, S being the sum of
  /// @p summands and S' the same with its open indices renamed by @p to_other
  static bool is_square(const std::vector<fusion::Term> &terms,
                        const std::vector<const fusion::Edge *> &edges,
                        const std::vector<fusion::Term> &summands,
                        const IndexMap &to_other,
                        const container::svector<Index> &other_slots,
                        const Constant::scalar_type &scale) {
    IndexSet taken;
    for (const fusion::Term &summand : summands)
      for (const Index &idx : indices_of(summand.root->tensors))
        taken.insert(idx);

    ExprPtr difference = ex<Constant>(0);
    for (const fusion::Term &right : summands) {
      IndexMap map = to_other;
      IndexSet kept;
      for (const Index &idx : other_slots) kept.insert(idx);
      // the dummies of the copy, without the open indices under their old names
      IndexSet dummies = indices_of(right.root->tensors);
      for (const auto &[from, to] : to_other) dummies.erase(from);
      const IndexMap fresh = fresh_names(dummies, taken, kept);
      map.insert(fresh.begin(), fresh.end());
      const NodePtr renamed_right =
          renamed(*right.root, replace_proto_indices_of_images(map));
      for (const fusion::Term &left : summands) {
        auto tensors = left.root->tensors;
        tensors.insert(tensors.end(), renamed_right->tensors.begin(),
                       renamed_right->tensors.end());
        difference = difference + ex<Constant>(scale * left.coefficient *
                                               right.coefficient) *
                                      product_of(tensors);
      }
    }
    for (const fusion::Edge *edge : edges) {
      const fusion::Term &term = terms[edge->term];
      difference = difference - ex<Constant>(term.coefficient) *
                                    product_of(term.root->tensors);
    }
    try {
      expand(difference);
      simplify(difference);
    } catch (const Exception &) {
      // the copy does not go with the other factor: an index of a product
      // ends up in two bra or two ket slots
      return false;
    }
    return difference->is<Constant>() &&
           difference->as<Constant>().value() == Constant::scalar_type{0};
  }

  static ExprPtr product_of(const container::svector<ExprPtr> &tensors) {
    auto product = std::make_shared<Product>();
    for (const ExprPtr &t : tensors)
      product->append(1, t->clone(), Product::Flatten::No);
    return product;
  }

  /// puts the fused terms where the first of their members were
  static void replace(Solved &sum,
                      std::vector<std::optional<fusion::Term>> &fused,
                      const std::vector<char> &gone) {
    std::vector<fusion::Term> terms;
    std::vector<ExprPtr> originals;
    for (std::size_t t = 0; t < sum.terms.size(); ++t) {
      if (fused[t]) {
        terms.push_back(std::move(*fused[t]));
        originals.emplace_back();
      } else if (!gone[t]) {
        terms.push_back(std::move(sum.terms[t]));
        originals.push_back(std::move(sum.originals[t]));
      }
    }
    sum.terms = std::move(terms);
    sum.originals = std::move(originals);
    sum.fused = true;
  }

  /// picks for every connected component of the fusion graph the choice that
  /// is cheapest once the resulting terms and sums are fused as well
  bool look_ahead(Solved &sum, const container::set<Index> &externals,
                  std::size_t lookahead, const fusion::CutResult &choice,
                  const std::vector<fusion::CutEdge> &edges,
                  const std::vector<const fusion::Edge *> &origin) {
    std::vector<std::vector<std::size_t>> components(choice.num_components);
    for (std::size_t e = 0; e < edges.size(); ++e)
      components[choice.component[e]].push_back(e);

    // the terms that replace those of a component, where its first one was
    std::vector<std::optional<Solved>> replacement(sum.terms.size());
    std::vector<char> gone(sum.terms.size(), 0);
    bool any = false;
    // per edge of the current component its copy with local term numbers
    std::vector<const fusion::Edge *> local_origin(edges.size(), nullptr);
    for (const std::vector<std::size_t> &component : components) {
      // the terms of the component as a sum of their own
      std::vector<std::size_t> terms;
      for (std::size_t e : component) terms.push_back(origin[e]->term);
      std::ranges::sort(terms);
      Solved part;
      for (std::size_t t : terms) {
        part.terms.push_back(sum.terms[t]);
        part.originals.push_back(sum.originals[t]);
      }
      std::vector<fusion::Edge> local;
      local.reserve(component.size());
      for (std::size_t e : component) {
        local.push_back(*origin[e]);
        local.back().term =
            std::ranges::lower_bound(terms, origin[e]->term) - terms.begin();
        local_origin[e] = &local.back();
      }

      std::optional<Solved> best;
      double best_value = value(part);
      std::set<std::pair<bool, std::vector<int>>> tried;
      auto consider = [&](const std::vector<int> &side, bool only_profitable) {
        std::vector<int> sides;
        for (std::size_t e : component) sides.push_back(side[e]);
        if (!tried.emplace(only_profitable, std::move(sides)).second) return;
        Solved candidate = part;
        if (!apply(candidate, groups_of(side, component, edges, local_origin),
                   externals, only_profitable))
          return;
        candidate =
            solve(std::move(candidate), externals, lookahead - 1, false);
        const double v = value(candidate);
        if (v < best_value) {
          best_value = v;
          best = std::move(candidate);
        }
      };
      consider(choice.side, true);
      consider(choice.side, false);
      for (const std::vector<int> &side : choice.alternatives)
        consider(side, false);

      if (!best) continue;
      any = true;
      for (std::size_t t : terms) gone[t] = 1;
      replacement[terms.front()] = std::move(best);
    }
    if (!any) return false;

    Solved result;
    result.fused = true;
    result.groups = sum.groups;
    result.terms_fused = sum.terms_fused;
    result.change = sum.change;
    for (std::size_t t = 0; t < sum.terms.size(); ++t) {
      if (replacement[t]) {
        Solved &part = *replacement[t];
        result.groups += part.groups;
        result.terms_fused += part.terms_fused;
        result.change += part.change;
        std::ranges::move(part.terms, std::back_inserter(result.terms));
        std::ranges::move(part.originals, std::back_inserter(result.originals));
      } else if (!gone[t]) {
        result.terms.push_back(std::move(sum.terms[t]));
        result.originals.push_back(std::move(sum.originals[t]));
      }
    }
    sum = std::move(result);
    return true;
  }

  /// fuses the terms of @p sum as given by @p groups
  /// @returns false if nothing was fused
  bool apply(Solved &sum, const Groups &groups,
             const container::set<Index> &externals, bool only_profitable) {
    // the fused term goes where the first of its members was
    std::vector<std::optional<fusion::Term>> fused(sum.terms.size());
    std::vector<char> gone(sum.terms.size(), 0);
    bool any = false;
    for (const auto &[vertex, members] : groups) {
      // dropping the single members of a choice leaves groups of one
      if (members.size() < 2) continue;
      any |= fuse_group(members, sum, externals, fused, gone, only_profitable);
    }
    if (any) replace(sum, fused, gone);
    return any;
  }

  cost_t volume(const container::svector<Index> &indices) const {
    IndexSet set(indices.begin(), indices.end());
    return detail::inner_aware_volume<cost_t>(
        tot_indices<sequant::IndexSet>(set), extent_, options_.inner_pow);
  }

  /// replaces the members by the product of their common factor with the sum
  /// of their residuals
  bool fuse_group(const std::vector<Member> &members, Solved &solved_sum,
                  const container::set<Index> &externals,
                  std::vector<std::optional<fusion::Term>> &fused,
                  std::vector<char> &gone, bool only_profitable) {
    const std::vector<fusion::Term> &terms = solved_sum.terms;
    const Member &rep = members.front();
    const fusion::Term &first = terms[rep.edge->term];
    const fusion::Occurrence &factor = rep.edge->side[rep.side];
    const fusion::Occurrence &residual = rep.edge->side[1 - rep.side];
    const IndexSet open(externals.begin(), externals.end());

    std::vector<fusion::Term> summands;
    for (const Member &m : members) {
      const fusion::Term &term = terms[m.edge->term];
      // F_m = phase(m) C and F_rep = phase(rep) C for the canonical C
      const int phase = m.edge->side[m.side].phase * factor.phase;
      fusion::Term summand;
      summand.coefficient = term.coefficient * phase;
      summand.scalars = term.scalars;
      summand.root = residual_of(m, rep, terms, open);
      summands.push_back(std::move(summand));
    }

    // Price the sum as the pool holds it, equal summands added up: it then
    // costs the same however it came about, and is charged what sharing it
    // saves.
    const auto sum = sums_.intern(std::move(summands), residual.slots);
    cost_t formed{0};
    const fusion::SumPool::Entry *entry = nullptr;
    if (sum) {
      entry = sums_.find(sum->placeholder->as<Tensor>());
      SEQUANT_ASSERT(entry);
      std::vector<ExprPtr> summed;
      for (const fusion::Term &summand : entry->summands)
        summed.push_back(ex<Product>(summand.root->tensors.begin(),
                                     summand.root->tensors.end(),
                                     Product::Flatten::No));
      formed = sum_price(*entry, volume(residual.slots), summed);
    }

    const cost_t alone = contraction_cost(*first.root, *first.root, externals);
    const cost_t separate = alone * static_cast<cost_t>(members.size());
    // the fused contraction moves what the one of a single term does; summands
    // that cancel leave nothing to form or contract
    const cost_t together = sum ? alone + formed : cost_t{0};
    // the sums in the common factor are formed once instead of per member
    std::set<const fusion::SumPool::Entry *> shared;
    sums_of(*operand(first, rep.side), shared);
    double saved = 0;
    for (const fusion::SumPool::Entry *inner : shared)
      saved += formed_.at(inner) * static_cast<double>(members.size() - 1);
    const double change =
        together.convert_to<double>() - separate.convert_to<double>() - saved;
    if (only_profitable && !(change < 0)) return false;

    if (entry) formed_.try_emplace(entry, formed.convert_to<double>());
    ++solved_sum.groups;
    solved_sum.terms_fused += members.size();
    solved_sum.change += change;

    for (const Member &m : members) gone[m.edge->term] = 1;
    if (!sum) return true;  // the summands cancel

    if (const auto *entry = sums_.find(sum->placeholder->as<Tensor>()))
      formed_.try_emplace(entry, formed.convert_to<double>());

    const NodePtr &common = operand(first, rep.side);
    const NodePtr total = fusion::make_node(sum->placeholder);
    fusion::Term term;
    term.coefficient = sum->scale;
    term.symmetrizer = first.symmetrizer;
    term.root = rep.side == 0 ? fusion::make_node(common, total)
                              : fusion::make_node(total, common);
    fused[rep.edge->term] = std::move(term);
    return true;
  }

  /// @returns the sum of the terms
  /// @param taken indices that dummies of the sums among the factors must
  /// avoid; those used in the result are added
  ExprPtr express(const Solved &sum, IndexSet &taken) {
    std::vector<ExprPtr> summands;
    IndexSet all = taken;
    for (std::size_t t = 0; t < sum.terms.size(); ++t) {
      if (sum.originals[t]) {
        summands.push_back(sum.originals[t]);
        continue;
      }
      const fusion::Term &term = sum.terms[t];
      // summands may share dummies, the factors of one may not
      IndexSet used = taken;
      for (const Index &idx : indices_of(term.root->tensors)) used.insert(idx);
      auto product = std::make_shared<Product>();
      product->scale(term.coefficient);
      for (const ExprPtr &scalar : term.scalars)
        product->append(1, scalar, Product::Flatten::No);
      if (term.symmetrizer)
        product->append(1, term.symmetrizer->clone(), Product::Flatten::No);
      append(*product, *term.root, used);
      summands.push_back(std::move(product));
      all.insert(used.begin(), used.end());
    }
    taken = std::move(all);
    if (summands.empty()) return ex<Constant>(0);
    if (summands.size() == 1) return summands.front();
    return ex<Sum>(summands.begin(), summands.end());
  }

  /// appends the factors of @p node to @p product, flat where this reads the
  /// same from left to right
  void append(Product &product, const fusion::Node &node, IndexSet &used) {
    if (!node.left) {
      product.append(1, expression(node, used), Product::Flatten::No);
      return;
    }
    append(product, *node.left, used);
    product.append(1, expression(*node.right, used), Product::Flatten::No);
  }

  ExprPtr expression(const fusion::Node &node, IndexSet &used) {
    if (node.left) {
      auto product = std::make_shared<Product>();
      append(*product, node, used);
      return product;
    }
    const auto &tensor = node.tensors.front()->as<Tensor>();
    const fusion::SumPool::Entry *entry = sums_.find(tensor);
    if (!entry) return node.tensors.front()->clone();

    // the summands of the sum, renamed to the indices of this occurrence
    const auto slots =
        tensor.braketaux() | ranges::to<container::svector<Index>>;
    IndexMap map;
    IndexSet open;
    for (std::size_t i = 0; i < entry->slots.size(); ++i) {
      const Index &actual = slots[entry->positions[i]];
      open.insert(entry->slots[i]);
      if (entry->slots[i] != actual) map.emplace(entry->slots[i], actual);
    }

    Solved summands = solved(*entry);
    if (counted_.insert(entry).second) count(summands);

    IndexSet taken = used;
    taken.insert(slots.begin(), slots.end());
    for (fusion::Term &term : summands.terms) {
      IndexMap renaming = map;
      const IndexMap fresh =
          fresh_names(indices_of(term.root->tensors), taken, open);
      renaming.insert(fresh.begin(), fresh.end());
      term.root =
          renamed(*term.root, replace_proto_indices_of_images(renaming));
    }
    ExprPtr result = express(summands, taken);
    // a later sum must not reuse the dummies of this one
    used.insert(taken.begin(), taken.end());
    return result;
  }

  container::set<Index> externals_;
  const FusionOptions &options_;
  FusionStats &stats_;
  index_to_extent_t extent_;
  fusion::SumPool sums_;
  /// the fused summands of the sums, in terms of the slots of their entries
  std::map<const fusion::SumPool::Entry *, Solved> solved_;
  /// what forming each sum costs
  std::map<const fusion::SumPool::Entry *, double> formed_;
  /// whether each sum is volatile
  std::map<const fusion::SumPool::Entry *, bool> volatile_;
  /// the sums that are part of the result and counted in the stats
  std::set<const fusion::SumPool::Entry *> counted_;
};

/// @returns @p expr fused, or null if there is nothing to gain
ExprPtr fuse_sum(const ExprPtr &expr,
                 const container::svector<Index> &externals,
                 const FusionOptions &options, FusionStats *stats) {
  FusionStats local;
  FusionStats &out = stats ? *stats : local;
  out = {};
  if (!expr->is<Sum>()) return nullptr;

  container::set<Index> all;
  auto add = [&all](const Index &idx) {
    if (!idx.nonnull()) return;
    all.insert(idx);
    for (const Index &proto : idx.proto_indices()) all.insert(proto);
  };
  for (const Index &idx : externals) add(idx);
  // the indices a symmetrizer acts on are open in the term it applies to
  for (const ExprPtr &summand : expr->as<Sum>().summands()) {
    if (const ExprPtr symmetrizer = fusion::make_term(summand).symmetrizer) {
      for (const Index &idx : symmetrizer->as<Tensor>().braketaux()) add(idx);
    }
  }
  return Fuser(std::move(all), options, out).run(expr->as<Sum>());
}

}  // namespace

ExprPtr fuse(const ExprPtr &expr, const FusionOptions &options,
             FusionStats *stats) {
  container::svector<Index> externals;
  if (expr->is<Sum>()) {
    // the summands that can take part agree on their externals
    for (const ExprPtr &summand : expr->as<Sum>().summands()) {
      if (!fusion::make_term(summand).root) continue;
      const IndexGroups<> groups = get_unique_indices(summand);
      for (const auto *group : {&groups.bra, &groups.ket, &groups.aux})
        externals.insert(externals.end(), group->begin(), group->end());
      break;
    }
  }
  ExprPtr result = fuse_sum(expr, externals, options, stats);
  return result ? result : expr;
}

ExprPtr detail::fuse_with_externals(const ExprPtr &expr,
                                    const IndexSet &externals,
                                    const FusionOptions &options) {
  ExprPtr result = fuse_sum(
      expr, container::svector<Index>(externals.begin(), externals.end()),
      options, nullptr);
  return result ? result : expr;
}

ResultExpr fuse(const ResultExpr &expr, const FusionOptions &options,
                FusionStats *stats) {
  container::svector<Index> externals;
  for (const auto *group : {&expr.bra(), &expr.ket()})
    externals.insert(externals.end(), group->begin(), group->end());
  externals.insert(externals.end(), expr.aux().begin(), expr.aux().end());

  ResultExpr result = expr.clone();
  if (ExprPtr fused = fuse_sum(expr.expression(), externals, options, stats)) {
    result = std::move(fused);
  }
  return result;
}

}  // namespace sequant::opt
