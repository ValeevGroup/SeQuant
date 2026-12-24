#include <SeQuant/core/optimize/fusion.hpp>

#include <SeQuant/core/optimize/cost_model.hpp>
#include <SeQuant/core/optimize/fusion/cut.hpp>
#include <SeQuant/core/optimize/fusion/graph.hpp>
#include <SeQuant/core/optimize/fusion/sum_pool.hpp>
#include <SeQuant/core/optimize/single_term_detail.hpp>
#include <SeQuant/core/optimize/sum_cost.hpp>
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
using IndexSet = container::set<Index, Index::FullLabelCompare>;
using IndexMap = container::map<Index, Index>;

/// @returns the indices of @p tensors, including proto indices
IndexSet indices_of(const container::svector<ExprPtr> &tensors) {
  IndexSet result;
  for (const ExprPtr &t : tensors) {
    for (const Index &idx : t->as<Tensor>().braketaux()) {
      if (!idx.nonnull()) continue;
      result.insert(idx);
      for (const Index &proto : idx.proto_indices()) result.insert(proto);
    }
  }
  return result;
}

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

/// @returns a renaming of those of @p indices that are in @p taken and not in
/// @p kept, away from both
IndexMap fresh_names(const IndexSet &indices, const IndexSet &taken,
                     const IndexSet &kept) {
  IndexSet used = taken;
  used.insert(indices.begin(), indices.end());
  used.insert(kept.begin(), kept.end());
  IndexFactory factory(
      [&used](const Index &idx) { return !used.contains(idx); }, 1);
  IndexMap result;
  for (const Index &idx : indices) {
    if (kept.contains(idx) || !taken.contains(idx)) continue;
    const Index replacement = factory.make(idx);
    used.insert(replacement);
    result.emplace(idx, replacement);
  }
  return result;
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
  SEQUANT_ASSERT(mine.slots.size() == theirs.slots.size());

  IndexMap map;
  IndexSet kept = externals;
  for (std::size_t i = 0; i < mine.slots.size(); ++i) {
    kept.insert(mine.slots[i]);
    if (mine.slots[i] != theirs.slots[i])
      map.emplace(mine.slots[i], theirs.slots[i]);
  }

  // the other dummies of the residual must avoid those of the factor
  IndexSet taken =
      indices_of(operand(terms[rep.edge->term], rep.side)->tensors);
  taken.insert(theirs.slots.begin(), theirs.slots.end());
  const IndexMap fresh = fresh_names(indices_of(residual.tensors), taken, kept);
  map.insert(fresh.begin(), fresh.end());

  return renamed(residual, replace_proto_indices_of_images(map));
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
                          const container::set<Index> &externals) const {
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
    return detail::roofline_op_cost_as<cost_t>(
        volume(both), volume(left) + volume(right) + volume(open(node)),
        options_.roofline);
  }

  /// @returns the cost of all contractions of @p node, a value of @p term
  double tree_cost(const fusion::Node &node, const fusion::Node &term,
                   const container::set<Index> &externals) const {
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
    const fusion::FusionGraph graph =
        fusion::make_fusion_graph(sum.terms, externals);

    std::vector<cost_t> vertex_cost(graph.num_vertices, cost_t{0});
    std::vector<fusion::CutEdge> edges;
    std::vector<const fusion::Edge *> origin;
    for (const fusion::Edge &edge : graph.edges) {
      const fusion::Node &root = *sum.terms[edge.term].root;
      const cost_t alone = contraction_cost(root, root, externals);
      if (!alone.is_representable()) continue;
      fusion::CutEdge cut{.vertex = {}, .alone = alone, .summand = {}};
      for (int s = 0; s < 2; ++s) {
        cut.vertex[s] = edge.side[s].vertex;
        // a bare tensor is loaded once however often it is added
        const std::size_t tensors =
            operand(sum.terms[edge.term], 1 - s)->left ? 1 : 0;
        cut.summand[s] = detail::sum_cost(volume(edge.side[1 - s].slots), 1,
                                          tensors, options_.roofline);
        vertex_cost[cut.vertex[s]] = alone;
      }
      edges.push_back(cut);
      origin.push_back(&edge);
    }

    const fusion::CutResult choice =
        fusion::choose_fusions(vertex_cost, edges, lookahead > 0);
    if (top_level) stats_.inexact_components = choice.inexact_components;

    if (lookahead > 0)
      return look_ahead(sum, externals, lookahead, choice, edges, origin);

    std::vector<std::size_t> all(edges.size());
    std::iota(all.begin(), all.end(), std::size_t{0});
    return apply(sum, groups_of(choice.side, all, edges, origin), externals,
                 /*only_profitable=*/true);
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
    if (!any) return false;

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
    return true;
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
      formed =
          detail::sum_cost(volume(residual.slots), summed, options_.roofline);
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
