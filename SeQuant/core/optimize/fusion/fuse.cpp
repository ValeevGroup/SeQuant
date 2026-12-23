#include <SeQuant/core/optimize/fusion.hpp>

#include <SeQuant/core/optimize/fusion/cut.hpp>
#include <SeQuant/core/optimize/fusion/graph.hpp>
#include <SeQuant/core/optimize/single_term_detail.hpp>
#include <SeQuant/core/optimize/sum_cost.hpp>
#include <SeQuant/core/utility/expr.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <SeQuant/core/utility/macros.hpp>

#include <algorithm>
#include <map>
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

/// @returns the expression of @p node: flat where it reads left to right
ExprPtr expr_of(const fusion::Node &node) {
  if (!node.left) return node.tensors.front()->clone();
  ExprPtr left = expr_of(*node.left);
  auto product = std::make_shared<Product>();
  if (left->is<Product>()) {
    for (const ExprPtr &f : left->as<Product>().factors())
      product->append(1, f, Product::Flatten::No);
  } else {
    product->append(1, left, Product::Flatten::No);
  }
  product->append(1, expr_of(*node.right), Product::Flatten::No);
  return product;
}

/// The operand of the root of @p term on side @p side
const fusion::Node &operand(const fusion::Term &term, int side) {
  return side == 0 ? *term.root->left : *term.root->right;
}

/// A term taken out of which is its operand on side `side`
struct Member {
  const fusion::Edge *edge;
  int side;
};

/// @returns the other operand of @p member, renamed to go with the factor of
/// @p rep
ExprPtr residual_of(const Member &member, const Member &rep,
                    std::span<const fusion::Term> terms,
                    const IndexSet &externals) {
  const fusion::Occurrence &mine = member.edge->side[member.side];
  const fusion::Occurrence &theirs = rep.edge->side[rep.side];
  const fusion::Node &residual =
      operand(terms[member.edge->term], 1 - member.side);
  SEQUANT_ASSERT(mine.slots.size() == theirs.slots.size());

  IndexMap map;
  IndexSet mapped;
  for (std::size_t i = 0; i < mine.slots.size(); ++i) {
    mapped.insert(mine.slots[i]);
    if (mine.slots[i] != theirs.slots[i])
      map.emplace(mine.slots[i], theirs.slots[i]);
  }

  // the other dummies of the residual must avoid those of the factor
  IndexSet taken = indices_of(operand(terms[rep.edge->term], rep.side).tensors);
  taken.insert(theirs.slots.begin(), theirs.slots.end());
  const IndexSet own = indices_of(residual.tensors);
  IndexSet used = taken;
  used.insert(own.begin(), own.end());
  used.insert(externals.begin(), externals.end());
  IndexFactory factory(
      [&used](const Index &idx) { return !used.contains(idx); }, 1);
  IndexMap fresh;
  for (const Index &idx : own) {
    if (mapped.contains(idx) || externals.contains(idx) || !taken.contains(idx))
      continue;
    const Index replacement = factory.make(idx);
    used.insert(replacement);
    fresh.emplace(idx, replacement);
  }
  map.insert(fresh.begin(), fresh.end());

  ExprPtr result = expr_of(residual);
  return map.empty()
             ? result
             : transform_expr(*result, replace_proto_indices_of_images(map));
}

class Fuser {
 public:
  Fuser(const Sum &sum, IndexSet externals, const FusionOptions &options)
      : summands_(sum.summands().begin(), sum.summands().end()),
        externals_(std::move(externals)),
        options_(options),
        extent_(options.idx_to_extent ? options.idx_to_extent
                                      : [](const Index &idx) -> std::size_t {
          return idx.basis().extent();
        }) {
    for (const ExprPtr &summand : summands_) {
      terms_.push_back(fusion::make_term(summand));
      // the indices a symmetrizer acts on are open in the term it applies to
      if (const ExprPtr &symmetrizer = terms_.back().symmetrizer) {
        const IndexSet acted_on = indices_of({symmetrizer});
        externals_.insert(acted_on.begin(), acted_on.end());
      }
    }
  }

  /// @returns the fused sum, or null if nothing pays off
  ExprPtr run(FusionStats &stats) {
    const fusion::FusionGraph graph = fusion::make_fusion_graph(
        terms_, container::set<Index>(externals_.begin(), externals_.end()));

    std::vector<cost_t> vertex_cost(graph.num_vertices, cost_t{0});
    std::vector<fusion::CutEdge> edges;
    std::vector<const fusion::Edge *> origin;
    for (const fusion::Edge &edge : graph.edges) {
      const cost_t alone = contraction_cost(edge);
      if (!alone.is_representable()) continue;
      fusion::CutEdge cut{.vertex = {}, .alone = alone, .summand = {}};
      for (int s = 0; s < 2; ++s) {
        cut.vertex[s] = edge.side[s].vertex;
        // a bare tensor is loaded once however often it is added
        const std::size_t operations =
            operand(terms_[edge.term], 1 - s).left ? 2 : 1;
        cut.summand[s] =
            sum_unit(edge.side[1 - s]) * static_cast<cost_t>(operations);
        vertex_cost[cut.vertex[s]] = alone;
      }
      edges.push_back(cut);
      origin.push_back(&edge);
    }

    const fusion::CutResult choice = fusion::choose_fusions(vertex_cost, edges);
    stats.inexact_components = choice.inexact_components;

    std::map<std::size_t, std::vector<Member>> groups;
    for (std::size_t e = 0; e < edges.size(); ++e) {
      stats.cost_before += edges[e].alone.convert_to<double>();
      if (choice.side[e] >= 0)
        groups[edges[e].vertex[choice.side[e]]].push_back(
            {origin[e], choice.side[e]});
    }
    stats.cost_after = stats.cost_before;

    // the fused term goes where the first of its members was
    std::vector<ExprPtr> result = summands_;
    for (const auto &[vertex, members] : groups) {
      ExprPtr fused = fuse_group(members, stats);
      if (!fused) continue;
      for (const Member &m : members) result[m.edge->term] = nullptr;
      result[members.front().edge->term] = std::move(fused);
    }
    if (stats.groups == 0) return nullptr;

    std::erase(result, nullptr);
    if (result.size() == 1) return result.front();
    return ex<Sum>(result.begin(), result.end());
  }

 private:
  cost_t volume(const container::svector<Index> &indices) const {
    IndexSet set(indices.begin(), indices.end());
    return detail::inner_aware_volume<cost_t>(
        tot_indices<sequant::IndexSet>(set), extent_, options_.inner_pow);
  }

  cost_t contraction_cost(const fusion::Edge &edge) const {
    container::svector<Index> indices = edge.side[0].slots;
    indices.insert(indices.end(), edge.side[1].slots.begin(),
                   edge.side[1].slots.end());
    return volume(indices);
  }

  /// what one operation of forming a sum of residuals like @p residual costs
  cost_t sum_unit(const fusion::Occurrence &residual) const {
    return volume(residual.slots) *
           static_cast<cost_t>(options_.sum_element_cost);
  }

  /// @returns the product of the common factor of @p members with the sum of
  /// their residuals, or null if it is not cheaper
  ExprPtr fuse_group(const std::vector<Member> &members, FusionStats &stats) {
    const Member &rep = members.front();
    const fusion::Term &first = terms_[rep.edge->term];
    const fusion::Occurrence &factor = rep.edge->side[rep.side];

    std::vector<ExprPtr> residuals;
    for (const Member &m : members) {
      const fusion::Term &term = terms_[m.edge->term];
      // F_m = phase(m) C and F_rep = phase(rep) C for the canonical C
      const int phase = m.edge->side[m.side].phase * factor.phase;
      auto product = std::make_shared<Product>();
      product->scale(term.coefficient * phase);
      for (const ExprPtr &scalar : term.scalars)
        product->append(1, scalar, Product::Flatten::No);
      ExprPtr residual = residual_of(m, rep, terms_, externals_);
      if (residual->is<Product>()) {
        for (const ExprPtr &f : residual->as<Product>().factors())
          product->append(1, f, Product::Flatten::No);
      } else {
        product->append(1, residual, Product::Flatten::No);
      }
      residuals.push_back(std::move(product));
    }

    const cost_t alone = contraction_cost(*rep.edge);
    const cost_t separate = alone * static_cast<cost_t>(members.size());
    const cost_t fused =
        alone + sum_unit(rep.edge->side[1 - rep.side]) *
                    static_cast<cost_t>(detail::sum_operations(residuals));
    if (!(fused < separate)) return nullptr;
    ++stats.groups;
    stats.terms_fused += members.size();
    stats.cost_after -= separate.convert_to<double>();
    stats.cost_after += fused.convert_to<double>();

    ExprPtr common = expr_of(operand(first, rep.side));
    ExprPtr sum = ex<Sum>(residuals.begin(), residuals.end());
    auto product = std::make_shared<Product>();
    if (first.symmetrizer)
      product->append(1, first.symmetrizer->clone(), Product::Flatten::No);
    product->append(1, rep.side == 0 ? common : sum, Product::Flatten::No);
    product->append(1, rep.side == 0 ? sum : common, Product::Flatten::No);
    return product;
  }

  std::vector<ExprPtr> summands_;
  IndexSet externals_;
  const FusionOptions &options_;
  index_to_extent_t extent_;
  std::vector<fusion::Term> terms_;
};

/// @returns @p expr fused, or null if there is nothing to gain
ExprPtr fuse_sum(const ExprPtr &expr,
                 const container::svector<Index> &externals,
                 const FusionOptions &options, FusionStats *stats) {
  FusionStats local;
  FusionStats &out = stats ? *stats : local;
  out = {};
  if (!expr->is<Sum>()) return nullptr;

  IndexSet all;
  for (const Index &idx : externals) {
    if (!idx.nonnull()) continue;
    all.insert(idx);
    for (const Index &proto : idx.proto_indices()) all.insert(proto);
  }
  return Fuser(expr->as<Sum>(), std::move(all), options).run(out);
}

}  // namespace

ExprPtr fuse(const ExprPtr &expr, const FusionOptions &options,
             FusionStats *stats) {
  const IndexGroups<> groups = get_unique_indices(expr);
  container::svector<Index> externals;
  for (const auto *group : {&groups.bra, &groups.ket, &groups.aux})
    externals.insert(externals.end(), group->begin(), group->end());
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
