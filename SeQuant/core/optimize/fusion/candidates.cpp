#include <SeQuant/core/optimize/fusion.hpp>

#include <SeQuant/core/optimize/fusion/graph.hpp>
#include <SeQuant/core/optimize/sum_cost.hpp>
#include <SeQuant/core/utility/indices.hpp>

#include <algorithm>
#include <bit>
#include <map>
#include <set>
#include <utility>
#include <vector>

namespace sequant::opt {

namespace {

/// A summand that factors can be taken out of
struct Splittable {
  std::size_t summand;
  fusion::Term term;
};

/// One way to split a summand into two operands
struct Split {
  /// index into the splittable summands
  std::size_t term;
  /// the tensors of the left operand
  std::size_t left;
};

/// @returns the value made of the tensors of @p tensors selected by @p mask,
/// in no particular order of contraction
std::shared_ptr<const fusion::Node> block(
    const container::svector<ExprPtr> &tensors, std::size_t mask) {
  auto node = std::make_shared<fusion::Node>();
  for (std::size_t i = 0; i < tensors.size(); ++i)
    if (mask & (std::size_t{1} << i)) node->tensors.push_back(tensors[i]);
  return node;
}

/// The left operands to try for @p n tensors: every split once
std::vector<std::size_t> splits_of(std::size_t n, std::size_t max_factors) {
  std::vector<std::size_t> result;
  const std::size_t all = (std::size_t{1} << n) - 1;
  if (n <= max_factors) {
    // those with the first tensor, the others are their complements
    for (std::size_t mask = 1; mask < all; mask += 2) result.push_back(mask);
  } else {
    // only single tensors and their complements
    for (std::size_t i = 0; i < n; ++i) result.push_back(std::size_t{1} << i);
  }
  return result;
}

/// A set of summands with a common factor
struct Group {
  /// (split, side of the common factor), one per summand
  std::vector<std::pair<std::size_t, int>> members;
  /// estimate of what taking the factor out saves
  double saving = 0;
};

/// @returns @p sum with common factors taken out greedily, over and over, or
/// @p sum itself if there is none
ExprPtr horner_scheme(const ExprPtr &sum, const IndexSet &externals,
                      const FusionCandidateOptions &options);

/// @returns the indices of the summands of @p sum that @p factor or the
/// externals use as well
IndexSet open_indices(const std::vector<ExprPtr> &summands,
                      const container::svector<ExprPtr> &factor,
                      const IndexSet &externals) {
  const IndexSet outside = fusion::indices_of(factor);
  IndexSet result;
  for (const ExprPtr &summand : summands) {
    container::svector<ExprPtr> tensors;
    summand->visit(
        [&tensors](const ExprPtr &atom) {
          if (atom->is<Tensor>()) tensors.push_back(atom);
        },
        /*atoms_only=*/true);
    for (const Index &idx : fusion::indices_of(tensors))
      if (outside.contains(idx) || externals.contains(idx)) result.insert(idx);
  }
  return result;
}

}  // namespace

std::vector<SumAlternative> fusion_candidates(
    const ExprPtr &sum, const IndexSet &externals,
    const FusionCandidateOptions &options) {
  std::vector<SumAlternative> result;
  if (!sum->is<Sum>()) return result;

  // more tensors than bits of a mask cannot be split
  constexpr std::size_t max_tensors = 63;
  const auto &summands = sum->as<Sum>().summands();
  std::vector<Splittable> splittable;
  for (std::size_t s = 0; s < summands.size(); ++s) {
    fusion::Term term = fusion::make_term(summands[s]);
    if (!term.root || !term.root->left ||
        term.root->tensors.size() > max_tensors)
      continue;
    splittable.push_back({s, std::move(term)});
  }

  // one term of the fusion graph per split of a summand
  std::vector<Split> splits;
  std::vector<fusion::Term> terms;
  for (std::size_t t = 0; t < splittable.size(); ++t) {
    const auto &tensors = splittable[t].term.root->tensors;
    const std::size_t all = (std::size_t{1} << tensors.size()) - 1;
    for (std::size_t left : splits_of(tensors.size(), options.max_factors)) {
      fusion::Term term = splittable[t].term;
      term.root =
          fusion::make_node(block(tensors, left), block(tensors, all & ~left));
      splits.push_back({t, left});
      terms.push_back(std::move(term));
    }
  }
  // the indices a symmetrizer acts on are open in the term it applies to
  IndexSet all_externals = externals;
  for (const Splittable &s : splittable)
    if (s.term.symmetrizer)
      for (const Index &idx : s.term.symmetrizer->as<Tensor>().braketaux())
        if (idx.nonnull()) all_externals.insert(idx);
  const container::set<Index> open(all_externals.begin(), all_externals.end());
  const fusion::FusionGraph graph = fusion::make_fusion_graph(terms, open);

  const auto operand = [&terms](const fusion::Edge &edge,
                                int side) -> const fusion::Node & {
    const fusion::Node &root = *terms[edge.term].root;
    return side == 0 ? *root.left : *root.right;
  };

  // vertex -> the summands that have it, in the order of the sum
  std::vector<Group> groups(graph.num_vertices);
  std::vector<const fusion::Edge *> edge_of(terms.size(), nullptr);
  for (const fusion::Edge &edge : graph.edges) {
    edge_of[edge.term] = &edge;
    for (int side = 0; side < 2; ++side) {
      if (options.permutations_only &&
          operand(edge, 1 - side).tensors.size() != 1)
        continue;
      Group &group = groups[edge.side[side].vertex];
      // a summand can be split the same way in several ways, e.g. X X
      if (!group.members.empty() &&
          splits[group.members.back().first].term == splits[edge.term].term)
        continue;
      group.members.emplace_back(edge.term, side);
    }
  }
  if (options.permutations_only) {
    // the residuals must be the same tensor
    std::vector<Group> same;
    for (const Group &group : groups) {
      std::map<std::wstring, Group> by_label;
      for (const auto &[split, side] : group.members) {
        const auto &residual = operand(*edge_of[split], 1 - side);
        by_label[std::wstring(residual.tensors.front()->as<Tensor>().label())]
            .members.emplace_back(split, side);
      }
      for (auto &[label, g] : by_label) same.push_back(std::move(g));
    }
    groups = std::move(same);
  }
  std::erase_if(groups, [](const Group &g) { return g.members.size() < 2; });

  const index_to_extent_t extent = options.idx_to_extent
                                       ? options.idx_to_extent
                                       : [](const Index &idx) -> std::size_t {
    return idx.basis().extent();
  };
  for (Group &group : groups) {
    // the cost of one contraction with the factor, saved for all but one
    const auto [split, side] = group.members.front();
    const fusion::Edge &edge = *edge_of[split];
    container::svector<Index> involved;
    for (int s = 0; s < 2; ++s)
      for (const Index &idx : edge.side[s].slots)
        if (std::ranges::find(involved, idx) == involved.end())
          involved.push_back(idx);
    const auto volume = detail::inner_aware_volume<detail::cost_t>(
        tot_indices<IndexSet>(involved), extent, options.inner_pow);
    group.saving =
        static_cast<double>(group.members.size() - 1) *
        (volume.is_representable() ? volume.convert_to<double>() : 1e300);
  }
  // The most promising ones first, ties in the order of the sum. Sums of one
  // tensor in different index orders are ranked by their number of summands
  // alone, then by which tensor of the first one is summed.
  const auto first = [&](const Group &group) {
    const auto [split, side] = group.members.front();
    const std::size_t all =
        (std::size_t{1} << terms[split].root->tensors.size()) - 1;
    const std::size_t residual =
        side == 0 ? all & ~splits[split].left : splits[split].left;
    return std::pair{splits[split].term, std::countr_zero(residual)};
  };
  std::ranges::stable_sort(groups, [&](const Group &a, const Group &b) {
    if (options.permutations_only) {
      if (a.members.size() != b.members.size())
        return a.members.size() > b.members.size();
    } else if (a.saving != b.saving) {
      return a.saving > b.saving;
    }
    return first(a) < first(b);
  });

  std::vector<std::size_t> used(summands.size(), 0);
  std::set<std::vector<std::size_t>> proposed;
  for (const Group &group : groups) {
    // those of the summands that can take another alternative
    std::vector<std::pair<std::size_t, int>> members;
    std::vector<std::size_t> positions;
    std::set<std::size_t> taken;
    for (const auto &[split, side] : group.members) {
      const std::size_t s = splittable[splits[split].term].summand;
      if (options.max_per_term && used[s] >= options.max_per_term) continue;
      if (!options.same_term.empty() &&
          !taken.insert(options.same_term.at(s)).second)
        continue;
      members.emplace_back(split, side);
      positions.push_back(s);
    }
    if (members.size() < 2) continue;

    const auto [rep_split, rep_side] = members.front();
    const fusion::Edge &rep = *edge_of[rep_split];
    const fusion::Occurrence &factor = rep.side[rep_side];
    const auto &factor_tensors = operand(rep, rep_side).tensors;
    // terms are only grouped if they have the same symmetrizer, if any
    const ExprPtr &symmetrizer = terms[rep_split].symmetrizer;

    std::vector<ExprPtr> residuals;
    for (const auto &[split, side] : members) {
      const fusion::Edge &edge = *edge_of[split];
      const fusion::Occurrence &mine = edge.side[side];
      const auto &tensors = operand(edge, 1 - side).tensors;
      const auto map = fusion::residual_renaming(mine, factor, tensors,
                                                 factor_tensors, all_externals);
      const fusion::Term &term = terms[split];
      auto residual = std::make_shared<Product>();
      residual->scale(term.coefficient *
                      Constant::scalar_type{mine.phase * factor.phase});
      for (const ExprPtr &scalar : term.scalars)
        residual->append(1, scalar, Product::Flatten::No);
      for (const ExprPtr &tensor : tensors) {
        ExprPtr renamed = tensor->clone();
        renamed->as<Tensor>().transform_indices(map);
        residual->append(1, renamed, Product::Flatten::No);
      }
      residuals.push_back(std::move(residual));
    }
    // two splits of the same summands can be the same alternative
    std::vector<std::size_t> key = positions;
    key.push_back(factor.vertex);
    if (!proposed.insert(key).second) continue;

    const auto times_factor = [&](const ExprPtr &rest) {
      auto product = std::make_shared<Product>();
      if (symmetrizer)
        product->append(1, symmetrizer->clone(), Product::Flatten::No);
      for (const ExprPtr &tensor : factor_tensors)
        product->append(1, tensor->clone(), Product::Flatten::No);
      product->append(1, rest, Product::Flatten::No);
      return product;
    };
    for (std::size_t s : positions) ++used[s];
    const ExprPtr rest = ex<Sum>(residuals.begin(), residuals.end());
    if (options.horner) {
      const ExprPtr factored = horner_scheme(
          rest, open_indices(residuals, factor_tensors, all_externals),
          options);
      if (factored != rest)
        result.push_back({positions, times_factor(factored)});
    }
    result.push_back({std::move(positions), times_factor(rest)});
  }
  return result;
}

namespace {

ExprPtr horner_scheme(const ExprPtr &sum, const IndexSet &externals,
                      const FusionCandidateOptions &options) {
  if (!sum->is<Sum>()) return sum;
  FusionCandidateOptions flat = options;
  flat.horner = false;
  flat.max_per_term = 0;
  flat.same_term.clear();
  const std::vector<SumAlternative> found =
      fusion_candidates(sum, externals, flat);

  const auto &summands = sum->as<Sum>().summands();
  std::vector<bool> used(summands.size(), false);
  std::vector<ExprPtr> result;
  for (const SumAlternative &alternative : found) {
    if (std::ranges::any_of(alternative.summands,
                            [&](std::size_t s) { return used[s]; }))
      continue;
    for (std::size_t s : alternative.summands) used[s] = true;

    // factor the sum the replacement has as its last factor further
    const auto &factors = alternative.replacement->as<Product>().factors();
    container::svector<ExprPtr> factor(factors.begin(), factors.end() - 1);
    const ExprPtr rest = factors.back();
    const auto &terms = rest->as<Sum>().summands();
    auto product = std::make_shared<Product>();
    for (const ExprPtr &f : factor) product->append(1, f, Product::Flatten::No);
    product->append(
        1,
        horner_scheme(
            rest, open_indices({terms.begin(), terms.end()}, factor, externals),
            options),
        Product::Flatten::No);
    result.push_back(std::move(product));
  }
  if (result.empty()) return sum;
  for (std::size_t s = 0; s < summands.size(); ++s)
    if (!used[s]) result.push_back(summands[s]);
  if (result.size() == 1) return result.front();
  return ex<Sum>(result.begin(), result.end());
}

}  // namespace

}  // namespace sequant::opt
