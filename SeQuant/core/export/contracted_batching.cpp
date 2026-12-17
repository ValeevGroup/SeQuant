#include <SeQuant/core/export/contracted_batching.hpp>

#include <SeQuant/core/export/export_node.hpp>
#include <SeQuant/core/expr.hpp>

#include <algorithm>
#include <functional>
#include <numeric>

namespace sequant {

namespace {

double extent_of(const Index &idx) {
  return static_cast<double>(idx.basis().extent());
}

/// @param sliced Indices that only contribute a single slice (extent 1)
double num_elements(const Tensor &tensor,
                    const std::vector<Index> &sliced = {}) {
  double size = 1;
  for (const Index &idx : tensor.const_indices()) {
    if (std::ranges::find(sliced, idx) == sliced.end()) {
      size *= extent_of(idx);
    }
  }
  return size;
}

double node_size(const ExportNode<> &node, const std::vector<Index> &sliced) {
  return node->is_tensor() ? num_elements(node->as_tensor(), sliced) : 1.0;
}

/// @returns The estimated peak number of elements alive while evaluating the
/// given (sub)tree, including its own result. Only tensors that are allocated
/// (intermediates) are counted: leaves are read from disk and ITF streams
/// them in slices if memory is short, and the result of the expression is a
/// disk tensor in the generated code. The left child is evaluated first and
/// its result is kept while the right child is evaluated. The terms of a sum
/// are accumulated directly into the sum's result, so a sum node nested in
/// another sum doesn't need storage of its own.
/// @param sliced Indices that only contribute a single slice (extent 1)
/// @param in_place Whether the result of this node is accumulated into the
/// result of its parent
double peak_elements(const ExportNode<> &node,
                     const std::vector<Index> &sliced = {},
                     bool in_place = false) {
  if (node.leaf()) {
    return 0.0;
  }

  auto alloc = [&](const ExportNode<> &n) {
    return (n.leaf() || n.root()) ? 0.0 : node_size(n, sliced);
  };

  if (node->op_type() == EvalOp::Sum) {
    const double self = in_place ? 0.0 : alloc(node);
    return self + std::max(peak_elements(node.left(), sliced, true),
                           peak_elements(node.right(), sliced, true));
  }

  return alloc(node) +
         std::max(peak_elements(node.left(), sliced),
                  alloc(node.left()) + peak_elements(node.right(), sliced));
}

bool contains_sum(const ExportNode<> &root) {
  bool has_sum = false;
  root.visit(
      [&](const ExportNode<> &node, TreeTraversal) {
        if (!node.leaf() && node->op_type() == EvalOp::Sum) {
          has_sum = true;
        }
      },
      TreeTraversal::PreOrder);
  return has_sum;
}

/// The indices an expression could be batched over
struct Plan {
  std::vector<Index> candidates;
  double largest_size = 0;
  bool has_sum = false;
};

Plan plan_batching(const ExportNode<> &root, std::size_t max_batched) {
  Plan plan;
  if (root.leaf() || !root->is_tensor()) {
    return plan;
  }
  plan.has_sum = contains_sum(root);
  if (plan.has_sum) {
    return plan;
  }

  // Find the largest intermediate (i.e. internal, non-root tensor node)
  const Tensor *largest = nullptr;
  root.visit(
      [&](const ExportNode<> &node, TreeTraversal) {
        if (node.leaf() || node.root() || !node->is_tensor()) {
          return;
        }
        const Tensor &tensor = node->as_tensor();
        if (double size = num_elements(tensor); size > plan.largest_size) {
          largest = &tensor;
          plan.largest_size = size;
        }
      },
      TreeTraversal::PreOrder);
  if (largest == nullptr) {
    return plan;
  }

  // Candidates: indices of the intermediate that don't survive into the result
  // (i.e. that are summed over at some point while evaluating the expression)
  std::vector<Index> result_indices;
  for (const Index &idx : root->as_tensor().const_indices()) {
    result_indices.push_back(idx);
  }
  for (const Index &idx : largest->const_indices()) {
    if (std::ranges::find(result_indices, idx) == result_indices.end() &&
        std::ranges::find(plan.candidates, idx) == plan.candidates.end()) {
      plan.candidates.push_back(idx);
    }
  }

  std::ranges::stable_sort(plan.candidates, std::greater<>{}, extent_of);
  if (plan.candidates.size() > max_batched) {
    plan.candidates.resize(max_batched);
  }
  return plan;
}

/// @returns the median or mean size of all tensors (leaves, intermediates and
/// results) in the given trees
double baseline_size(std::span<const ExportNode<> *const> trees,
                     ContractedBatchingOptions::RelativeSize::Baseline kind) {
  std::vector<double> sizes;
  for (const ExportNode<> *tree : trees) {
    tree->visit(
        [&](const ExportNode<> &node, TreeTraversal) {
          if (node->is_tensor()) {
            sizes.push_back(num_elements(node->as_tensor()));
          }
        },
        TreeTraversal::PreOrder);
  }
  if (sizes.empty()) {
    return 0;
  }
  if (kind == ContractedBatchingOptions::RelativeSize::Baseline::Mean) {
    return std::accumulate(sizes.begin(), sizes.end(), 0.0) /
           static_cast<double>(sizes.size());
  }
  std::ranges::nth_element(sizes, sizes.begin() + sizes.size() / 2);
  return sizes[sizes.size() / 2];
}

/// Selection for the PeakGap criterion
void select_by_peak_gap(std::span<const ExportNode<> *const> trees,
                        const std::vector<Plan> &plans,
                        const ContractedBatchingOptions::PeakGap &criterion,
                        std::vector<ContractedBatchingResult> &results) {
  const std::size_t n = trees.size();
  for (std::size_t i = 0; i < n; ++i) {
    results[i].peak = peak_elements(*trees[i]);
    results[i].floor = plans[i].candidates.empty()
                           ? results[i].peak
                           : peak_elements(*trees[i], plans[i].candidates);
  }
  // Expressions that can't be batched (or that are dominated by their result
  // or operands) are stuck at their peak, so the largest floor is what the
  // overall peak can at best be lowered to.
  double floor = 0;
  for (const ContractedBatchingResult &r : results) {
    floor = std::max(floor, r.floor);
  }

  std::vector<bool> selected(n, false);
  if (criterion.first_gap) {
    // Batch the (batchable) expressions above the first gap of at least
    // `factor` in the sorted peaks
    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::ranges::sort(order, std::greater<>{},
                      [&](std::size_t i) { return results[i].peak; });
    std::size_t count = 0;
    for (std::size_t r = 0; r + 1 < n; ++r) {
      if (results[order[r + 1]].peak > 0 &&
          results[order[r]].peak / results[order[r + 1]].peak >=
              criterion.factor) {
        count = r + 1;
        break;
      }
    }
    for (std::size_t r = 0; r < count; ++r) {
      selected[order[r]] = true;
    }
  } else {
    for (std::size_t i = 0; i < n; ++i) {
      selected[i] = results[i].peak >= criterion.factor * floor;
    }
  }

  for (std::size_t i = 0; i < n; ++i) {
    if (selected[i] && !plans[i].candidates.empty()) {
      results[i].indices = plans[i].candidates;
    }
  }
}

}  // namespace

std::vector<ContractedBatchingResult> select_contracted_batch_indices(
    std::span<const ExportNode<> *const> trees,
    const ContractedBatchingOptions &options) {
  std::vector<Plan> plans;
  std::vector<ContractedBatchingResult> results(trees.size());
  for (std::size_t i = 0; i < trees.size(); ++i) {
    plans.push_back(plan_batching(*trees[i], options.max_batched));
    results[i].has_sum = plans[i].has_sum;
    results[i].batchable = !plans[i].candidates.empty();
  }

  if (const auto *peak_gap =
          std::get_if<ContractedBatchingOptions::PeakGap>(&options.criterion)) {
    select_by_peak_gap(trees, plans, *peak_gap, results);
    return results;
  }

  double threshold = 0;
  if (const auto *absolute =
          std::get_if<ContractedBatchingOptions::AbsoluteSize>(
              &options.criterion)) {
    threshold = absolute->min_elements;
  } else {
    const auto &relative =
        std::get<ContractedBatchingOptions::RelativeSize>(options.criterion);
    threshold = relative.factor * baseline_size(trees, relative.baseline);
  }

  for (std::size_t i = 0; i < trees.size(); ++i) {
    if (results[i].batchable && plans[i].largest_size >= threshold) {
      results[i].indices = plans[i].candidates;
    }
  }
  return results;
}

}  // namespace sequant
