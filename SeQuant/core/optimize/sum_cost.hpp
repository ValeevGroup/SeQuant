#ifndef SEQUANT_CORE_OPTIMIZE_SUM_COST_HPP
#define SEQUANT_CORE_OPTIMIZE_SUM_COST_HPP

#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/optimize/options.hpp>
#include <SeQuant/core/optimize/single_term_detail.hpp>

#include <cstddef>
#include <string>
#include <unordered_set>

namespace sequant::opt::detail {

/// Identifies a tensor up to the order of its slots
[[nodiscard]] std::wstring tensor_key(const Tensor& t);

/// @returns the tensor that \p term is a multiple of, or null if it is none
[[nodiscard]] const Tensor* scaled_tensor(const ExprPtr& term);

/// The cost of forming a sum of \p size elements from \p summands, of which
/// there are \p tensors distinct ones: it takes one addition per element and
/// summand, and accesses every element once per summand and once more per
/// distinct tensor. It is formed one addition at a time, so that two arrays of
/// its size have to fit in the cache, however many summands there are
[[nodiscard]] cost_t sum_cost(const cost_t& size, std::size_t summands,
                              std::size_t tensors,
                              const RooflineParams& roofline);

/// sum_cost() of the sum of \p terms
template <typename Range>
cost_t sum_cost(const cost_t& size, const Range& terms,
                const RooflineParams& roofline) {
  std::unordered_set<std::wstring> tensors;
  std::size_t summands = 0;
  for (const ExprPtr& term : terms) {
    const Tensor* t = scaled_tensor(term);
    tensors.insert(t ? tensor_key(*t) : L"#" + std::to_wstring(summands));
    ++summands;
  }
  return sum_cost(size, summands, tensors.size(), roofline);
}

}  // namespace sequant::opt::detail

#endif  // SEQUANT_CORE_OPTIMIZE_SUM_COST_HPP
