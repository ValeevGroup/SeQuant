#ifndef SEQUANT_CORE_OPTIMIZE_SUM_COST_HPP
#define SEQUANT_CORE_OPTIMIZE_SUM_COST_HPP

#include <SeQuant/core/expr.hpp>

#include <cstddef>
#include <string>
#include <unordered_set>

namespace sequant::opt::detail {

/// Identifies a tensor up to the order of its slots
[[nodiscard]] std::wstring tensor_key(const Tensor& t);

/// The number of summands of \p terms plus that of the distinct tensors among
/// them: forming the sum touches every element of the result once per summand
/// and once more per distinct tensor among the summands
template <typename Range>
std::size_t sum_operations(const Range& terms) {
  std::unordered_set<std::wstring> tensors;
  std::size_t summands = 0;
  for (const ExprPtr& term : terms) {
    const Tensor* t =
        term->is<Tensor>() ? &term->as<Tensor>()
        : (term->is<Product>() && term->as<Product>().factors().size() == 1 &&
           term->as<Product>().factors()[0]->is<Tensor>())
            ? &term->as<Product>().factors()[0]->as<Tensor>()
            : nullptr;
    tensors.insert(t ? tensor_key(*t) : L"#" + std::to_wstring(summands));
    ++summands;
  }
  return summands + tensors.size();
}

}  // namespace sequant::opt::detail

#endif  // SEQUANT_CORE_OPTIMIZE_SUM_COST_HPP
