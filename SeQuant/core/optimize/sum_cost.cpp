#include <SeQuant/core/optimize/cost_model.hpp>
#include <SeQuant/core/optimize/sum_cost.hpp>

#include <algorithm>
#include <vector>

namespace sequant::opt::detail {

std::wstring tensor_key(const Tensor& t) {
  std::vector<std::wstring> labels;
  for (const Index& i : t.braketaux())
    labels.push_back(std::wstring(i.full_label()));
  std::ranges::sort(labels);
  std::wstring key(t.label());
  for (const auto& l : labels) key += L"," + l;
  return key;
}

const Tensor* scaled_tensor(const ExprPtr& term) {
  if (term->is<Tensor>()) return &term->as<Tensor>();
  if (!term->is<Product>()) return nullptr;
  const auto& factors = term->as<Product>().factors();
  return factors.size() == 1 && factors[0]->is<Tensor>()
             ? &factors[0]->as<Tensor>()
             : nullptr;
}

cost_t sum_cost(const cost_t& size, std::size_t summands, std::size_t tensors,
                const RooflineParams& roofline) {
  return roofline_op_cost_as<cost_t>(
      size * static_cast<cost_t>(summands),
      size * static_cast<cost_t>(summands + tensors), size * cost_t{2},
      roofline);
}

}  // namespace sequant::opt::detail
