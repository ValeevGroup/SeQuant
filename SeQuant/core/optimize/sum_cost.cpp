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

}  // namespace sequant::opt::detail
