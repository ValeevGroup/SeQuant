#include <SeQuant/core/export/batch_checker.hpp>

#include <SeQuant/core/export/utils.hpp>
#include <SeQuant/core/utility/exception.hpp>

#include <algorithm>
#include <functional>

namespace sequant {

void BatchSliceChecker::begin_expression(std::span<const Index> batch_indices) {
  if (batch_indices.empty()) {
    end_batching();
    return;
  }

  std::size_t shared = 0;
  while (shared < std::min(m_loop_indices.size(), batch_indices.size()) &&
         batch_indices[shared] == m_loop_indices[shared]) {
    ++shared;
  }

  // Indices of the same space are fused into a single loop, so a loop nest can
  // only be continued if it covers all of them
  const std::size_t fuseable = std::ranges::distance(
      batch_indices.begin(),
      std::ranges::partition_point(batch_indices, [&](const Index &idx) {
        return idx.space() == batch_indices.front().space();
      }));

  if (!(shared >= fuseable && shared == m_loop_indices.size())) {
    end_batching();
  }

  m_loop_indices.assign(batch_indices.begin(), batch_indices.end());
}

void BatchSliceChecker::end_batching() {
  m_loop_indices.clear();
  m_persisted.clear();
}

BatchSliceChecker::Key BatchSliceChecker::key(const Tensor &tensor) {
  std::vector<IndexSpace> spaces;
  auto indices = tensor.const_indices();
  for (const Index &idx : indices) {
    spaces.push_back(idx.space());
  }
  return {std::wstring(tensor.label()), std::move(spaces)};
}

BatchSliceChecker::Slots BatchSliceChecker::slots(const Tensor &tensor) const {
  Slots result;
  std::size_t slot = 0;
  auto indices = tensor.const_indices();
  for (const Index &idx : indices) {
    if (std::ranges::find(m_loop_indices, idx) != m_loop_indices.end()) {
      result.emplace_back(slot, idx);
    }
    ++slot;
  }
  return result;
}

void BatchSliceChecker::persist(const Tensor &tensor) {
  if (m_loop_indices.empty()) {
    return;
  }
  m_persisted[key(tensor)] = slots(tensor);
}

void BatchSliceChecker::load(const Tensor &tensor) const {
  if (m_loop_indices.empty()) {
    return;
  }
  const auto it = m_persisted.find(key(tensor));
  if (it == m_persisted.end() || it->second == slots(tensor)) {
    return;
  }

  throw Exception(
      "Cannot load " + detail::describe(tensor) +
      " inside a batching loop: it was persisted in this loop with its loop "
      "indices in different slots, so the load would read batches that "
      "belong to other iterations of the loop. Evaluate this expression "
      "outside of the loop (or do not batch the permuted indices).");
}

}  // namespace sequant
