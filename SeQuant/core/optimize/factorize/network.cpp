#include <SeQuant/core/optimize/factorize/network.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <algorithm>
#include <cmath>
#include <string_view>

namespace sequant::opt::detail::factorization {

Prices Prices::of(const OptimizeOptions &opts) {
  std::function<std::size_t(const Index &)> extent = opts.idx_to_extent;
  if (!extent)
    extent = [](const Index &idx) -> std::size_t {
      return idx.basis().extent();
    };
  Prices result{.extent = std::move(extent),
                .roofline = opts.roofline,
                .hamiltonian = opts.is_hamiltonian_tensor};
  if (opts.batch_policy.is_volatile_leaf && opts.volatile_weight > 1) {
    result.is_volatile = opts.batch_policy.is_volatile_leaf;
    result.volatile_weight = opts.volatile_weight;
  }
  return result;
}

double Prices::contraction(const IndexSet &all,
                           double operands_and_result) const {
  return sequant::opt::detail::roofline_op_cost(
      volume(all), operands_and_result, operands_and_result, roofline);
}

std::shared_ptr<const fusion::Node> node_of(const Tensors &tensors, Subset m) {
  std::shared_ptr<const fusion::Node> node;
  for (std::size_t t = 0; t < tensors.size(); ++t)
    if (m >> t & 1)
      node = fusion::make_node(std::move(node), fusion::make_node(tensors[t]));
  return node;
}

Tensors pick(const Tensors &tensors, Subset m) {
  Tensors result;
  for (std::size_t t = 0; t < tensors.size(); ++t)
    if (m >> t & 1) result.push_back(tensors[t]);
  return result;
}

IndexSet lone_indices(const Tensors &tensors, Subset m) {
  container::map<Index, std::size_t> uses;
  for (const ExprPtr &x : pick(tensors, m))
    for (const Index &idx : fusion::indices_of(Tensors{x})) ++uses[idx];
  IndexSet result;
  for (const auto &[idx, n] : uses)
    if (n == 1) result.insert(idx);
  return result;
}

std::optional<std::size_t> network_id(fusion::ValueTable &values,
                                      const Tensors &tensors, Subset m,
                                      const IndexSet &open) {
  fusion::IndexColors colors;
  for (const Index &idx : open) colors.emplace(idx, 1);
  const auto node = node_of(tensors, m);
  try {
    return values.value(*node, *node, colors).id;
  } catch (const Exception &) {
    return std::nullopt;
  }
}

std::size_t shape_hash(const Tensors &tensors, Subset m) {
  std::size_t result = 0;
  for (std::size_t t = 0; t < tensors.size(); ++t) {
    if (!(m >> t & 1)) continue;
    const auto &tensor = tensors[t]->as<Tensor>();
    std::size_t one = std::hash<std::wstring_view>{}(tensor.label());
    // independent of the order of the slots, which symmetries may change
    for (const Index &idx : tensor.braketaux())
      if (idx.nonnull())
        one += std::hash<std::wstring_view>{}(idx.space().base_key()) * 31;
    // independent of the order of the tensors
    result += one * 0x9e3779b97f4a7c15ULL;
  }
  return result;
}

std::optional<std::size_t> Networks::id(const Tensors &tensors, Subset m,
                                        const IndexSet &open) {
  const std::lock_guard lock(mutex_);
  return network_id(values_, tensors, m, open);
}

std::optional<Computed> Networks::computed(const Tensors &product) {
  if (product.size() > max_tensors) return std::nullopt;
  const Subset all = (Subset{1} << product.size()) - 1;
  const auto i = id(product, all, lone_indices(product, all));
  if (!i) return std::nullopt;
  return Computed{.id = *i, .shape = shape_hash(product, all)};
}

Available::Available(Networks &networks, const std::vector<Computed> &products)
    : networks_(networks) {
  for (const Computed &c : products) {
    ids_.insert(c.id);
    shapes_.insert(c.shape);
  }
}

}  // namespace sequant::opt::detail::factorization
