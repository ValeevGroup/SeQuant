#ifndef SEQUANT_CORE_OPTIMIZE_FACTORIZE_NETWORK_HPP
#define SEQUANT_CORE_OPTIMIZE_FACTORIZE_NETWORK_HPP

// Tensor networks of the terms of factorize(), their identities and prices;
// internal to factorize(). See doc/developer/fusion.rst

#include <SeQuant/core/container.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/optimize/cost_model.hpp>
#include <SeQuant/core/optimize/fusion/graph.hpp>
#include <SeQuant/core/optimize/options.hpp>
#include <SeQuant/core/runtime.hpp>
#include <atomic>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <mutex>
#include <optional>
#include <unordered_set>
#include <vector>

namespace sequant::opt::detail::factorization {

using Scalar = Constant::scalar_type;

using Tensors = container::svector<ExprPtr>;

using Externals = container::set<Index>;

/// terms with more tensors are not factorized: the work per term is
/// exponential in their number
constexpr std::size_t max_tensors = 10;

/// a set of the tensors of a term
using Subset = std::uint32_t;

/// a set of the indices of a term, by their positions in Shape::indices
using Mask = std::uint64_t;

/// the extents and prices of a cost
struct Prices {
  std::function<std::size_t(const Index &)> extent;
  RooflineParams roofline;
  /// OptimizeOptions::is_hamiltonian_tensor, which the factors are ranked by
  std::function<bool(const Tensor &)> hamiltonian = {};
  /// empty unless work on volatile tensors weighs more, see
  /// OptimizeOptions::volatile_weight
  std::function<bool(const Tensor &)> is_volatile = {};
  double volatile_weight = 1;

  static Prices of(const OptimizeOptions &opts);

  template <typename Indices>
  double volume(const Indices &indices) const {
    double result = 1;
    for (const Index &idx : indices) result *= static_cast<double>(extent(idx));
    return result;
  }

  double contraction(const IndexSet &all, double operands_and_result) const;
};

std::shared_ptr<const fusion::Node> node_of(const Tensors &tensors, Subset m);

Tensors pick(const Tensors &tensors, Subset m);

/// @returns the indices that occur once among the tensors in @p m
IndexSet lone_indices(const Tensors &tensors, Subset m);

/// @returns what identifies the product of the tensors in @p m, which leaves
/// @p open open, up to the names of all its indices, if it has an identity
std::optional<std::size_t> network_id(fusion::ValueTable &values,
                                      const Tensors &tensors, Subset m,
                                      const IndexSet &open);

/// a hash of the labels and index spaces of the tensors in @p m
std::size_t shape_hash(const Tensors &tensors, Subset m);

/// A product that is computed, identified once for all its uses
struct Computed {
  /// see network_id()
  std::size_t id;
  /// see shape_hash()
  std::size_t shape;
};

/// Identities of products that are shared by all who ask. Thread safe.
class Networks {
 public:
  std::optional<std::size_t> id(const Tensors &tensors, Subset m,
                                const IndexSet &open);

  std::optional<Computed> computed(const Tensors &product);

 private:
  std::mutex mutex_;
  fusion::ValueTable values_;
};

/// The values that are computed already. Thread safe.
class Available {
 public:
  Available(Networks &networks, const std::vector<Computed> &products);

  template <typename Shape>
  bool contains(const Shape &shape, const Tensors &tensors, Subset m) const {
    // canonicalizing is expensive and serialized, most products can be ruled
    // out by the tensors they are made of
    if (!shapes_.contains(shape_hash(tensors, m))) return false;
    const auto id = networks_.id(tensors, m, shape.open_indices(m));
    return id && ids_.contains(*id);
  }

 private:
  Networks &networks_;
  std::unordered_set<std::size_t> ids_;
  std::unordered_set<std::size_t> shapes_;
};

/// runs @p job (i) for every i below @p n on num_threads() threads, in order
/// of i. Unlike sequant::for_each, this needs no parallel standard library.
template <typename Job>
void run_in_parallel(std::size_t n, const Job &job) {
  std::atomic<std::size_t> next = 0;
  parallel_do([&](int) {
    for (std::size_t i = next++; i < n; i = next++) job(i);
  });
}

}  // namespace sequant::opt::detail::factorization

#endif  // SEQUANT_CORE_OPTIMIZE_FACTORIZE_NETWORK_HPP
