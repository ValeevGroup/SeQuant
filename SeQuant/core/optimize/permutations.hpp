#ifndef SEQUANT_CORE_OPTIMIZE_PERMUTATIONS_HPP
#define SEQUANT_CORE_OPTIMIZE_PERMUTATIONS_HPP

#include <SeQuant/core/container.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index.hpp>

#include <vector>

namespace sequant::opt::detail {

/// whether @p expr is an (anti)symmetrizer
[[nodiscard]] bool is_symmetrization_operator(const ExprPtr &expr);

/// A permutation of the external indices under which a (anti)symmetrized term
/// is invariant up to its sign
struct Image {
  container::map<Index, Index> map;
  int sign = 1;
};

/// @returns the permutations of @p op, the identity first. Indices of different
/// spaces are not exchanged.
[[nodiscard]] std::vector<Image> images_of(const Tensor &op);

/// @returns @p expr, an expression of tensors, with the indices of @p image
/// exchanged; its sign is not applied
[[nodiscard]] ExprPtr permuted(const ExprPtr &expr, const Image &image);

}  // namespace sequant::opt::detail

#endif  // SEQUANT_CORE_OPTIMIZE_PERMUTATIONS_HPP
