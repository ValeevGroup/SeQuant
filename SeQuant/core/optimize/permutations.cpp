#include <SeQuant/core/optimize/permutations.hpp>

#include <SeQuant/core/reserved.hpp>

#include <range/v3/range/conversion.hpp>

#include <algorithm>
#include <numeric>
#include <utility>

namespace sequant::opt {
namespace {

/// @returns the permutations of @p n positions, with their signs
std::vector<std::pair<std::vector<std::size_t>, int>> permutations_of(
    std::size_t n) {
  std::vector<std::size_t> p(n);
  std::iota(p.begin(), p.end(), std::size_t{0});
  std::vector<std::pair<std::vector<std::size_t>, int>> result;
  do {
    int sign = 1;
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = i + 1; j < n; ++j)
        if (p[i] > p[j]) sign = -sign;
    result.emplace_back(p, sign);
  } while (std::next_permutation(p.begin(), p.end()));
  return result;
}

/// Adds to @p map what moves @p indices [i] to the place of @p indices [p[i]]
/// @returns false if that would exchange indices of different kinds
bool permute(container::map<Index, Index> &map,
             const container::svector<Index> &indices,
             const std::vector<std::size_t> &p) {
  for (std::size_t i = 0; i < p.size(); ++i) {
    const Index &from = i < indices.size() ? indices[i] : Index{};
    const Index &to = p[i] < indices.size() ? indices[p[i]] : Index{};
    if (from == to) continue;
    if (!from.nonnull() || !to.nonnull() || from.space() != to.space() ||
        from.has_proto_indices() || to.has_proto_indices())
      return false;
    map.emplace(from, to);
  }
  return true;
}

}  // namespace

bool detail::is_symmetrization_operator(const ExprPtr &expr) {
  if (!expr->is<Tensor>()) return false;
  const auto label = expr->as<Tensor>().label();
  return label == reserved::symm_label() || label == reserved::antisymm_label();
}

std::vector<detail::Image> detail::images_of(const Tensor &op) {
  const auto bra = op.bra() | ranges::to<container::svector<Index>>;
  const auto ket = op.ket() | ranges::to<container::svector<Index>>;
  std::vector<Image> result;
  if (op.label() == reserved::symm_label()) {
    // Ŝ permutes columns
    for (const auto &[p, sign] :
         permutations_of(std::max(bra.size(), ket.size()))) {
      Image image;
      if (permute(image.map, bra, p) && permute(image.map, ket, p))
        result.push_back(std::move(image));
    }
  } else {
    // Â permutes bra and ket independently
    for (const auto &[b, b_sign] : permutations_of(bra.size()))
      for (const auto &[k, k_sign] : permutations_of(ket.size())) {
        Image image{.map = {}, .sign = b_sign * k_sign};
        if (permute(image.map, bra, b) && permute(image.map, ket, k))
          result.push_back(std::move(image));
      }
  }
  return result;
}

ExprPtr detail::permuted(const ExprPtr &expr, const Image &image) {
  ExprPtr result = expr->clone();
  if (!image.map.empty()) {
    if (result->is<Tensor>())
      result->as<Tensor>().transform_indices(image.map);
    else
      result->visit(
          [&image](ExprPtr &f) {
            if (f->is<Tensor>()) f->as<Tensor>().transform_indices(image.map);
          },
          /*atoms_only=*/true);
  }
  return result;
}

}  // namespace sequant::opt
