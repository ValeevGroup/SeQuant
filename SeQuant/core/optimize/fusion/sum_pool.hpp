#ifndef SEQUANT_CORE_OPTIMIZE_FUSION_SUM_POOL_HPP
#define SEQUANT_CORE_OPTIMIZE_FUSION_SUM_POOL_HPP

#include <SeQuant/core/optimize/fusion/graph.hpp>

#include <map>
#include <optional>
#include <string>
#include <tuple>
#include <vector>

namespace sequant::opt::fusion {

/// The sums that fusion forms, each identified up to a factor and the names of
/// its indices. A sum is stood in for by a tensor without any symmetry, such
/// that it can be a factor like any other tensor.
class SumPool {
 public:
  /// @param externals the open indices of the whole expression with their
  /// colors
  explicit SumPool(IndexColors externals);

  struct Reference {
    /// the tensor that stands for the sum
    ExprPtr placeholder;
    /// the sum is this multiple of the one that the placeholder stands for
    Constant::scalar_type scale;
  };

  /// @param summands terms with an evaluation order and no symmetrizer
  /// @param open their open indices
  /// @returns nothing if the summands cancel
  [[nodiscard]] std::optional<Reference> intern(
      std::vector<Term> summands, const container::svector<Index> &open);

  /// A sum in the pool
  struct Entry {
    std::vector<Term> summands;
    /// the open indices of the summands, in canonical order
    container::svector<Index> slots;
    /// where each of the slots is in the braketaux() of the placeholder
    container::svector<std::size_t> positions;
    /// the coefficient of the canonically first summand
    Constant::scalar_type leading;
  };

  /// @returns the sum that @p tensor stands for, or null if it is none
  [[nodiscard]] const Entry *find(const Tensor &tensor) const;

 private:
  /// value id, scalar factors and coefficient of a summand
  using Summand = std::tuple<std::size_t, std::wstring, rational, rational>;

  IndexColors externals_;
  ValueTable values_;
  std::map<std::vector<Summand>, std::size_t> ids_;
  std::map<std::wstring, Entry, std::less<>> entries_;
};

}  // namespace sequant::opt::fusion

#endif  // SEQUANT_CORE_OPTIMIZE_FUSION_SUM_POOL_HPP
