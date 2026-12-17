#ifndef SEQUANT_EXTERNAL_INTERFACE_PROCESSINGDATA_HPP
#define SEQUANT_EXTERNAL_INTERFACE_PROCESSINGDATA_HPP

#include <SeQuant/core/export/export_node.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/meta.hpp>
#include <SeQuant/core/utility/exception.hpp>

#include <optional>
#include <string_view>
#include <type_traits>
#include <variant>
#include <vector>

namespace sequant::util::extint {

struct ExpressionData {
  static constexpr std::string_view name{"ExpressionData"};

  std::vector<ResultExpr> expressions;

  bool operator==(const ExpressionData &) const = default;
};

struct ExportTreeData {
  static constexpr std::string_view name{"ExportTreeData"};

  struct Entry {
    ExportNode<> tree;
    /// The result the current tree contributes to _after symmetrizing_ over the
    /// external indices. This implies that if this is set, symmetrization is
    /// required.
    std::optional<Tensor> symm_contribution_target;
    /// In case there has been another tree computing the
    /// same result this defines whether we overwrite the previous result
    /// instead of adding to it.
    std::optional<bool> overwrite_previous = {};
    /// List of root node IDs of other expression trees that this one depends
    /// upon. This implies that these expressions need to have been computed
    /// before this one can be calculated.
    std::vector<std::size_t> dependencies = {};
    /// List of indices this expression shall be batched over
    std::vector<Index> batch_indices = {};
    /// List of (contracted) indices the computation of this expression shall
    /// be looped over, accumulating into a result that is allocated outside of
    /// the loop
    std::vector<Index> contracted_batch_indices = {};

    bool operator==(const Entry &) const = default;
  };

  std::vector<Entry> entries;

  bool operator==(const ExportTreeData &) const = default;
};

using ProcessingData = std::variant<ExpressionData, ExportTreeData>;

/// @returns A copy of @p data that shares no mutable state with it (i.e. is
/// safe to modify without affecting the original)
ExpressionData clone(const ExpressionData &data);
ExportTreeData clone(const ExportTreeData &data);

template <typename Target, typename Input>
  requires(std::is_assignable_v<std::remove_cvref_t<Input>, Target>)
decltype(auto) convert_data(Input &&input) {
  using RetType = decltype(meta::forward_like<Input>(std::declval<Target>()));

  return std::visit(
      [](auto &&inp) -> RetType {
        using Current = std::remove_cvref_t<decltype(inp)>;
        if constexpr (std::is_same_v<Target, Current>) {
          return std::forward<decltype(inp)>(inp);
        }

        throw Exception("Can't convert " + std::string(Current::name) + " to " +
                        std::string(Target::name));
      },
      std::forward<Input>(input));
}

}  // namespace sequant::util::extint

#endif  // SEQUANT_EXTERNAL_INTERFACE_PROCESSINGDATA_HPP
