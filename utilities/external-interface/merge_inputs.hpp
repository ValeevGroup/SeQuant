#ifndef SEQUANT_EXTERNAL_INTERFACE_MERGE_INPUTS_HPP
#define SEQUANT_EXTERNAL_INTERFACE_MERGE_INPUTS_HPP

#include "execution_context.hpp"
#include "processing_data.hpp"

#include <nlohmann/json_fwd.hpp>

#include <cstddef>
#include <string>
#include <string_view>
#include <vector>

namespace sequant::util::extint {

/// The "merge_inputs" option of steps that process several inputs together:
/// either a boolean (merge all inputs) or a list of groups of input IDs, where
/// every group is merged separately. Inputs in no group are not merged.
struct MergeInputs {
  bool all = false;
  std::vector<std::vector<std::string>> groups;

  /// @returns whether any inputs are to be merged
  bool enabled() const { return all || !groups.empty(); }

  /// @returns the number of groups that inputs can be assigned to
  std::size_t size() const { return all ? 1 : groups.size(); }

  /// Sets the merge settings from the JSON value of the option
  /// @param option The name of the option (for error messages)
  /// @param step The kind of the step (for error messages)
  void set(const nlohmann::json &value, std::string_view option,
           std::string_view step);

  /// @returns For every dataset the index of the group it belongs to or size()
  /// if it belongs to none
  std::vector<std::size_t> assign(
      const std::vector<ExecutionContext::Data<ProcessingData>> &datasets,
      std::string_view step) const;
};

}  // namespace sequant::util::extint

#endif
