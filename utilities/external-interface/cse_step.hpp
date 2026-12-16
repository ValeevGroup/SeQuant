#ifndef SEQUANT_EXTERNAL_INTERFACE_CSESTEP_HPP
#define SEQUANT_EXTERNAL_INTERFACE_CSESTEP_HPP

#include "execution_context.hpp"
#include "processing_data.hpp"
#include "processing_step.hpp"

#include <SeQuant/core/space.hpp>

#include <nlohmann/json_fwd.hpp>

#include <string>
#include <string_view>
#include <vector>

namespace sequant::util::extint {

/// Settings of the cse step that are independent of how inputs are grouped
struct CSESettings {
  std::size_t min_usage = 2;
  /// Look for common subexpressions inside intermediates too
  bool nested = true;
};

class CSEStep : public OneByOneProcessingStep<ExportTreeData, true,
                                              InputAccess::WorkingCopy> {
 public:
  std::string kind() const override;

  bool accepts_options() const override;
  bool requires_options() const override;
  void set_options(const nlohmann::json &options) override;

  std::size_t run(std::string_view step_id, ExecutionContext &ctx,
                  const std::vector<std::string_view> &inputs = {}) override;

 protected:
  std::size_t process(std::string_view id_prefix, std::size_t id_start,
                      ExecutionContext &ctx,
                      WorkingCopy<ExportTreeData> &input) override;

  bool alias_unchanged_inputs() const override;

 private:
  bool merge_all_ = false;
  std::vector<std::vector<std::string>> merge_groups_;
  CSESettings settings_;
};

}  // namespace sequant::util::extint

#endif  // SEQUANT_EXTERNAL_INTERFACE_CSESTEP_HPP
