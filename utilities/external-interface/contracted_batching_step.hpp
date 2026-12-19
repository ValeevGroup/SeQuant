#ifndef SEQUANT_EXTERNAL_INTERFACE_CONTRACTED_BATCHING_STEP_HPP
#define SEQUANT_EXTERNAL_INTERFACE_CONTRACTED_BATCHING_STEP_HPP

#include "execution_context.hpp"
#include "processing_data.hpp"
#include "processing_step.hpp"

#include <SeQuant/core/export/contracted_batching.hpp>

#include <nlohmann/json_fwd.hpp>

#include <cstddef>
#include <optional>
#include <string>
#include <string_view>

namespace sequant::util::extint {

/// Selects, for every expression whose largest intermediate exceeds a size
/// threshold, a contracted index to loop over. The result of the expression is
/// then accumulated over the iterations of that loop, which shrinks the largest
/// intermediate by the number of batches without increasing the FLOP count.
class ContractedBatchingStep
    : public OneByOneProcessingStep<ExportTreeData, true,
                                    InputAccess::WorkingCopy> {
 public:
  std::string kind() const override;

  bool accepts_options() const override;
  bool requires_options() const override;
  void set_options(const nlohmann::json &options) override;

 protected:
  std::size_t process(std::string_view id_prefix, std::size_t id_start,
                      ExecutionContext &ctx,
                      WorkingCopy<ExportTreeData> &input) override;

  bool alias_unchanged_inputs() const override;

 private:
  /// Intermediates with at least this many elements trigger batching
  double min_intermediate_size_ = 1e9;
  /// If set, replaces the absolute threshold: intermediates with more than
  /// this factor times the median (or mean) tensor size (over all tensors
  /// occurring in the processed expressions) trigger batching
  std::optional<double> relative_factor_;
  bool min_intermediate_size_set_ = false;
  /// If set, replaces the other criteria: the expressions with the largest
  /// estimated peak memory are batched, up to the first point where the next
  /// expression's peak is smaller by at least this factor
  std::optional<double> gap_factor_;
  /// Select by the first gap in the sorted peaks instead of the global floor
  bool first_gap_ = false;
  /// Whether to print the largest estimated expression peaks to stderr
  bool report_peaks_ = false;
  /// Statistic of the tensor sizes that relative_factor_ refers to
  ContractedBatchingOptions::RelativeSize::Baseline baseline_ =
      ContractedBatchingOptions::RelativeSize::Baseline::Median;
  /// Maximum number of contracted indices to batch over per expression
  std::size_t max_batched_ = 1;
};

}  // namespace sequant::util::extint

#endif
