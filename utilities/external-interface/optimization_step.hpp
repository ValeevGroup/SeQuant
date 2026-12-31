#ifndef SEQUANT_EXTERNAL_INTERFACE_OPTIMIZATIONSTEP_HPP
#define SEQUANT_EXTERNAL_INTERFACE_OPTIMIZATIONSTEP_HPP

#include "execution_context.hpp"
#include "filter_step.hpp"
#include "merge_inputs.hpp"
#include "processing_data.hpp"
#include "processing_step.hpp"

#include <SeQuant/core/optimize/factorize.hpp>
#include <SeQuant/core/optimize/options.hpp>

#include <nlohmann/json_fwd.hpp>

#include <functional>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace sequant::util::extint {

class OptimizationStep
    : public OneByOneProcessingStep<ExpressionData, true,
                                    InputAccess::WorkingCopy> {
 public:
  OptimizationStep();

  std::string kind() const override;

  bool accepts_options() const override;
  bool requires_options() const override;
  void set_options(const nlohmann::json &options) override;

  std::size_t run(std::string_view step_id, ExecutionContext &ctx,
                  const std::vector<std::string_view> &inputs = {}) override;

 protected:
  OptimizeOptions options_;

  std::size_t process(std::string_view id_prefix, std::size_t id_start,
                      ExecutionContext &ctx,
                      WorkingCopy<ExpressionData> &input) override;

 private:
  struct ReplayOptions {
    std::shared_ptr<const ExpressionFilter> is_volatile;
    std::string intermediate_label = "Persistent";
    std::string persistent_id = "persistent";
    std::string volatile_id = "volatile";
  };

  std::optional<ReplayOptions> replay_;

  /// Global optimization: all summands that end up in one CSE scope are
  /// optimized jointly (see OptimizeOptions::global)
  struct GlobalSettings {
    opt::GlobalMethod method = opt::CoordinateDescent{};
    opt::Acceptance acceptance = opt::StrictAcceptance{};
    MergeInputs merge;
    bool report = false;
    /// seconds between progress lines; unset: none
    std::optional<double> progress;
    bool share_subexpressions = true;
    bool fuse = false;
    bool factor_moves = true;
    bool factored_first = true;
    bool table_moves = true;
    bool rebuild_moves = true;
    std::optional<std::size_t> max_summands_for_costly_moves =
        opt::GlobalOptimizationOptions{}.max_summands_for_costly_moves;
    bool factorize_start = false;
    std::size_t factorize_start_groupings = 4;
    opt::Restarts restarts;
    double flops_per_element_access = RooflineParams{}.flops_per_element_access;
  };
  std::optional<GlobalSettings> global_;

  /// Factorization of all expressions of one scope together (see
  /// opt::factorize)
  struct FactorizeSettings {
    opt::FactorizationOptions search;
    MergeInputs merge;
    bool report = false;
    double flops_per_element_access = RooflineParams{}.flops_per_element_access;
  };
  std::optional<FactorizeSettings> factorize_;

  using Datasets = std::vector<ExecutionContext::Data<ProcessingData>>;
  using WorkingCopies = std::vector<WorkingCopy<ExpressionData>>;

  void set_global_options(const nlohmann::json &options);
  void set_factorize_options(const nlohmann::json &options);
  void apply_factorize(std::string_view step_id, const Datasets &datasets,
                       WorkingCopies &working);
  /// passes all inputs to @p apply at once and writes them to one output each
  std::size_t run_jointly(
      std::string_view step_id, ExecutionContext &ctx,
      const std::vector<std::string_view> &inputs,
      const std::function<void(const Datasets &, WorkingCopies &)> &apply);
  void apply_global(
      std::string_view step_id,
      const std::vector<ExecutionContext::Data<ProcessingData>> &datasets,
      std::vector<WorkingCopy<ExpressionData>> &working);
  std::size_t run_global(std::string_view step_id, ExecutionContext &ctx,
                         const std::vector<std::string_view> &inputs);

  void set_replay_options(const nlohmann::json &options);
  void set_batch_options(const nlohmann::json &options);
  void check_batch_spaces() const;

  std::set<std::string> batch_labels_;
};

}  // namespace sequant::util::extint

#endif  // SEQUANT_EXTERNAL_INTERFACE_OPTIMIZATIONSTEP_HPP
