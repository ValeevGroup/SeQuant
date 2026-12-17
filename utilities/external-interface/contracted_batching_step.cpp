#include "contracted_batching_step.hpp"
#include "processing_data.hpp"
#include "processing_step_factory.hpp"

#include <SeQuant/core/export/contracted_batching.hpp>
#include <SeQuant/core/export/export_node.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/string.hpp>

#include <nlohmann/json.hpp>

#include <iostream>
#include <string>
#include <string_view>
#include <vector>

namespace sequant::util::extint {

SEQUANT_EXTINT_REGISTER_STEP_TYPE(ContractedBatchingStep);

std::string ContractedBatchingStep::kind() const {
  return "batch_contracted_indices";
}

bool ContractedBatchingStep::accepts_options() const { return true; }

bool ContractedBatchingStep::requires_options() const { return false; }

void ContractedBatchingStep::set_options(const nlohmann::json &options) {
  if (!options.is_object()) {
    throw Exception(kind() + " expects a JSON object for its options!");
  }

  for (const auto &[key, value] : options.items()) {
    if (key == "min_intermediate_size") {
      if (relative_factor_ || gap_factor_) {
        throw Exception(kind() +
                        ": 'min_intermediate_size' can't be "
                        "combined with 'relative_threshold' or "
                        "'gap_factor'");
      }
      if (!value.is_number() || value.get<double>() < 0) {
        throw Exception("Value for option '" + key + "' for " + kind() +
                        " expects a non-negative number");
      }
      min_intermediate_size_ = value.get<double>();
      min_intermediate_size_set_ = true;
    } else if (key == "relative_threshold") {
      if (!value.is_number() || value.get<double>() <= 0) {
        throw Exception("Value for option '" + key + "' for " + kind() +
                        " expects a positive number");
      }
      if (min_intermediate_size_set_ || gap_factor_) {
        throw Exception(kind() +
                        ": 'relative_threshold' can't be "
                        "combined with 'min_intermediate_size' or "
                        "'gap_factor'");
      }
      relative_factor_ = value.get<double>();
    } else if (key == "gap_factor") {
      if (!value.is_number() || value.get<double>() <= 1) {
        throw Exception("Value for option '" + key + "' for " + kind() +
                        " expects a number larger than 1");
      }
      if (min_intermediate_size_set_ || relative_factor_) {
        throw Exception(kind() +
                        ": 'gap_factor' can't be combined with "
                        "'min_intermediate_size' or 'relative_threshold'");
      }
      gap_factor_ = value.get<double>();
    } else if (key == "report_peaks") {
      if (!value.is_boolean()) {
        throw Exception("Value for option '" + key + "' for " + kind() +
                        " expects a boolean");
      }
      report_peaks_ = value.get<bool>();
    } else if (key == "relative_baseline") {
      if (!value.is_string()) {
        throw Exception("Value for option '" + key + "' for " + kind() +
                        " expects a string");
      }
      const std::string name = value.get<std::string>();
      if (name == "median") {
        baseline_ = ContractedBatchingOptions::RelativeSize::Baseline::Median;
      } else if (name == "mean") {
        baseline_ = ContractedBatchingOptions::RelativeSize::Baseline::Mean;
      } else {
        throw Exception("Unknown value '" + name + "' for option '" + key +
                        "' for " + kind() + " (expected 'median' or 'mean')");
      }
    } else if (key == "first_gap") {
      if (!value.is_boolean()) {
        throw Exception("Value for option '" + key + "' for " + kind() +
                        " expects a boolean");
      }
      first_gap_ = value.get<bool>();
    } else if (key == "max_batched") {
      if (!value.is_number_integer() || value.get<long long>() < 1) {
        throw Exception("Value for option '" + key + "' for " + kind() +
                        " expects a positive integer");
      }
      max_batched_ = value.get<std::size_t>();
    } else {
      throw Exception("Unknown option key for " + kind() + ": '" + key + "'");
    }
  }

  if (options.contains("relative_baseline") && !relative_factor_) {
    throw Exception(kind() +
                    ": 'relative_baseline' requires 'relative_threshold'");
  }
  for (const char *key : {"first_gap", "report_peaks"}) {
    if (options.contains(key) && !gap_factor_) {
      throw Exception(kind() + ": '" + key + "' requires 'gap_factor'");
    }
  }
}

std::size_t ContractedBatchingStep::process(
    std::string_view id_prefix, std::size_t id_start, ExecutionContext &ctx,
    WorkingCopy<ExportTreeData> &input) {
  ContractedBatchingOptions options;
  if (relative_factor_) {
    options.criterion =
        ContractedBatchingOptions::RelativeSize{*relative_factor_, baseline_};
  } else if (gap_factor_) {
    options.criterion =
        ContractedBatchingOptions::PeakGap{*gap_factor_, first_gap_};
  } else {
    options.criterion =
        ContractedBatchingOptions::AbsoluteSize{min_intermediate_size_};
  }
  options.max_batched = max_batched_;

  std::vector<const ExportNode<> *> trees;
  for (const ExportTreeData::Entry &entry : input.data.entries) {
    trees.push_back(&entry.tree);
  }
  const std::vector<ContractedBatchingResult> results =
      select_contracted_batch_indices(trees, options);

  bool changed = false;
  for (std::size_t i = 0; i < results.size(); ++i) {
    const ContractedBatchingResult &result = results[i];
    const ExportNode<> &tree = *trees[i];

    if (report_peaks_ && gap_factor_) {
      std::cerr << "[" << id_prefix << "] peak " << result.peak << " floor "
                << result.floor << " "
                << (!result.indices.empty() ? "BATCHED "
                    : result.has_sum        ? "kept(sum) "
                    : !result.batchable     ? "kept(nobatch) "
                                            : "kept ")
                << (tree->is_tensor() ? toUtf8(tree->as_tensor().label())
                                      : std::string("<non-tensor>"))
                << "\n";
    }

    if (!result.indices.empty()) {
      input.data.entries[i].contracted_batch_indices = result.indices;
      changed = true;
    }
  }

  if (!changed) {
    return 0;
  }

  ctx.set_data(id_prefix, id_start, std::move(input.data));

  return 1;
}

bool ContractedBatchingStep::alias_unchanged_inputs() const { return true; }

}  // namespace sequant::util::extint
