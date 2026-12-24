#ifndef SEQUANT_EXTERNAL_INTERFACE_PERMUTEDFACTORINGSTEP_HPP
#define SEQUANT_EXTERNAL_INTERFACE_PERMUTEDFACTORINGSTEP_HPP

#include "execution_context.hpp"
#include "processing_data.hpp"
#include "processing_step.hpp"

#include <nlohmann/json_fwd.hpp>

#include <cstddef>
#include <string>
#include <string_view>

namespace sequant::util::extint {

/// Replaces groups of terms that only differ in the index order of one tensor
/// by a product with a sum of the permuted tensors,
/// `c1 R T[p1] + c2 R T[p2] -> R (c1 T[p1] + c2 T[p2])` (see
/// opt::fusion_candidates)
class PermutedFactoringStep
    : public OneByOneProcessingStep<ExpressionData, true,
                                    InputAccess::WorkingCopy> {
 public:
  std::string kind() const override;

  bool accepts_options() const override;
  bool requires_options() const override;
  void set_options(const nlohmann::json &options) override;

 protected:
  std::size_t process(std::string_view id_prefix, std::size_t id_start,
                      ExecutionContext &ctx,
                      WorkingCopy<ExpressionData> &input) override;

 private:
  bool verify_ = false;
  bool report_ = false;
  /// reject groups whose factored form the optimizer cannot process
  bool check_optimizable_ = true;
  std::string dump_;
};

}  // namespace sequant::util::extint

#endif  // SEQUANT_EXTERNAL_INTERFACE_PERMUTEDFACTORINGSTEP_HPP
