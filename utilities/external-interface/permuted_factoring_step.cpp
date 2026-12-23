#include "permuted_factoring_step.hpp"
#include "processing_data.hpp"
#include "processing_step_factory.hpp"

#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/io/serialization/serialization.hpp>
#include <SeQuant/core/optimize/optimize.hpp>
#include <SeQuant/core/optimize/permuted_factoring.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/string.hpp>

#include <nlohmann/json.hpp>

#include <fstream>
#include <functional>
#include <iostream>
#include <string>
#include <string_view>

namespace sequant::util::extint {

namespace {

/// @returns whether the difference of the two expressions vanishes
bool equivalent(const ExprPtr &lhs, const ExprPtr &rhs) {
  ExprPtr diff =
      ex<Sum>(ExprPtrList{lhs->clone(), ex<Product>(Constant::scalar_type{-1},
                                                    ExprPtrList{rhs->clone()},
                                                    Product::Flatten::No)});
  expand(diff);
  simplify(diff);
  return (diff->is<Constant>() && diff->as<Constant>().value() == 0) ||
         (diff->is<Sum>() && diff->as<Sum>().size() == 0);
}

}  // namespace

SEQUANT_EXTINT_REGISTER_STEP_TYPE(PermutedFactoringStep);

std::string PermutedFactoringStep::kind() const {
  return "factor_permuted_terms";
}

bool PermutedFactoringStep::accepts_options() const { return true; }

bool PermutedFactoringStep::requires_options() const { return false; }

void PermutedFactoringStep::set_options(const nlohmann::json &options) {
  if (!options.is_object()) {
    throw Exception(kind() + " expects a JSON object for its options!");
  }

  for (const auto &[key, value] : options.items()) {
    if (key == "dump") {
      if (!value.is_string()) {
        throw Exception("Value for option '" + key + "' for " + kind() +
                        " expects a string");
      }
      dump_ = value.get<std::string>();
    } else if (key == "verify" || key == "report" ||
               key == "check_optimizable") {
      if (!value.is_boolean()) {
        throw Exception("Value for option '" + key + "' for " + kind() +
                        " expects a boolean");
      }
      (key == "verify"   ? verify_
       : key == "report" ? report_
                         : check_optimizable_) = value.get<bool>();
    } else {
      throw Exception("Unknown option key for " + kind() + ": '" + key + "'");
    }
  }
}

std::size_t PermutedFactoringStep::process(std::string_view id_prefix,
                                           std::size_t id_start,
                                           ExecutionContext &ctx,
                                           WorkingCopy<ExpressionData> &input) {
  for (ResultExpr &result : input.data.expressions) {
    // Only keep what the optimizer is able to process (the layout of a sum
    // factor in a tensor network is fixed by its first summand)
    const auto optimizable = [&](const ExprPtr &product) {
      ResultExpr probe = result;
      probe = ex<Sum>(ExprPtrList{product->clone()});
      try {
        optimize(probe);
        return true;
      } catch (const std::exception &e) {
        if (report_) {
          std::cerr << "[" << id_prefix
                    << "] group rejected by optimize: " << e.what() << "\n";
        }
        return false;
      }
    };

    PermutedFactoringStats stats;
    const ExprPtr original = result.expression();
    ExprPtr factored = factor_permuted_terms(
        original, &stats,
        check_optimizable_ ? optimizable
                           : std::function<bool(const ExprPtr &)>{});
    if (report_) {
      std::cerr << "[" << id_prefix << "] " << toUtf8(result.label()) << ": "
                << stats.groups << " groups, " << stats.terms_merged << " of "
                << (original->is<Sum>() ? original->as<Sum>().size() : 1)
                << " terms merged (max group size " << stats.max_group_size
                << ")\n";
    }
    if (stats.groups == 0) {
      continue;
    }
    if (verify_ && !equivalent(original, factored)) {
      throw Exception(kind() +
                      ": factored expression differs from the original for "
                      "result " +
                      toUtf8(result.label()));
    }

    result = factored;
    if (!dump_.empty()) {
      std::wofstream out(dump_, std::ios::app);
      out << io::serialization::to_string(result, {}) << L"\n";
    }
  }

  if (input.unchanged()) {
    return 0;
  }

  ctx.set_data(id_prefix, id_start, std::move(input.data));

  return 1;
}

}  // namespace sequant::util::extint
