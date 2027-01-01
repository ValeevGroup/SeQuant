#include "optimization_step.hpp"
#include "merge_inputs.hpp"
#include "processing_data.hpp"
#include "processing_step_factory.hpp"
#include "utils.hpp"

#include <range/v3/view/concat.hpp>

#include <SeQuant/core/eval/eval_expr.hpp>
#include <SeQuant/core/eval/eval_node_compare.hpp>
#include <SeQuant/core/export/export.hpp>
#include <SeQuant/core/export/export_node.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/optimize/common_subexpression_elimination.hpp>
#include <SeQuant/core/optimize/optimize.hpp>
#include <SeQuant/core/utility/expr.hpp>
#include <SeQuant/core/utility/expr_matcher.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/string.hpp>

#include <nlohmann/json.hpp>

#include <algorithm>
#include <iostream>
#include <iterator>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <string_view>
#include <utility>

namespace sequant::util::extint {

SEQUANT_EXTINT_REGISTER_STEP_TYPE(OptimizationStep);

std::string OptimizationStep::kind() const { return "optimize"; }

bool OptimizationStep::accepts_options() const { return true; }

bool OptimizationStep::requires_options() const { return false; }

namespace {

/// The value of \p v that is named by \p names, the alternatives of the option
/// \p what
template <typename Enum, std::size_t N>
Enum parse_enum(const nlohmann::json &v,
                const std::pair<const char *, Enum> (&names)[N],
                const std::string &what) {
  std::string expected;
  for (const auto &[text, value] : names) {
    if (v.is_string() && v.get<std::string>() == text) return value;
    expected += std::string(expected.empty() ? "'" : ", '") + text + "'";
  }
  throw Exception(what + " must be one of " + expected);
}

opt::Genetic parse_genetic(const nlohmann::json &options,
                           const std::string &name) {
  using Genetic = opt::Genetic;
  static constexpr std::pair<const char *, std::size_t Genetic::*> counts[] = {
      {"max_blocks", &Genetic::max_blocks},
      {"max_candidates_per_term", &Genetic::max_candidates_per_term},
      {"max_candidates_total", &Genetic::max_candidates_total},
      {"genes_per_mutation", &Genetic::genes_per_mutation},
      {"patience", &Genetic::patience},
      {"restarts", &Genetic::restarts}};
  static constexpr std::pair<const char *, std::size_t Genetic::*>
      positive_counts[] = {{"beam_width", &Genetic::beam_width},
                           {"population", &Genetic::population},
                           {"generations", &Genetic::generations},
                           {"reproduction", &Genetic::reproduction},
                           {"tournament", &Genetic::tournament}};
  static constexpr std::pair<const char *, double Genetic::*> percentages[] = {
      {"mutation", &Genetic::mutation},
      {"min_mutation", &Genetic::min_mutation},
      {"exchange", &Genetic::exchange},
      {"block_mutation", &Genetic::block_mutation},
      {"discovery", &Genetic::discovery},
      {"discovery_bias", &Genetic::discovery_bias},
      {"local_search", &Genetic::local_search}};
  static constexpr std::pair<const char *, Genetic::Candidates> spaces[] = {
      {"blocks", Genetic::Candidates::Blocks},
      {"beam", Genetic::Candidates::Beam},
      {"dominant", Genetic::Candidates::Dominant},
      {"all", Genetic::Candidates::All}};
  static constexpr std::pair<const char *, Genetic::Crossover> crossovers[] = {
      {"uniform", Genetic::Crossover::Uniform},
      {"linked", Genetic::Crossover::Linked}};
  static constexpr std::pair<const char *, Genetic::LocalSearchMoves> moves[] =
      {{"terms", Genetic::LocalSearchMoves::Terms},
       {"shared", Genetic::LocalSearchMoves::Shared},
       {"both", Genetic::LocalSearchMoves::Both}};

  Genetic method;
  for (const auto &[k, v] : options.items()) {
    const std::string what =
        "Option '" + k + "' of method 'genetic' for " + name;
    const auto named = [&k](const auto &option) { return k == option.first; };
    if (auto it = std::ranges::find_if(counts, named); it != std::end(counts)) {
      if (!v.is_number_unsigned())
        throw Exception(what + " must be an unsigned integer");
      method.*it->second = v.get<std::size_t>();
    } else if (auto it = std::ranges::find_if(positive_counts, named);
               it != std::end(positive_counts)) {
      if (!v.is_number_unsigned() || v.get<std::size_t>() == 0)
        throw Exception(what + " must be a positive integer");
      method.*it->second = v.get<std::size_t>();
      if (k == "population" && method.population < 2)
        throw Exception(what + " must be at least 2");
    } else if (auto it = std::ranges::find_if(percentages, named);
               it != std::end(percentages)) {
      if (!v.is_number() || v.get<double>() < 0 || v.get<double>() > 100)
        throw Exception(what + " must be a percentage between 0 and 100");
      method.*it->second = v.get<double>();
    } else if (k == "candidates") {
      method.candidates = parse_enum(v, spaces, what);
    } else if (k == "crossover") {
      method.crossover = parse_enum(v, crossovers, what);
    } else if (k == "local_search_moves") {
      method.local_search_moves = parse_enum(v, moves, what);
    } else if (k == "initial_states") {
      if (!v.is_array() || v.empty())
        throw Exception(what + " must be a non-empty array");
      method.initial_states = {.sequential = false,
                               .coordinate_descent = false,
                               .progressive_freeze = false};
      static constexpr std::pair<const char *, bool Genetic::InitialStates::*>
          states[] = {{"sequential", &Genetic::InitialStates::sequential},
                      {"coordinate_descent",
                       &Genetic::InitialStates::coordinate_descent},
                      {"progressive_freeze",
                       &Genetic::InitialStates::progressive_freeze}};
      for (const auto &state : v)
        method.initial_states.*parse_enum(state, states, what) = true;
    } else if (k == "time_limit") {
      if (!v.is_number() || !(v.get<double>() > 0))
        throw Exception(what + " must be a positive number (of seconds)");
      method.time_limit = v.get<double>();
    } else if (k == "polish") {
      if (!v.is_boolean()) throw Exception(what + " must be a boolean");
      method.polish = v.get<bool>();
    } else if (k == "seed") {
      if (!v.is_number_unsigned())
        throw Exception(what + " must be an unsigned integer");
      method.seed = v.get<std::uint64_t>();
    } else {
      throw Exception("Unknown option '" + k + "' for method 'genetic' of " +
                      name);
    }
  }
  return method;
}

}  // namespace

void OptimizationStep::set_options(const nlohmann::json &options) {
  if (!options.is_object()) {
    throw Exception(kind() + " expects a JSON object for its options!");
  }

  bool batch_given = false;

  for (const auto &[key, value] : options.items()) {
    if (key == "objective") {
      if (!value.is_string()) {
        throw Exception("Value for " + kind() + " option '" + key +
                        "' must be a string");
      }

      if (value == "DenseFLOPs") {
        options_.objective_function = ObjectiveFunction::DenseFLOPs;
      } else if (value == "DenseTimeSpace") {
        options_.objective_function = ObjectiveFunction::DenseTimeSpace;
      } else if (value == "DenseTimeSpaceBatched") {
        options_.objective_function = ObjectiveFunction::DenseTimeSpaceBatched;
      } else {
        throw Exception("Invalid value for " + kind() + " option '" + key +
                        "': '" + value.get<std::string>() + "'");
      }
    } else if (key == "reorder_sums") {
      if (!value.is_boolean()) {
        throw Exception("Value for " + kind() + " option '" + key +
                        "' must be a boolean");
      }

      options_.reorder =
          value.get<bool>() ? ReorderSum::Reorder : ReorderSum::NoReorder;
    } else if (key == "cse") {
      if (!value.is_string()) {
        throw Exception("Value for " + kind() + " option '" + key +
                        "' must be a string");
      }

      if (value == "none") {
        options_.CSE.subnet = false;
      } else if (value == "subnet") {
        options_.CSE.subnet = true;
      } else {
        throw Exception("Invalid value for " + kind() + " option '" + key +
                        "': '" + value.get<std::string>() + "'");
      }
    } else if (key == "intermediate_size_penalty") {
      if (!value.is_number()) {
        throw Exception("Value for " + kind() + " option '" + key +
                        "' must be a number");
      }

      options_.footprint_weight = value.get<double>();
    } else if (key == "hamiltonian_tensors") {
      if (!value.is_array() ||
          !std::ranges::all_of(
              value, [](const nlohmann::json &v) { return v.is_string(); })) {
        throw Exception("Value for " + kind() + " option '" + key +
                        "' must be an array of tensor labels");
      }
      std::set<std::wstring, std::less<>> labels;
      for (const nlohmann::json &label : value)
        labels.insert(toUtf16(label.get<std::string>()));
      if (!labels.empty())
        options_.is_hamiltonian_tensor =
            [labels = std::move(labels)](const Tensor &tensor) {
              return labels.contains(tensor.label());
            };
    } else if (key == "replay") {
      set_replay_options(value);
    } else if (key == "batch") {
      set_batch_options(value);
      batch_given = true;
    } else if (key == "global") {
      set_global_options(value);
    } else if (key == "factorize") {
      set_factorize_options(value);
    } else if (key == "prune_outer_products") {
      if (!value.is_boolean()) {
        throw Exception("Value for " + kind() + " option '" + key +
                        "' must be a boolean");
      }

      options_.prune_outer_products = value.get<bool>();
    } else {
      throw Exception("Unknown option key for " + kind() + ": '" + key + "'");
    }
  }

  const ObjectiveFunction objective = options_.objective_function;
  const bool batched = objective == ObjectiveFunction::DenseTimeSpaceBatched;

  if (options_.footprint_weight != 0.0 &&
      objective != ObjectiveFunction::DenseFLOPs) {
    throw Exception(kind() +
                    " option 'intermediate_size_penalty' requires the "
                    "'DenseFLOPs' objective");
  }
  if (options_.CSE.subnet && objective != ObjectiveFunction::DenseFLOPs &&
      objective != ObjectiveFunction::DenseTimeSpace) {
    throw Exception(kind() +
                    " option 'cse' = 'subnet' requires the 'DenseFLOPs' or "
                    "'DenseTimeSpace' objective");
  }
  if (global_.has_value()) {
    if (!properties(objective).additive) {
      throw Exception(kind() +
                      " option 'global' requires an additive objective");
    }
  }
  if (factorize_.has_value() && (global_.has_value() || batched)) {
    throw Exception(kind() +
                    " option 'factorize' can not be combined with 'global' or "
                    "the 'DenseTimeSpaceBatched' objective");
  }
  if (options_.batch_policy.persistent_only && !replay_.has_value()) {
    throw Exception(kind() +
                    " option 'batch.persistent_only' requires the 'replay' "
                    "option");
  }
  if (batch_given && !batched) {
    throw Exception(kind() +
                    " option 'batch' requires the 'DenseTimeSpaceBatched' "
                    "objective");
  }
  if (batched && !batch_given) {
    throw Exception(kind() +
                    " objective 'DenseTimeSpaceBatched' requires the 'batch' "
                    "option");
  }
}

void OptimizationStep::set_factorize_options(const nlohmann::json &options) {
  const std::string name = kind() + ".factorize";
  FactorizeSettings settings;

  if (options.is_boolean()) {
    if (options.get<bool>())
      factorize_ = std::move(settings);
    else
      factorize_.reset();
    return;
  }
  if (!options.is_object()) {
    throw Exception("Value for " + kind() +
                    " option 'factorize' must be a boolean or an object");
  }

  for (const auto &[key, value] : options.items()) {
    const std::string what = "Value for option '" + key + "' for " + name;
    if (key == "merge_inputs") {
      settings.merge.set(value, key, name);
    } else if (key == "report") {
      if (!value.is_boolean()) throw Exception(what + " must be a boolean");
      settings.report = value.get<bool>();
    } else if (key == "trials" || key == "rounds" || key == "moves" ||
               key == "seed" || key == "groupings") {
      if (!value.is_number_unsigned())
        throw Exception(what + " must be an unsigned integer");
      if (key == "trials")
        settings.search.trials = value.get<std::size_t>();
      else if (key == "rounds")
        settings.search.rounds = value.get<std::size_t>();
      else if (key == "moves")
        settings.search.moves = value.get<std::size_t>();
      else if (key == "groupings")
        settings.search.groupings = value.get<std::size_t>();
      else
        settings.search.seed = value.get<std::uint64_t>();
    } else if (key == "flops_per_element_access") {
      if (!value.is_number() || value.get<double>() < 0)
        throw Exception(what + " must be a non-negative number");
      settings.flops_per_element_access = value.get<double>();
    } else {
      throw Exception("Unknown option key for " + name + ": '" + key + "'");
    }
  }

  factorize_ = std::move(settings);
}

namespace {

/// The value of the option 'acceptance' of \p name
opt::Acceptance parse_acceptance(const nlohmann::json &value,
                                 const std::string &name) {
  std::string criterion;
  nlohmann::json options = nlohmann::json::object();
  if (value.is_string()) {
    criterion = value.get<std::string>();
  } else if (value.is_object() && value.contains("name") &&
             value.at("name").is_string()) {
    criterion = value.at("name").get<std::string>();
    options = value;
    options.erase("name");
  } else {
    throw Exception("Value for option 'acceptance' for " + name +
                    " must be a string or an object with a string 'name'");
  }

  if (criterion == "strict" && options.empty()) return opt::StrictAcceptance{};
  if (criterion != "annealing") {
    throw Exception("Unknown acceptance criterion or option for " + name +
                    ": '" + criterion + "'");
  }
  opt::Annealing annealing;
  for (const auto &[key, v] : options.items()) {
    const std::string what = "Option '" + key + "' of annealing for " + name;
    if (key == "temperature" || key == "cooling") {
      if (!v.is_number() || !(v.get<double>() > 0))
        throw Exception(what + " must be a positive number");
      (key == "temperature" ? annealing.temperature : annealing.cooling) =
          v.get<double>();
    } else if (key == "rule") {
      if (v == "metropolis")
        annealing.rule = opt::Annealing::Rule::Metropolis;
      else if (v == "threshold")
        annealing.rule = opt::Annealing::Rule::Threshold;
      else
        throw Exception(what + " must be \"metropolis\" or \"threshold\"");
    } else if (key == "exploration") {
      if (!v.is_number() || !(v.get<double>() >= 0 && v.get<double>() <= 1))
        throw Exception(what + " must be a number from 0 to 1");
      annealing.exploration = v.get<double>();
    } else if (key == "sweeps" || key == "seed") {
      if (!v.is_number_unsigned())
        throw Exception(what + " must be an unsigned integer");
      if (key == "sweeps")
        annealing.sweeps = v.get<std::size_t>();
      else
        annealing.seed = v.get<std::uint64_t>();
    } else {
      throw Exception("Unknown option '" + key + "' of annealing for " + name);
    }
  }
  return annealing;
}

}  // namespace

void OptimizationStep::set_global_options(const nlohmann::json &options) {
  const std::string name = kind() + ".global";
  GlobalSettings settings;

  if (options.is_boolean()) {
    if (!options.get<bool>()) {
      global_.reset();
      return;
    }
    global_ = std::move(settings);
    return;
  }
  if (!options.is_object()) {
    throw Exception("Value for " + kind() +
                    " option 'global' must be a boolean or an object");
  }

  for (const auto &[key, value] : options.items()) {
    if (key == "merge_inputs") {
      settings.merge.set(value, key, name);
    } else if (key == "report") {
      if (!value.is_boolean()) {
        throw Exception("Value for option '" + key + "' for " + name +
                        " must be a boolean");
      }
      settings.report = value.get<bool>();
    } else if (key == "progress") {
      if (!value.is_number() || value.get<double>() < 0) {
        throw Exception("Value for option '" + key + "' for " + name +
                        " must be a non-negative number (seconds)");
      }
      settings.progress = value.get<double>();
    } else if (key == "share_subexpressions") {
      if (!value.is_boolean()) {
        throw Exception("Value for option '" + key + "' for " + name +
                        " must be a boolean");
      }
      settings.share_subexpressions = value.get<bool>();
    } else if (key == "fuse_terms") {
      if (!value.is_boolean()) {
        throw Exception("Value for option '" + key + "' for " + name +
                        " must be a boolean");
      }
      settings.fuse = value.get<bool>();
    } else if (key == "flops_per_element_access") {
      if (!value.is_number() || value.get<double>() < 0) {
        throw Exception("Value for option '" + key + "' for " + name +
                        " must be a non-negative number");
      }
      settings.flops_per_element_access = value.get<double>();
    } else if (key == "factor_moves") {
      if (!value.is_boolean()) {
        throw Exception("Value for option '" + key + "' for " + name +
                        " must be a boolean");
      }
      settings.factor_moves = value.get<bool>();
    } else if (key == "factorize_start") {
      if (!value.is_boolean()) {
        throw Exception("Value for option '" + key + "' for " + name +
                        " must be a boolean");
      }
      settings.factorize_start = value.get<bool>();
    } else if (key == "factorize_start_groupings") {
      if (!value.is_number_unsigned()) {
        throw Exception("Value for option '" + key + "' for " + name +
                        " must be a non-negative integer");
      }
      settings.factorize_start_groupings = value.get<std::size_t>();
    } else if (key == "restarts" || key == "restart_seed" ||
               key == "restart_threads") {
      if (!value.is_number_unsigned()) {
        throw Exception("Value for option '" + key + "' for " + name +
                        " must be a non-negative integer");
      }
      if (key == "restarts")
        settings.restarts.count = value.get<std::size_t>();
      else if (key == "restart_seed")
        settings.restarts.seed = value.get<std::uint64_t>();
      else
        settings.restarts.threads = value.get<std::size_t>();
    } else if (key == "table_moves" || key == "rebuild_moves") {
      if (!value.is_boolean()) {
        throw Exception("Value for option '" + key + "' for " + name +
                        " must be a boolean");
      }
      (key == "table_moves" ? settings.table_moves : settings.rebuild_moves) =
          value.get<bool>();
    } else if (key == "max_summands_for_costly_moves") {
      if (value == "unlimited") {
        settings.max_summands_for_costly_moves = std::nullopt;
      } else if (value.is_number_unsigned()) {
        settings.max_summands_for_costly_moves = value.get<std::size_t>();
      } else {
        throw Exception("Value for option '" + key + "' for " + name +
                        " must be a non-negative integer or \"unlimited\"");
      }
    } else if (key == "factored_first") {
      if (!value.is_boolean()) {
        throw Exception("Value for option '" + key + "' for " + name +
                        " must be a boolean");
      }
      settings.factored_first = value.get<bool>();
    } else if (key == "acceptance") {
      settings.acceptance = parse_acceptance(value, name);
    } else if (key == "method") {
      std::string method_name;
      nlohmann::json method_options = nlohmann::json::object();
      if (value.is_string()) {
        method_name = value.get<std::string>();
      } else if (value.is_object() && value.contains("name") &&
                 value.at("name").is_string()) {
        method_name = value.at("name").get<std::string>();
        method_options = value;
        method_options.erase("name");
      } else {
        throw Exception("Value for option 'method' for " + name +
                        " must be a string or an object with a string 'name'");
      }

      if (method_name == "coordinate_descent") {
        opt::CoordinateDescent method;
        for (const auto &[k, v] : method_options.items()) {
          if (k == "max_iterations" && v.is_number_unsigned()) {
            method.max_iterations = v.get<std::size_t>();
          } else if (k == "max_iterations") {
            throw Exception("Option 'max_iterations' of method '" +
                            method_name + "' for " + name +
                            " must be an unsigned integer");
          } else if (k == "release_moves" && v.is_boolean()) {
            method.release_moves = v.get<bool>();
          } else if (k == "release_moves") {
            throw Exception("Option 'release_moves' of method '" + method_name +
                            "' for " + name + " must be a boolean");
          } else if (k == "block_moves" && v.is_object()) {
            // the options of the block moves, which are enabled by them
            method.block_moves = true;
            for (const auto &[bk, bv] : v.items()) {
              if (bk != "subnetworks" || !bv.is_string() ||
                  (bv.get<std::string>() != "already_computed" &&
                   bv.get<std::string>() != "all_shared")) {
                throw Exception(
                    "Option 'block_moves' of method '" + method_name +
                    "' for " + name +
                    " must be a boolean or an object with the key "
                    "'subnetworks' set to 'already_computed' or 'all_shared'");
              }
              method.block_move_options.subnetworks =
                  bv.get<std::string>() == "all_shared"
                      ? opt::BlockMoveOptions::Subnetworks::AllShared
                      : opt::BlockMoveOptions::Subnetworks::AlreadyComputed;
            }
          } else if (k == "block_moves") {
            if (!v.is_boolean()) {
              throw Exception("Option 'block_moves' of method '" + method_name +
                              "' for " + name +
                              " must be a boolean or an object");
            }
            method.block_moves = v.get<bool>();
          } else {
            throw Exception("Unknown option '" + k + "' for method '" +
                            method_name + "' of " + name);
          }
        }
        settings.method = method;
      } else if (method_name == "genetic") {
        settings.method = parse_genetic(method_options, name);
      } else if (method_name == "progressive_freeze") {
        opt::ProgressiveFreeze method;
        for (const auto &[k, v] : method_options.items()) {
          if (k == "max_candidates" && v.is_number_unsigned()) {
            method.max_candidates = v.get<std::size_t>();
          } else if (k == "max_candidates") {
            throw Exception("Option 'max_candidates' of method '" +
                            method_name + "' for " + name +
                            " must be an unsigned integer");
          } else {
            throw Exception("Unknown option '" + k + "' for method '" +
                            method_name + "' of " + name);
          }
        }
        settings.method = method;
      } else {
        throw Exception("Unknown method '" + method_name + "' for " + name);
      }
    } else {
      throw Exception("Unknown option key for " + name + ": '" + key + "'");
    }
  }

  global_ = std::move(settings);
}

OptimizationStep::OptimizationStep() {
  options_.objective_function = ObjectiveFunction::DenseTimeSpace;
}

void OptimizationStep::set_batch_options(const nlohmann::json &options) {
  const std::string name = kind() + ".batch";

  if (!options.is_object()) {
    throw Exception(name + " expects a JSON object");
  }

  auto get_labels = [&](const std::string &key, const nlohmann::json &value) {
    std::set<std::string> labels;
    const std::string where = "Value for " + name + " option '" + key + "'";
    if (!value.is_array()) {
      throw Exception(where + " must be an array of index space labels");
    }
    for (const nlohmann::json &entry : value) {
      if (!entry.is_string() || entry.get<std::string>().empty()) {
        throw Exception(where + " must only contain non-empty strings");
      }
      labels.insert(entry.get<std::string>());
    }
    return labels;
  };
  auto get_size = [&](const std::string &key, const nlohmann::json &value) {
    if (!value.is_number_integer() || value.get<long long>() <= 0) {
      throw Exception("Value for " + name + " option '" + key +
                      "' must be a positive integer");
    }
    return value.get<std::size_t>();
  };
  auto get_bool = [&](const std::string &key, const nlohmann::json &value) {
    if (!value.is_boolean()) {
      throw Exception("Value for " + name + " option '" + key +
                      "' must be a boolean");
    }
    return value.get<bool>();
  };

  BatchPolicy &policy = options_.batch_policy;
  std::set<std::string> contracted;
  std::set<std::string> external;
  std::map<std::string, std::size_t> target_sizes;
  std::optional<std::size_t> uniform_target_size;
  bool threshold_given = false;

  for (const auto &[key, value] : options.items()) {
    if (key == "peak_threshold") {
      if (!value.is_number() || !(value.get<double>() > 0.0)) {
        throw Exception("Value for " + name + " option '" + key +
                        "' must be a positive number (bytes)");
      }
      policy.peak_threshold = value.get<double>();
      threshold_given = true;
    } else if (key == "contracted") {
      contracted = get_labels(key, value);
    } else if (key == "external") {
      external = get_labels(key, value);
    } else if (key == "target_size") {
      if (value.is_object()) {
        for (const auto &[label, size] : value.items()) {
          target_sizes[label] = get_size(key + "." + label, size);
        }
      } else {
        uniform_target_size = get_size(key, value);
      }
    } else if (key == "spectator_indices") {
      policy.batch_spectator_indices = get_bool(key, value);
    } else if (key == "persistent_only") {
      policy.persistent_only = get_bool(key, value);
    } else if (key == "accumulation_factor") {
      if (!value.is_number() || value.get<double>() < 0.0) {
        throw Exception("Value for " + name + " option '" + key +
                        "' must be a non-negative number");
      }
      policy.accumulation_factor = value.get<double>();
    } else {
      throw Exception("Unknown option key for " + name + ": '" + key + "'");
    }
  }

  if (!threshold_given) {
    throw Exception("The 'peak_threshold' option for " + name +
                    " is mandatory");
  }
  if (contracted.empty() && external.empty()) {
    throw Exception(name +
                    " requires at least one of 'contracted' and 'external'");
  }
  if (!uniform_target_size && target_sizes.empty()) {
    throw Exception("The 'target_size' option for " + name + " is mandatory");
  }
  for (const std::set<std::string> *labels : {&contracted, &external}) {
    for (const std::string &label : *labels) {
      if (!uniform_target_size && !target_sizes.contains(label)) {
        throw Exception("No 'target_size' given for batchable space '" + label +
                        "' in " + name);
      }
    }
  }

  if (!external.empty() && !policy.batch_spectator_indices) {
    throw Exception(name +
                    " option 'external' has no effect without "
                    "'spectator_indices'");
  }
  if (policy.batch_spectator_indices && external.empty()) {
    throw Exception(name +
                    " option 'spectator_indices' requires batchable "
                    "'external' spaces");
  }

  batch_labels_.clear();
  batch_labels_.insert(contracted.begin(), contracted.end());
  batch_labels_.insert(external.begin(), external.end());
  for (const auto &entry : target_sizes) {
    batch_labels_.insert(entry.first);
  }

  using WLabelSet = std::set<std::wstring, std::less<>>;
  auto to_wide = [](const std::set<std::string> &labels) {
    WLabelSet res;
    for (const std::string &label : labels) {
      res.insert(toUtf16(label));
    }
    return res;
  };
  policy.is_batchable_contracted_index =
      [labels = to_wide(contracted)](const Index &ix) {
        return labels.contains(ix.space().base_key());
      };
  policy.is_batchable_external_index =
      [labels = to_wide(external)](const Index &ix) {
        return labels.contains(ix.space().base_key());
      };
  std::map<std::wstring, std::size_t, std::less<>> wide_sizes;
  for (const auto &[label, size] : target_sizes) {
    wide_sizes.emplace(toUtf16(label), size);
  }
  policy.batch_target_size =
      [wide_sizes = std::move(wide_sizes),
       uniform_target_size](const Index &ix) -> std::size_t {
    if (uniform_target_size) {
      return *uniform_target_size;
    }
    auto it = wide_sizes.find(ix.space().base_key());
    return it != wide_sizes.end() ? it->second : ix.space().dimension();
  };
}

void OptimizationStep::check_batch_spaces() const {
  if (batch_labels_.empty()) {
    return;
  }

  std::set<std::wstring> known;
  for (const IndexSpace &space :
       get_default_context().index_basis_registry()->spaces()) {
    known.insert(std::wstring(space.base_key()));
  }
  for (const std::string &label : batch_labels_) {
    if (!known.contains(toUtf16(label))) {
      throw Exception("Unknown index space '" + label + "' in " + kind() +
                      ".batch");
    }
  }
}

void OptimizationStep::set_replay_options(const nlohmann::json &options) {
  const std::string name = kind() + ".replay";

  if (!options.is_object()) {
    throw Exception(name + " expects a JSON object");
  }

  auto is_volatile = std::make_shared<ExpressionFilter>();
  is_volatile->set_require_all(false);
  bool volatile_given = false;

  ReplayOptions replay;

  auto get_string = [&](const std::string &key, const nlohmann::json &value) {
    if (!value.is_string() || value.get<std::string>().empty()) {
      throw Exception("Value for " + name + " option '" + key +
                      "' must be a non-empty string");
    }

    return value.get<std::string>();
  };

  for (const auto &[key, value] : options.items()) {
    if (key == "volatile") {
      auto add_rule = [&](const nlohmann::json &entry) {
        if (entry.is_string()) {
          is_volatile->add_rule(
              parse_contains_label(nlohmann::json{{"label", entry}}));
        } else if (entry.is_object() && entry.contains("expr")) {
          is_volatile->add_rule(
              parse_contains_expr(entry, TensorComparison::Block));
        } else if (entry.is_object() && entry.contains("label")) {
          is_volatile->add_rule(parse_contains_label(entry));
        } else {
          throw Exception("Entries of " + name +
                          ".volatile must be strings or objects containing "
                          "either 'expr' or 'label'");
        }
      };

      if (value.is_array()) {
        if (value.empty()) {
          throw Exception(name + ".volatile must not be empty");
        }

        for (const nlohmann::json &entry : value) {
          add_rule(entry);
        }
      } else {
        add_rule(value);
      }

      volatile_given = true;
    } else if (key == "weight") {
      if (!value.is_number()) {
        throw Exception("Value for " + name + " option '" + key +
                        "' must be a number");
      }

      options_.volatile_weight = value.get<double>();
    } else if (key == "intermediate_label") {
      replay.intermediate_label = get_string(key, value);
    } else if (key == "persistent_id") {
      replay.persistent_id = get_string(key, value);
    } else if (key == "volatile_id") {
      replay.volatile_id = get_string(key, value);
    } else {
      throw Exception("Unknown option key for " + name + ": '" + key + "'");
    }
  }

  if (!volatile_given) {
    throw Exception("The 'volatile' option for " + name + " is mandatory");
  }

  for (const std::string &id : {replay.persistent_id, replay.volatile_id}) {
    if (!ExecutionContext::is_valid_id(id, false)) {
      throw Exception("Invalid output ID '" + id + "' in " + name);
    }
  }
  if (replay.persistent_id == replay.volatile_id) {
    throw Exception("persistent_id and volatile_id in " + name +
                    " must differ");
  }

  options_.batch_policy.is_volatile_leaf = [is_volatile](const Tensor &tensor) {
    return is_volatile->matches(tensor);
  };
  replay.is_volatile = std::move(is_volatile);

  replay_ = std::move(replay);
}

/// Passes the expressions of every scope (see MergeInputs) to @p transform and
/// writes back what it returns. Datasets in no group are a scope of their own,
/// like in the cse step.
void for_each_pool(
    const MergeInputs &merge,
    const std::vector<ExecutionContext::Data<ProcessingData>> &datasets,
    std::vector<WorkingCopy<ExpressionData>> &working, const std::string &name,
    const std::function<std::vector<ResultExpr>(
        std::size_t, std::vector<ResultExpr>)> &transform) {
  std::size_t n_pools = merge.size();
  std::vector<std::size_t> pool_of = merge.assign(datasets, name);
  for (std::size_t &pool : pool_of) {
    if (pool == merge.size()) pool = n_pools++;
  }

  for (std::size_t pool = 0; pool < n_pools; ++pool) {
    std::vector<ResultExpr> exprs;
    std::vector<ResultExpr *> targets;
    for (std::size_t i = 0; i < datasets.size(); ++i) {
      if (pool_of[i] != pool) continue;
      for (ResultExpr &expr : working[i].data.expressions) {
        exprs.push_back(expr);
        targets.push_back(&expr);
      }
    }
    if (exprs.empty()) continue;

    std::vector<ResultExpr> results = transform(pool, std::move(exprs));
    SEQUANT_ASSERT(results.size() == targets.size());
    for (std::size_t k = 0; k < targets.size(); ++k) {
      *targets[k] = std::move(results[k]);
    }
  }
}

/// Optimizes @p expr, returning the result symmetrizer that has been split
/// off beforehand (see push_symmetrizer)
std::optional<ExprPtr> optimize_unsymmetrized(ResultExpr &expr,
                                              const OptimizeOptions &options) {
  std::optional<ExprPtr> symmetrizer = pop_symmetrizer(expr);

  optimize(expr, options);

  return symmetrizer;
}

std::size_t OptimizationStep::run(std::string_view step_id,
                                  ExecutionContext &ctx,
                                  const std::vector<std::string_view> &inputs) {
  check_batch_spaces();

  if (factorize_.has_value())
    options_.roofline.flops_per_element_access =
        factorize_->flops_per_element_access;

  if (factorize_.has_value() && !replay_.has_value()) {
    return run_jointly(
        step_id, ctx, inputs,
        [this, step_id](const Datasets &datasets, WorkingCopies &working) {
          apply_factorize(step_id, datasets, working);
        });
  }

  // also applies to the optimization of each expression on its own
  if (global_.has_value())
    options_.roofline.flops_per_element_access =
        global_->flops_per_element_access;

  if (global_.has_value() && !replay_.has_value())
    return run_global(step_id, ctx, inputs);

  if (!replay_.has_value()) {
    return OneByOneProcessingStep<ExpressionData, true,
                                  InputAccess::WorkingCopy>::run(step_id, ctx,
                                                                 inputs);
  }

  using Node = ExportNode<>;

  auto to_tree = [](const auto &expr) {
    return to_export_tree(expr, /*retain_braket=*/true);
  };
  auto to_result = [](const Node &tree) {
    if (tree->is_tensor()) {
      return ResultExpr(tree->as_tensor(), to_expr(tree));
    }
    return ResultExpr(tree->as_variable(), to_expr(tree));
  };

  // All inputs are optimized up front, so that persistent intermediates can
  // be shared across all of them
  std::vector<Node> trees;
  std::vector<std::size_t> tree_to_input;
  std::vector<std::optional<ExprPtr>> symmetrizers;
  // The inputs, which may have been consumed by now (their IDs are still valid)
  std::vector<ExecutionContext::Data<ProcessingData>> input_data;
  std::vector<WorkingCopy<ExpressionData>> working;
  for (std::string_view input : inputs) {
    for (const ExecutionContext::Data<ProcessingData> &current :
         ctx.get_data(input)) {
      try {
        working.push_back(ctx.working_copy<ExpressionData>(current));

        // factorize() optimizes, on all inputs of a pool at once, below
        if (!factorize_.has_value()) {
          for (ResultExpr &expr : working.back().data.expressions) {
            symmetrizers.push_back(optimize_unsymmetrized(expr, options_));
          }
        }
      } catch (const std::exception &e) {
        throw Exception("Error in " + kind() + " on input " +
                        std::string(current.display_id()) + ": " + e.what());
      }

      input_data.push_back(current);
    }
  }

  if (factorize_.has_value()) {
    apply_factorize(step_id, input_data, working);
    for (auto &input : working)
      for (ResultExpr &expr : input.data.expressions)
        symmetrizers.push_back(pop_symmetrizer(expr));
  }

  if (global_.has_value()) {
    // fusion looks at the images under the symmetrizers, which it hence needs
    // to see
    const auto for_each_expr = [&](auto &&f) {
      std::size_t i = 0;
      for (auto &input : working)
        for (ResultExpr &expr : input.data.expressions) f(expr, i++);
    };
    if (global_->fuse)
      for_each_expr([&](ResultExpr &expr, std::size_t i) {
        push_symmetrizer(expr, std::move(symmetrizers.at(i)));
      });
    apply_global(step_id, input_data, working);
    if (global_->fuse)
      for_each_expr([&](ResultExpr &expr, std::size_t i) {
        symmetrizers.at(i) = pop_symmetrizer(expr);
      });
  }

  for (std::size_t i = 0; i < working.size(); ++i) {
    for (ResultExpr &expr : working[i].data.expressions) {
      trees.push_back(to_tree(expr));
      tree_to_input.push_back(i);
    }
  }
  const std::size_t n_inputs = input_data.size();

  const std::vector<std::size_t> definitions =
      opt::extract_persistent_subexpressions(
          trees, std::function<bool(const Node &)>([this](const Node &leaf) {
            return replay_->is_volatile->matches(*leaf->expr());
          }),
          to_tree,
          std::function<std::string(const Node &, std::size_t)>(
              [this](const Node &, std::size_t counter) {
                return replay_->intermediate_label + std::to_string(counter);
              }));

  // Definitions are inserted right before their first use and are assigned
  // to the persistent part of the input that use belongs to
  std::vector<std::pair<ExpressionData, ExpressionData>> parts(n_inputs);
  std::vector<ResultExpr> unassigned;
  std::size_t next_definition = 0;
  std::size_t expr_idx = 0;
  for (std::size_t i = 0; i < trees.size(); ++i) {
    if (next_definition < definitions.size() &&
        definitions[next_definition] == i) {
      unassigned.push_back(to_result(trees[i]));
      ++next_definition;
      continue;
    }

    auto &[persistent_part, volatile_part] =
        parts.at(tree_to_input.at(expr_idx));

    std::ranges::move(unassigned,
                      std::back_inserter(persistent_part.expressions));
    unassigned.clear();

    ResultExpr result = to_result(trees[i]);
    push_symmetrizer(result, std::move(symmetrizers.at(expr_idx)));
    volatile_part.expressions.push_back(std::move(result));

    ++expr_idx;
  }
  SEQUANT_ASSERT(unassigned.empty());
  SEQUANT_ASSERT(expr_idx == tree_to_input.size());

  detail::AliasPropagator propagator(ctx, step_id);
  for (std::size_t i = 0; i < n_inputs; ++i) {
    ctx.set_data(step_id, 2 * i, std::move(parts[i].first));
    ctx.set_data(step_id, 2 * i + 1, std::move(parts[i].second));

    propagator.record(input_data[i].associated_ids,
                      input_data[i].associated_group_ids, 2 * i, 2,
                      /* alias_source = */ false);
  }
  propagator.flush();

  const std::size_t n_outputs = 2 * n_inputs;

  // Expose the two parts of every alias created above as sub-IDs
  std::map<std::string, std::vector<std::size_t>> alias_inputs;
  for (std::size_t input_idx = 0; input_idx < n_inputs; ++input_idx) {
    const ExecutionContext::Data<ProcessingData> &current =
        input_data[input_idx];

    std::vector<std::string> aliases = {std::string(step_id)};
    for (std::string_view id : current.associated_ids) {
      if (std::optional<std::string_view> suffix =
              detail::strip_autogenerated_id(id)) {
        aliases.push_back(std::string(step_id) + std::string(*suffix));
      }
    }
    for (std::string_view id : current.associated_group_ids) {
      aliases.push_back(detail::make_group_alias(step_id, id));
    }

    for (std::string &alias : aliases) {
      if (alias == step_id || ctx.has_data(alias)) {
        alias_inputs[std::move(alias)].push_back(input_idx);
      }
    }
  }

  for (const auto &[alias, input_indices] : alias_inputs) {
    for (const auto &[sub_id, offset] :
         {std::pair{replay_->persistent_id, 0}, {replay_->volatile_id, 1}}) {
      std::string sub_alias = alias + "." + sub_id;
      if (ctx.has_data(sub_alias)) {
        throw Exception("Output ID '" + sub_alias + "' of " + kind() +
                        " is ambiguous");
      }

      std::vector<std::string> ids;
      for (std::size_t idx : input_indices) {
        ids.push_back(std::string(step_id) + "." +
                      std::to_string(2 * idx + offset));
      }

      ctx.add_data_alias(ids, std::move(sub_alias));
    }
  }

  return n_outputs;
}

void OptimizationStep::apply_global(
    std::string_view step_id,
    const std::vector<ExecutionContext::Data<ProcessingData>> &datasets,
    std::vector<WorkingCopy<ExpressionData>> &working) {
  const GlobalSettings &settings = *global_;

  OptimizeOptions options = options_;
  options.global = opt::GlobalOptimizationOptions{
      .method = settings.method,
      .restarts = settings.restarts,
      .acceptance = settings.acceptance,
      .share_subexpressions = settings.share_subexpressions,
      .fuse = settings.fuse,
      .factor_moves = settings.factor_moves,
      .factored_first = settings.factored_first,
      .table_moves = settings.table_moves,
      .rebuild_moves = settings.rebuild_moves,
      .max_summands_for_costly_moves = settings.max_summands_for_costly_moves,
      .factorize_start = settings.factorize_start,
      .factorize_start_groupings = settings.factorize_start_groupings};
  // the summands have been reordered by the optimization of each expression
  options.reorder = ReorderSum::NoReorder;

  for_each_pool(
      settings.merge, datasets, working, kind() + ".global",
      [&](std::size_t pool, std::vector<ResultExpr> exprs) {
        if (settings.progress) {
          options.global->progress = {
              .report =
                  [this, step_id, pool,
                   settings_restarts = settings.restarts.count](
                      const opt::GlobalOptimizationProgress &p) {
                    std::cerr << "[" << kind() << " " << step_id
                              << " global] pool " << pool << " at "
                              << static_cast<long>(p.seconds) << " s";
                    if (settings_restarts > 0)
                      std::cerr << " (run " << p.run << ")";
                    std::cerr << ": " << opt::to_string(p.stage) << " "
                              << p.done;
                    if (p.total > 0) std::cerr << "/" << p.total;
                    if (p.round > 0) std::cerr << ", round " << p.round;
                    if (p.cost) std::cerr << ", best cost " << *p.cost;
                    std::cerr << "\n";
                  },
              .interval = *settings.progress};
        }
        OptimizeResults optimized = optimize_result(std::move(exprs), options);
        const opt::GlobalOptimizationReport &report = optimized.global.value();
        if (settings.report) {
          if (!report.restart_costs.empty()) {
            std::cerr << "[" << kind() << " " << step_id << " global] pool "
                      << pool << ": cost by run";
            for (const auto &cost : report.restart_costs)
              std::cerr << " " << cost;
            std::cerr << ", run " << report.best_restart << " taken\n";
          }
          std::cerr
              << "[" << kind() << " " << step_id << " global] pool " << pool
              << ": " << report.n_refactored << "/" << report.n_terms
              << " terms, " << report.iterations << " sweeps, "
              << report.n_changed << " changes (" << report.n_block_moves
              << " block moves, " << report.n_release_moves
              << " release moves, " << report.n_fusion_moves
              << " fusion moves (" << report.n_table_moves << " table moves, "
              << report.n_rebuild_moves << " rebuild moves), "
              << report.n_fused_groups << " fused groups), single-term cost "
              << report.cost_single_term << " (" << report.cost_single_term_cse
              << " with reuse), unique cost " << report.cost_standalone
              << " -> " << report.cost_global << "; " << report.n_shared_nets
              << " subnetworks in >= 2 terms, " << report.n_shared_nets_split
              << " of them factored in more than one way"
              << (report.from_factorize ? ", started from factorize" : "")
              << (report.n_candidates
                      ? ", " + std::to_string(report.n_candidates) +
                            " candidates, " +
                            std::to_string(report.generations) +
                            " generations, " +
                            std::to_string(report.n_discovered) +
                            " fusions discovered"
                      : "")
              << (report.seed ? ", seed " + std::to_string(report.seed) : "")
              << "\n";
        }
        return std::move(optimized.results);
      });
}

void OptimizationStep::apply_factorize(std::string_view step_id,
                                       const Datasets &datasets,
                                       WorkingCopies &working) {
  const FactorizeSettings &settings = *factorize_;

  for_each_pool(
      settings.merge, datasets, working, kind() + ".factorize",
      [&](std::size_t pool, std::vector<ResultExpr> exprs) {
        opt::FactorizationStats stats;
        exprs = opt::factorize(std::move(exprs), options_, settings.search,
                               settings.report ? &stats : nullptr);
        if (settings.report) {
          std::cerr << "[" << kind() << " " << step_id << " factorize] pool "
                    << pool << ": single-term cost " << stats.cost_single_term
                    << " -> " << stats.cost << "\n";
        }
        return exprs;
      });
}

std::size_t OptimizationStep::run_jointly(
    std::string_view step_id, ExecutionContext &ctx,
    const std::vector<std::string_view> &inputs,
    const std::function<void(const Datasets &, WorkingCopies &)> &apply) {
  Datasets datasets;
  for (std::string_view input : inputs) {
    for (const ExecutionContext::Data<ProcessingData> &current :
         ctx.get_data(input)) {
      datasets.push_back(current);
    }
  }

  WorkingCopies working;
  working.reserve(datasets.size());
  for (const auto &current : datasets) {
    working.push_back(ctx.working_copy<ExpressionData>(current));
  }

  apply(datasets, working);

  detail::AliasPropagator propagator(ctx, step_id);
  for (std::size_t i = 0; i < datasets.size(); ++i) {
    ctx.set_data(step_id, i, std::move(working[i].data));
    propagator.record(datasets[i].associated_ids,
                      datasets[i].associated_group_ids, i, 1,
                      /* alias_source = */ false);
  }
  propagator.flush();

  return datasets.size();
}

std::size_t OptimizationStep::run_global(
    std::string_view step_id, ExecutionContext &ctx,
    const std::vector<std::string_view> &inputs) {
  SEQUANT_ASSERT(global_.has_value());

  return run_jointly(
      step_id, ctx, inputs,
      [this, step_id](const Datasets &datasets, WorkingCopies &working) {
        // Stage 1 is the regular optimization
        std::vector<std::vector<std::optional<ExprPtr>>> symmetrizers(
            datasets.size());
        for (std::size_t i = 0; i < datasets.size(); ++i) {
          try {
            for (ResultExpr &expr : working[i].data.expressions) {
              symmetrizers[i].push_back(optimize_unsymmetrized(expr, options_));
            }
          } catch (const std::exception &e) {
            throw Exception("Error in " + kind() + " on input " +
                            std::string(datasets[i].display_id()) + ": " +
                            e.what());
          }
        }

        const auto push_all = [&] {
          for (std::size_t i = 0; i < datasets.size(); ++i) {
            for (std::size_t k = 0; k < working[i].data.expressions.size();
                 ++k) {
              push_symmetrizer(working[i].data.expressions[k],
                               std::move(symmetrizers[i][k]));
            }
          }
        };
        // fusion looks at the images under the symmetrizers, which it hence
        // needs to see
        if (global_->fuse) push_all();
        apply_global(step_id, datasets, working);
        if (!global_->fuse) push_all();
      });
}

std::size_t OptimizationStep::process(std::string_view id_prefix,
                                      std::size_t id_start,
                                      ExecutionContext &ctx,
                                      WorkingCopy<ExpressionData> &input) {
  SEQUANT_ASSERT(!replay_.has_value());

  for (ResultExpr &expr : input.data.expressions) {
    std::optional<ExprPtr> symmetrizer = optimize_unsymmetrized(expr, options_);
    push_symmetrizer(expr, std::move(symmetrizer));
  }

  ctx.set_data(id_prefix, id_start, std::move(input.data));

  return 1;
}

}  // namespace sequant::util::extint
