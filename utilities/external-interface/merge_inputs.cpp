#include "merge_inputs.hpp"
#include "processing_step.hpp"

#include <SeQuant/core/utility/exception.hpp>

#include <range/v3/view/concat.hpp>

#include <nlohmann/json.hpp>

#include <algorithm>
#include <set>

namespace sequant::util::extint {

namespace {

bool is_valid_id(const nlohmann::json &id) {
  return id.is_string() && !id.get<std::string>().empty();
}

bool is_valid_group(const nlohmann::json &group) {
  return is_valid_id(group) || (group.is_array() && !group.empty() &&
                                std::ranges::all_of(group, is_valid_id));
}

std::string describe_group(const std::vector<std::string> &ids) {
  return ids.front() + (ids.size() > 1 ? ", ..." : "");
}

}  // namespace

void MergeInputs::set(const nlohmann::json &value, std::string_view option,
                      std::string_view step) {
  all = false;
  groups.clear();

  if (value.is_boolean()) {
    all = value.get<bool>();
  } else if (value.is_array() && std::ranges::all_of(value, is_valid_group)) {
    for (const nlohmann::json &group : value) {
      groups.push_back(group.is_string()
                           ? std::vector{group.get<std::string>()}
                           : group.get<std::vector<std::string>>());
    }

    std::set<std::string_view> seen;
    for (const std::vector<std::string> &ids : groups) {
      for (const std::string &id : ids) {
        if (!seen.insert(id).second) {
          throw Exception("ID '" + id + "' in option '" + std::string(option) +
                          "' for " + std::string(step) +
                          " is listed more than once");
        }
      }
    }
  } else {
    throw Exception("Value for option '" + std::string(option) + "' for " +
                    std::string(step) +
                    " has to be a boolean or an array of non-empty IDs or "
                    "non-empty arrays of non-empty IDs");
  }
}

std::vector<std::size_t> MergeInputs::assign(
    const std::vector<ExecutionContext::Data<ProcessingData>> &datasets,
    std::string_view step) const {
  const std::size_t none = size();
  std::vector<std::size_t> group_of(datasets.size(), none);

  for (std::size_t i = 0; i < datasets.size(); ++i) {
    if (all) {
      group_of[i] = 0;
      continue;
    }

    for (std::string_view id : ranges::views::concat(
             datasets[i].associated_ids, datasets[i].associated_group_ids)) {
      const std::string_view stripped = detail::strip_step_prefix(id);
      auto it = std::ranges::find_if(
          groups, [stripped](const std::vector<std::string> &ids) {
            return std::ranges::find(ids, stripped) != ids.end();
          });
      if (it == groups.end()) {
        continue;
      }

      const std::size_t group = it - groups.begin();
      if (group_of[i] != none && group_of[i] != group) {
        throw Exception("Input '" + std::string(datasets[i].display_id()) +
                        "' matches multiple merge_inputs groups of " +
                        std::string(step) + ": '" +
                        describe_group(groups[group_of[i]]) + "' and '" +
                        describe_group(groups[group]) + "'");
      }
      group_of[i] = group;
    }
  }

  return group_of;
}

}  // namespace sequant::util::extint
