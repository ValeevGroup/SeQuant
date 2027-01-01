#include "export_step.hpp"
#include "filter_step.hpp"
#include "processing_data.hpp"
#include "processing_step_factory.hpp"
#include "utils.hpp"

#include <SeQuant/core/container.hpp>
#include <SeQuant/core/export/batch_checker.hpp>
#include <SeQuant/core/export/context.hpp>
#include <SeQuant/core/export/export.hpp>
#include <SeQuant/core/export/expression_group.hpp>
#include <SeQuant/core/export/generation_optimizer.hpp>
#include <SeQuant/core/export/generator.hpp>
#include <SeQuant/core/export/itf.hpp>
#include <SeQuant/core/export/name_recycling.hpp>
#include <SeQuant/core/export/stack_checker.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/io/serialization/serialization.hpp>
#include <SeQuant/core/irreps/any.hpp>
#include <SeQuant/core/irreps/config.hpp>
#include <SeQuant/core/irreps/propagation.hpp>
#include <SeQuant/core/space.hpp>
#include <SeQuant/core/utility/expr.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/string.hpp>
#include <SeQuant/core/utility/topological.hpp>

#include <boost/algorithm/string/trim.hpp>
#include <range/v3/view/concat.hpp>

#include <nlohmann/json.hpp>

#include <algorithm>
#include <concepts>
#include <filesystem>
#include <fstream>
#include <functional>
#include <limits>
#include <memory>
#include <numeric>
#include <optional>
#include <set>
#include <string>
#include <string_view>
#include <tuple>
#include <type_traits>
#include <vector>

namespace sequant::util::extint {

class MetaAwareIftContext : public ItfContext {
 public:
  MetaAwareIftContext(const ExportStep::ItfMeta &meta) : meta_(&meta) {
    set_index_id_offset(meta.idx_id_offset);
    // registered rather than looked up on demand, as index names depend on all
    // spaces that there are
    for (const auto &[space, entry] : meta.index_spaces) {
      set_tag(space, entry.tag);
      set_name(space, entry.name);
    }
  }

  std::string irrep_name(const AnyIrrep &irrep) const override {
    SEQUANT_ASSERT(meta_);
    std::string name = irrep.to_string();
    auto it = meta_->irrep_names.find(name);

    return it == meta_->irrep_names.end() ? name : it->second;
  }

  std::string any_irreps_name() const override {
    SEQUANT_ASSERT(meta_);
    auto it = meta_->irrep_names.find("*");

    return it == meta_->irrep_names.end() ? ItfContext::any_irreps_name()
                                          : it->second;
  }

 private:
  const ExportStep::ItfMeta *meta_ = nullptr;
};

namespace {

using json = nlohmann::json;

/// Parses a set of IRREPs given either as a single IRREP name or as an array
/// of IRREP names. The name "*" refers to any IRREP.
IrrepContextSpec::IrrepNames parse_irrep_names(const json &value,
                                               std::string_view what) {
  auto add = [&](const json &entry, IrrepContextSpec::IrrepNames &names) {
    if (!entry.is_string()) {
      throw Exception("Expected IRREPs of " + std::string(what) +
                      " to be given as string(s)");
    }

    names.push_back(entry.get<std::string>());
  };

  IrrepContextSpec::IrrepNames names;
  if (value.is_array() && !value.empty()) {
    for (const json &entry : value) {
      add(entry, names);
    }
  } else if (value.is_string()) {
    add(value, names);
  } else {
    throw Exception("Expected IRREPs of " + std::string(what) +
                    " to be given as a string or a non-empty array of strings");
  }

  return names;
}

/// @returns The list of strings in the given array
std::vector<std::string> string_list(const json &value, const char *key) {
  if (!value.is_array()) {
    throw Exception("Expected '" + std::string(key) +
                    "' to be an array of strings");
  }

  std::vector<std::string> list;
  for (const json &entry : value) {
    if (!entry.is_string()) {
      throw Exception("Expected '" + std::string(key) +
                      "' to be an array of strings");
    }
    list.push_back(entry.get<std::string>());
  }

  return list;
}

/// Parses a multiplication table
IrrepContextSpec::Table parse_table(const json &group) {
  for (const auto &[key, value] : group.items()) {
    if (key != "totally_symmetric" && key != "products" &&
        key != "conjugates") {
      throw Exception("Unknown key '" + key + "' in multiplication table");
    }
  }

  if (!group.contains("totally_symmetric") ||
      !group.at("totally_symmetric").is_string()) {
    throw Exception(
        "Multiplication table requires 'totally_symmetric' to be a string");
  }

  IrrepContextSpec::Table table;
  table.totally_symmetric = group.at("totally_symmetric").get<std::string>();

  if (group.contains("products")) {
    const json &products = group.at("products");
    if (!products.is_object()) {
      throw Exception("Expected 'products' to be an object");
    }

    for (const auto &[key, value] : products.items()) {
      table.products.emplace_back(
          key, parse_irrep_names(value, "product '" + key + "'"));
    }
  }

  if (group.contains("conjugates")) {
    const json &value = group.at("conjugates");
    if (!value.is_object()) {
      throw Exception("Expected 'conjugates' to be an object");
    }

    for (const auto &[irrep, conjugate] : value.items()) {
      if (!conjugate.is_string()) {
        throw Exception("Expected conjugate of '" + irrep + "' to be a string");
      }
      table.conjugates.emplace_back(irrep, conjugate.get<std::string>());
    }
  }

  return table;
}

/// Invokes @p fn with a copy of the tensor or variable that the given tree
/// computes
template <typename Fn>
void visit_result(const ExportNode<> &tree, Fn &&fn) {
  if (tree->is_tensor()) {
    fn(Tensor(tree->as_tensor()));
  } else {
    SEQUANT_ASSERT(tree->is_variable());
    fn(Variable(tree->as_variable()));
  }
}

}  // namespace

SEQUANT_EXTINT_REGISTER_STEP_TYPE(ExportStep);

std::string ExportStep::kind() const { return "export"; }

bool ExportStep::accepts_options() const { return true; }

bool ExportStep::requires_options() const { return true; }

void ExportStep::set_options(const nlohmann::json &options) {
  if (!options.is_object()) {
    throw Exception(kind() + " expects a JSON object for its options!");
  }

  for (const auto &[key, value] : options.items()) {
    if (key == "language") {
      if (!value.is_string()) {
        throw Exception("Value for " + kind() + " option '" + key +
                        "' must be a string");
      }

      language_ = value.get<std::string>();
    } else if (key == "optimize") {
      if (!value.is_boolean()) {
        throw Exception("Value for " + kind() + " option '" + key +
                        "' must be a boolean");
      }

      optimize_ = value.get<bool>();
    } else if (key == "inline_sums") {
      if (value == "none") {
        inline_sums_ = InlineSums::None;
      } else if (value == "permutations") {
        inline_sums_ = InlineSums::Permutations;
      } else if (value == "tensors") {
        inline_sums_ = InlineSums::Tensors;
      } else {
        throw Exception("Value for " + kind() + " option '" + key +
                        "' must be 'none', 'permutations' or 'tensors'");
      }
    } else if (key == "max_inline_sum_terms") {
      if (!value.is_number_unsigned()) {
        throw Exception("Value for " + kind() + " option '" + key +
                        "' must be a non-negative integer");
      }

      max_inline_sum_terms_ = value.get<std::size_t>();
    } else if (key == "check_stack_order") {
      if (!value.is_boolean()) {
        throw Exception("Value for " + kind() + " option '" + key +
                        "' must be a boolean");
      }

      check_stack_order_ = value.get<bool>();
    } else if (key == "output") {
      if (!value.is_string()) {
        throw Exception("Value for " + kind() + " option '" + key +
                        "' must be a string");
      }

      filepath_ = value.get<std::string>();
    } else if (key == "grouping") {
      if (!value.is_object()) {
        throw Exception("Value for " + kind() + " option '" + key +
                        "' must be an object");
      }

      for (const auto &[name, ids] : value.items()) {
        auto add_id = [&, &name = name](const nlohmann::json &id) {
          if (!id.is_string()) {
            throw Exception("Expected IDs for group '" + name +
                            "' to be given as a string or an array of "
                            "strings");
          }

          auto [it, inserted] =
              group_assoc_.emplace(id.get<std::string>(), name);
          if (!inserted && it->second != name) {
            throw Exception("ID '" + it->first +
                            "' is associated with multiple groups: '" +
                            it->second + "' and '" + name + "'");
          }
        };

        if (ids.is_array()) {
          if (ids.empty()) {
            throw Exception("Expected at least one ID for group '" + name +
                            "'");
          }
          for (const nlohmann::json &id : ids) {
            add_id(id);
          }
        } else {
          add_id(ids);
        }
      }
    } else if (key == "irreps") {
      irrep_context_ = parse_irreps(value);
    } else if (key == "meta") {
      // Processing happens later as we need to ensure we know the target
      // language beforehand
    } else if (key == "relative_order") {
      if (!value.is_array()) {
        throw Exception("Value for " + kind() + " option '" + key +
                        "' must be an array");
      }

      for (const nlohmann::json &current : value) {
        if (!current.is_string()) {
          throw Exception("Entries in " + kind() + "." + key +
                          " are expected to be strings");
        }

        relative_order_.emplace_back(current.get<std::string>());
      }
    } else if (key == "imports") {
      if (!value.is_object()) {
        throw Exception("Value for " + kind() + " option '" + key +
                        "' must be an object");
      }

      for (const auto &[tensor, name] : value.items()) {
        if (!name.is_string()) {
          throw Exception("Expected import name for '" + tensor +
                          "' to be a string");
        }

        import_names_.emplace(
            ExprMatcher(*io::serialization::from_string<ExprPtr>(tensor),
                        {.tensor_cmp = TensorComparison::Block}),
            name.get<std::string>());
      }
    } else if (key == "recycle_intermediates") {
      recycle_intermediates_ = parse_recycling(value);
    } else {
      throw Exception("Unknown option key for " + kind() + ": '" + key + "'");
    }
  }

  if (language_.empty()) {
    throw Exception("The 'language' option for " + kind() + " is mandatory");
  }

  if (filepath_.empty()) {
    throw Exception("The 'output' option for " + kind() + " is mandatory");
  }

  if (options.contains("meta")) {
    meta_ = parse_meta(language_, options.at("meta"));
  }
}

struct ExportTreeDataCompare {
  std::size_t min_order(const ExecutionContext::Data<ProcessingData> entry) {
    std::size_t order = std::numeric_limits<std::size_t>::max();

    for (std::string_view current : ranges::views::concat(
             entry.associated_ids, entry.associated_group_ids)) {
      auto pos = current.find('.');
      if (pos != std::string_view::npos) {
        // Strip step name from ID to allow referencing e.g. 'res' instead of
        // 'step5.res'
        current = current.substr(pos + 1);
      }

      auto it = std::ranges::find(rel_order, current);
      order = std::min(order, static_cast<std::size_t>(std::ranges::distance(
                                  rel_order.begin(), it)));
    }

    return order;
  }

  bool operator()(const ExecutionContext::Data<ProcessingData> &lhs,
                  const ExecutionContext::Data<ProcessingData> &rhs) {
    const std::size_t lhs_order = min_order(lhs);
    const std::size_t rhs_order = min_order(rhs);

    if (lhs_order != rhs_order) {
      return lhs_order < rhs_order;
    }

    return (*this)(convert_data<ExportTreeData>(lhs.data.get()),
                   convert_data<ExportTreeData>(rhs.data.get()));
  }

  bool operator()(const ExportTreeData &lhs, const ExportTreeData &rhs) const {
    if (lhs.entries.size() != rhs.entries.size()) {
      return lhs.entries.size() < rhs.entries.size();
    }

    for (std::size_t i = 0; i < lhs.entries.size(); ++i) {
      if (!equal(lhs.entries.at(i), rhs.entries.at(i))) {
        return (*this)(lhs.entries.at(i), rhs.entries.at(i));
      }
    }

    return false;
  }

  bool equal(const ExportTreeData::Entry &lhs,
             const ExportTreeData::Entry &rhs) const {
    if (lhs.symm_contribution_target != rhs.symm_contribution_target) {
      return false;
    }

    if (lhs.tree->is_tensor() != rhs.tree->is_tensor()) {
      return false;
    }

    return lhs.tree->is_tensor()
               ? lhs.tree->as_tensor() == rhs.tree->as_tensor()
               : lhs.tree->as_variable() == rhs.tree->as_variable();
  }

  bool operator()(const ExportTreeData::Entry &lhs,
                  const ExportTreeData::Entry &rhs) const {
    if (lhs.symm_contribution_target != rhs.symm_contribution_target) {
      return lhs.symm_contribution_target < rhs.symm_contribution_target;
    }

    if (lhs.tree->is_tensor() != rhs.tree->is_tensor()) {
      return rhs.tree->is_tensor();
    }

    return lhs.tree->is_tensor()
               ? lhs.tree->as_tensor() < rhs.tree->as_tensor()
               : lhs.tree->as_variable() < rhs.tree->as_variable();
  }

  const std::vector<std::string> &rel_order;
};

std::size_t ExportStep::run(std::string_view, ExecutionContext &exctx,
                            const std::vector<std::string_view> &inputs) {
  auto perform_export = [&](auto &&generator, auto &&genctx)
    requires(
        std::derived_from<std::remove_cvref_t<decltype(genctx)>,
                          ExportContext> &&
        std::derived_from<std::remove_cvref_t<decltype(generator)>,
                          Generator<std::remove_cvref_t<decltype(genctx)>>>)
  {
    // Setup load/store/create/import strategies
    std::set<std::size_t> always_create_ids;
    std::vector<ExpressionGroup<>> groups =
        prepare_expressions(exctx, inputs, genctx, always_create_ids);

    if (recycle_intermediates_.has_value() || irrep_context_.has_value()) {
      // Entries flagged to overwrite their previous result (CSE
      // intermediates) are the ones whose names may be recycled
      auto overwrites = [&always_create_ids](const ExportNode<> &tree) {
        return always_create_ids.contains(tree->id());
      };

      // Without recycling, names are only changed such that no name is used
      // for different IRREPs in different groups
      recycle_intermediate_names(
          groups, genctx, overwrites,
          recycle_intermediates_.value_or(opt::ShapeCompatibility::ExactBlock),
          opt::IntermediateNamePool::default_label_generator(),
          !recycle_intermediates_.has_value());

      for (const ExpressionGroup<> &group : groups) {
        // Renamed results need the same zero strategy as the one set for
        // their original names in prepare_expressions
        for (const ExportNode<> &tree : group) {
          if (!overwrites(tree)) {
            continue;
          }

          visit_result(tree, [&](auto result) {
            genctx.rewrite(result);
            genctx.setZeroStrategy(result, ZeroStrategy::ZeroOnCreate);
          });
        }
      }
    }

    for (const ExpressionGroup<> &current_group : groups) {
      std::tuple<std::set<Tensor>, std::set<Variable>> created_results;

      for (const ExportNode<> &current_node : current_group) {
        std::string import_name;
        if (auto it = import_names_.find(current_node->expr());
            it != import_names_.end()) {
          import_name = it->second;
        }

        // Entries flagged to overwrite their previous result (e.g. CSE
        // intermediates) are always created fresh and intentionally not
        // recorded in the shared-result tracking, so that two unrelated
        // subexpressions reusing the same result name+block each get their own
        // allocation instead of accumulating onto one another.
        const bool force_create = always_create_ids.find(current_node->id()) !=
                                  always_create_ids.end();

        visit_result(current_node, [&](auto result) {
          genctx.rewrite(result);

          if (!import_name.empty()) {
            genctx.set_import_name(result, import_name);
          }

          auto &created = std::get<std::set<decltype(result)>>(created_results);
          if (force_create || created.find(result) == created.end()) {
            genctx.setLoadStrategy(result, LoadStrategy::Create,
                                   current_node->id());
            if (!force_create) created.emplace(std::move(result));
          } else {
            genctx.setLoadStrategy(result, LoadStrategy::Load,
                                   current_node->id());
          }
        });
      }
    }

    // TODO: handle index batching

    export_groups(std::move(groups), generator, genctx);

    return generator.get_generated_code();
  };

  std::string generated;

  if (language_ == "itf") {
    ItfGenerator<MetaAwareIftContext> generator;
    ItfMeta meta = std::get<ItfMeta>(meta_);
    if (irrep_context_.has_value()) {
      // Names are looked up by canonical IRREP (e.g. "A1" may equal "1")
      decltype(meta.irrep_names) names;
      for (const auto &[irrep, name] : meta.irrep_names) {
        names.emplace(irrep == "*"
                          ? irrep
                          : irrep_context_->canonical_irrep(irrep).to_string(),
                      name);
      }
      meta.irrep_names = std::move(names);
    }
    MetaAwareIftContext genctx(meta);
    if (irrep_context_.has_value()) {
      genctx.set_irrep_context(irrep_context_.value());
    }
    genctx.set_inline_sums(
        inline_sums_.value_or(genctx.inline_sums()),
        max_inline_sum_terms_.value_or(genctx.max_inline_sum_terms()));

    auto export_with = [&](auto &&gen) {
      if (optimize_) {
        return perform_export(
            GenerationOptimizer<std::decay_t<decltype(gen)>>(std::move(gen)),
            genctx);
      }
      return perform_export(gen, genctx);
    };

    // Silently wrong batching is never wanted, so this check is always on
    using BatchChecked = BatchCheckingGenerator<decltype(generator)>;
    if (check_stack_order_) {
      generated = export_with(StackCheckingGenerator<BatchChecked>(
          BatchChecked(std::move(generator))));
    } else {
      generated = export_with(BatchChecked(std::move(generator)));
    }
  } else {
    throw Exception("Unsupported export language '" + language_ + "'");
  }

  SEQUANT_ASSERT(!generated.empty());

  const std::filesystem::path path(filepath_);
  if (path.has_parent_path()) {
    std::error_code ec;
    std::filesystem::create_directories(path.parent_path(), ec);
    if (ec) {
      throw Exception("Failed to create output directory '" +
                      path.parent_path().string() + "' for " + kind() + ": " +
                      ec.message());
    }
  }

  std::ofstream stream(path);
  stream << generated;
  stream.flush();
  if (!stream) {
    throw Exception("Failed to write output file '" + path.string() + "' for " +
                    kind());
  }

  return 0;
}

std::optional<opt::ShapeCompatibility> ExportStep::parse_recycling(
    const nlohmann::json &value) {
  if (value.is_boolean()) {
    if (!value.get<bool>()) {
      return std::nullopt;
    }
    return opt::ShapeCompatibility::IndexMultiset;
  }

  if (!value.is_object()) {
    throw Exception(
        "Value for export option 'recycle_intermediates' must be a boolean or "
        "an object");
  }

  opt::ShapeCompatibility compatibility =
      opt::ShapeCompatibility::IndexMultiset;
  for (const auto &[key, entry] : value.items()) {
    if (key != "shape") {
      throw Exception(
          "Unknown key in export option 'recycle_intermediates': '" + key +
          "'");
    }

    const std::string shape = entry.is_string() ? entry.get<std::string>() : "";
    if (shape == "multiset") {
      compatibility = opt::ShapeCompatibility::IndexMultiset;
    } else if (shape == "block") {
      compatibility = opt::ShapeCompatibility::ExactBlock;
    } else {
      throw Exception(
          "Value for 'recycle_intermediates.shape' must be either 'multiset' "
          "or 'block'");
    }
  }

  return compatibility;
}

ExportStep::meta_type ExportStep::parse_meta(std::string_view language,
                                             const nlohmann::json &meta) {
  if (language == "itf") {
    ItfMeta data;

    for (const auto &[key, value] : meta.items()) {
      if (key == "index_spaces") {
        if (!value.is_object()) {
          throw Exception("Expected '" + key + "' to be an object");
        }

        for (const auto &[space_label, info] : value.items()) {
          IndexSpace space(space_label);

          data.index_spaces.emplace(
              std::move(space),
              ItfMeta::IndexSpaceMeta{.name = info.value("name", std::string{}),
                                      .tag = info.value("tag", std::string{})});
        }
      } else if (key == "min_index_id") {
        if (!value.is_number_integer()) {
          throw Exception("Expected '" + key + "' to be an integer");
        }
        if (!value.is_number_unsigned()) {
          throw Exception("Expected '" + key + "' to be non-negative");
        }

        data.idx_id_offset = value.get<std::size_t>();
      } else if (key == "irrep_names") {
        if (!value.is_object()) {
          throw Exception("Expected '" + key + "' to be an object");
        }

        for (const auto &[irrep, name] : value.items()) {
          if (!name.is_string()) {
            throw Exception("Expected the name of IRREP '" + irrep +
                            "' to be a string");
          }
          data.irrep_names.emplace(normalize_irrep_spec(irrep),
                                   name.get<std::string>());
        }
      } else {
        throw Exception("Unknown meta data type '" + key + "' for language '" +
                        std::string(language) + "'");
      }
    }

    return data;
  } else {
    if (!meta.empty()) {
      throw Exception("Exporting to '" + std::string(language) +
                      "' does not accept meta data");
    }

    return {};
  }
}

AnyIrrepContext ExportStep::parse_irreps(const nlohmann::json &irreps) {
  try {
    if (!irreps.is_object()) {
      throw Exception("Expected an object");
    }

    for (const auto &[key, value] : irreps.items()) {
      if (key != "group" && key != "relations" && key != "symbols" &&
          key != "tensors" && key != "variables" && key != "default") {
        throw Exception("Unknown key '" + key + "'");
      }
    }

    if (!irreps.contains("group")) {
      throw Exception("The 'group' entry is mandatory");
    }

    IrrepContextSpec spec;

    const json &group = irreps.at("group");
    if (group.is_object()) {
      spec.table = parse_table(group);
    } else if (group.is_string()) {
      spec.group = group.get<std::string>();
    } else {
      throw Exception(
          "Expected 'group' to be the name of a point group or a "
          "multiplication table");
    }

    if (irreps.contains("symbols")) {
      spec.symbols = string_list(irreps.at("symbols"), "symbols");
    }
    if (irreps.contains("relations")) {
      spec.relations = string_list(irreps.at("relations"), "relations");
    }

    if (irreps.contains("tensors")) {
      const json &tensors = irreps.at("tensors");
      if (!tensors.is_object()) {
        throw Exception("Expected 'tensors' to be an object");
      }

      for (const auto &[key, value] : tensors.items()) {
        spec.tensors.emplace_back(
            key, parse_irrep_names(value, "tensor '" + key + "'"));
      }
    }

    if (irreps.contains("variables")) {
      const json &variables = irreps.at("variables");
      if (!variables.is_object()) {
        throw Exception("Expected 'variables' to be an object");
      }

      for (const auto &[key, value] : variables.items()) {
        spec.variables.emplace_back(
            key, parse_irrep_names(value, "variable '" + key + "'"));
      }
    }

    if (irreps.contains("default")) {
      const json &value = irreps.at("default");
      if (value.is_string() && value.get<std::string>() == "error") {
        spec.error_on_unspecified = true;
      } else {
        spec.default_irreps = parse_irrep_names(value, "the default");
      }
    }

    return make_irrep_context(spec);
  } catch (const Exception &e) {
    throw Exception("Invalid 'irreps' option for export: " +
                    std::string(e.what()));
  }
}

std::vector<ExpressionGroup<>> ExportStep::prepare_expressions(
    ExecutionContext &exctx, const std::vector<std::string_view> &inputs,
    ExportContext &genctx, std::set<std::size_t> &always_create_ids) const {
  using CtxData = ExecutionContext::Data<ProcessingData>;

  std::vector<CtxData> data;
  for (std::string_view current_input : inputs) {
    for (CtxData current : exctx.get_data(current_input)) {
      data.push_back(std::move(current));
    }
  }

  std::map<std::size_t, const CtxData *> producers;
  for (const CtxData &current : data) {
    for (const auto &entry :
         convert_data<ExportTreeData>(current.data.get()).entries) {
      producers.emplace(entry.tree->id(), &current);
    }
  }

  // Pre-compute CtxData inter-dependencies
  std::map<const CtxData *, container::svector<const CtxData *>> dependencies;
  for (const CtxData &base : data) {
    const ExportTreeData &current =
        convert_data<ExportTreeData>(base.data.get());

    container::svector<const CtxData *> deps;

    auto all_dep_ids =
        current.entries |
        std::views::transform(&ExportTreeData::Entry::dependencies) |
        std::views::join;

    for (std::size_t id : all_dep_ids) {
      auto it = producers.find(id);
      SEQUANT_ASSERT(it != producers.end());

      const CtxData *producer = it->second;

      // A dependency resolving to an entry in the same group (e.g. after a
      // merge_inputs cse pulled dependent results into a single group) is
      // satisfied by the intra-group ordering; turning it into an inter-group
      // edge would be a spurious self-edge and break the topological sort.
      if (producer == &base) {
        continue;
      }

      deps.emplace_back(producer);
    }

    dependencies.emplace(&base, std::move(deps));
  }

  auto to_deps = [&](const CtxData &ctxdata) {
    auto it = dependencies.find(&ctxdata);
    SEQUANT_ASSERT(it != end(dependencies));
    return it->second | std::views::transform(
                            [](auto ptr) -> decltype(auto) { return *ptr; });
  };

  // Sort inputs in partitions of contributions to the same result
  // while respecting hard dependencies as well as requested relative order
  std::vector<std::size_t> access_order =
      topological_order(data, to_deps, ExportTreeDataCompare{relative_order_});

  std::vector<ExpressionGroup<>> groups;
  std::vector<std::vector<std::pair<Tensor, Tensor>>> required_symmetrizations;
  for (std::size_t idx : access_order) {
    std::string name = [&]() -> std::string {
      for (std::string_view current :
           ranges::views::concat(data.at(idx).associated_ids,
                                 data.at(idx).associated_group_ids)) {
        auto it = group_assoc_.find(detail::strip_step_prefix(current));
        if (it != group_assoc_.end()) {
          return it->second;
        }
      }

      return "Default";
    }();

    auto it =
        std::ranges::find_if(groups, [&name](const ExpressionGroup<> &group) {
          return group.is_named() && group.name() == name;
        });
    if (it == groups.end()) {
      groups.emplace_back(std::move(name));
      it = groups.end() - 1;

      required_symmetrizations.emplace_back();
    }

    ExpressionGroup<> &group = *it;
    std::vector<std::pair<Tensor, Tensor>> &symms =
        required_symmetrizations.at(std::ranges::distance(groups.begin(), it));

    // All inputs have been inspected by now, so they can be consumed
    WorkingCopy<ExportTreeData> working =
        exctx.working_copy<ExportTreeData>(data.at(idx));

    for (ExportTreeData::Entry &current : working.data.entries) {
      if (current.overwrite_previous.has_value()) {
        // Never ZeroOnReuse: the summands of a sum all accumulate into the same
        // result, so zeroing on every reappearance would discard what the
        // earlier summands have already added.
        constexpr ZeroStrategy strategy = ZeroStrategy::ZeroOnCreate;
        // Key the strategy by the rewritten result, as every other strategy
        // set-site does (and as the code generator's lookup expects):
        // genctx.rewrite() may reorder a tensor's slots, so setting it on the
        // unrewritten result would store it under a key the lookup never hits.
        // rewrite() is the generic per-generator hook, so this holds for every
        // backend.
        visit_result(current.tree, [&](auto result) {
          genctx.rewrite(result);
          genctx.setZeroStrategy(result, strategy);
        });

        // An entry flagged to overwrite its previous result (e.g. a CSE
        // intermediate) must be allocated freshly rather than accumulated onto.
        // Different equations can reuse the same intermediate name+block for
        // unrelated subexpressions; without this, the shared-result tracking
        // below would treat the second definition as a continuation of the
        // first and emit a load-and-accumulate, corrupting the value.
        if (current.overwrite_previous.value()) {
          always_create_ids.insert(current.tree->id());
        }
      }

      if (!current.batch_indices.empty()) {
        // Note: this throws on generators that don't support batching
        // we leave choosing to batch in the user's responsibility
        genctx.set_batch_indices(current.batch_indices, current.tree->id());
      }

      if (!current.contracted_batch_indices.empty()) {
        // Note: this throws on generators that don't support this
        genctx.set_contracted_batch_indices(current.contracted_batch_indices,
                                            current.tree->id());
      }

      if (current.symm_contribution_target.has_value()) {
        auto symm_it = std::ranges::find(
            symms, current.tree->as_tensor(),
            &std::remove_cvref_t<decltype(symms)>::value_type::first);

        if (symm_it == symms.end()) {
          symms.emplace_back(current.tree->as_tensor(),
                             current.symm_contribution_target.value());
        }
      }

      group.add(std::move(current.tree));
    }
  }

  SEQUANT_ASSERT(groups.size() == required_symmetrizations.size());
  for (std::size_t i = 0; i < groups.size(); ++i) {
    ExpressionGroup<> &group = groups.at(i);

    for (const auto &[unsymm_res, symm_res] : required_symmetrizations.at(i)) {
      auto it = std::find_if(group.rbegin(), group.rend(),
                             [&unsymm_res](const ExportNode<> &node) {
                               return node->is_tensor() &&
                                      node->as_tensor() == unsymm_res;
                             });

      SEQUANT_ASSERT(it != group.rend());

      ExprPtr symm_expr = result_symmetrization(symm_res, unsymm_res.label());

      auto batch_indices = genctx.batch_indices((*it)->id());

      // A loop slice of the precursor covers only the current batch of its
      // modes. A permutation that moves a batched index to another slot reads
      // the slice of a different iteration, so such a symmetrization has to
      // run on the assembled precursor, outside of any batching loop.
      bool permutes_batched = false;
      symm_expr->visit(
          [&](const ExprPtr &expr) {
            if (!expr.is<Tensor>()) {
              return;
            }
            auto view = expr.as<Tensor>().const_indices();
            const std::vector<Index> indices(view.begin(), view.end());
            auto ref_view = unsymm_res.const_indices();
            const std::vector<Index> refs(ref_view.begin(), ref_view.end());
            SEQUANT_ASSERT(indices.size() == refs.size());
            for (std::size_t k = 0; k < indices.size(); ++k) {
              const auto batched = [&](const Index &idx) {
                return std::ranges::find(batch_indices, idx) !=
                       batch_indices.end();
              };
              if (indices[k] != refs[k] &&
                  (batched(refs[k]) || batched(indices[k]))) {
                permutes_batched = true;
              }
            }
          },
          /* atoms_only = */ true);

      ExportNode<> symm_tree =
          to_export_tree(ResultExpr(symm_res, std::move(symm_expr)));
      std::size_t symm_id = symm_tree->id();

      group.insert(it.base(), std::move(symm_tree));

      if (!batch_indices.empty() && !permutes_batched) {
        genctx.set_batch_indices(batch_indices, symm_id);
      }
    }
  }

  return groups;
}

}  // namespace sequant::util::extint
