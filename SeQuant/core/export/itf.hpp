#ifndef SEQUANT_CORE_EXPORT_ITF_HPP
#define SEQUANT_CORE_EXPORT_ITF_HPP

#include <SeQuant/core/container.hpp>
#include <SeQuant/core/export/context.hpp>
#include <SeQuant/core/export/reordering_context.hpp>
#include <SeQuant/core/export/text_generator.hpp>
#include <SeQuant/core/export/utils.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/irreps/any.hpp>
#include <SeQuant/core/space.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/string.hpp>
#include <SeQuant/core/utility/tensor.hpp>

#include <algorithm>
#include <optional>
#include <ranges>
#include <span>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

namespace sequant {

/// Context for the ItfGenerator
class ItfContext : public ReorderingContext {
 public:
  using TagMap = container::map<IndexSpace, std::string>;
  using NameMap = container::map<IndexSpace, std::string>;
  using TensorImportMap =
      container::map<Tensor, std::string, TensorBlockLessThanComparator>;
  using VariableImportMap = container::map<Variable, std::string>;

  ItfContext() : ReorderingContext(MemoryLayout::ColumnMajor){};
  ~ItfContext() = default;

  /// @returns The ITF representation of an index in the given space and with
  /// the given ordinal
  virtual std::string index_name(const IndexSpace &space,
                                 std::size_t ordinal) const;

  /// @returns The ITF representation of the given index space
  virtual std::string get_name(const IndexSpace &space) const;

  /// @returns The tag corresponding to the given index space. Tags are appended
  /// to tensor names in order to make different blocks of the same tensor
  /// distinguishable
  virtual std::string get_tag(const IndexSpace &space) const;

  /// @returns The name under which the given tensor shall be imported. If none
  /// is obtained, the tensor will not be imported.
  virtual std::optional<std::string> import_name(const Tensor &tensor) const;
  /// @returns The name under which the given variable shall be imported. If
  /// none is obtained, the variable will not be imported.
  virtual std::optional<std::string> import_name(
      const Variable &variable) const;

  /// @returns The ITF representation of the given IRREP. By default, this is
  /// the IRREP's standard string representation (via irrep_to_string).
  virtual std::string irrep_name(const AnyIrrep &irrep) const;
  /// @returns The ITF representation of a set spanning any IRREP (e.g. for
  /// tensors of unknown symmetry). By default, this is "*".
  virtual std::string any_irreps_name() const;

  /// Sets the name of the given index space. The letters that indices are named
  /// by end where those of the next space with a name start, hence name all
  /// spaces this way (rather than by overriding get_name)
  virtual void set_name(const IndexSpace &space, std::string name);

  /// Sets the name for the given index space
  virtual void set_tag(const IndexSpace &space, std::string tag);

  /// Sets the name under which the given tensor is to be exported
  virtual void set_import_name(const Tensor &tensor, std::string name);
  /// Sets the name under which the given variable is to be exported
  virtual void set_import_name(const Variable &variable, std::string name);

  /// @returns The label of the 2-electron integral tensor
  virtual const std::wstring two_electron_integral_label() const {
    return m_integral_label;
  }
  /// Sets the label of the 2-electron integral tensor
  virtual void set_two_electron_integral_label(std::wstring label) {
    m_integral_label = std::move(label);
  }

  using ReorderingContext::rewrite;
  bool rewrite(Tensor &tensor) const override;

  /// @returns The offset index ordinals are using. All index ordinals are
  /// expected to be >= this value
  virtual std::size_t index_id_offset() const;
  /// Sets the offset index ordinals are using. All index ordinals are expected
  /// to be >= this value
  virtual void set_index_id_offset(std::size_t offset);

  void set_batch_indices(std::span<const Index> indices,
                         std::optional<std::size_t> id = {}) override;
  std::span<const Index> batch_indices(
      std::optional<std::size_t> id = {}) const override;

  void set_contracted_batch_indices(
      std::span<const Index> indices,
      std::optional<std::size_t> id = {}) override;
  std::span<const Index> contracted_batch_indices(
      std::optional<std::size_t> id = {}) const override;

  /// Sets the maximum number of terms of a sum that are written as an operand
  /// of a contraction rather than being stored in an intermediate first (0:
  /// never). Only effective in combination with a GenerationOptimizer.
  void set_inline_sum_terms(std::size_t max_terms) {
    m_inline_sum_terms = max_terms;
  }
  std::size_t inline_sum_terms() const { return m_inline_sum_terms; }

 private:
  std::size_t m_inline_sum_terms = 0;
  NameMap m_space_names;
  TagMap m_tags;
  TensorImportMap m_tensor_imports;
  VariableImportMap m_variable_imports;
  std::wstring m_integral_label = L"g";
  std::size_t m_idx_offset = 0;
  std::map<std::size_t, std::vector<Index>> m_batch_indices;
  std::map<std::size_t, std::vector<Index>> m_contracted_batch_indices;

 protected:
  bool is_exceptional_J(std::span<Index> bra, std::span<Index> ket) const;
};

/// Generator for ITF. ITF (Integrated Tensor Framework) is a domain-specific
/// language for tensor contractions used by parts of the Molpro quantum
/// chemistry program.
/// WIREs Comput Mol Sci 2012, 2: 242-253 doi: 10.1002/wcms.82
template <typename Context = ItfContext>
class ItfGenerator : public Generator<Context> {
 public:
  ItfGenerator() = default;
  ~ItfGenerator() = default;

  std::string get_format_name() const override { return "ITF"; }

  bool supports_named_sections() const override { return true; }

  bool requires_named_sections() const override { return true; }

  bool supports_index_batching() const override { return true; }

  std::size_t max_inline_sum_terms(const Context &ctx) const override {
    return ctx.inline_sum_terms();
  }

  DeclarationScope index_declaration_scope() const override {
    return DeclarationScope::Global;
  }

  DeclarationScope variable_declaration_scope() const override {
    return DeclarationScope::Global;
  }

  DeclarationScope tensor_declaration_scope() const override {
    return DeclarationScope::Global;
  }

  PrunableScalars prunable_scalars() const override {
    return PrunableScalars::Constants;
  }

  std::string represent(const Index &idx, const Context &ctx) const override {
    if (idx.has_proto_indices()) {
      throw Exception("ITF doesn't support proto indices");
    }

    const std::size_t ordinal = idx.ordinal().value();

    std::string name = ctx.index_name(idx.space(), ordinal);
    SEQUANT_ASSERT(!name.empty());

    if (name.size() > 1) {
      name = "{" + name + "}";
    }

    return name;
  }

  std::string get_name(const Tensor &tensor, const Context &ctx) const {
    std::string name = toUtf8(tensor.label());

    if (auto it = m_label_suffixes.find(tensor); it != m_label_suffixes.end()) {
      name += it->second;
    }

    if (tensor.num_indices() > 0) {
      name += ":";
      for (const Index &idx : tensor.const_indices()) {
        name += detail::block_tag(ctx.get_tag(idx.space()), idx);
      }

      if (name.back() == ':') {
        // all tags have been empty -> remove colon and leave tensor untagged
        name.erase(name.size() - 1);
      }
    }

    return name;
  }

  std::string represent(const Tensor &tensor,
                        const Context &ctx) const override {
    std::string representation = get_name(tensor, ctx);

    representation += "[";

    for (const Index &idx : tensor.indices()) {
      representation += represent(idx, ctx);
    }

    representation += "]";

    return representation;
  }

  std::string represent(const Variable &variable,
                        const Context &) const override {
    return toUtf8(variable.label()) + "[]";
  }

  std::string represent(const Constant &constant,
                        const Context &) const override {
    std::stringstream sstream;
    if (constant.value().imag() != 0) {
      sstream << "(" << constant.value().real();
      if (constant.value().imag() < 0) {
        sstream << " - j" << (-1 * constant.value().imag());
      } else {
        sstream << " + j" << constant.value().imag();
      }
      sstream << ")";
    } else {
      sstream << constant.value().real();
    }
    return sstream.str();
  }

  std::string represent(const Power &power, const Context &ctx) const override {
    const ExprPtr &base = power.base();
    // ITF can only express powers of Constants
    if (!base->is<Constant>()) {
      throw Exception(
          "ITF only supports Power with a Constant base; got base of type " +
          base->type_name());
    }
    auto s =
        detail::format_power_base(base, represent(base->as<Constant>(), ctx)) +
        "**" +
        detail::format_power_exponent(power.exponent(),
                                      /*double_slash*/ false);
    if (power.conjugated() && (base->as<Constant>().value().imag() != 0 ||
                               power.exponent().imag() != 0)) {
      s = "(" + s + ").conjugate()";
    }
    return s;
  }

  std::string represent(const TensorPower &, const Context &) const override {
    throw Exception("ITF has no element-wise tensor power");
  }

  void create(const Tensor &tensor, bool zero_init,
              const Context &ctx) override {
    if (!zero_init) {
      throw Exception("Can't create ITF tensor without setting it to zero");
    }

    append_line("alloc " + represent(tensor, ctx));
    begin_contracted_batching(tensor, ctx);
  }

  void load(const Tensor &tensor, bool set_to_zero,
            const Context &ctx) override {
    if (set_to_zero) {
      create(tensor, true, ctx);
      return;
    }

    append_line("load " + represent(tensor, ctx));
    begin_contracted_batching(tensor, ctx);
  }

  void set_to_zero(const Tensor &tensor, const Context &ctx) override {
    append_line("." + represent(tensor, ctx) + " := 0 * " +
                represent(tensor, ctx));
  }

  void unload(const Tensor &tensor, const Context &ctx) override {
    append_line("drop " + represent(tensor, ctx));
  }

  void destroy(const Tensor &tensor, const Context &ctx) override {
    // There exists no real notion of deleting/destroying a given tensor
    unload(tensor, ctx);
  }

  void persist(const Tensor &tensor, const Context &ctx) override {
    end_contracted_batching(tensor);
    append_line("store " + represent(tensor, ctx));
  }

  void create(const Variable &variable, bool zero_init,
              const Context &ctx) override {
    if (!zero_init) {
      throw Exception("Can't create ITF variable without setting it to zero");
    }

    append_line("alloc " + represent(variable, ctx));
  }

  void load(const Variable &variable, bool set_to_zero,
            const Context &ctx) override {
    if (set_to_zero) {
      create(variable, true, ctx);
      return;
    }

    append_line("load " + represent(variable, ctx));
  }

  void set_to_zero(const Variable &variable, const Context &ctx) override {
    append_line("." + represent(variable, ctx) + " := 0 * One[]");
  }

  void unload(const Variable &variable, const Context &ctx) override {
    append_line("drop " + represent(variable, ctx));
  }

  void destroy(const Variable &variable, const Context &ctx) override {
    // There exists no real notion of deleting/destroying a given variable
    unload(variable, ctx);
  }

  void persist(const Variable &variable, const Context &ctx) override {
    append_line("store " + represent(variable, ctx));
  }

  void compute(const Expr &expression, const Variable &result,
               const Context &ctx) override {
    append_line("." + represent(result, ctx) +
                " += " + stringify(expression, ctx));
  }

  void compute(const Expr &expression, const Tensor &result,
               const Context &ctx) override {
    append_line("." + represent(result, ctx) +
                " += " + stringify(expression, ctx));
  }

  void declare(const Index &idx, const Context &ctx) override {
    append_line("index-space: " + represent(idx, ctx) + ", " +
                ctx.get_name(idx.space()) + ", " + ctx.get_tag(idx.space()));
  }

  void declare(const Variable &variable, UsageSet usage,
               const Context &ctx) override {
    append("tensor: " + represent(variable, ctx) + ", ");

    std::optional<std::string> import_name = ctx.import_name(variable);
    bool needs_import = import_name.has_value() || usage == Usage::Terminal ||
                        usage == Usage::Result;

    if (needs_import) {
      if (import_name.has_value()) {
        append(import_name.value());
      } else {
        append(toUtf8(variable.label()));
      }
    } else {
      append("!Create{type:scalar}");
    }

    append_line();
  }

  void declare(const Tensor &tensor, UsageSet usage, const Context &) override {
    // written once all are known, as which of them keep their names depends on
    // all of them
    m_declarations.emplace_back(tensor, usage);
  }

  /// @returns whether ITF finds the tensor under its label
  static bool named_by_label(const Tensor &tensor, UsageSet usage,
                             const Context &ctx) {
    return !ctx.import_name(tensor).has_value() &&
           (usage == Usage::Terminal || usage == Usage::Result);
  }

  void write_declaration(const Tensor &tensor, UsageSet usage,
                         const Context &ctx) {
    std::optional<std::string> import_name = ctx.import_name(tensor);
    bool needs_import = import_name.has_value() || usage == Usage::Terminal ||
                        usage == Usage::Result;

    append("tensor: " + represent(tensor, ctx) + ", ");

    const AnyIrrepSet *irreps = ctx.irreps_of(tensor);

    const bool annotate_irrep =
        irreps && !ctx.irrep_context().is_totally_symmetric(*irreps);

    if (needs_import) {
      if (import_name.has_value()) {
        append(import_name.value());
      } else {
        append(get_name(tensor, ctx));
      }

      if (annotate_irrep) {
        // IRREPs of imported tensors are only given for informational purposes
        append(" // " + irrep_entry(tensor, *irreps, ctx));
      }
    } else {
      append("!Create{type:");
      append(usage == Usage::Intermediate ? "plain" : "disk");
      if (annotate_irrep) {
        append("; " + irrep_entry(tensor, *irreps, ctx));
      }
      append("}");
    }

    append_line();
  }

  /// ITF tells tensors apart by name, which leaves out indices of spaces with
  /// an empty tag (and what else two tensor blocks with equal tags differ in).
  /// A block that would be named like one declared before gets another label
  void keep_name_unique(const Tensor &tensor, UsageSet usage,
                        const Context &ctx) {
    const std::string name = get_name(tensor, ctx);
    auto [it, inserted] = m_declared_names.try_emplace(name, tensor);
    if (inserted || TensorBlockEqualComparator{}(it->second, tensor)) return;

    if (named_by_label(tensor, usage, ctx)) {
      throw Exception("ITF can't tell apart two inputs or results named '" +
                      name +
                      "'. Give the index spaces that their blocks differ in "
                      "distinct tags");
    }

    std::size_t n = 2;
    do {
      m_label_suffixes[tensor] = "X" + std::to_string(n++);
    } while (
        !m_declared_names.try_emplace(get_name(tensor, ctx), tensor).second);
  }

  /// @returns The ITF specification of the given tensor's IRREPs as
  /// "irrep:<comma-separated list of IRREP names>"
  /// @throws Exception if the tensor spans no IRREP at all
  static std::string irrep_entry(const Tensor &tensor,
                                 const AnyIrrepSet &irreps,
                                 const Context &ctx) {
    std::string entry = "irrep:";

    if (irreps.is_any()) {
      return entry + ctx.any_irreps_name();
    }
    if (irreps.empty()) {
      throw Exception("Tensor " + toUtf8(tensor.label()) +
                      " spans no IRREP (i.e. it vanishes by symmetry)");
    }

    bool first = true;
    irreps.for_each([&](const AnyIrrep &irrep) {
      if (!first) {
        entry += ",";
      }
      first = false;
      entry += ctx.irrep_name(irrep);
    });

    return entry;
  }

  void all_indices_declared(std::size_t amount, const Context &) override {
    if (amount > 0) {
      append_line();
    }
  }

  void all_variables_declared(std::size_t amount, const Context &) override {
    if (amount > 0) {
      append_line();
    }
  }

  void all_tensors_declared(std::size_t amount, const Context &ctx) override {
    // those found under their label come first, the others give way
    for (const bool by_label : {true, false}) {
      for (const auto &[tensor, usage] : m_declarations) {
        if (named_by_label(tensor, usage, ctx) == by_label) {
          keep_name_unique(tensor, usage, ctx);
        }
      }
    }
    for (const auto &[tensor, usage] : m_declarations) {
      write_declaration(tensor, usage, ctx);
    }
    m_declarations.clear();

    if (amount > 0) {
      append_line();
    }
  }

  void begin_declarations(DeclarationScope scope, const Context &) override {
    if (scope == DeclarationScope::Global) {
      append_line("---- decl");
    }
  }

  void end_declarations(DeclarationScope scope, const Context &) override {
    if (scope == DeclarationScope::Global) {
      append_line();
    }
  }

  void insert_comment(const std::string &comment, const Context &) override {
    append_line("// " + comment);
  }

  void begin_named_section(std::string_view name, const Context &) override {
    append_line("---- code(\"" + std::string(name) + "\")");
  }

  void end_named_section(std::string_view /*name*/, const Context &) override {
    end_batching();

    append_line();
    append_line();
  }

  void begin_expression(const Context &ctx) override {
    m_contractedBatchPending =
        !ctx.contracted_batch_indices(ctx.current_expression_id()).empty();
    if (!m_generated.empty() && !m_generated.ends_with("\n\n") &&
        !m_generated.ends_with(")\n")) {
      append_line();
    }

    if (ctx.is_batched(ctx.current_expression_id())) {
      std::span<const Index> batchIndices =
          ctx.batch_indices(ctx.current_expression_id());

      SEQUANT_ASSERT(std::ranges::is_sorted(
          batchIndices, std::greater<>{},
          [](const Index &idx) { return idx.basis().extent(); }));

      std::size_t num_shared = 0;
      for (std::size_t i = 0;
           i < std::min(m_currentBatchIndices.size(), batchIndices.size());
           ++i) {
        if (batchIndices[i] != m_currentBatchIndices[i]) {
          break;
        }
        ++num_shared;
      }

      // ITF is able to fuse index batching for indices of the same space
      std::size_t num_fuseable = std::ranges::distance(
          batchIndices.begin(),
          std::ranges::partition_point(
              batchIndices, [&batchIndices](const Index &idx) {
                return idx.space() == batchIndices.front().space();
              }));

      if (num_shared >= num_fuseable &&
          num_shared == m_currentBatchIndices.size()) {
        // "Reuse" previously started batch loop
        if (batchIndices.size() == num_shared) {
          return;
        }
      } else {
        // Drop previous loop and start a fresh one
        end_batching();
        num_shared = 0;
      }

      append("for [");
      for (std::size_t i = num_shared; i < batchIndices.size(); ++i) {
        append(represent(batchIndices[i], ctx));
        if (i + 1 < batchIndices.size()) {
          append(", ");
        }
      }
      append_line("]:");
      m_indent_level += 1;
      m_currentBatchIndices.assign(batchIndices.begin(), batchIndices.end());
    } else {
      end_batching();
    }
  }

  void end_expression(const Context &) override {
    SEQUANT_ASSERT(!m_contractedBatchOpen);
    m_contractedBatchPending = false;
  }

  void begin_export(const Context &) override {
    m_generated.clear();
    m_declared_names.clear();
    m_label_suffixes.clear();
    m_declarations.clear();
  }

  void end_export(const Context &) override {
    end_batching();

    append_line("---- end");
  }

  std::string get_generated_code() const override { return m_generated; }

 private:
  std::string m_generated;
  /// the tensor block declared under a name and, for those that would have
  /// shared one, what is appended to their label
  std::map<std::string, Tensor> m_declared_names;
  std::vector<std::pair<Tensor, UsageSet>> m_declarations;
  std::map<Tensor, std::string, TensorBlockLessThanComparator> m_label_suffixes;
  std::size_t m_indent_level = 0;
  // Batching over contracted indices: the first tensor touched by an expression
  // is its result. It is allocated/loaded before and stored after the loop.
  bool m_contractedBatchPending = false;
  bool m_contractedBatchOpen = false;
  std::optional<Tensor> m_contractedBatchResult;
  std::vector<Index> m_currentBatchIndices;

  std::string stringify(const Expr &expr, const Context &ctx) const {
    if (expr.is<Tensor>()) {
      return represent(expr.as<Tensor>(), ctx);
    } else if (expr.is<Variable>()) {
      return represent(expr.as<Variable>(), ctx);
    } else if (expr.is<Constant>()) {
      return represent(expr.as<Constant>(), ctx);
    } else if (expr.is<Power>()) {
      return represent(expr.as<Power>(), ctx);
    } else if (expr.is<TensorPower>()) {
      return represent(expr.as<TensorPower>(), ctx);
    } else if (expr.is<Product>()) {
      const Product &product = expr.as<Product>();

      if (product.factors().size() > 2) {
        throw Exception("ITF can only handle binary contractions");
      }

      std::string repr;

      if (!product.scalar().is_identity()) {
        repr += represent(Constant(product.scalar()), ctx) + " * ";
      }

      for (std::size_t i = 0; i < product.size(); ++i) {
        repr += stringify(*product.factor(i), ctx);

        if (i + 1 < product.size()) {
          repr += " ";
        }
      }

      return repr;
    } else if (expr.is<Sum>()) {
      // Sums of (scaled) tensors can be written as an operand of a
      // contraction: (2*K[abij] - K[baij])
      std::string repr = "(";
      bool first = true;
      for (const ExprPtr &summand : expr.as<Sum>().summands()) {
        const Tensor *tensor = nullptr;
        std::string coefficient;
        bool negative = false;
        if (summand->is<Tensor>()) {
          tensor = &summand->as<Tensor>();
        } else if (summand->is<Product>() &&
                   summand->as<Product>().size() == 1 &&
                   summand->as<Product>().factor(0)->is<Tensor>()) {
          const Product &product = summand->as<Product>();
          tensor = &product.factor(0)->as<Tensor>();
          if (!product.scalar().is_identity()) {
            coefficient = represent(Constant(product.scalar()), ctx);
            if (coefficient.starts_with('-')) {
              negative = true;
              coefficient.erase(0, 1);
            }
          }
        }
        if (!tensor) {
          throw Exception(
              "ITF can only sum up (scaled) tensors within a contraction");
        }
        if (first) {
          repr += negative ? "-" : "";
        } else {
          repr += negative ? " - " : " + ";
        }
        if (!coefficient.empty()) {
          repr += coefficient + "*";
        }
        repr += represent(*tensor, ctx);
        first = false;
      }
      return repr + ")";
    }

    throw Exception("Unsupported expression type in ItfGenerator::compute");
  }

  void append(const std::string &snippet) {
    if (snippet.empty()) {
      return;
    }

    std::string indent = std::string(m_indent_level, '\t');

    if (m_generated.empty() || m_generated.back() == '\n') {
      m_generated += indent;
    }

    std::size_t offset = 0;
    while (offset != std::string::npos) {
      std::size_t idx = snippet.find('\n', offset);
      if (idx == std::string::npos) {
        m_generated.append(snippet.data() + offset,
                           snippet.data() + snippet.size());
      } else {
        idx += 1;
        m_generated.append(snippet.data() + offset, snippet.data() + idx);
      }

      offset = idx;
    }
  }

  void append_line(const std::string &snippet = {}) {
    append(snippet);
    m_generated += "\n";
  }

  void begin_contracted_batching(const Tensor &result, const Context &ctx) {
    if (!m_contractedBatchPending) {
      return;
    }

    m_contractedBatchPending = false;
    m_contractedBatchOpen = true;
    m_contractedBatchResult = result;

    std::span<const Index> indices =
        ctx.contracted_batch_indices(ctx.current_expression_id());
    append("for [");
    for (std::size_t i = 0; i < indices.size(); ++i) {
      append(represent(indices[i], ctx));
      if (i + 1 < indices.size()) {
        append(", ");
      }
    }
    append_line("]:");
    m_indent_level += 1;
  }

  void end_contracted_batching(const Tensor &result) {
    if (!m_contractedBatchOpen || result != *m_contractedBatchResult) {
      return;
    }

    SEQUANT_ASSERT(m_indent_level > 0);
    m_indent_level -= 1;
    m_contractedBatchOpen = false;
    m_contractedBatchResult.reset();
  }

  void end_batching() {
    if (!m_currentBatchIndices.empty()) {
      m_currentBatchIndices.clear();
      SEQUANT_ASSERT(m_indent_level > 0);
      m_indent_level = 0;
    }
  }
};

}  // namespace sequant

#endif  // SEQUANT_CORE_EXPORT_ITF_HPP
