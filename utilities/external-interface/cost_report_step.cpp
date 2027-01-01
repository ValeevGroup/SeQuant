#include "cost_report_step.hpp"
#include "filter_step.hpp"
#include "processing_data.hpp"
#include "processing_step_factory.hpp"
#include "utils.hpp"

#include <SeQuant/core/asy_cost.hpp>
#include <SeQuant/core/eval/cache_manager.hpp>
#include <SeQuant/core/eval/eval_expr.hpp>
#include <SeQuant/core/eval/eval_node.hpp>
#include <SeQuant/core/eval/eval_node_compare.hpp>
#include <SeQuant/core/eval/result.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/expressions/result_expr.hpp>
#include <SeQuant/core/rational.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/expr.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/string.hpp>
#include <SeQuant/domain/mbpt/spin.hpp>
#include <SeQuant/version.hpp>

#include <nlohmann/json.hpp>

#include <algorithm>
#include <cctype>
#include <cstddef>
#include <cwctype>
#include <filesystem>
#include <format>
#include <fstream>
#include <map>
#include <ostream>
#include <ranges>
#include <set>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

namespace sequant::util::extint {

SEQUANT_EXTINT_REGISTER_STEP_TYPE(CostReportStep);

namespace {

/// A binarized evaluation-tree node, keyed in the catalog by structural
/// hash/equality so equal intermediates across terms collapse to one entry.
using TreeNode = EvalNode<EvalExpr>;
using Hasher = TreeNodeHasher<TreeNode>;
using Comparator = TreeNodeEqualityComparator<TreeNode>;

/// Catalog entry for one distinct operation (internal eval-tree node).
struct Record {
  std::size_t uses = 0;       ///< how often the trees build this node
  AsyCost memory, flops;      ///< result footprint and local op count
  std::string label, spaces;  ///< tensor label and space signature
  /// Whether some term builds it as an intermediate rather than as its result
  bool intermediate = false;
};

/// Cost analysis of one result expression. Move-only because catalog keys
/// point into `trees`.
struct ExpressionCost {
  std::string name;
  std::size_t n_terms = 0, n_distinct = 0, n_reused = 0;
  AsyCost largest_mem, peak_storage, total_flops;
  /// Binarized tree per summand; `catalog` keys point into `trees`.
  std::vector<TreeNode> trees;
  std::unordered_map<const TreeNode *, Record, Hasher, Comparator> catalog;

  ExpressionCost() = default;
  ExpressionCost(const ExpressionCost &) = delete;
  ExpressionCost &operator=(const ExpressionCost &) = delete;
  ExpressionCost(ExpressionCost &&) = default;
  ExpressionCost &operator=(ExpressionCost &&) = default;
};

/// Cache-simulation totals across all analyzed expressions.
struct CacheCost {
  std::size_t n_cached = 0, n_persistent = 0;
  AsyCost cached_footprint, peak_cached_footprint, persistent_footprint;
  AsyCost cached_ops, persistent_ops, volatile_ops;
};

std::string space_signature(const EvalExpr &ev,
                            const CostReportStep::Options &options) {
  if (!ev.is_tensor()) return "scalar";
  std::string result;
  for (const auto &idx : ev.as_tensor().const_braketaux_indices()) {
    auto it = options.space_symbols.find(
        mbpt::spinannotation_remove(idx.space().base_key()));
    result += it != options.space_symbols.end() ? std::string_view(it->second)
                                                : std::string_view("X");
  }
  return result;
}

/// Like EvalExpr::label, but with a tensor's indices in their slot order, as
/// space_signature lists them, rather than in the order its evaluation lays
/// them out
std::string slot_label(const EvalExpr &ev) {
  if (!ev.is_tensor()) return ev.label();
  return toUtf8(ev.as_tensor().label()) + "(" +
         csv_labels(ev.as_tensor().const_braketaux_indices()) + ")";
}

AsyCost result_memory(const EvalExpr &ev) {
  // Aux indices count towards the size, consistent with space_signature
  return ev.is_tensor() ? AsyCost{sequant::detail::basis_counts(ev.as_tensor())}
                        : AsyCost::zero();
}

/// The storage of the heaviest operation in @p tree, compared at the
/// registered index-space sizes rather than by symbolic degree
AsyCost numeric_peak_storage(const TreeNode &tree) {
  return min_storage(tree, [](const AsyCost &a, const AsyCost &b) {
    return a.ops() < b.ops();
  });
}

/// Whether @p n scales its left operand by a constant
bool is_scaling(const TreeNode &n) {
  return !n.leaf() && n->op_type() == EvalOp::Product &&
         n.right()->is_constant();
}

/// Whether @p n is a product of two tensors
bool is_contraction(const TreeNode &n) {
  return !n.leaf() && n->op_type() == EvalOp::Product &&
         n.left()->is_tensor() && n.right()->is_tensor();
}

/// Calls @p f on every term of @p expr. Summands of nested sums are terms too;
/// products are left as they are, since their nesting is the factorization
/// chosen by the optimizer.
template <typename F>
void for_each_term(const ExprPtr &expr, F &&f) {
  if (expr->is<Sum>()) {
    for (const ExprPtr &summand : expr->as<Sum>().summands())
      for_each_term(summand, f);
  } else {
    f(expr);
  }
}

/// Counts the leaf terms that `for_each_term` will visit.
std::size_t count_terms(const ExprPtr &expr) {
  if (!expr->is<Sum>()) return 1;
  std::size_t n = 0;
  for (const ExprPtr &summand : expr->as<Sum>().summands())
    n += count_terms(summand);
  return n;
}

/// Leading (highest-degree) monomial of @p cost, without its numeric prefactor.
std::string peak_scaling(const AsyCost &cost) {
  std::string text = cost.text();
  if (const auto plus = text.find(" + "); plus != std::string::npos)
    text.erase(plus);
  // AsyCostEntry::text() writes a non-unit rational prefactor as `<num>*` or
  // `<num>/<den>*`; strip only that prefix so a '*' in a space label is kept.
  std::size_t pos = 0;
  while (pos < text.size() &&
         (std::isdigit(static_cast<unsigned char>(text[pos])) ||
          text[pos] == '/')) {
    ++pos;
  }
  if (pos > 0 && pos < text.size() && text[pos] == '*') text.erase(0, pos + 1);
  return text;
}

/// Wraps @p s in a CommonMark inline code span so Markdown/HTML characters
/// cannot inject into headings.
std::string inline_code(std::string_view s) {
  std::size_t max_run = 0, run = 0;
  for (char c : s) {
    run = (c == '`') ? run + 1 : 0;
    max_run = std::max(max_run, run);
  }
  const std::string fence(max_run + 1, '`');
  const bool pad = !s.empty() && (s.front() == '`' || s.back() == '`');
  return pad ? fence + " " + std::string(s) + " " + fence
             : fence + std::string(s) + fence;
}

ExpressionCost analyze(std::string name, const ResultExpr &expr,
                       const CostReportStep::Options &options) {
  ExpressionCost res;
  res.name = std::move(name);

  ExprPtr rhs = expr.expression()->clone();
  pop_symmetrizer(rhs);

  auto scan = [&](const TreeNode &tree) {
    // A term's root is its result, not an intermediate. Binarization scales by
    // a prefactor other than 1 in a node of its own, whose operand is then the
    // result before scaling.
    std::vector<const TreeNode *> result_nodes{&tree};
    while (is_scaling(*result_nodes.back()))
      result_nodes.push_back(&result_nodes.back()->left());
    tree.visit_internal([&](const TreeNode &node) {
      auto [it, inserted] = res.catalog.try_emplace(&node);
      Record &rec = it->second;
      const bool is_result =
          std::ranges::find(result_nodes, &node) != result_nodes.end();
      if (inserted) {
        rec.memory = result_memory(*node);
        rec.flops = Flops{}(node);
        // A result is named as in the equation: below a scaling node, the
        // result before scaling still carries an intermediate's name
        const TreeNode &named = is_result ? tree : node;
        rec.label = slot_label(*named);
        rec.spaces = space_signature(*named, options);
      }
      ++rec.uses;
      if (rec.intermediate || is_result) return;
      rec.intermediate = true;
      if (inserted) return;
      // First built as some term's result: list it as this intermediate, whose
      // label, indices and construction can differ
      rec.label = slot_label(*node);
      rec.spaces = space_signature(*node, options);
      auto entry = res.catalog.extract(it);
      entry.key() = &node;
      res.catalog.insert(std::move(entry));
    });
  };

  auto handle = [&](const ExprPtr &summand) {
    ResultExpr term = expr;
    term.expression() = summand;
    // Push before scanning so catalog pointer keys point into `res.trees`.
    SEQUANT_ASSERT(res.trees.size() < res.trees.capacity());
    res.trees.push_back(binarize<EvalExpr>(term));
    const TreeNode &tree = res.trees.back();
    scan(tree);
    // Peak storage is the heaviest single operation over all terms; total
    // operations are summed over them
    const AsyCost ps = numeric_peak_storage(tree);
    if (res.peak_storage.ops() < ps.ops()) res.peak_storage = ps;
    res.total_flops = res.total_flops + asy_cost(tree);
  };

  // Reserve the exact term count (including nested sums) so `res.trees` never
  // reallocates, keeping catalog pointer keys valid and avoiding deep copies.
  res.trees.reserve(count_terms(rhs));
  for_each_term(rhs, handle);
  res.n_terms = res.trees.size();

  for (const auto &[_, rec] : res.catalog) {
    if (!rec.intermediate || rec.memory == AsyCost::zero()) continue;
    ++res.n_distinct;
    if (res.largest_mem.ops() < rec.memory.ops()) res.largest_mem = rec.memory;
    if (rec.uses >= 2) ++res.n_reused;
  }
  return res;
}

CacheCost simulate_cache(const CostReportStep::CacheOptions &options,
                         const std::vector<ExpressionCost> &costs,
                         double bytes_per_elem) {
  // A view rather than a copy: copying a tree copies all its nodes
  auto forest =
      costs | std::views::transform(&ExpressionCost::trees) | std::views::join;

  auto is_volatile = [&](const TreeNode &n) {
    return options.is_volatile && n.leaf() && n->is_tensor() &&
           options.is_volatile->matches(n->as_tensor());
  };
  auto cm = cache_manager(
      forest, is_volatile, options.min_repeats,
      [bytes_per_elem](const TreeNode &n) {
        return result_memory(*n).ops() * bytes_per_elem;
      },
      options.max_footprint);

  // The cache may also keep a node that is only ever some term's result, or a
  // scalar, which the intermediates do not include
  auto is_intermediate = [&](const TreeNode &n) {
    return std::ranges::any_of(costs, [&](const ExpressionCost &c) {
      auto it = c.catalog.find(&n);
      return it != c.catalog.end() && it->second.intermediate;
    });
  };
  CacheCost r;
  std::unordered_map<const TreeNode *, AsyCost, Hasher, Comparator> cached_mem;
  cm.for_each_key([&](const TreeNode &n) {
    const AsyCost mem = result_memory(*n);
    if (mem == AsyCost::zero() || !is_intermediate(n)) return;
    r.cached_footprint += mem;
    ++r.n_cached;
    if (cm.persistent(n)) {
      r.persistent_footprint += mem;
      ++r.n_persistent;
    }
    cached_mem.emplace(&n, mem);
  });

  // Drive `cm` directly with a dummy token so cache hits, evictions, and
  // cached operation counts match the evaluation backend's CacheManager
  // semantics with zero drift.
  const auto token = eval_result<ResultScalar<double>>(0.0);
  const auto volatility =
      options.is_volatile
          ? sequant::eval::compute_volatility(forest, is_volatile)
          : std::unordered_map<std::size_t, bool>{};
  AsyCost curr_cached = AsyCost::zero();

  auto walk = [&](auto &self, const TreeNode &node) -> void {
    if (node.leaf()) return;
    if (cm.access(node)) {
      if (!cm.alive(node)) {
        if (auto it = cached_mem.find(&node); it != cached_mem.end()) {
          curr_cached -= it->second;
        }
      }
      return;
    }
    self(self, node.left());
    self(self, node.right());
    const AsyCost op = Flops{}(node);
    r.cached_ops += op;
    if (options.is_volatile) {
      const auto vit = volatility.find(node->hash_value());
      if (vit != volatility.end() && vit->second) {
        r.volatile_ops += op;
      } else {
        r.persistent_ops += op;
      }
    }
    if (cm.exists(node)) {
      (void)cm.store_and_access(node, token);
      if (cm.alive(node)) {
        if (auto it = cached_mem.find(&node); it != cached_mem.end()) {
          curr_cached += it->second;
          if (r.peak_cached_footprint.ops() < curr_cached.ops()) {
            r.peak_cached_footprint = curr_cached;
          }
        }
      }
    }
  };
  for (const TreeNode &tree : forest) walk(walk, tree);

  return r;
}

/// Serializes a binarized tree back to a parenthesized string
std::string full_expr(const TreeNode &n) {
  if (n.leaf()) return n->label();
  if (n->op_type() == EvalOp::Adjoint) return full_expr(n.left()) + "+";
  if (n->op_type() == EvalOp::Broadcast) return full_expr(n.left());
  if (n->op_type() == EvalOp::Power)
    return full_expr(n.left()) + "^(" + sequant::to_string(power_exponent(n)) +
           ")";
  const char *op = n->op_type() == EvalOp::Product ? " * " : " + ";
  return "(" + full_expr(n.left()) + op + full_expr(n.right()) + ")";
}

double mb(const AsyCost &c, double bytes_per_elem) {
  return c.ops() * bytes_per_elem / (1024.0 * 1024.0);
}

/// Bytes per stored element: 16 if any index of the analyzed expressions lives
/// in a complex-valued space, 8 otherwise
double bytes_per_element(const std::vector<ExpressionCost> &costs) {
  for (const auto &cost : costs)
    for (const auto &tree : cost.trees) {
      bool complex = false;
      tree.visit([&](const TreeNode &n) {
        if (complex || !n->is_tensor()) return;
        for (const auto &idx : n->as_tensor().const_braketaux_indices())
          if (idx.basis().field() == Field::Complex) complex = true;
      });
      if (complex) return 16.0;
    }
  return 8.0;
}

/// A table row: the sort key, the construction string (built once, as the
/// sort compares it often) and the catalog entry
struct Row {
  double key;
  std::string construction;
  const Record *rec;
};

/// Sorts @p rows by decreasing key, ties broken on the construction string so
/// that the order does not depend on unordered_map iteration
void sort_rows(std::vector<Row> &rows) {
  std::ranges::sort(rows, [](const Row &a, const Row &b) {
    if (a.key != b.key) return b.key < a.key;
    return a.construction < b.construction;
  });
}

void report_largest(const ExpressionCost &cost, std::size_t top_n,
                    double bytes_per_elem, std::ostream &out) {
  std::vector<Row> rows;
  for (const auto &[node, rec] : cost.catalog)
    if (rec.intermediate && rec.memory != AsyCost::zero())
      rows.push_back({mb(rec.memory, bytes_per_elem), full_expr(*node), &rec});
  sort_rows(rows);
  out << "| Rank | Result | Spaces | Memory (MB) | Uses | Construction | "
         "Local ops |\n|---|---|---|---|---|---|---|\n";
  for (std::size_t i = 0; i < rows.size() && i < top_n; ++i) {
    const Row &row = rows[i];
    out << std::format("| {} | {} | {} | {:.4f} | {} | {} | {} |\n", i + 1,
                       row.rec->label, row.rec->spaces, row.key, row.rec->uses,
                       row.construction, row.rec->flops.text());
  }
}

void report_expensive(const ExpressionCost &cost, std::size_t top_n,
                      std::ostream &out) {
  std::vector<Row> rows;
  for (const auto &[node, rec] : cost.catalog)
    if (is_contraction(*node))
      rows.push_back({rec.flops.ops(), full_expr(*node), &rec});
  sort_rows(rows);
  out << "| Rank | Result | Spaces | Uses | Construction | "
         "Operations |\n|---|---|---|---|---|---|\n";
  for (std::size_t i = 0; i < rows.size() && i < top_n; ++i) {
    const Row &row = rows[i];
    out << std::format("| {} | {} | {} | {} | {} | {} |\n", i + 1,
                       row.rec->label, row.rec->spaces, row.rec->uses,
                       row.construction, row.rec->flops.text());
  }
}

void report_shape_census(const ExpressionCost &cost, double bytes_per_elem,
                         std::ostream &out) {
  struct Agg {
    std::size_t count = 0, uses = 0;
    AsyCost mem;
  };
  std::map<std::string, Agg> by_shape;
  for (const auto &[_, rec] : cost.catalog) {
    if (!rec.intermediate || rec.memory == AsyCost::zero()) continue;
    auto &g = by_shape[rec.spaces];
    ++g.count;
    g.uses += rec.uses;
    // One signature can cover spaces of different sizes (every unlisted space
    // is 'X'), so the shape's size is that of its largest instance
    if (g.mem.ops() < rec.memory.ops()) g.mem = rec.memory;
  }
  std::vector<std::pair<std::string, Agg>> rows(by_shape.begin(),
                                                by_shape.end());
  std::ranges::sort(rows, [](const auto &a, const auto &b) {
    const double sa = a.second.mem.ops(), sb = b.second.mem.ops();
    if (sa != sb) return sb < sa;
    return a.first < b.first;
  });
  out << "| Shape | Size (MB) | # Distinct | Total uses |\n|---|---|---|---|\n";
  for (const auto &[shape, g] : rows)
    out << std::format("| {} | {:.4f} | {} | {} |\n", shape,
                       mb(g.mem, bytes_per_elem), g.count, g.uses);
}

void write_report(const CostReportStep::Options &options,
                  const std::vector<ExpressionCost> &costs,
                  const CacheCost &cache, double bytes_per_elem,
                  std::ostream &out) {
  out << "# SeQuant cost analysis\n";
  if (!options.omit_revision)
    out << std::format("\n_SeQuant: {}_\n", git_revision());
  out << std::format("\nSizes in MB ({} bytes/element).\n", bytes_per_elem);
  for (const auto &cost : costs) {
    out << std::format("\n## {}\n", cost.name);
    out << std::format(
        "\nTerms: {}; distinct intermediates: {}; reused: {}; largest: {:.4f} "
        "MB; peak storage: {:.4f} MB.\n",
        cost.n_terms, cost.n_distinct, cost.n_reused,
        mb(cost.largest_mem, bytes_per_elem),
        mb(cost.peak_storage, bytes_per_elem));
    out << std::format("\nTotal operations (symbolic): {}\n",
                       cost.total_flops.text());
    out << std::format("Peak scaling: {}\n", peak_scaling(cost.total_flops));
    out << "\n### Largest intermediates\n\n";
    report_largest(cost, options.top_n, bytes_per_elem, out);
    out << "\n### Most expensive contractions\n\n";
    report_expensive(cost, options.top_n, out);
    out << "\n### Shape census\n\n";
    report_shape_census(cost, bytes_per_elem, out);
  }
  if (options.cache) {
    if (options.cache->is_volatile) {
      out << std::format(
          "\n## Cache (gated, volatile leaf = {}, min_repeats = {})\n\n",
          inline_code(options.cache->volatile_spec),
          options.cache->min_repeats);
    } else {
      out << std::format("\n## Cache (gated, min_repeats = {})\n\n",
                         options.cache->min_repeats);
    }
    out << "| Metric | Value |\n|---|---|\n";
    out << std::format("| Cached | {} |\n", cache.n_cached);
    if (options.cache->is_volatile) {
      out << std::format("| Persistent | {} |\n", cache.n_persistent);
      out << std::format("| Persistent footprint (MB) | {:.4f} |\n",
                         mb(cache.persistent_footprint, bytes_per_elem));
    }
    out << std::format("| Peak cached footprint (MB) | {:.4f} |\n",
                       mb(cache.peak_cached_footprint, bytes_per_elem));
    out << std::format("| Total cached footprint (MB) | {:.4f} |\n",
                       mb(cache.cached_footprint, bytes_per_elem));
    out << std::format("| Cached operations (symbolic) | {} |\n",
                       cache.cached_ops.text());
    if (options.cache->is_volatile) {
      out << std::format("| Persistent operations (symbolic) | {} |\n",
                         cache.persistent_ops.text());
      out << std::format("| Volatile operations (symbolic) | {} |\n",
                         cache.volatile_ops.text());
    }
  }
}

/// Section name of an expression without a result label
constexpr std::string_view unnamed = "Unnamed";

std::string expression_name(const ResultExpr &expr) {
  return expr.has_label() ? toUtf8(expr.label()) : std::string(unnamed);
}

/// The label of @p expr with its bra, ket and (if any) aux indices, e.g.
/// `R2(a_1,u_2;u_1,i_1)`; just the label for a scalar
std::string head_name(const ResultExpr &expr) {
  std::string result = toUtf8(expr.label());
  if (expr.bra().empty() && expr.ket().empty() && expr.aux().empty())
    return result;
  result += "(" + csv_labels(expr.bra()) + ";" + csv_labels(expr.ket());
  if (!expr.aux().empty()) result += ";" + csv_labels(expr.aux());
  return result + ")";
}

/// A section name; `labeled` is false for the placeholder of an unlabeled
/// expression
struct SectionName {
  std::string_view name;
  bool labeled;
};

/// Throws if two of @p names coincide. With @p file_names the names are
/// those of tree dumps, so they must not contain a path separator and must
/// differ in more than case (as file systems may ignore it).
void check_names(const std::vector<SectionName> &names, bool file_names,
                 std::string_view kind) {
  // Folded name -> whether its first owner is labeled
  std::map<std::wstring, bool> keys;
  for (const auto &[name, labeled] : names) {
    std::wstring key = toUtf16(name);
    if (file_names) {
      if (key.find_first_of(L"/\\") != std::wstring::npos) {
        throw Exception(std::string(kind) + " cannot name a tree dump after '" +
                        std::string(name) +
                        "', which contains a path separator");
      }
      for (wchar_t &c : key) c = std::towlower(c);
    }
    const auto [it, inserted] = keys.emplace(std::move(key), labeled);
    if (inserted) continue;
    if (file_names) {
      throw Exception(std::string(kind) + " would write several tree dumps '" +
                      std::string(name) +
                      "' (ignoring case, as some file systems do); report "
                      "them in separate steps");
    }
    if (!labeled && !it->second) {
      throw Exception(std::string(kind) +
                      " got several expressions without a result label; "
                      "report them in separate steps");
    }
    throw Exception(std::string(kind) +
                    " got several expressions with result '" +
                    std::string(name) + "'; report them in separate steps");
  }
}

bool get_bool(const std::string &name, const nlohmann::json &value) {
  if (!value.is_boolean()) {
    throw Exception("Value for " + name + " must be a boolean");
  }
  return value.get<bool>();
}

}  // namespace

std::string CostReportStep::kind() const { return "cost_report"; }

bool CostReportStep::accepts_options() const { return true; }

bool CostReportStep::requires_options() const { return false; }

void CostReportStep::set_options(const nlohmann::json &options) {
  if (!options.is_object()) {
    throw Exception(kind() + " expects a JSON object for its options!");
  }

  for (const auto &[key, value] : options.items()) {
    const std::string name = kind() + " option '" + key + "'";
    if (key == "output") {
      if (!value.is_string() || value.get<std::string>().empty()) {
        throw Exception("Value for " + name + " must be a non-empty string");
      }
      options_.output = value.get<std::string>();
    } else if (key == "top_n") {
      options_.top_n = parse_count(value, "Value for " + name);
    } else if (key == "dump_tree") {
      options_.dump_tree = get_bool(name, value);
    } else if (key == "omit_revision") {
      options_.omit_revision = get_bool(name, value);
    } else if (key == "space_symbols") {
      if (!value.is_object()) {
        throw Exception("Value for " + name +
                        " must be an object mapping space labels to "
                        "characters");
      }
      options_.space_symbols.clear();
      for (const auto &[label, symbol] : value.items()) {
        // One code point, which may take several bytes in UTF-8: exactly one
        // byte that is not a continuation byte (10xxxxxx)
        if (!symbol.is_string() ||
            std::ranges::count_if(symbol.get<std::string>(), [](char c) {
              return (static_cast<unsigned char>(c) & 0xC0) != 0x80;
            }) != 1) {
          throw Exception("Value for " + name + " entry '" + label +
                          "' must be a single character");
        }
        options_.space_symbols[toUtf16(label)] = symbol.get<std::string>();
      }
    } else if (key == "cache") {
      if (!value.is_object()) {
        throw Exception(name + " expects a JSON object");
      }
      CacheOptions cache;
      for (const auto &[ckey, cvalue] : value.items()) {
        const std::string cname = kind() + ".cache option '" + ckey + "'";
        if (ckey == "volatile") {
          cache.is_volatile =
              parse_tensor_filter(cvalue, kind() + ".cache.volatile");
          cache.volatile_spec = cvalue.dump();
        } else if (ckey == "min_repeats") {
          cache.min_repeats = parse_count(cvalue, "Value for " + cname);
          if (cache.min_repeats == 0) {
            throw Exception("Value for " + cname + " must be at least 1");
          }
        } else if (ckey == "max_footprint") {
          if (!cvalue.is_number() || cvalue.get<double>() < 0.0) {
            throw Exception("Value for " + cname +
                            " must be a non-negative number");
          }
          cache.max_footprint = cvalue.get<double>();
        } else {
          throw Exception("Unknown option key for " + kind() + ".cache: '" +
                          ckey + "'");
        }
      }
      options_.cache = std::move(cache);
    } else {
      throw Exception("Unknown option key for " + kind() + ": '" + key + "'");
    }
  }
}

void CostReportStep::check_space_symbols() const {
  const auto known = registered_space_labels();
  for (const auto &[label, _] : options_.space_symbols) {
    if (!known.contains(label)) {
      throw Exception("Unknown index space '" + toUtf8(label) + "' in " +
                      kind() + ".space_symbols");
    }
    // Shape signatures look up spaces with their spin annotation removed, so
    // an annotated key would never match
    if (mbpt::spinannotation_remove(label) != label) {
      throw Exception("Index space '" + toUtf8(label) + "' in " + kind() +
                      ".space_symbols carries a spin annotation; use its "
                      "spin-free label");
    }
  }
}

std::size_t CostReportStep::run(std::string_view step_id, ExecutionContext &ctx,
                                const std::vector<std::string_view> &inputs) {
  check_space_symbols();

  struct NamedExpr {
    const ResultExpr *expr;
    std::string input_id;
    /// Section name
    std::string name;
    /// What its tree dump is named after
    std::string dump_name;
  };
  // Gathered before any analysis, so that naming errors surface at once
  std::vector<NamedExpr> exprs;
  // Data reachable through several inputs is analyzed once
  std::set<std::size_t> seen;
  for (std::string_view input : inputs) {
    for (const ExecutionContext::Data<ProcessingData> &current :
         ctx.get_data(input)) {
      SEQUANT_ASSERT(!current.associated_ids.empty());
      if (!seen.insert(current.index).second) {
        continue;
      }
      const std::string input_id(current.associated_ids.front());
      try {
        const auto &data = convert_data<ExpressionData>(current.data.get());
        for (const ResultExpr &expr : data.expressions) {
          exprs.push_back({&expr, input_id, {}, {}});
        }
      } catch (const std::exception &e) {
        throw Exception("Error in " + kind() + " on input " + input_id + ": " +
                        e.what());
      }
    }
  }
  // Results that share a label, such as the blocks of one residual, are told
  // apart by their heads in sections and by ordinals in tree dump names
  {
    std::map<std::wstring, std::size_t> n_labeled, ordinal;
    for (const NamedExpr &e : exprs)
      if (e.expr->has_label()) ++n_labeled[e.expr->label()];
    for (NamedExpr &e : exprs) {
      if (!e.expr->has_label() || n_labeled[e.expr->label()] == 1) {
        e.name = e.dump_name = expression_name(*e.expr);
      } else {
        e.name = head_name(*e.expr);
        e.dump_name = toUtf8(e.expr->label()) + "." +
                      std::to_string(++ordinal[e.expr->label()]);
      }
    }
  }
  {
    std::vector<SectionName> names, dump_names;
    names.reserve(exprs.size());
    dump_names.reserve(exprs.size());
    for (const NamedExpr &e : exprs) {
      names.push_back({e.name, e.expr->has_label()});
      dump_names.push_back({e.dump_name, e.expr->has_label()});
    }
    check_names(names, false, kind());
    if (options_.dump_tree) check_names(dump_names, true, kind());
  }

  std::vector<ExpressionCost> costs;
  costs.reserve(exprs.size());
  for (const NamedExpr &e : exprs) {
    try {
      costs.push_back(analyze(e.name, *e.expr, options_));
    } catch (const std::exception &ex) {
      throw Exception("Error in " + kind() + " on input " + e.input_id + ": " +
                      ex.what());
    }
  }

  const std::filesystem::path output(
      options_.output.empty() ? std::string(step_id) + ".md" : options_.output);
  create_parent_directories(output, kind());

  // The report comes first, so that a run that fails writing it leaves no
  // tree dumps behind
  const double bytes_per_elem = bytes_per_element(costs);
  const CacheCost cache =
      options_.cache ? simulate_cache(*options_.cache, costs, bytes_per_elem)
                     : CacheCost{};

  std::ofstream out(output);
  if (!out)
    throw Exception("Cannot open output file '" + output.string() + "'");
  write_report(options_, costs, cache, bytes_per_elem, out);
  out.close();
  if (!out) {
    throw Exception("Failed writing output file '" + output.string() + "'");
  }

  if (options_.dump_tree) {
    for (std::size_t i = 0; i < costs.size(); ++i) {
      const std::filesystem::path path =
          output.parent_path() /
          (output.stem().string() + "." + exprs[i].dump_name + ".tree.txt");
      std::ofstream to(path);
      if (!to) throw Exception("Cannot open dump file '" + path.string() + "'");
      for (const auto &tree : costs[i].trees) to << full_expr(tree) << "\n";
      to.close();
      if (!to) {
        throw Exception("Failed writing dump file '" + path.string() + "'");
      }
    }
  }

  return 0;
}

}  // namespace sequant::util::extint
