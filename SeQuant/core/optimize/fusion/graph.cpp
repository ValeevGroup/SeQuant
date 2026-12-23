#include <SeQuant/core/optimize/fusion/graph.hpp>

#include <SeQuant/core/context.hpp>
#include <SeQuant/core/expressions/result_expr.hpp>
#include <SeQuant/core/hash.hpp>
#include <SeQuant/core/reserved.hpp>
#include <SeQuant/core/tensor_network.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/external/bliss/graph.hh>

#include <range/v3/view/indirect.hpp>

#include <algorithm>
#include <map>
#include <optional>
#include <unordered_map>
#include <utility>
#include <vector>

namespace sequant::opt::fusion {

namespace {

std::shared_ptr<const Node> make_product(std::shared_ptr<const Node> left,
                                         std::shared_ptr<const Node> right) {
  if (!left) return right;
  if (!right) return left;
  auto node = std::make_shared<Node>();
  node->tensors = left->tensors;
  node->tensors.insert(node->tensors.end(), right->tensors.begin(),
                       right->tensors.end());
  node->left = std::move(left);
  node->right = std::move(right);
  return node;
}

std::shared_ptr<const Node> make_leaf(const ExprPtr &tensor) {
  auto node = std::make_shared<Node>();
  node->tensors.push_back(tensor);
  return node;
}

bool is_symmetrizer(const Tensor &t) {
  return t.label() == reserved::antisymm_label() ||
         t.label() == reserved::symm_label();
}

/// Adds the factor @p expr to @p term and @p node
/// @returns false if @p expr cannot be part of an evaluation order
bool add_factor(const ExprPtr &expr, Term &term,
                std::shared_ptr<const Node> &node) {
  if (expr->is<Constant>()) {
    term.coefficient *= expr->as<Constant>().value();
  } else if (expr->is<Variable>() || expr->is<Power>()) {
    term.scalars.push_back(expr);
  } else if (expr->is<Tensor>()) {
    if (is_symmetrizer(expr->as<Tensor>())) {
      if (term.symmetrizer) return false;
      term.symmetrizer = expr;
    } else {
      node = make_product(std::move(node), make_leaf(expr));
    }
  } else if (expr->is<Product>()) {
    const Product &product = expr->as<Product>();
    term.coefficient *= product.scalar();
    std::shared_ptr<const Node> nested;
    for (const ExprPtr &factor : product.factors()) {
      if (!add_factor(factor, term, nested)) return false;
    }
    node = make_product(std::move(node), std::move(nested));
  } else {
    return false;
  }
  return true;
}

/// bits telling which kinds of slot an index occupies
enum SlotKind : std::uint8_t { Bra = 1, Ket = 2, Aux = 4, Proto = 8 };

using IndexKinds = container::map<Index, std::uint8_t, Index::FullLabelCompare>;

/// @returns the indices of @p tensors and the kinds of slot they occupy
IndexKinds index_kinds(const container::svector<ExprPtr> &tensors) {
  IndexKinds result;
  auto add = [&result](const Index &idx, SlotKind kind) {
    if (!idx.nonnull()) return;
    result[idx] |= kind;
    for (const Index &proto : idx.proto_indices()) result[proto] |= Proto;
  };
  for (const ExprPtr &expr : tensors) {
    const auto &t = expr->as<Tensor>();
    for (const Index &idx : t.bra()) add(idx, Bra);
    for (const Index &idx : t.ket()) add(idx, Ket);
    for (const Index &idx : t.aux()) add(idx, Aux);
  }
  return result;
}

/// the number of tensors of a term that carry an index
using IndexCounts = container::map<Index, std::size_t, Index::FullLabelCompare>;

IndexCounts count_tensors(const container::svector<ExprPtr> &tensors) {
  IndexCounts counts;
  for (const ExprPtr &t : tensors) {
    for (const auto &[idx, kinds] : index_kinds({t})) ++counts[idx];
  }
  return counts;
}

/// A value of a term, canonicalized
struct Value {
  /// equal for equal values that carry the same externals
  std::size_t id = 0;
  std::int8_t phase = 1;
  /// the open indices, in canonical order
  container::svector<Index> slots;
  /// the kinds of slot the open indices occupy, parallel to slots
  container::svector<std::uint8_t> kinds;
};

class Interner {
 public:
  Interner(const container::set<Index> &externals) {
    // ordinals start at 1: color 0 is that of contracted indices
    for (const Index &idx : externals) {
      externals_.emplace(idx, externals_.size() + 1);
    }
  }

  std::size_t external_ordinal(const Index &idx) const {
    auto it = externals_.find(idx);
    return it == externals_.end() ? 0 : it->second;
  }

  /// @param node a value of a term whose tensors carry the indices @p counts
  Value value(const Node &node, const IndexCounts &counts) {
    // the values of the operands, so that (AB)C and A(BC) stay different
    std::vector<std::size_t> children;
    if (node.left) {
      children = {value(*node.left, counts).id, value(*node.right, counts).id};
      std::ranges::sort(children);
    }

    const IndexKinds kinds = index_kinds(node.tensors);
    const IndexCounts inside = count_tensors(node.tensors);
    TensorNetwork::NamedIndexSet open;
    tensor_network::NamedIndexColorMap colors;
    for (const auto &[idx, count] : inside) {
      const std::size_t ordinal = external_ordinal(idx);
      if (ordinal == 0 && counts.at(idx) == count) continue;
      open.insert(idx);
      colors.emplace(idx, ordinal);
    }

    container::svector<ExprPtr> tensors;
    for (const ExprPtr &t : node.tensors) tensors.push_back(t->clone());
    TensorNetwork network(tensors);
    auto metadata = network.canonicalize_slots(
        get_default_context_snapshot().cardinal_tensor_labels(), &open,
        TensorNetwork::SlotCanonicalizationMetadata::named_index_compare_t{},
        &colors);

    Value result;
    result.phase = metadata.phase;
    std::vector<std::size_t> data = std::move(children);
    for (const Index &idx :
         metadata.named_indices_canonical | ranges::views::indirect) {
      result.slots.push_back(idx);
      result.kinds.push_back(kinds.at(idx));
      data.push_back(external_ordinal(idx));
      data.push_back(kinds.at(idx));
    }

    std::size_t hash = metadata.hash_value();
    hash::range(hash, data.begin(), data.end());
    auto [begin, end] = values_.equal_range(hash);
    for (auto it = begin; it != end; ++it) {
      if (it->second.data == data &&
          it->second.graph->cmp(*metadata.graph) == 0) {
        result.id = it->second.id;
        return result;
      }
    }
    result.id = values_.size();
    values_.emplace(hash,
                    Key{std::move(metadata.graph), std::move(data), result.id});
    return result;
  }

  std::size_t vertex(std::vector<std::wstring> interface) {
    return vertices_.try_emplace(std::move(interface), vertices_.size())
        .first->second;
  }

  std::size_t num_vertices() const { return vertices_.size(); }

 private:
  struct Key {
    decltype(TensorNetwork::SlotCanonicalizationMetadata::graph) graph;
    std::vector<std::size_t> data;
    std::size_t id;
  };

  container::map<Index, std::size_t, Index::FullLabelCompare> externals_;
  std::unordered_multimap<std::size_t, Key> values_;
  std::map<std::vector<std::wstring>, std::size_t> vertices_;
};

/// @returns the vertex of @p factor when @p residual is the other operand
std::size_t vertex_of(Interner &interner, const Value &factor,
                      const Value &residual, const ExprPtr &symmetrizer) {
  std::vector<std::wstring> interface{std::to_wstring(factor.id)};
  // what the residual does with each slot of the factor ...
  container::set<Index, Index::FullLabelCompare> shared;
  for (const Index &idx : factor.slots) {
    auto it = std::ranges::find(residual.slots, idx);
    std::uint8_t kinds = 0;
    if (it != residual.slots.end()) {
      kinds = residual.kinds[it - residual.slots.begin()];
      shared.insert(idx);
    }
    interface.push_back(std::to_wstring(kinds));
  }
  // ... and which externals it has of its own
  std::vector<std::pair<std::size_t, std::uint8_t>> own;
  for (std::size_t i = 0; i < residual.slots.size(); ++i) {
    if (shared.contains(residual.slots[i])) continue;
    own.emplace_back(interner.external_ordinal(residual.slots[i]),
                     residual.kinds[i]);
  }
  std::ranges::sort(own);
  for (const auto &[ordinal, kinds] : own) {
    interface.push_back(std::to_wstring(ordinal) + L":" +
                        std::to_wstring(kinds));
  }
  // terms under different symmetrizers cannot be added
  if (symmetrizer) interface.push_back(symmetrizer->to_latex());
  return interner.vertex(std::move(interface));
}

}  // namespace

Term make_term(const ExprPtr &summand) {
  Term term;
  std::shared_ptr<const Node> root;
  if (add_factor(summand, term, root)) term.root = std::move(root);
  return term;
}

FusionGraph make_fusion_graph(std::span<const Term> terms,
                              const container::set<Index> &externals) {
  FusionGraph graph;
  Interner interner(externals);
  for (std::size_t t = 0; t < terms.size(); ++t) {
    const Term &term = terms[t];
    if (!term.root || !term.root->left) continue;

    const IndexCounts counts = count_tensors(term.root->tensors);
    std::optional<std::array<Value, 2>> operands;
    try {
      operands = {interner.value(*term.root->left, counts),
                  interner.value(*term.root->right, counts)};
    } catch (const Exception &) {
      // e.g. a non-auxiliary hyperindex: the term is left as it is
      continue;
    }

    Edge edge{.term = t, .side = {}};
    for (std::size_t s = 0; s < 2; ++s) {
      const Value &factor = (*operands)[s];
      edge.side[s] = {.vertex = vertex_of(interner, factor, (*operands)[1 - s],
                                          term.symmetrizer),
                      .phase = factor.phase,
                      .slots = factor.slots};
    }
    graph.edges.push_back(std::move(edge));
  }
  graph.num_vertices = interner.num_vertices();
  return graph;
}

}  // namespace sequant::opt::fusion
