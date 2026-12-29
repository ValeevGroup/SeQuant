#include <SeQuant/core/optimize/fusion/graph.hpp>

#include <SeQuant/core/context.hpp>
#include <SeQuant/core/expressions/result_expr.hpp>
#include <SeQuant/core/hash.hpp>
#include <SeQuant/core/reserved.hpp>
#include <SeQuant/core/tensor_network.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/macros.hpp>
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
      node = make_node(std::move(node), make_node(expr));
    }
  } else if (expr->is<Product>()) {
    const Product &product = expr->as<Product>();
    term.coefficient *= product.scalar();
    std::shared_ptr<const Node> nested;
    for (const ExprPtr &factor : product.factors()) {
      if (!add_factor(factor, term, nested)) return false;
    }
    node = make_node(std::move(node), std::move(nested));
  } else {
    return false;
  }
  return true;
}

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

Value value_of(const Node &node, const IndexCounts &counts,
               const IndexColors &colors, auto &&intern) {
  // the values of the operands, so that (AB)C and A(BC) stay different
  std::vector<std::size_t> children;
  if (node.left) {
    children = {value_of(*node.left, counts, colors, intern).id,
                value_of(*node.right, counts, colors, intern).id};
    std::ranges::sort(children);
  }

  const IndexKinds kinds = index_kinds(node.tensors);
  const IndexCounts inside = count_tensors(node.tensors);
  TensorNetwork::NamedIndexSet open;
  tensor_network::NamedIndexColorMap named_colors;
  for (const auto &[idx, count] : inside) {
    auto color = colors.find(idx);
    if (color == colors.end() && counts.at(idx) == count) continue;
    open.insert(idx);
    named_colors.emplace(idx, color == colors.end() ? 0 : color->second);
  }

  container::svector<ExprPtr> tensors;
  for (const ExprPtr &t : node.tensors) tensors.push_back(t->clone());
  TensorNetwork network(tensors);
  auto metadata = network.canonicalize_slots(
      get_default_context_snapshot().cardinal_tensor_labels(), &open,
      TensorNetwork::SlotCanonicalizationMetadata::named_index_compare_t{},
      &named_colors);

  Value result;
  result.phase = metadata.phase;
  std::vector<std::size_t> data = std::move(children);
  for (const Index &idx :
       metadata.named_indices_canonical | ranges::views::indirect) {
    result.slots.push_back(idx);
    result.kinds.push_back(kinds.at(idx));
    data.push_back(named_colors.at(idx));
    data.push_back(matching_kinds(kinds.at(idx)));
  }
  result.id = intern(metadata, std::move(data));
  return result;
}

class Vertices {
 public:
  std::size_t vertex(std::vector<std::wstring> interface) {
    return vertices_.try_emplace(std::move(interface), vertices_.size())
        .first->second;
  }

  std::size_t size() const { return vertices_.size(); }

 private:
  std::map<std::vector<std::wstring>, std::size_t> vertices_;
};

/// @returns the vertex of @p factor when @p residual is the other operand
std::size_t vertex_of(Vertices &vertices, const IndexColors &externals,
                      const Value &factor, const Value &residual,
                      const ExprPtr &symmetrizer) {
  std::vector<std::wstring> interface{std::to_wstring(factor.id)};
  // what the residual does with each slot of the factor ...
  container::set<Index, Index::FullLabelCompare> shared;
  for (const Index &idx : factor.slots) {
    auto it = std::ranges::find(residual.slots, idx);
    std::uint8_t kinds = 0;
    if (it != residual.slots.end()) {
      kinds = matching_kinds(residual.kinds[it - residual.slots.begin()]);
      shared.insert(idx);
    }
    interface.push_back(std::to_wstring(kinds));
  }
  // ... and which externals it has of its own
  std::vector<std::pair<std::size_t, std::uint8_t>> own;
  for (std::size_t i = 0; i < residual.slots.size(); ++i) {
    if (shared.contains(residual.slots[i])) continue;
    auto external = externals.find(residual.slots[i]);
    own.emplace_back(external == externals.end() ? 0 : external->second,
                     matching_kinds(residual.kinds[i]));
  }
  std::ranges::sort(own);
  for (const auto &[ordinal, kinds] : own) {
    interface.push_back(std::to_wstring(ordinal) + L":" +
                        std::to_wstring(kinds));
  }
  // terms under different symmetrizers cannot be added
  if (symmetrizer) interface.push_back(symmetrizer->to_latex());
  return vertices.vertex(std::move(interface));
}

}  // namespace

struct ValueTable::Impl {
  struct Key {
    decltype(TensorNetwork::SlotCanonicalizationMetadata::graph) graph;
    std::vector<std::size_t> data;
    std::size_t id;
  };
  std::unordered_multimap<std::size_t, Key> values;
};

ValueTable::ValueTable() : impl_(std::make_unique<Impl>()) {}

ValueTable::~ValueTable() = default;

Value ValueTable::value(const Node &node, const Node &term,
                        const IndexColors &colors) {
  auto intern = [this](TensorNetwork::SlotCanonicalizationMetadata &metadata,
                       std::vector<std::size_t> data) {
    std::size_t hash = metadata.hash_value();
    hash::range(hash, data.begin(), data.end());
    auto [begin, end] = impl_->values.equal_range(hash);
    for (auto it = begin; it != end; ++it) {
      if (it->second.data == data &&
          it->second.graph->cmp(*metadata.graph) == 0)
        return it->second.id;
    }
    const std::size_t id = impl_->values.size();
    impl_->values.emplace(
        hash, Impl::Key{std::move(metadata.graph), std::move(data), id});
    return id;
  };
  return value_of(node, count_tensors(term.tensors), colors, intern);
}

std::shared_ptr<const Node> make_node(const ExprPtr &tensor) {
  auto node = std::make_shared<Node>();
  node->tensors.push_back(tensor);
  return node;
}

std::shared_ptr<const Node> make_node(std::shared_ptr<const Node> left,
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

Term make_term(const ExprPtr &summand) {
  Term term;
  std::shared_ptr<const Node> root;
  if (add_factor(summand, term, root)) term.root = std::move(root);
  return term;
}

/// @returns the indices of @p tensors, including proto indices
IndexSet indices_of(const container::svector<ExprPtr> &tensors) {
  IndexSet result;
  for (const ExprPtr &t : tensors) {
    for (const Index &idx : t->as<Tensor>().braketaux()) {
      if (!idx.nonnull()) continue;
      result.insert(idx);
      for (const Index &proto : idx.proto_indices()) result.insert(proto);
    }
  }
  return result;
}

/// @returns a renaming of those of @p indices that are in @p taken and not in
/// @p kept, away from both
container::map<Index, Index> fresh_names(const IndexSet &indices,
                                         const IndexSet &taken,
                                         const IndexSet &kept) {
  IndexSet used = taken;
  used.insert(indices.begin(), indices.end());
  used.insert(kept.begin(), kept.end());
  IndexFactory factory(
      [&used](const Index &idx) { return !used.contains(idx); }, 1);
  container::map<Index, Index> result;
  for (const Index &idx : indices) {
    if (kept.contains(idx) || !taken.contains(idx)) continue;
    const Index replacement = factory.make(idx);
    used.insert(replacement);
    result.emplace(idx, replacement);
  }
  return result;
}

container::map<Index, Index> residual_renaming(
    const Occurrence &mine, const Occurrence &theirs,
    const container::svector<ExprPtr> &residual,
    const container::svector<ExprPtr> &factor, const IndexSet &externals) {
  SEQUANT_ASSERT(mine.slots.size() == theirs.slots.size());
  container::map<Index, Index> map;
  IndexSet kept(externals.begin(), externals.end());
  for (std::size_t i = 0; i < mine.slots.size(); ++i) {
    kept.insert(mine.slots[i]);
    if (mine.slots[i] != theirs.slots[i])
      map.emplace(mine.slots[i], theirs.slots[i]);
  }

  // the other dummies of the residual must avoid those of the factor
  IndexSet taken = indices_of(factor);
  taken.insert(theirs.slots.begin(), theirs.slots.end());
  // the names of the slots are free for other dummies once they are renamed
  IndexSet others = indices_of(residual);
  for (const Index &slot : mine.slots) others.erase(slot);
  const auto fresh =
      fresh_names(others, taken, IndexSet(externals.begin(), externals.end()));
  map.insert(fresh.begin(), fresh.end());
  return replace_proto_indices_of_images(map);
}

FusionGraph make_fusion_graph(std::span<const Term> terms,
                              const container::set<Index> &externals) {
  FusionGraph graph;
  ValueTable values;
  Vertices vertices;
  // colors start at 1: color 0 is that of contracted indices
  IndexColors colors;
  for (const Index &idx : externals) colors.emplace(idx, colors.size() + 1);

  for (std::size_t t = 0; t < terms.size(); ++t) {
    const Term &term = terms[t];
    if (!term.root || !term.root->left) continue;

    std::optional<std::array<Value, 2>> operands;
    try {
      operands = {values.value(*term.root->left, *term.root, colors),
                  values.value(*term.root->right, *term.root, colors)};
    } catch (const Exception &) {
      // e.g. a non-auxiliary hyperindex: the term is left as it is
      continue;
    }

    Edge edge{.term = t, .side = {}};
    for (std::size_t s = 0; s < 2; ++s) {
      const Value &factor = (*operands)[s];
      edge.side[s] = {.vertex = vertex_of(vertices, colors, factor,
                                          (*operands)[1 - s], term.symmetrizer),
                      .phase = factor.phase,
                      .slots = factor.slots};
    }
    graph.edges.push_back(std::move(edge));
  }
  graph.num_vertices = vertices.size();
  return graph;
}

}  // namespace sequant::opt::fusion
