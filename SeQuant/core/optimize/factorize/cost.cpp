#include <SeQuant/core/optimize/factorize/cost.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <utility>

namespace sequant::opt::detail::factorization {

bool is_trivial(const ResultExpr &result) {
  const ExprPtr &expr = result.expression();
  return expr->is<Constant>() || (expr->is<Sum>() && expr->size() == 0);
}

Node tree_of(const ResultExpr &result) {
  return binarize<EvalExpr>(result, {.merge_indices = true});
}

SharedCost::SharedCost(const Prices &prices) : prices_(prices) {}

void SharedCost::assume(const std::unordered_set<std::size_t> &computed) {
  seen_.insert(computed.begin(), computed.end());
}

const std::unordered_set<std::size_t> &SharedCost::values() const {
  return seen_;
}

double SharedCost::add(const ResultExpr &result) {
  if (is_trivial(result)) return 0;
  const Node tree = tree_of(result);
  // the sum of a result is not shared as a whole, unlike its parts
  if (!tree.leaf() && tree->op_type() == EvalOp::Sum)
    return add_term(tree.left()) + add_term(tree.right());
  return add_term(tree);
}

double SharedCost::add(const Node &node) {
  // a numerical or variable factor costs nothing
  if (const Node *unscaled = base(node); unscaled != &node)
    return add(*unscaled);
  if (!holds_tensors(node)) return 0;
  // a computed scalar, like a variable, multiplies within the operation on what
  // it scales, which exported code does not always do, see SharedCost
  if (is_multiple(node)) return add(node.left()) + add(node.right());
  if (node.leaf()) return 0;
  // e.g. the adjoint of a tensor is not stored either: every user forms it
  if (is_unary(*node->op_type()) && node.left().leaf()) return addition(node);
  // values are identified by their hash alone, such that the trees need not
  // be kept; a collision would only distort the estimate
  const std::size_t value = hash::value(*node);
  if (!seen_.insert(value).second) {
    // a second use: the value must be stored, hence also added to the target
    // it was accumulated into
    return accumulated_.erase(value) ? addition(node) : 0;
  }
  if (node->op_type() == EvalOp::Sum)
    return add_term(node.left()) + add_term(node.right());
  double result = add(node.left()) + add(node.right());
  // what is not contracted, e.g. an adjoint, is formed by a statement
  result += node->op_type() == EvalOp::Product
                ? weight(node) * contraction(node)
                : addition(node);
  return result;
}

double SharedCost::contraction(const Node &node) const {
  IndexSet all;
  double traffic = prices_.volume(node->canon_indices());
  bool scalars_only = true;
  for (const Index &idx : node->canon_indices()) all.insert(idx);
  for (const Node *n : {&node.left(), &node.right()}) {
    if (!(*n)->is_tensor()) continue;
    scalars_only = false;
    for (const Index &idx : (*n)->canon_indices()) all.insert(idx);
    traffic += prices_.volume((*n)->canon_indices());
  }
  // the scalars that are read count as one element
  if (scalars_only) traffic += 1;
  return prices_.contraction(all, traffic);
}

bool SharedCost::holds_tensors(const Node &node) {
  if (node.leaf()) return node->is_tensor();
  return holds_tensors(node.left()) || holds_tensors(node.right());
}

bool SharedCost::is_multiple(const Node &node) {
  return !node.leaf() && node->op_type() == EvalOp::Product &&
         node.left()->is_tensor() != node.right()->is_tensor();
}

double SharedCost::add_term(const Node &node) {
  const Node &value = *base(node);
  if (value.leaf() || !holds_tensors(value)) return addition(value);
  if (is_multiple(value)) {
    const bool left = value.left()->is_tensor();
    return add(left ? value.right() : value.left()) +
           add_term(left ? value.left() : value.right());
  }
  // the statement that computes it adds it to the target
  if (is_unary(*value->op_type()) && value.left().leaf()) return add(value);
  const std::size_t hash = hash::value(*value);
  const bool computed = seen_.contains(hash);
  double result = add(value);
  if (computed)
    result += addition(value);
  else
    accumulated_.insert(hash);
  return result;
}

double SharedCost::addition(const Node &node) const {
  const double size = prices_.volume(node->canon_indices());
  return weight(node) * sequant::opt::detail::roofline_op_cost(
                            size, 2 * size, 2 * size, prices_.roofline);
}

double SharedCost::weight(const Node &node) const {
  return prices_.is_volatile && is_volatile(node) ? prices_.volatile_weight : 1;
}

bool SharedCost::is_volatile(const Node &node) const {
  if (node.leaf())
    return node->is_tensor() && prices_.is_volatile(node->as_tensor());
  return is_volatile(node.left()) || is_volatile(node.right());
}

const Node *SharedCost::base(const Node &node) {
  // only numbers and variables cost nothing; a computed scalar does not
  const auto factor = [](const Node &n) { return !holds_tensors(n); };
  const Node *result = &node;
  while (!result->leaf() && (*result)->op_type() == EvalOp::Product) {
    const bool left = factor(result->left()), right = factor(result->right());
    if (left == right) break;
    result = left ? &result->right() : &result->left();
  }
  return result;
}

}  // namespace sequant::opt::detail::factorization
