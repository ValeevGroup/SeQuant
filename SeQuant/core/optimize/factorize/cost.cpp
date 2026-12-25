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
  return is_trivial(result) ? 0 : add(tree_of(result));
}

double SharedCost::add(const Node &node) {
  // values are identified by their hash alone, such that the trees need not
  // be kept; a collision would only distort the estimate
  if (node.leaf() || !seen_.insert(hash::value(*node)).second) return 0;
  if (node->op_type() == EvalOp::Sum) {
    std::vector<const Node *> summands;
    collect_summands(node, summands);
    std::unordered_set<std::size_t> distinct;
    double result = 0;
    for (const Node *s : summands) {
      distinct.insert(hash::value(**base(*s)));
      result += add(*s);
    }
    const double size = prices_.volume(node->canon_indices());
    const auto n = static_cast<double>(summands.size());
    return result + sequant::opt::detail::roofline_op_cost(
                        size * n,
                        size * (n + static_cast<double>(distinct.size())),
                        2 * size, prices_.roofline);
  }
  double result = add(node.left()) + add(node.right());
  if (node->op_type() == EvalOp::Product && node.left()->is_tensor() &&
      node.right()->is_tensor()) {
    IndexSet all;
    double traffic = 0;
    for (const Node *n : {&node, &node.left(), &node.right()}) {
      for (const Index &idx : (*n)->canon_indices()) all.insert(idx);
      traffic += prices_.volume((*n)->canon_indices());
    }
    result += prices_.contraction(all, traffic);
  }
  return result;
}

const Node *SharedCost::base(const Node &node) {
  if (!node.leaf() && node->op_type() == EvalOp::Product) {
    if (node.left()->is_scalar()) return &node.right();
    if (node.right()->is_scalar()) return &node.left();
  }
  return &node;
}

void SharedCost::collect_summands(const Node &node,
                                  std::vector<const Node *> &result) {
  if (!node.leaf() && node->op_type() == EvalOp::Sum) {
    collect_summands(node.left(), result);
    collect_summands(node.right(), result);
  } else {
    result.push_back(&node);
  }
}

}  // namespace sequant::opt::detail::factorization
