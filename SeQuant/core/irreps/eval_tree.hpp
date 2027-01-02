#ifndef SEQUANT_CORE_IRREPS_EVAL_TREE_HPP
#define SEQUANT_CORE_IRREPS_EVAL_TREE_HPP

#include <SeQuant/core/binary_node.hpp>
#include <SeQuant/core/eval/eval_expr.hpp>
#include <SeQuant/core/irreps/propagation.hpp>
#include <SeQuant/core/utility/macros.hpp>

#include <concepts>

namespace sequant {

/// Makes (binary) evaluation trees (EvalNode, ExportNode, ...) accessible to
/// the generic IRREP propagation
template <typename T>
  requires std::derived_from<T, EvalExpr>
struct IrrepNodeTraits<FullBinaryNode<T>> {
  static IrrepNodeKind kind(const FullBinaryNode<T> &node) {
    if (node.leaf()) {
      return IrrepNodeKind::Leaf;
    }

    SEQUANT_ASSERT(node->op_type().has_value());
    switch (node->op_type().value()) {
      case EvalOp::Sum:
        return IrrepNodeKind::Sum;
      case EvalOp::Product:
        return IrrepNodeKind::Product;
      case EvalOp::RealPart:
      case EvalOp::ImagPart:
        return IrrepNodeKind::Projection;
      case EvalOp::Power:
        // a positive element-wise power spans its operand's irreps: a Sum
        // over the single child (the operand) yields exactly those; any
        // other maps the operand's zero blocks to inf or 1
        return power_exponent(node) > 0 ? IrrepNodeKind::Sum
                                        : IrrepNodeKind::Any;
      case EvalOp::Broadcast:
        return IrrepNodeKind::Broadcast;
    }

    SEQUANT_UNREACHABLE;
  }

  template <typename F>
  static void for_each_child(const FullBinaryNode<T> &node, F &&f) {
    f(node.left());
    if (!is_unary(*node->op_type())) {
      // The right child of a unary node is only a sentinel
      f(node.right());
    }
  }

  template <IrrepPropagationContext Ctx>
  static typename Ctx::set_type leaf_irreps(const FullBinaryNode<T> &node,
                                            const Ctx &ctx) {
    // the array a leaf holds is the one its label names; what the leaf
    // contributes to the tree, e.g. the adjoint of that array, is what
    // it denotes
    detail::NoOpIrrepCallback no_op;
    return detail::fold_irreps<Expr>(*node->denoted_expr(), ctx, no_op);
  }
};

/// @param tree The (evaluation) tree to process
/// @param ctx The IRREP context
/// @param on_node Callback that is invoked as on_node(node, irreps) for every
/// node in the tree in post-order
/// @returns The IRREPs spanned by the result of the given tree
template <typename T, IrrepPropagationContext Ctx,
          typename OnNode = detail::NoOpIrrepCallback>
  requires std::derived_from<T, EvalExpr>
typename Ctx::set_type irreps_of(const FullBinaryNode<T> &tree, const Ctx &ctx,
                                 OnNode &&on_node = {}) {
  return detail::fold_irreps(tree, ctx, on_node);
}

}  // namespace sequant

#endif  // SEQUANT_CORE_IRREPS_EVAL_TREE_HPP
