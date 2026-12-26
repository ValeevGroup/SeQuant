#ifndef SEQUANT_CORE_EXPORT_EXPORT_HPP
#define SEQUANT_CORE_EXPORT_EXPORT_HPP

#include <SeQuant/core/container.hpp>
#include <SeQuant/core/eval/eval_expr.hpp>
#include <SeQuant/core/export/compute_selection.hpp>
#include <SeQuant/core/export/context.hpp>
#include <SeQuant/core/export/export_expr.hpp>
#include <SeQuant/core/export/export_node.hpp>
#include <SeQuant/core/export/expression_group.hpp>
#include <SeQuant/core/export/generator.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/io/latex/latex.hpp>
#include <SeQuant/core/irreps/any.hpp>
#include <SeQuant/core/irreps/eval_tree.hpp>
#include <SeQuant/core/logger.hpp>
#include <SeQuant/core/optimize/name_recycling.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/tensor.hpp>

#include <algorithm>
#include <array>
#include <iterator>
#include <optional>
#include <ranges>
#include <set>
#include <span>
#include <tuple>
#include <type_traits>
#include <unordered_map>
#include <utility>

namespace sequant {

/// Invokes @p tensor_fn or @p variable_fn for the tensor or variable that the
/// given leaf expression represents. Powers are represented by their base. Does
/// nothing for any other expression.
template <typename TensorFn, typename VariableFn>
void visit_leaf_expr(const Expr &expr, TensorFn &&tensor_fn,
                     VariableFn &&variable_fn) {
  if (expr.is<Tensor>()) {
    tensor_fn(expr.as<Tensor>());
  } else if (expr.is<Variable>()) {
    variable_fn(expr.as<Variable>());
  } else if (expr.is<Power>()) {
    const Power &power = expr.as<Power>();
    if (power.base().is<Tensor>()) {
      tensor_fn(power.base().as<Tensor>());
    } else if (power.base().is<Variable>()) {
      variable_fn(power.base().as<Variable>());
    }
  }
}

namespace detail {

/// A collection of various meta-data that the preprocessing stage will collect
struct PreprocessResult {
  std::unordered_map<std::size_t, ExprPtr> scalarFactors;
  std::set<Index> indices;
  std::map<Tensor, UsageSet, TensorBlockLessThanComparator> tensors;
  std::map<Variable, UsageSet> variables;

  std::map<Tensor, std::size_t, TensorBlockLessThanComparator> tensorReferences;
  std::map<Variable, std::size_t> variableReferences;

  /// Names of all tensors and variables encountered so far along with how
  /// often they are currently referenced. Labels are generated as basename,
  /// basename2, basename3, ...
  opt::IntermediateNamePool names{
      [](std::wstring_view basename, std::size_t counter) {
        return counter == 1 ? std::wstring(basename)
                            : std::wstring(basename) + std::to_wstring(counter);
      }};

  /// The IRREPs of the result of every node (only if an IRREP context is set)
  std::unordered_map<std::size_t, AnyIrrepSet> nodeIrreps;
};

/// Visitor objects that will steer code generation while visiting a given
/// expression/evaluation tree by triggering the corresponding callbacks in the
/// provided Generator objects.
template <typename NodeData, typename Context>
class GenerationVisitor {
 public:
  using NodeID = std::decay_t<decltype(std::declval<ExportExpr>().id())>;

  /// @param generator The Generator to use
  /// @param ctx The Context to use
  /// @param scalarFactors A map of node IDs to a product of scalar factors that
  /// need to be multiplied with the result before storing the node
  GenerationVisitor(Generator<Context> &generator, Context &ctx,
                    const std::unordered_map<NodeID, ExprPtr> &scalarFactors)
      : m_generator(generator), m_ctx(ctx), m_scalarFactors(scalarFactors) {
    if (m_generator.supports_index_batching()) {
      // Make tensor comparator aware of the list of batched indices
      std::span<const Index> batchIndices =
          m_ctx.batch_indices(m_ctx.current_expression_id());
      if (!batchIndices.empty()) {
        IndexSpecificTensorBlockLessThanComparator cmp =
            m_tensorUses.key_comp();
        cmp.set_indices(
            std::vector<Index>(batchIndices.begin(), batchIndices.end()));
        m_tensorUses = decltype(m_tensorUses)(std::move(cmp));
      }
    }
  }

  /// Makes tensor uses distinguishable by all of the given indices. Used when
  /// looping over contracted indices, where tensors that only differ in their
  /// indices refer to different slices and have to be loaded individually.
  void distinguish_tensor_uses_by(std::vector<Index> indices) {
    IndexSpecificTensorBlockLessThanComparator cmp = m_tensorUses.key_comp();
    cmp.set_indices(std::move(indices));
    m_tensorUses = decltype(m_tensorUses)(std::move(cmp));
  }

  void operator()(const ExportNode<NodeData> &node, TreeTraversal context) {
    // Note the context for leaf nodes is always TreeTraversal::Any
    switch (context) {
      case TreeTraversal::PreOrder:
        load_or_create(node);
        break;
      case TreeTraversal::PostOrder:
        process_computation(node);
        break;
      case TreeTraversal::Any:
        load_or_create(node);
        break;
      case TreeTraversal::InOrder:
      case TreeTraversal::PreAndInOrder:
      case TreeTraversal::PreAndPostOrder:
      case TreeTraversal::PostAndInOrder:
      case TreeTraversal::None:
        SEQUANT_UNREACHABLE;
    }

    if (!m_rootID.has_value()) {
      m_rootID = node->id();
    } else if (m_rootID.value() == node->id()) {
      if (node->is_tensor()) {
        m_generator.persist(node->as_tensor(), m_ctx);
      } else if (node->is_variable()) {
        m_generator.persist(node->as_variable(), m_ctx);
      } else {
        throw Exception(
            "Root nodes are expected to be of type tensor or variable");
      }

      m_rootID.reset();
    }
  }

  template <typename ExprType>
  void load_or_create(const ExprType &expr, const bool isLeaf) {
    static_assert(
        std::is_same_v<ExprType, Tensor> || std::is_same_v<ExprType, Variable>,
        "This function currently only works for tensors and variables");

    const LoadStrategy loadStrategy = m_ctx.loadStrategy(expr);
    const ZeroStrategy zeroStrategy = m_ctx.zeroStrategy(expr);

    const auto [usedExprBefore,
                alreadyLoaded] = [&]() -> std::tuple<bool, bool> {
      if constexpr (std::is_same_v<ExprType, Tensor>) {
        auto iter = m_tensorUses.find(expr);
        bool usedExprBefore = iter != m_tensorUses.end();
        bool alreadyLoaded = usedExprBefore && iter->second > 0;

        m_tensorUses[expr]++;

        return {usedExprBefore, alreadyLoaded};
      } else {
        auto iter = m_variableUses.find(expr);
        bool usedExprBefore = iter != m_variableUses.end();
        bool alreadyLoaded = usedExprBefore && iter->second > 0;

        m_variableUses[expr]++;

        return {usedExprBefore, alreadyLoaded};
      }
    }();

    const bool create =
        !isLeaf && !usedExprBefore && loadStrategy == LoadStrategy::Create;
    const bool load = !create && !alreadyLoaded;
    const bool zeroCreate =
        static_cast<bool>(zeroStrategy & ZeroStrategy::ZeroOnCreate);
    const bool zeroLoad =
        static_cast<bool>(zeroStrategy & ZeroStrategy::ZeroOnLoad);
    const bool zeroReuse =
        static_cast<bool>(zeroStrategy & ZeroStrategy::ZeroOnReuse);

    if (create) {
      m_generator.create(expr, zeroCreate, m_ctx);
    } else if (load) {
      m_generator.load(expr, zeroLoad, m_ctx);
    } else if (!isLeaf && zeroReuse) {
      // Only a result being reused to hold a fresh result is zeroed before
      // re-accumulating into it. A leaf is a pure read: zeroing it here would
      // wipe its value right before it is read, which is wrong whenever the
      // same leaf appears more than once in a computation (e.g. a tensor
      // contracted with itself).
      SEQUANT_ASSERT(alreadyLoaded);
      m_generator.set_to_zero(expr, m_ctx);
    }
  }

  void load_or_create(const ExportNode<NodeData> &node) {
    if (adopts_parent_result(node)) {
      return;
    }
    if (node->is_constant()) {
      // Constants don't need to be loaded/created
      return;
    }
    if (node->is_power()) {
      // load the base Variable (if any)
      const Power &pw = node->as_power();
      if (pw.base()->is<Variable>()) {
        load_or_create<Variable>(pw.base()->as<Variable>(), node.leaf());
      }
      return;
    }
    if (!node->is_tensor() && !node->is_variable()) {
      throw Exception(
          "Unexpected expression type in "
          "GenerationVisitor::load_or_create");
    }

    if (node->is_tensor()) {
      load_or_create<Tensor>(node->as_tensor(), node.leaf());
    } else {
      load_or_create<Variable>(node->as_variable(), node.leaf());
    }
  }

  void drop(const Expr &expr) {
    if (expr.is<Tensor>()) {
      const Tensor &tensor = expr.as<Tensor>();

      SEQUANT_ASSERT(m_tensorUses[tensor] > 0);
      m_tensorUses[tensor]--;

      if (m_tensorUses[tensor] == 0) {
        m_generator.unload(tensor, m_ctx);
      }
    } else if (expr.is<Variable>()) {
      const Variable &variable = expr.as<Variable>();

      SEQUANT_ASSERT(m_variableUses[variable] > 0);
      m_variableUses[variable]--;

      if (m_variableUses[variable] == 0) {
        m_generator.unload(variable, m_ctx);
      }
    } else if (expr.is<Power>()) {
      // drop if base is Variable
      const Power &pw = expr.as<Power>();
      if (pw.base()->is<Variable>()) {
        drop(pw.base()->as<Variable>());
      }
    }
  }

  void process_computation(const ExportNode<NodeData> &node) {
    SEQUANT_ASSERT(!node.leaf());
    SEQUANT_ASSERT(node->op_type().has_value());

    // Assemble the expression that should be evaluated
    container::svector<ExprPtr> expressions;
    // An operand's expr() is what the generated code reads. That of a leaf is
    // its canonical spelling, which differs from the leaf as written by the
    // node's leaf_phase; the expression is multiplied by it.
    const auto leaf_phase = [](const ExportNode<NodeData> &operand) {
      return operand.leaf() ? operand->leaf_phase() : std::int8_t{1};
    };
    const auto add = [&expressions](ExprPtr expr, std::int8_t phase) {
      expressions.push_back(phase == 1 ? std::move(expr)
                                       : ex<Constant>(phase) * expr);
    };
    switch (node->op_type().value()) {
      case EvalOp::Product:
        add(ex<Product>(ExprPtrList{node.left()->expr(), node.right()->expr()},
                        Product::Flatten::No),
            leaf_phase(node.left()) * leaf_phase(node.right()));
        break;
      case EvalOp::Adjoint:
        // Unary IR op. The adjoint result (node->expr(), the marker-bearing
        // tensor) is the assignment target node->as_tensor(); the right child
        // is the Constant(1) sentinel. Emitting node->expr() here would yield a
        // self-referential `result = result` that never reads the operand.
        // Instead hand the code generator the bare-leaf operand (node.left()),
        // whose bra/ket order is swapped relative to the result — that index
        // reordering is exactly the transpose the adjoint must materialize.
        //
        // LIMITATION (real-field only): this emits the conjugate-*transpose*
        // minus the conjugation — only the index permutation is exported, not
        // the elementwise conj. For a real scalar field conj is the identity so
        // the exported code is exact; for a complex field it is incomplete. The
        // exported-expression IR has no conjugation node to carry that
        // operation yet (the eval-path backends apply conj directly in
        // Result::adjoint()). Adding complex-correct export requires
        // representing conj in the generated IR — tracked separately.
        add(node.left()->expr(), leaf_phase(node.left()));
        break;
      case EvalOp::Power:
        // Unary IR op: the left child is the operand tensor, the right child
        // the Constant sentinel carrying the exponent. The power is taken
        // element-wise, so the operand's indices are the result's and no
        // transpose is implied.
        add(pow(node.left()->expr(), power_exponent(node)), power_phase(node));
        break;
      case EvalOp::Broadcast:
        // Unary IR op: the left child is the operand, whose modes are a subset
        // of the result's; the generator broadcasts it over the others
        add(node.left()->expr(), leaf_phase(node.left()));
        break;
      case EvalOp::Sum: {
        switch (node->compute_selection()) {
          case ComputeSelection::None:
            // This node only exists for tree connectivity purposes. No explicit
            // computation that should be exported.
            return;
          case ComputeSelection::Left:
            add(node.left()->expr(), leaf_phase(node.left()));
            break;
          case ComputeSelection::Right:
            add(node.right()->expr(), leaf_phase(node.right()));
            break;
          case ComputeSelection::Both:
            add(node.left()->expr(), leaf_phase(node.left()));
            add(node.right()->expr(), leaf_phase(node.right()));
            break;
        }
        break;
      }
    }

    SEQUANT_ASSERT(!expressions.empty());

    // Account for any scalar prefactor(s) and if there are
    // variables among them, make sure to load them first
    container::svector<Variable> variables;
    if (const ExprPtr factor = pending_factor(node)) {
      auto handle_factor = [&](const ExprPtr &current) {
        SEQUANT_ASSERT(current->is<Constant>() || current->is<Variable>() ||
                       current->is<Power>());

        // Power(Constant, n) is effectively a Constant: no load/drop needed.
        if (current->is<Constant>()) return;
        if (current->is<Power>() && current->as<Power>().base()->is<Constant>())
          return;

        SEQUANT_ASSERT(current->is<Variable>() ||
                       (current->is<Power>() &&
                        current->as<Power>().base()->is<Variable>()));
        const Variable &var = current->is<Variable>()
                                  ? current->as<Variable>()
                                  : current->as<Power>().base()->as<Variable>();
        variables.push_back(var);
        if (m_variableUses[variables.back()] == 0) {
          m_generator.load(variables.back(), false, m_ctx);
        }
        m_variableUses[variables.back()]++;
      };
      if (factor->is<Product>()) {
        for (const ExprPtr &current : factor->as<Product>()) {
          handle_factor(current);
        }
      } else {
        handle_factor(factor);
      }

      for (ExprPtr &current : expressions) {
        current = factor * current;
      }
    }

    for (ExprPtr current : expressions) {
      if (node->op_type() == EvalOp::Broadcast) {
        SEQUANT_ASSERT(node->result_type() == ResultType::Tensor);
        m_generator.broadcast_add(*current, node->as_tensor(), m_ctx);
        continue;
      }
      switch (node->result_type()) {
        case ResultType::Tensor:
          m_generator.compute(*current, node->as_tensor(), m_ctx);
          break;
        case ResultType::Scalar:
          m_generator.compute(*current, node->as_variable(), m_ctx);
          break;
      }
    }

    // Drop loaded variables
    for (auto iter = variables.rbegin(); iter != variables.rend(); ++iter) {
      drop(*iter);
    }

    // Drop used leaf elements
    if (!adopts_parent_result(node.right())) {
      drop(*node.right()->expr());
    }
    if (!adopts_parent_result(node.left())) {
      drop(*node.left()->expr());
    }
  }

  /// @returns the product of the scalar factors pruned from @p node and from
  /// the sums into whose result it accumulates, or null if there are none
  ExprPtr pending_factor(const ExportNode<NodeData> &node) const {
    ExprPtr factor;
    const ExportNode<NodeData> *current = &node;
    while (true) {
      if (auto it = m_scalarFactors.find((*current)->id());
          it != m_scalarFactors.end()) {
        factor = factor ? factor * it->second : it->second;
      }
      if (!adopts_parent_result(*current)) return factor;
      current = &current->parent();
    }
  }

  /// A non-leaf child of a sum that does not get its own result adopted the
  /// result tensor of the sum (see PreprocessVisitor::
  /// prune_redundant_intermediate) and merely accumulates into it. The sum
  /// creates (and, if it is itself an operand, later drops) that tensor, so
  /// such a child neither counts as a use of it nor drops it.
  static bool adopts_parent_result(const ExportNode<NodeData> &node) {
    return !node.leaf() && !node.root() &&
           node.parent()->op_type() == EvalOp::Sum &&
           *node->expr() == *node.parent()->expr();
  }

 private:
  Generator<Context> &m_generator;
  Context &m_ctx;
  const std::unordered_map<NodeID, ExprPtr> &m_scalarFactors;
  std::map<Tensor, std::size_t, IndexSpecificTensorBlockLessThanComparator>
      m_tensorUses;
  std::map<Variable, std::size_t> m_variableUses;

  std::optional<NodeID> m_rootID;
};

/// Removes explicitly represented scalar factors from the provided tree and
/// instead stores them separately. This yields a much more compact tree and
/// makes subsequent visiting easier as scalar factors should simply be
/// multiplied with the end result rather than creating intermediates
/// themselves.
///
/// Only leaves are pruned. A scalar computed within the tree, e.g. a sum of
/// variables or a fully contracted product that is not stored as a common
/// subexpression, remains an operand, and scaling by it becomes a statement of
/// its own, although backends could do it as part of another one.
template <typename T>
bool prune_scalar_factor(ExportNode<T> &node, PreprocessResult &result,
                         PrunableScalars prunable) {
  if (prunable == PrunableScalars::None || !node.leaf() || !node->is_scalar()) {
    return false;
  }

  SEQUANT_ASSERT(!node.root());
  SEQUANT_ASSERT(node.parent()->op_type() == EvalOp::Product);

  const auto iter = result.scalarFactors.find(node.parent()->id());
  ExprPtr parentFactor =
      iter == result.scalarFactors.end() ? nullptr : iter->second;

  ExprPtr factor = node->expr();

  SEQUANT_ASSERT(factor);
  SEQUANT_ASSERT(factor->is<Constant>() || factor->is<Variable>() ||
                 factor->is<Power>());

  if (factor->is<Variable>()) {
    if ((prunable & PrunableScalars::Variables) == PrunableScalars::None) {
      return false;
    }
    result.variables[factor->as<Variable>()] |=
        node.leaf() ? Usage::Terminal : Usage::Intermediate;
  } else if (factor->is<Power>()) {
    // treat power based on the base type
    const Power &pw = factor->as<Power>();
    if (pw.base()->is<Variable>()) {
      if ((prunable & PrunableScalars::Variables) == PrunableScalars::None) {
        return false;
      }
      result.variables[pw.base()->as<Variable>()] |=
          node.leaf() ? Usage::Terminal : Usage::Intermediate;
    } else if ((prunable & PrunableScalars::Constants) ==
               PrunableScalars::None) {
      return false;
    }
  } else if ((prunable & PrunableScalars::Constants) == PrunableScalars::None) {
    return false;
  }

  if (parentFactor) {
    factor = parentFactor * factor;
  }

  ExportNode<T> fill_in = [&]() {
    if (node->id() == node.parent().left()->id()) {
      return std::move(node.parent().right());
    } else {
      SEQUANT_ASSERT(node->id() == node.parent().right()->id());
      return std::move(node.parent().left());
    }
  }();

  if (!fill_in.leaf()) {
    fill_in->set_expr(node.parent()->expr());
  } else if (!node.parent().root()) {
    if (node.parent()->id() == node.parent().parent().left()->id()) {
      node.parent().parent()->select_left();
    } else {
      SEQUANT_ASSERT(node.parent()->id() ==
                     node.parent().parent().right()->id());
      node.parent().parent()->select_right();
    }
  }

  fill_in->set_id(node.parent()->id());

  result.scalarFactors[fill_in->id()] = std::move(factor);

  // We can only do the moving after finishing access to node as
  // node might become unreferenced and thus deleted once its parent
  // is overwritten.
  node.parent() = std::move(fill_in);

  return true;
}

/// Renames the given Tensor to a name that doesn't collide with any currently
/// loaded object. This may reuse previously used/declares tensors.
/// @param acceptable If provided, only names for which this predicate returns
///        true are considered. In this case, the tensor need not be loaded.
bool rename(Tensor &tensor, PreprocessResult &result,
            const std::function<bool(const Tensor &)> &acceptable = {});
/// Renames the given Variable to a name that doesn't collide with any
/// currently loaded object. This may reuse previously used/declares
/// variables.
/// @param acceptable If provided, only names for which this predicate returns
///        true are considered. In this case, the variable need not be loaded.
bool rename(Variable &variable, PreprocessResult &result,
            const std::function<bool(const Variable &)> &acceptable = {});

/// Context for IRREP propagation during export. Tensors whose IRREPs have
/// already been computed during the export (i.e. results of previously
/// processed trees) are resolved via the ExportContext's registry. All others
/// are resolved via the user-provided IRREP context.
class RegisteredIrrepContext {
 public:
  using set_type = AnyIrrepSet;

  explicit RegisteredIrrepContext(const ExportContext &ctx);

  AnyIrrepSet irreps_of(const Tensor &tensor) const;
  AnyIrrepSet irreps_of(const Variable &variable) const;
  AnyIrrepSet totally_symmetric() const;
  AnyIrrepSet empty_set() const;
  AnyIrrepSet any_set() const;
  AnyIrrepSet product(const AnyIrrepSet &lhs, const AnyIrrepSet &rhs) const;
  AnyIrrepSet conjugate(const AnyIrrepSet &set) const;

 private:
  const ExportContext &m_ctx;
};

/// @returns The IRREPs of the result of every node in the given tree, keyed by
/// the nodes' IDs
template <typename T>
std::unordered_map<std::size_t, AnyIrrepSet> compute_node_irreps(
    const ExportNode<T> &tree, const ExportContext &ctx) {
  std::unordered_map<std::size_t, AnyIrrepSet> irreps;

  irreps_of(tree, RegisteredIrrepContext(ctx),
            [&](const ExportNode<T> &node, const AnyIrrepSet &set) {
              irreps[node->id()] = set;
            });

  return irreps;
}

/// Preprocesses the given expression
template <typename ExprType, typename Node>
void preprocess(ExprType expr, ExportContext &ctx, Node &node,
                PreprocessResult &result) {
  static_assert(
      std::is_same_v<ExprType, Tensor> || std::is_same_v<ExprType, Variable>,
      "This function currently only works for tensors and variables");

  bool storeExpr = false;

  // TODO: find a way to pass usage information to this call so that indices
  // of tensors that are only used as an intermediate can be more easily
  // reordered
  storeExpr |= ctx.rewrite(expr);

  // Every tensor block must be associated with a unique set of IRREPs. Hence,
  // intermediates must not (re)use a tensor block that is associated with
  // different IRREPs.
  // Note: non-leaf children of sums are skipped as they will adopt their
  // parent's result tensor (see PreprocessVisitor's
  // prune_redundant_intermediate)
  std::function<bool(const ExprType &)> irreps_compatible;
  if constexpr (std::is_same_v<ExprType, Tensor>) {
    auto it = result.nodeIrreps.find(node->id());
    if (it != result.nodeIrreps.end() && !node.leaf() && !node.root() &&
        node.parent()->op_type() != EvalOp::Sum) {
      irreps_compatible = [&ctx, &irreps = it->second](const Tensor &tensor) {
        const AnyIrrepSet *known = ctx.irreps_of(tensor);
        return known == nullptr || *known == irreps;
      };

      if (!irreps_compatible(expr)) {
        // In case the new name refers to a previously used tensor, it gets
        // zeroed before reuse by the result reuse handling below
        rename(expr, result, irreps_compatible);
        storeExpr = true;
      }
    }
  }

  if (node.leaf()) {
    // Anything but loading doesn't make sense for leaf nodes
    ctx.setLoadStrategy(expr, LoadStrategy::Load);
    ctx.setZeroStrategy(expr, ZeroStrategy::NeverZero);
  } else {
    const auto [usedBefore, currentlyLoaded] = [&]() -> std::tuple<bool, bool> {
      if constexpr (std::is_same_v<ExprType, Tensor>) {
        auto iter = result.tensorReferences.find(expr);
        const bool usedBefore = iter != result.tensorReferences.end();
        const bool currentlyLoaded = usedBefore && iter->second > 0;

        return {usedBefore, currentlyLoaded};
      } else {
        auto iter = result.variableReferences.find(expr);
        const bool usedBefore = iter != result.variableReferences.end();
        const bool currentlyLoaded = usedBefore && iter->second > 0;

        return {usedBefore, currentlyLoaded};
      }
    }();

    // If this result is going to be summed, we don't do any special result
    // reuse handling as we instead rely on the += semantics that allows us to
    // keep adding sub-results to the final sum without the need for explicit
    // intermediates for each step of the summation.
    // Also, we don't want to mess with the final result tensor.
    const bool handleReuse =
        !node.root() && node.parent()->op_type() != EvalOp::Sum;

    // Special handling for result objects that have been used before
    // However, for any object that is the result of a sum,
    // we don't want this special behavior.
    if (handleReuse && usedBefore) {
      SEQUANT_ASSERT(!node.leaf());

      if (currentlyLoaded) {
        // This expr is currently in use -> can't use it as a result as that
        // would overwrite the currently used value -> need to rename expr
        if (rename(expr, result, irreps_compatible)) {
          // We renamed expr to another expression that has been used before
          // but is currently not used/loaded -> set to zero before adding new
          // data
          ctx.setZeroStrategy(expr, ZeroStrategy::AlwaysZero);
        }

        storeExpr = true;
      } else {
        // This expr is reused to store a new result -> set it to zero before
        // adding new result
        ctx.setZeroStrategy(expr, ZeroStrategy::AlwaysZero);
      }
    }
  }

  if (storeExpr) {
    node->set_expr(ex<ExprType>(expr));
  }
}

template <typename T>
void track_usage(const EvalNode<T> &node, PreprocessResult &result) {
  Usage usage = [&]() {
    if (node.leaf()) {
      return Usage::Terminal;
    }
    if (node.root()) {
      return Usage::Result;
    }
    if (node.parent()->op_type() == EvalOp::Sum) {
      // Summation nodes are special in their use of non-terminals
      return Usage::None;
    }

    return Usage::Intermediate;
  }();

  const Expr &expr = *node->expr();

  auto handle_tensor = [&](const Tensor &tensor) {
    result.tensors[tensor] |= usage;
    auto &&indices = tensor.const_indices();
    result.indices.insert(indices.begin(), indices.end());

    result.tensorReferences[tensor]++;
    result.names.occupy(tensor);
  };
  auto handle_variable = [&](const Variable &variable) {
    result.variables[variable] |= usage;

    result.variableReferences[variable]++;
    result.names.occupy(variable);
  };

  visit_leaf_expr(expr, handle_tensor, handle_variable);
}

/// @returns Whether the given node may be pruned from its parent in order to
/// be represented implicitly rather than by explicit occurrence in the tree
template <typename T>
bool may_prune(const EvalNode<T> &tree) {
  // Tree must represent a product and must itself not be a leaf (pruning that
  // would make the tree vanish)
  if (tree->op_type() != EvalOp::Product || tree.leaf()) {
    return false;
  }

  // If left and right nodes are both leafs, then pruning either of
  // them will turn the tree into a leaf node (representing the
  // non-pruned subtree)
  const bool can_turn_tree_into_leaf =
      tree.left().leaf() && tree.right().leaf();

  // Pruning in a way that turns this tree into a leaf is only acceptable if
  // - This tree has a parent node. That's required because terminal nodes
  //   don't trigger any computation during export. Hence, existence of a
  //   parent node ensures that the parent triggers the computation which will
  //   contain the tree as well as the separately stored scalar factor.
  // - The parent node represents a product or a broadcast (both linear in
  //   this tree). Otherwise, the entire concept of storing a scalar factor on
  //   it to be added to the computation produces incorrect results.
  const bool may_turn_tree_into_leaf =
      !tree.root() && (tree.parent()->op_type() == EvalOp::Product ||
                       tree.parent()->op_type() == EvalOp::Broadcast);

  return !can_turn_tree_into_leaf || may_turn_tree_into_leaf;
};

///
/// Preprocesses the provided binary tree by
/// - removing explicit appearances of scalar leafs. We don't want them to
///   be represented in the tree. Instead, we keep track of them in a
///   different way in order to be able to give scalar factors alongside the
///   actual tensor contraction they are supposed to scale (this is necessary
///   as there are backends which only support scaling in this context)
/// - rebalance the tree such that for any given non-leaf node, its left
///   subtree is always larger (or equally large) than its right one.
///   This ensures that we have to have the least amount of tensors loaded
///   at the same time, when generating code for a backend which only supports
///   stack-like memory allocations (e.g. when A is allocated before B, B
///   must be deleted before A can be deleted).
/// - Rename intermediate tensors that have the same name and describe the
/// same
///   tensor block, which are required as two separate entities at the same
///   time when evaluating the tree (thus a single tensor object is
///   insufficient).
/// While doing so, we also collect meta information about the expression(s)
/// encoded in this tree.
///
template <typename T>
class PreprocessVisitor {
 public:
  PreprocessVisitor(PreprocessResult &result, ExportContext &ctx,
                    PrunableScalars prunable)
      : m_result(result), m_ctx(ctx), m_prunable(prunable) {}

  void operator()(ExportNode<T> &tree, TreeTraversal context) {
    // Note the context for leaf nodes is always TreeTraversal::Any
    switch (context) {
      case TreeTraversal::Any:
      case TreeTraversal::PreOrder:
        prune_scalar_factors(tree);
        preprocess_node_content(tree);

        if (!tree.leaf()) {
          rebalance_tree(tree);
          set_compute_selection(tree);
          prune_redundant_intermediate(tree);
        }

        // It is important to track_usage AFTER prune_redundant_intermediate
        // as the latter might change the result expression on the current
        // node
        track_usage(tree, m_result);
        register_irreps(tree);
        break;
      case TreeTraversal::PostOrder:
        if (!tree.leaf()) {
          release_used_terms(tree);
        }
        break;
      case TreeTraversal::InOrder:
      case TreeTraversal::PreAndInOrder:
      case TreeTraversal::PreAndPostOrder:
      case TreeTraversal::PostAndInOrder:
      case TreeTraversal::None:
        SEQUANT_UNREACHABLE;
    }
  }

  void prune_scalar_factors(ExportNode<T> &tree) {
    while (may_prune(tree) &&
           prune_scalar_factor(tree.left(), m_result, m_prunable)) {
      // In case the pruning led to tree becoming a leaf, we have to move the
      // pruned scalar factor out to its parent in order to be properly
      // accounted for (as leafs only get loaded and never computed)
      if (auto iter = m_result.scalarFactors.find(tree->id());
          iter != m_result.scalarFactors.end() && tree.leaf()) {
        SEQUANT_ASSERT(!tree.root());
        ExprPtr factor = std::move(iter->second);
        m_result.scalarFactors.erase(iter);

        iter = m_result.scalarFactors.find(tree.parent()->id());
        if (iter == m_result.scalarFactors.end()) {
          m_result.scalarFactors[tree.parent()->id()] = std::move(factor);
        } else {
          iter->second *= std::move(factor);
        }
      }
    }

    while (may_prune(tree) &&
           prune_scalar_factor(tree.right(), m_result, m_prunable)) {
      if (auto iter = m_result.scalarFactors.find(tree->id());
          iter != m_result.scalarFactors.end() && tree.leaf()) {
        SEQUANT_ASSERT(!tree.root());
        ExprPtr factor = std::move(iter->second);
        m_result.scalarFactors.erase(iter);

        iter = m_result.scalarFactors.find(tree.parent()->id());
        if (iter == m_result.scalarFactors.end()) {
          m_result.scalarFactors[tree.parent()->id()] = std::move(factor);
        } else {
          iter->second *= std::move(factor);
        }
      }
    }
  }

  void preprocess_node_content(ExportNode<T> &node) {
    if (node->is_tensor()) {
      preprocess<Tensor>(node->as_tensor(), m_ctx, node, m_result);
    } else if (node->is_variable()) {
      preprocess<Variable>(node->as_variable(), m_ctx, node, m_result);
    } else if (node->is_power()) {
      const Power &pw = node->as_power();
      if (pw.base()->is<Variable>()) {
        preprocess<Variable>(pw.base()->as<Variable>(), m_ctx, node, m_result);
      }
    }
  }

  void rebalance_tree(ExportNode<T> &tree) {
    if (tree.left().size() < tree.right().size()) {
      std::swap(tree.left(), tree.right());
    }
  }

  void set_compute_selection(ExportNode<T> &node) {
    if (node->op_type() != EvalOp::Sum) {
      return;
    }

    // We don't want to explicitly encode addition of non-leaf
    // nodes in the tree as that could lead to unnecessary intermediates
    // being created. Instead, we flush the top-most result of the
    // addition downwards, making use of the += semantic that is assumed
    // for all computations.
    // Note the explicit flushing down of the result name is required in
    // case the top-level summation node has a different name than the
    // intermediate nodes.
    ComputeSelection selection = ComputeSelection::Both;
    if (!node.left().leaf()) {
      selection &= ~ComputeSelection::Left;
    }
    if (!node.right().leaf()) {
      selection &= ~ComputeSelection::Right;
    }

    node->set_compute_selection(selection);
  }

  void prune_redundant_intermediate(ExportNode<T> &node) {
    if (node.root()) {
      return;
    }
    if (node.parent()->compute_selection() == ComputeSelection::Both) {
      return;
    }

    const bool is_left = node.parent().left()->id() == node->id();
    const bool computes_left =
        (node.parent()->compute_selection() & ComputeSelection::Left) ==
        ComputeSelection::Left;
    const bool computes_right =
        (node.parent()->compute_selection() & ComputeSelection::Right) ==
        ComputeSelection::Right;

    if (is_left && !computes_left || !is_left && !computes_right) {
      // The current node is not computed as an independent result. Hence, the
      // result for the current node is not needed and we can simply overwrite
      // it with the parent's result (to prune the existence of the redundant
      // intermediate on node)
      node->set_expr(node.parent()->expr());

      if (auto it = m_result.nodeIrreps.find(node.parent()->id());
          it != m_result.nodeIrreps.end()) {
        AnyIrrepSet irreps = it->second;
        m_result.nodeIrreps[node->id()] = std::move(irreps);
      }
    }
  }

  void register_irreps(const ExportNode<T> &node) {
    auto it = m_result.nodeIrreps.find(node->id());
    if (it == m_result.nodeIrreps.end() || !node->is_tensor()) {
      return;
    }

    // Results (also the ones accumulated into via a sum) may receive
    // contributions of different IRREPs from different trees
    const IrrepOrigin origin = [&]() {
      if (node.leaf()) {
        return IrrepOrigin::Input;
      }
      if (node.root() || node.parent()->op_type() == EvalOp::Sum) {
        return IrrepOrigin::Result;
      }
      return IrrepOrigin::Intermediate;
    }();

    m_ctx.register_irreps(node->as_tensor(), it->second, origin);
  }

  void release_used_terms(ExportNode<T> &node) {
    auto handle_tensor = [&](const Tensor &tensor) {
      SEQUANT_ASSERT(m_result.tensorReferences[tensor] > 0);
      m_result.tensorReferences[tensor]--;
      m_result.names.release(tensor);
    };
    auto handle_variable = [&](const Variable &variable) {
      SEQUANT_ASSERT(m_result.variableReferences[variable] > 0);
      m_result.variableReferences[variable]--;
      m_result.names.release(variable);
    };

    // Mark tensors/variables as no longer in use
    if (node.left()->is_tensor()) {
      handle_tensor(node.left()->as_tensor());
    } else if (node.left()->is_variable()) {
      handle_variable(node.left()->as_variable());
    } else if (node.left()->is_power()) {
      const Power &power = node.left()->as_power();
      if (power.base().is<Tensor>()) {
        handle_tensor(power.base().as<Tensor>());
      } else if (power.base().is<Variable>()) {
        handle_variable(power.base().as<Variable>());
      }
    }

    if (node.right()->is_tensor()) {
      handle_tensor(node.right()->as_tensor());
    } else if (node.right()->is_variable()) {
      handle_variable(node.right()->as_variable());
    } else if (node.right()->is_power()) {
      const Power &power = node.right()->as_power();
      if (power.base().is<Tensor>()) {
        handle_tensor(power.base().as<Tensor>());
      } else if (power.base().is<Variable>()) {
        handle_variable(power.base().as<Variable>());
      }
    }
  }

 private:
  PreprocessResult &m_result;
  ExportContext &m_ctx;
  PrunableScalars m_prunable;
};

/// Uses the PreprocessVisitor to perform preprocessing and, if desired, also
/// logs the tree before and after preprocessing
template <typename T>
void preprocess_and_maybe_log(ExportNode<T> &tree, PreprocessResult &result,
                              ExportContext &ctx, PrunableScalars prunable) {
  if (Logger::instance().export_equations) {
    std::cout << "Tree before preprocessing:\n"
              << tree.tikz(
                     [](const ExportNode<T> &node) {
                       return "$" + toUtf8(io::latex::to_string(node->expr())) +
                              "$";
                     },
                     [](const ExportNode<T>) -> std::string { return ""; })
              << "\n";
  }

  if (ctx.has_irrep_context()) {
    result.nodeIrreps = compute_node_irreps(tree, ctx);
  }

  detail::PreprocessVisitor<T> preprocessor(result, ctx, prunable);
  tree.visit(preprocessor, TreeTraversal::PreAndPostOrder);

  if (Logger::instance().export_equations) {
    std::cout << "Tree after pre-processing:\n"
              << tree.tikz(
                     [](const ExportNode<T> &node) {
                       return "$" + toUtf8(io::latex::to_string(node->expr())) +
                              "$";
                     },
                     [](const ExportNode<T>) -> std::string { return ""; })
              << "\n";
  }
}

/// Exports the given expression tree. Preprocessing is assumed to have
/// happened before
template <typename T, typename Context>
void export_expression(ExportNode<T> &expression, Generator<Context> &generator,
                       Context &ctx, PreprocessResult &pp_result) {
  ctx.set_current_expression_id(expression->id());

  generator.begin_expression(ctx);

  detail::GenerationVisitor<T, Context> visitor(generator, ctx,
                                                pp_result.scalarFactors);

  if (!ctx.contracted_batch_indices(ctx.current_expression_id()).empty()) {
    std::vector<Index> all_indices;
    expression.visit(
        [&](const FullBinaryNode<T> &node, TreeTraversal) {
          if (node->is_tensor()) {
            for (const Index &idx : node->as_tensor().const_indices()) {
              if (std::ranges::find(all_indices, idx) == all_indices.end()) {
                all_indices.push_back(idx);
              }
            }
          }
        },
        TreeTraversal::PreOrder);
    visitor.distinguish_tensor_uses_by(std::move(all_indices));
  }

  expression.visit(
      [&visitor](const FullBinaryNode<T> &node, TreeTraversal context) {
        visitor(node, context);
      },
      TreeTraversal::PreAndPostOrder);

  generator.end_expression(ctx);

  ctx.clear_current_expression_id();
}

/// Declare all objects in the provided range
template <typename Expr, typename Range, typename Context>
  requires std::ranges::range<Range>
void declare_all(const Range &range, Generator<Context> &generator,
                 Context &ctx) {
  using RangeValue = std::ranges::range_value_t<Range>;

  constexpr bool is_map = requires {
    std::declval<RangeValue>().first;
    std::declval<RangeValue>().second;
  };

  if constexpr (is_map) {
    for (const auto &[expr, usage] : range) {
      generator.declare(expr, usage, ctx);
    }
  } else {
    for (const Expr &expr : range) {
      generator.declare(expr, ctx);
    }
  }

  using std::ranges::size;
  if constexpr (std::is_same_v<Expr, Tensor>) {
    generator.all_tensors_declared(size(range), ctx);
  } else if constexpr (std::is_same_v<Expr, Variable>) {
    generator.all_variables_declared(size(range), ctx);
  } else {
    static_assert(std::is_same_v<Expr, Index>);
    generator.all_indices_declared(size(range), ctx);
  }
}

/// Combines the known T from the range of
/// PreprocessResults and clears the respective fields of the individual
/// result objects.
/// @returns The combined set of known objects
template <typename T, typename Compare = std::less<T>, typename Range>
  requires std::ranges::range<Range> &&
           std::is_same_v<std::ranges::range_value_t<Range>, PreprocessResult>
auto combine_and_clear_pp_results(Range &&range) {
  constexpr bool is_index = std::is_same_v<T, Index>;
  constexpr bool is_variable = std::is_same_v<T, Variable>;
  constexpr bool is_tensor = std::is_same_v<T, Tensor>;
  static_assert(is_index || is_variable || is_tensor);

  using Collection = std::conditional<is_index, std::set<T, Compare>,
                                      std::map<T, UsageSet, Compare>>::type;
  Collection combined;

  for (PreprocessResult &current : range) {
    if constexpr (is_index) {
      combined.insert(std::make_move_iterator(current.indices.begin()),
                      std::make_move_iterator(current.indices.end()));
      current.indices.clear();
    } else if constexpr (is_variable) {
      for (auto &[variable, usage] : current.variables) {
        combined[std::move(variable)] |= usage;
      }

      current.variables.clear();
    } else if constexpr (is_tensor) {
      for (auto &[tensor, usage] : current.tensors) {
        combined[std::move(tensor)] |= usage;
      }

      current.tensors.clear();
    }
  }

  return combined;
}

/// Handle all declarations with the provided scope
template <DeclarationScope scope, typename Range, typename Context>
  requires std::ranges::range<Range> && (!std::is_const_v<Range>)
void handle_declarations(Range &&range, Generator<Context> &generator,
                         Context &ctx) {
  generator.begin_declarations(scope, ctx);

  if (generator.index_declaration_scope() == scope) {
    std::set<Index> indices =
        detail::combine_and_clear_pp_results<Index>(range);
    detail::declare_all<Index>(indices, generator, ctx);
  }

  if (generator.variable_declaration_scope() == scope) {
    std::map<Variable, UsageSet> variables =
        detail::combine_and_clear_pp_results<Variable>(range);
    detail::declare_all<Variable>(variables, generator, ctx);
  }

  if (generator.tensor_declaration_scope() == scope) {
    std::map<Tensor, UsageSet, TensorBlockLessThanComparator> tensors =
        detail::combine_and_clear_pp_results<Tensor,
                                             TensorBlockLessThanComparator>(
            range);
    detail::declare_all<Tensor>(tensors, generator, ctx);
  }

  generator.end_declarations(scope, ctx);
}

}  // namespace detail

/// Triggers export of the provided ExpressionGroup with the provided Generator
/// @sa ExpressionGroup
/// @sa Generator
template <typename T = ExportExpr, typename Context>
void export_group(ExpressionGroup<T> group, Generator<Context> &generator,
                  Context ctx) {
  export_groups<T, Context>(std::array{std::move(group)}, generator,
                            std::move(ctx));
}

/// Triggers export of the provided ExportNode with the provided Generator
/// @sa ExportNode
/// @sa Generator
template <typename T = ExportExpr, typename Context>
void export_expression(ExportNode<T> expression, Generator<Context> &generator,
                       Context ctx) {
  export_groups<T, Context>(
      std::array{ExpressionGroup<T>{std::move(expression)}}, generator,
      std::move(ctx));
}

/// Triggers export of the provided range of expression groups with the provided
/// Generator
/// @sa ExpressionGroup
/// @sa Generator
template <typename T = ExportExpr, typename Context, typename Range>
  requires std::ranges::range<std::remove_cvref_t<Range>> &&
           std::is_same_v<std::ranges::range_value_t<Range>,
                          ExpressionGroup<T>> &&
           (!std::is_const_v<Range>)
void export_groups(Range groups, Generator<Context> &generator, Context ctx) {
  using std::ranges::size;

  if (size(groups) > 1) {
    if (!generator.supports_named_sections()) {
      throw Exception("The generator for '" + generator.get_format_name() +
                      "' doesn't support named sections");
    }

    for (const ExpressionGroup<T> &current : groups) {
      if (!current.is_named()) {
        throw Exception(
            "Can't have unnamed groups when exporting multiple groups at once");
      }
    }
  }

  generator.begin_export(ctx);

  // First step: preprocessing of all expressions
  container::svector<detail::PreprocessResult> pp_results;
  for (ExpressionGroup<T> &current_group : groups) {
    pp_results.reserve(pp_results.size() + size(groups));

    for (ExportNode<T> &current_tree : current_group) {
      pp_results.emplace_back();

      ctx.set_current_expression_id(current_tree->id());

      detail::preprocess_and_maybe_log(current_tree, pp_results.back(), ctx,
                                       generator.prunable_scalars());

      ctx.clear_current_expression_id();
    }
  }

  // Perform global declarations
  detail::handle_declarations<DeclarationScope::Global>(pp_results, generator,
                                                        ctx);

  // Now initiate the actual code generation
  std::size_t pp_idx = 0;
  for (ExpressionGroup<T> &current_group : groups) {
    std::string section_name;
    if (generator.supports_named_sections()) {
      if (current_group.is_named()) {
        ctx.set_current_section_name(current_group.name());
        generator.begin_named_section(current_group.name(), ctx);
        section_name = current_group.name();
      } else if (generator.requires_named_sections()) {
        section_name = "unnamed";
        ctx.set_current_section_name(section_name);
        generator.begin_named_section(section_name, ctx);
      }
    }

    // Handle section-level declarations
    SEQUANT_ASSERT(pp_results.size() >= pp_idx + size(current_group));
    detail::handle_declarations<DeclarationScope::Section>(
        std::span(&pp_results.at(pp_idx), size(current_group)), generator, ctx);

    for (ExportNode<T> &current_tree : current_group) {
      // Handle expression-level declarations
      detail::handle_declarations<DeclarationScope::Expression>(
          std::span{&pp_results.at(pp_idx), 1}, generator, ctx);

      detail::export_expression(current_tree, generator, ctx,
                                pp_results.at(pp_idx));

      pp_idx++;
    }

    if (!section_name.empty()) {
      generator.end_named_section(section_name, ctx);
    }

    ctx.clear_current_section_name();
  }

  SEQUANT_ASSERT(pp_idx == pp_results.size());

  generator.end_export(ctx);
}

/// @param expr The expression to transform
/// @returns The corresponding ExportNode tree
/// @note Prefer the ResultExpr overload below: the bare-ExprPtr path goes
///       through binarize(ExprPtr), which derives the tree head's bra/ket
///       layout from external slot positions in the source factors (can
///       yield an unconventional split). The export pass downstream of this
///       call reads index slots only for code-gen and does not depend on the
///       head's bra/ket convention, so the deprecation warning is suppressed
///       here.
template <typename NodeData = ExportExpr>
ExportNode<NodeData> to_export_tree(const ExprPtr &expr,
                                    bool retain_braket = false) {
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  return binarize<NodeData>(expr, {}, {.merge_indices = !retain_braket});
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
}

/// @param expr The expression to transform
/// @returns The corresponding ExportNode tree
template <typename NodeData = ExportExpr>
ExportNode<NodeData> to_export_tree(const ResultExpr &expr,
                                    bool retain_braket = false) {
  return binarize<NodeData>(expr, {.merge_indices = !retain_braket});
}

}  // namespace sequant

#endif  // SEQUANT_CORE_EXPORT_EXPORT_HPP
