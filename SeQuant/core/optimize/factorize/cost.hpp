#ifndef SEQUANT_CORE_OPTIMIZE_FACTORIZE_COST_HPP
#define SEQUANT_CORE_OPTIMIZE_FACTORIZE_COST_HPP

// The cost of expressions with every intermediate computed once; internal to
// factorize(). See doc/developer/fusion.rst

#include <SeQuant/core/eval/eval_expr.hpp>
#include <SeQuant/core/optimize/factorize/network.hpp>
#include <unordered_set>
#include <vector>

namespace sequant::opt::detail::factorization {

using Node = FullBinaryNode<EvalExpr>;

/// @returns whether there is nothing to compute in @p result, which then has no
/// tree
bool is_trivial(const ResultExpr &result);

/// the tree of @p result. Its intermediates do not distinguish bra from ket, as
/// in export, which allows any pair of slots to be contracted.
Node tree_of(const ResultExpr &result);

/// The cost of evaluating expressions as exported code does: every distinct
/// intermediate once, each contraction accumulating into its target, and one
/// addition for every other term of a sum, see doc/developer/fusion.rst
///
/// A computed scalar factor is priced as part of the operation on what it
/// scales. Exported code instead spends a statement on such a factor unless it
/// is a variable there, see prune_scalar_factor() in core/export/export.hpp.
class SharedCost {
 public:
  explicit SharedCost(const Prices &prices);

  /// the values with these hashes are computed already
  void assume(const std::unordered_set<std::size_t> &computed);

  /// @returns the hashes of the values charged for or assumed so far. The
  /// scaled values and the sums of results are not among them.
  const std::unordered_set<std::size_t> &values() const;

  /// @returns what evaluating @p result adds to the cost
  double add(const ResultExpr &result);

  /// @returns what the value of @p node adds to the cost
  double add(const Node &node);

 private:
  /// @returns @p node without a numerical factor
  static const Node *base(const Node &node);

  /// @returns what adding the value of @p node to a target costs, computing
  /// it included
  double add_term(const Node &node);

  /// @returns the cost of the operation of the product @p node
  double contraction(const Node &node) const;

  /// @returns whether any leaf of @p node is a tensor
  static bool holds_tensors(const Node &node);

  /// @returns whether @p node, without its numerical and variable factors, is a
  /// tensor times a computed scalar
  static bool is_multiple(const Node &node);

  /// @returns the cost of one addition of a tensor of the shape of @p node
  double addition(const Node &node) const;

  /// @returns what an operation that gives the value of @p node weighs
  double weight(const Node &node) const;

  /// @returns whether any leaf of @p node is a volatile tensor
  bool is_volatile(const Node &node) const;

  const Prices &prices_;
  std::unordered_set<std::size_t> seen_;
  /// the values that so far went straight into the one target that uses them
  std::unordered_set<std::size_t> accumulated_;
};

}  // namespace sequant::opt::detail::factorization

#endif  // SEQUANT_CORE_OPTIMIZE_FACTORIZE_COST_HPP
