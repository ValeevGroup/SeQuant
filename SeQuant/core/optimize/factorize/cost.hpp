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

/// The cost of evaluating expressions, every distinct intermediate once
class SharedCost {
 public:
  explicit SharedCost(const Prices &prices);

  /// the values with these hashes are computed already
  void assume(const std::unordered_set<std::size_t> &computed);

  /// @returns the hashes of the values charged for or assumed so far. The
  /// partial sums within a sum are not among them, as their additions are
  /// charged to the whole sum only.
  const std::unordered_set<std::size_t> &values() const;

  /// @returns what evaluating @p result adds to the cost
  double add(const ResultExpr &result);

  /// @returns what the value of @p node adds to the cost
  double add(const Node &node);

 private:
  /// @returns @p node without a numerical factor
  static const Node *base(const Node &node);

  static void collect_summands(const Node &node,
                               std::vector<const Node *> &result);

  const Prices &prices_;
  std::unordered_set<std::size_t> seen_;
};

}  // namespace sequant::opt::detail::factorization

#endif  // SEQUANT_CORE_OPTIMIZE_FACTORIZE_COST_HPP
