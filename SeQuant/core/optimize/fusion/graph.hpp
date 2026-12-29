#ifndef SEQUANT_CORE_OPTIMIZE_FUSION_GRAPH_HPP
#define SEQUANT_CORE_OPTIMIZE_FUSION_GRAPH_HPP

// The fusion graph: factors as vertices and terms as edges, after the
// optimizer of Gristmill (J. Zhao, https://github.com/DrudgeCAS/gristmill).
// The contraction order being fixed, every term is exactly one edge here.

#include <SeQuant/core/container.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index.hpp>

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>

namespace sequant::opt::fusion {

/// A value of a fixed evaluation order: a tensor, or the product of two values
struct Node {
  /// the tensors of this value, in the order of the term
  container::svector<ExprPtr> tensors;
  /// the operands; null for a single tensor
  std::shared_ptr<const Node> left, right;
};

/// @returns the value made of the one tensor @p tensor
[[nodiscard]] std::shared_ptr<const Node> make_node(const ExprPtr &tensor);

/// @returns the product of two values; either of them if the other is null
[[nodiscard]] std::shared_ptr<const Node> make_node(
    std::shared_ptr<const Node> left, std::shared_ptr<const Node> right);

/// A summand split into its coefficient and its evaluation order
struct Term {
  Constant::scalar_type coefficient{1};
  /// the factors that are scalars but not numbers (variables and their powers)
  container::svector<ExprPtr> scalars;
  /// the (anti)symmetrizer applied to the term, if any
  ExprPtr symmetrizer;
  /// null if the summand cannot take part in fusion
  std::shared_ptr<const Node> root;
};

/// Splits @p summand into a Term. A flat product is evaluated left to right, as
/// binarize() does; a nested product is evaluated on its own first.
/// @note a summand with a sum or a non-tensor operator among its factors gets
/// no evaluation order
[[nodiscard]] Term make_term(const ExprPtr &summand);

/// The open indices of a value and their colors: indices of different color
/// are never identified with each other
using IndexColors = container::map<Index, std::size_t, Index::FullLabelCompare>;

/// A value, canonicalized
struct Value {
  /// equal for equal values with equally colored open indices
  std::size_t id = 0;
  /// the phase of the value relative to its canonical form
  std::int8_t phase = 1;
  /// the open indices, in canonical order
  container::svector<Index> slots;
  /// the kinds of slot the open indices occupy (see SlotKind), parallel to
  /// slots
  container::svector<std::uint8_t> kinds;
};

/// bits telling which kinds of slot an index occupies
enum SlotKind : std::uint8_t { Bra = 1, Ket = 2, Aux = 4, Proto = 8 };

/// \returns \p kinds as far as they matter to factor interfaces and contraction
/// tables: a bra and a ket slot are alike, as which of the two a bra-ket
/// symmetric tensor has an index in says nothing. Values are told apart by the
/// kinds as they are
[[nodiscard]] constexpr std::uint8_t matching_kinds(std::uint8_t kinds) {
  return kinds & (Bra | Ket) ? (kinds & ~Ket) | Bra : kinds;
}

/// Assigns equal ids to equal values
class ValueTable {
 public:
  ValueTable();
  ~ValueTable();

  /// @param node a value of a term
  /// @param term the value of the whole term: indices that @p node shares with
  /// the rest of the term are open
  /// @param colors indices that are open whether or not the term sums them
  /// elsewhere, with their (nonzero) colors; all other open indices have color
  /// 0
  [[nodiscard]] Value value(const Node &node, const Node &term,
                            const IndexColors &colors);

 private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

/// One of the two root operands of a term in the role of the common factor
struct Occurrence {
  /// identifies the factor together with the interface of the residual (the
  /// other operand): occurrences with equal vertex can be fused
  std::size_t vertex = 0;
  /// the phase of the factor relative to its canonical form
  std::int8_t phase = 1;
  /// the open indices of the factor, in canonical order
  container::svector<Index> slots;
};

struct Edge {
  /// position of the term in the input
  std::size_t term = 0;
  /// [0]: the left operand is the factor, [1]: the right one
  std::array<Occurrence, 2> side;
};

struct FusionGraph {
  /// one edge per term whose root is a product; terms that are a single tensor,
  /// or that cannot be canonicalized, have none
  container::vector<Edge> edges;
  std::size_t num_vertices = 0;
};

/// @param terms the summands of one sum
/// @param externals the open indices of that sum
[[nodiscard]] FusionGraph make_fusion_graph(
    std::span<const Term> terms, const container::set<Index> &externals);

/// @returns the indices of @p tensors, including proto indices
[[nodiscard]] IndexSet indices_of(const container::svector<ExprPtr> &tensors);

/// @returns a renaming of those of @p indices that are in @p taken and not in
/// @p kept, away from both
[[nodiscard]] container::map<Index, Index> fresh_names(const IndexSet &indices,
                                                       const IndexSet &taken,
                                                       const IndexSet &kept);

/// @returns how to rename the residual of a term such that it goes with the
/// common factor of another term
/// @param mine the factor of the term the residual is from
/// @param theirs the factor it has to go with, a value equal to @p mine
/// @param residual the tensors of the residual
/// @param factor the tensors of the factor it has to go with
/// @param externals indices that are not renamed unless @p mine says so
[[nodiscard]] container::map<Index, Index> residual_renaming(
    const Occurrence &mine, const Occurrence &theirs,
    const container::svector<ExprPtr> &residual,
    const container::svector<ExprPtr> &factor, const IndexSet &externals);

}  // namespace sequant::opt::fusion

#endif  // SEQUANT_CORE_OPTIMIZE_FUSION_GRAPH_HPP
