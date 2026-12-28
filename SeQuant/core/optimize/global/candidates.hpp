#ifndef SEQUANT_CORE_OPTIMIZE_GLOBAL_CANDIDATES_HPP
#define SEQUANT_CORE_OPTIMIZE_GLOBAL_CANDIDATES_HPP

#include <SeQuant/core/optimize/global/detail.hpp>

#include <cstdint>
#include <optional>

/// The factorizations of single terms that the genetic algorithm picks from
namespace sequant::opt::detail::global {

/// The subexpressions that several terms can compute, numbered densely
class SharedTable {
 public:
  /// \returns the number of the subexpression \p key, of the term \p own if
  /// nothing is shared between terms, that costs \p cost and
  /// that \p users places of the expressions can compute, from the shared
  /// subexpressions \p children
  std::uint32_t intern(Key key, std::optional<std::size_t> own,
                       const cost_t& cost, std::size_t users,
                       const std::array<std::uint32_t, 2>& children);

  /// the number of no subexpression
  static constexpr std::uint32_t none = static_cast<std::uint32_t>(-1);
  const std::array<std::uint32_t, 2>& children(std::uint32_t id) const {
    return children_[id];
  }

  std::size_t size() const { return cost_.size(); }
  const cost_t& cost(std::uint32_t id) const { return cost_[id]; }
  Key key(std::uint32_t id) const { return key_[id]; }
  std::size_t users(std::uint32_t id) const { return users_[id]; }

 private:
  std::map<std::pair<Key, std::optional<std::size_t>>, std::uint32_t> ids_;
  std::vector<cost_t> cost_;
  std::vector<Key> key_;
  std::vector<std::size_t> users_;
  std::vector<std::array<std::uint32_t, 2>> children_;
};

/// A factorization of a term
struct Candidate {
  /// cost of the contractions that no other place can compute
  cost_t priv = 0;
  /// the others (sorted numbers in the SharedTable)
  std::vector<std::uint32_t> shared;
  /// the value of the term if it is shared, and the shared values that the
  /// private contractions take as operands (sorted, with repetitions), see
  /// Uses
  std::uint32_t root = SharedTable::none;
  std::vector<std::uint32_t> operands;
  /// enumerated candidates: the tree, see materialize
  EvalSequence sequence;
  /// candidates of the single-term optimizer: its result
  ExprPtr result;
  std::vector<SubnetPool::Entry> nodes;
};

/// Subnetwork -> the number of places (subsets of the tensors of a term) that
/// have it, for the subnetworks that are shared: those with at least two
/// places, and all parts of those
using SharedNets = std::unordered_map<std::size_t, std::size_t>;

SharedNets find_shared_places(const std::vector<const TermLattice*>& lattices);

/// The candidate of the factorization with the nodes \p nodes.
/// \param own_term if nothing is shared between terms: the term. \p nets are
/// those of this term alone then, so that what it computes twice is still paid
/// for once, under keys that no other term has
Candidate candidate_of(const std::vector<SubnetPool::Entry>& nodes,
                       const SharedNets& nets,
                       std::optional<std::size_t> own_term, SharedTable& table);

/// The candidates of the space \p method.candidates for a term with the
/// lattice \p lattice
/// \throws sequant::Exception if there are more than allowed and the space
/// must not be truncated
std::vector<Candidate> enumerate_candidates(const TermLattice& lattice,
                                            const SharedNets& nets,
                                            std::optional<std::size_t> own_term,
                                            SubnetPool& pool,
                                            SharedTable& table,
                                            const Genetic& method);

/// Sets the factorization (result and nodes) of \p t to the tree \p sequence
void materialize(Term& t, const EvalSequence& sequence,
                 const TermLattice& lattice, SubnetPool& pool);

}  // namespace sequant::opt::detail::global

#endif  // SEQUANT_CORE_OPTIMIZE_GLOBAL_CANDIDATES_HPP
