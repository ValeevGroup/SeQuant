#ifndef SEQUANT_CORE_OPTIMIZE_GLOBAL_DETAIL_HPP
#define SEQUANT_CORE_OPTIMIZE_GLOBAL_DETAIL_HPP

#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/optimize/fusion/graph.hpp>
#include <SeQuant/core/optimize/options.hpp>
#include <SeQuant/core/optimize/single_term_detail.hpp>
#include <SeQuant/core/utility/macros.hpp>

#include <algorithm>
#include <array>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <random>
#include <set>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <variant>
#include <vector>

/// Internals of the global optimization, shared between its translation units
namespace sequant::opt::detail::global {

using Key = std::size_t;

/// A node of the structure of the expressions that are optimized
struct Node {
  enum class Kind { Sum, Term, Other };
  Kind kind = Kind::Other;
  /// Sum: nodes of the summands; Term: nodes of the sum factors (see
  /// Term::sub_labels)
  std::vector<std::size_t> children;
  /// Term: index into the terms
  std::size_t term = 0;
  /// Other: the expression itself
  ExprPtr expr;
};

/// The result of optimizing a term and what it depended on
struct Optimized {
  ExprPtr flat, result;
  container::vector<detail::SubnetPool::Entry> nodes;
  container::vector<std::size_t> seen_nets;
  detail::SubnetPool::Queries queries;
};

/// A product of tensors, placeholders and scalars
struct Term {
  /// The indices that the term keeps (see ResultExpr)
  IndexSet externals;
  /// What is (re-)factorized; null if the term is left untouched (or inactive)
  ExprPtr flat;
  /// Whether the term is part of the result, see is_live
  bool active = true;
  /// The alternative it is the replacement of, or \c npos
  std::size_t replaces = static_cast<std::size_t>(-1);
  /// The alternatives that have to be selected for the term to be part of the
  /// result, and those of which each takes it out
  std::vector<std::size_t> needs, unless;
  /// The factorization input of an inactive term
  ExprPtr flat_saved;
  /// The sum factors of the term (in the order of sub_labels)
  std::vector<ExprPtr> sub_exprs;
  /// Each sum factor is this times what its placeholder stands for, which
  /// equal sums up to a factor share. The factors are part of the prefactor
  std::vector<Constant::scalar_type> sub_scales;
  /// The current factorization (or the term with placeholders)
  ExprPtr result;
  /// Labels of the placeholders in result, in the order of Node::children
  std::vector<std::wstring> sub_labels;
  /// The placeholder tensors in result, parallel to sub_labels
  std::vector<ExprPtr> sub_placeholders;
  /// Nodes of the current factorization (pre-order) from the cost model
  std::vector<detail::SubnetPool::Entry> nodes;
  /// Cache of the single-term optimizer for flat, see SubnetPool::context
  std::shared_ptr<void> dp_context;
  /// The last result of the single-term optimizer for flat, which is valid
  /// again whenever what it asked about the other terms is answered the same
  std::shared_ptr<const Optimized> optimized;
  /// The nodes this term pays for, i.e. computes (and their costs)
  std::vector<Key> owned;
  std::vector<cost_t> owned_cost;
  /// What each of them is computed from, see Uses
  std::vector<std::array<Key, 2>> owned_children;
  /// The entry of Structure::sum_charges of the sum that the term is a summand
  /// of
  std::size_t site = static_cast<std::size_t>(-1);
  /// Canonical subnetworks of the factors of this term that occur in at least
  /// two terms (sorted)
  std::vector<std::size_t> nets;
  /// What of Structure::sum_charges depends on whether this term is part of
  /// the result, see Alternative::charges
  std::vector<std::pair<std::size_t, std::size_t>> in_charges;
};

/// A product that can replace some terms of a sum (see SumAlternative). It is
/// selected if the term \c replacement is active
struct Alternative {
  std::size_t replacement = 0;
  /// The other terms of the replacement, if that is a sum
  std::vector<std::size_t> siblings = {};
  /// What it was made of, to tell a proposal that offers it again
  ExprPtr expr = {};
  /// The positions of the summands of its sum that it replaces
  std::vector<std::size_t> summands = {};
  /// Whether it is decided about in the first stage of the search, or only
  /// once the state is settled without it
  bool primary = true;
  /// The alternatives of the same sum that replace one of the same terms
  std::vector<std::size_t> conflicts = {};
  /// The terms that selecting it or giving it up activates or deactivates
  std::vector<std::size_t> affects = {};
  /// What of Structure::sum_charges can depend on whether it is selected: the
  /// entry and the summand of its sum that can be formed or not, or \c npos for
  /// whether the entry is paid at all
  std::vector<std::pair<std::size_t, std::size_t>> charges = {};
  static constexpr std::size_t npos = static_cast<std::size_t>(-1);
};

/// A sum: a sum factor of a term, or a root. What it costs is that of the
/// additions of those of its summands that are no contractions, one for each:
/// a contraction accumulates into the sum as it goes, unless its value is used
/// more than once, which Uses accounts for
struct SumCharge {
  /// The term that has the factor, or \c npos for a root, and the node of the
  /// sum (of the single summand, for a root that is no sum)
  std::size_t term = static_cast<std::size_t>(-1), node = 0;
  /// Equal sums have equal keys
  Key key = 0;
  /// Per summand (child of the node) whether it is no contraction
  std::vector<char> plain = {};
  /// What adding one tensor to the sum costs, weighted if the sum is volatile
  cost_t addition = 0;
  bool is_root() const { return term == static_cast<std::size_t>(-1); }
};

/// What adding the values that are used more than once to their sums costs.
/// A value that is used once, as a summand, is accumulated into its sum and
/// costs no addition. One that is used more often is stored, and then added to
/// every sum that has it as summand; being a factor of a product costs none.
/// Equal sums are formed once: a value counts as often as the occurrence of a
/// sum that has it most often.
class Uses {
 public:
  void clear();
  const cost_t& total() const { return total_; }
  /// One more (\p add) or one less value is computed from \p value
  void operand(Key value, bool add);
  /// \p value is one more (\p add) or one less summand of the sum \p sum,
  /// which is entry \p occurrence of Structure::sum_charges
  void summand(Key value, const SumCharge& sum, std::size_t occurrence,
               bool add);

 private:
  struct Of {
    std::uint32_t operands = 0, summands = 0;
    /// of all its uses as summand
    cost_t additions = 0;
  };
  void change(Key value, int operands, int summands, const cost_t& addition);

  std::unordered_map<Key, Of> of_;
  /// (value, sum) -> how often each occurrence of an inner sum has it
  std::map<std::pair<Key, Key>,
           std::vector<std::pair<std::size_t, std::uint32_t>>>
      occurrences_;
  cost_t total_ = 0;
};

/// What a sum is equal to another by: its form (see SumValue), or, if it has
/// none, its expression, with the form then listing the slots that it is open
/// in
struct SumIdentity {
  std::wstring form = {};
  ExprPtr expr = {};
  /// The factor of the first sum of this form (see SumValue::scale), which is
  /// not part of what sums are compared by
  Constant::scalar_type scale{1};

  bool operator==(const SumIdentity& other) const {
    if (form != other.form || !expr != !other.expr) return false;
    return !expr || *expr == *other.expr;
  }
};

/// Nodes, terms and alternatives are referred to by their positions, which
/// stay the same: more are only appended
struct Structure {
  /// The nodes of the expressions that are optimized
  std::vector<std::size_t> roots;
  /// The external indices and the (anti)symmetrizer (or null) of every root
  std::vector<IndexSet> root_externals;
  std::vector<ExprPtr> root_symmetrizers;
  /// Per label of a placeholder the first sum that has it, and the indices of
  /// that sum in the order of the slots of its placeholder
  struct StoodFor {
    ExprPtr sum;
    container::svector<Index> slots;
  };
  std::unordered_map<std::wstring, StoodFor> stood_for;
  /// The values that the forms of the sums refer to
  std::shared_ptr<fusion::ValueTable> values =
      std::make_shared<fusion::ValueTable>();
  /// The sums within sums that have been met, see sum_value()
  std::unordered_map<std::wstring, std::size_t> sum_forms;
  /// Per hash-made label of a placeholder the different sums that have it
  std::unordered_map<std::wstring, std::vector<SumIdentity>> sum_labels;
  /// Placeholder label -> whether its sum is volatile
  std::unordered_map<std::wstring, bool> volatile_sums;
  std::vector<Node> nodes;
  std::vector<Term> terms;
  std::vector<Alternative> alternatives;
  std::vector<SumCharge> sum_charges;
  /// The node of a sum -> its entry of sum_charges
  std::unordered_map<std::size_t, std::size_t> charge_of_node;
};

/// Whether \p t is part of the result if \p selected tells which alternatives
/// are
template <typename Selected>
bool is_live(const Term& t, Selected&& selected) {
  return std::ranges::all_of(t.needs, selected) &&
         std::ranges::none_of(t.unless, selected);
}

/// Takes \p t into the result or out of it
inline void set_active(Term& t, bool active) {
  if (t.active == active) return;
  if (active) {
    t.flat = t.flat_saved;
  } else {
    t.flat_saved = std::move(t.flat);
    t.flat = nullptr;
    t.nodes.clear();
  }
  t.active = active;
}

template <typename T>
void sort_unique(std::vector<T>& v) {
  std::sort(v.begin(), v.end());
  v.erase(std::unique(v.begin(), v.end()), v.end());
}

/// Flattens \p roots into \p s. \p externals are the external indices of the
/// roots, one set for each. The alternatives that \p opts ask for are
/// collected too, none of them selected. \p symmetrizers are the
/// (anti)symmetrizers (null: none) that the values of the roots are multiplied
/// with afterwards, one for each root or none at all; with them fusion also
/// looks for factors among the images of the summands. \returns the node of
/// every root
std::vector<std::size_t> collect_structure(
    Structure& s, const std::vector<ExprPtr>& roots,
    const std::vector<IndexSet>& externals, const OptimizeOptions& opts,
    const std::vector<ExprPtr>& symmetrizers = {});

/// The cost knobs that \p opts implies for the terms of \p s: as
/// cost_params(), except that the placeholder of a sum factor is a volatile
/// leaf if the sum contains a volatile one
CostParams global_cost_params(const Structure& s, const OptimizeOptions& opts);

/// Proposes alternatives for the summands of the sum with the node \p sum, with
/// the externals \p externals and, for a root, its symmetrizer, as they
/// currently are, i.e. with the alternatives that are selected in place of what
/// they replace and with a sum factor treated as the tensor that stands for it.
/// This factors what has been factored already.
/// \returns alternatives for the summands as written, see attach_alternative(),
/// without those that the sum has already, the ones that involve something
/// factored first
/// \p reserved are the indices in use around the sum, which no dummy index of
/// an alternative may be
std::vector<SumAlternative> factor_proposals(
    Structure& s, const OptimizeOptions& opts, std::size_t sum,
    const IndexSet& externals, const ExprPtr& symmetrizer = {},
    std::size_t* n_factored = nullptr, const IndexSet& reserved = {});

/// Whether sums can be given further summands while the search runs
bool allows_factor_moves(const OptimizeOptions& opts);

/// An alternative that a search has found but not added yet
struct Discovery {
  /// The sum and the term with it, or Alternative::npos for a root
  std::size_t sum = 0, owner = Alternative::npos;
  IndexSet externals;
  SumAlternative alternative;
};

/// Adds the indices of the tensors of \p e to \p into. \returns false if any of
/// them has proto indices
bool collect_tensor_indices(const ExprPtr& e, IndexSet& into);

/// \returns \p expr with its indices among \p reserved, other than
/// \p externals, renamed, or null if it has proto indices
ExprPtr without_clashes(const ExprPtr& expr, const IndexSet& externals,
                        const IndexSet& reserved);

/// Records in Structure::sum_charges every sum factor of the terms of the nodes
/// from \p first_node on, and with \p first_node 0 every root too. Those
/// before must have been recorded already
void price_sum_factors(Structure& s, const OptimizeOptions& opts,
                       std::size_t first_node = 0);

/// Adds \p alternative to the sum of the root node \p root as a further
/// summand, which takes part in the result once the alternative is selected.
/// It must replace summands of the input, i.e. none that is itself a
/// replacement. \returns the alternative
std::size_t attach_alternative(Structure& s, const OptimizeOptions& opts,
                               std::size_t sum, SumAlternative alternative,
                               const IndexSet& externals,
                               std::size_t owner = Alternative::npos);

/// The node of summand \p k of the sum of \p charge
inline std::size_t summand_node(const Structure& s, const SumCharge& charge,
                                std::size_t k) {
  const Node& node = s.nodes[charge.node];
  return node.kind == Node::Kind::Sum ? node.children[k] : charge.node;
}

/// Whether summand \p k of the sum of \p charge is formed if \p selected tells
/// which alternatives are
inline bool is_formed(const Structure& s, const SumCharge& charge,
                      std::size_t k,
                      const std::function<bool(std::size_t)>& selected) {
  const Node& child = s.nodes[summand_node(s, charge, k)];
  return child.kind != Node::Kind::Term ||
         is_live(s.terms[child.term], selected);
}

/// What forming a sum of \p summands of \p charge, \p plain of which are no
/// contractions, costs; nothing if it is not formed
std::optional<cost_t> charge_cost(const SumCharge& charge, std::size_t summands,
                                  std::size_t plain);

/// What the sums of Structure::sum_charges cost if \p selected tells which
/// alternatives are. With \p share equal sums are formed once
cost_t charge_sums(const Structure& s,
                   const std::function<bool(std::size_t)>& selected,
                   bool share);

/// Rebuilds the expression of node \p n from the (optimized) terms. Where sums
/// are substituted for the placeholders that stand for them, their dummy
/// indices are renamed away from \p externals and from what else is in the
/// product, which the moves of the search need not take care of. With \p input
/// the terms of the input are taken, at every depth, in place of those that are
/// part of the result
ExprPtr rebuild(const Structure& s, std::size_t n,
                const IndexSet& externals = {}, bool input = false);

/// Decides which moves are kept, see opt::Acceptance. Moves are only annealed
/// between heat() and cool()
class Acceptor {
 public:
  explicit Acceptor(const opt::Acceptance& acceptance)
      : annealing_(std::get_if<Annealing>(&acceptance)) {}

  void seed(std::uint64_t seed) { rng_.seed(seed); }
  bool annealing() const { return annealing_ != nullptr; }
  /// The number of sweeps that are hot; 0 without annealing
  std::size_t hot_sweeps() const { return annealing_ ? annealing_->sweeps : 0; }
  /// Sets the temperature to that of sweep \p sweep
  void heat(std::size_t sweep);
  void cool() { temperature_ = 0; }
  bool hot() const { return temperature_ > 0; }
  /// Whether to disregard the heuristics this once, which happens at random
  /// while hot
  /// \p scale makes it rarer where disregarding the heuristic is expensive
  bool explore(double scale = 1) {
    return hot() && std::uniform_real_distribution<double>(0.0, 1.0)(rng_) <
                        annealing_->exploration * scale;
  }
  /// Puts \p moves in a random order
  template <typename T>
  void shuffle(std::vector<T>& moves) {
    std::ranges::shuffle(moves, rng_);
  }
  /// Whether a move that changes the total cost from \p before to \p after is
  /// kept
  bool keep(const cost_t& before, const cost_t& after);

 private:
  const Annealing* annealing_;
  double temperature_ = 0;
  std::mt19937_64 rng_;
};

/// Calls opt::ProgressMonitoring::report
class Monitor {
 public:
  using Stage = GlobalOptimizationProgress::Stage;

  explicit Monitor(const ProgressMonitoring& options);

  /// Enters \p stage, which has \p total steps (0: unknown)
  void stage(Stage stage, std::size_t total = 0);
  void round(std::size_t round) { progress_.round = round; }
  /// Called before a step of the stage, and without \p counts within one
  void step(bool counts = true);
  /// A complete state costs \p cost
  void observe(const cost_t& cost);
  /// The run ends with a state that costs \p cost
  void done(const cost_t& cost);

 private:
  void report(bool always);

  const ProgressMonitoring& options_;
  GlobalOptimizationProgress progress_;
  /// The steps of the stage that have begun
  std::size_t begun_ = 0;
  std::optional<cost_t> best_;
  const std::chrono::steady_clock::time_point start_;
  std::optional<std::chrono::steady_clock::time_point> last_;
};

/// \brief The factorizations of the terms and what they cost together.
///
/// Keeps track of which term pays for which node, such that total() is the
/// cost of all distinct nodes, and of the best state seen.
class SearchState {
 public:
  SearchState(Structure& s, const OptimizeOptions& opts, bool share,
              GlobalOptimizationReport& report, Monitor* monitor = nullptr);

  Structure& structure() { return s_; }
  GlobalOptimizationReport& report() { return report_; }
  SubnetPool& pool() { return pool_; }
  Acceptor& acceptor() { return acceptor_; }
  /// Enters a stage of \p total steps (0: unknown), see Monitor
  void stage(Monitor::Stage stage, std::size_t total = 0) {
    if (monitor_) monitor_->stage(stage, total);
  }
  void round(std::size_t round) {
    if (monitor_) monitor_->round(round);
  }
  /// Reports the cost of a complete state that the state does not hold
  void found_cost(const cost_t& cost) {
    if (monitor_) monitor_->observe(cost);
  }
  /// Reports a step of the current stage, and the cost if the state is
  /// \p complete, i.e. every term is paid for, and no move is under way.
  /// Without \p counts it is a step inside one of the stage
  void progress(bool complete = true, bool counts = true) {
    if (!monitor_) return;
    if (complete && !logging()) monitor_->observe(total());
    monitor_->step(counts);
  }
  const OptimizeOptions& options() const { return opts_; }
  const RooflineParams& roofline() const { return cost_.roofline; }
  bool share() const { return share_; }
  cost_t total() const { return total_ + sums_ + uses_.total(); }
  /// The part of total() that no term pays for, see SumCharge
  const cost_t& sums() const { return sums_; }
  /// Subnetwork -> the (at least two) terms that have it
  const std::unordered_map<std::size_t, std::vector<std::size_t>>& net_terms()
      const {
    return net_terms_;
  }

  /// The terms of each intermediate that at least two have, the most widely
  /// shared first. Empty without sharing
  std::vector<std::vector<std::size_t>> shared_users() const;

  /// Optimizes \p t against what is available, without claiming anything
  void optimize_term(Term& t);
  /// The contraction trees of \p t and their costs
  TermLattice lattice(Term& t);
  /// optimize_term with the subnetwork \p net forced to be a block.
  /// \returns false if that is not possible
  bool optimize_term_with_block(Term& t, std::size_t net);

  /// The nodes of \p t that have to be computed given what is available
  std::vector<std::size_t> charged(const Term& t) const;
  /// The cost of the charged nodes of \p t
  cost_t marginal(const Term& t) const;
  /// The key under which \p t (a term of the structure) owns the node \p sid
  Key own_key(const Term& t, Key sid);

  /// Makes \p t pay for what it has to compute
  void claim(Term& t);
  /// Takes back what \p t pays for. \returns the keys no one computes anymore
  std::vector<Key> release(Term& t);
  /// Makes \p t pay for exactly the given nodes
  void set_owned(Term& t, std::vector<Key> keys, std::vector<cost_t> costs,
                 std::vector<std::array<Key, 2>> children);
  /// \returns the elements of \p keys that no term computes
  std::vector<Key> unavailable(const std::vector<Key>& keys) const;
  /// Terms that relied on a node that no one computes anymore pay for it now;
  /// this may in turn drop what they computed for others, and so on
  void repair(std::vector<Key> worklist, std::size_t exclude);

  /// Replaces term \p ti as a whole. A rollback() restores only what
  /// adopt_factorization() changes, and whether the term is active, hence \p t
  /// must not differ from the term in anything else under a checkpoint
  void replace_term(std::size_t ti, Term&& t);
  /// Replaces only the factorization (nodes and result) of term \p ti
  void adopt_factorization(std::size_t ti, Term&& from);

  /// A point to return to, see checkpoint()
  struct Checkpoint {
    std::size_t position = 0;
    cost_t total = 0;
  };
  /// Starts to log the changes that claim(), release(), repair(),
  /// replace_term(), adopt_factorization() and alternative_move() make, such
  /// that they can be undone. Checkpoints nest; each must be ended by exactly
  /// one of commit() and rollback(), the last one first.
  Checkpoint checkpoint();
  /// Keeps the changes since \p start. An enclosing checkpoint can still undo
  /// them
  void commit(const Checkpoint& start);
  /// Undoes the changes since \p start
  void rollback(const Checkpoint& start);

  /// Whether the alternative \p a of the structure is selected
  bool selected(std::size_t a) const {
    return s_.terms[s_.alternatives[a].replacement].active;
  }
  /// Selects the alternative \p a (giving up those in conflict with it), or
  /// gives it up, and keeps that if the acceptor() does. \returns whether the
  /// move was kept
  bool alternative_move(std::size_t a);
  /// alternative_move() for all of \p as at once, which only their joint effect
  /// is judged by. They must not conflict with each other
  /// With \p judged false it is kept in any case, for an enclosing checkpoint
  /// to judge
  bool alternatives_move(const std::vector<std::size_t>& as,
                         bool judged = true);

  /// Factor moves, if the options ask for them: adds what factor_proposals()
  /// offers for every sum, of the roots and inside terms, one after the other,
  /// and keeps what the acceptor() does. \returns the number kept
  /// Proposals that involve nothing factored yet are deferred, unless \p all
  /// is set (see GlobalOptimizationOptions::factored_first). Where the
  /// acceptor() explores, all are tried, in a random order
  std::size_t factor_moves(bool all);
  /// Tries the joint factor moves again that were rejected, unless the state is
  /// what it was then. factor_moves() leaves them out, as a heuristic which an
  /// acceptor() that explores gets past. \returns the number kept
  std::size_t retry_joint_factor_moves();
  /// Every descent starts without, whichever ran before on this state
  void forget_rejected_moves() {
    rejected_joint_moves_.clear();
    rejected_switch_moves_.clear();
  }
  /// A sum that takes part, with what factor_proposals() needs for it
  struct SumSite {
    std::size_t sum = 0, owner = Alternative::npos;
    IndexSet externals = {}, reserved = {};
    ExprPtr symmetrizer = {};
  };
  /// Takes the same factor in several sums at once: what is shared between
  /// them may only pay off to give up once all its users have. \returns the
  /// number of alternatives that are kept. With \p retry, the moves that were
  /// rejected are tried again, see retry_joint_factor_moves()
  std::size_t joint_factor_moves(bool retry = false);
  /// What a joint factor or switch move takes out of one sum
  struct FactorOut {
    std::size_t sum;
    std::vector<std::size_t> summands;
    ExprPtr replacement;
    bool operator==(const FactorOut& other) const {
      return sum == other.sum && summands == other.summands &&
             *replacement == *other.replacement;
    }
  };
  struct RejectedMove {
    std::vector<FactorOut> move;
    /// the total() when it was rejected last
    cost_t total;
  };
  /// The rejected moves of one kind, by signature()
  using RejectedMoves = std::unordered_multimap<std::size_t, RejectedMove>;
  static std::size_t hash_of(const FactorOut& f);
  static std::size_t signature(const std::vector<FactorOut>& move);
  /// \returns the entry of \p move, which has \p signature, or null
  static RejectedMove* find_rejected(RejectedMoves& rejected,
                                     std::size_t signature,
                                     const std::vector<FactorOut>& move);
  /// Records that \p move, whose entry is \p known if it has one, was rejected
  /// at the current total()
  void reject(RejectedMoves& rejected, RejectedMove* known,
              std::size_t signature, std::vector<FactorOut> move) const;
  /// Factors the sum \p site and selects its alternatives where that pays,
  /// given what a move has just changed in it
  void repair_sum(const SumSite& site, const IndexSet& added);
  /// \returns a factor proposal for a sum picked at random, as the sums are
  /// now, or nothing. With probability \p bias it is picked among those that
  /// build on something factored, if there are any
  std::optional<Discovery> discover(std::mt19937_64& rng, double bias);
  /// Adds what discover() found, unless it is there already. \returns the
  /// alternative
  std::size_t adopt(const Discovery& found);
  /// Table and rebuild moves, as far as the options ask for them: replaces
  /// summands of a result by what recombined() or factorize() writes instead,
  /// one result after the other, and keeps that if the acceptor() does.
  /// \returns the number kept
  std::size_t table_moves();
  /// Selects an alternative although others are in its way, factors anew what
  /// those leave over and what it has inside, and judges only the outcome:
  /// each step alone need not pay. \returns the number of moves kept
  std::size_t switch_moves();
  /// Whether a move that proposes for whole sums, with \p n_summands summands
  /// in all, is to be tried: a heuristic restricts it to small ones, which
  /// annealing gets past, the rarer the larger they are
  bool affordable(std::size_t n_summands);
  /// The number of summands of the sum of node \p sum, without the terms of
  /// its alternatives
  std::size_t summand_count(std::size_t sum) const;
  /// repair_sum() for the sum factors of the terms of \p nodes, around which
  /// \p reserved is in use
  void repair_within(const std::vector<std::size_t>& nodes,
                     const IndexSet& reserved, IndexSet& added);
  /// What table_move() writes anew: the summands as they are now, those of the
  /// input, or those with the first or the last tensor contracted last, each
  /// recombined; or those of the input, factorized and recombined from scratch
  enum class TableForm { Current, Input, FirstLast, LastLast, Rebuilt };
  /// Writes the summands of root \p r in another way, the \p variant of those
  /// \p form has, and keeps that if the acceptor() does once the sums in it
  /// are factored. \returns whether it was kept
  bool table_move(std::size_t r, TableForm form, std::size_t variant);
  /// \p expr, if a product of more than two tensors, with the first (\p first)
  /// or else the last of them contracted last; otherwise \p expr
  ExprPtr contracted_last(const ExprPtr& expr, bool first,
                          const IndexSet& externals) const;
  /// \returns \p summands of root \p r as factorize() writes them in one
  /// round, without the symmetrizer, or nothing if it does not support them
  std::optional<ExprPtr> factorized_anew(std::size_t r,
                                         const std::vector<ExprPtr>& summands,
                                         std::size_t variant) const;
  /// whether table_moves() is to be had at all
  bool may_move_tables() const;
  /// factor_moves() for one sum
  std::size_t factor_moves(std::size_t sum, const IndexSet& externals,
                           const ExprPtr& symmetrizer, std::size_t owner,
                           bool all, const IndexSet& reserved = {});
  /// factor_moves() for the sums inside the term of node \p n, around which the
  /// indices \p reserved are in use
  std::size_t factor_inner_sums(std::size_t n, const IndexSet& reserved,
                                bool all);
  /// Those of terms that are active, or with \p inactive too those of all
  std::vector<SumSite> sum_sites(bool inactive = false) const;
  /// What is in use around the sum \p i of the term of node \p n, on top of
  /// \p reserved, which is in use around the term
  IndexSet around_sum(std::size_t n, std::size_t i,
                      const IndexSet& reserved) const;
  /// The externals of the sum \p i of \p t
  static IndexSet sum_externals(const Term& t, std::size_t i);
  /// Adds the indices of the tensors of node \p n and below it to \p indices
  void collect_indices(std::size_t n, IndexSet& indices) const;
  /// Whether factor_moves() may add to the structure, which the evolution of
  /// the genetic search can not take up
  void allow_factor_moves(bool allow) { allow_factor_moves_ = allow; }

  /// Adds an alternative to the sum with the node \p sum, see
  /// attach_alternative(); it is not selected. A rollback() removes it again.
  /// The genetic search can not take up alternatives added while it runs.
  /// \returns the alternative
  std::size_t add_alternative(std::size_t sum, SumAlternative alternative,
                              const IndexSet& externals,
                              std::size_t owner = Alternative::npos);

  /// Fills the baselines of the report. Must precede optimize_sequentially
  void report_single_term();

  /// Stage 1: one term after the other, each against what the previous ones
  /// compute
  void optimize_sequentially();
  /// Determines the subnetworks that at least two terms have
  void find_shared_nets();
  /// Fills the diagnostics on split subnetworks of the report
  void report_split_nets();

  /// Recomputes who pays for what from the factorizations of the terms
  void reclaim();

  /// Remembers the current state as the best one. Not under a checkpoint, as a
  /// rollback() would not undo it
  void save_as_best();
  void save_if_best() {
    if (!has_best_ || total() < best_total_) save_as_best();
  }
  /// Makes the next save_if_best() remember its state, whatever it costs
  void forget_best() { has_best_ = false; }
  /// Sets the terms to the best state (without restoring the ownership).
  /// Those of alternatives added since are not part of it
  void restore_best();
  const cost_t& best_total() const { return best_total_; }

 private:
  struct Usage {
    std::size_t count = 0;
    cost_t cost = 0;
    std::array<Key, 2> children{};
  };
  // What is logged of a change: the state before it
  struct UsageChange {
    Key key;
    std::optional<Usage> before;
  };
  struct OwnershipChange {
    std::size_t term;
    std::vector<Key> owned;
    std::vector<cost_t> owned_cost;
    std::vector<std::array<Key, 2>> owned_children;
  };
  /// A change of uses_, which its inverse undoes
  struct UseChange {
    Key value;
    /// the entry of the sum charges, or Alternative::npos for a use as operand
    std::size_t sum;
    bool add;
  };
  struct TermChange {
    std::size_t term;
    ExprPtr flat, flat_saved, result;
    bool active;
    std::vector<SubnetPool::Entry> nodes;
  };
  /// Of what Structure::sum_charges is priced, see Alternative::charges
  struct SumsChange {
    std::vector<std::pair<std::size_t, std::size_t>> charges;
  };
  /// The sizes of the structure before an alternative was added to \p root
  struct AlternativeAdded {
    std::size_t sum, n_nodes, n_terms, n_alternatives, n_charges;
    /// The charge of the sum that got the summand, or Alternative::npos, and
    /// its former numbers of summands and of tensors
    std::size_t charge = Alternative::npos, n_summands = 0, n_tensors = 0;
  };
  using Change = std::variant<UsageChange, OwnershipChange, UseChange,
                              TermChange, SumsChange, AlternativeAdded>;

  bool logging() const { return n_checkpoints_ > 0; }
  /// Logs the term before it is replaced or re-factorized
  void log_term(std::size_t ti);
  /// Every change of a term is announced, see changed_
  void mark_changed(std::size_t ti);

  std::size_t index_of(const Term& t) const {
    return static_cast<std::size_t>(&t - s_.terms.data());
  }
  /// Gives entry \p c of the sum charges the replacement of alternative \p id
  /// as further summand
  void extend_charge(std::size_t c, std::size_t id);
  /// Undoes add_alternative()
  void remove_alternative(const AlternativeAdded& added);
  /// Records and prices what is formed of entry \p c, which is new
  void init_sum(std::size_t c);
  /// Determines sums_ from the alternatives that are selected
  void update_sums();
  /// Updates sums_ for what \p charges (see Alternative::charges) refers to
  void update_sums(
      const std::vector<std::pair<std::size_t, std::size_t>>& charges);
  void log_usage(const Key& k);
  void log_ownership(const Term& t);
  /// Adds what \p t owns to the usage
  void pay(const Term& t);
  /// Records one more (\p add) or one less use of \p value, as operand or as
  /// summand of the sum of entry \p sum of the sum charges
  void use(Key value, std::size_t sum, bool add);
  void index_term(std::size_t ti);
  void unindex_term(std::size_t ti);

  Structure& s_;
  GlobalOptimizationReport& report_;
  Monitor* const monitor_;
  const OptimizeOptions& opts_;
  const CostParams cost_;
  const bool share_;

  SubnetPool pool_;
  Acceptor acceptor_;
  // Total cost and the cost-bearing nodes the terms pay for. pool_.available
  // is always the set of the keys with a non-zero count.
  std::unordered_map<Key, Usage> usage_;
  cost_t total_ = 0;
  cost_t sums_ = 0;
  Uses uses_;
  /// Which summands of a SumCharge entry are formed and what that costs, kept
  /// such that a move only pays for the summands it changes
  struct Charged {
    std::vector<char> formed;
    /// the summands formed, and those of them that are no contractions
    std::size_t n_formed = 0, n_plain = 0;
    std::optional<cost_t> cost;
  };
  /// Records whether summand \p k of entry \p c is formed
  void form(std::size_t c, std::size_t k);
  /// Prices entry \p c from what is recorded and updates sums_
  void price(std::size_t c);
  // What sums_ is made of: the cost of every SumCharge entry, and with sharing
  // the costs of the entries of each key, of which the smallest is paid
  std::vector<Charged> charged_;
  std::unordered_map<Key, std::multiset<cost_t>> formed_sums_;
  // Without sharing every term pays for all its nodes (a node of another term
  // is no help), so the keys under which a term owns nodes are its own
  std::map<std::pair<Key, std::size_t>, Key> own_keys_;
  // key -> terms that have a node with this key. Undoing a change restores who
  // is listed, not the order
  std::unordered_map<Key, std::vector<std::size_t>> users_;
  std::unordered_map<std::size_t, std::vector<std::size_t>> net_terms_;

  // the changes since the outermost open checkpoint. Restoring the logged
  // state (instead of re-deriving it) makes undoing exact
  std::vector<Change> log_;
  std::size_t n_checkpoints_ = 0;

  // The moves that did not pay. Not part of the state: a rollback() keeps them
  RejectedMoves rejected_joint_moves_, rejected_switch_moves_;

  cost_t best_total_ = 0;
  bool has_best_ = false;
  bool allow_factor_moves_ = true;
  std::vector<Term> best_terms_;
  // the terms in which best_terms_ may differ from the current ones, such that
  // remembering a better state does not copy them all
  std::vector<std::size_t> changed_;
  std::vector<char> is_changed_;
};

/// Stage 2 by progressive freezing
void progressive_freeze(SearchState& state, const ProgressiveFreeze& method);

/// Stage 2 by coordinate descent
void coordinate_descent(SearchState& state, const CoordinateDescent& method);

/// Genetic algorithm, started from the current state of the terms, which it
/// sets to the best state found. \returns the cost of that state
cost_t genetic_search(SearchState& state, const Genetic& method,
                      std::mt19937_64& rng);

/// Jointly optimizes the factorization of the summands of all \p roots and
/// replaces each root by its optimized version, which may share nodes with the
/// input (see GlobalOptimizationOptions). \p opts.global and
/// \p opts.idx_to_extent must be set. \p externals are the external indices of
/// the \p roots, one set for each. For \p symmetrizers see collect_structure().
///
/// \throws sequant::Exception if \p opts does not allow a global optimization
///         or if \p externals does not have one entry per root
GlobalOptimizationReport optimize_jointly(
    std::vector<ExprPtr>& roots, const OptimizeOptions& opts,
    const std::vector<IndexSet>& externals,
    const std::vector<ExprPtr>& symmetrizers = {});

}  // namespace sequant::opt::detail::global

#endif  // SEQUANT_CORE_OPTIMIZE_GLOBAL_DETAIL_HPP
