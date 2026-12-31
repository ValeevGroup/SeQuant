#ifndef SEQUANT_CORE_OPTIMIZE_GLOBAL_OPTIONS_HPP
#define SEQUANT_CORE_OPTIMIZE_GLOBAL_OPTIONS_HPP

#include <SeQuant/core/expressions/expr_ptr.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/rational.hpp>
#include <SeQuant/core/utility/aggregate.hpp>

#include <cstddef>
#include <cstdint>
#include <functional>
#include <optional>
#include <string_view>
#include <variant>
#include <vector>

namespace sequant::opt {

/// \brief Options of the block moves of CoordinateDescent
struct BlockMoveOptions {
  SEQUANT_DESIGNATED_INIT_ONLY;
  /// The subnetworks (contractions of some of the factors of a summand) that a
  /// block move is tried for. Only subnetworks that several summands can
  /// contain are shared at all.
  enum class Subnetworks {
    /// Those that at least one summand computes already. A summand that does
    /// not is then made to compute it too, if that lowers the total cost.
    AlreadyComputed,
    /// Every shared subnetwork, including those that no summand computes yet.
    /// This finds savings that need several summands to switch at once while
    /// none of them gains by switching alone, but tries a move (that
    /// re-optimizes all the summands it concerns) for each shared subnetwork,
    /// which can be expensive for large expressions.
    AllShared
  };
  Subnetworks subnetworks = Subnetworks::AlreadyComputed;
};

/// \brief Acceptance of the moves of the search: a move is kept only if it
/// lowers the total cost
struct StrictAcceptance {};

/// \brief Acceptance of the moves of the search: simulated annealing
/// (geometric cooling, Kirkpatrick et al., doi:10.1126/science.220.4598.671),
/// or threshold accepting.
///
/// During the first \c sweeps sweeps a move that raises the total cost may
/// still be kept, see \c rule, and one that leaves it unchanged is always
/// kept. After that only moves that lower the total cost are kept, until
/// nothing changes. The best state seen is returned.
struct Annealing {
  SEQUANT_DESIGNATED_INIT_ONLY;
  /// Which moves that raise the total cost by p percent are kept
  enum class Rule {
    /// each with probability exp(-p / temperature) (Metropolis et al.,
    /// doi:10.1063/1.1699114): a temperature of 10 keeps a 10% increase with
    /// probability 1/e
    Metropolis,
    /// those with p < temperature, which is then a threshold (threshold
    /// accepting, G. Dueck and T. Scheuer,
    /// doi:10.1016/0021-9991(90)90201-B)
    Threshold,
  };
  Rule rule = Rule::Metropolis;
  /// Useful values are 1 to 100; it must be positive. The temperature of sweep
  /// k is temperature * cooling^k
  double temperature = 10;
  /// Factor by which the temperature decreases with every sweep, in (0, 1]
  double cooling = 0.7;
  /// Number of sweeps that may keep moves that do not lower the cost
  std::size_t sweeps = 10;
  /// Seed of the random number generator. If not set, that of the method is
  /// used, or a random one; the seed that was used is part of the report
  std::optional<std::uint64_t> seed = {};
  /// The probability with which a hot sweep disregards the heuristics for what
  /// to try and in which order, e.g. factored_first, in [0, 1]
  double exploration = 0.2;
};

/// Which moves of the search are kept
using Acceptance = std::variant<StrictAcceptance, Annealing>;

/// \brief Global optimization method: coordinate descent over the summands.
///
/// Every summand starts from its own optimum. Then the summands are
/// re-optimized one after the other with everything that all other summands
/// compute counted as free (an already computed subexpression costs no
/// operations and just occupies its result's memory). A new factorization is
/// proposed if it is strictly cheaper for its summand than the current one, and
/// kept as GlobalOptimizationOptions::acceptance says.
/// Sweeps over all summands are repeated until one changes nothing or the
/// limit is reached.
struct CoordinateDescent {
  SEQUANT_DESIGNATED_INIT_ONLY;
  /// Maximum number of sweeps over all summands
  std::size_t max_iterations = 10;
  /// Whether every sweep over the summands is followed by a pass of moves that
  /// make a subnetwork shared by several summands a block in all of them at
  /// once (accepted only if the total cost decreases)
  bool block_moves = true;
  /// What the block moves (if enabled) are tried for
  BlockMoveOptions block_move_options = {};
  /// Whether every sweep also re-optimizes, for each intermediate that several
  /// summands share, all of them at once (the acceptance decides whether to
  /// keep that). This gives up an intermediate that none of them gains by
  /// giving up alone
  bool release_moves = true;
};

/// \brief Global optimization method: progressive freezing of the summands
/// (Hartono et al., ICCS 2006, doi:10.1007/11758501_39).
///
/// The factorization of the summands is fixed one after the other, the most
/// expensive one first. In every round the summand that is the most expensive
/// given what the already fixed summands compute is selected; among its
/// factorizations of that minimal cost the one is fixed that lowers the cost of
/// the remaining summands the most (all of these factorizations are tried: the
/// unconstrained optimum, and for each subnetwork it shares with other
/// summands the optimum that contracts it as a block, if this is not more
/// expensive).
///
/// With GlobalOptimizationOptions::fuse the alternatives are decided after all
/// summands are fixed, one at a time, as long as that lowers the total cost.
struct ProgressiveFreeze {
  SEQUANT_DESIGNATED_INIT_ONLY;
  /// Maximum number of shared subnetworks per round for which the
  /// factorization containing it is tried (0: all)
  std::size_t max_candidates = 0;
};

/// \brief Global optimization method: genetic algorithm (after A. Engels-Putzka
/// and M. Hanrath, J. Chem. Phys. 134, 124106 (2011), doi:10.1063/1.3561739).
///
/// A state selects one factorization out of a list of candidates (see
/// Candidates) for every summand; its cost is the cost of all distinct
/// subexpressions. The population starts from the results of the optimizers
/// of \c initial_states and states derived from them. Every generation,
/// \c reproduction new states per member are made by crossover of two members
/// that are chosen by tournament, mutated, and possibly improved by a local
/// search. The next generation consists of the best states except for a share
/// of \c exchange percent, which is drawn from the remaining ones to keep the
/// genetic variability. The best state is never lost, so the result is not
/// worse than the best initial state.
///
/// With GlobalOptimizationOptions::fuse every alternative is one more gene of a
/// state (selected or not); the terms of the side that is not selected do not
/// contribute to its cost.
struct Genetic {
  SEQUANT_DESIGNATED_INIT_ONLY;
  /// The factorizations of a term that the states pick from. All spaces
  /// contain those of the initial states and the optimum of the term on its
  /// own, and are subsets of the contraction trees that the single-term
  /// optimizer considers. A subexpression is shared if at least two places of
  /// the expressions can compute it.
  enum class Candidates {
    /// The cheapest tree for every set of at most max_blocks separate shared
    /// subtrees
    Blocks,
    /// Trees are built from subtrees of which only the beam_width best are
    /// kept for every set of tensors, ranked by their cost with that of every
    /// shared subexpression split among the places that can compute it
    Beam,
    /// Every tree except those that cannot be part of an optimum
    Dominant,
    /// Every tree
    All
  };
  /// How the two parents of a child are combined
  enum class Crossover {
    /// The factorization of every term is taken from either parent
    Uniform,
    /// Terms whose largest shared subexpression in the second parent is the
    /// same take their factorizations from the same parent
    Linked
  };
  /// What the local search tries
  enum class LocalSearchMoves {
    /// Each term in turn takes the best candidate given the others
    Terms,
    /// A shared subexpression is switched on or off in all terms at once
    Shared,
    Both
  };
  /// The optimizers whose results the search starts from
  struct InitialStates {
    SEQUANT_DESIGNATED_INIT_ONLY;
    /// one term after the other (cheap)
    bool sequential = true;
    bool coordinate_descent = true;
    bool progressive_freeze = true;
  };
  Candidates candidates = Candidates::Dominant;
  /// Separate shared subtrees per tree (Candidates::Blocks)
  std::size_t max_blocks = 2;
  /// Subtrees kept per set of tensors (Candidates::Beam)
  std::size_t beam_width = 16;
  /// Maximum number of factorizations of a set of tensors of one term (0: no
  /// limit). Candidates::Dominant and Candidates::All throw if there are more,
  /// the others keep the best. The default admits all trees of 9 tensors that
  /// all share indices with each other.
  std::size_t max_candidates_per_term = 2'100'000;
  /// Maximum number of candidates of all terms together (0: no limit); the
  /// optimization throws if there are more
  std::size_t max_candidates_total = 20'000'000;
  /// Number of states in the population
  std::size_t population = 20;
  /// Number of generations
  std::size_t generations = 50;
  /// New states per state of the population in every generation
  std::size_t reproduction = 2;
  /// With GlobalOptimizationOptions::factor_moves: the probability in percent
  /// with which a mutation also looks for a new factorization of one sum, as
  /// that sum is in the mutated state, and selects it
  double discovery = 20;
  /// A heuristic for discovery: the probability in percent with which it picks
  /// among the factorizations that build on something factored, if there are
  /// any, instead of among all
  double discovery_bias = 75;
  /// Mutation probability of a child in percent in the first generation; it
  /// decreases linearly to min_mutation (or stays, if that is larger)
  double mutation = 50;
  /// Share of the next population in percent that is not taken from the best
  double exchange = 20;
  /// Mutation probability in the last generation in percent
  double min_mutation = 10;
  /// A parent is the best of this many random members (1: any member)
  std::size_t tournament = 3;
  Crossover crossover = Crossover::Linked;
  /// Mean number of changes a mutation makes (0: two, or one per thousand
  /// terms if that is more)
  std::size_t genes_per_mutation = 0;
  /// Share of the changes in percent that switch a shared subexpression in all
  /// terms that can compute it, instead of changing a single term
  double block_mutation = 50;
  /// Probability in percent that a child is improved by a local search. The
  /// best state gets one in any case
  double local_search = 0;
  LocalSearchMoves local_search_moves = LocalSearchMoves::Both;
  /// After this many generations without improvement the search restarts, or
  /// stops if there are no restarts left (0: never)
  std::size_t patience = 20;
  /// Number of restarts: the best quarter of the population is kept and the
  /// rest renewed
  std::size_t restarts = 2;
  InitialStates initial_states = {};
  /// Wall-clock limit in seconds of the evolution and the local search, after
  /// which the best state so far is taken. The setup of the candidates and
  /// initial states and the polish are not cut short. A run that hits it is
  /// not reproducible.
  std::optional<double> time_limit = {};
  /// Whether the result is finished off by a coordinate descent
  bool polish = true;
  /// Seed of the random number generator. Random if not set; the seed that was
  /// used is part of the report, so that a run can be reproduced.
  std::optional<std::uint64_t> seed = {};
};

/// The available global optimization methods
using GlobalMethod =
    std::variant<CoordinateDescent, ProgressiveFreeze, Genetic>;

/// \brief Another way to write some of the summands of a sum, e.g. with a
/// common factor taken out
struct SumAlternative {
  /// Positions of the summands that are replaced; each of them must be a
  /// product
  std::vector<std::size_t> summands;
  /// The product that replaces them, or a sum of products. These may have
  /// sums as factors: their summands are optimized like all other ones
  ExprPtr replacement;
};

/// Proposes alternatives for the summands of \p sum, whose external indices are
/// \p externals. Not every summand is a product (it may be e.g. a bare tensor
/// or a constant), and only products can be replaced. The alternatives may
/// overlap; the optimization selects those that lower the total cost, no two of
/// them for the same summand. It is called for every sum, including those
/// inside the replacements it returned (so these must be smaller than what they
/// replace).
using SumRewriter = std::function<std::vector<SumAlternative>(
    const ExprPtr& sum, const IndexSet& externals)>;

/// \brief What a running global optimization reports, see ProgressMonitoring
struct GlobalOptimizationProgress {
  /// What the search is doing
  enum class Stage {
    /// reading the expressions
    Setup,
    /// optimizing one term after the other
    Sequential,
    /// re-factorizing single terms (CoordinateDescent)
    Terms,
    /// trying the alternatives, e.g. of fusion
    Alternatives,
    /// taking factors out of one sum at a time
    FactorMoves,
    /// replacing tables of contractions by fewer
    TableMoves,
    /// taking a factor out of several sums at once
    JointFactorMoves,
    /// selecting one alternative in place of others, and factoring anew what
    /// that changes
    SwitchMoves,
    BlockMoves,
    ReleaseMoves,
    /// fixing one term after the other (ProgressiveFreeze)
    Freeze,
    /// enumerating the candidates of every term (Genetic)
    Candidates,
    /// breeding a generation (Genetic)
    Evolution,
    /// running factorize(), see GlobalOptimizationOptions::factorize_start
    Factorize,
    /// the last report of a run
    Done
  };
  Stage stage = Stage::Setup;
  /// The sweep (CoordinateDescent) or generation (Genetic), from 1; 0 before
  /// the first
  std::size_t round = 0;
  /// The steps of the stage that are done and how many there are (0: unknown)
  std::size_t done = 0, total = 0;
  /// The cost of the best complete state seen so far, in the units of
  /// GlobalOptimizationReport::cost_global; unset while there is none
  std::optional<sequant::intmax_t> cost;
  /// Since the start of the run
  double seconds = 0;
  /// The run that reports, from 0, see Restarts. With restarts, the cost above
  /// is the lowest that any run has reported
  std::size_t run = 0;
};

std::string_view to_string(GlobalOptimizationProgress::Stage stage);

/// \brief Lets the caller follow a long-running global optimization.
///
/// \c report is called on the optimizing thread between two steps of the
/// search, the first time at the start and then whenever \c interval has passed
/// since the last call, and once more at the end. A single long step, e.g. the
/// candidates of one huge term, delays the next call. It does not change the
/// result; what it throws aborts the optimization. With factorize_start there
/// are two runs, each with its own cost and time, and which output is returned
/// is decided by another measure than the reported cost.
struct ProgressMonitoring {
  std::function<void(const GlobalOptimizationProgress&)> report = {};
  /// In seconds; 0 reports every step
  double interval = 60;
};

/// \brief Further searches from other starting points, of which the cheapest
/// result is taken
///
/// The first run searches the input as it is. Every further one searches it
/// with the summands of every sum in a random order, which makes it break ties
/// and hence go another way, and seeds the annealing and Genetic anew. The runs
/// are independent of each other, hence done in parallel.
struct Restarts {
  SEQUANT_DESIGNATED_INIT_ONLY;
  /// Number of runs besides the first
  std::size_t count = 0;
  /// Seed of the orders and of the seeds of the further runs. The same seed,
  /// with that of the method or acceptance (see
  /// GlobalOptimizationReport::seed), reproduces the result
  std::uint64_t seed = 0;
  /// Number of runs at a time, each of which needs the memory of a whole
  /// optimization; 0: sequant::num_threads(). The result does not depend on it.
  /// It does not bound the threads that factorize() starts inside every run for
  /// GlobalOptimizationOptions::rebuild_moves
  std::size_t threads = 0;
};

/// \brief Options of the joint optimization of several expressions.
///
/// Set OptimizeOptions::global to jointly optimize the factorization of the
/// summands of all expressions passed to optimize(), such that the total cost
/// of the distinct subexpressions -- i.e. what remains after common
/// subexpression elimination across all summands of all expressions -- is
/// minimal. Sums nested in products stay sums (their summands take part as
/// terms of their own), nested products are flattened. Terms with fewer than
/// two tensors are left untouched; the single contraction of a product of two
/// tensors can be shared like any other.
///
/// The objective function must be additive (see ObjectiveProperties), and
/// OptimizeOptions::term_batch_axes, OptimizeOptions::pinned and
/// OptimizeOptions::recording must be null.
struct GlobalOptimizationOptions {
  SEQUANT_DESIGNATED_INIT_ONLY;
  GlobalMethod method = CoordinateDescent{};
  /// Searches from further starting points. OptimizeOptions::idx_to_extent,
  /// rewrite_sum and the volatility predicate are then called from several
  /// threads at a time
  Restarts restarts = {};
  /// Which moves are kept: re-factorizations of terms, block moves and
  /// alternative moves. The evolution of Genetic has its own selection; this
  /// applies to the optimizers that provide its initial states and to its
  /// polish
  Acceptance acceptance = StrictAcceptance{};
  /// Whether a subexpression that several terms have in common is computed
  /// once, i.e. is free for all but the first term (what a subsequent common
  /// subexpression elimination achieves). If false, the terms are independent
  /// of each other: the objective is the sum of the costs of the terms. Useful
  /// for code without common subexpression elimination, e.g. to decide whether
  /// terms are fused.
  bool share_subexpressions = true;
  /// Whether summands of a sum may be fused, `F R1 + F R2 -> F (R1 + R2)`.
  /// The common factors are proposed by fusion_candidates(), irrespective of
  /// the order the summands are contracted in, so that selecting one re-orders
  /// the contractions such that the factor comes last. It is kept only if the
  /// total cost decreases: the sum is paid for (see OptimizeOptions::roofline)
  /// and a fused term cannot use what other terms compute of the terms it
  /// replaces.
  /// The search first settles the sums of one tensor in different index
  /// orders, then opens up all other candidates.
  bool fuse = false;
  /// Whether, with fuse, the search also takes factors out of the summands as
  /// they then are, including what has been factored already (see
  /// acceptance). CoordinateDescent tries this in every sweep,
  /// ProgressiveFreeze in every round of its alternatives, Genetic in its
  /// polish only
  bool factor_moves = true;
  /// A heuristic for the order of factor_moves: proposals that build on
  /// something factored are tried first, those that involve nothing factored
  /// only once the search has settled without them. If unset, all are tried
  /// right away. Annealing disregards it at times, see Annealing::exploration
  bool factored_first = true;
  /// With fuse, whether the search also writes the contractions that the
  /// summands of a result are made of as fewer contractions of sums with sums,
  /// where they are linearly dependent (see factorize() and
  /// FactorizationOptions::recombine). CoordinateDescent and ProgressiveFreeze
  /// try this once their other moves have settled, and at random while
  /// annealing; Genetic in its polish only
  bool table_moves = true;
  /// With fuse, whether the search also writes the summands of the input of a
  /// result anew, factorizing and recombining them from scratch in one round of
  /// factorize(), and takes that where it pays. This gives up at once what many
  /// moves have built, which these do not undo one by one. It is tried when
  /// table_moves are, and takes much longer than these
  bool rebuild_moves = true;
  /// The moves that try very many combinations for whole sums are restricted
  /// to sums with at most this many summands: rebuild_moves, table_moves other
  /// than of the current summands in one grouping and order, switching from
  /// some factorizations to others, and factoring anew after a rejected joint
  /// factor move. Their time and memory grow faster than the sum does. A hot
  /// annealing sweep tries them on larger sums too, the more rarely the larger
  /// these are. Empty: no limit
  std::optional<std::size_t> max_summands_for_costly_moves = 256;
  /// With fuse, whether the results are optimized a second time starting from
  /// what factorize() makes of them, keeping the cheapest of the two outputs
  /// and factorize()'s own by the cost of the exported code. The search does
  /// not find all that factorize() does and vice versa. Off by default, as
  /// factorize() takes much longer and more memory than the rest on large
  /// expressions (minutes and gigabytes for a few thousand terms). Applies to
  /// optimize_result() of several ResultExpr. Input that factorize() does not
  /// support is optimized without it. The outputs are compared by the cost of
  /// the exported code with the DenseFLOPs objective, share_subexpressions and
  /// no volatile leaves, else the two searches by what they charge. Limits of
  /// the method, e.g. Genetic::time_limit, apply to each of the two runs
  bool factorize_start = false;
  /// FactorizationOptions::groupings of the factorize() run of
  /// factorize_start. More can pay a lot for results with many dependent
  /// contractions, at a run time of factorize() that grows with it
  std::size_t factorize_start_groupings = 4;
  /// A source of further alternatives for the summands of every sum, which the
  /// method decides about as it does about fusion (see SumRewriter, and fuse,
  /// which is one built-in source). The result is expressed with the
  /// replacements that are selected.
  SumRewriter rewrite_sum = {};
  /// Reports how the search is getting on
  ProgressMonitoring progress = {};
};

/// The costs are exact, in units of the objective function.
struct GlobalOptimizationReport {
  /// Seed of the random number generator (0 if none was used): that of the
  /// genetic method, else that of the annealing
  std::uint64_t seed = 0;
  /// With Restarts, the cost_global of every run of the search, and the one
  /// that the rest of this report is of (but for seed, which is that of the
  /// first run). With from_factorize, cost_global can be lower than any of
  /// them: that of factorize()'s own output
  std::vector<sequant::intmax_t> restart_costs = {};
  std::size_t best_restart = 0;
  /// Total number of summands considered
  std::size_t n_terms = 0;
  /// Summands that were (re-)factorized (products of >= 3 factors)
  std::size_t n_refactored = 0;
  /// Number of sweeps performed (including the final one without changes)
  std::size_t iterations = 0;
  /// Number of term re-factorizations that changed the chosen tree
  std::size_t n_changed = 0;
  /// Number of candidate factorizations of the genetic algorithm and of the
  /// generations it ran
  std::size_t n_candidates = 0;
  std::size_t generations = 0;
  /// Number of alternatives that mutations of the genetic algorithm found
  /// and added, see Genetic::discovery
  std::size_t n_discovered = 0;
  /// Number of accepted block moves (included in n_changed)
  std::size_t n_block_moves = 0;
  /// Number of release moves of CoordinateDescent that were kept
  std::size_t n_release_moves = 0;
  /// Number of table moves that were kept, see
  /// GlobalOptimizationOptions::table_moves (included in n_fusion_moves)
  std::size_t n_table_moves = 0;
  /// Number of these that GlobalOptimizationOptions::rebuild_moves made
  std::size_t n_rebuild_moves = 0;
  /// Whether the output is the one that started from factorize(), see
  /// GlobalOptimizationOptions::factorize_start
  bool from_factorize = false;
  /// Number of alternatives (see GlobalOptimizationOptions::fuse and
  /// rewrite_sum) that the result uses and the number of times one was
  /// selected or given up (included in n_changed)
  std::size_t n_fused_groups = 0;
  std::size_t n_fusion_moves = 0;
  /// The baselines: what the terms cost if each is optimized on its own,
  /// without and with computing what they then have in common only once. As
  /// all costs here, they cover the terms that there is something to choose
  /// for, not those left untouched
  sequant::intmax_t cost_single_term = 0;
  sequant::intmax_t cost_single_term_cse = 0;
  /// Cost of all distinct subexpressions after the first pass, in which the
  /// terms are optimized one after the other, each against the subexpressions
  /// the previous ones compute (what sequential optimization achieves)
  sequant::intmax_t cost_standalone = 0;
  /// The same after the global optimization
  sequant::intmax_t cost_global = 0;
  /// Stage-1 diagnostics: subnetworks that occur in >= 2 terms, how many of
  /// them were factorized in more than one way, and the cost of the distinct
  /// factorizations vs. one (the cheapest) factorization per subnetwork
  std::size_t n_shared_nets = 0;
  std::size_t n_shared_nets_split = 0;
  sequant::intmax_t cost_split_distinct = 0;
  sequant::intmax_t cost_split_best = 0;
};

}  // namespace sequant::opt

#endif  // SEQUANT_CORE_OPTIMIZE_GLOBAL_OPTIONS_HPP
