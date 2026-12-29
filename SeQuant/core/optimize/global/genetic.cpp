#include <SeQuant/core/optimize/global/candidates.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/macros.hpp>

#include <chrono>
#include <limits>
#include <numeric>

namespace sequant::opt::detail::global {

namespace {

/// One candidate per term, followed by one flag per alternative (1: selected)
using Genome = std::vector<std::uint32_t>;

struct Individual {
  Genome genes;
  cost_t cost = 0;
  /// Alternatives that mutation found for it, which are not added yet
  std::vector<Discovery> found = {};
};

bool by_cost(const Individual& a, const Individual& b) {
  return a.cost < b.cost;
}

/// The cost of a state, kept up to date while the factorizations of single
/// terms are exchanged: what the private parts cost, every shared
/// subexpression that is used at least once, and the additions of those that
/// are used more often (see Uses)
class Tally {
 public:
  Tally(const SharedTable& table, const Structure& s)
      : table_(table), s_(s), count_(table.size(), 0) {}

  void clear() {
    std::ranges::fill(count_, 0);
    uses_.clear();
    total_ = 0;
  }

  /// \p c is the factorization of a summand of the sum of entry \p sum of the
  /// sum charges
  void add(const Candidate& c, std::size_t sum) {
    grow();
    total_ += c.priv;
    for (const auto id : c.shared)
      if (count_[id]++ == 0) {
        total_ += table_.cost(id);
        for (const auto child : table_.children(id))
          if (child != SharedTable::none) uses_.operand(child, true);
      }
    for (const auto id : c.operands) uses_.operand(id, true);
    if (c.root != SharedTable::none)
      uses_.summand(c.root, s_.sum_charges[sum], sum, true);
  }

  void remove(const Candidate& c, std::size_t sum) {
    total_ -= c.priv;
    for (const auto id : c.shared)
      if (--count_[id] == 0) {
        total_ -= table_.cost(id);
        for (const auto child : table_.children(id))
          if (child != SharedTable::none) uses_.operand(child, false);
      }
    for (const auto id : c.operands) uses_.operand(id, false);
    if (c.root != SharedTable::none)
      uses_.summand(c.root, s_.sum_charges[sum], sum, false);
  }

  /// What adding \p c would add to the total
  cost_t marginal(const Candidate& c, std::size_t sum) {
    const cost_t before = total();
    add(c, sum);
    const cost_t result = total() - before;
    remove(c, sum);
    return result;
  }

  bool used(std::uint32_t id) const {
    return id < count_.size() && count_[id] != 0;
  }
  cost_t total() const { return total_ + uses_.total(); }

 private:
  void grow() {
    if (count_.size() < table_.size()) count_.resize(table_.size(), 0);
  }

  const SharedTable& table_;
  const Structure& s_;
  std::vector<std::uint32_t> count_;
  Uses uses_;
  cost_t total_ = 0;
};

bool contains(const Candidate& c, std::uint32_t id) {
  return std::ranges::binary_search(c.shared, id);
}

// Genetic algorithm after A. Engels-Putzka and M. Hanrath, J. Chem. Phys.
// 134, 124106 (2011), doi:10.1063/1.3561739, Sec. III D. A state picks one
// of the candidate factorizations of every term. An alternative (e.g. fusion
// of some terms) is one more gene: whether it is selected. Terms that are not
// part of the result then do not take part in the cost.
class Evolution {
 public:
  Evolution(SearchState& state, const Genetic& method, std::mt19937_64& rng)
      : state_(state),
        method_(method),
        rng_(rng),
        s_(state.structure()),
        start_(std::chrono::steady_clock::now()),
        tally_(table_, s_) {
    reset();
  }

  /// Takes up the terms and alternatives of the structure
  void reset() {
    terms_.clear();
    cands_.clear();
    own_.clear();
    nets_.clear();
    own_nets_.clear();
    users_.clear();
    table_ = {};
    tally_.clear();
    // Terms that can take part: the active ones and those that an alternative
    // activates
    for (std::size_t ti = 0; ti < s_.terms.size(); ++ti)
      if (s_.terms[ti].flat || s_.terms[ti].flat_saved) terms_.push_back(ti);
    n_ = terms_.size();
    n_alt_ = s_.alternatives.size();
    position_.assign(s_.terms.size(), n_);
    for (std::size_t k = 0; k < n_; ++k) position_[terms_[k]] = k;
    cands_.resize(s_.terms.size());
    own_.assign(s_.terms.size(), 0);
    add_initial_candidates();
  }

  /// The states that the chosen optimizers provide. The state of \p state_ on
  /// entry must be that of the sequential optimization
  void find_initial_states() {
    if (method_.initial_states.sequential) initial_.push_back(snapshot());
    if (method_.initial_states.coordinate_descent) {
      state_.save_as_best();
      coordinate_descent(state_, CoordinateDescent{});
      state_.restore_best();
      state_.reclaim();
      initial_.push_back(snapshot());
    }
    if (method_.initial_states.progressive_freeze) {
      // the best state of the freezing itself, not the one it ends in (which
      // annealing may have left uphill)
      state_.forget_best();
      progressive_freeze(state_, ProgressiveFreeze{});
      state_.restore_best();
      state_.reclaim();
      initial_.push_back(snapshot());
    }
    std::stable_sort(initial_.begin(), initial_.end(), by_cost);
  }

  /// Evolves the population. \returns the best state
  Individual run() {
    Individual best = initial_.front();
    if (n_ == 0) return best;
    std::vector<Individual> population = initial_population();
    std::size_t stall = 0, restarts = method_.restarts;
    for (std::size_t gen = 0; gen < method_.generations && !out_of_time();
         ++gen) {
      state_.round(++state_.report().generations);
      state_.stage(Monitor::Stage::Evolution,
                   method_.reproduction * population.size());
      std::vector<Individual> all = population;
      breed(population, mutation_rate(gen), all);
      if (std::ranges::any_of(all, [](const Individual& individual) {
            return !individual.found.empty();
          }))
        take_up(all, population, best);
      population = select(std::move(all));
      state_.found_cost(population.front().cost);
      if (population.front().cost < best.cost) {
        best = population.front();
        stall = 0;
      } else if (method_.patience && ++stall >= method_.patience) {
        if (restarts == 0) break;
        --restarts;
        stall = 0;
        restart(population);
      }
    }
    if (by_cost(population.front(), best)) best = population.front();
    // finish the best state off
    local_search(best.genes);
    return make(std::move(best.genes));
  }

  /// Adds what mutation has found, which changes the genes there are, and
  /// carries \p all, \p population and \p best over to the new ones
  void take_up(std::vector<Individual>& all,
               std::vector<Individual>& population, Individual& best) {
    struct Snapshot {
      std::vector<char> selected;
      std::vector<std::pair<ExprPtr, std::vector<SubnetPool::Entry>>> terms;
    };
    const auto save = [&](const Individual& individual) {
      apply(individual.genes);
      Snapshot result;
      for (std::size_t a = 0; a < n_alt_; ++a)
        result.selected.push_back(individual.genes[n_ + a] != 0);
      for (const Term& t : s_.terms)
        result.terms.emplace_back(t.result, t.nodes);
      return result;
    };
    const auto restore = [&](const Snapshot& snapshot) {
      const auto selected = [&](std::size_t a) {
        return a < snapshot.selected.size() && snapshot.selected[a] != 0;
      };
      for (std::size_t ti = 0; ti < s_.terms.size(); ++ti) {
        Term& t = s_.terms[ti];
        set_active(t, is_live(t, selected));
        if (ti < snapshot.terms.size())
          std::tie(t.result, t.nodes) = snapshot.terms[ti];
      }
    };
    std::vector<Snapshot> saved;
    saved.reserve(all.size() + 2);
    for (const Individual& individual : all) saved.push_back(save(individual));
    saved.push_back(save(best));
    saved.push_back(save(initial_.front()));

    state_.reclaim();
    const std::size_t n_before = s_.alternatives.size();
    std::vector<std::vector<std::size_t>> wanted(all.size());
    for (std::size_t i = 0; i < all.size(); ++i)
      for (const Discovery& found : all[i].found)
        wanted[i].push_back(state_.adopt(found));
    state_.report().n_discovered += s_.alternatives.size() - n_before;
    reset();

    const auto carried = [&](const Snapshot& snapshot) {
      restore(snapshot);
      return this->snapshot();
    };
    best = carried(saved[all.size()]);
    initial_ = {carried(saved[all.size() + 1])};
    for (std::size_t i = 0; i < all.size(); ++i) {
      all[i] = carried(saved[i]);
      if (wanted[i].empty()) continue;
      Genome g = all[i].genes;
      count(g);
      for (const std::size_t a : wanted[i])
        if (!g[n_ + a]) toggle(g, a);
      local_search(g);
      all[i] = make(std::move(g));
    }
    // the parents are the first of all
    std::copy_n(all.begin(), population.size(), population.begin());
  }

  /// Sets the terms to the state \p genes
  void apply(const Genome& genes) {
    const auto selected = [&](std::size_t a) { return genes[n_ + a] != 0; };
    for (std::size_t ti = 0; ti < s_.terms.size(); ++ti) {
      Term& t = s_.terms[ti];
      set_active(t, is_live(t, selected));
      const std::size_t k = position_[ti];
      if (k == n_ || !t.active) continue;
      const Candidate& c = cands_[ti][genes[k]];
      if (c.result) {
        t.result = c.result;
        t.nodes = c.nodes;
      } else {
        const TermLattice lattice = state_.lattice(t);
        materialize(t, c.sequence, lattice, state_.pool());
      }
    }
  }

  /// The number of terms whose factorization in \p genes differs from that of
  /// the best initial state
  std::size_t n_changed(const Genome& genes) const {
    std::size_t result = 0;
    for (std::size_t k = 0; k < n_; ++k)
      if (in_state(genes, k) && genes[k] != initial_.front().genes[k]) ++result;
    return result;
  }

 private:
  /// The shared subnetworks for term \p ti
  const SharedNets& nets_of(std::size_t ti) const {
    return state_.share() ? nets_ : own_nets_[ti];
  }
  std::optional<std::size_t> own_term(std::size_t ti) const {
    if (state_.share()) return std::nullopt;
    return ti;
  }

  /// Makes the shared subexpressions of \p c known to the moves of term \p k
  void index_candidate(std::size_t k, const Candidate& c) {
    if (users_.size() < table_.size()) users_.resize(table_.size());
    for (const auto id : c.shared) {
      auto& v = users_[id];
      const auto pos = std::ranges::lower_bound(v, k);
      if (pos == v.end() || *pos != k)
        v.insert(pos, static_cast<std::uint32_t>(k));
    }
  }

  /// Adds the factorization of \p t to the candidates of term \p k unless an
  /// interchangeable one is there already. \returns its position
  std::uint32_t add_candidate(std::size_t k, const Term& t) {
    Candidate c =
        candidate_of(t.nodes, nets_of(terms_[k]), own_term(terms_[k]), table_);
    c.result = t.result;
    c.nodes = t.nodes;
    auto& v = cands_[terms_[k]];
    for (std::size_t i = 0; i < v.size(); ++i)
      if (v[i].priv == c.priv && v[i].shared == c.shared &&
          v[i].root == c.root && v[i].operands == c.operands) {
        // the tree of the optimizer breaks ties of the cost by the memory it
        // takes, unlike an enumerated one
        if (!v[i].result) {
          v[i].result = std::move(c.result);
          v[i].nodes = std::move(c.nodes);
        }
        return static_cast<std::uint32_t>(i);
      }
    index_candidate(k, c);
    v.push_back(std::move(c));
    return static_cast<std::uint32_t>(v.size() - 1);
  }

  /// Candidates: those of the chosen space and the optimum of the term on its
  /// own
  void add_initial_candidates() {
    state_.pool().available.clear();
    std::vector<TermLattice> lattices;
    lattices.reserve(n_);
    std::vector<Term> bases;
    bases.reserve(n_);
    state_.stage(Monitor::Stage::Candidates, terms_.size());
    for (std::size_t ti : terms_) {
      state_.progress(/*complete=*/false);
      Term base = s_.terms[ti];
      if (!base.flat) base.flat = base.flat_saved;
      lattices.push_back(state_.lattice(base));
      s_.terms[ti].dp_context = base.dp_context;
      bases.push_back(std::move(base));
    }
    if (state_.share()) {
      std::vector<const TermLattice*> all;
      for (const TermLattice& l : lattices) all.push_back(&l);
      nets_ = find_shared_places(all);
    } else {
      own_nets_.resize(s_.terms.size());
      for (std::size_t k = 0; k < n_; ++k)
        own_nets_[terms_[k]] = find_shared_places({&lattices[k]});
    }
    std::size_t total = 0;
    state_.stage(Monitor::Stage::Candidates, n_);
    for (std::size_t k = 0; k < n_; ++k) {
      state_.progress(/*complete=*/false);
      const std::size_t ti = terms_[k];
      Term& base = bases[k];
      cands_[ti] = enumerate_candidates(lattices[k], nets_of(ti), own_term(ti),
                                        state_.pool(), table_, method_);
      lattices[k] = {};
      for (const Candidate& c : cands_[ti]) index_candidate(k, c);
      state_.optimize_term(base);
      own_[ti] = add_candidate(k, base);
      total += cands_[ti].size();
      if (method_.max_candidates_total &&
          total > method_.max_candidates_total) {
        // what mutations have found must not make the run fail: finish this
        // setup and discover nothing more
        if (state_.report().n_discovered > 0) {
          discovery_closed_ = true;
          continue;
        }
        throw Exception(
            "optimize: more than max_candidates_total = " +
            std::to_string(method_.max_candidates_total) +
            " factorizations of all terms; choose a smaller candidate space "
            "(Beam or Blocks) or raise the limit");
      }
    }
    state_.report().n_candidates = total;
    // the optimizers that provide the initial states need what is available,
    // which the optimizations above did not touch
    state_.reclaim();
  }

  /// The state of the terms as they are
  Individual snapshot() {
    Genome g(n_ + n_alt_, 0);
    for (std::size_t a = 0; a < n_alt_; ++a)
      g[n_ + a] = state_.selected(a) ? 1 : 0;
    for (std::size_t k = 0; k < n_; ++k)
      g[k] = in_state(g, k) ? add_candidate(k, s_.terms[terms_[k]])
                            : own_[terms_[k]];
    return make(std::move(g));
  }

  bool in_state(const Genome& g, std::size_t k) const {
    return is_live(s_.terms[terms_[k]],
                   [&](std::size_t a) { return g[n_ + a] != 0; });
  }

  /// Gives up the alternatives of \p g that conflict with one before them and
  /// those inside an alternative that is not selected, so that states that mean
  /// the same are equal
  void normalize(Genome& g) const {
    for (std::size_t a = 0; a < n_alt_; ++a)
      if (g[n_ + a])
        for (std::size_t other : s_.alternatives[a].conflicts)
          if (other > a) g[n_ + other] = 0;
    // the needs of a replacement include all it is inside of
    for (std::size_t a = n_alt_; a-- > 0;)
      if (g[n_ + a] && !is_live(s_.terms[s_.alternatives[a].replacement],
                                [&](std::size_t b) { return g[n_ + b] != 0; }))
        g[n_ + a] = 0;
  }

  /// Selects alternative \p a in \p g (giving up those in conflict with it) or
  /// gives it up, keeping the tally
  void toggle(Genome& g, std::size_t a) {
    std::vector<std::size_t> flips{a};
    if (!g[n_ + a])
      for (std::size_t other : s_.alternatives[a].conflicts)
        if (g[n_ + other]) flips.push_back(other);
    std::vector<std::size_t> affected;
    for (std::size_t f : flips)
      for (std::size_t ti : s_.alternatives[f].affects)
        if (position_[ti] != n_) affected.push_back(position_[ti]);
    sort_unique(affected);
    for (std::size_t k : affected)
      if (in_state(g, k)) tally_.remove(candidate(g, k), site(k));
    for (std::size_t f : flips) g[n_ + f] = 1 - g[n_ + f];
    for (std::size_t k : affected)
      if (in_state(g, k)) tally_.add(candidate(g, k), site(k));
  }

  /// The entry of the sum charges of term \p k
  std::size_t site(std::size_t k) const { return s_.terms[terms_[k]].site; }

  const Candidate& candidate(const Genome& g, std::size_t k) const {
    return cands_[terms_[k]][g[k]];
  }

  /// Sets the tally to the cost of \p g
  void count(const Genome& g) {
    tally_.clear();
    for (std::size_t k = 0; k < n_; ++k)
      if (in_state(g, k)) tally_.add(candidate(g, k), site(k));
  }

  Individual make(Genome g) {
    normalize(g);
    // states that differ only in the genes of unselected terms are the same;
    // a term that gets selected starts from its own optimum
    for (std::size_t k = 0; k < n_; ++k)
      if (!in_state(g, k)) g[k] = own_[terms_[k]];
    count(g);
    const cost_t sums = charge_sums(
        s_, [&](std::size_t a) { return g[n_ + a] != 0; }, state_.share());
    const cost_t total = tally_.total() + sums;
    return {std::move(g), total};
  }

  std::size_t pick(std::size_t bound) {
    return std::uniform_int_distribution<std::size_t>(0, bound - 1)(rng_);
  }

  bool coin(double probability) {
    return std::uniform_real_distribution<double>(0.0, 1.0)(rng_) < probability;
  }

  bool out_of_time() const {
    return method_.time_limit && std::chrono::duration<double>(
                                     std::chrono::steady_clock::now() - start_)
                                         .count() >= *method_.time_limit;
  }

  double mutation_rate(std::size_t gen) const {
    const double first = method_.mutation / 100.0;
    const double last = std::min(first, method_.min_mutation / 100.0);
    if (method_.generations <= 1) return first;
    return last + (first - last) *
                      (1.0 - static_cast<double>(gen) /
                                 static_cast<double>(method_.generations - 1));
  }

  // The moves below change a state whose cost the tally holds

  /// Gives term \p k the candidate \p ci
  void set(Genome& g, std::size_t k, std::uint32_t ci) {
    if (!in_state(g, k)) {
      g[k] = ci;
      return;
    }
    tally_.remove(candidate(g, k), site(k));
    g[k] = ci;
    tally_.add(candidate(g, k), site(k));
  }

  /// Gives term \p k the cheapest candidate, given what the others compute, of
  /// those that \p admit accepts. \returns whether that changed it
  template <typename Admit>
  bool best_response(Genome& g, std::size_t k, Admit&& admit) {
    const auto& v = cands_[terms_[k]];
    tally_.remove(v[g[k]], site(k));
    std::uint32_t best = g[k];
    std::optional<cost_t> best_cost;
    if (admit(v[best])) best_cost = tally_.marginal(v[best], site(k));
    for (std::uint32_t i = 0; i < v.size(); ++i) {
      if (!admit(v[i])) continue;
      const cost_t cost = tally_.marginal(v[i], site(k));
      if (!best_cost || cost < *best_cost) {
        best = i;
        best_cost = cost;
      }
    }
    const bool changed = best != g[k];
    g[k] = best;
    tally_.add(v[best], site(k));
    return changed;
  }

  bool best_response(Genome& g, std::size_t k) {
    return best_response(g, k, [](const Candidate&) { return true; });
  }

  /// Adds the best factorization of term \p k given what the others compute to
  /// its candidates and selects it. Only needed if the candidates are not all
  /// that matter
  void optimize_gene(Genome& g, std::size_t k) {
    auto& available = state_.pool().available;
    available.clear();
    if (in_state(g, k)) tally_.remove(candidate(g, k), site(k));
    for (const Candidate& c : cands_[terms_[k]])
      for (const auto id : c.shared)
        if (tally_.used(id)) available.insert(table_.key(id));
    Term t = s_.terms[terms_[k]];
    if (!t.flat) t.flat = t.flat_saved;
    state_.optimize_term(t);
    available.clear();
    g[k] = add_candidate(k, t);
    if (in_state(g, k)) tally_.add(candidate(g, k), site(k));
  }

  /// Switches all terms that can compute the shared subexpression \p id to
  /// (\p on) or away from it. \returns the genes that were changed
  std::vector<std::pair<std::uint32_t, std::uint32_t>> switch_block(
      Genome& g, std::uint32_t id, bool on) {
    std::vector<std::pair<std::uint32_t, std::uint32_t>> old;
    for (const std::uint32_t k : users_[id]) {
      if (!in_state(g, k) || contains(candidate(g, k), id) == on) continue;
      const std::uint32_t before = g[k];
      if (best_response(
              g, k, [&](const Candidate& c) { return contains(c, id) == on; }))
        old.emplace_back(k, before);
    }
    return old;
  }

  /// A shared subexpression that one of the candidates of a random term
  /// computes
  std::optional<std::uint32_t> random_block() {
    const auto& v = cands_[terms_[pick(n_)]];
    const Candidate& c = v[pick(v.size())];
    if (c.shared.empty()) return std::nullopt;
    return c.shared[pick(c.shared.size())];
  }

  /// The expected number of changes of a mutation
  double mutation_strength() const {
    return method_.genes_per_mutation
               ? static_cast<double>(method_.genes_per_mutation)
               : std::max(2.0, static_cast<double>(n_) / 1000.0);
  }

  /// \param found if not null, gets what discovery finds
  void mutate(Genome& g, std::vector<Discovery>* found = nullptr) {
    const double mean = mutation_strength();
    const std::size_t n_events =
        1 +
        (mean > 1 ? std::poisson_distribution<std::size_t>(mean - 1)(rng_) : 0);
    const bool complete = method_.candidates == Genetic::Candidates::All ||
                          method_.candidates == Genetic::Candidates::Dominant;
    for (std::size_t e = 0; e < n_events; ++e) {
      if (coin(method_.block_mutation / 100.0)) {
        if (const auto id = random_block()) {
          switch_block(g, *id, coin(0.75));
          continue;
        }
      }
      const std::size_t k = pick(n_ + n_alt_);
      if (k >= n_) {
        toggle(g, k - n_);
      } else if (coin(0.5)) {
        set(g, k, static_cast<std::uint32_t>(pick(cands_[terms_[k]].size())));
      } else if (complete || coin(0.5)) {
        if (in_state(g, k)) best_response(g, k);
      } else {
        optimize_gene(g, k);
      }
    }
    if (found && !discovery_closed_ && allows_factor_moves(state_.options()) &&
        coin(method_.discovery / 100.0))
      discover(g, *found);
  }

  /// Looks for a new alternative for a sum of the state \p g
  void discover(const Genome& g, std::vector<Discovery>& found) {
    const auto selected = [&](std::size_t a) { return g[n_ + a] != 0; };
    for (Term& t : s_.terms) set_active(t, is_live(t, selected));
    if (auto discovery = state_.discover(rng_, method_.discovery_bias / 100.0))
      found.push_back(std::move(*discovery));
  }

  /// Improves \p g until no move of the chosen kinds helps (or time runs out)
  void local_search(Genome& g) {
    using Moves = Genetic::LocalSearchMoves;
    count(g);
    std::vector<std::uint32_t> order;
    for (int pass = 0; pass < 3 && !out_of_time(); ++pass) {
      const cost_t before = tally_.total();
      if (method_.local_search_moves != Moves::Shared) {
        order.resize(n_);
        std::iota(order.begin(), order.end(), std::uint32_t{0});
        std::ranges::shuffle(order, rng_);
        for (const auto k : order)
          if (in_state(g, k)) best_response(g, k);
      }
      if (method_.local_search_moves != Moves::Terms) {
        order.resize(users_.size());
        std::iota(order.begin(), order.end(), std::uint32_t{0});
        std::ranges::shuffle(order, rng_);
        for (const auto id : order) {
          if (users_[id].size() < 2 || out_of_time()) continue;
          for (const bool on : {true, false}) {
            if (!on && !tally_.used(id)) continue;
            const cost_t total = tally_.total();
            const auto old = switch_block(g, id, on);
            if (tally_.total() < total) continue;
            for (const auto& [k, ci] : old) set(g, k, ci);
          }
        }
      }
      if (!(tally_.total() < before)) break;
    }
  }

  Genome random_genome() {
    Genome g(n_ + n_alt_);
    for (std::size_t k = 0; k < n_; ++k)
      g[k] = static_cast<std::uint32_t>(pick(cands_[terms_[k]].size()));
    for (std::size_t a = 0; a < n_alt_; ++a)
      g[n_ + a] = static_cast<std::uint32_t>(pick(2));
    normalize(g);
    return g;
  }

  /// A state near \p from: a tenth of it is mutated
  Genome perturbed(const Genome& from) {
    Genome g = from;
    count(g);
    const auto n_mutations =
        static_cast<std::size_t>(n_ / (10 * mutation_strength()));
    for (std::size_t i = 0; i <= n_mutations; ++i) mutate(g);
    return g;
  }

  /// Fills \p population with states near its best one and random ones
  void fill(std::vector<Individual>& population) {
    while (population.size() < method_.population)
      population.push_back(make(population.size() % 2
                                    ? random_genome()
                                    : perturbed(population.front().genes)));
    std::stable_sort(population.begin(), population.end(), by_cost);
  }

  /// The initial states, the state with every term on its own, and others
  std::vector<Individual> initial_population() {
    std::vector<Individual> population = initial_;
    Genome own = initial_.front().genes;
    for (std::size_t k = 0; k < n_; ++k) own[k] = own_[terms_[k]];
    population.push_back(make(std::move(own)));
    std::stable_sort(population.begin(), population.end(), by_cost);
    if (population.size() > method_.population)
      population.resize(method_.population);
    fill(population);
    return population;
  }

  /// Keeps the best quarter and renews the rest
  void restart(std::vector<Individual>& population) {
    population.resize(std::max<std::size_t>(1, method_.population / 4));
    fill(population);
  }

  /// The best of method_.tournament random members of the sorted \p population
  const Genome& parent(const std::vector<Individual>& population) {
    std::size_t best = pick(population.size());
    for (std::size_t i = 1; i < method_.tournament; ++i)
      best = std::min(best, pick(population.size()));
    return population[best].genes;
  }

  Genome crossover(const Genome& a, const Genome& b) {
    Genome child(n_ + n_alt_);
    // Linked: whether the terms that use a shared subexpression in b take
    // their gene from there
    std::unordered_map<std::uint32_t, bool> from_b;
    for (std::size_t k = 0; k < n_ + n_alt_; ++k) {
      std::optional<std::uint32_t> lead;
      if (method_.crossover == Genetic::Crossover::Linked && k < n_)
        for (const auto id : candidate(b, k).shared)
          if (!lead || table_.cost(*lead) < table_.cost(id)) lead = id;
      bool take_b;
      if (lead) {
        const auto [it, inserted] = from_b.try_emplace(*lead, false);
        if (inserted) it->second = coin(0.5);
        take_b = it->second;
      } else {
        take_b = coin(0.5);
      }
      child[k] = take_b ? b[k] : a[k];
    }
    normalize(child);
    return child;
  }

  /// Appends the children of \p population (crossover, mutation with
  /// probability \p rate and local search) to \p all
  void breed(const std::vector<Individual>& population, double rate,
             std::vector<Individual>& all) {
    const std::size_t n_children = method_.reproduction * population.size();
    for (std::size_t c = 0; c < n_children && !out_of_time(); ++c) {
      // the tally, not the state, holds what is being bred
      state_.progress(/*complete=*/false);
      const Genome& a = parent(population);
      const Genome& b = parent(population);
      Genome child = crossover(a, b);
      std::vector<Discovery> found;
      if (coin(rate)) {
        count(child);
        mutate(child, &found);
      }
      if (coin(method_.local_search / 100.0)) local_search(child);
      all.push_back(make(std::move(child)));
      all.back().found = std::move(found);
    }
  }

  /// The next generation out of \p all, sorted: the best states, with a share
  /// of the remaining ones mixed in (the best state is always kept)
  std::vector<Individual> select(std::vector<Individual> all) {
    // equal genomes must be adjacent to be removed: order by genes on a tie
    std::stable_sort(all.begin(), all.end(),
                     [](const Individual& a, const Individual& b) {
                       if (by_cost(a, b)) return true;
                       if (by_cost(b, a)) return false;
                       return a.genes < b.genes;
                     });
    all.erase(std::unique(all.begin(), all.end(),
                          [](const Individual& a, const Individual& b) {
                            return a.genes == b.genes;
                          }),
              all.end());
    const std::size_t keep_other = std::min(
        {all.size() > method_.population ? all.size() - method_.population : 0,
         method_.population - 1,
         static_cast<std::size_t>(method_.exchange / 100.0 *
                                  static_cast<double>(method_.population))});
    const std::size_t n_best =
        std::min(all.size(), method_.population) - keep_other;
    std::vector<Individual> next(all.begin(), all.begin() + n_best);
    std::vector<Individual> rest(all.begin() + n_best, all.end());
    for (std::size_t i = 0; i < keep_other; ++i) {
      const std::size_t j = pick(rest.size());
      next.push_back(std::move(rest[j]));
      rest.erase(rest.begin() + j);
    }
    while (next.size() < method_.population)
      next.push_back(make(random_genome()));
    std::stable_sort(next.begin(), next.end(), by_cost);
    return next;
  }

  SearchState& state_;
  const Genetic& method_;
  std::mt19937_64& rng_;
  Structure& s_;
  const std::chrono::steady_clock::time_point start_;
  /// The terms that take part, and their number and that of the alternatives
  std::vector<std::size_t> terms_;
  std::size_t n_ = 0;
  std::size_t n_alt_ = 0;
  /// term -> its position in terms_ (n_: it takes no part)
  std::vector<std::size_t> position_;
  /// term -> its candidates
  std::vector<std::vector<Candidate>> cands_;
  /// term -> the position of its optimum on its own in cands_
  std::vector<std::uint32_t> own_;
  SharedTable table_;
  SharedNets nets_;
  /// term -> its subnetworks, if nothing is shared between terms
  std::vector<SharedNets> own_nets_;
  /// shared subexpression -> the terms (positions in terms_, ascending) that
  /// have a candidate with it
  std::vector<std::vector<std::uint32_t>> users_;
  Tally tally_;
  std::vector<Individual> initial_;
  /// Set once what mutations found has exhausted max_candidates_total
  bool discovery_closed_ = false;
};

}  // namespace

cost_t genetic_search(SearchState& state, const Genetic& method,
                      std::mt19937_64& rng) {
  Evolution evolution(state, method, rng);
  // the evolution works on a fixed set of alternatives
  state.allow_factor_moves(false);
  evolution.find_initial_states();
  const Individual winner = evolution.run();
  state.report().n_changed += evolution.n_changed(winner.genes);
  evolution.apply(winner.genes);
  state.reclaim();
  SEQUANT_ASSERT(state.total() == winner.cost);
  if (!method.polish) return winner.cost;
  state.allow_factor_moves(true);
  state.save_as_best();
  coordinate_descent(state, CoordinateDescent{});
  state.restore_best();
  return state.best_total();
}

}  // namespace sequant::opt::detail::global
