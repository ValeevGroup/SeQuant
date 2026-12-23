#include <SeQuant/core/optimize/global/candidates.hpp>
#include <SeQuant/core/utility/exception.hpp>

#include <limits>

namespace sequant::opt::detail::global {

namespace {

/// One candidate per term, followed by one flag per fusion group (1: fused)
using Genome = std::vector<std::size_t>;

struct Individual {
  Genome genes;
  cost_t cost = 0;
};

bool by_cost(const Individual& a, const Individual& b) {
  return a.cost < b.cost;
}

// Genetic algorithm after A. Engels-Putzka and M. Hanrath, J. Chem. Phys.
// 134, 124106 (2011), doi:10.1063/1.3561739, Sec. III D. A state picks one
// of the candidate factorizations of every term. The coordinate descent
// result is the starting point (and the first candidate of every term). A
// fusion group is one more gene: whether it is fused. Terms of the side of
// a group that is not selected do not take part in the cost.
class Evolution {
 public:
  Evolution(SearchState& state, const Genetic& method, std::mt19937_64& rng)
      : state_(state), method_(method), rng_(rng), s_(state.structure()) {
    state_.pool().available.clear();
    // Terms that can take part: the active ones and those of the other side
    // of a fusion group
    for (std::size_t ti = 0; ti < s_.terms.size(); ++ti)
      if (s_.terms[ti].flat || s_.terms[ti].flat_saved) terms_.push_back(ti);
    n_ = terms_.size();
    n_groups_ = s_.groups.size();
    assign_groups();
    cands_.resize(s_.terms.size());
    own_.assign(s_.terms.size(), 0);
    descent_.assign(s_.terms.size(), 0);
    add_initial_candidates();
  }

  /// Evolves the population. \returns the best state
  Individual run() {
    std::vector<Individual> population = initial_population();
    for (std::size_t gen = 0; gen < method_.generations && n_ > 0; ++gen) {
      ++state_.report().iterations;
      const double rate =
          method_.mutation / 100.0 *
          (method_.generations > 1
               ? 1.0 - static_cast<double>(gen) /
                           static_cast<double>(method_.generations - 1)
               : 1.0);
      std::vector<Individual> all = population;
      breed(population, rate, all);
      population = select(std::move(all));
    }
    return population.front();
  }

  /// Sets the terms to the state \p genes
  void apply(const Genome& genes) {
    for (std::size_t k = 0; k < n_; ++k) {
      Term& t = s_.terms[terms_[k]];
      if (in_state(genes, k)) {
        if (!t.active) {
          t.flat = t.flat_saved;
          t.active = true;
        }
        const Candidate& c = cands_[terms_[k]][genes[k]];
        if (c.result) {
          t.result = c.result;
          t.nodes = c.nodes;
        } else {
          const TermLattice lattice = state_.lattice(t);
          materialize(t, c.sequence, lattice, state_.pool());
        }
      } else if (t.active) {
        t.flat_saved = std::move(t.flat);
        t.flat = nullptr;
        t.active = false;
        t.nodes.clear();
      }
    }
  }

 private:
  static constexpr std::size_t no_group =
      std::numeric_limits<std::size_t>::max();

  void assign_groups() {
    group_of_.assign(n_, no_group);
    is_fused_side_.assign(n_, false);
    for (std::size_t k = 0; k < n_; ++k)
      for (std::size_t gi = 0; gi < n_groups_; ++gi) {
        const FusionGroup& group = s_.groups[gi];
        if (terms_[k] == group.fused) {
          group_of_[k] = gi;
          is_fused_side_[k] = true;
        } else if (std::ranges::find(group.members, terms_[k]) !=
                   group.members.end()) {
          group_of_[k] = gi;
        }
      }
  }

  /// Adds the factorization of \p t to the candidates of term \p ti unless an
  /// interchangeable one is there already. \returns its position
  std::size_t add_candidate(std::size_t ti, const Term& t) {
    Candidate c = candidate_of(t.nodes, nets_, state_.share(), table_);
    c.result = t.result;
    c.nodes = t.nodes;
    auto& v = cands_[ti];
    for (std::size_t i = 0; i < v.size(); ++i)
      if (v[i].priv == c.priv && v[i].shared == c.shared) return i;
    v.push_back(std::move(c));
    return v.size() - 1;
  }

  /// Candidates: those of the chosen space, the descent's factorization (of the
  /// terms that are active) and the optimum of the term on its own
  void add_initial_candidates() {
    std::vector<TermLattice> lattices;
    lattices.reserve(terms_.size());
    std::vector<Term> bases;
    bases.reserve(terms_.size());
    for (std::size_t ti : terms_) {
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
    }
    std::size_t total = 0;
    for (std::size_t k = 0; k < terms_.size(); ++k) {
      const std::size_t ti = terms_[k];
      Term& base = bases[k];
      cands_[ti] =
          enumerate_candidates(lattices[k], base.sum_costs, nets_,
                               state_.share(), state_.pool(), table_, method_);
      lattices[k] = {};
      if (s_.terms[ti].flat) descent_[ti] = add_candidate(ti, s_.terms[ti]);
      state_.optimize_term(base);
      own_[ti] = add_candidate(ti, base);
      if (!s_.terms[ti].flat) descent_[ti] = own_[ti];
      total += cands_[ti].size();
      if (method_.max_candidates_total && total > method_.max_candidates_total)
        throw Exception(
            "optimize: more than max_candidates_total = " +
            std::to_string(method_.max_candidates_total) +
            " factorizations of all terms; choose a smaller candidate space "
            "(Beam or Blocks) or raise the limit");
    }
    state_.report().n_candidates = total;
  }

  bool in_state(const Genome& g, std::size_t k) const {
    return group_of_[k] == no_group ||
           (g[n_ + group_of_[k]] == 1) == is_fused_side_[k];
  }

  Individual make(Genome g) {
    // states that differ only in the genes of unselected terms are the same
    for (std::size_t k = 0; k < n_; ++k)
      if (!in_state(g, k)) g[k] = 0;
    used_.resize(table_.size(), 0);
    ++epoch_;
    cost_t sum = 0;
    for (std::size_t k = 0; k < n_; ++k) {
      if (!in_state(g, k)) continue;
      const Candidate& c = cands_[terms_[k]][g[k]];
      sum += c.priv;
      for (const std::uint32_t id : c.shared)
        if (used_[id] != epoch_) {
          used_[id] = epoch_;
          sum += table_.cost(id);
        }
    }
    return {std::move(g), std::move(sum)};
  }

  std::size_t pick(std::size_t bound) {
    return std::uniform_int_distribution<std::size_t>(0, bound - 1)(rng_);
  }

  bool coin(double probability) {
    return std::uniform_real_distribution<double>(0.0, 1.0)(rng_) < probability;
  }

  /// The best factorization of term k given what the others of g compute
  void greedy(Genome& g, std::size_t k) {
    auto& available = state_.pool().available;
    available.clear();
    for (std::size_t j = 0; j < n_ && state_.share(); ++j)
      if (j != k && in_state(g, j))
        for (const std::uint32_t id : cands_[terms_[j]][g[j]].shared)
          available.insert(table_.key(id));
    Term c = s_.terms[terms_[k]];
    if (!c.flat) c.flat = c.flat_saved;
    state_.optimize_term(c);
    available.clear();
    g[k] = add_candidate(terms_[k], c);
  }

  Genome random_genome() {
    Genome g(n_ + n_groups_);
    for (std::size_t k = 0; k < n_; ++k) g[k] = pick(cands_[terms_[k]].size());
    for (std::size_t gi = 0; gi < n_groups_; ++gi) g[n_ + gi] = pick(2);
    return g;
  }

  /// The descent result, every term on its own and random states, sorted
  std::vector<Individual> initial_population() {
    // The groups as the descent left them
    Genome descent_state(n_ + n_groups_, 0);
    for (std::size_t k = 0; k < n_; ++k) descent_state[k] = descent_[terms_[k]];
    for (std::size_t gi = 0; gi < n_groups_; ++gi)
      descent_state[n_ + gi] = s_.terms[s_.groups[gi].fused].active ? 1 : 0;

    std::vector<Individual> population;
    population.push_back(make(descent_state));  // the descent result
    if (method_.population > 1) {
      Genome g = descent_state;
      for (std::size_t k = 0; k < n_; ++k) g[k] = own_[terms_[k]];
      population.push_back(make(std::move(g)));  // every term on its own
    }
    while (population.size() < method_.population)
      population.push_back(make(random_genome()));
    std::sort(population.begin(), population.end(), by_cost);
    return population;
  }

  /// Appends the children of \p population (crossover and mutation with
  /// probability \p rate) to \p all
  void breed(const std::vector<Individual>& population, double rate,
             std::vector<Individual>& all) {
    const std::size_t n_children = method_.reproduction * population.size();
    for (std::size_t c = 0; c < n_children; ++c) {
      const Genome& a = population[pick(population.size())].genes;
      const Genome& b = population[pick(population.size())].genes;
      Genome child(n_ + n_groups_);
      for (std::size_t k = 0; k < n_ + n_groups_; ++k)
        child[k] = coin(0.5) ? a[k] : b[k];
      if (coin(rate)) {
        const std::size_t k = pick(n_ + n_groups_);
        if (k >= n_)
          child[k] = 1 - child[k];
        else if (coin(0.5))
          child[k] = pick(cands_[terms_[k]].size());
        else
          greedy(child, k);
      }
      all.push_back(make(std::move(child)));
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
    std::sort(next.begin(), next.end(), by_cost);
    return next;
  }

  SearchState& state_;
  const Genetic& method_;
  std::mt19937_64& rng_;
  Structure& s_;
  /// The terms that take part, and their number and that of the groups
  std::vector<std::size_t> terms_;
  std::size_t n_ = 0;
  std::size_t n_groups_ = 0;
  /// The group of a term (as an index into the groups) and whether the term is
  /// the fused one
  std::vector<std::size_t> group_of_;
  std::vector<bool> is_fused_side_;
  /// term -> its candidates
  std::vector<std::vector<Candidate>> cands_;
  /// term -> the position of the descent's factorization and of its optimum on
  /// its own in cands_
  std::vector<std::size_t> descent_;
  std::vector<std::size_t> own_;
  SharedTable table_;
  SharedNets nets_;
  /// marks of the shared subexpressions of the state that is being counted
  std::vector<std::uint64_t> used_;
  std::uint64_t epoch_ = 0;
};

}  // namespace

cost_t genetic_search(SearchState& state, const Genetic& method,
                      std::mt19937_64& rng) {
  Evolution evolution(state, method, rng);
  const Individual winner = evolution.run();
  evolution.apply(winner.genes);
  return winner.cost;
}

}  // namespace sequant::opt::detail::global
