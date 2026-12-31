#include <SeQuant/core/optimize/global/detail.hpp>
#include <SeQuant/core/utility/exception.hpp>

namespace sequant::opt::detail::global {

namespace {

class Freezing {
 public:
  Freezing(SearchState& state, const ProgressiveFreeze& method)
      : state_(state), method_(method), s_(state.structure()) {}

  /// Fixes the factorizations of all terms, one after the other
  void run() {
    start();
    state_.stage(Monitor::Stage::Freeze, open_.size());
    while (!open_.empty()) {
      // nothing is complete before the last term is fixed
      state_.progress(/*complete=*/false);
      ++state_.report().iterations;
      // The most expensive term given what is fixed so far (first on ties)
      std::size_t ti = open_.front();
      for (std::size_t tj : open_)
        if (base_[tj] > base_[ti]) ti = tj;
      std::vector<Term> candidates = minimal_factorizations(s_.terms[ti]);
      const std::size_t best = most_profitable(ti, candidates);
      fix(ti, std::move(candidates[best]), best != 0);
    }
  }

 private:
  /// Releases all terms and determines what each costs on its own
  void start() {
    for (Term& t : s_.terms)
      if (t.flat) state_.release(t);
    SEQUANT_ASSERT(state_.total() == state_.sums() &&
                   state_.pool().available.empty());

    base_.assign(s_.terms.size(), 0);
    for (std::size_t ti = 0; ti < s_.terms.size(); ++ti) {
      if (!s_.terms[ti].flat) continue;
      // stage 1 optimized each term against what the previous ones computed;
      // start from the cost of each term on its own
      update_base(ti);
      open_.push_back(ti);
    }
  }

  void update_base(std::size_t ti) {
    Term t = s_.terms[ti];
    state_.optimize_term(t);
    base_[ti] = state_.marginal(t);
  }

  /// The shared subnetworks (net ids) a factorization computes
  std::vector<std::size_t> nets_of(const Term& t) const {
    std::vector<std::size_t> result;
    for (std::size_t i : state_.charged(t))
      if (t.nodes[i].cost > 0) result.push_back(t.nodes[i].net);
    sort_unique(result);
    return result;
  }

  std::vector<Key> signature(const Term& t) const {
    std::vector<Key> result;
    for (std::size_t i : state_.charged(t)) result.push_back(t.nodes[i].sid);
    std::sort(result.begin(), result.end());
    return result;
  }

  /// The open terms (other than \p ti) that can use a subnetwork of \p nets
  std::vector<std::size_t> affected(
      std::size_t ti, const std::vector<std::size_t>& nets) const {
    std::vector<std::size_t> result;
    for (std::size_t net : nets) {
      auto it = state_.net_terms().find(net);
      if (it == state_.net_terms().end()) continue;
      for (std::size_t tj : it->second)
        if (tj != ti &&
            std::find(open_.begin(), open_.end(), tj) != open_.end())
          result.push_back(tj);
    }
    sort_unique(result);
    return result;
  }

  /// The factorizations of \p term of minimal cost: the optimum, and the
  /// optimum with each shared subnetwork as a block if that costs the same
  std::vector<Term> minimal_factorizations(const Term& term) {
    std::vector<Term> candidates;
    std::vector<std::vector<Key>> signatures;
    {
      Term c = term;
      state_.optimize_term(c);
      signatures.push_back(signature(c));
      candidates.push_back(std::move(c));
    }
    const cost_t min_cost = state_.marginal(candidates.front());
    std::size_t tried = 0;
    for (std::size_t net : term.nets) {
      if (method_.max_candidates && tried >= method_.max_candidates) break;
      ++tried;
      Term c = term;
      const bool ok = state_.optimize_term_with_block(c, net);
      if (!ok || state_.marginal(c) != min_cost) continue;
      auto sig = signature(c);
      if (std::find(signatures.begin(), signatures.end(), sig) !=
          signatures.end())
        continue;
      signatures.push_back(std::move(sig));
      candidates.push_back(std::move(c));
    }
    return candidates;
  }

  /// The index of the candidate for term \p ti that lowers the cost of the
  /// remaining terms the most
  std::size_t most_profitable(std::size_t ti,
                              const std::vector<Term>& candidates) {
    std::size_t best = 0;
    // signed, unlike cost_t
    sequant::intmax_t best_profit = 0;
    auto const exact = [](cost_t const& c) {
      return c.template convert_to<sequant::intmax_t>();
    };
    if (candidates.size() == 1) return best;
    auto& available = state_.pool().available;
    for (std::size_t ci = 0; ci < candidates.size(); ++ci) {
      const Term& c = candidates[ci];
      std::vector<Key> added;
      for (std::size_t i : state_.charged(c))
        if (state_.share() && available.insert(c.nodes[i].sid).second)
          added.push_back(c.nodes[i].sid);
      sequant::intmax_t profit = 0;
      for (std::size_t tj : affected(ti, nets_of(c))) {
        Term other = s_.terms[tj];
        state_.optimize_term(other);
        profit += exact(base_[tj]) - exact(state_.marginal(other));
      }
      for (const Key& k : added) available.erase(k);
      if (ci == 0 || profit > best_profit) {
        best = ci;
        best_profit = profit;
      }
    }
    return best;
  }

  /// Fixes the factorization of term \p ti
  void fix(std::size_t ti, Term&& factorization, bool changed) {
    const std::vector<std::size_t> fixed_nets = nets_of(factorization);
    if (changed) ++state_.report().n_changed;
    state_.replace_term(ti, std::move(factorization));
    state_.claim(s_.terms[ti]);
    open_.erase(std::find(open_.begin(), open_.end(), ti));
    for (std::size_t tj : affected(ti, fixed_nets)) update_base(tj);
  }

  SearchState& state_;
  const ProgressiveFreeze& method_;
  Structure& s_;
  /// The terms that are not fixed yet, and what each of them costs
  std::vector<std::size_t> open_;
  std::vector<cost_t> base_;
};

}  // namespace

// Progressive freezing, following Fig. 2 of A. Hartono et al.,
// "Identifying Cost-Effective Common Subexpressions to Reduce Operation
// Count in Tensor Contraction Evaluations", ICCS 2006, LNCS 3991, 267-275,
// doi:10.1007/11758501_39 (the set of optimal parenthesizations of a term
// is approximated, see ProgressiveFreeze). The stage-1 factorizations only
// provide the starting costs; nothing is computed until a term is fixed.
void progressive_freeze(SearchState& state, const ProgressiveFreeze& method) {
  Freezing{state, method}.run();
  // the moves below may go uphill from here
  state.save_if_best();
  // The terms are fixed; now decide about the alternatives, one move at a time
  // (what is fixed stays as it is, except for what a move re-optimizes). There
  // are none unless fusion or other alternatives are asked for.
  // First the primary ones only, then all of them.
  GlobalOptimizationReport& report = state.report();
  Acceptor& acceptor = state.acceptor();
  const std::vector<Alternative>& alternatives = state.structure().alternatives;
  state.forget_rejected_moves();
  for (const bool all : {false, true}) {
    std::size_t round = 0;
    // factor moves may find something even without any alternative up front
    for (bool again = true; again; ++round) {
      acceptor.heat(round);
      bool changed = false;
      state.stage(Monitor::Stage::Alternatives, alternatives.size());
      for (std::size_t a = 0; a < alternatives.size(); ++a) {
        state.progress();
        if ((all || alternatives[a].primary) && state.alternative_move(a)) {
          changed = true;
          ++report.n_changed;
          ++report.n_fusion_moves;
          if (acceptor.annealing()) state.save_if_best();
        }
      }
      const std::size_t factored = state.factor_moves(all);
      report.n_changed += factored;
      report.n_fusion_moves += factored;
      again = changed || factored > 0;
      // see coordinate_descent()
      if (!again && all) {
        const std::size_t retried = state.retry_joint_factor_moves();
        report.n_changed += retried;
        report.n_fusion_moves += retried;
        again = retried > 0;
      }
      if ((!again && all) || (state.may_move_tables() && acceptor.explore())) {
        const std::size_t tables = state.table_moves();
        report.n_changed += tables;
        report.n_fusion_moves += tables;
        report.n_table_moves += tables;
        again = again || tables > 0;
      }
      again = again || acceptor.hot();
    }
  }
  acceptor.cool();
  state.save_if_best();
}

}  // namespace sequant::opt::detail::global
