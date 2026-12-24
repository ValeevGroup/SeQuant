#include <SeQuant/core/optimize/global/detail.hpp>

#include <algorithm>
#include <cmath>
#include <limits>

namespace sequant::opt::detail::global {

namespace {

/// Block move: contracts the subnetwork \p net as one block in every term that
/// has it among its factors but does not compute it, and keeps that only if the
/// total cost decreases. Unless \p options allow all shared subnetworks, the
/// move requires that at least one term computes \p net already. \returns
/// whether the move was kept
bool block_move(SearchState& state, std::size_t net,
                const std::vector<std::size_t>& candidates,
                const BlockMoveOptions& options) {
  Structure& s = state.structure();
  std::vector<std::size_t> targets;
  for (std::size_t ti : candidates) {
    const Term& t = s.terms[ti];
    if (!t.flat) continue;
    const bool has =
        std::any_of(t.nodes.begin(), t.nodes.end(),
                    [net](const SubnetPool::Entry& e) { return e.net == net; });
    if (!has) targets.push_back(ti);
  }
  if (targets.empty()) return false;
  if (options.subnetworks == BlockMoveOptions::Subnetworks::AlreadyComputed &&
      targets.size() == candidates.size())
    return false;

  const cost_t old_total = state.total();
  state.start_journal();
  std::vector<std::pair<std::size_t, Term>> old_terms;
  std::vector<Key> worklist;
  bool ok = true;
  state.pool().forced.clear();
  state.pool().forced.insert(net);
  try {
    for (std::size_t ti : targets) {
      Term& t = s.terms[ti];
      old_terms.emplace_back(ti, t);
      for (const Key& k : state.release(t)) worklist.push_back(k);
      Term candidate = t;
      state.optimize_term(candidate);
      state.adopt_factorization(ti, std::move(candidate));
      state.claim(t);
    }
  } catch (const std::exception&) {
    ok = false;
  }
  state.pool().forced.clear();
  if (ok)
    state.repair(state.unavailable(worklist),
                 std::numeric_limits<std::size_t>::max());
  state.stop_journal();

  if (ok && state.total() < old_total) return true;

  // Undo
  for (auto& [ti, old] : old_terms)
    state.adopt_factorization(ti, std::move(old));
  state.rollback(old_total);
  return false;
}

/// Tries the block moves of all shared subnetworks, the most widely shared
/// first. \returns the number of moves that were kept
std::size_t block_moves(SearchState& state, const BlockMoveOptions& options) {
  std::vector<std::pair<std::size_t, const std::vector<std::size_t>*>> order;
  for (const auto& [net, terms] : state.net_terms())
    order.emplace_back(net, &terms);
  std::sort(order.begin(), order.end(), [](const auto& a, const auto& b) {
    if (a.second->size() != b.second->size())
      return a.second->size() > b.second->size();
    return a.first < b.first;
  });
  std::size_t kept = 0;
  for (const auto& [net, terms] : order)
    if (block_move(state, net, *terms, options)) ++kept;
  return kept;
}

/// Which re-factorizations of a term are kept
struct Acceptance {
  /// Only those that lower the total cost (up to Metropolis)
  bool guarded;
  /// Whether uphill moves may be accepted, at the given temperature
  bool hot;
  double temperature;
};

/// Re-optimizes term \p ti against what all others compute. \returns whether
/// its factorization changed
bool refactor_term(SearchState& state, std::size_t ti, const Acceptance& accept,
                   std::mt19937_64& rng) {
  Term& t = state.structure().terms[ti];
  std::vector<Key> old_owned = t.owned;
  std::vector<cost_t> old_owned_cost = t.owned_cost;
  const cost_t total_before = state.total();
  state.start_journal(accept.guarded);
  state.release(t);

  const cost_t old_cost = state.marginal(t);
  Term candidate = t;
  state.optimize_term(candidate);
  const cost_t new_cost = state.marginal(candidate);
  if (!(new_cost < old_cost)) {
    state.stop_journal();
    state.set_owned(t, std::move(old_owned), std::move(old_owned_cost));
    return false;
  }
  Term old_term;
  if (accept.guarded) old_term = t;

  // Switch to the new factorization. Terms that relied on a node of the old
  // one that no one computes anymore have to pay for it now.
  state.replace_term(ti, std::move(candidate));
  state.claim(t);
  state.repair(state.unavailable(old_owned), ti);
  state.stop_journal();

  // The new factorization is strictly cheaper for this term given what
  // the others compute. The total may still rise if others had to take
  // over what the old factorization computed for them. With monotone
  // sweeps such a switch is undone, so that the total strictly decreases
  // with every accepted change (and the iteration cannot cycle).
  const cost_t& total = state.total();
  bool keep = true;
  if (accept.guarded && !(total < total_before)) {
    // Metropolis: a move that leaves the total unchanged is always kept
    keep = accept.hot && total == total_before;
    if (accept.hot && total > total_before) {
      const double percent = 100.0 *
                             (total - total_before).convert_to<double>() /
                             total_before.convert_to<double>();
      std::uniform_real_distribution<double> uniform(0.0, 1.0);
      keep = uniform(rng) < std::exp(-percent / accept.temperature);
    }
  }
  if (!keep) {
    state.adopt_factorization(ti, std::move(old_term));
    state.rollback(total_before);
  }
  return keep;
}

}  // namespace

// Simulated annealing: uphill moves are accepted with the Metropolis
// criterion (N. Metropolis et al., J. Chem. Phys. 21, 1087 (1953),
// doi:10.1063/1.1699114) under a geometric cooling schedule (S. Kirkpatrick
// et al., Science 220, 671 (1983), doi:10.1126/science.220.4598.671).
void coordinate_descent(SearchState& state, const CoordinateDescent& method,
                        std::mt19937_64& rng) {
  Structure& s = state.structure();
  GlobalOptimizationReport& report = state.report();
  const bool anneal = method.temperature.has_value();
  const bool guarded = method.monotone || anneal;
  const std::size_t n_sweeps = method.max_iterations + (anneal ? 20 : 0);
  // with alternatives that are not primary, a second stage opens those up
  const bool staged = std::ranges::any_of(
      s.alternatives, [](const Alternative& a) { return !a.primary; });
  for (const bool all : {false, true}) {
    if (all && !staged) break;
    for (std::size_t it = 0; it < n_sweeps; ++it) {
      const bool hot = anneal && !all && it < method.max_iterations;
      const Acceptance accept{
          guarded, hot,
          hot ? *method.temperature *
                    std::pow(method.cooling, static_cast<double>(it))
              : 0.0};
      ++report.iterations;
      std::size_t changed = 0;
      for (std::size_t ti = 0; ti < s.terms.size(); ++ti) {
        if (!s.terms[ti].flat || !refactor_term(state, ti, accept, rng))
          continue;
        ++changed;
        if (guarded) state.save_if_best();
      }
      // there are none unless fusion or other alternatives are asked for
      for (std::size_t a = 0; a < s.alternatives.size(); ++a) {
        if ((all || s.alternatives[a].primary) && state.alternative_move(a)) {
          ++changed;
          ++report.n_fusion_moves;
        }
      }
      if (method.block_moves) {
        const std::size_t kept = block_moves(state, method.block_move_options);
        changed += kept;
        report.n_block_moves += kept;
      }
      report.n_changed += changed;
      state.save_if_best();
      if (changed == 0 && !hot) break;
    }
  }
}

}  // namespace sequant::opt::detail::global
