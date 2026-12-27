#include <SeQuant/core/optimize/global/detail.hpp>

#include <algorithm>
#include <limits>

namespace sequant::opt::detail::global {

namespace {

/// Block move: contracts the subnetwork \p net as one block in every term that
/// has it among its factors but does not compute it. Unless \p options allow
/// all shared subnetworks, the move requires that at least one term computes \p
/// net already. Whether it is kept is up to the acceptor. \returns whether it
/// was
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
  const SearchState::Checkpoint start = state.checkpoint();
  std::vector<Key> worklist;
  bool ok = true;
  state.pool().forced.clear();
  state.pool().forced.insert(net);
  try {
    for (std::size_t ti : targets) {
      Term& t = s.terms[ti];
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

  if (ok && state.acceptor().keep(old_total, state.total())) {
    state.commit(start);
    return true;
  }
  state.rollback(start);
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
  for (const auto& [net, terms] : order) {
    if (!block_move(state, net, *terms, options)) continue;
    ++kept;
    if (state.acceptor().annealing()) state.save_if_best();
  }
  return kept;
}

/// Re-optimizes term \p ti against what all others compute. \returns whether
/// its factorization changed. A \p guarded switch is up to the acceptor
bool refactor_term(SearchState& state, std::size_t ti, bool guarded) {
  Term& t = state.structure().terms[ti];
  std::vector<Key> old_owned = t.owned;
  std::vector<cost_t> old_owned_cost = t.owned_cost;
  const cost_t total_before = state.total();
  // only a guarded move may be undone
  std::optional<SearchState::Checkpoint> start;
  if (guarded) start = state.checkpoint();
  state.release(t);

  const cost_t old_cost = state.marginal(t);
  Term candidate = t;
  state.optimize_term(candidate);
  const cost_t new_cost = state.marginal(candidate);
  if (!(new_cost < old_cost)) {
    state.set_owned(t, std::move(old_owned), std::move(old_owned_cost));
    if (start) state.commit(*start);
    return false;
  }

  // Switch to the new factorization. Terms that relied on a node of the old
  // one that no one computes anymore have to pay for it now.
  state.replace_term(ti, std::move(candidate));
  state.claim(t);
  state.repair(state.unavailable(old_owned), ti);

  // The new factorization is strictly cheaper for this term given what
  // the others compute. The total may still rise if others had to take
  // over what the old factorization computed for them. Guarded switches are
  // judged by the total, such that the iteration cannot cycle.
  const bool keep =
      !guarded || state.acceptor().keep(total_before, state.total());
  if (start) keep ? state.commit(*start) : state.rollback(*start);
  return keep;
}

}  // namespace

void coordinate_descent(SearchState& state, const CoordinateDescent& method) {
  Structure& s = state.structure();
  GlobalOptimizationReport& report = state.report();
  Acceptor& acceptor = state.acceptor();
  const bool annealing = acceptor.annealing();
  const bool guarded = method.monotone || annealing;
  // saturating, as both numbers are the caller's
  const std::size_t n_sweeps =
      method.max_iterations +
      std::min(acceptor.hot_sweeps(),
               std::numeric_limits<std::size_t>::max() - method.max_iterations);
  // with alternatives that are not primary, a second stage opens those up
  const bool staged = std::ranges::any_of(
      s.alternatives, [](const Alternative& a) { return !a.primary; });
  for (const bool all : {false, true}) {
    if (all && !staged) break;
    for (std::size_t it = 0; it < n_sweeps; ++it) {
      acceptor.heat(it);
      ++report.iterations;
      std::size_t changed = 0;
      for (std::size_t ti = 0; ti < s.terms.size(); ++ti) {
        if (!s.terms[ti].flat || !refactor_term(state, ti, guarded)) continue;
        ++changed;
        if (guarded) state.save_if_best();
      }
      // there are none unless fusion or other alternatives are asked for
      for (std::size_t a = 0; a < s.alternatives.size(); ++a) {
        if ((all || s.alternatives[a].primary) && state.alternative_move(a)) {
          ++changed;
          ++report.n_fusion_moves;
          if (annealing) state.save_if_best();
        }
      }
      if (method.block_moves) {
        const std::size_t kept = block_moves(state, method.block_move_options);
        changed += kept;
        report.n_block_moves += kept;
      }
      report.n_changed += changed;
      state.save_if_best();
      if (changed == 0 && !acceptor.hot()) break;
    }
  }
  acceptor.cool();
}

}  // namespace sequant::opt::detail::global
