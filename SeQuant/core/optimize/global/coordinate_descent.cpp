#include <SeQuant/core/optimize/global/detail.hpp>

#include <algorithm>
#include <limits>

namespace sequant::opt::detail::global {

namespace {

/// Re-optimizes the terms \p targets one after the other, each against what
/// the others compute, and keeps that if the acceptor does. With \p
/// release_all none of them is held to what the others of them have computed so
/// far. \returns whether it was kept
bool rebuild(SearchState& state, const std::vector<std::size_t>& targets,
             bool release_all) {
  Structure& s = state.structure();
  const cost_t old_total = state.total();
  const SearchState::Checkpoint start = state.checkpoint();
  std::vector<Key> worklist;
  bool ok = true;
  const auto release = [&](Term& t) {
    for (const Key& k : state.release(t)) worklist.push_back(k);
  };
  try {
    if (release_all)
      for (std::size_t ti : targets) release(s.terms[ti]);
    for (std::size_t ti : targets) {
      Term& t = s.terms[ti];
      if (!release_all) release(t);
      Term candidate = t;
      state.optimize_term(candidate);
      state.adopt_factorization(ti, std::move(candidate));
      state.claim(t);
    }
  } catch (const std::exception&) {
    ok = false;
  }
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

  state.pool().forced.clear();
  state.pool().forced.insert(net);
  const bool kept = rebuild(state, targets, /*release_all=*/false);
  state.pool().forced.clear();
  return kept;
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
  state.stage(Monitor::Stage::BlockMoves, order.size());
  for (const auto& [net, terms] : order) {
    state.progress();
    if (!block_move(state, net, *terms, options)) continue;
    ++kept;
    if (state.acceptor().annealing()) state.save_if_best();
  }
  return kept;
}

/// Release moves, the counterpart of the block moves: an intermediate that
/// several terms share is paid once, hence none of them gains by giving it up
/// alone, even if all of them have cheaper ways that do without it. All its
/// users are re-optimized at once. \returns the number kept
std::size_t release_moves(SearchState& state) {
  std::size_t kept = 0;
  const auto shared = state.shared_users();
  state.stage(Monitor::Stage::ReleaseMoves, shared.size());
  for (const std::vector<std::size_t>& users : shared) {
    state.progress();
    if (!rebuild(state, users, /*release_all=*/true)) continue;
    ++kept;
    if (state.acceptor().annealing()) state.save_if_best();
  }
  return kept;
}

/// Re-optimizes term \p ti against what all others compute. \returns whether
/// its factorization changed
bool refactor_term(SearchState& state, std::size_t ti) {
  Term& t = state.structure().terms[ti];
  std::vector<Key> old_owned = t.owned;
  std::vector<cost_t> old_owned_cost = t.owned_cost;
  std::vector<std::array<Key, 2>> old_owned_children = t.owned_children;
  const cost_t total_before = state.total();
  const SearchState::Checkpoint start = state.checkpoint();
  state.release(t);

  const cost_t old_cost = state.marginal(t);
  Term candidate = t;
  state.optimize_term(candidate);
  const cost_t new_cost = state.marginal(candidate);
  if (!(new_cost < old_cost)) {
    state.set_owned(t, std::move(old_owned), std::move(old_owned_cost),
                    std::move(old_owned_children));
    state.commit(start);
    return false;
  }

  // Switch to the new factorization. Terms that relied on a node of the old
  // one that no one computes anymore have to pay for it now.
  state.replace_term(ti, std::move(candidate));
  state.claim(t);
  state.repair(state.unavailable(old_owned), ti);

  // The new factorization is strictly cheaper for this term given what
  // the others compute. The total may still rise if others had to take
  // over what the old factorization computed for them, hence it is the
  // total that the switch is judged by.
  const bool keep = state.acceptor().keep(total_before, state.total());
  if (keep)
    state.commit(start);
  else
    state.rollback(start);
  return keep;
}

}  // namespace

void coordinate_descent(SearchState& state, const CoordinateDescent& method) {
  Structure& s = state.structure();
  GlobalOptimizationReport& report = state.report();
  Acceptor& acceptor = state.acceptor();
  const bool annealing = acceptor.annealing();
  state.forget_rejected_moves();
  // saturating, as both numbers are the caller's
  const std::size_t n_sweeps =
      method.max_iterations +
      std::min(acceptor.hot_sweeps(),
               std::numeric_limits<std::size_t>::max() - method.max_iterations);
  // with alternatives that are not primary, a second stage opens those up
  const bool staged =
      allows_factor_moves(state.options()) ||
      std::ranges::any_of(s.alternatives,
                          [](const Alternative& a) { return !a.primary; });
  for (const bool all : {false, true}) {
    if (all && !staged) break;
    for (std::size_t it = 0; it < n_sweeps; ++it) {
      acceptor.heat(it);
      state.round(++report.iterations);
      std::size_t changed = 0;
      state.stage(Monitor::Stage::Terms, s.terms.size());
      for (std::size_t ti = 0; ti < s.terms.size(); ++ti) {
        state.progress();
        if (!s.terms[ti].flat || !refactor_term(state, ti)) continue;
        ++changed;
        if (annealing) state.save_if_best();
      }
      // there are none unless fusion or other alternatives are asked for
      state.stage(Monitor::Stage::Alternatives, s.alternatives.size());
      for (std::size_t a = 0; a < s.alternatives.size(); ++a) {
        state.progress();
        if ((all || s.alternatives[a].primary) && state.alternative_move(a)) {
          ++changed;
          ++report.n_fusion_moves;
          if (annealing) state.save_if_best();
        }
      }
      const std::size_t factored = state.factor_moves(all);
      changed += factored;
      report.n_fusion_moves += factored;
      if (method.block_moves) {
        const std::size_t kept = block_moves(state, method.block_move_options);
        changed += kept;
        report.n_block_moves += kept;
      }
      if (method.release_moves) {
        const std::size_t kept = release_moves(state);
        changed += kept;
        report.n_release_moves += kept;
      }
      // Switches try very many combinations, and early ones lead the greedy
      // moves elsewhere. Contractions of sums with sums are put together out of
      // what the other moves have arrived at, and can then only be given up as
      // a whole. Hence the heuristic to try both once those have settled, which
      // annealing gets past. The last sweep tries them in any case
      const bool settled =
          (changed == 0 && all == staged) || it + 1 == n_sweeps;
      if (settled && all) {
        const std::size_t retried = state.retry_joint_factor_moves();
        changed += retried;
        report.n_fusion_moves += retried;
      }
      if (settled || acceptor.explore()) changed += state.switch_moves();
      if (settled || (state.may_move_tables() && acceptor.explore())) {
        const std::size_t tables = state.table_moves();
        changed += tables;
        report.n_fusion_moves += tables;
        report.n_table_moves += tables;
      }
      report.n_changed += changed;
      state.save_if_best();
      if (changed == 0 && !acceptor.hot()) break;
    }
  }
  acceptor.cool();
}

}  // namespace sequant::opt::detail::global
