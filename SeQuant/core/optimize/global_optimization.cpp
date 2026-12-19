#include <SeQuant/core/container.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/optimize/global_optimization.hpp>
#include <SeQuant/core/optimize/single_term.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <optional>
#include <random>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <utility>

namespace sequant::opt {

namespace {

using detail::cost_t;
using Key = std::size_t;

/// Label prefix of the placeholder tensors that stand in for the sum factors
/// of a product during the optimization of its tensor factors. The label
/// carries the content hash of the sum, so equal sums have equal (and
/// different sums different) placeholders.
inline constexpr std::wstring_view placeholder_prefix = L"@__global_";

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

/// A product of tensors, placeholders and scalars
struct Term {
  /// What is (re-)factorized; null if the term is left untouched
  ExprPtr flat;
  /// The current factorization (or the term with placeholders)
  ExprPtr result;
  /// Labels of the placeholders in result, in the order of Node::children
  std::vector<std::wstring> sub_labels;
  /// Nodes of the current factorization (pre-order) from the cost model
  std::vector<detail::SubnetPool::Entry> nodes;
  /// The nodes this term pays for, i.e. computes (and their costs)
  std::vector<Key> owned;
  std::vector<cost_t> owned_cost;
  /// Canonical subnetworks of the factors of this term that occur in at least
  /// two terms (sorted)
  std::vector<std::size_t> nets;
};

struct Structure {
  std::vector<Node> nodes;
  std::vector<Term> terms;
};

/// Collects the factors of (nested) products. Sums are replaced by
/// placeholder tensors whose own structure is collected recursively.
class Collector {
 public:
  explicit Collector(Structure& s) : s_(s) {}

  std::size_t collect(const ExprPtr& expr) {
    const std::size_t me = s_.nodes.size();
    s_.nodes.emplace_back();
    if (expr->is<Sum>()) {
      s_.nodes[me].kind = Node::Kind::Sum;
      for (const ExprPtr& summand : expr->as<Sum>().summands()) {
        const std::size_t c = collect(summand);
        s_.nodes[me].children.push_back(c);
      }
    } else if (expr->is<Product>()) {
      s_.nodes[me].kind = Node::Kind::Term;
      s_.nodes[me].term = s_.terms.size();
      s_.terms.emplace_back();
      const std::size_t term_idx = s_.nodes[me].term;

      container::svector<ExprPtr> tensors, scalars;
      std::vector<std::pair<std::wstring, ExprPtr>> subs;
      Product::scalar_type prefactor = 1;
      flatten(expr, tensors, scalars, subs, prefactor);

      container::svector<ExprPtr> factors;
      for (auto& f : tensors) factors.push_back(f);
      const std::size_t n_tensors = tensors.size();
      for (auto& f : scalars) factors.push_back(f);

      Term& term = s_.terms[term_idx];
      for (const auto& [label, sum] : subs) term.sub_labels.push_back(label);
      ExprPtr product = ex<Product>(Product{
          prefactor, factors.begin(), factors.end(), Product::Flatten::No});
      term.result = product;
      if (n_tensors >= 3) term.flat = product;
      // The sum factors are collected last: this may grow s_.terms
      std::vector<std::size_t> children;
      for (const auto& [label, sum] : subs) children.push_back(collect(sum));
      s_.nodes[me].children = std::move(children);
      if (subs.empty() && n_tensors < 3) s_.terms[term_idx].result = expr;
    } else {
      s_.nodes[me].kind = Node::Kind::Other;
      s_.nodes[me].expr = expr;
    }
    return me;
  }

 private:
  void flatten(const ExprPtr& expr, container::svector<ExprPtr>& tensors,
               container::svector<ExprPtr>& scalars,
               std::vector<std::pair<std::wstring, ExprPtr>>& subs,
               Product::scalar_type& prefactor) {
    if (is_tensor_factor(*expr)) {
      tensors.push_back(expr);
    } else if (expr->is<Product>()) {
      const Product& prod = expr->as<Product>();
      prefactor *= prod.scalar();
      for (const ExprPtr& f : prod.factors())
        flatten(f, tensors, scalars, subs, prefactor);
    } else if (expr->is<Sum>()) {
      const std::wstring label =
          std::wstring(placeholder_prefix) +
          std::to_wstring(static_cast<std::size_t>(expr->hash_value()));
      auto idxs = get_unique_indices(expr);
      tensors.push_back(
          ex<Tensor>(label, bra(idxs.bra), ket(idxs.ket), aux(idxs.aux)));
      subs.emplace_back(label, expr);
    } else if (expr->is_scalar()) {
      scalars.push_back(expr);
    } else {
      throw Exception("global_optimize: unsupported factor in a product: " +
                      toUtf8(expr->to_latex()));
    }
  }

  Structure& s_;
};

/// Rebuilds the expression of node \p n from the (optimized) terms
ExprPtr rebuild(const Structure& s, std::size_t n) {
  const Node& node = s.nodes[n];
  switch (node.kind) {
    case Node::Kind::Other:
      return node.expr;
    case Node::Kind::Sum: {
      Sum::summands_type summands;
      for (std::size_t c : node.children) summands.push_back(rebuild(s, c));
      if (summands.size() == 1) return summands.front();
      return ex<Sum>(std::move(summands));
    }
    case Node::Kind::Term: {
      const Term& term = s.terms[node.term];
      if (term.sub_labels.empty()) return term.result;
      std::unordered_map<std::wstring, ExprPtr> subs;
      for (std::size_t i = 0; i < term.sub_labels.size(); ++i)
        subs.emplace(term.sub_labels[i], rebuild(s, node.children[i]));
      ExprPtr result = term.result.clone();
      result->visit(
          [&subs](ExprPtr& out) {
            if (!out->is<Tensor>()) return;
            auto it = subs.find(std::wstring(out->as<Tensor>().label()));
            if (it != subs.end()) out = it->second.clone();
          },
          /* atoms_only = */ true);
      return result;
    }
  }
  return {};
}

}  // namespace

GlobalOptimizationReport global_optimize(
    std::vector<ExprPtr>& roots, const GlobalOptimizationOptions& options) {
  if (!properties(options.optimize.objective_function).additive) {
    throw Exception(
        "global_optimize requires an additive objective function (the chosen "
        "one is not)");
  }
  const CoordinateDescent* method =
      std::get_if<CoordinateDescent>(&options.method);
  const auto* freeze = std::get_if<ProgressiveFreeze>(&options.method);
  const auto* genetic = std::get_if<Genetic>(&options.method);
  // The genetic algorithm starts from the result of the default coordinate
  // descent
  const CoordinateDescent default_descent;
  if (genetic) method = &default_descent;
  if (!method && !freeze && !genetic)
    throw Exception("global_optimize: unknown method");
  if (genetic && !(genetic->population >= 2 && genetic->generations >= 1 &&
                   genetic->reproduction >= 1 && genetic->mutation >= 0 &&
                   genetic->mutation <= 100 && genetic->exchange >= 0 &&
                   genetic->exchange <= 100)) {
    throw Exception(
        "global_optimize: invalid parameters of the genetic method");
  }
  if (method && method->temperature &&
      !(*method->temperature > 0 && method->cooling > 0 &&
        method->cooling <= 1)) {
    throw Exception(
        "global_optimize: temperature must be positive and cooling in (0, 1]");
  }

  OptimizeOptions opts = options.optimize;
  if (!opts.idx_to_extent) {
    opts.idx_to_extent = [](const Index& ix) { return ix.basis().extent(); };
  }
  const CostParams cost = cost_params(opts);

  GlobalOptimizationReport report;

  Structure s;
  std::vector<std::size_t> root_nodes;
  {
    Collector collector(s);
    for (const ExprPtr& root : roots)
      root_nodes.push_back(collector.collect(root));
  }
  report.n_terms = s.terms.size();
  for (const Term& t : s.terms)
    if (t.flat) ++report.n_refactored;

  detail::SubnetPool pool;
  // Total cost and the cost-bearing nodes the terms pay for. pool.available
  // is always the set of the keys with a non-zero count.
  struct Usage {
    std::size_t count = 0;
    cost_t cost = 0;
  };
  std::unordered_map<Key, Usage> usage;
  cost_t total = 0;
  // Without sharing every term pays for all its nodes (a node of another term
  // is no help), so the keys under which a term owns nodes are its own
  const bool share = options.share_subexpressions;
  std::map<std::pair<Key, std::size_t>, Key> own_keys;
  const auto own_key = [&](const Term& t, Key sid) -> Key {
    if (share) return sid;
    const std::size_t ti = static_cast<std::size_t>(&t - s.terms.data());
    // Keys of the nodes of different terms must not collide
    return own_keys.try_emplace({sid, ti}, own_keys.size() + 1).first->second;
  };
  // key -> terms that have a node with this key
  std::unordered_map<Key, std::vector<std::size_t>> users;

  const auto run_dp = [&](const Product& prod) -> ExprPtr {
    const bool subnet_cse = opts.CSE.subnet;
    switch (opts.objective_function) {
      case ObjectiveFunction::DenseFLOPs:
        return single_term_opt<ObjectiveFunction::DenseFLOPs>(
            prod, opts.idx_to_extent, subnet_cse, cost, nullptr, &pool);
      case ObjectiveFunction::DenseSize:
        return single_term_opt<ObjectiveFunction::DenseSize>(
            prod, opts.idx_to_extent, subnet_cse, cost, nullptr, &pool);
      case ObjectiveFunction::DenseTimeSpace:
        return single_term_opt<ObjectiveFunction::DenseTimeSpace>(
            prod, opts.idx_to_extent, subnet_cse, cost, nullptr, &pool);
      default:
        throw Exception("global_optimize: unsupported objective function");
    }
  };
  const auto optimize_term = [&](Term& t) {
    pool.used.clear();
    t.result = run_dp(t.flat->as<Product>());
    t.nodes = pool.used;
  };

  // The nodes of \p t that have to be computed given what is available: a
  // node that is available is free, and so is everything below it. The root
  // is always evaluated. Each key counts once.
  const auto charged = [&](const Term& t) {
    std::vector<char> free_below(t.nodes.size(), 0);
    std::vector<std::size_t> result;
    std::vector<Key> seen;
    for (std::size_t i = 0; i < t.nodes.size(); ++i) {
      const auto& n = t.nodes[i];
      const bool has_parent = n.parent >= 0;
      free_below[i] = (has_parent &&
                       (free_below[n.parent] || pool.available.contains(n.sid)))
                          ? 1
                          : 0;
      if (!free_below[i] &&
          std::find(seen.begin(), seen.end(), n.sid) == seen.end()) {
        seen.push_back(n.sid);
        result.push_back(i);
      }
    }
    return result;
  };
  const auto marginal = [&](const Term& t) {
    cost_t sum = 0;
    for (std::size_t i : charged(t)) sum += t.nodes[i].cost;
    return sum;
  };
  // Journal of the ownership changes of a tentative multi-term move
  struct Saved {
    std::size_t term;
    std::vector<Key> owned;
    std::vector<cost_t> owned_cost;
  };
  bool journaling = false;
  std::vector<Saved> journal;
  std::unordered_set<std::size_t> journaled;
  // The state of the usage entries before the journaled change. Restoring
  // them (instead of re-deriving them) makes undoing exact
  std::unordered_map<Key, std::optional<Usage>> usage_journal;
  const auto touch = [&](const Key& k) {
    if (!journaling || usage_journal.contains(k)) return;
    auto it = usage.find(k);
    usage_journal.emplace(
        k, it == usage.end() ? std::nullopt : std::optional<Usage>(it->second));
  };
  const auto note = [&](const Term& t) {
    if (!journaling) return;
    const std::size_t ti = static_cast<std::size_t>(&t - s.terms.data());
    if (journaled.insert(ti).second)
      journal.push_back({ti, t.owned, t.owned_cost});
  };
  // Makes \p t pay for what it has to compute
  const auto claim = [&](Term& t) {
    note(t);
    t.owned.clear();
    t.owned_cost.clear();
    for (std::size_t i : charged(t)) {
      t.owned.push_back(own_key(t, t.nodes[i].sid));
      t.owned_cost.push_back(t.nodes[i].cost);
    }
    for (std::size_t k = 0; k < t.owned.size(); ++k) {
      touch(t.owned[k]);
      Usage& u = usage[t.owned[k]];
      if (u.count++ == 0) {
        u.cost = t.owned_cost[k];
        total += u.cost;
        if (share) pool.available.insert(t.owned[k]);
      }
    }
  };
  // Takes back what \p t pays for. \returns the keys no one computes anymore
  const auto release = [&](Term& t) {
    note(t);
    std::vector<Key> dropped;
    for (const Key& k : t.owned) {
      touch(k);
      auto it = usage.find(k);
      SEQUANT_ASSERT(it != usage.end() && it->second.count > 0);
      if (--it->second.count == 0) {
        total -= it->second.cost;
        usage.erase(it);
        pool.available.erase(k);
        dropped.push_back(k);
      }
    }
    t.owned.clear();
    t.owned_cost.clear();
    return dropped;
  };
  const auto set_owned = [&](Term& t, std::vector<Key> keys,
                             std::vector<cost_t> costs) {
    release(t);
    t.owned = std::move(keys);
    t.owned_cost = std::move(costs);
    for (std::size_t k = 0; k < t.owned.size(); ++k) {
      touch(t.owned[k]);
      Usage& u = usage[t.owned[k]];
      if (u.count++ == 0) {
        u.cost = t.owned_cost[k];
        total += u.cost;
        if (share) pool.available.insert(t.owned[k]);
      }
    }
  };
  // Restores what the journaled changes of the usage and of the terms'
  // ownership altered
  const auto rollback = [&](cost_t old_total) {
    for (auto& [k, state] : usage_journal) {
      if (state) {
        usage[k] = *state;
        if (share) pool.available.insert(k);
      } else {
        usage.erase(k);
        pool.available.erase(k);
      }
    }
    for (Saved& saved : journal) {
      Term& t = s.terms[saved.term];
      t.owned = std::move(saved.owned);
      t.owned_cost = std::move(saved.owned_cost);
    }
    total = old_total;
  };
  const auto index_term = [&](std::size_t ti) {
    for (const auto& n : s.terms[ti].nodes) {
      auto& v = users[n.sid];
      if (std::find(v.begin(), v.end(), ti) == v.end()) v.push_back(ti);
    }
  };
  const auto unindex_term = [&](std::size_t ti) {
    for (const auto& n : s.terms[ti].nodes) {
      auto it = users.find(n.sid);
      if (it == users.end()) continue;
      auto& v = it->second;
      v.erase(std::remove(v.begin(), v.end(), ti), v.end());
      if (v.empty()) users.erase(it);
    }
  };

  // Stage 1: one term after the other, each against what the previous ones
  // compute
  for (std::size_t ti = 0; ti < s.terms.size(); ++ti) {
    Term& t = s.terms[ti];
    if (!t.flat) continue;
    optimize_term(t);
    t.nets = pool.seen_nets;
    std::sort(t.nets.begin(), t.nets.end());
    t.nets.erase(std::unique(t.nets.begin(), t.nets.end()), t.nets.end());
    index_term(ti);
    claim(t);
  }
  report.cost_standalone = total.convert_to<double>();
  // Only subnetworks of at least two terms can be shared
  std::unordered_map<std::size_t, std::vector<std::size_t>> net_terms;
  for (std::size_t ti = 0; ti < s.terms.size(); ++ti)
    for (std::size_t net : s.terms[ti].nets) net_terms[net].push_back(ti);
  for (auto it = net_terms.begin(); it != net_terms.end();) {
    if (it->second.size() < 2)
      it = net_terms.erase(it);
    else
      ++it;
  }
  for (Term& t : s.terms) {
    std::vector<std::size_t> keep;
    for (std::size_t net : t.nets)
      if (net_terms.contains(net)) keep.push_back(net);
    t.nets = std::move(keep);
  }

  {
    struct NetInfo {
      std::size_t occurrences = 0;
      std::unordered_map<Key, cost_t> sids;
    };
    std::unordered_map<std::size_t, NetInfo> nets;
    for (const Term& t : s.terms)
      for (const auto& e : t.nodes) {
        NetInfo& ni = nets[e.net];
        ++ni.occurrences;
        ni.sids.emplace(e.sid, e.cost);
      }
    for (const auto& [net, ni] : nets) {
      if (ni.occurrences < 2) continue;
      ++report.n_shared_nets;
      if (ni.sids.size() > 1) ++report.n_shared_nets_split;
      cost_t sum = 0, best = 0;
      bool first = true;
      for (const auto& [sid, c] : ni.sids) {
        sum += c;
        if (first || c < best) best = c;
        first = false;
      }
      report.cost_split_distinct += sum.convert_to<double>();
      report.cost_split_best += best.convert_to<double>();
    }
  }

  // Terms that relied on a node that no one computes anymore pay for it now;
  // this may in turn drop what they computed for others, and so on
  const auto repair = [&](std::vector<Key> worklist, std::size_t exclude) {
    std::size_t guard = 0;
    while (!worklist.empty() && ++guard <= 1000000) {
      const Key x = worklist.back();
      worklist.pop_back();
      auto uit = users.find(x);
      if (uit == users.end()) continue;
      const std::vector<std::size_t> affected = uit->second;
      for (std::size_t ui : affected) {
        if (ui == exclude) continue;
        Term& u = s.terms[ui];
        std::vector<Key> before = u.owned;
        const std::vector<Key> dropped = release(u);
        claim(u);
        if (u.owned != before) {
          for (const Key& k : dropped)
            if (!pool.available.contains(k)) worklist.push_back(k);
        }
      }
    }
  };

  // Block moves: contract the subnetwork \p net as one block in every term that
  // has it among its factors but does not compute it, keep that only if the
  // total cost decreases. \returns whether the move was kept.
  const auto block_move = [&](std::size_t net,
                              const std::vector<std::size_t>& candidates) {
    std::vector<std::size_t> targets;
    for (std::size_t ti : candidates) {
      const Term& t = s.terms[ti];
      if (!t.flat) continue;
      const bool has = std::any_of(
          t.nodes.begin(), t.nodes.end(),
          [net](const detail::SubnetPool::Entry& e) { return e.net == net; });
      if (!has) targets.push_back(ti);
    }
    if (targets.empty() || targets.size() == candidates.size()) return false;

    const cost_t old_total = total;
    journaling = true;
    journal.clear();
    journaled.clear();
    usage_journal.clear();
    std::vector<std::pair<std::size_t, Term>> old_terms;
    std::vector<Key> worklist;
    bool ok = true;
    pool.forced.clear();
    pool.forced.insert(net);
    try {
      for (std::size_t ti : targets) {
        Term& t = s.terms[ti];
        old_terms.emplace_back(ti, t);
        const std::vector<Key> dropped = release(t);
        for (const Key& k : dropped) worklist.push_back(k);
        Term candidate = t;
        optimize_term(candidate);
        unindex_term(ti);
        t.nodes = std::move(candidate.nodes);
        t.result = std::move(candidate.result);
        index_term(ti);
        claim(t);
      }
    } catch (const std::exception&) {
      ok = false;
    }
    pool.forced.clear();
    if (ok) {
      std::vector<Key> pending;
      for (const Key& k : worklist)
        if (!pool.available.contains(k)) pending.push_back(k);
      repair(std::move(pending), std::numeric_limits<std::size_t>::max());
    }
    journaling = false;

    if (ok && total < old_total) return true;

    // Undo
    for (auto& [ti, old] : old_terms) {
      Term& t = s.terms[ti];
      unindex_term(ti);
      t.nodes = std::move(old.nodes);
      t.result = std::move(old.result);
      index_term(ti);
    }
    rollback(old_total);
    return false;
  };

  // Stage 2: re-optimize each term against what all others compute. A switch
  // can shift cost onto other terms, so the total is not monotone; the best
  // state seen at the end of a sweep (stage 1 included) is what is returned.
  cost_t best_total = total;
  auto best_terms = s.terms;

  if (freeze) {
    // Progressive freezing, following Fig. 2 of A. Hartono et al.,
    // "Identifying Cost-Effective Common Subexpressions to Reduce Operation
    // Count in Tensor Contraction Evaluations", ICCS 2006, LNCS 3991, 267-275,
    // doi:10.1007/11758501_39 (the set of optimal parenthesizations of a term
    // is approximated, see ProgressiveFreeze). The stage-1 factorizations only
    // provide the starting costs; nothing is computed until a term is fixed.
    for (Term& t : s.terms)
      if (t.flat) release(t);
    SEQUANT_ASSERT(total == 0 && pool.available.empty());

    std::vector<cost_t> base(s.terms.size(), 0);
    std::vector<std::size_t> open;
    for (std::size_t ti = 0; ti < s.terms.size(); ++ti) {
      if (!s.terms[ti].flat) continue;
      // stage 1 optimized each term against what the previous ones computed;
      // start from the cost of each term on its own
      Term c = s.terms[ti];
      optimize_term(c);
      base[ti] = marginal(c);
      open.push_back(ti);
    }
    // The shared subnetworks (net ids) a factorization computes
    const auto nets_of = [&](const Term& t) {
      std::vector<std::size_t> result;
      for (std::size_t i : charged(t))
        if (t.nodes[i].cost > 0) result.push_back(t.nodes[i].net);
      std::sort(result.begin(), result.end());
      result.erase(std::unique(result.begin(), result.end()), result.end());
      return result;
    };
    const auto signature = [&](const Term& t) {
      std::vector<Key> result;
      for (std::size_t i : charged(t)) result.push_back(t.nodes[i].sid);
      std::sort(result.begin(), result.end());
      return result;
    };
    // The open terms (other than \p ti) that can use a subnetwork of \p nets
    const auto affected = [&](std::size_t ti,
                              const std::vector<std::size_t>& nets) {
      std::vector<std::size_t> result;
      for (std::size_t net : nets) {
        auto it = net_terms.find(net);
        if (it == net_terms.end()) continue;
        for (std::size_t tj : it->second)
          if (tj != ti && std::find(open.begin(), open.end(), tj) != open.end())
            result.push_back(tj);
      }
      std::sort(result.begin(), result.end());
      result.erase(std::unique(result.begin(), result.end()), result.end());
      return result;
    };

    while (!open.empty()) {
      ++report.iterations;
      // The most expensive term given what is fixed so far (first on ties)
      std::size_t ti = open.front();
      for (std::size_t tj : open)
        if (base[tj] > base[ti]) ti = tj;
      const Term& heaviest = s.terms[ti];

      // Its factorizations of minimal cost: the optimum, and the optimum with
      // each shared subnetwork as a block if that costs the same
      std::vector<Term> candidates;
      std::vector<std::vector<Key>> signatures;
      {
        Term c = heaviest;
        optimize_term(c);
        signatures.push_back(signature(c));
        candidates.push_back(std::move(c));
      }
      const cost_t min_cost = marginal(candidates.front());
      std::size_t tried = 0;
      for (std::size_t net : heaviest.nets) {
        if (freeze->max_candidates && tried >= freeze->max_candidates) break;
        ++tried;
        Term c = heaviest;
        pool.forced.clear();
        pool.forced.insert(net);
        bool ok = true;
        try {
          optimize_term(c);
        } catch (const std::exception&) {
          ok = false;
        }
        pool.forced.clear();
        if (!ok || marginal(c) != min_cost) continue;
        auto sig = signature(c);
        if (std::find(signatures.begin(), signatures.end(), sig) !=
            signatures.end())
          continue;
        signatures.push_back(std::move(sig));
        candidates.push_back(std::move(c));
      }

      // Choose the one that lowers the cost of the remaining terms the most
      std::size_t best = 0;
      cost_t best_profit = 0;
      if (candidates.size() > 1) {
        for (std::size_t ci = 0; ci < candidates.size(); ++ci) {
          const Term& c = candidates[ci];
          std::vector<Key> added;
          for (std::size_t i : charged(c))
            if (pool.available.insert(c.nodes[i].sid).second)
              added.push_back(c.nodes[i].sid);
          cost_t profit = 0;
          for (std::size_t tj : affected(ti, nets_of(c))) {
            Term other = s.terms[tj];
            optimize_term(other);
            profit += base[tj] - marginal(other);
          }
          for (const Key& k : added) pool.available.erase(k);
          if (ci == 0 || profit > best_profit) {
            best = ci;
            best_profit = profit;
          }
        }
      }

      // Fix it
      Term& t = s.terms[ti];
      const std::vector<std::size_t> fixed_nets = nets_of(candidates[best]);
      if (best != 0) ++report.n_changed;
      unindex_term(ti);
      t = std::move(candidates[best]);
      index_term(ti);
      claim(t);
      open.erase(std::find(open.begin(), open.end(), ti));
      for (std::size_t tj : affected(ti, fixed_nets)) {
        Term other = s.terms[tj];
        optimize_term(other);
        base[tj] = marginal(other);
      }
    }
    if (total < best_total) {
      best_total = total;
      best_terms = s.terms;
    }
  }

  // Simulated annealing: uphill moves are accepted with the Metropolis
  // criterion (N. Metropolis et al., J. Chem. Phys. 21, 1087 (1953),
  // doi:10.1063/1.1699114) under a geometric cooling schedule (S. Kirkpatrick
  // et al., Science 220, 671 (1983), doi:10.1126/science.220.4598.671).
  const bool anneal = method && method->temperature.has_value();
  const bool guarded = method && (method->monotone || anneal);
  const std::optional<std::uint64_t> given_seed =
      anneal ? method->seed : (genetic ? genetic->seed : std::nullopt);
  if (anneal || genetic) {
    if (given_seed) {
      report.seed = *given_seed;
    } else {
      std::random_device device;
      report.seed = (static_cast<std::uint64_t>(device()) << 32) | device();
    }
  }
  std::mt19937_64 rng(report.seed);
  std::uniform_real_distribution<double> uniform(0.0, 1.0);
  const std::size_t n_sweeps =
      method ? method->max_iterations + (anneal ? 20 : 0) : 0;
  for (std::size_t it = 0; it < n_sweeps; ++it) {
    const bool hot = anneal && it < method->max_iterations;
    const double temperature =
        hot ? *method->temperature *
                  std::pow(method->cooling, static_cast<double>(it))
            : 0.0;
    ++report.iterations;
    std::size_t changed = 0;
    for (std::size_t ti = 0; ti < s.terms.size(); ++ti) {
      Term& t = s.terms[ti];
      if (!t.flat) continue;

      std::vector<Key> old_owned = t.owned;
      std::vector<cost_t> old_owned_cost = t.owned_cost;
      const cost_t total_before = total;
      journaling = guarded;
      journal.clear();
      journaled.clear();
      usage_journal.clear();
      release(t);

      const cost_t old_cost = marginal(t);
      Term candidate = t;
      optimize_term(candidate);
      const cost_t new_cost = marginal(candidate);
      if (!(new_cost < old_cost)) {
        journaling = false;
        set_owned(t, std::move(old_owned), std::move(old_owned_cost));
        continue;
      }
      Term old_term;
      if (guarded) old_term = t;

      // Switch to the new factorization. Terms that relied on a node of the old
      // one that no one computes anymore have to pay for it now.
      unindex_term(ti);
      t = std::move(candidate);
      index_term(ti);
      claim(t);

      std::vector<Key> worklist;
      for (const Key& k : old_owned)
        if (!pool.available.contains(k)) worklist.push_back(k);
      repair(std::move(worklist), ti);
      journaling = false;

      // The new factorization is strictly cheaper for this term given what
      // the others compute. The total may still rise if others had to take
      // over what the old factorization computed for them. With monotone
      // sweeps such a switch is undone, so that the total strictly decreases
      // with every accepted change (and the iteration cannot cycle).
      bool keep = true;
      if (guarded && !(total < total_before)) {
        // Metropolis: a move that leaves the total unchanged is always kept
        keep = hot && total == total_before;
        if (hot && total > total_before) {
          const double percent = 100.0 *
                                 (total - total_before).convert_to<double>() /
                                 total_before.convert_to<double>();
          keep = uniform(rng) < std::exp(-percent / temperature);
        }
      }
      if (!keep) {
        unindex_term(ti);
        t.nodes = std::move(old_term.nodes);
        t.result = std::move(old_term.result);
        index_term(ti);
        rollback(total_before);
        continue;
      }
      ++changed;
      if (guarded && total < best_total) {
        best_total = total;
        best_terms = s.terms;
      }
    }
    if (method->block_moves) {
      // most widely shared first
      std::vector<std::pair<std::size_t, const std::vector<std::size_t>*>>
          order;
      for (const auto& [net, terms] : net_terms)
        order.emplace_back(net, &terms);
      std::sort(order.begin(), order.end(), [](const auto& a, const auto& b) {
        if (a.second->size() != b.second->size())
          return a.second->size() > b.second->size();
        return a.first < b.first;
      });
      for (const auto& [net, terms] : order) {
        if (block_move(net, *terms)) {
          ++changed;
          ++report.n_block_moves;
        }
      }
    }
    report.n_changed += changed;
    if (total < best_total) {
      best_total = total;
      best_terms = s.terms;
    }
    if (changed == 0 && !hot) break;
  }
  s.terms = std::move(best_terms);

  if (genetic) {
    // Genetic algorithm after A. Engels-Putzka and M. Hanrath, J. Chem. Phys.
    // 134, 124106 (2011), doi:10.1063/1.3561739, Sec. III D. A state picks one
    // of the candidate factorizations of every term. The coordinate descent
    // result is the starting point (and the first candidate of every term).
    pool.available.clear();
    struct Cand {
      ExprPtr result;
      std::vector<detail::SubnetPool::Entry> nodes;
      /// distinct (id, cost) of the nodes, sorted by id
      std::vector<std::pair<Key, cost_t>> sig;
    };
    std::vector<std::size_t> flat_terms;
    for (std::size_t ti = 0; ti < s.terms.size(); ++ti)
      if (s.terms[ti].flat) flat_terms.push_back(ti);
    std::vector<std::vector<Cand>> cands(s.terms.size());
    const auto add_cand = [&](std::size_t ti, const Term& t) -> std::size_t {
      Cand c;
      c.result = t.result;
      c.nodes = t.nodes;
      for (const auto& n : t.nodes) c.sig.emplace_back(n.sid, n.cost);
      std::sort(c.sig.begin(), c.sig.end(),
                [](const auto& a, const auto& b) { return a.first < b.first; });
      c.sig.erase(std::unique(c.sig.begin(), c.sig.end(),
                              [](const auto& a, const auto& b) {
                                return a.first == b.first;
                              }),
                  c.sig.end());
      auto& v = cands[ti];
      for (std::size_t i = 0; i < v.size(); ++i) {
        if (v[i].sig.size() != c.sig.size()) continue;
        bool same = true;
        for (std::size_t j = 0; j < c.sig.size() && same; ++j)
          same = v[i].sig[j].first == c.sig[j].first;
        if (same) return i;
      }
      v.push_back(std::move(c));
      return v.size() - 1;
    };
    // Candidates: the stage-1 factorization, the optimum of the term on its
    // own and the optimum with each shared subnetwork as a block
    for (std::size_t ti : flat_terms) {
      add_cand(ti, s.terms[ti]);
      {
        Term c = s.terms[ti];
        optimize_term(c);
        add_cand(ti, c);
      }
      for (std::size_t net : s.terms[ti].nets) {
        Term c = s.terms[ti];
        pool.forced.clear();
        pool.forced.insert(net);
        bool ok = true;
        try {
          optimize_term(c);
        } catch (const std::exception&) {
          ok = false;
        }
        pool.forced.clear();
        if (ok) add_cand(ti, c);
      }
    }

    using Genome = std::vector<std::size_t>;
    struct Individual {
      Genome genes;
      cost_t cost = 0;
    };
    const std::size_t n = flat_terms.size();
    const auto cost_of = [&](const Genome& g) {
      std::unordered_set<Key> seen;
      cost_t sum = 0;
      for (std::size_t k = 0; k < n; ++k)
        for (const auto& [sid, c] : cands[flat_terms[k]][g[k]].sig)
          if (seen.insert(sid).second) sum += c;
      return sum;
    };
    const auto pick = [&](std::size_t bound) {
      return std::uniform_int_distribution<std::size_t>(0, bound - 1)(rng);
    };
    // The best factorization of term k given what the others of g compute
    const auto greedy = [&](Genome& g, std::size_t k) {
      pool.available.clear();
      for (std::size_t j = 0; j < n; ++j)
        if (j != k)
          for (const auto& e : cands[flat_terms[j]][g[j]].sig)
            pool.available.insert(e.first);
      Term c = s.terms[flat_terms[k]];
      optimize_term(c);
      pool.available.clear();
      g[k] = add_cand(flat_terms[k], c);
    };
    const auto make = [&](Genome g) {
      Individual ind;
      ind.cost = cost_of(g);
      ind.genes = std::move(g);
      return ind;
    };
    const auto random_genome = [&]() {
      Genome g(n);
      for (std::size_t k = 0; k < n; ++k)
        g[k] = pick(cands[flat_terms[k]].size());
      return g;
    };

    std::vector<Individual> population;
    population.push_back(make(Genome(n, 0)));  // the descent result
    if (genetic->population > 1) {
      Genome g(n, 0);
      for (std::size_t k = 0; k < n; ++k)
        g[k] = std::min<std::size_t>(1, cands[flat_terms[k]].size() - 1);
      population.push_back(make(std::move(g)));  // every term on its own
    }
    while (population.size() < genetic->population)
      population.push_back(make(random_genome()));

    const auto by_cost = [](const Individual& a, const Individual& b) {
      return a.cost < b.cost;
    };
    std::sort(population.begin(), population.end(), by_cost);
    for (std::size_t gen = 0; gen < genetic->generations && n > 0; ++gen) {
      ++report.iterations;
      const double rate =
          genetic->generations > 1
              ? genetic->mutation / 100.0 *
                    (1.0 - static_cast<double>(gen) /
                               static_cast<double>(genetic->generations - 1))
              : 0.0;
      std::vector<Individual> all = population;
      const std::size_t n_children = genetic->reproduction * population.size();
      for (std::size_t c = 0; c < n_children; ++c) {
        const Genome& a = population[pick(population.size())].genes;
        const Genome& b = population[pick(population.size())].genes;
        Genome child(n);
        for (std::size_t k = 0; k < n; ++k)
          child[k] = uniform(rng) < 0.5 ? a[k] : b[k];
        if (uniform(rng) < rate) {
          const std::size_t k = pick(n);
          if (uniform(rng) < 0.5)
            child[k] = pick(cands[flat_terms[k]].size());
          else
            greedy(child, k);
        }
        all.push_back(make(std::move(child)));
      }
      // equal genomes must be adjacent to be removed: order by genes on a tie
      std::stable_sort(all.begin(), all.end(),
                       [&](const Individual& a, const Individual& b) {
                         if (by_cost(a, b)) return true;
                         if (by_cost(b, a)) return false;
                         return a.genes < b.genes;
                       });
      all.erase(std::unique(all.begin(), all.end(),
                            [](const Individual& a, const Individual& b) {
                              return a.genes == b.genes;
                            }),
                all.end());
      // The best states, with a share of the remaining ones mixed in
      // (the best state is always kept)
      const std::size_t keep_other = std::min(
          {all.size() > genetic->population ? all.size() - genetic->population
                                            : 0,
           genetic->population - 1,
           static_cast<std::size_t>(genetic->exchange / 100.0 *
                                    static_cast<double>(genetic->population))});
      const std::size_t n_best =
          std::min(all.size(), genetic->population) - keep_other;
      std::vector<Individual> next(all.begin(), all.begin() + n_best);
      std::vector<Individual> rest(all.begin() + n_best, all.end());
      for (std::size_t i = 0; i < keep_other; ++i) {
        const std::size_t j = pick(rest.size());
        next.push_back(std::move(rest[j]));
        rest.erase(rest.begin() + j);
      }
      while (next.size() < genetic->population)
        next.push_back(make(random_genome()));
      std::sort(next.begin(), next.end(), by_cost);
      population = std::move(next);
    }
    const Individual& winner = population.front();
    for (std::size_t k = 0; k < n; ++k) {
      Term& t = s.terms[flat_terms[k]];
      const Cand& c = cands[flat_terms[k]][winner.genes[k]];
      t.result = c.result;
      t.nodes = c.nodes;
    }
    best_total = winner.cost;
  }

  report.cost_global = best_total.convert_to<double>();

  // Write back
  for (std::size_t r = 0; r < roots.size(); ++r)
    roots[r] = rebuild(s, root_nodes[r]);

  return report;
}

}  // namespace sequant::opt
