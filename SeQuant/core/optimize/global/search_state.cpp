#include <SeQuant/core/hash.hpp>
#include <SeQuant/core/optimize/factorize.hpp>
#include <SeQuant/core/optimize/factorize/recombine.hpp>
#include <SeQuant/core/optimize/global/detail.hpp>
#include <SeQuant/core/optimize/permutations.hpp>
#include <SeQuant/core/optimize/single_term.hpp>
#include <SeQuant/core/utility/exception.hpp>

#include <algorithm>
#include <array>
#include <limits>
#include <map>
#include <numeric>
#include <random>

namespace sequant::opt::detail::global {

SearchState::SearchState(Structure& s, const OptimizeOptions& opts, bool share,
                         GlobalOptimizationReport& report, Monitor* monitor)
    : s_(s),
      report_(report),
      monitor_(monitor),
      opts_(opts),
      cost_(global_cost_params(s, opts)),
      share_(share),
      acceptor_(opts.global->acceptance) {
  update_sums();
}

void Uses::clear() {
  of_.clear();
  occurrences_.clear();
  total_ = 0;
}

void Uses::operand(Key value, bool add) { change(value, add ? 1 : -1, 0, 0); }

void Uses::summand(Key value, const SumCharge& sum, std::size_t occurrence,
                   bool add) {
  const int step = add ? 1 : -1;
  // a root is formed once
  if (sum.is_root()) {
    change(value, 0, step, sum.addition);
    return;
  }
  const auto key = std::make_pair(value, sum.key);
  auto& counts = occurrences_[key];
  const auto most = [&counts] {
    std::uint32_t result = 0;
    for (const auto& [o, count] : counts) result = std::max(result, count);
    return static_cast<int>(result);
  };
  const int before = most();
  auto it = std::ranges::find(counts, occurrence,
                              [](const auto& c) { return c.first; });
  if (it == counts.end()) {
    SEQUANT_ASSERT(add);
    counts.emplace_back(occurrence, 1);
  } else {
    it->second += step;
    if (it->second == 0) counts.erase(it);
  }
  const int after = most();
  if (counts.empty()) occurrences_.erase(key);
  if (after != before) change(value, 0, after - before, sum.addition);
}

void Uses::change(Key value, int operands, int summands,
                  const cost_t& addition) {
  Of& of = of_[value];
  const auto charge = [&of] {
    return of.operands + of.summands >= 2 ? of.additions : cost_t{0};
  };
  total_ -= charge();
  of.operands += operands;
  of.summands += summands;
  if (summands > 0)
    of.additions += addition * cost_t{summands};
  else if (summands < 0)
    of.additions -= addition * cost_t{-summands};
  total_ += charge();
  if (of.operands == 0 && of.summands == 0) of_.erase(value);
}

namespace {

/// The key of no value
constexpr Key no_value = std::numeric_limits<Key>::max();

/// Adds up the \p summands of a sum under a symmetrizer that are images of one
/// another under \p images: the value of `S X` does not change if a term of `X`
/// is replaced by its image. Images are one intermediate in the exported code,
/// but not to the search
void add_up_images(std::vector<ExprPtr>& summands,
                   const std::vector<Image>& images) {
  // a summand up to its number
  const auto split = [](ExprPtr e) {
    canonicalize(e);
    Product::scalar_type number = 1;
    if (e->is<Product>()) {
      number = e->as<Product>().scalar();
      auto bare = std::make_shared<Product>(e->as<Product>());
      bare->scale(Product::scalar_type(1) / number);
      e = bare;
    }
    return std::pair{e, number};
  };
  struct Kept {
    ExprPtr form;
    Product::scalar_type number;
    std::size_t at;
  };
  std::unordered_multimap<std::size_t, std::size_t> by_hash;
  std::vector<Kept> kept;
  std::vector<std::pair<std::size_t, Product::scalar_type>> changed;
  std::vector<char> gone(summands.size(), 0);
  for (std::size_t j = 0; j < summands.size(); ++j) {
    bool found = false;
    // the identity comes first
    for (std::size_t p = 1; p < images.size() && !found; ++p) {
      const auto [form, number] = split(permuted(summands[j], images[p]));
      auto [it, end] = by_hash.equal_range(form->hash_value());
      for (; it != end && !found; ++it) {
        Kept& other = kept[it->second];
        if (*other.form != *form) continue;
        const Product::scalar_type sum =
            other.number + number * Product::scalar_type(images[p].sign);
        changed.emplace_back(other.at, sum / other.number);
        other.number = sum;
        gone[j] = 1;
        found = true;
      }
    }
    if (found) continue;
    const auto [form, number] = split(summands[j]->clone());
    by_hash.emplace(form->hash_value(), kept.size());
    kept.push_back({form, number, j});
  }
  if (changed.empty()) return;
  for (const auto& [at, factor] : changed) {
    if (factor == 0) {
      gone[at] = 1;
      continue;
    }
    summands[at] = ex<Constant>(factor) * summands[at];
  }
  std::size_t n = 0;
  for (std::size_t j = 0; j < summands.size(); ++j)
    if (!gone[j]) summands[n++] = summands[j];
  summands.resize(n);
}

/// Calls \p f with the objective function \p metric as a constant
template <typename F>
auto with_objective(ObjectiveFunction metric, F&& f) {
  using enum ObjectiveFunction;
  switch (metric) {
    case DenseFLOPs:
      return f(std::integral_constant<ObjectiveFunction, DenseFLOPs>{});
    case DenseSize:
      return f(std::integral_constant<ObjectiveFunction, DenseSize>{});
    case DenseTimeSpace:
      return f(std::integral_constant<ObjectiveFunction, DenseTimeSpace>{});
    default:
      throw Exception("optimize: unsupported objective function");
  }
}

/// Lets the single-term optimizer use the context of \p t while in scope (it
/// may throw, and t may not outlive that)
struct Lend {
  std::shared_ptr<void>*& slot;
  Lend(SubnetPool& pool, Term& t) : slot(pool.context) { slot = &t.dp_context; }
  ~Lend() { slot = nullptr; }
};

}  // namespace

std::vector<std::vector<std::size_t>> SearchState::shared_users() const {
  std::vector<std::vector<std::size_t>> result;
  if (!share_) return result;
  for (const auto& [key, terms] : users_) {
    if (terms.size() < 2) continue;
    std::vector<std::size_t> users = terms;
    sort_unique(users);
    if (users.size() > 1) result.push_back(std::move(users));
  }
  std::ranges::sort(result, [](const auto& a, const auto& b) {
    return a.size() != b.size() ? a.size() > b.size() : a < b;
  });
  // many intermediates have the same users
  result.erase(std::unique(result.begin(), result.end()), result.end());
  return result;
}

void SearchState::optimize_term(Term& t) {
  // the search tries the same moves over and over, mostly in an unchanged
  // neighborhood
  const bool cacheable = pool_.forced.empty();
  if (const Optimized* last = t.optimized.get();
      cacheable && last && last->flat == t.flat &&
      pool_.answers_hold(last->queries)) {
    t.result = last->result;
    t.nodes = last->nodes;
    pool_.seen_nets = last->seen_nets;
    return;
  }
  pool_.used.clear();
  pool_.queries = {};
  {
    Lend const lend{pool_, t};
    t.result = with_objective(opts_.objective_function, [&](auto metric) {
      return opt::single_term_opt<decltype(metric)::value>(
          t.flat->as<Product>(), opts_.idx_to_extent, opts_.CSE.subnet, cost_,
          nullptr, &pool_, &t.externals);
    });
  }
  t.nodes = pool_.used;
  if (cacheable) {
    sort_unique(pool_.queries.ids);
    sort_unique(pool_.queries.unknown);
    t.optimized = std::make_shared<const Optimized>(
        Optimized{t.flat, t.result, t.nodes, pool_.seen_nets, pool_.queries});
  }
}

TermLattice SearchState::lattice(Term& t) {
  container::svector<ExprPtr> tensors;
  for (const ExprPtr& f : t.flat->as<Product>().factors())
    if (is_tensor_factor(*f)) tensors.push_back(f);
  TermLattice result;
  {
    Lend const lend{pool_, t};
    struct Request {
      TermLattice*& slot;
      ~Request() { slot = nullptr; }
    } const request{pool_.lattice = &result};
    with_objective(opts_.objective_function, [&](auto metric) {
      return opt::detail::single_term_opt<decltype(metric)::value>(
          TensorNetwork{tensors}, opts_.idx_to_extent, opts_.CSE.subnet, cost_,
          nullptr, &pool_, &t.externals);
    });
  }
  return result;
}

bool SearchState::optimize_term_with_block(Term& t, std::size_t net) {
  pool_.forced.clear();
  pool_.forced.insert(net);
  bool ok = true;
  try {
    optimize_term(t);
  } catch (const std::exception&) {
    ok = false;
  }
  pool_.forced.clear();
  return ok;
}

// A node that is available is free, and so is everything below it. The root
// is always evaluated. Each key counts once.
std::vector<std::size_t> SearchState::charged(const Term& t) const {
  std::vector<char> free_below(t.nodes.size(), 0);
  std::vector<std::size_t> result;
  std::vector<Key> seen;
  for (std::size_t i = 0; i < t.nodes.size(); ++i) {
    const auto& n = t.nodes[i];
    const bool has_parent = n.parent >= 0;
    free_below[i] = (has_parent &&
                     (free_below[n.parent] || pool_.available.contains(n.sid)))
                        ? 1
                        : 0;
    if (!free_below[i] &&
        std::find(seen.begin(), seen.end(), n.sid) == seen.end()) {
      seen.push_back(n.sid);
      result.push_back(i);
    }
  }
  return result;
}

cost_t SearchState::marginal(const Term& t) const {
  cost_t sum = 0;
  for (std::size_t i : charged(t)) sum += t.nodes[i].cost;
  return sum;
}

Key SearchState::own_key(const Term& t, Key sid) {
  if (share_) return sid;
  // Keys of the nodes of different terms must not collide
  return own_keys_.try_emplace({sid, index_of(t)}, own_keys_.size() + 1)
      .first->second;
}

void SearchState::log_usage(const Key& k) {
  if (!logging()) return;
  auto it = usage_.find(k);
  log_.push_back(UsageChange{
      k, it == usage_.end() ? std::nullopt : std::optional<Usage>(it->second)});
}

std::size_t SearchState::add_alternative(std::size_t sum,
                                         SumAlternative alternative,
                                         const IndexSet& externals,
                                         std::size_t owner) {
  AlternativeAdded added{.sum = sum,
                         .n_nodes = s_.nodes.size(),
                         .n_terms = s_.terms.size(),
                         .n_alternatives = s_.alternatives.size(),
                         .n_charges = s_.sum_charges.size()};
  added.charge = s_.charge_of_node.at(sum);
  added.n_summands = s_.sum_charges[added.charge].plain.size();
  const std::size_t id = attach_alternative(
      s_, opts_, sum, std::move(alternative), externals, owner);
  extend_charge(added.charge, id);
  price_sum_factors(s_, opts_, added.n_nodes);
  if (logging()) log_.push_back(added);
  for (std::size_t ti = added.n_terms; ti < s_.terms.size(); ++ti)
    mark_changed(ti);
  charged_.resize(s_.sum_charges.size());
  for (std::size_t c = added.n_charges; c < s_.sum_charges.size(); ++c)
    init_sum(c);
  return id;
}

void SearchState::extend_charge(std::size_t c, std::size_t id) {
  SumCharge& charge = s_.sum_charges[c];
  std::vector<std::size_t> terms{s_.alternatives[id].replacement};
  const auto& siblings = s_.alternatives[id].siblings;
  terms.insert(terms.end(), siblings.begin(), siblings.end());
  for (std::size_t ti : terms) {
    const std::size_t k = charge.plain.size();
    // a replacement is a contraction
    charge.plain.push_back(0);
    Term& t = s_.terms[ti];
    t.site = c;
    for (const auto* ids : {&t.needs, &t.unless})
      for (std::size_t a : *ids) s_.alternatives[a].charges.emplace_back(c, k);
    t.in_charges.emplace_back(c, k);
    charged_[c].formed.push_back(0);
  }
}

void SearchState::remove_alternative(const AlternativeAdded& added) {
  const auto is_new_alternative = [&](std::size_t b) {
    return b >= added.n_alternatives;
  };
  for (std::size_t a = added.n_alternatives; a < s_.alternatives.size(); ++a) {
    const Alternative& alternative = s_.alternatives[a];
    for (std::size_t ti : alternative.affects)
      if (ti < added.n_terms)
        std::erase_if(s_.terms[ti].unless, is_new_alternative);
    for (std::size_t other : alternative.conflicts)
      if (other < added.n_alternatives)
        std::erase_if(s_.alternatives[other].conflicts, is_new_alternative);
  }
  // those that take out the whole sum know the new terms and the new summand
  std::vector<std::size_t> outer;
  for (std::size_t ti = added.n_terms; ti < s_.terms.size(); ++ti)
    for (const auto* ids : {&s_.terms[ti].needs, &s_.terms[ti].unless})
      for (std::size_t a : *ids)
        if (!is_new_alternative(a)) outer.push_back(a);
  sort_unique(outer);
  for (std::size_t a : outer) {
    std::erase_if(s_.alternatives[a].affects,
                  [&](std::size_t ti) { return ti >= added.n_terms; });
    std::erase_if(s_.alternatives[a].charges, [&](const auto& part) {
      return part.first >= added.n_charges ||
             (part.first == added.charge && part.second != Alternative::npos &&
              part.second >= added.n_summands);
    });
  }
  // what was added is not selected, hence costs nothing
  for (std::size_t c = added.n_charges; c < charged_.size(); ++c)
    SEQUANT_ASSERT(!charged_[c].cost);
  s_.sum_charges[added.charge].plain.resize(added.n_summands);
  charged_[added.charge].formed.resize(added.n_summands);
  for (std::size_t n = added.n_nodes; n < s_.nodes.size(); ++n)
    s_.charge_of_node.erase(n);
  // what was added is at the end
  auto& children = s_.nodes[added.sum].children;
  while (!children.empty() && children.back() >= added.n_nodes)
    children.pop_back();
  s_.nodes.resize(added.n_nodes);
  s_.terms.resize(added.n_terms);
  s_.alternatives.resize(added.n_alternatives);
  s_.sum_charges.resize(added.n_charges);
  charged_.resize(added.n_charges);
}

void SearchState::mark_changed(std::size_t ti) {
  // a copy of a term must not claim or release
  SEQUANT_ASSERT(ti < s_.terms.size());
  if (is_changed_.size() <= ti) is_changed_.resize(s_.terms.size(), 0);
  if (is_changed_[ti]) return;
  is_changed_[ti] = 1;
  changed_.push_back(ti);
}

void SearchState::log_ownership(const Term& t) {
  mark_changed(index_of(t));
  if (!logging()) return;
  log_.push_back(
      OwnershipChange{index_of(t), t.owned, t.owned_cost, t.owned_children});
}

void SearchState::use(Key value, std::size_t sum, bool add) {
  if (sum == Alternative::npos)
    uses_.operand(value, add);
  else
    uses_.summand(value, s_.sum_charges[sum], sum, add);
  if (logging()) log_.push_back(UseChange{value, sum, add});
}

void SearchState::log_term(std::size_t ti) {
  mark_changed(ti);
  if (!logging()) return;
  const Term& t = s_.terms[ti];
  log_.push_back(
      TermChange{ti, t.flat, t.flat_saved, t.result, t.active, t.nodes});
}

void SearchState::pay(const Term& t) {
  for (std::size_t k = 0; k < t.owned.size(); ++k) {
    log_usage(t.owned[k]);
    Usage& u = usage_[t.owned[k]];
    if (u.count++ == 0) {
      u.cost = t.owned_cost[k];
      u.children = t.owned_children[k];
      total_ += u.cost;
      require_representable(total_);
      if (share_) pool_.available.insert(t.owned[k]);
      for (const Key child : u.children)
        if (child != no_value) use(child, Alternative::npos, true);
    }
  }
  // the value of the term itself is the first one it owns
  if (!t.owned.empty()) {
    SEQUANT_ASSERT(t.site != Alternative::npos);
    use(t.owned.front(), t.site, true);
  }
}

void SearchState::claim(Term& t) {
  log_ownership(t);
  t.owned.clear();
  t.owned_cost.clear();
  t.owned_children.clear();
  for (std::size_t i : charged(t)) {
    t.owned.push_back(own_key(t, t.nodes[i].sid));
    t.owned_cost.push_back(t.nodes[i].cost);
    std::array<Key, 2> children{no_value, no_value};
    std::size_t n = 0;
    for (std::size_t j = i + 1; j < t.nodes.size(); ++j)
      if (t.nodes[j].parent == static_cast<int>(i)) {
        SEQUANT_ASSERT(n < children.size());
        children[n++] = own_key(t, t.nodes[j].sid);
      }
    t.owned_children.push_back(children);
  }
  pay(t);
}

std::vector<Key> SearchState::release(Term& t) {
  log_ownership(t);
  std::vector<Key> dropped;
  if (!t.owned.empty()) use(t.owned.front(), t.site, false);
  for (const Key& k : t.owned) {
    log_usage(k);
    auto it = usage_.find(k);
    SEQUANT_ASSERT(it != usage_.end() && it->second.count > 0);
    if (--it->second.count == 0) {
      total_ -= it->second.cost;
      const std::array<Key, 2> children = it->second.children;
      for (const Key child : children)
        if (child != no_value) use(child, Alternative::npos, false);
      usage_.erase(it);
      pool_.available.erase(k);
      dropped.push_back(k);
    }
  }
  t.owned.clear();
  t.owned_cost.clear();
  t.owned_children.clear();
  return dropped;
}

void SearchState::set_owned(Term& t, std::vector<Key> keys,
                            std::vector<cost_t> costs,
                            std::vector<std::array<Key, 2>> children) {
  release(t);
  t.owned = std::move(keys);
  t.owned_cost = std::move(costs);
  t.owned_children = std::move(children);
  pay(t);
}

std::vector<Key> SearchState::unavailable(const std::vector<Key>& keys) const {
  std::vector<Key> result;
  for (const Key& k : keys)
    if (!pool_.available.contains(k)) result.push_back(k);
  return result;
}

void SearchState::repair(std::vector<Key> worklist, std::size_t exclude) {
  std::size_t guard = 0;
  while (!worklist.empty() && ++guard <= 1000000) {
    const Key x = worklist.back();
    worklist.pop_back();
    auto uit = users_.find(x);
    if (uit == users_.end()) continue;
    const std::vector<std::size_t> affected = uit->second;
    for (std::size_t ui : affected) {
      if (ui == exclude) continue;
      Term& u = s_.terms[ui];
      std::vector<Key> before = u.owned;
      const std::vector<Key> dropped = release(u);
      claim(u);
      if (u.owned != before) {
        for (const Key& k : dropped)
          if (!pool_.available.contains(k)) worklist.push_back(k);
      }
    }
  }
}

void SearchState::index_term(std::size_t ti) {
  for (const auto& n : s_.terms[ti].nodes) {
    auto& v = users_[n.sid];
    if (std::find(v.begin(), v.end(), ti) == v.end()) v.push_back(ti);
  }
}

void SearchState::unindex_term(std::size_t ti) {
  for (const auto& n : s_.terms[ti].nodes) {
    auto it = users_.find(n.sid);
    if (it == users_.end()) continue;
    auto& v = it->second;
    v.erase(std::remove(v.begin(), v.end(), ti), v.end());
    if (v.empty()) users_.erase(it);
  }
}

void SearchState::replace_term(std::size_t ti, Term&& t) {
  log_term(ti);
  unindex_term(ti);
  s_.terms[ti] = std::move(t);
  index_term(ti);
}

void SearchState::adopt_factorization(std::size_t ti, Term&& from) {
  Term& t = s_.terms[ti];
  log_term(ti);
  unindex_term(ti);
  t.nodes = std::move(from.nodes);
  t.result = std::move(from.result);
  index_term(ti);
}

SearchState::Checkpoint SearchState::checkpoint() {
  ++n_checkpoints_;
  return {.position = log_.size(), .total = total_};
}

void SearchState::commit([[maybe_unused]] const Checkpoint& start) {
  SEQUANT_ASSERT(logging() && start.position <= log_.size());
  if (--n_checkpoints_ == 0) log_.clear();
}

void SearchState::rollback(const Checkpoint& start) {
  SEQUANT_ASSERT(logging() && start.position <= log_.size());
  struct Undo {
    SearchState& state;
    void operator()(UsageChange& c) const {
      if (c.before) {
        state.usage_[c.key] = *c.before;
        if (state.share_) state.pool_.available.insert(c.key);
      } else {
        state.usage_.erase(c.key);
        state.pool_.available.erase(c.key);
      }
    }
    void operator()(OwnershipChange& c) const {
      state.mark_changed(c.term);
      Term& t = state.s_.terms[c.term];
      t.owned = std::move(c.owned);
      t.owned_cost = std::move(c.owned_cost);
      t.owned_children = std::move(c.owned_children);
    }
    void operator()(UseChange& c) const {
      if (c.sum == Alternative::npos)
        state.uses_.operand(c.value, !c.add);
      else
        state.uses_.summand(c.value, state.s_.sum_charges[c.sum], c.sum,
                            !c.add);
    }
    void operator()(TermChange& c) const {
      state.mark_changed(c.term);
      Term& t = state.s_.terms[c.term];
      state.unindex_term(c.term);
      t.flat = std::move(c.flat);
      t.flat_saved = std::move(c.flat_saved);
      t.result = std::move(c.result);
      t.active = c.active;
      t.nodes = std::move(c.nodes);
      state.index_term(c.term);
    }
    void operator()(SumsChange& c) const { state.update_sums(c.charges); }
    void operator()(AlternativeAdded& c) const { state.remove_alternative(c); }
  };
  while (log_.size() > start.position) {
    std::visit(Undo{*this}, log_.back());
    log_.pop_back();
  }
  total_ = start.total;
  --n_checkpoints_;
}

bool SearchState::alternative_move(std::size_t a) {
  return alternatives_move({a});
}

bool SearchState::alternatives_move(const std::vector<std::size_t>& as,
                                    bool judged) {
  // a single one that is selected is given up
  const bool give_up = as.size() == 1 && selected(as.front());
  std::vector<std::size_t> flips;
  for (std::size_t a : as) {
    if (!give_up && selected(a)) continue;
    flips.push_back(a);
    if (give_up) continue;
    for (std::size_t other : s_.alternatives[a].conflicts)
      if (selected(other)) flips.push_back(other);
  }
  sort_unique(flips);
  std::vector<std::size_t> affected;
  std::vector<std::pair<std::size_t, std::size_t>> charges;
  for (std::size_t f : flips) {
    const auto& terms = s_.alternatives[f].affects;
    affected.insert(affected.end(), terms.begin(), terms.end());
    const auto& sums = s_.alternatives[f].charges;
    charges.insert(charges.end(), sums.begin(), sums.end());
  }
  sort_unique(affected);
  sort_unique(charges);
  const auto chosen = [&](std::size_t b) {
    return selected(b) != (std::ranges::binary_search(flips, b));
  };
  std::vector<std::size_t> from, to;
  for (std::size_t ti : affected)
    if (const Term& t = s_.terms[ti]; t.active != is_live(t, chosen))
      (t.active ? from : to).push_back(ti);
  // nothing changes if the alternative is inside one that is not selected
  if (from.empty() && to.empty()) return false;

  const cost_t old_total = total();
  const Checkpoint start = checkpoint();
  // logged first, such that it is undone once the terms are restored
  log_.push_back(SumsChange{charges});
  for (const auto& side : {from, to})
    for (std::size_t ti : side) log_term(ti);
  std::vector<Key> worklist;
  bool ok = true;
  try {
    for (std::size_t ti : from) {
      Term& t = s_.terms[ti];
      for (const Key& k : release(t)) worklist.push_back(k);
      unindex_term(ti);
      set_active(t, false);
    }
    for (std::size_t ti : to) {
      Term& t = s_.terms[ti];
      set_active(t, true);
      if (!t.flat) continue;
      optimize_term(t);
      index_term(ti);
      claim(t);
    }
    // A term was ordered before those that come after it claimed what they
    // compute. Moves that are made of several steps are worth ordering it again
    if (!judged)
      for (std::size_t ti : to) {
        Term& t = s_.terms[ti];
        if (!t.flat) continue;
        for (const Key& k : release(t)) worklist.push_back(k);
        unindex_term(ti);
        optimize_term(t);
        index_term(ti);
        claim(t);
      }
  } catch (const std::exception&) {
    ok = false;
  }
  if (ok)
    repair(unavailable(worklist), std::numeric_limits<std::size_t>::max());
  update_sums(charges);

  if (ok && (!judged || acceptor_.keep(old_total, total()))) {
    commit(start);
    return true;
  }
  rollback(start);
  return false;
}

void SearchState::repair_sum(const SumSite& site, const IndexSet& added) {
  // those given up by the move, and what has been factored in the meantime
  for (std::size_t c : s_.nodes[site.sum].children) {
    if (s_.nodes[c].kind != Node::Kind::Term) continue;
    const std::size_t a = s_.terms[s_.nodes[c].term].replaces;
    if (a != Alternative::npos && !selected(a)) alternative_move(a);
  }
  IndexSet reserved = site.reserved;
  reserved.insert(added.begin(), added.end());
  factor_moves(site.sum, site.externals, site.symmetrizer, site.owner,
               /*all=*/true, reserved);
}

std::size_t SearchState::factor_moves(bool all) {
  if (!allow_factor_moves_ || !allows_factor_moves(opts_)) return 0;
  std::size_t kept = 0;
  stage(Monitor::Stage::FactorMoves);
  for (std::size_t r = 0; r < s_.roots.size(); ++r)
    kept += factor_moves(s_.roots[r], s_.root_externals[r],
                         s_.root_symmetrizers[r], Alternative::npos, all);
  // the sums inside terms, including those of terms that the moves add
  for (std::size_t r = 0; r < s_.roots.size(); ++r) {
    const std::size_t root = s_.roots[r];
    // a root can be a single product, with sums inside
    if (s_.nodes[root].kind == Node::Kind::Term)
      kept += factor_inner_sums(root, s_.root_externals[r], all);
    else
      for (std::size_t k = 0; k < s_.nodes[root].children.size(); ++k)
        kept += factor_inner_sums(s_.nodes[root].children[k],
                                  s_.root_externals[r], all);
  }
  if (all) kept += joint_factor_moves();
  return kept;
}

void SearchState::collect_indices(std::size_t n, IndexSet& indices) const {
  const Node& node = s_.nodes[n];
  const auto add = [&indices](const ExprPtr& e) {
    e->visit(
        [&indices](const ExprPtr& atom) {
          if (!atom->is<Tensor>()) return;
          for (const Index& i : atom->as<Tensor>().const_braketaux())
            if (i.nonnull()) indices.insert(i);
        },
        /*atoms_only=*/true);
  };
  if (node.kind == Node::Kind::Other) add(node.expr);
  if (node.kind == Node::Kind::Term) add(s_.terms[node.term].result);
  for (std::size_t c : node.children) collect_indices(c, indices);
}

IndexSet SearchState::around_sum(std::size_t n, std::size_t i,
                                 const IndexSet& reserved) const {
  // what the term and the other sums in it use
  IndexSet around = reserved;
  s_.terms[s_.nodes[n].term].result->visit(
      [&around](const ExprPtr& atom) {
        if (!atom->is<Tensor>()) return;
        for (const Index& j : atom->as<Tensor>().const_braketaux())
          if (j.nonnull()) around.insert(j);
      },
      /*atoms_only=*/true);
  for (std::size_t j = 0; j < s_.nodes[n].children.size(); ++j)
    if (j != i) collect_indices(s_.nodes[n].children[j], around);
  return around;
}

IndexSet SearchState::sum_externals(const Term& t, std::size_t i) {
  // what its placeholder carries
  IndexSet externals;
  carried_atoms(externals, t.sub_placeholders[i]->as<Tensor>().braketaux());
  return externals;
}

std::size_t SearchState::factor_inner_sums(std::size_t n,
                                           const IndexSet& reserved, bool all) {
  if (s_.nodes[n].kind != Node::Kind::Term) return 0;
  const std::size_t owner = s_.nodes[n].term;
  const std::size_t n_sums = s_.nodes[n].children.size();
  std::size_t kept = 0;
  for (std::size_t i = 0; i < n_sums; ++i) {
    if (!s_.terms[owner].active) break;
    const std::size_t sum = s_.nodes[n].children[i];
    const IndexSet around = around_sum(n, i, reserved);
    const IndexSet externals = sum_externals(s_.terms[owner], i);
    kept += factor_moves(sum, externals, {}, owner, all, around);
    for (std::size_t k = 0; k < s_.nodes[sum].children.size(); ++k)
      kept += factor_inner_sums(s_.nodes[sum].children[k], around, all);
  }
  return kept;
}

namespace {

/// The label of \p t and the spaces of its indices
std::wstring kind_of(const Tensor& t) {
  std::wstring kind(t.label());
  for (const Index& i : t.const_braketaux()) {
    kind += L' ';
    if (i.nonnull()) kind += i.space().base_key();
  }
  return kind;
}

/// What a proposal is made of, coarsely: only for grouping proposals that are
/// then priced, hence two different ones may have the same. One entry per
/// tensor factor, one per sum factor, and one for all of them together
std::vector<std::wstring> factor_kinds(const ExprPtr& replacement) {
  std::vector<std::wstring> kinds;
  if (replacement->is<Sum>()) {
    for (const ExprPtr& part : replacement->as<Sum>().summands())
      for (std::wstring& kind : factor_kinds(part))
        kinds.push_back(std::move(kind));
    sort_unique(kinds);
    return kinds;
  }
  if (!replacement->is<Product>()) return kinds;
  for (const ExprPtr& f : replacement->as<Product>().factors()) {
    std::vector<std::wstring> tensors;
    f->visit(
        [&tensors](const ExprPtr& atom) {
          if (atom->is<Tensor>())
            tensors.push_back(kind_of(atom->as<Tensor>()));
        },
        /*atoms_only=*/true);
    if (tensors.empty()) continue;
    if (f->is<Tensor>()) {
      kinds.push_back(std::move(tensors.front()));
      continue;
    }
    sort_unique(tensors);
    std::wstring kind = L"(";
    for (const std::wstring& t : tensors) kind += t + L',';
    kinds.push_back(std::move(kind));
  }
  sort_unique(kinds);
  if (kinds.size() > 1) {
    std::wstring all;
    for (const std::wstring& kind : kinds) all += kind + L';';
    kinds.push_back(std::move(all));
  }
  return kinds;
}

}  // namespace

std::size_t SearchState::hash_of(const FactorOut& f) {
  std::size_t h = f.replacement->hash_value();
  hash::combine(h, f.sum);
  hash::range(h, f.summands.begin(), f.summands.end());
  return h;
}

std::size_t SearchState::signature(const std::vector<FactorOut>& move) {
  std::size_t result = 0;
  for (const FactorOut& f : move) hash::combine(result, hash_of(f));
  return result;
}

SearchState::RejectedMove* SearchState::find_rejected(
    RejectedMoves& rejected, std::size_t signature,
    const std::vector<FactorOut>& move) {
  auto [it, end] = rejected.equal_range(signature);
  for (; it != end; ++it)
    if (it->second.move == move) return &it->second;
  return nullptr;
}

void SearchState::reject(RejectedMoves& rejected, RejectedMove* known,
                         std::size_t signature,
                         std::vector<FactorOut> move) const {
  if (known)
    known->total = total();
  else
    rejected.emplace(signature,
                     RejectedMove{.move = std::move(move), .total = total()});
}

std::size_t SearchState::retry_joint_factor_moves() {
  if (!allow_factor_moves_ || !allows_factor_moves(opts_)) return 0;
  return joint_factor_moves(/*retry=*/true);
}

std::size_t SearchState::joint_factor_moves(bool retry) {
  // an alternative that a sum has already, or one that is proposed for it
  struct Candidate {
    Discovery found;
    std::size_t id = Alternative::npos;
  };
  std::vector<Candidate> candidates;
  // what a candidate takes out, and a value that the summands it replaces
  // compute (0 for any): the users of a value are a group of their own
  std::map<std::pair<Key, std::wstring>, std::vector<std::size_t>> groups;
  const auto offer = [&](const SumSite& site, const ExprPtr& replacement,
                         Candidate candidate) {
    const SumAlternative& a = candidate.found.alternative;
    std::vector<Key> values{0};
    for (std::size_t k : a.summands) {
      const Node& node = s_.nodes[s_.nodes[site.sum].children[k]];
      if (node.kind != Node::Kind::Term) continue;
      for (const SubnetPool::Entry& e : s_.terms[node.term].nodes)
        values.push_back(e.sid);
    }
    sort_unique(values);
    for (const std::wstring& kind : factor_kinds(replacement))
      for (const Key& value : values)
        groups[{value, kind}].push_back(candidates.size());
    candidates.push_back(std::move(candidate));
  };
  for (const SumSite& site : sum_sites()) {
    for (std::size_t c : s_.nodes[site.sum].children) {
      if (s_.nodes[c].kind != Node::Kind::Term) continue;
      const std::size_t a = s_.terms[s_.nodes[c].term].replaces;
      if (a == Alternative::npos || selected(a)) continue;
      Candidate existing;
      existing.id = a;
      existing.found.sum = site.sum;
      existing.found.owner = site.owner;
      existing.found.alternative.summands = s_.alternatives[a].summands;
      offer(site, s_.alternatives[a].expr, std::move(existing));
    }
    for (SumAlternative& proposal :
         factor_proposals(s_, opts_, site.sum, site.externals, site.symmetrizer,
                          nullptr, site.reserved)) {
      const ExprPtr replacement = proposal.replacement;
      offer(site, replacement,
            {.found = {.sum = site.sum,
                       .owner = site.owner,
                       .externals = site.externals,
                       .alternative = std::move(proposal)}});
    }
  }

  // the indices in use around every sum, to which those of what gets added
  // are added for all sums: they are few, being names of dummies
  std::unordered_map<std::size_t, SumSite> site_of;
  for (SumSite& site : sum_sites(/*inactive=*/true)) {
    const std::size_t sum = site.sum;
    site_of.emplace(sum, std::move(site));
  }
  IndexSet added;

  // many values have the same users
  std::set<std::vector<std::size_t>> seen;
  std::vector<std::vector<Candidate*>> order;
  for (const auto& [key, members] : groups) {
    if (members.size() < 2 || !seen.insert(members).second) continue;
    auto& group = order.emplace_back();
    for (std::size_t p : members) group.push_back(&candidates[p]);
  }
  if (acceptor_.explore()) acceptor_.shuffle(order);
  std::size_t kept = 0;
  stage(Monitor::Stage::JointFactorMoves, order.size());
  // what is to be tried of a group
  struct Plan {
    std::vector<Candidate*> chosen = {};
    std::vector<FactorOut> move = {};
    std::size_t hash = 0;
    RejectedMove* known = nullptr;
  };
  // changes nothing but the acceptor()
  const auto plan = [&](std::vector<Candidate*> group) -> std::optional<Plan> {
    if (acceptor_.explore()) acceptor_.shuffle(group);
    // those that replace the most first, and no two of them the same summand
    else
      std::ranges::stable_sort(group, std::greater{}, [](const Candidate* c) {
        return c->found.alternative.summands.size();
      });
    std::map<std::size_t, std::set<std::size_t>> taken;  // sum -> summands
    Plan result;
    for (Candidate* p : group) {
      const Discovery& d = p->found;
      std::set<std::size_t>& of_sum = taken[d.sum];
      if (std::ranges::any_of(d.alternative.summands, [&of_sum](std::size_t k) {
            return of_sum.contains(k);
          }))
        continue;
      of_sum.insert(d.alternative.summands.begin(),
                    d.alternative.summands.end());
      result.chosen.push_back(p);
    }
    // one alone has been tried already
    if (result.chosen.size() < 2) return std::nullopt;
    // most of what did not pay before does not pay now, and trying it takes
    // long, hence the heuristic to leave it until the search has settled
    for (const Candidate* c : result.chosen)
      result.move.push_back(
          {.sum = c->found.sum,
           .summands = c->found.alternative.summands,
           .replacement = c->id == Alternative::npos
                              ? c->found.alternative.replacement
                              : s_.alternatives[c->id].expr});
    // the group is ordered by chance where the acceptor() explores
    std::ranges::stable_sort(result.move, {}, hash_of);
    result.hash = signature(result.move);
    result.known =
        find_rejected(rejected_joint_moves_, result.hash, result.move);
    if (retry ? !result.known || result.known->total == total()
              : result.known && !acceptor_.explore())
      return std::nullopt;
    return result;
  };
  // tries the move, and keeps it if that pays
  const auto trial = [&](const std::vector<Candidate*>& chosen) {
    const Checkpoint start = checkpoint();
    std::vector<std::size_t> as, new_ids;
    std::vector<Candidate*> new_ones;
    IndexSet in_group = added;
    for (Candidate* c : chosen) {
      std::size_t a = c->id;
      if (a == Alternative::npos) {
        IndexSet around = site_of.at(c->found.sum).reserved;
        around.insert(in_group.begin(), in_group.end());
        SumAlternative alternative = c->found.alternative;
        if (ExprPtr renamed = without_clashes(alternative.replacement,
                                              c->found.externals, around))
          alternative.replacement = std::move(renamed);
        collect_tensor_indices(alternative.replacement, in_group);
        a = add_alternative(c->found.sum, std::move(alternative),
                            c->found.externals, c->found.owner);
        new_ones.push_back(c);
        new_ids.push_back(a);
      }
      if (!selected(a)) as.push_back(a);
    }
    bool keep = as.size() > 1 && alternatives_move(as);
    if (!keep && as.size() > 1) {
      // what the move leaves over may have to be factored anew before it pays
      std::set<std::size_t> sums;
      std::size_t n_summands = 0;
      for (const Candidate* c : chosen)
        if (sums.insert(c->found.sum).second)
          n_summands += summand_count(c->found.sum);
      if (affordable(n_summands)) {
        const cost_t old_total = total();
        const Checkpoint repaired = checkpoint();
        keep = alternatives_move(as, /*judged=*/false);
        if (keep) {
          for (std::size_t sum : sums) repair_sum(site_of.at(sum), in_group);
          keep = acceptor_.keep(old_total, total());
        }
        if (keep)
          commit(repaired);
        else
          rollback(repaired);
      }
    }
    if (keep) {
      commit(start);
      kept += as.size();
      // other groups that have them must not add them again
      for (std::size_t n = 0; n < new_ones.size(); ++n)
        new_ones[n]->id = new_ids[n];
      added = std::move(in_group);
      if (acceptor_.annealing()) save_if_best();
    } else {
      rollback(start);
    }
    return keep;
  };
  for (std::vector<Candidate*>& group : order) {
    progress();
    std::optional<Plan> p = plan(std::move(group));
    if (p && !trial(p->chosen))
      reject(rejected_joint_moves_, p->known, p->hash, std::move(p->move));
  }
  return kept;
}

std::size_t SearchState::summand_count(std::size_t sum) const {
  // the terms of the alternatives come after the summands
  const std::vector<std::size_t>& children = s_.nodes[sum].children;
  return std::ranges::partition_point(children,
                                      [this](std::size_t n) {
                                        const Node& node = s_.nodes[n];
                                        return node.kind != Node::Kind::Term ||
                                               s_.terms[node.term].replaces ==
                                                   Alternative::npos;
                                      }) -
         children.begin();
}

bool SearchState::affordable(std::size_t n_summands) {
  const std::optional<std::size_t> limit =
      opts_.global->max_summands_for_costly_moves;
  return !limit || n_summands <= *limit ||
         acceptor_.explore(double(std::max<std::size_t>(*limit, 1)) /
                           double(n_summands));
}

void SearchState::repair_within(const std::vector<std::size_t>& nodes,
                                const IndexSet& reserved, IndexSet& added) {
  for (std::size_t n : nodes) {
    const std::size_t owner = s_.nodes[n].term;
    for (std::size_t i = 0; i < s_.nodes[n].children.size(); ++i) {
      if (!s_.terms[owner].active) break;
      IndexSet around = reserved;
      around.insert(added.begin(), added.end());
      repair_sum({.sum = s_.nodes[n].children[i],
                  .owner = owner,
                  .externals = sum_externals(s_.terms[owner], i),
                  .reserved = around_sum(n, i, around)},
                 added);
    }
  }
}

std::size_t SearchState::switch_moves() {
  if (!allow_factor_moves_ || !allows_factor_moves(opts_)) return 0;
  struct Candidate {
    SumAlternative proposal;
    std::vector<std::size_t> summands;
    std::size_t id = Alternative::npos;
    /// the nodes of the terms of the alternative among the summands of the sum
    std::vector<std::size_t> nodes = {};
  };
  std::size_t kept = 0;
  IndexSet added;
  stage(Monitor::Stage::SwitchMoves);
  for (const SumSite& site : sum_sites()) {
    // a move for an earlier sum can have given up the term that has this one
    if (site.owner != Alternative::npos && !s_.terms[site.owner].active)
      continue;
    if (!affordable(summand_count(site.sum))) continue;
    std::vector<Candidate> candidates;
    std::map<std::size_t, std::size_t> existing;  // alternative -> candidate
    for (std::size_t n : s_.nodes[site.sum].children) {
      if (s_.nodes[n].kind != Node::Kind::Term) continue;
      const std::size_t a = s_.terms[s_.nodes[n].term].replaces;
      if (a == Alternative::npos) continue;
      const auto [it, is_new] = existing.try_emplace(a, candidates.size());
      if (is_new)
        candidates.push_back(
            {.proposal = {}, .summands = s_.alternatives[a].summands, .id = a});
      candidates[it->second].nodes.push_back(n);
    }
    for (SumAlternative& proposal :
         factor_proposals(s_, opts_, site.sum, site.externals, site.symmetrizer,
                          nullptr, site.reserved)) {
      auto summands = proposal.summands;
      candidates.push_back(
          {.proposal = std::move(proposal), .summands = std::move(summands)});
    }
    if (candidates.size() < 2) continue;

    std::map<std::size_t, std::vector<std::size_t>> by_summand;
    for (std::size_t c = 0; c < candidates.size(); ++c)
      for (std::size_t k : candidates[c].summands) by_summand[k].push_back(c);
    const auto is_selected = [&](std::size_t c) {
      return candidates[c].id != Alternative::npos &&
             selected(candidates[c].id);
    };
    // The selected ones per summand, such that in_the_way() need not look
    // through all that share a summand. Stale once a move changes the selection
    std::map<std::size_t, std::vector<std::size_t>> selected_by_summand;
    bool stale = true;
    // the selected ones that replace a summand that c replaces
    const auto in_the_way = [&](std::size_t c) {
      if (stale) {
        selected_by_summand.clear();
        for (std::size_t d = 0; d < candidates.size(); ++d)
          if (is_selected(d))
            for (std::size_t k : candidates[d].summands)
              selected_by_summand[k].push_back(d);
        stale = false;
      }
      std::set<std::size_t> result;
      for (std::size_t k : candidates[c].summands) {
        const auto it = selected_by_summand.find(k);
        if (it == selected_by_summand.end()) continue;
        for (std::size_t d : it->second)
          if (d != c) result.insert(d);
      }
      return result;
    };

    std::vector<std::size_t> order(candidates.size());
    std::iota(order.begin(), order.end(), std::size_t{0});
    if (acceptor_.explore()) acceptor_.shuffle(order);
    for (std::size_t c : order) {
      if (is_selected(c)) continue;
      const std::set<std::size_t> blocking = in_the_way(c);
      // without one in the way this is a plain factor move
      if (blocking.empty()) continue;
      progress(/*complete=*/true);

      // a heuristic: a move that did not pay at this total is unlikely to now,
      // though proposals may have appeared since. An acceptor() that explores
      // gets past it
      const auto factor_out = [&](std::size_t d) {
        const Candidate& candidate = candidates[d];
        return FactorOut{
            .sum = site.sum,
            .summands = candidate.summands,
            .replacement = candidate.id == Alternative::npos
                               ? candidate.proposal.replacement
                               : s_.alternatives[candidate.id].expr};
      };
      std::vector<FactorOut> move{factor_out(c)};
      for (std::size_t b : blocking) move.push_back(factor_out(b));
      std::ranges::stable_sort(move.begin() + 1, move.end(), {}, hash_of);
      const std::size_t hash = signature(move);
      RejectedMove* const known =
          find_rejected(rejected_switch_moves_, hash, move);
      if (known && known->total == total() && !acceptor_.explore()) continue;

      const Checkpoint start = checkpoint();
      // those that have been added since start, to be forgotten on rollback
      std::vector<std::size_t> fresh;
      IndexSet in_move = added;
      const auto id_of = [&](std::size_t d) {
        Candidate& candidate = candidates[d];
        if (candidate.id != Alternative::npos) return candidate.id;
        IndexSet around = site.reserved;
        around.insert(in_move.begin(), in_move.end());
        SumAlternative alternative = candidate.proposal;
        if (ExprPtr renamed = without_clashes(alternative.replacement,
                                              site.externals, around))
          alternative.replacement = std::move(renamed);
        collect_tensor_indices(alternative.replacement, in_move);
        const std::size_t before = s_.nodes[site.sum].children.size();
        candidate.id = add_alternative(site.sum, std::move(alternative),
                                       site.externals, site.owner);
        const auto& children = s_.nodes[site.sum].children;
        candidate.nodes.assign(children.begin() + before, children.end());
        fresh.push_back(d);
        return candidate.id;
      };

      const cost_t old_total = total();
      const std::size_t a = id_of(c);
      bool keep = alternatives_move({a}, /*judged=*/false);
      stale = true;
      if (keep) {
        // factor anew what the blocking ones leave over, and what c has inside
        std::set<std::size_t> freed;
        for (std::size_t b : blocking)
          for (std::size_t k : candidates[b].summands)
            for (std::size_t d : by_summand.at(k)) freed.insert(d);
        for (std::size_t d : freed) {
          if (d == c || is_selected(d) || blocking.contains(d) ||
              !in_the_way(d).empty())
            continue;
          const Checkpoint one = checkpoint();
          const std::size_t n_fresh = fresh.size();
          if (alternative_move(id_of(d))) {
            commit(one);
            stale = true;
          } else {
            rollback(one);
            if (fresh.size() > n_fresh) {
              candidates[fresh.back()].id = Alternative::npos;
              fresh.pop_back();
            }
          }
        }
        repair_within(candidates[c].nodes, site.reserved, in_move);
        keep = acceptor_.keep(old_total, total());
      }
      if (keep) {
        commit(start);
        ++kept;
        added = std::move(in_move);
        if (acceptor_.annealing()) save_if_best();
      } else {
        rollback(start);
        for (std::size_t d : fresh) candidates[d].id = Alternative::npos;
        reject(rejected_switch_moves_, known, hash, std::move(move));
      }
      stale = true;
    }
  }
  return kept;
}

std::vector<SearchState::SumSite> SearchState::sum_sites(bool inactive) const {
  std::vector<SumSite> sites;
  const auto visit = [&](const auto& self, std::size_t n,
                         const IndexSet& reserved) -> void {
    if (s_.nodes[n].kind != Node::Kind::Term) return;
    const Term& t = s_.terms[s_.nodes[n].term];
    if (!t.active && !inactive) return;
    for (std::size_t i = 0; i < s_.nodes[n].children.size(); ++i) {
      const std::size_t sum = s_.nodes[n].children[i];
      const IndexSet around = around_sum(n, i, reserved);
      sites.push_back({.sum = sum,
                       .owner = s_.nodes[n].term,
                       .externals = sum_externals(t, i),
                       .reserved = around});
      for (std::size_t c : s_.nodes[sum].children) self(self, c, around);
    }
  };
  for (std::size_t r = 0; r < s_.roots.size(); ++r) {
    const std::size_t root = s_.roots[r];
    if (s_.nodes[root].kind == Node::Kind::Term) {
      visit(visit, root, s_.root_externals[r]);
      continue;
    }
    sites.push_back({.sum = root,
                     .externals = s_.root_externals[r],
                     .symmetrizer = s_.root_symmetrizers[r]});
    for (std::size_t c : s_.nodes[root].children)
      visit(visit, c, s_.root_externals[r]);
  }
  return sites;
}

std::optional<Discovery> SearchState::discover(std::mt19937_64& rng,
                                               double bias) {
  if (!allows_factor_moves(opts_)) return std::nullopt;
  std::vector<SumSite> sites = sum_sites();
  std::ranges::shuffle(sites, rng);
  // looking at a sum is costly, hence only a few of them per call
  constexpr std::size_t n_tries = 8;
  for (std::size_t s = 0; s < std::min(n_tries, sites.size()); ++s) {
    const SumSite& site = sites[s];
    std::size_t n_factored = 0;
    std::vector<SumAlternative> proposals =
        factor_proposals(s_, opts_, site.sum, site.externals, site.symmetrizer,
                         &n_factored, site.reserved);
    if (proposals.empty()) continue;
    const bool biased =
        n_factored > 0 &&
        std::uniform_real_distribution<double>(0.0, 1.0)(rng) < bias;
    const std::size_t n = biased ? n_factored : proposals.size();
    const std::size_t p =
        std::uniform_int_distribution<std::size_t>(0, n - 1)(rng);
    return Discovery{.sum = site.sum,
                     .owner = site.owner,
                     .externals = site.externals,
                     .alternative = std::move(proposals[p])};
  }
  return std::nullopt;
}

std::size_t SearchState::adopt(const Discovery& found) {
  // others may have been added since it was found, with their dummy indices
  IndexSet reserved;
  // the term with the sum need not be active here
  for (const SumSite& site : sum_sites(/*inactive=*/true))
    if (site.sum == found.sum) reserved = site.reserved;
  SumAlternative alternative = found.alternative;
  if (ExprPtr renamed =
          without_clashes(alternative.replacement, found.externals, reserved))
    alternative.replacement = std::move(renamed);
  for (std::size_t c : s_.nodes[found.sum].children) {
    if (s_.nodes[c].kind != Node::Kind::Term) continue;
    const std::size_t a = s_.terms[s_.nodes[c].term].replaces;
    if (a != Alternative::npos &&
        s_.alternatives[a].summands == alternative.summands &&
        *s_.alternatives[a].expr == *alternative.replacement)
      return a;
  }
  return add_alternative(found.sum, std::move(alternative), found.externals,
                         found.owner);
}

bool SearchState::may_move_tables() const {
  // it adds to the structure as factor moves do
  return allow_factor_moves_ && opts_.global->fuse &&
         (opts_.global->table_moves || opts_.global->rebuild_moves);
}

bool SearchState::table_move(std::size_t r, TableForm form,
                             std::size_t variant) {
  namespace fz = detail::factorization;
  const std::size_t root = s_.roots[r];
  const IndexSet& externals = s_.root_externals[r];
  const bool input = form != TableForm::Current;
  const auto prices = fz::Prices::of(opts_);

  // the summands as they are now, or those of the input
  std::vector<std::size_t> position;
  std::vector<ExprPtr> now;
  for (std::size_t k = 0; k < s_.nodes[root].children.size(); ++k) {
    const std::size_t c = s_.nodes[root].children[k];
    const Node& child = s_.nodes[c];
    if (child.kind == Node::Kind::Term &&
        (input ? s_.terms[child.term].replaces != Alternative::npos
               : !s_.terms[child.term].active))
      continue;
    position.push_back(k);
    now.push_back(rebuild(s_, c, externals, input));
    if (form == TableForm::FirstLast || form == TableForm::LastLast)
      now.back() =
          contracted_last(now.back(), form == TableForm::FirstLast, externals);
  }
  if (now.size() < 2) return false;
  // which entry of a table the others are expressed through depends on the
  // order of the summands
  if (variant > 0) {
    std::vector<std::size_t> order(now.size());
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::ranges::shuffle(order, std::mt19937_64(variant));
    std::vector<std::size_t> other_position;
    std::vector<ExprPtr> other_now;
    for (std::size_t j : order) {
      other_position.push_back(position[j]);
      other_now.push_back(std::move(now[j]));
    }
    position = std::move(other_position);
    now = std::move(other_now);
  }

  // the head takes the slot that the summands do not have an external in
  fz::Surroundings around;
  for (const ExprPtr& summand : now)
    summand->visit(
        [&](const ExprPtr& atom) {
          if (!atom->is<Tensor>()) return;
          const Tensor& t = atom->as<Tensor>();
          if (t.braket_symmetry() == BraKetSymmetry::Symm) return;
          for (const Index& i : t.bra())
            if (externals.contains(i)) around[i] = {fz::Occupancy{.ket = 1}};
          for (const Index& i : t.ket())
            if (externals.contains(i)) around[i] = {fz::Occupancy{.bra = 1}};
        },
        /*atoms_only=*/true);

  const std::vector<Image> images =
      s_.root_symmetrizers[r] ? images_of(s_.root_symmetrizers[r]->as<Tensor>())
                              : std::vector<Image>{};
  const std::optional<ExprPtr> out =
      form == TableForm::Rebuilt
          ? factorized_anew(r, now, variant)
          : fz::recombined(ex<Sum>(Sum::summands_type(now.begin(), now.end())),
                           fz::Externals(externals.begin(), externals.end()),
                           prices, images, around, {.variant = variant});
  if (!out) return false;

  // what the two have in common stays
  std::vector<ExprPtr> added;
  if ((*out)->is<Sum>())
    for (const ExprPtr& summand : (*out)->as<Sum>().summands())
      added.push_back(summand);
  else
    added.push_back(*out);
  if (images.size() > 1) add_up_images(added, images);
  std::unordered_multimap<std::size_t, std::size_t> by_hash;
  for (std::size_t j = 0; j < now.size(); ++j)
    by_hash.emplace(now[j]->hash_value(), j);
  std::vector<char> stays(now.size(), 0);
  std::erase_if(added, [&](const ExprPtr& summand) {
    auto [it, end] = by_hash.equal_range(summand->hash_value());
    for (; it != end; ++it)
      if (*now[it->second] == *summand) {
        stays[it->second] = 1;
        by_hash.erase(it);
        return true;
      }
    return false;
  });
  if (added.empty()) return false;

  // the summands of the input that the consumed ones stand for, and the rest
  // of a replacement of several of which one is consumed
  bool ok = true;
  std::vector<std::size_t> summands;
  for (std::size_t j = 0; j < now.size(); ++j) {
    if (stays[j]) continue;
    const Node& child = s_.nodes[s_.nodes[root].children[position[j]]];
    if (child.kind != Node::Kind::Term) {
      ok = false;
      break;
    }
    const std::size_t a = s_.terms[child.term].replaces;
    if (a == Alternative::npos)
      summands.push_back(position[j]);
    else
      summands.insert(summands.end(), s_.alternatives[a].summands.begin(),
                      s_.alternatives[a].summands.end());
  }
  if (!ok || summands.empty()) return false;
  sort_unique(summands);
  for (std::size_t j = 0; j < now.size(); ++j) {
    if (!stays[j]) continue;
    const Node& child = s_.nodes[s_.nodes[root].children[position[j]]];
    if (child.kind != Node::Kind::Term) continue;
    const std::size_t a = s_.terms[child.term].replaces;
    if (a != Alternative::npos &&
        std::ranges::includes(summands, s_.alternatives[a].summands))
      added.push_back(now[j]);
  }
  if (!std::ranges::all_of(added,
                           [](const ExprPtr& e) { return e->is<Product>(); }))
    return false;

  SumAlternative alternative{
      .summands = std::move(summands),
      .replacement = added.size() == 1 ? added.front()
                                       : ex<Sum>(Sum::summands_type(
                                             added.begin(), added.end()))};
  const std::size_t before = s_.nodes[root].children.size();
  const cost_t old_total = total();
  const Checkpoint start = checkpoint();
  const std::size_t a = add_alternative(root, std::move(alternative), externals,
                                        Alternative::npos);
  const std::vector<std::size_t> nodes(s_.nodes[root].children.begin() + before,
                                       s_.nodes[root].children.end());
  // what is new need not pay until the sums in it are factored
  bool keep = alternatives_move({a}, /*judged=*/false);
  if (keep) {
    IndexSet added_within;
    repair_within(nodes, {}, added_within);
    keep = acceptor_.keep(old_total, total());
  }
  if (keep) {
    commit(start);
    if (acceptor_.annealing() && !logging()) save_if_best();
  } else {
    rollback(start);
  }
  return keep;
}

std::optional<ExprPtr> SearchState::factorized_anew(
    std::size_t r, const std::vector<ExprPtr>& summands,
    std::size_t variant) const {
  // the head has every external in the slot the summands have it in, which
  // tells recombination what can be contracted
  std::map<Index, SlotType> slots;
  for (const ExprPtr& summand : summands)
    summand->visit(
        [&](const ExprPtr& atom) {
          if (!atom->is<Tensor>()) return;
          const Tensor& t = atom->as<Tensor>();
          // where bra and ket are one slot, another tensor tells better
          const bool symmetric = t.braket_symmetry() == BraKetSymmetry::Symm;
          const auto note = [&](const auto& indices, SlotType slot) {
            for (const Index& i : indices) {
              if (!i.nonnull() || !s_.root_externals[r].contains(i)) continue;
              if (symmetric)
                slots.try_emplace(i, slot);
              else
                slots.insert_or_assign(i, slot);
            }
          };
          note(t.bra(), SlotType::Bra);
          note(t.ket(), SlotType::Ket);
          note(t.aux(), SlotType::Aux);
        },
        /*atoms_only=*/true);
  container::svector<Index> head_bra, head_ket, head_aux;
  for (const Index& i : s_.root_externals[r]) {
    if (i.has_proto_indices()) return std::nullopt;
    const auto slot = slots.find(i);
    if (slot == slots.end()) return std::nullopt;
    (slot->second == SlotType::Bra   ? head_bra
     : slot->second == SlotType::Ket ? head_ket
                                     : head_aux)
        .push_back(i);
  }

  ExprPtr sum = ex<Sum>(Sum::summands_type(summands.begin(), summands.end()));
  const ExprPtr& symmetrizer = s_.root_symmetrizers[r];
  if (symmetrizer)
    sum = ex<Product>(ExprPtrList{symmetrizer, std::move(sum)},
                      Product::Flatten::No);
  const ResultExpr result(
      Tensor(L"R", bra(std::move(head_bra)), ket(std::move(head_ket)),
             aux(std::move(head_aux))),
      std::move(sum));
  try {
    // the search itself takes the results together and goes on from here
    std::vector<ResultExpr> out = opt::factorize(
        {result}, opts_, {.rounds = 1, .moves = 0, .seed = variant});
    (void)opt::detail::take_symmetrizer(out.front());
    return out.front().expression();
  } catch (const opt::FactorizeUnsupported&) {
    return std::nullopt;
  }
}

ExprPtr SearchState::contracted_last(const ExprPtr& expr, bool first,
                                     const IndexSet& externals) const {
  if (!expr->is<Product>()) return expr;
  std::vector<ExprPtr> tensors;
  Product::scalar_type scalar = 1;
  const auto collect = [&](const auto& self, const Product& product) -> bool {
    scalar *= product.scalar();
    for (const ExprPtr& factor : product.factors()) {
      if (factor->is<Product>()) {
        if (!self(self, factor->as<Product>())) return false;
      } else if (factor->is<Tensor>()) {
        tensors.push_back(factor);
      } else {
        return false;
      }
    }
    return true;
  };
  if (!collect(collect, expr->as<Product>()) || tensors.size() < 3) return expr;
  const ExprPtr last = first ? tensors.front() : tensors.back();
  tensors.erase(first ? tensors.begin() : std::prev(tensors.end()));

  // what the rest has to keep open
  IndexSet keeps = externals;
  collect_tensor_indices(last, keeps);
  const Product rest(1, tensors.begin(), tensors.end(), Product::Flatten::No);
  const ExprPtr ordered =
      with_objective(opts_.objective_function, [&](auto metric) {
        return opt::single_term_opt<decltype(metric)::value>(
            rest, opts_.idx_to_extent, opts_.CSE.subnet, cost_, nullptr,
            nullptr, &keeps);
      });
  const std::array factors{last, ordered};
  return ex<Product>(scalar, factors.begin(), factors.end(),
                     Product::Flatten::No);
}

std::size_t SearchState::table_moves() {
  if (!may_move_tables()) return 0;
  // the ways tried to group a table, see detail::factorization::Grouping
  constexpr std::size_t n_variants = 8;
  std::size_t kept = 0;
  stage(Monitor::Stage::TableMoves, s_.roots.size());
  for (std::size_t r = 0; r < s_.roots.size(); ++r) {
    progress();
    const std::size_t root = s_.roots[r];
    if (s_.nodes[root].kind != Node::Kind::Sum) continue;
    // a heuristic tries the summands as they are only, one way, where there
    // are many, which annealing gets past
    const bool thorough = affordable(summand_count(root));
    // factorize() takes too long and too much memory for large sums
    if (opts_.global->rebuild_moves && thorough)
      for (std::size_t variant = 0; variant < n_variants; ++variant) {
        // each of these takes long on a large sum
        progress(/*complete=*/true, /*counts=*/false);
        if (table_move(r, TableForm::Rebuilt, variant)) {
          ++kept;
          ++report_.n_rebuild_moves;
        }
      }
    if (!opts_.global->table_moves) continue;
    for (const TableForm form : {TableForm::Current, TableForm::Input,
                                 TableForm::FirstLast, TableForm::LastLast}) {
      for (std::size_t variant = 0; variant < n_variants; ++variant) {
        if (table_move(r, form, variant)) ++kept;
        if (!thorough) break;
      }
      if (!thorough) break;
    }
  }
  return kept;
}

std::size_t SearchState::factor_moves(std::size_t sum,
                                      const IndexSet& externals,
                                      const ExprPtr& symmetrizer,
                                      std::size_t owner, bool all,
                                      const IndexSet& reserved) {
  std::size_t kept = 0, n_factored = 0;
  std::vector<SumAlternative> proposals = factor_proposals(
      s_, opts_, sum, externals, symmetrizer, &n_factored, reserved);
  // which proposals come first is a heuristic, which annealing gets past
  if (acceptor_.explore())
    acceptor_.shuffle(proposals);
  else if (!all && opts_.global->factored_first)
    proposals.resize(n_factored);
  for (SumAlternative& proposal : proposals) {
    // under a checkpoint this repairs a sum for a move of another stage
    progress(/*complete=*/true, /*counts=*/!logging());
    const Checkpoint start = checkpoint();
    const std::size_t a =
        add_alternative(sum, std::move(proposal), externals, owner);
    if (alternative_move(a)) {
      commit(start);
      ++kept;
      if (acceptor_.annealing() && !logging()) save_if_best();
    } else {
      rollback(start);
    }
  }
  return kept;
}

void SearchState::report_single_term() {
  SEQUANT_ASSERT(pool_.available.empty());
  cost_t each = 0, distinct = 0;
  std::unordered_set<Key> seen;
  Uses uses;
  for (Term& t : s_.terms) {
    if (!t.flat) continue;
    optimize_term(t);
    for (std::size_t i = 0; i < t.nodes.size(); ++i) {
      const auto& n = t.nodes[i];
      each += n.cost;
      if (!seen.insert(n.sid).second) continue;
      distinct += n.cost;
      for (std::size_t j = i + 1; j < t.nodes.size(); ++j)
        if (t.nodes[j].parent == static_cast<int>(i))
          uses.operand(t.nodes[j].sid, true);
    }
    if (!t.nodes.empty())
      uses.summand(t.nodes.front().sid, s_.sum_charges[t.site], t.site, true);
  }
  const auto chosen = [this](std::size_t a) { return selected(a); };
  each += charge_sums(s_, chosen, false);
  distinct += charge_sums(s_, chosen, true) + uses.total();
  require_representable(each);
  report_.cost_single_term = each.convert_to<sequant::intmax_t>();
  report_.cost_single_term_cse = distinct.convert_to<sequant::intmax_t>();
}

void SearchState::optimize_sequentially() {
  stage(Monitor::Stage::Sequential, s_.terms.size());
  for (std::size_t ti = 0; ti < s_.terms.size(); ++ti) {
    progress(/*complete=*/false);
    Term& t = s_.terms[ti];
    if (!t.flat) continue;
    optimize_term(t);
    t.nets = pool_.seen_nets;
    sort_unique(t.nets);
    index_term(ti);
    claim(t);
  }
}

void SearchState::find_shared_nets() {
  // Only subnetworks of at least two terms can be shared
  for (std::size_t ti = 0; ti < s_.terms.size(); ++ti)
    for (std::size_t net : s_.terms[ti].nets) net_terms_[net].push_back(ti);
  std::erase_if(net_terms_,
                [](const auto& entry) { return entry.second.size() < 2; });
  for (Term& t : s_.terms)
    std::erase_if(t.nets,
                  [&](std::size_t net) { return !net_terms_.contains(net); });
}

void SearchState::report_split_nets() {
  struct NetInfo {
    std::size_t occurrences = 0;
    std::unordered_map<Key, cost_t> sids;
  };
  std::unordered_map<std::size_t, NetInfo> nets;
  for (const Term& t : s_.terms)
    for (const auto& e : t.nodes) {
      NetInfo& ni = nets[e.net];
      ++ni.occurrences;
      ni.sids.emplace(e.sid, e.cost);
    }
  for (const auto& [net, ni] : nets) {
    if (ni.occurrences < 2) continue;
    ++report_.n_shared_nets;
    if (ni.sids.size() > 1) ++report_.n_shared_nets_split;
    cost_t sum = 0, best = 0;
    bool first = true;
    for (const auto& [sid, c] : ni.sids) {
      sum += c;
      if (first || c < best) best = c;
      first = false;
    }
    report_.cost_split_distinct += sum.convert_to<sequant::intmax_t>();
    report_.cost_split_best += best.convert_to<sequant::intmax_t>();
  }
}

void SearchState::reclaim() {
  SEQUANT_ASSERT(!logging());
  // the caller may have changed any term
  best_terms_.clear();
  usage_.clear();
  uses_.clear();
  users_.clear();
  pool_.available.clear();
  total_ = 0;
  for (std::size_t ti = 0; ti < s_.terms.size(); ++ti) {
    Term& t = s_.terms[ti];
    t.owned.clear();
    t.owned_cost.clear();
    t.owned_children.clear();
    if (!t.flat) continue;
    index_term(ti);
    claim(t);
  }
  update_sums();
}

void SearchState::update_sums() {
  sums_ = 0;
  formed_sums_.clear();
  charged_.assign(s_.sum_charges.size(), {});
  for (std::size_t c = 0; c < s_.sum_charges.size(); ++c) init_sum(c);
}

void SearchState::init_sum(std::size_t c) {
  charged_[c].formed.assign(s_.sum_charges[c].plain.size(), 0);
  for (std::size_t k = 0; k < charged_[c].formed.size(); ++k) form(c, k);
  price(c);
}

void SearchState::update_sums(
    const std::vector<std::pair<std::size_t, std::size_t>>& charges) {
  // sorted, so the parts of one entry are next to each other
  for (std::size_t i = 0; i < charges.size(); ++i) {
    const auto [c, k] = charges[i];
    if (k != Alternative::npos) form(c, k);
    if (i + 1 == charges.size() || charges[i + 1].first != c) price(c);
  }
}

void SearchState::form(std::size_t c, std::size_t k) {
  const SumCharge& charge = s_.sum_charges[c];
  Charged& state = charged_[c];
  const bool formed =
      is_formed(s_, charge, k, [this](std::size_t a) { return selected(a); });
  if (formed == static_cast<bool>(state.formed[k])) return;
  state.formed[k] = formed;
  const std::size_t step = formed ? 1 : static_cast<std::size_t>(-1);
  state.n_formed += step;
  if (charge.plain[k]) state.n_plain += step;
}

void SearchState::price(std::size_t c) {
  const SumCharge& charge = s_.sum_charges[c];
  Charged& state = charged_[c];
  std::optional<cost_t> cost;
  if (charge.is_root() || is_live(s_.terms[charge.term], [this](std::size_t a) {
        return selected(a);
      }))
    cost = charge_cost(charge, state.n_formed, state.n_plain);
  if (cost == state.cost) return;
  if (share_) {
    // equal sums are formed once, in the cheapest way
    auto& costs = formed_sums_[charge.key];
    if (!costs.empty()) sums_ -= *costs.begin();
    if (state.cost) costs.erase(costs.find(*state.cost));
    if (cost) costs.insert(*cost);
    if (!costs.empty()) sums_ += *costs.begin();
  } else {
    if (state.cost) sums_ -= *state.cost;
    if (cost) sums_ += *cost;
  }
  state.cost = std::move(cost);
  require_representable(sums_);
}

void SearchState::save_as_best() {
  SEQUANT_ASSERT(!logging());
  best_total_ = total();
  has_best_ = true;
  if (best_terms_.empty()) {
    best_terms_ = s_.terms;
  } else {
    // terms that have been added since are changed ones
    best_terms_.resize(s_.terms.size());
    for (std::size_t ti : changed_)
      if (ti < s_.terms.size()) best_terms_[ti] = s_.terms[ti];
  }
  for (std::size_t ti : changed_) is_changed_[ti] = 0;
  changed_.clear();
}

void SearchState::restore_best() {
  // reclaim() forgets the best terms, which must then be saved anew
  SEQUANT_ASSERT(!best_terms_.empty() || s_.terms.empty());
  SEQUANT_ASSERT(best_terms_.size() <= s_.terms.size());
  for (std::size_t ti = 0; ti < s_.terms.size(); ++ti) {
    Term& t = s_.terms[ti];
    if (ti >= best_terms_.size()) {
      set_active(t, false);
      continue;
    }
    // what the structure is made of is not part of a state
    Term& best = best_terms_[ti];
    best.needs = std::move(t.needs);
    best.unless = std::move(t.unless);
    best.in_charges = std::move(t.in_charges);
    best.site = t.site;
    t = std::move(best);
  }
  best_terms_.clear();
}

}  // namespace sequant::opt::detail::global
