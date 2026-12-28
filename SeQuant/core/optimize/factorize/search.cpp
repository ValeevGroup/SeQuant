#include <SeQuant/core/optimize/external_indices.hpp>
#include <SeQuant/core/optimize/factorize/recombine.hpp>
#include <SeQuant/core/optimize/factorize/search.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <algorithm>
#include <set>
#include <utility>

namespace sequant::opt::detail::factorization {

ResultExpr assemble(const Work &w, std::vector<ExprPtr> summands) {
  for (const ExprPtr &other : w.others) summands.push_back(other->clone());
  ResultExpr result = w.input.clone();
  result.expression() = summands.empty() ? ex<Constant>(0)
                        : summands.size() == 1
                            ? summands.front()
                            : ex<Sum>(summands.begin(), summands.end());
  return result;
}

std::vector<std::pair<Tensors, std::size_t>> contractions_of(
    const ResultExpr &result, double threshold, const Prices &prices) {
  std::vector<std::pair<Tensors, std::size_t>> found;
  if (is_trivial(result)) return found;
  tree_of(result).visit(
      [&](const Node &node) {
        if (node.leaf() || node->op_type() != EvalOp::Product ||
            !node.left().leaf() || !node.right().leaf() ||
            !node.left()->is_tensor() || !node.right()->is_tensor())
          return;
        Tensors operands{node.left()->expr()->clone(),
                         node.right()->expr()->clone()};
        if (prices.volume(fusion::indices_of(operands)) < threshold) return;
        found.emplace_back(std::move(operands), hash::value(*node));
      },
      TreeTraversal::PreOrder);
  return found;
}

double settle(ResultExpr &result,
              const std::unordered_set<std::size_t> &computed,
              const Prices &prices, const Recombination &recombine,
              Images images) {
  const auto cost_of = [&](const ResultExpr &form) {
    SharedCost cost(prices);
    cost.assume(computed);
    return cost.add(form);
  };
  double cost = cost_of(result);
  if (recombine.groupings == 0) return cost;
  const IndexSet head = head_indices(result);
  // the head occupies the slot that the terms do not have the index in
  Surroundings around;
  if (result.braket_symmetry() != BraKetSymmetry::Symm) {
    for (const Index &idx : result.bra()) around[idx] = {Occupancy{.ket = 1}};
    for (const Index &idx : result.ket()) around[idx] = {Occupancy{.bra = 1}};
  }
  std::optional<ResultExpr> best;
  for (std::size_t variant = 0; variant < recombine.groupings; ++variant) {
    auto expr = recombined(
        result.expression(), Externals(head.begin(), head.end()), prices,
        images, around, {.variant = variant, .seed = recombine.seed});
    if (!expr) continue;
    ResultExpr other = result;
    other.expression() = std::move(*expr);
    const double other_cost = cost_of(other);
    if (other_cost < cost) {
      best = std::move(other);
      cost = other_cost;
    }
  }
  if (best) result = std::move(*best);
  return cost;
}

Profile profile_of(const ResultExpr &result, double threshold,
                   const Prices &prices, Networks &networks) {
  Profile profile;
  if (is_trivial(result)) return profile;
  profile.tree.emplace(tree_of(result));
  for (const auto &[operands, _] : contractions_of(result, threshold, prices))
    if (const auto c = networks.computed(operands))
      profile.expensive.push_back(*c);
  SharedCost cost(prices);
  profile.cost = cost.add(*profile.tree);
  profile.values.assign(cost.values().begin(), cost.values().end());
  return profile;
}

Targets::Targets(const std::deque<Work> &work, Networks &networks) {
  fusion::ValueTable values;
  std::unordered_map<std::size_t, std::size_t> products;
  for (std::size_t i = 0; i < work.size(); ++i) {
    if (!work[i].level) continue;
    std::vector<Level::Part> parts;
    std::vector<Level::Rest> rests;
    work[i].level->networks(values, parts, rests);
    for (Level::Part &part : parts) {
      const auto [it, inserted] =
          products.try_emplace(part.id, products_.size());
      if (inserted) products_.push_back({.tensors = std::move(part.tensors)});
      SharedProduct &product = products_[it->second];
      ++product.uses;
      if (product.results.empty() || product.results.back() != i)
        product.results.push_back(i);
    }
    std::map<std::size_t, std::set<std::size_t>> left;
    for (const Level::Rest &rest : rests) left[rest.group].insert(rest.id);
    for (const auto &[group, ids] : left) {
      if (ids.size() < 2) continue;
      for (const std::size_t id : ids) by_rest_[id].push_back({i, group});
      groups_.push_back({{i, group}, {ids.begin(), ids.end()}});
    }
  }
  std::erase_if(products_, [](const SharedProduct &p) { return p.uses < 2; });
  for (SharedProduct &p : products_) {
    p.computed = networks.computed(p.tensors);
    p.tensors = {};
  }
}

std::optional<Targets::Target> Targets::pick(std::mt19937_64 &rng) const {
  constexpr std::size_t attempts = 32;
  if (!products_.empty() && (groups_.empty() || rng() % 2)) {
    const SharedProduct &product = products_[rng() % products_.size()];
    Target target{
        .results = product.results, .groups = {}, .product = product.computed};
    if (target.results.size() > max_results) {
      std::ranges::shuffle(target.results, rng);
      target.results.resize(max_results);
    }
    return target;
  }
  for (std::size_t a = 0; a < attempts && !groups_.empty(); ++a) {
    const auto &[group, ids] = groups_[rng() % groups_.size()];
    const std::size_t first = rng() % ids.size();
    const std::size_t second =
        (first + 1 + rng() % (ids.size() - 1)) % ids.size();
    const std::vector<Group> &x = by_rest_.at(ids[first]);
    const std::vector<Group> &y = by_rest_.at(ids[second]);
    Target target;
    std::ranges::set_intersection(x, y, std::back_inserter(target.groups));
    if (target.groups.size() < 2) continue;
    std::ranges::shuffle(target.groups, rng);
    if (target.groups.size() > max_results) target.groups.resize(max_results);
    for (const Group &g : target.groups)
      if (std::ranges::find(target.results, g.first) == target.results.end())
        target.results.push_back(g.first);
    return target;
  }
  return std::nullopt;
}

void share(std::deque<Work> &work, std::vector<Profile> &profiles,
           const Targets &targets, std::size_t &moves, std::size_t &trial,
           std::mt19937_64 &rng, std::uint64_t seed, double threshold,
           const Prices &prices, Networks &networks,
           const Recombination &recombine) {
  /// targets tried at once, against the same results
  constexpr std::size_t batch = 16;

  struct Proposal {
    Targets::Target target;
    std::size_t trial;
    /// per affected result, the new form if it is to be taken
    std::vector<std::optional<ResultExpr>> results = {};
    std::vector<std::vector<Step>> steps = {};
    double gain = 0;
  };
  std::vector<Proposal> proposals;
  for (std::size_t k = 0; k < batch && moves > 0; ++k) {
    std::optional<Targets::Target> target = targets.pick(rng);
    if (!target) continue;
    moves -= std::min(moves, target->results.size());
    // equal rankings factorize equal sums equally
    proposals.push_back(
        {.target = std::move(*target), .trial = rng() % 2 ? 0 : trial++});
  }

  run_in_parallel(proposals.size(), [&](std::size_t p) {
    Proposal &proposal = proposals[p];
    const Targets::Target &target = proposal.target;
    const std::size_t n = target.results.size();
    const auto affected = [&target](std::size_t j) {
      return std::ranges::find(target.results, j) != target.results.end();
    };
    std::unordered_set<std::size_t> computed;
    for (std::size_t j = 0; j < work.size(); ++j)
      if (!affected(j))
        computed.insert(profiles[j].values.begin(), profiles[j].values.end());

    proposal.results.resize(n);
    proposal.steps.resize(n);
    for (std::size_t a = 0; a < n; ++a) {
      const std::size_t i = target.results[a];
      const Work &w = work[i];
      std::vector<Computed> available;
      if (target.product) available.push_back(*target.product);
      for (std::size_t j = 0; j < work.size(); ++j)
        if (!affected(j))
          available.insert(available.end(), profiles[j].expensive.begin(),
                           profiles[j].expensive.end());
      Available known(networks, available);
      Plan plan;
      for (const auto &[result, group] : target.groups)
        if (result == i)
          plan.forced.push_back({group, proposal.trial, /*shared=*/true});
      plan.forced.insert(plan.forced.end(), w.steps.begin(), w.steps.end());
      proposal.results[a] =
          assemble(w, w.level->solve(w.level->orders(&known), proposal.trial,
                                     seed, &known, plan));
      proposal.steps[a] = std::move(plan.taken);
      settle(*proposal.results[a], computed, prices, recombine, w.images);
    }

    // the cost of the affected results, with the new forms of those in use.
    // Forming a tree is far more expensive than pricing it, hence only once.
    std::vector<std::optional<Node>> after(n);
    for (std::size_t a = 0; a < n; ++a) {
      if (!is_trivial(*proposal.results[a]))
        after[a].emplace(tree_of(*proposal.results[a]));
    }
    std::vector<char> use(n, false);
    const auto total = [&] {
      SharedCost cost(prices);
      cost.assume(computed);
      double result = 0;
      for (std::size_t a = 0; a < n; ++a)
        if (const auto &tree =
                use[a] ? after[a] : profiles[target.results[a]].tree)
          result += cost.add(*tree);
      return result;
    };
    const double old = total();
    use.assign(n, true);
    double best = total();
    for (std::size_t a = 0; a < n; ++a) {
      use[a] = false;
      if (const double c = total(); c < best)
        best = c;
      else
        use[a] = true;
    }
    proposal.gain = old - best;
    for (std::size_t a = 0; a < n; ++a)
      if (!use[a]) proposal.results[a].reset();
  });

  const auto best = std::ranges::max_element(proposals, {}, &Proposal::gain);
  // only real gains, as the order of the additions alone would change the sum
  if (best == proposals.end() || !(best->gain > 0)) return;
  for (std::size_t a = 0; a < best->target.results.size(); ++a) {
    if (!best->results[a]) continue;
    const std::size_t i = best->target.results[a];
    work[i].best = std::move(best->results[a]);
    work[i].steps = std::move(best->steps[a]);
    profiles[i] = profile_of(*work[i].best, threshold, prices, networks);
  }
}

void improve(std::deque<Work> &work, std::size_t moves, std::uint64_t seed,
             double threshold, const Prices &prices, Networks &networks,
             const Recombination &recombine) {
  /// tried at once; fixed, such that results do not depend on the threads
  constexpr std::size_t batch = 32;
  /// batches spent on a result before another one is picked
  constexpr std::size_t batches_per_visit = 4;

  std::vector<Profile> profiles(work.size());
  run_in_parallel(work.size(), [&](std::size_t i) {
    profiles[i] = profile_of(*work[i].best, threshold, prices, networks);
  });

  std::mt19937_64 rng(seed + 1);
  // the rankings of the rounds are not tried again
  std::size_t trial = 1'000'000;
  const Targets targets(work, networks);
  for (std::size_t visit = 0; moves > 0; ++visit) {
    if (visit % 4 == 1) {
      // gains tend to open further ones
      for (std::size_t b = 0; b < batches_per_visit && moves > 0; ++b)
        share(work, profiles, targets, moves, trial, rng, seed, threshold,
              prices, networks, recombine);
      continue;
    }
    // results are picked in proportion to what they cost
    std::vector<double> weights;
    for (std::size_t i = 0; i < work.size(); ++i)
      weights.push_back(work[i].level ? profiles[i].cost : 0);
    if (std::ranges::none_of(weights, [](double w) { return w > 0; })) return;
    const std::size_t i = std::discrete_distribution<std::size_t>(
        weights.begin(), weights.end())(rng);
    Work &w = work[i];

    std::unordered_set<std::size_t> computed;
    std::vector<Computed> available;
    for (std::size_t j = 0; j < work.size(); ++j) {
      if (j == i) continue;
      computed.insert(profiles[j].values.begin(), profiles[j].values.end());
      available.insert(available.end(), profiles[j].expensive.begin(),
                       profiles[j].expensive.end());
    }
    // costs are those that the others do not cover, which is what a change of
    // this result changes in the cost of all of them
    Available known(networks, available);
    const Level::Orders orders = w.level->orders(&known);
    Level::Cache cache;
    double best = settle(*w.best, computed, prices, {}, {});
    bool changed = false;

    for (std::size_t b = 0; b < batches_per_visit && moves > 0; ++b) {
      const std::size_t n = std::min(batch, moves);
      moves -= n;
      std::vector<Plan> plans(n);
      std::vector<std::size_t> trials(n);
      for (std::size_t k = 0; k < n; ++k) {
        trials[k] = trial++;
        const std::vector<Step> &steps = w.steps;
        // some start from scratch, which finds what lies far from the best
        if (steps.empty() || rng() % 8 == 0) continue;
        std::vector<char> drop(steps.size(), false);
        const std::size_t count =
            1 + rng() % std::min(steps.size(), 1 + steps.size() / 4);
        // a run of consecutive choices or scattered ones
        const bool run = rng() % 2;
        const std::size_t at = rng() % steps.size();
        for (std::size_t d = 0; d < count; ++d)
          drop[run ? (at + d) % steps.size() : rng() % steps.size()] = true;
        for (std::size_t s = 0; s < steps.size(); ++s) {
          if (!drop[s])
            plans[k].forced.push_back(steps[s]);
          else if (rng() % 2)
            plans[k].banned.push_back(steps[s].group);
        }
      }
      std::vector<std::optional<ResultExpr>> candidates(n);
      std::vector<double> costs(n);
      run_in_parallel(n, [&](std::size_t k) {
        candidates[k] = assemble(w, w.level->solve(orders, trials[k], seed,
                                                   &known, plans[k], &cache));
        costs[k] =
            settle(*candidates[k], computed, prices, recombine, w.images);
      });
      const std::size_t k = static_cast<std::size_t>(
          std::ranges::min_element(costs) - costs.begin());
      // equally good ones are accepted to move on from where the search is
      if (costs[k] <= best) {
        best = costs[k];
        w.best = std::move(candidates[k]);
        w.steps = std::move(plans[k].taken);
        changed = true;
      }
    }
    if (changed) profiles[i] = profile_of(*w.best, threshold, prices, networks);
  }
}

}  // namespace sequant::opt::detail::factorization
