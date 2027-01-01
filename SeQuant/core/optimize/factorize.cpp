#include <SeQuant/core/optimize/factorize.hpp>

#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/optimize/external_indices.hpp>
#include <SeQuant/core/optimize/factorize/search.hpp>
#include <SeQuant/core/optimize/optimize.hpp>
#include <SeQuant/core/optimize/permutations.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/expr.hpp>
#include <SeQuant/core/utility/indices.hpp>

#include <algorithm>
#include <deque>
#include <memory>
#include <mutex>
#include <optional>
#include <unordered_set>
#include <utility>
#include <vector>

namespace sequant::opt {
using namespace detail::factorization;

namespace {

/// appends the factors of @p product and of the products within it to @p term
/// @returns whether these are all tensors and numbers
bool collect_factors(const Product &product, Variant &term) {
  term.coefficient *= product.scalar();
  for (const ExprPtr &factor : product.factors()) {
    if (factor->is<Tensor>())
      term.tensors.push_back(factor);
    else if (!factor->is<Product>() ||
             !collect_factors(factor->as<Product>(), term))
      return false;
  }
  return true;
}

/// @returns the tensors of @p summand if it can take part in factorization.
/// How they are nested does not matter, as factorization chooses the order.
std::optional<Variant> flat_term(const ExprPtr &summand) {
  Variant result{.coefficient = 1, .tensors = {}};
  if (summand->is<Tensor>()) {
    result.tensors.push_back(summand);
  } else if (summand->is<Product>()) {
    if (!collect_factors(summand->as<Product>(), result)) return std::nullopt;
  } else {
    return std::nullopt;
  }
  if (result.tensors.empty() || result.tensors.size() > max_tensors ||
      result.coefficient == 0)
    return std::nullopt;
  container::map<Index, std::size_t> uses;
  for (const ExprPtr &t : result.tensors) {
    if (detail::is_symmetrization_operator(t)) return std::nullopt;
    IndexSet own;
    for (const Index &idx : t->as<Tensor>().braketaux()) {
      if (!idx.nonnull()) continue;
      if (idx.has_proto_indices() || !own.insert(idx).second)
        return std::nullopt;
      ++uses[idx];
    }
  }
  // the indices of a term must fit into a Mask
  if (uses.size() > 64) return std::nullopt;
  // no hyperindices
  for (const auto &[idx, n] : uses)
    if (n > 2) return std::nullopt;
  return result;
}

/// @returns @p expr with a number that multiplies it as a whole moved into the
/// summands
ExprPtr unscaled(ExprPtr expr) {
  if (!expr->is<Product>()) return expr;
  const auto &product = expr->as<Product>();
  if (product.factors().size() != 1 || !product.factor(0)->is<Sum>())
    return expr;
  std::vector<ExprPtr> summands;
  for (const ExprPtr &summand : product.factor(0)->as<Sum>().summands())
    summands.push_back(Level::scaled(summand->clone(), product.scalar()));
  return ex<Sum>(summands.begin(), summands.end());
}

}  // namespace

std::optional<ExprPtr> detail::take_symmetrizer(ResultExpr &result) {
  result.expression() = unscaled(result.expression());
  // a symmetrizer on only some of the summands can not be put back
  if (result.expression()->is<Sum>()) {
    std::optional<std::optional<ExprPtr>> first;
    for (const ExprPtr &summand : result.expression()->as<Sum>().summands()) {
      ExprPtr copy = summand->clone();
      std::optional<ExprPtr> own = pop_symmetrizer(copy);
      if (!first)
        first = std::move(own);
      else if (*first != own)
        throw opt::FactorizeUnsupported(
            "factorize: a symmetrizer must multiply all summands or none");
    }
  }
  std::optional<ExprPtr> symmetrizer = pop_symmetrizer(result);
  result.expression() = unscaled(result.expression());
  return symmetrizer;
}

double detail::factorized_cost(const std::vector<ResultExpr> &results,
                               const OptimizeOptions &opts) {
  const Prices prices = Prices::of(opts);
  SharedCost cost(prices);
  double total = 0;
  for (const ResultExpr &result : results) {
    ResultExpr bare = result.clone();
    pop_symmetrizer(bare);
    total += cost.add(bare);
  }
  return total;
}

std::vector<ResultExpr> factorize(std::vector<ResultExpr> results,
                                  const OptimizeOptions &opts,
                                  const FactorizationOptions &search,
                                  FactorizationStats *stats) {
  const Recombination recombination{
      .groupings =
          search.recombine ? std::max<std::size_t>(search.groupings, 1) : 0,
      .seed = search.seed};
  const Prices prices = Prices::of(opts);
  OptimizeOptions single = opts;
  single.global = {};
  single.fuse = false;
  single.pinned = nullptr;
  single.recording = nullptr;
  single.term_batch_axes = {};
  OptimizeOptions fused = single;
  fused.fuse = true;

  std::deque<Work> work;
  for (ResultExpr &result : results) {
    // popping the symmetrizer changes the expression, which the caller shares
    Work &w = work.emplace_back(Work{.input = result.clone()});
    w.symmetrizer = detail::take_symmetrizer(w.input);
  }

  std::mutex mutex;
  // the cost of all results evaluated term by term
  SharedCost single_cost(prices);
  double cost_single_term = 0;

  // the baselines and the data that all trials of a result share
  run_in_parallel(work.size(), [&](std::size_t i) {
    Work &w = work[i];
    if (stats) {
      ResultExpr alone = w.input.clone();
      optimize(alone, single);
      const std::lock_guard lock(mutex);
      cost_single_term += single_cost.add(alone);
    }
    if (w.symmetrizer)
      w.images = detail::images_of((*w.symmetrizer)->as<Tensor>());
    w.best = w.input.clone();
    optimize(*w.best, fused);
    w.cost = settle(*w.best, {}, prices, recombination, w.images);

    const ExprPtr &sum = w.input.expression();
    if (!sum->is<Sum>()) return;
    const IndexSet head = head_indices(w.input);
    const Externals externals(head.begin(), head.end());
    std::vector<detail::Image> images = w.images;
    if (images.empty()) images.push_back({});
    std::vector<Term> terms;
    for (const ExprPtr &summand : sum->as<Sum>().summands()) {
      const std::optional<Variant> flat = flat_term(summand);
      if (!flat) {
        ResultExpr other = w.input.clone();
        other.expression() = summand->clone();
        optimize(other, single);
        w.others.push_back(other.expression());
        continue;
      }
      Term &term = terms.emplace_back();
      for (const detail::Image &image : images) {
        Variant variant{.coefficient = flat->coefficient * Scalar(image.sign),
                        .tensors = {}};
        for (const ExprPtr &t : flat->tensors)
          variant.tensors.push_back(detail::permuted(t, image));
        term.push_back(std::move(variant));
      }
    }
    if (terms.size() > 1)
      w.level = std::make_unique<Level>(std::move(terms), externals, IndexSet{},
                                        prices);
  });

  // A result may count on an intermediate of another one that changes in the
  // same round, hence the best state of all results is remembered
  double best_total = 0;
  std::vector<ResultExpr> snapshot;
  std::vector<std::vector<Step>> snapshot_steps;
  /// @returns whether the current results are noticeably better than any
  /// before
  const auto remember = [&] {
    SharedCost total(prices);
    double cost = 0;
    for (const Work &w : work) cost += total.add(*w.best);
    if (!snapshot.empty() && !(cost < best_total)) return false;
    const bool noticeably = cost < best_total * (1 - 1e-3);
    best_total = cost;
    snapshot.clear();
    snapshot_steps.clear();
    for (const Work &w : work) {
      snapshot.push_back(*w.best);
      snapshot_steps.push_back(w.steps);
    }
    return noticeably;
  };
  remember();

  Networks networks;
  for (std::size_t round = 0; round < search.rounds; ++round) {
    // what each result may take as computed: the intermediates of its own best
    // and the expensive ones of the others
    std::vector<std::vector<Computed>> available(work.size());
    std::vector<std::unordered_set<std::size_t>> computed(work.size());
    if (round > 0) {
      double whole = 0;
      for (const Work &w : work) whole += w.cost;
      // only the expensive ones: looking the others up costs more than
      // reusing them gains
      // compared with unweighted volumes, of which volatile ones weigh more
      const double threshold = 1e-4 * whole / prices.volatile_weight;
      std::vector<std::vector<std::pair<Tensors, std::size_t>>> expensive(
          work.size());
      run_in_parallel(work.size(), [&](std::size_t i) {
        expensive[i] = contractions_of(*work[i].best, threshold, prices);
      });
      std::vector<std::vector<std::optional<Computed>>> identified(work.size());
      for (std::size_t j = 0; j < work.size(); ++j)
        for (const auto &[tensors, _] : expensive[j])
          identified[j].push_back(networks.computed(tensors));
      run_in_parallel(work.size(), [&](std::size_t i) {
        for (std::size_t j = 0; j < work.size(); ++j)
          for (std::size_t e = 0; e < expensive[j].size(); ++e) {
            const auto &[tensors, hash] = expensive[j][e];
            if (identified[j][e]) available[i].push_back(*identified[j][e]);
            // its own intermediates are part of what a result costs
            if (j != i) computed[i].insert(hash);
          }
        work[i].cost = settle(*work[i].best, computed[i], prices, {}, {});
      });
    }

    std::deque<Available> known;
    std::vector<Level::Orders> orders(work.size());
    std::vector<std::pair<std::size_t, std::size_t>> jobs;
    for (std::size_t i = 0; i < work.size(); ++i) {
      known.emplace_back(networks, available[i]);
      if (!work[i].level) continue;
      for (std::size_t t = 0; t < search.trials; ++t)
        jobs.emplace_back(round * search.trials + t, i);
    }
    run_in_parallel(work.size(), [&](std::size_t i) {
      if (work[i].level && search.trials > 0)
        orders[i] = work[i].level->orders(round ? &known[i] : nullptr);
    });
    // the large results first, for a better balance of the threads
    std::ranges::stable_sort(jobs, {}, [&work](const auto &job) {
      return -static_cast<std::ptrdiff_t>(
          work[job.second].input.expression()->size());
    });

    run_in_parallel(jobs.size(), [&](std::size_t job) {
      const auto [trial, i] = jobs[job];
      // every round tries the two fixed rankings and new random ones
      std::size_t ranking = trial % search.trials;
      if (ranking > 1) ranking += (trial / search.trials) * 7919;
      Work &w = work[i];
      Plan plan;
      ResultExpr candidate =
          assemble(w, w.level->solve(orders[i], ranking, search.seed,
                                     round ? &known[i] : nullptr, plan));
      const double cost =
          settle(candidate, computed[i], prices, recombination, w.images);
      const std::lock_guard lock(mutex);
      if (cost < w.cost || (cost == w.cost && trial < w.trial)) {
        w.best = std::move(candidate);
        w.steps = std::move(plan.taken);
        w.cost = cost;
        w.trial = trial;
      }
    });
    if (!remember() && round > 0) break;
  }

  if (search.moves > 0) {
    for (std::size_t i = 0; i < work.size(); ++i) {
      work[i].best = snapshot[i];
      work[i].steps = std::move(snapshot_steps[i]);
    }
    const double threshold = 1e-4 * best_total / prices.volatile_weight;
    improve(work, search.moves, search.seed, threshold, prices, networks,
            recombination);
    remember();
  }

  std::vector<ResultExpr> out;
  for (std::size_t i = 0; i < work.size(); ++i) {
    ResultExpr result = std::move(snapshot[i]);
    // a sum that cancels is left as it is: a bare zero can not be binarized for
    // a result that has indices
    if (result.expression()->is<Constant>())
      result.expression() = work[i].input.expression();
    push_symmetrizer(result, std::move(work[i].symmetrizer));
    out.push_back(std::move(result));
  }
  if (stats)
    *stats = {.cost_single_term = cost_single_term, .cost = best_total};
  return out;
}

}  // namespace sequant::opt
