#ifndef SEQUANT_CORE_EVAL_HOLD_CANDIDATES_HPP
#define SEQUANT_CORE_EVAL_HOLD_CANDIDATES_HPP

#include <SeQuant/core/index.hpp>
#include <SeQuant/core/utility/string.hpp>

#include <algorithm>
#include <cstddef>
#include <map>
#include <optional>
#include <ranges>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace sequant::eval {

/// What the builds of one value cost in one evaluation, summed over the
/// slices it is built in (CacheManager::BuildTally).
struct BuildTotals {
  std::size_t builds = 0;  ///< builds, repeats of a slice included
  double flops = 0;        ///< flops of those builds
  double exec = 0;         ///< their cost in the optimizer's units
  /// each distinct slice counted once: one build of the whole value
  double flops_once = 0;
  double exec_once = 0;

  BuildTotals& operator+=(BuildTotals const& o) noexcept {
    builds += o.builds;
    flops += o.flops;
    exec += o.exec;
    flops_once += o.flops_once;
    exec_once += o.exec_once;
    return *this;
  }
};

/// Build counts of a recompute tally, per tally entry and slice: a
/// reading to subtract from a later reading of the same tally.
using SliceCounts =
    std::unordered_map<void const*,
                       std::unordered_map<std::string, std::size_t>>;

/// \return the build counts of \p tally (CacheManager::recompute_tally); an
///         entry is identified by its address, which stays valid while the
///         tally grows
template <class Tally>
SliceCounts slice_counts(Tally const& tally) {
  SliceCounts out;
  for (auto const& [node, t] : tally) {
    auto& slices = out[&node];
    for (auto const& [sig, rec] : t.slices) slices[sig] = rec.count;
  }
  return out;
}

/// \return the builds of \p tally by value hash, less those \p before (an
///         earlier reading of the same tally, slice_counts) had, if given
template <class Tally>
std::unordered_map<std::size_t, BuildTotals> build_totals(
    Tally const& tally, SliceCounts const* before = nullptr) {
  std::unordered_map<std::size_t, BuildTotals> out;
  for (auto const& [node, t] : tally) {
    std::unordered_map<std::string, std::size_t> const* had = nullptr;
    if (before)
      if (auto const it = before->find(&node); it != before->end())
        had = &it->second;
    BuildTotals b;
    for (auto const& [sig, rec] : t.slices) {
      std::size_t n = rec.count;
      if (had)
        if (auto const it = had->find(sig); it != had->end()) n -= it->second;
      if (n == 0) continue;
      b.builds += n;
      b.flops += static_cast<double>(n) * rec.flops;
      b.exec += static_cast<double>(n) * rec.exec;
      b.flops_once += rec.flops;
      b.exec_once += rec.exec;
    }
    if (b.builds != 0) out[node->hash_value()] += b;
  }
  return out;
}

/// \brief The values \p cache keeps across evaluations, by hash.
///
/// What the schedule that ran keeps for the next evaluation, read off the
/// cache it ran over: the ordered executor publishes every cell its cell
/// table marks persistent (TableCell::persistent: amplitude-independent,
/// bound to no loop, and read by a cell that is built again in every
/// evaluation, or a root) to the cache's PersistentValueStore; the forest
/// descent keeps its persistent cache entries (CacheManager::persistent).
/// An amplitude-independent value none of whose readers is built again is
/// not kept, wherever it is homed: it is built in the first evaluation only,
/// and released.
/// \param cache the root cache of an evaluation that has run
template <class Cache>
std::unordered_set<std::size_t> kept_values(Cache const& cache) {
  std::unordered_set<std::size_t> out;
  cache.persistent_values().for_each(
      [&out](std::size_t hash, auto const&) { out.insert(hash); });
  cache.for_each_key([&](auto const& key) {
    if (cache.persistent(key) && cache.alive(key))
      out.insert(key->hash_value());
  });
  return out;
}

/// An amplitude-independent value that a schedule keeps across
/// evaluations, or rebuilds in every one, with what holding it costs and
/// saves: the model side (a dry evaluation) and the measured one (the
/// first evaluation of a run).
struct HoldCandidate {
  std::size_t hash = 0;
  std::string made_of;             ///< the tensor leaves under it, e.g. "C^2 g"
  std::string indices;             ///< its index spaces, e.g. "a<2> i i"
  std::size_t terms = 0;           ///< its occurrences in the forest
  double bytes = 0, elements = 0;  ///< modeled whole size
  /// some occurrence is held outside its consumer's loops (root_scope)
  bool held = false;
  /// the schedule keeps it across evaluations (kept_values)
  bool kept = false;
  /// builds per evaluation its held occurrences would take if not held:
  /// EvalExpr::held_rebuild_count over the occurrences an
  /// amplitude-dependent node consumes
  std::size_t rebuilds = 0;
  /// false if some held occurrence an amplitude-dependent node consumes
  /// does not record its rebuild count (held_rebuild_count 0: a schedule
  /// loaded from a document); \c rebuilds then counts only the others, and
  /// the rebuild costs below are unknown
  bool rebuilds_known = true;
  /// the builds attributed to it in the first and in a steady evaluation
  BuildTotals first, steady;
  /// measured: attributed wall seconds of the first evaluation, and its
  /// own stored size; negative when not measured
  double seconds = -1, realized_bytes = -1;

  /// model cost of building it once: the first evaluation's, if kept;
  /// one build of each slice, if rebuilt
  [[nodiscard]] double once_exec() const {
    return kept ? first.exec : first.exec_once;
  }
  /// model cost per evaluation were it not held: what a rebuilt value
  /// costs a steady evaluation; for a held one, its rebuilds times one
  /// build; none for a kept value that is not held (an invariant);
  /// negative when unknown (\c rebuilds_known)
  [[nodiscard]] double rebuild_exec() const {
    if (!kept) return steady.exec;
    if (!held) return 0.0;
    return rebuilds_known ? static_cast<double>(rebuilds) * first.exec_once
                          : -1.0;
  }
  /// rebuild_exec in flops
  [[nodiscard]] double rebuild_flops() const {
    if (!kept) return steady.flops;
    if (!held) return 0.0;
    return rebuilds_known ? static_cast<double>(rebuilds) * first.flops_once
                          : -1.0;
  }
  /// measured seconds per evaluation were it not held: those of a rebuilt
  /// value; for a held one its rebuilds times its seconds once; negative
  /// when not measured or unknown
  [[nodiscard]] double rebuild_seconds() const {
    if (seconds < 0) return -1;
    if (!kept) return seconds;
    if (!held) return 0.0;
    return rebuilds_known ? static_cast<double>(rebuilds) * seconds : -1.0;
  }
  /// model cost saved per evaluation and byte held; negative when unknown
  [[nodiscard]] double model_benefit() const {
    double const r = rebuild_exec();
    if (r < 0) return -1;
    return bytes > 0 ? r / bytes : 0.0;
  }
  /// seconds saved per evaluation and byte held (realized bytes where
  /// measured); negative when not measured or unknown
  [[nodiscard]] double measured_benefit() const {
    double const b = realized_bytes > 0 ? realized_bytes : bytes;
    double const s = rebuild_seconds();
    return s >= 0 && b > 0 ? s / b : -1;
  }
};

/// The hold candidates of a schedule and the attribution of its builds.
struct HoldCandidates {
  /// in model-benefit order, largest first
  std::vector<HoldCandidate> rows;
  /// value hash -> the hash of the candidate its builds are attributed to
  std::unordered_map<std::size_t, std::size_t> owner;
  /// builds attributed to no candidate (amplitude-dependent work)
  BuildTotals unowned_first, unowned_steady;
  /// measured seconds attributed to no candidate; negative when not
  /// measured
  double unowned_seconds = -1;
};

namespace detail {

/// "C^2 g": the labels of the tensor leaves under \p n, with
/// multiplicities
template <class Node>
std::string leaf_labels(Node const& n) {
  std::map<std::string, std::size_t> count;
  std::vector<Node const*> stack{&n};
  while (!stack.empty()) {
    Node const& x = *stack.back();
    stack.pop_back();
    if (x.leaf()) {
      if (x->is_tensor()) ++count[toUtf8(x->as_tensor().label())];
      continue;
    }
    stack.push_back(&x.left());
    stack.push_back(&x.right());
  }
  std::string s;
  for (auto const& [label, k] : count) {
    if (!s.empty()) s += ' ';
    s += label;
    if (k > 1) s += '^' + std::to_string(k);
  }
  return s;
}

/// "a<2> i i": the index spaces of \p n's value, a composite index with
/// the number of its proto indices
template <class Node>
std::string index_spaces(Node const& n) {
  std::string s;
  for (auto const& ix : n->canon_indices()) {
    if (!s.empty()) s += ' ';
    s += toUtf8(ix.space().base_key());
    if (ix.has_proto_indices())
      s += '<' + std::to_string(ix.proto_indices().size()) + '>';
  }
  return s;
}

}  // namespace detail

/// \brief The hold candidates of a metered forest, and the attribution of
///        every build to at most one of them.
///
/// A candidate is a non-leaf, amplitude-independent value that the schedule
/// keeps across evaluations (\p kept) or that an amplitude-dependent node
/// consumes in some occurrence (the boundary of an amplitude-independent
/// subtree, rebuilt in every evaluation unless held). Rows are per value
/// hash, merged over its occurrences. Walking the forest depth first, left
/// before right, roots in order, the first occurrence of a value decides its
/// owner: the nearest candidate at or above it (itself, if it is one); the
/// children of a later occurrence inherit that owner. A value under no
/// candidate is unowned. The rows and the unowned totals therefore add up to
/// \p first and \p steady.
///
/// Cost: two walks of the forest, each visiting every node once (the
/// children of a node are owned by it), plus one walk of the subtree of the
/// first occurrence of each candidate for its leaf labels; hash lookups
/// throughout, no recursion.
///
/// \param forest the metered forest
/// \param volatile_of value hash -> amplitude-dependent
///        (dryrun::compute_volatility)
/// \param kept the hashes of the values the schedule keeps across
///        evaluations (kept_values)
/// \param first, steady build totals by value hash of the first and a
///        steady evaluation (build_totals)
/// \param size_of `std::pair<double, double>(Node const&)`: the modeled
///        bytes and elements of a node's whole value
template <class Forest, class SizeOf>
HoldCandidates hold_candidates(
    Forest const& forest,
    std::unordered_map<std::size_t, bool> const& volatile_of,
    std::unordered_set<std::size_t> const& kept,
    std::unordered_map<std::size_t, BuildTotals> const& first,
    std::unordered_map<std::size_t, BuildTotals> const& steady,
    SizeOf const& size_of) {
  using Node = std::ranges::range_value_t<Forest>;
  auto const is_volatile = [&volatile_of](std::size_t h) {
    auto const it = volatile_of.find(h);
    return it != volatile_of.end() && it->second;
  };

  // every occurrence (iteratively: a Sum tree's spine is as deep as its
  // number of terms)
  struct Facts {
    std::size_t terms = 0, rebuilds = 0;
    bool held = false, volatile_consumer = false, rebuilds_known = true;
  };
  std::unordered_map<std::size_t, Facts> facts;
  std::vector<Node const*> roots;
  for (auto const& r : forest) roots.push_back(&r);
  {
    std::vector<std::pair<Node const*, bool>> stack;
    for (auto const* r : roots) stack.emplace_back(r, false);
    while (!stack.empty()) {
      auto const [np, consumer_volatile] = stack.back();
      stack.pop_back();
      Node const& n = *np;
      if (n.leaf()) continue;
      std::size_t const h = n->hash_value();
      bool const v = is_volatile(h);
      if (!v) {
        auto& f = facts[h];
        ++f.terms;
        f.volatile_consumer = f.volatile_consumer || consumer_volatile;
        if (n->root_scope()) {
          f.held = true;
          if (consumer_volatile) {
            f.rebuilds += n->held_rebuild_count();
            if (n->held_rebuild_count() == 0) f.rebuilds_known = false;
          }
        }
      }
      stack.emplace_back(&n.left(), v);
      stack.emplace_back(&n.right(), v);
    }
  }
  auto const candidate = [&](std::size_t h) {
    if (is_volatile(h)) return false;
    auto const it = facts.find(h);
    return kept.contains(h) ||
           (it != facts.end() && it->second.volatile_consumer);
  };

  HoldCandidates out;
  std::unordered_map<std::size_t, std::size_t> row_of;
  std::unordered_map<std::size_t, std::optional<std::size_t>> owner_of;
  {
    std::vector<std::pair<Node const*, std::optional<std::size_t>>> stack;
    for (auto i = roots.size(); i-- > 0;)
      stack.emplace_back(roots[i], std::nullopt);
    while (!stack.empty()) {
      auto const [np, inherited] = stack.back();
      stack.pop_back();
      Node const& n = *np;
      if (n.leaf()) continue;
      std::size_t const h = n->hash_value();
      std::optional<std::size_t> owner;
      if (auto const it = owner_of.find(h); it != owner_of.end()) {
        owner = it->second;
      } else {
        owner = inherited;
        if (candidate(h)) {
          owner = h;
          row_of.emplace(h, out.rows.size());
          auto const& f = facts.at(h);
          HoldCandidate r;
          r.hash = h;
          r.terms = f.terms;
          r.held = f.held;
          r.rebuilds = f.rebuilds;
          r.rebuilds_known = f.rebuilds_known;
          r.kept = kept.contains(h);
          std::tie(r.bytes, r.elements) = size_of(n);
          r.made_of = detail::leaf_labels(n);
          r.indices = detail::index_spaces(n);
          out.rows.push_back(std::move(r));
        }
        owner_of.emplace(h, owner);
        if (owner) out.owner.emplace(h, *owner);
      }
      stack.emplace_back(&n.right(), owner);
      stack.emplace_back(&n.left(), owner);
    }
  }
  for (auto const& [h, t] : first) {
    auto const it = out.owner.find(h);
    if (it == out.owner.end())
      out.unowned_first += t;
    else
      out.rows[row_of.at(it->second)].first += t;
  }
  for (auto const& [h, t] : steady) {
    auto const it = out.owner.find(h);
    if (it == out.owner.end())
      out.unowned_steady += t;
    else
      out.rows[row_of.at(it->second)].steady += t;
  }
  // owners are hashes, so the order of rows is free to change
  std::ranges::stable_sort(out.rows,
                           [](HoldCandidate const& a, HoldCandidate const& b) {
                             if (a.model_benefit() != b.model_benefit())
                               return a.model_benefit() > b.model_benefit();
                             return a.bytes > b.bytes;
                           });
  return out;
}

}  // namespace sequant::eval

#endif  // SEQUANT_CORE_EVAL_HOLD_CANDIDATES_HPP
