#include <SeQuant/core/optimize/global/candidates.hpp>
#include <SeQuant/core/optimize/single_term.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/macros.hpp>

#include <bit>
#include <functional>
#include <numeric>
#include <unordered_set>

namespace sequant::opt::detail::global {

std::uint32_t SharedTable::intern(
    Key key, const cost_t& cost, std::size_t users,
    const std::array<std::uint32_t, 2>& children) {
  const auto [it, inserted] =
      ids_.try_emplace(key, static_cast<std::uint32_t>(cost_.size()));
  if (inserted) {
    cost_.push_back(cost);
    key_.push_back(key);
    users_.push_back(users);
    children_.push_back(children);
  }
  return it->second;
}

SharedNets find_shared_places(const std::vector<const TermLattice*>& lattices) {
  std::unordered_map<std::size_t, std::size_t> places;
  const auto formed = [](const TermLattice& l, std::size_t n) {
    return !l.splits[n].empty();
  };
  for (const TermLattice* l : lattices)
    for (std::size_t n = 0; n < l->splits.size(); ++n)
      if (formed(*l, n)) ++places[l->net_ids[n]];
  SharedNets shared;
  for (const auto& [net, count] : places)
    if (count >= 2) shared.emplace(net, count);
  // the parts of a shared subnetwork are shared, so that whatever is above a
  // subnetwork that is not shared is not shared either
  for (bool changed = true; changed;) {
    changed = false;
    for (const TermLattice* l : lattices)
      for (std::size_t n = l->splits.size(); n-- > 0;) {
        if (!formed(*l, n) || !shared.contains(l->net_ids[n])) continue;
        for (const auto& split : l->splits[n])
          for (const std::size_t part : {split.lp, split.rp})
            if (formed(*l, part))
              changed |=
                  shared.emplace(l->net_ids[part], places.at(l->net_ids[part]))
                      .second;
      }
  }
  return shared;
}

namespace {

/// The key of the shared subexpression \p sid in the SharedTable
Key table_key(Key sid, std::optional<std::size_t> own_term) {
  if (own_term) hash::combine(sid, *own_term);
  return sid;
}

}  // namespace

Candidate candidate_of(const std::vector<SubnetPool::Entry>& nodes,
                       const SharedNets& nets,
                       std::optional<std::size_t> own_term,
                       SharedTable& table) {
  Candidate result;
  std::vector<std::uint32_t> ids(nodes.size(), SharedTable::none);
  std::vector<std::array<std::uint32_t, 2>> children(
      nodes.size(), {SharedTable::none, SharedTable::none});
  std::vector<std::uint8_t> n_children(nodes.size(), 0);
  // the nodes are in pre-order: backwards, the parts come before the whole
  for (std::size_t i = nodes.size(); i-- > 0;) {
    const auto& node = nodes[i];
    if (const auto it = nets.find(node.net); it != nets.end()) {
      ids[i] = table.intern(table_key(node.sid, own_term), node.cost,
                            it->second, children[i]);
      result.shared.push_back(ids[i]);
    } else {
      result.priv += node.cost;
      for (const std::uint32_t child : children[i])
        if (child != SharedTable::none) result.operands.push_back(child);
    }
    if (node.parent >= 0 && ids[i] != SharedTable::none)
      children[node.parent][n_children[node.parent]++] = ids[i];
  }
  if (!nodes.empty()) result.root = ids.front();
  sort_unique(result.shared);
  std::ranges::sort(result.operands);
  return result;
}

namespace {

/// A tree over a subset of the tensors of a term
struct Partial {
  cost_t priv = 0;
  std::vector<std::uint32_t> shared;
  /// see Candidate
  std::uint32_t root = SharedTable::none;
  std::vector<std::uint32_t> operands;
  Key sid = 0;
  /// the two subtrees: subset and position
  std::uint32_t lp = 0, li = 0, rp = 0, ri = 0;
  /// the number of maximal shared subtrees
  std::uint32_t blocks = 0;
};

struct IdsHash {
  std::size_t operator()(const std::vector<std::uint32_t>& ids) const {
    std::size_t seed = ids.size();
    for (auto id : ids) hash::combine(seed, id);
    return seed;
  }
};

class Enumeration {
 public:
  Enumeration(const TermLattice& lattice, const SharedNets& nets,
              std::optional<std::size_t> own_term, SubnetPool& pool,
              SharedTable& table, const Genetic& method)
      : lattice_(lattice),
        nets_(nets),
        own_term_(own_term),
        pool_(pool),
        table_(table),
        method_(method),
        partials_(lattice.splits.size()) {}

  std::vector<Candidate> run() {
    if (method_.candidates != Genetic::Candidates::All) bound_ = optimum();
    for (std::size_t n = 1; n < partials_.size(); ++n) {
      if (std::has_single_bit(n))
        partials_[n].push_back(leaf(n));
      else if (!lattice_.splits[n].empty())
        build(n);
    }
    std::vector<Candidate> result;
    const std::size_t full = partials_.size() - 1;
    result.reserve(partials_[full].size());
    for (std::size_t i = 0; i < partials_[full].size(); ++i) {
      const Partial& p = partials_[full][i];
      Candidate c;
      c.priv = p.priv;
      c.shared = p.shared;
      c.root = p.root;
      c.operands = p.operands;
      emit(full, i, c.sequence);
      result.push_back(std::move(c));
    }
    return result;
  }

 private:
  /// The cost of the cheapest tree of the whole term on its own
  cost_t optimum() const {
    std::vector<cost_t> best(partials_.size(), 0);
    for (std::size_t n = 1; n < best.size(); ++n) {
      bool first = true;
      for (const auto& s : lattice_.splits[n]) {
        const cost_t c = best[s.lp] + best[s.rp] + s.cost;
        if (first || c < best[n]) best[n] = c;
        first = false;
      }
    }
    return best.back();
  }

  Partial leaf(std::size_t n) {
    Partial p;
    p.sid = pool_.struct_id(lattice_.net_ids[n], SubnetPool::no_child,
                            SubnetPool::no_child);
    return p;
  }

  cost_t shared_cost(const std::vector<std::uint32_t>& ids) const {
    cost_t sum = 0;
    for (auto id : ids) sum += table_.cost(id);
    return sum;
  }

  /// what a tree costs if the cost of every shared subexpression is split
  /// among the places that can compute it
  double score(const Partial& p) const {
    double sum = p.priv.template convert_to<double>();
    for (auto id : p.shared)
      sum += table_.cost(id).template convert_to<double>() /
             static_cast<double>(table_.users(id));
    return sum;
  }

  [[noreturn]] void too_many(std::size_t n) const {
    throw Exception(
        "optimize: a term of " + std::to_string(lattice_.n_tensors) +
        " tensors has more than max_candidates_per_term = " +
        std::to_string(method_.max_candidates_per_term) +
        " factorizations of a part of " + std::to_string(std::popcount(n)) +
        " tensors; choose a smaller candidate space (Beam or Blocks) or raise "
        "the limit");
  }

  void build(std::size_t n) {
    using Space = Genetic::Candidates;
    const Space space = method_.candidates;
    const auto net = lattice_.net_ids[n];
    const auto net_it = nets_.find(net);
    const bool shared = net_it != nets_.end();
    std::vector<Partial>& out = partials_[n];
    // trees with the same shared subexpressions are interchangeable
    std::unordered_map<std::vector<std::uint32_t>, std::size_t, IdsHash> index;
    cost_t block_total = 0;

    for (const auto& split : lattice_.splits[n]) {
      const auto& left = partials_[split.lp];
      const auto& right = partials_[split.rp];
      for (std::uint32_t li = 0; li < left.size(); ++li)
        for (std::uint32_t ri = 0; ri < right.size(); ++ri) {
          const Partial& a = left[li];
          const Partial& b = right[ri];
          Partial p;
          p.lp = split.lp;
          p.li = li;
          p.rp = split.rp;
          p.ri = ri;
          p.sid = pool_.struct_id(net, a.sid, b.sid);
          p.priv = a.priv + b.priv;
          std::ranges::set_union(a.shared, b.shared,
                                 std::back_inserter(p.shared));
          std::ranges::merge(a.operands, b.operands,
                             std::back_inserter(p.operands));
          if (shared) {
            const auto id =
                table_.intern(table_key(p.sid, own_term_), split.cost,
                              net_it->second, {a.root, b.root});
            p.root = id;
            auto pos = std::ranges::lower_bound(p.shared, id);
            if (pos == p.shared.end() || *pos != id) p.shared.insert(pos, id);
            p.blocks = 1;
          } else {
            p.priv += split.cost;
            p.blocks = a.blocks + b.blocks;
            for (const std::uint32_t child : {a.root, b.root})
              if (child != SharedTable::none)
                p.operands.insert(std::ranges::upper_bound(p.operands, child),
                                  child);
          }
          if (space != Space::All) {
            // the optimum of the term on its own is better
            if (bound_ < p.priv) continue;
            if (space == Space::Blocks) {
              if (p.blocks > method_.max_blocks) continue;
              if (shared) {
                // the inside of a block is built the cheapest way
                const cost_t total = p.priv + shared_cost(p.shared);
                if (out.empty()) {
                  out.push_back(std::move(p));
                  block_total = total;
                } else if (total < block_total) {
                  out.front() = std::move(p);
                  block_total = total;
                }
                continue;
              }
            }
            // and if they read the same shared values, which their additions
            // depend on
            std::vector<std::uint32_t> key = p.shared;
            key.push_back(SharedTable::none);
            key.insert(key.end(), p.operands.begin(), p.operands.end());
            const auto [it, inserted] =
                index.try_emplace(std::move(key), out.size());
            if (!inserted) {
              if (p.priv < out[it->second].priv) out[it->second] = std::move(p);
              continue;
            }
          }
          out.push_back(std::move(p));
          if ((space == Space::All || space == Space::Dominant) &&
              method_.max_candidates_per_term &&
              out.size() > method_.max_candidates_per_term)
            too_many(n);
        }
    }

    if (space == Space::All) return;
    if (!shared) drop_dominated(out);
    std::size_t keep = method_.max_candidates_per_term;
    if (space == Space::Beam && (!keep || method_.beam_width < keep))
      keep = method_.beam_width;
    if (space != Space::Dominant && keep && out.size() > keep) {
      std::vector<std::pair<double, std::size_t>> order;
      order.reserve(out.size());
      for (std::size_t i = 0; i < out.size(); ++i)
        order.emplace_back(score(out[i]), i);
      std::ranges::sort(order);
      std::vector<Partial> best;
      best.reserve(keep);
      for (std::size_t i = 0; i < keep; ++i)
        best.push_back(std::move(out[order[i].second]));
      out = std::move(best);
    }
  }

  /// Drops every tree that another one makes useless: replacing it by that one
  /// adds at most the shared subexpressions it does not have itself, and these
  /// cost no more than what is saved
  void drop_dominated(std::vector<Partial>& out) const {
    std::stable_sort(out.begin(), out.end(),
                     [](const Partial& a, const Partial& b) {
                       if (a.priv != b.priv) return a.priv < b.priv;
                       return a.shared.size() < b.shared.size();
                     });
    std::vector<Partial> kept;
    for (Partial& p : out) {
      const bool dominated = std::ranges::any_of(kept, [&](const Partial& q) {
        if (!std::ranges::includes(p.operands, q.operands)) return false;
        cost_t cost = q.priv;
        auto it = p.shared.begin();
        for (auto id : q.shared) {
          while (it != p.shared.end() && *it < id) ++it;
          if (it == p.shared.end() || *it != id) cost += table_.cost(id);
          if (p.priv < cost) return false;
        }
        return !(p.priv < cost);
      });
      if (!dominated) kept.push_back(std::move(p));
    }
    out = std::move(kept);
  }

  /// Appends the tree of partial \p i of subset \p n, the child with the
  /// lowest tensor first
  void emit(std::size_t n, std::size_t i, EvalSequence& seq) const {
    if (std::has_single_bit(n)) {
      seq.emplace_back(std::countr_zero(n));
      return;
    }
    const Partial& p = partials_[n][i];
    std::pair<std::uint32_t, std::uint32_t> first{p.lp, p.li},
        second{p.rp, p.ri};
    if (std::countr_zero(second.first) < std::countr_zero(first.first))
      std::swap(first, second);
    emit(first.first, first.second, seq);
    emit(second.first, second.second, seq);
    seq.push_back(-1);
  }

  const TermLattice& lattice_;
  const SharedNets& nets_;
  const std::optional<std::size_t> own_term_;
  SubnetPool& pool_;
  SharedTable& table_;
  const Genetic& method_;
  cost_t bound_ = 0;
  std::vector<std::vector<Partial>> partials_;
};

}  // namespace

std::vector<Candidate> enumerate_candidates(const TermLattice& lattice,
                                            const SharedNets& nets,
                                            std::optional<std::size_t> own_term,
                                            SubnetPool& pool,
                                            SharedTable& table,
                                            const Genetic& method) {
  return Enumeration{lattice, nets, own_term, pool, table, method}.run();
}

void materialize(Term& t, const EvalSequence& sequence,
                 const TermLattice& lattice, SubnetPool& pool) {
  const Product& prod = t.flat->as<Product>();
  container::svector<ExprPtr> tensors;
  for (const ExprPtr& f : prod.factors())
    if (is_tensor_factor(*f)) tensors.push_back(f);
  t.result = product_from_sequence(prod, tensors, sequence);

  struct Built {
    std::size_t subset;
    Key sid;
    /// nodes of the subtree, pre-order, with parents relative to the first one
    std::vector<SubnetPool::Entry> nodes;
  };
  std::vector<Built> stack;
  for (const int i : sequence) {
    if (i >= 0) {
      const std::size_t n = std::size_t{1} << i;
      stack.push_back({n,
                       pool.struct_id(lattice.net_ids[n], SubnetPool::no_child,
                                      SubnetPool::no_child),
                       {}});
      continue;
    }
    Built b = std::move(stack.back());
    stack.pop_back();
    Built a = std::move(stack.back());
    stack.pop_back();
    const std::size_t n = a.subset | b.subset;
    const auto split = std::ranges::find_if(lattice.splits[n], [&](auto& s) {
      return s.lp == a.subset || s.rp == a.subset;
    });
    SEQUANT_ASSERT(split != lattice.splits[n].end());
    Built result{n, pool.struct_id(lattice.net_ids[n], a.sid, b.sid), {}};
    result.nodes.push_back({result.sid, split->cost, -1, lattice.net_ids[n]});
    for (Built* child : {&a, &b}) {
      const int offset = static_cast<int>(result.nodes.size());
      for (auto node : child->nodes) {
        node.parent = node.parent < 0 ? 0 : node.parent + offset;
        result.nodes.push_back(node);
      }
    }
    stack.push_back(std::move(result));
  }
  SEQUANT_ASSERT(stack.size() == 1);
  t.nodes = std::move(stack.back().nodes);
}

}  // namespace sequant::opt::detail::global
