#include <SeQuant/core/optimize/permuted_factoring.hpp>

#include <SeQuant/core/container.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/hash.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/tensor_network.hpp>
#include <SeQuant/core/utility/string.hpp>

#include <range/v3/view/indirect.hpp>

#include <algorithm>
#include <cstddef>
#include <exception>
#include <map>
#include <memory>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace sequant {

namespace {

using IndexCounts = container::map<Index, int, Index::FullLabelCompare>;
using IndexMap = container::map<Index, Index, Index::FullLabelCompare>;

/// A product term in which the tensor factor `factor` is singled out
struct Candidate {
  std::size_t term;
  std::size_t factor;
  /// Canonicalization of the remainder (all other factors)
  TensorNetworkV3::SlotCanonicalizationMetadata md;
  /// Named indices (= indices of the singled-out factor that connect to the
  /// remainder, plus the external ones) in canonical order
  std::vector<Index> canonical;
  /// The singled-out tensor's label, the external indices of the term and the
  /// indices of the tensor that don't connect to the remainder. These must be
  /// identical for all members of a group.
  std::string key;
};

/// Candidates whose remainders are isomorphic (indices into the candidate list)
using Group = std::vector<std::size_t>;

std::wstring label_of(const Index &idx) {
  return std::wstring(idx.full_label());
}

/// @returns the non-null indices of the tensor (bra, ket and aux)
container::svector<Index> nonnull_indices(const Tensor &tensor) {
  container::svector<Index> result;
  for (const Index &idx : tensor.braketaux()) {
    if (idx.nonnull()) result.push_back(idx);
  }
  return result;
}

/// @returns the term as product if it consists of tensors only
const Product *pure_tensor_product(const ExprPtr &term) {
  if (!term->is<Product>()) return nullptr;
  const Product &prod = term->as<Product>();
  const bool pure = !prod.factors().empty() &&
                    std::ranges::all_of(prod.factors(), [](const ExprPtr &f) {
                      return f->is<Tensor>();
                    });
  return pure ? &prod : nullptr;
}

/// Appends a candidate for every factor of the given term that can be singled
/// out (if the remainder canonicalizes without a sign)
void add_candidates(std::size_t term, const Product &prod,
                    std::vector<Candidate> &candidates) {
  const auto &factors = prod.factors();
  if (factors.size() < 2) return;

  IndexCounts counts;
  for (const ExprPtr &f : factors) {
    for (const Index &idx : nonnull_indices(f->as<Tensor>())) counts[idx]++;
  }
  // Skip terms with indices that appear more than twice
  if (std::ranges::any_of(counts, [](const auto &kv) { return kv.second > 2; }))
    return;

  // External indices get unique colors (identical for all terms with the same
  // external indices)
  std::vector<Index> ext;
  for (const auto &[idx, n] : counts) {
    if (n == 1) ext.push_back(idx);
  }
  tensor_network::NamedIndexColorMap colors;
  std::string ext_key;
  for (std::size_t i = 0; i < ext.size(); ++i) {
    colors[ext[i]] = i + 1;
    ext_key += toUtf8(label_of(ext[i])) + ",";
  }

  for (std::size_t k = 0; k < factors.size(); ++k) {
    const Tensor &tk = factors[k]->as<Tensor>();
    const auto tk_idx = nonnull_indices(tk);
    if (tk_idx.size() < 2) continue;
    // all indices distinct (no self-contraction)
    {
      auto sorted = tk_idx;
      std::ranges::sort(sorted, Index::FullLabelCompare{});
      if (std::ranges::adjacent_find(sorted,
                                     [](const Index &a, const Index &b) {
                                       return a.full_label() == b.full_label();
                                     }) != sorted.end())
        continue;
    }

    container::svector<ExprPtr> rest;
    tensor_network::NamedIndexSet in_rest;
    for (std::size_t o = 0; o < factors.size(); ++o) {
      if (o == k) continue;
      rest.push_back(factors[o]->clone());
      for (const Index &idx : nonnull_indices(factors[o]->as<Tensor>()))
        in_rest.insert(idx);
    }

    tensor_network::NamedIndexSet named;
    std::string key = toUtf8(std::wstring(tk.label())) + "|" + ext_key + "|";
    std::vector<std::string> isolated;
    for (const Index &idx : tk_idx) {
      if (in_rest.contains(idx)) {
        named.insert(idx);
      } else {
        isolated.push_back(toUtf8(label_of(idx)));
      }
    }
    std::ranges::sort(isolated);
    for (const std::string &l : isolated) key += "!" + l;
    for (const Index &idx : ext) {
      if (in_rest.contains(idx)) named.insert(idx);
    }

    // Indices of the tensor that connect to the remainder (but are not
    // external) share color 0
    tensor_network::NamedIndexColorMap local_colors = colors;
    for (const Index &idx : named) {
      if (!local_colors.contains(idx)) local_colors[idx] = 0;
    }

    TensorNetworkV3 tn(rest);
    auto md = tn.canonicalize_slots(
        get_default_context_snapshot().cardinal_tensor_labels(), &named,
        TensorNetworkV3::SlotCanonicalizationMetadata::named_index_compare_t{},
        &local_colors);
    if (md.phase != 1) continue;

    Candidate c{term, k, std::move(md), {}, std::move(key)};
    for (const Index &idx :
         c.md.named_indices_canonical | ranges::views::indirect)
      c.canonical.push_back(idx);
    candidates.push_back(std::move(c));
  }
}

/// @returns the groups of candidates with isomorphic remainders that contain
/// more than one term, larger groups first
std::vector<Group> group_candidates(const std::vector<Candidate> &candidates) {
  std::unordered_map<std::size_t, std::vector<std::size_t>> buckets;
  for (std::size_t id = 0; id < candidates.size(); ++id) {
    std::size_t h = candidates[id].md.hash_value();
    hash::combine(h, std::hash<std::string>{}(candidates[id].key));
    buckets[h].push_back(id);
  }

  std::vector<Group> groups;
  for (const auto &[h, ids] : buckets) {
    // The hash only pre-selects: split into classes of isomorphic remainders
    std::vector<Group> classes;
    for (std::size_t id : ids) {
      auto cls = std::ranges::find_if(classes, [&](const Group &g) {
        const Candidate &rep = candidates[g.front()];
        const Candidate &c = candidates[id];
        return rep.key == c.key && rep.canonical.size() == c.canonical.size() &&
               rep.md.equivalent(c.md);
      });
      if (cls == classes.end()) {
        classes.push_back({id});
      } else {
        cls->push_back(id);
      }
    }

    for (Group &g : classes) {
      // at most one member per term
      Group unique;
      for (std::size_t id : g) {
        if (std::ranges::none_of(unique, [&](std::size_t u) {
              return candidates[u].term == candidates[id].term;
            }))
          unique.push_back(id);
      }
      if (unique.size() > 1) groups.push_back(std::move(unique));
    }
  }

  std::ranges::sort(groups, [&](const Group &a, const Group &b) {
    if (a.size() != b.size()) return a.size() > b.size();
    const Candidate &ca = candidates[a.front()];
    const Candidate &cb = candidates[b.front()];
    return std::tie(ca.term, ca.factor) < std::tie(cb.term, cb.factor);
  });
  return groups;
}

/// A sum is treated like one tensor without any symmetry by later steps, so
/// the tensor has to pair its bra/ket slots with the remainder as is.
std::shared_ptr<Tensor> without_symmetry(const Tensor &t) {
  return std::make_shared<Tensor>(
      t.label(), bra(t.bra()), ket(t.ket()), aux(t.aux()), Symmetry::Nonsymm,
      BraKetSymmetry::Nonsymm, ColumnSymmetry::Nonsymm);
}

/// @returns whether replacing the given factor of @p prod by @p t yields a
/// valid tensor network (the pairing of bra and ket slots is only verified
/// when the graph is built)
bool valid_with_rest(const Product &prod, std::size_t factor, const Tensor &t) {
  try {
    container::svector<ExprPtr> check;
    for (std::size_t o = 0; o < prod.factors().size(); ++o) {
      check.push_back(o == factor ? ExprPtr{without_symmetry(t)}
                                  : prod.factors()[o]->clone());
    }
    TensorNetworkV3 tn(check);
    tn.canonicalize_slots(
        get_default_context_snapshot().cardinal_tensor_labels());
    return true;
  } catch (const std::exception &) {
    return false;
  }
}

std::vector<std::wstring> sorted_labels(const Tensor &t) {
  std::vector<std::wstring> labels;
  for (const Index &idx : nonnull_indices(t)) labels.push_back(label_of(idx));
  std::ranges::sort(labels);
  return labels;
}

/// @returns the kind of slot (bra, ket, aux) every index of the tensor occupies
std::map<std::wstring, int> slot_kinds(const Tensor &t) {
  std::map<std::wstring, int> kinds;
  for (const Index &idx : t.bra()) {
    if (idx.nonnull()) kinds[label_of(idx)] = 0;
  }
  for (const Index &idx : t.ket()) {
    if (idx.nonnull()) kinds[label_of(idx)] = 1;
  }
  for (const Index &idx : t.aux()) {
    if (idx.nonnull()) kinds[label_of(idx)] = 2;
  }
  return kinds;
}

/// The terms of a group expressed as products of their (renamed) singled-out
/// tensor, together with the candidates they stem from
struct Combination {
  std::vector<ExprPtr> summands;
  std::vector<std::size_t> members;
};

/// Expresses the members of the group in terms of the representative's indices
/// @param flip whether to use the adjoint (bra and ket exchanged) of all
/// tensors
Combination combine(const Group &group,
                    const std::vector<Candidate> &candidates,
                    const std::vector<const Product *> &products, bool flip) {
  const Candidate &rep = candidates[group.front()];
  const Product &rprod = *products[rep.term];
  const Tensor &rtk = rprod.factors()[rep.factor]->as<Tensor>();

  const auto orient = [flip](std::shared_ptr<Tensor> t) {
    if (flip) t->adjoint();
    return t;
  };
  auto rep_oriented = orient(std::static_pointer_cast<Tensor>(rtk.clone()));
  if (!valid_with_rest(rprod, rep.factor, *rep_oriented)) return {};

  Combination result;
  for (std::size_t id : group) {
    const Candidate &c = candidates[id];
    const Product &prod = *products[c.term];
    auto tk =
        std::static_pointer_cast<Tensor>(prod.factors()[c.factor]->clone());
    IndexMap map;
    for (std::size_t m = 0; m < c.canonical.size(); ++m)
      map.emplace(c.canonical[m], rep.canonical[m]);
    tk->transform_indices(map);
    // the result must occupy the same set of indices as the representative
    if (sorted_labels(*tk) != sorted_labels(rtk)) continue;
    tk = orient(std::move(tk));
    // every index has to occupy the same kind of slot as in the representative
    if (slot_kinds(*tk) != slot_kinds(*rep_oriented)) continue;
    if (!valid_with_rest(rprod, rep.factor, *tk)) continue;
    result.summands.push_back(
        ex<Product>(prod.scalar(), ExprPtrList{tk}, Product::Flatten::No));
    result.members.push_back(id);
  }
  return result;
}

}  // namespace

std::vector<PermutedTermGroup> find_permuted_term_groups(
    const ExprPtr &expr, const std::function<bool(const ExprPtr &)> &accept) {
  std::vector<PermutedTermGroup> result;
  if (!expr->is<Sum>()) {
    return result;
  }

  const Sum &sum = expr->as<Sum>();
  const std::size_t n_terms = sum.size();
  std::vector<const Product *> products(n_terms, nullptr);
  std::vector<Candidate> candidates;
  for (std::size_t t = 0; t < n_terms; ++t) {
    products[t] = pure_tensor_product(sum.summand(t));
    if (products[t]) add_candidates(t, *products[t], candidates);
  }

  std::vector<bool> used(n_terms, false);
  for (const Group &group : group_candidates(candidates)) {
    if (std::ranges::any_of(
            group, [&](std::size_t id) { return used[candidates[id].term]; }))
      continue;

    const Candidate &rep = candidates[group.front()];
    const Product &rprod = *products[rep.term];

    // A tensor of bra-ket symmetry may appear with bra and ket exchanged
    Combination combo;
    for (const bool flip : {false, true}) {
      if (flip && rprod.factors()[rep.factor]->as<Tensor>().braket_symmetry() !=
                      BraKetSymmetry::Symm)
        break;
      combo = combine(group, candidates, products, flip);
      if (combo.summands.size() >= 2) break;
    }
    if (combo.summands.size() < 2) continue;

    std::vector<ExprPtr> factors;
    for (std::size_t o = 0; o < rprod.factors().size(); ++o) {
      if (o != rep.factor) factors.push_back(rprod.factors()[o]->clone());
    }
    factors.push_back(ex<Sum>(std::move(combo.summands)));
    ExprPtr fused = ex<Product>(Constant::scalar_type{1}, std::move(factors),
                                Product::Flatten::No);
    if (accept && !accept(fused)) continue;

    PermutedTermGroup found{.terms = {}, .fused = std::move(fused)};
    for (std::size_t id : combo.members) {
      used[candidates[id].term] = true;
      found.terms.push_back(candidates[id].term);
    }
    result.push_back(std::move(found));
  }
  return result;
}

ExprPtr factor_permuted_terms(
    const ExprPtr &expr, PermutedFactoringStats *stats,
    const std::function<bool(const ExprPtr &)> &accept) {
  PermutedFactoringStats local_stats;
  PermutedFactoringStats &st = stats ? *stats : local_stats;
  st = {};

  std::vector<PermutedTermGroup> groups =
      find_permuted_term_groups(expr, accept);
  if (groups.empty()) return expr;

  const Sum &sum = expr->as<Sum>();
  std::vector<bool> used(sum.size(), false);
  for (const PermutedTermGroup &g : groups) {
    for (std::size_t t : g.terms) used[t] = true;
    ++st.groups;
    st.terms_merged += g.terms.size();
    st.max_group_size = std::max(st.max_group_size, g.terms.size());
  }

  std::vector<ExprPtr> result;
  for (std::size_t t = 0; t < sum.size(); ++t) {
    if (!used[t]) result.push_back(sum.summand(t));
  }
  for (PermutedTermGroup &g : groups) result.push_back(std::move(g.fused));
  return ex<Sum>(std::move(result));
}

}  // namespace sequant
