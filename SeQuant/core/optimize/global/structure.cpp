#include <SeQuant/core/container.hpp>
#include <SeQuant/core/hash.hpp>
#include <SeQuant/core/io/serialization/serialization.hpp>
#include <SeQuant/core/optimize/external_indices.hpp>
#include <SeQuant/core/optimize/fusion.hpp>
#include <SeQuant/core/optimize/fusion/graph.hpp>
#include <SeQuant/core/optimize/global/detail.hpp>
#include <SeQuant/core/optimize/permutations.hpp>
#include <SeQuant/core/optimize/sum_cost.hpp>
#include <SeQuant/core/reserved.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/indices.hpp>

#include <algorithm>
#include <functional>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <string_view>
#include <tuple>
#include <unordered_map>

namespace sequant::opt::detail::global {

namespace {

using opt::detail::scaled_tensor;
using opt::detail::sum_cost;
using opt::detail::tensor_key;

/// Label prefix of the placeholder tensors that stand in for the sum factors
/// of a product during the optimization of its tensor factors. The label
/// carries the equality hash of the sum, so equal sums have equal (and
/// different sums different) placeholders.
inline constexpr std::wstring_view placeholder_prefix = L"@__global_";

/// The label of \p t and its indices regardless of their order
/// The label of \p t and its slots in their order
std::wstring slot_key(const Tensor& t) {
  std::wstring key(t.label());
  for (const Index& i : t.braketaux())
    key += L"," + std::wstring(i.nonnull() ? i.full_label() : L"");
  return key;
}

/// A sum of the same tensor in different index orders (with coefficients) in a
/// form that does not depend on the names of the indices
struct PermutationSum {
  std::size_t hash;
  /// What the hash is made of, which tells sums of one hash apart
  std::wstring form;
  /// The slots of the tensor that all summands are expressed in
  Tensor reference;
};

/// @returns the canonical form of \p expr if it is a sum of scalar multiples of
/// the same tensor (with the same set of indices)
std::optional<PermutationSum> as_permutation_sum(const ExprPtr& expr) {
  if (!expr->is<Sum>()) return std::nullopt;
  struct Summand {
    const Tensor* tensor;
    std::wstring coefficient;
  };
  std::vector<Summand> summands;
  for (const ExprPtr& term : expr->as<Sum>().summands()) {
    if (term->is<Tensor>()) {
      summands.push_back({&term->as<Tensor>(), L"1"});
    } else if (term->is<Product>() &&
               term->as<Product>().factors().size() == 1 &&
               term->as<Product>().factors()[0]->is<Tensor>()) {
      const Product& prod = term->as<Product>();
      summands.push_back({&prod.factors()[0]->as<Tensor>(),
                          ex<Constant>(prod.scalar())->to_latex()});
    } else {
      return std::nullopt;
    }
  }
  if (summands.size() < 2) return std::nullopt;

  const auto slots = [](const Tensor& t) {
    std::vector<std::wstring> labels;
    for (const Index& i : t.braketaux())
      labels.push_back(i.nonnull() ? std::wstring(i.full_label()) : L"");
    return labels;
  };
  const Tensor& first = *summands.front().tensor;
  std::vector<std::wstring> sorted_first = slots(first);
  std::ranges::sort(sorted_first);
  for (const Summand& sm : summands) {
    const Tensor& t = *sm.tensor;
    std::vector<std::wstring> sorted = slots(t);
    std::ranges::sort(sorted);
    if (t.label() != first.label() || t.bra().size() != first.bra().size() ||
        t.ket().size() != first.ket().size() ||
        t.aux().size() != first.aux().size() || sorted != sorted_first)
      return std::nullopt;
  }

  // Express every summand by where the indices of the reference summand sit in
  // it; the reference is chosen such that this is minimal
  using SumKey =
      std::vector<std::tuple<std::wstring, std::vector<std::size_t>>>;
  std::optional<SumKey> best;
  std::size_t best_ref = 0;
  for (std::size_t r = 0; r < summands.size(); ++r) {
    const std::vector<std::wstring> ref = slots(*summands[r].tensor);
    SumKey key;
    for (const Summand& sm : summands) {
      std::vector<std::size_t> perm;
      for (const std::wstring& label : slots(*sm.tensor))
        perm.push_back(std::ranges::find(ref, label) - ref.begin());
      key.emplace_back(sm.coefficient, std::move(perm));
    }
    std::ranges::sort(key);
    if (!best || key < *best) {
      best = std::move(key);
      best_ref = r;
    }
  }
  std::size_t hash = std::hash<std::wstring>{}(std::wstring(first.label()));
  hash::combine(hash, first.bra().size());
  hash::combine(hash, first.ket().size());
  hash::combine(hash, first.aux().size());
  // The cost of forming the sum depends on the spaces of the indices
  const Tensor& reference = *summands[best_ref].tensor;
  for (const Index& i : reference.braketaux())
    hash::combine(hash, i.nonnull()
                            ? std::hash<std::wstring>{}(i.space().base_key())
                            : std::size_t{0});
  std::wstring form(first.label());
  for (std::size_t n : {first.bra().size(), first.ket().size()})
    form += L';' + std::to_wstring(n);
  for (const Index& i : reference.braketaux())
    form += L';' + std::wstring(i.nonnull() ? i.space().base_key() : L"");
  for (const auto& [coefficient, perm] : *best) {
    form += L'|' + coefficient;
    for (std::size_t p : perm) form += L',' + std::to_wstring(p);
    hash::combine(hash, std::hash<std::wstring>{}(coefficient));
    for (std::size_t p : perm) hash::combine(hash, p);
    hash::combine(hash, std::size_t{0xfffffff});
  }
  return PermutationSum{hash, std::move(form), reference};
}

/// Collects the factors of (nested) products. Sums are replaced by
/// placeholder tensors whose own structure is collected recursively.
class Collector {
 public:
  Collector(Structure& s, const OptimizeOptions& opts)
      : s_(s),
        is_volatile_(opts.batch_policy.is_volatile_leaf),
        fuse_(opts.global->fuse),
        // the search selects from them, hence none are dropped up front
        candidate_options_{.idx_to_extent = opts.idx_to_extent,
                           .inner_pow = opts.inner_pow,
                           .max_per_term = 0},
        rewrite_(opts.global->rewrite_sum) {}

  /// \p symmetrizer, if not null, is what the value of \p expr, a sum, is
  /// multiplied with
  std::size_t collect(const ExprPtr& expr, const IndexSet& externals,
                      const ExprPtr& symmetrizer = {}) {
    const std::size_t me = s_.nodes.size();
    s_.nodes.emplace_back();
    if (expr->is<Sum>()) {
      s_.nodes[me].kind = Node::Kind::Sum;
      for (const ExprPtr& summand : expr->as<Sum>().summands()) {
        const std::size_t c = collect(summand, externals);
        s_.nodes[me].children.push_back(c);
      }
      if (alternatives()) add_alternatives(me, expr, externals, symmetrizer);
    } else if (expr->is<Product>()) {
      s_.nodes[me].kind = Node::Kind::Term;
      s_.nodes[me].term = s_.terms.size();
      s_.terms.emplace_back();
      const std::size_t term_idx = s_.nodes[me].term;

      container::svector<ExprPtr> tensors, scalars;
      std::vector<std::pair<std::wstring, ExprPtr>> subs;
      container::svector<ExprPtr> placeholders;
      std::vector<std::pair<std::size_t, std::size_t>> deferred;
      Product::scalar_type prefactor = 1;
      flatten(expr, tensors, scalars, subs, placeholders, deferred, prefactor);
      make_placeholders(tensors, subs, placeholders, deferred, externals);

      container::svector<ExprPtr> factors;
      for (auto& f : tensors) factors.push_back(f);
      const std::size_t n_tensors = tensors.size();
      for (auto& f : scalars) factors.push_back(f);

      Term& term = s_.terms[term_idx];
      term.externals = externals;
      for (const auto& [label, sum] : subs) {
        note_volatility(label, sum);
        term.sub_labels.push_back(label);
        term.sub_exprs.push_back(sum);
      }
      term.sub_placeholders.assign(placeholders.begin(), placeholders.end());
      ExprPtr product = ex<Product>(Product{
          prefactor, factors.begin(), factors.end(), Product::Flatten::No});
      term.result = product;
      if (n_tensors >= min_tensors()) term.flat = product;
      // The sum factors are collected last: this may grow s_.terms
      std::vector<std::size_t> children;
      for (std::size_t i = 0; i < subs.size(); ++i) {
        // the sum keeps what the placeholder carries
        IndexSet kept;
        carried_atoms(kept, placeholders[i]->as<Tensor>().braketaux());
        children.push_back(collect(subs[i].second, kept));
      }
      s_.nodes[me].children = std::move(children);
      if (subs.empty() && n_tensors < min_tensors())
        s_.terms[term_idx].result = expr;
    } else {
      s_.nodes[me].kind = Node::Kind::Other;
      s_.nodes[me].expr = expr;
    }
    return me;
  }

 private:
  bool alternatives() const { return fuse_ || rewrite_; }
  /// Records whether the sum \p sum with the placeholder \p label is volatile,
  /// which it is if any tensor of it is
  void note_volatility(const std::wstring& label, const ExprPtr& sum) {
    if (!is_volatile_) return;
    bool result = false;
    sum->visit(
        [&](const ExprPtr& atom) {
          result |= atom->is<Tensor>() && is_volatile_(atom->as<Tensor>());
        },
        /* atoms_only = */ true);
    s_.volatile_sums.emplace(label, result);
  }
  /// With alternatives single contractions count too, as they may be shared
  /// with a replacement or what is in one
  std::size_t min_tensors() const { return alternatives() ? 2 : 3; }

  /// The alternatives for the summands of the sum \p expr with the node \p me.
  /// The replacements become further summands, whose terms take part in the
  /// result once their alternative is selected
  void add_alternatives(std::size_t me, const ExprPtr& expr,
                        const IndexSet& externals, const ExprPtr& symmetrizer) {
    // The summands may have been factorized already; what is searched are
    // the flat products of tensors
    std::vector<ExprPtr> flat_summands;
    const Sum& sum = expr->as<Sum>();
    for (std::size_t k = 0; k < sum.size(); ++k) {
      const Node& child = s_.nodes[s_.nodes[me].children[k]];
      const bool flat = child.kind == Node::Kind::Term &&
                        s_.terms[child.term].sub_labels.empty();
      flat_summands.push_back(flat ? s_.terms[child.term].result
                                   : sum.summand(k));
    }
    const ExprPtr flat_sum = ex<Sum>(std::move(flat_summands));

    // The candidates that only add up one tensor in different index orders
    // come first: they are cheap to form, and the search, which is greedy,
    // settles them before it opens up all others. As it only moves downwards
    // from there, it cannot end up worse than without the others.
    std::vector<SumAlternative> found;
    std::size_t n_primary = 0;
    if (fuse_) {
      FusionCandidateOptions permutations = candidate_options_;
      permutations.permutations_only = true;
      found = fusion_candidates(flat_sum, externals, permutations);
    }
    if (rewrite_)
      for (SumAlternative& a : rewrite_(flat_sum, externals))
        found.push_back(std::move(a));
    n_primary = found.size();
    if (fuse_) {
      // summands -> those of the primary ones that replace them
      std::map<std::vector<std::size_t>, std::vector<ExprPtr>> known;
      for (const SumAlternative& a : found)
        known[a.summands].push_back(a.replacement);
      for (SumAlternative& a :
           fusion_candidates(flat_sum, externals, candidate_options_)) {
        const auto it = known.find(a.summands);
        if (it == known.end() ||
            std::ranges::none_of(it->second, [&a](const ExprPtr& r) {
              return *r == *a.replacement;
            }))
          found.push_back(std::move(a));
      }
    }

    // not primary, such that the search can only move down from what it finds
    // without them
    if (fuse_) {
      const std::vector<Image> images =
          symmetrizer ? images_of(symmetrizer->as<Tensor>())
                      : std::vector<Image>(1);
      if (symmetrizer)
        for (SumAlternative& a : image_candidates(flat_sum, externals, images))
          found.push_back(std::move(a));
      for (SumAlternative& a : found) sort_unique(a.summands);
      for (SumAlternative& a : common_sum_candidates(found, images, externals))
        found.push_back(std::move(a));
    }

    for (std::size_t f = 0; f < found.size(); ++f)
      attach(me, std::move(found[f]), externals, f < n_primary);
  }

 public:
  /// Appends the replacement of \p a to the summands of the node \p me, see
  /// attach_alternative(). \returns the alternative
  std::size_t attach(std::size_t me, SumAlternative a,
                     const IndexSet& externals, bool primary) {
    sort_unique(a.summands);
    if (a.summands.empty() ||
        a.summands.back() >= s_.nodes[me].children.size() || !a.replacement ||
        !a.replacement->is<Product>())
      throw Exception(
          "optimize: an alternative needs summands of its sum and a product "
          "that replaces them");
    for (std::size_t k : a.summands) {
      const Node& child = s_.nodes[s_.nodes[me].children[k]];
      if (child.kind != Node::Kind::Term)
        throw Exception(
            "optimize: an alternative can only replace summands that are "
            "products");
      if (!s_.terms[child.term].needs.empty())
        throw Exception(
            "optimize: an alternative can not replace a replacement");
    }

    // collecting the replacement may add alternatives of its own sums
    const std::size_t c = collect(a.replacement, externals);
    const std::size_t id = s_.alternatives.size();
    s_.alternatives.push_back(
        {.replacement = s_.nodes[c].term, .primary = primary});
    s_.nodes[me].children.push_back(c);
    for_each_term(c, [&](Term& t) { t.needs.push_back(id); });
    // those that replace one of the same summands, which each summand of a
    // root node knows as what takes it out
    std::vector<std::size_t> conflicts;
    for (std::size_t k : a.summands) {
      const Term& summand = s_.terms[s_.nodes[s_.nodes[me].children[k]].term];
      conflicts.insert(conflicts.end(), summand.unless.begin(),
                       summand.unless.end());
    }
    sort_unique(conflicts);
    for (std::size_t other : conflicts) {
      auto& of_other = s_.alternatives[other].conflicts;
      of_other.insert(std::ranges::lower_bound(of_other, id), id);
    }
    s_.alternatives[id].conflicts = std::move(conflicts);
    for (std::size_t k : a.summands)
      for_each_term(s_.nodes[me].children[k],
                    [&](Term& t) { t.unless.push_back(id); });
    return id;
  }

  /// The alternatives for the summands of \p sum, multiplied with \p op, that
  /// use the image of a summand: `op X` does not change if a summand of `X` is
  /// replaced by its image under one of the permutations of `op`, and images
  /// have factors in common that the summands as written do not have
  std::vector<SumAlternative> image_candidates(
      const ExprPtr& sum, const IndexSet& externals,
      const std::vector<Image>& images) const {
    const std::size_t n = sum->size();
    // the summands under every image, the identity first
    std::vector<ExprPtr> all;
    all.reserve(n * images.size());
    FusionCandidateOptions options = candidate_options_;
    for (const Image& image : images)
      for (const ExprPtr& summand : sum->as<Sum>().summands()) {
        ExprPtr t = permuted(summand, image);
        options.same_term.push_back(all.size() % n);
        all.push_back(image.sign < 0 ? ex<Constant>(-1) * t : t);
      }

    std::vector<SumAlternative> result;
    for (SumAlternative& a :
         fusion_candidates(ex<Sum>(std::move(all)), externals, options)) {
      // if all members are under the same image the group is the image of one
      // of the summands as they are
      const std::size_t first = a.summands.front() / n;
      if (std::ranges::all_of(a.summands,
                              [&](std::size_t k) { return k / n == first; }))
        continue;
      for (std::size_t& k : a.summands) k %= n;
      result.push_back(std::move(a));
    }
    return result;
  }

  /// A sum up to a common number
  struct ScaledSum {
    /// equal for two sums if and only if their terms are, up to that number
    std::wstring key;
    Product::scalar_type scale = 1;
  };

  /// \returns \p sum, a sum of products of tensors, in a form that does not
  /// depend on the order of its terms or the names of their dummy indices
  static ScaledSum scaled_sum(const Sum& sum) {
    std::vector<std::pair<std::wstring, Product::scalar_type>> terms;
    terms.reserve(sum.size());
    for (const ExprPtr& summand : sum.summands()) {
      ExprPtr term = summand->clone();
      simplify(term);
      Product::scalar_type scalar = 1;
      if (term->is<Product>()) {
        scalar = term->as<Product>().scalar();
        term->as<Product>().scale(Product::scalar_type{1} / scalar);
      }
      terms.emplace_back(io::serialization::to_string(term), scalar);
    }
    std::ranges::sort(terms, {}, [](const auto& t) { return t.first; });
    ScaledSum result{.key = {}, .scale = terms.front().second};
    for (const auto& [term, scalar] : terms) {
      const Product::scalar_type ratio = scalar / result.scale;
      result.key += toUtf16(ratio.real().str() + "," + ratio.imag().str());
      result.key += L'*';
      result.key += term;
      result.key += L'|';
    }
    return result;
  }

  /// The indices that occur in a sum, by the role they have in its terms
  struct SumIndices {
    /// in a slot of more than one tensor of some term, or twice in one
    IndexSet repeated;
    /// not in exactly one slot of some term in which they occur
    IndexSet not_open;
  };

  static SumIndices indices_of_sum(const Sum& sum) {
    SumIndices result;
    for (const ExprPtr& term : sum.summands()) {
      std::map<Index, std::size_t> n_slots;
      term->visit(
          [&n_slots](const ExprPtr& atom) {
            if (!atom->is<Tensor>()) return;
            for (const Index& idx : atom->as<Tensor>().const_braketaux()) {
              if (!idx.nonnull()) continue;
              ++n_slots[idx];
              for (const Index& proto : idx.proto_indices())
                n_slots.try_emplace(proto, 0);
            }
          },
          /*atoms_only=*/true);
      for (const auto& [idx, n] : n_slots) {
        if (n > 1) result.repeated.insert(idx);
        if (n != 1) result.not_open.insert(idx);
      }
    }
    return result;
  }

  static container::svector<ExprPtr> tensors_of(const ExprPtr& expr) {
    container::svector<ExprPtr> result;
    expr->visit(
        [&result](const ExprPtr& atom) {
          if (atom->is<Tensor>()) result.push_back(atom);
        },
        /*atoms_only=*/true);
    return result;
  }

  /// Factors a sum out of two of the \p candidates, `F S + G (c S)` to
  /// `S (F + c G)`, where the sums may be equal only under one of the
  /// \p images, which then applies to the whole of the second candidate
  static std::vector<SumAlternative> common_sum_candidates(
      const std::vector<SumAlternative>& candidates,
      const std::vector<Image>& images, const IndexSet& externals) {
    // how many candidates each one is combined with at most, which keeps the
    // number of the results linear in that of the candidates
    constexpr std::size_t max_partners = 8;

    // the sum of a candidate is the last factor of its replacement
    const auto sum_of = [](const ExprPtr& replacement) -> const ExprPtr& {
      return replacement->as<Product>().factors().back();
    };
    // a candidate without the sum
    const auto rest_of = [](const ExprPtr& replacement) {
      const Product& product = replacement->as<Product>();
      auto rest = std::make_shared<Product>();
      rest->scale(product.scalar());
      for (std::size_t f = 0; f + 1 < product.factors().size(); ++f)
        rest->append(1, product.factor(f)->clone(), Product::Flatten::No);
      return rest;
    };
    // whether the sum of a candidate can be taken apart from the rest of it
    const auto separable = [&](const ExprPtr& replacement) {
      if (!replacement->is<Product>() ||
          replacement->as<Product>().factors().empty() ||
          !sum_of(replacement)->is<Sum>())
        return false;
      // a symmetrizer applies to the sum as well, wherever it is written
      for (const ExprPtr& t : tensors_of(replacement)) {
        const auto label = t->as<Tensor>().label();
        if (label == reserved::symm_label() ||
            label == reserved::antisymm_label())
          return false;
      }
      // the terms of the sum are compared one by one, which keeps the name of
      // an index shared with the outside only if it is open in the term
      IndexSet outer = fusion::indices_of(tensors_of(rest_of(replacement)));
      outer.insert(externals.begin(), externals.end());
      const SumIndices inner = indices_of_sum(sum_of(replacement)->as<Sum>());
      return std::ranges::none_of(inner.not_open, [&outer](const Index& idx) {
        return outer.contains(idx);
      });
    };
    // cheap to compare and the same under every image
    const auto shape = [&sum_of](const ExprPtr& replacement) {
      std::vector<std::wstring> labels;
      for (const ExprPtr& t : tensors_of(sum_of(replacement)))
        labels.emplace_back(t->as<Tensor>().label());
      std::ranges::sort(labels);
      std::wstring result = std::to_wstring(sum_of(replacement)->size());
      for (const std::wstring& label : labels) result += L' ' + label;
      return result;
    };
    std::map<std::wstring, std::vector<std::size_t>> by_shape;
    for (std::size_t i = 0; i < candidates.size(); ++i)
      if (separable(candidates[i].replacement))
        by_shape[shape(candidates[i].replacement)].push_back(i);

    struct Member {
      std::size_t candidate;
      std::size_t image;  // under which the sums agree
      Product::scalar_type scale;
    };
    std::map<std::wstring, std::vector<Member>> by_sum;
    for (const auto& [unused, members] : by_shape) {
      if (members.size() < 2) continue;
      for (std::size_t i : members)
        for (std::size_t k = 0; k < images.size(); ++k) {
          const ExprPtr r = permuted(candidates[i].replacement, images[k]);
          ScaledSum s = scaled_sum(sum_of(r)->as<Sum>());
          std::vector<Member>& same = by_sum[std::move(s.key)];
          if (same.empty() || same.back().candidate != i)
            same.push_back({i, k, s.scale});
        }
    }

    std::vector<SumAlternative> result;
    std::set<std::pair<std::size_t, std::size_t>> combined;
    std::vector<std::size_t> n_partners(candidates.size(), 0);
    for (const auto& [unused, members] : by_sum)
      for (std::size_t x = 0; x < members.size(); ++x)
        for (std::size_t y = x + 1; y < members.size(); ++y) {
          const Member &a = members[x], &b = members[y];
          if (n_partners[a.candidate] == max_partners) break;
          if (n_partners[b.candidate] == max_partners) continue;
          std::vector<std::size_t> summands;
          std::ranges::merge(candidates[a.candidate].summands,
                             candidates[b.candidate].summands,
                             std::back_inserter(summands));
          // a summand can only be replaced once
          if (std::ranges::adjacent_find(summands) != summands.end() ||
              !combined.insert(std::minmax(a.candidate, b.candidate)).second)
            continue;
          ++n_partners[a.candidate];
          ++n_partners[b.candidate];

          const ExprPtr ra =
              permuted(candidates[a.candidate].replacement, images[a.image]);
          const ExprPtr rb =
              permuted(candidates[b.candidate].replacement, images[b.image]);
          const std::shared_ptr<Product> fa = rest_of(ra), fb = rest_of(rb);
          fa->scale(images[a.image].sign);
          fb->scale(images[b.image].sign);
          fb->scale(b.scale / a.scale);

          // the dummies of the second factor must avoid those of the sum
          const container::map<Index, Index> fresh = fusion::fresh_names(
              fusion::indices_of(tensors_of(fb)),
              indices_of_sum(sum_of(ra)->as<Sum>()).repeated, externals);
          if (!fresh.empty())
            fb->visit(
                [&fresh](ExprPtr& atom) {
                  if (atom->is<Tensor>())
                    atom->as<Tensor>().transform_indices(fresh);
                },
                /*atoms_only=*/true);

          auto product = std::make_shared<Product>();
          product->append(1, sum_of(ra)->clone(), Product::Flatten::No);
          product->append(1, ex<Sum>(ExprPtrList{fa, fb}),
                          Product::Flatten::No);
          result.push_back({std::move(summands), std::move(product)});
        }
    return result;
  }

  /// Calls \p f with every term of the node \p n and below
  template <typename F>
  void for_each_term(std::size_t n, F&& f) {
    if (s_.nodes[n].kind == Node::Kind::Term) f(s_.terms[s_.nodes[n].term]);
    for (std::size_t c : s_.nodes[n].children) for_each_term(c, f);
  }
  void flatten(const ExprPtr& expr, container::svector<ExprPtr>& tensors,
               container::svector<ExprPtr>& scalars,
               std::vector<std::pair<std::wstring, ExprPtr>>& subs,
               container::svector<ExprPtr>& placeholders,
               std::vector<std::pair<std::size_t, std::size_t>>& deferred,
               Product::scalar_type& prefactor) {
    if (is_tensor_factor(*expr)) {
      tensors.push_back(expr);
    } else if (expr->is<Product>()) {
      const Product& prod = expr->as<Product>();
      prefactor *= prod.scalar();
      for (const ExprPtr& f : prod.factors())
        flatten(f, tensors, scalars, subs, placeholders, deferred, prefactor);
    } else if (expr->is<Sum>()) {
      if (auto perm = as_permutation_sum(expr)) {
        // Equal sums have equal placeholders whatever their indices are called
        const std::wstring label = distinct_label(
            std::wstring(placeholder_prefix) + std::to_wstring(perm->hash),
            {.form = perm->form});
        const Tensor& ref = perm->reference;
        tensors.push_back(
            ex<Tensor>(label, bra(ref.bra()), ket(ref.ket()), aux(ref.aux())));
        placeholders.push_back(tensors.back());
        subs.emplace_back(label, expr);
      } else {
        const std::wstring label = distinct_label(
            std::wstring(placeholder_prefix) +
                std::to_wstring(
                    static_cast<std::size_t>(expr->equality_hash())),
            {.expr = expr});
        // the indices depend on the other factors: see make_placeholders
        deferred.emplace_back(tensors.size(), subs.size());
        tensors.push_back(nullptr);
        placeholders.push_back(nullptr);
        subs.emplace_back(label, expr);
      }
    } else if (expr->is_scalar()) {
      scalars.push_back(expr);
    } else {
      throw Exception("optimize: unsupported factor in a product: " +
                      toUtf8(expr->to_latex()));
    }
  }

  /// @returns @p label, which is made of the hash of @p sum, extended if a
  /// different sum of this hash has been met before
  std::wstring distinct_label(std::wstring label, const SumIdentity& sum) {
    std::vector<SumIdentity>& met = s_.sum_labels[label];
    const auto it = std::ranges::find(met, sum);
    const std::size_t n = it - met.begin();
    if (it == met.end()) met.push_back(sum);
    if (n > 0) label += L'_' + std::to_wstring(n);
    return label;
  }

  /// Replaces the null entries of \p tensors and \p placeholders given by
  /// \p deferred (positions in both) by the stand-ins of the sums
  void make_placeholders(
      container::svector<ExprPtr>& tensors,
      const std::vector<std::pair<std::wstring, ExprPtr>>& subs,
      container::svector<ExprPtr>& placeholders,
      const std::vector<std::pair<std::size_t, std::size_t>>& deferred,
      const IndexSet& externals) {
    for (const auto& [pos, sub] : deferred) {
      IndexSet rest;
      for (std::size_t k = 0; k < tensors.size(); ++k)
        if (k != pos) {
          // a stand-in of another sum is replaced by the sum itself
          const auto other = std::ranges::find_if(
              deferred, [k](const auto& d) { return d.first == k; });
          rest.merge(exposed_atoms(other == deferred.end()
                                       ? tensors[k]
                                       : subs[other->second].second));
        }
      placeholders[sub] = placeholder_tensor(subs[sub].first, subs[sub].second,
                                             rest, &externals);
      tensors[pos] = placeholders[sub];
    }
  }

  Structure& s_;
  const std::function<bool(const Tensor&)>& is_volatile_;
  bool fuse_;
  const FusionCandidateOptions candidate_options_;
  const SumRewriter& rewrite_;
};

/// @returns the predicate of the volatile leaves of \p is_volatile, extended
/// by the placeholders of the sum factors of \p s, which must outlive it
std::function<bool(const Tensor&)> volatile_with_sums(
    const Structure& s, const std::function<bool(const Tensor&)>& is_volatile) {
  if (!is_volatile) return {};
  return [&s, is_volatile](const Tensor& t) {
    const auto it = s.volatile_sums.find(std::wstring(t.label()));
    return it != s.volatile_sums.end() ? it->second : is_volatile(t);
  };
}

/// The number of elements of a sum factor
cost_t sum_size(const Tensor& placeholder, const OptimizeOptions& opts) {
  container::svector<Index> slots;
  for (const Index& idx : placeholder.braketaux())
    if (idx.nonnull()) slots.push_back(idx);
  return inner_aware_volume<cost_t>(tot_indices<IndexSet>(slots),
                                    opts.idx_to_extent, opts.inner_pow);
}

}  // namespace

std::vector<std::size_t> collect_structure(
    Structure& s, const std::vector<ExprPtr>& roots,
    const std::vector<IndexSet>& externals, const OptimizeOptions& opts,
    const std::vector<ExprPtr>& symmetrizers) {
  SEQUANT_ASSERT(opts.global);
  SEQUANT_ASSERT(symmetrizers.empty() || symmetrizers.size() == roots.size());
  Collector collector(s, opts);
  for (std::size_t i = 0; i < roots.size(); ++i)
    s.roots.push_back(
        collector.collect(roots[i], externals[i],
                          symmetrizers.empty() ? ExprPtr{} : symmetrizers[i]));
  // no alternative is selected yet
  for (std::size_t ti = 0; ti < s.terms.size(); ++ti) {
    Term& t = s.terms[ti];
    for (const auto* ids : {&t.needs, &t.unless})
      for (std::size_t a : *ids) s.alternatives[a].affects.push_back(ti);
    if (!t.needs.empty()) set_active(t, false);
  }
  return s.roots;
}

std::size_t attach_alternative(Structure& s, const OptimizeOptions& opts,
                               std::size_t root, SumAlternative alternative,
                               const IndexSet& externals) {
  SEQUANT_ENFORCE(std::ranges::find(s.roots, root) != s.roots.end() &&
                  s.nodes[root].kind == Node::Kind::Sum);
  // without them small terms are not factorized
  SEQUANT_ENFORCE(opts.global->fuse || opts.global->rewrite_sum);
  const std::size_t first_term = s.terms.size();
  Collector collector(s, opts);
  const std::vector<std::size_t> replaced = alternative.summands;
  const std::size_t id = collector.attach(root, std::move(alternative),
                                          externals, /*primary=*/true);

  for (std::size_t ti = first_term; ti < s.terms.size(); ++ti) {
    Term& t = s.terms[ti];
    for (const auto* ids : {&t.needs, &t.unless})
      for (std::size_t a : *ids) s.alternatives[a].affects.push_back(ti);
    if (!t.needs.empty()) set_active(t, false);
  }
  Alternative& added = s.alternatives[id];
  for (std::size_t k : replaced)
    collector.for_each_term(s.nodes[root].children[k], [&](Term& t) {
      added.affects.push_back(static_cast<std::size_t>(&t - s.terms.data()));
      added.charges.insert(added.charges.end(), t.in_charges.begin(),
                           t.in_charges.end());
    });
  sort_unique(added.affects);
  sort_unique(added.charges);
  return id;
}

CostParams global_cost_params(const Structure& s, const OptimizeOptions& opts) {
  CostParams cost = cost_params(opts);
  cost.is_volatile_leaf =
      volatile_with_sums(s, opts.batch_policy.is_volatile_leaf);
  return cost;
}

void price_sum_factors(Structure& s, const OptimizeOptions& opts,
                       std::size_t first_node) {
  // sum_cost() is a time estimate, which does not add to memory sizes
  if (opts.objective_function == ObjectiveFunction::DenseSize) return;
  const auto is_volatile =
      volatile_with_sums(s, opts.batch_policy.is_volatile_leaf);
  const std::size_t first_charge = s.sum_charges.size();
  for (std::size_t n = first_node; n < s.nodes.size(); ++n) {
    const Node& node = s.nodes[n];
    if (node.kind != Node::Kind::Term) continue;
    Term& t = s.terms[node.term];
    // whether an alternative can take a summand out of (or into) a sum of t
    const auto varies = [&s, &t](std::size_t n) {
      const Node& child = s.nodes[n];
      return child.kind == Node::Kind::Term &&
             (s.terms[child.term].needs != t.needs ||
              s.terms[child.term].unless != t.unless);
    };
    for (std::size_t i = 0; i < t.sub_exprs.size(); ++i) {
      const Tensor& placeholder = t.sub_placeholders[i]->as<Tensor>();
      const cost_t size = sum_size(placeholder, opts);
      // a volatile sum is formed again whenever its value changes
      std::optional<double> weight;
      if (is_volatile && is_volatile(placeholder))
        weight = opts.volatile_weight;
      const Key key =
          std::hash<std::wstring>{}(t.sub_labels[i]) | (Key{1} << 63);
      const auto& summands = t.sub_exprs[i]->as<Sum>().summands();
      if ((t.flat || t.flat_saved) &&
          std::ranges::none_of(s.nodes[node.children[i]].children, varies)) {
        cost_t cost = sum_cost(size, summands, opts.roofline);
        if (weight) cost = cost_scaled(cost, *weight);
        t.sum_costs.emplace_back(key, cost);
      } else {
        s.sum_charges.push_back({.term = node.term,
                                 .node = node.children[i],
                                 .key = key,
                                 .summands = {summands.begin(), summands.end()},
                                 .size = size,
                                 .volatile_weight = weight});
      }
    }
  }

  // the tensors of the summands, and the alternatives that decide whether a
  // charge is paid and for what
  for (std::size_t c = first_charge; c < s.sum_charges.size(); ++c) {
    SumCharge& charge = s.sum_charges[c];
    const std::vector<std::size_t>& children = s.nodes[charge.node].children;
    std::unordered_map<std::wstring, std::size_t> tensors;
    for (std::size_t k = 0; k < children.size(); ++k) {
      // the replacement of an alternative is a tensor of its own
      const Tensor* tensor = k < charge.summands.size()
                                 ? scaled_tensor(charge.summands[k])
                                 : nullptr;
      const std::wstring key =
          tensor ? tensor_key(*tensor) : L"#" + std::to_wstring(k);
      charge.tensor.push_back(
          tensors.try_emplace(key, tensors.size()).first->second);
    }
    charge.n_tensors = tensors.size();

    const auto depends = [&s, c](std::size_t term, std::size_t k) {
      std::vector<std::size_t> on = s.terms[term].needs;
      on.insert(on.end(), s.terms[term].unless.begin(),
                s.terms[term].unless.end());
      sort_unique(on);
      for (std::size_t a : on) s.alternatives[a].charges.emplace_back(c, k);
      s.terms[term].in_charges.emplace_back(c, k);
    };
    depends(charge.term, Alternative::npos);
    for (std::size_t k = 0; k < children.size(); ++k)
      if (s.nodes[children[k]].kind == Node::Kind::Term)
        depends(s.nodes[children[k]].term, k);
  }
}

std::optional<cost_t> charge_cost(const SumCharge& charge, std::size_t summands,
                                  std::size_t tensors,
                                  const RooflineParams& roofline) {
  // a single summand is not a sum
  if (summands < 2) return std::nullopt;
  cost_t cost = sum_cost(charge.size, summands, tensors, roofline);
  if (charge.volatile_weight) cost = cost_scaled(cost, *charge.volatile_weight);
  return cost;
}

cost_t charge_sums(const Structure& s,
                   const std::function<bool(std::size_t)>& selected, bool share,
                   const RooflineParams& roofline) {
  cost_t total = 0;
  // key -> the cheapest way in which this sum is formed
  std::unordered_map<Key, cost_t> distinct;
  for (const SumCharge& charge : s.sum_charges) {
    if (!is_live(s.terms[charge.term], selected)) continue;
    std::size_t summands = 0, tensors = 0;
    std::vector<char> seen(charge.n_tensors, 0);
    for (std::size_t k = 0; k < charge.tensor.size(); ++k) {
      if (!is_formed(s, charge, k, selected)) continue;
      ++summands;
      if (!seen[charge.tensor[k]]) ++tensors;
      seen[charge.tensor[k]] = 1;
    }
    const std::optional<cost_t> cost =
        charge_cost(charge, summands, tensors, roofline);
    if (!cost) continue;
    if (!share) {
      total += *cost;
      continue;
    }
    const auto [it, inserted] = distinct.try_emplace(charge.key, *cost);
    if (!inserted && *cost < it->second) it->second = *cost;
  }
  for (const auto& [key, cost] : distinct) total += cost;
  return total;
}

ExprPtr rebuild(const Structure& s, std::size_t n) {
  const Node& node = s.nodes[n];
  switch (node.kind) {
    case Node::Kind::Other:
      return node.expr;
    case Node::Kind::Sum: {
      Sum::summands_type summands;
      for (std::size_t c : node.children) {
        const Node& child = s.nodes[c];
        if (child.kind == Node::Kind::Term && !s.terms[child.term].active)
          continue;
        summands.push_back(rebuild(s, c));
      }
      if (summands.size() == 1) return summands.front();
      return ex<Sum>(std::move(summands));
    }
    case Node::Kind::Term: {
      const Term& term = s.terms[node.term];
      if (term.sub_labels.empty()) return term.result;
      // Equal sums share the label of their placeholder, so the slots tell the
      // occurrences apart
      std::unordered_map<std::wstring, ExprPtr> subs;
      for (std::size_t i = 0; i < term.sub_labels.size(); ++i)
        subs.emplace(slot_key(term.sub_placeholders[i]->as<Tensor>()),
                     rebuild(s, node.children[i]));
      ExprPtr result = term.result.clone();
      result->visit(
          [&subs](ExprPtr& out) {
            if (!out->is<Tensor>()) return;
            auto it = subs.find(slot_key(out->as<Tensor>()));
            if (it != subs.end()) out = it->second.clone();
          },
          /* atoms_only = */ true);
      return result;
    }
  }
  return {};
}

}  // namespace sequant::opt::detail::global
