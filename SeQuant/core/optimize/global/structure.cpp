#include <SeQuant/core/container.hpp>
#include <SeQuant/core/hash.hpp>
#include <SeQuant/core/io/serialization/serialization.hpp>
#include <SeQuant/core/optimize/cost_model.hpp>
#include <SeQuant/core/optimize/external_indices.hpp>
#include <SeQuant/core/optimize/fusion.hpp>
#include <SeQuant/core/optimize/fusion/graph.hpp>
#include <SeQuant/core/optimize/global/detail.hpp>
#include <SeQuant/core/optimize/global/sum_value.hpp>
#include <SeQuant/core/optimize/permutations.hpp>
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

/// Label prefix of the placeholder tensors that stand in for the sum factors
/// of a product during the optimization of its tensor factors. The label
/// carries the equality hash of the sum, so equal sums have equal (and
/// different sums different) placeholders.
inline constexpr std::wstring_view placeholder_prefix = L"@__global_";

/// Whether an index is in a bra (else a ket) slot
using SlotSides = container::map<Index, bool>;

/// Adds to \p sides where (or, if \p opposite, where not) the tensors of
/// \p expr without bra-ket symmetry have their indices, keeping what is known
void add_slot_sides(SlotSides& sides, const ExprPtr& expr, bool opposite) {
  expr->visit(
      [&sides, opposite](const ExprPtr& atom) {
        if (!atom->is<Tensor>()) return;
        const Tensor& t = atom->as<Tensor>();
        if (t.braket_symmetry() == BraKetSymmetry::Symm) return;
        for (const Index& i : t.bra())
          if (i.nonnull()) sides.try_emplace(i, !opposite);
        for (const Index& i : t.ket())
          if (i.nonnull()) sides.try_emplace(i, opposite);
      },
      /*atoms_only=*/true);
}

/// \returns whether the slots of \p summand have its open indices on the \p
/// sides
bool has_sides(const ExprPtr& summand, const SlotSides& sides) {
  const auto open = get_unique_indices(summand);
  const auto on = [&sides](const auto& slots, bool is_bra) {
    return std::ranges::all_of(slots, [&](const Index& i) {
      const auto it = i.nonnull() ? sides.find(i) : sides.end();
      return it == sides.end() || it->second == is_bra;
    });
  };
  return on(open.bra, true) && on(open.ket, false);
}

/// \returns \p sum written such that its first summand, whose slots say what
/// those of the sum are (e.g. to binarize()), has them on the \p sides
ExprPtr leading_with_sides(const ExprPtr& sum, const SlotSides& sides) {
  if (!sum->is<Sum>()) return sum;
  std::vector<ExprPtr> summands(sum->as<Sum>().summands().begin(),
                                sum->as<Sum>().summands().end());
  if (has_sides(summands.front(), sides)) return sum;
  const auto other = std::ranges::find_if(
      summands, [&sides](const ExprPtr& s) { return has_sides(s, sides); });
  if (other != summands.end()) {
    std::rotate(summands.begin(), other, std::next(other));
  } else {
    // transpose the bra-ket symmetric tensors that are the wrong way round
    ExprPtr first = summands.front()->clone();
    const auto transpose = [&sides](ExprPtr& atom) {
      if (!atom->is<Tensor>()) return;
      const Tensor& t = atom->as<Tensor>();
      if (t.braket_symmetry() != BraKetSymmetry::Symm) return;
      // dummies count too: the sides of an intermediate come from its operands
      const auto wrong = [&sides](const auto& slots, bool is_bra) {
        return std::ranges::any_of(slots, [&](const Index& i) {
          const auto it = i.nonnull() ? sides.find(i) : sides.end();
          return it != sides.end() && it->second != is_bra;
        });
      };
      if (wrong(t.bra(), true) || wrong(t.ket(), false))
        atom = ex<Tensor>(std::wstring(t.label()), bra(t.ket()), ket(t.bra()),
                          aux(t.aux()), t.symmetry(), t.braket_symmetry(),
                          t.column_symmetry());
    };
    // visit() leaves out the expression itself
    if (first->is<Tensor>())
      transpose(first);
    else
      first->visit(transpose, /*atoms_only=*/true);
    summands.front() = std::move(first);
  }
  return ex<Sum>(summands);
}

/// \returns the placeholder \p t with its bra and ket indices on the \p sides.
/// If that changes it, its label says which slots moved, as the slots of
/// placeholders with equal labels correspond by position
ExprPtr on_sides(const Tensor& t, const SlotSides& sides) {
  container::svector<Index> bra_, ket_;
  std::wstring moved;
  std::size_t position = 0;
  const auto place = [&](const auto& slots, bool is_bra) {
    for (const Index& i : slots) {
      const auto it = i.nonnull() ? sides.find(i) : sides.end();
      const bool to_bra = it == sides.end() ? is_bra : it->second;
      // not '_', which distinct_label() uses
      if (to_bra != is_bra) moved += L"~" + std::to_wstring(position);
      (to_bra ? bra_ : ket_).push_back(i);
      ++position;
    }
  };
  place(t.bra(), true);
  place(t.ket(), false);
  return ex<Tensor>(std::wstring(t.label()) + moved, bra(bra_), ket(ket_),
                    aux(t.aux()));
}

/// The label of \p t and its indices regardless of their order
/// The label of \p t and its slots in their order
std::wstring slot_key(const Tensor& t) {
  std::wstring key(t.label());
  for (const Index& i : t.braketaux())
    key += L"," + std::wstring(i.nonnull() ? i.full_label() : L"");
  return key;
}

/// Collects the factors of (nested) products. Sums are replaced by
/// placeholder tensors whose own structure is collected recursively.
class Collector {
 public:
  Collector(Structure& s, const OptimizeOptions& opts)
      : s_(s),
        is_volatile_(opts.batch_policy.is_volatile_leaf),
        is_hamiltonian_(opts.is_hamiltonian_tensor),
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
      const std::vector<Constant::scalar_type> scales =
          make_placeholders(tensors, subs, placeholders, deferred, externals);
      for (const Constant::scalar_type& scale : scales) prefactor *= scale;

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
      term.sub_scales = scales;
      term.sub_placeholders.assign(placeholders.begin(), placeholders.end());
      ExprPtr product = ex<Product>(Product{
          prefactor, factors.begin(), factors.end(), Product::Flatten::No});
      term.result = product;
      // single contractions count too, as they may be shared
      if (n_tensors >= 2) term.flat = product;
      // The sum factors are collected last: this may grow s_.terms
      std::vector<std::size_t> children;
      for (std::size_t i = 0; i < subs.size(); ++i) {
        // the sum keeps what the placeholder carries
        IndexSet kept;
        carried_atoms(kept, placeholders[i]->as<Tensor>().braketaux());
        children.push_back(collect(subs[i].second, kept));
      }
      s_.nodes[me].children = std::move(children);
      if (subs.empty() && n_tensors < 2) s_.terms[term_idx].result = expr;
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
    auto [found, n_primary] = candidates(flat_sum, externals, symmetrizer);
    for (std::size_t f = 0; f < found.size(); ++f)
      attach(me, std::move(found[f]), externals, f < n_primary);
  }

  /// The alternatives for the summands of \p flat_sum, a sum of products of
  /// tensors, and how many of them are primary. \p rewrite tells whether
  /// GlobalOptimizationOptions::rewrite_sum is asked too
  std::pair<std::vector<SumAlternative>, std::size_t> candidates(
      const ExprPtr& flat_sum, const IndexSet& externals,
      const ExprPtr& symmetrizer, bool rewrite = true) {
    std::vector<SumAlternative> found;
    std::size_t n_primary = 0;
    if (fuse_) {
      FusionCandidateOptions permutations = candidate_options_;
      permutations.permutations_only = true;
      found = fusion_candidates(flat_sum, externals, permutations);
    }
    if (rewrite && rewrite_)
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
    return {std::move(found), n_primary};
  }

 public:
  /// @returns whether @p replacement, or its first summand, is a product with
  /// a sum, with none of the Hamiltonian tensors outside of sums. Which of the
  /// operands of a contraction of two sums is the factor makes no difference.
  bool takes_out_no_hamiltonian(const ExprPtr& replacement) const {
    // the terms that stay as they are follow the new product
    const ExprPtr& product = replacement->is<Sum>()
                                 ? replacement->as<Sum>().summand(0)
                                 : replacement;
    bool has_sum = false;
    const auto none = [&](const auto& self, const ExprPtr& factor) -> bool {
      if (factor->is<Sum>()) has_sum = true;
      if (factor->is<Tensor>()) return !is_hamiltonian_(factor->as<Tensor>());
      return !factor->is<Product>() ||
             std::ranges::all_of(
                 factor->as<Product>().factors(),
                 [&self](const ExprPtr& f) { return self(self, f); });
    };
    return product->is<Product>() && none(none, product) && has_sum;
  }

  /// See factor_proposals()
  std::vector<SumAlternative> proposals(std::size_t sum,
                                        const IndexSet& externals,
                                        const ExprPtr& symmetrizer,
                                        std::size_t* n_factored,
                                        const IndexSet& reserved) {
    const Node& node = s_.nodes[sum];
    if (!fuse_ || node.kind != Node::Kind::Sum) return {};

    // summands -> the replacements of the alternatives that the sum has
    std::map<std::vector<std::size_t>, std::vector<ExprPtr>> known;
    for (std::size_t c : node.children) {
      const Node& child = s_.nodes[c];
      if (child.kind != Node::Kind::Term) continue;
      const std::size_t a = s_.terms[child.term].replaces;
      // rebuilt like the proposals, such that equal ones compare equal
      if (a != Alternative::npos)
        if (ExprPtr rebuilt = without_placeholders(s_.alternatives[a].expr,
                                                   externals, reserved))
          known[s_.alternatives[a].summands].push_back(std::move(rebuilt));
    }

    Sum::summands_type live;
    // the position of every live summand among the children
    std::vector<std::size_t> position;
    std::vector<std::vector<std::size_t>> originals;
    std::vector<bool> derived;
    for (std::size_t k = 0; k < node.children.size(); ++k) {
      const Node& child = s_.nodes[node.children[k]];
      if (child.kind != Node::Kind::Term) continue;
      const Term& t = s_.terms[child.term];
      if (!t.active) continue;
      live.push_back(t.flat ? t.flat : t.result);
      position.push_back(k);
      const bool replaces = t.replaces != Alternative::npos;
      if (replaces)
        originals.push_back(s_.alternatives[t.replaces].summands);
      else
        originals.push_back({k});
      derived.push_back(replaces || !t.sub_labels.empty());
    }
    if (live.size() < 2) return {};

    // the stand-ins of sums are put back where a proposal is made of them
    const Sum::summands_type now = live;
    // the user's rewrite_sum does not know the stand-ins of sums
    auto found = candidates(ex<Sum>(std::move(live)), externals, symmetrizer,
                            /*rewrite=*/false)
                     .first;
    // those that involve something factored are new, hence come first
    std::vector<SumAlternative> result, others;
    for (SumAlternative& a : found) {
      const bool factored = std::ranges::any_of(
          a.summands, [&derived](std::size_t k) { return derived[k]; });
      std::vector<std::size_t> summands;
      for (std::size_t k : a.summands)
        summands.insert(summands.end(), originals[k].begin(),
                        originals[k].end());
      sort_unique(summands);
      // a replacement of several terms goes as a whole: the terms of it that
      // the proposal does not use stay as they are
      Sum::summands_type kept;
      for (std::size_t j = 0; j < now.size(); ++j)
        if (std::ranges::find(a.summands, j) == a.summands.end() &&
            std::ranges::includes(summands, originals[j]))
          kept.push_back(now[j]);
      ExprPtr whole = a.replacement;
      if (!kept.empty()) {
        kept.insert(kept.begin(), whole);
        whole = ex<Sum>(std::move(kept));
      }
      ExprPtr replacement = without_placeholders(whole, externals, reserved);
      if (!replacement ||
          !(replacement->is<Product>() || replacement->is<Sum>()))
        continue;
      auto& of_summands = known[summands];
      if (std::ranges::any_of(of_summands, [&replacement](const ExprPtr& e) {
            return *e == *replacement;
          }))
        continue;
      of_summands.push_back(replacement);
      (factored ? result : others)
          .push_back({.summands = std::move(summands),
                      .replacement = std::move(replacement)});
    }
    // which proposals come first is a heuristic, see
    // OptimizeOptions::is_hamiltonian_tensor
    if (is_hamiltonian_)
      for (auto* proposals : {&result, &others})
        std::ranges::stable_partition(
            *proposals, [this](const SumAlternative& a) {
              return takes_out_no_hamiltonian(a.replacement);
            });
    if (n_factored) *n_factored = result.size();
    result.insert(result.end(), std::make_move_iterator(others.begin()),
                  std::make_move_iterator(others.end()));
    return result;
  }

 private:
  /// \returns \p expr with the sums in the place of the tensors that stand for
  /// them and no dummy index among \p reserved, or null if that can't be done
  ExprPtr without_placeholders(const ExprPtr& expr, const IndexSet& externals,
                               const IndexSet& reserved) const {
    IndexSet taken = externals;
    taken.insert(reserved.begin(), reserved.end());
    if (!collect_tensor_indices(expr, taken)) return nullptr;

    bool ok = true;
    // the sum that \p atom stands for, with its indices named to fit, or \p
    // atom
    const auto substitute = [&](const ExprPtr& atom) -> ExprPtr {
      if (!atom->is<Tensor>() ||
          !atom->as<Tensor>().label().starts_with(placeholder_prefix))
        return atom->clone();
      const Tensor& placeholder = atom->as<Tensor>();
      const auto it = s_.stood_for.find(std::wstring(placeholder.label()));
      container::svector<Index> slots;
      for (const Index& i : placeholder.braketaux())
        if (i.nonnull()) slots.push_back(i);
      if (it == s_.stood_for.end() || slots.size() != it->second.slots.size()) {
        ok = false;
        return atom->clone();
      }
      ExprPtr sum = it->second.sum->clone();
      IndexSet own;
      if (!collect_tensor_indices(sum, own)) {
        ok = false;
        return atom->clone();
      }
      container::map<Index, Index> names;
      for (std::size_t p = 0; p < slots.size(); ++p) {
        own.erase(it->second.slots[p]);
        if (it->second.slots[p] != slots[p])
          names.emplace(it->second.slots[p], slots[p]);
      }
      // the dummy indices of the sum must not collide with anything
      auto fresh = fusion::fresh_names(own, taken, {});
      for (const Index& i : own) {
        const auto renamed = fresh.find(i);
        taken.insert(renamed == fresh.end() ? i : renamed->second);
      }
      names.insert(fresh.begin(), fresh.end());
      sum->visit(
          [&names](ExprPtr& f) {
            if (!f->is<Tensor>()) return;
            f->as<Tensor>().transform_indices(names);
          },
          /*atoms_only=*/true);
      return sum;
    };
    // built anew, such that a sum in the place of a summand becomes a part of
    // the sum around it
    const auto rebuild = [&substitute](const auto& self,
                                       const ExprPtr& e) -> ExprPtr {
      if (e->is<Sum>()) {
        Sum::summands_type summands;
        for (const ExprPtr& summand : e->as<Sum>().summands())
          summands.push_back(self(self, summand));
        return ex<Sum>(std::move(summands));
      }
      if (e->is<Product>()) {
        const Product& product = e->as<Product>();
        container::svector<ExprPtr> factors;
        for (const ExprPtr& factor : product.factors())
          factors.push_back(self(self, factor));
        // a sum on its own must not stay wrapped, to become part of the sum
        // around it
        if (factors.size() == 1 && product.scalar() == 1)
          return factors.front();
        return ex<Product>(product.scalar(), std::move(factors),
                           Product::Flatten::No);
      }
      return substitute(e);
    };
    ExprPtr result = rebuild(rebuild, expr);
    if (!ok) return nullptr;

    // dummy indices of the summands themselves, or those that factoring chose,
    // can be in use around the sum too
    return without_clashes(result, externals, reserved);
  }

 public:
  /// Appends the replacement of \p a to the summands of the node \p me, see
  /// attach_alternative(). \returns the alternative
  std::size_t attach(std::size_t me, SumAlternative a,
                     const IndexSet& externals, bool primary,
                     const std::vector<std::size_t>& outer = {}) {
    sort_unique(a.summands);
    std::vector<ExprPtr> parts;
    if (a.replacement && a.replacement->is<Sum>())
      for (const ExprPtr& part : a.replacement->as<Sum>().summands())
        parts.push_back(part);
    else
      parts.push_back(a.replacement);
    if (a.summands.empty() ||
        a.summands.back() >= s_.nodes[me].children.size() || parts.empty() ||
        !std::ranges::all_of(parts, [](const ExprPtr& part) {
          return part && part->is<Product>();
        }))
      throw Exception(
          "optimize: an alternative needs summands of its sum and a product, "
          "or a sum of products, that replaces them");
    for (std::size_t k : a.summands) {
      const Node& child = s_.nodes[s_.nodes[me].children[k]];
      if (child.kind != Node::Kind::Term)
        throw Exception(
            "optimize: an alternative can only replace summands that are "
            "products");
      if (s_.terms[child.term].replaces != Alternative::npos)
        throw Exception(
            "optimize: an alternative can not replace a replacement");
    }

    // collecting the replacement may add alternatives of its own sums
    std::vector<std::size_t> nodes;
    for (const ExprPtr& part : parts) nodes.push_back(collect(part, externals));
    const std::size_t id = s_.alternatives.size();
    s_.alternatives.push_back({.replacement = s_.nodes[nodes.front()].term,
                               .expr = a.replacement,
                               .summands = a.summands,
                               .primary = primary});
    for (std::size_t c : nodes) {
      const std::size_t term = s_.nodes[c].term;
      if (c != nodes.front()) s_.alternatives[id].siblings.push_back(term);
      s_.nodes[me].children.push_back(c);
      s_.terms[term].replaces = id;
      for_each_term(c, [&](Term& t) { t.needs.push_back(id); });
    }
    // those that replace one of the same summands, which each summand of a
    // root node knows as what takes it out
    std::vector<std::size_t> conflicts;
    for (std::size_t k : a.summands) {
      const Term& summand = s_.terms[s_.nodes[s_.nodes[me].children[k]].term];
      conflicts.insert(conflicts.end(), summand.unless.begin(),
                       summand.unless.end());
    }
    sort_unique(conflicts);
    // what takes out the whole sum is no conflict
    std::erase_if(conflicts, [&outer](std::size_t b) {
      return std::ranges::find(outer, b) != outer.end();
    });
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
      // the label and the indices depend on the other factors: see
      // make_placeholders
      deferred.emplace_back(tensors.size(), subs.size());
      tensors.push_back(nullptr);
      placeholders.push_back(nullptr);
      subs.emplace_back(std::wstring{}, expr);
    } else if (expr->is_scalar()) {
      scalars.push_back(expr);
    } else {
      throw Exception("optimize: unsupported factor in a product: " +
                      toUtf8(expr->to_latex()));
    }
  }

  /// @returns @p label, which is made of the hash of @p sum, extended if a
  /// different sum of this hash has been met before, and the scale of the first
  /// sum that is equal to @p sum
  std::pair<std::wstring, Constant::scalar_type> distinct_label(
      std::wstring label, const SumIdentity& sum) {
    std::vector<SumIdentity>& met = s_.sum_labels[label];
    const auto it = std::ranges::find(met, sum);
    const std::size_t n = it - met.begin();
    if (it == met.end()) met.push_back(sum);
    if (n > 0) label += L'_' + std::to_wstring(n);
    return {label, met[n].scale};
  }

  /// Replaces the null entries of \p tensors and \p placeholders given by
  /// \p deferred (positions in both) by the stand-ins of the sums, and labels
  /// \p subs accordingly. \returns the factor of each sum, see
  /// Term::sub_scales
  std::vector<Constant::scalar_type> make_placeholders(
      container::svector<ExprPtr>& tensors,
      std::vector<std::pair<std::wstring, ExprPtr>>& subs,
      container::svector<ExprPtr>& placeholders,
      const std::vector<std::pair<std::size_t, std::size_t>>& deferred,
      const IndexSet& externals) {
    std::vector<Constant::scalar_type> scales(subs.size(), 1);
    for (const auto& [pos, sub] : deferred) {
      IndexSet rest;
      for (std::size_t k = 0; k < tensors.size(); ++k)
        if (k != pos) {
          // a stand-in of another sum is replaced by the sum itself
          const auto other = std::ranges::find_if(
              deferred, [k](const auto& d) { return d.first == k; });
          if (other == deferred.end()) {
            rest.merge(exposed_atoms(tensors[k]));
          } else {
            const ExprPtr& summed = subs[other->second].second;
            // all of its indices, also those that it holds more than once: the
            // same name is the same index throughout a product
            collect_tensor_indices(summed, rest);
          }
        }
      auto& [label, sum] = subs[sub];
      ExprPtr placeholder = placeholder_tensor(L"@", sum, rest, &externals);

      // Equal sums, up to the names of the indices and a factor, have equal
      // placeholders
      const std::optional<SumValue> value =
          sum_value(*s_.values, s_.sum_forms, sum, placeholder->as<Tensor>());
      const std::size_t hash =
          value ? std::hash<std::wstring>{}(value->form)
                : static_cast<std::size_t>(sum->equality_hash());
      if (value) {
        placeholder =
            ex<Tensor>(L"@", bra(value->bra), ket(value->ket), aux(value->aux));
      } else {
        const Tensor& t = placeholder->as<Tensor>();
        placeholder =
            ex<Tensor>(L"@", bra(t.bra()), ket(t.ket()), aux(t.aux()));
      }
      // without a value, the sum as written and the slots it is open in
      // identify it
      const ExprPtr written = sum;
      // the sum says which side an index is on, else what it is contracted with
      SlotSides sides;
      add_slot_sides(sides, sum, /*opposite=*/false);
      for (std::size_t k = 0; k < tensors.size(); ++k)
        if (k != pos) {
          // those of the other sums that have no stand-in yet
          const auto other = std::ranges::find_if(
              deferred, [k](const auto& d) { return d.first == k; });
          add_slot_sides(sides,
                         tensors[k] ? tensors[k] : subs[other->second].second,
                         /*opposite=*/true);
        }
      sum = leading_with_sides(sum, sides);
      const ExprPtr placed = on_sides(placeholder->as<Tensor>(), sides);
      const Tensor& t = placed->as<Tensor>();
      // The label says which slots moved, and the scale is relative to the
      // first sum of the same label, whose stand-in is the one remembered
      const auto [distinct, first_scale] = distinct_label(
          std::wstring(placeholder_prefix) + std::to_wstring(hash) +
              std::wstring(t.label().substr(1)),
          value ? SumIdentity{.form = value->form, .scale = value->scale}
                : SumIdentity{.form = slot_key(t), .expr = written});
      label = distinct;
      container::svector<Index> stands_in;
      // relative to the first such sum, which is hence kept as written
      if (value) scales[sub] = value->scale / first_scale;
      placeholder = ex<Tensor>(label, bra(t.bra()), ket(t.ket()), aux(t.aux()));
      for (const Index& i : placeholder->as<Tensor>().braketaux())
        if (i.nonnull()) stands_in.push_back(i);
      s_.stood_for.try_emplace(label, Structure::StoodFor{sum, stands_in});
      placeholders[sub] = placeholder;
      tensors[pos] = placeholder;
    }
    return scales;
  }

  Structure& s_;
  const std::function<bool(const Tensor&)>& is_volatile_;
  const std::function<bool(const Tensor&)>& is_hamiltonian_;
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

/// Adds the indices of the tensors of \p e to \p into. \returns false if any of
/// them has proto indices
bool collect_tensor_indices(const ExprPtr& e, IndexSet& into) {
  bool protos = false;
  e->visit(
      [&](const ExprPtr& atom) {
        if (!atom->is<Tensor>()) return;
        for (const Index& i : atom->as<Tensor>().const_braketaux()) {
          if (!i.nonnull()) continue;
          protos |= i.has_proto_indices();
          into.insert(i);
          for (const Index& p : i.proto_indices()) into.insert(p);
        }
      },
      /*atoms_only=*/true);
  return !protos;
}

std::vector<std::size_t> collect_structure(
    Structure& s, const std::vector<ExprPtr>& roots,
    const std::vector<IndexSet>& externals, const OptimizeOptions& opts,
    const std::vector<ExprPtr>& symmetrizers) {
  SEQUANT_ASSERT(opts.global);
  SEQUANT_ASSERT(symmetrizers.empty() || symmetrizers.size() == roots.size());
  Collector collector(s, opts);
  for (std::size_t i = 0; i < roots.size(); ++i) {
    s.root_externals.push_back(externals[i]);
    s.root_symmetrizers.push_back(symmetrizers.empty() ? ExprPtr{}
                                                       : symmetrizers[i]);
    s.roots.push_back(
        collector.collect(roots[i], externals[i], s.root_symmetrizers.back()));
  }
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
                               std::size_t sum, SumAlternative alternative,
                               const IndexSet& externals, std::size_t owner) {
  SEQUANT_ENFORCE(sum < s.nodes.size() && s.nodes[sum].kind == Node::Kind::Sum);
  SEQUANT_ENFORCE((owner == Alternative::npos) ==
                  (std::ranges::find(s.roots, sum) != s.roots.end()));
  // without them small terms are not factorized
  SEQUANT_ENFORCE(opts.global->fuse || opts.global->rewrite_sum);
  // the new terms are part of the result only if the term with the sum is
  std::vector<std::size_t> needs, unless;
  if (owner != Alternative::npos) {
    needs = s.terms[owner].needs;
    unless = s.terms[owner].unless;
  }
  const std::size_t first_term = s.terms.size();
  Collector collector(s, opts);
  const std::vector<std::size_t> replaced = alternative.summands;
  const std::size_t id =
      collector.attach(sum, std::move(alternative), externals,
                       /*primary=*/true, unless);

  for (std::size_t ti = first_term; ti < s.terms.size(); ++ti) {
    Term& t = s.terms[ti];
    t.needs.insert(t.needs.end(), needs.begin(), needs.end());
    t.unless.insert(t.unless.end(), unless.begin(), unless.end());
    sort_unique(t.unless);
    for (const auto* ids : {&t.needs, &t.unless})
      for (std::size_t a : *ids) s.alternatives[a].affects.push_back(ti);
    set_active(t, false);
  }
  Alternative& added = s.alternatives[id];
  for (std::size_t k : replaced)
    collector.for_each_term(s.nodes[sum].children[k], [&](Term& t) {
      added.affects.push_back(static_cast<std::size_t>(&t - s.terms.data()));
      added.charges.insert(added.charges.end(), t.in_charges.begin(),
                           t.in_charges.end());
    });
  sort_unique(added.affects);
  sort_unique(added.charges);
  return id;
}

std::vector<SumAlternative> factor_proposals(
    Structure& s, const OptimizeOptions& opts, std::size_t sum,
    const IndexSet& externals, const ExprPtr& symmetrizer,
    std::size_t* n_factored, const IndexSet& reserved) {
  return Collector(s, opts).proposals(sum, externals, symmetrizer, n_factored,
                                      reserved);
}

ExprPtr without_clashes(const ExprPtr& expr, const IndexSet& externals,
                        const IndexSet& reserved) {
  IndexSet used;
  if (!collect_tensor_indices(expr, used)) return nullptr;
  IndexSet clashing;
  for (const Index& i : used)
    if (reserved.contains(i) && !externals.contains(i)) clashing.insert(i);
  if (clashing.empty()) return expr;
  IndexSet taken = reserved;
  taken.insert(used.begin(), used.end());
  taken.insert(externals.begin(), externals.end());
  const auto names = fusion::fresh_names(clashing, taken, {});
  ExprPtr result = expr->clone();
  result->visit(
      [&names](ExprPtr& f) {
        if (f->is<Tensor>()) f->as<Tensor>().transform_indices(names);
      },
      /*atoms_only=*/true);
  return result;
}

bool allows_factor_moves(const OptimizeOptions& opts) {
  return opts.global->fuse && opts.global->factor_moves;
}

CostParams global_cost_params(const Structure& s, const OptimizeOptions& opts) {
  CostParams cost = cost_params(opts);
  cost.is_volatile_leaf =
      volatile_with_sums(s, opts.batch_policy.is_volatile_leaf);
  return cost;
}

void price_sum_factors(Structure& s, const OptimizeOptions& opts,
                       std::size_t first_node) {
  const auto is_volatile =
      volatile_with_sums(s, opts.batch_policy.is_volatile_leaf);
  // what an addition into a tensor of this many elements costs; it is a time
  // estimate, which does not add to memory sizes
  const auto addition = [&opts](const cost_t& size) -> cost_t {
    if (opts.objective_function == ObjectiveFunction::DenseSize) return 0;
    return opt::detail::roofline_op_cost_as<cost_t>(
        size, size * cost_t{2}, size * cost_t{2}, opts.roofline);
  };
  const std::size_t first_charge = s.sum_charges.size();
  const auto record = [&s](SumCharge charge) {
    const std::size_t c = s.sum_charges.size();
    const Node& node = s.nodes[charge.node];
    const std::size_t n =
        node.kind == Node::Kind::Sum ? node.children.size() : 1;
    for (std::size_t k = 0; k < n; ++k) {
      const Node& child = s.nodes[summand_node(s, charge, k)];
      bool plain = true;
      if (child.kind == Node::Kind::Term) {
        Term& term = s.terms[child.term];
        term.site = c;
        // a sum factor on its own, however scaled, accumulates like one
        plain = !term.flat && !term.flat_saved && term.sub_exprs.empty();
      }
      charge.plain.push_back(plain);
    }
    s.charge_of_node.emplace(charge.node, c);
    s.sum_charges.push_back(std::move(charge));
  };

  if (first_node == 0)
    for (std::size_t r = 0; r < s.roots.size(); ++r) {
      const container::svector<Index> head(s.root_externals[r].begin(),
                                           s.root_externals[r].end());
      record({.node = s.roots[r],
              // keys of sum factors are those of labels
              .key = std::hash<std::size_t>{}(r) | (Key{1} << 62),
              .addition = addition(inner_aware_volume<cost_t>(
                  tot_indices<IndexSet>(head), opts.idx_to_extent,
                  opts.inner_pow))});
    }
  for (std::size_t n = first_node; n < s.nodes.size(); ++n) {
    const Node& node = s.nodes[n];
    if (node.kind != Node::Kind::Term) continue;
    const Term& t = s.terms[node.term];
    for (std::size_t i = 0; i < t.sub_exprs.size(); ++i) {
      const Tensor& placeholder = t.sub_placeholders[i]->as<Tensor>();
      cost_t cost = addition(sum_size(placeholder, opts));
      // a volatile sum is formed again whenever its value changes
      if (is_volatile && is_volatile(placeholder))
        cost = cost_scaled(cost, opts.volatile_weight);
      record(
          {.term = node.term,
           .node = node.children[i],
           .key = std::hash<std::wstring>{}(t.sub_labels[i]) | (Key{1} << 63),
           .addition = std::move(cost)});
    }
  }

  // the alternatives that decide whether a charge is paid and for what
  for (std::size_t c = first_charge; c < s.sum_charges.size(); ++c) {
    const auto depends = [&s, c](std::size_t term, std::size_t k) {
      std::vector<std::size_t> on = s.terms[term].needs;
      on.insert(on.end(), s.terms[term].unless.begin(),
                s.terms[term].unless.end());
      sort_unique(on);
      for (std::size_t a : on) s.alternatives[a].charges.emplace_back(c, k);
      s.terms[term].in_charges.emplace_back(c, k);
    };
    const SumCharge& charge = s.sum_charges[c];
    if (!charge.is_root()) depends(charge.term, Alternative::npos);
    for (std::size_t k = 0; k < charge.plain.size(); ++k) {
      const Node& child = s.nodes[summand_node(s, charge, k)];
      if (child.kind == Node::Kind::Term) depends(child.term, k);
    }
  }
}

std::optional<cost_t> charge_cost(const SumCharge& charge, std::size_t summands,
                                  std::size_t plain) {
  // a single summand of a factor is not a sum, unlike that of a result
  if (summands < (charge.is_root() ? 1 : 2)) return std::nullopt;
  return charge.addition * static_cast<cost_t>(plain);
}

cost_t charge_sums(const Structure& s,
                   const std::function<bool(std::size_t)>& selected,
                   bool share) {
  cost_t total = 0;
  // key -> the cheapest way in which this sum is formed
  std::unordered_map<Key, cost_t> distinct;
  for (const SumCharge& charge : s.sum_charges) {
    if (!charge.is_root() && !is_live(s.terms[charge.term], selected)) continue;
    std::size_t summands = 0, plain = 0;
    for (std::size_t k = 0; k < charge.plain.size(); ++k) {
      if (!is_formed(s, charge, k, selected)) continue;
      ++summands;
      plain += charge.plain[k] != 0;
    }
    const std::optional<cost_t> cost = charge_cost(charge, summands, plain);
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

namespace {

/// \returns \p expr divided by \p scale, each summand on its own, such that
/// equal sums are written alike
ExprPtr divided(const ExprPtr& expr, const Constant::scalar_type& scale) {
  if (scale == Constant::scalar_type{1}) return expr;
  const Constant::scalar_type factor = Constant::scalar_type{1} / scale;
  const auto scaled = [&factor](const ExprPtr& summand) -> ExprPtr {
    if (!summand->is<Product>())
      return ex<Product>(factor, ExprPtrList{summand});
    ExprPtr result = summand->clone();
    result->as<Product>().scale(factor);
    return result;
  };
  if (!expr->is<Sum>()) return scaled(expr);
  Sum::summands_type summands;
  for (const ExprPtr& summand : expr->as<Sum>().summands())
    summands.push_back(scaled(summand));
  return ex<Sum>(std::move(summands));
}

}  // namespace

namespace {

/// Renames those indices of \p expr that are in \p used but not in \p free,
/// among the composite ones if \p composite, else among the others. The
/// protoindices of composite indices follow the renaming of the latter
void rename_clashes(ExprPtr& expr, const IndexSet& free, const IndexSet& used,
                    bool composite) {
  IndexSet all;
  collect_tensor_indices(expr, all);
  // a dummy of the sum occurs in a slot; an index that the sum only depends on
  // through a protoindex is bound outside
  IndexSet slots;
  expr->visit(
      [&slots](const ExprPtr& atom) {
        if (!atom->is<Tensor>()) return;
        for (const Index& i : atom->as<Tensor>().const_braketaux())
          if (i.nonnull()) slots.insert(i);
      },
      /*atoms_only=*/true);
  IndexSet clashing;
  for (const Index& i : slots)
    if (i.has_proto_indices() == composite && used.contains(i) &&
        !free.contains(i))
      clashing.insert(i);
  if (clashing.empty()) return;
  IndexSet taken = used;
  taken.insert(all.begin(), all.end());
  const auto names = fusion::fresh_names(clashing, taken, {});
  expr->visit(
      [&names](ExprPtr& f) {
        if (f->is<Tensor>()) f->as<Tensor>().transform_indices(names);
      },
      /*atoms_only=*/true);
}

/// The sum \p sum as substituted for \p placeholder, with its dummy indices
/// (those that the slots of \p placeholder do not carry) named apart from \p
/// used, to which all its indices are added
ExprPtr substituted(const ExprPtr& sum, const Tensor& placeholder,
                    IndexSet& used) {
  IndexSet free;
  for (const Index& i : placeholder.const_braketaux()) {
    if (!i.nonnull()) continue;
    free.insert(i);
    for (const Index& p : i.proto_indices()) free.insert(p);
  }
  ExprPtr result = sum->clone();
  rename_clashes(result, free, used, /*composite=*/false);
  rename_clashes(result, free, used, /*composite=*/true);
  collect_tensor_indices(result, used);
  return result;
}

}  // namespace

ExprPtr rebuild(const Structure& s, std::size_t n, const IndexSet& externals,
                bool input) {
  const Node& node = s.nodes[n];
  switch (node.kind) {
    case Node::Kind::Other:
      return node.expr;
    case Node::Kind::Sum: {
      Sum::summands_type summands;
      for (std::size_t c : node.children) {
        const Node& child = s.nodes[c];
        if (child.kind == Node::Kind::Term &&
            (input ? s.terms[child.term].replaces != Alternative::npos
                   : !s.terms[child.term].active))
          continue;
        summands.push_back(rebuild(s, c, externals, input));
      }
      if (summands.size() == 1) return summands.front();
      return ex<Sum>(std::move(summands));
    }
    case Node::Kind::Term: {
      const Term& term = s.terms[node.term];
      if (term.sub_labels.empty()) return term.result;
      // Equal sums share the label of their placeholder, so the slots tell the
      // occurrences apart. Occurrences with equal slots are equal, but their
      // sums may name their dummy indices differently: each is used once
      std::multimap<std::wstring, ExprPtr> subs;
      for (std::size_t i = 0; i < term.sub_labels.size(); ++i)
        subs.emplace(slot_key(term.sub_placeholders[i]->as<Tensor>()),
                     divided(rebuild(s, node.children[i], externals, input),
                             term.sub_scales[i]));
      IndexSet used;
      for (const Index& i : externals) {
        used.insert(i);
        for (const Index& p : i.proto_indices()) used.insert(p);
      }
      collect_tensor_indices(term.result, used);
      ExprPtr result = term.result.clone();
      result->visit(
          [&subs, &used](ExprPtr& out) {
            if (!out->is<Tensor>()) return;
            auto it = subs.lower_bound(slot_key(out->as<Tensor>()));
            if (it == subs.end() || it->first != slot_key(out->as<Tensor>()))
              return;
            const ExprPtr placeholder = out;
            out = substituted(it->second, placeholder->as<Tensor>(), used);
            // keep the last one for a placeholder that occurs more often
            const auto next = std::next(it);
            if (next != subs.end() && next->first == it->first) subs.erase(it);
          },
          /* atoms_only = */ true);
      return result;
    }
  }
  return {};
}

}  // namespace sequant::opt::detail::global
