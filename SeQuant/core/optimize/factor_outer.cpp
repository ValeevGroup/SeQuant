#include <SeQuant/core/optimize/factor_outer.hpp>

#include <SeQuant/core/container.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/io/serialization/serialization.hpp>
#include <SeQuant/core/options.hpp>
#include <SeQuant/core/tensor_network.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <SeQuant/core/utility/macros.hpp>

#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <map>
#include <memory>
#include <numeric>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace sequant::opt {

namespace {

using Factors = container::svector<ExprPtr>;
using Scalar = Product::scalar_type;
/// a set of factors of one term, a bit each
using FactorMask = std::uint32_t;

/// terms with more factors are not searched for a cut
constexpr std::size_t max_factors = 16;

/// calls @p f on @p idx and, recursively, on its proto-indices, the latter
/// first
template <typename F>
void visit_index(Index const& idx, F const& f) {
  for (auto const& p : idx.proto_indices()) visit_index(p, f);
  f(idx);
}

/// calls @p f on every index of @p factors , proto-indices included; an index
/// is visited as often as it occurs
template <typename Range, typename F>
void visit_indices(Range const& factors, F const& f) {
  for (ExprPtr const& factor : factors)
    for (auto const& idx : factor->as<Tensor>().const_indices())
      if (idx.nonnull()) visit_index(idx, f);
}

/// the indices of @p factors , proto-indices included
template <typename Range>
container::set<Index> index_set(Range const& factors) {
  container::set<Index> result;
  visit_indices(factors, [&](Index const& idx) { result.insert(idx); });
  return result;
}

/// @return whether @p term is a product of tensors that can be cut: at least
/// two of them, not too many, no proto-index with proto-indices (tensor
/// networks do not have those), and no index in more than two bra and ket slots
/// (TensorNetwork::canonicalize_slots does not place those)
bool can_be_cut(ExprPtr const& term) {
  if (!term->is<Product>()) return false;
  auto const& factors = term->as<Product>().factors();
  if (factors.size() < 2 || factors.size() > max_factors ||
      !std::ranges::all_of(
          factors, [](auto const& f) { return f->template is<Tensor>(); }))
    return false;
  container::map<Index, int> n_slots;
  for (auto const& f : factors)
    for (auto const& idx : f->as<Tensor>().const_braket())
      if (idx.nonnull() && ++n_slots[idx] > 2) return false;
  auto const indices = index_set(factors);
  return std::ranges::none_of(indices,
                              [](Index const& idx) {
                                return std::ranges::any_of(
                                    idx.proto_indices(), [](Index const& p) {
                                      return p.has_proto_indices();
                                    });
                              }) &&
         // the pass numbers the indices of a term afresh
         2 * indices.size() < Index::min_tmp_index();
}

/// the external indices of @p term , a product of tensors, their proto-indices
/// included; if it has a(n) (anti)symmetrizer, whose slots name the external
/// indices, also those
container::set<Index> external_index_set(ExprPtr const& term) {
  TensorNetwork tn(*term);
  container::set<Index> result(tn.ext_indices().begin(),
                               tn.ext_indices().end());
  for (auto const& group : external_indices(term))
    for (auto const& slot : group)
      visit_index(slot.index(), [&](Index const& idx) { result.insert(idx); });
  return result;
}

/// The cut of a term.
/// @param factors the factors of the term
/// @param ext its external indices
/// @return the inner part: the only largest set of factors that is connected,
///         leaves a factor out and is accepted; nullopt if there is none
std::optional<FactorMask> find_cut(Factors const& factors,
                                   container::set<Index> const& ext,
                                   CutPredicate const& accept) {
  auto const n = factors.size();
  // the factors that carry each index, and the factors joined to each factor
  container::map<Index, FactorMask> carriers;
  for (std::size_t f = 0; f != n; ++f)
    visit_indices(std::span(&factors[f], 1), [&](Index const& idx) {
      carriers[idx] |= FactorMask{1} << f;
    });
  container::svector<FactorMask> joined(n, 0);
  for (auto const& [idx, mask] : carriers)
    for (std::size_t f = 0; f != n; ++f)
      if (mask >> f & 1) joined[f] |= mask;

  auto connected = [&](FactorMask set) {
    FactorMask reached = set & (~set + 1);
    for (FactorMask frontier = reached; frontier;) {
      FactorMask next = 0;
      for (std::size_t f = 0; f != n; ++f)
        if (frontier >> f & 1) next |= joined[f];
      frontier = next & set & ~reached;
      reached |= frontier;
    }
    return reached == set;
  };
  auto admissible = [&](FactorMask set) {
    if (!connected(set)) return false;
    Factors inner;
    for (std::size_t f = 0; f != n; ++f)
      if (set >> f & 1) inner.push_back(factors[f]);
    // in the order of the indices
    container::svector<Index> boundary;
    for (auto const& [idx, mask] : carriers)
      if ((mask & set) && ((mask & ~set) || ext.contains(idx)))
        boundary.push_back(idx);
    return accept(std::span<ExprPtr const>(inner.data(), inner.size()),
                  std::span<Index const>(boundary.data(), boundary.size()));
  };

  FactorMask const end = FactorMask{1} << n;
  for (std::size_t size = n - 1; size != 0; --size) {
    std::optional<FactorMask> cut;
    for (FactorMask set = 1; set != end; ++set) {
      if (std::popcount(set) != static_cast<int>(size) || !admissible(set))
        continue;
      if (cut) return std::nullopt;
      cut = set;
    }
    if (cut) return cut;
  }
  return std::nullopt;
}

/// The canonical form of the product of @p factors for which the indices in
/// @p named keep their labels.
/// @return the factors and the scalar that the reordering brought; nullopt if
///         the product vanishes by symmetry
std::optional<std::pair<Factors, Scalar>> canonical_product(
    Factors const& factors, container::set<Index> const& named) {
  // a part of a term must not be replaced by its time-reversal image: the
  // other part would keep the indices they share
  auto const options =
      CanonicalizeOptions::default_options()
          .copy_and_set(CanonicalizationMethod::Complete)
          .copy_and_set(CanonicalizeOptions::IgnoreNamedIndexLabel::No)
          .copy_and_set(CanonicalizeOptions::FoldKramers::No)
          .copy_and_set(std::optional{named});
  // (append clones the factors)
  Product product(1, ExprPtrList{});
  for (auto const& f : factors) product.append(1, f, Product::Flatten::No);
  Scalar scalar = 1;
  if (auto byproduct = product.canonicalize(options))
    scalar *= byproduct->as<Constant>().value();
  scalar *= product.scalar();
  if (Constant::is_zero(scalar)) return std::nullopt;
  return std::pair{Factors(product.factors().begin(), product.factors().end()),
                   scalar};
}

/// Numbers indices of any space consecutively, passing over the ordinals of
/// the external indices, so that no two indices of a term share a label even
/// if one has proto-indices and the other has not.
class Numbering {
 public:
  /// @param ext the external indices
  /// @param others indices numbered before, whose ordinals are not given again
  explicit Numbering(container::set<Index> const& ext,
                     container::set<Index> const& others = {}) {
    for (auto const* indices : {&ext, &others})
      for (auto const& idx : *indices)
        if (idx.ordinal()) taken_.insert(*idx.ordinal());
  }

  /// gives the indices of @p indices , in this order, the next ordinals and
  /// adds the renaming to @p renaming , by which the proto-indices are renamed
  /// too; those already in it are skipped
  template <typename Range>
  void extend(container::map<Index, Index>& renaming, Range const& indices) {
    container::svector<std::pair<Index, std::size_t>> composites;
    for (Index const& idx : indices) {
      if (renaming.contains(idx) ||
          std::ranges::any_of(composites,
                              [&](auto const& c) { return c.first == idx; }))
        continue;
      do ++last_;
      while (taken_.contains(last_));
      if (idx.has_proto_indices())
        composites.emplace_back(idx, last_);
      else
        renaming.emplace(idx, Index(idx.basis(), last_));
    }
    for (auto const& [idx, ordinal] : composites) {
      auto protos = idx.proto_indices();
      for (auto& p : protos)
        if (auto it = renaming.find(p); it != renaming.end()) p = it->second;
      renaming.emplace(idx, Index(idx.basis(), ordinal, std::move(protos),
                                  idx.symmetric_proto_indices()));
    }
  }

 private:
  container::set<std::size_t> taken_;
  std::size_t last_ = 0;
};

Factors renamed(Factors const& factors,
                container::map<Index, Index> const& renaming) {
  Factors result;
  for (auto const& f : factors) {
    Tensor t{f->as<Tensor>()};
    t.transform_indices(renaming);
    result.push_back(ex<Tensor>(std::move(t)));
  }
  return result;
}

/// the indices of @p factors that are not in @p excluded , in the order in
/// which they first occur
container::svector<Index> indices_in_order(
    Factors const& factors, container::set<Index> const& excluded) {
  container::svector<Index> result;
  container::set<Index> seen;
  visit_indices(factors, [&](Index const& idx) {
    if (!excluded.contains(idx) && seen.insert(idx).second)
      result.push_back(idx);
  });
  return result;
}

bool equal(Factors const& x, Factors const& y) {
  return std::ranges::equal(
      x, y, [](ExprPtr const& a, ExprPtr const& b) { return *a == *b; });
}

std::wstring spelling(Factors const& factors) {
  std::wstring result;
  for (auto const& f : factors)
    result += io::serialization::to_string(f) + L" ";
  return result;
}

/// The canonical form of an inner part.
/// @param ext the external indices of the term
/// @param fixed these and the indices of the outer part, which keep their
///        labels; the other indices are numbered after them
/// @return see canonical_product()
std::optional<std::pair<Factors, Scalar>> canonical_inner_part(
    Factors const& inner, container::set<Index> const& ext,
    container::set<Index> const& fixed) {
  auto result = canonical_product(inner, fixed);
  if (!result) return result;
  container::map<Index, Index> renaming;
  for (auto const& idx : fixed) renaming.emplace(idx, idx);
  Numbering(ext, fixed)
      .extend(renaming, indices_in_order(result->first, fixed));
  result->first = renamed(result->first, renaming);
  return result;
}

/// a term cut in two, `scalar * outer * inner`, spelled so that the outer part
/// and the names of its indices are the same in every term of a group
struct CutTerm {
  Scalar scalar;
  Factors outer;
  Factors inner;
  container::set<Index> ext;
};

/// @return the cut of @p term , or nullopt if it is to be left alone
std::optional<CutTerm> cut_term(ExprPtr const& term,
                                CutPredicate const& accept) {
  if (!can_be_cut(term)) return std::nullopt;
  auto const& given = term->as<Product>();
  Factors factors(given.factors().begin(), given.factors().end());
  CutTerm result{.scalar = given.scalar(), .ext = external_index_set(term)};
  auto const& ext = result.ext;
  if (!find_cut(factors, ext, accept)) return std::nullopt;

  // The canonical form of the whole term first: where a symmetry of the outer
  // part leaves the names of its indices open, two spellings of one term then
  // still end up with the same inner part.
  auto whole = canonical_product(factors, ext);
  if (!whole) return std::nullopt;
  factors = std::move(whole->first);
  result.scalar *= whole->second;
  auto const cut = find_cut(factors, ext, accept);
  SEQUANT_ASSERT(cut);
  if (!cut) return std::nullopt;
  Factors outer, inner;
  for (std::size_t f = 0; f != factors.size(); ++f)
    (*cut >> f & 1 ? inner : outer).push_back(factors[f]);

  // Number the indices of the outer part in the canonical order of its
  // network, in which only the external indices are told apart by their
  // labels.
  auto const outer_indices = index_set(outer);
  tensor_network::NamedIndexSet named(outer_indices.begin(),
                                      outer_indices.end());
  tensor_network::NamedIndexColorMap colors;
  for (auto const& idx : ext) colors.emplace(idx, colors.size());
  TensorNetwork network(Factors(renamed(outer, {})));
  auto const canonical_order =
      network
          .canonicalize_slots(TensorNetwork::CanonicalizeSlotsOptions{
              .cardinal_tensor_labels =
                  get_default_context().cardinal_tensor_labels(),
              .named_indices = &named,
              .named_index_colors = &colors})
          .get_indices<container::svector<Index>>();
  SEQUANT_ASSERT(canonical_order.size() == outer_indices.size());
  container::svector<Index> dummies;
  for (auto const& idx : canonical_order)
    if (!ext.contains(idx)) dummies.push_back(idx);
  Numbering numbering(ext);
  container::map<Index, Index> renaming;
  for (auto const& idx : ext) renaming.emplace(idx, idx);
  numbering.extend(renaming, dummies);
  numbering.extend(renaming, indices_in_order(inner, outer_indices));
  outer = renamed(outer, renaming);
  inner = renamed(inner, renaming);

  auto fixed = index_set(outer);
  fixed.insert(ext.begin(), ext.end());
  auto canonical_outer = canonical_product(outer, fixed);
  if (!canonical_outer) return std::nullopt;
  result.outer = std::move(canonical_outer->first);
  result.scalar *= canonical_outer->second;

  auto canonical_inner = canonical_inner_part(inner, ext, fixed);
  if (!canonical_inner) return std::nullopt;
  result.inner = std::move(canonical_inner->first);
  result.scalar *= canonical_inner->second;
  return result;
}

ExprPtr make_product(Scalar const& scalar, Factors const& factors) {
  auto result = std::make_shared<Product>();
  result->scale(scalar);
  for (auto const& f : factors) result->append(1, f, Product::Flatten::No);
  return result;
}

/// an outer part and the inner parts it multiplies
struct Factored {
  struct Inner {
    std::wstring spelling;
    Factors factors;
    Scalar scalar;
  };
  Factors outer;
  std::vector<Inner> inners;  // in the order of their spellings
};

bool negative(Scalar const& c) {
  return c.real() < 0 || (c.real() == 0 && c.imag() < 0);
}

/// Chooses the sign of the sum of the inner parts: if the outer part has a
/// tensor with antisymmetric slots, its own sign is a matter of the order in
/// which they are written, so that order is chosen such that the first summand
/// has a positive scalar.
void settle_sign(Factored& x) {
  if (!negative(x.inners.front().scalar)) return;
  for (auto& f : x.outer) {
    auto const& t = f->as<Tensor>();
    if (t.symmetry() != Symmetry::Antisymm ||
        std::max(t.bra_rank(), t.ket_rank()) < 2)
      continue;
    Tensor swapped{t};
    bool const in_bra = t.bra_rank() > 1;
    // the slots are swapped with their variances
    container::svector<std::size_t> perm(in_bra ? t.bra_rank() : t.ket_rank());
    std::iota(perm.begin(), perm.end(), std::size_t{0});
    std::swap(perm[0], perm[1]);
    auto& slots = static_cast<AbstractTensor&>(swapped);
    in_bra ? slots._permute_bra(perm) : slots._permute_ket(perm);
    f = ex<Tensor>(std::move(swapped));
    for (auto& i : x.inners) i.scalar = -i.scalar;
    return;
  }
}

/// more names than this are not permuted, see settle_names()
constexpr std::size_t max_permuted = 4;

/// Chooses the names of the indices that the outer and the inner parts share.
/// The canonical form of the outer part alone gives them names that depend on
/// the colors of its graph, and with it the inner parts: two sums that are
/// renamings of each other would be spelled with their summands' slots
/// exchanged. Of the permutations of the names within a space, the one with the
/// least sum is taken. Settles the sign of the sum as well.
Factored settle_names(Factored given, container::set<Index> const& ext) {
  settle_sign(given);
  container::set<Index> in_inner;
  for (auto const& i : given.inners)
    for (auto const& idx : index_set(i.factors)) in_inner.insert(idx);
  container::svector<Index> shared;  // ordered by space, then ordinal
  for (auto const& idx : index_set(given.outer))
    if (!idx.has_proto_indices() && !ext.contains(idx) &&
        in_inner.contains(idx))
      shared.push_back(idx);
  if (shared.size() < 2 || shared.size() > max_permuted) return given;
  auto all = index_set(given.outer);
  all.insert(in_inner.begin(), in_inner.end());

  auto const less = [](Factored const& x, Factored const& y) {
    for (std::size_t k = 0; k != x.inners.size(); ++k) {
      auto const &a = x.inners[k], &b = y.inners[k];
      if (a.scalar != b.scalar) return negative(b.scalar - a.scalar);
      if (a.spelling != b.spelling) return a.spelling < b.spelling;
    }
    return spelling(x.outer) < spelling(y.outer);
  };
  Factored best = given;
  container::svector<std::size_t> image(shared.size());
  std::iota(image.begin(), image.end(), std::size_t{0});
  while (std::next_permutation(image.begin(), image.end())) {
    container::map<Index, Index> renaming;
    bool within_spaces = true;
    for (std::size_t k = 0; k != shared.size(); ++k) {
      within_spaces =
          within_spaces && shared[k].basis() == shared[image[k]].basis();
      renaming.emplace(shared[k], shared[image[k]]);
    }
    if (!within_spaces) continue;
    // an index keeps its ordinal while its proto-indices are renamed
    for (auto const& idx : all) {
      if (!idx.has_proto_indices() || ext.contains(idx)) continue;
      auto protos = idx.proto_indices();
      for (auto& p : protos)
        if (auto it = renaming.find(p); it != renaming.end()) p = it->second;
      renaming.emplace(idx, Index(idx.basis(), idx.ordinal(), std::move(protos),
                                  idx.symmetric_proto_indices()));
    }
    auto const outer = renamed(given.outer, renaming);
    auto fixed = index_set(outer);
    fixed.insert(ext.begin(), ext.end());
    auto const canonical_outer = canonical_product(outer, fixed);
    SEQUANT_ASSERT(canonical_outer);
    Factored candidate{.outer = canonical_outer->first};
    for (auto const& i : given.inners) {
      auto const inner =
          canonical_inner_part(renamed(i.factors, renaming), ext, fixed);
      SEQUANT_ASSERT(inner);
      candidate.inners.push_back(
          {spelling(inner->first), inner->first,
           i.scalar * inner->second * canonical_outer->second});
    }
    std::ranges::sort(candidate.inners, {}, &Factored::Inner::spelling);
    settle_sign(candidate);
    if (less(candidate, best)) best = std::move(candidate);
  }
  return best;
}

/// @return the terms @p members (at least two), which have one outer part, as
/// one expression; null if they cancel
/// @param make_factor see factor_shared_outer()
ExprPtr merge(std::vector<CutTerm const*> const& members,
              SumFactorMaker const& make_factor) {
  Factored result{.outer = members.front()->outer};
  auto& inners = result.inners;
  for (auto const* m : members) {
    auto it = std::ranges::find_if(inners, [&](Factored::Inner const& i) {
      return equal(i.factors, m->inner);
    });
    if (it == inners.end())
      inners.push_back({spelling(m->inner), m->inner, m->scalar});
    else
      it->scalar += m->scalar;
  }
  std::erase_if(inners, [](Factored::Inner const& i) {
    return Constant::is_zero(i.scalar);
  });
  if (inners.empty()) return nullptr;
  std::ranges::sort(inners, {}, &Factored::Inner::spelling);
  if (inners.size() > 1)
    result = settle_names(std::move(result), members.front()->ext);

  auto factors = result.outer;
  if (inners.size() == 1) {
    factors.insert(factors.end(), inners[0].factors.begin(),
                   inners[0].factors.end());
    return make_product(inners[0].scalar, factors);
  }
  auto sum = std::make_shared<Sum>();
  for (auto const& [_, inner, scalar] : inners)
    sum->append(inner.size() == 1 && scalar == Scalar{1}
                    ? inner[0]
                    : make_product(scalar, inner));
  if (make_factor) {
    auto const in_outer = index_set(result.outer);
    auto const& ext = members.front()->ext;
    container::set<Index> shared;
    for (auto const& i : inners)
      visit_indices(i.factors, [&](Index const& idx) {
        if (in_outer.contains(idx) || ext.contains(idx)) shared.insert(idx);
      });
    std::vector<Index> const boundary(shared.begin(), shared.end());
    auto factor = make_factor(sum, boundary);
    SEQUANT_ASSERT(factor);
    factors.push_back(std::move(factor));
  } else {
    factors.push_back(sum);
  }
  return make_product(1, factors);
}

}  // namespace

ExprPtr factor_shared_outer(ExprPtr const& sum, CutPredicate const& accept,
                            SumFactorMaker const& make_factor) {
  if (!sum || !sum->is<Sum>()) return sum;
  auto const& terms = sum->as<Sum>().summands();

  std::vector<std::optional<CutTerm>> cuts;
  cuts.reserve(terms.size());
  for (auto const& term : terms) cuts.push_back(cut_term(term, accept));

  // the groups in the order of their first members, and the group of each term
  std::vector<std::vector<std::size_t>> groups;
  std::map<std::wstring, std::vector<std::size_t>> by_spelling;
  std::vector<std::optional<std::size_t>> group_of(terms.size());
  for (std::size_t t = 0; t != terms.size(); ++t) {
    if (!cuts[t]) continue;
    auto& candidates = by_spelling[spelling(cuts[t]->outer)];
    auto it = std::ranges::find_if(candidates, [&](std::size_t g) {
      auto const& other = *cuts[groups[g].front()];
      return equal(other.outer, cuts[t]->outer) && other.ext == cuts[t]->ext;
    });
    if (it == candidates.end()) {
      candidates.push_back(groups.size());
      it = std::prev(candidates.end());
      groups.emplace_back();
    }
    groups[*it].push_back(t);
    group_of[t] = *it;
  }
  if (std::ranges::all_of(groups, [](auto const& g) { return g.size() < 2; }))
    return sum;

  auto result = std::make_shared<Sum>();
  for (std::size_t t = 0; t != terms.size(); ++t) {
    if (!group_of[t] || groups[*group_of[t]].size() < 2) {
      result->append(terms[t]);
      continue;
    }
    auto const& group = groups[*group_of[t]];
    if (group.front() != t) continue;
    std::vector<CutTerm const*> members;
    for (auto m : group) members.push_back(&*cuts[m]);
    if (auto merged = merge(members, make_factor)) result->append(merged);
  }
  if (result->empty()) return ex<Constant>(0);
  if (result->size() == 1) return result->summand(0);
  return result;
}

}  // namespace sequant::opt
