#include <SeQuant/core/deriv/deriv.hpp>

#include <SeQuant/core/algorithm.hpp>
#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/basis.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/deriv/taylor_series.hpp>
#include <SeQuant/core/expressions/abstract_tensor.hpp>
#include <SeQuant/core/expressions/constant.hpp>
#include <SeQuant/core/expressions/expr.hpp>
#include <SeQuant/core/expressions/expr_algorithms.hpp>
#include <SeQuant/core/expressions/expr_ptr.hpp>
#include <SeQuant/core/expressions/power.hpp>
#include <SeQuant/core/expressions/product.hpp>
#include <SeQuant/core/expressions/result_expr.hpp>
#include <SeQuant/core/expressions/sum.hpp>
#include <SeQuant/core/expressions/tensor.hpp>
#include <SeQuant/core/expressions/tensor_power.hpp>
#include <SeQuant/core/expressions/variable.hpp>
#include <SeQuant/core/hash.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/math.hpp>
#include <SeQuant/core/rational.hpp>
#include <SeQuant/core/reserved.hpp>
#include <SeQuant/core/space.hpp>
#include <SeQuant/core/tensor_canonicalizer.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/expr.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <SeQuant/core/utility/macros.hpp>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>
#include <numeric>
#include <optional>
#include <ranges>
#include <span>
#include <string>
#include <tuple>
#include <utility>

namespace sequant::deriv {

namespace {

/// @return the derivative of the factor @p f by the Variable @p y , or nullptr
/// if @p f is a constant with respect to @p y
ExprPtr scalar_rule(const ExprPtr& f, const ExprPtr& y) {
  if (f->is<Variable>()) return *f == *y ? ex<Constant>(1) : nullptr;
  if (!f->is<Power>()) return nullptr;
  const auto& power = f->as<Power>();
  auto base = power.base()->clone();
  if (power.conjugated()) base->adjoint();
  if (*base != *y) return nullptr;
  ExprPtr lowered = ex<Power>(power.base(), power.exponent() - 1);
  if (power.conjugated()) lowered->as<Power>().conjugate();
  Power::flatten(lowered);
  return ex<Product>(power.exponent(), ExprPtrList{lowered});
}

/// @return whether @p f is a symmetrizer (Â or Ŝ)
bool is_symmetrizer(const ExprPtr& f) {
  if (!f->is<Tensor>()) return false;
  const auto label = f->as<Tensor>().label();
  return label == reserved::antisymm_label() || label == reserved::symm_label();
}

/// @return the scalar and the factors of @p term , a term of an expanded
/// expression
std::pair<Constant::scalar_type, container::svector<ExprPtr>> split(
    const ExprPtr& term) {
  Constant::scalar_type scalar = 1;
  container::svector<ExprPtr> factors;
  const auto walk = [&](const auto& self, const ExprPtr& e) -> void {
    if (e->is<Product>()) {
      scalar *= e->as<Product>().scalar();
      for (const auto& f : e->as<Product>().factors()) self(self, f);
    } else if (e->is<Constant>()) {
      scalar *= e->as<Constant>().value();
    } else {
      SEQUANT_ASSERT(!e->is<Sum>());
      factors.push_back(e);
    }
  };
  walk(walk, term);
  return {scalar, std::move(factors)};
}

/// @return the terms of the expanded @p E
container::svector<ExprPtr> terms_of(const ExprPtr& E) {
  if (!E->is<Sum>()) return {E};
  const auto& summands = E->as<Sum>().summands();
  return {summands.begin(), summands.end()};
}

/// @return the flat, simplified @p E with the summands that are one product
/// as written (the same factors in the same order) merged into the first of
/// them, under the sum of their scalars; one whose scalar sums to zero is
/// dropped. No index is renamed and no factor is moved
ExprPtr collected(const ExprPtr& E) {
  if (!E->is<Sum>()) return E;
  // a Product hashes without its scalar, as its factors alone
  container::unordered_map<ExprPtr, std::size_t, hash::_<ExprPtr>,
                           proportional_to>
      first;
  // per distinct summand: the first, and the sum of the scalars of all
  container::svector<std::pair<ExprPtr, Constant::scalar_type>> merged;
  for (const auto& s : E->as<Sum>().summands()) {
    const auto [it, inserted] = first.try_emplace(s, merged.size());
    const auto scalar = split(s).first;
    if (inserted)
      merged.emplace_back(s, scalar);
    else
      merged[it->second].second += scalar;
  }
  if (merged.size() == E->as<Sum>().summands().size()) return E;
  container::vector<ExprPtr> result;
  for (const auto& [s, scalar] : merged) {
    if (scalar == 0) continue;
    auto [own, factors] = split(s);
    if (scalar == own) {
      result.push_back(s);
      continue;
    }
    ExprPtr term = ex<Product>(scalar, factors.begin(), factors.end(),
                               Product::Flatten::No);
    rapid_simplify(term);
    result.push_back(term);
  }
  return result.empty()
             ? ex<Constant>(0)
             : (result.size() == 1 ? result.front()
                                   : ex<Sum>(result.begin(), result.end()));
}

/// a symmetry-equivalent form of a tensor, and its phase
using EquivalentForm = std::pair<ExprPtr, Constant::scalar_type>;

/// core's canonical form of the tensor @p x and its phase
EquivalentForm canonical_form(const ExprPtr& x) {
  auto result = x->clone();
  const auto phase =
      TensorBlockCanonicalizer{}.apply(result->as<AbstractTensor>());
  return {result,
          phase ? phase->as<Constant>().value() : Constant::scalar_type{1}};
}

/// the external indices of a term of the function of differentiate(): those in
/// one slot of the factors other than Â and Ŝ, those of @p known that the term
/// holds, and the protoindices of those. An index in more slots that is not
/// known is summed: in two, a contraction; in more, a Hadamard product
container::set<Index> externals_of(const container::svector<ExprPtr>& factors,
                                   const container::set<Index>& known) {
  container::map<Index, std::int64_t> slots;
  // the indices of a symmetrizer are those of a residual: external, whatever
  // the slots of the other factors that hold them
  container::set<Index> symmetrized;
  for (const auto& f : factors) {
    if (is_symmetrizer(f)) {
      for (const auto& i : get_used_indices(f)) symmetrized.insert(i);
      continue;
    }
    for (const auto& [i, count] : get_used_indices_with_counts(*f))
      slots[i] += count.nonproto();
  }
  container::set<Index> result;
  for (const auto& [i, n] : slots) {
    if (n >= 2 && !known.contains(i) && !symmetrized.contains(i)) continue;
    result.insert(i);
    for (const auto& p : i.proto_indices()) result.insert(p);
  }
  return result;
}

/// a term of an expanded expression: its scalar, its factors and its external
/// indices
using Term = std::tuple<Constant::scalar_type, container::svector<ExprPtr>,
                        container::set<Index>>;

/// the terms of the expanded @p E ; their external indices (externals_of(),
/// with the indices @p known to be external) are found only if
/// @p with_externals : the scalar rule needs none
container::svector<Term> split_terms(const ExprPtr& E, bool with_externals,
                                     const container::set<Index>& known = {}) {
  container::svector<Term> result;
  for (const auto& term : terms_of(E)) {
    auto [scalar, factors] = split(term);
    auto externals =
        with_externals ? externals_of(factors, known) : container::set<Index>{};
    result.emplace_back(scalar, std::move(factors), std::move(externals));
  }
  return result;
}

/// @return a temporary index of the basis (and protoindices) of @p i whose
/// label @p unused accepts
template <typename Validator>
Index temporary(const Index& i, const Validator& unused) {
  Index result;
  do
    result = i.has_proto_indices()
                 ? Index::make_tmp_index(i.basis(), i.proto_indices(),
                                         i.symmetric_proto_indices())
                 : Index::make_tmp_index(i.basis());
  while (!unused(result));
  return result;
}

/// renames the summed indices of each of @p terms that are named like an
/// index of @p x to temporary ones named unlike any index of x and of the term
void rename_apart(container::svector<Term>& terms, const ExprPtr& x) {
  container::set<std::wstring> in_x;
  for (const auto& i : get_used_indices(x)) in_x.emplace(i.label());
  for (auto& [scalar, factors, externals] : terms) {
    container::set<Index> used;
    for (const auto& f : factors) {
      const auto in_f = get_used_indices(f);
      used.insert(in_f.begin(), in_f.end());
    }
    auto taken = in_x;
    for (const auto& i : used) taken.emplace(i.label());
    const auto unused = unused_label_validator(std::move(taken));
    container::map<Index, Index> fresh;
    for (const auto& i : used)
      if (!externals.contains(i) && in_x.contains(std::wstring(i.label())))
        fresh.emplace(i, temporary(i, unused));
    if (fresh.empty()) continue;
    const auto renames = replace_proto_indices_of_images(fresh);
    for (auto& f : factors) f = transform_expr(f, renames);
  }
}

/// the position of @p p among the slots of @p t , or -1 if it is not a slot
std::ptrdiff_t slot_of(const Tensor& t, const Index& p) {
  const auto slots = t.braketaux();
  const auto it = std::ranges::find(slots, p);
  return it == slots.end() ? -1 : it - slots.begin();
}

/// the position of the first slot of @p t that carries the protoindices
/// @p list
std::size_t first_with(const Tensor& t, const Index::index_vector& list) {
  const auto slots = t.braketaux();
  return std::ranges::find(slots, list, &Index::proto_indices) - slots.begin();
}

/// ∂ leaf / ∂ y for a leaf of a term, as what it does to the rest of the term
struct Elementary {
  /// summed labels of the leaf -> labels of y
  container::map<Index, Index> renames = {};
  /// the factors that stay: make_kronecker, or make_overlap between two basis
  /// instances or two slots that differ in variance
  container::svector<ExprPtr> deltas = {};
  /// whether a protoindex of the leaf that is not a slot is not renamed
  bool unrenamed = false;
  /// -1 for the inverse of a metric by the metric
  int sign = 1;
};

/// whether the spaces of @p l and @p r overlap
bool overlap(const Index& l, const Index& r) {
  return !disjoint(l.space(), r.space());
}

/// whether the slot @p l of a leaf can hold the slot @p y_l of an equivalent
/// form: a space that overlaps y_l's and as many protoindices. Another basis
/// instance of the space holds the same elements, transformed
bool matches(const Index& l, const Index& y_l) {
  return overlap(l, y_l) &&
         l.proto_indices().size() == y_l.proto_indices().size();
}

/// @return whether y⁺, the adjoint of @p y , holds the elements of y
bool adjoint_holds_elements(const Tensor& y) {
  return y.braket_symmetry() == BraKetSymmetry::Symm ||
         base_field(y) == Field::Real;
}

/// the variance of the slot of @p y that holds @p i
SlotVariance variance_of(const Tensor& y, const Index& i) {
  const auto slots = y.slots();
  return slots[slot_of(y, i)].variance();
}

/// whether the slots @p l and @p r of @p y are interchangeable:
/// one basis instance, metric and field (the index spaces may differ), one
/// variance, the same protoindices, and each protoindex list of y holds both
/// or neither
bool interchangeable(const Tensor& y, const Index& l, const Index& r) {
  const auto& lb = l.basis();
  const auto& rb = r.basis();
  return lb.basis_instance() == rb.basis_instance() &&
         lb.metric() == rb.metric() && lb.field() == rb.field() &&
         variance_of(y, l) == variance_of(y, r) &&
         l.proto_indices() == r.proto_indices() &&
         std::ranges::all_of(y.braketaux(), [&](const Index& i) {
           return std::ranges::count(i.proto_indices(), l) ==
                  std::ranges::count(i.proto_indices(), r);
         });
}

/// whether @p y is column-symmetric without slot symmetry
bool column_symmetric(const Tensor& y) {
  return y.symmetry() == Symmetry::Nonsymm &&
         y.column_symmetry() == ColumnSymmetry::Symm;
}

/// the pairs of positions among the slots of @p x of two slots of one side
/// that a symmetry of x relates: any two (Antisymm); those of two columns
/// (column symmetry)
container::svector<std::pair<std::size_t, std::size_t>> related_slots(
    const Tensor& x) {
  const bool antisymm = x.symmetry() == Symmetry::Antisymm;
  const bool columns = column_symmetric(x);
  const auto nb = x.bra_rank();
  const auto nk = x.ket_rank();
  // whether slot l of a side, paired with an earlier one, is related to it
  const auto related = [&](std::size_t l) {
    return antisymm || (columns && l < std::min(nb, nk));
  };
  container::svector<std::pair<std::size_t, std::size_t>> result;
  for (std::size_t k = 0; k != nb; ++k)
    for (std::size_t l = k + 1; l != nb; ++l)
      if (related(l)) result.emplace_back(k, l);
  for (std::size_t k = 0; k != nk; ++k)
    for (std::size_t l = k + 1; l != nk; ++l)
      if (related(l)) result.emplace_back(nb + k, nb + l);
  return result;
}

/// the slots of @p y in its bra and in its ket that its symmetry permutes
/// among interchangeable ones: those of a related pair that are
/// interchangeable, and for column symmetry whose column partners are
/// interchangeable too
std::pair<container::svector<Index>, container::svector<Index>>
interchangeable_slots(const Tensor& y) {
  const auto slots = y.braketaux();
  const auto nb = y.bra_rank();
  const auto partner = [nb](std::size_t k) { return k < nb ? nb + k : k - nb; };
  container::svector<bool> is_interchangeable(y.num_slots(), false);
  for (const auto& [k, l] : related_slots(y))
    if (interchangeable(y, slots[k], slots[l]) &&
        (!column_symmetric(y) ||
         interchangeable(y, slots[partner(k)], slots[partner(l)])))
      is_interchangeable[k] = is_interchangeable[l] = true;
  container::svector<Index> B, K;
  for (std::size_t k = 0; k != is_interchangeable.size(); ++k)
    if (is_interchangeable[k]) (k < nb ? B : K).push_back(slots[k]);
  return {B, K};
}

/// the indices that the symmetrizer over the interchangeable slots of @p y
/// (block_sum()) puts in the place of @p i : the slots of y interchangeable
/// with i if i is one of them, else i alone
container::svector<Index> images(const Tensor& y, const Index& i) {
  auto [B, K] = interchangeable_slots(y);
  for (auto* group : {&B, &K})
    if (std::ranges::count(*group, i)) return std::move(*group);
  return {i};
}

/// whether the basis of @p l includes that of every image of the slot @p y_l
/// of @p y (images()): only then does renaming l to y_l stand, under the
/// symmetrizer, for the Kronecker delta of the two
bool includes_group(const Tensor& y, const Index& l, const Index& y_l) {
  return std::ranges::all_of(images(y, y_l), [&l](const Index& g) {
    return includes(l.basis(), g.basis());
  });
}

/// whether the Kronecker delta of @p l and @p r is zero under the symmetrizer
/// over the interchangeable slots of @p y : no image of l overlaps one of r
bool vanishes(const Tensor& y, const Index& l, const Index& r) {
  const auto rs = images(y, r);
  return std::ranges::none_of(images(y, l), [&rs](const Index& g) {
    return std::ranges::any_of(rs,
                               [&g](const Index& h) { return overlap(g, h); });
  });
}

/// the equivalent form of @p y that the tensor @p f is a leaf of the block of,
/// and its sign relative to y: y with its interchangeable slots (or columns)
/// permuted so that each slot of f @p fits the slot in its position, the
/// label and the ranks of y being those of f; y itself where f fits it as it
/// is written. None if there is no such permutation
template <typename Fits>
std::optional<std::pair<ExprPtr, int>> arranged(const ExprPtr& f,
                                                const ExprPtr& y,
                                                const Fits& fits) {
  if (!f->is<Tensor>()) return std::nullopt;
  const auto& t = f->as<Tensor>();
  const auto& y_t = y->as<Tensor>();
  if (t.label() != y_t.label() || t.bra_rank() != y_t.bra_rank() ||
      t.ket_rank() != y_t.ket_rank() || t.aux_rank() != y_t.aux_rank())
    return std::nullopt;
  const auto ls = t.braketaux();
  const container::svector<Index> ys(y_t.braketaux().begin(),
                                     y_t.braketaux().end());
  if (std::ranges::equal(ls, ys, fits)) return std::pair{y, 1};
  const auto [B, K] = interchangeable_slots(y_t);
  if (B.empty() && K.empty()) return std::nullopt;
  const auto nb = y_t.bra_rank();
  const auto nk = y_t.ket_rank();
  // the positions in [begin, end) of the slots of the group: an index of y
  // may stand in its bra and in its ket
  const auto positions = [&ys](const auto& group, std::size_t begin,
                               std::size_t end) {
    container::svector<std::size_t> result;
    for (std::size_t k = begin; k != end; ++k)
      if (std::ranges::count(group, ys[k])) result.push_back(k);
    return result;
  };
  const auto pB = positions(B, 0, nb), pK = positions(K, nb, nb + nk);
  for (std::size_t k = 0; k != ys.size(); ++k)
    if (!std::ranges::count(pB, k) && !std::ranges::count(pK, k) &&
        !fits(ls[k], ys[k]))
      return std::nullopt;
  // a perfect matching of the n places with the n slots that fit them
  // (fit(place, slot)): the slot of each place, or none
  using Order = container::svector<std::size_t>;
  const auto match = [](std::size_t n,
                        const auto& fit) -> std::optional<Order> {
    constexpr auto none = std::numeric_limits<std::size_t>::max();
    Order place_of(n, none);
    container::svector<bool> seen;
    const auto augment = [&](const auto& self, std::size_t place) -> bool {
      for (std::size_t slot = 0; slot != n; ++slot) {
        if (seen[slot] || !fit(place, slot)) continue;
        seen[slot] = true;
        if (place_of[slot] == none || self(self, place_of[slot])) {
          place_of[slot] = place;
          return true;
        }
      }
      return false;
    };
    for (std::size_t place = 0; place != n; ++place) {
      seen.assign(n, false);
      if (!augment(augment, place)) return std::nullopt;
    }
    Order slot_of(n);
    for (std::size_t slot = 0; slot != n; ++slot)
      slot_of[place_of[slot]] = slot;
    return slot_of;
  };
  const auto odd = [](const Order& order) {
    int inversions = 0;
    for (std::size_t k = 0; k != order.size(); ++k)
      for (std::size_t l = k + 1; l != order.size(); ++l)
        inversions += order[k] > order[l];
    return inversions % 2 != 0;
  };
  auto slots = ys;
  int sign = 1;
  if (column_symmetric(y_t)) {
    SEQUANT_ASSERT(pB.size() == pK.size());
    const auto order = match(pB.size(), [&](std::size_t a, std::size_t b) {
      return fits(ls[pB[a]], ys[pB[b]]) && fits(ls[pK[a]], ys[pK[b]]);
    });
    if (!order) return std::nullopt;
    for (std::size_t a = 0; a != pB.size(); ++a) {
      slots[pB[a]] = ys[pB[(*order)[a]]];
      slots[pK[a]] = ys[pK[(*order)[a]]];
    }
  } else {
    for (const auto* p : {&pB, &pK}) {
      const auto order = match(p->size(), [&](std::size_t a, std::size_t b) {
        return fits(ls[(*p)[a]], ys[(*p)[b]]);
      });
      if (!order) return std::nullopt;
      for (std::size_t a = 0; a != p->size(); ++a)
        slots[(*p)[a]] = ys[(*p)[(*order)[a]]];
      if (odd(*order)) sign = -sign;
    }
  }
  auto result = y->clone();
  auto& r = result->as<Tensor>();
  const auto bra_end = slots.begin() + static_cast<std::ptrdiff_t>(nb);
  r.set_bra({slots.begin(), bra_end});
  r.set_ket({bra_end, bra_end + static_cast<std::ptrdiff_t>(nk)});
  return std::pair{result, sign};
}

/// arranged() for a leaf of a function: each slot matches() that of the form
std::optional<std::pair<ExprPtr, int>> arranged(const ExprPtr& f,
                                                const ExprPtr& y) {
  return arranged(f, y, matches);
}

/// whether @p y is the metric of a basis or its inverse: the overlap in two
/// slots of one basis with a general metric that have one variance, without
/// protoindices
bool is_metric(const Tensor& y) {
  if (y.label() != reserved::overlap_label()) return false;
  const auto slots = y.slots();
  const IndexSlot b = slots[0], k = slots[1];
  const auto general = [](const Index& i) {
    return i.basis().metric() != IndexBasisMetric::Unit &&
           !i.has_proto_indices();
  };
  return b.variance() != SlotVariance::Unspecified &&
         b.variance() == k.variance() && general(b.index()) &&
         general(k.index()) && b.index().basis() == k.index().basis();
}

/// the derivative of @p leaf by @p y : the Kronecker delta of each label of
/// @p leaf (slot index, protoindex) with that of @p y , contracted away where
/// the label is summed (not in @p externals ) and runs over all of y's and of
/// the slots of y interchangeable with it (includes_group()); for a
/// slot of another basis instance than y's, the overlap of the two bases,
/// which transforms the elements of one into those of the other; and for a
/// slot of another variance than y's over a basis with a general metric, the
/// metric of that basis or its inverse. The slot of each factor that holds
/// the label of @p leaf has the variance of the leaf's slot, the other the
/// variance opposite to that of y's slot. If y is a metric (is_metric()), a
/// leaf whose slots have its variance is the metric, one whose slots have the
/// other variance its inverse, with the derivative of an inverse,
/// -Σ s⁻¹ ∂s s⁻¹, and one whose slots differ in variance is a Kronecker
/// delta, which has none
/// @throw Exception for a slot of another basis instance than y's if
/// @p leaf has protoindices, if y is a metric, or if one of the two bases has
/// a general metric and the slots have no variances; for a slot over a basis
/// with a general metric if one of it and y's has a variance and the other
/// none; and for a slot of a basis instance where y's has none
/// @return one Elementary per choice of an order of each distinct protoindex
/// list of y that is not its slots (one, unless such a list has two or more
/// labels), but none that has a Kronecker delta that is zero (vanishes()). @p
/// leaf is a leaf of y's block (arranged())
container::svector<Elementary> elementary(
    const Tensor& leaf, const Tensor& y,
    const container::set<Index>& externals) {
  // (leaf label, y label, is it a bra slot)
  struct Pair {
    Index l, y_l;
    bool bra;
    /// the variances of the two slots; a protoindex has none
    SlotVariance variance = SlotVariance::Unspecified,
                 y_variance = SlotVariance::Unspecified;
  };
  container::svector<Pair> pairs;
  {
    const auto ls = leaf.slots();
    const auto ys = y.slots();
    for (std::size_t k = 0; k != ls.size(); ++k)
      pairs.push_back({ls[k].index(), ys[k].index(),
                       ls[k].type() == SlotType::Bra, ls[k].variance(),
                       ys[k].variance()});
  }
  int sign = 1;
  if (is_metric(y)) {
    // whether the basis of the leaf's slot is held fixed in that of y, or the
    // overlap of the two, is not known
    if (std::ranges::any_of(pairs, [](const Pair& p) {
          return different_instances(p.l.basis(), p.y_l.basis());
        }))
      throw Exception(
          "deriv::differentiate: an overlap between two basis instances "
          "cannot be differentiated by the metric of one of them");
    constexpr auto unspecified = SlotVariance::Unspecified;
    const auto b = pairs[0].variance, k = pairs[1].variance;
    if (b != unspecified && k != unspecified) {
      if (b != k) return {};
      if (b != pairs[0].y_variance) {
        // the inverse of a block of the metric is not a block of its inverse
        if (std::ranges::any_of(pairs, [](const Pair& p) {
              return p.l.basis() != p.y_l.basis();
            }))
          throw Exception(
              "deriv::differentiate: the inverse of the metric over another "
              "basis than that of the metric that is the differentiation "
              "variable is not supported");
        sign = -1;
      }
    }
  }
  const bool metric = is_metric(y);
  const auto general_metric = [](const Index& l, const Index& y_l) {
    return l.basis().metric() != IndexBasisMetric::Unit ||
           y_l.basis().metric() != IndexBasisMetric::Unit;
  };
  // whether the elements of the leaf in the slot of l are those of y in the
  // slot of y_l transformed: by the overlap of two basis instances, or by the
  // metric of a basis in which the two slots differ in variance
  const auto transformed = [&general_metric](const Index& l, const Index& y_l,
                                             const Pair& p) {
    return different_instances(l.basis(), y_l.basis()) ||
           (general_metric(l, y_l) && p.variance != p.y_variance);
  };

  // per distinct protoindex list of y that is not y's slots: the leaf's list
  // at its first slot, y's list, and the range of the list in both
  container::svector<Index> free, y_free;
  container::svector<std::pair<std::size_t, std::size_t>> lists;
  for (std::size_t k = 0; k != pairs.size(); ++k) {
    const auto& l = pairs[k].l;
    const auto& Q = pairs[k].y_l.proto_indices();
    if (Q.empty() || first_with(y, Q) != k || slot_of(y, Q.front()) >= 0)
      continue;
    lists.emplace_back(free.size(), free.size() + Q.size());
    free.insert(free.end(), l.proto_indices().begin(), l.proto_indices().end());
    y_free.insert(y_free.end(), Q.begin(), Q.end());
  }

  container::svector<Elementary> result;
  container::svector<std::size_t> order(y_free.size());
  std::iota(order.begin(), order.end(), std::size_t{0});
  // the next order of the first list that has one; the lists before it start
  // over
  const auto next = [&order](const auto& list) {
    return std::ranges::next_permutation(order.begin() + list.first,
                                         order.begin() + list.second)
        .found;
  };
  do {
    Elementary r{.sign = sign};
    bool zero = false;
    // every rename first, so that each delta is written under all of them
    const auto rename = [&](const Pair& p) {
      const auto& [l, y_l, bra, variance, y_variance] = p;
      if (l != y_l && !externals.contains(l) && includes_group(y, l, y_l) &&
          !transformed(l, y_l, p) && !r.renames.contains(l))
        r.renames.emplace(l, y_l);
    };
    const auto delta = [&](const Pair& p) {
      const auto& [l, y_l, bra, variance, y_variance] = p;
      auto renamed = l;
      renamed.transform(r.renames);
      if (renamed == y_l) return;
      zero = zero || vanishes(y, renamed, y_l);
      // the variable would have to name the basis that the leaf is written in
      if (renamed.basis().has_basis_instance() &&
          !y_l.basis().has_basis_instance())
        throw Exception(
            "deriv::differentiate: a leaf in a basis instance cannot be "
            "differentiated by a differentiation variable without one");
      const bool instances = different_instances(renamed.basis(), y_l.basis());
      if (instances &&
          std::ranges::any_of(leaf.braketaux(), &Index::has_proto_indices))
        throw Exception(
            "deriv::differentiate: a leaf with protoindices in another basis "
            "instance than the differentiation variable's is not supported");
      // with a general metric the transformation depends on the variances
      constexpr auto unspecified = SlotVariance::Unspecified;
      const bool general = general_metric(renamed, y_l);
      if (general && (variance == unspecified) != (y_variance == unspecified))
        throw Exception(
            "deriv::differentiate: over a basis with a general metric a slot "
            "of a leaf and that of the differentiation variable have both a "
            "variance or neither");
      if (instances && general && variance == unspecified)
        throw Exception(
            "deriv::differentiate: a leaf in another basis instance than the "
            "differentiation variable's, one of the two bases with a general "
            "metric, needs the variances of the slots");
      // the slot of the derivative that holds y_l is contracted with that of
      // y: it has the opposite variance
      const auto y_dual = opposite(y_variance);
      const auto identity = [&](const Index& b, const Index& k, SlotVariance vb,
                                SlotVariance vk) -> ExprPtr {
        if (!transformed(renamed, y_l, p)) return make_kronecker(b, k, vb, vk);
        if (!metric) return make_overlap(b, k, vb, vk);
        // the metric y or its inverse: a leaf of y, with the symmetries y
        // declares
        auto s = y.clone();
        auto& s_t = s->as<Tensor>();
        s_t.set_bra({b});
        s_t.set_ket({k});
        s_t.set_slot_variance(SlotType::Bra, 0, vb);
        s_t.set_slot_variance(SlotType::Ket, 0, vk);
        return s;
      };
      r.deltas.push_back(bra ? identity(renamed, y_l, variance, y_dual)
                             : identity(y_l, renamed, y_dual, variance));
    };
    for (const auto& p : pairs) rename(p);
    for (std::size_t k = 0; k != free.size(); ++k)
      rename({free[k], y_free[order[k]], true});
    for (const auto& l : free) r.unrenamed |= !r.renames.contains(l);
    for (const auto& p : pairs) delta(p);
    for (std::size_t k = 0; k != free.size(); ++k)
      delta({free[k], y_free[order[k]], true});
    if (!zero) result.push_back(std::move(r));
  } while (std::ranges::any_of(lists, next));
  return result;
}

/// the definitions of tensor leaves that differentiate() differentiates through
using Definitions = container::svector<ResultExpr>;

/// @return the definition in @p defs of a leaf @p t : the one whose head has
/// t's label and ranks, or nullptr if there is none
const ResultExpr* definition_of(const Tensor& t,
                                std::span<const ResultExpr> defs) {
  for (const auto& d : defs)
    if (d.label() == t.label() && d.bra().size() == t.bra_rank() &&
        d.ket().size() == t.ket_rank() && d.aux().size() == t.aux_rank())
      return &d;
  return nullptr;
}

/// @return the expression of the definition @p def of the leaf @p leaf ,
/// with the slots of the head renamed to those of the leaf, slot by slot, and
/// the summed indices to temporary ones whose labels are not in @p taken
ExprPtr instantiate(const ResultExpr& def, const Tensor& leaf,
                    container::set<std::wstring> taken) {
  container::map<Index, Index> renames;
  const auto map_slots = [&renames](const auto& from, const auto& to) {
    for (std::size_t k = 0; k != from.size(); ++k)
      renames.emplace(from[k], to[k]);
  };
  map_slots(def.bra(), leaf.bra());
  map_slots(def.ket(), leaf.ket());
  map_slots(def.aux(), leaf.aux());
  const auto used = get_used_indices(def.expression());
  for (const auto& i : used) taken.emplace(i.label());
  for (const auto& i : leaf.braketaux()) taken.emplace(i.label());
  const auto unused = unused_label_validator(std::move(taken));
  for (const auto& i : used)
    if (!renames.contains(i)) renames.emplace(i, temporary(i, unused));
  auto result = transform_expr(def.expression(),
                               replace_proto_indices_of_images(renames));
  expand(result);
  return result;
}

/// the labels of the indices of the @p factors of a term and of @p y
container::set<std::wstring> labels_of(
    const container::svector<ExprPtr>& factors, const ExprPtr& y) {
  container::set<std::wstring> result;
  for (const auto& i : get_used_indices(y)) result.emplace(i.label());
  for (const auto& f : factors)
    for (const auto& i : get_used_indices(f)) result.emplace(i.label());
  return result;
}

/// D_y(E): the product rule over the factors of each of the @p terms of E,
/// with elementary() for a leaf of y's block, by the arrangement of y that it
/// is written in (arranged()) and with its sign, the scalar rule for a scalar
/// @p y , the power rule for a TensorPower of a leaf of y's label, and the
/// chain rule through the definitions @p defs for a leaf (or a TensorPower of
/// one) that has one. If the terms are those of a definition of a leaf of
/// another term, @p enclosing are the labels of the indices of that term and
/// of the terms that enclose it, which the summed indices of a definition
/// used here must not take
ExprPtr one_way(const container::svector<Term>& terms, const ExprPtr& y,
                const Definitions& defs,
                const container::set<std::wstring>& enclosing = {}) {
  container::vector<ExprPtr> result;
  for (const auto& [scalar, factors, externals] : terms) {
    const auto product = [&](std::size_t skip,
                             const container::map<Index, Index>& renames) {
      auto p = ex<Product>(scalar, ExprPtrList{});
      for (std::size_t j = 0; j != factors.size(); ++j)
        if (j != skip)
          p->as<Product>().append(1, renames.empty()
                                         ? factors[j]
                                         : transform_expr(factors[j], renames));
      return p;
    };
    for (std::size_t k = 0; k != factors.size(); ++k) {
      const auto& f = factors[k];
      if (y->is<Variable>()) {
        if (auto d = scalar_rule(f, y)) {
          auto p = product(k, {});
          p->as<Product>().append(1, d);
          result.push_back(p);
          continue;
        }
      }
      const bool power = f->is<TensorPower>();
      const auto& base = power ? f->as<TensorPower>().base() : f;
      if (!base->is<Tensor>()) continue;
      const auto& leaf = base->as<Tensor>();
      // the power rule: e base^(e-1), its indices renamed by @p renames
      const auto lowered =
          [&](const container::map<Index, Index>& renames) -> ExprPtr {
        const auto e = f->as<TensorPower>().exponent();
        const auto b = renames.empty() ? base : transform_expr(base, renames);
        return e == 1 ? ex<Constant>(1)
                      : ex<Constant>(e) * pow(b->clone(), e - 1);
      };
      if (const auto form =
              y->is<Tensor>() ? arranged(base, y) : std::nullopt) {
        const auto& [y_leaf, sign] = *form;
        for (const auto& r :
             elementary(leaf, y_leaf->as<Tensor>(), externals)) {
          // check() rejects such a leaf; a term with the protoindex of
          // another index would be a wrong derivative
          SEQUANT_ENFORCE(!r.unrenamed);
          auto p = product(k, r.renames);
          p->as<Product>().scale(r.sign * sign);
          if (power) p->as<Product>().append(1, lowered(r.renames));
          for (const auto& delta : r.deltas) p->as<Product>().append(1, delta);
          result.push_back(p);
        }
        continue;
      }
      const auto* def = definition_of(leaf, defs);
      if (!def) continue;
      if (std::ranges::any_of(leaf.braketaux(), &Index::has_proto_indices))
        throw Exception(
            "deriv::differentiate: a leaf with a definition has protoindices");
      // the definition gives the elements of the block of its head, in the
      // variances of its head
      {
        const auto head = def->result_as_tensor();
        const auto head_slots = head.slots();
        const auto slots = leaf.slots();
        for (std::size_t s = 0; s != slots.size(); ++s)
          if (!includes(head_slots[s].index().basis(),
                        slots[s].index().basis()))
            throw Exception(
                "deriv::differentiate: a leaf with a definition has a slot "
                "outside the basis of the slot of the definition's head");
        for (std::size_t s = 0; s != slots.size(); ++s)
          if (slots[s].variance() != head_slots[s].variance() &&
              (slots[s].index().basis().metric() != IndexBasisMetric::Unit ||
               head_slots[s].index().basis().metric() !=
                   IndexBasisMetric::Unit))
            throw Exception(
                "deriv::differentiate: over a basis with a general metric a "
                "slot of a leaf with a definition has the variance of the "
                "slot of the definition's head");
      }
      container::set<Index> leaf_slots;
      for (const auto& i : leaf.braketaux()) leaf_slots.insert(i);
      auto taken = labels_of(factors, y);
      taken.insert(enclosing.begin(), enclosing.end());
      const auto inner_terms =
          split_terms(instantiate(*def, leaf, taken),
                      /*with_externals=*/y->is<Tensor>(), leaf_slots);
      auto inner = one_way(inner_terms, y, defs, taken);
      expand(inner);
      // per term of the derivative of the definition, a Kronecker delta of a
      // summed index of this term with an index of y is summed away, as
      // elementary() does for a leaf of y's block
      const auto in_y = get_used_indices(y);
      for (const auto& term : terms_of(inner)) {
        if (term->is_zero()) continue;
        auto [inner_scalar, inner_factors] = split(term);
        container::map<Index, Index> renames;
        container::svector<ExprPtr> rest;
        for (const auto& g : inner_factors) {
          if (g->is<Tensor>() &&
              g->as<Tensor>().label() == reserved::kronecker_label()) {
            const auto& delta = g->as<Tensor>();
            const auto& u = delta.bra()[0];
            const auto& v = delta.ket()[0];
            const auto summed = [&](const Index& l) {
              return !externals.contains(l) && !l.has_proto_indices() &&
                     !renames.contains(l) && slot_of(leaf, l) >= 0;
            };
            if (summed(u) && in_y.contains(v) &&
                includes_group(y->as<Tensor>(), u, v)) {
              renames.emplace(u, v);
              continue;
            }
            if (summed(v) && in_y.contains(u) &&
                includes_group(y->as<Tensor>(), v, u)) {
              renames.emplace(v, u);
              continue;
            }
          }
          rest.push_back(g);
        }
        auto p = product(k, renames);
        p->as<Product>().scale(inner_scalar);
        if (power) p->as<Product>().append(1, lowered(renames));
        for (const auto& g : rest)
          p->as<Product>().append(
              1, renames.empty() ? g : transform_expr(g, renames));
        result.push_back(p);
      }
    }
  }
  return result.empty() ? ex<Constant>(0)
                        : ex<Sum>(result.begin(), result.end());
}

/// P_y: @p G summed over the permutations of the interchangeable slots (or
/// columns) of @p y , i.e. each term of @p G times SeQuant's normalized Â (or
/// Ŝ) over them and the number of permutations it covers
ExprPtr block_sum(const ExprPtr& G, const Tensor& y) {
  const auto [B, K] = interchangeable_slots(y);
  if (B.empty() && K.empty()) return G;
  const bool columns = column_symmetric(y);
  const auto count =
      columns ? factorial(B.size()) : factorial(B.size()) * factorial(K.size());
  const auto P = columns ? make_symmetrizer(bra(B), ket(K))
                         : make_antisymmetrizer(bra(B), ket(K));
  container::vector<ExprPtr> result;
  for (const auto& term : terms_of(G))
    if (!term->is_zero())
      result.push_back(ex<Product>(count, ExprPtrList{P->clone(), term}));
  return result.empty() ? ex<Constant>(0)
                        : ex<Sum>(result.begin(), result.end());
}

/// per slot of @p t : the positions among the slots of t of its protoindices,
/// sorted, -1 for one that is not a slot; and the position of the first slot
/// that carries the same protoindex list
auto proto_pattern(const Tensor& t) {
  container::svector<container::svector<std::ptrdiff_t>> positions;
  container::svector<std::size_t> first;
  for (const auto& i : t.braketaux()) {
    auto& at = positions.emplace_back();
    for (const auto& p : i.proto_indices()) at.push_back(slot_of(t, p));
    std::ranges::sort(at);
    first.push_back(first_with(t, i.proto_indices()));
  }
  return std::pair{std::move(positions), std::move(first)};
}

/// throws, with the message starting with @p where , for a differentiation
/// variable @p x that is rejected whatever the function; at_zero() checks its
/// zeroed tensors and scalars by it too, with @p zeroed , so that the messages
/// name them
void check_diff_var(const ExprPtr& x, const std::string& where,
                    bool zeroed = false) {
  const auto reject = [&where](const std::string& text) {
    throw Exception(where + text);
  };
  const std::string name =
      zeroed ? "zeroed tensor" : "differentiation variable";
  if (!x->is<Variable>() &&
      (!x->is<Tensor>() || is_symmetrizer(x) ||
       x->as<Tensor>().label() == reserved::kronecker_label()))
    reject("the " + (zeroed ? name + " or scalar" : name) +
           " is not a Variable or a tensor leaf");
  if (!x->is<Tensor>()) return;
  const auto& t = x->as<Tensor>();
  if (t.label().empty() ||
      std::ranges::any_of(t.braketaux(),
                          [](const Index& i) { return !i.nonnull(); }))
    reject("the " + name + " has no label or an empty slot");
  if (std::ranges::any_of(get_used_indices_with_counts(x), [](const auto& c) {
        return c.second.nonproto() > 1;
      }))
    reject("the " + name + " repeats an index");
  for (const auto& positions : proto_pattern(t).first) {
    const auto others = std::ranges::count(positions, -1);
    if (others != 0 && others != std::ssize(positions))
      reject("an index of the " + name +
             " mixes protoindices that are its slots with others");
  }
  if (t.symmetry() == Symmetry::Symm)
    reject("a " + name + " with Symmetry::Symm is not supported");
}

/// throws, with the message starting with @p where , for a @p leaf of the
/// label and slot counts of @p x (a differentiation variable or its adjoint,
/// or a zeroed tensor or its adjoint, which @p name then says) that declares
/// other symmetries: one whose slots each overlap a slot of x, and vice versa,
/// may hold elements of x
void check_symmetries(const Tensor& leaf, const Tensor& x,
                      const std::string& where,
                      const std::string& name = "differentiation variable") {
  // whether each slot of l overlaps some slot of r
  const auto covers = [](const Tensor& l, const Tensor& r) {
    return std::ranges::all_of(l.braketaux(), [&r](const Index& i) {
      return std::ranges::any_of(
          r.braketaux(), [&i](const Index& j) { return overlap(i, j); });
    });
  };
  if (leaf.label() == x.label() && leaf.aux_rank() == x.aux_rank() &&
      std::minmax(leaf.bra_rank(), leaf.ket_rank()) ==
          std::minmax(x.bra_rank(), x.ket_rank()) &&
      covers(leaf, x) && covers(x, leaf) &&
      (leaf.symmetry() != x.symmetry() ||
       leaf.braket_symmetry() != x.braket_symmetry() ||
       leaf.column_symmetry() != x.column_symmetry()))
    throw Exception(where + "a leaf declares other symmetries than the " +
                    name);
}

/// throws, with the message starting with @p where , for a @p leaf of the
/// block of the equivalent form @p y (arranged()) whose protoindices do not
/// follow its slots as y's do: the same slots as protoindices, and one list
/// where y has one; @p name names what y is an equivalent form of
void check_layout(const Tensor& leaf, const Tensor& y, const std::string& where,
                  const std::string& name = "differentiation variable") {
  const auto [positions, first] = proto_pattern(leaf);
  const auto [y_positions, y_first] = proto_pattern(y);
  if (positions != y_positions ||
      std::ranges::any_of(
          std::views::iota(std::size_t{0}, first.size()),
          [&](std::size_t k) { return first[k] != first[y_first[k]]; }))
    throw Exception(where +
                    "a leaf's protoindices do not follow its slots as the " +
                    name + "'s do");
}

/// whether the bra-ket exchange is an operation of @p y : y has bra-ket
/// symmetry, its adjoint y⁺ holds its elements, and its bra and its ket have
/// one nonzero rank
bool exchanges(const Tensor& y) {
  return y.braket_symmetry() != BraKetSymmetry::Nonsymm &&
         adjoint_holds_elements(y) && y.bra_rank() == y.ket_rank() &&
         y.bra_rank() != 0;
}

/// the equivalent forms of the elements of @p y that the operations of y make,
/// each with its phase, one per set of operations that block_sum() sums as one
/// factor, @p y first. The operations are the permutations of the slots of
/// each side (Symmetry::Antisymm, with their signs) or of the columns (column
/// symmetry, equal ranks), each also followed by the exchange of bra and ket
/// if that is an operation (exchanges()); the variance of a slot moves with
/// its index
container::svector<EquivalentForm> equivalent_forms(const EquivalentForm& y) {
  const auto& t = y.first->as<Tensor>();
  const container::svector<Index> B(t.bra().begin(), t.bra().end()),
      K(t.ket().begin(), t.ket().end());
  const bool antisymm = t.symmetry() == Symmetry::Antisymm;
  const bool columns = column_symmetric(t) && B.size() == K.size();
  const bool exchange = exchanges(t);
  const auto [interchangeable_B, interchangeable_K] = interchangeable_slots(t);
  // the orders of @p slots that differ by more than a permutation of those in
  // @p group , each with whether it is odd, the order as written first: the
  // slots of the group keep their order
  using Order = container::svector<std::size_t>;
  const auto orders = [](const container::svector<Index>& slots,
                         const container::svector<Index>& group) {
    constexpr auto in_group = std::numeric_limits<std::size_t>::max();
    Order classes, members;
    for (std::size_t k = 0; k != slots.size(); ++k) {
      const bool member = std::ranges::count(group, slots[k]);
      classes.push_back(member ? in_group : k);
      if (member) members.push_back(k);
    }
    const auto written = classes;
    std::ranges::sort(classes);
    container::svector<std::pair<Order, bool>> result;
    do {
      Order order;
      std::size_t next = 0;
      for (const auto c : classes)
        order.push_back(c == in_group ? members[next++] : c);
      int inversions = 0;
      for (std::size_t k = 0; k != order.size(); ++k)
        for (std::size_t l = k + 1; l != order.size(); ++l)
          inversions += order[k] > order[l];
      result.emplace_back(std::move(order), inversions % 2 != 0);
      if (classes == written) std::swap(result.front(), result.back());
    } while (std::ranges::next_permutation(classes).found);
    return result;
  };
  const auto as_written = [](std::size_t n) {
    Order order(n);
    std::iota(order.begin(), order.end(), std::size_t{0});
    return container::svector<std::pair<Order, bool>>{{order, false}};
  };
  const auto orders_B =
      antisymm || columns ? orders(B, interchangeable_B) : as_written(B.size());
  const auto orders_K =
      antisymm ? orders(K, interchangeable_K) : as_written(K.size());
  const auto permuted = [](const auto& slots, const auto& order) {
    container::svector<Index> result;
    for (const auto k : order) result.push_back(slots[k]);
    return result;
  };

  container::svector<EquivalentForm> result;
  for (const auto& [order_B, odd_B] : orders_B)
    for (const auto& [order_K, odd_K] : orders_K) {
      const auto b = permuted(B, order_B);
      const auto k = permuted(K, columns ? order_B : order_K);
      const auto phase = antisymm && odd_B != odd_K ? -y.second : y.second;
      for (const bool exchanged : {false, true}) {
        if (exchanged && !exchange) break;
        auto s = y.first->clone();
        auto& s_t = s->as<Tensor>();
        s_t.set_bra(
            {exchanged ? k.begin() : b.begin(), exchanged ? k.end() : b.end()});
        s_t.set_ket(
            {exchanged ? b.begin() : k.begin(), exchanged ? b.end() : k.end()});
        // the variance of a slot moves with its index
        if (t.slot_variances().specified())
          for (const IndexSlot slot : s_t.slots())
            s_t.set_slot_variance(slot.type(), slot.ordinal(),
                                  variance_of(t, slot.index()));
        result.emplace_back(std::move(s), phase);
      }
    }
  return result;
}

/// the equivalent_forms() of core's canonical form y of the tensor @p x ,
/// then, if @p with_adjoint , those of the adjoint of y, with y's phase, where
/// that is another equivalent form. The adjoint is not canonicalized: core may
/// write it as y where the bra-ket exchange is no operation of x
container::svector<EquivalentForm> all_equivalent_forms(const ExprPtr& x,
                                                        bool with_adjoint) {
  const auto y = canonical_form(x);
  auto result = equivalent_forms(y);
  if (with_adjoint) {
    const EquivalentForm y_adjoint{adjoint(y.first), y.second};
    if (*y_adjoint.first != *y.first)
      for (auto& s : equivalent_forms(y_adjoint))
        result.push_back(std::move(s));
  }
  return result;
}

/// throws, with the message starting with @p where , for an input whose
/// derivative is not defined: the tensor @p x , accepted by check_diff_var(),
/// its equivalent forms @p ys (by_one()), and the @p terms of the function,
/// renamed apart from x
void check(const container::svector<Term>& terms, const ExprPtr& x,
           const container::svector<EquivalentForm>& ys,
           const std::string& where) {
  const auto reject = [&where](const char* text) {
    throw Exception(where + text);
  };
  const auto counts = get_used_indices_with_counts(x);
  const auto& t = x->as<Tensor>();
  for (const auto& i : t.braketaux())
    if (i.has_proto_indices() && !i.symmetric_proto_indices())
      reject("ordered protoindices are not supported");
  // a protoindex that is not a slot stands in just the slots with its list
  const auto slots = t.braketaux();
  const auto first_slot = proto_pattern(t).second;
  for (std::size_t k = 0; k != first_slot.size(); ++k)
    for (const auto& p : slots[k].proto_indices())
      if (slot_of(t, p) < 0 &&
          counts.at(p).proto != std::ranges::count(first_slot, first_slot[k]))
        reject(
            "the protoindex lists of the differentiation variable's slots "
            "share some but not all labels");
  if (t.label() == reserved::overlap_label() && !is_metric(t) &&
      !different_instances(t.bra()[0].basis(), t.ket()[0].basis()) &&
      std::ranges::any_of(t.slots(), [](const IndexSlot& s) {
        return s.variance() != SlotVariance::Unspecified &&
               s.index().basis().metric() != IndexBasisMetric::Unit;
      }))
    reject(
        "an overlap within one basis instance with a slot that has a "
        "variance over a basis with a general metric is a differentiation "
        "variable only as the metric of the basis or its inverse: one basis "
        "and one variance in its two slots, no protoindices");
  const auto [B, K] = interchangeable_slots(t);
  const auto one_group = [&t](const auto& group) {
    return std::ranges::all_of(group, [&](const Index& i) {
      return interchangeable(t, i, group.front());
    });
  };
  if (!one_group(B) || !one_group(K))
    reject(
        "the differentiation variable has two groups of interchangeable "
        "slots on one side");

  const auto x_adjoint = adjoint(x);
  container::set<std::wstring> names;
  for (const auto& [i, count] : counts) names.emplace(i.label());
  for (const auto& [scalar, factors, externals] : terms) {
    for (const auto& i : externals)
      if (names.contains(std::wstring(i.label())))
        reject(
            "the differentiation variable names an external index of the "
            "function");
    for (const auto& f : factors) {
      const bool power = f->is<TensorPower>();
      const auto& base = power ? f->as<TensorPower>().base() : f;
      if (!base->is<Tensor>()) continue;
      const auto& b = base->as<Tensor>();
      for (const auto& r : {x, x_adjoint})
        check_symmetries(b, r->as<Tensor>(), where);
      for (const auto& y : ys) {
        const auto form = arranged(base, y.first);
        if (!form) continue;
        const auto& y_t = form->first->as<Tensor>();
        check_layout(b, y_t, where);
        if (std::ranges::any_of(elementary(b, y_t, externals),
                                &Elementary::unrenamed))
          reject(
              "a protoindex label of a leaf of the differentiation variable "
              "must be summed over the space of the differentiation "
              "variable's label");
      }
    }
  }

  // with at most one slot per side the column symmetry permutes nothing
  if (column_symmetric(t) && t.bra_rank() != t.ket_rank() &&
      std::max(t.bra_rank(), t.ket_rank()) > 1)
    reject(
        "a column-symmetric differentiation variable with unequal ranks is "
        "not supported");
}

/// throws, with the message starting with @p where , for a tensor other than
/// the overlap that the @p terms of the function of differentiate() by the
/// metric @p x (is_metric()) write in two variances in one slot over the
/// basis of x: a leaf holds, as it is written, elements that do not depend on
/// the metric, which the two cannot both do. @p seen are the tensors that
/// hold such elements, to which those of @p terms are added, one per list of
/// variances: the other differentiation variables, and the leaves of the
/// terms checked before
void check_held_fixed(const container::svector<Term>& terms, const Tensor& x,
                      container::svector<ExprPtr>& seen,
                      const std::string& where) {
  using Variances = container::svector<std::optional<SlotVariance>>;
  // the variance of each slot over the basis of x; none for any other slot
  const auto variances = [&x](const Tensor& t) {
    const auto& x_i = x.bra()[0];
    Variances result;
    for (const IndexSlot s : t.slots()) {
      const auto& i = s.index();
      result.push_back(overlap(i, x_i) &&
                               !different_instances(i.basis(), x_i.basis())
                           ? std::optional(s.variance())
                           : std::nullopt);
    }
    return result;
  };
  const auto same_symbol = [](const Tensor& l, const Tensor& r) {
    return l.label() == r.label() && l.bra_rank() == r.bra_rank() &&
           l.ket_rank() == r.ket_rank() && l.aux_rank() == r.aux_rank();
  };
  // whether a slot that both have over the basis of x differs in variance
  const auto differ = [](const Variances& l, const Variances& r) {
    for (std::size_t k = 0; k != l.size(); ++k)
      if (l[k] && r[k] && *l[k] != *r[k]) return true;
    return false;
  };
  // the arrangement of the form that the leaf may hold an element of: the
  // spaces of each slot overlap
  const auto one_block = [](const ExprPtr& form, const ExprPtr& leaf) {
    return arranged(leaf, form, overlap);
  };
  // the forms that hold the elements of t or their conjugates: the adjoint of
  // a tensor with bra-ket symmetry holds no other
  const auto forms_of = [](const ExprPtr& t) {
    auto result = equivalent_forms({t, 1});
    const auto& t_t = t->as<Tensor>();
    if (t_t.braket_symmetry() != BraKetSymmetry::Nonsymm && !exchanges(t_t) &&
        t_t.bra_rank() == t_t.ket_rank()) {
      auto exchanged = t->clone();
      auto& e = exchanged->as<Tensor>();
      e.set_bra({t_t.ket().begin(), t_t.ket().end()});
      e.set_ket({t_t.bra().begin(), t_t.bra().end()});
      for (const IndexSlot slot : e.slots())
        e.set_slot_variance(slot.type(), slot.ordinal(),
                            variance_of(t_t, slot.index()));
      for (auto& form : equivalent_forms({exchanged, 1}))
        result.push_back(std::move(form));
    }
    return result;
  };
  for (const auto& [scalar, factors, externals] : terms)
    for (const auto& f : factors) {
      const auto& base = f->is<TensorPower>() ? f->as<TensorPower>().base() : f;
      if (!base->is<Tensor>() || is_symmetrizer(base)) continue;
      const auto& b = base->as<Tensor>();
      if (b.label() == reserved::overlap_label() ||
          b.label() == reserved::kronecker_label())
        continue;
      const auto v = variances(b);
      if (std::ranges::none_of(v, [](const auto& o) { return o.has_value(); }))
        continue;
      bool known = false;
      for (const auto& s : seen) {
        const auto& s_t = s->as<Tensor>();
        if (!same_symbol(s_t, b)) continue;
        if (variances(s_t) == v) {
          known = true;
          break;
        }
        // a symmetry of the tensor may move the variances of its slots: the
        // leaf is compared with each form as the leaf is written, where it is
        // written in one
        bool shares = false, agrees = false;
        for (const auto& form : forms_of(s)) {
          const auto as_leaf = one_block(form.first, base);
          shares = shares || as_leaf;
          const auto& written = as_leaf ? as_leaf->first : form.first;
          agrees = agrees || !differ(variances(written->as<Tensor>()), v);
        }
        if (shares && !agrees)
          throw Exception(
              where +
              "a tensor is written in two variances in a slot over the basis "
              "of the metric that is the differentiation variable: which of "
              "the two holds elements that do not depend on the metric is "
              "not known");
      }
      if (!known) seen.push_back(base);
    }
}

/// throws, with the message starting with @p where , for definitions @p defs
/// that differentiate() cannot differentiate through by the differentiation
/// variable
/// @p x : a head that is not a labeled tensor, has protoindices, has the label
/// of @p x or of another head with its ranks; an expression that holds
/// operators; or a definition that depends on itself, directly or through
/// others
void check_definitions(const Definitions& defs, const ExprPtr& x,
                       const std::string& where) {
  const auto reject = [&where](const char* text) {
    throw Exception(where + text);
  };
  // the leaves of each definition's expression that have a definition
  container::svector<container::svector<std::size_t>> uses(defs.size());
  // every head first: definition_of() reads the label of each
  for (const auto& d : defs)
    if (!d.has_label() || !d.produces_tensor())
      reject("a definition's head is not a labeled tensor with indices");
  for (std::size_t k = 0; k != defs.size(); ++k) {
    const auto& d = defs[k];
    for (const auto& side : {d.bra(), d.ket(), d.aux()})
      if (std::ranges::any_of(side, &Index::has_proto_indices))
        reject("a definition's head has protoindices");
    if (!d.expression() || !d.expression()->is_cnumber())
      reject("a definition holds operators");
    const auto head = d.result_as_tensor();
    container::set<Index> head_slots;
    for (const auto& i : head.braketaux())
      if (!head_slots.insert(i).second)
        reject("a definition's head repeats an index");
    if (x->is<Tensor>() && x->as<Tensor>().label() == head.label())
      reject(
          "a definition's head has the label of the differentiation variable");
    if (definition_of(head, std::span(defs).first(k)))
      reject("two definitions have one head");
    auto e = d.expression()->clone();
    expand(e);
    for (const auto& term : terms_of(e)) {
      for (const auto& i : externals_of(split(term).second, head_slots))
        if (!head_slots.contains(i))
          reject("a definition's expression has a free index its head lacks");
    }
    for (const auto& term : terms_of(e))
      for (const auto& f : split(term).second) {
        const auto& base =
            f->is<TensorPower>() ? f->as<TensorPower>().base() : f;
        if (!base->is<Tensor>()) continue;
        if (const auto* used = definition_of(base->as<Tensor>(), defs))
          uses[k].push_back(used - defs.data());
      }
  }
  // depth-first search for a cycle
  container::svector<int> state(defs.size(), 0);  // 0 new, 1 open, 2 done
  const auto visit = [&](const auto& self, std::size_t k) -> void {
    if (state[k] == 2) return;
    if (state[k] == 1) reject("a definition depends on itself");
    state[k] = 1;
    for (const auto l : uses[k]) self(self, l);
    state[k] = 2;
  };
  for (std::size_t k = 0; k != defs.size(); ++k) visit(visit, k);
}

/// the derivative of @p E by the one differentiation variable @p x : the sum
/// over the equivalent forms of x of their phase times the derivative by each,
/// through the definitions @p defs ; the indices @p known are external wherever
/// they stand. If x is a metric, the leaves of the other tensors hold elements
/// that do not depend on it, as those of the tensors among @p diff_vars do
ExprPtr by_one(const ExprPtr& E, const ExprPtr& x, const Definitions& defs,
               const container::set<Index>& known,
               const container::svector<ExprPtr>& diff_vars) {
  const std::string where = "deriv::differentiate: ";
  auto e = E->clone();
  expand(e);
  check_diff_var(x, where);
  check_definitions(defs, x, where);
  if (!e->is_cnumber()) throw Exception(where + "the function holds operators");
  auto terms = split_terms(e, /*with_externals=*/x->is<Tensor>(), known);
  ExprPtr result;
  if (x->is<Variable>()) {
    result = one_way(terms, x, defs);
  } else {
    // the equivalent forms of x, and those of its adjoint where that holds the
    // same elements and the bra-ket exchange is no operation of x
    const auto& t = x->as<Tensor>();
    const auto ys =
        all_equivalent_forms(x, adjoint_holds_elements(t) && !exchanges(t));
    rename_apart(terms, x);
    check(terms, x, ys, where);
    const bool metric = is_metric(t);
    container::svector<ExprPtr> held_fixed;
    if (metric) {
      for (const auto& v : diff_vars)
        if (v->is<Tensor>()) held_fixed.push_back(v);
      check_held_fixed(terms, t, held_fixed, where);
    }
    // the leaves the definitions differentiate through are checked as those
    // of the function are
    for (const auto& d : defs) {
      // the head's names are dummies: renamed apart from x like the rest
      auto head = d.result_as_tensor();
      container::set<std::wstring> taken;
      for (const auto& i : get_used_indices(x)) taken.emplace(i.label());
      for (const auto& i : get_used_indices(d.expression()))
        taken.emplace(i.label());
      for (const auto& i : head.braketaux()) taken.emplace(i.label());
      const auto unused = unused_label_validator(taken);
      container::map<Index, Index> fresh;
      for (const auto& i : head.braketaux())
        fresh.emplace(i, temporary(i, unused));
      head.transform_indices(fresh);
      // the slots of a leaf with a definition are external in its expression
      container::set<Index> head_slots;
      for (const auto& i : head.braketaux()) head_slots.insert(i);
      auto d_terms =
          split_terms(instantiate(d, head, std::move(taken)), true, head_slots);
      rename_apart(d_terms, x);
      check(d_terms, x, ys, where);
      if (metric) check_held_fixed(d_terms, t, held_fixed, where);
    }
    for (const auto& [y, phase] : ys) {
      auto by_y = ex<Constant>(phase) *
                  block_sum(one_way(terms, y, defs), y->as<Tensor>());
      result = result ? result + by_y : by_y;
    }
  }
  expand(result);
  rapid_simplify(result);
  return collected(result);
}

/// the derivative of @p E by @p diff_vars through @p definitions ; the indices
/// @p known are free in @p E wherever they stand
ExprPtr differentiate_with(const ExprPtr& E,
                           const container::svector<ExprPtr>& diff_vars,
                           const Definitions& definitions,
                           container::set<Index> known) {
  // by_one() works on a clone of its input; the indices of each
  // differentiation variable are free in the derivatives by it, even where
  // they stand in two slots or more
  auto result = E;
  for (const auto& x : diff_vars) {
    result = by_one(result, x, definitions, known, diff_vars);
    // by_one() finds a name of x among the free indices that a term holds;
    // no term may hold one
    for (const auto& i : get_used_indices(x)) {
      if (std::ranges::any_of(known, [&i](const Index& free) {
            return free.label() == i.label();
          }))
        throw Exception(
            "deriv::differentiate: the differentiation variable names an "
            "external index of the function");
      known.insert(i);
    }
  }
  return result;
}

/// @p E with the expression @p expression and, for each tensor of
/// @p diff_vars , its slots: those of its ket in the bra, those of its bra in
/// the ket, those of its aux in the aux, each with the opposite variance
ResultExpr derivative_of(const ResultExpr& E,
                         const container::svector<ExprPtr>& diff_vars,
                         ExprPtr expression) {
  auto bras = E.bra(), kets = E.ket(), auxs = E.aux();
  auto variances = E.slot_variances();
  bool slots_added = false;
  const auto append = [&](ResultExpr::IndexContainer& to,
                          SlotVarianceList& to_variances, const auto& from,
                          const SlotVarianceList& from_variances) {
    std::size_t k = 0;
    for (const auto& i : from) {
      const auto variance = opposite(from_variances[k++]);
      if (variance != SlotVariance::Unspecified)
        to_variances.set(to.size(), variance);
      to.push_back(i);
      slots_added = true;
    }
  };
  for (const auto& x : diff_vars) {
    if (!x->is<Tensor>()) continue;
    const auto& t = x->as<Tensor>();
    const auto of_x = t.slot_variances();
    append(bras, variances.bra, t.ket(), of_x.ket);
    append(kets, variances.ket, t.bra(), of_x.bra);
    append(auxs, variances.aux, t.aux(), of_x.aux);
  }
  // the symmetries of E do not reach the slots of the variables
  ResultExpr result(bra(std::move(bras)), ket(std::move(kets)),
                    aux(std::move(auxs)),
                    slots_added ? Symmetry::Nonsymm : E.symmetry(),
                    slots_added ? BraKetSymmetry::Nonsymm : E.braket_symmetry(),
                    slots_added ? ColumnSymmetry::Nonsymm : E.column_symmetry(),
                    std::nullopt, std::move(expression));
  result.set_slot_variances(variances);
  return result;
}

/// @return @p defs and, for each whose head's adjoint is another tensor
/// without a definition, the definition of the adjoint: the adjoint of its
/// expression, with the symmetrizers as they are (a symmetrizer is real).
/// Definitions that check_definitions() rejects are returned as they are
Definitions with_adjoints(const Definitions& defs) {
  if (std::ranges::any_of(defs, [](const ResultExpr& d) {
        return !d.has_label() || !d.produces_tensor() || !d.expression() ||
               !d.expression()->is_cnumber();
      }))
    return defs;
  auto result = defs;
  for (const auto& d : defs) {
    auto head = d.result_as_tensor();
    head.adjoint();
    if (head.label() == d.label() || definition_of(head, result)) continue;
    result.emplace_back(
        head, detail::substituted(adjoint(d.expression()),
                                  [](const Tensor& t) -> ExprPtr {
                                    if (!reserved::is_symmetrizer_label(
                                            strip_adjoint_label(t.label())))
                                      return nullptr;
                                    auto symmetrizer = t;
                                    symmetrizer.adjoint();
                                    return ex<Tensor>(std::move(symmetrizer));
                                  }));
  }
  return result;
}

}  // namespace

ResultExpr differentiate(const ResultExpr& E,
                         const container::svector<ExprPtr>& diff_vars,
                         const container::svector<ResultExpr>& definitions) {
  const auto& expression = E.expression();
  if (!expression ||
      std::ranges::any_of(diff_vars, [](const auto& x) { return !x; }))
    throw Exception("deriv::differentiate: null argument");
  if (diff_vars.empty()) return E.clone();
  container::set<Index> free_indices;
  for (const auto& i : E.indices()) {
    free_indices.insert(i);
    for (const auto& p : i.proto_indices()) free_indices.insert(p);
  }
  auto e = expression->clone();
  expand(e);
  if (e->is_cnumber())
    for (const auto& term : terms_of(e))
      for (const auto& i : externals_of(split(term).second, free_indices))
        if (!free_indices.contains(i))
          throw Exception(
              "deriv::differentiate: the function has a free index its result "
              "lacks");
  return derivative_of(
      E, diff_vars,
      differentiate_with(expression, diff_vars, with_adjoints(definitions),
                         std::move(free_indices)));
}

ResultExpr differentiate(const ResultExpr& E,
                         const container::svector<ExprPtr>& diff_vars) {
  return differentiate(E, diff_vars, Definitions{});
}

ResultExpr at_zero(const ResultExpr& E,
                   const container::svector<ExprPtr>& zero_vars) {
  const std::string where = "deriv::at_zero: ";
  if (!E.expression() ||
      std::ranges::any_of(zero_vars, [](const auto& x) { return !x; }))
    throw Exception(where + "null argument");
  // the scalars, and the equivalent forms of each tensor and of its adjoint;
  // and each tensor and its adjoint
  container::svector<ExprPtr> ys, tensors;
  for (const auto& x : zero_vars) {
    check_diff_var(x, where, true);
    if (x->is<Variable>()) {
      ys.push_back(x);
    } else {
      for (const auto& [y, phase] : all_equivalent_forms(x, true))
        ys.push_back(y);
      tensors.push_back(x);
      tensors.push_back(adjoint(x));
    }
  }
  // whether the factor f vanishes: it lies inside some equivalent form of one
  // of zero_vars, each slot within the index space of the equivalent form's,
  // whatever the basis instances: in another basis of the space the elements
  // are linear in the equivalent form's; throws for one of them under a
  // non-positive power, for a leaf that matches an equivalent form and lies
  // inside none, and for one whose protoindices do not follow the slots of an
  // equivalent form it matches
  const auto zero = [&](const ExprPtr& f) {
    const auto [base, exponent] =
        f->is<Power>()
            ? std::pair{f->as<Power>().base(), f->as<Power>().exponent()}
        : f->is<TensorPower>() ? std::pair{f->as<TensorPower>().base(),
                                           f->as<TensorPower>().exponent()}
                               : std::pair{f, rational(1)};
    if (base->is<Tensor>())
      for (const auto& x : tensors)
        check_symmetries(base->as<Tensor>(), x->as<Tensor>(), where,
                         "zeroed tensor");
    bool matched = false, held = false;
    for (const auto& y : ys) {
      if (y->is<Variable>()) {
        held = held || (base->is<Variable>() && base->as<Variable>().label() ==
                                                    y->as<Variable>().label());
        continue;
      }
      const auto form = arranged(base, y);
      if (!form) continue;
      check_layout(base->as<Tensor>(), form->first->as<Tensor>(), where,
                   "zeroed tensor");
      matched = true;
      held = held || arranged(base, y, [](const Index& l, const Index& y_l) {
               return matches(l, y_l) && includes(y_l.space(), l.space());
             });
    }
    if (matched && !held)
      throw Exception(where +
                      "a leaf holds elements of a zeroed tensor and lies "
                      "inside none of the zeroed tensors");
    if (held && exponent <= 0)
      throw Exception(where +
                      "a zeroed tensor or scalar stands under a non-positive "
                      "power");
    return held;
  };
  auto e = E.expression()->clone();
  expand(e);
  if (!e->is_cnumber()) throw Exception(where + "the function holds operators");
  container::vector<ExprPtr> result;
  for (const auto& term : terms_of(e)) {
    // every factor, so that each is checked
    bool vanishes = false;
    for (const auto& f : split(term).second) vanishes = zero(f) || vanishes;
    if (!vanishes) result.push_back(term);
  }
  auto r =
      result.empty() ? ex<Constant>(0) : ex<Sum>(result.begin(), result.end());
  rapid_simplify(r);
  auto zeroed = E;
  zeroed = collected(r);
  return zeroed;
}

}  // namespace sequant::deriv
