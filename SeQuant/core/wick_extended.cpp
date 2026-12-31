#include <SeQuant/core/wick_extended.hpp>

#include <SeQuant/core/context.hpp>
#include <SeQuant/core/expressions/constant.hpp>
#include <SeQuant/core/expressions/expr_algorithms.hpp>
#include <SeQuant/core/expressions/product.hpp>
#include <SeQuant/core/expressions/sum.hpp>
#include <SeQuant/core/expressions/tensor.hpp>
#include <SeQuant/core/index_basis_registry.hpp>
#include <SeQuant/core/index_projection.hpp>
#include <SeQuant/core/reserved.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/string.hpp>
#include <SeQuant/core/wick.hpp>

#include <range/v3/algorithm/none_of.hpp>

#include <algorithm>
#include <array>
#include <functional>
#include <memory>
#include <optional>
#include <string>

namespace sequant::detail {

void assert_protoindexed_not_active(
    [[maybe_unused]] const IndexBasisRegistry &ibr,
    [[maybe_unused]] const IndexSpace &sp, [[maybe_unused]] const Index &a,
    [[maybe_unused]] const Index &b) {
  SEQUANT_ASSERT(!(a.has_proto_indices() || b.has_proto_indices()) ||
                     !ibr.intersection(sp, ibr.active_space(sp.qns())),
                 "protoindexed indices must not reach the active space");
}

SlotVariance deduced_variance(SlotVariance own, SlotVariance partner,
                              const Index &index) {
  if (own != SlotVariance::Unspecified ||
      partner == SlotVariance::Unspecified ||
      index.basis().has_basis_instance())
    return own;
  return opposite(partner);
}

namespace {

using Blocks = container::svector<container::svector<std::size_t>>;

/// @return a factory of indices whose labels differ from those of every index
/// of @p expr; Index::make_tmp_index does not guarantee that, since the
/// dummies named by reduction and canonicalization come from IndexFactory
/// objects that count from the same ordinal
IndexFactory fresh_index_factory(const Expr &expr) {
  container::set<std::wstring> labels;
  for (const auto &idx : get_used_indices(expr)) labels.emplace(idx.label());
  return IndexFactory([labels = std::move(labels)](const Index &idx) {
    return !labels.contains(std::wstring(idx.label()));
  });
}

/// the core (R minus U), active (R ∩ U) and virtual (U minus R) parts of
/// the space, where R is the reference-occupied and U the vacuum-unoccupied
/// space
struct SpaceParts {
  IndexSpace::Type core, active, virt;
};

SpaceParts space_parts(const IndexBasisRegistry &ibr,
                       IndexSpace::QuantumNumbers qns) {
  const auto r = ibr.reference_occupied_space(qns).type();
  const auto u = ibr.vacuum_unoccupied_space(qns).type();
  const auto active = ibr.active_space(qns).type();
  return {r.xOr(active), active, u.xOr(active)};
}

/// enumerates every way to group the ops of @p survivors into disjoint
/// cumulant blocks and (unless @p full) a remainder, and reports each via
/// @p sink(sign, blocks, remainder); blocks and remainder hold op positions
/// in storage order
template <Statistics S, typename Sink>
void for_each_block_assignment(const NormalOperator<S> &survivors,
                               const OpProvenance &provenance,
                               std::size_t max_rank, bool full, Sink &&sink) {
  const std::size_t n = survivors.size();
  constexpr std::size_t npos = static_cast<std::size_t>(-1);
  // assignment[i] = id of the block holding op i, or npos
  container::svector<std::size_t> assignment(n, npos);
  Blocks blocks;

  auto is_cre = [&](std::size_t i) {
    return survivors[i].action() == Action::Create;
  };
  const auto &ibr = *get_default_context(S).index_basis_registry();
  // only active ops can be cumulant legs
  auto is_active = [&](std::size_t i) {
    const auto &sp = survivors[i].index().space();
    return space_parts(ibr, sp.qns()).active.includes(sp.type());
  };
  auto prov = [&](std::size_t i) {
    auto it = provenance.find(survivors[i].index());
    if (it == provenance.end())
      throw Exception("cumulant_expand: surviving operator index " +
                      toUtf8(survivors[i].index().full_label()) +
                      " has no provenance");
    return it->second;
  };

  auto emit = [&]() {
    container::svector<std::size_t> remainder;
    for (std::size_t i = 0; i != n; ++i)
      if (assignment[i] == npos) remainder.push_back(i);
    if (full && !remainder.empty()) return;
    // sign = parity of [block0 legs][block1 legs]...[remainder] relative to
    // storage order
    int sign = 1;
    if constexpr (S == Statistics::FermiDirac) {
      container::svector<std::size_t> perm;
      perm.reserve(n);
      for (const auto &b : blocks) perm.insert(perm.end(), b.begin(), b.end());
      perm.insert(perm.end(), remainder.begin(), remainder.end());
      for (std::size_t i = 0; i != n; ++i)
        for (std::size_t j = i + 1; j != n; ++j)
          if (perm[i] > perm[j]) sign = -sign;
    }
    sink(sign, blocks, remainder);
  };

  // decides the fate of the first undecided op at or after `first`; each
  // block is generated once, from its lowest leg
  std::function<void(std::size_t)> recurse = [&](std::size_t first) {
    while (first != n && assignment[first] != npos) ++first;
    if (first == n) {
      emit();
      return;
    }
    // `first` stays in the remainder
    if (!full) recurse(first + 1);
    // `first` is the lowest leg of a new block
    if (max_rank < 2 || !is_active(first)) return;
    const std::size_t block_id = blocks.size();
    container::svector<std::size_t> cre_cands, ann_cands;
    for (std::size_t i = first + 1; i != n; ++i)
      if (assignment[i] == npos && is_active(i))
        (is_cre(i) ? cre_cands : ann_cands).push_back(i);
    const auto &same = is_cre(first) ? cre_cands : ann_cands;
    const auto &other = is_cre(first) ? ann_cands : cre_cands;
    // pick k-1 more legs of first's kind and k of the other kind
    for (std::size_t k = 2; k <= max_rank; ++k) {
      if (same.size() + 1 < k || other.size() < k) break;
      container::svector<bool> sel_same(same.size(), false);
      std::fill(sel_same.begin(), sel_same.begin() + (k - 1), true);
      do {
        container::svector<bool> sel_other(other.size(), false);
        std::fill(sel_other.begin(), sel_other.begin() + k, true);
        do {
          container::svector<std::size_t> block{first};
          for (std::size_t i = 0; i != same.size(); ++i)
            if (sel_same[i]) block.push_back(same[i]);
          for (std::size_t i = 0; i != other.size(); ++i)
            if (sel_other[i]) block.push_back(other[i]);
          std::sort(block.begin(), block.end());
          // a block within a single GNO string vanishes
          const auto p0 = prov(block[0]);
          if (std::any_of(block.begin(), block.end(),
                          [&](std::size_t i) { return prov(i) != p0; })) {
            for (auto i : block) assignment[i] = block_id;
            blocks.push_back(block);
            recurse(first + 1);
            blocks.pop_back();
            for (auto i : block) assignment[i] = npos;
          }
        } while (std::prev_permutation(sel_other.begin(), sel_other.end()));
      } while (std::prev_permutation(sel_same.begin(), sel_same.end()));
    }
  };
  recurse(0);
}

/// @return @p ops, given in storage order, as a MultiProduct-vacuum
/// NormalOperator
template <Statistics S>
NormalOperator<S> make_nop(const container::svector<Op<S>> &ops) {
  container::svector<Op<S>> cre_ops, ann_ops;
  for (const auto &op : ops)
    (op.action() == Action::Create ? cre_ops : ann_ops).push_back(op);
  // the ctor takes annihilators in particle order, the reverse of storage
  std::reverse(ann_ops.begin(), ann_ops.end());
  return NormalOperator<S>(cre(std::move(cre_ops)), ann(std::move(ann_ops)),
                           Vacuum::MultiProduct);
}

/// @return the ops of @p nop at storage positions @p positions as a
/// MultiProduct-vacuum NormalOperator
template <Statistics S>
NormalOperator<S> subset(const NormalOperator<S> &nop,
                         const container::svector<std::size_t> &positions) {
  container::svector<Op<S>> ops;
  for (auto i : positions) ops.push_back(nop[i]);
  return make_nop<S>(ops);
}

/// @return the index of every Op of @p expr (a Product, NormalOperator<S> or
/// NormalOperatorSequence<S>) mapped to the ordinal of its NormalOperator
template <Statistics S>
OpProvenance make_provenance(const Expr &expr) {
  OpProvenance prov;
  std::size_t ord = 0;
  auto record = [&](const NormalOperator<S> &nop) {
    for (const auto &op : nop) prov.emplace(op.index(), ord);
    ++ord;
  };
  if (expr.is<NormalOperatorSequence<S>>()) {
    for (const auto &nop : expr.as<NormalOperatorSequence<S>>()) record(nop);
  } else if (expr.is<Product>()) {
    for (const auto &f : expr.as<Product>())
      if (f->template is<NormalOperator<S>>())
        record(f->template as<NormalOperator<S>>());
  } else if (expr.is<NormalOperator<S>>()) {
    record(expr.as<NormalOperator<S>>());
  }
  return prov;
}

/// renames, in every NormalOperator<S> of @p term after the first one
/// carrying it, an op index that an earlier one carries, so that each op index
/// belongs to one operator
/// @return the δ that binds @p j , the index that replaces the index of @p op
/// in it, to the replaced index: the slot of the replaced index stands for
/// @p op where that index is summed, the slot of @p j is summed with @p op
template <Statistics S>
ExprPtr binding_delta(const Op<S> &op, const Index &j) {
  const SlotVariance variance = op.variance();
  return op.action() == Action::Create
             ? make_kronecker(j, op.index(), opposite(variance), variance)
             : make_kronecker(op.index(), j, variance, opposite(variance));
}

/// @return the δs binding each new index to the one it replaces
template <Statistics S>
container::svector<ExprPtr> separate_shared_indices(Expr &term) {
  container::svector<ExprPtr> deltas;
  container::set<Index> seen;
  auto idxfac = fresh_index_factory(term);
  auto separate = [&](NormalOperator<S> &nop) {
    container::svector<Op<S>> ops;
    bool renamed = false;
    for (const auto &op : nop) {
      const Index &idx = op.index();
      if (!seen.contains(idx)) {
        ops.push_back(op);
        continue;
      }
      const auto j = idxfac.make(idx);
      ops.emplace_back(j, op.action(), op.variance());
      deltas.push_back(binding_delta(op, j));
      renamed = true;
    }
    for (const auto &op : nop) seen.insert(op.index());
    if (renamed) nop = make_nop<S>(ops);
  };
  if (term.is<NormalOperatorSequence<S>>()) {
    for (auto &nop : term.as<NormalOperatorSequence<S>>()) separate(nop);
  } else if (term.is<Product>()) {
    for (auto &f : term.as<Product>())
      if (f->template is<NormalOperator<S>>())
        separate(f->template as<NormalOperator<S>>());
  }
  return deltas;
}

/// @return registered spaces that partition @p type: the space of that type
/// if registered, else its base spaces
container::svector<IndexSpace> registered_pieces(
    const IndexBasisRegistry &ibr, IndexSpace::Type type,
    IndexSpace::QuantumNumbers qns) {
  container::svector<IndexSpace> result;
  if (!type) return result;
  if (const auto *sp = ibr.retrieve_space_ptr(type, qns)) {
    result.push_back(*sp);
    return result;
  }
  for (const auto &t : ibr.base_space_types())
    if (type.includes(t)) result.push_back(ibr.retrieve_space(t, qns));
  return result;
}

/// a sum of products, each held as its list of factors
using Alternatives = container::svector<container::svector<ExprPtr>>;

/// @return the split of a 1-body γ (@p is_gamma) or η {@p bra; @p ket} into
/// a δ over its core (γ) or virtual (η) part, in the basis of @p bra (see
/// projected_on()) and so an overlap if @p ket is in another (e.g. a
/// cluster-specific virtual of another pair, or another basis instance), and
/// a γ/η over its active part, or
/// nullopt if both indices are already active and it has no
/// @p binding_deltas ; the virtual part of a γ and the
/// core part of an η vanish, so the indices may range over any space (e.g. an
/// input γ over the complete space)
/// @pre if @p bra or @p ket carries protoindices, their common space does not
///      reach the active space (see assert_protoindexed_not_active())
/// @param bra_variance,ket_variance the variances of the slots of the γ or η
/// @param bra_identity_variance,ket_identity_variance the variances that the
/// two operators are taken to have where their contraction is an identity,
/// i.e. in the δ over the core or virtual part: an operator without a
/// variance and without a basis takes the one opposite to that of the other
/// there, because the identity ties its index to the basis of the other (see
/// WickTheorem::deduced_variance()). In the γ/η over the active part its
/// index stays in the orthonormal basis of the active space, and its slot has
/// no variance, as it has none in a cumulant.
/// @param binding_deltas the Kronecker deltas of the term that bind @p bra
/// or @p ket to the index of its operator; they become part of every
/// alternative, with the variances of the identity in those of the δ
std::optional<Alternatives> split_density(
    const IndexBasisRegistry &ibr, IndexFactory &idxfac, const Index &bra,
    const Index &ket, SlotVariance bra_variance, SlotVariance ket_variance,
    SlotVariance bra_identity_variance, SlotVariance ket_identity_variance,
    bool is_gamma, const container::svector<ExprPtr> &binding_deltas) {
  const auto &common = ibr.intersection(bra.space(), ket.space());
  assert_protoindexed_not_active(ibr, common, bra, ket);
  const auto parts = space_parts(ibr, bra.space().qns());
  auto make_density = [&](const Index &b, const Index &k) {
    return is_gamma ? density::make_rdm(b, k, bra_variance, ket_variance)
                    : density::make_hole_rdm(b, k, bra_variance, ket_variance);
  };
  auto append_binding_deltas = [&](container::svector<ExprPtr> &alternative,
                                   bool of_identity) {
    for (const auto &delta : binding_deltas) {
      const auto &t = delta->as<Tensor>();
      const bool binds_bra = t.bra()[0] == bra || t.ket()[0] == bra;
      const SlotVariance variance =
          binds_bra ? bra_identity_variance : ket_identity_variance;
      if (!of_identity ||
          variance == (binds_bra ? bra_variance : ket_variance)) {
        alternative.push_back(delta);
        continue;
      }
      // the slot that holds the index of the γ/η is summed with it, the
      // other stands for the operator
      const bool in_bra = t.bra()[0] == (binds_bra ? bra : ket);
      alternative.push_back(make_kronecker(
          t.bra()[0], t.ket()[0], in_bra ? opposite(variance) : variance,
          in_bra ? variance : opposite(variance)));
    }
  };
  if (parts.active.includes(bra.space().type()) &&
      parts.active.includes(ket.space().type())) {
    if (binding_deltas.empty()) return std::nullopt;
    Alternatives result{{make_density(bra, ket)}};
    append_binding_deltas(result.back(), /*of_identity=*/false);
    return result;
  }
  const auto inactive = is_gamma ? parts.core : parts.virt;
  Alternatives result;
  for (const auto &sp : registered_pieces(
           ibr, common.type().intersection(inactive), common.qns())) {
    const auto d = idxfac.make(projected_on(ibr, sp, bra));
    result.push_back(
        {projection_relation(ibr, bra, d, bra_identity_variance,
                             opposite(bra_identity_variance)),
         make_identity(d, ket, bra_identity_variance, ket_identity_variance)});
    append_binding_deltas(result.back(), /*of_identity=*/true);
  }
  if (const auto active = common.type().intersection(parts.active)) {
    const auto &sp = ibr.retrieve_space(active, common.qns());
    const auto b = idxfac.make(sp);
    const auto k = idxfac.make(sp);
    result.push_back(
        {projection_relation(ibr, bra, b, bra_variance, opposite(bra_variance)),
         make_density(b, k),
         projection_relation(ibr, k, ket, opposite(ket_variance),
                             ket_variance)});
    append_binding_deltas(result.back(), /*of_identity=*/false);
  }
  return result;
}

/// @return the projections of @p nop in which every op is active or, unless
/// @p full, pure core or pure virtual; each is the projected NormalOperator
/// preceded by the δs binding projected indices to the original ones
template <Statistics S>
Alternatives split_survivors(const IndexBasisRegistry &ibr,
                             IndexFactory &idxfac, const NormalOperator<S> &nop,
                             bool full) {
  // the projections so far: their ops and the δs they need
  container::svector<
      std::pair<container::svector<Op<S>>, container::svector<ExprPtr>>>
      partials(1);
  for (const auto &op : nop) {
    const Index &idx = op.index();
    const auto type = idx.space().type();
    const auto qns = idx.space().qns();
    const auto parts = space_parts(ibr, qns);
    container::svector<IndexSpace::Type> allowed{parts.active};
    if (!full) allowed.insert(allowed.end(), {parts.core, parts.virt});
    const bool keep = std::any_of(allowed.begin(), allowed.end(),
                                  [&](auto t) { return t.includes(type); });
    container::svector<IndexSpace> targets;
    if (!keep)
      for (const auto &t : allowed)
        for (const auto &sp : registered_pieces(ibr, type.intersection(t), qns))
          targets.push_back(sp);
    decltype(partials) next;
    for (const auto &[ops, deltas] : partials) {
      if (keep) {
        next.emplace_back(ops, deltas).first.push_back(op);
        continue;
      }
      for (const auto &sp : targets) {
        const auto j = idxfac.make(projected_on(ibr, sp, idx));
        auto &[ops2, deltas2] = next.emplace_back(ops, deltas);
        ops2.emplace_back(j, op.action(), op.variance());
        const SlotVariance variance = op.variance();
        deltas2.push_back(
            op.action() == Action::Create
                ? projection_relation(ibr, j, idx, opposite(variance), variance)
                : projection_relation(ibr, idx, j, variance,
                                      opposite(variance)));
      }
    }
    partials = std::move(next);
  }
  Alternatives result;
  for (auto &[ops, deltas] : partials) {
    deltas.push_back(ex<NormalOperator<S>>(make_nop<S>(ops)));
    result.push_back(std::move(deltas));
  }
  return result;
}

/// rewrites the product of @p prefactor and @p contractions so that every γ
/// and η index is active and every surviving op index is active or, unless
/// @p full, pure core or pure virtual
/// @param prefactor the factors of the input other than its operators
/// @param contractions a term of the standard theorem's result for those
/// operators
/// @return the rewritten term as a list of Products
template <Statistics S>
container::svector<std::shared_ptr<Product>> split_mixed_spaces(
    const ExprPtr &prefactor, const ExprPtr &contractions,
    const IndexBasisRegistry &ibr, bool full) {
  const auto product = std::static_pointer_cast<Product>(
      ex<Product>(ExprPtrList{prefactor, contractions})
          ->clone()
          .as_shared_ptr());
  // the factors of the prefactor come first
  const std::size_t num_input_factors =
      ex<Product>(ExprPtrList{prefactor})->as<Product>().factors().size();
  auto idxfac = fresh_index_factory(*product);
  auto is_density = [](const ExprPtr &f) {
    if (!f->is<Tensor>()) return false;
    const auto &t = f->as<Tensor>();
    return (t.label() == density::rdm_label() ||
            t.label() == density::hole_rdm_label()) &&
           t.bra_rank() == 1 && t.ket_rank() == 1;
  };
  // the variances that the operators of each γ/η of the contractions are
  // taken to have where their contraction is an identity (see
  // WickTheorem::deduced_variance()), and the δs of the contractions that
  // bind the index of such an operator to its projection, which are split
  // with the γ/η (see split_density()); a γ, η or δ of the input is not the
  // value of a contraction
  const auto &factors = product->factors();
  auto is_kronecker_with = [&factors](std::size_t j, const Index &idx) {
    if (!factors[j]->is<Tensor>()) return false;
    const auto &t = factors[j]->as<Tensor>();
    return t.label() == reserved::kronecker_label() &&
           (t.bra()[0] == idx || t.ket()[0] == idx);
  };
  struct IdentityVariances {
    SlotVariance bra, ket;
    container::svector<ExprPtr> binding_deltas;
  };
  container::map<std::size_t, IdentityVariances> identity_variances;
  container::set<std::size_t> bound;
  for (std::size_t i = 0; i != factors.size(); ++i) {
    if (!is_density(factors[i])) continue;
    const auto &t = factors[i]->as<Tensor>();
    const SlotVariances variances = t.slot_variances();
    IdentityVariances identity{variances.bra[0], variances.ket[0], {}};
    auto deduce = [&](const Index &idx, SlotVariance &variance,
                      SlotVariance partner) {
      const SlotVariance deduced = deduced_variance(variance, partner, idx);
      if (i < num_input_factors || deduced == variance) return;
      container::svector<std::size_t> deltas;
      for (std::size_t j = num_input_factors; j != factors.size(); ++j) {
        if (bound.contains(j) || !is_kronecker_with(j, idx)) continue;
        deltas.push_back(j);
      }
      variance = deduced;
      for (const auto j : deltas) {
        bound.insert(j);
        identity.binding_deltas.push_back(factors[j]);
      }
    };
    deduce(t.bra()[0], identity.bra, variances.ket[0]);
    deduce(t.ket()[0], identity.ket, variances.bra[0]);
    identity_variances.emplace(i, std::move(identity));
  }
  container::svector<std::shared_ptr<Product>> partials{
      std::make_shared<Product>(product->scalar(), ExprPtrList{})};
  for (std::size_t i = 0; i != factors.size(); ++i) {
    if (bound.contains(i)) continue;
    const auto &f = factors[i];
    std::optional<Alternatives> alternatives;
    if (is_density(f)) {
      const auto &t = f->as<Tensor>();
      const auto &identity = identity_variances.at(i);
      alternatives = split_density(
          ibr, idxfac, t.bra()[0], t.ket()[0], t.slot_variances().bra[0],
          t.slot_variances().ket[0], identity.bra, identity.ket,
          t.label() == density::rdm_label(), identity.binding_deltas);
    } else if (f->is<NormalOperator<S>>()) {
      alternatives =
          split_survivors<S>(ibr, idxfac, f->as<NormalOperator<S>>(), full);
    }
    if (!alternatives) {
      for (auto &p : partials) p->append(1, f);
      continue;
    }
    decltype(partials) next;
    for (const auto &p : partials)
      for (const auto &alt : *alternatives) {
        auto q = std::static_pointer_cast<Product>(p->clone().as_shared_ptr());
        for (const auto &x : alt) q->append(1, x);
        next.push_back(std::move(q));
      }
    partials = std::move(next);
  }
  return partials;
}

/// adds to @p prov every index bound to an index already in @p prov by a
/// chain of Kronecker deltas of @p product or of overlaps that bind a basis
/// instance to its projection on the own basis of a subspace (see
/// projected_on()); the latter are followed from the instance to the
/// projection only, the direction in which the theorem makes them
void extend_provenance(const Product &product, const IndexBasisRegistry &ibr,
                       OpProvenance &prov) {
  bool extended;
  do {
    extended = false;
    for (const auto &f : product.factors()) {
      if (!f->is<Tensor>()) continue;
      const auto &t = f->as<Tensor>();
      const bool is_delta = t.label() == reserved::kronecker_label();
      if (!is_delta && t.label() != reserved::overlap_label()) continue;
      const Index &b = t.bra()[0], &k = t.ket()[0];
      if (!is_delta && !ibr.is_projection_on_own_basis(b.basis(), k.basis()))
        continue;
      auto extend = [&](const Index &from, const Index &to) {
        if (!is_delta && !from.basis().has_basis_instance()) return;
        const auto from_it = prov.find(from);
        if (from_it == prov.end() || prov.contains(to)) return;
        prov.emplace(to, from_it->second);
        extended = true;
      };
      extend(b, k);
      extend(k, b);
    }
  } while (extended);
}

/// @return whether @p term realizes every `opts.nop_connections` pair and no
/// `opts.nop_avoided_connections` pair; a γ, η, κ, δ or overlap, i.e. a factor
/// the theorem produces, connects the input operators of all its indices;
/// other tensors, e.g. coefficients, connect nothing
bool satisfies_connectivity(const Product &term, const OpProvenance &prov,
                            const ExtendedWickOptions &opts) {
  if (opts.nop_connections.empty() && opts.nop_avoided_connections.empty())
    return true;
  using Edge = std::pair<std::size_t, std::size_t>;
  const auto edge = [](std::size_t a, std::size_t b) {
    return Edge{std::min(a, b), std::max(a, b)};
  };
  const container::set<std::wstring> connecting{
      density::rdm_label(), density::hole_rdm_label(),
      density::cumulant_label(), reserved::kronecker_label(),
      reserved::overlap_label()};
  container::set<Edge> edges;
  for (const auto &f : term.factors()) {
    if (!f->is<Tensor>() ||
        !connecting.contains(std::wstring(f->as<Tensor>().label())))
      continue;
    container::svector<std::size_t> ords;
    for (const auto &idx : f->as<Tensor>().const_braket())
      if (const auto it = prov.find(idx); it != prov.end())
        ords.push_back(it->second);
    for (std::size_t i = 0; i != ords.size(); ++i)
      for (std::size_t j = i + 1; j != ords.size(); ++j)
        if (ords[i] != ords[j]) edges.insert(edge(ords[i], ords[j]));
  }
  for (const auto &[a, b] : opts.nop_connections)
    if (!edges.contains(edge(a, b))) return false;
  for (const auto &[a, b] : opts.nop_avoided_connections)
    if (edges.contains(edge(a, b))) return false;
  return true;
}

/// @return @p expr with every δ over an index summed within its term applied
template <Statistics S>
ExprPtr apply_dummy_deltas(const ExprPtr &expr) {
  auto result = std::make_shared<Sum>();
  const auto terms = expr->is<Sum>() ? expr : ex<Sum>(ExprPtrList{expr});
  for (const auto &term : *terms) {
    if (!term->is<Product>()) {
      result->append(term);
      continue;
    }
    // the term's own index counts tell its dummies from its externals
    ExprPtr reduced = term->clone();
    WickTheorem<S> reducer{reduced};
    reducer.reduce(reduced);
    if (!reduced->is<Product>()) continue;  // vanished
    // an applied δ is left as a factor of 1; append() folds it into the scalar
    const auto &product = reduced->as<Product>();
    ExprPtr folded = std::make_shared<Product>(product.scalar(), ExprPtrList{});
    for (const auto &f : product) folded->as<Product>().append(1, f);
    result->append(canonicalize(folded));
  }
  return result;
}

/// rewrites every 1-body η of @p expr, a Sum, as the identity between its
/// indices (see make_identity) minus γ; a multi-body η (an input tensor, since
/// the theorem only produces 1-body ones) is kept
void rewrite_eta(ExprPtr &expr) {
  expr->visit(
      [](ExprPtr &e) {
        if (e->is<Tensor>() &&
            e->as<Tensor>().label() == density::hole_rdm_label() &&
            e->as<Tensor>().rank() == 1) {
          const auto &t = e->as<Tensor>();
          const Index &b = t.bra()[0], &k = t.ket()[0];
          const SlotVariance bv = t.slot_variances().bra[0];
          const SlotVariance kv = t.slot_variances().ket[0];
          e = make_identity(b, k, bv, kv) - density::make_rdm(b, k, bv, kv);
        }
      },
      /*atoms_only=*/true);
  expand(expr);
}

}  // namespace

template <Statistics S>
ExprPtr cumulant_expand(const ExprPtr &wick_output,
                        const OpProvenance &provenance,
                        const ExtendedWickOptions &opts) {
  if (!wick_output || wick_output->is<Constant>())
    return wick_output ? wick_output : ex<Constant>(0);

  const std::size_t max_rank =
      opts.max_cumulant_rank.value_or(static_cast<std::size_t>(-1));
  auto result = std::make_shared<Sum>();

  auto expand_term = [&](const ExprPtr &term) {
    const auto product =
        term->is<Product>()
            ? std::static_pointer_cast<Product>(term->clone().as_shared_ptr())
            : std::make_shared<Product>(ExprPtrList{term->clone()});
    const auto &factors = product->factors();
    const auto nop_it = std::find_if(
        factors.begin(), factors.end(),
        [](const ExprPtr &f) { return f->is<NormalOperator<S>>(); });
    if (nop_it == factors.end()) {
      if (satisfies_connectivity(*product, provenance, opts))
        result->append(product);
      return;
    }
    const auto &survivors = (*nop_it)->template as<NormalOperator<S>>();

    for_each_block_assignment<S>(
        survivors, provenance, max_rank, opts.full_contractions,
        [&](int sign, const Blocks &blocks,
            const container::svector<std::size_t> &remainder) {
          auto summand = std::make_shared<Product>(
              product->scalar() * sign *
                  detail::term_weight<S>(survivors, blocks),
              ExprPtrList{});
          for (auto it = factors.begin(); it != factors.end(); ++it)
            if (it != nop_it) summand->append(1, *it);
          for (const auto &b : blocks)
            summand->append(1, detail::block_value<S>(subset(survivors, b)));
          if (!remainder.empty())
            summand->append(
                1, ex<NormalOperator<S>>(subset(survivors, remainder)));
          if (!satisfies_connectivity(*summand, provenance, opts)) return;
          result->append(summand);
        });
  };

  if (wick_output->is<Sum>()) {
    for (const auto &term : *wick_output) expand_term(term);
  } else {
    expand_term(wick_output);
  }
  ExprPtr out = result;
  simplify(out);
  if (out->is<Sum>() && out->as<Sum>().empty()) return ex<Constant>(0);
  return out;
}

template ExprPtr cumulant_expand<Statistics::FermiDirac>(
    const ExprPtr &, const OpProvenance &, const ExtendedWickOptions &);

template <Statistics S>
ExprPtr extended_wick(ExprPtr input, const ExtendedWickOptions &opts,
                      WickTheorem<S> &stats_sink) {
  const auto &ctx = get_default_context(S);
  SEQUANT_ASSERT(ctx.vacuum() == Vacuum::MultiProduct);
  const auto &ibr = *ctx.index_basis_registry();

  // provenance is per input term
  auto per_term = [&](ExprPtr term) -> ExprPtr {
    // an input δ or overlap identifies indices rather than connects
    // operators, so the ones over summed indices are applied first, which
    // may leave an index shared by two operators; one that survives carries
    // the indices of at most one operator, so it connects none
    if (term->is<Product>() &&
        std::any_of(
            term->as<Product>().begin(), term->as<Product>().end(),
            [](const ExprPtr &f) {
              return f->is<Tensor>() &&
                     (f->as<Tensor>().label() == reserved::kronecker_label() ||
                      f->as<Tensor>().label() == reserved::overlap_label());
            })) {
      const ExprPtr resolved = apply_dummy_deltas<S>(term);
      if (resolved->as<Sum>().empty()) return ex<Constant>(0);
      SEQUANT_ASSERT(resolved->as<Sum>().size() == 1);
      term = resolved->as<Sum>().summand(0);
    }
    if (term->is<NormalOperator<S>>()) term = ex<Product>(ExprPtrList{term});
    // canonicalize first, so that the provenance sees the final indices
    if (term->is<Product>()) {
      [[maybe_unused]] auto bp = term->rapid_canonicalize();
      SEQUANT_ASSERT(bp == nullptr);
    }
    // the operators' equivalences are those of the term itself, in which an
    // index shared by two operators is a dummy; renaming it below leaves
    // every op at its ordinal
    std::optional<typename WickTheorem<S>::TopologicalPartitions> partitions;
    if (opts.use_topology && term->is<Product>()) {
      // the context's named indices are external even if they appear twice
      const auto &copts = ctx.canonicalization_options();
      partitions = WickTheorem<S>::analyze_topology(
          term->as<Product>(),
          copts && copts->named_indices ? &*copts->named_indices : nullptr);
      // pruning by its topology would not preserve that the term is zero by
      // symmetry
      if (partitions->zero) return ex<Constant>(0);
    }
    // a summed index shared by two operators is two indices bound by a δ,
    // which multiplies the result so that it does not count as a connection
    const auto shared_deltas = separate_shared_indices<S>(*term);
    const auto provenance = make_provenance<S>(*term);

    // WickTheorem sees only the operators, so every index is external to it
    // and none is renamed; the c-number factors multiply its result. reduce
    // keeps every input index too, so every projected index stays δ-bound to
    // an input op index; apply_dummy_deltas applies the δs over true dummies
    auto nopseq = std::make_shared<NormalOperatorSequence<S>>();
    ExprPtr prefactor = ex<Constant>(1);
    // a fixed index depends on its protoindices, which are fixed too
    container::set<Index> fixed_indices;
    auto fix = [&fixed_indices](const Index &idx) {
      fixed_indices.insert(idx);
      fixed_indices.insert(idx.proto_indices().begin(),
                           idx.proto_indices().end());
    };
    for (const auto &[idx, ord] : provenance) fix(idx);
    if (term->is<NormalOperatorSequence<S>>()) {
      *nopseq = term->as<NormalOperatorSequence<S>>();
    } else if (term->is<Product>()) {
      prefactor = ex<Constant>(term->as<Product>().scalar());
      for (const auto &f : term->as<Product>()) {
        if (f->is<NormalOperator<S>>()) {
          nopseq->push_back(f->as<NormalOperator<S>>());
          continue;
        }
        prefactor = prefactor * f;
        if (f->is<Tensor>())
          for (const auto &idx : f->as<Tensor>().const_braketaux()) fix(idx);
        // the operators of the other statistics multiply the result too
        using OtherNormalOperator =
            NormalOperator<S == Statistics::FermiDirac
                               ? Statistics::BoseEinstein
                               : Statistics::FermiDirac>;
        if (f->is<OtherNormalOperator>())
          for (const auto &op : f->as<OtherNormalOperator>()) fix(op.index());
      }
    }
    if (nopseq->empty()) return term;
    for (const auto &pairs :
         {opts.nop_connections, opts.nop_avoided_connections})
      for (const auto &[a, b] : pairs)
        if (std::max(a, b) >= nopseq->size())
          throw Exception("WickTheorem::compute: connection ordinal " +
                          std::to_string(std::max(a, b)) + " exceeds the " +
                          std::to_string(nopseq->size()) +
                          " input operators of a term");

    WickTheorem<S> wick{nopseq};
    wick.full_contractions(false).use_topology(opts.use_topology);
    // the engine rejects a pair contraction between an avoided pair as soon
    // as it is attempted; cumulant_expand still filters the rest (a cumulant
    // block can connect an avoided pair too)
    if (!opts.nop_avoided_connections.empty())
      wick.set_nop_avoided_connections(opts.nop_avoided_connections);
    if (partitions && !partitions->nop_partitions.empty())
      wick.set_nop_partitions(partitions->nop_partitions);
    if (partitions && !partitions->op_partitions.empty())
      wick.set_op_partitions(partitions->op_partitions);
    const ExprPtr raw = wick.compute_contractions(
        /*count_only=*/false, /*skip_input_canonicalization=*/false);
    stats_sink.stats() += wick.stats();

    auto result = std::make_shared<Sum>();
    auto process = [&](const ExprPtr &t) {
      // the operator and coefficient indices are external to the reductions
      // below and to the simplification inside cumulant_expand; only the
      // final apply_dummy_deltas and simplify merge the dummies
      const auto scope =
          set_scoped_modified_default_context([&fixed_indices](Context &ctx) {
            ctx.set(ctx.canonicalization_options()
                        .value_or(CanonicalizeOptions{})
                        .copy_and_set(fixed_indices));
          });
      for (const auto &p :
           split_mixed_spaces<S>(prefactor, t, ibr, opts.full_contractions)) {
        ExprPtr reduced = p;
        WickTheorem<S> reducer{reduced};
        reducer.reduce(reduced);
        if (!reduced->is<Product>()) continue;  // vanished
        OpProvenance prov = provenance;
        extend_provenance(reduced->as<Product>(), ibr, prov);
        ExprPtr expanded = cumulant_expand<S>(reduced, prov, opts);
        for (const auto &d : shared_deltas) expanded = expanded * d;
        expand(expanded);
        result->append(expanded);
      }
    };
    if (raw->is<Sum>()) {
      for (const auto &t : *raw) process(t);
    } else if (raw->is<Constant>()) {
      ExprPtr value = prefactor * raw;
      for (const auto &d : shared_deltas) value = value * d;
      result->append(value);
    } else {
      process(raw);
    }
    return result;
  };

  input = input->clone();
  expand(input);
  auto result = std::make_shared<Sum>();
  if (input->is<Sum>()) {
    for (const auto &t : *input) result->append(per_term(t));
  } else {
    result->append(per_term(input));
  }
  ExprPtr out = result;
  if (opts.eta_as_delta_minus_gamma) rewrite_eta(out);
  out = apply_dummy_deltas<S>(out);
  simplify(out);
  if (out->is<Sum>() && out->as<Sum>().empty()) return ex<Constant>(0);
  return out;
}

template ExprPtr extended_wick<Statistics::FermiDirac>(
    ExprPtr, const ExtendedWickOptions &,
    WickTheorem<Statistics::FermiDirac> &);

}  // namespace sequant::detail

namespace sequant {

void pin_symmetrizer_bases(ExprPtr &expr) {
  if (!expr) return;
  // the indices in the slots of the (anti)symmetrizers of a product, each
  // with the type of its slot
  auto symmetrizer_indices = [](const Product &product) {
    container::map<Index, SlotType> result;
    for (const ExprPtr &factor : product.factors()) {
      if (!factor->is<Tensor>()) continue;
      const auto &tensor = factor->as<Tensor>();
      if (!reserved::is_symmetrizer_label(tensor.label())) continue;
      for (const IndexSlot slot : tensor.slots())
        if (slot.index().nonnull()) result.emplace(slot.index(), slot.type());
    }
    return result;
  };
  // calls f on every term of expr: the summands of its (nested) Sums
  auto for_each_term = [](const ExprPtr &e, auto &&f) {
    auto impl = [&f](auto &&self, const ExprPtr &x) -> void {
      if (x->is<Sum>())
        for (const ExprPtr &summand : x->as<Sum>().summands())
          self(self, summand);
      else
        f(x);
    };
    impl(impl, e);
  };

  // what the terms say about the indices of a space that the
  // (anti)symmetrizers hold
  struct Pin {
    // the basis instance of those that have one
    std::optional<IndexBasis> basis;
    // the variance of the slots that those are summed with, for the ones in
    // bra, ket and aux slots of the (anti)symmetrizers
    std::array<CommonSlotVariance, 3> variance;
    // whether one has no basis instance
    bool have_unpinned = false;

    CommonSlotVariance &variance_for(SlotType type) {
      return variance[type == SlotType::Bra   ? 0
                      : type == SlotType::Ket ? 1
                                              : 2];
    }
    SlotVariance variance_of(SlotType type) const {
      return variance[type == SlotType::Bra   ? 0
                      : type == SlotType::Ket ? 1
                                              : 2]
          .get();
    }
  };
  container::map<IndexSpace, Pin> pins;
  auto clash = [](const Index &idx) {
    return Exception(
        "pin_symmetrizer_bases: the indices in the slots of the "
        "(anti)symmetrizers are in more than one basis of a space, e.g. " +
        toUtf8(idx.full_label()));
  };
  for_each_term(expr, [&](const ExprPtr &term) {
    if (!term->is<Product>()) return;
    const auto &product = term->as<Product>();
    const auto held = symmetrizer_indices(product);
    if (held.empty()) return;
    for (const auto &[idx, type] : held) {
      Pin &pin = pins[idx.space()];
      if (!idx.basis().has_basis_instance()) {
        pin.have_unpinned = true;
        continue;
      }
      if (pin.basis && *pin.basis != idx.basis()) throw clash(idx);
      pin.basis = idx.basis();
    }
    for (const ExprPtr &factor : product.factors()) {
      if (!factor->is<AbstractTensor>()) continue;
      const auto &tensor = factor->as<AbstractTensor>();
      if (reserved::is_symmetrizer_label(tensor._label())) continue;
      for (const IndexSlot slot : tensor._slots()) {
        const auto it = held.find(slot.index());
        if (it != held.end() && slot.index().basis().has_basis_instance())
          pins[slot.index().space()]
              .variance_for(it->second)
              .add(slot.variance());
      }
      // a contraction that gave the operator of such an index a variance
      // (see detail::deduced_variance()) and is not an identity, e.g. for
      // the protoindices of its two indices, left the index without a basis
      // instance in an overlap with the index of its partner: the basis of
      // that one is the basis it is pinned to
      if (tensor._label() != reserved::overlap_label() ||
          tensor._bra_rank() != 1 || tensor._ket_rank() != 1)
        continue;
      const SlotVariances variances = tensor._slot_variances();
      const Index bra = tensor._bra()[0], ket = tensor._ket()[0];
      auto pinned_by = [&](const Index &idx, SlotVariance variance,
                           const Index &partner) {
        const auto it = held.find(idx);
        if (it == held.end() || idx.basis().has_basis_instance() ||
            variance == SlotVariance::Unspecified ||
            !partner.basis().has_basis_instance() ||
            partner.space() != idx.space())
          return;
        Pin &pin = pins[idx.space()];
        if (pin.basis && *pin.basis != partner.basis()) throw clash(idx);
        pin.basis = partner.basis();
        pin.variance_for(it->second).add(variance);
      };
      pinned_by(bra, variances.bra[0], ket);
      pinned_by(ket, variances.ket[0], bra);
    }
  });
  for (const auto &[space, pin] : pins)
    for (const auto &variance : pin.variance)
      if (variance.differ())
        throw Exception(
            "pin_symmetrizer_bases: the slots summed with the indices of the "
            "(anti)symmetrizers in one basis differ in variance");
  if (ranges::none_of(pins, [](const auto &space_pin) {
        return space_pin.second.have_unpinned && space_pin.second.basis;
      }))
    return;

  // @return the term with its unpinned indices pinned, or the term itself
  auto pinned_term = [&](const ExprPtr &term) -> ExprPtr {
    if (!term->is<Product>()) return term;
    const auto held = symmetrizer_indices(term->as<Product>());
    container::map<Index, Index> replacements;
    // the variance that the slots summed with a new index take
    container::map<Index, SlotVariance> variances;
    auto idxfac = detail::fresh_index_factory(*term);
    for (const auto &[idx, type] : held) {
      const Pin &pin = pins.at(idx.space());
      if (idx.basis().has_basis_instance() || !pin.basis) continue;
      // an index with protoindices is made from one like it in the basis
      replacements.emplace(
          idx, idx.has_proto_indices()
                   ? idxfac.make(Index(*pin.basis, 1, idx.proto_indices(),
                                       idx.symmetric_proto_indices()))
                   : idxfac.make(*pin.basis));
    }
    if (replacements.empty()) return term;
    // a protoindex of an image may be replaced too
    const auto rules = replace_proto_indices_of_images(replacements);
    for (const auto &[idx, type] : held) {
      const auto it = rules.find(idx);
      if (it != rules.end())
        variances.emplace(it->second, pins.at(idx.space()).variance_of(type));
    }
    // the factors may be shared with other terms and with the input
    ExprPtr result = term->clone();
    for (ExprPtr &factor : result->as<Product>()) {
      if (!factor->is<AbstractTensor>()) continue;
      auto &tensor = factor->as<AbstractTensor>();
      tensor._transform_indices(rules);
      if (reserved::is_symmetrizer_label(tensor._label()) ||
          !factor->is<Tensor>())
        continue;
      // collected first: setting a variance invalidates the view of slots
      struct Mark {
        SlotType type;
        std::size_t ordinal;
        SlotVariance variance;
      };
      container::svector<Mark> marks;
      for (const IndexSlot slot : tensor._slots()) {
        if (slot.variance() != SlotVariance::Unspecified) continue;
        const auto it = variances.find(slot.index());
        if (it != variances.end() && it->second != SlotVariance::Unspecified)
          marks.push_back({slot.type(), slot.ordinal(), it->second});
      }
      for (const Mark &mark : marks)
        factor->as<Tensor>().set_slot_variance(mark.type, mark.ordinal,
                                               mark.variance);
    }
    return result;
  };
  auto pinned = [&pinned_term](auto &&self, const ExprPtr &e) -> ExprPtr {
    if (!e->is<Sum>()) return pinned_term(e);
    container::svector<ExprPtr> summands;
    bool changed = false;
    for (const ExprPtr &summand : e->as<Sum>().summands()) {
      summands.push_back(self(self, summand));
      changed |= summands.back().get() != summand.get();
    }
    return changed ? ex<Sum>(summands.begin(), summands.end()) : e;
  };
  expr = pinned(pinned, expr);
}

}  // namespace sequant
