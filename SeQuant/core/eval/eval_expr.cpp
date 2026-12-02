#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/complex.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/eval/eval_expr.hpp>
#include <SeQuant/core/eval/eval_node.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/expressions/complex.hpp>
#include <SeQuant/core/hash.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/io/serialization/serialization.hpp>
#include <SeQuant/core/options.hpp>
#include <SeQuant/core/tensor_canonicalizer.hpp>
#include <SeQuant/core/tensor_network.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/expr.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/string.hpp>
#include <SeQuant/external/bliss/graph.hh>

#include <range/v3/algorithm/all_of.hpp>
#include <range/v3/algorithm/any_of.hpp>
#include <range/v3/algorithm/contains.hpp>
#include <range/v3/algorithm/equal.hpp>
#include <range/v3/algorithm/find.hpp>
#include <range/v3/functional/not_fn.hpp>
#include <range/v3/range/operations.hpp>
#include <range/v3/view/filter.hpp>
#include <range/v3/view/join.hpp>
#include <range/v3/view/move.hpp>
#include <range/v3/view/transform.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <iterator>
#include <optional>
#include <ranges>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

namespace sequant {

using EvalExprNode = FullBinaryNode<EvalExpr>;

namespace {

size_t hash_terminal_tensor(Tensor const&) noexcept;

bool is_tot(Tensor const& t) noexcept {
  return ranges::any_of(t.const_indices(), &Index::has_proto_indices);
}

// Slot-derived metadata -- an intermediate's bra/ket partition, which fixes
// its result-column grouping -- must be computed on the unfolded spelling;
// see sequant::value_oriented (core/expressions/tensor.hpp).

}  // namespace

namespace detail {
inline constexpr std::wstring_view label_tensor{L"I"};
inline constexpr std::wstring_view label_scalar{L"Z"};

template <std::ranges::range Bra, std::ranges::range Ket,
          std::ranges::range Aux>
ExprPtr make_tensor(const BinarizationOptions& opts, bra<Bra> b, ket<Ket> k,
                    aux<Aux> a, const TensorSymmetries& syms) {
  // This function is creating intermediate tensors, which don't come with
  // an externally provided "correct"/canonical order of its indices.
  // Hence, we are free to define our own canonical order, which we
  // conveniently set to the indices being sorted in each group. (The order
  // the value is laid out in is the node's canonical indices; a network that
  // has the node as a factor reads it off factor_in_canonical_layout.)
  if (opts.merge_indices) {
    using std::ranges::begin;
    using std::ranges::end;

    Index::index_vector indices;
    indices.insert(indices.end(), begin(b), end(b));
    indices.insert(indices.end(), begin(k), end(k));
    indices.insert(indices.end(), begin(a), end(a));

    std::ranges::sort(indices);
    return ex<Tensor>(label_tensor, bra(), ket(), aux(std::move(indices)),
                      syms);
  } else {
    std::ranges::sort(b);
    std::ranges::sort(k);
    std::ranges::sort(a);

    return ex<Tensor>(label_tensor, std::move(b), std::move(k), std::move(a),
                      syms);
  }
}

template <std::ranges::range Bra, std::ranges::range Ket,
          std::ranges::range Aux>
ExprPtr make_tensor_wo_symmetries(const BinarizationOptions& opts, bra<Bra>&& b,
                                  ket<Ket>&& k, aux<Aux>&& a) {
  return make_tensor<Bra, Ket, Aux>(
      opts, b, k, a,
      TensorSymmetries{.perm = Symmetry::Nonsymm,
                       .braket = BraKetSymmetry::Nonsymm,
                       .column = ColumnSymmetry::Nonsymm});
}

ExprPtr make_tensor(Tensor const& t, bool with_symm,
                    const BinarizationOptions& opts) {
  // carrying the symmetries means carrying the traits: the intermediate's
  // field-dependent symmetries are derived from them and its own slots
  const TensorSymmetries syms =
      with_symm ? t.symmetries()
                : TensorSymmetries{.perm = Symmetry::Nonsymm,
                                   .braket = BraKetSymmetry::Nonsymm,
                                   .column = ColumnSymmetry::Nonsymm};

  return make_tensor(opts, bra(t.bra()), ket(t.ket()), aux(t.aux()), syms);
}

ExprPtr make_variable() { return ex<Variable>(label_scalar); }

}  // namespace detail

std::string EvalExpr::indices_annot() const noexcept {
  using ranges::views::filter;
  using ranges::views::join;
  using ranges::views::transform;

  if (!is_tensor()) return {};
  auto outer = csv_labels(canon_indices_  //
                          | filter(ranges::not_fn(&Index::has_proto_indices)));

  auto inner = csv_labels(canon_indices_  //
                          | filter(&Index::has_proto_indices));

  return outer + (inner.empty() ? "" : (";" + inner));
}

std::size_t EvalExpr::layout_fingerprint() const noexcept {
  if (layout_fingerprint_) return *layout_fingerprint_;
  // A Kramers-folded leaf's slot holds the FOLDED (up-row) spelling, i.e.
  // expr(), while canon_indices() keeps the as-written flavors (see the ctor):
  // fingerprint the layout the slot carries, so the down-first leaf shares
  // its up-first partner's slot (the flavor difference rides the transform).
  if (kramers_folded_) {
    index_vector folded = identity_indices();
    if (const auto isr = get_default_context().index_basis_registry())
      kramers_flip(folded, *isr);
    layout_fingerprint_ = layout_fingerprint_of(folded);
  } else {
    layout_fingerprint_ = layout_fingerprint_of(identity_indices());
  }
  return *layout_fingerprint_;
}

std::size_t EvalExpr::layout_fingerprint_of(
    index_vector const& modes) noexcept {
  container::map<Index, std::size_t> ids;
  auto id_of = [&ids](Index const& ix) {
    return ids.try_emplace(ix, ids.size()).first->second;
  };
  std::size_t fp = 0;
  // Walk the modes in the order the _result_ carries them, which is the order
  // indices_annot() builds: the proto-free (outer) indices in canonical order,
  // then the proto-carrying (inner) ones. Using the raw canon_indices() order
  // instead would separate nodes whose two groups interleave differently while
  // laying their modes out identically, and needlessly cost cache sharing.
  auto walk = [&](bool proto) {
    for (auto const& ix : modes) {
      if (ix.has_proto_indices() != proto) continue;
      hash::combine(fp, static_cast<std::int64_t>(ix.space().attr()));
      hash::combine(fp, id_of(ix));
      hash::combine(fp, ix.proto_indices().size());
      for (auto const& p : ix.proto_indices()) hash::combine(fp, id_of(p));
    }
  };
  walk(false);
  walk(true);
  return fp;
}

EvalExpr::index_vector const& EvalExpr::canon_indices() const noexcept {
  return canon_indices_;
}

void EvalExpr::set_identity_indices(index_vector ixs) {
  identity_indices_ = std::move(ixs);
  layout_fingerprint_.reset();
  refresh_identity_tensor();
}

void EvalExpr::refresh_identity_tensor() {
  identity_tensor_.reset();
  if (identity_indices_.empty() || !expr_ || !expr_->is<Tensor>()) return;
  SEQUANT_ASSERT(identity_indices_.size() == canon_indices_.size());
  // the erased spelling of the result tensor (graph-less nodes -- Sum roots,
  // scalar * tensor -- are compared by block on it, see
  // TreeNodeEqualityComparator)
  container::map<Index, Index> repl;
  for (std::size_t k = 0; k < canon_indices_.size(); ++k)
    if (canon_indices_[k] != identity_indices_[k])
      repl.emplace(canon_indices_[k], identity_indices_[k]);
  if (repl.empty()) return;
  Tensor t = expr_->as<Tensor>();
  t.transform_indices(repl);
  identity_tensor_ = std::move(t);
}

namespace {
/// maps a folded leaf's canonical indices back to the as-written flavors
/// (the Kramers flip is an involution; ordinals and order are kept)
void kramers_flip_indices_as_written(EvalExpr::index_vector& ixs) {
  if (const auto isr = get_default_context().index_basis_registry())
    kramers_flip(ixs, *isr);
}

/// the eval-leaf Kramers fold is an explicit context opt-in (see
/// CanonicalizeOptions::fold_kramers_eval_leaves)
bool fold_kramers_leaf() {
  return CanonicalizeOptions::default_options().fold_kramers_eval_leaves ==
         CanonicalizeOptions::FoldKramersEvalLeaves::Yes;
}

/// Decodes a leaf tensor's core states into its retrieval transform,
/// respelling @p t as the array a leaf provider serves.
///
/// Three cases, exhaustive over the two states (see the state table in
/// expressions/tensor.hpp):
///   - adjointed (`⁺`): `t⁺{q;p} = conj t{p;q}`, so the array is the bare
///     `t`; Tensor::adjoint() exchanges the bundles back and clears the
///     state, and the transform is `{conj, braket_swap}`. A kept `⁺` is
///     NonHermitian, so the normalization consumes no sign;
///   - K-conjugated (`꙳`) over a real basis: the elementwise conjugate of the
///     same array with the slots in place, so the array is the bare `t` and
///     the transform is `{conj}` over the identity layout;
///   - K-conjugated over a complex basis: the matrix of another operator, an
///     array of its own. The state stays on the stored spelling and
///     hash_terminal_tensor keys it apart from the bare leaf.
/// `t⁺꙳` over a complex basis composes the first with the third: the array is
/// `t꙳` and the transform is `{conj, braket_swap}`.
CanonTransform decode_leaf_states(Tensor& t) {
  CanonTransform tr{};
  if (t.adjointed()) {
    const auto sign = t.adjoint();
    SEQUANT_ENFORCE(sign == 1, "a stored adjointed leaf consumes no sign");
    SEQUANT_ASSERT(!t.adjointed());
    tr = compose(tr, {.conj = true, .braket_swap = true});
  }
  if (t.kconjugated() && t.base_field() == Field::Real) {
    const auto sign = t.set_states(false, false);
    SEQUANT_ENFORCE(sign == 1, "a stored K-conjugated leaf consumes no sign");
    tr = compose(tr, {.conj = true});
  }
  return tr;
}

struct LeafNormalization {
  CanonTransform transform;    ///< maps the stored spelling to the as-written
  bool kramers_fired = false;  ///< the Kramers fold respelled the leaf
};

/// Respells a leaf tensor IN PLACE as the block-canonical array a provider
/// serves and returns the retrieval transform, composing the channels in this
/// order (their inverse, in reverse order, is EvalExpr::denoted_expr):
///   1. the core states (decode_leaf_states): '⁺' -> {conj, swap}, a
///      real-basis '꙳' -> {conj}; a complex-basis '꙳' stays on the stored
///      spelling (an array of its own);
///   2. the eval-leaf Kramers fold (explicit opt-in, T19 layer 2): a
///      down-first leaf is respelled as its up-first partner; the served
///      block is the elementwise conjugate of the as-written one, so the
///      fold contributes a pure {conj} bit and its phase multiplies in;
///   3. block canonicalization: the antisymmetric reorder phase multiplies
///      in. A bra<->ket exchange that costs a sign is not folded
///      (`fold_signed_braket = false`), so the two orientations of such a
///      tensor are separate spellings, each asked of the provider as written.
/// The whole transform is applied to the provider's array on retrieval, so
/// the written spelling's value -- sign and all -- is what the engine hands
/// up.
LeafNormalization normalize_leaf(Tensor& t) {
  LeafNormalization result;
  auto& tr = result.transform;
  tr = compose(tr, decode_leaf_states(t));
  // a leaf with a Kramers-union slot has no elementwise time-reversal image
  // (see kramers_union_index): served as written, never folded
  int kramers_phase = 1;
  if (fold_kramers_leaf() && !has_kramers_union_slot(t)) {
    // a definite hermiticity: the up-row bra is reached by the bundle
    // exchange, which for such a tensor is the adjoint (T{b;a} = s conj
    // T{a;b}, the state consumed). The stored spelling is the exchanged one
    // -- the up-row block a provider serves -- and the as-written value is
    // served through {conj, swap} and the sign (denoted_expr() undoes it with
    // the '⁺' channel's adjoint(), which for this tensor is the exchange)
    if (const auto [exchanged, s] = kramers_uprow_exchange(t); exchanged)
      tr = compose(tr, {.phase = s, .conj = true, .braket_swap = true});
    // the flavor fold is detected by the respelling of the slots (an
    // involution on the Kramers flavors); whatever marker
    // canonicalize_kramers leaves on the tensor's states is consumed into the
    // transform's conj bit and the states are restored, so the stored
    // spelling keeps the states the decoder left on it
    const bool adjointed0 = t.adjointed();
    const bool kconjugated0 = t.kconjugated();
    const auto slots0 = t.const_slots() | ranges::to<container::svector<Index>>;
    kramers_phase = canonicalize_kramers(t, /*mark=*/false);
    result.kramers_fired = !ranges::equal(t.const_slots(), slots0);
    if (t.adjointed() != adjointed0 || t.kconjugated() != kconjugated0) {
      [[maybe_unused]] const auto sign = t.set_states(adjointed0, kconjugated0);
      SEQUANT_ASSERT(sign == 1);
    }
    if (result.kramers_fired) tr = compose(tr, {.conj = true});
  }
  const auto block_byproduct =
      TensorBlockCanonicalizer{/*fold_signed_braket=*/false}.apply(t);
  tr = compose(tr, {.phase = static_cast<std::int8_t>(
                        (block_byproduct ? -1 : 1) * kramers_phase)});
  return result;
}
}  // namespace

EvalExpr::EvalExpr(Tensor const& tnsr, eval::KramersBlindness const* blindness)
    : op_type_{std::nullopt},
      result_type_{ResultType::Tensor},
      expr_{tnsr.clone()} {
  SEQUANT_ASSERT(!tnsr.indices().empty());
  // the stored spelling is the array a leaf provider serves: block-canonical,
  // up-row, with the core states decoded into a CanonTransform applied on
  // retrieval. A K-conjugated leaf over a complex basis is the exception the
  // decoder names: its state stays on the stored spelling, that being an
  // array of its own. Every route to one stored spelling lands on one slot.
  auto const [transform, kramers_fired] = normalize_leaf(expr_->as<Tensor>());
  canon_transform_ = transform;
  // expr_ is the stored spelling from here on, in both branches below (a
  // tensor of tensors is put into the slot order of its canonical labeling):
  // the transform is this leaf's leaf transform, its phase the leaf phase
  respelled_ = true;
  // Kramers-blind identity (kramers_blind.hpp): the indices of the normalized
  // spelling whose flavour the served value does not depend on. Empty (the
  // default, and whenever the hook is inactive) => identity exactly as below.
  eval::ErasureMap erasure;
  if (blindness && blindness->active())
    erasure = eval::erasure_map(std::array{expr_}, *blindness);
  if (is_tot(tnsr)) {
    // slot identity: the canonical labeling of the block-canonical spelling.
    // The block canonicalizer is label-blind (same-space slots keep their
    // order), so the labeling finishes the reorder: every (anti)symmetric
    // bra/ket bundle is put into the labeling's canonical slot order (the
    // order its phase is defined against) with the permutation parity as
    // the phase -- so the two spellings t{a2,a3;..} and t{a3,a2;..} store
    // _one_ spelling, share one slot, and differ by the retrieval phase only.
    // (The network clones its tensors: adopt the respelled one.)
    ExprPtrList tlist{expr_};
    auto tn = TensorNetwork(tlist);
    auto md = tn.canonicalize_slots(
        {.cardinal_tensor_labels =
             get_default_context_snapshot().cardinal_tensor_labels(),
         .apply_slot_order = true});
    hash_value_ = md.hash_value();
    canon_transform_ = compose(canon_transform_, {.phase = md.phase});
    expr_ = std::dynamic_pointer_cast<Expr>(tn.tensors().front());
    SEQUANT_ASSERT(expr_ && expr_->is<Tensor>());
    // array-faithful indices in the Nested (outer;inner) convention, i.e. the
    // layout a leaf provider serves for the _stored_ spelling: the outer modes
    // are the pure proto indices (those not occupying a slot of their own,
    // e.g. the pair labels of C{mu;a<ij>}, laid out i,j,mu) followed by the
    // plain slots in slot order, the inner modes the proto-carrying slots in
    // slot order. A plain slot that is also a proto index (the occupied kets
    // of t{a<ij>,b<ij>;i,j}) takes its slot position: the array's outer mode
    // k pairs with inner mode k as a column, so t{a<ij>,b<ij>;j,i} must be
    // read j,i;a,b -- the proto-first order (tot_indices) would read the same
    // array i,j;a,b and serve t^{ab}_{ij} for t^{ab}_{ji}. (The md list is the
    // same set in named-canonical order, which annots must not depend on.)
    auto const slot_ixs =
        expr_->as<Tensor>().const_indices() | ranges::to<index_vector>;
    canon_indices_.clear();
    auto const is_plain_slot = [&slot_ixs](Index const& p) {
      return ranges::any_of(slot_ixs, [&p](Index const& s) {
        return !s.has_proto_indices() && s == p;
      });
    };
    for (auto const& ix : slot_ixs)
      for (auto const& p : ix.proto_indices())
        if (!is_plain_slot(p) && !ranges::contains(canon_indices_, p))
          canon_indices_.emplace_back(p);
    for (auto const& ix : slot_ixs)
      if (!ix.has_proto_indices()) canon_indices_.emplace_back(ix);
    for (auto const& ix : slot_ixs)
      if (ix.has_proto_indices()) canon_indices_.emplace_back(ix);
    connectivity_ = std::move(md.graph);
    if (!erasure.empty()) {
      // hash and graph from the erased spelling of the STORED (canonical)
      // tensor; expr_ and canon_indices_ keep the as-written flavours. The
      // erased network must canonicalize to the same slot order as the real
      // one (the slot holds the real layout): if it does not, keep the
      // unerased identity -- a missed fold, never a transposed one.
      auto erased =
          ex<Tensor>(eval::erase_indices(expr_->as<Tensor>(), erasure));
      ExprPtrList elist{erased};
      auto etn = TensorNetwork(elist);
      auto emd = etn.canonicalize_slots(
          {.cardinal_tensor_labels =
               get_default_context_snapshot().cardinal_tensor_labels(),
           .apply_slot_order = true});
      auto const ecanon_e =
          std::dynamic_pointer_cast<Expr>(etn.tensors().front());
      SEQUANT_ASSERT(ecanon_e && ecanon_e->is<Tensor>());
      auto const& ecanon = ecanon_e->as<Tensor>();
      bool const same_order = ranges::equal(
          ecanon.const_slots(), erased->as<Tensor>().const_slots(),
          [](Index const& a, Index const& b) {
            return a.full_label() == b.full_label();
          });
      if (same_order) {
        hash_value_ = emd.hash_value();
        connectivity_ = std::move(emd.graph);
        identity_tensor_ = erased->as<Tensor>();
        identity_indices_ = canon_indices_;
        for (auto& ix : identity_indices_) ix = eval::erase_index(ix, erasure);
      }
    }
  } else {
    // a single (protoindex-free) tensor: normalize_leaf above has
    // block-canonicalized it in place, and the sign is in canon_transform_
    auto const& t = expr_->as<Tensor>();
    canon_indices_ = t.const_indices() | ranges::to<index_vector>;
    if (!erasure.empty()) {
      identity_tensor_ = eval::erase_indices(t, erasure);
      hash_value_ = hash_terminal_tensor(*identity_tensor_);
      identity_indices_ =
          identity_tensor_->const_indices() | ranges::to<index_vector>;
    } else {
      hash_value_ = hash_terminal_tensor(t);
    }
  }
  // T19 layer 2 contract: expr() keeps the FOLDED (up-row) spelling -- what
  // a leaf provider fetches -- while canon_indices() (the parent's
  // contraction labels; TA matches annotations, not spellings) carries the
  // as-written flavors in the same canonical order, so the served up block
  // + {conj, phase} denotes the as-written value
  if (kramers_fired) kramers_flip_indices_as_written(canon_indices_);
  kramers_folded_ = kramers_fired;
  fold_layout_into_hash();
}

void EvalExpr::fold_layout_into_hash() noexcept {
  // The slot identity (hash) is label-blind and orientation-blind by design,
  // so two nodes that lay their result modes out differently -- same-space
  // externals of an isomorphic network ordered either way (bliss breaks an
  // automorphic orbit by input vertex order), or a Sum handing up another
  // summand's layout -- would share it, and a cached buffer served under the
  // other layout is a transposed value. Fold the (renaming-invariant) layout
  // fingerprint in, so hash equality implies layout equality: the hash-keyed
  // value maps of the ordered (DAG) executor and the equality comparator then
  // agree on what is one value.
  if (result_type_ == ResultType::Tensor)
    hash::combine(hash_value_, layout_fingerprint());
}

EvalExpr::EvalExpr(Constant const& c)
    : op_type_{std::nullopt},
      result_type_{ResultType::Scalar},
      expr_{c.clone()},
      hash_value_{hash::value(c)} {}

EvalExpr::EvalExpr(Variable const& v)
    : op_type_{std::nullopt},
      result_type_{ResultType::Scalar},
      expr_{v.clone()} {
  // a conjugation marker rides the transform; the unmarked spelling is
  // stored and hashed (one cache slot for x and x^*)
  auto& vv = expr_->as<Variable>();
  if (vv.conjugated()) {
    canon_transform_.conj = true;
    vv.conjugate();
    respelled_ = true;
  }
  hash_value_ = hash::value(vv);
}

EvalExpr::EvalExpr(Power const& p)
    : op_type_{std::nullopt},
      result_type_{ResultType::Scalar},
      expr_{p.clone()} {
  // conj(b^n) = conj(b)^n for integer n: the marker rides the transform
  auto& pp = expr_->as<Power>();
  if (pp.conjugated()) {
    canon_transform_.conj = true;
    pp.conjugate();
    respelled_ = true;
  }
  hash_value_ = hash::value(pp);
}

EvalExpr::EvalExpr(EvalOp op, ResultType res, ExprPtr const& ex,
                   index_vector ixs, CanonTransform transform, size_t h,
                   std::shared_ptr<bliss::Graph> connectivity)
    : op_type_{op},
      result_type_{res},
      canon_transform_{transform},
      expr_{ex.clone()},
      canon_indices_{std::move(ixs)},
      hash_value_{h},
      connectivity_{std::move(connectivity)} {
  if (connectivity_ != nullptr) {
    // Note: The non-const cmp function performs some internal cleanup that the
    // comparison depends on. However, we want to be able to do const
    // comparisons and hence we have to assume fully cleaned-up graphs which we
    // achieve by causing a self-cleanup of the graph via the non-const cmp
    // function.
    connectivity_->cmp(*connectivity_);
  }

  // Using Tensor objects to represent scalar results is just confusing
  SEQUANT_ASSERT(ex->is<Tensor>() == (res == ResultType::Tensor));
}

const std::optional<EvalOp>& EvalExpr::op_type() const noexcept {
  return op_type_;
}

ResultType EvalExpr::result_type() const noexcept { return result_type_; }

size_t EvalExpr::hash_value() const noexcept { return hash_value_; }

ExprPtr EvalExpr::expr() const noexcept { return expr_; }

bool EvalExpr::tot() const noexcept {
  return ranges::any_of(canon_indices(), &Index::has_proto_indices);
}

std::wstring EvalExpr::to_latex() const noexcept { return expr_->to_latex(); }

Expr::type_id_type EvalExpr::type_id() const noexcept {
  return expr_->type_id();
}

bool EvalExpr::is_tensor() const noexcept {
  return expr().is<Tensor>() && result_type() == ResultType::Tensor;
}

bool EvalExpr::is_scalar() const noexcept { return !is_tensor(); }

bool EvalExpr::is_constant() const noexcept {
  return expr().is<Constant>() && result_type() == ResultType::Scalar;
}

bool EvalExpr::is_variable() const noexcept {
  return expr().is<Variable>() && result_type() == ResultType::Scalar;
}

bool EvalExpr::is_power() const noexcept {
  return expr().is<Power>() && result_type() == ResultType::Scalar;
}

bool EvalExpr::is_primary() const noexcept { return !op_type(); }

bool EvalExpr::is_sum() const noexcept { return op_type() == EvalOp::Sum; }

bool EvalExpr::is_unary_op() const noexcept {
  auto const op = op_type();
  return op == EvalOp::RealPart || op == EvalOp::ImagPart ||
         op == EvalOp::KramersFlip;
}

bool EvalExpr::is_product() const noexcept {
  return op_type() == EvalOp::Product;
}

bool EvalExpr::is_elementwise_power() const noexcept {
  return op_type() == EvalOp::Power;
}

bool EvalExpr::is_broadcast() const noexcept {
  return op_type() == EvalOp::Broadcast;
}

bool is_unary(EvalOp op) noexcept {
  return op == EvalOp::Adjoint || op == EvalOp::Power ||
         op == EvalOp::Broadcast || op == EvalOp::RealPart ||
         op == EvalOp::ImagPart || op == EvalOp::KramersFlip;
}

Tensor const& EvalExpr::as_tensor() const { return expr().as<Tensor>(); }

Constant const& EvalExpr::as_constant() const { return expr().as<Constant>(); }

Variable const& EvalExpr::as_variable() const { return expr().as<Variable>(); }

Power const& EvalExpr::as_power() const { return expr().as<Power>(); }

std::string EvalExpr::label() const noexcept {
  if (is_tensor())
    return toUtf8(as_tensor().label()) + "(" + indices_annot() + ")";
  else if (is_constant()) {
    return toUtf8(io::serialization::to_string(as_constant()));
  } else if (is_power()) {
    return toUtf8(io::serialization::to_string(as_power()));
  } else if (op_type() == EvalOp::RealPart) {
    return "Re";
  } else if (op_type() == EvalOp::ImagPart) {
    return "Im";
  } else if (is_variable()) {
    return toUtf8(as_variable().label());
  } else {
    SEQUANT_ABORT("EvalExpr::label: unhandled expression type");
  }
}

std::int8_t EvalExpr::canon_phase() const noexcept {
  return canon_transform_.phase;
}

ExprPtr EvalExpr::denoted_expr() const {
  // what the leaf constructor took off the spelling it stores; the identity
  // for the result of an operation, whose expr() is as written
  const auto tr = leaf_transform();
  if (is_scalar()) {
    // a scalar leaf stores the unmarked spelling with the conjugation on its
    // transform (see the Variable and Power constructors); a Constant and an
    // internal placeholder carry nothing to re-materialize
    if (tr.conj && (is_variable() || is_power())) {
      auto e = expr_->clone();
      if (e->is<Variable>())
        e->as<Variable>().conjugate();
      else
        e->as<Power>().conjugate();
      return e;
    }
    return expr_;
  }
  // the two branches above and below are the whole domain: a node's result is
  // a scalar or a tensor, and a tensor-valued node spells one
  SEQUANT_ASSERT(is_tensor());
  auto t = expr_->as<Tensor>();
  // Only a leaf's spelling names a user tensor whose states the decoder took
  // off; an internal node's placeholder is built in the denoted orientation
  // (see binarize(Product)'s scalar branch) and carries no state.
  if (respelled_) {
    // a Kramers-folded leaf (T19 layer 2) stores the up-row partner of the
    // as-written spelling: flip the flavors back. The fold's conj bit is
    // consumed by that flip (the served block is the elementwise conjugate of
    // the as-written one), so only a conj that came with a core state is
    // re-materialized below -- the two conj toggles compose, hence the XOR.
    if (kramers_folded_) kramers_flip_slots(static_cast<AbstractTensor&>(t));
    if (tr.conj != kramers_folded_) {
      // the '⁺' channel came with the bundle exchange, the '꙳' channel
      // leaves the slots in place -- and the latter is produced by the
      // real-basis arm of the decoder alone
      SEQUANT_ASSERT(tr.braket_swap || t.base_field() == Field::Real);
      const auto sign = tr.braket_swap ? t.adjoint() : t.kconjugate();
      SEQUANT_ENFORCE(sign == 1, "re-marking a stored leaf consumes no sign");
    }
  }
  return ex<Tensor>(std::move(t));
}

CanonTransform EvalExpr::canon_transform() const noexcept {
  return canon_transform_;
}

CanonTransform EvalExpr::leaf_transform() const noexcept {
  return respelled_ ? canon_transform_ : CanonTransform{};
}

std::int8_t EvalExpr::leaf_phase() const noexcept {
  return leaf_transform().phase;
}

const EvalBatchInfo& EvalExpr::batch_info() const noexcept {
  static const EvalBatchInfo defaults;
  return batch_.get() ? *batch_.get() : defaults;
}

bool EvalExpr::has_connectivity_graph() const noexcept {
  return connectivity_ != nullptr;
}

const bliss::Graph& EvalExpr::connectivity_graph() const noexcept {
  SEQUANT_ASSERT(connectivity_ != nullptr);
  return *connectivity_;
}

std::shared_ptr<bliss::Graph> EvalExpr::copy_connectivity_graph()
    const noexcept {
  return connectivity_;
}

namespace {

///
/// \param bk iterable of sequant Index
/// \return combined hash values of the elements.
///
/// @note An Index object's IndexSpace type and quantum numbers, and its basis
///       instance and name (if any), contribute to the hash.
///
template <typename T>
size_t hash_indices(T const& indices) noexcept {
  size_t h = 0;
  for (auto const& idx : indices) {
    hash::combine(h, hash::value(idx.space().type().to_int32()));
    hash::combine(h, hash::value(idx.space().qns().to_int32()));
    if (idx.basis().has_basis_instance()) {
      hash::combine(h, hash::value(*idx.basis().basis_instance()));
      if (idx.basis().has_name())
        hash::combine(h, hash::value(idx.basis().name()));
    }
    if (idx.has_proto_indices()) {
      hash::combine(h, hash::value(idx.proto_indices().size()));
      for (auto&& i : idx.proto_indices())
        hash::combine(h, hash::value(i.label()));
    }
  }
  return h;
}

size_t hash_terminal_tensor(Tensor const& tnsr) noexcept {
  size_t h = 0;
  hash::combine(h, hash::value(tnsr.label()));
  hash::combine(h, hash_indices(tnsr.const_slots()));
  // The leaf hash keys an array by its label, slot layout, and states; the
  // symmetry traits are not part of it. Both states are part of the leaf's
  // value identity: a marked spelling is a different array from its unmarked
  // twin with the same slots, so the two must not share a cache slot. The
  // default state adds nothing, so unmarked leaves keep their hash.
  if (tnsr.adjointed() || tnsr.kconjugated())
    hash::combine(h, tnsr.states_code());
  // Over a real basis an Odd-parity array is imaginary while the Even one is
  // real, so the two must not share a cache slot. Even and None add nothing,
  // so the default keys stay.
  if (tnsr.conjugation_symmetry() == ConjugationSymmetry::AntiSymm)
    hash::combine(h, static_cast<std::uint8_t>(tnsr.conjugation_symmetry()));
  return h;
}
}  // namespace

/// Prefix slot hashes of a range of summand hashes: element i is the hash of
/// summands 0..i taken as a multiset, i.e. the slot of the sum node that
/// combines them (the left fold's i-th intermediate). Order-independent: a
/// Sum of the same summands written in another order is the same value. The
/// layout a Sum hands up (its first summand's, see binarize(Sum)) is kept
/// apart by the layout fingerprint every tensor-valued node folds into its
/// hash, so two orders that lay their result out differently still get
/// distinct slots. Computed eagerly and sequentially so that every prefix
/// covers all the summands up to and including its own.
template <typename Rng>
container::svector<size_t> imed_hashes(Rng const& rng) {
  container::svector<size_t> result;
  container::svector<size_t> prefix;
  for (auto&& h : rng) {
    prefix.push_back(h);
    result.push_back(hash::range_unordered(prefix.begin(), prefix.end()));
  }
  return result;
}

struct ExprWithHash {
  ExprPtr expr;
  size_t hash;
  /// the factor's own retrieval transform: hoistable() of it is the gate an
  /// enclosing conjugation hoist runs on (see binarize(Product)). Its phase
  /// is not read off here: collect_tensor_factors hands the sign of every
  /// factor up through its \c phase argument.
  CanonTransform transform{};
  /// whether the factor is a leaf (false: a Sum-rooted intermediate); see
  /// eval::erasable_indices
  bool leaf = true;
  /// how many aux slots at the end of \c expr only place the indices that the
  /// modes of the factor depend on (see factor_in_canonical_layout); they are
  /// no slots of the node the factor stands for
  std::size_t n_layout_aux = 0;
};

void all_indices(IndexSet& result, ExprPtr const& expr) {
  if (!expr) return;
  if (expr->is<Tensor>())
    carried_atoms(result, expr->as<Tensor>().const_indices());
  else if (expr->is<TensorPower>())
    all_indices(result, expr->as<TensorPower>().base());
  else if (expr->is<Sum>() && !expr->empty())
    all_indices(result, expr->front());
  else if (expr->is<Product>())
    for (auto&& fac : *expr) all_indices(result, fac);
}

IndexSet all_indices(ExprPtr const& expr) {
  IndexSet result;
  all_indices(result, expr);
  return result;
}

///
/// \return the tensor that stands for the result of the Sum, Power or
///         Broadcast \p node as a factor of a network
///
/// The value of such a node is laid out by its canonical indices, and nodes
/// of one hash are one value in that layout whatever their indices are
/// labeled. Its \c expr() does not tell them apart from other nodes, nor one
/// layout from another: every intermediate has the same label, and the slots
/// of its bra, of its ket and of its aux are each ordered by the labels of the
/// indices. The tensor returned has the slots of each of the three in the
/// order of the canonical indices, and a label made of the hash of the node
/// and of the positions of its slots in the canonical layout, since which of
/// those are in the bra and which in the ket is not fixed by the hash (nodes
/// of bra-ket symmetric factors can differ in it). The canonical indices that
/// are only proto-indices of the slots follow the aux, in their order: the
/// proto-indices of a slot are not ordered, so without these the network
/// would not tell which of them is which in the layout.
///
ExprPtr factor_in_canonical_layout(EvalExprNode const& node) {
  auto const& t = node->as_tensor();
  auto const& layout = node->canon_indices();
  auto const position = [&layout](Index const& ix) {
    auto const it = std::ranges::find(layout, ix);
    SEQUANT_ASSERT(it != layout.end());
    return std::distance(layout.begin(), it);
  };
  std::wstring label{t.label()};
  label += L'#' + std::to_wstring(node->hash_value());
  auto const sorted = [&position, &label](auto const& slots) {
    auto indices = slots | ranges::to<container::svector<Index>>;
    std::ranges::sort(indices, std::less{}, position);
    for (Index const& ix : indices)
      label += L'.' + std::to_wstring(position(ix));
    return indices;
  };
  auto b = sorted(t.bra());
  auto k = sorted(t.ket());
  auto a = sorted(t.aux());
  // the canonical indices that are in no slot are there only as proto-indices
  // of those that are
  for (std::size_t pos = 0; pos != layout.size(); ++pos) {
    Index const& ix = layout[pos];
    if (ranges::any_of(t.slots(), [&ix](auto const& s) { return s == ix; }))
      continue;
    label += L'.' + std::to_wstring(pos);
    a.push_back(ix);
  }
  return ex<Tensor>(std::move(label), bra(std::move(b)), ket(std::move(k)),
                    aux(std::move(a)), t.symmetry(), t.braket_symmetry(),
                    t.column_symmetry());
}

/// a child's structural identity: slot hash + conj/swap salt (0 for a
/// trivial transform, keeping marker-free hashes byte-stable)
inline size_t salted_hash(EvalExprNode const& n) {
  auto h = n->hash_value();
  if (auto salt = n->canon_transform().structural_salt(); salt != 0)
    hash::combine(h, salt);
  return h;
}

///
/// \brief Collect tensors appearing as a factor at the leaf node of a product
///        sub-tree, or, at the root node of a sum sub-tree or of an inlined
///        equation (see EvalExpr::is_equation_boundary).
///
/// \param[in,out] phase multiplied by the sign by which each factor of the
///        sub-tree as written differs from what is collected for it (see
///        EvalExpr::leaf_phase for a leaf, EvalExpr::canon_phase otherwise).
///        A Product child has no term of its own (its sub-network is part of
///        the flattened one, so its reorder sign is inside that network's
///        canonicalization phase); a scalar-valued child that is not a
///        product is opaque (it contributes neither a spelling nor a
///        network) and contributes its phase.
///
template <typename Rng>
void collect_tensor_factors(EvalExprNode const& node,  //
                            Rng& collect, std::int8_t& phase) {
  static_assert(std::is_same_v<ranges::range_value_t<Rng>, ExprWithHash>);

  // Treat a unary node (Adjoint, Power, Broadcast, KramersFlip) and an
  // inlined equation the same as Sum here: each produces a tensor result
  // that enters a parent Product as a single factor — the parent shouldn't
  // recurse past its boundary, just collect the tensor that stands for the
  // node and move on.
  if (auto op = node->op_type();
      node->is_tensor() && (!op || *op == EvalOp::Sum || is_unary(*op) ||
                            node->is_equation_boundary())) {
    // a leaf, an Adjoint and the head of an inlined equation are tensors as
    // written, known to the network by their labels; any other node (a Sum,
    // a Power, a Broadcast, a KramersFlip wrapper) is the result of an
    // operation, a tensor without symmetry that stands for its canonical form
    bool const as_written =
        !op || *op == EvalOp::Adjoint || node->is_equation_boundary();
    // A leaf enters in the spelling it denotes: its stored spelling with the
    // states its transform carries put back on (a `⁺` with the bundles
    // exchanged, a `꙳`, the flavors of a Kramers-folded leaf), which color
    // the graph of the network. denoted_expr() hands it over as a fresh
    // Tensor: the caller's conj strip respells the collected factor in
    // place, and the node still owns its own.
    ExprPtr e = !op          ? node->denoted_expr()
                : as_written ? node->expr()
                             : factor_in_canonical_layout(node);
    // the factors whose own transform can carry a conjugation an enclosing
    // product hoists (see binarize(Product)); a unary node of the other kinds
    // and an inlined equation (whose expr() is the node's own, not to be
    // respelled) enter with no transform of their own
    bool const carries_transform =
        !node->is_equation_boundary() &&
        (!op || *op == EvalOp::Sum || *op == EvalOp::KramersFlip);
    // the stand-in holds the slots of the node, then the indices it places
    std::size_t const n_layout_aux =
        op && !as_written
            ? e->as<Tensor>().aux_rank() - node->as_tensor().aux_rank()
            : 0;
    collect.emplace_back(ExprWithHash{
        .expr = std::move(e),  //
        .hash = carries_transform ? salted_hash(node) : node->hash_value(),
        .transform =
            carries_transform ? node->canon_transform() : CanonTransform{},
        .leaf = !op,
        .n_layout_aux = n_layout_aux});
    // The sign of the factor as written relative to what stands for it in
    // the network:
    // - a leaf: its stored (canonical) spelling, states aside, hence
    //   leaf_phase;
    // - an inlined equation: the head as written, with the symmetry of the
    //   head, by which the network accounts for the order of its slots, hence
    //   1 (so is the expr() of an Adjoint, whose phase is 1);
    // - any other node: a tensor without symmetry that stands for the
    //   canonical form of the node, hence canon_phase.
    phase *= node->is_equation_boundary() ? std::int8_t{1}
             : op                         ? node->canon_phase()
                                          : node->leaf_phase();
  } else if (node->op_type() == EvalOp::Product && !node.leaf() &&
             !node->is_equation_boundary()) {
    // left before right: the collected order is part of the network's
    // identity
    collect_tensor_factors(node.left(), collect, phase);
    collect_tensor_factors(node.right(), collect, phase);
  } else {
    // a scalar equation is no factor of the network: only its hash stands
    // for it in the hash of the product, hence canon_phase; likewise every
    // other scalar-valued child that is not a product (a Re/Im projection,
    // which carries the phase of what it projects; a closed Sum and a scalar
    // leaf, whose phase is 1)
    phase *= node->canon_phase();
  }
}

namespace {
EvalExprNode binarize_re_im(ExprPtr const& inner, EvalOp op,
                            IndexSet const& uncontract,
                            const BinarizationOptions& opts,
                            std::size_t& node_counter, bool shared_counter,
                            detail::InlineContext* inline_ctx = nullptr);
}  // namespace

EvalExprNode binarize(Constant const& c) { return EvalExprNode{EvalExpr{c}}; }

EvalExprNode binarize(Variable const& v) { return EvalExprNode{EvalExpr{v}}; }

EvalExprNode binarize(Power const& p) { return EvalExprNode{EvalExpr{p}}; }

namespace {

/// Assembles a unary node (see is_unary) of type \p op over \p operand, with
/// a Constant \p sentinel as the right child. The hash is the operand's
/// combined with \p op and, for a Power, the exponent; for a Broadcast, the
/// result's modes and the position among them of each operand mode, so two
/// broadcasts of one operand agree only if they place it alike in the same
/// result shape.
EvalExprNode make_unary_node(EvalOp op, EvalExprNode operand,
                             Constant const& sentinel, ExprPtr expr,
                             EvalExpr::index_vector canon_indices,
                             std::int8_t phase) {
  SEQUANT_ASSERT(is_unary(op));
  auto h = operand->hash_value();
  hash::combine(h, static_cast<size_t>(op));
  if (op == EvalOp::Power) {
    SEQUANT_ASSERT(sentinel.value().imag() == 0);
    hash::combine(h, hash::value(sentinel.value().real()));
  }
  if (op == EvalOp::Broadcast) {
    hash::combine(h, hash_indices(canon_indices));
    for (Index const& ix : operand->canon_indices()) {
      auto const pos = std::ranges::find(canon_indices, ix);
      SEQUANT_ASSERT(pos != canon_indices.end());
      hash::combine(h, hash::value(static_cast<std::size_t>(
                           std::distance(canon_indices.begin(), pos))));
    }
  }
  EvalExpr node{op,
                ResultType::Tensor,
                std::move(expr),
                std::move(canon_indices),
                CanonTransform{.phase = phase},
                h,
                nullptr};
  return EvalExprNode{std::move(node), std::move(operand),
                      EvalExprNode{EvalExpr{sentinel}}};
}

}  // namespace

EvalExprNode binarize(Tensor const& t, const BinarizationOptions& opts) {
  // The leaf constructor decodes every core state either into a
  // CanonTransform applied on retrieval or onto the array a provider serves
  // (see decode_leaf_states), and the Kramers-blind identity is derived from
  // the options, so a tensor leaf is a leaf.
  return EvalExprNode{EvalExpr{t, &opts.kramers_blindness}};
}

EvalExprNode binarize(Tensor const& t) {
  // every core state decodes at the leaf (see the overload above); no
  // Adjoint node is minted for an adjoint-labelled tensor
  return binarize(t, BinarizationOptions{});
}

EvalExprNode binarize(TensorPower const& power, IndexSet const& uncontract,
                      const BinarizationOptions& opts,
                      std::size_t& node_counter,
                      detail::InlineContext* inline_ctx) {
  auto operand =
      impl::binarize(power.base(), uncontract, opts, node_counter, inline_ctx);
  auto const& t = operand->as_tensor();
  auto expr = detail::make_tensor_wo_symmetries(opts, bra(t.bra()),
                                                ket(t.ket()), aux(t.aux()));
  auto canon_indices = operand->canon_indices();
  // base = phase * canonical operand, so base^e = phase^e * operand^e; a
  // non-integer exponent never meets phase -1 (pow() rejects antisymmetric
  // bases there)
  auto const& e = power.exponent();
  bool const even = denominator(e) == 1 && numerator(e) % 2 == 0;
  std::int8_t const phase = even ? 1 : operand->canon_phase();
  return make_unary_node(EvalOp::Power, std::move(operand),
                         Constant{power.exponent()}, std::move(expr),
                         std::move(canon_indices), phase);
}

namespace {

/// \return the left-folded chain of Sum nodes over the binarized \p summands
EvalExprNode sum_chain(std::vector<EvalExprNode>&& summands,
                       const BinarizationOptions& opts) {
  using ranges::views::move;
  using ranges::views::transform;

  bool const all_tensors =
      ranges::all_of(summands, [](auto&& n) { return n->is_tensor(); });

  [[maybe_unused]] bool const all_scalars =
      ranges::all_of(summands, [](auto&& n) { return n->is_scalar(); });

  SEQUANT_ASSERT(all_tensors | all_scalars);

  // uniform-conj hoisting: a sum all of whose summands carry a hoistable
  // transform equals conj of the unconjugated sum -- strip the conj salts so
  // the slot hash matches, and record {conj} on the sum nodes. A summand
  // whose transform also exchanges the bundles is not hoistable (see
  // hoistable) and keeps the sum's summands mixed.
  bool const hoist_conj =
      !ranges::empty(summands) && ranges::all_of(summands, [](auto&& n) {
        return hoistable(n->canon_transform());
      });
  // A Sum has phase 1: its value is that of its summands as written, each the
  // canonical form its hash stands for times its phase, so the phase is part
  // of what identifies the summand
  // A Sum is laid out as its first summand is; where the slots of another
  // summand go in that layout is part of what identifies the summand as well
  auto const& layout = summands.front()->canon_indices();
  auto hvals = summands | transform([&layout, hoist_conj](auto&& n) {
                 auto h = n->hash_value();
                 // the conjugation and the bra-ket exchange of the summand's
                 // transform, unless the Sum hoists the conjugation
                 auto tr = n->canon_transform();
                 if (hoist_conj) tr.conj = false;
                 if (auto salt = tr.structural_salt(); salt != 0)
                   hash::combine(h, salt);
                 if (n->canon_phase() != 1) hash::combine(h, n->canon_phase());
                 // an index that the layout lacks is given the position
                 // past its end: such a Sum has no value, but is exported
                 auto const& indices = n->canon_indices();
                 if (!std::ranges::equal(indices, layout))
                   for (Index const& ix : indices) {
                     auto const pos = std::ranges::find(layout, ix);
                     hash::combine(h, hash::value(static_cast<std::size_t>(
                                          std::distance(layout.begin(), pos))));
                   }
                 return h;
               }) |
               ranges::to_vector;
  // the phase of the Sum is 1 (see above); the conjugation is the one hoisted
  CanonTransform const sum_transform{.conj = hoist_conj};

  // Every binary Sum produced by fold_left_to_node below folds the running
  // accumulator (the chain seed, or a prior chain Sum) in as the left
  // operand (see fold_left_to_node in binary_node.hpp: the accumulator is
  // always `l`), so every chain Sum node accumulates its left operand in
  // place -- see EvalExpr::accumulate_in_place.
  auto make_sum = [i = 0, sum_transform,                         //
                   hs = imed_hashes(hvals) | ranges::to_vector,  //
                   all_tensors, &opts](EvalExpr const& left,
                                       EvalExpr const&) mutable -> EvalExpr {
    auto h = ranges::at(hs, ++i);
    if (all_tensors) {
      // partition from the spelling the summand denotes: a leaf re-materializes
      // the states the decoder took off, while an internal node's placeholder
      // is already its denoted spelling
      auto const t = left.denoted_expr()->as<Tensor>();
      // the layout is part of the value's identity (see layout_fingerprint):
      // the same summands led by a differently laid-out summand are another
      // slot, or a cached array would be served in the wrong mode order
      // the sum hands up its first summand's layout, identity layout included
      hash::combine(h,
                    EvalExpr::layout_fingerprint_of(left.identity_indices()));
      EvalExpr result{
          EvalOp::Sum,         //
          ResultType::Tensor,  //
          detail::make_tensor_wo_symmetries(opts, bra(t.bra()), ket(t.ket()),
                                            aux(t.aux())),  //
          left.canon_indices(),                             //
          sum_transform,                                    //
          h,                                                //
          nullptr};
      if (left.has_identity_erasure())
        result.set_identity_indices(left.identity_indices());
      result.set_accumulate_in_place(true);
      return result;
    } else {
      EvalExpr result{EvalOp::Sum,              //
                      ResultType::Scalar,       //
                      detail::make_variable(),  //
                      {},                       //
                      sum_transform,            //
                      h,                        //
                      nullptr};
      result.set_accumulate_in_place(true);
      return result;
    }
  };

  return fold_left_to_node(summands | move, make_sum);
}

}  // namespace

EvalExprNode binarize(Sum const& sum, IndexSet const& uncontract,
                      const BinarizationOptions& opts,
                      std::size_t& node_counter,
                      detail::InlineContext* inline_ctx) {
  using ranges::views::transform;
  // SEQUANT_BATCH_AXES_DEBUG=1: one line per summand with the contraction
  // nodes it consumed from opts.node_batch_axes, to align with the
  // optimizer's per-summand entry counts (optimize.cpp rekey_onto)
  static const bool debug = std::getenv("SEQUANT_BATCH_AXES_DEBUG");
  std::size_t smand_idx = 0;
  // a summand is added elementwise into the Sum's layout, so it must keep
  // the Sum's labels: never a KramersFlip as a whole (the Sum folds as one)
  BinarizationOptions sopts = opts;
  sopts.kramers_fold_this = false;
  return sum_chain(sum.summands()  //
                       | transform([&uncontract, &opts, &sopts, &node_counter,
                                    &smand_idx, inline_ctx](ExprPtr const& x) {
                           std::size_t const before = node_counter;
                           auto node = impl::binarize(x, uncontract, sopts,
                                                      node_counter, inline_ctx);
                           if (debug && !opts.node_batch_axes.empty())
                             std::cerr << "[batch-axes] binarize summand "
                                       << smand_idx << ": "
                                       << (node_counter - before) << " nodes"
                                       << " type="
                                       << (x->is<Product>() ? "Product"
                                           : x->is<Sum>()   ? "Sum"
                                                            : "other")
                                       << " | "
                                       << toUtf8(x->to_latex()).substr(0, 160)
                                       << "\n";
                           ++smand_idx;
                           return node;
                         })  //
                       | ranges::to_vector,
                   opts);
}

EvalExprNode binarize(Product const& prod, IndexSet const& uncontract,
                      const BinarizationOptions& opts,
                      std::size_t& node_counter,
                      detail::InlineContext* inline_ctx) {
  using ranges::views::filter;
  using ranges::views::move;
  using ranges::views::transform;

  if (prod.factors().empty()) {
    return binarize(Constant(prod.scalar()));
  }

  auto const ltr_uncontr_idxs = [&]() {
    auto factor_idxs = prod.factors() |
                       transform([](auto&& xpr) { return all_indices(xpr); }) |
                       ranges::to_vector;
    return left_to_right_binarization_indices<Index, IndexSet>(factor_idxs,
                                                               uncontract);
  }();

  // a Re/Im wrapper factor shares the node counter iff every factor is a
  // scalar (wrappers, constants, variables): then the product has no
  // contraction nodes of its own and the wrappers' inner nodes are the
  // summand's DP nodes (mirrors optimize_impl's re-keying)
  const bool wrapper_shares_counter = ranges::all_of(
      prod.factors(), [](ExprPtr const& f) { return f->is_scalar(); });
  // a factor is contracted through its own denoted labels, so it may fold
  // as a whole even inside a summand that may not
  BinarizationOptions fopts = opts;
  fopts.kramers_fold_this = true;
  auto factors =
      prod.factors()  //
      |
      transform([i = 0, &ltr_uncontr_idxs, &opts = fopts, &node_counter,
                 wrapper_shares_counter, inline_ctx](ExprPtr const& x) mutable {
        auto const& uncontr = ltr_uncontr_idxs.children[i++];
        if (x->is<RealPart>())
          return binarize_re_im(x->as<RealPart>().inner(), EvalOp::RealPart,
                                uncontr, opts, node_counter,
                                wrapper_shares_counter, inline_ctx);
        if (x->is<ImagPart>())
          return binarize_re_im(x->as<ImagPart>().inner(), EvalOp::ImagPart,
                                uncontr, opts, node_counter,
                                wrapper_shares_counter, inline_ctx);
        if (x->is<Sum>()) {
          // A Sum factor is opaque to the single-term optimizer
          // (opt_mixed_product stands a placeholder tensor in for it, and
          // puts the Sum back untouched), so the contraction nodes _inside_
          // it are not DP nodes and have no entry in opts.node_batch_axes:
          // binarize them with a private counter and no axes. Consuming the
          // shared counter here shifts every outer node's annotation onto
          // the wrong (inner) node -- e.g. a contracted-axis batch mark
          // onto a node whose result still carries that axis.
          BinarizationOptions inner_opts = opts;
          inner_opts.node_batch_axes.clear();
          std::size_t inner_counter = 0;
          return impl::binarize(x, uncontr, inner_opts, inner_counter,
                                inline_ctx);
        }
        return impl::binarize(x, uncontr, opts, node_counter, inline_ctx);
      })  //
      | ranges::to_vector;

  // prefix-uniform conj hoisting: the left-fold combines
  // factor prefixes, and a prefix whose every factor carries a hoistable
  // transform equals the conj of its unconjugated counterpart -- its node
  // hoists {conj} and its factors' conj salts are stripped, so e.g. the
  // (A꙳·B꙳) intermediate of A꙳·B꙳·C is a cache hit on the A·B slot. A
  // broken prefix keeps the salts (mixed marks stay identity-distinct), and
  // a factor whose transform also exchanges the bundles breaks the run (see
  // hoistable).
  std::vector<char> prefix_conj;
  prefix_conj.reserve(ranges::size(factors) + 1);
  prefix_conj.push_back(false);  // 0-factor prefix
  {
    bool run = !ranges::empty(factors);
    for (auto const& n : factors) {
      run = run && hoistable(n->canon_transform());
      prefix_conj.push_back(run);
    }
  }
  // prefix hashes with per-prefix conj-salt stripping: factor salts are
  // stripped only inside a prefix that is uniformly conjugated (where the
  // conj hoists onto that prefix's node); in a broken prefix every factor
  // contributes its full salt. Per-prefix (not per-factor) stripping keeps
  // the identity order-insensitive: C·C^* and C^*·C still agree.
  std::vector<size_t> hs;
  {
    auto const n = ranges::size(factors);
    hs.reserve(n);
    std::vector<size_t> buf;
    buf.reserve(n);
    for (std::size_t j = 1; j <= n; ++j) {
      buf.clear();
      bool const strip = static_cast<bool>(prefix_conj[j]);
      std::size_t k = 0;
      for (auto const& fac : factors) {
        if (++k > j) break;
        auto h = fac->hash_value();
        auto tr = fac->canon_transform();
        if (strip) tr.conj = false;
        if (auto salt = tr.structural_salt(); salt != 0) hash::combine(h, salt);
        buf.push_back(h);
      }
      hs.push_back(hash::range_unordered(buf.begin(), buf.end()));
    }
  }

  auto make_prod = [i = 0, &hs, &ltr_uncontr_idxs, &opts, &node_counter,
                    &prefix_conj](
                       EvalExprNode const& left,
                       EvalExprNode const& right) mutable -> EvalExpr {
    auto h = ranges::at(hs, ++i);
    // combining the (i+1)-factor prefix: hoist iff that prefix is uniform
    bool const hoist_conj = static_cast<bool>(prefix_conj[i + 1]);
    auto const& uncontracted_idxs = ltr_uncontr_idxs.imed[i];
    if (left->is_scalar() && right->is_scalar()) {
      // scalar * scalar: no network is flattened here, so each child is
      // opaque and hands up the value it denotes. The slot hash leaves out a
      // child's phase (never salted) and, in a hoisted prefix, its
      // conjugation, so this node's transform carries both: the phases
      // multiply, and the conjugation the strip assumed hoisted lands here.
      return {EvalOp::Product,
              ResultType::Scalar,
              detail::make_variable(),
              {},
              CanonTransform{.phase = static_cast<std::int8_t>(
                                 left->canon_phase() * right->canon_phase()),
                             .conj = hoist_conj},
              h,
              nullptr};
    } else if (left->is_scalar() || right->is_scalar()) {
      // scalar * tensor or tensor * scalar
      auto const& tl = left->is_tensor() ? left : right;
      // this node inherits tl's conjugation and bra-ket exchange and spells
      // its placeholder from the orientation tl denotes, so the placeholder
      // is itself already a denoted spelling. The scalar child is opaque (a
      // scalar-valued product hands up its denoted value), so the phase is
      // that of both children; its conjugation is either salted into the hash
      // or, in a hoisted prefix, the one tl's transform already carries.
      auto const t = tl->denoted_expr()->as<Tensor>();
      // the identity layout follows the tensor operand's (Kramers-blind
      // erased where it was)
      hash::combine(h, EvalExpr::layout_fingerprint_of(tl->identity_indices()));
      CanonTransform transform = tl->canon_transform();
      transform.phase =
          static_cast<std::int8_t>(left->canon_phase() * right->canon_phase());
      EvalExpr result{
          EvalOp::Product,     //
          ResultType::Tensor,  //
          detail::make_tensor_wo_symmetries(opts, bra(t.bra()), ket(t.ket()),
                                            aux(t.aux())),  //
          tl->canon_indices(),                              //
          transform,                                        //
          h,
          nullptr};
      if (tl->has_identity_erasure())
        result.set_identity_indices(tl->identity_indices());
      return result;
    } else {
      // tensor * tensor
      container::svector<ExprWithHash> subfacs;
      // the canonical form of the network is that of the factors' canonical
      // forms; the factors as written differ from those by their own phases
      // (and so does every scalar-valued child the walk steps over, which
      // nothing in the flattened network carries)
      std::int8_t factor_phase = 1;
      collect_tensor_factors(left, subfacs, factor_phase);
      collect_tensor_factors(right, subfacs, factor_phase);
      // Each factor of a hoisted prefix carries a hoistable transform, and
      // this node's hoist takes it over: the '꙳' that transform put on the
      // factor's spelling comes off, so the flattened network hashes onto the
      // unconjugated product's slot. The gate is the one the prefix run uses,
      // so the loop strips exactly what the run assumed hoisted; a transform
      // that exchanges the bundles is not hoistable and names a different
      // array, so it is passed through rather than cleared.
      // Clearing the star consumes no sign: a kept '꙳' has parity None.
      // Mixed marks stay in the TN, where the marker coloring keeps e.g.
      // C·C꙳ identity-distinct from C·C.
      if (hoist_conj)
        for (auto& f : subfacs)
          if (hoistable(f.transform) && f.expr->is<Tensor>()) {
            auto& t = f.expr->as<Tensor>();
            auto const sign = t.set_states(t.adjointed(), false);
            SEQUANT_ENFORCE(sign == 1, "clearing a kept star consumes no sign");
          }
      auto ts = subfacs | transform([](auto&& t) { return t.expr; });
      IndexGroups<IndexVec> const target_indices = [&ts, &uncontracted_idxs]() {
        // route each surviving hyperindex to its correct slot
        // (bra, ket, or aux) based on which slot it occupies in
        // the factor tensors .. if appears in multiple slots put into aux
        //
        // count on the denoted spellings (collect_tensor_factors already
        // re-materialized each leaf's authored orientation; the conjugation
        // state does not affect slot occupancy)
        auto counts =
            get_used_indices_with_counts(ex<Product>(ts | ranges::to_vector));
        IndexGroups<IndexVec> result;
        for (auto&& [k, v] : counts) {
          if (v.nonproto() == 0) continue;
          if (v.total() > 1) {
            if (uncontracted_idxs.contains(k)) result.aux.emplace_back(k);
            continue;
          }
          auto& group = v.bra ? result.bra : v.ket ? result.ket : result.aux;
          group.emplace_back(k);
        }
        return result;
      }();

      // Kramers-blind identity (kramers_blind.hpp): the hash, the
      // connectivity graph, the canonical result layout and the phase all
      // come from the ERASED flattened network; only the result labels are
      // mapped back to the as-written indices (the erasure is a renaming, so
      // the map is a bijection). target_indices above keep the real slots.
      eval::ErasureMap erasure;
      if (opts.kramers_blindness.active()) {
        container::svector<bool> leaf_flags;
        for (auto const& f : subfacs) leaf_flags.push_back(f.leaf);
        erasure = eval::erasure_map(ts, opts.kramers_blindness, leaf_flags);
      }
      container::svector<ExprPtr> ts_id;
      for (ExprPtr const& e : ts)
        ts_id.push_back(erasure.empty() ? e
                                        : ex<Tensor>(eval::erase_indices(
                                              e->as<Tensor>(), erasure)));
      auto tn = TensorNetwork(ts_id);
      auto named_indices = tn.ext_indices();
      for (auto&& ix : uncontracted_idxs)
        named_indices.emplace(eval::erase_index(ix, erasure));
      // The aux slots by which the tensor that stands for the result of an
      // operation places the indices its modes depend on are no slots of that
      // result, so which indices of the network are open must not depend on
      // them: such an index is open if it is in at most one slot other than
      // those, as it is where a leaf with the same modes stands in the place
      // of that result. The network alone would take the index for a
      // contracted one as soon as it is in two slots.
      if (ranges::any_of(subfacs,
                         [](auto const& f) { return f.n_layout_aux != 0; })) {
        container::map<Index, std::size_t> n_slots;
        for (auto const& f : subfacs) {
          auto const& t = f.expr->template as<Tensor>();
          for (Index const& ix : t.const_braket())
            if (ix.nonnull()) ++n_slots[ix];
          std::size_t slot = 0;
          for (Index const& ix : t.aux())
            if (slot++ < t.aux_rank() - f.n_layout_aux) ++n_slots[ix];
        }
        for (auto const& f : subfacs) {
          auto const& t = f.expr->template as<Tensor>();
          std::size_t slot = 0;
          for (Index const& ix : t.aux()) {
            if (slot++ < t.aux_rank() - f.n_layout_aux) continue;
            if (auto const it = n_slots.find(ix);
                it == n_slots.end() || it->second <= 1)
              named_indices.emplace(eval::erase_index(ix, erasure));
          }
        }
      }

      auto canon = tn.canonicalize_slots(
          {.cardinal_tensor_labels =
               get_default_context_snapshot().cardinal_tensor_labels(),
           .named_indices = &named_indices});
      hash::combine(h, canon.hash_value());
      bool const scalar_result = canon.named_indices_canonical.empty();
      // The network above is the _flattened_ one: every factor under this
      // product enters as what collect_tensor_factors collected for it, so
      // canon.phase relates the value this node computes -- the contraction
      // of those, phases aside -- to the canonical network's. The one thing
      // that cannot carry a factor's own sign is its spelling, so those
      // hoist multiplicatively onto this node (A * (-B) = -(A * B)):
      // factor_phase, which the walk accumulated. A Product child's own phase
      // is _not_ re-applied: its sub-network is part of the flattened one, so
      // its reorder sign is inside canon.phase already.
      auto const phase = static_cast<std::int8_t>(canon.phase * factor_phase);
      CanonTransform const transform{.phase = phase, .conj = hoist_conj};
      auto result_indices = canon.get_indices<Index::index_vector>();
      // the result layout is part of a tensor-valued node's identity (see
      // layout_fingerprint); under erasure the identity layout is the erased
      // one and the node's own labels are the as-written ones
      Index::index_vector identity_indices;
      if (!erasure.empty()) {
        identity_indices = result_indices;
        eval::ErasureMap unerase;
        for (auto const& [real, placeholder] : erasure)
          unerase.emplace(placeholder, real);
        for (auto& ix : result_indices) ix = eval::erase_index(ix, unerase);
      }
      if (!scalar_result)
        hash::combine(h,
                      EvalExpr::layout_fingerprint_of(
                          erasure.empty() ? result_indices : identity_indices));
      EvalExpr result =
          scalar_result
              ? EvalExpr{EvalOp::Product,          //
                         ResultType::Scalar,       //
                         detail::make_variable(),  //
                         {},                       //
                         transform,                //
                         h,
                         std::move(canon.graph)}
              : EvalExpr{EvalOp::Product,     //
                         ResultType::Tensor,  //
                         detail::make_tensor_wo_symmetries(
                             opts, bra(target_indices.bra),
                             ket(target_indices.ket), aux(target_indices.aux)),
                         std::move(result_indices),  //
                         transform,                  //
                         h,
                         std::move(canon.graph)};
      if (!scalar_result && !erasure.empty())
        result.set_identity_indices(std::move(identity_indices));
      // This is a genuine contraction (DP) node: the optimizer's
      // node_batch_axes carries one entry per such node, in the same
      // left-first post-order (children -- built by the recursive
      // impl::binarize calls above, which all run before this lambda is
      // invoked -- fully processed before this node). Stamp it if the caller
      // supplied per-node modes; always advance node_counter regardless, so
      // the top-level SEQUANT_ASSERT(node_counter ==
      // opts.node_batch_axes.size()) in binarize(ExprPtr, ...) can catch a
      // misaligned optimizer/binarize post-order.
      if (node_counter < opts.node_batch_axes.size()) {
        auto const& ann = opts.node_batch_axes[node_counter];
        result.set_node_slice_mask(ann.axes);
        result.set_batch_loops_opened_here(ann.opened_here);
        result.set_root_scope(ann.root_scope);
        result.set_batch_order_aware(ann.order_aware);
        result.set_batch_effective_count(ann.effective_count);
      }
      ++node_counter;
      return result;
    }
  };

  if (prod.scalar() == 1) {
    return fold_left_to_node(factors | move, make_prod);
  } else {
    auto left = fold_left_to_node(factors | move, make_prod);
    auto right = binarize(Constant{prod.scalar()});

    // the wrapped node's placeholder is already its denoted spelling
    auto expr = left->is_tensor()
                    ? detail::make_tensor(left->denoted_expr()->as<Tensor>(),
                                          false, opts)
                : left->is_constant() ? (left->expr() * right->expr())
                                      : detail::make_variable();
    auto type = left->is_tensor() ? ResultType::Tensor : ResultType::Scalar;

    // a _real_ scalar commutes with conj, so a conj-hoisted subtree hoists
    // through the wrap too
    bool const wrap_hoist = hoistable(left->canon_transform()) &&
                            right->is_constant() &&
                            right->as_constant().value().imag() == 0;
    auto h = left->hash_value();
    {
      auto tr = left->canon_transform();
      if (wrap_hoist) tr.conj = false;
      if (auto salt = tr.structural_salt(); salt != 0) hash::combine(h, salt);
    }
    hash::combine(h, salted_hash(right));
    auto result = EvalExpr{EvalOp::Product,          //
                           type,                     //
                           expr,                     //
                           left->canon_indices(),    //
                           left->canon_transform(),  //
                           h,                        //
                           nullptr};

    return EvalExprNode{std::move(result), std::move(left), std::move(right)};
  }
}

namespace {

// Unary Re/Im wrapper over the shared inner subtree: EvalOp::RealPart or
// ImagPart, ResultType::Scalar, Constant{1} sentinel right child (the
// FullBinaryNode "every non-leaf has two children" invariant; evaluate
// ignores it for these ops). Node hash = the inner child's salted hash
// combined with the op, so Re(s), Im(s) and bare s occupy distinct slots
// while the inner subtree itself stays on its own shared slot.
EvalExprNode binarize_re_im(ExprPtr const& inner, EvalOp op,
                            IndexSet const& uncontract,
                            const BinarizationOptions& opts,
                            std::size_t& node_counter, bool shared_counter,
                            detail::InlineContext* inline_ctx) {
  // A wrapper at the summand root, or whose product siblings are all
  // scalars, has its inner contraction nodes as the summand's DP nodes
  // (the optimizer optimizes the inner and records its batch axes under the
  // summand): share the node counter. Otherwise the inner is opaque to the
  // single-term optimizer (like a Sum factor) -- private counter, no axes.
  EvalExprNode inner_node = [&]() {
    if (shared_counter)
      return impl::binarize(inner, uncontract, opts, node_counter, inline_ctx);
    BinarizationOptions inner_opts = opts;
    inner_opts.node_batch_axes.clear();
    std::size_t inner_counter = 0;
    return impl::binarize(inner, uncontract, inner_opts, inner_counter,
                          inline_ctx);
  }();
  // Result::real_part/imag_part exist for scalar results only, and the
  // exporters have no form for the node either, so a tensor-valued wrapper is
  // refused here rather than at evaluation
  if (inner_node->is_tensor())
    throw Exception(
        "binarize: a Re/Im wrapper over a tensor-valued expression has no "
        "evaluation; only the real or imaginary part of a scalar-valued "
        "expression is evaluated");
  auto h = inner_node->hash_value();
  if (auto salt = inner_node->canon_transform().structural_salt(); salt != 0)
    hash::combine(h, salt);
  hash::combine(h, static_cast<size_t>(op));
  // the inner phase hoists through the projection (Re(-x) = -Re(x))
  EvalExpr wrap{op,
                ResultType::Scalar,
                detail::make_variable(),
                {},
                CanonTransform{.phase = inner_node->canon_phase()},
                h,
                nullptr};
  EvalExprNode sentinel{EvalExpr{Constant{1}}};
  return EvalExprNode{std::move(wrap), std::move(inner_node),
                      std::move(sentinel)};
}

/// slot occurrences (bra / ket / aux, not protos) of every index across the
/// leaves of \p e; a Sum contributes its first summand (every summand has the
/// same externals), a Re/Im wrapper nothing (scalar-valued: its indices are
/// all contracted inside it)
void count_slot_occurrences(ExprPtr const& e, container::map<Index, int>& cnt) {
  if (e->is<Tensor>()) {
    auto const& t = e->as<Tensor>();
    for (auto const& ix : t.bra()) ++cnt[ix];
    for (auto const& ix : t.ket()) ++cnt[ix];
    for (auto const& ix : t.aux()) ++cnt[ix];
  } else if (e->is<Sum>()) {
    auto const& s = e->as<Sum>().summands();
    if (!s.empty()) count_slot_occurrences(s.front(), cnt);
  } else if (e->is<Product>()) {
    for (auto const& f : e->as<Product>().factors())
      count_slot_occurrences(f, cnt);
  }
}

/// the flavour-blind key of an index: its full label (protos included) with
/// the Kramers flavour marks removed, shared by the two partners of a pair
std::wstring flavour_blind_label(Index const& ix) {
  std::wstring s(ix.full_label());
  std::erase_if(s, [](wchar_t c) { return c == L'↑' || c == L'↓'; });
  return s;
}

/// Phase 2a (mpqc doc/dev/specs/2026-09-18-union-axis-time-reversal-fold.md):
/// a Product / Sum whose flavoured externals (after the Kramers-blind erasure
/// of the pair labels) are down-majority -- a tie resolved by the flavour
/// string in the flavour-blind canonical order of the externals, so exactly
/// one of two partners folds -- and whose leaves are all time-reversal
/// symmetric is the time-reversal image of its flipped spelling: the flipped
/// expression (the canonical partner, shared with the partner family) is
/// binarized and wrapped in a KramersFlip over the union free legs with phase
/// (-1)^{n_down}. Null when the fold does not apply.
std::optional<EvalExprNode> maybe_kramers_fold(ExprPtr const& expr,
                                               IndexSet const& uncontract,
                                               BinarizationOptions const& opts,
                                               std::size_t& node_counter) {
  auto const isr = get_default_context().index_basis_registry();
  if (!isr) return std::nullopt;
  container::svector<ExprPtr> leaves;
  bool all_tr = true;
  expr->visit(
      [&](ExprPtr const& x) {
        if (!x->is<Tensor>()) return;
        leaves.push_back(x);
        all_tr = all_tr && x->as<Tensor>().kramers_symmetry() ==
                               KramersSymmetry::TimeReversal;
      },
      /*atoms_only=*/true);
  if (!all_tr || leaves.empty()) return std::nullopt;

  container::map<Index, int> cnt;
  count_slot_occurrences(expr, cnt);
  // the blind pair labels (kramers_blind.hpp): the node's value does not
  // depend on their flavour, so they are not flavoured externals here
  auto const blind = opts.kramers_blindness.active()
                         ? eval::blind_indices(leaves, opts.kramers_blindness)
                         : container::set<Index>{};
  auto const down = [&isr](Index const& ix) {
    return !isr->kramers_canonical(ix.space());
  };
  // the flavoured externals: used once across the leaves or kept
  // uncontracted; the union legs, the spin-free indices and the blind pair
  // labels do not count
  container::svector<Index> flav;
  for (auto const& [ix, n] : cnt) {
    if (n != 1 && !uncontract.contains(ix)) continue;
    // a nested (proto-carrying) union axis cannot be flipped by
    // Result::kramers_flip, which acts on the outer modes
    if (ix.has_proto_indices() && kramers_union_index(ix, *isr))
      return std::nullopt;
    if (blind.contains(ix) || !isr->kramers_partner(ix.space())) continue;
    flav.push_back(ix);
  }
  if (flav.empty()) return std::nullopt;
  auto const n_down = std::count_if(flav.begin(), flav.end(), down);
  auto const n_up = static_cast<std::ptrdiff_t>(flav.size()) - n_down;
  bool noncanonical = n_down > n_up;
  if (n_down == n_up) {
    std::sort(flav.begin(), flav.end(), [](Index const& x, Index const& y) {
      return flavour_blind_label(x) < flavour_blind_label(y);
    });
    std::wstring own, flipped;
    for (auto const& ix : flav) {
      own += down(ix) ? L'b' : L'a';
      flipped += down(ix) ? L'a' : L'b';
    }
    noncanonical = flipped < own;
  }
  if (!noncanonical) return std::nullopt;

  // the canonical partner: every flavoured index occurrence flipped, the
  // pair labels inside unflavoured (union) composites included
  auto flipped_expr = expr->clone();
  flipped_expr->visit(
      [](ExprPtr& x) {
        if (!x->is<Tensor>()) return;
        auto& t = x->as<Tensor>();
        kramers_flip_slots_deep(t);
      },
      /*atoms_only=*/true);
  IndexSet flipped_uncontract;
  for (auto const& ix : uncontract)
    flipped_uncontract.emplace(kramers_flipped_deep(ix, *isr));
  // The optimizer's per-node batch annotations (node_batch_axes) name the
  // family's own indices. The inner tree is binarized from the flipped
  // spelling, so the entries it consumes -- from node_counter on, in the
  // same left-first post-order -- follow the flip; a flavourless axis (the
  // DF auxiliary index) is its own image. Without this the inner nodes bind
  // none of their sliced modes under a batch loop over a flavoured space and
  // are built whole against sliced partners.
  BinarizationOptions fopts = opts;
  for (std::size_t n = node_counter; n < fopts.node_batch_axes.size(); ++n) {
    for (auto& [ix, kind] : fopts.node_batch_axes[n].axes)
      ix = kramers_flipped_deep(ix, *isr);
    for (auto& [ix, kind] : fopts.node_batch_axes[n].opened_here)
      ix = kramers_flipped_deep(ix, *isr);
  }
  auto inner =
      impl::binarize(flipped_expr, flipped_uncontract, fopts, node_counter);
  SEQUANT_ASSERT(inner->is_tensor());
  // the union free legs as OUTER mode positions (the proto-free indices in
  // canonical order, see EvalExpr::indices_annot)
  container::svector<std::size_t> modes;
  std::size_t k = 0;
  for (auto const& ix : inner->canon_indices()) {
    if (ix.has_proto_indices()) continue;
    if (kramers_union_index(ix, *isr)) modes.push_back(k);
    ++k;
  }
  auto const phase = static_cast<std::int8_t>((n_down % 2) ? -1 : 1);
  Tensor denoted = inner->as_tensor();
  kramers_flip_slots_deep(denoted);
  return make_kramers_flip_node(std::move(inner), std::move(modes), phase,
                                std::move(denoted));
}

/// \return the left-folded chain of Sum nodes over the summands of the Sum
///         on the rhs of \p res, each binarized with the head's indices
///         \p uncontract uncontracted; a summand that does not supply every
///         index of the head (see detail::supplied_result_indices; a
///         symmetrizer factor supplies its indices, as the binarized summand
///         carries them) is wrapped in an EvalOp::Broadcast node over the
///         head's indices
/// \throw Exception if a summand lacks an aux index of the head
EvalExprNode binarize_broadcast_sum(ResultExpr const& res,
                                    IndexSet const& uncontract,
                                    const BinarizationOptions& opts,
                                    std::size_t& node_counter,
                                    detail::InlineContext* inline_ctx) {
  SEQUANT_ASSERT(res.expression()->is<Sum>());
  auto const head_indices = res.indices() | ranges::to<EvalExpr::index_vector>;
  std::vector<EvalExprNode> summands;
  for (ExprPtr const& summand : res.expression()->as<Sum>().summands()) {
    auto node =
        impl::binarize(summand, uncontract, opts, node_counter, inline_ctx);
    auto const supplied = detail::supplied_result_indices(res, *summand);
    if (supplied.size() != head_indices.size()) {
      for (Index const& ix : res.aux())
        if (ix.nonnull() && !supplied.contains(ix))
          throw Exception("binarize: cannot broadcast over aux index " +
                          toUtf8(ix.full_label()));
      // e.g. a trace inside the summand: its mode has no place in the result
      for (Index const& ix : node->canon_indices())
        if (std::ranges::find(head_indices, ix) == head_indices.end())
          throw Exception("binarize: summand " +
                          toUtf8(io::serialization::to_string(summand)) +
                          " of a broadcast Sum carries index " +
                          toUtf8(ix.full_label()) +
                          " that is not an index of the result");
      // a broadcast is linear: it carries its operand's phase
      std::int8_t const phase = node->canon_phase();
      node = make_unary_node(EvalOp::Broadcast, std::move(node), Constant{1},
                             detail::make_tensor(res.result_as_tensor(),
                                                 /*with_symm=*/false, opts),
                             head_indices, phase);
    }
    summands.push_back(std::move(node));
  }
  return sum_chain(std::move(summands), opts);
}

}  // namespace

EvalExprNode make_kramers_flip_node(EvalExprNode inner,
                                    container::svector<std::size_t> modes,
                                    std::int8_t phase, Tensor denoted) {
  SEQUANT_ASSERT(inner->result_type() == ResultType::Tensor);
  auto const isr = get_default_context().index_basis_registry();
  auto h = inner->hash_value();
  if (auto salt = inner->canon_transform().structural_salt(); salt != 0)
    hash::combine(h, salt);
  hash::combine(h, static_cast<size_t>(EvalOp::KramersFlip));
  for (auto m : modes) hash::combine(h, m);
  hash::combine(h, static_cast<std::int64_t>(phase));
  // the wrapper's labels: the child's layout with every flavoured index
  // flipped (the denoted spelling)
  auto ixs = inner->canon_indices();
  if (isr) kramers_flip_deep(ixs, *isr);
  hash::combine(h, EvalExpr::layout_fingerprint_of(ixs));
  // the child's phase / conj hoist through F (linear, commutes with conj), as
  // the inner phase hoists through Re/Im in binarize_re_im
  auto const& itr = inner->canon_transform();
  EvalExpr wrap{EvalOp::KramersFlip,
                ResultType::Tensor,
                ex<Tensor>(std::move(denoted)),
                std::move(ixs),
                CanonTransform{.phase = itr.phase, .conj = itr.conj},
                h,
                nullptr};
  wrap.set_kramers_flip(std::move(modes), phase);
  if (inner->has_identity_erasure()) {
    auto id = inner->identity_indices();
    if (isr) kramers_flip_deep(id, *isr);
    wrap.set_identity_indices(std::move(id));
  }
  // Batch annotations: the wrapper is the family's root in its own spelling.
  // It is sliced where its operand is on the External batch axes, flipped
  // back to that spelling, and it is the site that opens their loops (an
  // External loop opens at the term root, which the fold moved up by one
  // node). A Contracted axis is reduced inside the flip and stays with its
  // node. The use count and the order-aware gate are the operand's.
  {
    using axes_t = container::svector<std::pair<Index, BatchModeType>>;
    auto const image = [&](Index const& ix) {
      return isr ? kramers_flipped_deep(ix, *isr) : ix;
    };
    axes_t mask, opens, inner_opens;
    for (auto const& [ix, kind] : inner->node_slice_mask())
      if (kind == BatchModeType::External) mask.push_back({image(ix), kind});
    for (auto const& [ix, kind] : inner->batch_loops_opened_here()) {
      if (kind == BatchModeType::External)
        opens.push_back({image(ix), kind});
      else
        inner_opens.push_back({ix, kind});
    }
    if (!mask.empty()) wrap.set_node_slice_mask(std::move(mask));
    if (!opens.empty()) {
      wrap.set_batch_loops_opened_here(std::move(opens));
      inner->set_batch_loops_opened_here(std::move(inner_opens));
    }
    wrap.set_batch_effective_count(inner->batch_effective_count());
    wrap.set_batch_order_aware(inner->batch_order_aware());
    // A held family (NodeBatchAnnotation::root_scope) is held as its root,
    // the wrapper, like the loops it opens: produced at the root scope in
    // batches of its own. The operand runs inside those loops, on their
    // images; left root-scoped, it would drop them and be built whole into
    // every batch of the wrapper.
    if (inner->root_scope()) {
      wrap.set_root_scope(true);
      inner->set_root_scope(false);
    }
  }
  EvalExprNode sentinel{EvalExpr{Constant{1}}};
  return EvalExprNode{std::move(wrap), std::move(inner), std::move(sentinel)};
}

namespace detail {

namespace {

/// \return true if slots \p a and \p b have the same rank and, in every
///         slot, the same index space and number of proto indices
template <typename A, typename B>
bool same_spaces(A const& a, B const& b) {
  return std::ranges::equal(a, b, [](Index const& x, Index const& y) {
    return x.space() == y.space() &&
           x.proto_indices().size() == y.proto_indices().size();
  });
}

/// \return true if \p x and \p y have the same bra, ket and aux ranks and
///         slots alike in every position (see same_spaces)
template <typename X, typename Y>
bool same_slot_spaces(X const& x, Y const& y) {
  return same_spaces(x.bra(), y.bra()) && same_spaces(x.ket(), y.ket()) &&
         same_spaces(x.aux(), y.aux());
}

/// \return true if \p x with bra and ket swapped has the slot spaces of \p y
template <typename X, typename Y>
bool swapped_slot_spaces(X const& x, Y const& y) {
  return same_spaces(x.ket(), y.bra()) && same_spaces(x.bra(), y.ket()) &&
         same_spaces(x.aux(), y.aux());
}

/// \return true if two heads cannot be told apart by the leaves naming them:
///         the same shape, or, if either is bra-ket symmetric, the same shape
///         with bra and ket swapped
bool same_shape(ResultExpr const& x, ResultExpr const& y) {
  if (x.produces_tensor() != y.produces_tensor()) return false;
  if (same_slot_spaces(x, y)) return true;
  return (x.braket_symmetry() == BraKetSymmetry::Symm ||
          y.braket_symmetry() == BraKetSymmetry::Symm) &&
         swapped_slot_spaces(x, y);
}

}  // namespace

/// The definitions of a system of equations and the state of inlining them;
/// see binarize(std::span<const ResultExpr>, const BinarizationOptions&).
struct InlineContext {
  /// \param system the equations
  /// \param consumed receives true for every equation inlined somewhere
  InlineContext(std::span<const ResultExpr> system,
                container::svector<bool>& consumed)
      : system_(system), consumed_(consumed), fresh_([this](Index const& ix) {
          return !used_labels_.contains(std::wstring(ix.label()));
        }) {
    for (std::size_t k = 0; k != system_.size(); ++k) {
      ResultExpr const& res = system_[k];
      if (!res.has_label())
        throw Exception("inline: every equation needs a labelled head");
      auto& same_label = by_label_[res.label()];
      for (std::size_t j : same_label)
        if (same_shape(system_[j], res))
          throw Exception("inline: duplicate definition of " +
                          toUtf8(res.label()));
      same_label.push_back(k);
      heads_.push_back(res.produces_tensor() ? res.result_as_tensor()
                                             : Tensor{});

      auto use = [this](Index const& ix) {
        used_labels_.emplace(ix.label());
        for (auto const& p : ix.proto_indices())
          used_labels_.emplace(p.label());
      };
      for (auto const& ix : res.indices()) use(ix);
      for (auto const& ix : get_used_indices(res.expression())) use(ix);
    }
  }

  InlineContext(InlineContext const&) = delete;
  InlineContext& operator=(InlineContext const&) = delete;

  /// a Tensor leaf naming the head of equation \c k
  struct TensorMatch {
    std::size_t k;
    /// the leaf spells the head with bra and ket swapped
    bool swapped;
  };

  /// \return the equation whose tensor head \p leaf names, if any; a leaf
  ///         that spells a bra-ket symmetric head with bra and ket swapped
  ///         names it too, unless another head with its label matches it as
  ///         written
  /// \throw Exception if \p leaf matches a head but not its symmetries, or
  ///        spells a conjugate-symmetric head swapped
  std::optional<TensorMatch> match(Tensor const& leaf) const {
    auto const it = by_label_.find(std::wstring(leaf.label()));
    if (it == by_label_.end()) return std::nullopt;
    auto const matched = [&](std::size_t k, bool swapped) {
      Tensor const& head = heads_[k];
      if (leaf.symmetry() != head.symmetry() ||
          leaf.braket_symmetry() != head.braket_symmetry() ||
          leaf.column_symmetry() != head.column_symmetry())
        throw Exception(
            "inline: leaf " + toUtf8(io::serialization::to_string(leaf)) +
            " names head " + toUtf8(io::serialization::to_string(head)) +
            " but declares different symmetries; use result_as_tensor()");
      return TensorMatch{.k = k, .swapped = swapped};
    };
    for (std::size_t k : it->second)
      if (system_[k].produces_tensor() && same_slot_spaces(leaf, heads_[k]))
        return matched(k, false);
    for (std::size_t k : it->second) {
      if (!system_[k].produces_tensor()) continue;
      Tensor const& head = heads_[k];
      // a swapped spelling names the same object only if bra-ket symmetric
      if (!swapped_slot_spaces(leaf, head) ||
          head.braket_symmetry() == BraKetSymmetry::Nonsymm)
        continue;
      if (head.braket_symmetry() == BraKetSymmetry::Conjugate)
        throw Exception(
            "inline: bra-ket-swapped use of the conjugate-symmetric head " +
            toUtf8(head.label()) +
            " is not supported; define its conjugate as its own equation");
      return matched(k, true);
    }
    return std::nullopt;
  }

  /// \return the equation whose scalar head \p leaf names, if any
  /// \throw Exception if \p leaf is conjugated and names a scalar head
  std::optional<std::size_t> match(Variable const& leaf) const {
    auto const it = by_label_.find(std::wstring(leaf.label()));
    if (it == by_label_.end()) return std::nullopt;
    for (std::size_t k : it->second) {
      if (system_[k].produces_tensor()) continue;
      if (leaf.conjugated())
        throw Exception("inline: conjugated use of head " +
                        toUtf8(leaf.label()) +
                        " is not supported; define its conjugate as its own "
                        "equation");
      return k;
    }
    return std::nullopt;
  }

  /// \return the tree of equation \p k, with every definition inlined
  EvalExprNode binarize_equation(std::size_t k, BinarizationOptions const& opts,
                                 std::size_t& node_counter) {
    return binarize_guarded(k, system_[k], opts, node_counter);
  }

  /// \return the tree of equation \p k as a factor in place of \p leaf (null
  ///         for a Variable leaf): its head's indices renamed to \p leaf's
  ///         (the head's bra to the leaf's ket and vice versa if \p swapped)
  ///         and every other index of its rhs to a fresh one; not stamped with
  ///         \p opts.node_batch_axes
  EvalExprNode inline_definition(std::size_t k, Tensor const* leaf,
                                 BinarizationOptions const& opts,
                                 bool swapped = false) {
    consumed_[k] = true;
    ResultExpr const& def = system_[k];

    container::map<Index, Index> renaming;
    Tensor head;
    if (leaf) {
      head = heads_[k];
      auto map_slots = [&renaming](auto const& from, auto const& to) {
        SEQUANT_ASSERT(std::ranges::size(from) == std::ranges::size(to));
        auto t = std::ranges::begin(to);
        for (auto const& ix : from) {
          if (!ix.nonnull()) {
            ++t;
            continue;
          }
          auto const [it, inserted] = renaming.emplace(ix, *t);
          if (!inserted && it->second != *t)
            throw Exception("inline: a leaf names head index " +
                            toUtf8(ix.full_label()) + " by two indices");
          ++t;
        }
      };
      if (swapped) {
        map_slots(head.bra(), leaf->ket());
        map_slots(head.ket(), leaf->bra());
      } else {
        map_slots(head.bra(), leaf->bra());
        map_slots(head.ket(), leaf->ket());
      }
      map_slots(head.aux(), leaf->aux());
      transform_indices(head, renaming);
    }
    // every other index of the rhs (a dummy, or every index under a scalar
    // head) gets a fresh one, so the subtree cannot collide with the
    // consumer's or another inlined subtree's indices
    container::svector<Index> dummies;
    for (auto const& ix : get_used_indices(def.expression()))
      if (!renaming.contains(ix)) dummies.push_back(ix);
    for (auto const& ix : dummies) {
      Index f = fresh_.make(ix.drop_proto_indices());
      used_labels_.emplace(f.label());
      renaming.emplace(ix, std::move(f));
    }
    // the proto indices of a renamed dummy follow the renaming
    for (auto const& ix : dummies) {
      if (!ix.has_proto_indices()) continue;
      container::vector<Index> protos;
      for (auto const& p : ix.proto_indices()) {
        auto const it = renaming.find(p);
        protos.push_back(it == renaming.end() ? p : it->second);
      }
      Index& f = renaming.at(ix);
      f = Index(Index(f), std::move(protos), ix.symmetric_proto_indices());
    }

    ExprPtr rhs = transform_expr(def.expression(), renaming);
    ResultExpr const renamed =
        leaf ? ResultExpr(head, std::move(rhs))
             : ResultExpr(def.result_as_variable(), std::move(rhs));
    BinarizationOptions sub_opts = opts;
    sub_opts.node_batch_axes.clear();
    std::size_t node_counter = 0;
    auto tree = binarize_guarded(k, renamed, sub_opts, node_counter);
    tree->set_equation_boundary(true);
    return tree;
  }

 private:
  /// binarizes \p res, the (renamed) equation \p k, with \p k marked active
  /// \throw Exception if \p k is active already
  EvalExprNode binarize_guarded(std::size_t k, ResultExpr const& res,
                                BinarizationOptions const& opts,
                                std::size_t& node_counter) {
    if (!active_.emplace(k).second)
      throw Exception("inline: cyclic definition of " +
                      toUtf8(system_[k].label()));
    auto tree = impl::binarize(res, opts, node_counter, this);
    active_.erase(k);
    return tree;
  }

  std::span<const ResultExpr> system_;
  container::svector<bool>& consumed_;
  /// head label -> the equations with that label
  container::map<std::wstring, container::svector<std::size_t>> by_label_;
  /// the head of every equation as a Tensor (empty for a scalar head)
  container::svector<Tensor> heads_;
  /// the equations whose trees are being built
  container::set<std::size_t> active_;
  /// the labels of every index of the system and of every fresh index
  container::set<std::wstring> used_labels_;
  IndexFactory fresh_;
};

}  // namespace detail

namespace impl {

EvalExprNode binarize(ExprPtr const& expr, IndexSet const& uncontract,
                      const BinarizationOptions& opts,
                      std::size_t& node_counter,
                      detail::InlineContext* inline_ctx) {
  if (expr->is<RealPart>())
    return binarize_re_im(expr->as<RealPart>().inner(), EvalOp::RealPart,
                          uncontract, opts, node_counter,
                          /*shared_counter=*/true, inline_ctx);

  if (expr->is<ImagPart>())
    return binarize_re_im(expr->as<ImagPart>().inner(), EvalOp::ImagPart,
                          uncontract, opts, node_counter,
                          /*shared_counter=*/true, inline_ctx);

  if (opts.kramers_fold_intermediates && opts.kramers_fold_this &&
      (expr->is<Sum>() || expr->is<Product>()))
    if (auto folded = maybe_kramers_fold(expr, uncontract, opts, node_counter))
      return std::move(*folded);

  if (expr->is<Constant>())  //
    return binarize(expr->as<Constant>());

  if (expr->is<Variable>()) {
    auto const& v = expr->as<Variable>();
    if (inline_ctx)
      if (auto const k = inline_ctx->match(v))
        return inline_ctx->inline_definition(*k, nullptr, opts);
    return binarize(v);
  }

  if (expr->is<Tensor>()) {
    auto const& t = expr->as<Tensor>();
    if (inline_ctx)
      if (auto const m = inline_ctx->match(t))
        return inline_ctx->inline_definition(m->k, &t, opts, m->swapped);
    return binarize(t, opts);
  }

  if (expr->is<Sum>())  //
    return binarize(expr->as<Sum>(), uncontract, opts, node_counter,
                    inline_ctx);

  if (expr->is<Product>())  //
    return binarize(expr->as<Product>(), uncontract, opts, node_counter,
                    inline_ctx);

  if (expr->is<Power>()) {
    auto const& p = expr->as<Power>();
    if (inline_ctx && p.base()->is<Variable>() &&
        inline_ctx->match(p.base()->as<Variable>()))
      throw Exception("inline: head " +
                      toUtf8(p.base()->as<Variable>().label()) +
                      " cannot be used inside a scalar power; define the "
                      "power as its own equation");
    return binarize(p);
  }

  if (expr->is<TensorPower>())  //
    return binarize(expr->as<TensorPower>(), uncontract, opts, node_counter,
                    inline_ctx);

  throw Exception("Encountered unsupported expression in binarize.");
}

EvalExprNode binarize(ResultExpr const& res, const BinarizationOptions& opts,
                      std::size_t& node_counter,
                      detail::InlineContext* inline_ctx) {
  // collect result indices so they are not contracted in the expression tree
  IndexSet uncontract;
  for (auto&& ix : res.indices()) uncontract.emplace(ix);

  // only the summands of a Sum broadcast (see is_valid(const ResultExpr&))
  if (!res.expression()->is<Sum>()) {
    auto const supplied =
        detail::supplied_result_indices(res, *res.expression());
    std::string missing;
    for (Index const& ix : res.indices())
      if (!supplied.contains(ix))
        missing += (missing.empty() ? "" : ", ") + toUtf8(ix.full_label());
    if (!missing.empty())
      throw Exception(
          "binarize: the right-hand side of " +
          toUtf8(io::serialization::to_string(res.result_as_tensor())) +
          " lacks head indices " + missing +
          "; broadcast is only defined for a Sum under a head");
  }

  // the root's bra/ket would be positional (see the deprecated
  // binarize(ExprPtr)), but it is overwritten below with
  // res.result_as_tensor(), so the layout is caller-determined
  // the root keeps the head's spelling (see kramers_fold_this)
  BinarizationOptions root_opts = opts;
  root_opts.kramers_fold_this = false;
  EvalExprNode tree =
      res.expression()->is<Sum>()
          ? sequant::binarize_broadcast_sum(res, uncontract, root_opts,
                                            node_counter, inline_ctx)
          : binarize(res.expression(), uncontract, root_opts, node_counter,
                     inline_ctx);

  const bool is_scalar =
      res.bra().empty() && res.ket().empty() && res.aux().empty();

  if (tree.size() < 2) {
    // We want to have a result node with the result from the ResultExpr.
    // In order for that to work, we need a dedicated result node in the first
    // place. Hence, we adapt the represented expression for terminals to be
    // that terminal multiplied by 1.
    EvalExpr result = is_scalar ? *sequant::binarize(res.result_as_variable())
                                : *sequant::binarize(res.result_as_tensor());
    EvalOpSetter{}.set(result, EvalOp::Product);

    tree = EvalExprNode(std::move(result), std::move(tree),
                        sequant::binarize(Constant(1)));
  }
  SEQUANT_ASSERT(tree.size() > 1);

  if (is_scalar) {
    if (res.has_label()) {
      tree->expr()->as<Variable>().set_label(res.label());
    }
  } else {
    tree->expr()->as<Tensor>() = res.result_as_tensor();
    // the erased identity spelling follows the respelled head
    tree->refresh_identity_tensor();
  }

  return tree;
}

container::svector<EvalExprNode> binarize_system(
    std::span<const ResultExpr> system, const BinarizationOptions& opts,
    container::svector<bool>& consumed) {
  // node_batch_axes annotates the nodes of one term
  if (!opts.node_batch_axes.empty())
    throw Exception(
        "binarize(system): node_batch_axes cannot describe several equations; "
        "stamp the returned trees instead");
  consumed.assign(system.size(), false);
  detail::InlineContext ctx(system, consumed);
  container::svector<EvalExprNode> trees;
  for (std::size_t k = 0; k != system.size(); ++k) {
    std::size_t node_counter = 0;
    trees.emplace_back(ctx.binarize_equation(k, opts, node_counter));
  }
  return trees;
}

}  // namespace impl

}  // namespace sequant
