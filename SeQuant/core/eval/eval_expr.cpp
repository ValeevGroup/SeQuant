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
#include <range/v3/algorithm/find.hpp>
#include <range/v3/functional/not_fn.hpp>
#include <range/v3/range/operations.hpp>
#include <range/v3/view/filter.hpp>
#include <range/v3/view/iota.hpp>
#include <range/v3/view/join.hpp>
#include <range/v3/view/move.hpp>
#include <range/v3/view/transform.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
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

}  // namespace

namespace detail {
inline constexpr std::wstring_view label_tensor{L"I"};
inline constexpr std::wstring_view label_scalar{L"Z"};

/// the symmetries of an intermediate that is given none
inline constexpr TensorSymmetries no_symmetries{
    .perm = Symmetry::Nonsymm,
    .braket = BraKetSymmetry::Nonsymm,
    .column = ColumnSymmetry::Nonsymm};

/// sorts the indices in @p slots ; an empty slot (a null index) stays where it
/// is, so that no bra slot and its matching ket slot become empty both
void sort_indices(std::ranges::range auto& slots) {
  Index::index_vector indices;
  for (Index const& index : slots)
    if (index.nonnull()) indices.push_back(index);
  std::ranges::sort(indices);
  auto next = indices.begin();
  for (Index& index : slots)
    if (index.nonnull()) index = std::move(*next++);
}

/// @param syms the symmetries of the intermediate, without variances
/// @param variances_of maps the indices of the bra, ket and aux slots of the
/// intermediate to the variances of those slots
template <std::ranges::range Bra, std::ranges::range Ket,
          std::ranges::range Aux, typename VariancesOf>
ExprPtr make_tensor(const BinarizationOptions& opts, bra<Bra> b, ket<Ket> k,
                    aux<Aux> a, TensorSymmetries syms,
                    VariancesOf const& variances_of) {
  // This function is creating intermediate tensors, which don't come with
  // an externally provided "correct"/canonical order of its indices.
  // Hence, we are free to define our own canonical order, which we
  // conveniently set to the indices being sorted in each group.
  if (opts.merge_indices) {
    using std::ranges::begin;
    using std::ranges::end;

    Index::index_vector indices;
    indices.insert(indices.end(), begin(b), end(b));
    indices.insert(indices.end(), begin(k), end(k));
    indices.insert(indices.end(), begin(a), end(a));

    std::ranges::sort(indices);
    const Index::index_vector none;
    syms.variance = variances_of(none, none, indices);
    return ex<Tensor>(label_tensor, bra(), ket(), aux(std::move(indices)),
                      syms);
  } else {
    sort_indices(b);
    sort_indices(k);
    sort_indices(a);

    syms.variance = variances_of(b, k, a);
    return ex<Tensor>(label_tensor, std::move(b), std::move(k), std::move(a),
                      syms);
  }
}

template <std::ranges::range Bra, std::ranges::range Ket,
          std::ranges::range Aux, typename VariancesOf>
ExprPtr make_tensor_wo_symmetries(const BinarizationOptions& opts, bra<Bra>&& b,
                                  ket<Ket>&& k, aux<Aux>&& a,
                                  VariancesOf const& variances_of) {
  return make_tensor<Bra, Ket, Aux, VariancesOf>(opts, b, k, a, no_symmetries,
                                                 variances_of);
}

/// @return a function that gives an intermediate made of the indices of
/// @p t the variances of its slots: each index brings the variance of its
/// slot of @p t
auto variances_of_indices_of(Tensor const& t) {
  return [&t](auto const& b, auto const& k, auto const& a) {
    return t.slot_variances_of(b, k, a);
  };
}

/// @param tensors a range of pointers to Tensor objects
/// @return a function that gives an intermediate made of the indices of
/// @p tensors the variances of its slots: each index brings the variance of
/// its slot of a tensor, and one that tensors hold in slots of different
/// variance has none
template <std::ranges::forward_range Tensors>
auto variances_of_indices_of(Tensors const& tensors) {
  return [&tensors](auto const& b, auto const& k, auto const& a) {
    container::svector<SlotVariances> sources;
    for (Tensor const* t : tensors)
      if (t->slot_variances().specified())
        sources.push_back(t->slot_variances_of(b, k, a));
    SlotVariances result;
    auto common = [&](SlotVarianceList SlotVariances::*list, std::size_t size) {
      for (std::size_t slot = 0; slot != size; ++slot) {
        CommonSlotVariance common;
        for (auto const& source : sources) common.add((source.*list)[slot]);
        if (common.get() != SlotVariance::Unspecified)
          (result.*list).set(slot, common.get());
      }
    };
    common(&SlotVariances::bra, std::ranges::size(b));
    common(&SlotVariances::ket, std::ranges::size(k));
    common(&SlotVariances::aux, std::ranges::size(a));
    return result;
  };
}

/// an intermediate with the slots of @p t and no symmetry
ExprPtr make_tensor_wo_symmetries(Tensor const& t,
                                  const BinarizationOptions& opts) {
  return make_tensor_wo_symmetries(opts, bra(t.bra()), ket(t.ket()),
                                   aux(t.aux()), variances_of_indices_of(t));
}

ExprPtr make_tensor(Tensor const& t, bool with_symm,
                    const BinarizationOptions& opts) {
  // carrying the symmetries means carrying the traits: the intermediate's
  // field-dependent symmetries are derived from them and its own slots
  return make_tensor(opts, bra(t.bra()), ket(t.ket()), aux(t.aux()),
                     with_symm ? t.symmetries() : no_symmetries,
                     variances_of_indices_of(t));
}

ExprPtr make_variable() { return ex<Variable>(label_scalar); }

}  // namespace detail

std::string EvalExpr::indices_annot() const noexcept {
  if (!is_tensor()) return {};
  return indices_annot(canon_indices_);
}

std::string EvalExpr::indices_annot(index_vector const& indices) {
  using ranges::views::filter;

  auto outer = csv_labels(indices  //
                          | filter(ranges::not_fn(&Index::has_proto_indices)));

  auto inner = csv_labels(indices  //
                          | filter(&Index::has_proto_indices));

  return outer + (inner.empty() ? "" : (";" + inner));
}

std::size_t EvalExpr::layout_fingerprint() const noexcept {
  if (layout_fingerprint_) return *layout_fingerprint_;
  layout_fingerprint_ = layout_fingerprint_of(canon_indices_);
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
      // symmetric proto-indices are a set: their ids enter in an order that
      // does not depend on how the indices are labeled
      container::svector<std::size_t> proto_ids;
      for (auto const& p : ix.proto_indices()) proto_ids.push_back(id_of(p));
      if (ix.symmetric_proto_indices()) std::ranges::sort(proto_ids);
      hash::combine(fp, proto_ids.size());
      for (auto const id : proto_ids) hash::combine(fp, id);
    }
  };
  walk(false);
  walk(true);
  return fp;
}

EvalExpr::index_vector const& EvalExpr::canon_indices() const noexcept {
  return canon_indices_;
}

namespace {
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

/// Respells a leaf tensor as the block-canonical array a provider serves and
/// returns the retrieval transform: the state channels (decode_leaf_states)
/// composed with the block canonicalization's phase. The whole transform is
/// applied to the provider's array on retrieval, so the written spelling's
/// value -- sign and all -- is what the engine hands up. A bra<->ket exchange
/// that costs a sign is not folded (`fold_signed_braket = false`), so the two
/// orientations of such a tensor are separate spellings, each asked of the
/// provider as written.
CanonTransform normalize_leaf(Tensor& t) {
  const CanonTransform tr = decode_leaf_states(t);
  const auto block_byproduct =
      TensorBlockCanonicalizer{/*fold_signed_braket=*/false}.apply(t);
  return compose(tr,
                 {.phase = static_cast<std::int8_t>(block_byproduct ? -1 : 1)});
}
}  // namespace

EvalExpr::EvalExpr(Tensor const& tnsr)
    : op_type_{std::nullopt},
      result_type_{ResultType::Tensor},
      expr_{tnsr.clone()} {
  SEQUANT_ASSERT(!tnsr.indices().empty());
  // the stored spelling is the array a leaf provider serves: block-canonical,
  // with the core states decoded into a CanonTransform applied on retrieval.
  // A K-conjugated leaf over a complex basis is the exception the decoder
  // names: its state stays on the stored spelling, that being an array of its
  // own. Every route to one stored spelling lands on one slot.
  canon_transform_ = normalize_leaf(expr_->as<Tensor>());
  respelled_ = true;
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
  } else {
    // Single (protoindex-free) tensor: the block canonicalization is all it
    // takes (no deep tensor-network canonicalization is needed for a tensor
    // that is not itself a network). It normalizes bra<->ket orientation for
    // braket-symmetric tensors, so that equivalent half-tensor forms (e.g.
    // X{a;;x} and X{;a;x}) fold.
    auto const& t = expr_->as<Tensor>();
    hash_value_ = hash_terminal_tensor(t);
    canon_indices_ = t.const_indices() | ranges::to<index_vector>;
  }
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
  respelled_ = true;
  auto& vv = expr_->as<Variable>();
  if (vv.conjugated()) {
    canon_transform_.conj = true;
    const auto sign = vv.conjugate();
    SEQUANT_ENFORCE(sign == 1, "clearing a variable's star consumes no sign");
  }
  hash_value_ = hash::value(vv);
}

EvalExpr::EvalExpr(Power const& p)
    : op_type_{std::nullopt},
      result_type_{ResultType::Scalar},
      expr_{p.clone()} {
  // conj(b^n) = conj(b)^n for integer n: the marker rides the transform
  respelled_ = true;
  auto& pp = expr_->as<Power>();
  if (pp.conjugated()) {
    canon_transform_.conj = true;
    const auto sign = pp.conjugate();
    SEQUANT_ENFORCE(sign == 1, "clearing a power's flag consumes no sign");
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
  return op == EvalOp::RealPart || op == EvalOp::ImagPart ||
         op == EvalOp::Power || op == EvalOp::Broadcast;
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
  // Only a leaf constructor takes states off the spelling it is given: the
  // placeholder of the result of an operation is built in the denoted
  // orientation (see binarize(Product)'s scalar branch) and carries no state.
  auto const tr = leaf_transform();
  if (!tr.conj) return expr_;
  auto e = expr_->clone();
  if (e->is<Variable>()) {
    const auto sign = e->as<Variable>().conjugate();
    SEQUANT_ENFORCE(sign == 1, "re-marking a stored variable consumes no sign");
  } else if (e->is<Power>()) {
    const auto sign = e->as<Power>().conjugate();
    SEQUANT_ENFORCE(sign == 1, "re-marking a stored power consumes no sign");
  } else {
    auto& t = e->as<Tensor>();
    // the '⁺' channel came with the bundle exchange, the '꙳' channel leaves
    // the slots in place -- and the latter is produced by the real-basis arm
    // of the decoder alone
    SEQUANT_ASSERT(tr.braket_swap || t.base_field() == Field::Real);
    const auto sign = tr.braket_swap ? t.adjoint() : t.kconjugate();
    SEQUANT_ENFORCE(sign == 1, "re-marking a stored leaf consumes no sign");
  }
  return e;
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
///       instance (if any), contribute to the hash.
///
template <typename T>
size_t hash_indices(T const& indices) noexcept {
  size_t h = 0;
  for (Index const& idx : indices) {
    hash::combine(h, hash::value(idx.space().type().to_int32()));
    hash::combine(h, hash::value(idx.space().qns().to_int32()));
    if (idx.basis().has_basis_instance())
      hash::combine(h, hash::value(*idx.basis().basis_instance()));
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
  // The leaf hash keys an array by its label, slot layout, slot variances, and
  // states; the symmetry traits are not part of it. Both states are part of the
  // leaf's value identity: a marked spelling is a different array from its
  // unmarked twin with the same slots, so the two must not share a cache slot.
  // The default state adds nothing, so unmarked leaves keep their hash.
  if (tnsr.adjointed() || tnsr.kconjugated())
    hash::combine(h, tnsr.states_code());
  // Over a real basis an Odd-parity array is imaginary while the Even one is
  // real, so the two must not share a cache slot. Even and None add nothing,
  // so the default keys stay.
  if (tnsr.conjugation_symmetry() == ConjugationSymmetry::AntiSymm)
    hash::combine(h, static_cast<std::uint8_t>(tnsr.conjugation_symmetry()));
  // tensors of one label that differ in the variance of a slot hold
  // different data
  if (const auto variances = tnsr.slot_variances(); variances.specified()) {
    hash::combine(h, hash::value(variances.bra.bits()));
    hash::combine(h, hash::value(variances.ket.bits()));
    hash::combine(h, hash::value(variances.aux.bits()));
  }
  return h;
}
}  // namespace

/// Prefix slot hashes of a range of summand hashes: element i is the hash of
/// summands 0..i taken as a multiset, i.e. the slot of the sum node that
/// combines them (the left fold's i-th intermediate). Order-independent: a
/// Sum of the same summands written in another order is the same value. The
/// layout a Sum hands up (its first summand's, see sum_chain) is kept apart by
/// the layout fingerprint every tensor-valued node folds into its hash, so two
/// orders that lay their result out differently still get distinct slots.
/// Computed eagerly and sequentially so that every prefix covers all the
/// summands up to and including its own.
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
  /// the factor's own retrieval transform: its phase is the part of its
  /// orientation that its spelling in the network cannot carry (an index
  /// reorder), and hoistable() of it is the gate an enclosing hoist runs on
  /// (see collect_tensor_factors, binarize(Product))
  CanonTransform transform{};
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
/// The label names the canonical value of the node. If the node denotes its
/// conjugate (see EvalExpr::canon_transform) the tensor is K-conjugated, as
/// the spelling of a conjugated leaf is, so that the network tells a node from
/// its conjugate; for the same reason the tensor has no conjugation parity.
/// The phase of the node, a sign, is not spelled.
///
ExprPtr factor_in_canonical_layout(EvalExprNode const& node) {
  auto const& t = node->as_tensor();
  SEQUANT_ASSERT(!t.adjointed() && !t.kconjugated());
  SEQUANT_ASSERT(!node->canon_transform().braket_swap);
  auto const& layout = node->canon_indices();
  auto const position = [&layout](Index const& ix) {
    auto const it = std::ranges::find(layout, ix);
    SEQUANT_ASSERT(it != layout.end());
    return std::distance(layout.begin(), it);
  };
  std::wstring label{t.label()};
  label += L'#' + std::to_wstring(node->hash_value());
  SlotVariances variances = t.slot_variances();
  // the variance of a slot moves with its index; an empty slot stays where it
  // is
  auto const sorted = [&position, &label](auto const& slots,
                                          SlotVarianceList& variances) {
    auto indices = slots | ranges::to<container::svector<Index>>;
    auto perm = ranges::views::iota(std::size_t{0}, indices.size()) |
                ranges::to<container::svector<std::size_t>>;
    auto const filled = [&indices](std::size_t i) {
      return indices[i].nonnull();
    };
    auto order = perm | ranges::views::filter(filled) |
                 ranges::to<container::svector<std::size_t>>;
    std::ranges::sort(order, std::less{},
                      [&](std::size_t i) { return position(indices[i]); });
    auto next = order.begin();
    for (std::size_t& i : perm)
      if (filled(i)) i = *next++;
    variances = variances.permuted(perm);
    container::svector<Index> result;
    for (std::size_t const i : perm) {
      label += L'.';
      if (filled(i)) label += std::to_wstring(position(indices[i]));
      result.push_back(indices[i]);
    }
    return result;
  };
  auto b = sorted(t.bra(), variances.bra);
  auto k = sorted(t.ket(), variances.ket);
  auto a = sorted(t.aux(), variances.aux);
  // the canonical indices that are in no slot are there only as proto-indices
  // of those that are
  for (std::size_t pos = 0; pos != layout.size(); ++pos) {
    Index const& ix = layout[pos];
    if (ranges::any_of(t.slots(), [&ix](auto const& s) { return s == ix; }))
      continue;
    label += L'.' + std::to_wstring(pos);
    a.push_back(ix);
  }
  Tensor factor(std::move(label), bra(std::move(b)), ket(std::move(k)),
                aux(std::move(a)),
                TensorSymmetries{.perm = t.symmetry(),
                                 .hermiticity = Hermiticity::NonHermitian,
                                 .conjugation_parity = ConjugationParity::None,
                                 .column = t.column_symmetry(),
                                 .variance = variances});
  if (node->canon_transform().conj) {
    const auto sign = factor.kconjugate();
    SEQUANT_ENFORCE(sign == 1, "a star kept at parity None consumes no sign");
  }
  return ex<Tensor>(std::move(factor));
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
///        sub-tree, or, at the root node of the sub-tree of a sum, of a unary
///        operation (see is_unary) or of an inlined equation (see
///        EvalExpr::is_equation_boundary).
///
/// \return the product of the phases of the scalar-valued nodes this walk
///         steps over, which the enclosing product's transform carries. A
///         collected factor hands its phase up on its ExprWithHash, and a
///         Product child's own phase needs no term of its own (its
///         sub-network is part of the flattened one, so its reorder sign is
///         inside that network's canonicalization phase), but a
///         scalar-valued child -- a closed Sum, a Re/Im projection, an
///         inlined scalar equation, a scalar leaf -- is opaque here: it
///         contributes neither a spelling nor a network, only its hash stands
///         for it in that of the product, so the enclosing node is the only
///         place its phase can land.
///
template <typename Rng>
[[nodiscard]] std::int8_t collect_tensor_factors(EvalExprNode const& node,  //
                                                 Rng& collect) {
  static_assert(std::is_same_v<ranges::range_value_t<Rng>, ExprWithHash>);

  // A Sum, a unary node (Power, Broadcast) and an inlined equation each
  // produce a tensor result that enters a parent Product as a single factor --
  // the parent shouldn't recurse past its boundary, just collect the tensor
  // that stands for the node and move on.
  auto const op = node->op_type();
  bool const equation = node->is_equation_boundary();
  if (node->is_tensor() &&
      (!op || *op == EvalOp::Sum || is_unary(*op) || equation)) {
    // A leaf and the head of an inlined equation are tensors as written, known
    // to the network by their labels; a leaf enters in the spelling it denotes
    // (its transform re-materialized syntactically). Any other node enters as
    // a tensor without symmetry that stands for its canonical value.
    bool const as_written = !op || equation;
    // The spelling carries the factor's conj / bra-ket swap but not its phase
    // (a sign is not a spelling), which rides along for the product fold. The
    // phase of an inlined equation does not: its head has the symmetry by
    // which the network accounts for the order of its slots.
    auto transform = node->canon_transform();
    if (equation) transform.phase = 1;
    collect.emplace_back(
        ExprWithHash{.expr = as_written ? node->denoted_expr()
                                        : factor_in_canonical_layout(node),
                     .hash = salted_hash(node),
                     .transform = transform});
    return 1;
  } else if (op == EvalOp::Product && !node.leaf() && !equation) {
    // left before right: the collected order is part of the network's
    // identity, so the two walks are sequenced rather than left to the
    // evaluation order of a product expression
    auto const lhs = collect_tensor_factors(node.left(), collect);
    auto const rhs = collect_tensor_factors(node.right(), collect);
    return static_cast<std::int8_t>(lhs * rhs);
  }
  return node->canon_phase();
}

namespace {
EvalExprNode binarize_re_im(ExprPtr const& inner, EvalOp op,
                            IndexSet const& uncontract,
                            const BinarizationOptions& opts,
                            std::size_t& node_counter, bool shared_counter,
                            detail::InlineContext* inline_ctx);
}  // namespace

EvalExprNode binarize(Constant const& c) { return EvalExprNode{EvalExpr{c}}; }

EvalExprNode binarize(Variable const& v) { return EvalExprNode{EvalExpr{v}}; }

EvalExprNode binarize(Power const& p) { return EvalExprNode{EvalExpr{p}}; }

namespace {

/// Assembles an EvalOp::Power or EvalOp::Broadcast node over \p operand, with
/// a Constant \p sentinel as the right child. The hash is the operand's
/// combined with \p op and, for a Power, the exponent; for a Broadcast, the
/// result's modes and the position among them of each operand mode, so two
/// broadcasts of one operand agree only if they place it alike in the same
/// result shape.
///
/// The part of the operand's transform that the operation commutes with is the
/// transform of the node, the rest is part of the hash, as for a Product. A
/// conjugation without bra<->ket exchange (see hoistable) commutes with a
/// broadcast and with an integer power, an exchange with neither. The sign
/// commutes with a broadcast and, raised to the exponent, with an integer
/// power. A non-integer power commutes with neither: (-x)^e is not -(x^e), and
/// conj(x)^e is not conj(x^e) on the branch cut.
EvalExprNode make_unary_node(EvalOp op, EvalExprNode operand,
                             Constant const& sentinel, ExprPtr expr,
                             EvalExpr::index_vector canon_indices) {
  SEQUANT_ASSERT(op == EvalOp::Power || op == EvalOp::Broadcast);
  auto h = operand->hash_value();
  auto rest = operand->canon_transform();
  CanonTransform transform{.phase = rest.phase, .conj = hoistable(rest)};
  if (op == EvalOp::Power) {
    SEQUANT_ASSERT(sentinel.value().imag() == 0);
    auto const exponent = sentinel.value().real();
    if (denominator(exponent) != 1) {
      transform = {};
      if (rest.phase != 1) hash::combine(h, CanonTransform::phase_salt);
    } else if (numerator(exponent) % 2 == 0) {
      transform.phase = 1;
    }
  }
  if (transform.conj) rest.conj = false;
  if (auto salt = rest.structural_salt(); salt != 0) hash::combine(h, salt);

  hash::combine(h, static_cast<size_t>(op));
  if (op == EvalOp::Power)
    hash::combine(h, hash::value(sentinel.value().real()));
  if (op == EvalOp::Broadcast) {
    hash::combine(h, hash_indices(canon_indices));
    for (Index const& ix : operand->canon_indices()) {
      auto const pos = std::ranges::find(canon_indices, ix);
      SEQUANT_ASSERT(pos != canon_indices.end());
      hash::combine(h, hash::value(static_cast<std::size_t>(
                           std::distance(canon_indices.begin(), pos))));
    }
  }
  // the result layout is part of a tensor-valued node's identity (see
  // layout_fingerprint)
  hash::combine(h, EvalExpr::layout_fingerprint_of(canon_indices));
  EvalExpr node{op,
                ResultType::Tensor,
                std::move(expr),
                std::move(canon_indices),
                transform,
                h,
                nullptr};
  return EvalExprNode{std::move(node), std::move(operand),
                      EvalExprNode{EvalExpr{sentinel}}};
}

}  // namespace

EvalExprNode binarize(Tensor const& t) {
  // The leaf constructor decodes every core state either into a
  // CanonTransform applied on retrieval or onto the array a provider serves
  // (see decode_leaf_states), so a tensor leaf is a leaf.
  return EvalExprNode{EvalExpr{t}};
}

EvalExprNode binarize(TensorPower const& power, IndexSet const& uncontract,
                      const BinarizationOptions& opts,
                      std::size_t& node_counter,
                      detail::InlineContext* inline_ctx) {
  // the core states of a power are those of its base, so the operand carries
  // them
  auto operand =
      impl::binarize(power.base(), uncontract, opts, node_counter, inline_ctx);
  auto const denoted = operand->denoted_expr();
  auto expr = detail::make_tensor_wo_symmetries(denoted->as<Tensor>(), opts);
  auto canon_indices = operand->canon_indices();
  return make_unary_node(EvalOp::Power, std::move(operand),
                         Constant{power.exponent()}, std::move(expr),
                         std::move(canon_indices));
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
  // a summand's phase (its hand-up is the denoted value) hoists the same
  // way: uniform -> a whole-node phase; mixed -> no transform of the
  // unsigned sum (A - B vs A + B), so the negated summands salt the slot
  auto const negated = [](auto&& n) { return n->canon_phase() == -1; };
  bool const hoist_phase =
      !ranges::empty(summands) && ranges::all_of(summands, negated);
  bool const mixed_phase = !hoist_phase && ranges::any_of(summands, negated);
  // A Sum is laid out as its first summand is; where the slots of another
  // summand go in that layout is part of what identifies the summand as well
  auto const& layout = summands.front()->canon_indices();
  auto hvals = summands |
               transform([&layout, hoist_conj, mixed_phase](auto&& n) {
                 auto h = n->hash_value();
                 auto tr = n->canon_transform();
                 if (hoist_conj) tr.conj = false;
                 if (auto salt = tr.structural_salt(); salt != 0)
                   hash::combine(h, salt);
                 if (mixed_phase && n->canon_phase() == -1)
                   hash::combine(h, CanonTransform::phase_salt);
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
  CanonTransform const sum_transform{
      .phase = static_cast<std::int8_t>(hoist_phase ? -1 : 1),
      .conj = hoist_conj};

  // an index that two summands hold in slots of different variance; it has no
  // variance in any Sum of the chain from then on
  container::set<Index> clashing;
  // a slot of a Sum has the variance of the summands that give its index one,
  // and none if they differ
  auto const variances_of_summands = [&clashing](Tensor const& left,
                                                 Tensor const& right) {
    return [&](auto const& b, auto const& k, auto const& a) {
      SlotVariances result;
      if (!left.slot_variances().specified() &&
          !right.slot_variances().specified())
        return result;
      const SlotVariances l = left.slot_variances_of(b, k, a);
      const SlotVariances r = right.slot_variances_of(b, k, a);
      auto common = [&](SlotVarianceList SlotVariances::*list,
                        auto const& indices) {
        std::size_t slot = 0;
        for (Index const& index : indices) {
          CommonSlotVariance both;
          both.add((l.*list)[slot]);
          both.add((r.*list)[slot]);
          if (both.differ()) clashing.insert(index);
          if (both.specified() && !clashing.contains(index))
            (result.*list).set(slot, both.get());
          ++slot;
        }
      };
      common(&SlotVariances::bra, b);
      common(&SlotVariances::ket, k);
      common(&SlotVariances::aux, a);
      return result;
    };
  };

  // Every binary Sum produced by fold_left_to_node below folds the running
  // accumulator (the chain seed, or a prior chain Sum) in as the left
  // operand (see fold_left_to_node in binary_node.hpp: the accumulator is
  // always `l`), so every chain Sum node accumulates its left operand in
  // place -- see EvalExpr::accumulate_in_place.
  auto make_sum = [i = 0, sum_transform,                         //
                   hs = imed_hashes(hvals) | ranges::to_vector,  //
                   all_tensors, &opts, &variances_of_summands](
                      EvalExpr const& left,
                      EvalExpr const& right) mutable -> EvalExpr {
    auto h = ranges::at(hs, ++i);
    if (all_tensors) {
      // partition from the spellings the summands denote: a leaf
      // re-materializes the states the decoder took off, while an internal
      // node's placeholder is already its denoted spelling
      auto const lhs = left.denoted_expr();
      auto const rhs = right.denoted_expr();
      auto const& t = lhs->as<Tensor>();
      // the layout is part of the value's identity (see layout_fingerprint):
      // the same summands led by a differently laid-out summand are another
      // slot, or a cached array would be served in the wrong mode order
      hash::combine(h, EvalExpr::layout_fingerprint_of(left.canon_indices()));
      // laid out as the left summand
      EvalExpr result{EvalOp::Sum,         //
                      ResultType::Tensor,  //
                      detail::make_tensor_wo_symmetries(
                          opts, bra(t.bra()), ket(t.ket()), aux(t.aux()),
                          variances_of_summands(t, rhs->as<Tensor>())),
                      left.canon_indices(),  //
                      sum_transform,         //
                      h,                     //
                      nullptr};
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
  return sum_chain(sum.summands()  //
                       | transform([&uncontract, &opts, &node_counter,
                                    inline_ctx](ExprPtr const& x) {
                           return impl::binarize(x, uncontract, opts,
                                                 node_counter, inline_ctx);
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
  auto factors =
      prod.factors()  //
      | transform([i = 0, &ltr_uncontr_idxs, &opts, &node_counter, inline_ctx,
                   wrapper_shares_counter](ExprPtr const& x) mutable {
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
      auto const& sc = left->is_tensor() ? right : left;
      // this node inherits tl's transform and spells its placeholder from the
      // orientation tl denotes, so the placeholder is itself already a denoted
      // spelling. The scalar child is opaque (a scalar-valued product hands
      // up its denoted value), so its phase multiplies in; its conjugation is
      // either salted into the hash or, in a hoisted prefix, the one tl's
      // transform already carries.
      auto const denoted = tl->denoted_expr();
      hash::combine(h, EvalExpr::layout_fingerprint_of(tl->canon_indices()));
      CanonTransform transform = tl->canon_transform();
      transform.phase =
          static_cast<std::int8_t>(transform.phase * sc->canon_phase());
      return {
          EvalOp::Product,                                                 //
          ResultType::Tensor,                                              //
          detail::make_tensor_wo_symmetries(denoted->as<Tensor>(), opts),  //
          tl->canon_indices(),                                             //
          transform,                                                       //
          h,
          nullptr};
    } else {
      // tensor * tensor
      container::svector<ExprWithHash> subfacs;
      // the walk also hands up the phase of every scalar-valued child it
      // steps over, which nothing in the flattened network carries
      auto const lhs_scalar_phase = collect_tensor_factors(left, subfacs);
      auto const rhs_scalar_phase = collect_tensor_factors(right, subfacs);
      auto const scalar_phase =
          static_cast<std::int8_t>(lhs_scalar_phase * rhs_scalar_phase);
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
          if (hoistable(f.transform)) {
            // a node can own the collected expression, so a copy is respelled
            auto t = f.expr->as<Tensor>();
            auto const sign = t.set_states(t.adjointed(), false);
            SEQUANT_ENFORCE(sign == 1, "clearing a kept star consumes no sign");
            f.expr = ex<Tensor>(std::move(t));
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

      // an index of the result brings the variance of its slot in a factor;
      // one that factors hold in slots of different variance has none
      auto const factor_tensors =
          subfacs | transform([](auto const& factor) -> Tensor const* {
            return &factor.expr->template as<Tensor>();
          }) |
          ranges::to<container::svector<Tensor const*>>;
      auto const variances_of_factors =
          detail::variances_of_indices_of(factor_tensors);

      auto tn = TensorNetwork(ts);
      auto named_indices = tn.ext_indices();
      for (auto&& ix : uncontracted_idxs) named_indices.emplace(ix);

      auto canon = tn.canonicalize_slots(
          {.cardinal_tensor_labels =
               get_default_context_snapshot().cardinal_tensor_labels(),
           .named_indices = &named_indices});
      hash::combine(h, canon.hash_value());
      bool const scalar_result = canon.named_indices_canonical.empty();
      // The network above is the _flattened_ one: every factor under this
      // product enters in a spelling of its own (collect_tensor_factors), so
      // canon.phase already relates the value this node computes -- the
      // contraction of those spellings, phases aside -- to the canonical
      // network's. The one thing a spelling cannot carry is a factor's own
      // phase, so those hoist multiplicatively onto this node
      // (A * (-B) = -(A * B)). A Product child's own phase is _not_
      // re-applied: its sub-network is part of the flattened one, so its
      // reorder sign is inside canon.phase already; multiplying it again makes
      // two spellings of one slot disagree by a sign whenever the child's
      // canonical phase is -1 (a cache-only symptom: the slot serves -R to one
      // of them). A scalar-valued child is opaque to the network the other way
      // around -- it contributes no spelling, so canon.phase knows nothing of
      // it -- and the phase the walk hands up for those seeds the product here.
      std::int8_t factor_phase = scalar_phase;
      for (auto const& f : subfacs)
        factor_phase =
            static_cast<std::int8_t>(factor_phase * f.transform.phase);
      CanonTransform const transform{
          .phase = static_cast<std::int8_t>(canon.phase * factor_phase),
          .conj = hoist_conj};
      auto result_indices = canon.get_indices<Index::index_vector>();
      // the result layout is part of a tensor-valued node's identity (see
      // layout_fingerprint)
      if (!scalar_result)
        hash::combine(h, EvalExpr::layout_fingerprint_of(result_indices));
      EvalExpr result =
          scalar_result
              ? EvalExpr{EvalOp::Product,          //
                         ResultType::Scalar,       //
                         detail::make_variable(),  //
                         {},                       //
                         transform,                //
                         h,
                         std::move(canon.graph)}
              : EvalExpr{
                    EvalOp::Product,     //
                    ResultType::Tensor,  //
                    detail::make_tensor_wo_symmetries(
                        opts, bra(target_indices.bra), ket(target_indices.ket),
                        aux(target_indices.aux), variances_of_factors),
                    std::move(result_indices),  //
                    transform,                  //
                    h,
                    std::move(canon.graph)};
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
  auto h = salted_hash(inner_node);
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
      node = make_unary_node(EvalOp::Broadcast, std::move(node), Constant{1},
                             detail::make_tensor(res.result_as_tensor(),
                                                 /*with_symm=*/false, opts),
                             head_indices);
    }
    summands.push_back(std::move(node));
  }
  return sum_chain(std::move(summands), opts);
}

}  // namespace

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
///         slots alike in every position: the same spaces (see same_spaces)
///         and the same variance
bool same_slots(Tensor const& x, Tensor const& y) {
  return same_spaces(x.bra(), y.bra()) && same_spaces(x.ket(), y.ket()) &&
         same_spaces(x.aux(), y.aux()) &&
         x.slot_variances() == y.slot_variances();
}

/// \return true if \p x with bra and ket swapped has the slots of \p y (see
///         same_slots)
bool swapped_slots(Tensor const& x, Tensor const& y) {
  SlotVariances swapped = x.slot_variances();
  std::swap(swapped.bra, swapped.ket);
  return same_spaces(x.ket(), y.bra()) && same_spaces(x.bra(), y.ket()) &&
         same_spaces(x.aux(), y.aux()) && swapped == y.slot_variances();
}

/// \return true if two tensor heads cannot be told apart by the leaves naming
///         them: the same core states (see Tensor) and the same slots, or, if
///         either is bra-ket symmetric, the same slots with bra and ket swapped
bool same_shape(Tensor const& x, Tensor const& y) {
  if (x.states_code() != y.states_code()) return false;
  if (same_slots(x, y)) return true;
  return (x.braket_symmetry() == BraKetSymmetry::Symm ||
          y.braket_symmetry() == BraKetSymmetry::Symm) &&
         swapped_slots(x, y);
}

/// \return true if \p leaf is \p head in other core states, e.g. its adjoint
bool other_state_of(Tensor leaf, Tensor const& head) {
  if (leaf.states_code() == head.states_code()) return false;
  // the slots are all that is compared, so the sign that undoing a state can
  // cost is of no interest
  if (leaf.adjointed() != head.adjointed()) static_cast<void>(leaf.adjoint());
  if (leaf.kconjugated() != head.kconjugated())
    static_cast<void>(leaf.kconjugate());
  return same_slots(leaf, head);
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
      Tensor head = res.produces_tensor() ? res.result_as_tensor() : Tensor{};
      // the label without the marks that spell the states of the head
      auto& same_label = by_label_[std::wstring(
          res.produces_tensor() ? head.label()
                                : res.result_as_variable().label())];
      for (std::size_t j : same_label)
        if (system_[j].produces_tensor() == res.produces_tensor() &&
            (res.produces_tensor()
                 ? same_shape(heads_[j], head)
                 : system_[j].result_as_variable().conjugated() ==
                       res.result_as_variable().conjugated()))
          throw Exception("inline: duplicate definition of " +
                          toUtf8(res.label()));
      same_label.push_back(k);
      heads_.push_back(std::move(head));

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

  /// \return the equation whose tensor head \p leaf names, if any: the head
  ///         with its label, its core states and its slots (see same_slots()).
  ///         A leaf that spells a bra-ket symmetric head with bra and ket
  ///         swapped names it too, unless another head with its label matches
  ///         it as written. A leaf that differs from every head with its label
  ///         in the space or the variance of a slot names another block of the
  ///         tensor, not a head
  /// \throw Exception if \p leaf matches a head but not its symmetries, or
  ///        spells swapped a head for which the exchange costs a conjugation
  ///        or a sign, or is a head in other core states, e.g. its adjoint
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
      if (system_[k].produces_tensor() &&
          leaf.states_code() == heads_[k].states_code() &&
          same_slots(leaf, heads_[k]))
        return matched(k, false);
    for (std::size_t k : it->second) {
      if (!system_[k].produces_tensor()) continue;
      Tensor const& head = heads_[k];
      // a swapped spelling names the same object only if bra-ket symmetric
      if (leaf.states_code() != head.states_code() ||
          !swapped_slots(leaf, head) ||
          head.braket_symmetry() == BraKetSymmetry::Nonsymm)
        continue;
      if (head.braket_symmetry() == BraKetSymmetry::Conjugate)
        throw Exception(
            "inline: bra-ket-swapped use of the conjugate-symmetric head " +
            toUtf8(head.label()) +
            " is not supported; define its conjugate as its own equation");
      if (head.braket_symmetry() != BraKetSymmetry::Symm)
        throw Exception("inline: bra-ket-swapped use of head " +
                        toUtf8(head.label()) +
                        ", whose bra-ket exchange costs a sign, is not "
                        "supported; define it as its own equation");
      return matched(k, true);
    }
    for (std::size_t k : it->second)
      if (system_[k].produces_tensor() && other_state_of(leaf, heads_[k]))
        throw Exception("inline: use of head " + toUtf8(leaf.label()) + " as " +
                        toUtf8(leaf.decorated_label()) +
                        " is not supported; define it as its own equation");
    return std::nullopt;
  }

  /// \return the equation whose scalar head \p leaf names, if any: the head
  ///         with its label and its conjugated state
  /// \throw Exception if \p leaf matches a head but not its conjugation
  ///        parity, or is the conjugate of a scalar head
  std::optional<std::size_t> match(Variable const& leaf) const {
    auto const it = by_label_.find(std::wstring(leaf.label()));
    if (it == by_label_.end()) return std::nullopt;
    bool conjugate_of_head = false;
    for (std::size_t k : it->second) {
      if (system_[k].produces_tensor()) continue;
      Variable const head = system_[k].result_as_variable();
      if (leaf.conjugated() != head.conjugated()) {
        conjugate_of_head = true;
        continue;
      }
      if (leaf.conjugation_parity() != head.conjugation_parity())
        throw Exception(
            "inline: leaf " + toUtf8(io::serialization::to_string(leaf)) +
            " names head " + toUtf8(io::serialization::to_string(head)) +
            " but declares a different conjugation parity; use "
            "result_as_variable()");
      return k;
    }
    if (conjugate_of_head)
      throw Exception("inline: conjugated use of head " + toUtf8(leaf.label()) +
                      " is not supported; define its conjugate as its own "
                      "equation");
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
    // a result keeps the states of its head as the marks of its label
    ResultExpr const renamed = [&]() {
      if (leaf) {
        ResultExpr result(head, std::move(rhs));
        result.set_label(head.decorated_label());
        return result;
      }
      Variable const scalar = def.result_as_variable();
      ResultExpr result(scalar, std::move(rhs));
      result.set_label(scalar.decorated_label());
      return result;
    }();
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
    return binarize(t);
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
  EvalExprNode tree = res.expression()->is<Sum>()
                          ? sequant::binarize_broadcast_sum(
                                res, uncontract, opts, node_counter, inline_ctx)
                          : binarize(res.expression(), uncontract, opts,
                                     node_counter, inline_ctx);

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
    // an unlabeled result keeps the node's own label
    Variable& variable = tree->expr()->as<Variable>();
    variable = res.result_as_variable(std::wstring(variable.label()));
  } else {
    tree->expr()->as<Tensor>() = res.result_as_tensor();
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

namespace detail {

void reject_slot_variances(EvalExpr const& leaf) {
  if (leaf.is_tensor() && leaf.as_tensor().slot_variances().specified())
    throw Exception(
        "evaluation needs the leaf tensor " +
        toUtf8(io::serialization::to_string(leaf.as_tensor(),
                                            {.annot_symm = false})) +
        " in the form that the variances of its slots call for, but the leaf "
        "evaluator does not declare that it reads them; see "
        "sequant::variance_aware()");
}

}  // namespace detail

}  // namespace sequant
