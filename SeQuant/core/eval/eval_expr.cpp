#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/complex.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/eval/eval_expr.hpp>
#include <SeQuant/core/eval/eval_node.hpp>
#include <SeQuant/core/expr.hpp>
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
#include <range/v3/functional/not_fn.hpp>
#include <range/v3/range/operations.hpp>
#include <range/v3/view/filter.hpp>
#include <range/v3/view/join.hpp>
#include <range/v3/view/move.hpp>
#include <range/v3/view/transform.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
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

/// @param variances_of maps the indices of the bra, ket and aux slots of the
/// intermediate to the variances of those slots
template <std::ranges::range Bra, std::ranges::range Ket,
          std::ranges::range Aux, typename VariancesOf>
ExprPtr make_tensor(const BinarizationOptions& opts, bra<Bra> b, ket<Ket> k,
                    aux<Aux> a, Symmetry symm, BraKetSymmetry bksymm,
                    ColumnSymmetry csymm, VariancesOf const& variances_of) {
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
    const SlotVariances variances = variances_of(none, none, indices);
    return ex<Tensor>(label_tensor, bra(), ket(), aux(std::move(indices)),
                      TensorSymmetries{.perm = symm,
                                       .braket = bksymm,
                                       .column = csymm,
                                       .variance = variances});
  } else {
    std::ranges::sort(b);
    std::ranges::sort(k);
    std::ranges::sort(a);

    const SlotVariances variances = variances_of(b, k, a);
    return ex<Tensor>(label_tensor, std::move(b), std::move(k), std::move(a),
                      TensorSymmetries{.perm = symm,
                                       .braket = bksymm,
                                       .column = csymm,
                                       .variance = variances});
  }
}

template <std::ranges::range Bra, std::ranges::range Ket,
          std::ranges::range Aux, typename VariancesOf>
ExprPtr make_tensor_wo_symmetries(const BinarizationOptions& opts, bra<Bra>&& b,
                                  ket<Ket>&& k, aux<Aux>&& a,
                                  VariancesOf const& variances_of) {
  return make_tensor<Bra, Ket, Aux, VariancesOf>(
      opts, b, k, a, Symmetry::Nonsymm, BraKetSymmetry::Nonsymm,
      ColumnSymmetry::Nonsymm, variances_of);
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
        SlotVariance variance = SlotVariance::Unspecified;
        bool differ = false;
        for (auto const& source : sources) {
          const SlotVariance other = (source.*list)[slot];
          if (other == SlotVariance::Unspecified) continue;
          if (variance == SlotVariance::Unspecified)
            variance = other;
          else if (variance != other)
            differ = true;
        }
        if (variance != SlotVariance::Unspecified && !differ)
          (result.*list).set(slot, variance);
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
  Symmetry symm = with_symm ? t.symmetry() : Symmetry::Nonsymm;
  BraKetSymmetry bksymm =
      with_symm ? t.braket_symmetry() : BraKetSymmetry::Nonsymm;
  ColumnSymmetry csymm =
      with_symm ? t.column_symmetry() : ColumnSymmetry::Nonsymm;

  return make_tensor(opts, bra(t.bra()), ket(t.ket()), aux(t.aux()), symm,
                     bksymm, csymm, variances_of_indices_of(t));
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

EvalExpr::index_vector const& EvalExpr::canon_indices() const noexcept {
  return canon_indices_;
}

EvalExpr::EvalExpr(Tensor const& tnsr)
    : op_type_{std::nullopt},
      result_type_{ResultType::Tensor},
      expr_{tnsr.clone()} {
  SEQUANT_ASSERT(!tnsr.indices().empty());
  if (is_tot(tnsr)) {
    ExprPtrList tlist{expr_};
    auto tn = TensorNetwork(tlist);
    auto md = tn.canonicalize_slots(
        get_default_context_snapshot().cardinal_tensor_labels());
    hash_value_ = md.hash_value();
    canon_phase_ = md.phase;
    canon_indices_ = md.get_indices<index_vector>();
    connectivity_ = std::move(md.graph);
  } else {
    // Single (protoindex-free) tensor: block-canonicalize it in place. This is
    // a lightweight per-tensor canonicalization (no deep tensor-network
    // canonicalization is needed for a tensor that is not itself a network),
    // and it normalizes bra<->ket orientation for braket-symmetric tensors so
    // that equivalent half-tensor forms (e.g. X{a;;x} and X{;a;x}) fold.
    auto& t = expr_->as<Tensor>();
    auto phase = TensorBlockCanonicalizer{}.apply(t);
    canon_phase_ = phase ? -1 : 1;
    respelled_ = true;
    hash_value_ = hash_terminal_tensor(t);
    canon_indices_ = t.const_indices() | ranges::to<index_vector>;
  }
}

EvalExpr::EvalExpr(Constant const& c)
    : op_type_{std::nullopt},
      result_type_{ResultType::Scalar},
      expr_{c.clone()},
      hash_value_{hash::value(c)} {}

EvalExpr::EvalExpr(Variable const& v)
    : op_type_{std::nullopt},
      result_type_{ResultType::Scalar},
      expr_{v.clone()},
      hash_value_{hash::value(v)} {}

EvalExpr::EvalExpr(Power const& p)
    : op_type_{std::nullopt},
      result_type_{ResultType::Scalar},
      expr_{p.clone()},
      hash_value_{hash::value(p)} {}

EvalExpr::EvalExpr(EvalOp op, ResultType res, ExprPtr const& ex,
                   index_vector ixs, std::int8_t p, size_t h,
                   std::shared_ptr<bliss::Graph> connectivity)
    : op_type_{op},
      result_type_{res},
      canon_phase_{p},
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

bool EvalExpr::is_adjoint() const noexcept {
  return op_type() == EvalOp::Adjoint;
}

bool EvalExpr::is_elementwise_power() const noexcept {
  return op_type() == EvalOp::Power;
}

bool EvalExpr::is_broadcast() const noexcept {
  return op_type() == EvalOp::Broadcast;
}

bool is_unary(EvalOp op) noexcept {
  return op == EvalOp::Adjoint || op == EvalOp::Power ||
         op == EvalOp::Broadcast;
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
  } else if (is_variable()) {
    return toUtf8(as_variable().label());
  } else {
    SEQUANT_ABORT("EvalExpr::label: unhandled expression type");
  }
}

std::int8_t EvalExpr::canon_phase() const noexcept { return canon_phase_; }

std::int8_t EvalExpr::leaf_phase() const noexcept {
  return respelled_ ? canon_phase_ : std::int8_t{1};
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

///
/// \brief Calls canon_hash on all inits subranges.
/// \see inits
/// \see canon_hash
///
template <typename Rng>
auto imed_hashes(Rng const& rng) {
  using std::views::transform;
  return inits(rng) | transform([](auto&& v) {
           return hash::range_unordered(ranges::begin(v), ranges::end(v));
         });
}

struct ExprWithHash {
  ExprPtr expr;
  size_t hash;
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
  SlotVariances variances = t.slot_variances();
  // the variance of a slot moves with its index
  auto const sorted = [&position, &label](auto const& slots,
                                          SlotVarianceList& variances) {
    auto indices = slots | ranges::to<container::svector<Index>>;
    auto perm = ranges::views::iota(std::size_t{0}, indices.size()) |
                ranges::to<container::svector<std::size_t>>;
    std::ranges::sort(perm, std::less{},
                      [&](std::size_t i) { return position(indices[i]); });
    variances = variances.permuted(perm);
    container::svector<Index> result;
    for (std::size_t const i : perm) {
      label += L'.' + std::to_wstring(position(indices[i]));
      result.push_back(std::move(indices[i]));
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
  return ex<Tensor>(std::move(label), bra(std::move(b)), ket(std::move(k)),
                    aux(std::move(a)),
                    TensorSymmetries{.perm = t.symmetry(),
                                     .braket = t.braket_symmetry(),
                                     .column = t.column_symmetry(),
                                     .variance = variances});
}

///
/// \brief Collect tensors appearing as a factor at the leaf node of a product
///        sub-tree, or, at the root node of a sum sub-tree or of an inlined
///        equation (see EvalExpr::is_equation_boundary).
///
/// \param[in,out] phase multiplied by the sign by which each factor of the
///        sub-tree as written differs from what is collected for it (see
///        EvalExpr::leaf_phase for a leaf, EvalExpr::canon_phase otherwise).
///
template <typename Rng>
void collect_tensor_factors(EvalExprNode const& node,  //
                            Rng& collect, std::int8_t& phase) {
  static_assert(std::is_same_v<ranges::range_value_t<Rng>, ExprWithHash>);

  // Treat a unary node (Adjoint, Power) and an inlined equation the same as
  // Sum here: each produces a tensor result that enters a parent Product as
  // a single factor — the parent shouldn't recurse past its boundary, just
  // collect the tensor that stands for the node and move on.
  if (auto op = node->op_type();
      node->is_tensor() && (!op || *op == EvalOp::Sum || is_unary(*op) ||
                            node->is_equation_boundary())) {
    // a leaf, an Adjoint and the head of an inlined equation are tensors as
    // written, known to the network by their labels
    bool const as_written =
        !op || *op == EvalOp::Adjoint || node->is_equation_boundary();
    collect.emplace_back(ExprWithHash{
        .expr = as_written ? node->expr() : factor_in_canonical_layout(node),
        .hash = node->hash_value()});
    // The sign of the factor as written relative to what its expr() is in
    // the network:
    // - a leaf: its canonical spelling, hence leaf_phase;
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
    collect_tensor_factors(node.left(), collect, phase);
    collect_tensor_factors(node.right(), collect, phase);
  } else if (node->is_equation_boundary()) {
    // a scalar equation is no factor of the network: only its hash stands
    // for it in the hash of the product, hence canon_phase
    phase *= node->canon_phase();
  }
}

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
                phase,
                h,
                nullptr};
  return EvalExprNode{std::move(node), std::move(operand),
                      EvalExprNode{EvalExpr{sentinel}}};
}

}  // namespace

EvalExprNode binarize(Tensor const& t) {
  // Detect adjoint-marked tensor leaves (label ending in U+207A '⁺'). These
  // arise when the user wrote an adjoint of a BraKetSymmetry::Nonsymm tensor,
  // see Tensor::adjoint() in expressions/tensor.cpp. We surface the adjoint
  // as an explicit IR op (EvalOp::Adjoint) wrapping the bare-label operand,
  // so backends can serve T† by conjugating + permuting the cached T result.
  //
  // IR shape: Adjoint(Tensor{<bare>}, Constant{1})
  // The Constant(1) right child is a sentinel — present so the FullBinaryNode
  // invariant ("every non-leaf has two children") holds; evaluate ignores it
  // for EvalOp::Adjoint dispatch.
  if (is_adjoint_label(t.label())) {
    // The Adjoint node carries the *adjointed* tensor (so its canon_indices
    // reflect the slot order parents see).

    // Build the bare-label operand: copy and call adjoint() to toggle the
    // marker off and swap bra/ket back to natural orientation.
    Tensor bare{t};
    bare.adjoint();
    SEQUANT_ASSERT(!is_adjoint_label(bare.label()));

    // Sentinel right child is Constant(1); the hash differs from the bare
    // leaf's so cache lookups don't collide.
    return make_unary_node(EvalOp::Adjoint, EvalExprNode{EvalExpr{bare}},
                           Constant{1}, t.clone(),
                           t.indices() | ranges::to<EvalExpr::index_vector>, 1);
  }
  return EvalExprNode{EvalExpr{t}};
}

EvalExprNode binarize(TensorPower const& power, IndexSet const& uncontract,
                      const BinarizationOptions& opts,
                      std::size_t& node_counter,
                      detail::InlineContext* inline_ctx) {
  auto operand =
      impl::binarize(power.base(), uncontract, opts, node_counter, inline_ctx);
  auto const& t = operand->as_tensor();
  auto expr = detail::make_tensor_wo_symmetries(t, opts);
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

  // A Sum has phase 1: its value is that of its summands as written, each the
  // canonical form its hash stands for times its phase, so the phase is part
  // of what identifies the summand
  // A Sum is laid out as its first summand is; where the slots of another
  // summand go in that layout is part of what identifies the summand as well
  auto const& layout = summands.front()->canon_indices();
  auto hvals = summands | transform([&layout](auto&& n) {
                 auto h = n->hash_value();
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

  // Every binary Sum produced by fold_left_to_node below folds the running
  // accumulator (the chain seed, or a prior chain Sum) in as the left
  // operand (see fold_left_to_node in binary_node.hpp: the accumulator is
  // always `l`), so every chain Sum node accumulates its left operand in
  // place -- see EvalExpr::accumulate_in_place.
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
          const SlotVariance lv = (l.*list)[slot];
          const SlotVariance rv = (r.*list)[slot];
          constexpr auto unspecified = SlotVariance::Unspecified;
          if (lv != unspecified && rv != unspecified && lv != rv)
            clashing.insert(index);
          const SlotVariance variance = lv != unspecified ? lv : rv;
          if (variance != unspecified && !clashing.contains(index))
            (result.*list).set(slot, variance);
          ++slot;
        }
      };
      common(&SlotVariances::bra, b);
      common(&SlotVariances::ket, k);
      common(&SlotVariances::aux, a);
      return result;
    };
  };

  auto make_sum = [i = 0,                                        //
                   hs = imed_hashes(hvals) | ranges::to_vector,  //
                   all_tensors, &opts, &variances_of_summands](
                      EvalExpr const& left,
                      EvalExpr const& right) mutable -> EvalExpr {
    auto h = ranges::at(hs, ++i);
    if (all_tensors) {
      auto const& t = left.as_tensor();
      // laid out as the left summand
      EvalExpr result{EvalOp::Sum,         //
                      ResultType::Tensor,  //
                      detail::make_tensor_wo_symmetries(
                          opts, bra(t.bra()), ket(t.ket()), aux(t.aux()),
                          variances_of_summands(t, right.as_tensor())),
                      left.canon_indices(),  //
                      1,                     //
                      h,                     //
                      nullptr};
      result.set_accumulate_in_place(true);
      return result;
    } else {
      EvalExpr result{EvalOp::Sum,              //
                      ResultType::Scalar,       //
                      detail::make_variable(),  //
                      {},                       //
                      1,                        //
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

  auto factors = prod.factors()  //
                 | transform([i = 0, &ltr_uncontr_idxs, &opts, &node_counter,
                              inline_ctx](ExprPtr const& x) mutable {
                     return impl::binarize(x, ltr_uncontr_idxs.children[i++],
                                           opts, node_counter, inline_ctx);
                   })  //
                 | ranges::to_vector;

  auto hvals = factors | transform([](auto&& n) { return n->hash_value(); });
  auto const hs = imed_hashes(hvals) | ranges::to_vector;

  auto make_prod = [i = 0, &hs, &ltr_uncontr_idxs, &opts, &node_counter](
                       EvalExprNode const& left,
                       EvalExprNode const& right) mutable -> EvalExpr {
    auto h = ranges::at(hs, ++i);
    auto const& uncontracted_idxs = ltr_uncontr_idxs.imed[i];
    if (left->is_scalar() && right->is_scalar()) {
      // scalar * scalar
      return {
          EvalOp::Product,
          ResultType::Scalar,
          detail::make_variable(),
          {},
          static_cast<std::int8_t>(left->canon_phase() * right->canon_phase()),
          h,
          nullptr};
    } else if (left->is_scalar() || right->is_scalar()) {
      // scalar * tensor or tensor * scalar
      auto const& tl = left->is_tensor() ? left : right;
      auto const& t = tl->as_tensor();
      return {EvalOp::Product,                             //
              ResultType::Tensor,                          //
              detail::make_tensor_wo_symmetries(t, opts),  //
              tl->canon_indices(),                         //
              static_cast<std::int8_t>(left->canon_phase() *
                                       right->canon_phase()),  //
              h,
              nullptr};
    } else {
      // tensor * tensor
      container::svector<ExprWithHash> subfacs;
      // the canonical form of the network is that of the factors' canonical
      // forms; the factors as written differ from those by their own phases
      std::int8_t factor_phase = 1;
      collect_tensor_factors(left, subfacs, factor_phase);
      collect_tensor_factors(right, subfacs, factor_phase);
      auto ts = subfacs | transform([](auto&& t) { return t.expr; });
      IndexGroups<IndexVec> const target_indices = [prod = ex<Product>(ts),
                                                    &uncontracted_idxs]() {
        // route each surviving hyperindex to its correct slot
        // (bra, ket, or aux) based on which slot it occupies in
        // the factor tensors .. if appears in multiple slots put into aux
        auto counts = get_used_indices_with_counts(prod);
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
          get_default_context_snapshot().cardinal_tensor_labels(),
          &named_indices);
      hash::combine(h, canon.hash_value());
      bool const scalar_result = canon.named_indices_canonical.empty();
      auto const phase = static_cast<std::int8_t>(canon.phase * factor_phase);
      EvalExpr result =
          scalar_result
              ? EvalExpr{EvalOp::Product,          //
                         ResultType::Scalar,       //
                         detail::make_variable(),  //
                         {},                       //
                         phase,                    //
                         h,
                         std::move(canon.graph)}
              : EvalExpr{
                    EvalOp::Product,     //
                    ResultType::Tensor,  //
                    detail::make_tensor_wo_symmetries(
                        opts, bra(target_indices.bra), ket(target_indices.ket),
                        aux(target_indices.aux), variances_of_factors),
                    canon.get_indices<Index::index_vector>(),  //
                    phase,                                     //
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

    auto expr = left->is_tensor()
                    ? detail::make_tensor(left->as_tensor(), false, opts)
                : left->is_constant() ? (left->expr() * right->expr())
                                      : detail::make_variable();
    auto type = left->is_tensor() ? ResultType::Tensor : ResultType::Scalar;

    auto h = left->hash_value();
    hash::combine(h, right->hash_value());
    auto result = EvalExpr{EvalOp::Product,        //
                           type,                   //
                           expr,                   //
                           left->canon_indices(),  //
                           left->canon_phase(),    //
                           h,                      //
                           nullptr};

    return EvalExprNode{std::move(result), std::move(left), std::move(right)};
  }
}

namespace {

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
  /// \throw Exception if \p leaf matches a head but not its symmetries and
  ///        slot variances, or
  ///        spells a conjugate-symmetric head swapped
  std::optional<TensorMatch> match(Tensor const& leaf) const {
    auto const it = by_label_.find(std::wstring(leaf.label()));
    if (it == by_label_.end()) return std::nullopt;
    auto const matched = [&](std::size_t k, bool swapped) {
      Tensor const& head = heads_[k];
      // the variances of the head's slots as the leaf spells them
      SlotVariances head_variances = head.slot_variances();
      if (swapped) std::swap(head_variances.bra, head_variances.ket);
      if (leaf.symmetry() != head.symmetry() ||
          leaf.braket_symmetry() != head.braket_symmetry() ||
          leaf.column_symmetry() != head.column_symmetry() ||
          leaf.slot_variances() != head_variances)
        throw Exception(
            "inline: leaf " + toUtf8(io::serialization::to_string(leaf)) +
            " names head " + toUtf8(io::serialization::to_string(head)) +
            " but declares different symmetries or slot variances; use "
            "result_as_tensor()");
      return TensorMatch{.k = k, .swapped = swapped};
    };
    for (std::size_t k : it->second)
      if (system_[k].produces_tensor() && same_slot_spaces(leaf, heads_[k])) {
        Tensor const& head = heads_[k];
        // with bra and ket in the same spaces only the variances tell a
        // swapped spelling of a bra-ket symmetric head from the plain one
        SlotVariances swapped = head.slot_variances();
        std::swap(swapped.bra, swapped.ket);
        return matched(k, head.braket_symmetry() == BraKetSymmetry::Symm &&
                              swapped_slot_spaces(leaf, head) &&
                              leaf.slot_variances() != head.slot_variances() &&
                              leaf.slot_variances() == swapped);
      }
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
    if (res.has_label()) {
      tree->expr()->as<Variable>().set_label(res.label());
    }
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
