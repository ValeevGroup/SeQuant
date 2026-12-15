//
// Created by Eduard Valeyev on 2019-01-30.
//

#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/density.hpp>
#include <SeQuant/core/expressions/abstract_tensor.hpp>
#include <SeQuant/core/expressions/expr.hpp>
#include <SeQuant/core/expressions/tensor.hpp>
#include <SeQuant/core/hash.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/op.hpp>
#include <SeQuant/core/tensor_canonicalizer.hpp>
#include <SeQuant/core/tensor_network.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/string.hpp>

#include <range/v3/algorithm/contains.hpp>

#include <cstddef>
#include <functional>
#include <mutex>
#include <shared_mutex>
#include <string>
#include <typeinfo>
#include <unordered_set>

namespace sequant {

namespace detail {

namespace {

struct SlotVariancesHash {
  std::size_t operator()(const SlotVariances &variances) const noexcept {
    std::size_t result = hash::value(variances.bra.bits());
    hash::combine(result, variances.ket.bits());
    hash::combine(result, variances.aux.bits());
    return result;
  }
};

struct SlotVariancesTable {
  std::shared_mutex mutex;
  // node-based, hence the addresses of the elements are stable
  std::unordered_set<SlotVariances, SlotVariancesHash> variances;
};

}  // namespace

const SlotVariances *intern(const SlotVariances &variances) {
  if (!variances.specified()) return nullptr;
  // intentionally leaked: a Tensor of static storage duration may be
  // destroyed after any static of this translation unit
  static SlotVariancesTable &table = *new SlotVariancesTable;
  {
    std::shared_lock lock(table.mutex);
    if (auto it = table.variances.find(variances); it != table.variances.end())
      return &*it;
  }
  std::unique_lock lock(table.mutex);
  return &*table.variances.insert(variances).first;
}

}  // namespace detail

Tensor::~Tensor() = default;

void Tensor::assert_nonreserved_label(
    [[maybe_unused]] std::wstring_view label) const {
  SEQUANT_ASSERT(!ranges::contains(FNOperator::labels(), label) &&
                 !ranges::contains(BNOperator::labels(), label));
}

void Tensor::check_density_symmetries() const {
  // an aux-only tensor is a layout representation (e.g. for export), not a
  // density
  if (bra_.empty() && ket_.empty()) return;

  const auto rank = bra_.size();
  const auto syms = density::symmetries(label_, rank);
  // a multi-body spin-orbital density is antisymmetric, or nonsymmetric when
  // it is a spin component (as spin tracing produces)
  const bool multibody_spinorbital =
      rank > 1 && label_ != reserved::spinfree_rdm_label();
  const bool perm_ok =
      symmetry_ == Symmetry::Nonsymm ||
      (multibody_spinorbital && symmetry_ == Symmetry::Antisymm);
  if (bra_.size() != ket_.size() || !aux_.empty() || !perm_ok ||
      hermiticity_ != syms.hermiticity ||
      braket_symmetry_ != to_braket_symmetry(*syms.hermiticity, base_field()) ||
      column_symmetry_ != syms.column) {
    const auto factory =
        label_ == reserved::rdm_label()        ? "density::make_rdm"
        : label_ == reserved::hole_rdm_label() ? "density::make_hole_rdm"
        : label_ == reserved::cumulant_label()
            ? "density::make_cumulant"
            : "density::make_density(reserved::spinfree_rdm_label(), ...)";
    throw Exception(
        "Tensor: " + toUtf8(label_) + " is a reserved density label; a rank-" +
        std::to_string(rank) + " " + toUtf8(label_) +
        " must have equal bra and ket ranks, no aux indices and be " +
        (multibody_spinorbital ? "antisymmetric (or perm-nonsymmetric), "
                               : "perm-nonsymmetric, ") +
        "Hermitian (bra-ket symmetric over a real field, conjugate over a "
        "complex one) and column-symmetric; build it with " +
        factory + " (SeQuant/core/density.hpp)");
  }
}

void Tensor::adjoint() {
  // _swap_bra_ket() swaps bra<->ket *and* the derived net ranks, then
  // re-canonicalizes slots (needed when empty slots are present) and resets the
  // hash; a bare std::swap of the index containers would leave the net ranks
  // and slot order inconsistent
  _swap_bra_ket();

  // adjointness is tracked solely by the label marker, for Nonsymm braket
  if (braket_symmetry() == BraKetSymmetry::Nonsymm) {
    toggle_adjoint_label(label_);
  }

  reset_hash_value();
}

namespace {

/// @return whether an index occurs more than once in the slots of @p t,
/// protoindices included
bool has_repeated_index(const AbstractTensor &t) {
  container::set<Index> seen;
  for (const Index &idx : t._slots()) {
    if (!seen.insert(idx).second) return true;
    for (const auto &proto : idx.proto_indices())
      if (!seen.insert(proto).second) return true;
  }
  return false;
}

}  // namespace

ExprPtr canonicalize_tensor_leaf(
    Expr &leaf, CanonicalizeOptions opts,
    const std::function<void(const AbstractTensor &)> &assign) {
  if (leaf.is_canonical(opts)) return {};
  auto &tensor = leaf.as<AbstractTensor>();
  const auto contexts_version = current_contexts_version();
  const auto ctx = get_default_context_snapshot();
  ExprPtr byproduct;
  if (has_repeated_index(tensor)) {
    // a repeated index is contracted, so this is a tensor network and is
    // canonicalized as one, like a Product of tensors
    TensorNetwork tn(static_cast<const Expr &>(leaf));
    byproduct = tn.canonicalize(ctx.cardinal_tensor_labels(), opts);
    SEQUANT_ASSERT(tn.tensors().size() == 1);
    const AbstractTensor &canonical = *tn.tensors()[0];
    SEQUANT_ASSERT(typeid(canonical) == typeid(tensor));
    assign(canonical);
  } else {
    const auto canonicalizer = ctx.tensor_canonicalizer_ptr(L"");
    if (!canonicalizer)
      throw Exception(
          "canonicalize_tensor_leaf: the current context has no default "
          "tensor canonicalizer");
    byproduct = canonicalizer->apply(tensor);
  }
  leaf.mark_canonical(opts, contexts_version);
  return byproduct;
}

ExprPtr Tensor::canonicalize(CanonicalizeOptions opts) {
  return canonicalize_tensor_leaf(
      *this, opts, [this](const AbstractTensor &canonical) {
        *this = static_cast<const Tensor &>(canonical);
      });
}

}  // namespace sequant
