//
// Created by Eduard Valeyev on 3/8/25.
//

#include <SeQuant/domain/mbpt/rules/df.hpp>

#include <SeQuant/domain/mbpt/rules/conjugated.hpp>

#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/space.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/macros.hpp>

#include <range/v3/range/operations.hpp>
#include <range/v3/view/transform.hpp>

#include <string_view>

namespace sequant::mbpt {

ExprPtr density_fit_impl(Tensor const& tnsr, Index const& aux_idx,
                         std::wstring_view factor_label) {
  SEQUANT_ASSERT(detail::has_two_particle_slots(tnsr));
  // the factors below are built from tnsr's slots, so a tensor carrying a core
  // state is factorized as the bare array and the factorization conjugated
  if (tnsr.adjointed() || tnsr.kconjugated())
    return detail::factorize_conjugated(tnsr, [&](const Tensor& bare) {
      return density_fit_impl(bare, aux_idx, factor_label);
    });

  // The 3-center DF factor (pq|X) is a matrix element of a (real, symmetric)
  // Coulomb metric and is therefore Hermitian in its p<->q (bra<->ket) pair --
  // (pq|X) = (qp|X) -- regardless of the spaces of p, q. Declaring it Hermitian
  // (rather than the default non-Hermitian) lets a real computation treat it as
  // bra<->ket symmetric, so e.g. (pq|X) C^p and (pq|X) C^q collapse to one
  // intermediate. The concrete BraKetSymmetry (Symm vs Conjugate) is derived
  // from the bra/ket indices' IndexBasis::field() (see sequant::base_field)
  // when the Tensor is built.
  //
  // Each index brings the variance of its slot with it. The fitting index is
  // new and summed over the two factors only; its slots get no variance.
  const SlotVariances variances = tnsr.slot_variances();
  auto factor = [&](std::size_t bra_slot, std::size_t ket_slot) {
    return ex<Tensor>(
        factor_label, bra({tnsr.bra()[bra_slot]}), ket({tnsr.ket()[ket_slot]}),
        aux({aux_idx}),
        TensorSymmetries{.perm = Symmetry::Nonsymm,
                         .hermiticity = Hermiticity::Hermitian,
                         .column = ColumnSymmetry::Symm,
                         .variance = {.bra = variances.bra[bra_slot],
                                      .ket = variances.ket[ket_slot]}});
  };

  if (tnsr.symmetry() == Symmetry::Antisymm)
    return factor(0, 0) * factor(1, 1) - factor(1, 0) * factor(0, 1);

  return factor(0, 0) * factor(1, 1);
}

bool detail::has_two_particle_slots(const Tensor& tensor) {
  return tensor.bra_rank() == 2 && tensor.ket_rank() == 2 &&
         tensor.bra_net_rank() == 2 && tensor.ket_net_rank() == 2 &&
         tensor.aux_rank() == 0;
}

ExprPtr density_fit(ExprPtr const& expr, IndexSpace aux_space,
                    std::wstring_view tensor_label,
                    std::wstring_view factor_label) {
  using ranges::views::transform;

  auto process_tensor = [&](const Tensor& tensor,
                            std::size_t idx_ordinal) -> ExprPtr {
    if (tensor.label() == tensor_label &&
        detail::has_two_particle_slots(tensor)) {
      return density_fit_impl(tensor, Index(aux_space, idx_ordinal),
                              factor_label);
    }

    return nullptr;
  };

  if (expr->is<Sum>()) {
    return ex<Sum>(*expr | transform([&](auto&& x) {
      return density_fit(x, aux_space, tensor_label, factor_label);
    }));
  } else if (expr->is<Tensor>()) {
    if (auto factorized = process_tensor(expr->as<Tensor>(), 1); factorized) {
      return factorized;
    }
    return expr;
  } else if (expr->is<Product>()) {
    auto const& prod = expr->as<Product>();

    Product result;
    result.scale(prod.scalar());
    size_t aux_ix = 0;
    for (auto&& f : prod.factors())
      if (f.is<Tensor>()) {
        if (auto factorized = process_tensor(f->as<Tensor>(), ++aux_ix);
            factorized) {
          result.append(1, std::move(factorized), Product::Flatten::Yes);
        } else {
          result.append(1, f, Product::Flatten::No);
        }
      } else {
        result.append(1, f, Product::Flatten::No);
      }
    return ex<Product>(std::move(result));
  } else
    return expr;
}

}  // namespace sequant::mbpt
