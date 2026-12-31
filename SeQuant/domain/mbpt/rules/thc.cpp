//
// Created by Oliver Backhouse on 22/11/2025.
//

#include <SeQuant/domain/mbpt/rules/thc.hpp>

#include <SeQuant/domain/mbpt/rules/conjugated.hpp>
#include <SeQuant/domain/mbpt/rules/df.hpp>

#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/space.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/macros.hpp>

#include <range/v3/range/operations.hpp>
#include <range/v3/view/transform.hpp>

#include <string_view>

namespace sequant::mbpt {

// THC/DF factor and central tensors act on indistinguishable particles, hence
// are particle (column) symmetric
namespace {
constexpr TensorSymmetries particle_symmetric{.column = ColumnSymmetry::Symm};
}  // namespace

ExprPtr tensor_hypercontract_impl(Tensor const& tnsr, Index const& aux_idx_1,
                                  Index const& aux_idx_2,
                                  std::wstring_view factor_label,
                                  std::wstring_view aux_label) {
  SEQUANT_ASSERT(detail::has_two_particle_slots(tnsr));
  // the factors below are built from tnsr's slots, so a tensor carrying a core
  // state is factorized as the bare array and the factorization conjugated
  if (tnsr.adjointed() || tnsr.kconjugated())
    return detail::factorize_conjugated(tnsr, [&](const Tensor& bare) {
      return tensor_hypercontract_impl(bare, aux_idx_1, aux_idx_2, factor_label,
                                       aux_label);
    });

  // Each index brings the variance of its slot with it. The two fitting
  // indices are new and summed over the factors only; their slots get no
  // variance.
  const SlotVariances variances = tnsr.slot_variances();
  auto bra_factor = [&](std::size_t slot, const Index& aux_idx) {
    return ex<Tensor>(
        factor_label, bra({tnsr.bra()[slot]}), ket(), aux({aux_idx}),
        TensorSymmetries{.column = ColumnSymmetry::Symm,
                         .variance = {.bra = variances.bra[slot]}});
  };
  auto ket_factor = [&](std::size_t slot, const Index& aux_idx) {
    return ex<Tensor>(
        factor_label, bra(), ket({tnsr.ket()[slot]}), aux({aux_idx}),
        TensorSymmetries{.column = ColumnSymmetry::Symm,
                         .variance = {.ket = variances.ket[slot]}});
  };
  auto t1 = bra_factor(0, aux_idx_1);
  auto t2 = ket_factor(0, aux_idx_1);
  auto t3 = bra_factor(1, aux_idx_2);
  auto t4 = ket_factor(1, aux_idx_2);
  auto z = ex<Tensor>(aux_label, bra(), ket(), aux({aux_idx_1, aux_idx_2}),
                      particle_symmetric);

  if (tnsr.symmetry() == Symmetry::Antisymm) {
    auto t1a = bra_factor(1, aux_idx_1);
    auto t3a = bra_factor(0, aux_idx_2);

    ExprPtr result = (t1 * t2 * z * t3 * t4) - (t1a * t2 * z * t3a * t4);
    return result;
  }

  ExprPtr result = t1 * t2 * z * t3 * t4;
  return result;
}

ExprPtr tensor_hypercontract(ExprPtr const& expr, IndexSpace aux_space,
                             std::wstring_view tensor_label,
                             std::wstring_view outer_factor_label,
                             std::wstring_view core_tensor_label) {
  using ranges::views::transform;

  if (expr->is<Sum>())
    return ex<Sum>(*expr | transform([&](auto&& x) {
      return tensor_hypercontract(x, aux_space, tensor_label,
                                  outer_factor_label, core_tensor_label);
    }));

  else if (expr->is<Tensor>()) {
    auto const& tensor = expr->as<Tensor>();
    if (tensor.label() == tensor_label &&
        detail::has_two_particle_slots(tensor))
      return tensor_hypercontract_impl(tensor, Index(aux_space, 1),
                                       Index(aux_space, 2), outer_factor_label,
                                       core_tensor_label);
    else
      return expr;
  } else if (expr->is<Product>()) {
    auto const& prod = expr->as<Product>();

    Product result;
    result.scale(prod.scalar());
    size_t aux_ix = 0;
    for (auto&& f : prod.factors()) {
      if (f->is<Tensor>() && f->as<Tensor>().label() == tensor_label &&
          detail::has_two_particle_slots(f->as<Tensor>())) {
        auto const& g = f->as<Tensor>();
        auto index1 = Index(aux_space, ++aux_ix);
        auto index2 = Index(aux_space, ++aux_ix);
        auto g_thc = tensor_hypercontract_impl(
            g, index1, index2, outer_factor_label, core_tensor_label);
        result.append(1, std::move(g_thc), Product::Flatten::Yes);
      } else {
        result.append(1, f, Product::Flatten::No);
      }
    }
    return ex<Product>(std::move(result));
  } else {
    return expr;
  }
}

}  // namespace sequant::mbpt
