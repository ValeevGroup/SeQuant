#include <SeQuant/core/index_projection.hpp>

#include <SeQuant/core/expressions/tensor.hpp>
#include <SeQuant/core/index_basis_registry.hpp>

namespace sequant::detail {

Index projected_on(const IndexBasisRegistry &ibr, const IndexSpace &sp,
                   const Index &idx) {
  const IndexBasis part(sp, idx.basis().basis_instance());
  return ibr.is_unregistered_part(part)
             ? Index(sp)
             : Index(ibr.resolve(part), idx.proto_indices(),
                     idx.symmetric_proto_indices());
}

Index tmp_projected_on(const IndexBasisRegistry &ibr, const IndexSpace &sp,
                       const Index &idx) {
  const Index projection = projected_on(ibr, sp, idx);
  return Index::make_tmp_index(projection.basis(), projection.proto_indices(),
                               projection.symmetric_proto_indices());
}

ExprPtr projection_relation(const IndexBasisRegistry &ibr, const Index &bra,
                            const Index &ket, SlotVariance bra_variance,
                            SlotVariance ket_variance) {
  return ibr.is_projection_on_own_basis(bra.basis(), ket.basis())
             ? make_overlap(bra, ket, bra_variance, ket_variance)
             : make_kronecker(bra, ket, bra_variance, ket_variance);
}

}  // namespace sequant::detail
