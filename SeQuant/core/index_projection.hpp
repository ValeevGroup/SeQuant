#ifndef SEQUANT_CORE_INDEX_PROJECTION_HPP
#define SEQUANT_CORE_INDEX_PROJECTION_HPP

#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/expressions/expr_ptr.hpp>
#include <SeQuant/core/index.hpp>

namespace sequant {

class IndexBasisRegistry;

namespace detail {

/// @return the index, without an ordinal, that projects @p idx on its
/// subspace @p sp : in the basis instance of @p idx and with its
/// protoindices if the part of that basis in @p sp is a basis (a subset of a
/// basis is still that basis). A named basis whose part in @p sp is not
/// registered does not decompose (the AOs have no part in the occupied
/// space), so its index is projected on the own, orthonormal, basis of
/// @p sp : <μ| Σ_m |m><m| = s(μ,m) <m|
Index projected_on(const IndexBasisRegistry &ibr, const IndexSpace &sp,
                   const Index &idx);

/// @return a globally-unique temporary index (see Index::make_tmp_index())
/// that projects @p idx on its subspace @p sp (see projected_on())
Index tmp_projected_on(const IndexBasisRegistry &ibr, const IndexSpace &sp,
                       const Index &idx);

/// @return what relates an index to its projection on a subspace (see
/// projected_on()), one of which is @p bra and the other @p ket : a Kronecker
/// delta if the projection is in the basis of the index, else their overlap;
/// its slots have the variances @p bra_variance and @p ket_variance
ExprPtr projection_relation(
    const IndexBasisRegistry &ibr, const Index &bra, const Index &ket,
    SlotVariance bra_variance = SlotVariance::Unspecified,
    SlotVariance ket_variance = SlotVariance::Unspecified);

}  // namespace detail
}  // namespace sequant

#endif  // SEQUANT_CORE_INDEX_PROJECTION_HPP
