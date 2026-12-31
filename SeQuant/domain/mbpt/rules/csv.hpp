//
// Created by Eduard Valeyev on 3/8/25.
//

#ifndef SEQUANT_DOMAIN_MBPT_RULES_CSV_HPP
#define SEQUANT_DOMAIN_MBPT_RULES_CSV_HPP

#include <SeQuant/core/basis.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/reserved.hpp>

#include <concepts>

namespace sequant::mbpt {

///
/// expands CSVs in an expression in terms of a basis (standard unoccupieds,
/// PAOs, AOs, etc.)
///
/// \param expr The expression to be CSV-transformed.
/// \param csv_basis the basis in terms of which the CSVs are expanded: a
///                  space (its own basis, orthonormal) or a basis instance
///                  registered under a name, whose registry entry says whether
///                  it is orthonormal (IndexBasis::metric()); the rank-1/1 CSV
///                  overlap of an orthonormal basis expands into `C·C` instead
///                  of `C·s·C`
/// \param coeff_tensor_label The label of the CSV-transformation tensors that
///                           will be introduced. They are declared Hermitian
///                           (`C{μ;a} = C{a;μ}^*`) and particle (column)
///                           symmetric, so the bra- and ket-leg coefficients
///                           of a CSV are one object: the numerical backend
///                           must serve `C{μ;a}` as the conjugate transpose of
///                           `C{a;μ}`.
/// \param tensor_labels The labels of the tensors that will be
///                    transformed
/// \param basis_variance the variance of the slots of the transformed tensors
///                       that hold the indices of @p csv_basis , if it has a
///                       general metric (an orthonormal basis needs none):
///                       covariant, the default, expands each CSV in the
///                       elements of the basis, contravariant in those of its
///                       dual. A slot that held an index of @p csv_basis
///                       already keeps its variance if it has one. The slot of
///                       a coefficient tensor that is summed with a new index
///                       of @p csv_basis has the opposite variance, and its
///                       other slot, which holds the CSV, the variance that
///                       the slot of the tensor had; the two Hermitian halves
///                       of a coefficient tensor exchange their variances with
///                       their slots. SlotVariance::Unspecified adds no
///                       variances.
/// \param kramers if true, every spin(Kramers)-labeled CSV index is expanded
///                over BOTH spin flavors of the introduced expansion dummy
///                (a sum of terms): in a time-reversal-coupled (relativistic)
///                basis the CSV vectors have support on both Kramers
///                row-blocks, so the ms-conserving single-flavor expansion
///                (the default, correct non-relativistically) silently drops
///                the Kramers-off-diagonal coefficient blocks. Spin-free
///                indices are unaffected.
/// \param kramers_union (Kramers mode only) if true, expand every
///                spin-labeled CSV index over ONE spin-free expansion dummy
///                spanning the UNION of both Kramers flavors of the expansion
///                basis (one coefficient leaf per slot, no flavor sum) instead
///                of the two-flavor sum. Exact: the union index runs over the
///                same set of expansion functions; the consumer must serve the
///                union-flavor leaves (full-spinor integrals, both row halves
///                of the coefficient). Ignored unless @p kramers.
/// \return The CSV-transformed expression if CSV-tensors with labels present
///         in @c tensor_labels appear in @c expr. Otherwise returns the input
///         expression itself.
/// \throw Exception if @p csv_basis has a basis instance that the default
///        context's registry does not name
ExprPtr csv_transform(ExprPtr const& expr, const IndexBasis& csv_basis,
                      std::wstring const& coeff_tensor_label = L"C",
                      container::svector<std::wstring> const& tensor_labels =
                          {L"f", L"g", sequant::reserved::overlap_label()},
                      SlotVariance basis_variance = SlotVariance::Covariant,
                      bool kramers = false, bool kramers_union = false);

}  // namespace sequant::mbpt

#endif  // SEQUANT_DOMAIN_MBPT_RULES_CSV_HPP
