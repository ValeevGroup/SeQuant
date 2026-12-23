#ifndef SEQUANT_CORE_OPTIMIZE_EXTERNAL_INDICES_HPP
#define SEQUANT_CORE_OPTIMIZE_EXTERNAL_INDICES_HPP

#include <SeQuant/core/expr_fwd.hpp>
#include <SeQuant/core/index.hpp>

#include <string>

namespace sequant::opt {

/// \returns the indices of the head of \p result and their protoindices: the
///          indices that the optimization of its right-hand side must keep
///          open
IndexSet head_indices(ResultExpr const& result);

/// \returns the indices and protoindices that \p expr uses
IndexSet used_atoms(Expr const& expr);

/// \returns the indices and protoindices that \p expr exposes to the other
///          factors of a product: those it uses once, not those contracted
///          within it
IndexSet exposed_atoms(ExprPtr const& expr);

/// \brief A tensor that stands in for \p factor (a non-tensor factor of a
///        product, such as a Sum) while the tensor factors of the product are
///        ordered.
///
/// It has the indices that \p factor leaves open if the product is evaluated
/// as written: those used once, and, if \p externals is given, also those that
/// \p factor shares with the other factors (which use the atoms \p rest) or
/// that are external, even if \p factor uses them more than once.
///
/// \param label     Label of the tensor
/// \param factor    The factor to be replaced
/// \param rest      The atoms exposed by the other factors of the product
/// \param externals The external indices of the product, if known
ExprPtr placeholder_tensor(std::wstring label, ExprPtr const& factor,
                           IndexSet const& rest, IndexSet const* externals);

}  // namespace sequant::opt

#endif  // SEQUANT_CORE_OPTIMIZE_EXTERNAL_INDICES_HPP
