#ifndef SEQUANT_DOMAIN_MBPT_TAYLOR_SERIES_HPP
#define SEQUANT_DOMAIN_MBPT_TAYLOR_SERIES_HPP

#include <SeQuant/core/container.hpp>
#include <SeQuant/core/expr_fwd.hpp>

#include <cstddef>
#include <functional>
#include <string_view>

namespace sequant {
class Index;
class IndexBasis;
}  // namespace sequant

namespace sequant::mbpt {

/// @return @p expr where every tensor labelled @p label , or its adjoint
/// label, is replaced by its Taylor series in @p strength through @p order :
/// p → Σ_k (1/k!) ε^k p⁽ᵏ⁾, the coefficient p⁽ᵏ⁾ being p labelled by
/// detail::decorate_with_pert_order(label, k), with its slots and symmetries.
/// For a strength tensor ε{;;z} the k-th term is
/// (1/k!) p⁽ᵏ⁾{…;z_1…z_k} ε{;;z_1}…ε{;;z_k}, the z_j temporary indices
/// (Index::make_tmp_index) named unlike any index of @p expr , and appended to
/// the leaf's auxiliary indices. The coefficient of p⁺ is the adjoint of that
/// of p, p being bra-ket Nonsymm as adjoint() labels no other tensor with ⁺.
/// Nothing is expanded or truncated. A strength that already occurs in
/// @p expr is accepted: it is the same quantity.
/// @param label a nonempty label that is not an adjoint label
/// @param strength an unconjugated Variable, or a tensor with one auxiliary
/// index, without protoindices, and no other slot; the index space of that
/// index is the caller's choice. It is labelled neither @p label nor like a
/// coefficient
/// @throw Exception for a null argument, another @p label or @p strength ,
/// @p order above 9, an mbpt::Operator or a Variable labelled @p label in
/// @p expr , a leaf of @p label under a TensorPower, or a tensor in @p expr
/// labelled like a coefficient p⁽ᵏ⁾ (or its adjoint), 1 ≤ k ≤ @p order
[[nodiscard]] ExprPtr taylor_series(const ExprPtr& expr,
                                    std::wstring_view label,
                                    const ExprPtr& strength, std::size_t order);

/// @return @p expr with every tensor labelled @p leaf replaced by i d/dt of the
/// Taylor series of @p label in @p strength through @p order , the strength
/// oscillating at the frequencies of @p frequency
///
/// The time derivative. The strength oscillates: i dε{;;z}/dt is
/// ε{;;u} ω{;;u,z} summed over u, ω being the frequency tensor, the matrix of
/// i d/dt on the perturbations (ω{;;u,z} = ω_z δ{u;z} for perturbations at
/// the frequencies ω_z). The term of order k of the Taylor series that
/// taylor_series() writes, (1/k!) p⁽ᵏ⁾{…;z_1…z_k} ε{;;z_1} … ε{;;z_k}, then
/// becomes Σ_{j=1..k} (1/k!) p⁽ᵏ⁾{…;z_1…z_k} · Π_{i≠j} ε{;;z_i} ·
/// ε{;;u} ω{;;u,z_j}: each strength factor in turn replaced by
/// ε{;;u} ω{;;u,z_j}. The term of order 0 does not depend on time: at
/// @p order 0 every leaf becomes 0, whereas taylor_series() at order 0 keeps
/// it.
///
/// The form of the result. The coefficient p⁽ᵏ⁾ is the one taylor_series()
/// writes for a leaf labelled @p label with the slots and symmetries of the
/// replaced leaf; ω has the label and symmetries of @p frequency . The z_i of
/// one leaf and order are shared by its k terms, each u is new, and all are
/// named unlike any index of @p expr . Nothing is expanded or simplified.
///
/// Two uses. The substitution is leaf by leaf. If @p leaf is not @p label ,
/// the leaf stands for i d/dt of the tensor @p label , whose Taylor series
/// was substituted before: coefficients of @p label in @p expr are accepted,
/// through @p order . If @p leaf is @p label , the result is i d/dt of
/// @p expr only where @p expr is linear in the leaf and holds nothing else
/// that depends on time (λ λ g gives Dλ·Dλ·g, D being i d/dt); coefficients
/// of @p label in @p expr are then rejected, as only the zeroth-order leaf
/// would be replaced.
/// @param expr the expression whose leaves labelled @p leaf are replaced
/// @param leaf the label of the tensors to replace: nonempty, not an adjoint
/// label, and neither the label of the strength nor that of a coefficient of
/// @p label
/// @param label the label whose Taylor series is differentiated, as
/// taylor_series() takes it
/// @param strength a tensor that taylor_series() takes as the strength (one
/// auxiliary index and no other slot), not a Variable
/// @param frequency a tensor with two auxiliary indices, both in the index
/// space of the strength's index, and no other slot, labelled unlike the
/// strength, @p label , its coefficients and @p leaf ; its index names are
/// not used
/// @param order the order given to taylor_series() for @p label ; checked where
/// @p expr holds a coefficient of @p label , and cannot be checked otherwise
/// @throw Exception for a null argument; for a @p label , @p strength or
/// @p order that taylor_series() rejects, also where @p expr holds no leaf;
/// for a Variable strength, another @p leaf or another @p frequency ; for an
/// mbpt::Operator, a Variable labelled @p leaf , the adjoint of a leaf or a
/// leaf under a TensorPower in @p expr ; if @p leaf is not @p label , for
/// coefficients of @p label (or their adjoints) in @p expr whose highest
/// order is not @p order ; and, if @p leaf is @p label , for a coefficient of
/// @p label (or its adjoint) in @p expr
[[nodiscard]] ExprPtr taylor_series_time_derivative(
    const ExprPtr& expr, std::wstring_view leaf, std::wstring_view label,
    const ExprPtr& strength, const ExprPtr& frequency, std::size_t order);

/// @return @p expr expanded, without the products that hold more than
/// @p degree factors of @p strength : the sum of the kept products, the
/// kept summand itself if one is kept, Constant(0) if none is
///
/// The derivatives by the strength up to @p degree at zero strength are
/// unchanged by the truncation. Each summand of @p expr is expanded on its
/// own.
///
/// The degree of a product. For a strength tensor, a factor of the strength
/// is a tensor with its label, no bra, no ket and one auxiliary index,
/// whatever that index is named; for a Variable, the Variable. A power of the
/// strength counts with its exponent; every other factor, such as ω or h¹,
/// counts zero.
/// @param expr the expression to truncate
/// @param strength as taylor_series() takes it
/// @param degree the highest number of factors of @p strength kept
/// @throw Exception for a null argument, a @p strength that taylor_series()
/// rejects, the adjoint of @p strength in @p expr , or a power of
/// @p strength in @p expr whose exponent is not a natural number
[[nodiscard]] ExprPtr truncate_taylor_series(const ExprPtr& expr,
                                             const ExprPtr& strength,
                                             std::size_t degree);

namespace detail {

/// calls @p f with each atom of @p e , @p e itself if it is one; the base of
/// a TensorPower is not an atom of its own
template <typename E, typename F>
void for_each_atom(E& e, const F& f) {
  if (e->is_atom())
    f(e);
  else
    e->visit(f, /*atoms_only=*/true);
}

/// @return the base of @p atom if it is a TensorPower or a Power, else @p atom
[[nodiscard]] const ExprPtr& base_of(const ExprPtr& atom);

/// @return whether @p e is an mbpt::Operator
[[nodiscard]] bool is_operator(const Expr& e);

/// @return whether @p t has the slots of a strength tensor: one auxiliary
/// index and no other slot
[[nodiscard]] bool strength_shaped(const Tensor& t);

/// @return a tensor labelled @p label with the bra @p b , the ket @p k , the
/// auxiliary indices @p a and the symmetries of @p model
[[nodiscard]] ExprPtr tensor_like(const Tensor& model, std::wstring_view label,
                                  container::svector<Index> b,
                                  container::svector<Index> k,
                                  container::svector<Index> a);

/// @return a function that returns, at each call, a new temporary index of
/// the basis it is given (Index::make_tmp_index), named unlike every index of
/// @p expr
[[nodiscard]] std::function<Index(const IndexBasis&)> fresh_indices(
    const ExprPtr& expr);

/// @throw Exception what taylor_series(expr, label, strength, order) throws,
/// except, if @p expanded is false, for a Variable labelled @p label or a leaf
/// of @p label under a TensorPower: leaves of @p label are not expanded
void check_taylor_series(const ExprPtr& expr, std::wstring_view label,
                         const ExprPtr& strength, std::size_t order,
                         bool expanded = true);

/// @return the term of order @p k of the series of the leaf @p t in
/// @p strength , as taylor_series() writes it, @p t itself for k = 0; @p label
/// is the base label of @p t , the arguments are those check_taylor_series()
/// accepts, and @p fresh makes the perturbation indices. For k > 0 it is a
/// Product whose factors are the coefficient p⁽ᵏ⁾ first, then, for a strength
/// tensor, the k strength factors ε{;;z_1} … ε{;;z_k}, for a Variable the
/// strength or its power; taylor_series_time_derivative() relies on this layout
[[nodiscard]] ExprPtr taylor_series_term(
    const Tensor& t, std::wstring_view label, const ExprPtr& strength,
    std::size_t k, const std::function<Index(const IndexBasis&)>& fresh);

/// @return a copy of @p expr where every tensor leaf for which @p make
/// returns non-null is replaced by what it returns; @p expr is not modified.
/// @p make is called for every Tensor leaf, symmetrizers and Kronecker deltas
/// included, but not for the base of a TensorPower; its argument is valid only
/// during the call. It returns null to keep the leaf, else a new expression
/// that no other call returns; indices it adds must be fresh in all of @p expr
[[nodiscard]] ExprPtr substituted(
    const ExprPtr& expr, const std::function<ExprPtr(const Tensor&)>& make);

}  // namespace detail

}  // namespace sequant::mbpt

#endif  // SEQUANT_DOMAIN_MBPT_TAYLOR_SERIES_HPP
