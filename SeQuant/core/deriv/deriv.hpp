#ifndef SEQUANT_CORE_DERIV_DERIV_HPP
#define SEQUANT_CORE_DERIV_DERIV_HPP

#include <SeQuant/core/container.hpp>
#include <SeQuant/core/expr_fwd.hpp>

namespace sequant {
class Index;
}

namespace sequant::deriv {

/// @return the derivative of the explicit function @p E by each of the
/// differentiation variables @p diff_vars in turn (any number, so any order):
/// d^n E / dx_1 ... dx_n, taken left to right; one call per differentiation
/// variable may give another result (see "Free indices" below)
///
/// Scalars. A scalar `Variable` x is complex: x and its adjoint x^* are
/// independent.
///
/// The leaves differentiated by a tensor leaf x. Let G be the positional
/// gradient of @p E by x. It reads the leaves of @p E with x's label and ranks
/// and, where x^+ holds the same elements as x but the exchange of bra and ket
/// is no operation of x (see below), those with the label and ranks of x^+, at
/// the exchanged position, as they are written, as elements of one
/// unconstrained array; G(J) is the derivative by the element at position J.
///
/// The symmetry of x. The operations of x are the permutations its
/// declared symmetry allows: for Symmetry::Antisymm the permutations of the
/// bra slots times those of the ket slots, each with its sign; for
/// Symmetry::Nonsymm with ColumnSymmetry::Symm the permutations of the
/// columns; each alone and, where that is an operation (see below), followed
/// by the exchange of bra and ket; and, a protoindex list being unordered,
/// each of these with every order of each distinct protoindex list of x whose
/// labels are not slots of x. At a position J of x's block (the list of the
/// bases of its slots) the result is the sum of G over all operations g of x:
/// `differentiate(E, x)(J) = sum_g sign(g) G(g J)`. At J this is the derivative
/// by the independent element J (along J and its symmetry partners) times the
/// order of J's stabilizer, the number of operations that map J to itself: for
/// the bra-ket symmetric `h{p_3;p_4}` over one space, the derivative by the
/// independent element where p_3 ≠ p_4, and twice it on the diagonal,
/// p_3 = p_4.
///
/// Equivalent forms and interchangeable slots. A symmetry-equivalent form, in
/// short equivalent form, of x is x with its indices in the slot order an
/// operation makes, with that operation's sign. The sum is taken over the
/// equivalent forms of x, as the sign times the derivative by that equivalent
/// form, except that the operations that permute interchangeable slots are
/// summed by one Â or Ŝ factor. Two slots of one side are interchangeable if
/// their bases differ at most in the index space (one basis instance, metric
/// and field), they have one variance, carry the same protoindices, and each
/// protoindex list of x holds both or neither; two columns are interchangeable
/// if their bra slots are interchangeable and their ket slots are
/// interchangeable. A Kronecker delta of a summed index with an
/// interchangeable slot is summed away only if the index runs over the spaces
/// of all the slots interchangeable with it; otherwise it stays as a factor,
/// and is zero in the images of the Â or Ŝ factor that give it two disjoint
/// spaces (see drop_terms_with_disjoint_kronecker()).
///
/// The adjoint. If x^+ holds other numbers than x (no bra-ket symmetry, or
/// BraKetSymmetry::Conjugate, over a complex field), the derivative is
/// Wirtinger's: leaves written as x^+ are held fixed. If x^+ holds the same
/// elements as x (BraKetSymmetry::Symm, or a real base field), the exchange of
/// bra and ket is an operation of x where x has bra-ket symmetry and bra and
/// ket have one nonzero rank; otherwise the result is the derivative by x plus
/// the derivative by x^+.
///
/// Basis instances. A leaf over another basis instance than x's
/// (different_instances()) holds the elements of x transformed to its basis:
/// the two instances are orthonormal bases of one space, so each slot
/// transforms by their overlap, `t{a<1>;i} = Σ_b s{a<1>;b<2>} t{b<2>;i}`, and
/// the overlap is a factor of the derivative where one basis has a Kronecker
/// delta. A leaf over another instance that has protoindices is rejected. An
/// index without a basis
/// instance stands for any basis of its space, so such a leaf is taken in the
/// basis of x: the derivative of `t{a;i} g{i;a}` by `t{a<2>;i}` is `g{i;a<2>}`.
/// The reverse, a leaf over a basis instance and x without one, is rejected:
/// x does not name the basis the derivative is taken in.
///
/// Slot variances. Over a basis with a general metric the elements of a leaf
/// in a slot of another variance than x's slot (see SlotVariance) are those of
/// x transformed by the metric: `t{˅a;i} = Σ_b s{˅a;˅b} t{˄b;i}`, so the
/// derivative has the overlap `s{˅a;˅b}`, and the inverse of the overlap where
/// the variances are the other way round. Likewise the overlap between two
/// basis instances is that of the bases or their duals that the variances
/// name: `t{˄a<1>;i}` by `t{˄b<2>;j}` has `s{˄a<1>;˅b<2>}`. In each such factor
/// and in each Kronecker delta that stays, the slot that holds the index of
/// the leaf has the variance of the leaf's slot, and the slot that holds the
/// index of x the variance opposite to that of x's slot. The variance of a
/// slot of x moves with its index to the equivalent forms of x, and slots of
/// x of two variances are not interchangeable. Over a basis with a general
/// metric a slot of a leaf and that of x have both a variance or neither;
/// with neither, a leaf over another basis instance is rejected.
///
/// The metric as the differentiation variable. If x is the metric of a basis
/// or its inverse (the overlap in two slots of one basis with a general
/// metric that have one variance, without protoindices), an overlap leaf in
/// the variance of x is x, one in the other variance its inverse, with the
/// derivative of an inverse, `s{˄a;˄b}` by `s{˅c;˅d}` being
/// `−s{˄a;˄c} s{˄d;˄b}`, and one whose slots differ in variance is a
/// Kronecker delta, whose derivative is zero. A leaf of any other tensor
/// holds, as it is written, elements that do not depend on the metric: its
/// derivative is zero. A tensor that the function or the definitions write
/// in two variances in one slot over the basis of x is therefore rejected,
/// since one of the two depends on the metric; so is one written in another
/// variance than a differentiation variable of that tensor, which holds the
/// independent elements; the variables of another call are not known, so
/// here too one call per differentiation variable may give another result.
/// A leaf over the space of x without a basis instance is taken in the basis
/// of x. An overlap within one basis instance with a variance over a basis
/// with a general metric is a differentiation variable only as that metric
/// or its inverse. For it, an overlap leaf between two basis instances is
/// rejected, and so is its inverse over another basis than that of x, such
/// as a larger space: the inverse of a block of the metric is not a block of
/// its inverse. The factors of the derivative are leaves of x, with the
/// symmetries x declares. Without variances, and between two basis
/// instances, the overlap is a tensor like any other.
///
/// Powers. A leaf of x under a TensorPower of exponent e is differentiated
/// element by element: its derivative is e times the leaf raised to e − 1, and
/// the result is then a Hadamard product.
///
/// Free indices and the form of the result. The free indices of a term of
/// @p E are those in one slot (Â and Ŝ aside), those that are only
/// protoindices, those of its Â and Ŝ, and the protoindices of all of these,
/// however many slots hold them; every other index is summed, in two slots as
/// in a contraction, in more as in a Hadamard product. The free indices of the
/// result are those of @p E plus those of each of @p diff_vars , under the
/// names it is written with; those of one stay free in the derivatives by the
/// later ones, and so do their protoindices, wherever they stand. A
/// separate call reads them from its function like any other index, so
/// `differentiate(differentiate(E, {x}), {y})` is `differentiate(E, {x, y})`
/// only where it reads each index of x as free; where a term of
/// `differentiate(E, {x})` holds an index of x in two or more slots and the
/// rule above does not make it free, as in the derivative of a Hadamard
/// product, it reads the index as summed. The overloads that are told the
/// free indices of @p E read no index of those as summed. The result is a flat
/// sum of products
/// with its scalars combined and its summands that are equal as written, up to
/// their scalar, merged; it is not canonicalized. With @p diff_vars empty, the
/// result is @p E as it is. Symmetrizers are never expanded: those of @p E stay
/// factors, and that of x is put on the result as a factor.
/// @throw Exception for a null argument and for an input that is rejected;
/// the message starts with `deriv::differentiate:` and names the condition
[[nodiscard]] ExprPtr differentiate(
    const ExprPtr& E, const container::svector<ExprPtr>& diff_vars);

/// @return differentiate(E, diff_vars), with the chain rule taken through the
/// leaves of @p E that @p definitions define
///
/// A leaf whose label and ranks are those of the head of one of
/// @p definitions , alone or as the base of a TensorPower, is the expression
/// of that definition, with the head's slots renamed to the leaf's, slot by
/// slot: its derivative is that of the expression, times e·leaf^(e−1) under a
/// TensorPower of exponent e. The definition holds for every element of the
/// head, so a broadcast sum, such as `D{i_1,i_2;a_1,a_2} = ε{;a_1} + ε{;a_2}
/// − ε{i_1;} − ε{i_2;}`, is a definition. A leaf of the differentiation
/// variable's own block under a TensorPower is differentiated by the power
/// rule, elementwise. Definitions may use others, but not themselves.
/// @throw Exception for what differentiate(E, diff_vars) rejects, also in the
/// expressions of @p definitions ; for a definition whose head is not a
/// labeled tensor with indices, has protoindices, repeats an index or has
/// the label of a
/// differentiation variable; for an expression with a free index its head
/// lacks; for two definitions of one head; for one that holds operators; for
/// one that depends on itself; and for a leaf with a definition that has
/// protoindices, a slot outside the basis of the slot of the definition's
/// head (the definition gives no elements there), or a slot over a basis
/// with a general metric of another variance than the slot of the
/// definition's head
[[nodiscard]] ExprPtr differentiate(
    const ExprPtr& E, const container::svector<ExprPtr>& diff_vars,
    const container::svector<ResultExpr>& definitions);

/// @return differentiate(E, diff_vars, definitions), with each of
/// @p free_indices a free index of @p E wherever it stands
///
/// An index of @p free_indices is free in every term of @p E that holds it,
/// in however many slots, and so are its protoindices; it stays free in the
/// derivatives. The other indices are read from each term as
/// differentiate(E, diff_vars) reads them. This is how to differentiate a
/// function whose free indices stand in two or more slots, such as a Hadamard
/// product, an open hyperindex or an earlier derivative: with `F` the free
/// indices of @p E and `Fx` those and the indices of x,
/// `differentiate(differentiate(E, {x}, {}, F), {y}, {}, Fx)` is
/// `differentiate(E, {x, y}, {}, F)`.
/// @throw Exception for what differentiate(E, diff_vars, definitions) rejects
[[nodiscard]] ExprPtr differentiate(
    const ExprPtr& E, const container::svector<ExprPtr>& diff_vars,
    const container::svector<ResultExpr>& definitions,
    const container::set<Index>& free_indices);

/// @return the derivative of the expression of @p E , whose free indices are
/// those of the result of @p E and their protoindices, and no other: as
/// `differentiate(E.expression(), diff_vars, definitions, free_indices)` with
/// those for `free_indices`
/// @throw Exception for what that call rejects; for a @p E without an
/// expression; and for a term of the expression with a free index the result
/// of @p E lacks
[[nodiscard]] ExprPtr differentiate(
    const ResultExpr& E, const container::svector<ExprPtr>& diff_vars,
    const container::svector<ResultExpr>& definitions);

/// @return differentiate(E, diff_vars, {}): no definitions
[[nodiscard]] ExprPtr differentiate(
    const ResultExpr& E, const container::svector<ExprPtr>& diff_vars);

/// @return @p E where every one of @p zero_vars is zero: the terms that hold
/// one of them, in one of its equivalent forms or those of its adjoint, are
/// dropped. Each of @p zero_vars , usually a differentiation variable of an
/// earlier differentiate(), is checked as differentiate() checks a
/// differentiation variable on its own. A leaf matches an equivalent form (see
/// differentiate()) if it has the equivalent form's label and ranks and each of
/// its slots can hold the equivalent form's slot in that position, in some
/// order of the form's interchangeable slots: an index space that overlaps
/// that slot's and as many protoindices. A leaf with the
/// label of a zeroed tensor vanishes if it lies inside that one tensor: if it
/// matches an equivalent form of the tensor or of its adjoint and each of its
/// slots lies within the index space of that equivalent form's slot (again in
/// some order of its interchangeable slots), whatever
/// the basis instances of the two: in another basis of the space the elements
/// of the leaf are linear in those of the tensor. The result
/// is a flat sum of products with its scalars combined and its summands that
/// are equal as written, up to their scalar, merged, also with @p zero_vars
/// empty (unlike differentiate(E, {}), which returns @p E as it is); it is not
/// canonicalized.
/// @throw Exception for a null argument; if one of @p zero_vars is not a
/// Variable or a tensor leaf (such as a sum, a product, a symmetrizer or a
/// Kronecker delta), repeats an index, has an index whose protoindices mix its
/// slots with other labels, or declares Symmetry::Symm; if one of them stands
/// under a non-positive power; or if a leaf holds elements of a zeroed tensor
/// and lies inside none of them (also where it lies inside their union), or
/// declares other symmetries than the zeroed tensor whose elements it may
/// hold, or its protoindices do not follow its slots as that tensor's do
[[nodiscard]] ExprPtr at_zero(const ExprPtr& E,
                              const container::svector<ExprPtr>& zero_vars);

}  // namespace sequant::deriv

#endif  // SEQUANT_CORE_DERIV_DERIV_HPP
