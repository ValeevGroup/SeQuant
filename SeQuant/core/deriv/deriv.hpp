#ifndef SEQUANT_CORE_DERIV_DERIV_HPP
#define SEQUANT_CORE_DERIV_DERIV_HPP

#include <SeQuant/core/container.hpp>
#include <SeQuant/core/expr_fwd.hpp>

namespace sequant::deriv {

/// @return the derivative of the explicit function @p E by each of the
/// differentiation variables @p diff_vars in turn (any number, so any order):
/// d^n E / dx_1 ... dx_n, taken left to right, with the chain rule taken
/// through the leaves of the expression of @p E that @p definitions define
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
/// one call per differentiation variable may give another result.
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
/// Free indices. The free indices of @p E are the indices of its result and
/// their protoindices, in however many slots of a term they stand, and no
/// other: every other index is summed, in two slots as in a contraction, in
/// more as in a Hadamard product. An index of a term that stands in one slot
/// (Â and Ŝ aside), or is only a protoindex, or is an index of its Â or Ŝ,
/// cannot be summed, and is rejected unless the result of @p E has it.
///
/// The result. Its expression is a flat sum of products with its scalars
/// combined and its summands that are equal as written, up to their scalar,
/// merged; it is not canonicalized. Symmetrizers are never expanded: those of
/// @p E stay factors, and that of x is put on the expression as a factor. Its
/// slots are those of @p E followed by those of each tensor of @p diff_vars in
/// turn, under the names it is written with: the ket slots of x in the bra,
/// its bra slots in the ket and its aux slots in the aux, each with the
/// variance opposite to that of the slot of x. So the free indices of the
/// derivative are those of its result, and
/// `differentiate(differentiate(E, {x}), {y})` is `differentiate(E, {x, y})`
/// (but for the metric as a differentiation variable, see above).
/// It has no label, and where slots were added, no symmetry: the symmetry of x
/// is that of the Â or Ŝ factor. With @p diff_vars empty, the result is @p E
/// as it is.
///
/// Definitions. A leaf whose label and ranks are those of the head of one of
/// @p definitions , alone or as the base of a TensorPower, is the expression
/// of that definition, with the head's slots renamed to the leaf's, slot by
/// slot: its derivative is that of the expression, times e·leaf^(e−1) under a
/// TensorPower of exponent e. The definition holds for every element of the
/// head, so a broadcast sum, such as `D{i_1,i_2;a_1,a_2} = ε{;a_1} + ε{;a_2}
/// − ε{i_1;} − ε{i_2;}`, is a definition. A leaf of the differentiation
/// variable's own block under a TensorPower is differentiated by the power
/// rule, elementwise. Definitions may use others, but not themselves. A
/// definition defines the adjoint of its head too, as the adjoint of its
/// expression, where that is another tensor (`D⁺`) and has no definition in
/// @p definitions : it depends on the adjoints of the tensors of the
/// expression, which are independent of those tensors unless they hold the
/// same elements.
/// @throw Exception for a null argument, for a @p E without an expression and
/// for an input that is rejected; the message starts with
/// `deriv::differentiate:` and names the condition. Rejected, besides the
/// above, also in the expressions of @p definitions : a definition whose head
/// is not a labeled tensor with indices, has protoindices, repeats an index or
/// has the label of a differentiation variable or of its adjoint; an expression
/// with a free index its head lacks; two definitions of one head; one that
/// holds operators; one that depends on itself; and a leaf with a definition
/// that has protoindices, a slot outside the basis of the slot of the
/// definition's head (the definition gives no elements there), or a slot over a
/// basis with a general metric of another variance than the slot of the
/// definition's head
[[nodiscard]] ResultExpr differentiate(
    const ResultExpr& E, const container::svector<ExprPtr>& diff_vars,
    const container::svector<ResultExpr>& definitions);

/// @return differentiate(E, diff_vars, {}): no definitions
[[nodiscard]] ResultExpr differentiate(
    const ResultExpr& E, const container::svector<ExprPtr>& diff_vars);

/// @return @p E where every one of @p zero_vars is zero: the terms of its
/// expression that hold one of them, in one of its equivalent forms or those
/// of its adjoint, are dropped; the result is otherwise that of @p E . Each of
/// @p zero_vars , usually a differentiation variable of an earlier
/// differentiate(), is checked as differentiate() checks a differentiation
/// variable on its own. A leaf matches an equivalent form (see differentiate())
/// if it has the equivalent form's label and ranks and each of its slots can
/// hold the equivalent form's slot in that position, in some order of the
/// form's interchangeable slots: an index space that overlaps that slot's and
/// as many protoindices. A leaf with the label of a zeroed tensor vanishes if
/// it lies inside that one tensor: if it matches an equivalent form of the
/// tensor or of its adjoint and each of its slots lies within the index space
/// of that equivalent form's slot (again in some order of its interchangeable
/// slots), whatever the basis instances of the two: in another basis of the
/// space the elements of the leaf are linear in those of the tensor. The
/// expression of the result is a flat sum of products with its scalars combined
/// and its summands that are equal as written, up to their scalar, merged, also
/// with @p zero_vars empty (unlike differentiate(E, {}), which returns @p E as
/// it is); it is not canonicalized.
/// @throw Exception for a null argument or a @p E without an expression or
/// with one that holds operators; if one of @p zero_vars is not a
/// Variable or a tensor leaf (such as a sum, a product, a symmetrizer or a
/// Kronecker delta), repeats an index, has an index whose protoindices mix its
/// slots with other labels, or declares Symmetry::Symm; if one of them stands
/// under a non-positive power; or if a leaf holds elements of a zeroed tensor
/// and lies inside none of them (also where it lies inside their union), or
/// declares other symmetries than the zeroed tensor whose elements it may
/// hold, or its protoindices do not follow its slots as that tensor's do
[[nodiscard]] ResultExpr at_zero(const ResultExpr& E,
                                 const container::svector<ExprPtr>& zero_vars);

}  // namespace sequant::deriv

#endif  // SEQUANT_CORE_DERIV_DERIV_HPP
