Symbolic Differentiation
==========================

:doc:`The user guide page </user/guide/differentiation>` covers what :func:`sequant::deriv::differentiate` and
:func:`sequant::deriv::at_zero` compute, the convention of the result for a symmetric differentiation variable, and the
scope rules; this page assumes them. It describes how ``differentiate`` arrives at that result
(``SeQuant/core/deriv/deriv.cpp``), and how the tests under ``tests/unit/deriv`` decide that the result is right.

The engine is built from core calls only: it expands with :func:`sequant::expand`, writes the differentiation variable
in core's canonical form of a single tensor with :class:`sequant::TensorBlockCanonicalizer`, counts indices with
``get_used_indices_with_counts``, renames with :func:`sequant::transform_expr`, and builds Kronecker deltas and
symmetrizers with :func:`sequant::make_kronecker`, ``make_antisymmetrizer`` and ``make_symmetrizer``. Its own parts are
the product rule, the scalar rule, the symmetry-equivalent forms of the differentiation variable, the pairing of a
leaf's labels with an equivalent form's, the factor for the interchangeable slots, and the checks. The user page defines
equivalent forms and interchangeable slots.

The pipeline
--------------

``differentiate`` takes the differentiation variables one at a time. For each, :math:`x`, it runs three stages:

1. **Check and set up.** No calculus happens here. Products are distributed over sums (symmetrizers stay factors), every
   check runs and throws before the derivative by :math:`x` is taken, and in each term the summed indices that share a
   name with an index of :math:`x` (a slot index or a protoindex) are renamed to fresh temporary indices, so that the
   names of :math:`x` are free to be given to the leaf's summed indices. External indices are never renamed; an
   :math:`x` written with the name of one is rejected instead.
2. **Apply the differentiation rule.**

   .. math::

      \mathrm{differentiate}(E, x) = \sum_y s_y\, P_y\bigl[D_y(E)\bigr]

   where :math:`y` runs over the equivalent forms of :math:`x` (next section) and :math:`s_y` is the sign of the
   operation that makes :math:`y` times the phase of core's canonical form of :math:`x`, the sign that
   ``TensorBlockCanonicalizer`` returns. :math:`D_y` is the product rule over the factors of each term, with the
   elementary derivative of a leaf by the equivalent form :math:`y` (or the scalar rule for a ``Variable``);
   :math:`P_y` puts the symmetrizer over the interchangeable slots of :math:`y` on each term. The permutations of
   interchangeable slots are left to SeQuant's symmetrizers, which commute with differentiation: they are never
   expanded or enumerated.
3. **Clean up** with :func:`sequant::rapid_simplify`, which flattens, combines scalars and drops zero terms while
   leaving every index name as it is. :func:`sequant::simplify` is not used, for the reason the user page's note gives:
   it renames or reorders the indices a symmetrizer carries, and the result would no longer be an array over the
   names of :math:`x`. Summands that are the same product as written, up to their scalar, are then merged into one.

The term of each equivalent form is the plain gradient by that equivalent form, not a transform of another term, so it
is exact whatever the other tensors and scalars of :math:`E` are. Each term carries its symmetrizer in the layout of its
own equivalent form (``Â{a;i}`` on one, ``Â{i;a}`` on another), so every contraction still pairs a bra slot with a ket
slot.

The equivalent forms of the differentiation variable
-------------------------------------------------------

The convention of the user page sums the derivative by each position over every *operation* of :math:`x`: each
permutation of its slots that its declared symmetry allows, with its sign, alone and, where that is an operation,
followed by the exchange of bra and ket. The engine splits the operations in two. Those that permute interchangeable
slots (defined below) are summed by one symmetrizer factor. Every other operation makes another equivalent form of
:math:`x`. Equivalent forms that differ only by a permutation of interchangeable slots form a class, and
``differentiate`` sums the rule over one equivalent form of each class, with the sign of an operation that makes it.
Below, an equivalent form of :math:`x` means such a representative.

The exchange of bra and ket is an operation where :math:`x` has bra-ket symmetry, its adjoint ``x⁺`` holds its
elements (``BraKetSymmetry::Symm``, or real index spaces) and its bra and ket have one nonzero rank. Otherwise, where
``x⁺`` holds the elements, the two orders name one stored element, and the equivalent forms of the adjoint are a
second family of equivalent forms: so for a real tensor without bra-ket symmetry, whose adjoint carries another label
(``t⁺``), and for a bra-ket symmetric one with unequal bra and ket ranks, such as ``g{i;a,b}``.

The differentiation variable is written once in core's canonical form of a single tensor, and its equivalent forms are
made from that; those of the second family are made from the adjoint of that canonical form as it is, since core's
canonical form of the adjoint of a bra-ket symmetric tensor may be that of the tensor itself again. The leaves of
:math:`E` are compared with each equivalent form as they are written; neither a leaf nor the whole expression is
canonicalized. A leaf *matches* an equivalent form if it is an occurrence of :math:`x` in that equivalent form, as the
user page defines it. Compared as written, a leaf over a larger index space matches every equivalent form whose elements
it holds and gives a term for each: ``h{p_1;p_2}`` holds the bra-ket symmetric ``h{i;a}`` both at ``(i, a)`` and at
``(a, i)``. Canonicalizing a leaf first would also break the layout of the symmetrizer. Core's canonical form of a
bra-ket symmetric leaf may exchange its bra and ket; the canonicalized leaf then matches the equivalent form whose bra
is the written leaf's ket, and the symmetrizer laid out by that equivalent form holds in its bra the indices that the
rest of the term holds in its bra, so a contraction would pair two bra slots. Canonicalizing all of :math:`E` would not
spare the comparison with each equivalent form either: core's canonical form of a product orders a leaf's slots by the
canonical order of the index graph, not by index space, so ``W{i_1,a_1;a_2,i_2}:N-N-N g{a_2,i_2;i_1,a_1}:A-N-S`` comes
back with ``g{a_1,i_2;i_1,a_2}``, not in core's canonical form ``g{i,a;i,a}`` of a single tensor of that block.

``at_zero`` uses the same equivalent forms, of each listed tensor and of its adjoint whatever the index spaces: it drops
a term with a leaf that matches some equivalent form and lies inside it, each slot within the index space of the
equivalent form's slot whatever the basis instances, and it rejects a leaf that matches some equivalent form and lies inside none, since setting the
tensor to zero would leave that leaf neither zero nor unchanged.

Summed and external indices
-----------------------------

Whether a label of a leaf is renamed or keeps a Kronecker delta depends on whether it is summed in its term, and the
engine reads that from the term, with no list of external indices from the caller. Over the factors of the term other
than ``Â`` and ``Ŝ``, an index is summed if it stands in two slots or more (bra, ket and auxiliary counted together):
two for a contraction, more for a Hadamard product, as in a perturbative correction :math:`\sum L \odot D^{-1} \cdot R`
or a hyperindex of a factorized integral. An index in fewer slots is external: one in a single slot, and one that stands
in no slot and appears only as a protoindex, such as the pair label of a trace over that pair's virtual space. A
protoindex of an external index is external too, in however many slots it stands. ``differentiate`` also passes the
indices of each differentiation variable to the derivatives by the later ones as known external indices: a derivative of
a Hadamard product holds them in two slots (``-D{i_2;a_2}^(-2) r{a_2;i_2}``), where the count alone would read them as
summed. An index of ``Â`` or ``Ŝ`` is external, in however many other slots it stands. An auxiliary index counts like
any other. The symmetrizers are left out because their indices are the external indices of a residual: counted, they
would make each external index of ``Â{i_1;a_1} v{a_1,i_2;i_1,a_2}`` look summed.

The elementary derivative
---------------------------

All pairing of indices happens in one function, ``elementary``. The labels of a matching leaf are paired with those of
the equivalent form :math:`y`:

- the index of each slot with :math:`y`'s index in the same slot;
- a protoindex that is itself a slot index of the leaf: it is paired already, through that slot (:math:`y` must lay
  out its protoindices the same way, else the input is rejected);
- a protoindex that is not a slot, such as the pair label of a per-pair rotation, with :math:`y`'s protoindex in the
  same place of the list. A protoindex list is unordered, so every order of each distinct list of :math:`y` is taken
  and the terms are summed, over the Cartesian product of :math:`y`'s distinct lists. Where two labels of :math:`y`
  coincide, two of these terms coincide, which is the factor the convention gives an element that a symmetry maps to
  itself.

For each pair, a label that is summed in the term and whose basis includes :math:`y`'s is renamed to :math:`y`'s label
everywhere else in the term: this is the Kronecker delta summed away. Otherwise a slot index keeps the Kronecker delta
as a factor: when the label is external, since renaming it would change the free indices of the result; when the leaf
holds it twice (a trace), since it has taken one of :math:`y`'s names already; and when it runs over less than
:math:`y`'s label does, since summing the delta away would widen the remaining sum to all of :math:`y`'s index space.
A protoindex label that is not a slot must be renamed through at least one of its pairs, and only its other pairs, as
in a trace, keep their deltas; when it is renamed through none, because it is external or runs over less than
:math:`y`'s label, the input is rejected (see below). A Kronecker delta between two disjoint index spaces is zero, and
so is the term that would carry it: the trace ``h{p_1;p_1}`` by ``h{i;a}`` is zero.

Powers and definitions
------------------------

A leaf of :math:`y`'s block under a ``TensorPower`` of exponent :math:`e` is paired by ``elementary`` as a bare leaf
would be, and the term gains :math:`e` times the base raised to :math:`e - 1`, under the same renames: the leaf's summed
labels become :math:`y`'s, so the result is a Hadamard product whose free indices stand in two slots. A leaf that has a
definition (a ``ResultExpr`` passed to ``differentiate``) is replaced, for the derivative of its own factor only, by the
definition's expression with the head's slots renamed to the leaf's and its summed indices to temporaries; that
expression is differentiated recursively, the leaf's slots counted as its external indices, and a Kronecker delta it
leaves between a slot that is summed in the outer term and an index of :math:`y` is summed away there, as ``elementary``
would. Under a ``TensorPower`` the power rule's factor multiplies the result. The definitions are checked once per
differentiation variable, for a cycle among them and for the leaves the checks below apply to.

A derivative is not a contraction
-----------------------------------

Within one basis the deltas are built with ``make_kronecker``, never with ``make_identity``. A contraction pairs a
vector with a covector through the metric, so two orbitals of a basis with a general metric contract to their overlap,
which is what ``make_identity`` returns. A derivative pairs a coordinate with itself, which is a Kronecker delta in any
coordinate system: orthonormal, non-orthogonal or overcomplete. The pair natural orbitals (a virtual basis computed for each occupied pair) of all
pairs form an overcomplete set, but the amplitudes are not one object expanded in it: each pair has its own tensor in
its own basis, and elements of different pairs are independent. The redundancy shows up elsewhere: as the overlaps the
function itself holds where one pair's amplitudes enter another pair's equation, and as linearly dependent
stationarity equations. Neither is a rule of differentiation.

Two basis instances of one index space (``different_instances``) are another matter: a leaf over instance 1 and a
differentiation variable over instance 2 are one tensor in two orthonormal bases of that space, so the elements of the
leaf are linear in those of the variable, with the overlap of the two bases as the coefficient in each slot.
``elementary`` therefore pairs such a slot through ``make_overlap``, the leaf's index against the variable's in a bra
slot and the reverse in a ket slot, and never renames the leaf's index, since ``includes`` does not hold between two
instances. The term is still dropped where the two index spaces are disjoint: the instances span the same space, so the
overlap between, say, the virtual orbitals of one and the occupied orbitals of the other is zero. A basis that depends
on protoindices has no counterpart in another instance, so such a leaf is rejected.

With a general metric the elements in a slot depend on its variance, and ``elementary`` reads the variance of each slot
of the leaf and of the equivalent form. Two slots of one basis that differ in variance are related by the metric or its
inverse, and two instances by the overlap of the bases or duals that the variances name; both are one rule: the factor
is ``make_overlap`` (``make_kronecker`` where nothing transforms), the slot with the leaf's index has the variance of
the leaf's slot, and the slot with the variable's index the variance opposite to that of the variable's slot, since
that slot of the derivative is contracted with the variable. A slot that transforms is never renamed. Without variances
the transformation between two instances, one with a general metric, is not determined, and the leaf is rejected; so is
a pair of slots of which only one has a variance. ``equivalent_forms`` moves the variance of a slot with its index, as
core's canonicalization does, so the bra-ket exchange of ``f{˄a;˅b}`` is ``f{˅b;˄a}``, and two slots that differ in
variance are not interchangeable: ``Â`` does not permute them.

That rule takes the leaf for the variable with a slot transformed by a metric that is held fixed, which fails when the
variable is the metric. ``is_metric`` recognizes that variable, and ``elementary`` then treats an overlap leaf by its
variances: in the variable's, it is the variable; in the other, its inverse, whose derivative
:math:`-S^{-1} (\partial S) S^{-1}` is what the transformation rule gives with the opposite sign, so ``Elementary``
carries a sign; with two variances it is a Kronecker delta and has no derivative. What the other leaves depend on is a
convention, not a consequence: :math:`t^a` and :math:`t_a` cannot both be independent of the metric. The convention is
that a leaf holds the elements it is written in, and ``check_held_fixed`` rejects a tensor that stands in two
variances in a slot over the basis of the metric, up to the symmetry of the tensor (``equivalent_forms``), with the
other differentiation variables of the call counted as written. The order of two differentiation variables then does
not matter: either the derivative by the tensor comes first and leaves the metric it brought in, or the metric comes
first and the leaf that would have brought it in is rejected. Two leaves are compared only where they can hold one
element (the spaces of their slots overlap), and the adjoint of a tensor with bra-ket symmetry counts as one of its
forms. An overlap between two basis instances is rejected for a metric, since it is not known whether the other basis
or the overlap with it is held fixed; so is the inverse over another basis than the variable's, since the inverse of a
block is not a block of the inverse. The factors that the rule leaves are copies of the variable, not ``make_overlap``,
so that they are its leaves in a further derivative whatever bra-ket symmetry it declares.

The symmetrizer of the differentiation variable
-------------------------------------------------

SeQuant's ``Â`` and ``Ŝ`` are normalized: expanded, ``Â`` over two bra and two ket slots is a quarter of the signed sum
of its four permutations. Two slots of one side that the symmetry of :math:`x` relates are *interchangeable* if they
have one basis (index space and basis instance) and one variance, carry the same protoindices, and are both or neither
in each protoindex list of :math:`x`; two columns of a column-symmetric :math:`x` are interchangeable if their bra slots are
interchangeable and their ket slots are interchangeable. The sum over the :math:`n` permutations of interchangeable
slots is therefore :math:`n` times the symmetrizer: :math:`|B|!\,|K|!\,\hat{A}` for a group :math:`B` of interchangeable
bra slots and :math:`K` of interchangeable ket slots of an antisymmetric :math:`x`, and :math:`|C|!\,\hat{S}` for a
group :math:`C` of interchangeable columns of a column-symmetric one. A group may be part of a side, such as the two
occupied slots of a bra ``(i, i, a)``. The condition on the protoindex lists keeps a permutation of interchangeable
slots from changing which slot a protoindex refers to: the ket slots ``i_5`` and ``i_6`` of
``t{a_5<i_5>,a_6<i_5,i_6>;i_5,i_6}`` are not interchangeable, since only ``i_6`` is outside the list of ``a_5``, so
their exchange is an equivalent form of its own.

What a symmetrizer over interchangeable slots cannot express is rejected rather than approximated: ``Symmetry::Symm``,
for which SeQuant has no symmetrizer; two groups of interchangeable slots on one side; and a column-symmetric :math:`x`
with unequal bra and ket ranks, whose unpaired slots core also permutes (one with at most one slot on each side has no
permutation to express, and is accepted).

Three more checks guard the matching itself. A leaf with :math:`x`'s label whose slots could hold elements of :math:`x`
and that declares other symmetries would be read, position by position, as the same array with other symmetries. A leaf
must lay out its protoindices as each equivalent form it matches does (the same slots as protoindices, one list where
the equivalent form has one), since ``elementary`` pairs the lists slot by slot. And a protoindex label of a leaf that
is not a slot is not renamed when it is external or runs over less than the label of :math:`x`, and a
Kronecker delta would put it into one more slot: an external label that stands in a slot of the term would then look
summed (SeQuant reads an index in exactly two slots as summed), and a summed one would stand in three slots. The engine
rejects every such label, also an external one that stands in no slot, rather than tell these cases apart. A term whose
Kronecker delta joins disjoint index spaces is zero and is dropped before this check.

The numerical check
----------------------

The tests do not trust hand-written expected values alone. Every result is also checked numerically by *the numerical
check*, an evaluator in ``tests/unit/deriv`` that knows nothing about derivatives: it fills each tensor with random data
over a small basis, with exactly its declared symmetry, and addresses protoindices by value. It computes the tangents
with dual numbers, numbers :math:`a + b\,\epsilon` with :math:`\epsilon^2 = 0`: raising an element by :math:`\epsilon`
and evaluating gives the derivative exactly, as the coefficient :math:`b`. Core's evaluation backends are not used for
this: they are optional builds, the dense ones have no protoindices, and none gives tangents.

Over a basis with a general metric the evaluator has a metric: the overlap of two covariant slots is data, that of two
contravariant ones the inverse of that matrix, with the tangent of an inverse, and that of two slots that differ in
variance the identity. A leaf of the differentiation variable's tensor in a slot of another variance is the
variable's elements summed with the metric or its inverse; any other tensor is data in the variances it is written in.
A tensor whose declared symmetry relates slots of two variances is not read, and neither is a leaf of the variable's
tensor over another basis instance (the evaluator has no overlap of two instances), so such cases are decided by their
expected values alone. An occupied space has three values: with two, an antisymmetric pair has one independent
element, and exchanging the pairs of two tensors would not show.

The numerical check states the convention as one identity. With :math:`\mathrm{tangent}(J)` the derivative of :math:`E`
when the element :math:`J` of :math:`x` and its symmetry partners are raised together, :math:`\mathrm{orbit}(J)` the
distinct partners, and :math:`|G|` the number of operations of :math:`x`, counted by the evaluator's own enumeration of
the arrangements of :math:`x`:

.. math::

   \mathrm{differentiate}(E, x)(J) \cdot |\mathrm{orbit}(J)| = |G| \cdot \mathrm{tangent}(J), \qquad
   \mathrm{differentiate}(E, x)(gJ) = \mathrm{sign}(g) \cdot \mathrm{differentiate}(E, x)(J)

The tests come in two layers. The rules layer holds hand-written one-line inputs for each rule and each rejection. A
rule test has the numerical check's verdict and, where the result is short enough to write, its exact result as well;
the others, such as a three-slot cycle, are decided by the numerical check alone. A rejection test checks the message.
The identities layer takes no hand-written input: SeQuant generates coupled-cluster singles and doubles equations (with
canonical and with cluster-specific virtual orbitals; spin-orbital, closed-shell, and open-shell for canonical
orbitals), and the expected value is an identity: the numerical check's identity for every equation by every amplitude
and multiplier and by a sample of the other tensors that ``differentiate`` accepts, each CC variant's reference
equations as derivatives of its Lagrangian, a Taylor expansion about zero that checks ``differentiate`` and ``at_zero``
together, mixed partial derivatives that commute, and the validity of each result's free indices. Each identity is shown
to fail on one deliberately wrong result. With ``SEQUANT_SKIP_LONG_TESTS`` (the CMake option, and every Debug
configuration) the identities still run over every CC variant, but only the two spin-orbital variants run every check;
the others check their reference equations in full and the remaining identities on one amplitude for each of a fixed
subset of their equations. The finite differences of the Hartree-Fock energy in a strength tensor then check its
derivatives at one value of the perturbation index and one pair of different values only.

Generators of functions
-------------------------

``mbpt::taylor_series`` and the generators in ``mbpt::hf`` (see the user page) write the functions that the engine
differentiates. They live in the many-body layer, ``SeQuant/domain/mbpt``: ``taylor_series`` labels its coefficients
with the perturbation orders of ``mbpt``'s perturbation operators (``t¹``) and recognizes ``mbpt`` operators in order to
reject them, and the ``hf`` generators are built from ``mbpt``'s operators. ``SeQuant::mbpt`` does not link
``SeQuant::deriv``: the derivative is the caller's few calls. Their tests are in ``tests/unit/deriv``, where the
numerical check is.

``taylor_series`` does not use core's ``replace`` (``SeQuant/core/utility/expr.hpp``). There a target finds only
leaves over the same index spaces, so ``f{p_1;p_2}`` does not find ``f{i_1;a_1}``, and an index that only the
replacement holds, such as a perturbation index or a summed index, keeps its name at every leaf, so a term with two
leaves of the label would hold it in four slots. ``taylor_series`` visits the leaves once and builds each replacement
from the leaf itself. Every index it adds is a new temporary index from core's counter (``Index::make_tmp_index``),
skipping the names already used in the expression, so it is new whatever state the counter is in; ``hf::energy`` and
``hf::orthonormalized`` take their new summed indices the same way.
