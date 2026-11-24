Symbolic Differentiation
==========================

:doc:`The user guide page </user/guide/differentiation>` covers what :func:`sequant::deriv::diff` and
:func:`sequant::deriv::at_zero` compute, the convention of the result for a symmetric differentiation variable, and the
scope rules; this page assumes them. It describes how ``diff`` arrives at that result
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

``diff`` takes the differentiation variables one at a time. For each, :math:`x`, it runs three stages:

1. **Check and set up.** No calculus happens here. Products are distributed over sums (symmetrizers stay factors), every
   check runs and throws before the derivative by :math:`x` is taken, and in each term the summed indices that share a
   name with an index of :math:`x` (a slot index or a protoindex) are renamed to fresh temporary indices, so that the
   names of :math:`x` are free to be given to the leaf's summed indices. External indices are never renamed; an
   :math:`x` written with the name of one is rejected instead.
2. **Apply the differentiation rule.**

   .. math::

      \mathrm{diff}(E, x) = \sum_y s_y\, P_y\bigl[D_y(E)\bigr]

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
:math:`x`. Equivalent forms that differ only by a permutation of interchangeable slots form a class, and ``diff`` sums
the rule over one equivalent form of each class, with the sign of an operation that makes it. Below, an equivalent form
of :math:`x` means such a representative.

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
equivalent form's slot, and it rejects a leaf that matches some equivalent form and lies inside none, since setting the
tensor to zero would leave that leaf neither zero nor unchanged.

Summed and external indices
-----------------------------

Whether a label of a leaf is renamed or keeps a Kronecker delta depends on whether it is summed in its term, and the
engine reads that from the term, with no list of external indices from the caller. Over the factors of the term other
than ``Â`` and ``Ŝ``, an index is summed if it stands in two slots or more (bra, ket and auxiliary counted together):
two for a contraction, more for a Hadamard product, as in a perturbative correction :math:`\sum L \odot D^{-1} \cdot R`
or a hyperindex of a factorized integral. An index in fewer slots is external: one in a single slot, and one that stands
in no slot and appears only as a protoindex, such as the pair label of a trace over that pair's virtual space. A
protoindex of an external index is external too, in however many slots it stands. ``diff`` also passes the indices of
each differentiation variable to the derivatives by the later ones as known external indices: a derivative of a Hadamard
product holds them in two slots (``-D{i_2;a_2}^(-2) r{a_2;i_2}``), where the count alone would read them as summed. An
index of ``Â`` or ``Ŝ`` is external, in however many other slots it stands. An auxiliary index counts like any other.
The symmetrizers are left out because their indices are the external indices of a residual: counted, they would make
each external index of ``Â{i_1;a_1} v{a_1,i_2;i_1,a_2}`` look summed.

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
would be, and the term gains :math:`e` times the base raised to :math:`e - 1`, under the same renames: the leaf's
summed labels become :math:`y`'s, so the result is a Hadamard product whose free indices stand in two slots. A leaf
that has a definition (a ``ResultExpr`` passed to ``diff``) is replaced, for the derivative of its own factor only, by
the definition's expression with the head's slots renamed to the leaf's and its summed indices to temporaries; that
expression is differentiated recursively, the leaf's slots counted as its external indices, and a Kronecker delta it
leaves between a slot that is summed in the outer term and an index of :math:`y` is summed away there, as
``elementary`` would. Under a ``TensorPower`` the power rule's factor multiplies the result. The definitions are checked
once per differentiation variable, for a cycle among them and for the leaves the checks below apply to.

A derivative is not a contraction
-----------------------------------

The deltas are built with ``make_kronecker``, never with ``make_identity``. A contraction pairs a vector with a covector
through the metric, so two orbitals of different bases contract to their overlap, which is what ``make_identity``
returns. A derivative pairs a coordinate with itself, which is a Kronecker delta in any coordinate system: orthonormal,
non-orthogonal or overcomplete. The pair natural orbitals (a virtual basis computed for each occupied pair) of all
pairs form an overcomplete set, but the amplitudes are not one object expanded in it: each pair has its own tensor in
its own basis, and elements of different pairs are independent. The redundancy shows up elsewhere: as the overlaps the
function itself holds where one pair's amplitudes enter another pair's equation, and as linearly dependent
stationarity equations. Neither is a rule of differentiation.

The symmetrizer of the differentiation variable
-------------------------------------------------

SeQuant's ``Â`` and ``Ŝ`` are normalized: expanded, ``Â`` over two bra and two ket slots is a quarter of the signed sum
of its four permutations. Two slots of one side that the symmetry of :math:`x` relates are *interchangeable* if they
have one basis (index space and basis instance), carry the same protoindices, and are both or neither in each protoindex
list of :math:`x`; two columns of a column-symmetric :math:`x` are interchangeable if their bra slots are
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

The numerical check states the convention as one identity. With :math:`\mathrm{tangent}(J)` the derivative of :math:`E`
when the element :math:`J` of :math:`x` and its symmetry partners are raised together, :math:`\mathrm{orbit}(J)` the
distinct partners, and :math:`|G|` the number of operations of :math:`x`, counted by the evaluator's own enumeration of
the arrangements of :math:`x`:

.. math::

   \mathrm{diff}(E, x)(J) \cdot |\mathrm{orbit}(J)| = |G| \cdot \mathrm{tangent}(J), \qquad
   \mathrm{diff}(E, x)(gJ) = \mathrm{sign}(g) \cdot \mathrm{diff}(E, x)(J)

The tests come in two layers. The rules layer holds hand-written one-line inputs for each rule and each rejection. A
rule test has the numerical check's verdict and, where the result is short enough to write, its exact result as well;
the others, such as a three-slot cycle, are decided by the numerical check alone. A rejection test checks the message.
The identities layer takes no hand-written input: SeQuant generates coupled-cluster singles and doubles equations (with
canonical and with cluster-specific virtual orbitals; spin-orbital, closed-shell, and open-shell for canonical
orbitals), and the expected value is an identity: the numerical check's identity for every equation by every amplitude
and multiplier and by a sample of the other tensors that ``diff`` accepts, each CC variant's reference equations as
derivatives of its Lagrangian, a Taylor expansion about zero that checks ``diff`` and ``at_zero`` together, mixed
partial derivatives that commute, and the validity of each result's free indices. Each identity is shown to fail on one
deliberately wrong result. With ``SEQUANT_SKIP_LONG_TESTS`` (the CMake option, and every Debug configuration) the
identities still run over every CC variant, but only the two spin-orbital variants run every check; the others check
their reference equations in full and the remaining identities on one amplitude for each of a fixed subset of their
equations. The finite differences of the Hartree-Fock energy in a strength tensor then check its derivatives at one
value of the perturbation index and one pair of different values only.

The response tests (``deriv/response/...``, tag ``[response]``) derive the equations and functions from
``CC::quasienergy_lagrangian`` as :ref:`the user page <differentiation-response-functions>` describes, and compare them
numerically, most at a sample of elements, with expressions derived independently:

- the Lagrangian at zero strength and zero ``iṫ`` with the ground-state Lagrangian, and its derivative by the strength
  with :math:`\langle 0 | (1 + \hat\Lambda) \bar h^{(1)} | 0 \rangle` built from ``mbpt``'s operators;
- the first-order amplitude and multiplier equations with ``CC::tʼ`` and ``CC::λʼ``: spin-orbital, closed-shell, and in
  the open-shell and pair-specific CC variants of the identities layer;
- the second-order equations with the chain rule written out with directional derivatives of the parts of
  :math:`\partial L / \partial \lambda`, :math:`\partial L / \partial t` and :math:`\partial L / \partial (i\dot t)` of
  explicit order 0 and 1 in the strength;
- the reduced linear and quadratic response functions with eqs (5.32) and (5.33) of Christiansen, Jørgensen, Hättig,
  Int. J. Quantum Chem. 68, 1 (1998), each matrix of the printed formulas built as a derivative of the Lagrangian, and
  the linear one also with the polarizability expressions of doi 10.1002/wcms.1406, eqs 39 and 45, written with
  SeQuant's operators;
- the full minus the reduced linear response function with the pairings of the equations with the coefficients that
  the reduced function leaves out;
- identities that hold for any function of the strengths: the exchange of two perturbation indices, the truncation that
  leaves the derivatives through its degree unchanged, and the adjoint of a response function as its complex conjugate.

As in the identities layer, each numerical comparison is shown to fail on one deliberately wrong expression, such as
an equation without its frequency term or a printed formula with another factor. The heavier cases, most of them at
every element, carry the hidden tag ``[.slow]`` and run in no CI job; run them with
``unit_tests-sequant-deriv "[.slow]"``. A filter such as ``"[response]"`` or ``"deriv/response/*"`` selects them too;
``"[response]~[.slow]"`` selects the others. With ``SEQUANT_SKIP_LONG_TESTS`` only the test case of the Lagrangian
itself, without the numerical comparison of its text round trip, and three comparisons run: the first-order amplitude
and multiplier equations of rank 1 against ``CC::tʼ`` and ``CC::λʼ``, and the second-order rank-1 amplitude equation
from the steady state of ``diff(L, {λ})``, ``λ`` of rank 1, truncated at strength degree 2 against that from the
untruncated steady state; the time derivative of a Taylor series is then compared with the engine's through order 2,
not 3.

Generators of functions
-------------------------

``mbpt::taylor_series``, ``mbpt::taylor_series_time_derivative``, ``mbpt::truncate_taylor_series``, the generators in
``mbpt::hf`` and ``CC::quasienergy_lagrangian`` (see the user page) write the functions that the engine differentiates.
They live in the many-body layer, ``SeQuant/domain/mbpt``: ``taylor_series`` labels its coefficients with the
perturbation orders of ``mbpt``'s perturbation operators (``t¹``) and recognizes ``mbpt`` operators in order to reject
them, and the ``hf`` generators are built from ``mbpt``'s operators. ``SeQuant::mbpt`` does not link ``SeQuant::deriv``:
the derivative is the caller's few calls. Their tests are in ``tests/unit/deriv``, where the numerical check is.

``taylor_series`` does not use core's ``replace`` (``SeQuant/core/utility/expr.hpp``). There a target finds only
leaves over the same index spaces, so ``f{p_1;p_2}`` does not find ``f{i_1;a_1}``, and an index that only the
replacement holds, such as a perturbation index or a summed index, keeps its name at every leaf, so a term with two
leaves of the label would hold it in four slots. ``taylor_series`` visits the leaves once and builds each replacement
from the leaf itself. Every index it adds is a new temporary index from core's counter (``Index::make_tmp_index``),
skipping the names already used in the expression, so it is new whatever state the counter is in; ``hf::energy`` and
``hf::orthonormalized`` take their new summed indices the same way.

Three design decisions shape the response generators (see :ref:`the user page <differentiation-response-functions>`).
The time derivative of the amplitudes is a tensor of its own, ``iṫ``: the quasienergy Lagrangian is then a polynomial
in its leaves, and both stationarity conditions are derivatives by leaves. The frequency is a tensor, ``ω{;;u,z}``,
rather than a number per perturbation: ``ε{;;u} ω{;;u,z} p{...;z}`` keeps every index in at most two slots, where
``ω_z ε{;;z} p{...;z}`` would put ``z`` in three. And the steady state is a substitution: no expression holds anything
oscillating or a time integral.

``taylor_series_time_derivative`` writes each term of order :math:`k` with ``detail::taylor_series_term``, the function
with which ``taylor_series`` writes its terms, and relies on its layout: a product of the coefficient first, then the
:math:`k` strength factors ``ε{;;z_1} ... ε{;;z_k}``. It replaces the :math:`j`-th strength factor in turn by
``ε{;;u} ω{;;u,z_j}``, with a new ``u``. It does not call ``diff``, so that ``SeQuant::mbpt`` still does not link
``SeQuant::deriv``; its tests compare it with :math:`\varepsilon_u\, \omega_{uw}` times the derivative by
:math:`\varepsilon_w` that ``diff`` takes of the Taylor series. ``truncate_taylor_series`` is a pass over the expanded
expression, since ``taylor_series`` puts an unexpanded sum in place of each leaf and the degree of a product in the
strength is known only after expansion. It counts a factor of a strength tensor by its label and its slots, whatever its
index is named.
