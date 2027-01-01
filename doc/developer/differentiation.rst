Symbolic Differentiation
==========================

:doc:`The user guide page </user/guide/differentiation>` covers what :func:`sequant::deriv::differentiate` and
:func:`sequant::deriv::at_zero` compute, the convention of the result for a symmetric differentiation variable, and what
is rejected; this page assumes them. It describes how ``differentiate`` arrives at that result
(``SeQuant/core/deriv/deriv.cpp``) and how the tests under ``tests/unit/deriv`` decide that the result is right. Below, a
*leaf* is a tensor of the function, a factor of a term or the base of a :class:`sequant::TensorPower` there.

The pipeline
--------------

``differentiate`` takes the differentiation variables one at a time. For each, :math:`x`, it runs three stages:

1. **Check and set up.** Products are distributed over sums (symmetrizers stay factors), the checks of :math:`x`, of the
   function and of the definitions run and throw before any derivative by :math:`x` is taken (a leaf is checked against
   the head of its definition where the chain rule reaches it), and in each term the summed indices that share a name
   with an index of :math:`x` are renamed to fresh temporary indices, so that the names of :math:`x` are free to be
   given to a leaf's summed indices. Free indices are never renamed; an :math:`x` written with the name of one is
   rejected instead.
2. **Apply the differentiation rule.**

   .. math::

      \mathrm{differentiate}(E, x) = \sum_y s_y\, P_y\bigl[D_y(E)\bigr]

   where :math:`y` runs over the equivalent forms of :math:`x` (next section) and :math:`s_y` is the sign of :math:`y`.
   :math:`D_y` is the product rule over the factors of each term, with the elementary derivative of a leaf by
   :math:`y` (or the scalar rule for a ``Variable``); :math:`P_y` puts the symmetrizer over the interchangeable slots
   of :math:`y` on each term.
3. **Clean up** with :func:`sequant::rapid_simplify`, which leaves every index name as it is, and merge the summands
   that are the same product as written. :func:`sequant::simplify` is not used: it renames or reorders the indices a
   symmetrizer carries, and the result would no longer be an array over the names of :math:`x`.

The engine is built from core calls (:func:`sequant::expand`, :class:`sequant::TensorBlockCanonicalizer`,
:func:`sequant::transform_expr`, :func:`sequant::make_kronecker`, :func:`sequant::make_overlap` and the symmetrizer
factories); its own parts are the product rule, the equivalent forms, the pairing of a leaf's indices with those of an
equivalent form, and the checks.

The equivalent forms of the differentiation variable
-------------------------------------------------------

The convention sums the derivative by each position over every symmetry operation of :math:`x`. The engine splits the
operations in two:

- Those that permute *interchangeable* slots are summed by one symmetrizer factor, never expanded or enumerated. Two
  slots of one side that the symmetry of :math:`x` relates are interchangeable if their bases differ at most in the
  index space (one basis instance, metric and field), they have one variance, carry the same protoindices, and are both
  or neither in each protoindex list of :math:`x`. SeQuant's ``Â`` and ``Ŝ`` are normalized, so the sum over the
  :math:`n` permutations of interchangeable slots is :math:`n` times the symmetrizer.
- Every other operation writes :math:`x` in another slot order, a *symmetry-equivalent form*. The forms are enumerated
  directly as the distinct arrangements of the slots, in which interchangeable slots keep their order, each also
  followed by the exchange of bra and ket where that is an operation. Each carries the sign of its operation, times the
  phase of core's canonical form of :math:`x`, from which all of them are made.

Interchangeable slots may thus be of different index spaces, and a leaf can be written with them in another order than
the equivalent form has, ``g{a_2,i_2;…}`` for the form ``g{i_3,a_3;…}``. The leaf is compared with the form up to a
permutation of the form's interchangeable slots (a matching of the leaf's slots with the slots of the form they can
hold), and differentiated by the form so permuted, with the sign of the permutation: under the symmetrizer the permuted
form stands for the same sum.

Where the adjoint of :math:`x` holds its elements but the exchange of bra and ket is not an operation (a real tensor
without bra-ket symmetry, or a bra-ket symmetric one with unequal bra and ket ranks), the equivalent forms of the
adjoint are a second family.

The invariant that makes the sum exact is that leaves are compared with each equivalent form *as they are written*:
neither a leaf nor the whole expression is canonicalized. The term of each equivalent form is then the plain gradient by
that form, whatever the other factors are, and a leaf over a larger index space matches every form whose elements it
holds and gives a term for each (one term, for the forms that the symmetrizer sums). Each term carries its symmetrizer
in the layout of its own form, so every contraction
still pairs a bra slot with a ket slot; canonicalizing a bra-ket symmetric leaf first could exchange its bra and ket and
break that pairing.

What a symmetrizer over interchangeable slots cannot express is rejected rather than approximated: ``Symmetry::Symm``,
two groups of interchangeable slots on one side, and a column-symmetric :math:`x` with unequal bra and ket ranks.

``at_zero`` uses the same equivalent forms, of each listed tensor and of its adjoint: it drops a term with a leaf that
matches a form and lies inside it, and rejects a leaf that matches some form and lies inside none.

The elementary derivative
---------------------------

All pairing of indices happens in one function, ``elementary``: the index of each slot of a matching leaf is paired with
the index of :math:`y` in that slot, and protoindices that are not slots of the leaf are paired by position, summed over
the orders of each (unordered) protoindex list of :math:`y`.

For each pair, an index that is summed in the term and whose basis includes that of :math:`y`'s index, and of every
slot of :math:`y` interchangeable with it, is renamed to :math:`y`'s index in the rest of the term: this is the
Kronecker delta summed away. Otherwise the delta stays as a factor: when the index is free, since renaming it would
change the free indices of the result; when the leaf holds it twice (a trace); and when it runs over less than
:math:`y`'s index or one of those the symmetrizer puts in its place, since summing the delta away would widen the
remaining sum in that image. A delta between two disjoint index spaces in every image of the symmetrizer is zero, and
the term is dropped; a delta that stays can be zero in some of the images, which is for whoever writes the symmetrizer
out to find (:func:`sequant::drop_terms_with_disjoint_kronecker`).

The free indices are those of the result of the function; an index in two or more slots of the factors other than
``Â`` and ``Ŝ`` that is not one of them is summed. An index in a single slot, and one of a symmetrizer (the free indices
of a residual), cannot be summed, so the function is rejected up front if its result lacks one. The indices of each
differentiation variable join the free indices for the derivatives by the later ones, and are the slots added to the
result, since the derivative of a Hadamard product holds them in two slots.

A leaf of :math:`y` under a ``TensorPower`` is paired as a bare leaf and gains the factor of the power rule. A leaf that
has a definition is replaced, for the derivative of its own factor only, by the definition's expression with the head's
slots renamed to the leaf's, which is differentiated recursively. Each definition is joined by that of the adjoint of
its head, the adjoint of its expression, where the adjoint is another tensor and the caller gave it no definition, so
that a leaf ``D⁺`` is differentiated through the definition of ``D``.

A derivative is not a contraction
-----------------------------------

Within one basis the deltas are built with ``make_kronecker``, never with ``make_identity``. A contraction pairs a
vector with a covector through the metric, so two orbitals of a basis with a general metric contract to their overlap,
which is what ``make_identity`` returns. A derivative pairs a coordinate with itself, which is a Kronecker delta in any
coordinate system: orthonormal, non-orthogonal or overcomplete.

A transformation enters only where the leaf and :math:`y` hold different elements of one tensor. Between two basis
instances of one space, or two variances of a slot over a basis with a general metric, the elements of the leaf are
linear in those of :math:`y`, and ``elementary`` pairs such a slot through ``make_overlap`` and never renames it. The
slot with the leaf's index has the variance of the leaf's slot, and the slot with :math:`y`'s index the variance
opposite to that of :math:`y`'s slot, since that slot of the derivative is contracted with a change of :math:`y`.

That rule holds the metric fixed, which fails when :math:`x` is the metric. ``is_metric`` recognizes that variable, and
an overlap leaf is then treated by its variances: in those of :math:`x` it is :math:`x`; in the other it is the inverse,
with the derivative :math:`-S^{-1} (\partial S) S^{-1}`; with two variances it is a Kronecker delta. Which elements of
the other tensors are independent of the metric is a convention, not a consequence (:math:`t^a` and :math:`t_a` cannot
both be): a leaf holds the elements it is written in, and ``check_held_fixed`` rejects a tensor that stands in two
variances in one slot over the basis of the metric.

Testing
---------

Every result is checked numerically as well as against hand-written expected values. The evaluator in
``tests/unit/deriv`` knows nothing about derivatives: it fills each tensor with random data over a small basis, with
exactly its declared symmetry, and computes tangents exactly with dual numbers. Core's evaluation backends are not used:
they are optional builds, and none gives tangents. With :math:`\mathrm{tangent}(J)` the derivative of :math:`E` when the
element :math:`J` of :math:`x` and its symmetry partners are raised together, :math:`\mathrm{orbit}(J)` the distinct
partners and :math:`|G|` the number of operations of :math:`x`, the check states the convention as one identity:

.. math::

   \mathrm{differentiate}(E, x)(J) \cdot |\mathrm{orbit}(J)| = |G| \cdot \mathrm{tangent}(J), \qquad
   \mathrm{differentiate}(E, x)(gJ) = \mathrm{sign}(g) \cdot \mathrm{differentiate}(E, x)(J)

The tests, part of ``unit_tests-sequant``, come in two layers. The rules layer holds hand-written one-line inputs for
each rule and each rejection. The identities layer takes no hand-written input: SeQuant generates coupled-cluster
equations, and the expected value is an identity, such as the numerical identity above, each CC variant's reference
equations as derivatives of its Lagrangian, and mixed partial derivatives that commute. ``SEQUANT_SKIP_LONG_TESTS``
reduces the identities layer to a subset.

Generators of functions
-------------------------

``deriv::taylor_series`` and the generators in ``mbpt::hf`` (see the user page) write the functions that the engine
differentiates and do not call ``differentiate`` themselves. The series is core's; the generators live in
``SeQuant/domain/mbpt`` because they use ``mbpt``'s operators. Every index they add is a new temporary index named
unlike every index of the expression, so the result is valid whatever state core's temporary-index counter is in.
