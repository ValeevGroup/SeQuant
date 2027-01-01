Symbolic Differentiation
==========================

:func:`sequant::deriv::differentiate` differentiates an expression built by SeQuant with respect to a scalar or a
tensor, the *differentiation variable*, and :func:`sequant::deriv::at_zero` sets scalars and tensors to zero. Together
they turn a Lagrangian into its stationarity equations and a function of a perturbation strength into its response
terms, without leaving SeQuant's symbolic form. Both are declared in ``SeQuant/core/deriv/deriv.hpp`` and are part of
``SeQuant::symb``, which ``SeQuant::core`` links. This page gives the conventions a caller has to know; the API
reference of the two functions states every rule in full.

The examples below assume this setup. Most end with ``require_equivalent``, which throws unless the result and the
expected expression have the same canonical form:

.. literalinclude:: /examples/user/differentiation.cpp
   :language: cpp
   :start-after: start-snippet-0
   :end-before: end-snippet-0
   :dedent: 2

Differentiation variables
---------------------------

``differentiate(E, {x_1, ..., x_n})`` returns :math:`\partial^n E / \partial x_1 \cdots \partial x_n`, taking the
differentiation variables from left to right. The function ``E`` is a :class:`sequant::ResultExpr`: a result, whose
slots name the free indices of the function, and its expression, a c-number expression: one without operators, such as
the vacuum average of an operator product. The derivative is a ``ResultExpr`` too (see `The free indices and the slots
of the derivative`_). The examples wrap an expression without free indices with ``scalar``, defined above. A
differentiation variable is a scalar :class:`sequant::Variable` or a single :class:`sequant::Tensor`; a product, a sum,
a symmetrizer (``Â``, ``Ŝ``) or a Kronecker delta is not one.

Only the explicit dependence of ``E`` on a differentiation variable is differentiated: a tensor with another label is
unaffected, unless ``differentiate`` is given its definition (see `Definitions`_). A quantity that depends on the
differentiation variable implicitly has to be written out first, as `Taylor series substitution`_ does for a
perturbation strength.

A scalar differentiation variable is complex: ``x`` and its adjoint ``x^*`` (:func:`sequant::adjoint`) are independent,
so the derivative by ``x`` holds ``x^*`` fixed (a Wirtinger derivative).

.. literalinclude:: /examples/user/differentiation.cpp
   :language: cpp
   :start-after: start-snippet-1
   :end-before: end-snippet-1
   :dedent: 4

Differentiation by a tensor
-----------------------------

The tensors of ``E`` with the label and the numbers of bra, ket and auxiliary slots of the differentiation variable
``x`` are compared with ``x`` slot by slot; each one whose slots can hold elements of ``x`` (index spaces that overlap)
is differentiated. The index names of ``x`` are the caller's choice and name the element the derivative is taken by.

The derivative of one tensor element by another is a product of Kronecker deltas, one per slot. What becomes of each
delta depends on whether the index of ``E`` in that slot is summed or free. The *free* indices are those of the result
of ``E`` (see `The free indices and the slots of the derivative`_); every other index is *summed*, in two slots as in a
contraction, in more as in a Hadamard product under a contraction.

- A delta of a summed index is summed away: the index takes the name ``x`` gives it in the rest of the term.
  ``f{i_1;a_1} t{a_1;i_1}`` by ``t{a_2;i_2}`` is ``f{i_2;a_2}``.
- A delta of a free index stays as a factor (:func:`sequant::make_kronecker`): ``t{a_1;i_1}`` by ``t{a_2;i_2}`` is
  ``δ{a_1;a_2} δ{i_2;i_1}``.

The free indices of the result are therefore those of ``E`` plus those of ``x``, each under the name it is written
with. For the same reason ``x`` must not be written with the name of a free index of ``E``.

The index spaces of ``E``'s tensor and of ``x`` need not be the same. A tensor over a larger space holds the elements
of ``x`` among others: ``G{p_2;p_1} t{p_1;p_2}`` by ``t{i_3;i_4}`` is ``G{i_4;i_3}``. Where it runs over a smaller space
than ``x``, the deltas stay although the indices are summed, since summing them away would widen the remaining sum.

Protoindices, basis instances (see :doc:`context`) and slot variances (see :doc:`tensors`) are part of what names a
tensor element, and ``differentiate`` accounts for each: tensors that carry different protoindices, such as the
amplitudes of two pairs, are independent variables; between two basis instances of one space, or two variances of a slot
over a basis with a general metric, the derivative has an overlap (:func:`sequant::make_overlap`) where otherwise it has
a Kronecker delta; and the metric of such a basis can itself be a differentiation variable. The API reference of
:func:`sequant::deriv::differentiate` gives the rules and their restrictions.

The symmetry of the differentiation variable
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

A tensor with a declared symmetry has fewer independent elements than positions. ``differentiate`` returns the
derivative by each position of ``x``, *summed over the symmetry operations of* ``x``, each with its sign: the
permutations of slots that its declared symmetry allows and, for a bra-ket symmetric ``x`` whose bra and ket have one
rank, the exchange of bra and ket. At an element that only the identity maps to itself this is the plain derivative by
that independent element; in general it is that derivative times the number of operations that leave the element
unchanged. The derivative by the bra-ket symmetric ``h{p_3;p_4}`` over one space, for example, is on its diagonal
``p_3 = p_4`` twice the derivative by the element.

The result writes the part of this sum that permutes slots of one side as SeQuant's *normalized* antisymmetrizer ``Â``
over those slots, times the number of permutations it averages over (``Ŝ`` over the columns of an ``x`` with
``ColumnSymmetry::Symm``). The symmetrizer stays one factor of the result and is never expanded. The
antisymmetric ``t{a_1,a_2;i_1,i_2}`` by ``t{a_3,a_4;i_3,i_4}`` is thus ``4 Â{a_3,a_4;i_3,i_4}`` times four Kronecker
deltas, the signed sum of the :math:`2! \cdot 2! = 4` arrangements of the doubles amplitude; in ``1/4 g t`` the 4
cancels the :math:`1/4`:

.. literalinclude:: /examples/user/differentiation.cpp
   :language: cpp
   :start-after: start-snippet-2
   :end-before: end-snippet-2
   :dedent: 4

The slots under one symmetrizer may be of different index spaces, such as an occupied and a virtual one. A Kronecker
delta of a summed index of ``E`` with such a slot is summed away only if the index runs over the spaces of all of them;
otherwise it stays as a factor, since the symmetrizer also puts the indices of the other slots into it. The antisymmetric
``g{i_3,a_3;i_4,a_4}`` thus gets one ``Â{i_3,a_3;i_4,a_4}``, and with a ``g{a_2,i_2;i_1,a_1}`` in ``E`` four Kronecker
deltas that vanish in every image of ``Â`` but one. To evaluate such a result, write the symmetrizers out and remove the
terms that vanish (:func:`sequant::drop_terms_with_disjoint_kronecker`, see :doc:`tensors`).

The exchange of bra and ket gives terms of its own. A tensor of ``E`` over a larger index space than ``x`` can hold the
elements of ``x`` in both orders, and the result then has a term for each:

.. literalinclude:: /examples/user/differentiation.cpp
   :language: cpp
   :start-after: start-snippet-3
   :end-before: end-snippet-3
   :dedent: 4

With this convention the coupled-cluster amplitude equations are the derivatives of the Lagrangian
:math:`\mathcal{L} = \langle 0 | (1 + \hat{\Lambda}) \bar{H} | 0 \rangle`, with no extra factor:

.. literalinclude:: /examples/user/differentiation.cpp
   :language: cpp
   :start-after: start-snippet-4
   :end-before: end-snippet-4
   :dedent: 4

Complex and real tensors
^^^^^^^^^^^^^^^^^^^^^^^^^^

Whether the adjoint of ``x`` (:func:`sequant::adjoint`), written ``x⁺``, holds other numbers than ``x`` decides what the
derivative includes:

- ``x⁺`` holds other numbers when ``x`` has no bra-ket symmetry, or ``BraKetSymmetry::Conjugate``, over complex index
  spaces (SeQuant's default). ``x`` and ``x⁺`` are then independent, as for a scalar: tensors written as ``x⁺`` are
  unaffected, and the derivative by ``x⁺`` is a separate call, ``differentiate(E, {adjoint(x)})``.
- ``x⁺`` holds the same elements as ``x`` when ``x`` is ``BraKetSymmetry::Symm``, or when the index spaces of ``x`` are
  real. The result then includes the derivative by the tensors written as ``x⁺``.

Reality belongs to the index spaces, not to a tensor (see :doc:`context`).

.. literalinclude:: /examples/user/differentiation.cpp
   :language: cpp
   :start-after: start-snippet-5
   :end-before: end-snippet-5
   :dedent: 4

Powers
--------

A :class:`sequant::TensorPower` is an element-by-element power, and ``differentiate`` takes its derivative element by
element, :math:`\partial (x^e)/\partial x = e\, x^{e-1}`. The result is an elementwise (Hadamard) product whose free
indices stand in two slots, as in ``-D{i_2;a_2}^(-2) r{a_2;i_2}``; core's canonicalizer accepts that only with
``AssertStrictBraKetSymmetry::No``. Where a differentiation variable enters through a matrix inverse or an eigenvalue
condition instead, keep the condition as a residual with a multiplier.

The free indices and the slots of the derivative
--------------------------------------------------

The free indices of ``E`` are the indices of its result, with their protoindices, and no other. An index of the result
is free in however many slots of a term it stands, and keeps its Kronecker deltas; an index the result lacks is summed.
This is how a function whose free indices stand in two or more slots is told from a contraction: an elementwise
product, or an open hyperindex of a factorized integral. An index that cannot be summed is rejected unless the result
has it: one that stands in a single slot of a term, not counting the symmetrizers ``Â`` and ``Ŝ``, and one of ``Â`` or
``Ŝ``.

The derivative has the slots of ``E`` followed by those of each tensor among the differentiation variables, in turn:
the ket slots of ``x`` in the bra, its bra slots in the ket and its auxiliary slots with the auxiliary ones, each with
the variance opposite to that of the slot of ``x`` (see :doc:`tensors`). It has no label, and where slots were added, no
symmetry of its own: the symmetry of ``x`` is that of the ``Â`` or ``Ŝ`` factor of the expression. Its free indices
are therefore stated like those of any function, so a derivative can be differentiated again:
``differentiate(differentiate(E, {x}), {y})`` is ``differentiate(E, {x, y})``. The one exception is the metric of a
basis as a differentiation variable: what it holds fixed depends on the other variables of the call (see the API
reference).

.. literalinclude:: /examples/user/differentiation.cpp
   :language: cpp
   :start-after: start-snippet-6
   :end-before: end-snippet-6
   :dedent: 4

Definitions
-------------

A tensor may depend on the differentiation variable through a definition: ``differentiate(E, {x_1, ..., x_n},
definitions)`` takes a list of :class:`sequant::ResultExpr`, each a head tensor and its expression. A tensor of ``E``
with the label and ranks of a head, alone or under a ``TensorPower``, stands for the expression with the head's slots
renamed to its own, and ``differentiate`` applies the chain rule through it. The definition holds for every element of
its head, so it may be a broadcast sum such as the denominator :math:`D_{ia} = \varepsilon_a - \varepsilon_i` of
perturbation theory: a function of :math:`D^{-1}` can then be differentiated by the orbital energies. Definitions may
use one another, but not themselves. A definition also defines the adjoint of its tensor, as the adjoint of its
expression, where that is written as another tensor (``D⁺``): it depends on the adjoints of the tensors the expression
holds (see `Complex and real tensors`_).

.. literalinclude:: /examples/user/differentiation.cpp
   :language: cpp
   :start-after: start-snippet-7
   :end-before: end-snippet-7
   :dedent: 4

.. _differentiation-at-zero:

Setting scalars and tensors to zero
-------------------------------------

``at_zero(E, {x_1, ..., x_n})`` expands the expression of ``E`` and drops each term that has a factor that is one of the
listed scalars or tensors, its adjoint, or a positive power of either; the result of ``E`` stays as it is. The listed
ones are usually the differentiation variables of an earlier ``differentiate``.

A tensor of ``E`` need not be written as the listed tensor is: it vanishes if all of its elements are elements of the
listed tensor or of its adjoint, in any of the slot orders its symmetry allows. For ``k{p_2;i_2}`` the terms with
``k{a_1;i_1}`` are dropped. A tensor that holds elements of a listed tensor and elements outside it, such as
``k{p_1;i_1}`` for ``k{a_2;i_2}``, would be neither zero nor unchanged, and is rejected.

What is rejected
------------------

Input outside what the two functions define throws :class:`sequant::Exception`, with a message that starts with
``deriv::differentiate:`` or ``deriv::at_zero:`` and names the condition. The API reference lists the conditions; the
ones most often met are:

- a differentiation variable that is not a ``Variable`` or a single tensor, or that holds an index in two slots:
  ``h{p_1;p_1}`` is the trace, not a diagonal element. For the derivative by a diagonal element, differentiate by
  ``h{p_3;p_4}`` and read the result at ``p_3 = p_4``, with the factor that `The symmetry of the differentiation
  variable`_ gives such an element;
- an index of ``E`` that cannot be summed and that the result of ``E`` lacks;
- a differentiation variable with ``Symmetry::Symm``, for which SeQuant has no symmetrizer;
- a tensor of ``E`` with the label of the differentiation variable that could hold its elements but declares other
  symmetries: write the differentiation variable with the symmetries its tensors in ``E`` declare;
- a differentiation variable written with the name of a free index of ``E``, as happens when a derivative is
  differentiated again by the same tensor under the same index names;
- an ``E`` that holds operators.

.. literalinclude:: /examples/user/differentiation.cpp
   :language: cpp
   :start-after: start-snippet-8
   :end-before: end-snippet-8
   :dedent: 4

The form of the result
------------------------

The result is a flat sum of products with its scalars combined (:func:`sequant::rapid_simplify`); summands that are the
same product as written, up to their scalar, are merged. It is not canonicalized, and summed indices may carry
SeQuant's temporary index names; call :func:`sequant::simplify` on the final result for SeQuant's canonical form.

.. note::

   :func:`sequant::simplify` treats the indices that a symmetrizer carries as summed: it renames them or reorders the
   symmetrizer's slots with a sign. ``Â{a_3,a_4;i_3,i_4} g{i_3,i_4;a_3,a_4}``, for example, comes back as
   ``Â{a_1,a_2;i_1,i_2} g{i_1,i_2;a_1,a_2}``. After ``simplify`` the result no longer carries the index names of the
   differentiation variable.

How ``differentiate`` computes the result is described in :doc:`the developer guide </developer/differentiation>`.

.. _differentiation-taylor-series:

Taylor series substitution
----------------------------

To differentiate with respect to the strength :math:`\varepsilon` of a perturbation, write every quantity that depends
on it as its series in :math:`\varepsilon`, differentiate, and set :math:`\varepsilon = 0` with ``at_zero``.
:func:`sequant::deriv::taylor_series` (``SeQuant/core/deriv/taylor_series.hpp``) writes the series:
``taylor_series(E, label, ε, n)`` replaces each tensor :math:`p` labelled ``label`` by

.. math::

   p \to \sum_{k=0}^{n} \frac{1}{k!}\, \varepsilon^k p^{(k)}, \qquad p^{(0)} = p.

The coefficient :math:`p^{(k)}` is an ordinary tensor with the slots and symmetries of :math:`p`. By default its label
is that of :math:`p` with the order as a superscript digit (``t¹``, ``t²``), as the perturbation operators of ``mbpt``
write theirs, which limits the series to order 9; a function given as the last argument names the coefficients otherwise,
for any order. The factor :math:`1/k!` belongs to the series, so the :math:`k`-th derivative of the series at zero is
the coefficient itself:

.. literalinclude:: /examples/user/differentiation.cpp
   :language: cpp
   :start-after: start-snippet-9
   :end-before: end-snippet-9
   :dedent: 4

The label must agree exactly: ``t`` selects ``t`` of every rank and every block, but not ``t¹``. A tensor with the
adjoint label, ``t⁺``, is taken too; the strength is real, so its series is the adjoint of the series of ``t``. Nothing
is expanded or truncated, and a series through order :math:`n` holds no coefficient above :math:`n`, so a derivative of
order above :math:`n` lacks the terms of the higher coefficients. The tensors within an operator of ``mbpt``, such as
``op::t(2)``, are not replaced: expand its tensor form first. :func:`sequant::mbpt::taylor_series`
(``SeQuant/domain/mbpt/taylor_series.hpp``) is the same function, except that it rejects an expression that holds such
operators.

The strength is a scalar :class:`sequant::Variable` or a *strength tensor*: a tensor with one auxiliary index and no
other slot, such as ``ε{;;z_1}``, which holds several perturbations of one kind, such as the :math:`3N` coordinates of
:math:`N` nuclei. The index space of its index is the caller's choice, for example the batching space ``z`` that
:func:`sequant::mbpt::add_batching_spaces` registers. The perturbation indices are then appended to the auxiliary slots
of each coefficient, as in ``h¹{p_1;p_2;z_3} ε{;;z_3}``. A derivative is taken by an element such as ``ε{;;z_4}``, under
index names of the caller's choice, and ``at_zero`` by the strength tensor sets all of its elements to zero.

.. note::

   Auxiliary slots have no symmetry in SeQuant, so a coefficient is not known to be symmetric in its perturbation
   indices. A second derivative by a strength tensor therefore comes back as
   ``1/2 h²{p_1;p_2;z_3,z_4} + 1/2 h²{p_1;p_2;z_4,z_3}``, not as ``h²{p_1;p_2;z_3,z_4}``: correct, but not merged.

Hartree-Fock orbital and nuclear derivatives
----------------------------------------------

The generators in ``sequant::mbpt::hf`` (``SeQuant/domain/mbpt/models/hf.hpp``, part of ``SeQuant::mbpt``) return the
Hartree-Fock energy as a function of an orbital rotation and of a perturbation strength; its derivatives are then a few
calls of ``differentiate``, ``at_zero`` and ``taylor_series``. They need a single-determinant reference
(``Vacuum::SingleProduct``); their API reference lists what else they reject.

No equation is solved, and nothing is assumed about the orbitals: a term that vanishes on the Hartree-Fock solution,
such as one with a factor :math:`F_{ia}`, stays in the result. Using the Brillouin condition or the :math:`2n+1` rule
is a separate step for the caller.

:func:`sequant::mbpt::hf::rotated_energy` returns the energy of the reference under an orbital rotation, through the
given order in the rotation,

.. math::

   E(\kappa) = \langle 0 | e^{-(\hat K - \hat K^\dagger)} \hat H e^{\hat K - \hat K^\dagger} | 0 \rangle
   - \langle 0 | \hat H | 0 \rangle, \qquad \hat K = \sum_{ai} \kappa_{ai}\, a^\dagger_a a_i,

where :math:`\hat H` is ``op::H()`` and :math:`\hat K` takes every orbital of the reference-occupied space into every
orbital of its complement. The amplitudes :math:`\kappa_{ai}` carry the label ``κ̂``, which keeps them apart from ``κ``,
core's label of the cumulant. A differentiation variable is written as the generators write their tensors, with the same
symmetry flags, and over the index spaces of the context the function was generated in. The orbital gradient and the
blocks :math:`A = \partial^2 E / \partial\kappa\, \partial\kappa^*` and
:math:`B = \partial^2 E / \partial\kappa\, \partial\kappa` of the orbital Hessian are:

.. literalinclude:: /examples/user/differentiation.cpp
   :language: cpp
   :start-after: start-snippet-10
   :end-before: end-snippet-10
   :dedent: 4

For derivatives by a nuclear displacement of strength :math:`\varepsilon`, the integrals change and the reference
orbitals are no longer orthonormal. Two more generators write the energy as a function of both:

- :func:`sequant::mbpt::hf::energy` is the energy through the given order in the rotation, reference energy included,
  written in the integrals ``h`` and ``g`` instead of the Fock matrix ``f``.
- :func:`sequant::mbpt::hf::orthonormalized` replaces each ``h`` and ``g`` by its series in the strength and writes them
  in the symmetrically orthonormalized orbitals, with a factor :math:`S(\varepsilon)^{-1/2}` on each leg, expanded in
  the overlap coefficients ``s¹``, ``s²``, ... Everything is cut at the given order in the strength, so a derivative of
  higher order is not that of the full function.

The nuclear-repulsion energy is the caller's to add. The orbitals follow the displacement, so the rotation is itself a
function :math:`\kappa(\varepsilon)` with :math:`\kappa(0) = 0`: substitute the series of ``κ̂`` with ``taylor_series``,
remove its term of order zero with ``at_zero``, and differentiate by the strength. For the :math:`n`-th total derivative
every order passed is at least :math:`n`. The nuclear gradient then holds the derivative of the integrals, the
derivative of the overlap with the Fock matrix, and the orbital gradient times the first-order rotation ``κ̂¹``, which
is zero on the Hartree-Fock solution and is kept:

.. literalinclude:: /examples/user/differentiation.cpp
   :language: cpp
   :start-after: start-snippet-11
   :end-before: end-snippet-11
   :dedent: 4

Higher derivatives, and the response equation that determines ``κ̂¹`` (the total derivative of
:math:`\partial E / \partial \kappa^*`), are obtained with the same calls. With a strength tensor in place of ``ε``
they give the gradient and the Hessian over all nuclear coordinates at once.
