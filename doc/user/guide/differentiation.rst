Symbolic Differentiation
==========================

:func:`sequant::deriv::diff` differentiates an expression built by SeQuant with respect to a scalar or a tensor, the
*differentiation variable*, and :func:`sequant::deriv::at_zero` sets scalars and tensors to zero. Together they turn a
Lagrangian into its stationarity equations and a function of a perturbation strength into its response terms, without
leaving SeQuant's symbolic form. Both are declared in ``SeQuant/core/deriv/deriv.hpp`` and built as a CMake target of
their own, ``SeQuant::deriv``. ``SeQuant::SeQuant`` links it; ``SeQuant::core`` does not, so a program that links only
``SeQuant::core`` must link ``SeQuant::deriv`` as well.

The examples below assume this setup. Each ends with ``require_equivalent``, which throws unless the result and the
expected expression have the same canonical form:

.. literalinclude:: /examples/user/differentiation.cpp
   :language: cpp
   :start-after: start-snippet-0
   :end-before: end-snippet-0
   :dedent: 2

The two functions
-------------------

``diff(E, {x_1, ..., x_n})`` returns :math:`\partial^n E / \partial x_1 \cdots \partial x_n`. The differentiation
variables are taken from left to right, so ``diff(E, {x, y})`` is ``diff(diff(E, {x}), {y})``, and a list built at run
time gives a derivative of any order. A differentiation variable is a scalar :class:`sequant::Variable` or a single
:class:`sequant::Tensor`, but neither a symmetrizer (``Â``, ``Ŝ``) nor a Kronecker delta; a product or a sum is not one.
The tensors of ``E``, each a factor of a term or the base of a :class:`sequant::TensorPower` there, are its *leaves*:
the factors that ``diff`` compares with a differentiation variable that is a tensor.

``at_zero(E, {x_1, ..., x_n})`` returns ``E`` with every listed scalar or tensor set to zero, usually the
differentiation variables of an earlier ``diff``; see `Setting scalars and tensors to zero`_.

A scalar differentiation variable is complex: ``x`` and its adjoint ``x^*`` (:func:`sequant::adjoint`) are independent,
so the derivative by ``x`` holds ``x^*`` fixed. A function of both, such as ``x x^*``, is not holomorphic, and its
derivatives by ``x`` and by ``x^*`` are the Wirtinger derivatives

.. math::

   \frac{\partial}{\partial x} = \frac{1}{2} \Bigl( \frac{\partial}{\partial \operatorname{Re} x}
   - i \frac{\partial}{\partial \operatorname{Im} x} \Bigr), \qquad
   \frac{\partial}{\partial x^*} = \frac{1}{2} \Bigl( \frac{\partial}{\partial \operatorname{Re} x}
   + i \frac{\partial}{\partial \operatorname{Im} x} \Bigr).

A tensor and its adjoint are treated the same way where the adjoint holds other numbers than the tensor (see
`Complex and real tensors`_).

.. literalinclude:: /examples/user/differentiation.cpp
   :language: cpp
   :start-after: start-snippet-1
   :end-before: end-snippet-1
   :dedent: 4

Differentiation by a tensor
-----------------------------

``diff`` is given no list of the free indices of ``E``: it reads from each term (a product of factors) which of its
indices are summed. An index of the term is *external* if, not counting the symmetrizers ``Â`` and ``Ŝ``, it stands in a
single slot of the term's factors or appears only as a protoindex. However many slots hold it, so is a protoindex of an
external index. Every other index stands in two slots and is *summed*, as in a contraction. A *protoindex* is an index
that another index carries, written ``a_1<i_1,i_2>``: it says which basis ``a_1`` runs over, such as the virtual basis
specific to the occupied pair ``(i_1, i_2)``. For differentiation it is one more label of a tensor element, like the
slot indices.

The derivative of one tensor element by another is 1 if all their labels agree, the index in every slot and the
protoindices each index carries, and 0 otherwise: a product of Kronecker deltas, one per label. Where the label of the
leaf in ``E`` is summed and runs over at least the index space of the differentiation variable ``x`` there, its delta is
summed away and the index takes ``x``'s name in the rest of the term. Where it is external, the Kronecker delta
(:func:`sequant::make_kronecker`) stays as a factor: the free indices of ``E`` and those of ``x`` are both free indices
of the result, each under its own name, and ``t{a_1;i_1}`` by ``t{a_2;i_2}`` is the array ``δ{a_1;a_2} δ{i_2;i_1}`` over
all four; summing a delta away would merge two of them into one. The free indices of the result are therefore those of
``E`` plus those of ``x``, under the names ``x`` is written with.

The index spaces of a leaf and of ``x`` need not be the same. A leaf over a larger space holds the elements of ``x``
among others: ``G{p_2;p_1} t{p_1;p_2}``, with ``p`` over all orbitals, by ``t{i_3;i_4}``, with ``i`` over the
occupied ones, is ``G{i_4;i_3}``, which runs over the occupied orbitals only. Where the leaf runs over a smaller space
than ``x``, summing a delta away would widen the remaining sum to the space of ``x``, so the deltas stay
although the labels are summed: ``G{i_2;i_1} t{i_1;i_2}`` by ``t{p_3;p_4}`` is ``G{i_2;i_1} δ{i_1;p_3} δ{p_4;i_2}``,
which is zero unless ``p_3`` and ``p_4`` are occupied. Tensor elements are independent coordinates even where their
indices run over different, non-orthogonal bases, so a derivative never produces an overlap; any overlap between two
bases is a tensor written in ``E``.

A tensor with a declared symmetry can be written in several slot orders that hold the same elements, up to a sign: the
antisymmetric ``g{i_3,a_3;i_4,a_4}`` is also ``-g{a_3,i_3;i_4,a_4}``. The tensor with its indices in the slot order an
operation of its symmetry makes, with that operation's sign, is a *symmetry-equivalent form* of the tensor, in short an
*equivalent form*. The exchange of bra and ket gives an equivalent form only where the exchanged tensor holds the same
numbers, with ``BraKetSymmetry::Symm`` or over real index spaces. With ``BraKetSymmetry::Conjugate`` over complex index
spaces the exchanged tensor holds the complex conjugates: it is an equivalent form of the adjoint, which is independent
of the tensor (see `Complex and real tensors`_), not one of the tensor.

``diff`` compares each leaf of ``E``, as it is written, slot by slot with each equivalent form of ``x``. The leaf
*matches* that equivalent form, and is an *occurrence* of ``x`` in it, if it has the label of ``x`` and its numbers of
bra, ket and auxiliary slots, and in each slot an index whose index space overlaps that of the equivalent form's index
in that slot and that carries as many protoindices. ``g{a_1,i_1;i_2,a_2}``, for example, is an occurrence of
``g{i_3,a_3;i_4,a_4}`` in the equivalent form ``-g{a_3,i_3;i_4,a_4}``, so its terms take the factor -1. A leaf with the
same label that is an occurrence in no equivalent form is another tensor; it is unaffected by the differentiation.

An index may also carry a basis instance, which says which of several bases of its space it runs over (see
:doc:`context`). Two instances of one space are two different bases, whose functions are related by an overlap, not by a
Kronecker delta, so a leaf whose index is in an instance other than that of the equivalent form's index in that slot is
not an occurrence: ``k{a_1<;1>;i_1}`` is another tensor for the differentiation variable ``k{a_2<;2>;i_2}``. The space's
own basis includes all its instances: a leaf in it is an occurrence of a differentiation variable in any instance, and
the reverse, and which of the two runs over more decides, as above, whether a delta is summed away.

The symmetry of the differentiation variable
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

A tensor with a declared symmetry has fewer independent elements than positions. ``diff`` returns the derivative with
respect to the *independent* elements: the derivative by each position, summed over the symmetry operations of ``x``,
each with its sign. At an element that no operation but the identity maps to itself, this is the plain
derivative by that element; in general it is the derivative along the element and its symmetry partners, times the
number of operations that leave the element unchanged. A protoindex list is unordered, so the reorderings of each
protoindex list of ``x`` whose labels are not its slots, such as the pair ``(i, j)`` of a per-pair rotation,
count among the operations: where the two labels of such a pair coincide, the two orders give the same element, and
the derivative there is twice that by the element.

Bra-ket symmetric differentiation variables are handled too. Where the exchange of bra and ket gives an equivalent form
of ``x`` (see above) and bra and ket have one nonzero rank, the exchange is one of the operations: the derivative by the
bra-ket symmetric ``h{p_3;p_4}`` over one space is, on its diagonal ``p_3 = p_4``, twice the derivative by the element.
Otherwise the adjoint decides what the derivative includes, as `Complex and real tensors`_ describes.

The result writes the part of this sum that permutes the *interchangeable slots* of ``x`` as SeQuant's normalized
antisymmetrizer ``Â`` over them, times the number of permutations it averages over. Interchangeable slots are slots of
one side (bra or ket) that run over one basis (one index space and basis instance), carry the same protoindices, and are
both or neither in each protoindex list of ``x``. An ``x`` that is symmetric only under exchanging its columns
(``ColumnSymmetry::Symm``, a column being a bra slot with the ket slot under it) gets the symmetrizer ``Ŝ`` over its
interchangeable columns instead. Every other operation, such as exchanging an occupied with a virtual slot, or bra with
ket, writes ``x`` in another slot order; each such equivalent form gives terms of its own, with the operation's sign.
The symmetrizer stays one factor of the result and is never expanded; symmetrizers already in ``E`` stay as they are.
For example, the antisymmetric ``t{a_1,a_2;i_1,i_2}`` by ``t{a_3,a_4;i_3,i_4}`` is ``4 Â{a_3,a_4;i_3,i_4}`` times four
Kronecker deltas, the signed sum of the :math:`2! \cdot 2! = 4` arrangements of the doubles amplitude; in ``1/4 g t``
the 4 cancels the :math:`1/4`:

.. literalinclude:: /examples/user/differentiation.cpp
   :language: cpp
   :start-after: start-snippet-2
   :end-before: end-snippet-2
   :dedent: 4

A leaf over a larger index space than ``x`` can hold the elements of ``x`` in more than one slot order. The bra-ket
symmetric ``h{p_1;p_2}`` over all orbitals holds each element of the differentiation variable ``h{i_3;a_4}`` twice, at
``h{i_3;a_4}`` and, with bra and ket exchanged, at ``h{a_4;i_3}``. The leaf is an occurrence of ``h{i_3;a_4}`` in both
equivalent forms, and the result has one term for each:

.. literalinclude:: /examples/user/differentiation.cpp
   :language: cpp
   :start-after: start-snippet-3
   :end-before: end-snippet-3
   :dedent: 4

With this convention the coupled-cluster amplitude equations are the derivatives of the Lagrangian
:math:`\mathcal{L} = \langle 0 | (1 + \hat{\Lambda}) \bar{H} | 0 \rangle`, with no extra factor: the derivative by
:math:`\lambda_k` is ``CC::t()[k]`` and the derivative by :math:`t_k` is ``CC::λ()[k]`` in spin-orbital form. For
closed-shell spin-traced equations the same holds once the derivative is put through SeQuant's biorthogonal transform,
which :func:`sequant::mbpt::closed_shell_CC_spintrace_v2` applies to the residuals.

.. literalinclude:: /examples/user/differentiation.cpp
   :language: cpp
   :start-after: start-snippet-4
   :end-before: end-snippet-4
   :dedent: 4

Complex and real tensors
--------------------------

The adjoint of a tensor ``x`` (:func:`sequant::adjoint`) is written with bra and ket exchanged, and its label gains
``⁺`` unless ``x`` is bra-ket symmetric. Whether the adjoint, written ``x⁺``, holds other numbers than ``x`` decides
what the derivative includes:

- ``x⁺`` holds other numbers when ``x`` has no bra-ket symmetry, or ``BraKetSymmetry::Conjugate``, over complex index
  spaces (SeQuant's default). ``x`` and ``x⁺`` are then independent, and the derivative is a Wirtinger derivative, as
  for a scalar: leaves written as ``x⁺`` are unaffected by the differentiation, and the derivative by ``x⁺`` is a
  separate call, ``diff(E, {adjoint(x)})``.
- ``x⁺`` holds the same elements as ``x`` when ``x`` is ``BraKetSymmetry::Symm`` (in any field), or when the index
  spaces of ``x`` are real. The result then includes the derivative by the leaves written as ``x⁺``: a real ``t``
  collects the terms of ``t⁺`` as well, and the derivative of :math:`G_{p_2 p_1} h_{p_1 p_2}` by a bra-ket symmetric
  ``h`` over one index space is :math:`G + G^T`.

Reality belongs to the index spaces, not to a tensor (see :doc:`context`): over real spaces every tensor is real. A
frequency-dependent response amplitude is complex even over real orbitals, so dynamic response equations are generated
over complex spaces.

.. literalinclude:: /examples/user/differentiation.cpp
   :language: cpp
   :start-after: start-snippet-5
   :end-before: end-snippet-5
   :dedent: 4

.. _differentiation-at-zero:

Setting scalars and tensors to zero
-------------------------------------

``at_zero(E, {x_1, ..., x_n})`` expands ``E`` and drops each term that has a factor that is one of ``x_1, ..., x_n`` or
its adjoint, or a positive power of either; it finishes with the same light clean-up as ``diff`` (see
`The form of the result`_). ``(x + y) (2 z)`` at ``x = 0``, for example, comes back as ``2 y z``.

For a tensor the factor need not be written as the tensor is. Take ``k{p_2;i_2}``, which holds the elements of ``k``
with any orbital in the bra and an occupied one in the ket. The leaf ``k{a_1;i_1}`` holds only such elements, whatever
its index names, so its terms are dropped. For ``k{a_2;i_2}``, with a virtual orbital in the bra, the leaf
``k{p_1;i_1}`` holds elements of that tensor and elements outside it: setting the tensor to zero would leave that leaf
neither zero nor unchanged, and ``at_zero`` rejects the leaf. Here ``k`` has no bra-ket symmetry (``:N-N-N``), and the
leaf ``k{i_1;a_1}`` holds no element of either tensor or of their adjoints and stays. With ``BraKetSymmetry::Conjugate``
or ``Symm`` the adjoint of each is written as ``k{i_2;p_2}`` or ``k{i_2;a_2}``, and the leaf, which lies inside it,
vanishes.

In general, a leaf vanishes if it *lies inside* a listed tensor or its adjoint: it matches some equivalent form of the
tensor or of its adjoint (see `Differentiation by a tensor`_), and each of its slots runs within the index space of that
equivalent form's slot. A leaf that matches some equivalent form but lies inside none is rejected. With several
tensors, a leaf must lie inside one of them: ``k{p_1;i_1}`` is rejected for ``k{m_2;i_2}`` and ``k{e_3;i_3}`` together,
although together they hold all of its elements.

Responses
-----------

``diff`` takes the dependence on a variable from ``E`` as written. To differentiate with respect to the strength
:math:`\varepsilon` of a perturbation, write every quantity that depends on it as its series in :math:`\varepsilon`,
differentiate, and set :math:`\varepsilon = 0` with ``at_zero``. The :math:`n`-th derivative at zero is :math:`n!`
times the coefficient of :math:`\varepsilon^n`:

.. literalinclude:: /examples/user/differentiation.cpp
   :language: cpp
   :start-after: start-snippet-6
   :end-before: end-snippet-6
   :dedent: 4

Scope
-------

Three rules keep every input within what ``diff`` defines:

1. **Explicit dependence only.** A leaf with another label is a constant. If a quantity depends on the variable through
   a definition or a series, substitute it before calling ``diff``, as in the response example above.
2. **No variable under an inverse.** A :class:`sequant::TensorPower` of a leaf of the variable is rejected; a
   ``TensorPower`` of a tensor that does not depend on the variable, such as a denominator of orbital energies, is a
   constant factor. Where a variable enters through an inverse or an eigenvalue condition, keep the condition as a
   residual with a multiplier.
3. **A protoindex is a label of the element.** A pair-specific tensor, such as an amplitude, a per-pair rotation or a
   multiplier, of pair ``(i, j)`` and the same tensor of pair ``(k, l)`` are different differentiation variables. A
   tensor that is one object expanded in pair-specific bases (an integral, the Fock matrix, the overlap) is not;
   differentiate by it after :func:`sequant::mbpt::csv_transform`, where it is a plain tensor.

``E`` must also be a c-number expression: one without operators, such as the vacuum average of an operator product.

Rejected input throws :class:`sequant::Exception` before the derivative by the offending differentiation variable
``x`` is taken. The message starts with ``deriv::diff:`` (or ``deriv::at_zero:``) and names the exact condition. The
conditions are of these kinds:

- **What a differentiation variable is.** ``x`` is a ``Variable`` or a single tensor leaf, not a symmetrizer or a
  Kronecker delta, and a tensor ``x`` puts each index in one slot only. Its indices name one element and are the free
  indices of the result, while SeQuant reads an index in two slots as summed: ``h{p_1;p_1}`` is the trace, not a
  diagonal element. For the derivative by a diagonal element, differentiate by ``h{p_3;p_4}`` and read the result at
  ``p_3 = p_4``, with the factor that `The symmetry of the differentiation variable`_ gives such an element.
- **The symmetries of the differentiation variable on its leaves.** A leaf with the label of ``x`` whose slots could
  hold elements of ``x`` must declare the symmetries of ``x``; otherwise it would be read, slot by slot, as the same
  array with other symmetries.
- **What a symmetrizer over interchangeable slots can express.** The variable is not ``Symmetry::Symm`` (``Ŝ`` exchanges columns,
  and SeQuant has no symmetrizer that permutes bra slots alone without a sign), it has at most one group of interchangeable slots
  on each side, and a column-symmetric variable has as many bra as ket slots.
- **Protoindex labels as well-defined sets.** The protoindices of a slot of ``x`` are either all slots of ``x`` or none
  of them, and form an unordered list; the lists of two slots are the same or share no label. An occurrence of ``x``
  lays out its protoindices as the equivalent form it matches does: the same slots as protoindices, and one list where
  the equivalent form has one. A protoindex label of an occurrence that is not one of its slots is summed in its term,
  over at least the index space of the label of ``x``; a term whose Kronecker delta joins disjoint index spaces is zero
  and is dropped before this check.
- **A valid function.** No index of a term of ``E`` stands in more than two slots, those of ``Â`` and ``Ŝ`` aside and
  auxiliary slots counted like bra and ket slots, since SeQuant reads an index in exactly two slots as summed and one in
  a single slot as external; the exception is a protoindex of an external index, a label its carrier fixes.
- **The scope above.** ``E`` holds operators, or the variable stands under a ``TensorPower``. Also rejected is a
  variable written with the name of an external index of ``E``, as happens when a result is differentiated again by
  the variable under the same index names; write the second variable with other index names.

``at_zero`` checks each listed scalar or tensor as ``diff`` checks a differentiation variable on its own (what a
differentiation variable is, ``Symmetry::Symm``, protoindices that mix its slots with other labels), runs the check on
the symmetries a leaf declares and the one on how an occurrence lays out its protoindices, and adds two checks of its
own: a listed scalar or tensor under a zero or negative power, where setting it to zero is undefined, and a leaf that
holds elements of a listed tensor and lies inside none of them.

.. literalinclude:: /examples/user/differentiation.cpp
   :language: cpp
   :start-after: start-snippet-7
   :end-before: end-snippet-7
   :dedent: 4

The form of the result
------------------------

The result is a flat sum of products with its scalars combined (:func:`sequant::rapid_simplify`); like terms are not
collected. Its free indices are those of ``E`` and of the variable, under the names they are written with. A summed
index of ``E`` that shares a name with an index of the variable is first renamed to one of SeQuant's temporary indices,
so a result may carry temporary index names as summed indices; a caller who resets the temporary-index counter
(``Index::reset_tmp_index()``) between two ``diff`` calls on a kept result can then get a name clash. The result is not
canonicalized; call :func:`sequant::simplify` on the final result for SeQuant's canonical form.

.. note::

   :func:`sequant::simplify` treats the indices that a symmetrizer carries as summed: it renames them or reorders the
   symmetrizer's slots with a sign. ``Â{a_3,a_4;i_3,i_4} g{i_3,i_4;a_3,a_4}``, for example, comes back as
   ``Â{a_1,a_2;i_1,i_2} g{i_1,i_2;a_1,a_2}``. After ``simplify`` the result no longer carries the index names of the
   differentiation variable.

How ``diff`` computes the result is described in :doc:`the developer guide </developer/differentiation>`.
