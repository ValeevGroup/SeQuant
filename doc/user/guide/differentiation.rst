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
variables are taken from left to right, and a list built at run time gives a derivative of any order. The indices of an
earlier one stay free in the derivatives by the later ones, wherever they stand. A separate call reads them from its
function like any other index (see `Differentiation by a tensor`_), so ``diff(diff(E, {x}), {y})`` is
``diff(E, {x, y})`` only where it reads each index of ``x`` as free. Where a term of ``diff(E, {x})`` holds an index of
``x`` in two or more slots and nothing else makes it free, as the derivative of a Hadamard product does (see
`Powers and definitions`_), the separate call reads it as summed and gives another result. A differentiation variable is
a scalar :class:`sequant::Variable` or a single :class:`sequant::Tensor`, but neither a symmetrizer (``Â``, ``Ŝ``) nor a
Kronecker delta; a product or a sum is not one. The tensors of ``E``, each a factor of a term or the base of a
:class:`sequant::TensorPower` there, are its *leaves*: the factors that ``diff`` compares with a differentiation
variable that is a tensor.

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
single slot of the term's factors or appears only as a protoindex. However many slots hold it, so is an index of ``Â``
or ``Ŝ``, in ``diff(E, {x_1, ..., x_n})`` an index of an earlier differentiation variable (see `The two functions`_),
and a protoindex of an external index. Every other index stands in two or more slots and is *summed*: in two as in a
contraction, in three or more as in a Hadamard product under a contraction. A *protoindex* is an index that another
index carries, written ``a_1<i_1,i_2>``: it says which basis ``a_1`` runs over, such as the virtual basis specific to
the occupied pair ``(i_1, i_2)``. For differentiation it is one more label of a tensor element, like the slot indices.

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

``diff`` takes the dependence on a differentiation variable from ``E`` as written. To differentiate with respect to the
strength :math:`\varepsilon` of a perturbation, write every quantity that depends on it as its series in
:math:`\varepsilon`, differentiate, and set :math:`\varepsilon = 0` with ``at_zero``. The :math:`n`-th derivative at
zero is :math:`n!` times the coefficient of :math:`\varepsilon^n`; `Coupled-cluster response functions`_ derives the
coupled-cluster response equations and functions this way. The example writes the series by hand;
``mbpt::taylor_series`` writes it for every tensor of a label (see `Taylor series substitution`_):

.. literalinclude:: /examples/user/differentiation.cpp
   :language: cpp
   :start-after: start-snippet-6
   :end-before: end-snippet-6
   :dedent: 4

Scope
-------

Three rules keep every input within what ``diff`` defines:

1. **Explicit dependence only.** A leaf with another label is unaffected, unless ``diff`` is given its definition (see
   `Powers and definitions`_). If a quantity depends on the differentiation variable through a series, substitute it
   before calling ``diff``, as in the response example above.
2. **Elementwise powers only.** A :class:`sequant::TensorPower` is an element-by-element power, and ``diff`` takes its
   derivative element by element. Where a differentiation variable enters through a matrix inverse or an eigenvalue
   condition, keep the condition as a residual with a multiplier.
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
- **What a symmetrizer over interchangeable slots can express.** ``x`` is not ``Symmetry::Symm`` (``Ŝ`` exchanges
  columns, and SeQuant has no symmetrizer that permutes bra slots alone without a sign), it has at most one group of
  interchangeable slots on each side, and a column-symmetric ``x`` has as many bra as ket slots, unless it has at most
  one slot on each side (such as ``ε{;a_1}``), where there is nothing to permute.
- **Protoindex labels as well-defined sets.** The protoindices of a slot of ``x`` are either all slots of ``x`` or none
  of them, and form an unordered list; the lists of two slots are the same or share no label. An occurrence of ``x``
  lays out its protoindices as the equivalent form it matches does: the same slots as protoindices, and one list where
  the equivalent form has one. A protoindex label of an occurrence that is not one of its slots is summed in its term,
  over at least the index space of the label of ``x``; a term whose Kronecker delta joins disjoint index spaces is zero
  and is dropped before this check.
- **A valid function.** ``E`` is a c-number expression (see `Scope`_).
- **Definitions.** A definition's head is not a labeled tensor, has protoindices, repeats an index, or has the label of
  ``x``; its expression has a free index the head lacks; two definitions have one head; a definition depends on itself,
  directly or through others; or a leaf with a definition has protoindices. The leaves of the definitions are checked as
  those of ``E`` are.
- **The scope above.** ``E`` holds operators. Also rejected is an ``x`` written with the name of an external index of
  ``E``, as happens when a result is differentiated again by the same tensor under the same index names; write the
  second differentiation variable with other index names.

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

Powers and definitions
------------------------

A leaf of the differentiation variable under a :class:`sequant::TensorPower` of exponent :math:`e` is differentiated
element by element, :math:`\partial (x^e)/\partial x = e\, x^{e-1}`. The derivative of a function of elementwise powers
is itself an elementwise (Hadamard) product: its free indices stand in two slots, as in ``-D{i_2;a_2}^(-2) r{a_2;i_2}``,
and core's canonicalizer accepts that only with ``AssertStrictBraKetSymmetry::No``.

Since ``diff`` reads the external indices of a term from the term (see `Differentiation by a tensor`_), an index in
three or more slots is summed, as in a Hadamard product under a contraction such as
:math:`\sum L_{ijab} R_{abij} D_{ijab}^{-1}`, and so is a hyperindex that stands in three or more slots of a factorized
integral, such as that of a tensor hypercontraction; such a term can be differentiated by any of its factors. The
indices of a differentiation variable stay external in the derivatives by the later ones of the same call (see
`The two functions`_), so a derivative of a Hadamard product can be differentiated again in the same call. A free index
of ``E`` itself must be external by the rule of `Differentiation by a tensor`_, such as an index of ``Â`` or ``Ŝ``:
those are the external indices of a residual, however many other slots hold them. A free index in two slots or more,
such as an open hyperindex, is otherwise read as summed.

A leaf may also depend on the differentiation variable through a definition: ``diff(E, {x_1, ..., x_n}, definitions)``
takes a list of :class:`sequant::ResultExpr`, each a head tensor and its expression. A leaf with the label and ranks of
a head, alone or under a ``TensorPower``, stands for the expression with the head's slots renamed to the leaf's, and
``diff`` applies the chain rule through it. The definition holds for every element of its head, so it may be a broadcast
sum such as the denominator :math:`D_{ia} = \varepsilon_a - \varepsilon_i` of perturbation theory, and a function of
:math:`D^{-1}` can be differentiated by the orbital energies without ``D`` being a differentiation variable. Definitions
may use one another, but not themselves. A Kronecker delta between a summed index of the term and an index of the
differentiation variable is summed away, as for a leaf of the differentiation variable itself.

.. literalinclude:: /examples/user/differentiation.cpp
   :language: cpp
   :start-after: start-snippet-12
   :end-before: end-snippet-12
   :dedent: 4

The form of the result
------------------------

The result is a flat sum of products with its scalars combined (:func:`sequant::rapid_simplify`). Summands that are the
same product as written, up to their scalar, are merged into one; other like terms are not collected. Its free indices
are those of ``E`` and of the differentiation variable, under the names they are written with. A summed index of ``E``
that shares a name with an index of the differentiation variable is first renamed to one of SeQuant's temporary indices,
so a result may carry temporary index names as summed indices; a caller who resets the temporary-index counter
(``Index::reset_tmp_index()``) between two ``diff`` calls on a kept result can then get a name clash. The result is not
canonicalized; call :func:`sequant::simplify` on the final result for SeQuant's canonical form.

.. note::

   :func:`sequant::simplify` treats the indices that a symmetrizer carries as summed: it renames them or reorders the
   symmetrizer's slots with a sign. ``Â{a_3,a_4;i_3,i_4} g{i_3,i_4;a_3,a_4}``, for example, comes back as
   ``Â{a_1,a_2;i_1,i_2} g{i_1,i_2;a_1,a_2}``. After ``simplify`` the result no longer carries the index names of the
   differentiation variable.

How ``diff`` computes the result is described in :doc:`the developer guide </developer/differentiation>`.

.. _differentiation-taylor-series:

Taylor series substitution
----------------------------

:func:`sequant::mbpt::taylor_series` (``SeQuant/domain/mbpt/taylor_series.hpp``) writes the dependence on a perturbation
strength into an expression. It belongs to ``SeQuant::mbpt`` because it labels its coefficients with the perturbation
orders of ``mbpt``'s perturbation operators (``t¹``, ``t²``) and recognizes ``mbpt`` operators in order to reject them.
``taylor_series(E, label, ε, n)`` replaces each leaf :math:`p` labelled ``label`` by its Taylor series in the strength
:math:`\varepsilon` through order :math:`n`,

.. math::

   p \to \sum_{k=0}^{n} \frac{1}{k!}\, \varepsilon^k p^{(k)}, \qquad p^{(0)} = p.

The coefficient :math:`p^{(k)}` is the :math:`k`-th derivative of :math:`p` at :math:`\varepsilon = 0`; the factor
:math:`1/k!` belongs to the series, not to the coefficient. It is an ordinary tensor: the leaf with the order added to
its label as SeQuant's perturbation operators write it (``t¹``, ``t²``), and with the same slots and symmetries. The
:math:`k`-th derivative of the series at zero is therefore the coefficient itself:

.. literalinclude:: /examples/user/differentiation.cpp
   :language: cpp
   :start-after: start-snippet-8
   :end-before: end-snippet-8
   :dedent: 4

The label must agree exactly: ``t`` selects ``t`` of every rank and every block, but not ``t¹``. A leaf with the adjoint
label, ``t⁺``, is taken too. The strength is real, so the series of ``t⁺`` is the adjoint of the series of ``t``, with
the coefficients ``t¹⁺``, ``t²⁺``, ... that :func:`sequant::adjoint` gives. Nothing is expanded or truncated: ``diff``
expands, and ``at_zero`` removes what is left of higher order. A series through order :math:`n` holds no coefficient
above :math:`n`, so a derivative of order above :math:`n` lacks the terms of the higher coefficients.

The strength is a scalar :class:`sequant::Variable` or a *strength tensor*: a tensor with one auxiliary index and no
other slot, such as ``ε{;;z_1}``, which holds several perturbations of one kind, such as the :math:`3N` coordinates of
:math:`N` nuclei. The index space of its index is the caller's choice, for example the batching space ``z`` that
:func:`sequant::mbpt::add_batching_spaces` registers. With a strength tensor the term of order :math:`k` is
:math:`\frac{1}{k!}\, p^{(k)}_{\ldots; z_1 \ldots z_k}\, \varepsilon_{z_1} \cdots \varepsilon_{z_k}`: the perturbation
indices are appended to the leaf's auxiliary slots, as in ``h¹{p_1;p_2;z_3} ε{;;z_3}``, and are new for every leaf,
named unlike every index of the expression. A derivative is then taken by an element such as ``ε{;;z_4}``, under index
names of the caller's choice, and ``at_zero`` by the strength tensor sets all of its elements to zero.

``taylor_series`` throws :class:`sequant::Exception`, with a message starting with ``mbpt::taylor_series:``, for an
empty or adjoint label, a strength that is neither an unconjugated ``Variable`` nor a tensor with exactly one auxiliary
index and no other slot, an order above 9, an expression that holds a ``Variable`` labelled like the label or an
``mbpt`` operator (expand its tensor form first), a leaf of the label under a ``TensorPower``, and an expression that
already holds a tensor labelled like one of the coefficients it would write.

.. note::

   Auxiliary slots have no symmetry in SeQuant, so a coefficient is not known to be symmetric in its perturbation
   indices. A second derivative by a strength tensor therefore comes back as
   ``1/2 h²{p_1;p_2;z_3,z_4} + 1/2 h²{p_1;p_2;z_4,z_3}``, not as ``h²{p_1;p_2;z_3,z_4}``: correct, but not merged.

Hartree-Fock orbital and nuclear derivatives
----------------------------------------------

The generators in ``sequant::mbpt::hf`` (``SeQuant/domain/mbpt/models/hf.hpp``) return the Hartree-Fock energy as a
function of an orbital rotation and of a perturbation strength; its derivatives are then a few calls of ``diff``,
``at_zero`` and ``taylor_series``. The generators belong to ``SeQuant::mbpt``, which does not link ``SeQuant::deriv``;
code that differentiates links both, as ``SeQuant::SeQuant`` does.

No equation is solved, and nothing is assumed about the orbitals. A term is removed only by the mathematics of the
differentiation (a derivative that is zero) or by ``at_zero``, never because of a physical condition: the Brillouin
condition (:math:`F_{ia} = 0` on the Hartree-Fock solution), stationarity and the :math:`2n+1` rule (on the solution,
the orbital response through order :math:`n` determines the energy derivatives through order :math:`2n+1`) are not
applied. A term that vanishes on the Hartree-Fock solution stays in the result; using such a condition is a separate
step for the caller.

Orbital rotation
^^^^^^^^^^^^^^^^^^

:func:`sequant::mbpt::hf::rotated_energy` returns the energy of the reference under an orbital rotation, through the
given order in the rotation,

.. math::

   E(\kappa) = \langle 0 | e^{-(\hat K - \hat K^\dagger)} \hat H e^{\hat K - \hat K^\dagger} | 0 \rangle
   - \langle 0 | \hat H | 0 \rangle, \qquad \hat K = \sum_{ai} \kappa_{ai}\, a^\dagger_a a_i,

generated with SeQuant's commutator expansion and Wick's theorem. :math:`\hat H` is ``op::H()``, normal ordered, so the
reference energy is not part of the result. :math:`\hat K` takes every orbital of the reference-occupied space into
every orbital of its complement, frozen and inactive orbitals included. The tensor of its amplitudes :math:`\kappa_{ai}`
carries the label ``κ̂``; the hat only keeps it apart from ``κ``, core's label of the cumulant. With two elements ``x``
and ``y`` of the rotation, the orbital gradient is ``at_zero(diff(E, {x}), {x})`` (``at_zero`` by ``κ̂`` sets ``κ̂⁺`` to
zero too), and the blocks of the orbital Hessian are :math:`A = \partial^2 E / \partial\kappa\, \partial\kappa^*`,
``diff(E, {x, adjoint(y)})``, and :math:`B = \partial^2 E / \partial\kappa\, \partial\kappa`, ``diff(E, {x, y})``. The
energy through second order needs no ``at_zero`` for these:

.. literalinclude:: /examples/user/differentiation.cpp
   :language: cpp
   :start-after: start-snippet-9
   :end-before: end-snippet-9
   :dedent: 4

Over complex index spaces ``κ̂`` and ``κ̂⁺`` are independent (see `Complex and real tensors`_); the
derivatives by ``adjoint(x)`` are separate calls and give the complex conjugates. Over real index spaces the same calls
collect the terms of ``κ̂⁺`` as well: the gradient is ``2 f{i_1;a_1}`` and both second derivatives are
:math:`2(A + B)`. For a closed-shell reference over real spaces, the energy put through
:func:`sequant::mbpt::closed_shell_spintrace` gives the gradient ``4 f{i_1;a_1}`` and the closed-shell Hessian, with the
differentiation variable written as the spin-traced leaves are, ``κ̂{a_1;i_1}:N-N-S``.

Nuclear derivatives
^^^^^^^^^^^^^^^^^^^^^

At a displaced geometry, displaced by the strength :math:`\varepsilon`, the integrals change and the reference orbitals
are no longer orthonormal: their overlap is :math:`S(\varepsilon)`, with :math:`S(0) = 1`. In the symmetrically
orthonormalized orbitals, with :math:`X = S^{-1/2}`, the one-electron integrals are :math:`X h X` and the two-electron
integrals carry a factor :math:`X` on each of their four legs. The operators then refer to orthonormal orbitals at
every geometry, and the energy keeps its form, the orbitals orthonormalized first and rotated second:

.. math::

   E(\varepsilon, \kappa) = \langle 0 | e^{-(\hat K - \hat K^\dagger)} \tilde H(\varepsilon)
   e^{\hat K - \hat K^\dagger} | 0 \rangle.

Two generators write this function. :func:`sequant::mbpt::hf::energy` is the energy through the given order in the
rotation, written in the integrals ``h`` and ``g``: the reference energy ``h{i_1;i_1} + 1/2 g{i_1,i_2;i_1,i_2}`` plus
``rotated_energy`` with each Fock matrix element written as :math:`h_{pq} + \sum_i g_{pi,qi}`. ``h`` takes the
symmetries of the ``f`` it replaces and ``g`` those of the ``g`` of ``op::H()``, so all ``h`` and all ``g`` of the
result are one differentiation variable each. :func:`sequant::mbpt::hf::orthonormalized` replaces each ``h`` and ``g``
by its series in the strength and puts :math:`X` on each leg, as the series :math:`X = \sum_k \binom{-1/2}{k} \Delta^k`
in :math:`\Delta = S(\varepsilon) - 1 = \varepsilon s^{(1)} + \frac{1}{2} \varepsilon^2 s^{(2)} + \ldots`. The overlap
coefficients ``s¹``, ``s²``, ... have one slot on each side and the bra-ket symmetry of ``h``; as a differentiation
variable, ``s¹`` is written as ``s¹{p_1;p_2}:N-C-S``. Each leaf is cut at the given order in the strength, so a
derivative of higher order than that is not the derivative of the full function. The nuclear-repulsion energy, a
function of the geometry alone, is the caller's to add.

The orbitals follow the displacement: the rotation is a function :math:`\kappa(\varepsilon) = \varepsilon \kappa^{(1)} +
\frac{1}{2} \varepsilon^2 \kappa^{(2)} + \ldots` with :math:`\kappa(0) = 0`, and the total derivatives of the energy
are those of :math:`E(\varepsilon, \kappa(\varepsilon))`. They are taken by substituting the series of ``κ̂`` with
``taylor_series``, removing its term of order zero with ``at_zero``, and differentiating by the strength. For the
:math:`n`-th total derivative every order passed is at least :math:`n`: ``energy(n)``, ``orthonormalized`` through
:math:`n` and the series of ``κ̂`` through :math:`n`. The first-order
rotation :math:`\kappa^{(1)}` is the solution of the first-order response (coupled-perturbed Hartree-Fock) equation,
the total derivative of :math:`\partial E / \partial \kappa^*` at zero:

.. literalinclude:: /examples/user/differentiation.cpp
   :language: cpp
   :start-after: start-snippet-10
   :end-before: end-snippet-10
   :dedent: 4

The nuclear gradient is the derivative of the integrals with the density, minus the derivative of the overlap with the
Fock matrix, which on the Hartree-Fock solution is :math:`-\sum_{ij} s^{(1)}_{ij} F_{ji}`, the overlap derivative
contracted with the energy-weighted density (the occupied block of :math:`F`), plus
:math:`\sum_{ai} (F_{ia} \kappa^{(1)}_{ai} + \kappa^{(1)*}_{ai} F_{ai})`. That last term, the orbital gradient times
the first-order rotation, is zero on the solution, where :math:`F_{ia} = 0`, and is kept. The response equation is
:math:`\sum_{bj} (A_{ai,bj} \kappa^{(1)}_{bj} + B_{ai,bj} \kappa^{(1)*}_{bj}) + b_{ai} = 0` with the textbook
:math:`A_{ai,bj} = F_{ab} \delta_{ij} - F_{ji} \delta_{ab} + \langle aj \| ib \rangle` and
:math:`B_{ai,bj} = \langle ab \| ij \rangle`, the transpose of the ``A`` above and the conjugate of its ``B``, since
this derivative is by :math:`\kappa^*`; :math:`b` holds the derivatives of the integrals and of the overlap. The second
derivative, ``at_zero(diff(Et, {ε, ε}), {ε})``, likewise holds every term: the second derivative at fixed orbitals,
the mixed terms in :math:`\kappa^{(1)}`, the orbital Hessian between two :math:`\kappa^{(1)}`, and the orbital gradient
times :math:`\kappa^{(2)}`, which again vanishes on the solution. With a strength tensor in place of ``ε`` the same
calls give the gradient and the Hessian over all coordinates at once:

.. literalinclude:: /examples/user/differentiation.cpp
   :language: cpp
   :start-after: start-snippet-11
   :end-before: end-snippet-11
   :dedent: 4

The generators expect what follows:

- **A differentiation variable is written as the leaves are.** ``diff`` requires the leaves of its label to declare its
  symmetries (see `Scope`_), so a differentiation variable carries the symmetry flags the generators give:
  ``κ̂{a_1;i_1}:A-N-S``, ``h{p_1;p_2}:A-C-S``, ``g{p_1,p_2;p_3,p_4}:A-C-S``, ``s¹{p_1;p_2}:N-C-S``. It is also
  written over the index spaces of the context the function was generated in: the examples use the minimal spaces of
  :func:`sequant::mbpt::make_min_sr_spaces`, occupied ``i`` and unoccupied ``a``; with the frozen-core spaces of
  :func:`sequant::mbpt::make_sr_spaces` the rotation runs from ``m`` to ``e``.
- **The operator registry need not hold** ``κ̂``. ``rotated_energy`` and ``energy`` register it as an excitation
  operator in a copy of the registry for the duration of the call; a registry that already holds ``κ̂`` otherwise than
  as a non-Hermitian excitation operator without basis grants is rejected.
- **A single-determinant reference.** ``rotated_energy`` and ``energy`` throw :class:`sequant::Exception`, with a
  message starting with ``mbpt::hf::``, for a vacuum other than ``Vacuum::SingleProduct``, a reference that is not the
  vacuum, a registry without an unoccupied space, and pair-specific orbitals (``CSV::Yes``); ``energy`` also for a
  spin-free basis.
- **Integrals in h and g.** ``orthonormalized`` needs no rotation, only the complete space. It throws for an expression
  that still holds ``f`` (it takes the result of ``energy``, not of ``rotated_energy``), ``h⁺`` or ``g⁺``, or an
  ``mbpt`` operator, and for a leg of ``h`` or ``g`` that carries protoindices (pair-specific orbitals) or a spin.

.. _differentiation-response-functions:

Coupled-cluster response functions
------------------------------------

The coupled-cluster response equations and response functions are derivatives of the quasienergy Lagrangian. SeQuant
returns the Lagrangian, :func:`sequant::mbpt::CC::quasienergy_lagrangian`. The caller derives the equations and
functions from it with ``diff``, ``at_zero``, ``taylor_series`` and two more functions declared next to
``taylor_series``, :func:`sequant::mbpt::taylor_series_time_derivative` and
:func:`sequant::mbpt::truncate_taylor_series`. No function returns the response equations themselves: each is a few
calls, and the caller chooses the orders of the Taylor series, which decide which terms the result holds (see
`Response equations and functions`_). The two functions belong to ``SeQuant::mbpt``, as ``taylor_series`` does:
``taylor_series_time_derivative`` writes the coefficients of the Taylor series as ``taylor_series`` does, and both take
the strength that ``taylor_series`` takes.

The quasienergy Lagrangian
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

:func:`sequant::mbpt::CC::quasienergy_lagrangian` returns the quasienergy Lagrangian at one time (Helgaker et al.,
Chem. Rev. 112, 543 (2012)),

.. math::

   L = \langle 0 | (1 + \hat\Lambda)\, e^{-\hat T} \Bigl(\hat H + \sum_z \varepsilon_z \hat h^{(1)}_z
   - i \frac{\partial}{\partial t}\Bigr) e^{\hat T} | 0 \rangle
   = \mathcal{H}(t, \lambda; \varepsilon) - \langle \lambda, i\dot t \rangle.

Its parts are these:

- A *perturbation* is a one-body Hermitian operator :math:`\hat h^{(1)}_z` at a frequency. It enters linearly in its
  *strength* :math:`\varepsilon_z`. The *perturbation index* :math:`z` numbers the perturbations.
- The strength is a strength tensor (see `Taylor series substitution`_), such as ``ε{;;z_9}``. Its label is neither an
  adjoint label nor that of another tensor of :math:`L`, and its index is in the batching space ``z`` and is not a
  temporary index. :math:`\hat h^{(1)}_z` is SeQuant's one-body perturbation ``h¹{p_1;p_2;z_9}``, the one ``CC::tʼ``
  and ``CC::λʼ`` use, with the index of the strength.
- :math:`\mathcal{H}` is the same expectation value without :math:`-i\, \partial/\partial t`.
- The *pairing* :math:`\langle \lambda, x \rangle` sums :math:`\lambda_\mu x_\mu` over the unique excitations
  :math:`\mu`.
- ``iṫ`` is a tensor of its own. It stands for :math:`i` times the time derivative of the amplitudes ``t``, has the
  slots and symmetries of ``t``, and is written ``L"iṫ"``, with the precomposed letter U+1E6B.

:math:`L` is a polynomial in its tensors. The response is orbital-unrelaxed: the orbitals do not depend on the strength.
The member supports the traditional ansatz with the Wick vacuum as reference, and throws :class:`sequant::Exception`
otherwise. The options ``hbar_comm_rank`` and ``pertbar_comm_rank`` of ``CC`` truncate the similarity transformations
of :math:`\hat H` and :math:`\hat h^{(1)}_z` inside :math:`\mathcal{H}`; with the defaults nothing is truncated. The
equations derived from a truncated Lagrangian are its derivatives. Under a user-set ``hbar_comm_rank`` they are not
those of ``CC::tʼ`` and ``CC::λʼ``, which build their transformations differently.

The Lagrangian of the theory is the real part of :math:`L`. SeQuant does not take the real part: the amplitudes, the
multipliers and the strengths enter :math:`L` unconjugated, and every equation and function below is a derivative of
:math:`L` as it is. The real part is left to evaluation (see `What is left to evaluation`_).

Equations of motion
^^^^^^^^^^^^^^^^^^^^^^

The time average of the Lagrangian is stationary in the amplitudes and in the multipliers. Each stationarity condition
is a derivative of :math:`L`:

- by the multipliers, the *amplitude equations* :math:`\Omega = \partial \mathcal{H} / \partial \lambda - i\dot t = 0`,
  ``diff(L, {λ})``;
- by the amplitudes, the *multiplier equations*, which are the Euler-Lagrange equation

  .. math::

     \Xi = \frac{\partial L}{\partial t} - i \frac{d}{dt} \frac{\partial L}{\partial (i\dot t)}
     = \frac{\partial \mathcal{H}}{\partial t} + i\dot\lambda = 0.

  Its first term is ``diff(L, {t})``. Its second is :math:`i\, d/dt` of :math:`P` = ``diff(L, {iṫ})``, which is
  :math:`-\lambda`.

The steady state
^^^^^^^^^^^^^^^^^^^

In the steady state, the amplitudes and the multipliers depend on time only through the strengths, each of which
oscillates as :math:`\varepsilon_z e^{-i\omega_z t}`. On a function of the strengths, :math:`i\, d/dt` is then the
frequency-weighted derivative

.. math::

   D = \sum_{uz} \varepsilon_u\, \omega_{uz} \frac{\partial}{\partial \varepsilon_z}.

Here :math:`\omega_{uz}` is the *frequency tensor* ``ω{;;u,z}``, the matrix of :math:`i\, \partial/\partial t` on the
Fourier components of the field. In practice it is diagonal, :math:`\omega_{uz} = \omega_z \delta_{uz}`.

``taylor_series_time_derivative(X, leaf, label, ε, ω, n)`` replaces each tensor labelled ``leaf`` in ``X`` by :math:`D`
of the Taylor series of ``label`` through order ``n``. ``ω`` gives the label and the symmetries of the frequency tensor;
its index names are not used. The function has two uses:

- The *steady state* :math:`S` of an expression replaces ``t`` and ``λ`` by their Taylor series, with
  ``mbpt::taylor_series``, and then each ``iṫ`` by :math:`D` of the Taylor series of ``t``,
  ``taylor_series_time_derivative(X, L"iṫ", L"t", ε, ω, n)``, through the same order :math:`n` as the Taylor series of
  ``t``. Another order is rejected where the expression holds a coefficient of ``t``. The Taylor series come first
  because ``taylor_series`` rejects an expression that already holds ``t¹``.
- The time derivative :math:`D[P]` is ``taylor_series_time_derivative(P, L"λ", L"λ", ε, ω, n)``, applied to :math:`P`
  as ``diff`` returns it: :math:`P` is linear in ``λ`` and holds nothing else that depends on time. The steady state of
  :math:`P` holds coefficients of ``λ`` and is rejected.

Differentiate :math:`L` by ``λ``, ``t`` and ``iṫ`` before taking the steady state. The steady state holds no ``iṫ``, so
:math:`P` cannot be taken from it, and the multiplier equations would lose their frequency term.

Response equations and functions
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The response equations and functions of order :math:`k` are :math:`k`-th derivatives by the strength at zero strength.
Each derivative is taken by an element of the strength with an index of its own, such as ``ε{;;z_1}``, ``ε{;;z_2}``,
..., written ``ε_1``, ``ε_2``, ... below:

- the amplitude equations of order :math:`k` are ``at_zero(diff(S(diff(L, {λ})), {ε_1, ..., ε_k}), {ε})``, with
  ``t`` through order :math:`k`; for a diagonal :math:`\omega` their part in :math:`t^{(k)}` is
  :math:`(A - \omega_{z_1} - \cdots - \omega_{z_k})\, t^{(k)}`, :math:`A` the coupled-cluster Jacobian;
- the multiplier equations of order :math:`k` are ``at_zero(diff(S(diff(L, {t})) - D[P], {ε_1, ..., ε_k}), {ε})``,
  with ``t`` and ``λ`` through order :math:`k`;
- the response function of order :math:`N` is ``at_zero(diff(S(L), {ε_1, ..., ε_N}), {ε})``.

The orders of the Taylor series are the caller's choice. Terms are removed only by those orders, by ``at_zero`` and by
``truncate_taylor_series``:

- With ``t`` and ``λ`` through :math:`N`, the response function holds every term.
- With ``t`` through :math:`\lfloor N/2 \rfloor` and ``λ`` through :math:`\lfloor (N-1)/2 \rfloor`, it is the
  *reduced* function of the :math:`2n+1` and :math:`2n+2` rules. The reduced function holds no ``ω``. It equals the
  full function where the amplitudes and multipliers solve their equations and the frequencies sum to zero. At
  :math:`N = 2` and :math:`N = 3` the reduced functions are eqs (5.32) and (5.33) of Christiansen, Jørgensen, Hättig,
  Int. J. Quantum Chem. 68, 1 (1998), with the printed factors, without their symmetrization over :math:`\pm\omega` (see
  `What is left to evaluation`_).

``truncate_taylor_series(S, ε, N)`` expands ``S`` and drops the products with more than :math:`N` strength factors. The
derivatives through order :math:`N` at zero strength are unchanged. Truncating the steady state before the :math:`N`
derivatives makes them much cheaper when the Taylor series hold high orders.

The example derives the first-order doubles equations and the linear response function of coupled-cluster singles and
doubles. ``CC::tʼ`` and ``CC::λʼ`` write one scalar frequency ``ω`` for every perturbation; with
:math:`\omega_{uz} = \omega\, \delta_{uz}` the equations are theirs. The example compares their parts at zero frequency
and their frequency terms separately, and checks that the reduced linear response function holds no frequency:

.. literalinclude:: /examples/user/differentiation.cpp
   :language: cpp
   :start-after: start-snippet-13
   :end-before: end-snippet-13
   :dedent: 4

For closed-shell equations, trace the Lagrangian first, ``closed_shell_spintrace(L, {})``, and differentiate by the
leaves as the traced Lagrangian writes them. As for the ground state (see
`The symmetry of the differentiation variable`_), a derivative is SeQuant's traced equation once put through its
biorthogonal transform. To trace a spin-orbital equation afterwards with
:func:`sequant::mbpt::closed_shell_CC_spintrace_v2`, first multiply a rank-1 equation by its projector, such as
``Â{a_1;i_1}``: the derivative by a rank-1 leaf carries none.

What a result represents
^^^^^^^^^^^^^^^^^^^^^^^^^^^

- **No adjoint or conjugation before differentiating.** The equations and functions are derivatives of :math:`L` as it
  is. The adjoint of a result is its complex conjugate.
- **The frequency tensor is** ``ω{;;u,z}:N-S-N`` (bra-ket symmetric, so it is real and keeps its label under
  ``adjoint``), **and its two indices are not interchangeable.** ``ω{;;u,z}`` and ``ω{;;z,u}`` are different tensors
  (see the note in `Taylor series substitution`_): the first index is that of the strength in :math:`D`, the second
  that of the coefficient.
- **Coefficients of order two and higher are determined only in their part symmetric in the perturbation indices.**
  ``t²{...;z_1,z_2}`` and ``t²{...;z_2,z_1}`` are different tensors to SeQuant (see the note in `Taylor series
  substitution`_), and a result holds both; a solver treats :math:`t^{(k)}` and :math:`\lambda^{(k)}` as symmetric in
  their perturbation indices.

What is left to evaluation
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- **The frequency condition.** The equations hold at any frequencies. A response function is physical only at values
  of its perturbation indices whose frequencies sum to zero; no expression imposes it.
- **The real part.** The physical response function is the derivative of the real part of the Lagrangian,
  :math:`\langle\langle V_{B_0}; V_{B_1}, \ldots \rangle\rangle = \frac{1}{2} [F_N(B_0, B_1, \ldots) + F_N(-B_0, -B_1,
  \ldots)^*]`, with :math:`F_N` the response function that the calls above give and :math:`-B` the partner of the
  perturbation :math:`B` (frequency :math:`-\omega_B`): the symmetrization over :math:`\pm\omega` of Christiansen,
  Jørgensen and Hättig.
- **The reference value at first order.** :math:`\hat h^{(1)}` is normal ordered relative to the reference, so the
  first-order function lacks the reference value of the perturbation, ``h¹{i_1;i_1;z_1}`` summed over the occupied
  ``i_1``, as the ground-state Lagrangian lacks the reference energy. A first-order property adds it.
