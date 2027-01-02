The Tensor Model
=================

:doc:`The expression tree <expressions>` introduces :class:`sequant::Tensor` as a leaf of an expression. :class:`sequant::Tensor`
represents a *tensor* whose components are scalars, and :class:`sequant::NormalOperator` a tensor whose components are normal-ordered
products of creators and annihilators; both are
refinements of the base model of a tensor described by :class:`sequant::AbstractTensor`. This page describes what a tensor *is* in
SeQuant: its slots, the variance of a slot, its symmetries, and what makes two tensors the same.

Model and notation
-------------------

In the physical sciences a tensor is a multilinear map over vector spaces; its *numerical representation* is a multidimensional array
of components that depends on the choice of a basis in each vector space. Under a change of basis the components transform according
to the tensor transformation law, which is what makes the multidimensional array a tensor. Recording the tensor origin of each mode of
the array is what allows precise symbolic manipulation of tensor expressions, and is what SeQuant does. In data science and computer
science, by contrast, multidimensional arrays have no tensor origin and no transformation law that matters: they are plain
multidimensional arrays, although they are still referred to as tensors. SeQuant's model of a tensor is a hybrid: some modes (bra and
ket) refer to vector spaces, and their tensor origin is recorded to allow precise symbolic manipulation, and the others (aux) are
plain array modes.

In text a tensor is written as its label followed by its bra, ket and aux indices in braces, ``T{b_1,b_2;k_1,k_2;x_1}``
(see :doc:`io`). It is typeset with the bra indices as subscripts, the ket indices as superscripts, each above the bra index of the
same particle, and the aux indices in trailing square brackets, like the indices of an array:

.. math::

   T^{k_1 k_2}_{b_1 b_2}[x_1]

The tensor notation of classical physics also puts indices up and down, but to say something else: there the position of an index
states its transformation law (*variance*), and has nothing else to say. The components are real, so a tensor need not be told apart
from its complex conjugate, the indices of a tensor are not paired with one another, and the metric is rarely the unit matrix.

In quantum many-body theory the priorities are the reverse. The components are complex, so it matters whether an index runs over a
basis of a vector space or over a basis of the linear functionals on it, i.e. belongs to a ket or to a bra. The indices come in
pairs, a bra and a ket index for each particle, and the symmetries of a tensor are stated in terms of these pairs. And the metric is
most often the unit matrix, because most bases are orthonormal; a change between such bases is unitary, its inverse is its conjugate
transpose, and the index being in the bra or the ket is then all that its transformation law depends on.

SeQuant therefore trades the classical notation for a bra-ket-centric one: the position of an index says whether it is in the bra or
the ket and which particle it belongs to, and the variance, which only a basis with a general metric needs, is an annotation of the
index.

This page follows one example throughout, the antisymmetrized two-particle integral

.. math::

   \bar{g}^{p_3 p_4}_{p_1 p_2} \equiv \langle p_1 p_2 | \hat{g} | p_3 p_4 \rangle - \langle p_1 p_2 | \hat{g} | p_4 p_3 \rangle ,

which is ``g{p_1,p_2;p_3,p_4}:A-C-S`` in text, where ``:A-C-S`` states its symmetries (see `Symmetries`_):

.. literalinclude:: /examples/user/tensors.cpp
   :language: cpp
   :start-after: start-snippet-1
   :end-before: end-snippet-1
   :dedent: 2

In :math:`\bar{g}^{p_3 p_4}_{p_1 p_2}` the indices :math:`p_1` and :math:`p_2` are down because they are those of the bra, and
:math:`p_1` is below :math:`p_3` because the two belong to the same particle; neither says anything about variance.

Modes and slots
---------------

Each dimension of the array of components of a tensor is a *mode*, and each mode has a *slot* in the tensor that holds its index.
The slots come in three *slot bundles*: bra, ket and auxiliary (aux). A bra or ket slot refers to a vector space, and a change of
its basis acts on a bra slot with the conjugate transpose of the matrix that acts on a ket slot; an aux slot is array-like, e.g. the
ordinal of a tensor in a sequence, and no change of basis acts on it. A slot holds an :class:`sequant::Index`, which names the mode
and through its space and basis says what the mode ranges over (see :doc:`context`). The example has two bra slots, with ``p_1`` and
``p_2``, two ket slots, with ``p_3`` and ``p_4``, and no aux slots.

The position of a bra or ket slot says which particle it belongs to: the first bra slot and the first ket slot form the first
*column*, and so on; the columns of the example are (``p_1``, ``p_3``) and (``p_2``, ``p_4``). A column may have only one of the two,
in which case the other slot is *empty* (holds a null index); aux slots are never empty. ``Tensor::slots()`` returns the slots of a
tensor, each with the index in it, its type, its position and its variance (:class:`sequant::IndexSlot`); a slot converts to its
index, so code that only needs the indices can iterate over the slots as indices, or view them as a range of indices with
``as_indices()``.

Variance
--------

Whether a slot is a bra or a ket slot, and which column it is in, does not say whether the index in it runs over the basis of its
space or over the *dual* (biorthogonal) of that basis. The indices of a matrix element like the example run over the basis, and
those of an amplitude, which holds the coefficients of an expansion in the basis, over its dual. The two differ unless the basis is
orthonormal. A tensor over a basis that is not, i.e. one with a general metric (see :doc:`context`), states which it is as the
*variance* of each of its slots (:enum:`sequant::SlotVariance`, the ``variance`` member of
:class:`sequant::TensorSymmetries`). That includes an aux slot, since a mode that refers to a vector space
is at present sometimes kept in an aux slot, when the symmetries of the tensor cannot be stated with it in the bra or the ket.

- *covariant*: the index in the slot runs over the basis;
- *contravariant*: the index in the slot runs over the dual basis, each element of which has unit overlap with one element of the
  basis and none with the others;
- *unspecified*, the default: either the basis is orthonormal, where the two coincide, or the variance follows from the context, as
  that of an operator written over a whole space follows from what it is contracted with (see `Normal operators`_). This is all that
  tensors over orthonormal bases need, and a tensor without variances behaves exactly as if variances did not exist.

Over a basis with a general metric every slot of the example is covariant, ``g{˅p_1,˅p_2;˅p_3,˅p_4}``, and every slot of the amplitude
that it is contracted with is contravariant. The slots of one tensor may differ in variance, as those of an intermediate that
contracts tensors of different variance do. In text a contravariant index is written with the prefix ``˄`` and a covariant one with
``˅`` (``^`` and ``_`` on input; see :doc:`io`), which is independent of the index being in the bra or the ket. In LaTeX the index of
a contravariant slot is overlined and that of a covariant slot underlined; whether it is a superscript or a subscript depends only on
the slot being a ket or a bra slot.

.. literalinclude:: /examples/user/tensors.cpp
   :language: cpp
   :start-after: start-snippet-2
   :end-before: end-snippet-2
   :dedent: 2

The dual basis is a basis of the same space as the basis itself, not of its dual space: being a bra or a ket slot is a property of
the space, the variance one of the basis chosen in it, and the two are independent. With :math:`S^q_p = \langle p | q \rangle` the
overlap of the elements of the basis (see `The metric tensor`_), written like any tensor with its bra index down and its ket index
up, the elements of the dual basis are :math:`| \overline{q} \rangle = \sum_r | r \rangle (\mathbf{S}^{-1})^q_r`, so that
:math:`\langle \overline{p} | q \rangle = \delta^q_p`; the overline is that of the index of a contravariant slot. Under a change of
basis :math:`| p' \rangle = \sum_q | q \rangle U^{p'}_q` a slot is therefore multiplied by one of four matrices, a ket slot from the
right and a bra slot from the left:

.. list-table::
   :header-rows: 1

   * - slot
     - covariant
     - contravariant
   * - ket
     - :math:`\mathbf{U}`
     - :math:`(\mathbf{U}^{-1})^\dagger`
   * - bra
     - :math:`\mathbf{U}^\dagger`
     - :math:`\mathbf{U}^{-1}`

The overlap thus becomes :math:`\mathbf{U}^\dagger \mathbf{S} \mathbf{U}`, its inverse :math:`\mathbf{U}^{-1} \mathbf{S}^{-1}
(\mathbf{U}^{-1})^\dagger`, and :math:`\mathbf{U}^{-1} \mathbf{U}` is the identity. The matrices of the bra and the ket slot of one
variance are conjugate transposes of one another, and those of the two variances of one slot coincide if :math:`\mathbf{U}` is
unitary, which leaves the overlap unchanged.

*Dualizing* a slot replaces the basis element that its index refers to by its dual, which changes the variance of the slot and
leaves it a bra or a ket slot; the dual of the dual basis is the basis, so the same word serves in both directions. For the first
ket slot and the first bra slot of the example, from covariant to contravariant,

.. math::

      \bar{g}^{\overline{p_3} \, \underline{p_4}}_{\underline{p_1} \, \underline{p_2}} =
   \sum_{p_5} \bar{g}^{\underline{p_5} \, \underline{p_4}}_{\underline{p_1} \, \underline{p_2}} \, s^{\overline{p_3}}_{\overline{p_5}} ,
   \qquad
   \bar{g}^{\underline{p_3} \, \underline{p_4}}_{\overline{p_1} \, \underline{p_2}} =
   \sum_{p_5} s^{\overline{p_5}}_{\overline{p_1}} \, \bar{g}^{\underline{p_3} \, \underline{p_4}}_{\underline{p_5} \, \underline{p_2}} ,

where :math:`s^{\overline{q}}_{\overline{p}} = (\mathbf{S}^{-1})^q_p`; these are ``g{˅p_1,˅p_2;˄p_3,˅p_4} = g{˅p_1,˅p_2;˅p_5,˅p_4}
s{˄p_5;˄p_3}`` and ``g{˄p_1,˅p_2;˅p_3,˅p_4} = s{˄p_1;˄p_5} g{˅p_5,˅p_2;˅p_3,˅p_4}``. A ket slot is summed with the bra slot of the
metric and a bra slot with its ket slot, i.e. a ket slot is multiplied by :math:`\mathbf{S}^{-1}` from the right and a bra slot from
the left. From contravariant to covariant it is the same with :math:`\mathbf{S}` in place of :math:`\mathbf{S}^{-1}`, i.e. with
``s{˅p_5;˅p_3}`` and ``s{˅p_1;˅p_5}``. This is what a leaf evaluator needs in order to supply a tensor in the form that the
variances of its slots call for from the form that it has (see `Identity`_).

A sum over an index is invariant under a change of basis if it pairs a ket slot with a bra slot and a covariant slot with a
contravariant one: the matrices that act on the two are then inverse to one another. Variances are optional
unless the context asks for them: with ``Context::set(AssertStrictSlotVariance::Yes)`` a tensor network that builds its graph
rejects a bra, ket or aux slot without a variance that holds an index of a basis with a general metric, a sum of such an index over
two slots that does not pair a covariant slot with a contravariant one, and a Kronecker delta of such an index whose two slots have
the same variance. An expression that never builds the graph (a single tensor, a sum of tensors, a product canonicalized by a method
that does not use the graph) is not checked.

Symmetries
----------

A tensor can be symmetric or antisymmetric under permutations of its bra slots and of its ket slots (:enum:`sequant::Symmetry`),
symmetric, antisymmetric, conjugate or anticonjugate under the swap of its bra with its ket (:enum:`sequant::BraKetSymmetry`), and symmetric under permutations of
its columns (:enum:`sequant::ColumnSymmetry`). Aux slots take part in none of these. The example has all three, which is what
``:A-C-S`` states: it changes sign when ``p_1`` and ``p_2`` or ``p_3`` and ``p_4`` are swapped, becomes its complex conjugate when the
bra is swapped with the ket, and does not change when its two columns are swapped.

The variance is part of what a slot is, like the space of its index: a symmetry permutes slots together with the indices *and* the
variances in them. With the first bra slot of the example made contravariant, ``g{˄p_1,˅p_2;˅p_3,˅p_4}`` equals
``-g{˅p_2,˄p_1;˅p_3,˅p_4}`` and not ``-g{˄p_2,˅p_1;˅p_3,˅p_4}``, and :doc:`canonicalization <canonicalization>` moves the variances
with the indices.

.. literalinclude:: /examples/user/tensors.cpp
   :language: cpp
   :start-after: start-snippet-3
   :end-before: end-snippet-3
   :dedent: 2

Identity
--------

Two tensors are equal if they have the same label, the same core states (``t`` and its adjoint ``t⁺`` differ), the same indices in the same slots, the same symmetries and the same variances; a
specified variance is part of the hash, of the ordering, and of the color of the slot's vertex in a tensor network. Tensors that
differ only in the variance of a slot, like ``g{˅p_1,˅p_2;˅p_3,˅p_4}`` and ``g{˄p_1,˅p_2;˅p_3,˅p_4}``, are therefore different
tensors, with different data, and are treated as such:

- a tensor built from the indices of others, such as an intermediate of evaluation, gives each index the variance of the slot it
  comes from, or none if it comes from slots that differ in variance;
- evaluation asks a leaf evaluator for a tensor with variances only if the evaluator declares that it reads them, by being wrapped
  with :func:`sequant::variance_aware`; otherwise it throws;
- tensors with one label and indices of the same spaces are stored separately if their variances differ, and in generated code the
  name of a tensor with a variance ends in ``_`` and one letter per index: ``u`` for a contravariant slot, ``d`` for a covariant one
  and ``n`` for one without a variance.

The metric tensor
-----------------

The overlap of a basis, its inverse and the Kronecker delta are one tensor, the metric, in forms that differ in the variances of its
two slots:

.. list-table::
   :header-rows: 1

   * - slots
     - tensor
     - within one basis
     - between bases :math:`A` (of ``p``) and :math:`B` (of ``q``)
   * - both covariant
     - ``s{˅p;˅q}``
     - the overlap :math:`\mathbf{S}`
     - :math:`\mathbf{S}_{AB}`
   * - both contravariant
     - ``s{˄p;˄q}``
     - the inverse of the overlap, :math:`\mathbf{S}^{-1}`
     - :math:`\mathbf{S}_A^{-1} \mathbf{S}_{AB} \mathbf{S}_B^{-1}`
   * - bra contravariant, ket covariant
     - ``δ{˄p;˅q}`` within one basis, ``s{˄p;˅q}`` between two
     - the identity
     - :math:`\mathbf{S}_A^{-1} \mathbf{S}_{AB}`
   * - bra covariant, ket contravariant
     - ``δ{˅p;˄q}`` within one basis, ``s{˅p;˄q}`` between two
     - the identity
     - :math:`\mathbf{S}_{AB} \mathbf{S}_B^{-1}`

In each form the tensor is the overlap of the basis elements that the indices in its slots refer to, where the index in a
contravariant slot refers to an element of the dual of its basis; :math:`\mathbf{S}_A` and :math:`\mathbf{S}_B` are the metrics of
the two bases. ``make_overlap()``, ``make_kronecker()`` and ``make_identity()`` take the variances of the two slots;
``make_identity()`` returns the Kronecker delta where the table says identity, and within one orthonormal basis whatever the
variances, and the overlap otherwise. Without variances the
metric of an orthonormal basis is the Kronecker delta and that of a basis with a general metric is the overlap.

The Kronecker delta ``δ`` itself always denotes the array with ones on the diagonal, whatever the variances of its slots. It is a form
of the metric only with one covariant and one contravariant slot within one linearly independent basis, where
:math:`\mathbf{S}^{-1} \mathbf{S}` is that array; a ``δ`` with slots of one variance, or without variances, over a basis with a
general metric is not the overlap or its inverse (those are written ``s``), and a product that contains it is not invariant under a
change of basis. If the basis is linearly dependent, :math:`\mathbf{S}^{-1}` stands for a Hermitian generalized inverse
:math:`\mathbf{G}` of the overlap, i.e. one with :math:`\mathbf{S} \mathbf{G} \mathbf{S} = \mathbf{S}` and
:math:`\mathbf{G} \mathbf{S} \mathbf{G} = \mathbf{G}`, such as its pseudoinverse, and the mixed form of the metric is not the
identity but a projector. It leaves covariant components unchanged, and changes contravariant ones only by a part that every sum
with a covariant slot removes, so ``δ`` can still take its place in a product whose sums pair a covariant slot with a contravariant
one, and the value of such a product does not depend on the choice of :math:`\mathbf{G}`; only the contravariant components that a
result is left with do.

In evaluation a leaf evaluator supplies ``δ`` as an array: element :math:`(i, j)` is one if :math:`i` and :math:`j` are the same
element of the two spaces and zero otherwise. Where the two indices number their elements alike (element coordinates; the indices
may cover different ranges of them, e.g. those of a space and of a subspace of it at its place in the space), that array is ones
where :math:`i = j`. The product of a tensor with such a ``δ`` that sums over one index of the tensor then only renames that index
and moves the elements of the tensor to the range of the other index of ``δ``; the TiledArray backend does this by retiling the
tensor, without arithmetic. A sum over both indices of a ``δ`` is evaluated as any other product. So is a product with a ``δ`` of
any other form: if every space numbers its elements from zero, or holds the orbitals of one spin after those of the other, the
matrix that selects the elements of a subspace has its ones off that diagonal. The backend reads the values of a ``δ`` to tell the
two forms apart, in every build, so an array that has only the ranges of a ``δ`` does not stand for one. Since a ``δ`` may be an
operand of an ordinary product, the index that the product sums over must be tiled in the ``δ`` as it is in the tensor.

.. note::

   Evaluation holds the arrays that a leaf evaluator supplies by reference, without copying them, and the values of a ``δ`` are
   read once for each array, however many times it is supplied. Do not change the elements of an array in place once it has been
   supplied; supply a new array instead.

Element coordinates identify the elements of two spaces only if the spaces have elements in common. Where they have none
(``sequant::disjoint()``: their types share no base space, or their quantum numbers differ and share none), e.g. the orbitals of
either spin, which are numbered alike, ``δ`` is zero: the leaf evaluator supplies the array of zeros. A product with it is evaluated
as any other product, with that array, so the index of ``δ`` that the product sums over must be tiled as that index of the tensor is.
The values of this array are not read to tell its form. A term with such a ``δ`` vanishes, so there is no need
to evaluate it: :func:`sequant::drop_terms_with_disjoint_kronecker` removes these terms from an expression. It leaves alone a ``δ``
that shares an index with an (anti)symmetrizer or a transposition operator, whose permutations can put an index of another space
into the ``δ``, so apply it once these operators have been expanded.

.. literalinclude:: /examples/user/tensors.cpp
   :language: cpp
   :start-after: start-snippet-4
   :end-before: end-snippet-4
   :dedent: 2

Tensors without components
--------------------------

The antisymmetrizer ``Â`` and the symmetrizer ``Ŝ`` are written as tensors but have no components: their slots say which indices of
the rest of the product to permute, and are not summed with them. The library gives them no variances, and the strict check (see `Variance`_)
leaves them out.

A permutation renames indices everywhere in the product, the protoindices included: under the swap of ``i_1`` and ``i_2`` the index
``a_1<i_1>`` becomes ``a_1<i_2>``. It must therefore map the indices of the (anti)symmetrizer onto themselves, and expanding one that does
not is an error. ``Ŝ{i_1,i_2;a_1<i_1>,a_2<i_2>}`` permutes its columns and is valid, and so is ``Â{i_1,i_2;a_1<i_1,i_2>,a_2<i_1,i_2>}``;
``Â{i_1,i_2;a_1<i_1>,a_2<i_2>}`` is not, since ``Â`` permutes the two bundles independently and ``a_1<i_1>`` and ``a_2<i_2>`` span
different ranges.

Normal operators
----------------

A normal-ordered operator is a tensor whose slots are its creators (ket) and annihilators (bra), and each of them
(:class:`sequant::Op`) has a variance like any slot: covariant if it creates or annihilates a particle in an element of the basis,
contravariant if in an element of its dual. Symmetry operations move an operator's variance with its index.

.. literalinclude:: /examples/user/tensors.cpp
   :language: cpp
   :start-after: start-snippet-5
   :end-before: end-snippet-5
   :dedent: 2

A contraction of an annihilator with a creator is the expectation value of their product in the vacuum state. It is a tensor with
the index and the variance of the annihilator in its bra slot and those of the creator in its ket slot, whether the two indices are
in one basis or in two. With a single-determinant vacuum it is the metric tensor (see `The metric tensor`_), i.e. the overlap of the
two basis elements that the operators refer to; the table there gives its value in each case. With a multi-reference vacuum it is a
one-body density of the vacuum state: ``γ`` if the creator is on the left, the hole density ``η`` if the annihilator is, where ``η``
is the metric tensor minus ``γ`` and all three have the same variances. Outside the active space a density is the metric tensor or
zero.

Over a basis with a general metric the operators of :doc:`the mbpt module <operator>` mark the bra and ket slots of the tensor of a
general operator, which holds matrix elements, covariant and those of an excitation or deexcitation operator, which holds amplitudes,
contravariant, and give each creator and annihilator the variance opposite to that of
the tensor slot it is summed with, so that each sum pairs a covariant slot with a contravariant one; the operators that hold the indices of
``Â`` or ``Ŝ`` are covariant. A contraction of the
Hamiltonian with an amplitude operator is then a metric tensor with one slot of each variance, which is the identity if the two
indices are in one basis, as in an orthonormal basis; contractions within one of the two kinds leave the metric tensor with both
slots covariant or both contravariant behind.

An operator that is written over a whole space, like the Hamiltonian, is the same in every basis that its summed indices could run
over, so it has no basis and no variances until a contraction ties one of its indices to a basis. Where the contraction is the
metric tensor, the operator takes the variance opposite to that of the operator it is contracted with, which makes the contraction
an identity, and the slot of its tensor that is summed with it takes the variance of that operator; these are the variances of
matrix elements when the other operator is that of an amplitude. An index of ``Â`` or ``Ŝ`` is an index of the result, shared by
all its terms: if a contraction ties it to a basis in one term, it is in that basis in every term, and the slots it is summed with
have one variance throughout; an expression that ties such indices of one space to two bases is rejected. With a multi-reference vacuum only the extended theorem
(:ref:`wick-extended`) does this, and only for the part of a contraction outside the active space, where the density is the metric
tensor. Within the active space no choice of a basis turns the density into an
identity, so the index of such an operator stays in the orthonormal basis of the active space: the slot of the density that holds it
and the slot of the tensor get no variance, as with an operator that ends up in a cumulant (``κ``). A sum over an index without a
variance that remains in a result is therefore a sum over an orthonormal basis, and the tensors supplied to evaluate the result must
be given in such a basis. SeQuant cannot check that they are, but :func:`sequant::extract_bases_orthonormal_for_covariance` lists
the bases of the indices that an expression sums over other than in one covariant and one contravariant slot, for the code that
supplies the tensors to check. Over a complex basis the two slots must also be a bra and a ket, so that one transforms as the complex
conjugate of the other; over a real basis any two slots of opposite variances will do, as they do where one of them is an aux
slot, which does not tell whether it is conjugated.
