The Expression Tree
====================

Every symbolic object that SeQuant manipulates — a tensor, a scalar, a sum, a product, an entire many-body equation — is represented
as a node in a tree of :class:`sequant::Expr` objects. Understanding this small, shared vocabulary makes the rest of the library predictable:
the same handful of node types recur everywhere, from the simple examples in :doc:`Getting started </user/getting_started/index>` to the
equations produced by :doc:`the coupled-cluster machinery <cc>`.

``Expr`` and ``ExprPtr``
------------------------

:class:`sequant::Expr` is the abstract base of every expression node; concrete node types (described below) derive from it. Expressions
are always managed through :class:`sequant::ExprPtr`, a `smart pointer <https://en.wikipedia.org/wiki/Smart_pointer>`_ (interchangeable with
``std::shared_ptr<Expr>``) that adds the
arithmetic operators (``+``, ``-``, ``*``) used to build up expressions programmatically. An ``ExprPtr`` is itself iterable over its
immediate subexpressions, so an expression tree can be walked, matched, or rewritten generically without knowing the concrete type of
every node.

Leaves: ``Tensor``, ``Constant``, ``Variable``
-----------------------------------------------

:class:`sequant::Tensor` is the most common leaf: a labeled tensor quantity with a bra and a ket index set (and, optionally, auxiliary
indices), carrying its own permutational and particle symmetry. Registering the :doc:`index spaces <context>` those indices belong to is
covered separately.

Whether a slot is a bra or a ket slot says that a change of basis acts on a bra slot with the complex conjugate of the matrix that acts on
a ket slot, and its position among them says which particle it belongs to. Neither says whether the slot holds projections onto the basis
functions, as the slots of a matrix element do, or expansion coefficients, which differ unless the basis is orthonormal. A tensor over a
basis with a general metric states that separately, as the *variance* of each of its bra, ket and aux slots
(:enum:`sequant::SlotVariance`, the ``variance`` member of :class:`sequant::TensorSymmetries`): covariant for the former, contravariant
for the latter. It is unspecified by default, which is all that tensors over orthonormal bases need. The slots of a tensor may differ in
variance, as those of an intermediate that contracts tensors of different variance do. The variance is part of what a slot is, like the
space of its index: a symmetry of the tensor permutes slots together with the indices in them, so ``B{˄a_1,˅a_2}`` of a symmetric ``B``
equals ``B{˅a_2,˄a_1}`` and not ``B{˄a_2,˅a_1}``, and canonicalization moves the variances with the indices. Tensors that differ in the
variance of a slot are different tensors in expressions and in evaluation; in generated code the name of a tensor with a variance
ends in ``_`` and one letter per index, ``u`` for a contravariant slot, ``d`` for a covariant one and ``n`` for one without a variance
(e.g. ``s_vv_uu`` for the inverse of the overlap ``s_vv_dd``). Since the data of
a leaf tensor depends on the variances of its slots (an overlap with two contravariant slots is the inverse of the overlap), evaluation
asks a leaf evaluator for a tensor with variances only if the evaluator declares that it reads them, by being wrapped with
:func:`sequant::variance_aware`; otherwise it throws. A tensor built
from the indices of others, such as an intermediate of evaluation, gives each index the variance of the slot it comes from. Variances are
optional unless the context asks for them: with ``Context::set(AssertStrictSlotVariance::Yes)`` a tensor network rejects a slot without a
variance that holds an index of a basis with a general metric, and a sum over such an index that does not pair a covariant slot with a
contravariant one.

The creators and annihilators of a normal operator have variances too: covariant if they create or annihilate a function of the basis,
contravariant if a function of its dual. A contraction of two of them is the metric tensor of the basis with their variances in its two
slots, which is one tensor in three forms: the overlap ``s`` if both are covariant, the inverse of the overlap (``s`` with two
contravariant slots) if both are contravariant, and the Kronecker delta ``δ`` if they differ; ``make_overlap()``, ``make_kronecker()`` and
``make_identity()`` take the variances of the two slots accordingly. Between two bases :math:`A` and :math:`B` the contraction is an
``s`` in every form, the overlap of the functions that its slots refer to, where a contravariant slot refers to a function of the dual of
its basis: :math:`S_{AB}` if both slots are covariant, :math:`S_A^{-1} S_{AB}` if the slot in :math:`A` is contravariant and the other
covariant, and :math:`S_A^{-1} S_{AB} S_B^{-1}` if both are contravariant, with :math:`S_A` and :math:`S_B` the metrics of the two
bases. Over a basis with a general metric the operators of
:doc:`the mbpt module <operator>` mark the slots of a tensor of matrix elements covariant and those of a tensor of amplitudes
contravariant, and give each creator and annihilator the variance opposite to that of the tensor slot it is summed with. A contraction of
the Hamiltonian with an amplitude operator is then a Kronecker delta, as in an orthonormal basis, and only contractions within one of the
two kinds leave the metric or its inverse behind. An operator that is written over a whole space, like the Hamiltonian, has no basis
and hence no variances until a contraction ties one of its indices to a basis; the operator and the slot of its tensor then take the
variances that make the contraction an identity, which are those of matrix elements when the other operator is that of an amplitude. In
LaTeX the index of a contravariant slot is overlined and that of a covariant
slot underlined; whether it is a superscript or a subscript depends only on the slot being a ket or a bra slot. :doc:`io` describes how
variances are written in serialized expressions.

``Tensor::slots()`` returns the slots of a tensor, each with the index in it, its type, its position and its variance
(:class:`sequant::IndexSlot`); a slot converts to its index, so code that only needs the indices can iterate over the slots as indices,
or view them as a range of indices with ``as_indices()``.

Scalar quantities are represented by two different leaf types, depending on whether their value is known while building the expression:

- :class:`sequant::Constant` holds a fixed complex-rational number, e.g. the :math:`\frac{1}{2}` prefactor of a commutator expansion.
- :class:`sequant::Variable` holds a *named* scalar, such as a perturbation strength :math:`\lambda`, whose value is not fixed by the
  expression itself.
- :class:`sequant::Power` represents ``base^exponent`` for a rational exponent, where the base is a ``Constant`` or a ``Variable``.
- :class:`sequant::TensorPower` represents the element-wise ``base^exponent`` of a tensor leaf for a rational exponent. Build either kind of
  power with :func:`sequant::pow`, which refuses a compound tensor-valued base (name it as a ``ResultExpr`` and raise the resulting leaf). An odd
  integer exponent keeps the base's permutational symmetry, an even one makes an antisymmetric base symmetric, and a non-integer exponent on an
  antisymmetric base is rejected. A ``TensorPower`` evaluates numerically on every backend; code export of one is supported by the text, Python and Julia TensorOperations generators (the ITF, Julia ITensor and Julia TensorKit generators refuse it; see :doc:`export`).

.. literalinclude:: /examples/user/expressions.cpp
   :language: cpp
   :start-after: start-snippet-1
   :end-before: end-snippet-1
   :dedent: 2

.. literalinclude:: /examples/user/expressions.cpp
   :language: cpp
   :start-after: start-snippet-4
   :end-before: end-snippet-4
   :dedent: 2

Composition: ``Product`` and ``Sum``
-------------------------------------

:class:`sequant::Product` (a scalar times zero or more factors) and :class:`sequant::Sum` (zero or more summands) combine other
expressions. Both are **associative and flatten automatically**: multiplying a ``Product`` into another ``Product``, or adding a
``Sum`` into another ``Sum``, does not create a deeper tree — the factors/summands are merged into the same node. A bare ``Constant``
factor is likewise folded straight into a ``Product``'s scalar prefactor rather than kept as a separate factor. This is why the ordinary
``+``/``*`` operators on ``ExprPtr`` are usually all that is needed to build up even large equations: the tree stays as flat as
possible without any manual bookkeeping.

.. literalinclude:: /examples/user/expressions.cpp
   :language: cpp
   :start-after: start-snippet-2
   :end-before: end-snippet-2
   :dedent: 2

.. note::
   Two expressions that are mathematically equal are not necessarily represented by *identical* trees until they have been put into
   canonical form; see :doc:`canonicalization`.

``ResultExpr``: naming an equation
------------------------------------

An :class:`sequant::Expr` on its own has no notion of "what it is equal to" — it is only ever the right-hand side of an implicit
equation. :class:`sequant::ResultExpr` closes that gap by pairing an expression with an explicit left-hand side, either a
:class:`sequant::Tensor` (for a tensorial result such as a residual :math:`R^{a_1}_{i_1}`) or a :class:`sequant::Variable` (for a scalar
result such as an energy). This is the representation handed to :doc:`optimize() <optimize>` and to the :doc:`code generators <export>`,
since both need to know the external index pairing and symmetry of the result, not just the expression that computes it.

.. literalinclude:: /examples/user/expressions.cpp
   :language: cpp
   :start-after: start-snippet-3
   :end-before: end-snippet-3
   :dedent: 2

A tensorial expression that a later equation needs as a factor, a Hadamard (element-wise) product such as
:math:`\ell^{a_1 a_2}_{i_1 i_2} = M^{a_1 a_2}_{i_1 i_2} / D^{a_1 a_2}_{i_1 i_2}` in a perturbative correction, is composed through heads: it
becomes its own ``ResultExpr``, whose head declares the external indices and symmetries once, and the later equation uses that head
as a leaf via :func:`ResultExpr::result_as_tensor() <sequant::ResultExpr::result_as_tensor>` rather than respelling it. This is also
how a compound expression is raised to a power: name it, then apply :func:`sequant::pow` to the leaf.

.. literalinclude:: /examples/user/expressions.cpp
   :language: cpp
   :start-after: start-snippet-5
   :end-before: end-snippet-5
   :dedent: 2

Under a head, the summands of a :class:`sequant::Sum` need not carry the same external indices: a summand may omit some of the
head's indices, meaning that it is constant along those modes and is broadcast over them, as in the orbital-energy denominator
``D{i_1,i_2;a_1,a_2} = ε{;a_1} + ε{;a_2} - ε{i_1;} - ε{i_2;}``. :func:`is_valid() <sequant::is_valid>` accepts such a ``ResultExpr``
if every summand's external indices are a subset of the head's and together the summands supply all of them (a head index that
a summand uses in several slots, as in the Hadamard product ``f{a_1;i_1} g{i_1;}``, is supplied by it); a bare ``Sum``, which
has no head to name the missing modes, must still be uniformly indexed. Aux modes cannot be broadcast over: a summand must carry
every aux index of the head. :func:`sequant::binarize` of a ``ResultExpr`` wraps each short summand in a unary
:cpp:enumerator:`sequant::EvalOp::Broadcast` node, which expands it over the head modes it lacks; :func:`sequant::optimize`
optimizes the summands like any others and leaves the broadcast to ``binarize``. Evaluating such a tree requires ``BackendArrayOps`` on the cache (``CacheManager::set_array_ops``), the
same backend hooks batched evaluation uses (see :doc:`evaluation`), because the extents and tilings of the added modes come from the
backend's per-space tilings; as in batched evaluation, the leaf tilings must agree with those array ops on every mode, which the
broadcast itself does not diagnose. Code export spells the Broadcast nodes per backend (see
:doc:`export`).

.. literalinclude:: /examples/user/expressions.cpp
   :language: cpp
   :start-after: start-snippet-6
   :end-before: end-snippet-6
   :dedent: 2

Systems of equations
~~~~~~~~~~~~~~~~~~~~~~~

Equations composed through heads, such as ``D``, ``ℓ`` and a consumer of ``ℓ``, can be binarized together:
:func:`sequant::binarize` of a ``std::span<const ResultExpr>`` returns an :class:`sequant::InlinedSystem` with one evaluation tree
per equation, in input order, a ``consumed`` flag for each equation whose head another equation used, and ``roots()``, the trees of
the equations no other equation used. Each leaf that names a head is replaced by that head's equation, binarized as it would be on
its own (so a broadcast sum gets its Broadcast nodes and nested definitions are inlined in turn); the equations may be given in any order.

A :class:`sequant::Tensor` leaf names a head if its label, its bra, ket and aux ranks and the index space and number of proto
indices of every slot agree with the head's. A leaf that agrees only with bra and ket swapped, as :func:`sequant::canonicalize`
may spell it, names a bra-ket symmetric head too; for a conjugate-symmetric head it throws (define the conjugate as its own
equation), and for a head without bra-ket symmetry it is a different tensor. A head that matches the leaf as written takes
precedence over one that matches it swapped. A leaf with the same label but a different shape remains an ordinary leaf, served by
the leaf evaluator. A leaf that names a head must declare the head's symmetries, otherwise binarization throws; spelling the use
through :func:`ResultExpr::result_as_tensor() <sequant::ResultExpr::result_as_tensor>` guarantees that. A
:class:`sequant::Variable` leaf names a scalar head by its label; a conjugated use, or a use as the base of a scalar power,
throws, so define the conjugate or the power as its own equation. Two equations with the same label and shape (for a bra-ket
symmetric head, also with bra and ket swapped), and a definition that reaches its own head, are errors as well; the API reference
lists every exception.

An inlined equation enters its consumer as one factor with the layout and symmetries of the authored head: the consumer contracts
with ``ℓ`` as declared, not with the factors of its right-hand side, so the head, rather than the factors that define it, is what
the consumer's legality (for instance the context's strict bra-ket rule) is checked against. Repeated uses of a head yield
subtrees with equal hashes and are recognized as the same intermediate like any repeated subexpression. Batched evaluation
(see :doc:`batching`) slices through an inlined equation like through any other subtree, so a batch loop opened in the
consumer also bounds the intermediates of the definition: a denominator built from orbital energies need not be materialized
whole. Code export does not use the system overload; export each ``ResultExpr`` in order (see :doc:`export`), and a later
equation reads an earlier head like any other tensor.

.. literalinclude:: /examples/user/expressions.cpp
   :language: cpp
   :start-after: start-snippet-7
   :end-before: end-snippet-7
   :dedent: 2

The examples print expressions with ``<<`` and ``std::format``, which :file:`SeQuant/core/io/format.hpp` provides and which
default to SeQuant's text serialization format. Once built, an expression tree can be rendered to LaTeX or round-tripped through
that format; see :doc:`io` for both and for the format specifiers that select between them.
