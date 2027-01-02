The conjugation model: adjointed and K-conjugated tensors
=============================================================

The companion page for library users is the "Adjoint and conjugation" section of :doc:`/user/guide/operator`, which
covers ``adjoint()``, ``conjugate()`` and the marks a user meets in the output. This page states the model those
operations implement, for contributors to the symbolic layer, the eval boundary and the exporters; it assumes the
:class:`Tensor <sequant::Tensor>` API and the tensor-network canonicalization of :doc:`tnc`.

A ``Tensor`` is ``<bra|O|ket>``: the matrix, over the slots' basis, of a core ``O`` with two traits, ``Hermiticity``
and ``ConjugationParity``. Two commuting Z2 states act on the core, not on the array, so both are covariant in every
basis and for every slot structure (rectangular and half tensors, aux slots, bra/ket-less tensors alike):

.. list-table::
   :header-rows: 1
   :widths: auto

   * - state
     - mark
     - denotes
     - via
   * - adjointed
     - ``⁺``
     - ``t⁺{q;p} = conj t{p;q}``, the matrix of ``O†``
     - ``adjoint()``
   * - K-conjugated
     - ``꙳``
     - ``t꙳{p;q} = ⟨p|K O K⁻¹|q⟩``, the conjugated operator's matrix, slots in place
     - ``kconjugate()``


``K`` is complex conjugation in the coordinate representation, the operation ``ConjugationParity`` is defined against;
it is not time reversal (``Θ = U_T K``, the Kramers work). The states form the Klein four-group ``{1, ⁺, ꙳, ⁺꙳}`` and
live on ``Tensor`` only among the tensors: operator-valued ones (``NormalOperator``) have an adjoint and are K-invariant.
A ``Variable`` has the ``꙳`` state alone, see `Variables`_.

Normalization by the traits
-------------------------------

Normalization against the traits runs at construction, in ``set_states()``, ``adjoint()``, ``kconjugate()``,
``set_label()`` / ``adopt_marks()``, ``with_slots()``, and the slot-mutating ``transform_indices()``, ``set_bra()``
and ``set_ket()``, so a state set through any of those always denotes a genuinely distinct array. A slot
mutation can put the tensor on a basis of another field, where the coset rule identifies ``⁺`` with ``꙳`` and a
definite trait consumes the mark outright, so a slot mutation that changes the slots' field, or removes the last bra
or ket slot, derives ``BraKetSymmetry`` and the elementwise ``ConjugationSymmetry`` again from the traits and the new
slots' field and then normalizes the states against them: a mutated tensor is the tensor a construction over those
slots would have given, which may spell the bundles the other way round (a ``⁺`` moved onto a real basis is traded for
a ``꙳`` with bra and ket swapped back). A relabeling within one field changes none of these and skips the step;
``set_aux()`` never needs it, the aux bundle being no part of the field or the ranks. The ``AbstractTensor`` primitives
``_swap_bra_ket()`` and ``_bra_mutable()`` / ``_ket_mutable()`` reconcile nothing; normalization and the
tensor-network machinery drive them themselves. The sign consumed is returned to the caller; ``sequant::adjoint`` /
``kconjugate(const ExprPtr&)`` turn it into a scalar factor, while a constructor, ``with_slots()`` and a slot mutation
refuse a mark whose normalization carries −1 — a refused slot mutation leaves the tensor as the call found it, down to
the slots' field.

.. list-table::
   :header-rows: 1
   :widths: auto

   * - ``Hermiticity``
     - ``t⁺``
     - kept?
     - sign returned by ``adjoint()``
   * - ``Hermitian``
     - ``t``
     - no
     - +1
   * - ``AntiHermitian``
     - ``−t``
     - no
     - −1
   * - ``NonHermitian``
     - a distinct array
     - yes
     - +1


.. list-table::
   :header-rows: 1
   :widths: auto

   * - ``ConjugationParity``
     - ``t꙳``
     - kept?
     - sign returned by ``kconjugate()``
   * - ``Even``
     - ``t``
     - no
     - +1
   * - ``Odd``
     - ``−t``
     - no
     - −1
   * - ``None``
     - a distinct array
     - yes
     - +1


The parity is a property of the operator (``K O K⁻¹ = ±O``), so ``꙳`` normalizes against it in every basis. The
elementwise ``ConjugationSymmetry`` is a different, derived observable (the parity read through the basis field; a
bra/ket-less tensor is ``NonSymm`` in every field), consumed only by the tensor's hash, equality and lexicographic order and by
the vertex painter's colour. Which slot exchanges are symmetries is ``BraKetSymmetry``'s business, derived from the hermiticity,
the parity and the field. The Kronecker delta is 0 or 1 in any basis, so its symmetries are derived as over a real basis,
and the Hermitian one ``make_kronecker`` builds is ``Symm`` whatever the field of its indices. A bra/ket-less tensor
(``w{;;x}``) has an empty exchange, so its adjoint is its conjugate: there the hermiticity reads "real", "imaginary",
"unknown" and normalizes ``꙳`` ahead of the parity.

The defaults are ``NonHermitian`` and ``Even`` (a real operator): ``t⁺`` on a default tensor is kept, ``t꙳`` on a
default tensor is ``t`` in every basis, and a kept star requires ``ConjugationParity::None`` (serialized as the fourth
annotation letter, ``t꙳{a_1;i_1}:N-N-N-N``).

Value versus operator
-------------------------

- The complex conjugate of the value ``t{p;q}`` is ``t⁺{q;p}``, in every basis.
- ``t꙳{p;q}`` is the operator conjugated. Over a real basis (``Kp = p``) it is the conjugated value with the slots in
  place; over a complex basis it is the matrix of a different operator and not the conjugated array. A star written on
  a complex-basis tensor to mean "conjugate the array" denotes the wrong object, and the deserializer cannot tell.
- Transposition is not a state: over a real basis it is ``⁺꙳`` with the slots exchanged, over a complex basis it is
  not a tensor, in the IR it is a layout permutation.

The coset rule
------------------

Over a real basis, or with no bra/ket slot, ``t⁺{q;p}`` and ``t꙳{p;q}`` are two spellings of one value, and
``normalize_states()`` identifies them in both directions. Where the hermiticity is indefinite (a ``⁺`` it does not
clear) the ``⁺`` is traded for a ``꙳`` with the bundles exchanged back; the parity then normalizes that star. So
``adjoint()`` on such a tensor leaves the slots in place: over real orbitals ``adjoint(t{a;i})`` is ``t꙳{a;i}`` for
parity ``None`` and ``t{a;i}`` for the default parity (a K-even operator has a real matrix there); over complex
orbitals it is ``t⁺{i;a}``.

Where the hermiticity is definite it wins, ahead of the parity: a ``꙳`` is ``t⁺{q;p}``, which the hermiticity reduces
to ``±t{q;p}``, so the mark is consumed at that sign and the bundles are exchanged. Over real orbitals
``kconjugate(h{p_1;p_2})`` of a Hermitian, parity-``None`` ``h`` is ``h{p_2;p_1}`` and ``kconjugate(d{p_1;p_2})`` of
an anti-Hermitian ``d`` is ``−d{p_2;p_1}`` — the same atoms ``conjugate`` produces, so one value has one spelling.

Variables
-------------

A ``Variable`` is a tensor with no slots: it has the one state, ``꙳`` (``conjugated()``), and the one trait, a
``ConjugationParity``, and ``Variable::conjugate()`` normalizes the state by the rule of the tensors
(``normalize_core_states()``), returning the sign it consumed. With no slot to exchange the adjoint is the conjugate,
and where a slotless ``Tensor`` lets its hermiticity say what that is, ahead of its parity, a ``Variable`` has the parity
alone: an ``Even`` variable is real (``z꙳`` is ``z``), an ``Odd`` one imaginary (``z꙳`` is ``−z``), and one of parity
``None`` is complex, its conjugate a scalar of its own. The parity is part of the variable's identity, in equality, hash
and ordering, though not of its printed or exported name, so a label is to be declared with one parity throughout. The
default is ``None``, unlike a tensor's ``Even``: nothing about a named scalar says that it is real, and a real or
imaginary one is declared as such where it is built.

A ``꙳`` reaches a variable by several doors, which differ in what they do with the −1 of an ``Odd`` one, since no
``Variable`` holds a sign: ``Variable::conjugate()``, ``adjoint()`` and ``kconjugate()`` return it to the caller; the
free ``conjugate`` / ``adjoint`` / ``kconjugate`` turn it into a scalar factor, ``Product{−1, z}``; a constructor and
``set_label()`` given a name that ends in ``꙳`` refuse it. All of them reduce the ``꙳`` of an ``Even`` variable to the
variable and keep that of a ``None`` one.

A ``Power`` follows its base under an integer exponent, where ``conj(b^e)`` is ``conj(b)^e`` on every branch: a
``Variable`` base of definite parity consumes the conjugation, an ``Even`` base at +1 and an ``Odd`` one at ``(−1)^e``.
Any other power keeps its ``conjugated()`` flag: a ``Constant`` base, a base of parity ``None``, and any base under a
non-integer exponent, where the conjugate depends on the branch (``conj(r^(1/2))`` is ``−r^(1/2)`` for a negative real
``r`` on the principal one).

A ``TensorPower``, the element-wise power of a tensor, holds no state of its own: its adjoint and its K-conjugate are the
powers of the adjoint and of the K-conjugate of its base, so the states stay on the base tensor, where hashing, equality,
ordering and the graph colour read them. A sign the base consumes is raised to the exponent (``(d^3)⁺`` is ``−d^3`` and
``(d^2)⁺`` is ``d^2`` for an anti-Hermitian ``d``), and a non-integer power of such a base has no adjoint that is a sign
times a ``TensorPower``, so ``adjoint()`` refuses it. The traits and derived symmetries a power reports follow the same
rule: a relation of the base that holds at −1 (``AntiHermitian``, ``Odd``, ``BraKetSymmetry::Antisymm`` and
``AntiConjugate``, ``ConjugationSymmetry::Antisymm``) holds without the sign for an even power, as it is for an odd one,
and not at all for a non-integer one.

Vocabulary
--------------

.. list-table::
   :header-rows: 1
   :widths: auto

   * - operation
     - on a ``Tensor``
     - on a scalar (``Constant``, ``Variable``, ``Power``)
     - on operator-valued content
   * - ``adjoint(e)``
     - exchanges bra and ket, toggles ``⁺``, normalizes (coset rule over a real basis)
     - the complex conjugate; a ``Variable`` normalizes its ``conjugated()`` state against its parity, and a ``Power``
       its ``conjugated()`` flag through its base
     - the adjoint; a ``Product`` reverses its factors
   * - ``conjugate(e)``
     - the conjugate of the value: ``adjoint``, one implementation
     - the same
     - throws ``sequant::Exception`` (an operator has no value)
   * - ``kconjugate(e)``
     - toggles ``꙳`` and normalizes it: the parity consumes it at a sign, and over a real basis (the coset rule) a definite
       hermiticity consumes it with the bundles exchanged; otherwise the slots stay in place. Factor order kept
     - the same
     - the identity on the string; throws if a ``NormalOperator``/``NormalOperatorSequence`` index (proto indices included) is over a space ``K`` does not close, i.e. not a real-field space; ``Operator<S>`` is not checked, and ``mbpt::Operator`` checks the default registry instead
       (``default_field_is_complex()``) and takes the ``꙳`` mark


Each ``Expr::adjoint()`` / ``Expr::kconjugate()`` returns the sign it consumed; the free functions wrap a −1 as a
scalar factor and rebuild ``Sum``\ s and ``Product``\ s with the constructors' default flattening. ``conjugate`` of an
expression with open indices exchanges the head's bra and ket, so a ``ResultExpr`` caller must exchange the head
itself. On scalars the three coincide. On c-number content over a real basis ``conjugate`` and ``kconjugate`` denote
one value and spell it alike: a definite hermiticity consumes the star and exchanges the bundles (for a Hermitian
``h{i;a}`` both give ``h{a;i}``), an indefinite one keeps the star on the slots as written (both give ``t꙳{a;i}``).
``fold_conjugate_pairs`` and ``is_hermitian_network`` conjugate values through ``adjoint``.

Spelling
------------

Both states are trailing marks of the label, in either order and at most one of each; ``label()`` is the bare array
name, ``decorated_label()`` the printed one, and hashing, equality, ordering and graph colouring combine the bare
label with the states. The star is ``꙳``, U+A673 (``sequant::conjugate_label``).

.. list-table::
   :header-rows: 1
   :widths: auto

   * - object
     - state
     - serialized
     - LaTeX
     - exported name
   * - ``Tensor``
     - ``⁺``
     - ``t⁺{…}``
     - ``{t^{\dagger}}``
     - ``t_adj``
   * - ``Tensor``
     - ``꙳``
     - ``t꙳{…}``
     - ``{t^{*}}``
     - ``t_conj``
   * - ``Tensor``
     - ``⁺꙳``
     - ``t⁺꙳{…}``
     - ``{t^{\dagger *}}``
     - ``t_adj_conj``
   * - ``Variable``
     - ``꙳``
     - ``x꙳``
     - ``{{x}^{*}}``
     - ``x_conj``
   * - ``Power``
     - ``conjugated()`` flag, no mark
     - ``(x^(2))^*``
     - ``{{{x}^{2}}^{*}}``
     - 


A ``Variable``'s parity is spelled as a tensor's is, by the annotation letter alone (``z:E``, ``z:O``); its default,
``None``, is not written.

The deserializer splits the marks off a tensor or variable name and applies them through ``set_states()`` or, for a
variable, the free ``adjoint()``, so a mark whose normalization carries −1 becomes ``Product{−1, ·}``, as does a
conjugated ``Power`` whose base consumes the conjugation at −1; a repeated mark, a ``⁺`` on a variable name and any mark on
an operator name are ``SerializationError``\ s, and ``^*``/``^T`` are not grammar on tensor and variable names (``^*``
is the ``Power`` spelling). An ``mbpt::Operator`` carries the ``⁺`` in its own label, whose LaTeX prints the bare
label with a dagger, braced so that a rank superscript attaches to the group (``{{\hat{t}^{\dagger}}^{1}}``, or
``{\hat{f}^{\dagger}}`` where no rank is printed); the tensor form's amplitude prints as ``{t^{\dagger}}``.

The eval boundary
---------------------

``EvalExpr(Tensor)`` respells a leaf as the array a provider serves and records what maps that array to the value the
leaf denotes: a ``CanonTransform`` ``{phase, conj, braket_swap}``, applied on retrieval and excluded from the leaf's
own slot hash. ``decode_leaf_states`` is exhaustive over the two states in three cases:

- ``⁺``: ``t⁺{q;p}`` is ``conj t{p;q}``, so the array is the bare ``t`` -- the bundles are exchanged back and the
  state cleared, which costs no sign -- and the transform is ``{conj, braket_swap}``.
- ``꙳`` over a real basis: the elementwise conjugate of the same array with the slots in place, so the array is the
  bare ``t`` and the transform is ``{conj}`` over the identity layout.
- ``꙳`` over a complex basis: the matrix of another operator, an array of its own, so the state stays on the stored
  spelling and the transform is trivial.

``t⁺꙳`` over a complex basis composes the first case with the third: the array is ``t꙳``, the transform
``{conj, braket_swap}``. The decoded spelling is then block-canonicalized with ``fold_signed_braket`` off -- indices
are reordered within each bundle, the ``Symm`` bra/ket swap is the only exchange, and a leaf keeps its as-written
orientation -- and that sign composes into the same transform, which is applied once on the way out of the leaf fetch.
A leaf over a mixed basis, one real and one complex slot, is a complex-basis leaf (``base_field()`` is complex when
any slot is), so its ``꙳`` stays on the stored spelling and the leaf evaluator is asked for the array ``t꙳`` by that
name; over an all-real basis the same spelling is served from ``t`` through a ``{conj}`` transform.
A tensor-of-tensors leaf, one with proto indices, runs that same normalization and then, in addition, takes its slot
hash and a further phase from ``TensorNetwork::canonicalize_slots``. ``denoted_expr()`` inverts the decoding,
respelling the stored array as written. ``binarize(Tensor)`` is therefore a plain leaf in every case.

A transform hoists out of a product or a sum exactly when it is a pure conjugation (``hoistable``: ``conj`` without
``braket_swap``), because elementwise conjugation distributes over contraction and addition while a bra/ket exchange
respells the node's own result. A transform carrying an exchange salts the parent's hash instead, so the adjoint of a
contraction keeps a slot of its own. Only the real-basis arm of the decoder produces a pure conjugation: over a complex
basis the value conjugate is spelled ``t⁺{q;p}``, which decodes to ``{conj, braket_swap}``, and a kept ``꙳`` is an
array of its own with a trivial transform, so over complex orbitals no leaf transform hoists and ``(A·B)⁺`` is
recomputed rather than served from ``A·B``'s slot. Lifting that (hoisting on a uniform ``conj`` and treating the
exchange as a per-factor layout matter of the hoisting node) is open.

The leaf hash keys an array by bare label, slot layout, the states left on the stored spelling and an ``AntiSymm``
conjugation symmetry, not by the other traits. It is label-blind, so a flat Hermitian tensor's two orientations share
one slot and each node's annotations carry the wiring; a tensor-of-tensors leaf's hash is its canonical labeling,
which colours a ``Conjugate`` tensor's bundles apart, so the same Hermitian pair hashes apart there -- a missed cache
hit, never a wrong value.

Export and mbpt
-------------------

The exporters fold the marks into the label before any context rewrite (``fold_marks_into_label``, suffixes ``_adj``
then ``_conj``), so a marked tensor is an array of its own to every label-keyed map and backend match: ``g⁺`` is
exported as ``g_adj`` and is not remapped to a J/K integral; the index reordering bakes the suffixes into the rebuilt
label.

A conjugated ``Variable`` is spelled ``conj(x)`` by the generators that have a conjugation spelling for a scalar
(text, Julia, Python-einsum). ITF has none, so there the same folding names it: a conjugated ``x`` is the object
``x_conj[]`` wherever it appears -- declaration, load, value and drop alike. A variable's parity is no part of its
exported name, so one export that meets a label under two parities refuses it, as it refuses a folded name that two
objects would share.

``adjoint`` of an ``mbpt::Operator`` marks its label ``t⁺``, inverts its quantum-number action and regenerates its
tensor form as ``sequant::adjoint(tensor form)``, which is where an anti-Hermitian operator's −1 comes from.
``kconjugate`` likewise marks its label ``t꙳``, keeps the quantum-number action and regenerates the tensor form as
``sequant::kconjugate(tensor form)``; since the operator's coefficients are not in the tree until it is lowered, it
refuses while the default registry holds a complex-field basis rather than take them real. Separately, ``OpMaker``
given an already-marked name (an operator registered as ``v⁺``) strips the marks, builds the tensor with the slots it
computed and applies ``set_states()``, wrapping a −1 in a ``Product``. The
``spin`` and ``csv`` rebuild sites carry both states through ``with_slots()`` / ``set_states()``; a sign consumed by a
rebuild across a field change lands on the term's scalar. The ``df`` and ``thc`` rules build their factors from the
tensor's slots, so they factorize a marked tensor as the bare array (for ``⁺`` over the exchanged bundles) and
conjugate the factorization back (``mbpt::detail::factorize_conjugated``); what the conjugation does to a factor is
decided by the factor's own traits, so the Hermitian DF factors exchange their bundles where the THC factors take the
state.

What a user meets
---------------------

- ``t꙳`` on a default-parity tensor is ``t``; declare ``ConjugationParity::None`` to keep it. A marked tensor is an
  array of its own to the exporters, named ``t_adj`` / ``t_conj``; at evaluation its states decode into the retrieval
  transform as described above.
- ``z꙳`` on a default-parity variable is kept, the reverse of a tensor's default; declare ``ConjugationParity::Even``
  or ``Odd`` on a real or an imaginary scalar to have its conjugate reduced to ``z`` or ``−z``.
- ``simplify()`` folds a conjugate pair of scalar-valued summands into ``2 Re[...]`` / ``2i Im[...]`` only when the
  context's ``CanonicalizeOptions::fold_conjugate_pairs`` is ``Yes``; by default the pair is left standing, since spin
  tracing and export accept no ``Re``/``Im`` node.
- Over real orbitals ``adjoint`` and ``conjugate`` spell a star with the slots in place; over complex orbitals, ``t⁺``
  with bra and ket exchanged.
- The canonicalizer keeps the orientation of a Hermitian (``Conjugate``) tensor: ``t{i;a}`` and ``t{a;i}`` are two
  values whose sum folds through ``fold_conjugate_pairs``, not by spelling.
