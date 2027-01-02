Operator Interface for Symbolic Many-Body Algebra
=================================================

Motivation
----------

The :class:`mbpt::Operator <sequant::mbpt::Operator>` class represents an abstract `Fock-space <https://en.wikipedia.org/wiki/Fock_space>`_ many-body operator, such as the Hamiltonian operator, that can be used within SeQuant expressions.
We already saw :doc:`earlier </user/getting_started/operators>` that
the lower-level *tensor* representation of such operators involves specific index labels which makes tensor
representation inconvenient when multiple instances of the same operator occur.
For example, consider a general 1-body operator

.. math::
    \hat{o}_1 \equiv o^{p_1}_{p_2} a_{p_2}^{p_1}.

The abstract representation :math:`\hat{o}_1` is convenient for efficient algebraic manipulations such as expansion and simplication:

.. math::
    \left(1 + \hat{o}_1\right)^2 = 1 + \hat{o}_1 + \hat{o}_1 + \hat{o}_1^2 = 1 + 2 \hat{o}_1 + \hat{o}_1^2

The tensor form is less convenient for such manipulations for 2 reasons:

- lowering multiple instances of :math:`\hat{o}_1` such as in its square :math:`\hat{o}_1^2 \equiv \hat{o}_1 \hat{o}_1` to the tensor form is context-sensitive since one must avoid index reuse:

  .. math::
      \hat{o}_1^2 = o^{p_1}_ {p_2} a_{p_2}^{p_1} o^{p_3}_{p_4} a_{p_4}^{p_3}
- operating on tensor forms of many-body operators involves frequent use of canonicalization, such as to be able to simplify :math:`\hat{o}_1 + \hat{o}_1` in the following tensor form

  .. math::
      \hat{o}_1 + \hat{o}_1 = o^{p_1}_ {p_2} a_{p_2}^{p_1} + o^{p_3}_{p_4} a_{p_4}^{p_3}

  to

  .. math::
      2 \hat{o}_1 = 2 o^{p_1}_ {p_2} a_{p_2}^{p_1}

  requires canonicalization of each term before attempting simplification. In the abstract form simplifying :math:`\hat{o}_1 + \hat{o}_1` to :math:`2 \hat{o}_1` is as simple as if :math:`\hat{o}_1` were a scalar.

To be useful for more than just algebraic simplification the abstract operator form
must include enough detail to determine what products of such operators do to quantum numbers (e.g., occupation numbers)
of a Fock-space state. Each ``mbpt::Operator`` thus denotes its effect on the quantum numbers. This allows efficient evaluation of
vacuum averages of products of ``mbpt::Operator`` objects by identifying
only the non-zero contributions.

``mbpt::Operator`` Anatomy
--------------------------

``mbpt::Operator`` is constructed from 3 callables (e.g., lambdas):

- ``void -> std::wstring_view``: returns the operator label such as "t" or "λ"
- ``void -> ExptPtr``: returns the tensor form of the operator, and
- ``QuantumNumberChange<>& -> void``: encodes the action on the given input state by mutating its quantum numbers given as the argument to the lambda.

The quantum numbers of a state and their changes are represented by the same class, :class:`mbpt::QuantumNumberChange <sequant::mbpt::QuantumNumberChange>`.
For the Fock-space states the quantum numbers are the number of creators/annihilators. In general context the number of creators/annihilators
must be tracked separately for multiple ``IndexSpaces`` (e.g., for each hole and particle states in the particle-hole context). To support
general operators which can create a variable number of particles and holes the numbers of creators/annihilators must be encoded
by *intervals*. For example, if space :math:`\{p\}` is a union of hole (fully occupied in the vacuum) space :math:`\{i\}`
and particle (fully empty in the vacuum) space :math:`\{a\}` operator :math:`\hat{o}_1` includes 4 components,

.. math::
    o^{p_1}_{p_2} a_{p_2}^{p_1} = o^{i_1}_{i_2} a_{i_2}^{i_1} + o^{i_1}_{a_2} a_{a_2}^{i_1} + o^{a_1}_{i_2} a_{i_2}^{a_1} + o^{a_1}_{a_2} a_{a_2}^{a_1},

each of which has 1 (particle or hole) creator and 1 (particle or hole) annihilator.
The net effect of this operator on a Fock-space state is to leave its number of hole/particle
creators/annihilators unchanged or increased by 1. E.g., its effect on a state with :math:`n`
particle creators is produce a state with :math:`[n,n+1]` particle creators; similarly,
action on a state with :math:`[n,m]` hole annihilators (:math:`n \leq m`) will produce a state with :math:`[n,m+1]` hole annihilators.

Finally, for a product of ``mbpt::Operator`` it is possible to determine its effect on the quantum numbers of the input state using simple rules based on `Wick's theorem <https://en.wikipedia.org/wiki/Wick's_theorem>`_.
This enables SeQuant to **screen out expressions that would yield zero**, before applying Wick's theorem without much computational overhead.
This logic can also be used to **check if two operators commute with each other**, which is crucial for reducing the expression to its compact canonical form.

The use of interval arithmetic for quantum number changes allows to treat operators in their natural compact form as long as possible. E.g., :math:`\hat{o}_1` can be kept as a single term :math:`o^{p_1}_{p_2} a_{p_2}^{p_1}` rather than having to decompose
it into individual contributions, each with definite effect on quantum numbers. This is especially useful when the number of index spaces increases.

.. seealso::
    - Although the user can construct ``mbpt::Operator`` directly, SeQuant predefines factories for many commonly-used operators. For example, functions :class:`H_ <sequant::mbpt::op::H_>`, :class:`T_ <sequant::mbpt::op::T_>`, :class:`Λ_ <sequant::mbpt::op::Λ_>`, :class:`R_ <sequant::mbpt::op::R_>`, and :class:`L_ <sequant::mbpt::op::L_>`  in the ``mbpt::op`` namespace all return instances of ``Operator`` (or expressions built from them), each representing a specific type of many-body operator (Hamiltonian, excitation, deexcitation, etc).
    - There are convenient helper functions available in ``sequant::mbpt`` namespace for constructing different types of ``QuantumNumberChange`` objects. For example, see ``sequant::mbpt::excitation_type_qns``.

Adjoint and conjugation
-----------------------

:func:`adjoint() <sequant::adjoint>` returns the adjoint of an ``mbpt::Operator``, or of any expression built from operators:
the operator's label gains a trailing ``⁺`` (``t`` becomes ``t⁺``, whose LaTeX form prints the bare label with a dagger, braced so that a rank superscript attaches to the group: ``{{\hat{t}^{\dagger}}^{1}}``, or ``{\hat{f}^{\dagger}}`` where no rank is printed), its action on
the quantum numbers is inverted, and its tensor form is the adjoint of the original's. In that tensor form the amplitude of a
non-Hermitian operator is the adjointed tensor ``t⁺`` over complex orbitals; over real orbitals the same value is spelled ``t꙳`` with the
slots in place. The integral of a Hermitian operator such as the Hamiltonian stays the same tensor with bra and ket exchanged.
:func:`conjugate() <sequant::conjugate>` is the complex conjugate of a scalar or of a c-number expression (constants, variables,
tensor expressions); an operator has no value to conjugate, so on operator-valued expressions it throws.

The marks these operations leave in the output:

.. table::
   :widths: auto

   ==============  ===================================================================================================  ===============  ===========================
   Mark            Meaning                                                                                              Serialized       LaTeX
   ==============  ===================================================================================================  ===============  ===========================
   ``t⁺``          the adjoint of ``t``: ``t⁺{q;p}`` is the complex conjugate of ``t{p;q}``                              ``t⁺{q;p}``      :math:`t^{\dagger}`
   ``t꙳``          the conjugated operator ``t``, slots in place; over real orbitals, the complex-conjugated array       ``t꙳{p;q}``      :math:`t^{*}`
   ``x꙳``          the complex conjugate of the variable ``x``                                                           ``x꙳``           :math:`x^{*}`
   ``(x^(2))^*``   the complex conjugate of a power (a ``conjugated()`` flag spelled ``^*``, no mark)                   ``(x^(2))^*``    :math:`{{x}^{2}}^{*}`
   ==============  ===================================================================================================  ===============  ===========================

A mark is part of the tensor's name: ``t``, ``t⁺`` and ``t꙳`` are three different arrays, and code generators name them
``t``, ``t_adj`` and ``t_conj``. A mark that a tensor's declared symmetry makes redundant is not kept: ``t⁺`` of a Hermitian ``t`` is
``t`` (with bra and ket exchanged), and ``t꙳`` of a tensor with the default conjugation parity is ``t``; declare
``ConjugationParity::None`` on a tensor whose conjugate is a distinct array. A variable is the other way round: it is complex
unless declared otherwise, so ``x꙳`` is kept, and a variable constructed with ``ConjugationParity::Even`` (a real scalar) or ``Odd``
(an imaginary one) has its conjugate reduced to ``x`` or ``−x``.
The model behind these marks -- the two states, their normalization against the traits, and how the eval boundary and the
exporters treat them -- is described for contributors in :doc:`/developer/conjugation`.

Operator Registry
-----------------

The :class:`mbpt::OpRegistry <sequant::mbpt::OpRegistry>` maintains a mapping from operator labels to their operator classes. In this section we describe how to use and extend the operator registry.

Each operator must be registered with one of three classes:

- :cpp:enumerator:`OpClass::Ex <sequant::mbpt::OpClass::Ex>`: Excitation operators (e.g., cluster excitation operator)
- :cpp:enumerator:`OpClass::Deex <sequant::mbpt::OpClass::Deex>`: De-excitation operators (e.g., cluster de-excitation operator)
- :cpp:enumerator:`OpClass::Gen <sequant::mbpt::OpClass::Gen>`: General operators (e.g., Hamiltonian-like operators)

.. note:: Some operator labels are reserved for SeQuant's internal MBPT and core functionalities and cannot be registered. See ``SeQuant/core/reserved.hpp`` for more details.

SeQuant provides two predefined registries:

- :func:`make_minimal_registry() <sequant::mbpt::make_minimal_registry>`: Contains only a minimal set of operators
- :func:`make_legacy_registry() <sequant::mbpt::make_legacy_registry>`: A backward-compatible registry that includes all operators used in legacy MBPT module.


Custom operators can be registered to extend SeQuant's vocabulary. Once registered, operators can be used with both :class:`OpMaker <sequant::mbpt::OpMaker>` and :class:`mbpt::Operator <sequant::mbpt::Operator>`:

.. literalinclude:: /examples/user/operator.cpp
   :language: cpp
   :start-after: start-snippet-5
   :end-before: end-snippet-5
   :dedent: 2

A registered (de)excitation operator can also be granted a basis instance per leg space with
:func:`grant_basis() <sequant::mbpt::OpRegistry::grant_basis>`, which :class:`OpMaker <sequant::mbpt::OpMaker>` then gives
its legs in that space (see :doc:`context`); :func:`basis_grant() <sequant::mbpt::OpRegistry::basis_grant>` looks a grant
up. General operators cannot be granted one.

The registry is stored in the :class:`mbpt::Context <sequant::mbpt::Context>`. See the unit test cases for further manipulations with :class:`mbpt::Context <sequant::mbpt::Context>` and :class:`mbpt::OpRegistry <sequant::mbpt::OpRegistry>`.

Normalization conventions
---------------------------

:class:`sequant::mbpt::NormalizationConvention` in the MBPT context controls prefactors of coefficient-summed operators.
For an operator with :math:`c` creators and :math:`a` annihilators, let :math:`m=c!a!` in a spin-orbital basis;
in a spin-free basis, :math:`c=a` and :math:`m=c!`.

- ``Default`` gives coefficient-summed operators the prefactor :math:`1/m`, while projectors ``A``, ``S``, and ``P`` have no
  additional prefactor.
- ``Symmetric`` gives (de)excitation operators (:cpp:enumerator:`OpClass::Ex <sequant::mbpt::OpClass::Ex>` and
  :cpp:enumerator:`OpClass::Deex <sequant::mbpt::OpClass::Deex>`), whose coefficients are the amplitudes being solved for,
  and projectors the prefactor :math:`1/\sqrt{m}`. General operators
  (:cpp:enumerator:`OpClass::Gen <sequant::mbpt::OpClass::Gen>`), such as the Hamiltonian, perturbations, and F12 geminals,
  have supplied coefficients and retain :math:`1/m`.

The prefactor follows from the operator's :class:`sequant::mbpt::OpClass`, so register a custom operator whose coefficients
are solved for as ``Ex`` or ``Deex``. Projectors are recognized by the reserved labels ``reserved::antisymm_label()``
(``Â``) and ``reserved::symm_label()`` (``Ŝ``): only operators with these labels receive the projector prefactor, and any
other operator is normalized by its class. The replacement operator ``ã`` has explicit free indices and no summed
coefficient tensor, so it carries no factorial prefactor.

Normalization is selected when tensor forms are generated; abstract operator identity is independent of the convention.
Keep a scoped convention active through lowering to tensor form. See :doc:`context` for a compiled example of a scoped
convention.

.. _mbpt-lst:

Lie Similarity Transformation
-----------------------------

.. code-block:: cpp

   ExprPtr lst(ExprPtr A, ExprPtr B, size_t r, LSTOptions options = {});

Returns Lie similarity transformation, :math:`\bar{A} = e^{-\hat{B}} \hat{A} e^{\hat{B}}`, as a series of nested `commutators <https://en.wikipedia.org/wiki/Commutator>`_, :math:`[\hat{A},\hat{B}]`, :math:`[[\hat{A},\hat{B}],\hat{B}]`, etc., up to order ``r``.

The method ``lst`` is declared in ``<SeQuant/domain/mbpt/utils.hpp>``. The :class:`CC <sequant::mbpt::CC>` class uses it to construct the similarity-transformed Hamiltonian, but it is a standalone utility and can be used on any expression built from ``mbpt::Operator``.

The behavior of ``lst`` is controlled by :class:`LSTOptions <sequant::mbpt::LSTOptions>`:

.. code-block:: cpp

   struct LSTOptions {
     SEQUANT_DESIGNATED_INIT_ONLY;  // see below
     bool unitary = false;
     bool use_connected_form = false;
     bool skip_clone = false;
   };

``LSTOptions`` must be written with `C++20 designated initializers
<https://en.cppreference.com/w/cpp/language/aggregate_initialization.html#Designated_initializers>`_ --
``LSTOptions{.unitary = true}``, or ``{}`` for all defaults. Positional
initialization, ``LSTOptions{true, false}``, is rejected at compile time by the
``SEQUANT_DESIGNATED_INIT_ONLY`` member. This is deliberate: fields have been
reordered and repurposed before (``use_connected_form`` took the position of
the older ``use_commutators`` and inverted its meaning), and a positional call
site would have kept compiling with its meaning silently changed. Naming the
fields makes any such change a compile error instead.

- ``unitary``: if true, :math:`\hat{B}` is replaced by :math:`\hat{B} - \hat{B}^\dagger`, i.e. the method returns :math:`e^{-(\hat{B} - \hat{B}^\dagger)} \hat{A} e^{\hat{B} - \hat{B}^\dagger}`. Use this for unitary ansätze.

- ``use_connected_form``: selects how each commutator is written, see below.

- ``skip_clone``: if true, ``A`` is transformed in place instead of being cloned first. Set it only if nothing else holds a reference to ``A``.

Commutators or connected products
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Each commutator can be written in two ways, and ``use_connected_form`` selects between them:

- ``false`` (the default) writes it explicitly, :math:`[\hat{A},\hat{B}] = \hat{A}\hat{B} - \hat{B}\hat{A}`.

- ``true`` writes it as a connected product, :math:`(\hat{A}\hat{B})_c`. This gives fewer terms, but only reproduces the commutator once the same operators are connected downstream when taking the expectation value, using ``OpConnections``.

The connectivity discussion below assumes the reference is the Wick vacuum. Otherwise use explicit commutators: the
reference average of :math:`\hat{B}\hat{A}` need not vanish, so the connected product need not reproduce the commutator
under any connectivity. Unless the vacuum is ``Vacuum::MultiProduct``, ``ref_av`` then also rejects connectivity lists
(see `Vacuum averaging and final expression`_), even when assertions are disabled.

Both forms give the same equations, given the right connectivity. They differ in *where* the disconnected terms are removed: the commutator removes them algebraically, the connected product relies on the connectivity you supply to ``vac_av``/``ref_av``.

Both the operator-level and tensor-level ``vac_av``/``ref_av`` overloads default to empty connectivity constraints.
Omitting the options argument is equivalent to passing ``{}``. To use the connected-product form, supply the required
connections explicitly through ``EVOptions::connect``. ``default_op_connections()`` provides conventional CC connections
between the Hamiltonian (``h``, ``f``, ``f̃``, ``g``) and the cluster operator ``t``. Pairing ``use_connected_form = true`` with
empty connectivity keeps disconnected terms that the commutator would have cancelled, so the result is wrong.

The same trade-off shows up in :func:`CC::hbar() <sequant::mbpt::CC::hbar>`, which returns the connected form for a non-unitary ansatz when the reference is the Wick vacuum; see :ref:`cc-hbar-connectivity`.

Examples
--------

Let's look at some examples using the following SeQuant context:

.. literalinclude:: /examples/user/operator.cpp
   :language: cpp
   :start-after: start-snippet-0
   :end-before: end-snippet-0
   :dedent: 2

Constructing an ``Operator``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. literalinclude:: /examples/user/operator.cpp
   :language: cpp
   :start-after: start-snippet-1
   :end-before: end-snippet-1
   :dedent: 2

The components of the ``Operator`` can be accessed as follows:

.. literalinclude:: /examples/user/operator.cpp
   :language: cpp
   :start-after: start-snippet-2
   :end-before: end-snippet-2
   :dedent: 2

Expression construction and screening
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. literalinclude:: /examples/user/operator.cpp
   :language: cpp
   :start-after: start-snippet-3
   :end-before: end-snippet-3
   :dedent: 2

Vacuum averaging and final expression
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The ``sequant::mbpt::op::vac_av`` function can be used to compute the vacuum average of an operator level expression.
If reference state differs from the Wick vacuum ``sequant::mbpt::op::ref_av`` function should be used instead to
compute the reference average.
In this case partial contractions leave residual operators that become RDMs after Wick's theorem has run, and both
overloads of ``ref_av`` require empty ``connect`` and ``do_not_connect`` lists: an RDM of rank above one contains both
connected and disconnected contributions, so whether the operators feeding it are connected is not a property of a term.
An RDM index is external if it belongs to the context's named indices (``CanonicalizeOptions::named_indices``) or,
when no named indices are set, if it occurs in a single bra or ket slot of its term. An index in a single bra or ket
slot cannot be summed over, so when named indices are set they must include every such index of a term that contains
an RDM; ``ref_av`` fails otherwise. A dummy RDM index is summed over the active space and is relabeled into it; an
external one keeps its label, and if its space extends beyond the active space the RDM takes an active-space index tied
to the external one by a Kronecker delta. The active-space index is in the basis instance of the index
it replaces, and has its protoindices. An index in a named basis that has no registered part in the active space (an AO index) is
instead projected on the active space's own basis: dummy or not, it keeps its label outside the RDM, and its overlap with the
active-space index ties the two; ``ref_av`` fails if such an index is in both the bra and the ket of the RDM, which would take two
projections. A term with an RDM index whose space does not overlap the active space, one lying entirely in the
vacuum-occupied space or entirely outside the reference-occupied space, vanishes, as does a term whose residual operator
does not conserve the number of particles. Relative to ``Vacuum::Physical``, which occupies no states whether or not the
registry declares a vacuum-occupied space, the reference-occupied space takes the place of the active space.
``vac_av`` always computes full contractions and honors these options, but it computes the Wick vacuum average, which
may differ from the reference average. Under ``Vacuum::MultiProduct`` (see below) ``ref_av`` takes full contractions and
honors the lists too.

Two operators are connected in a term if a factor that Wick's theorem produces carries indices of both: a contraction
or, under ``Vacuum::MultiProduct``, also a density or a cumulant. Operator-level connection pairs use labels and apply
to every matching pair with the first operator to the left of the second. Tensor-level pairs use zero-based
positions among the fermionic normal operators of a term. Both conventions apply to ``connect`` and ``do_not_connect`` in
:class:`EVOptions <sequant::mbpt::op::EVOptions>`.

Both fermions genuine (``Vacuum::Physical``), single-determinant (``Vacuum::SingleProduct``), and multiconfigurational (``Vacuum::MultiProduct``)
states can be used as the vacuum state; for bosons only the genuine vacuum is currently supported. Bosonic operators are contracted
relative to the vacuum of the :class:`sequant::Context` for ``Statistics::BoseEinstein``, so if the fermionic vacuum is not the genuine
one that context must be set separately. That vacuum is the bosonic reference, so ``ref_av`` always takes full contractions of the
bosonic operators.
When the vacuum is ``Vacuum::MultiProduct``,
``ref_av`` (and ``vac_av``) apply the extended Wick theorem instead, as :class:`sequant::WickTheorem` does under that vacuum; the operators
are then normal-ordered relative to the reference itself (generalized normal order), and the result is expressed in densities and density cumulants.

.. literalinclude:: /examples/user/operator.cpp
   :language: cpp
   :start-after: start-snippet-4
   :end-before: end-snippet-4
   :dedent: 2

.. note:: ``op::P`` is a projection operator which can be used to construct an excited bra or ket manifold based on the input.
