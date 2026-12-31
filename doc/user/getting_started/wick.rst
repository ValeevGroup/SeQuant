Wick's Theorem
---------------

To get started let's use SeQuant to apply `Wick's theorem <https://en.wikipedia.org/wiki/Wick's_theorem>`_ to a simple product of elementary
(`creation and annihilation <https://en.wikipedia.org/wiki/Creation_and_annihilation_operators>`_) fermionic operators:

.. math::
   a_{p_3} a_{p_4} a^\dagger_{p_1} a^\dagger_{p_2}.

This is achieved by the following SeQuant program:

.. literalinclude:: /examples/user/getting_started/wick.cpp
   :language: cpp
   :start-after: start-snippet-1
   :end-before: end-snippet-1
   :dedent: 2

.. hint::
   All *core* user-facing SeQuant code lives in C++ namespace :code:`sequant`, and the shown code assumes this namespace has been imported via
   :code:`using namespace sequant`.

Running this program should produce a LaTeX expression for this formula:

.. math::
   {{a_ {{p_3}}}{a_ {{p_4}}}{a^{{p_1}}}{a^{{p_2}}}}
   = \bigl( - {{a^{{p_1}{p_2}}_ {{p_3}{p_4}}}} - {{s^{{p_1}}_ {{p_3}}}{s^{{p_2}}_ {{p_4}}}} + {{s^{{p_1}}_ {{p_3}}}{a^{{p_2}}_ {{p_4}}}}
     - {{s^{{p_1}}_ {{p_4}}}{a^{{p_2}}_ {{p_3}}}} + {{s^{{p_2}}_ {{p_3}}}{s^{{p_1}}_ {{p_4}}}} - {{s^{{p_2}}_ {{p_3}}}{a^{{p_1}}_ {{p_4}}}}
     + {{s^{{p_2}}_ {{p_4}}}{a^{{p_1}}_ {{p_3}}}}\bigr)

Wick's theorem reduces this to a sum of terms in which the elementary operators have been reordered so that every creation operator sits to the
left of every annihilation operator — the `normal order <https://en.wikipedia.org/wiki/Normal_order>`_, or *normal-ordered* form — plus terms in
which some operator pairs have been contracted into overlaps instead. Normal-ordered operators are useful because their vacuum expectation value
vanishes trivially, which is why SeQuant expresses Wick's-theorem output in terms of them. The following tensor notation is used to denote
elementary and composite *normal-ordered* (or, shortly, *normal*) operators:

.. math::
   a^p \equiv a_p^\dagger

.. math::
   a^{p_1 p_2 \dots p_c}_ {q_1 q_2 \dots q_a} \equiv a_ {p_1}^\dagger  a_ {p_2}^\dagger \dots a_ {p_c}^\dagger a_ {q_a} \dots a_ {q_2} a_ {q_1}


:math:`s^p_q \equiv \langle q | p \rangle` denotes inner products ("overlaps") of 1-particle states. Wick's theorem can of course be applied directly
to products of normal composite operators, e.g,

.. literalinclude:: /examples/user/getting_started/wick.cpp
   :language: cpp
   :start-after: start-snippet-2
   :end-before: end-snippet-2
   :dedent: 2

produces

.. math::
   {{a^{{p_1}{p_2}}_ {{p_3}{p_4}}}{a^{␣\,{p_5}}_ {{p_6}{p_7}}}}
   = \bigl({a^{␣\,{p_1}{p_2}{p_5}}_ {{p_3}{p_4}{p_6}{p_7}}} - {{s^{{p_5}}_ {{p_4}}}{a^{␣\,{p_1}{p_2}}_ {{p_3}{p_6}{p_7}}}}
     + {{s^{{p_5}}_ {{p_3}}}{a^{␣\,{p_1}{p_2}}_ {{p_4}{p_6}{p_7}}}}\bigr)

A number-nonconserving operator has an unequal number of upper (creation) and lower (annihilation) indices; :math:`␣` marks the resulting empty
"slots" that would otherwise misalign the tensor's rows.

Same algebra can be performed for `bosons <https://en.wikipedia.org/wiki/Boson>`_:

.. literalinclude:: /examples/user/getting_started/wick.cpp
   :language: cpp
   :start-after: start-snippet-3
   :end-before: end-snippet-3
   :dedent: 2

.. math::
   {{b^{{p_1}{p_2}}_ {{p_3}{p_4}}}{b^{{p_5}{p_6}}_ {␣\,{p_7}}}}
   = \bigl( {b^{{p_5}{p_1}{p_2}{p_6}}_ {␣\,{p_3}{p_4}{p_7}}} + {{s^{{p_6}}_ {{p_3}}}{b^{{p_5}{p_2}{p_1}}_{␣\,{p_4}{p_7}}}}
     + {{s^{{p_5}}_{{p_3}}}{b^{{p_1}{p_2}{p_6}}_{␣\,{p_4}{p_7}}}}
     + {{s^{{p_6}}_{{p_4}}}{b^{{p_5}{p_1}{p_2}}_{␣\,{p_3}{p_7}}}} + {{s^{{p_5}}_{{p_4}}}{b^{{p_2}{p_1}{p_6}}_{␣\,{p_3}{p_7}}}}
     + {{s^{{p_5}}_{{p_3}}}{s^{{p_6}}_{{p_4}}}{b^{{p_1}{p_2}}_{␣\,{p_7}}}}
     + {{s^{{p_6}}_{{p_3}}}{s^{{p_5}}_{{p_4}}}{b^{{p_2}{p_1}}_{␣\,{p_7}}}} \bigr)

where :math:`b` denotes normal bosonic operators constructed analogously with the normal fermionic operators :math:`a`.

An expression with operators of both kinds is handled by ``WickTheorem<Statistics::Arbitrary>``, which contracts the fermionic and the
bosonic operators, each relative to the vacuum of the :class:`sequant::Context` for its statistics.

Extended Wick's theorem
~~~~~~~~~~~~~~~~~~~~~~~~~~

With ``Vacuum::MultiProduct`` the reference is a general (e.g. multiconfigurational) state that commutes with the number operator,
and operators, which need not conserve particle number, are normal-ordered relative to it (*generalized normal order*). The same
``WickTheorem`` then evaluates products of such operators into one-body densities :math:`\gamma`, one-body hole densities
:math:`\eta` and density cumulants :math:`\kappa_k` over the active (partially occupied) orbitals; ``max_cumulant_rank`` bounds the
rank of the cumulants and ``eta_as_delta_minus_gamma`` spells :math:`\eta` as :math:`\delta - \gamma`:

.. literalinclude:: /examples/user/getting_started/extended_wick.cpp
   :language: cpp
   :start-after: start-snippet-1
   :end-before: end-snippet-1
   :dedent: 2

This prints the reference expectation value

.. math::
   \bar{\kappa}^{u_1 u_3}_{u_2 u_4} + \gamma^{u_1}_{u_4} \eta^{u_3}_{u_2}

followed by the generalized-normal-ordered form of the product, in which :math:`\tilde{a}` denotes operators normal-ordered relative
to the reference:

.. math::
   \tilde{a}^{u_1 u_3}_{u_2 u_4} - \gamma^{u_1}_{u_4} \tilde{a}^{u_3}_{u_2} + \eta^{u_3}_{u_2} \tilde{a}^{u_1}_{u_4}
   + \bar{\kappa}^{u_1 u_3}_{u_2 u_4} + \gamma^{u_1}_{u_4} \eta^{u_3}_{u_2}

The labels ``γ``, ``η`` and ``κ`` are reserved: build such tensors with the factories in ``SeQuant/core/density.hpp`` (or
parse them, e.g. ``γ{u_1;u_2}``), which give them their fixed symmetries. Note that parsing reads the context in effect: a
parsed ``ã`` takes its vacuum, and a parsed density takes the bra-ket symmetry its field implies, so parse an expression under
the context it is meant for.
