Wick's Theorem
=================

:doc:`The getting-started page </user/getting_started/wick>` covers *using* :class:`sequant::WickTheorem` — building operator products and
reading its normal-ordered/overlap output. This page covers its configuration surface and the contraction algorithm behind it, for anyone
extending or debugging that algorithm.

Configuration
----------------

:class:`sequant::WickTheorem` is built from a :class:`sequant::NormalOperatorSequence` or a general :class:`sequant::Expr`; either way
an index that appears in at most one slot of the input (once, or only as a protoindex) is external, as are its protoindices, and any
other index is a dummy, unless the ``Context`` names the external indices (see :ref:`context-canonicalization-options`). It is then tuned via a handful of fluent setters before calling ``compute()``:

- ``full_contractions(bool)`` (default ``true``): full contractions only, versus all contractions including partial ones.
- ``use_topology(bool)`` (default ``true``): when the input is an ``Expr``, treats the ``Op``\ s within a bra or ket of a
  ``NormalOperator`` that can be swapped as a symmetry of the input (see :ref:`below <wick-topology>`), and ``NormalOperator`` objects
  attached to the same tensor label, as topologically equivalent, so that contractions related by this equivalence are not separately
  enumerated.
- ``set_nop_connections()`` / ``set_nop_avoided_connections()``: force, or forbid, contraction between specific pairs of normal-operator
  ordinals. Under a ``Vacuum::MultiProduct`` vacuum a required connection is enforced after cumulant expansion rather than during
  the contraction recursion, since a cumulant connects operators that no pair does; an avoided pair is still rejected the moment a
  contraction between it is attempted (see :ref:`below <wick-extended>`).
- ``set_nop_partitions()`` / ``set_op_partitions()`` / ``make_default_op_partitions()``: declare explicit equivalence groups of normal
  operators, or of individual ``Op``\ s, so that contractions related by permuting within a group are counted once with a combinatorial
  degeneracy factor rather than enumerated redundantly — the general form of what ``use_topology()`` infers automatically.

``compute(count_only, skip_input_canonicalization)`` then applies the theorem and returns a ``Constant``, ``Product``, or ``Sum``. It is
**not reentrant, but is optionally threaded internally** (a ``Sum`` input has its summands processed concurrently, one ``WickTheorem``
instance per summand, merged into a shared accumulator under a mutex — see below); it throws if the input's vacuum does not match the
current :class:`sequant::Context`'s.

The contraction algorithm
------------------------------

``compute()`` (``SeQuant/core/wick.impl.hpp``) expands a general expression input into normal-operator-sequence form and fully
canonicalizes it, unless ``skip_input_canonicalization`` is set; for a ``Sum`` it then recurses per summand in parallel before merging
results. Canonicalization leaves an expression it already canonicalized alone (see :doc:`tnc`), so an input the caller has simplified
costs nothing to canonicalize again; a Product the caller has not simplified is canonicalized topologically, which is slower than the
rapid canonicalization it used to get. After canonicalizing the input, ``compute()`` scopes a context that registers null canonicalizers
for normal operators; a mark recorded outside that context is not valid within it, and is valid again once ``compute()`` returns. The
actual enumeration happens in ``compute_nontensor_wick``/``recursive_nontensor_wick``: it walks pairs of ``Op`` s across the flattened operator
sequence, left to right.
Under ``full_contractions_`` (the default) it only ever extends a contraction starting from the leftmost still-free operator — the
standard recursive formulation of full-contraction enumeration; with it disabled, all pairs are considered.

Because canonicalizing the produced normal operators would undo their normalization, a top-level ``compute()`` installs, after
canonicalizing its input, a scoped :class:`sequant::Context` in which the normal-operator labels map to ``NullTensorCanonicalizer``
for every statistics; a canonicalizer registered by the user for those labels is shadowed for the duration, not removed. The parallel
workers of the per-summand ``WickTheorem`` instances see that scope.

A candidate pair ``(left, right)`` contracts (``can_contract``) iff ``left`` is a quasiparticle annihilator, ``right`` is a quasiparticle
creator, and their quasiparticle spaces intersect (``is_qpannihilator``/``is_qpcreator``/``IndexBasisRegistry::intersection``, from
``SeQuant/core/op.hpp``); under ``Vacuum::MultiProduct`` their actions must also differ (see :ref:`below <wick-extended>`). The
contraction *value* (``contract``) depends on whether those quasiparticle spaces are pure hole/particle subspaces or not:

- both pure: the contraction is the overlap :math:`s(L,R)`;
- neither pure: :math:`\delta(L,l)\, s(l,r)\, \delta(R,r)`;
- only the left space pure: :math:`s(L,r)\, \delta(R,r)`;
- only the right space pure: :math:`\delta(L,l)\, s(l,R)`,

where :math:`l = L \cap H` and :math:`r = R \cap P` (:math:`H`/:math:`P` the hole/particle subspaces), materialized via temporary indices
from ``Index::make_tmp_index`` when a space needs projecting; such a projection is in the basis instance of the index it projects
(a subset of a basis is still that basis), so with legs in two instances the overlap between the projections is one between the
instances. Its metric is that of the subspace instance as registered, which need not be that of the leg's (see
:doc:`../user/getting_started/index_spaces`). A named instance whose part in the subspace is not registered has no part there (the
AO basis has none in the occupied space), so its leg :math:`\mu` is instead projected on the subspace's own, orthonormal, basis,
:math:`\langle \mu | \sum_m | m \rangle \langle m | = s(\mu, m) \langle m |`: the :math:`\delta` that ties the leg to its
projection becomes an overlap, which reduction leaves standing. The middle factor :math:`s` comes from ``WickTheorem::contraction_value``: the overlap between its indices, which is a
Kronecker delta if both are in one basis instance and either its metric is unit or one operator is covariant and the other contravariant
(:func:`sequant::make_identity`; the slots of the factor have the variances of the operators, see :doc:`../user/guide/tensors`), except under
``Vacuum::MultiProduct`` (see :ref:`below <wick-extended>`). An operator without a variance whose index has no basis instance takes, in
a contraction, the variance opposite to its partner's (``WickTheorem::deduced_variance``), so that the reduction below can treat the
factor as an identity; under ``Vacuum::MultiProduct`` only in the part of a
contraction outside the active space, which the extended theorem handles (see :doc:`../user/guide/tensors`). This pins the index to
the basis of the partner within one term. An index in a slot of an (anti)symmetrizer is the same index of the result in every term,
but only the terms in which its operator meets one with a basis pin it, so ``WickTheorem::compute`` finishes by giving such indices
one basis per space in all terms (:func:`sequant::pin_symmetrizer_bases`); given an operator sequence it has no tensors to do this for,
and the caller who multiplies them in calls that function, as does one who adds the results of several theorems. An index without a basis instance may yet be narrowed to one by a delta
of the input, so whether its overlap is an identity is left to the reduction below. For fermionic statistics, each contraction
additionally picks up a sign of :math:`-1` for every operator that sat strictly between ``left`` and ``right`` at the time of
contraction — the usual anticommutation rule.

.. _wick-topology:

Topological pruning and degeneracy
---------------------------------------

When ``use_topology_`` is set, ``is_topologically_unique()`` restricts contraction attempts within a partition group (from
``use_topology()``'s automatic grouping, or an explicit ``set_op_partitions()``/``set_nop_partitions()``) to the group's first free
member, skipping contractions that would only reproduce one already tried by symmetry. The automatic grouping puts two ``Op``\ s
in one partition only if swapping them alone — their index vertices together with the tensor slots these occupy, every other
vertex of the tensor network graph fixed — is an automorphism; an automorphism that also moves other indices, tensors or operators
does not make the ``Op``\ s independently interchangeable. The corresponding combinatorial weight —
equivalent to a multinomial coefficient over how many operators from each partition have already been paired off — is recovered by
``op_permutational_degeneracy()``, so the pruned enumeration and the exhaustive one agree on the final coefficient. They also agree for
an input that vanishes by symmetry, i.e. has an automorphism of phase -1 (see :doc:`tnc`), because such an input is returned as zero
before any contraction is attempted: by the up-front canonicalization of a ``Sum`` input, or by the topology analysis for a ``Product``.

For the spin-free case over a fermionic vacuum, an additional factor of :math:`2^{n}` is folded in per completed contraction, where
:math:`n` is the number of creation/annihilation "partner" cycles formed by that contraction — the generalized Wick's theorem for
spin-free operators (attributed, in the surrounding comment, to Kutzelnigg).

.. _wick-extended:

The extended Wick theorem (``Vacuum::MultiProduct``)
--------------------------------------------------------

Relative to a general (multiconfigurational) reference the quasiparticle picture is lost: an operator on a partially occupied
(*active*) orbital is both a quasiparticle creator and annihilator. SeQuant follows Kutzelnigg and Mukherjee's *generalized normal
order*: strings are normal-ordered so that their reference expectation value vanishes, and the theorem acquires, besides the pair
contractions (now valued :math:`\gamma` for ``cre·ann`` and :math:`\eta = \delta - \gamma` for ``ann·cre``), *multi-leg* contractions
of :math:`k \ge 2` creators and :math:`k` annihilators valued by the :math:`k`-body density cumulant :math:`\kappa_k`.

The reference must commute with the number operator (a state of definite particle number, or an ensemble of such states): only
then does every string with unequal numbers of creators and annihilators have a vanishing reference expectation value and cumulant,
so that the blocks above are the only multi-leg contractions (a reference that superposes particle numbers, such as a Bogoliubov
vacuum, would need anomalous contractions such as :math:`\langle a_p a_q \rangle` as well). Kutzelnigg and Mukherjee define generalized normal order for
number-conserving strings; SeQuant extends it to every string by the same rule, under which a string is the sum, over all sets of
disjoint internal contractions (pairs and cumulant blocks), of their values times the normal-ordered remainder. Hence
:math:`\{a_p\} = a_p`, the reference expectation value of every normal-ordered string vanishes, and the theorem holds for products
of such strings; the ``GNO products match the core-vacuum path`` test in ``tests/unit/test_mbpt.cpp`` checks it, built from that
rule, against the standard theorem under the core vacuum.

Rather than a second engine, this is layered on the standard one, which changes in three places:

- the classifiers in ``SeQuant/core/op.hpp`` gain a ``MultiProduct`` branch in which the "hole" space is the registry's
  *reference-occupied* space :math:`R` and the "particle" space its *vacuum-unoccupied* space :math:`U`; the active space is
  :math:`R \cap U`, and an active ``Op`` is classified as both. ``can_contract`` therefore also requires opposite actions, so that only
  ``cre·ann`` (over :math:`R`) and ``ann·cre`` (over :math:`U`) contract;
- ``WickTheorem::contraction_value`` returns ``γ`` (``left`` a creator) or ``η`` (``left`` an annihilator), from
  ``SeQuant/core/density.hpp``, as the middle factor of ``contract``. A ``γ`` over :math:`R` thus stands for :math:`\delta` on the core
  plus :math:`\gamma` on the active space, and likewise an ``η`` over :math:`U` for :math:`\delta` on the virtual space plus :math:`\eta`
  on the active space. An index with protoindices must not reach the active space (nonorthogonal active orbitals are not supported);
- the engine skips the required-connectivity filter (``WickTheorem::pairwise_connectivity()``), since a cumulant can connect
  operators that no pair does; it keeps rejecting contractions between avoided pairs early, because no cumulant can undo a direct
  contraction, and ``cumulant_expand`` filters the cumulant-mediated connections of both kinds.

Under this vacuum ``WickTheorem::compute`` hands its input and options to ``detail::extended_wick``
(``SeQuant/core/wick_extended.hpp``), which drives the rest; ``count_only`` and bosonic statistics are not supported there. For each
input term it applies the term's own :math:`\delta`\ s and overlaps over summed indices, since identifying two indices is not a
contraction (one may leave an index shared by two operators, and one left carries the indices of at most one operator),
canonicalizes, records which input ``NormalOperator`` every operator index comes from (its *provenance*; an index shared by two
operators is renamed apart, the :math:`\delta` binding the names multiplying the result), and runs the standard theorem
(the private ``WickTheorem::compute_contractions``) with partial contractions on the bare operator sequence, multiplying the c-number
factors back in afterwards. In that run every operator index is external, so no term is canonicalized and no surviving index is
renamed, which keeps the provenance valid. Topological equivalence needs dummy indices, though, so with ``use_topology`` the
partitions are computed on the canonicalized term before its shared indices are renamed (renaming leaves every operator at its
ordinal) and passed to that run with ``set_nop_partitions()``/``set_op_partitions()``; the statistics of the run accumulate in the
dispatching ``WickTheorem``'s ``stats()``. The terms of a Sum input are handled one after another, each with its own topology
analysis, where the standard path contracts them in parallel. Each resulting term then

- has its mixed-space ``γ``/``η`` and surviving operators split into pure pieces: a ``γ`` into a core :math:`\delta` plus an
  active ``γ``, an ``η`` into a virtual :math:`\delta` plus an active ``η`` (a one-body ``γ`` or ``η`` of the input is split the
  same way, whatever space its indices range over; the :math:`\delta` binds the bra to a core or virtual index in its basis, so
  between two bases, e.g. indices with different protoindices or in two basis instances, it is followed by an overlap; as
  for an operator, an index with protoindices must not reach the active part), a survivor onto its active part and, with partial
  contractions, its core and virtual parts. A part that is not a registered space is split over its base spaces. The pieces are
  reduced with the operator indices kept fixed, so each projected index stays :math:`\delta`-bound to an input index and
  inherits its provenance. An index in a named basis instance that has no registered part in a piece is projected on the piece's
  own basis and bound by an overlap instead, as in the standard theorem, through which the provenance is inherited as well;
- is handed to ``detail::cumulant_expand``, which groups the surviving *active* operators into disjoint blocks of :math:`k`
  creators and :math:`k` annihilators, :math:`2 \le k \le` ``WickTheorem::max_cumulant_rank``, with legs from at least two
  input operators. Each block is valued :math:`\kappa_k` (``detail::block_value``), the term takes the parity of the permutation that
  pulls each block's legs, in order, to the front of the survivor string, and any remaining operators (partial contractions only) stay
  as a ``MultiProduct``-vacuum ``NormalOperator``. Terms that miss a required ``nop_connections`` pair or realize a
  ``nop_avoided_connections`` pair are dropped; a factor the theorem produces (a :math:`\gamma`, :math:`\eta`, :math:`\kappa`,
  :math:`\delta` or overlap) connects all the input operators its indices came from, any other tensor (e.g. a coefficient) none.

Finally every one-body ``η`` is optionally rewritten as :math:`\delta - \gamma` (``WickTheorem::eta_as_delta_minus_gamma``; a
multi-body ``η`` of the input is kept, and the :math:`\delta`, whose slots have the variances of those of the ``η``, is an overlap
unless that is a Kronecker delta: between indices with different protoindices, in different basis instances or, unless one slot is
covariant and the other contravariant, in a non-orthonormal basis, see :func:`sequant::is_kronecker_equivalent`), the
:math:`\delta`\ s over summed indices are applied, and the result is simplified. In it ``γ{ann;cre}`` and ``η{ann;cre}`` are
one-body, Hermitian and column-symmetric, ``κ{ann…;cre…}`` is of rank :math:`\ge 2`, antisymmetric, Hermitian and
column-symmetric, and all their indices are active. These symmetries take part in the tensor hash, so a density spelled
differently would not merge with the engine's; hence ``γ``, ``η``, ``κ`` and the spin-free ``Γ`` are reserved labels
(``reserved::density_labels()``): a ``Tensor`` carrying one must have the symmetries ``density::symmetries()`` gives for its label
and rank, or its constructor (and ``set_label``) throws, and the parser supplies them; the permutational symmetry of a one-body
density is void, so any spelled-out one is accepted and normalized away. The one alternative is a perm-nonsymmetric multi-body
``γ``, ``η`` or ``κ``, a spin component such as spin tracing produces. The factories in ``SeQuant/core/density.hpp`` build
densities with them.

The no-double-counting rule is that a block is only ever built from operators that survive the standard theorem: each extended term
descends from exactly one partial-contraction term (the one carrying its pair contractions), so no :math:`1/k!` weights are needed.
Spin-free evaluation is not supported for this vacuum (``WickTheorem::compute`` throws); the hooks for it are
``WickTheorem::contraction_value`` and ``detail::block_value``/``detail::term_weight`` in ``SeQuant/core/wick_extended.hpp``.

``mbpt::ref_av`` has no branch of its own for this vacuum, only forcing full contractions and so accepting connectivity
lists, under which a density or cumulant carrying indices of two operators connects them. There the mbpt operators (``ã``) are
normal-ordered relative to the reference, so it evaluates a different quantity than the ``SingleProduct`` path, which
normal-orders them relative to the core; the two agree for products of elementary operators, which the tests verify for results
with cumulants up to :math:`\kappa_4`. :func:`sequant::mbpt::decompositions::cumulants_to_densities` converts cumulants of
every rank to densities. The tests are in ``tests/unit/test_wick_extended.cpp``, ``tests/unit/test_wick.cpp`` and the
``MRSO-MultiProduct`` section of ``tests/unit/test_mbpt.cpp``.

.. _wick-both-statistics:

Operators of both statistics
---------------------------------

``WickTheorem<S>`` contracts the normal operators of statistics ``S``. Those of the other statistics in an ``Expr`` input commute with
them but not with each other, so they join the c-number prefactor of their term in their order, which makes that prefactor a
noncommutative product. They remain part of the tensor network whose automorphisms define the topological equivalences, and of the
product that the contractions are reduced in.

``WickTheorem<Statistics::Arbitrary>`` contracts the operators of every statistics: it applies the fermionic theorem to its input and
the bosonic theorem to the result, each relative to the vacuum of the :class:`sequant::Context` for its statistics. Canonicalization
can reorder operators of different statistics, so its connectivity setters take the statistics of the operators that the ordinals
count.

Reducing the result
------------------------

Raw contraction output can contain chains of Kronecker deltas and overlaps introduced by the space-projection cases above.
``WickTheorem::reduce()`` turns these into an index-replacement map and substitutes it through the expression, collapsing delta chains
and eliminating deltas wherever the internal/external status of the indices they bind allows it. The substitution renames the
protoindices of the other indices too, so every pass first checks that a label names one index
(:func:`sequant::enforce_one_index_per_label`). Before the deltas of a pass are
applied, a slot without a variance whose index is summed with a slot of a Kronecker delta or an overlap that has one is given the
opposite variance, the only one for which the sum does not depend on the basis; this is how a slot of an operator over a whole space
gets its variance once a contraction ties it to a basis. A Kronecker delta without variances that is summed so takes one slot of each
variance and passes the variance on; the slots of overlaps and of the (anti)symmetrizers are left as they are. An overlap is applied
only if one of its indices is *covariant*, a dummy that appears exactly twice and neither has nor is a protoindex, since such an
index can be rotated into the basis of the other; between two noncovariant indices, or a noncovariant and an external one, it
stands (the latter is zero if their spaces are disjoint; this sense of the word, which
``WickTheorem::noncovariant_indices`` uses, is not that of the variance of a slot). The exception is an overlap that is itself a Kronecker delta
(:func:`sequant::is_kronecker_equivalent`: both indices in one orthonormal basis, i.e. with the same protoindices, not in two
different basis instances, neither in the own basis of a subspace in which the other, a named basis instance, has no registered
part, and neither in a basis of general metric, unless one of its slots is covariant and the other contravariant): it identifies
its indices, through the indices they are protoindices of as well, so it is applied unless both are unpaired dummies (not
appearing exactly twice); unlike a Kronecker delta between them, which is applied, it then stands. These rules apply only if the
input of Wick's theorem has noncovariant indices; otherwise every overlap is applied. Which parts of a basis are registered is not
a property of the two indices: the spaces do not record how they relate to each other, the registry does, so
:func:`sequant::is_kronecker_equivalent` (and :func:`sequant::make_identity`) asks the registry of the default context, and its
answer for one pair of indices holds for that context only. A *self-delta*, a Kronecker delta (or
Kronecker-equivalent overlap) between an index and itself, which an applied delta leaves behind, is 1 if its index is bound
elsewhere: it is external, or appears in another slot of the term. If instead it is the only occurrence of a dummy index it is
the sum over that index, i.e. the extent of its space, and one self-delta per such index stands. The standing Kronecker deltas
(and Kronecker-equivalent overlaps) between external indices are real and idempotent, so one between indices that the others
already identify is redundant and dropped (:math:`\delta_{ij} \delta_{ji} = \delta_{ij}`, :math:`\delta_{ij} \delta_{jk}
\delta_{ki} = \delta_{ij} \delta_{jk}`). A Kronecker-equivalent overlap that stands, as a self-delta or between external indices,
is spelled as a Kronecker delta, since the bases of its indices are final. A Kronecker delta is 0 or 1, hence bra-ket symmetric
whatever the field of its indices, so
the orientation of a standing one is up to canonicalization. The result is then, like any other
:class:`sequant::Product`/:class:`sequant::Sum`, put into canonical form by :doc:`the tensor-network canonicalizer <tnc>` so that like
terms collect correctly — Wick's-theorem correctness therefore also rests on canonicalization being correct.
The reduction treats a basis instance (:class:`sequant::IndexBasis`) like a subspace: an index without one runs over the
space's own basis, which includes every instance of the space, so a delta or overlap between a generic and a specific index
replaces the generic one by the specific one, and a specific index is never replaced by a generic one. Two different
instances are not related by an identity: an overlap between them (or between indices that the rules collected so far
reduce to different instances) stands and yields no rule, and a Kronecker delta between them throws
:class:`sequant::Exception`, since basis functions of different bases cannot be compared for equality; either is zero
if the spaces of its indices (as narrowed by the rules collected so far) are disjoint, whatever the bases. Likewise an overlap
between a named instance and an index of a subspace in which its part is not registered stands: the instance has no part there
for the index to be replaced by. When a basis
instance is present the deltas are applied first, then the overlaps, and an overlap between two generic indices last,
once every index that will be specific is, so the result does not depend on the order of the factors.

Debugging and tests
------------------------

``Logger::instance().wick_harness``, ``.wick_contract``, and ``.wick_reduce`` (``SeQuant/core/logger.hpp``) trace, respectively, the
top-level expand/canonicalize/recurse flow, individual contraction attempts, and the delta/overlap reduction step. The algorithm's test
coverage lives in ``tests/unit/test_wick.cpp``, that of the basis-instance rules in ``tests/unit/test_basis_wick.cpp``.
