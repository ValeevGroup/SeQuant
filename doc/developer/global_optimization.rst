Global optimization internals
=============================

This page describes how :func:`sequant::opt::global_optimize` (``SeQuant/core/optimize/global_optimization.cpp``) is implemented. What it
optimizes, the modes and their options are described in the user guide (:ref:`optimize-global`); the single-term optimizer it builds on is described
in :doc:`cost_model`.

Terms and placeholders
----------------------

The summands of all roots are flattened into *terms*: products of tensors, scalars and placeholders. A sum nested in a product becomes a
placeholder tensor whose own summands are terms of their own; after the optimization the nested sums are rebuilt from the terms. Terms keep the
expression tree they came from (``Structure``: nodes of kind sum, term or other), which also makes it possible to switch terms on and off (fusion).

A placeholder is identified by its label and its indices. For a sum of the same tensor in different index orders (a *permutation sum*) the
label is computed from a canonical form that does not depend on the names of the indices: the label and shape of the tensor, the spaces of its
indices, and for every summand its coefficient and where the indices of a reference summand sit in it (the reference is the summand for which this
is minimal). Equal permutation sums therefore have equal placeholders and, as the optimizer's keys are computed from the labels, are recognized as
the same subexpression in different terms. Occurrences of the same label are told apart by their indices when the expression is rebuilt.

Bookkeeping
-----------

Every term *owns* the nodes it has to compute. A node is *available* if some term owns it, and available nodes (and everything below them) are
free for all other terms. Terms are optimized by the single-term DP with the set of available nodes passed as a *subnetwork pool*. For a product of
two tensors the pool is consulted as well (otherwise its single contraction could not be shared with other terms). Ownership is kept in a usage
table (node key -> number of owners and cost); the total is the sum of the costs of all entries, and ``pool.available`` is always the set of keys with a
non-zero count. Without ``share_subexpressions`` the keys under which a term owns its nodes are private to it, so nothing is available to others.

If a term stops computing a node that others relied on, those terms *repair*: they pay for the node (or switch to another factorization).
Repairing can drop further nodes, so it proceeds as a worklist until nothing changes.

A tentative move (block move, fusion move, a switch in a monotone or annealing sweep) records the usage entries and the term ownerships it touches in
a *journal*. If it does not lower the total, it is rolled back by restoring these entries rather than re-deriving them, which leaves the state
exactly as it was whatever the order in which the terms claimed their nodes.

Moves
-----

*Stage 1* optimizes the terms one after the other, each against what the previous ones compute. *Stage 2* sweeps over the terms and re-optimizes
each against all others; since a switch can shift cost onto others (repair), a sweep is not monotone in the total unless requested, and the best
state seen at the end of a sweep is what is returned.

A *block move* picks a subnetwork that several terms contain but do not all compute, forces it as a block into every such term, repairs, and keeps
the result only if the total dropped.

A *fusion move* switches one fusion group: the terms of a group are either active or their fused product is. Switching deactivates the terms of one
side, activates and optimizes the other, repairs, and is kept only if the total dropped. Fusion groups are found when the terms are collected:
for every sum, ``find_permuted_term_groups`` (``permuted_factoring.hpp``) examines the flat products among its summands (a summand that was
factorized already is considered in its flat form). Every tensor of a product is a candidate; the product of the remaining factors is
canonicalized as a tensor network (``TensorNetworkV3``), and candidates with isomorphic remainders form a group. The bra-ket exchange of a tensor
with bra-ket symmetry is taken into account, groups are disjoint, and the fused product is an extra, initially inactive, summand of the sum.

The sum factor of a fused term is a placeholder like any other nested sum. Its cost (see the user guide) is not part of the single-term DP; it is
added to the term as a separate cost node keyed by the canonical form, so that equal sums used by several terms are paid for once. Because a
fused term can consist of only two tensors (one remaining tensor and the sum), products of two tensors are optimized (and recorded in the pool)
when fusion is enabled.

``ProgressiveFreeze`` fixes the active terms one after the other and then runs the fusion moves described above until none is accepted
(the fused terms are inactive during the freezing, so they are never selected). Annealing, ``ProgressiveFreeze`` and ``Genetic`` share the term structure, the usage table and the repair, but not the moves. ``Genetic`` runs a
default ``CoordinateDescent`` (with the fusion moves if fusion is enabled) first. Its candidates are computed per term, also for the terms of the
side of a fusion group that is not active after the descent (from the saved factorization input; the nets of a fused term are only known after
optimizing it, so they are computed there and kept local to the genetic algorithm, so that block moves of the descent never see inactive terms). A
state has one gene per term (the candidate) and one per group (fused or not), and its cost is that of the distinct nodes of the active terms.

Termination
-----------

Costs are exact integers (``cost_t``), so comparisons do not depend on rounding. Block and fusion moves, and the sweeps if ``monotone`` is set,
only accept strict decreases of the total, which is bounded below, so the number of accepted changes is finite. Sweeps are in addition limited by
``max_iterations``. Annealing accepts increases, and is bounded by its schedule followed by monotone sweeps.

Scaling
-------

Notation: :math:`T` terms, at most :math:`n` tensors in a term, :math:`G` fusion groups, :math:`B` shared subnetworks (block candidates).
These are upper bounds derived from the algorithm, not measurements; actual runtimes depend on how much repairing a move triggers.

* One run of the single-term DP over :math:`n` tensors enumerates the bipartitions of all subsets, :math:`O(3^n)` cost evaluations (each a pool
  lookup, expected constant time) and :math:`O(2^n)` memory. Re-optimizing a term costs the same.
* Stage 1: :math:`O(T\,3^n)`. A sweep: :math:`T` re-optimizations, :math:`O(T\,3^n)`, plus repairs. A single repair can cascade over all terms
  (worst case :math:`O(T\,3^n)` per accepted change).
* A block pass re-optimizes, per shared subnetwork, the terms containing it: :math:`O(B\,T\,3^n)` in the worst case. A fusion pass re-optimizes the
  members of or the fused term of every group: :math:`O(G\,3^n)` plus repairs.
* In total at most ``max_iterations`` sweeps: :math:`O(\mathrm{iter}\,(T + B\,T + G)\,3^n)`, polynomial in :math:`T` and exponential only in the
  number of tensors of a single term, as for the single-term optimizer. A move needs memory proportional to the nodes it touches (journal).
* Finding the fusion groups of a sum with :math:`s` summands of :math:`k` tensors: :math:`s\,k` candidates, one network canonicalization each, then
  hashing into groups. The canonical form of a permutation sum compares every summand as a possible reference, :math:`O(s^2 r\log s)` for tensors of
  rank :math:`r`; such sums are small in practice.
* ``ProgressiveFreeze`` and ``Genetic`` have parameters (``max_candidates``, ``population``, ``generations``, ``reproduction``) that multiply the
  above.
