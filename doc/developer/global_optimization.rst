Global optimization
===================

:func:`sequant::opt::global_optimize` (``SeQuant/core/optimize/global_optimization.hpp``) chooses the factorization of all summands of a set of
expressions together. This page describes what it optimizes, how the moves work and what they cost. For the user-facing description see
:ref:`optimize-global`; the single-term optimizer it builds on is described in :doc:`cost_model`.

Objective
---------

The cost of a factorization of all summands is the sum over the *distinct* cost-bearing nodes, i.e. a subnetwork that several summands
contain is counted once. This is what a subsequent common subexpression elimination (CSE) can achieve, and it is why the objective function must be
additive (``ObjectiveProperties::additive``). Costs are exact integers, so comparisons and the termination argument below do not depend on
rounding.

The summands are flattened into *terms*: products of tensors, scalars and placeholders. A sum nested in a product becomes a placeholder tensor whose
own summands are terms of their own (and the sum is rebuilt from the terms at the end).

Bookkeeping
-----------

Every term owns the nodes it has to compute. A node is *available* if some term owns it, and available nodes (and everything below them) are free for
all other terms. Terms are optimized by the single-term DP with the set of available nodes passed as a *subnetwork pool*; a node that is in the pool
costs nothing. Ownership is kept in a usage table (node key -> number of owners and cost), the total is the sum of the costs of all entries.

If a term stops computing a node that others relied on, those terms *repair*: they pay for the node (or use another factorization). Repairing
can drop further nodes, so it proceeds as a worklist until nothing changes.

A tentative move records the entries of the usage table and the ownership of the terms it touches in a *journal*. If the move does not lower the
total it is rolled back by restoring these entries (rather than re-deriving them), so rejecting a move leaves the state exactly as it was.

Moves
-----

*Stage 1* optimizes the terms one after the other, each against what the previous ones compute.

*Stage 2* sweeps over the terms (``CoordinateDescent``): a term is re-optimized against what all others compute, and switched if that is cheaper
for this term. A switch can shift cost onto other terms (repair), so a sweep is not monotone in the total unless ``monotone`` is set, in which case a
switch is kept only if the total drops. The best state seen at the end of a sweep is returned.

*Block moves* (``block_moves``): a subnetwork that several terms contain but do not all compute is forced as a block into all of them at once, and
kept if the total drops. Single-term moves cannot find such changes because every term alone prefers its own order.

*Fusion moves* (``fuse_permuted_terms``): summands that are the same product except that one tensor appears in different index orders,
:math:`R\,T[p_1] + R\,T[p_2]`, can be written as :math:`R\,(T[p_1] + T[p_2])`. The fused product is an alternative to the terms it replaces. After
each sweep one group at a time is fused or split again, and the new state is kept if the total drops. The fused term cannot use products of the
individual tensors that other terms compute, which is why fusing is not always advantageous (it is decided by the total, not locally).

Groups are found by ``find_permuted_term_groups`` (``permuted_factoring.hpp``): every tensor of a flat product is a candidate, the product of the
remaining factors is canonicalized as a tensor network (``TensorNetworkV3``), and candidates with isomorphic remainders form a group. Bra-ket
exchange of a tensor with bra-ket symmetry is taken into account and groups are disjoint.

Cost of a sum
~~~~~~~~~~~~~

Forming :math:`T[p_1] + T[p_2] + \dots` is a memory-bound operation that the objective function of the single-term DP does not see. It is charged as

.. math::

   \mathrm{size}(S)\cdot c_{\mathrm{sum}}\cdot(n_{\mathrm{summands}} + n_{\mathrm{distinct}}),

where :math:`\mathrm{size}(S)` is the number of elements of the sum, :math:`n_{\mathrm{distinct}}` the number of distinct tensors among the summands
(index orders of one tensor count once, so symmetrizing one tensor is cheaper than adding different tensors) and
:math:`c_{\mathrm{sum}}` = ``sum_element_cost`` (default 16) the cost of touching an element relative to one operation of the objective. The
default is an estimate from one measurement (dgemm throughput against the throughput of permuted accumulation in Molpro) and depends on the
hardware and the objective function. Equal sums are paid for once: their key is computed from the tensor label, the index spaces and the
permutations and coefficients of the summands in a form that does not depend on the names of the indices.

Without ``share_subexpressions`` every term pays for its own nodes (nothing is available to others). This is the model for code without CSE.

Termination and guarantees
--------------------------

* With ``monotone`` (and for block and fusion moves, which are always guarded) the total strictly decreases with every accepted change. Costs are
  integers bounded below, so the number of accepted changes is finite; sweeps are additionally limited by ``max_iterations``.
* The result is a local optimum of the moves above. Neither optimality of the factorization nor of the fusion is guaranteed, and the result of the
  methods that use random numbers depends on the seed (reported with ``report``).
* The returned expressions are meant to be algebraically equal to the input: fusion only factors a common product out. The unit tests
  check this by expanding the difference for products of sums and for the library function that finds the groups; it is not verified for every
  input.

Scaling
-------

Notation: :math:`T` terms, at most :math:`n` tensors in a term, :math:`G` fusion groups, :math:`B` shared subnetworks (block candidates).
These are upper bounds derived from the algorithm, not measurements; actual runtimes depend on how much repairing a move triggers.

* One run of the single-term DP over :math:`n` tensors enumerates the bipartitions of all subsets, :math:`O(3^n)` cost evaluations (each a pool
  lookup, expected constant time) and :math:`O(2^n)` memory. Terms are optimized with the pool, so this is also the price of re-optimizing a term.
* Stage 1: :math:`O(T\,3^n)`. A sweep: :math:`T` re-optimizations, :math:`O(T\,3^n)`, plus repairs. A single repair can cascade over all terms
  (worst case :math:`O(T\,3^n)` per accepted change).
* A block pass re-optimizes, per shared subnetwork, the terms containing it: :math:`O(B\,T\,3^n)` in the worst case. A fusion pass re-optimizes the
  members of or the fused term of every group: :math:`O(G\,3^n)` plus repairs.
* In total at most ``max_iterations`` sweeps: :math:`O(\mathrm{iter}\,(T + B\,T + G)\,3^n)`, polynomial in :math:`T` and exponential only in the
  number of tensors of a single term, as for the single-term optimizer. Every move needs memory proportional to the nodes it touches (journal).
* Finding the fusion groups of a sum with :math:`s` summands of :math:`k` tensors: :math:`s\,k` candidates, one network canonicalization each, then
  hashing into groups. Canonical sums (``as_permutation_sum``) compare every summand as a possible reference, :math:`O(s^2 r\log s)` for tensors of rank
  :math:`r`; sums are small in practice.
* ``ProgressiveFreeze`` and ``Genetic`` have their own parameters (``max_candidates``, ``population``, ``generations``) that multiply the above;
  they do not support ``fuse_permuted_terms``.
