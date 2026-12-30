Fusing Terms
==============

Fusion applies the distributive law to an expression, :math:`F R_1 + F R_2 \to F (R_1 + R_2)`: the factor :math:`F` is
contracted once instead of once per term, at the price of adding :math:`R_1` and :math:`R_2` first.
:func:`sequant::opt::fuse` chooses the factors to take out of a sum such that the total cost is as low as possible. How
it does so is described in :doc:`/developer/fusion`.

A first example
-----------------

.. literalinclude:: /examples/user/fusion.cpp
   :language: cpp
   :start-after: start-snippet-1
   :end-before: end-snippet-1
   :dedent: 4

The two terms use different names for the index that is summed over, which does not matter. Terms are matched by what they
compute: up to the names of dummy indices and the permutational symmetries of the tensors, including the phases of
antisymmetric ones.

The order of contraction is kept
----------------------------------

Fusion never changes the order in which a term is contracted. Only one of the two operands of a term's *last* contraction
can be taken out of it. A flat :class:`sequant::Product` is evaluated from left to right, a nested one on its own first, so
parentheses decide what can be fused:

.. literalinclude:: /examples/user/fusion.cpp
   :language: cpp
   :start-after: start-snippet-2
   :end-before: end-snippet-2
   :dedent: 4

Usually the order comes from the single-term optimization of :func:`sequant::optimize` (see :doc:`optimize`), whose
result can be passed to :func:`sequant::opt::fuse` as it is.

Sums within sums
------------------

The sums that fusion forms are fused in turn, and a sum that occurs as the factor of several terms can be taken out of
them like any tensor:

.. literalinclude:: /examples/user/fusion.cpp
   :language: cpp
   :start-after: start-snippet-3
   :end-before: end-snippet-3
   :dedent: 4

Costs and options
-------------------

.. literalinclude:: /examples/user/fusion.cpp
   :language: cpp
   :start-after: start-snippet-4
   :end-before: end-snippet-4
   :dedent: 4

Contractions and sums are charged as in :func:`sequant::optimize`: their FLOPs, or
:math:`\beta` times the number of elements they move if that is more, with :math:`\beta` given by
:member:`sequant::opt::FusionOptions::roofline`: smaller for data that fits in the cache than for data in main memory
(see :ref:`cost-model-roofline`).
A factor is only taken out if forming the sum is paid back. This requires the indices that the factor contracts away to be
large compared to :math:`\beta`; with small model spaces nothing may be fused, as in the first three examples, which
lower it.

By default a factor is taken out only if that pays off right away. This misses a product of sums, such as
:math:`(A + D)(B + C)`, if none of its sides pays off on its own, which happens with small model spaces. Set
``FusionOptions::lookahead`` to 1 to also find these, at about twice the run time; see :doc:`/developer/fusion`.

For CSV/PNO composite indices :member:`sequant::opt::FusionOptions::inner_pow` has to be set, see
:member:`sequant::OptimizeOptions::inner_pow`.

:class:`sequant::opt::FusionStats` reports how many factors were taken out of how many terms and the cost before and after.

Amplitude-dependent quantities can be declared volatile with ``FusionOptions::is_volatile_leaf``: work on anything that
contains one is then weighted by ``FusionOptions::volatile_weight``, and the constant parts of the sums are kept apart
from the volatile ones.

As part of optimization
-------------------------

With ``OptimizeOptions::fuse`` :func:`sequant::optimize` fuses the terms of the optimized sum after choosing how to
contract each term (sums that are factors of terms of the input are not searched). Which order of contraction is cheapest for a term on its own often leaves less to fuse, though. To have the
two decided together, use the global optimization with ``GlobalOptimizationOptions::fuse`` (see
:ref:`optimize-global-fusion`), which proposes fusions that change the order and keeps those that lower the total cost.

Terms under a symmetrizer
---------------------------

The value of :math:`\hat S X` does not change if a term of :math:`X` is replaced by its image under one of the
permutations of :math:`\hat S`, but what can be fused does. :func:`sequant::opt::select_representatives` searches for the
images that fuse best. It returns the sum with those, to be optimized as usual:

.. literalinclude:: /examples/user/fusion.cpp
   :language: cpp
   :start-after: start-snippet-5
   :end-before: end-snippet-5
   :dedent: 4

Only summands that are under a symmetrizer are changed: one among their factors, one the sum is multiplied with, or, for
all others, the one passed by the caller. Pass a symmetrizer only if it is indeed applied to the result afterwards; some
residuals, as in multireference theories, are not symmetrized, or only in some of their columns. Ŝ permutes its columns
and Â its bra and ket indices independently, and only indices of the same space are exchanged.

The search tries many choices and fuses the whole sum for each, so it takes far longer than :func:`sequant::opt::fuse`:
minutes for CCSD. :class:`sequant::opt::RepresentativeOptions` controls it.

Choosing order and factors together
-------------------------------------

The functions above start from a given order of contraction of every term, or change it step by step.
:func:`sequant::opt::factorize` instead takes the terms as derived, without single-term optimization, and chooses the
order of each term together with the factors that it shares with others. Any part of a term can be that factor. It takes
all results at once, such as the residuals of all amplitude equations, and reuses intermediates between them:

.. literalinclude:: /examples/user/fusion.cpp
   :language: cpp
   :start-after: start-snippet-6
   :end-before: end-snippet-6
   :dedent: 4

Unlike the functions above, it keeps the symmetrizers on the results and tries the permuted forms of every term by
itself. It usually finds far cheaper evaluations than :func:`sequant::optimize`, at a much higher cost of searching:
seconds for coupled-cluster residuals, minutes for multireference equations with :math:`10^4` to :math:`10^5` terms.
The latter need memory in the gigabytes.

:class:`sequant::opt::FactorizationOptions` trades run time for the quality of the result:

- ``trials`` is the number of factorizations tried per result and round. It is the first to lower for a quick run.
- ``rounds`` is the number of passes over all results. Every pass after the first can build on the expensive
  intermediates of the previous one, which gains much more than additional trials.
- ``moves`` is the number of changes to factorizations that are tried after the rounds, to single results or to several
  that could share a value, each judged by the cost of all results together. It gains much more than trials as well, and takes most of the run time of
  large inputs. Set it to 0 for a quick run.
- ``groupings`` is the number of ways in which dependent contractions are grouped and priced. The default is 1. The run
  time of recombination grows at least in proportion to it, much more on large tables, and a larger number does not
  necessarily give a cheaper result, as each round builds on the results of the one before.
- ``recombine`` also contracts sums with sums, as in :math:`(2t - t') V`, where the contractions of a sum are linearly
  dependent. It is on by default, as it matters most for symmetrized and high-rank equations (about a tenth of the cost
  of the closed-shell CCSDT residuals), but it multiplies the run time several times.

``OptimizeOptions::is_hamiltonian_tensor`` tells which tensors are those of the Hamiltonian, such as the integrals and
the Fock matrix in coupled-cluster equations. The search then favors factors without them, which gives intermediates that
resemble elements of the transformed Hamiltonian, as used in hand-derived factorizations (D. A. Matthews, J. F. Stanton,
*J. Chem. Phys.* **142**, 064108 (2015), `doi:10.1063/1.4907278 <https://doi.org/10.1063/1.4907278>`_, following the
groups of R. J. Bartlett and H. F. Schaefer). It biases the search without excluding any factor, and the factor moves of
the :doc:`global optimization <optimize>` follow it too.

The work is spread over :func:`sequant::num_threads` threads. Results only depend on ``seed``, not on the number of
threads.

Which terms take part
-----------------------

A term takes part if it is a product of at least two tensors, possibly with numbers, variables and a symmetrizer. All
other terms are left as they are, among them those containing sums or non-commuting operators.

The externals of a bare expression are deduced as the indices that occur once in a term. Use the overload that takes a
:doc:`ResultExpr <expressions>` if an external index is shared by several tensors.

To take a *given* factor out of an expression, whatever the order of contraction and the cost, use
:func:`sequant::factor_out` instead (see :doc:`expressions`).

Limitations
-------------

These concern :func:`sequant::opt::fuse`; :func:`sequant::opt::factorize` is greedy as well and factorizes only terms
that are products of up to ten tensors, without proto or hyperindices.

- The result is not necessarily the best possible one. By default factors are chosen one level at a time, without
  looking ahead to what can be fused within the sums formed (see ``FusionOptions::lookahead``).
- A term is only split to form a square, :math:`XX + 2XY + YY \to (X+Y)^2`, and only if no other term shares a factor
  with these.
- The cost counts operations and data movement, not the memory that the sums take.
