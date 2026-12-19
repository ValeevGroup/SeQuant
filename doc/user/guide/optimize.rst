Optimizing Evaluation Cost
============================

A symbolic tensor expression as built up from :doc:`Products and Sums <expressions>` says *what* to compute, but not *how*: a flat
:class:`sequant::Product` of several tensors leaves the pairwise contraction order unspecified, and a :class:`sequant::Sum` of many
terms leaves their evaluation order unspecified too. Both choices can change the number of floating-point operations (and the size of
intermediates) by orders of magnitude for the large tensor contractions typical of coupled-cluster and other many-body methods.
:func:`sequant::optimize` chooses good orderings for both, turning a symbolic expression into one that is also efficient to evaluate
or translate into code (see :doc:`export`).

Each :class:`sequant::Product` is optimized on its own. The search does not consider the peak memory of evaluating
several expressions together (e.g. all residual equations of a coupled-cluster method). The savings from an
intermediate that several products could share are only taken into account by :func:`sequant::opt::global_optimize`
(see :ref:`optimize-global`).

What it does
--------------

Given an expression (or a :doc:`ResultExpr <expressions>`), :func:`sequant::optimize`:

- picks a pairwise contraction order for every :class:`sequant::Product`, minimizing a cost metric (the total floating-point
  operation count, by default) using each index's basis extent (:func:`sequant::IndexBasis::extent`), and
- reorders the summands of every :class:`sequant::Sum` so that summands sharing common intermediates end up next to each other, which
  helps downstream common-subexpression elimination recognize them.

.. literalinclude:: /examples/user/optimize.cpp
   :language: cpp
   :start-after: start-snippet-1
   :end-before: end-snippet-1
   :dedent: 2

Here, contracting :code:`A` with :code:`B` first (rather than :code:`B` with :code:`C`) is cheaper given the relative sizes of the
occupied and virtual spaces involved, so :func:`sequant::optimize` groups them into an explicit sub-product before multiplying by
:code:`C` — visible above as the extra parenthesization in the optimized expression's structure.

Tuning
--------

:func:`sequant::optimize` takes an ``OptimizeOptions`` struct exposing further, more advanced controls. Its full field
list is API-reference material (see :class:`sequant::OptimizeOptions`), but a few matter for everyday use:

- ``objective_function`` selects the cost metric. The default, ``DenseFLOPs``, minimizes the floating-point operation
  count, the metric used throughout the literature on contraction ordering. ``DenseTimeSpace``, the objective intended
  for production, minimizes a performance cost first — the operation count, or a roofline estimate that also charges
  data movement (see ``roofline`` below) — and the peak size of all simultaneously live tensors second, so among
  equally fast schedules it picks the one with the lowest peak memory. Its batched variant, ``DenseTimeSpaceBatched``,
  additionally slices a large mode into blocks to bound peak memory under a budget — substantial enough to have its
  own page: see :doc:`batching`.
- ``volatile_weight`` makes operations that must be rebuilt every iteration (those depending on a leaf marked by
  ``BatchPolicy::is_volatile_leaf``) count more than ones whose results can be cached.
- The optional ``roofline`` parameters make the performance cost account for data movement as well as arithmetic;
  see :ref:`cost-model-roofline`.
- Common-subexpression elimination during the contraction search (``CSEOptions::subnet``) is supported only by
  ``DenseFLOPs``; leave it disabled for ``DenseTimeSpace`` and ``DenseTimeSpaceBatched``. Enabling it with either
  trips an assertion, and where assertions are compiled out (``SEQUANT_ASSERT_BEHAVIOR=IGNORE``) CSE is silently
  skipped.


.. _optimize-global:

Optimizing the summands together
----------------------------------

Choosing the best contraction order for every product on its own can miss that a different (even slightly more expensive) order lets
several products compute the same intermediate only once. :func:`sequant::opt::global_optimize` takes the summands of a set of expressions
and chooses their factorizations together, with the cost being that of all *distinct* subexpressions (the cost that
:ref:`common-subexpression elimination <external_interface_step_kinds>` can recover). The methods, selected by
``GlobalOptimizationOptions::method``, are

- ``CoordinateDescent`` (default): repeatedly re-factorizes one summand given what all others compute, optionally with block moves, monotone
  sweeps and simulated annealing,
- ``ProgressiveFreeze``: fixes the summands one after the other, the most expensive first (A. Hartono et al., ICCS 2006,
  `doi:10.1007/11758501_39 <https://doi.org/10.1007/11758501_39>`_), and
- ``Genetic``: a genetic algorithm (A. Engels-Putzka and M. Hanrath, J. Chem. Phys. 134, 124106 (2011),
  `doi:10.1063/1.3561739 <https://doi.org/10.1063/1.3561739>`_).

How the moves work, what they cost and what is guaranteed is described in :doc:`/developer/global_optimization`.

Methods with a random component report the seed they used so that a run can be reproduced. A lower operation count does not necessarily mean a
shorter runtime: how much a method gains depends on the expressions at hand.
