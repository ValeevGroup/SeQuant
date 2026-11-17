Optimizing Evaluation Cost
============================

A symbolic tensor expression as built up from :doc:`Products and Sums <expressions>` says *what* to compute, but not *how*: a flat
:class:`sequant::Product` of several tensors leaves the pairwise contraction order unspecified, and a :class:`sequant::Sum` of many
terms leaves their evaluation order unspecified too. Both choices can change the number of floating-point operations (and the size of
intermediates) by orders of magnitude for the large tensor contractions typical of coupled-cluster and other many-body methods.
:func:`sequant::optimize` chooses good orderings for both, turning a symbolic expression into one that is also efficient to evaluate
or translate into code (see :doc:`export`).

Each :class:`sequant::Product` is optimized on its own. The search does not consider the peak memory of evaluating
several expressions together (e.g. all residual equations of a coupled-cluster method), nor the savings from an
intermediate that several of them could share.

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
- ``fuse = FuseSum::Fuse`` (off by default) fuses summands whose last contraction shares a factor, up to a renaming of
  its summed indices: :math:`A B_1 + A B_2 \to A (B_1 + B_2)`, saving all but one of those contractions. The result's
  summands are then products of the shared factor and a sum. Not supported with schedule pinning or recording. With
  ``term_batch_axes``, a summand that slices over a batch index is left as it is, as are summands with proto indices
  (e.g. PNO).
- Common-subexpression elimination during the contraction search (``CSEOptions::subnet``) is supported only by
  ``DenseFLOPs``; leave it disabled for ``DenseTimeSpace`` and ``DenseTimeSpaceBatched``. Enabling it with either
  trips an assertion, and where assertions are compiled out (``SEQUANT_ASSERT_BEHAVIOR=IGNORE``) CSE is silently
  skipped.
