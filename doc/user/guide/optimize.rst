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
intermediate that several products could share are only taken into account if ``OptimizeOptions::global`` is set
(see :ref:`optimize-global`).

What it does
--------------

Given a :doc:`ResultExpr <expressions>`, :func:`sequant::optimize`:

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

External indices
------------------

The optimizer has to know which indices of a product stay open, as they decide the size of the intermediates. Given a
:doc:`ResultExpr <expressions>`, these are the indices of its head; they are never inferred from the right-hand side, because an index that
several tensors share may still be kept by the result. The overloads that take a bare ``ExprPtr`` are deprecated: they infer the indices that
occur only once as the external ones.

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
- Wherever FLOPs are counted, the cost also accounts for data movement, controlled by the ``roofline`` parameters;
  see :ref:`cost-model-roofline`.
- Common-subexpression elimination during the contraction search (``CSEOptions::subnet``) counts a subexpression that
  occurs several times in a term only once. It is supported by ``DenseFLOPs`` and ``DenseTimeSpace``. With
  ``DenseTimeSpace`` the peak memory, which only breaks ties, is then approximate (holding a result between its uses is
  not charged). Leave it disabled for ``DenseTimeSpaceBatched``: enabling it trips an assertion, and where assertions
  are compiled out (``SEQUANT_ASSERT_BEHAVIOR=IGNORE``) CSE is silently skipped.


.. _optimize-global:

Optimizing the summands together
----------------------------------

Choosing the best contraction order for every product on its own can miss that a different (even slightly more expensive) order lets
several products compute the same intermediate only once. With ``OptimizeOptions::global`` set, :func:`sequant::optimize` chooses the
factorizations of the summands of all expressions passed to one call together. To share between several expressions, pass them as
:doc:`ResultExpr <expressions>` objects in one vector; their heads are returned unchanged. :func:`sequant::optimize_result` additionally
returns the report of the optimization.

.. literalinclude:: /examples/user/optimize.cpp
   :language: cpp
   :start-after: start-snippet-2
   :end-before: end-snippet-2
   :dedent: 4

**Objective.** The cost of a choice of factorizations is the cost of all *distinct* subexpressions: an intermediate that several summands compute
is counted once. This is the cost that a subsequent common-subexpression elimination
(:func:`sequant::opt::eliminate_common_subexpressions`) can recover, so the optimization is meant to be followed by it. The objective function in
``OptimizeOptions::objective_function`` must be additive (``ObjectiveProperties::additive``; e.g. ``DenseFLOPs`` and ``DenseTimeSpace``, but not
``DenseSpaceTime``), otherwise :class:`sequant::Exception` is thrown. If the optimization is not followed by common-subexpression elimination,
set ``GlobalOptimizationOptions::share_subexpressions`` to false: every summand then pays for everything it computes, whether or not another
summand computes the same.

The elimination does not turn a multiple of a tensor, by a number or a variable, into an intermediate of its own: what is
multiplied is the intermediate, and each use applies its factor. The same holds for a number or variable times a scalar
computed from tensors.

The global optimization does not support ``OptimizeOptions::term_batch_axes``, ``pinned`` and ``recording``;
:class:`sequant::Exception` is thrown if one of them is set:

- ``term_batch_axes`` is only filled by the batched objective functions. These are not additive, i.e. the cost of an evaluation is
  not a sum over its distinct contractions, which is what the global optimization minimizes.
- ``pinned`` rebuilds every summand from a record instead of searching for its factorization, which leaves nothing to choose
  jointly.
- ``recording`` mainly serves to produce the records that ``pinned`` replays, and is therefore not supported either.

Sums nested in products stay sums; their summands take part as summands of their own. Summands of fewer than three tensors are left untouched
(unless they are fused, see below).

Following a long run
~~~~~~~~~~~~~~~~~~~~

On large input the search can take hours. ``GlobalOptimizationOptions::progress`` (:class:`sequant::opt::ProgressMonitoring`) takes a function that is
told, at the start, then every ``interval`` seconds (60) and at the end, what the search is doing, in which sweep or generation and after how many steps,
and the cost of the best complete state so far (:class:`sequant::opt::GlobalOptimizationProgress`). That cost is unset until every summand has been
optimized once, and never gets worse within a run. With ``factorize_start`` there are two runs, and the one whose output is returned need not be
the one that reported the lower cost, as the outputs are compared as exported. The calls come from the optimizing thread between two steps of the search, hence a single long step delays the
next one. Monitoring does not change the result.

Restarts
~~~~~~~~

The search goes one way from the input, and which way that is depends on accidents such as the order of the summands.
``GlobalOptimizationOptions::restarts`` (:class:`sequant::opt::Restarts`) has it done again from other starting points,
with every mode and acceptance: ``count`` further runs, each with the summands of every sum in a random order and with
its own seed for ``Annealing`` and ``Genetic``. The cheapest of all results, by what the search charges, is returned. The first
run is the one without restarts, hence restarts never make that cost worse. ``GlobalOptimizationReport::restart_costs`` tells what the runs
arrived at, which also shows how much the result of a single run is to be trusted.

The runs are independent and done in parallel, ``threads`` at a time (by default ``sequant::num_threads()``). Each needs
as much memory as a single optimization, so limit ``threads`` on large input. With ``rebuild_moves``, every run starts further threads of its own
(``sequant::num_threads()``). The result does not depend on ``threads``: the
``seed`` of the restarts, together with the seed in the report, reproduces the result. With ``progress``, the calls come
from all runs, one at a time, and tell which run they are of (``GlobalOptimizationProgress::run``); the cost is the
lowest of all runs, and ``Done`` is reported once, when all have finished. If a run throws, the runs not yet started
are skipped and the exception is rethrown once the others are through. ``idx_to_extent``, ``rewrite_sum`` and the volatility predicate must be safe to call concurrently.

Modes
~~~~~

The mode is selected by ``GlobalOptimizationOptions::method``, and ``GlobalOptimizationOptions::acceptance`` says which moves of the search are
kept, whatever the mode:

- ``StrictAcceptance`` (default): only moves that lower the total cost.
- ``Annealing``: simulated annealing (Metropolis acceptance, N. Metropolis et al., J. Chem. Phys. 21, 1087 (1953),
  `doi:10.1063/1.1699114 <https://doi.org/10.1063/1.1699114>`_; geometric cooling, S. Kirkpatrick et al., Science 220, 671 (1983),
  `doi:10.1126/science.220.4598.671 <https://doi.org/10.1126/science.220.4598.671>`_). In the first ``sweeps`` (10) sweeps a move that raises
  the total cost by p percent is still kept with probability exp(-p / temperature) (useful values: 1 to 100), the temperature of sweep k being
  ``temperature * cooling^k``. The best state seen is returned. The ``seed`` of the random number generator is that of the mode if not given,
  or random, and is reported (``GlobalOptimizationReport::seed``) so that a run can be reproduced.
  With ``rule`` set to ``Annealing::Rule::Threshold`` the moves are chosen by threshold accepting instead (G. Dueck and T. Scheuer,
  J. Comput. Phys. 90, 161 (1990), `doi:10.1016/0021-9991(90)90201-B <https://doi.org/10.1016/0021-9991(90)90201-B>`_): a move is kept if
  p is below the temperature, which then is a threshold.
  On small random sums, each at its best temperature (30), both rules gave equally cheap
  results on average, and cheaper ones than the strict search.

``Annealing`` is worth a try when the quality of the result matters. The strict search is greedy: it keeps the first
improvements that it comes across, which can lead it where no single move helps anymore, and which those are depends on
such accidents as the order of the summands. The same expressions written in another order can therefore give a result
of another cost; for the closed-shell CCSD equations (80 occupied and 600 virtual orbitals, ``fuse``) the operation
counts ranged from 1.33e15 to 1.68e15, while ``Annealing`` with a ``temperature`` of 1 gave 1.33e15 for all orders and
seeds tried. It is not better in general, though: for CCSDT the same settings gave results about 10% dearer than the
strict search, and it took 4 to 10 times as long. A higher temperature is not better either: at 10, CCSD ranged up to
1.78e15. So compare the two on the expressions at hand and keep the cheaper result. Set ``seed`` to make a run
reproducible.

The moves are changes of the factorization of one summand, of a block in several summands, and of fusion. With ``fuse``, ``table_moves`` (true)
lets the search contract sums of operands with each other where the contractions of a result are linearly dependent, and ``factor_moves`` (true)
also lets the search take factors out of the summands as they currently are, with what has been factored in place of the summands it replaces:
``t (a + b) + t c`` becomes ``t (a + b + c)``. With ``rebuild_moves`` (true) the search also factorizes the summands of a result anew from scratch
and takes that where it pays. It lowers the cost of large residuals, such as those of CCSDTQ, at a run time that can be more than twice as long; unset
it to save that time. The moves that try very many combinations for whole sums are restricted to sums with at most
``max_summands_for_costly_moves`` (256) summands, which may be raised or left empty for no limit. Note that the time these moves take grows **quadratically** with the number of summands of a sum, so
raising the limit can lengthen the search on large sums many times over.
Which moves are tried first is a heuristic that biases the search, it does not exclude any:
with ``factored_first`` (true) the proposals that build on earlier factorizations come first and the others once the search has settled. A hot
annealing sweep disregards this with probability ``exploration`` (0.2) per sum, trying everything in a random order. None of them guarantees a global optimum; a lower operation count does not
necessarily mean a shorter runtime, and how much a mode gains depends on the expressions at hand.

The global search and :func:`sequant::opt::factorize` find different factorizations. With ``factorize_start`` (and ``fuse``) the results are optimized
a second time starting from what ``factorize`` makes of them, and the cheapest of the two outputs and that of ``factorize`` itself is kept, as priced on the exported
code (with another objective than FLOPs, without sharing, or with volatile leaves, the two searches as priced by them). Input that ``factorize`` does not support is optimized without
it, and limits of the method such as a time limit apply to each of the two runs. ``factorize_start_groupings`` sets the ``groupings`` of that
``factorize`` (see :doc:`fusion`), 4 by default: more than one can lower the cost considerably where many contractions are linearly dependent, and takes
several times longer. ``factorize_start`` is off by default: on large expressions ``factorize`` takes far
longer and far more memory than the search.

``CoordinateDescent`` (default)
  Every summand starts from its own optimum, given what the summands before it compute. Then the summands are re-optimized one after the other
  against what *all* the others compute (which is free for them; a factorization that is cheaper for its summand can still raise the total cost, which
  the ``acceptance`` judges), until a sweep changes nothing or ``max_iterations`` sweeps were done. Options:

  - ``block_moves`` (true): after each sweep, a subnetwork that several summands contain, at least one of them computes already, and not all
    compute is made a block in all of them at once, which is kept only if the total cost drops. This finds improvements that no summand finds on its
    own, because each prefers its own contraction order. ``block_move_options`` (:class:`sequant::opt::BlockMoveOptions`) selects which
    subnetworks the moves are tried for: with ``Subnetworks::AllShared`` also those that no summand computes yet (a saving that needs several
    summands to switch at once and that none of them gains from alone is found then), at the price of one move, which re-optimizes all the summands
    concerned, per shared subnetwork. Off by default for that reason.
  - ``release_moves`` (true): after each sweep, all summands that use the same intermediate are re-optimized at once, which ``acceptance``
    judges. An intermediate that is already paid for is free to every summand that uses it, hence none of them gives it up on its own, even
    if all of them have cheaper ways without it.

``ProgressiveFreeze``
  Fixes the factorization of the summands one after the other, the most expensive first (A. Hartono et al., ICCS 2006,
  `doi:10.1007/11758501_39 <https://doi.org/10.1007/11758501_39>`_). In every round the summand that is most expensive given what the fixed ones
  compute is selected, and among its factorizations of that cost the one is fixed that lowers the cost of the remaining summands the most (the
  unconstrained optimum, and for each subnetwork it shares with others the optimum that contracts it as a block). ``max_candidates`` limits the
  number of shared subnetworks that are tried per round (0: all).

``Genetic``
  A genetic algorithm (A. Engels-Putzka and M. Hanrath, J. Chem. Phys. 134, 124106 (2011),
  `doi:10.1063/1.3561739 <https://doi.org/10.1063/1.3561739>`_). A state selects one factorization out of a list of candidates for every
  summand. The best state is never lost, so the result is not worse than the best state it starts from. The options of
  :class:`sequant::opt::Genetic` are:

  - ``candidates``: which factorizations of a summand there are: every contraction tree (``All``, meant for testing), every tree that can be part
    of an optimum (``Dominant``, the default), the trees with at most ``max_blocks`` (2) separate shared subtrees (``Blocks``), or the most
    promising ones, built from at most ``beam_width`` (16) subtrees per set of tensors (``Beam``).
  - ``max_candidates_per_term`` (2 100 000) and ``max_candidates_total`` (20 000 000) limit the memory the candidates take (0: no limit).
    ``Dominant`` and ``All`` fail if a limit is exceeded.
  - ``population`` (20), ``generations`` (50), ``reproduction`` (2 children per member and generation), ``exchange`` (20 percent of the next
    generation not taken from the best), ``seed``.
  - ``tournament`` (3): a parent is the best of this many random members. Larger values favour good states and lose variety faster.
  - ``crossover``: ``Linked`` (default) keeps summands that share their largest subexpression together, ``Uniform`` treats each on its own.
  - ``mutation`` (50) and ``min_mutation`` (10): mutation probability of a child in percent in the first and the last generation.
  - ``genes_per_mutation``: mean number of changes per mutation (0: two, or one per thousand summands if that is more).
  - ``block_mutation`` (50): percent of the changes that switch a shared subexpression in all summands at once.
  - ``discovery`` (20 percent): with ``fuse`` and ``factor_moves``, how often a mutation also asks for a new factorization of one sum, as that sum
    is in the mutated state, and selects it, whether or not it pays off. ``discovery_bias`` (75 percent) is how often it picks among those that
    build on something factored; the others remain possible.
  - ``local_search`` (0): probability in percent that a child is improved until no move helps; the best state gets such a local search in any
    case, and improving children too costs run time and rarely finds more. ``local_search_moves`` selects the moves: best candidate per
    summand (``Terms``), switching a shared subexpression in all summands (``Shared``), or ``Both`` (default).
  - ``patience`` (20) and ``restarts`` (2): after ``patience`` generations without improvement the population is renewed, ``restarts`` times,
    then the search ends.
  - ``initial_states``: which optimizers provide the states to start from (``sequential``, ``coordinate_descent``, ``progressive_freeze``; all
    by default). The latter two can be slow for very large inputs.
  - ``time_limit``: seconds after which the evolution stops and the best state so far is taken (the run is then not reproducible). The setup
    of the candidates and initial states and the ``polish`` are not limited.
  - ``polish`` (true): finish with a coordinate descent.

Choosing a method
~~~~~~~~~~~~~~~~~

The following is what was measured on coupled-cluster residuals up to CCSDTQP and on internally contracted multireference equations of 5 000 to
90 000 summands; other expressions may behave differently.

- With closed-shell coupled cluster the choice hardly matters: all methods give the same cost up to a few parts in a thousand (without
  fusion) of that of optimizing every summand on its own with reuse. Fusion is what pays there (about 20 percent from CCSDT on).
- On the multireference equations the default ``CoordinateDescent`` is several percent above the best result. ``CoordinateDescent`` with
  ``block_move_options.subnetworks = AllShared`` closes most or all of that gap, at a few times the run time on large inputs; it is the first
  thing to try.
- ``Genetic`` is at least as good, and on some inputs (with density fitting) about one percent better than that. What it gains over the default
  descent comes from switching shared subexpressions in all summands at once (``local_search_moves`` ``Shared`` or ``Both``), not from the
  evolution of the population, so there is little reason to raise ``population`` or ``generations``.
- ``Genetic`` with ``candidates = Dominant``, ``Beam`` and ``All`` gives nearly the same result, at increasing cost in time and memory;
  ``Blocks`` is within a fraction of a percent of them and much smaller.
- ``ProgressiveFreeze`` is the fastest, and usually somewhat worse than the others.

With density fitting the number of factorizations grows quickly: on 90 000 summands ``Dominant`` (and ``All``) exceeded the default
``max_candidates_total`` of 20 million, and the optimization fails with an exception rather than truncating the set.

For very large inputs (tens of thousands of summands and more) use ``Genetic`` with ``candidates = Blocks``, only the ``sequential`` initial
state and ``polish = false``: on 90 000 summands this took about as long as the default descent (some 80 s on one core) and 4 GB, for a result
9 percent cheaper than that of the default descent on the summands that have a choice, and about as good as that of ``AllShared``, which took
five times as long. ``time_limit`` bounds the evolution, not the setup of the candidates and initial states. A candidate takes a few hundred
bytes (4.6 million candidates of 90 000 summands: under 2 GB on top of what the other methods need).

.. _optimize-global-fusion:

Fusing terms
~~~~~~~~~~~~

Summands with a common factor can be written as one product with a sum as a factor,

.. math::

   F\,R_1 + F\,R_2 \;\to\; F\,\bigl(R_1 + R_2\bigr),

which replaces a contraction by a (much cheaper) addition. Likewise, two such products whose sums agree up to a number are combined,
:math:`F\,S + G\,(c\,S) \to S\,(F + c\,G)`. Whether this pays off depends on the rest of the expressions: the fused term cannot use
a product of parts of ``F`` with parts of the individual ``R`` that another summand computes, so fusing can make the total more expensive. With
``GlobalOptimizationOptions::fuse`` the optimizer therefore treats every fusion as an alternative of the summands it replaces and keeps it only if
the total cost drops.

The alternatives come from :func:`sequant::opt::fusion_candidates`, which looks for common factors irrespective of the order in which the summands
are contracted: every way to split a summand into two operands counts (for summands of more than
``FusionCandidateOptions::max_factors`` tensors, 6, only those that set one tensor apart). This differs from :func:`sequant::opt::fuse` (see :doc:`fusion`), which
keeps the contraction order. The global optimization offers the search all of them; the function by itself keeps only the most promising ones per
summand (``FusionCandidateOptions::max_per_term``, 4). For other settings, pass it as ``rewrite_sum`` (below) with options of your choice and leave
``fuse`` off.

With ``fuse``, an (anti)symmetrizer that multiplies a whole result (:math:`\hat{S}` or :math:`\hat{A}` as a factor of the expression or of each of
its summands) is kept apart during the optimization and multiplied back onto the result. Since :math:`\hat{S} X` does not change if a term of
:math:`X` is replaced by its image under one of the permutations of :math:`\hat{S}`, common factors are looked for among the images of the terms as
well, which is where much of the gain for coupled cluster residuals comes from. Leave the symmetrizer on the expression to get this.

The search is greedy, so it works in two stages: it first settles the sums of one tensor in different index orders, then opens up all
alternatives. In each stage:

- ``CoordinateDescent`` selects or gives up one alternative at a time after each sweep (these moves are kept as the
  ``acceptance`` option says).
- ``Genetic`` starts from the results of the other methods and has one more gene for every alternative (selected or not), those its mutations
  discover included. Mutation flips it and
  crossover inherits it like the choice of a factorization; the terms of the side that is not selected do not contribute to the cost of a state.
  It has no stages.
- ``ProgressiveFreeze`` freezes the factorizations of the terms first (without any alternative), and then selects one alternative at a time
  until none lowers the total cost any more. Alternatives are therefore decided given the frozen factorizations of the other terms (the terms a
  move touches are re-optimized), not as part of the freezing order.

The number of alternatives grows with the number of terms, and every one of them is tried in every sweep, which makes fusion by far the most
expensive part of the optimization of large expressions.

Additions
~~~~~~~~~

The global optimization charges additions as exported code performs them, with every intermediate computed once. A
contraction that is used once, as a summand, writes straight into the sum and costs no addition. A value that is used more
than once is stored, and then added to every sum that has it as a summand; using it as a factor of a product costs none.
Every other summand of a sum (a plain or scaled tensor) takes one addition. This holds for all sums, those of the results
included. One addition into a tensor of :math:`\mathrm{size}` elements has the roofline cost of
:ref:`cost-model-roofline` with :math:`\mathrm{size}` FLOPs and :math:`2\,\mathrm{size}` elements to move,

.. math::

   \mathrm{cost} = \max\bigl(\mathrm{size},\ \beta\cdot 2\,\mathrm{size}\bigr).

Equal sums are formed once, whatever their indices are called. A sum factor of which only one summand is formed, because
an alternative took the others, is not charged.

Other alternatives for the summands
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Fusion is one built-in way of writing several summands as one product. ``GlobalOptimizationOptions::rewrite_sum``
(:type:`sequant::opt::SumRewriter`) adds further ones. The function is called for every sum, including those inside the replacements it proposes, and returns any
number of :class:`sequant::opt::SumAlternative`: the positions of the summands to replace and the product that replaces them. It may propose
alternatives that overlap; of those that replace the same summand at most one is selected. The optimization methods decide about them as about
fusion, and the result contains the replacements that lower the total cost.

- A replacement must be a product and the summands it replaces must be products.
- A factorization of more than two summands has to be proposed as such: replacements are not offered to the function together with the other
  summands of the sum they were proposed for.
- ``CoordinateDescent`` and ``ProgressiveFreeze`` select one alternative at a time and keep it if the total cost drops, so a gain that needs two
  selections at once is found by ``Genetic`` only.
- Two sums that are equal up to the names of their indices count as the same intermediate only if both are sums of one tensor in different index
  orders.
- With alternatives, products of two tensors are optimized (and counted in the report) as well.

Cost of the optimization
~~~~~~~~~~~~~~~~~~~~~~~~

The result is a local optimum of the moves above and may depend on the seed. The time is dominated by the single-term optimizations, which are
exponential in the number of tensors of one term (as for :func:`sequant::optimize`) and polynomial in the number of terms: at most
``max_iterations`` sweeps, each re-optimizing every summand once plus the block and fusion moves, i.e. about
:math:`O\bigl(\mathrm{iterations}\cdot(T + B\,T + G)\cdot 3^n\bigr)` for :math:`T` summands of at most :math:`n` tensors,
:math:`B` shared subnetworks and :math:`G` fusion groups, as an upper bound (see :doc:`/developer/global_optimization` for the derivation; it is
not a measurement). ``GlobalOptimizationReport`` also gives the cost of single-term optimization without and with common subexpression elimination
(``cost_single_term``, ``cost_single_term_cse``) as baselines. All costs of the report cover only the summands that there is something to
choose for (three tensors or more; two or more with fusion or ``rewrite_sum``), not the whole expression. It lists what was done (sweeps, accepted changes, block and fusion moves, costs before and after).
