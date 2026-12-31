Global optimization internals
=============================

This page describes how the global optimization that :func:`sequant::optimize` performs when ``OptimizeOptions::global`` is set
(``SeQuant/core/optimize/global_optimization.cpp`` and ``SeQuant/core/optimize/global/``) is implemented: the data
structures, the algorithms and the invariants they rely on. What is optimized, the modes and their options are described in the user guide
(:ref:`optimize-global`); the single-term optimizer it builds on is described in :doc:`cost_model`.

Overview
--------

``detail::global::optimize_jointly`` proceeds in these steps:

1. **Collect** (``Collector``): the summands of all roots are flattened into *terms* and the nesting of sums and products is recorded in a tree of
   *nodes*. The *alternatives* for the summands of each sum (fusion, ``rewrite_sum``) are added as inactive terms.
2. **Stage 1**: the terms are optimized one after the other, each against what the previous ones compute; ownership of the nodes is recorded.
3. **Stage 2**: the selected method improves the choice (coordinate descent, progressive freezing, genetic algorithm).
4. **Write back**: the roots are rebuilt from the terms (``rebuild``), skipping inactive terms, and the report is filled.

``optimize()`` hands it clones of the input and afterwards reorders the summands of each root as requested by
``OptimizeOptions::reorder``.

The objective is the cost of the *distinct* cost-bearing nodes of all active terms; this requires an additive objective function
(``ObjectiveProperties::additive``, checked first). Costs are exact integers (``cost_t``, see
:ref:`cost-integers`), so comparisons do not depend on rounding.

The code is split by responsibility (all but the first file are in ``global/``):

- ``global_optimization.cpp``: ``optimize_jointly`` itself, which validates the options and runs the steps above;
- ``structure.cpp``: collection of the input and write back;
- ``search_state.cpp``: ``SearchState``, the factorizations of the terms together with what they cost (see
  *Cost accounting* below), stage 1 and the alternative moves;
- ``coordinate_descent.cpp``, ``progressive_freeze.cpp``, ``genetic.cpp``: the methods of stage 2;
- ``detail.hpp``: the declarations they share.

Data structures
---------------

``Node`` / ``Structure``
  The tree of the input: a node is a sum (children: its summands), a term (children: the sum factors, in the order of ``Term::sub_labels``) or
  something that is left alone (``Other``, e.g. a constant). ``Structure`` holds the nodes, the terms and the alternatives.

``Term``
  A product of tensors, scalars and placeholders. ``flat`` is the product that is (re-)factorized (null for terms that are left untouched, and
  for inactive terms, whose input is kept in ``flat_saved``); ``result`` the current factorization (or the term with placeholders); ``nodes``
  the cost-bearing nodes of that factorization in pre-order (parents before children, root has parent -1) as returned by the cost model;
  ``owned``/``owned_cost``/``owned_children`` the nodes this term pays for and what they are computed from; ``site`` the sum it is a summand of; ``nets`` the canonical subnetworks of its factors that occur in at least two terms;
  ``sub_labels``/``sub_exprs``/``sub_placeholders`` the sum factors (see below); ``active``
  whether the term is part of the result, which it is exactly if all alternatives in ``needs`` are selected and none in ``unless`` is;
  ``externals`` the indices the term keeps, if they are declared (see below).

``Alternative``
  A product that can replace some summands of a sum. ``replacement`` is its term, and it is selected exactly if that term is active;
  ``conflicts`` are the alternatives of the same sum that replace one of the same summands; ``affects`` are the terms that name it in ``needs``
  (those of the replacement and below) or ``unless`` (those of the replaced summands and below).

``TermLattice``, ``Candidate``, ``SharedTable``, ``SharedNets``
  The data of the genetic algorithm (see below). The *lattice* of a term holds, for every subset of its tensors (a bit mask), the splits into two
  parts that a contraction tree may form it from, with the cost of each contraction, and the net id of the subset. A *candidate* is one
  factorization of a term reduced to what the search needs: its private cost and the sorted numbers of the shared nodes it computes, together with
  either its tree (as an evaluation sequence) or its result and nodes. ``SharedTable`` numbers the shared nodes densely and holds their costs, so
  that use counts are plain vectors. ``SharedNets`` is, per net that at least two places can compute, how many places there are.

Keys
  Two kinds of identities appear. A node's *structural id* (``sid``) identifies a computed subexpression: the canonical subnetwork of the node
  combined commutatively with the ids of its two children, so two nodes have the same ``sid`` iff common-subexpression elimination would merge
  them. The *net id* identifies only the canonical subnetwork (the set of tensors contracted, whatever the order within it); it is what block moves
  refer to. Both are interned by ``SubnetPool`` (``SubnetKey`` is the canonicalized colored graph of the subnetwork, compared by
  ``SlotCanonicalizationMetadata::equivalent``).

``Usage``
  The usage table maps a node key to the number of terms that own it and its cost; ``total`` is the sum of the costs of all entries and
  ``pool.available`` is always the set of keys with a non-zero count.

Placeholders for sums
~~~~~~~~~~~~~~~~~~~~~

A sum nested in a product cannot take part in the contraction order search, so it is replaced by a placeholder tensor with the indices of the
sum (``@__global_<hash>``), and its own summands become terms of their own. Terms with placeholders are optimized with the placeholder as a
tensor, and ``rebuild`` substitutes the (optimized) sum back, matching occurrences by the label and the slots (in order) of the placeholder tensor
that was made for each sum factor (equal sums share a label, see below).

External indices
~~~~~~~~~~~~~~~~

The indices of the head of a root (``ResultExpr``) and their protoindices are the *external* indices of the terms of the root:
``Term::externals``, which the single-term optimizer takes as the indices that stay open, in addition to those used once. This matters for an
index that several factors use but the head keeps. A sum factor keeps the indices that its placeholder carries: these are the externals of its own
summands. A placeholder carries the indices that the sum leaves open if the product is evaluated as written, plus those that the sum shares with
the other factors or the externals even if it uses them more than once (``placeholder_tensor``). An index name means one index throughout a product, so what two sum factors both use is shared by them, also where each
contracts it itself (as in tensor hypercontraction). Independent dummies of sum factors need distinct names.
A bare expression has no head: the externals
that the global optimization is given for it are the indices that it exposes (used once).

The label stands for the *value* of the sum (``sum_value``, ``global/sum_value.cpp``), which does not depend on the order of the summands, the names of
the indices or a common factor, so ``A B - C D`` and ``2 C D - 2 A B`` in two terms have the same placeholder. Every summand is identified with
``fusion::ValueTable`` as one product of all its tensors (hence whatever its contraction order), with the open indices of the sum told apart by their
position in a reference summand; the form of the sum is the sorted list of these identities with their coefficients relative to the reference. The
reference is one of the summands of the smallest identity; among several (a permutation sum has many), those are kept relative to which the slots of the
others are smallest, and of at most four of them the one giving the smallest form is taken, such that the work stays linear in the number of canonicalized
summands. The form records which open index is in a bra, ket or aux slot. The factor of a sum relative to the first one of its form moves into the
prefactor of the term (``Term::sub_scales``), and ``rebuild`` divides the summands of the sum by it, such that equal sums are exported identically and
common subexpression elimination merges them. Equal sums of tensors with symmetries can get different forms, which only misses sharing. A sum that
A sum within a summand is identified first, in the same way (the open indices of such a sum being those that are not contracted within it), and stands
for one tensor named after its form; without this, two sums that differ only by the names in a sum nested in them count as two, although the exported
code computes one. A sum that can't be identified (an operator inside a summand, or a slot that holds a proto index of an open index which the sum does
not leave open) is labelled by the hash of the expression and compared as written.

The single-term optimizer
-------------------------

``optimize_term`` runs the subset dynamic program of the single-term optimizer (``single_term_opt`` with the objective function selected in
the options) on the product ``Term::flat`` with a ``SubnetPool`` (``pool``):

* ``pool.available`` holds the keys of the nodes that are computed elsewhere. During the DP a node with an available key, and everything below it,
  costs nothing (the root of a term never does).
* ``pool.forced`` holds net ids that must be contracted as one block: a subset that partially overlaps a forced subnetwork is never formed.
* ``pool.seen_nets`` receives the canonical subnetworks (of two or more tensors) of the network that was optimized; this is how the candidate
  blocks of a term are found.
* ``pool.used`` receives the nodes of the chosen tree with their *true*, unshared cost; this becomes ``Term::nodes``.

For products of two tensors the pool is consulted as well (otherwise their single contraction could not be shared or
counted); without a pool they are left alone.

A term is optimized many times, so the tables of the DP (the open indices and footprints of the subsets and their canonical subnetworks) are kept in
``Term::dp_context`` (``pool.context``). They depend on the term only. What depends on the state of the search (the forced blocks, ``seen_nets``
and the DP itself) is renewed or redone in every run.

Cost accounting
---------------

* ``charged(t)``: the nodes of ``t`` that have to be computed, given ``pool.available``: a node is free if it is available or if its parent is
  free, and every key counts once. ``marginal(t)`` is their cost.
* ``claim(t)``: ``t`` becomes the owner of its charged nodes. The usage count of each key is incremented, a new key adds its cost to ``total``
  and becomes available. ``release(t)`` undoes this and returns the keys that no term computes anymore.
* ``share_subexpressions = false`` replaces every key by one private to the term (``own_key``), so nothing is ever available to another term.
* ``repair(worklist, exclude)``: terms that used a key that is no longer available (``users``: key -> terms with a node with that key) are
  released and re-claimed, i.e. they pay for it now. This can drop keys they had owned for others, so it proceeds as a worklist until nothing changes.

Additions
~~~~~~~~~

The total is meant to equal what the exported code costs with every intermediate computed once (``factorized_cost``, which
prices ``factorize()``), so additions follow from how often values are used, which is a property of the whole state:

* ``Structure::sum_charges`` has one ``SumCharge`` per sum, roots included: it charges one addition for every formed
  summand that is no contraction. Equal sum factors are formed once.
* ``Uses`` counts, per value, its uses as operand of another computed value and as summand of a sum. A value with one use
  costs no addition; with more, it costs one per use as summand. Of equal sums, the occurrence that has the value most
  often counts.

``claim`` and ``release`` update both counts in constant time per node, and every change is logged for rollback. The genetic
algorithm's ``Tally`` uses the same class, so its costs equal those of the search state.

The two can still differ where:

* a sum factor, not a contraction, has more than one use (e.g. a scaled sum that is a summand of its own as well as a
  factor elsewhere): ``Uses`` counts the values of contractions only;
* two sums begin with the same summands: the measure walks the binary tree of a sum and counts such a partial sum once,
  the search knows whole sums only;
* a computed scalar multiplies a contraction: the measure takes it to be part of that operation, the search charges it,
  as exported code mostly does.

Stage 1
-------

The terms are optimized in order, each against the nodes the previous ones own (``claim`` after each). The total after stage 1 is the
*standalone* cost of the report. Then ``net_terms`` (net id -> terms that contain it) is built from the canonical subnetworks seen during the
optimization; nets that occur in only one term cannot be shared and are discarded.

Coordinate descent
------------------

One *sweep* visits the terms in order. For a term: release it, optimize a candidate against everything that is available, and switch if the candidate's
``marginal`` cost is strictly lower than that of the current factorization. After switching, ``repair`` makes terms that relied on a node of the old
factorization pay for it, so the total may rise. Whether the switch is kept is up to the acceptance, else it is rolled back.

One ``Acceptor`` decides for every switch, block move and alternative move of every method. It keeps what lowers the total; while it is hot
(annealing, during the first ``sweeps`` sweeps of a stage) it also keeps what leaves the total unchanged and, with probability exp(-p/T), what raises it
by p percent, T = ``temperature * cooling^k`` in sweep k (with ``Annealing::Rule::Threshold`` it instead keeps what raises the total by less than T
percent, threshold accepting, G. Dueck and T. Scheuer, J. Comput. Phys. 90, 161 (1990), doi:10.1016/0021-9991(90)90201-B). With annealing, at most ``sweeps + max_iterations`` sweeps are run per stage, and every
kept move that reaches a new lowest total is remembered.

Why annealing matters: with strict acceptance the search is path dependent. Factor moves are taken greedily, ties and
near ties are decided by the order of the summands, and a move that is cheap early on can rule out a much larger gain
that no single move leads back to. The initial state and the order in which terms are visited are not what decides
this (neither changed the outcome when varied on CCSD); the choice among factorizations is. A hot sweep tries the
proposals in random order and can leave such a basin again.
The same randomness can lead away from a good greedy path, and the sweeps after the hot ones do not always find the way
back (as on CCSDT), hence annealing does not replace the strict search.

After each sweep, if ``block_moves`` is set, *block moves* are tried in the order of the number of terms that have the net (descending) and net
id: the terms that contain the net as a candidate block but do not compute it are re-optimized with the net in ``pool.forced`` and the result is kept if the
total dropped. Every alternative gets an *alternative move* (below). The sweep loop ends when a sweep changes nothing (and, with
annealing, is no longer hot) or after ``max_iterations``. The state with the lowest total at the end of a sweep (stage 1 included) is restored and returned.

By default (``BlockMoveOptions::Subnetworks::AlreadyComputed``) a block move is only tried for a net that at least one term computes already. A saving
that needs several terms to switch together while none computes the net, and none gains by switching alone, is therefore missed. Take ``A B C`` and
``D B C``, which alone are cheapest as ``(A B) C`` and ``(D B) C`` at 1600 operations each, while ``B C`` computed once (1000) and used by both
(800 each) costs 2600 in total: no single term switches, because the first to do so pays for ``B C`` alone, and no term computes ``B C`` to begin with.
``BlockMoveOptions::Subnetworks::AllShared`` tries a move for every shared net, which finds such savings. It is not the default because it re-optimizes
all the terms that have a net for each of them, which is expensive for large expressions.

If ``release_moves`` is set, *release moves* follow, the counterpart of the block moves: for every intermediate with at least two users (most
widely shared first) all users release what they own before the first of them is re-optimized, and the result is judged by the total. Without them an
intermediate that was worth computing for the terms that came first stays for good, as it is free to each user while the others still pay for it.

Then, with ``fuse`` and ``table_moves``, *table moves* are tried: the summands of every result, as they currently are, are read as one table of
contractions and contracted as sums with sums where the contractions are linearly dependent (the recombination of :func:`sequant::opt::factorize`, see
:ref:`fusion-recombination`), with the images of the summands under the result's symmetrizer. Summands of the outcome that are images of one another are
added up (``add_up_images``), as they are one intermediate in the exported code but not to the search. What differs from the current summands becomes
one alternative, which replaces them and is judged by the total like any other. Factoring out a common operand takes one operand at a time, hence cannot
reach such a form: a table of rank 2 whose three rows are all different needs two contractions, three after factoring.

Which table there is depends on how the summands are written, so a table move is tried (``table_move``) not only on the current summands but also
on those of the input, as they are and with the first or the last tensor of each contracted last (``TableForm``), and each in several ways of
grouping and orders of the summands, as the order decides which entries the others are expressed through. This reaches forms such as
``(A + B) (C + D) E + A D (F - E)`` for ``A D F + B C E + B D E + A C E``, where a canceling pair of products completes a product. Such a form has as
few contractions as others that are no cheaper, and pays only once the sums in it are factored, hence a table move is judged after that. As a
heuristic only the current summands are tried, one way, for results with more summands than ``max_summands_for_costly_moves``, which annealing gets
past. The same limit holds for rebuild moves, switch moves and the repair of joint factor moves.

With ``fuse`` and ``rebuild_moves``, *rebuild moves* go further (``TableForm::Rebuilt``): the summands of the input of a result are factorized and
recombined from scratch, by one round of :func:`sequant::opt::factorize` without its single-result moves, with several seeds and orders of the
summands, and the outcome replaces what differs in the current summands, judged like a table move. This is the large neighborhood search of P. Shaw
(CP 1998, `doi:10.1007/3-540-49481-2_30 <https://doi.org/10.1007/3-540-49481-2_30>`_) with a whole result as the neighborhood: what many moves have
built is given up at once, where these cannot undo it one by one. Without it, the other moves settle in states from which CCSDTQ residuals come out
several percent dearer than from ``factorize``. Only results with at most ``max_summands_for_costly_moves`` summands are rebuilt, which annealing gets
past.

A table or rebuild move is tried once the other moves have settled (and in the last sweep, and at random while annealing). Tried in every sweep, it locks the
terms into a table before their contraction orders have settled, which gave costlier results for coupled-cluster residuals. This is an order of
trial, not a restriction.

The result is rebuilt from the terms (``rebuild``), substituting every sum factor for its placeholder. There, and only there, dummy indices are
guaranteed to be unique within each product: moves name what they add apart as far as they need to reason about it, but any combination of
alternatives can put two sums into one product.

Alternatives and fusion
-----------------------

*Candidates* (``fusion_candidates``, ``optimize/fusion/candidates.cpp``): for every sum, each split of a summand into two operands (only single
tensors and their complements beyond ``max_factors`` tensors) is one edge of a :doc:`fusion graph <fusion>` with operands that are unordered sets of
tensors. A vertex with several summands is a common factor, and yields one alternative: the factor times the sum of the residuals. The most
promising vertices come first, ranked by the number of summands and the size of the contraction saved. The function by default lets a summand
take part in at most ``max_per_term`` of them; the global optimization lifts that limit, as the ranking can not tell which alternatives will pay off
together.

*Images*: for a sum that is the whole of a result with an (anti)symmetrizer, the candidates are collected a second time over every summand under
every permutation of the symmetrizer (with the sign of the permutation for :math:`\hat{A}`), at most one image of a summand per factor. Groups
whose members all share one permutation are images of groups found before and are left out. The others are not primary, so the search only moves
downwards with them.

*Common sums*: two candidates :math:`F S` and :math:`G S'` with :math:`S' = c S` also yield :math:`S (F + c G)`, as does a pair whose sums agree
only under a permutation of the symmetrizer, which then applies to the whole of the second candidate. Sums are compared term by term, independently
of the order of the terms and of the names of their dummy indices, after their number of terms and tensor labels agree under no permutation yet.
Each candidate is combined with a bounded number of others, such that the number of results grows linearly. This is done once: the results are not
combined again. Like images, these candidates are not primary.

*Factor moves*: the candidates above are made from the summands of the input, once. ``factor_proposals`` makes them again from the summands of a
sum as they currently are, for the roots and the sums inside terms: the selected replacements in place of what they replace, with every sum factor
treated as the tensor that stands for it. The stand-ins are then replaced by the sums they stand for (the first sum of each label,
``Structure::stood_for``, with its dummy indices renamed away from all others), and each candidate that the sum does not have yet becomes an
alternative for the summands as written that it covers. ``SearchState::factor_moves`` adds one at a time, selects it and, unless the acceptance
keeps it, rolls both back. ``rewrite_sum`` is not asked, as it does not know the stand-ins. Sums with proto indices are left out.

No move is excluded by a heuristic; heuristics only decide what is tried first. Proposals that involve something factored come first, those that
don't are deferred to the second stage (``factored_first``), as they compete with the former for the same summands and a greedy search that takes
them early ends up dearer. A hot annealing sweep disregards this at random (``Annealing::exploration``).

*Joint factor moves*: an intermediate that several sums use is only gone once none of them does, so factoring one sum saves nothing and every single
move is rejected. ``SearchState::joint_factor_moves`` therefore collects, of all sums, the alternatives that are not selected and the proposals, and
groups those that take the same tensor out, the same sum out, or the same factors altogether, and replace summands that compute the same value
(and, more coarsely, all that share one of these regardless of values). A group is selected under one checkpoint and judged by the total alone. The grouping is a heuristic, hence by coarse keys: a wrong member
only makes a group fail. Two sums of a group can be factors of one product (also through nesting), hence each new alternative avoids the dummy
indices of those added before it.

*Repair*: a group can only pay off once what it leaves over is factored anew, e.g. when it gives up a factorization that covered more summands. A
group that is rejected is therefore applied once more, its sums are factored again (``repair_sum``) and the total is judged after that. As this
proposes for whole sums, its cost grows quadratically with their size (see `Scaling`_). It is restricted to groups whose sums have few summands,
unless an annealing sweep gets past that, which it does the more rarely the larger they are.

*Rejected groups*: most groups that did not pay do not pay when they come up again, and each takes a repair to find that out. A group that has been
rejected is therefore left out of the following sweeps and tried again once the search has settled, unless the total is what it was at the rejection
(``retry_joint_factor_moves``). Groups are told apart by what they take out of which sums. A hot annealing sweep tries rejected groups right away
with probability ``Annealing::exploration``. On coupled-cluster residuals about 70% of the groups had been rejected before, took most of the time of
the joint moves and brought at most 0.02% of their gain.

*Switch moves*: going from one choice of factors to a better one can take several switches, none of which pays alone: two factors have to take the
place of one, or the one taken first has to make way for a factor of more summands, which it then sits inside. ``SearchState::switch_moves``
selects an alternative although others are in its way, offers the alternatives that replace what those leave over, repairs the sums inside the new
one, and judges only the outcome (a ruin-and-recreate move, cf. G. Schrimpf et al., J. Comput. Phys. 159, 139 (2000),
doi:10.1006/jcph.1999.6413). Coordinate descent tries switch moves only once its other moves have settled, and in its last sweep: there are
very many of them to try, and early ones lead the greedy moves elsewhere. Annealing gets past that.
Like the repair of joint moves, they are restricted to sums with few summands, which annealing gets past too.
As a heuristic, a switch move that was rejected at the current total is skipped, unless a hot annealing sweep tries it all the same. Mostly nothing has
changed for it then, although proposals may have appeared since.

A move made of several steps orders the terms it brings back a second time before it is judged (``alternatives_move``), as a term that is ordered
early knows nothing of what those after it compute.

The new terms inherit from the term with the sum which alternatives they need and which take them out.

*Alternatives*: the collector adds the replacement of every alternative as an extra summand child of the sum. The terms of the replacement, including
those of the sums inside it, need the alternative and start inactive (``flat_saved`` set, ``flat`` null); the terms of the replaced summands are
taken out by it. These two conditions are all that nesting and overlap take: an alternative inside another one only has an effect while the outer
one is selected, and selecting one gives up those in conflict. Fusion is
one source of alternatives, ``GlobalOptimizationOptions::rewrite_sum`` the other; with either, a replacement can consist of just one tensor and a sum. The sum factor of a replacement is a placeholder like any other nested sum.

Which summands of a sum are formed changes with the selection, and a single one of a sum factor is not formed as a sum at
all. What a sum costs (``charge_sums``) is hence determined from the current selection, in ``SearchState`` as well as for
every genome of the genetic algorithm.

*Alternative move*: the alternative is selected (giving up the selected ones in conflict) or given up; the affected terms that are no longer
active are released, those that become active are optimized and claimed. Terms that relied on released nodes are repaired. The move is kept only
if the total dropped; otherwise everything is restored (terms and usage) from the journal. A move re-prices only the variable sums that its
alternatives can change (``Alternative::charges``).

*Stages*: a greedy search that selects a large fusion early can end up worse than without it. The alternatives that only add one tensor in
different index orders, and those of ``rewrite_sum``, are ``primary``. Coordinate descent and progressive freezing run with these alone until
nothing changes, then with all of them; the best state seen is kept, so the second stage cannot lose what the first one found.

Fusion is by far the most expensive kind of move, as every candidate tried re-optimizes the terms it touches, and most
candidates are tried and rejected again in every sweep. Hence ``optimize_term`` keeps, for every term, its last result
together with what the single-term optimizer asked about the computed subnetworks (``SubnetPool::Queries``). Nothing
else that the optimizer reads changes during a search, so the result is reused whenever the answers are the same. A
query may concern a subnetwork that has no structural id yet; it is recorded as such, as it can get one and be computed
later.

For random sums of products of three tensors, with factors shared by a number of terms that grows with the sum,
coordinate descent took 1.6 s for 2,000, 11 s for 8,000 and 64 s for 32,000 terms, against 0.1 s, 0.4 s and 1.9 s
without fusion, and lowered the cost by 6 to 10% (one thread of a 2026 workstation, ``RelWithDebInfo``).
For 100,000 terms it took 3 minutes and 6 GB of memory.
:func:`sequant::opt::fuse` alone, which keeps the orders of contraction, is much cheaper (:doc:`fusion`).

The journal
-----------

A tentative move (block move, alternative move, a switch of a guarded sweep) sets ``journaling``. Before ``claim``/``release``/``set_owned`` change a usage
entry, ``touch`` stores its previous state (or its absence) once, and ``note`` stores the ownership of every term whose ownership changes.
``rollback(old_total)`` puts all of this back, so the state is *exactly* the one before the move whatever the order in which terms claimed
the nodes (the cost stored for a key is that of its first claimant). Terms' ``flat``, ``result``, ``nodes`` and ``active`` are restored from copies kept by the move.

Progressive freezing
--------------------

All terms are released first; nothing is computed until a term is fixed. ``base[t]`` is the cost of ``t`` given what is fixed (initially on its
own). In every round the open term with the highest ``base`` (first on ties) is selected. Its candidates are its optimum and, for each of its shared nets
(at most ``max_candidates``), the optimum with that net forced, if it costs the same as the optimum and has a different set of nodes. If there is more
than one candidate, each is evaluated by temporarily making its nodes available and summing, over the open terms that share one of its nets, the
reduction of their ``base``; the candidate with the largest reduction (the optimum on ties) is fixed (``claim``). ``base`` of the affected open terms is recomputed.
The alternative moves run afterwards until none is accepted,
in the two stages described above. The result is compared with the stage-1 state and the better one is kept.

Genetic algorithm
-----------------

*Candidates* (``candidates.cpp``). The single-term DP gives out the *lattice* of a term (``SubnetPool::lattice``): for every set of its
tensors the splits a tree may form it from and their costs. A subnetwork is *shared* if at least two places (subsets of the tensors of a term) of
all lattices have it, as are all its parts, so that nothing above a subnetwork that is not shared is shared. A candidate is the pair of its
*private* cost (of the nodes that are not shared) and the set of its shared nodes (by ``sid``, numbered densely in ``SharedTable``). A dynamic
program over the lattice builds them, keeping per set of tensors (``Genetic::Candidates``):

- ``All``: every tree;
- ``Dominant``: for every set of shared nodes the tree with the least private cost; of the trees of a set that is not shared, ``T2`` is dropped if
  ``private(T1) + cost(S1 \ S2) <= private(T2)`` for another ``T1`` (``S``: the shared nodes), and every tree whose private cost exceeds the
  optimum of the term on its own. Neither can lose an optimum: exchanging ``T2`` for ``T1`` in any state does not raise its cost, as whatever
  is above the two trees is not shared;
- ``Blocks``: as ``Dominant``, but only trees with at most ``max_blocks`` maximal shared subtrees, and only the cheapest tree of a shared set of
  tensors;
- ``Beam``: as ``Dominant``, but only the ``beam_width`` best, ranked by private cost plus the cost of every shared node divided by the number of
  places that have its subnetwork.

The descent's factorization and the optimum of the term on its own are always candidates. A candidate of the enumeration keeps its tree as an
evaluation sequence; ``materialize`` turns that of the winner into the result and nodes of the term.
*State*: one candidate per term plus one flag per alternative; its cost sums the private costs of the terms that are active given the flags and
the cost of every shared node that one of them uses. ``normalize`` gives up flags that conflict with an earlier one or lie inside an alternative
that is not selected, so that equal states have equal genomes. ``Tally`` holds the use counts, so that exchanging the candidate of one term
costs the size of the two candidates.

*Initial states*: the results of the sequential optimization, the default coordinate descent and progressive freezing (``initial_states``), the
"every term on its own" state, states near the best of these and random ones.

*Generation*: parents are chosen by tournament. ``Linked`` crossover takes the genes of all terms whose costliest shared node in the second
parent is the same from the same parent. A mutation makes a random number of changes, each either a *block* change (all terms that can compute a
random shared node take their best candidate with, or without, it) or a change of one term or alternative flag (selecting one gives up those in conflict). With ``Blocks`` and ``Beam`` a changed
term may also run the single-term DP against what the others use and add the result to its candidates. A child may be improved by *local search*:
best responses term by term, and switching single shared nodes on or off in all terms, which finds what needs several terms to change at once.
Parents and children are sorted by cost (ties by genes), duplicates removed, and the next generation consists of the best states except for
``exchange`` percent drawn at random from the rest; the best state is always kept. Without improvement for ``patience`` generations all but the
best quarter is renewed, ``restarts`` times, then the search stops.

*Discovery*. A mutation may also ask for a factor proposal (``SearchState::discover``: a sum picked at random, as it is in the child) and note it
on the child. The genes of a generation are fixed, so these are added after breeding: every individual is written to the terms, the proposals
become alternatives (``adopt``, renaming dummy indices once more, as others may have been added), the candidates are enumerated anew — a new term
can make a subexpression shared that was private before, and the costs must stay exact — and every individual is read back, with the new
alternatives of a child selected. Only the order of attempts is heuristic (``discovery_bias``); any proposal can be drawn.

The winner is improved by local search, written back to the terms, and finished off by a coordinate descent (``polish``). This last local
search does most of the work on coupled-cluster-like inputs, which is why children are not searched by default (``local_search``).

The number of changes made to derive the states near the best one is proportional to the number of terms divided by the changes per mutation, so
that setting up a population stays linear in the number of terms.

Randomness and determinism
--------------------------

Annealing and the genetic algorithm draw from a ``std::mt19937_64`` that is seeded with ``seed`` or, if not set, with a random device; the seed is returned in the report.
Ties are broken explicitly where the order of a container would otherwise matter (the order of block moves, equal genomes), so that equal inputs and seeds give equal results.

``Restarts`` are a wrapper around all of this (``search_jointly`` in ``optimize/optimize.cpp``), hence work alike for
every method and acceptance. Each run gets its own clone of the expressions, made before any run starts, as
expressions fill caches when read. A further run differs from the first in the order of the summands of every sum,
which decides ties and near ties, and in the seeds; both are drawn from a generator seeded with the seed of the restarts
and the number of the run, so that neither depends on the number of runs or threads. The cheapest run by
``cost_global`` is taken, the first of those with equal cost.

Termination
-----------

All moves are accepted only if the total strictly drops (annealing: with the probabilities
above during the hot sweeps, of which there are finitely many). The total is a non-negative integer, so the number of accepted changes is finite. Sweeps are in addition limited by ``max_iterations``; ``repair`` has a
guard against non-termination.

Scaling
-------

Notation: :math:`T` terms, at most :math:`n` tensors in a term, :math:`G` alternatives (e.g. fusion groups), :math:`B` shared subnetworks (block candidates).
These are upper bounds derived from the algorithm, not measurements; actual runtimes depend on how much repairing a move triggers.

* One run of the single-term DP over :math:`n` tensors enumerates the bipartitions of all subsets, :math:`O(3^n)` cost evaluations (each a pool
  lookup, expected constant time) and :math:`O(2^n)` memory. Re-optimizing a term costs the same number of cost evaluations but reuses the tables,
  so that memory is held for every term.
* Stage 1: :math:`O(T\,3^n)`. A sweep: :math:`T` re-optimizations, :math:`O(T\,3^n)`, plus repairs. A single repair can cascade over all terms
  (worst case :math:`O(T\,3^n)` per accepted change).
* A block pass re-optimizes, per shared subnetwork, the terms containing it: :math:`O(B\,T\,3^n)` in the worst case. A fusion pass re-optimizes the
  members of or the fused term of every group: :math:`O(G\,3^n)` plus repairs.
* In total at most ``max_iterations`` sweeps: :math:`O(\mathrm{iter}\,(T + B\,T + G)\,3^n)`, polynomial in :math:`T` and exponential only in the
  number of tensors of a single term, as for the single-term optimizer. A move needs memory proportional to the nodes it touches (journal).
* **Quadratic in the size of a sum:** the repair of joint factor moves. A rejected group tries every unused alternative and every factor proposal of
  its sums again, :math:`\Omega(s)` moves for a sum of :math:`s` summands, and the number of groups grows with :math:`s` as well. The bounds above do
  not include this. It dominates the run time where it applies, hence ``max_summands_for_costly_moves``. Switch moves fall under the same limit, as
  they too try a number of moves that grows with :math:`s`, each with repairs; no bound has been derived for them.
* Progressive freezing: :math:`T` rounds, each re-optimizing the selected term for its optimum and up to ``max_candidates`` forced variants, and for each
  candidate the open terms that share its nets: :math:`O(T\,(1 + C)\,T\,3^n)` with :math:`C` the number of candidates.
* Genetic algorithm: the enumeration of the candidates visits, per term and set of tensors, all pairs of kept subtrees of every split, and compares
  them for dominance. A child costs :math:`O(T)` candidates of :math:`s` shared nodes each; a local search pass over the shared nodes costs
  :math:`O\bigl(\sum_S u_S\,c\bigr)` for :math:`u_S` terms that can compute node :math:`S` and :math:`c` candidates per term.
* Finding the fusion groups of a sum with :math:`s` summands of :math:`k` tensors: :math:`s\,k` candidates, one network canonicalization each, then
  hashing into groups. The canonical form of a permutation sum compares every summand as a possible reference, :math:`O(s^2 r\log s)` for tensors of
  rank :math:`r`; such sums are small in practice.
