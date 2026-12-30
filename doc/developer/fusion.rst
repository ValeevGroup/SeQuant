Fusion internals
==================

This page describes how :func:`sequant::opt::fuse` (``SeQuant/core/optimize/fusion.hpp`` and
``SeQuant/core/optimize/fusion/``) works. What it does and how to use it is described in :doc:`/user/guide/fusion`.

The problem
-------------

Every term of a sum is a number (times variables, times a symmetrizer) times a binary tree of tensors, its *evaluation
order*. Its root contracts two values, the *operands* :math:`L` and :math:`R`. Fusion picks for every term at most one of
the two as the common *factor* :math:`F` and replaces all terms that picked the same factor by the single product
:math:`F (R_1 + R_2 + \dots)`. The tree below each operand stays as it is.

With :math:`C_t` the cost of the root contraction of term :math:`t`, :math:`C_F = C_t` that of contracting :math:`F`
with the sum, and :math:`a_{t}` the cost of adding the other operand of :math:`t` to that sum, the cost to minimize is (:math:`a_t` does
not depend on the other summands: a sum is formed one addition at a time, so whether it runs in cache is independent of
their number)

.. math::

   \sum_{F \text{ taken out}} C_F \; + \sum_{t \text{ fused}} a_t \; + \sum_{t \text{ not fused}} C_t .

Throughout, the running example is

.. math::

   A_{i a} B_{a j} + A_{i b} C_{b j} + D_{i a} B_{a j} + D_{i c} C_{c j} .

Steps
-------

``fusion::make_term`` splits each summand into coefficient and evaluation order; a flat product is read from left to
right, as ``binarize`` does. Then, repeatedly:

1. build the fusion graph of the sum (``make_fusion_graph``),
2. choose the factors (``choose_fusions``),
3. replace every group of terms by one term, whose second operand is a new sum (``SumPool``),

until no factor pays off. Finally the sums formed are fused the same way, each once, and the expression is written out.

When are two factors the same?
--------------------------------

``ValueTable`` assigns equal ids to equal values. A value is identified by

- the canonical graph of the tensor network of *all* its tensors (``TensorNetwork::canonicalize_slots``), which makes the
  names of dummy indices and the permutational symmetries irrelevant; the phase this implies is kept alongside;
- the ids of its two operands, so that :math:`(AB)C` and :math:`A(BC)` differ: fusing them would change the order of
  contraction of one of them;
- the kinds of slot (bra, ket, aux or proto) of its open indices;
- a distinct color per external index, so that :math:`A_{ia}` with :math:`i` external never matches :math:`A_{ja}` with
  :math:`j` external. Indices that are contracted with the rest of the term are interchangeable.

Terms may only be added if their *residuals*, the other operands, have the same open indices. A vertex of the fusion
graph is therefore a factor *together with* the interface of its residual: which of the factor's slots it contracts and
in which kind of slot, and which externals it carries on its own.

The fusion graph
------------------

Vertices are factors and every term is an edge between its two operands. In the running example:

.. code-block:: none

   A ------ B
     \    /
       \/          four vertices A, D, B, C
       /\          four edges, one per term
     /    \
   D ------ C

A choice of factors assigns every edge to one of its ends or to neither, so two groups can never claim the same term.
The idea of this graph is taken from the optimizer of `Gristmill <https://github.com/DrudgeCAS/gristmill>`_ (J. Zhao,
with G. E. Scuseria); since the order of contraction is fixed here, every term is exactly one edge, and no maximal
bicliques have to be enumerated. The same covering problem is known for polynomials as the extraction of kernels, see
A. Hosangadi, F. Fallah, R. Kastner, *IEEE Trans. Comput.-Aided Des.* **25** (10), 2006. Operation minimization of tensor
contraction expressions, including pairwise factorization, was studied by A. Hartono et al., ICCS 2005,
`doi:10.1007/11428831_20 <https://doi.org/10.1007/11428831_20>`_.

Choosing the factors as a minimum cut
---------------------------------------

Let :math:`y_F \in \{0, 1\}` say whether :math:`F` is taken out. An edge between :math:`u` and :math:`v` then costs

.. list-table::
   :header-rows: 1

   * - :math:`y_u, y_v`
     - 0, 0
     - 1, 0
     - 0, 1
     - 1, 1
   * - cost
     - :math:`C`
     - :math:`a_u`
     - :math:`a_v`
     - :math:`\min(a_u, a_v)`

and every vertex taken out costs :math:`C_F` once. Here :math:`a_u \le C` may be assumed: a term whose summand would
cost more than the term itself is simply left unfused.

A function of binary variables that is a sum of such pairwise terms can be minimized as a minimum s-t cut if each term
is submodular, :math:`f(0,0) + f(1,1) \le f(0,1) + f(1,0)`. Here it is the opposite,
:math:`C + \min(a_u, a_v) \ge a_u + a_v`. But if the graph is *bipartite*, the variables of one of its two parts can be
replaced by their complements, which swaps the two sides of the inequality. Hence bipartite components are solved
exactly in polynomial time: for a vertex of the first part "taken out" means "on the sink side of the cut", for the
other part "on the source side". See J.-C. Picard, H. D. Ratliff, *Networks* **5**, 357 (1975),
`doi:10.1002/net.3230050405 <https://doi.org/10.1002/net.3230050405>`_ and V. Kolmogorov, R. Zabih, *IEEE Trans.
Pattern Anal. Mach. Intell.* **26**, 147 (2004),
`doi:10.1109/TPAMI.2004.1262177 <https://doi.org/10.1109/TPAMI.2004.1262177>`_. The maximum flow is found with the
algorithm of E. A. Dinic, *Soviet Math. Dokl.* **11**, 1277 (1970).

The graph is bipartite whenever the two operands of every term have different interfaces, which is the usual case for
terms with external indices. Components that are not bipartite, which mostly arise from scalar expressions, are solved
by enumeration if small and greedily otherwise; ``FusionStats::inexact_components`` counts the latter.

Since :math:`C_F = C_t`, taking a factor out of a single term never pays, and the cut never does. A group is replaced
only if it is cheaper under the full price of forming the sum, which also charges every distinct tensor.

In the running example, taking out :math:`A` and :math:`D` (or, equally well, :math:`B` and :math:`C`) costs
:math:`2C + 4a` instead of :math:`4C`. Among several optimal choices the cut with the smallest source side is taken,
which resolves such ties the same way everywhere.

Sums, recursion and products of sums
--------------------------------------

The first round gives :math:`A (B + C) + D (B + C)`. The two sums are equal, but were formed separately, with different
names for the summed index. ``SumPool`` brings every sum into a canonical form:

1. canonicalize each summand with the open indices of the sum uniformly colored;
2. take the orders of the open indices in the summands with the smallest value id as candidates;
3. for each candidate, color the open indices by their position, canonicalize all summands, add up equal ones and
   divide all coefficients by the first; keep the smallest of these lists.

Equal lists are one sum, which is then represented by a tensor without symmetry, ``@__fusion_<n>``. Differences in an overall
factor or sign go into the coefficient of the term. The second round sees two terms with the common operand
``@__fusion_0`` and gives :math:`(A + D)(B + C)`: a single contraction.

Each round reduces the number of terms, so the process ends. When no factor pays off any more, the summands of every
sum are fused by the same procedure, with the open indices of the sum as externals.

Looking ahead
---------------

The cut judges a choice by the current round alone: the contraction with the sum and the additions that form it, with
the residuals taken as they are. This hides what can be fused afterwards, among the new terms and within the new sums,
and it cannot tell apart choices that cost the same. With ``FusionOptions::lookahead`` set to :math:`d > 0`, each
connected component of the fusion graph is decided on its own, among

- the minimum cut, either taking out only the groups that pay off right away or all of them,
- the minimum cut with the largest source side,
- taking out the factors of one part of the bipartite component only, for either part,
- and leaving the component alone.

Each is applied to the terms of the component, which are then fused to completion with look-ahead :math:`d - 1`, and
priced including what is gained within the sums they use, which are fused as they will be written out. The cheapest
result is kept. The price of a sum depends only on the sum itself, with equal summands added up, not on how it came
about. Applying only one part is what
finds a product of sums: it turns :math:`AB + AC + DB + DC` into :math:`A(B+C) + D(B+C)`, where the next round sees two
terms with a common factor. So no separate recognizer for such grids is needed. A factor that is itself a sum is formed
once instead of once per term that it is taken out of, which the price of a group accounts for.

The number of choices per component and round is bounded, but components that keep several rounds busy are tried anew
in each of them. On the coupled-cluster residuals up to CC4 and on the random sums
of the benchmark it gained next to nothing, hence it is off by default. It does not price that a sum formed by several
terms would be computed once by common-subexpression elimination.

Squares
---------

:math:`XX + 2XY + YY = (X+Y)^2` cannot be reached with the distributive law alone: it splits :math:`2XY` between the two
factors. Each round therefore first looks for components of the fusion graph that are a square. That requires a term
:math:`XX` for every factor of the component (a loop in the graph). With :math:`\lambda` the coefficient of one of them,
:math:`S` is read off the terms that contain :math:`X`: they share that factor, so that the slots of their other factors
correspond, and every other factor :math:`Y` enters :math:`S` with its coefficient in :math:`XY` divided by
:math:`2\lambda`. The candidate is accepted only if :math:`\lambda S S'`, expanded, reproduces the terms of the component,
which covers the remaining coefficients, the wiring of the factors and their phases. Only components of at most 16
factors are checked, as the expansion is quadratic in their number.

Such squares are rare. They arise where the two operands of a contraction can trade places, as in the density-fitted
:math:`\sum_x (\sum B^x t)^2`.

Volatile tensors
------------------

With ``FusionOptions::is_volatile_leaf`` the cost of a contraction or sum is multiplied by ``volatile_weight`` if any
value it uses contains a volatile tensor, directly or within a sum formed earlier. A vertex of the fusion graph then also
records whether the residuals are volatile, such that constant and volatile residuals are summed separately: adding them
up would make the constant part be formed again in every evaluation.

Writing out the result
------------------------

A residual is renamed to go with the indices of the factor that is kept, and dummy indices that the two would share are
replaced by fresh ones. When the placeholder tensors are expanded into their sums, the dummy indices of a sum also have
to avoid those of the other sums in the same product.

Cost of the algorithm
-----------------------

Each round canonicalizes a number of networks proportional to the total depth of all trees, and no step compares all
pairs of terms. The general bound of Dinic's algorithm is :math:`O(V^2 E)`; on fusion graphs it is fast in practice. The
benchmark ``fuse_random_sum`` (``benchmarks/optimize.cpp``) takes 0.04 s for 1,000, 0.4 s for 10,000 and 4.4 s for
100,000 terms of two factors, with a peak memory of 0.7 GB (one thread of a 2026 workstation, ``RelWithDebInfo``). With
a look-ahead of one or two the latter takes 12 s and 1.2 GB.

Known limitations
-------------------

- Without look-ahead (the default) the choice of one round does not account for what can be fused afterwards. In
  particular a product of sums is missed if taking out one side alone does not pay. With look-ahead only the choices
  listed above are tried, component by component.
- Terms are only split for squares that make up a component of their own. A square among further terms of the same
  factors is not found, since there are in general many ways to split a coefficient, of which only particular ones make
  residuals equal. A square is also not found if its terms carry scalar variables or a symmetrizer, or if two of them
  are equal and have not been added up.
- A term whose value is also needed as an intermediate elsewhere is priced as if fusing it saved its contraction;
  :func:`sequant::opt::fuse` does not know what else is computed.
- A ``Symm`` leaf is not re-oriented to make two residuals agree; such terms stay apart.
- The size of the sums formed is not limited.

Representatives under a symmetrizer
-------------------------------------

The fusion graph sees one way of writing each term. Under :math:`\hat S` (or :math:`\hat A`) a term has one for every
permutation of the operator, and they differ in which index of an operand is external, hence in which terms share a
factor. ``representatives.cpp`` chooses among them by simulated annealing (Kirkpatrick et al., *Science* **220**, 671,
1983): a move rewrites one to three terms, adds up the terms that became equal, and is scored by
``FusionStats::cost_after``. The score repeats the steps of :func:`sequant::optimize` (single-term optimization, the
reordering of the summands, then fusion), as all of them influence the result.

Two points matter:

- Terms are optimized and returned in canonical form. Among equally cheap contraction orders of a term the optimizer
  takes the first, which depends on the order of the factors and the names of the dummy indices, and fusion depends on
  that order.
- The search is not exact and every move fuses the whole sum, so its run time grows with the square of the number of
  terms.

Factorization without a fixed order
-------------------------------------

:func:`sequant::opt::fuse` and the global optimization start from one order per term and repair it. ``factorize.cpp``
does not fix any order before the factors are chosen (operation minimization as studied by A. Hartono et al., see above).
Its parts live in ``optimize/factorize/``: the identities of tensor networks and the prices of contractions
(``network``), the orders of contraction of a term and the factorization of one sum (``level``), the contractions of
sums with sums (``recombine``), the cost with every intermediate computed once (``cost``) and the moves that improve the
results (``search``). The rounds over all results are in ``factorize.cpp``.

The cost by which whole results are compared is that of the code exported for them after common-subexpression elimination:

- Two values are the same if they agree up to the names of their indices and a numerical or variable factor; each is
  computed once, and the factor costs nothing.
- A contraction whose value is a term of one sum only is accumulated into that sum, which costs no addition.
- Every other term of a sum costs one addition: a tensor of the input, and every use of a value that is stored because
  something else uses it too.
- A computed scalar factor, such as a fully contracted product or a sum of variables, costs what forming it takes and
  nothing more: it multiplies within the operation on what it scales. Exported code falls short of this in some cases,
  see :doc:`export`.
- Symmetrizers are not counted.

For a sum:

- Every subset of the tensors of every term, and of every permuted form of a term under a symmetrizer, is a candidate
  factor. Candidates are grouped by their value (the value table of the fusion graph) together with the way the rest of
  the term is connected to it.
- A group is worth the cost of its terms evaluated on their own, each in its cheapest order, minus the cost of forming
  the factor once, adding up the residuals and contracting the two. The group worth most is taken, its terms are removed,
  and the next one is chosen, as in the greedy method for set cover.
- The residuals of a group form a sum of their own, which is factorized in the same way. Equal residuals are added up
  first, which is where permuted forms cancel or merge.

*Preferring H̄-like intermediates.* D. A. Matthews and J. F. Stanton (*J. Chem. Phys.* **142**, 064108 (2015),
`doi:10.1063/1.4907278 <https://doi.org/10.1063/1.4907278>`_) form intermediates that look as much like elements of the
transformed Hamiltonian as possible, a philosophy they credit to the groups of R. J. Bartlett and H. F. Schaefer. Such an
element is a sum in which every term has one tensor of the Hamiltonian, contracted with amplitudes, and arises when the
factor taken out consists of amplitudes only. Given ``OptimizeOptions::is_hamiltonian_tensor``, the third greedy trial of
the first round takes every group whose factor has no such tensor before any other one, half of the random trials weight these
groups up, and the factor moves of the global optimization try them first. All groups remain available, and the cheapest
result is kept as before.

.. _fusion-recombination:

Every factor taken out this way is one tensor network, contracted with a sum. The hand-factorized coupled-cluster
equations also contract sums with sums, as in :math:`(2t - t') V` (D. A. Matthews, J. F. Stanton, *J. Chem. Phys.*
**142**, 064108 (2015), `doi:10.1063/1.4907278 <https://doi.org/10.1063/1.4907278>`_). These are found afterwards, in
every sum of the factorized expression, the inner ones first (``recombine``):

- A summand is a contraction of two operands. One that is a single tensor network is the left operand :math:`L`, the
  other one is expanded into tensor networks :math:`R_j`.
- Contractions with the same pattern (the same external indices together, the same number of them on either side and the
  same kind of contracted indices) are the entries of one table. Contracted and external indices are renamed to common
  names; the bijection onto the names of the external indices is the *placement* :math:`p` of the contraction. The table
  has a row per :math:`(p, L)` and a column per :math:`R_j`.
- In the outermost sum of a symmetrized result, a contraction and its images under the symmetrizer are the same value.
  One placement among the images stands for all, such that their rows are added up; images that would rename an
  index which both operands have are not used. Without a symmetrizer every
  placement keeps its own rows.
- A contraction of a sum of left operands with a sum of terms, added with some weight for each placement, is a table of
  rank one whose columns are products of weights of placements and factors of left operands. Every vector that is
  confined to one placement or to one left operand is such a product. These are found by exact rational elimination in
  the space spanned by the columns, and as many as the rank of the table are chosen, the sparse ones first. With a single
  placement this is the plain rank of the table. Directions that are not confined in either way are not searched for, and
  if the confined ones do not span the columns, the rest is taken placement by placement.
- Some terms fit more than one cell of a table, such as :math:`t \, (t g)` with either amplitude on the left, so that
  their coefficient can be divided between the cells. If the columns without such terms span less than the whole table,
  the shares that make every other column a combination of them are the solution of a linear system. It is solved
  exactly, what it leaves open stays where it is, and the result is used if it gives fewer contractions. Only the full
  reduction to the rank of the unambiguous columns is attempted, and not for tables of more than 4096 cells.
- A grouping into contractions is only used if every pair that it forms is valid, see
  :ref:`recombination-valid-pairs`.
- The table is replaced if this gives fewer contractions than it has. The new sums of terms are factorized like any sum.
  A result takes the rewritten form only if it costs less.

The names of the indices are chosen per contraction, among the exchanges of indices of equal kind, to match as many
columns of its table as possible; beyond 96 such choices only one is tried. Which operand is on the left, where both are
tensor networks, is decided by what the table has already. Both choices are heuristic. The search for dependencies
itself is exact, but only over the contractions as the greedy choice left them: a term is not split between several
contractions unless the elimination does so.

This greedy choice is repeated with random weights on the groups, and the cheapest result is kept, where the cost of a
result counts every distinct intermediate once. That the search restarts instead of backtracking keeps its run time
linear in the number of trials.

Intermediates shared between terms can not be seen by a choice made one factor at a time. Therefore the search runs in
rounds: the expensive binary contractions of all results of the previous round count as free in the next one, which makes
factors and contraction orders that build on them attractive. A round may make a result drop an intermediate that another
one counted on, hence the best set of all results seen between rounds is returned, starting with that of
:func:`sequant::opt::fuse` after single-term optimization.

Last, single results are improved by a large neighborhood search (P. Shaw, CP 1998,
`doi:10.1007/3-540-49481-2_30 <https://doi.org/10.1007/3-540-49481-2_30>`_; S. Ropke, D. Pisinger, *Transp. Sci.*
**40** (4), 455 (2006), `doi:10.1287/trsc.1050.0135 <https://doi.org/10.1287/trsc.1050.0135>`_). A move keeps most of
the factors that a result takes out of its sum, forbids some of the others and lets the greedy choice complete it, or
starts from scratch. It is accepted if the values that no other result computes do not get more expensive, which is the
change in the cost of all results together. Unlike the rounds, this judges a factor by everything it leads to, including
what can be shared. Moves are tried in batches of fixed size, hence results do not depend on the number of threads.

Some values pay only if several results adopt them together, which no change to a single result finds. For
:math:`R_1 = ACE + ADE` and :math:`R_2 = ACF + ADF`, forming :math:`U = A(C+D)` gains nothing in either alone but saves a
contraction in both. Hence some moves change several results at once. They take out, wherever two terms allow it, factors
that leave the same summands behind, which forms their sum once; or they factorize all results that contain some product
as if it were computed. Each result takes its new form only if that lowers the cost of all together.

The work per term grows as :math:`3^n` with its number of tensors :math:`n`, terms with more than ten tensors are left
out. The candidates and the open indices of all subsets are kept for all trials; they dominate the memory use.

.. _recombination-valid-pairs:

Which pairs a new contraction may hold
--------------------------------------

A contraction :math:`(\sum_i L_i) (\sum_j R_j)` of the recombination pairs every :math:`L_i` with every :math:`R_j`.
Pairs that are not entries of the table cancel against those of other contractions, so the numbers are right whichever
they are, but each of them is a term of the written expression and has to be one that can be formed. It need not be: with
:math:`A^{a_1}_{a_2}` and :math:`B^{a_1}_{a_2}`, where bra and ket are not interchangeable, :math:`A B` summed over
:math:`a_1` and :math:`a_2` has :math:`a_1` in two bra slots, although a bra-ket symmetric :math:`S` can be contracted
with either. Canonicalization and export reject such a term.

**The rule.** A pair that the sum has as a term is valid. Any other pair is valid if

- it is a tensor network: a contracted index is in one bra and one ket slot at most, or in any two if a tensor that it
  is on is bra-ket symmetric, and
- it still is together with what surrounds the sum. A sum that is a factor of a product shares indices with the other
  factors, which occupy slots of them, as does the head of the result for its external indices. Each open index of the
  pair must find its slot with every term that these surroundings expand into (``Surroundings`` in
  ``optimize/factorize/recombine.hpp``). A head of a bra-ket symmetric result occupies nothing.

**Choosing the grouping.** The fewest contractions that the elimination above offers are taken if all their pairs are
valid. Otherwise the table is built up one contraction at a time, by the rank reduction of J. H. M. Wedderburn
(M. T. Chu, R. E. Funderlic, G. H. Golub, *SIAM Rev.* **37**, 512 (1995),
`doi:10.1137/1037124 <https://doi.org/10.1137/1037124>`_): for a vector :math:`u` in the column space of the remaining
table :math:`M` and a row :math:`r` in which :math:`u` is not zero, :math:`M - u M_{r \cdot} / u_r` has one rank less.
Among the confined vectors :math:`u` and the rows :math:`r` for which all pairs of :math:`u M_{r \cdot}` are valid, the
one that leaves the fewest entries is taken off. If there is none, a row is taken off on its own, which is always valid,
as the remaining table only has entries where a pair may be formed. Hence a valid grouping is always found, and a table
is only kept as it is if that grouping does not have fewer contractions than it has terms.

For example, with the rows :math:`S_1, S_2, A`, the columns :math:`S_3, S_4, B` and the table

.. math::

   \begin{pmatrix} 1 & 0 & 1 \\ 0 & 1 & -1 \\ 1 & 1 & 0 \end{pmatrix}

of rank two, :math:`(S_1 + A)(S_3 + B) + (S_2 + A)(S_4 - B)` holds :math:`A B` twice and is not used, while
:math:`(S_1 - S_2)(B - S_4) + (S_1 + A)(S_3 + S_4)` does without it.

**Other groupings.** The fewest contractions need not be the cheapest, as the groupings differ in the sums of operands
that have to be formed and in how well these factorize. :code:`FactorizationOptions::groupings` sets how many groupings
of each expression are priced, of which the cheapest is kept:

1. the one described above (the default),
2. to 4. the table built up one contraction at a time throughout, preferring in turn the fewest entries left, the
   sparsest :math:`u` and the largest product,
5. and further: random ones, which read the summands in a random order, and hence choose other names and operand sides,
   and take either the elimination or a random admissible product at every step.

One grouping is chosen for all tables of an expression at once, not table by table.

**Limit.** The fewest valid contractions, i.e. a factorization of the table with a set of entries that no term of it may
cover, is not searched for exhaustively: the second stage is greedy and may end with more contractions than needed.

Changing the order to fuse more
---------------------------------

:func:`sequant::opt::fuse` keeps the order in which every term is contracted. Which order lets more terms be fused is a
question for the global optimization (:doc:`global_optimization`), which gets its proposals from
:func:`sequant::opt::fusion_candidates` (``fusion/candidates.cpp``). There a summand is split into two operands in every
possible way, :math:`2^{n-1}-1` of them for :math:`n` tensors (only single tensors and their complements beyond
``max_factors``). Each split is one edge of a fusion graph whose operands are unordered sets of tensors, so the value
table matches them by their networks alone. A vertex that several summands reach is a common factor :math:`F`, and yields
the proposal :math:`F (R_1 + R_2 + \dots)`. A summand has many such splits and can be used in only one, which is a hard
selection problem. It is therefore left to the search over alternatives, and the function only ranks the proposals by the
number of summands and the size of the contraction with :math:`F`, keeping at most ``max_per_term`` per summand (the
global optimization asks for all of them).

With ``FusionCandidateOptions::horner`` a proposal is also made with the sum :math:`R_1 + R_2 + \dots` factored further:
the most promising factor is taken out of it first, then the next among the summands left, and so on recursively. This is
a greedy, multivariate form of Horner's scheme. Horner's scheme needs the fewest multiplications for a dense univariate
polynomial without preconditioned coefficients (V. Pan, *Russ. Math. Surv.* **21** (1), 105 (1966),
`doi:10.1070/RM1966v021n01ABEH004147 <https://doi.org/10.1070/RM1966v021n01ABEH004147>`_), but there is no such result
for several variables, where the order of the factors matters and is commonly chosen greedily (M. Ceberio, V.
Kreinovich, *SIGSAM Bull.* **38** (1), 8 (2004), `doi:10.1145/980175.980179 <https://doi.org/10.1145/980175.980179>`_).
Nor are the fewest contractions the fewest operations, since the sizes of the indices differ. The proposals are priced
like all others. The option is off by default: on the coupled-cluster residuals up to triples and on random sums it did
not lower the cost found by the global optimization, on NEVPT2 it lowered 2 of 24 pools by 1% and 2%, and it took 30%
to 75% longer.
