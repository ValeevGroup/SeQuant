Export Framework Architecture
=================================

:doc:`The user-facing export guide </user/guide/export>` covers the :class:`sequant::Generator` callback interface and lists the shipped
backends, noting that "the tree-walking, scalar-factor bookkeeping, and intermediate-reuse logic are handled once, centrally, for every
backend." This page documents that centralized machinery — the pipeline in ``SeQuant/core/export/export.hpp`` that turns a preprocessed
evaluation tree into a sequence of ``Generator`` callbacks — and what implementing a new backend concretely involves.

The export pipeline
-------------------------

``export_groups()`` (the driver behind the ``export_group()``/``export_expression()`` convenience wrappers) processes a range of
:class:`sequant::ExpressionGroup`\ s — named-or-unnamed collections of :class:`sequant::ExportNode` trees meant to be exported together,
e.g. as one function — in five stages:

1. **Validate.** If more than one group is given, the generator must report ``supports_named_sections()`` and every group must be named.
2. **Preprocess every tree** (``detail::preprocess_and_maybe_log`` / ``PreprocessVisitor``): scalar pruning, rebalancing, and
   intermediate renaming — see below — producing one ``PreprocessResult`` per tree (accumulated tensor/variable/index usage and reference
   counts).
3. **Global-scope declarations**: indices/tensors/variables that every tree agrees are known ahead of time are declared once, via
   ``generator.declare(...)``, for whichever kinds the generator reports at ``DeclarationScope::Global`` through
   ``index_declaration_scope()``/``variable_declaration_scope()``/``tensor_declaration_scope()``.
4. **Per group**: optional named-section bookkeeping, then ``Section``-scope declarations, then per tree: ``Expression``-scope
   declarations, ``generator.begin_expression()``, a tree walk, ``generator.end_expression()``.
5. ``generator.end_export()``.

The tree walk itself is driven by a ``GenerationVisitor`` in combined pre-/post-order: pre-order visits (leaves and, on the way down,
already-computed intermediates) call ``load_or_create()``, which decides ``create`` vs. ``load`` vs. ``set_to_zero`` from
``ExportContext``'s per-object ``LoadStrategy``/``ZeroStrategy`` and a ref-count map of what this walk has already loaded; post-order
visits call ``process_computation()``, which assembles the node's ``Product``/``Sum``/``Adjoint``/``TensorPower`` expression (multiplying back in any
pruned scalar factor) and calls ``generator.compute(...)``, then drops both children's reference counts, ``unload``-ing whichever drop to
zero. ``generator.persist()`` fires when a group's designated result node is reached.

The unary ``EvalOp::Power`` node becomes ``pow(operand, exponent)``, a :class:`sequant::TensorPower` over the operand tensor (wrapped in a
``Product`` with the scalar prefactor when one was attached). It is element-wise, so no transpose is implied: the operand keeps whatever
index order its canonical form has, and a generator permutes to the result's order where needed. Generators that cannot express it
throw a :class:`sequant::Exception` from whichever hook sees the power first: the ``represent`` overload for ``TensorPower``, or
``compute`` where the statement is assembled there. A backend that overrides neither inherits the default
:func:`sequant::Generator::represent` overload, which throws naming the format.

The unary ``EvalOp::Broadcast`` node instead calls ``generator.broadcast_add(operand, result)``, the operand being its left child's
expression (times any pruned scalar factor) and ``result`` the node's tensor. A Broadcast node is a non-leaf child of a ``Sum``, so,
like any computed summand, preprocessing gives it the ``Sum``'s result tensor and it accumulates into it. Scalar pruning treats a
Broadcast parent like a ``Product`` one (both are linear in the child), so ``-ε{i_1;}`` arrives as ``-1 ε[i_1]`` rather than as an
intermediate. :func:`sequant::Generator::broadcast_add` throws naming the format unless overridden.

Preprocessing: scalars, rebalancing, and renaming
------------------------------------------------------

``PreprocessVisitor`` does three separable jobs on each raw evaluation tree before it is walked (quoting its doc comment, which is the
best single explanation of *why*):

    "removing explicit appearances of scalar leafs. We don't want them to be represented in the tree. Instead, we keep track of them in
    a different way in order to be able to give scalar factors alongside the actual tensor contraction they are supposed to scale (this
    is necessary as there are backends which only support scaling in this context)

    rebalance the tree such that for any given non-leaf node, its left subtree is always larger (or equally large) than its right one.
    This ensures that we have to have the least amount of tensors loaded at the same time, when generating code for a backend which only
    supports stack-like memory allocations (e.g. when A is allocated before B, B must be deleted before A can be deleted).

    Rename intermediate tensors that have the same name and describe the same tensor block, which are required as two separate
    entities at the same time when evaluating the tree (thus a single tensor object is insufficient)."

How much scalar pruning actually happens is itself a capability the generator reports back via ``prunable_scalars()``
(``PrunableScalars::None``/``Constants``/``Variables``/``All``) — e.g. ITF only prunes ``Constants`` (it still needs ``Variable``
factors represented as tensors), while the Julia backends prune ``All``.

Pruning only takes leaves. A scalar that is computed within the tree, such as a fully contracted product or a sum of
variables, stays an operand of its own, and scaling by it is a separate statement: ``(x + y) s w`` is exported as
``I = s w`` followed by ``R += Z I``, where ``Z`` holds ``x + y``. A fully contracted product is folded only if
common-subexpression elimination stores it, which makes it a variable leaf. The cost model of
:doc:`factorization <fusion>` prices every computed scalar as folded, so it reports less than such code costs.

A related, narrower trick handles ``Sum`` nodes without creating an intermediate for every ``+``: rather than encode addition of a
non-leaf child explicitly, its computed result is "flushed downward" — the child ``ExportExpr`` takes on its parent's result
tensor/name directly (``ExportExpr::set_expr``) — so only leaf children still contribute an explicit ``compute()`` call, relying on
``+=`` semantics for the rest. A ``Sum`` node whose ``ComputeSelection`` selects neither child (``ComputeSelection::None``) exists purely
for tree connectivity and is skipped by ``process_computation()`` entirely.

Reuse vs. common-subexpression elimination
------------------------------------------------

Two different questions are easy to conflate here, and are handled in two different places:

- **"Has this same tensor/variable block already been computed in this run, and is a live copy still around?"** is export's job,
  answered during preprocessing. When ``detail::preprocess()`` sees a result it has produced before, it checks whether that earlier
  instance is still loaded: if so, the *new* occurrence is renamed (``detail::rename()``, appending a numeric suffix such as
  ``I`` → ``I2``) so the two can coexist, since both are needed live at once; if not, the same tensor object is simply reused and its
  ``ZeroStrategy`` is set to ``AlwaysZero`` — but note this only reuses the *name/slot*, not the *computation*: the value is still
  recomputed via a fresh ``compute()`` call. Within a single tree walk, ``GenerationVisitor``'s reference-count map additionally avoids
  redundant loads of the same already-live block across sibling subtrees.
- **"Do two different subtrees compute the same value at all, such that one of them can be elided entirely?"** — actual algebraic
  common-subexpression elimination — is *not* part of the export framework. It lives one layer down, in ``SeQuant-optimize``
  (``SeQuant/core/optimize/common_subexpression_elimination.hpp``, ``sequant::opt::cse``), operating on the same
  ``FullBinaryNode``/``EvalExpr`` tree shape export uses, and is meant to run *before* a tree ever reaches ``export_groups()``.
  ``utilities/external-interface/cse_step.cpp`` is the reference driver, running CSE as its own pipeline step ahead of the export step,
  filtered to subexpressions worth materializing (at least two tensors, so trivial subexpressions such as symmetrization terms are left
  alone). By default the search is repeated until nothing new is found (``CSEOptions::nested``), so that a subexpression that is shared by the
  definitions of several intermediates becomes an intermediate itself; the definitions are ordered such that every one precedes its uses.

This is the precise scope of the "intermediate-reuse logic ... handled once, centrally" statement in the user guide: bookkeeping around
already-decided intermediates, not the decision of which intermediates to introduce in the first place.

``GenerationOptimizer``: an optional peephole layer
----------------------------------------------------------

``GenerationOptimizer<MainGenerator, MainContext>`` wraps any ``Generator<C>`` and sits between the pipeline above and the real
backend. It buffers the sequence of lifecycle callbacks (``create``/``load``/``set_to_zero``/``unload``/``destroy``/``persist``/
``compute``) emitted for one expression, cancels immediately-adjacent ``load``+``unload`` pairs of the same object, and — within the
constraints of stack-like alloc/dealloc ordering (citing Saabas & Uustalu, ENTCS 190, 2007) — attempts to eliminate some further
redundant alloc/dealloc pairs by reordering. It changes only *when* objects are (re)loaded, never what gets computed, and is
deliberately conservative rather than cost-optimal about which reorderings it attempts. It is opt-in: wrap the generator
(``GenerationOptimizer<ItfGenerator<...>> generator(itf_generator);``) before passing it to ``export_groups()``.

``StackCheckingGenerator<MainGenerator, MainContext>`` is a second wrapper (both derive from ``ForwardingGenerator``, which forwards every callback)
that simulates the memory stack of a backend with stack-like allocations: ``create``/``load`` push an object, ``unload``/``destroy``/``persist``
must pop exactly that object, and the stack has to be empty at the end of each expression. A violation throws an ``Exception`` naming the offending
object. The visitor driving the generators emits operations in this order by construction; wrapping a generator (or the generator inside a
``GenerationOptimizer``, to check its output) guards that invariant. Note that pairs of an ``unload`` and a later ``load`` of the same object may
cross without violating it, e.g. ``unload A, unload B, load A, load B``.

Implementing a new backend
--------------------------------

Concretely, a new backend is:

- a ``Context`` type deriving from :class:`sequant::ExportContext` — or from :class:`sequant::ReorderingContext` to get
  cache-locality-aware index reordering (largest index space moved into the fastest-varying slot, for whichever ``MemoryLayout`` the
  backend uses) for free — carrying whatever naming/tagging state the target format needs. ``ItfContext`` (ITF/Molpro) is a heavier
  example, with per-space name and tag maps, explicit import maps for pre-existing tensors/variables, and its own index-batching
  storage; the Julia backends' contexts are much thinner, typically just a per-space tag and array-dimension-variable name.
- a :class:`sequant::Generator` subclass implementing its ~30 callbacks. Most are direct string rendering (``represent()`` for each of
  index/tensor/variable/constant/power, and the create/load/compute/unload/destroy/persist lifecycle per tensor and per variable); a
  handful are capability queries (``supports_named_sections()``, ``requires_named_sections()``, ``supports_index_batching()``,
  ``prunable_scalars()``, the three ``*_declaration_scope()`` getters) that steer what the centralized pipeline above does on the
  backend's behalf, rather than logic the backend implements itself.

:class:`sequant::TextGenerator` is the reference implementation to read first — its own doc comment describes it as "a dummy generator
producing a plain text representation of the code. Mostly intended for having a convenient backend for tests available but it is also
very useful for debugging or other cases in which a human-readable version of the code is required."

.. note::
   The adjoint/transpose case (``EvalOp::Adjoint``) currently exports only the index permutation, not elementwise conjugation: correct
   for a real-valued field, incomplete for a complex one, since the exported IR has no node to carry an explicit conjugation yet. A
   backend targeting complex arithmetic needs to be aware of this gap.
   The element-wise ``TensorPower`` is exported as such, without conjugation, under the same caveat.

Debugging and tests
------------------------

``Logger::instance().export_equations`` optionally logs a TikZ rendering of each tree during preprocessing. The framework's test
coverage is data-driven: ``tests/unit/test_export.cpp`` runs every ``*.export_test`` fixture under ``tests/unit/export_tests/`` against
every registered generator, each fixture pairing a SeQuant expression with one expected-output block per backend format; a separate
``tests/unit/test_export_python.cpp`` covers the Python/NumPy/PyTorch backends. For a full real-world example of assembling
``ExpressionGroup``\ s, a ``Context``, and a (possibly ``GenerationOptimizer``-wrapped) ``Generator`` end to end — including running CSE
as a preceding pipeline step — see ``utilities/external-interface/export_step.cpp``.

Sums in parentheses
-------------------

A generator that can write a sum of scaled tensors in parentheses says so via ``Generator::supported_inline_sums()`` (default: none; ITF and
the text generator write any such sum). Unless ``ExportContext::set_inline_sums()`` narrows this, ``GenerationOptimizer`` then

* replaces an intermediate that merely accumulates such a sum and is consumed by exactly one contraction by the sum itself, as an operand of
  that contraction, which avoids the intermediate and its memory traffic;
* replaces consecutive additions of scaled tensors to one tensor by a single addition of their sum.

A common factor of the prefactors is taken out of the parentheses. The operands of such a sum are all loaded at the same time, which is what
the stack-like order of the loads and unloads has to reflect.

Batching over contracted indices
--------------------------------

``ExportContext::contracted_batch_indices()`` names indices of an expression that are summed over inside its contractions. A backend that
supports it (ITF) wraps the computation of such an expression into a loop over them: the result is allocated before and stored after the loop,
and the contributions of the iterations are accumulated in it, so that intermediates that contain the index only exist in slices. Different
slices of one tensor are distinguished by ``distinguish_tensor_uses_by`` in the export tree. Which expressions to batch over which index is a
separate question that ``select_contracted_batch_indices()`` (``SeQuant/core/export/contracted_batching.hpp``) answers from an estimate of the peak
memory of every expression, by one of three criteria (absolute intermediate size, size relative to the median or mean tensor, or the gap in the
sorted peaks); the ``batch_contracted_indices`` step of the external interface is a thin wrapper around it.
