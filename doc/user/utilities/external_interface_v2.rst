.. _external_interface_v2:

Driver File v2
==============


The external interface implementation provides a series of individual processing steps that can be selected and chained by means of the JSON driver
file. Within this file, each processing step is represented as a JSON object with the following properties:

* :code:`kind` (required, String): This is a unique identifier for every different kind of steps and therefore determines what this step will do when
  exectuted.
* :code:`id` (String): Unique identifier for this particular step. This can be used to refer to (the output of) other steps.
* :code:`options` (Object): Set of options to tune the behavior of the step as needed. Some steps don't have options, whereas others require you to
  specify them. For most steps, options are optional. The properties of the options object depend on the step's kind - see
  :ref:`external_interface_step_kinds`.
* :code:`inherit_options_from` (String): The :code:`id` of another step of the same kind (anywhere in the :code:`steps` array) whose options
  shall be used as the base for this step's options. The local :code:`options` (if any) are applied on top as a
  `JSON merge patch <https://datatracker.ietf.org/doc/html/rfc7396>`_: nested objects are merged recursively, all other values replace the
  inherited ones and a value of :code:`null` removes the inherited option. The referenced step may itself inherit its options from yet another step.
* :code:`outputs` (Object): This can be used to give human-readable names to individual outputs of the current step in form of name-output pairs. See
  :ref:`external_interface_outputs` - the step ID in this case is implicitly the current step's ID and must not be included explicitly. These names
  are automatically propagated through the processing chain (for most kinds of steps).
* :code:`inputs` (String or Array of Strings): Specifies the inputs of this step, which must be outputs of other steps. See
  :ref:`external_interface_outputs`. Every step requires at least one input, except for steps that produce data from scratch
  (such as :code:`read_input`); omitting :code:`inputs` on a step that needs it is an error.


The different steps are listed objects in the top-level :code:`steps` array. Steps are processed in order according to their order in this array.


.. _external_interface_outputs:

Referencing Outputs
-------------------

Outputs can be referenced by means of their IDs. An ID has the general format :code:`<step_id>.<output_id>`. :code:`<step_id>` must refer to the
:code:`id` of one of the steps that have been executed before. :code:`<output_id>` can be the human-readable names specified via a step's
:code:`outputs` property or an integer. In the latter case, the integer refers to the index of the output. Outputs are indexed starting from zero in
the order they are produced.

:code:`<output_id>` can also be an expression enclosed in square brackets in order to refer to multiple outputs at once. This can be a comma-delimited
(no spaces!) list of output names or indices, or a range of indices which are of the form :code:`<from>-<to>` like :code:`0-5`.

Examples of output IDs:

* :code:`my_step.0`
* :code:`my_step.some_name`
* :code:`my_step.[0-2]`
* :code:`my_step.[0-2,some_name,5]`

Finally, to refer to all outputs of a given step, just use the step's ID without anything appended to it. That is, `my_step` would automatically refer
to all outputs of the respective step.


How the Pipeline Executes
--------------------------

Steps are executed strictly in the order in which they appear in the :code:`steps` array - there is no separate dependency resolution based on
:code:`inputs`. Given IDs must be unique across the whole driver file.

Two kinds of data can flow between steps: *Expression* data (one or more named result expressions) and *ExportTree* data (the export-ready tree form
produced by the :code:`to_export_tree` step). Every step kind's documentation below states which of these it consumes and which it produces. Feeding a
step data of the wrong kind (e.g. passing plain expressions into a step that expects an :code:`ExportTree`) is an error.

Not every step produces output data - they exist purely for their side effects (e.g. aborting on invalid input, printing to the console or writing
something to a file) - and therefore cannot be referenced by another step's :code:`inputs`.

Errors encountered anywhere in the pipeline (be it while parsing a step's options or while executing it) abort the entire run; there is no
partial/best-effort processing.


.. _external_interface_templates:

Templates
---------

A *template* is a reusable, parameterized sequence of steps. It is defined once under the top-level :code:`templates` object and then stamped out
wherever it is needed, so a pipeline tail that would otherwise be written out several times (differing only in a few values) is written once.
Templates are expanded into ordinary steps before the pipeline runs, so everything described above - :code:`inherit_options_from`, output aliasing,
input resolution - applies unchanged to the result.

Templates can be shared between drivers by placing them in a separate file and pulling it in with :code:`$include` (see
:ref:`external_interface_include`).

Each entry of :code:`templates` maps a template name to a definition with two properties:

* :code:`parameters` (Object): Declares the knobs the template exposes. Each entry maps a parameter name to a declaration object that must specify
  either :code:`required: true` (the value must be supplied on every use) or a :code:`default` (any JSON value, used when the parameter is not
  supplied). A declaration that specifies neither is an error.
* :code:`steps` (Array): The steps the template expands to, written just like top-level steps but allowed to contain :code:`${parameter}`
  placeholders (see below). May itself contain template uses.

A template is used by writing, in place of a regular step, an object with a :code:`template` property (naming the template) instead of a
:code:`kind`. Such a step accepts only:

* :code:`template` (required, String): Name of the template to expand here.
* :code:`id` (required, String): Prefix under which this use's steps are placed (see namespacing below).
* :code:`parameters` (Object): Binds the template's parameters. Every key must be a declared parameter and every :code:`required` parameter must be
  given; omitted optional parameters fall back to their :code:`default`.

Placeholder substitution
^^^^^^^^^^^^^^^^^^^^^^^^^

Within a template's steps, :code:`${name}` placeholders are recognized in string *values* at any nesting depth (object keys are never substituted).
There are two forms:

* A string that is *exactly* :code:`"${name}"` is replaced by the parameter's full JSON value, with its type preserved - so a boolean stays a
  boolean, a number stays a number, and an array or object is spliced in as-is.
* A placeholder embedded in a longer string (e.g. :code:`"file_${name}.itfaa"`) is substituted textually; the parameter must be a scalar (a boolean
  renders as :code:`true`/:code:`false`).
* A whole-value :code:`"${keys(name)}"` or :code:`"${values(name)}"` is replaced by an array holding the keys or the values, respectively, of the
  object parameter :code:`name`. The :code:`i`-th key and the :code:`i`-th value belong together; otherwise their order is unspecified.
  These forms cannot be embedded in a longer string.

If a whole-value placeholder resolves to :code:`null`, its enclosing object member is dropped (and an :code:`options` object left empty this way is
removed entirely). This lets a single template serve both the "option present" and "option absent" cases: give the parameter a :code:`default` of
:code:`null` and pass a value only when the option is wanted. To write a literal :code:`${`, double the dollar sign: :code:`$${`.

Namespacing
^^^^^^^^^^^

When a template is used with :code:`id` :code:`P`, every step inside it that has an :code:`id` is renamed to :code:`P_<id>`, and references to those
steps (in :code:`inputs` and :code:`inherit_options_from`) are updated to match. References that do *not* point at one of the template's own steps -
in particular, values that came in through parameters, or an :code:`inherit_options_from` pointing at a top-level step - are left untouched. The
expanded steps are therefore addressed from the outside as :code:`P_<id>` (and their outputs as :code:`P_<id>.<output>`), and two uses of the same
template never collide because their :code:`id` prefixes differ. The prefix is joined with an underscore rather than a dot (and a use's :code:`id`
may not contain a dot) because a step ID must stay a single dot-free token for output names to propagate correctly.

.. note::
   Only :code:`inputs` and :code:`inherit_options_from` are namespaced. If a template's step refers to one of the template's own steps from within an
   *option value* (for example the :code:`deps` of a :code:`dependencies` step or the :code:`grouping` of an :code:`export` step), that reference is
   not rewritten - keep such internal wiring in :code:`inputs`, or pass the referenced name in as a parameter.

For example, the :code:`optimize` + :code:`to_export_tree` sequence below is factored into one template and used twice - once plainly and once
with :code:`replay` enabled - without repeating the sequence or its :code:`inputs`:

.. code-block:: json

   {
     "templates": {
       "optimized_tree": {
         "parameters": {
           "source": { "required": true },
           "replay": { "default": null }
         },
         "steps": [
           {
             "id": "opt",
             "kind": "optimize",
             "inputs": "${source}",
             "options": { "replay": "${replay}" }
           },
           {
             "id": "tree",
             "kind": "to_export_tree",
             "inputs": "opt"
           }
         ]
       }
     },
     "steps": [
       {
         "template": "optimized_tree",
         "id": "base",
         "parameters": { "source": ["traced.en", "biorth"] }
       },
       {
         "template": "optimized_tree",
         "id": "replay",
         "parameters": {
           "source": ["traced.en", "biorth"],
           "replay": { "volatile": "T\\d", "weight": 10 }
         }
       }
     ]
   }

The :code:`base` use produces steps :code:`base_opt` and :code:`base_tree` (its :code:`replay` parameter defaults to :code:`null`, so the
:code:`replay` option vanishes and the now-empty :code:`options` is dropped); the :code:`replay` use likewise produces :code:`replay_opt` and
:code:`replay_tree`, with the :code:`replay` option present. Subsequent steps refer to the resulting trees as :code:`base_tree` and
:code:`replay_tree`.


Conditional steps and optional references
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

A step inside a template (including a nested template use) may carry a :code:`when` property. The step is only part of the expansion if its value
is *truthy*. Usually :code:`when` is a whole-value placeholder such as :code:`"${replay_input}"`; any other value is taken literally. Everything
except :code:`null`, :code:`false` and empty strings, arrays and objects is truthy. This is decided while expanding the template, so a skipped step
never exists at run time.

Steps that process the output of a skipped step would then refer to something that isn't there. A reference (an entry of :code:`inputs`, the value
of :code:`inherit_options_from`, or an ID inside the :code:`grouping`, :code:`merge_inputs` or :code:`relative_order` options) can be marked as
*optional* by a trailing :code:`?`. After all templates have been expanded:

* An optional reference to an existing step (the part before the first :code:`.`) loses its :code:`?` and is otherwise unchanged. Whether the
  output the reference names exists is not checked.
* An optional reference to a step that doesn't exist is removed from the array or object it is part of. If nothing is left of
  :code:`inputs`, the whole step is removed, which in turn makes optional references to it unresolvable. If nothing is left of
  :code:`inherit_options_from`, :code:`grouping`, :code:`merge_inputs` or :code:`relative_order`, that property is omitted.
* References without a :code:`?` are never touched, so a misspelled ID is still an error.

Because output aliases only propagate along steps that exist, there is no implicit pass-through for a skipped step: either a downstream reference is
optional, or the step is skipped for good.

Together with :code:`null` defaults, this lets one template cover variants that differ in additional steps. In the following, :code:`replay_input`
selects inputs that are optimized with :code:`replay` and exported with the remaining ones, if there are any:

.. code-block:: json

   {
     "templates": {
       "variant": {
         "parameters": {
           "source": { "required": true },
           "replay_input": { "default": [] },
           "replay": { "default": null }
         },
         "steps": [
           { "id": "opt", "kind": "optimize", "inputs": "${source}" },
           { "id": "opt_replay", "kind": "optimize", "inputs": "${replay_input}",
             "options": { "replay": "${replay}" }, "when": "${replay_input}" },
           { "id": "tree", "kind": "to_export_tree", "inputs": "opt" },
           { "id": "tree_replay", "kind": "to_export_tree", "inputs": "opt_replay", "when": "${replay_input}" },
           { "id": "export", "kind": "export", "inputs": ["tree", "tree_replay?"],
             "options": { "language": "itf", "output": "out.itfaa" } }
         ]
       }
     }
   }

Without :code:`replay_input` only :code:`opt`, :code:`tree` and :code:`export` remain, and :code:`export` has the single input :code:`tree`.

As IDs inside option values are not namespaced (see the note above), optional references there are meant to be passed in through parameters, e.g.
a :code:`grouping` parameter containing :code:`"Init": "my_variant_opt_replay.persistent?"`, where :code:`my_variant` is the :code:`id` of the use.

.. _external_interface_step_kinds:

Available Processing Step Kinds
-------------------------------


batch_contracted_indices
^^^^^^^^^^^^^^^^^^^^^^^^

Selects, for expressions whose largest intermediate is too big, a *contracted* index to loop over: the result is accumulated over the iterations of
that loop, which shrinks the intermediates that contain the index by the number of batches without changing the FLOP count. In contrast to
:code:`batch_indices`, which slices the result indices, this works for results that are too small to be sliced. Expressions that are sums (their
summands are accumulated into the result) and results that are not tensors are not batched. Which of the criteria below selects the expressions is
chosen by giving one of :code:`min_intermediate_size`, :code:`relative_threshold` and :code:`gap_factor`; they exclude each other. This step only
annotates the indices; the :code:`export` step realizes the loops (currently supported by the ITF backend). Run it *after* the :code:`cse` step: the
latter rejects expressions that carry such an annotation already.

.. list-table::
   :header-rows: 1

   * - Input
     - Output
   * - ExportTree
     - ExportTree


.. list-table:: Options
   :header-rows: 1

   * - Option
     - Description
     - Default
     - Required
   * - :code:`min_intermediate_size`
     - Expressions with an intermediate of at least this many elements are batched.
     - 1e9
     - No
   * - :code:`relative_threshold`
     - Replaces the absolute threshold: expressions with an intermediate larger than this factor times the median (or mean) size of all tensors in the
       processed expressions are batched.
     - -
     - No
   * - :code:`relative_baseline`
     - :code:`median` or :code:`mean`, the statistic that :code:`relative_threshold` refers to. Requires :code:`relative_threshold`.
     - :code:`median`
     - No
   * - :code:`gap_factor`
     - Replaces the other criteria: the expressions with the largest estimated peak memory are batched, up to the first point where the peak of the next
       expression is smaller by at least this factor (larger than 1).
     - -
     - No
   * - :code:`first_gap`
     - Use the first gap in the sorted peaks rather than the global floor. Requires :code:`gap_factor`.
     - false
     - No
   * - :code:`report_peaks`
     - Print the estimated peaks to stderr. Requires :code:`gap_factor`.
     - false
     - No
   * - :code:`max_batched`
     - Maximum number of contracted indices to batch over per expression.
     - 1
     - No


batch_indices
^^^^^^^^^^^^^

Configures the computation of results to happen in batches over certain result indices. For every result, its indices are ranked by the size of the
index space they belong to. The smallest :code:`min_unbatched` indices are always left un-batched; among the remaining indices, up to
:code:`max_batched` become batch indices, chosen from the end of the size-ranked list selected by :code:`selection_strategy`. This step only annotates
which indices shall be batched - whether batching is actually realized (and how) is up to whichever code-generation backend is used by the subsequent
:code:`export` step, and not every backend supports it.

.. list-table::
   :header-rows: 1

   * - Input
     - Output
   * - ExportTree
     - ExportTree


.. list-table:: Options
   :header-rows: 1

   * - Option
     - Description
     - Default
     - Required
   * - :code:`min_unbatched`
     - Minimum number of (smallest-space) indices of a given result that are always left un-batched.
     - 2
     - No
   * - :code:`max_batched`
     - Upper limit on the number of indices that may be selected for batching.
     - unbounded
     - No
   * - :code:`selection_strategy`
     - Which end of the size-ranked index list batching candidates are taken from. :code:`largest` selects the largest-space indices (after excluding
       the :code:`min_unbatched` smallest ones); :code:`smallest` selects the smallest-space indices remaining after excluding the
       :code:`min_unbatched` largest ones.
     - :code:`largest`
     - No


canonicalize
^^^^^^^^^^^^

Canonicalizes the input expressions.

.. list-table::
   :header-rows: 1

   * - Input
     - Output
   * - Expression
     - Expression


This step does not accept any options.


cse
^^^

Performs common-subexpression elimination (CSE). Dependencies already recorded on the inputs (e.g. by a preceding
:code:`dependencies` step) are carried over onto the corresponding results. The introduced intermediates are named only
uniquely within the entries of a single result, so a :code:`dependencies` step with :code:`autodetect` should run before this
step rather than after it (see the note under :code:`dependencies`).

.. list-table::
   :header-rows: 1

   * - Input
     - Output
   * - ExportTree
     - ExportTree


.. list-table:: Options
   :header-rows: 1

   * - Option
     - Description
     - Default
     - Required
   * - :code:`min_usage`
     - Minimum number of times a given subexpression has to be used in order to be eligible for subexpression elimination.
     - 2
     - No
   * - :code:`nested`
     - Whether to look for common subexpressions also inside the definitions of the intermediates found so far (repeating the search until none is
       left). Without it, only maximal common subtrees are extracted, and a subexpression that is shared but sits inside the definition of another
       intermediate is computed once per such definition.
     - true
     - No
   * - :code:`merge_inputs`
     - Whether multiple inputs shall be merged together in order to undergo combined rather than individual CSE.
       Instead of a boolean, an array of input IDs/aliases can be given, in which case merging happens only within the
       inputs matching each listed ID (matched like the groups of the :code:`grouping` option of the export step). Each
       listed ID yields one output, aliased to :code:`<step>.<ID>`. An entry of the array may itself be an array of IDs, in
       which case all inputs matching any of them are merged into one output, aliased to :code:`<step>.<ID>` for each of
       these IDs. Inputs matching none of the entries undergo individual CSE; inputs matching more than one entry are an
       error.
     - false
     - No



density_fitting
^^^^^^^^^^^^^^^

Inserts the density-fitting decomposition of the two-electron integrals. Every occurrence of the tensor named by :code:`integral_label` is rewritten
into a contraction of two three-index tensors (named by :code:`df_tensor_label`) carrying an additional auxiliary index from :code:`auxiliary_space`.
Expressions that don't contain the targeted tensor are passed through unmodified.

.. list-table::
   :header-rows: 1

   * - Input
     - Output
   * - Expression
     - Expression


.. list-table:: Options
   :header-rows: 1

   * - Option
     - Description
     - Default
     - Required
   * - :code:`auxiliary_space`
     - Label of the index space (as declared under the top-level :code:`index_spaces`) used for the auxiliary index introduced by the decomposition.
     - -
     - Yes
   * - :code:`integral_label`
     - Label of the tensor representing the two-electron integrals that shall be decomposed.
     - :code:`g`
     - No
   * - :code:`df_tensor_label`
     - Label given to the two three-index tensors produced by the decomposition.
     - :code:`DF`
     - No


dependencies
^^^^^^^^^^^^

Establishes hard dependencies between result trees: whenever one tree is made to depend on another, the latter is guaranteed to be computed first. The
dependencies are recorded on the inputs and consumed by the :code:`export` step when it orders the results. Like :code:`export`, this step is not
restricted to a single input - all inputs are considered jointly so that dependencies can be detected and declared across them. The inputs are annotated
in place and passed through unchanged, so they remain referenceable (under this step's id) by subsequent steps. At least one of :code:`autodetect` or
:code:`deps` must be given.

.. list-table::
   :header-rows: 1

   * - Input
     - Output
   * - ExportTree
     - ExportTree


.. list-table:: Options
   :header-rows: 1

   * - Option
     - Description
     - Default
     - Required
   * - :code:`autodetect`
     - Whether to automatically add a dependency whenever the result of one tree is used as an input in another tree. Matching is done on the tensor
       block (label and index spaces) and hence is insensitive to the concrete index labels.
     - false
     - No (but see above)
   * - :code:`deps`
     - Object declaring dependencies explicitly. Each key is the id/alias of the dependent tree(s); its value is a single id/alias, or an array of
       them, naming the tree(s) that must be computed first. Group ids are allowed on both sides. These dependencies are added on top of any that
       :code:`autodetect` discovers.
     - :code:`{}`
     - No (but see above)


A dependency cycle - whether autodetected or declared - is an error and aborts the run when the :code:`export` step tries to order the results.

.. note::

   Run this step with :code:`autodetect` *before* any :code:`cse` step, not after. Common-subexpression elimination introduces
   intermediate results whose names are only unique within the entries of a single result; across results the same name (e.g.
   :code:`CSE1`) is reused for unrelated intermediates. Since autodetection matches producers and consumers on the tensor block
   (see :code:`autodetect` above), running it on CSE output conflates these same-named intermediates and can wire up spurious
   dependencies that form a cycle, aborting the subsequent :code:`export`. Autodetecting dependencies first is safe because
   :code:`cse` preserves the dependencies already recorded on its inputs.


export
^^^^^^

Exports the given expressions as code. Unlike most other steps, :code:`export` is not restricted to a single input - if several :code:`inputs` are
given, they are merged and jointly ordered before being exported together.

.. list-table::
   :header-rows: 1

   * - Input
     - Output
   * - ExportTree
     - None


.. list-table:: Options
   :header-rows: 1

   * - Option
     - Description
     - Default
     - Required
   * - :code:`language`
     - Target language/format to export to. Currently, the only supported value is :code:`itf`.
     - -
     - Yes
   * - :code:`output`
     - Path of the file the generated code is written to (relative to the driver file's location, unless given as an absolute path).
     - -
     - Yes
   * - :code:`optimize`
     - Whether to run a further optimization pass (eliminating redundant operations) over the intermediate representation before generating code.
     - true
     - No
   * - :code:`inline_sums`
     - Which sums are written out in parentheses, as an operand of a contraction or as what is added to a tensor, e.g.
       :code:`R += A (2*B[abcd] - B[bacd])`, instead of accumulating them one term at a time: :code:`"tensors"` (sums of any scaled tensors),
       :code:`"permutations"` (only sums of permutations of one tensor) or :code:`"none"`. Only has an effect together with :code:`optimize`.
     - :code:`"tensors"`
     - No
   * - :code:`max_inline_sum_terms`
     - Largest number of terms of a sum that is written out; longer ones are accumulated term by term.
     - unlimited
     - No
   * - :code:`check_stack_order`
     - Whether to verify that the generated memory operations (create, load, unload, destroy, persist) obey a stack-like order, as required by the
       target language (and throw an error if they do not). The check is applied to the final operations, after :code:`optimize`.
     - false
     - No
   * - :code:`grouping`
     - Object mapping a group name to an input id/alias, or to an array of them. All entries belonging to any of these ids/aliases are exported as part
       of the named group. An id/alias must not be associated with more than one group. Any entry not matched by any of these rules is put into an
       implicit group named :code:`Default`.
     - :code:`{}`
     - No
   * - :code:`relative_order`
     - Array of id/alias names giving a hint for the relative ordering of results within the generated code. Used together with the hard dependencies
       among results (see the :code:`dependencies` step) when determining the final order; the dependencies take precedence and :code:`relative_order`
       only breaks ties.
     - :code:`[]`
     - No
   * - :code:`imports`
     - Object mapping a serialized tensor expression to an import name. Tensor blocks matching the given expression are treated as externally supplied
       (imported) rather than being computed by the generated code.
     - :code:`{}`
     - No
   * - :code:`irreps`
     - Point-group symmetry (IRREP) information. If given, the IRREPs of all exported tensors are determined from the IRREPs of the input tensors
       and emitted into the generated code. See below for the sub-schema.
     - -
     - No
   * - :code:`recycle_intermediates`
     - Whether to reuse the names (and thereby the storage) of intermediates introduced by the :code:`cse` step once they are no longer needed.
       A later intermediate takes over the name of an earlier one if the earlier one's last use precedes its definition, both are batched over the
       same indices, both span the same IRREPs (if :code:`irreps` is given) and their shapes are compatible. Either a boolean or an object with the
       property :code:`shape`, which is :code:`multiset` (default; same index spaces up to permutation, the indices of the later intermediate are
       rearranged accordingly) or :code:`block` (same index spaces in the same order). Independent of this option, if :code:`irreps` is given,
       an intermediate whose name is used for different IRREPs in different groups is renamed such that every name spans a single set of IRREPs.
     - false
     - No
   * - :code:`meta`
     - Additional, language-specific metadata. See below for the sub-schema accepted when :code:`language` is :code:`itf`.
     - :code:`{}`
     - No

The :code:`irreps` option accepts the following properties:

.. list-table::
   :header-rows: 1

   * - Option
     - Description
     - Default
     - Required
   * - :code:`group`
     - The symmetry group. Either the name of one of the abelian point groups :code:`C1`, :code:`Ci`, :code:`C2`, :code:`Cs`, :code:`C2v`,
       :code:`C2h`, :code:`D2` and :code:`D2h` (with IRREPs named and ordered as in Molpro), :code:`symbolic` for a group consisting of symbolic
       IRREPs only, or an object describing an explicit (possibly non-abelian) multiplication table with the properties
       :code:`totally_symmetric` (name of the totally symmetric IRREP), :code:`products` (object mapping :code:`"X*Y"` to the IRREP(s) of the
       product; one ordering per pair suffices and products with the totally symmetric IRREP are implicit) and :code:`conjugates` (object mapping
       complex IRREPs to their complex conjugate; one direction per pair suffices).
     - -
     - Yes
   * - :code:`symbols`
     - Array of names of symbolic IRREPs, i.e. IRREPs whose value is only known at runtime (e.g. the symmetry of a perturbation). Symbols remain
       unevaluated in the generated code (e.g. :code:`B1u*Gp`), where every IRREP is its own inverse (:code:`Gp*Gp` is totally symmetric). For the
       named point groups, every name that is not an IRREP of the group must be declared here (this catches typos). For :code:`symbolic`, any
       name is accepted unless this list is given. Not supported for explicit multiplication tables.
     - :code:`[]`
     - No
   * - :code:`relations`
     - Array of relations between IRREPs of the form :code:`"My1*My2 = My3"`, which are used to simplify products of symbolic IRREPs. Not
       supported for explicit multiplication tables.
     - :code:`[]`
     - No
   * - :code:`tensors`
     - Object mapping tensors to their IRREP(s), given as a single IRREP name or an array of names (for tensors spanning several IRREPs).
       :code:`"*"` stands for any IRREP. Keys are either a serialized tensor (matching the corresponding tensor block, as for :code:`imports`) or
       otherwise a full-match regular expression for the tensor label (applying to all blocks of matching tensors, as for the :code:`label` rules
       of the :code:`filter` step). Tensor block keys take precedence over label keys and a label key spelling out a tensor's label literally takes
       precedence over other matching label keys. Beyond that, all keys matching a given tensor must specify the same IRREPs. Tensors are referred
       to by their names in the expressions (e.g. :code:`g` rather than :code:`K`/:code:`J`). Reserved tensors (e.g. Kronecker deltas) are totally symmetric and tensors computed during the export (results,
       intermediates) need not be listed.
     - :code:`{}`
     - No
   * - :code:`variables`
     - Object mapping scalar variables to their IRREP(s), in the same format as :code:`tensors`, except that keys are always full-match regular
       expressions for the variable label (an exactly spelled label takes precedence). Entries of :code:`tensors` never apply to variables and
       vice versa. Variables not listed are totally symmetric and are not subject to :code:`default`.
       A variable with an IRREP other than the totally symmetric one contributes that IRREP to the products it appears in (symbolic
       bookkeeping only). Powers of such variables are not supported.
     - :code:`{}`
     - No
   * - :code:`default`
     - IRREP(s) of tensors not listed in :code:`tensors`. The special value :code:`error` turns unlisted tensors into an error, which is
       recommended to catch missing specifications.
     - :code:`"*"`
     - No

Whitespace around IRREP names, :code:`*` and :code:`=` is ignored (:code:`"A * B = C"` equals :code:`"A*B=C"`). IRREP names themselves must not
contain whitespace.

For :code:`language: itf`, the IRREPs of created tensors are emitted as an :code:`irrep:` entry of their :code:`!Create{...}` statement, whereas the
IRREPs of imported tensors are given as a trailing comment of their declaration (for informational purposes only).

For :code:`language: itf`, :code:`meta` accepts the following properties:

.. list-table::
   :header-rows: 1

   * - Option
     - Description
     - Default
     - Required
   * - :code:`index_spaces`
     - Object mapping an index space's label to an object with :code:`name` and :code:`tag` properties, overriding the display name and tag used for
       that space in the generated ITF code. Spaces not listed here (or fields left unset for a listed space) fall back to built-in defaults (which
       likely results in an error).
     - :code:`{}`
     - No
   * - :code:`min_index_id`
     - Non-negative integer offset that index IDs emitted into the generated ITF code start counting from.
     - 0
     - No
   * - :code:`irrep_names`
     - Object mapping IRREP names (as used in the :code:`irreps` option, e.g. :code:`Ag` or :code:`B1u*Gp`) to the names used in the generated ITF
       code. The key :code:`"*"` refers to tensors spanning any IRREP. IRREPs not listed here keep their name.
     - :code:`{}`
     - No


.. _external_interface_factor_permuted_terms:

factor_permuted_terms
^^^^^^^^^^^^^^^^^^^^^

Looks for terms that are identical except that one tensor appears with a permuted index order and combines them into one product with a sum of the
permuted tensors: :math:`c_1 R T_{p_1} + c_2 R T_{p_2} \to R (c_1 T_{p_1} + c_2 T_{p_2})`. The remainder :math:`R` then only has to be contracted
once. Only groups are combined whose factored form the :code:`optimize` step is able to process (see :code:`check_optimizable`). Run it before the
:code:`optimize` step.

.. list-table::
   :header-rows: 1

   * - Input
     - Output
   * - Expression
     - Expression


.. list-table:: Options
   :header-rows: 1

   * - Option
     - Description
     - Default
     - Required
   * - :code:`verify`
     - Check that the transformed expression equals the original one (expensive).
     - false
     - No
   * - :code:`report`
     - Print the number of factored groups and merged terms to stderr.
     - false
     - No
   * - :code:`check_optimizable`
     - Leave groups untouched if the optimizer can't process their factored form.
     - true
     - No
   * - :code:`dump`
     - Path of a file to which the factored expressions are appended.
     - -
     - No


filter
^^^^^^

Filters the input expressions and assigns them into different named groups based on provided filter rules. For a summed expression, each summand is
tested against every group's rules independently; for a non-summed expression, the expression as a whole is tested. Matching summands/expressions are
accumulated into their group's output, so this step can (and typically does) produce more than one output per input - one for each configured group.

.. list-table::
   :header-rows: 1

   * - Input
     - Output
   * - Expression
     - Expression


.. list-table:: Options
   :header-rows: 1

   * - Option
     - Description
     - Default
     - Required
   * - :code:`groups`
     - Object mapping a group name to a filter specification (see below). At least one group must be given.
     - -
     - Yes
   * - :code:`keep_empty`
     - Whether a group that ends up empty for a given input is still emitted as an (empty) output, rather than being omitted entirely.
     - true
     - No

Each entry of :code:`groups` is a filter specification with the following properties:

.. list-table::
   :header-rows: 1

   * - Option
     - Description
     - Default
     - Required
   * - :code:`mode`
     - Whether a term has to satisfy :code:`all` of the group's rules (logical AND) or just :code:`any` of them (logical OR) in order to be considered
       a match.
     - :code:`all`
     - No
   * - :code:`rules`
     - Array of filter rules (see below) that define what this group matches.
     - -
     - Yes

Each entry of :code:`rules` is an object with the following properties:

.. list-table::
   :header-rows: 1

   * - Option
     - Description
     - Default
     - Required
   * - :code:`type`
     - Kind of rule. :code:`contains` matches if the term (or any of its subexpressions) contains a match for :code:`expr` or :code:`label`.
       :code:`index_spaces` matches if the term contains a tensor whose number of indices in each of the spaces listed in
       :code:`spaces` meets the given count/bounds. :code:`index_count` matches if the term contains a tensor with exactly :code:`count` indices in total.
     - -
     - Yes
   * - :code:`negate`
     - If true, inverts the result of this rule.
     - false
     - No
   * - :code:`expr`
     - Serialized expression that is searched for (recursively, i.e. also within subexpressions) within the term being tested. Mutually exclusive with
       :code:`label`.
     - -
     - One of :code:`expr`/:code:`label`
   * - :code:`tensor_equality_mode`
     - Only used together with :code:`expr`. Controls how tensors are compared while matching: :code:`identity` requires exact index labels to match,
       whereas :code:`block`/:code:`shape` (synonyms) only compare index spaces (and basis instances, if any), ignoring concrete index labels.
     - :code:`identity`
     - No
   * - :code:`label`
     - One (String) or several (Array of Strings) full-match regular expressions that are matched (recursively) against the labels of subexpressions
       within the term being tested. A match against any of the given patterns counts as a match for this rule. Mutually exclusive with :code:`expr`.
       Be aware that in order to enter a backslash into the regular expression, you have to escape it in a JSON string as :code:`\\`.
       Together with :code:`index_spaces`, the patterns instead restrict which tensors are considered, i.e. the same tensor has to satisfy both the label
       and the index counts.
     - -
     - One of :code:`expr`/:code:`label` for :code:`contains`
   * - :code:`spaces`
     - Only used by :code:`index_spaces`. Object mapping index space labels to the number of indices a tensor must have in that space, e.g.
       :code:`{"u": 2, "a": 1}` (exact counts) or :code:`{"u": {"min": 3}}` (:code:`min` and/or :code:`max` bounds). Spaces are matched exactly (indices in other spaces, including related ones, are not counted), and indices in spaces that are not
       listed are not constrained.
     - -
     - For :code:`index_spaces`
   * - :code:`count`
     - Only used by :code:`index_count`. Total number of (non-null) indices (bra, ket and auxiliary) a tensor must have.
     - -
     - For :code:`index_count`


optimize
^^^^^^^^

Symbolically rewrites the expressions for an improved numerical evaluation. Most prominently, this factors tensor contractions into a series of binary
tensor contractions, chosen so as to minimize the configured :code:`objective`.

.. list-table::
   :header-rows: 1

   * - Input
     - Output
   * - Expression
     - Expression


.. list-table:: Options
   :header-rows: 1

   * - Option
     - Description
     - Default
     - Required
   * - :code:`objective`
     - Cost metric to minimize when factorizing contractions. :code:`DenseFLOPs` minimizes the floating-point operation count.
       :code:`DenseTimeSpace` also minimizes the operation count, but breaks ties in favor of the lower peak memory (the combined size of all
       simultaneously live tensors). :code:`DenseTimeSpaceBatched` additionally allows slicing indices into batches to stay below a peak-memory
       budget; it requires the :code:`batch` option (see below).
     - :code:`DenseTimeSpace`
     - No
   * - :code:`reorder_sums`
     - Whether summands of a sum may be reordered so that terms sharing common intermediates end up next to each other.
     - true
     - No
   * - :code:`cse`
     - Whether to perform common-subexpression elimination while searching for a single term's evaluation order. :code:`subnet` recognizes equivalent
       subnetworks (more search effort, potentially fewer operations) and requires the :code:`DenseFLOPs` or :code:`DenseTimeSpace` objective;
       :code:`none` disables this.
       Not to be confused with the standalone :code:`cse` step, which operates across a whole processing tree rather than within a single term.
     - :code:`none`
     - No
   * - :code:`hamiltonian_tensors`
     - Labels of the tensors of the Hamiltonian, e.g. :code:`["g", "f", "B"]`. Factorization (:code:`factorize` and the factor moves of
       :code:`global`) then prefers factors without them, which leads to intermediates that look like elements of the transformed Hamiltonian
       (D. A. Matthews and J. F. Stanton, J. Chem. Phys. 142, 064108 (2015),
       `doi:10.1063/1.4907278 <https://doi.org/10.1063/1.4907278>`_).
     - :code:`[]`
     - No
   * - :code:`intermediate_size_penalty`
     - Per-intermediate memory-footprint penalty added to the cost of a contraction (requires the :code:`DenseFLOPs` objective if non-zero).
     - 0.0
     - No
   * - :code:`prune_outer_products`
     - Whether to prune disconnected (outer-product) subsets from the search space while looking for the best evaluation order.
     - true
     - No
   * - :code:`batch`
     - Batching policy for the :code:`DenseTimeSpaceBatched` objective (and only valid together with it). See below.
     - -
     - Only for :code:`DenseTimeSpaceBatched`
   * - :code:`global`
     - Optimizes the factorizations of all summands of an expression together, so that subexpressions are shared between summands: a summand may be
       factorized suboptimally on its own if what it computes is needed by others anyway. :code:`true` selects the defaults, otherwise an object with
       the properties below. See :ref:`below <external_interface_global_optimization>`.
     - false
     - No
   * - :code:`factorize`
     - Chooses the evaluation order of every summand together with the factors it shares with others, for all expressions of an input at once,
       keeping symmetrizers (see :func:`sequant::opt::factorize`). It replaces the optimization of each summand on its own and can not be combined with
       :code:`global` or :code:`DenseTimeSpaceBatched`. With
       :code:`replay`, work on volatile tensors weighs its :code:`weight`, and persistent intermediates are extracted from the factorized results. :code:`true` selects the defaults, otherwise an object with the
       properties :code:`trials`, :code:`rounds` and :code:`moves` (the search effort, see :class:`sequant::opt::FactorizationOptions`), :code:`groupings`, :code:`seed`,
       :code:`merge_inputs` (factorize several inputs together, as for the :code:`cse` step), :code:`report` (print the costs to stderr) and
       :code:`flops_per_element_access` (as for :code:`global`).
     - false
     - No
   * - :code:`replay`
     - Configures the treatment of expressions that are evaluated repeatedly (e.g. once per iteration of an iterative solver), in which only some
       tensors (the *volatile* ones, e.g. amplitudes) change between evaluations. See below.
     - -
     - No

:code:`batch` is an object with the following properties. Indices are identified by the label of their index space, which has to be one of the
labels given in :code:`index_spaces`:

.. list-table::
   :header-rows: 1

   * - Option
     - Description
     - Default
     - Required
   * - :code:`peak_threshold`
     - Peak-memory budget in bytes (assuming 8 bytes per tensor element). Among the evaluation orders that fit into it, the one with the fewest operations is chosen.
     - -
     - Yes
   * - :code:`contracted`
     - Array of index space labels whose indices may be batched where they are summed over.
     - :code:`[]`
     - At least one of :code:`contracted` and :code:`external`
   * - :code:`external`
     - Array of index space labels whose indices may be batched where they are open on the result. Requires :code:`spectator_indices`.
     - :code:`[]`
     - At least one of :code:`contracted` and :code:`external`
   * - :code:`target_size`
     - Upper bound for the number of elements of a batchable index in a single batch. Either an integer (for all batchable spaces) or an object
       mapping every batchable space label to its bound.
     - -
     - Yes
   * - :code:`spectator_indices`
     - Whether indices that are open on the result but contracted nowhere may be batched. Required for :code:`external` to have an effect (and only valid together with a non-empty :code:`external`).
     - false
     - No
   * - :code:`persistent_only`
     - Whether to restrict batching to subexpressions that do not contain volatile tensors. Requires :code:`replay`.
     - false
     - No
   * - :code:`accumulation_factor`
     - Footprint multiplier for the in-flight contribution that co-resides with a batch-accumulated intermediate.
     - 0.0
     - No

.. note::
   The batching only influences the choice of the evaluation order. The exported code is not sliced accordingly; use the :code:`batch_indices` step
   for batching the results of the generated code.

.. _external_interface_global_optimization:

:code:`global` is :code:`true` or an object with the following properties:

.. list-table::
   :header-rows: 1

   * - Option
     - Description
     - Default
     - Required
   * - :code:`progress`
     - Print what the search is doing and the cost of the best candidate so far to standard error, at most every this many seconds.
     - none
     - No
   * - :code:`restarts`
     - Number of further searches from other starting points (other summand orders and seeds); the cheapest result is taken.
     - :code:`0`
     - No
   * - :code:`restart_seed`
     - Seed of the orders and seeds of the restarts.
     - :code:`0`
     - No
   * - :code:`restart_threads`
     - Number of runs at a time, each of which needs the memory of a whole optimization; 0 takes the number of threads.
     - :code:`0`
     - No
   * - :code:`factorize_start`
     - With :code:`fuse_terms`, optimize a second time starting from what factorization of the results makes of them and keep the cheapest of both outputs and the factorization.
       Takes much longer and more memory on large expressions.
     - :code:`false`
     - No
   * - :code:`factorize_start_groupings`
     - The :code:`groupings` of the factorization of :code:`factorize_start`, the number of ways in which dependent contractions are grouped.
     - :code:`4`
     - No
   * - :code:`factor_moves`
     - With :code:`fuse_terms`, also factor what has been factored already, while searching.
     - :code:`true`
     - No
   * - :code:`table_moves`
     - With :code:`fuse_terms`, contract sums with sums where the contractions of a result are linearly dependent, while searching.
     - :code:`true`
     - No
   * - :code:`rebuild_moves`
     - With :code:`fuse_terms`, factorize the summands of a result anew from scratch while searching, and take that where it pays. Slower, but
       cheaper for large residuals.
     - :code:`true`
     - No
   * - :code:`max_summands_for_costly_moves`
     - The moves that try very many combinations for whole sums (:code:`rebuild_moves`, other groupings and orders of the summands for :code:`table_moves`,
       switching between factorizations, factoring anew after a rejected joint factor move) are restricted to sums with at most this many summands, or :code:`"unlimited"`. Annealing gets past the limit now and
       then.
     - :code:`256`
     - No
   * - :code:`factored_first`
     - With :code:`factor_moves`, try what builds on earlier factorizations first and the rest once the search has settled.
     - :code:`true`
     - No
   * - :code:`acceptance`
     - Which moves of the search are kept: :code:`"strict"` (only those that lower the total cost) or :code:`"annealing"` (simulated annealing), or an
       object with :code:`name` :code:`annealing` and the options :code:`rule` (:code:`"metropolis"`, or :code:`"threshold"` for threshold
       accepting), :code:`temperature` (10, in percent), :code:`cooling` (0.7, in (0, 1]),
       :code:`sweeps` (10), :code:`seed` and :code:`exploration` (0.2).
     - :code:`"strict"`
     - No
   * - :code:`method`
     - Name of the method, or an object with the method's options and its name as :code:`name`. :code:`coordinate_descent`: repeatedly
       re-factorizes one summand given what all others compute (options: :code:`max_iterations` (10), :code:`block_moves` (true: also try to contract
       a subnetwork shared by several summands, and computed by at least one of them, as a block in all of them; an object
       :code:`{"subnetworks": "already_computed" | "all_shared"}` enables the moves as well and with :code:`all_shared` also tries subnetworks that
       no summand computes yet, which finds more but is more expensive), :code:`release_moves` (true: also re-optimize all summands that share an
       intermediate at once, such that they can give it up together)).
       :code:`progressive_freeze`: fixes the summands one after the other, most expensive first (Hartono et al., ICCS 2006,
       `doi:10.1007/11758501_39 <https://doi.org/10.1007/11758501_39>`_; option :code:`max_candidates`). :code:`genetic`: genetic algorithm
       (Engels-Putzka and Hanrath, J. Chem. Phys. 134, 124106 (2011), `doi:10.1063/1.3561739 <https://doi.org/10.1063/1.3561739>`_; see
       :ref:`its options <external_interface_genetic>`).
     - :code:`coordinate_descent`
     - No
   * - :code:`report`
     - Print a summary of the optimization to stderr.
     - false
     - No
   * - :code:`merge_inputs`
     - Optimize several inputs together (as for the :code:`cse` step).
     - false
     - No
   * - :code:`flops_per_element_access`
     - How many FLOPs the machine performs in the time of one element access in main memory. Contractions and the sums that form factors of
       products are charged for the data they move with it, or with a smaller value if the data fits in the cache, see
       :code:`OptimizeOptions::roofline`. 0 counts FLOPs only.
     - 16
     - No
   * - :code:`fuse_terms`
     - Whether to decide for groups of summands with a common factor whether to fuse them, :math:`F R_1 + F R_2 \to F (R_1 + R_2)` (see
       below).
     - false
     - No
   * - :code:`share_subexpressions`
     - Whether subexpressions that several terms have in common are computed once (what a following :code:`cse` step does). Without it the
       terms are independent of each other, which is the right model for code without common subexpression elimination.
     - true
     - No

With :code:`fuse_terms` the optimizer treats every such fusion as an alternative of the terms it replaces (see :ref:`optimize-global-fusion`):
after each sweep it selects or gives up one at a time and keeps the change only if the total cost decreases. A selected fusion may change the order in
which the terms are contracted. Unlike :ref:`factor_permuted_terms <external_interface_factor_permuted_terms>`, which only adds up one tensor in
different index orders and does so unconditionally, this covers any common factor and keeps terms apart whose parts are needed elsewhere.
For a symmetrized residual, common factors are also looked for among the images of its terms under the symmetrizer.

Methods with a random component draw a seed if none is given and report it (with :code:`report`); fix the :code:`seed` for reproducible results.
The optimized cost is the cost of all distinct subexpressions, which is what a following :code:`cse` step can exploit. Whether a lower operation count
means a shorter runtime has to be checked for the case at hand.

.. _external_interface_genetic:

The options of the method :code:`genetic` (see :ref:`optimize-global` for what they mean):

.. list-table::
   :header-rows: 1

   * - Option
     - Value
     - Default
   * - :code:`candidates`
     - :code:`blocks`, :code:`beam`, :code:`dominant` or :code:`all`
     - :code:`dominant`
   * - :code:`max_blocks`, :code:`beam_width`
     - integer; separate shared subtrees per tree (:code:`blocks`) and subtrees kept per set of tensors (:code:`beam`, positive)
     - 2, 16
   * - :code:`max_candidates_per_term`, :code:`max_candidates_total`
     - integer, 0: no limit
     - 2100000, 20000000
   * - :code:`population`, :code:`generations`, :code:`reproduction`, :code:`tournament`
     - positive integer (:code:`population` at least 2)
     - 20, 50, 2, 3
   * - :code:`crossover`
     - :code:`linked` or :code:`uniform`
     - :code:`linked`
   * - :code:`mutation`, :code:`min_mutation`, :code:`exchange`, :code:`block_mutation`, :code:`local_search`
     - percent
     - 50, 10, 20, 50, 0
   * - :code:`discovery`, :code:`discovery_bias` (with :code:`fuse_terms` and :code:`factor_moves`)
     - percent
     - 20, 75
   * - :code:`genes_per_mutation`
     - integer, 0: scales with the number of terms
     - 0
   * - :code:`local_search_moves`
     - :code:`terms`, :code:`shared` or :code:`both`
     - :code:`both`
   * - :code:`patience`, :code:`restarts`
     - integer
     - 20, 2
   * - :code:`initial_states`
     - array of :code:`sequential`, :code:`coordinate_descent`, :code:`progressive_freeze`
     - all three
   * - :code:`time_limit`
     - seconds
     - none
   * - :code:`polish`
     - boolean
     - true
   * - :code:`seed`
     - integer
     - random

:code:`replay` is an object with the following properties:

.. list-table::
   :header-rows: 1

   * - Option
     - Description
     - Default
     - Required
   * - :code:`volatile`
     - Identifies the volatile tensors. Either a single entry or an array of entries, where each entry is a String (a full-match regular expression
       for the tensor label), an object with a :code:`label` property or an object with an :code:`expr` property (a serialized tensor) and an
       optional :code:`tensor_equality_mode` (:code:`identity`, :code:`block` or :code:`shape`). The objects accept the same properties as the
       :code:`contains` rules of the :code:`filter` step, except that :code:`tensor_equality_mode` defaults to :code:`block`. A tensor is volatile if
       it matches any of the entries.
     - -
     - Yes
   * - :code:`weight`
     - Weight of the cost of contractions involving volatile tensors, relative to the ones that don't (conceptually the number of evaluations).
     - 1.0
     - No
   * - :code:`intermediate_label`
     - Label prefix of the persistent intermediates (see below). Has to be unique among all :code:`optimize` steps.
     - :code:`Persistent`
     - No
   * - :code:`persistent_id`
     - Name of the sub-ID referring to the persistent part of an output.
     - :code:`persistent`
     - No
   * - :code:`volatile_id`
     - Name of the sub-ID referring to the volatile part of an output.
     - :code:`volatile`
     - No

With :code:`replay`, every largest subexpression that contains at least two tensors but no volatile one is replaced by a *persistent*
intermediate, which only needs to be computed once. Equal subexpressions share an intermediate across all inputs of the step. Every input then
produces two outputs: the definitions of the persistent intermediates (the *persistent* part) and the input's optimized expressions, which
reference these intermediates (the *volatile* part). For every ID :code:`<id>` under which the outputs can be referenced (including the step ID
itself), the two parts are available as :code:`<id>.persistent` and :code:`<id>.volatile`. :code:`<id>` still refers to both parts.

The main use case is to export the persistent parts into their own code section, which is run once, before the sections that are run in every
iteration:

.. code-block:: json

   {
       "steps": [
           {
               "id": "opt",
               "kind": "optimize",
               "inputs": "biorth",
               "options": {
                   "replay": { "volatile": "T\\d\\w*", "weight": 10 }
               }
           },
           {
               "id": "treeify",
               "kind": "to_export_tree",
               "inputs": "opt"
           },
           {
               "kind": "export",
               "inputs": "treeify",
               "options": {
                   "language": "itf",
                   "output": "code.itfaa",
                   "grouping": {
                       "Init": "persistent",
                       "Residual": "res.volatile"
                   }
               }
           }
       ]
   }

Only the steps relevant for this feature are shown.

Keep the following in mind:

- A persistent intermediate that is used by several outputs is only part of the persistent part of the first of them. Use the step-wide
  :code:`<step>.persistent` to get all of them.
- There are no dependencies between the parts of an output, so exporting both into the same group gives no guarantee that the intermediates are
  computed before they are used. Put them into different groups.
- Don't reference both an ID and one of its sub-IDs in the :code:`grouping` of the :code:`export` step, as it is unspecified which of them takes
  effect.
- Steps that merge their inputs (e.g. :code:`cse` with :code:`merge_inputs`) merge the parts back together if given both of them.


output
^^^^^^

Outputs expressions in the chosen markup style. Mainly intended for debugging purposes.

.. list-table::
   :header-rows: 1

   * - Input
     - Output
   * - Expression
     - None


.. list-table:: Options
   :header-rows: 1

   * - Option
     - Description
     - Default
     - Required
   * - :code:`format`
     - Markup style to print in. :code:`latex` prints a LaTeX representation; :code:`serialize` prints SeQuant's own textual serialization format (see
       :ref:`io-Serialization`).
     - :code:`serialize`
     - No
   * - :code:`annotate_symmetry`
     - Only relevant for :code:`format: serialize`. Whether to include symmetry annotations in the printed representation.
     - true
     - No


project
^^^^^^^

Performs the chosen projection with the inputs.

.. list-table::
   :header-rows: 1

   * - Input
     - Output
   * - Expression
     - Expression


.. list-table:: Options
   :header-rows: 1

   * - Option
     - Description
     - Default
     - Required
   * - :code:`method`
     - Projection method to apply. Currently, the only supported value is :code:`biorthogonal`, which transforms the result into a biorthogonal basis.
     - -
     - Yes

.. note::
   Unlike in the :ref:`v1 driver <external_interface_v1>`, there is no no-op (:code:`primitive`) value for :code:`method` - simply omit this step if no
   projection is needed.


read_input
^^^^^^^^^^

Reads and parses expressions from files.

.. list-table::
   :header-rows: 1

   * - Input
     - Output
   * - None
     - Expression


This step does not accept any options.


simplify
^^^^^^^^

Simplifies the given expressions.

.. list-table::
   :header-rows: 1

   * - Input
     - Output
   * - Expression
     - Expression


This step does not accept any options.


sort
^^^^

Sorts the input expressions into lexicographic order: the summands of every sum are sorted, as are the factors of every
product insofar as they commute. Unlike the order produced by :code:`canonicalize`, which is based on hash values, this
order depends only on the expressions themselves (tensors with the cardinal tensor labels of the context come first) and
is hence stable across changes of the hashing algorithm. The order of the expressions within an input is not changed.

.. list-table::
   :header-rows: 1

   * - Input
     - Output
   * - Expression
     - Expression


This step does not accept any options.


spintracing
^^^^^^^^^^^

Spintraces the given expressions. That is, it performs spin-integration and potentially also spin-summation.

.. list-table::
   :header-rows: 1

   * - Input
     - Output
   * - Expression
     - Expression


.. list-table:: Options
   :header-rows: 1

   * - Option
     - Description
     - Default
     - Required
   * - :code:`algorithm`
     - Spintracing algorithm to use. :code:`rigorous` applies an algorithm that works for all cases; :code:`closed_shell` applies a cheaper algorithm
       that assumes a closed-shell reference.
     - :code:`rigorous`
     - No

.. note::
   There is no :code:`none` value for :code:`algorithm` - simply omit this step if spintracing isn't needed.


substitute
^^^^^^^^^^

Makes substitutions in the given expressions. Substitution targets and their replacements are given directly as serialized expressions in the options
(there is no mechanism to source them from another step's output); they are applied in the order in which they are declared, with each rule operating
on the result of the previous one.

.. list-table::
   :header-rows: 1

   * - Input
     - Output
   * - Expression
     - Expression


.. list-table:: Options
   :header-rows: 1

   * - Option
     - Description
     - Default
     - Required
   * - :code:`substitutions`
     - Object mapping a serialized expression identifying what to match (the key) to a serialized expression it shall be replaced with (the value).
       Multiple entries are applied in order.
     - -
     - Yes
   * - :code:`tensor_equality_mode`
     - Controls how tensors are compared while matching substitution targets: :code:`identity` requires exact index labels to match, whereas
       :code:`block`/:code:`shape` (synonyms) only compare index spaces (and basis instances, if any), ignoring concrete index labels.
     - :code:`block`
     - No
   * - :code:`result_relabeling`
     - Object mapping an old result label to a new one. After substitutions have been applied to an expression, if its result label matches a key in
       this map, it is renamed to the associated value.
     - :code:`{}`
     - No
   * - :code:`keep_unchanged`
     - Whether an input that none of the substitutions changed is still emitted (as is), so that there is exactly one output per input, in input order.
     - false
     - No

.. note::
   Unlike most other steps, :code:`substitute` does not propagate the named aliases of its inputs onto its outputs - downstream steps need to reference
   its outputs via the auto-generated :code:`<step_id>.<index>` scheme (or via this step's own :code:`outputs` property). Additionally, if none of the
   expressions belonging to a given input end up changed by any substitution, that input is dropped from the output entirely rather than being passed
   through unchanged (unless :code:`keep_unchanged` is set).


to_export_tree
^^^^^^^^^^^^^^

Converts the given expressions into a tree data structure suitable for exports.

.. list-table::
   :header-rows: 1

   * - Input
     - Output
   * - Expression
     - ExportTree


This step does not accept any options.


validate
^^^^^^^^

Validates the given expressions, e.g. checking that indices occur at most twice within a product, that all summands of a sum share the same external
indices, and that a result's declared indices are consistent with those actually occurring in its expression. Processing is aborted as soon as the
first invalid expression is encountered.

.. list-table::
   :header-rows: 1

   * - Input
     - Output
   * - Expression
     - None


This step does not accept any options.

.. note::
   Since this step never produces any output, it is typically used without an explicit :code:`id`.



Examples
--------

.. code-block:: json

   {
     "driver_format_version": 2,
     "index_spaces": [
       {
         "label": "a",
         "size": 1000,
         "real_valued": true
       },
       {
         "label": "u",
         "size": 5,
         "real_valued": true
       },
       {
         "label": "i",
         "size": 80,
         "real_valued": true
       },
       {
         "label": "F",
         "size": 1500,
         "real_valued": true
       }
     ],
     "steps": [
       {
         "id": "input",
         "kind": "read_input",
         "options": {
           "file_path": [
             "nevpt2/nevpt2_en0.inp",
             "nevpt2/nevpt2_en.inp",

             "nevpt2/nevpt2_res1_i1.inp",
             "nevpt2/nevpt2_res1_s0.inp",
             "nevpt2/nevpt2_res2_s1_singles.inp",
             "nevpt2/nevpt2_res1_s1.inp",

             "nevpt2/nevpt2_res2_p0.inp",
             "nevpt2/nevpt2_res2_p2.inp",
             "nevpt2/nevpt2_res2_i2.inp",
             "nevpt2/nevpt2_res2_p1.inp",
             "nevpt2/nevpt2_res2_s1.inp",
             "nevpt2/nevpt2_res2_s2.inp"
           ],
           "default_symmetry": "antisymmetric"
         },
         "outputs": {
           "ecc0": "0",
           "ecc": "1",
           "en": "0-1",
           "res1": "2-5",
           "res1_i1": "2",
           "res1_s0": "3",
           "res2_s1_singles": "4",
           "res1_s1": "5",
           "res2": "6-11",
           "res2_p0": "6",
           "res2_p2": "7",
           "res2_i2": "8",
           "res2_p1": "9",
           "res2_s1": "10",
           "res2_s2": "11",
           "res": "2-11"
         }
       },
       {
         "kind": "validate",
         "inputs": "input"
       },
       {
         "id": "DF",
         "kind": "density_fitting",
         "inputs": "input",
         "options": {
           "auxiliary_space": "F"
         }
       },
       {
         "id": "traced",
         "kind": "spintracing",
         "inputs": "DF",
         "options": {
           "algorithm": "closed_shell"
         }
       },
       {
         "id": "biorth",
         "kind": "project",
         "inputs": "traced.res",
         "options": {
           "method": "biorthogonal"
         }
       },
       {
         "id": "opt",
         "kind": "optimize",
         "inputs": [
           "traced.en",
           "biorth"
         ]
       },
       {
         "id": "treeify",
         "kind": "to_export_tree",
         "inputs": "opt"
       },
       {
         "kind": "export",
         "inputs": "treeify",
         "options": {
           "language": "itf",
           "optimize": true,
           "output": "nevpt2_v2.itfaa",
           "grouping": {
             "Energy0": "ecc0",
             "Energy": "ecc",
             "Residual": "res"
           },
           "relative_order": [
             "ecc0",
             "ecc",
             "res1_i1",
             "res1_s0",
             "res2_s1_singles",
             "res1_s1",
             "res2_p0",
             "res2_p2",
             "res2_i2",
             "res2_p1",
             "res2_s1",
             "res2_s2"
           ],
           "imports": {
             "R2{a1;i1}": "R2:ec"
           },
           "meta": {
             "index_spaces": {
               "a": {
                 "name": "External",
                 "tag": "e"
               },
               "u": {
                 "name": "Active",
                 "tag": "a"
               },
               "i": {
                 "name": "Closed",
                 "tag": "c"
               },
               "F": {
                 "name": "BasisMp2Fit",
                 "tag": "F"
               }
             },
             "min_index_id": 1
           }
         }
       }
     ]
   }

This is an abridged excerpt. The full, runnable driver file can be found at
:file:`utilities/external-interface/examples/nevpt2_v2.json`; it additionally demonstrates the :code:`batch_indices` step and merging several inputs
into a single :code:`export` step.
