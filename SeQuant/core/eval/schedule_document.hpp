//
// Plain data types of the JSON "schedule document": the reproducible record of
// a batched-evaluation schedule (fingerprint, per-term tree shapes and node
// annotations, the value/block DAG and an optional run section), plus its
// reader, writer, shape validation and a structural comparison.
//

#ifndef SEQUANT_EVAL_SCHEDULE_DOCUMENT_HPP
#define SEQUANT_EVAL_SCHEDULE_DOCUMENT_HPP

#include <cstddef>
#include <cstdint>
#include <iosfwd>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

namespace sequant {
class Index;
}  // namespace sequant

namespace sequant::eval::schedule {

/// the spelling of \p index in every axis label and mode list of a schedule
/// document: the V1 serializer's (proto indices joined by ","), as it appears
/// inside the term's factor strings
std::string index_label(Index const& index);

/// value of the `format` key of every schedule document
inline constexpr char const* kFormat = "sequant.schedule/1";

/// mirrors \c BatchModeType
enum class ModeKind : std::uint8_t { Contracted, External };

/// a batched axis; label = index_label(axis index)
struct AxisRecord {
  std::string label;
  ModeKind kind;
};

/// per-contraction-node batch annotation
struct NodeAnnotationRecord {
  std::vector<AxisRecord> axes, opened_here;
  bool order_aware = false;
  /// the node is held: produced at the root scope, outside the loops of
  /// its consumer (NodeBatchAnnotation::root_scope); written only when true
  bool root_scope = false;
};

/// binary tree shape: a leaf carries an ordinal (into the term's factors), an
/// inner node has two children. Deep-copyable.
struct TreeShape {
  std::optional<std::size_t> leaf;
  std::unique_ptr<TreeShape> left, right;

  TreeShape() = default;
  TreeShape(std::size_t ordinal) : leaf(ordinal) {}
  TreeShape(TreeShape const& other)
      : leaf(other.leaf),
        left(other.left ? std::make_unique<TreeShape>(*other.left) : nullptr),
        right(other.right ? std::make_unique<TreeShape>(*other.right)
                          : nullptr) {}
  TreeShape(TreeShape&&) noexcept = default;
  TreeShape& operator=(TreeShape const& other) {
    if (this != &other) {
      TreeShape tmp(other);
      *this = std::move(tmp);
    }
    return *this;
  }
  TreeShape& operator=(TreeShape&&) noexcept = default;
};

/// why \p tree is not a tree over \p nfactors factors (a node lacking a
/// child, a leaf out of range or repeated, a factor unused), or nullopt when
/// it is
std::optional<std::string> leaf_permutation_error(TreeShape const& tree,
                                                  std::size_t nfactors);

struct TermRecord {
  std::string key = {};
  std::vector<std::string> factors = {};
  std::string scalar = {};
  /// nullopt = pure scalar term, or !pinnable
  std::optional<TreeShape> tree = {};
  std::vector<NodeAnnotationRecord> nodes = {};
  /// false: the term is not a tensor product (a factor is a Sum or a
  /// Variable), so the optimizer's choice for it is not recorded (tree is
  /// null, nodes empty) and a pin refuses it; the term is still listed so
  /// the root's term set is complete
  bool pinnable = true;
};

struct RootRecord {
  std::string label;
  std::vector<TermRecord> terms;
};

/// the Context settings a term key depends on (see opt::schedule::term_key)
struct ContextRecord {
  std::string vacuum, spbasis;
  bool strict_braket_symmetry = false;
  std::vector<std::string> cardinal_tensor_labels;
  /// CanonicalizeOptions::method, as to_wstring spells it, and
  /// CanonicalizeOptions::ignore_named_index_labels, of the Context's
  /// canonicalization options (the defaults when it sets none)
  std::string canonicalization_method;
  bool ignore_named_index_labels = false;
};

struct Fingerprint {
  std::vector<std::string> roots;
  /// IndexBasis::base_key() -> (contracted, external): the batchability
  /// predicates evaluated on one index of each basis present in the forest
  std::map<std::string, std::pair<bool, bool>> batchable;
  std::vector<std::string> volatile_leaves;
  bool persistent_only = false, batch_spectator_indices = false;
  double accumulation_factor = 1;
  std::string scheduler, objective_function, reorder;
  std::map<std::string, std::string> cse;  // CSEOptions fields as strings
  std::vector<std::string> mode_order;
  ContextRecord context;
};

/// role: LoopLocal|Reduction|LoopCarried|LoopInvariant
struct PerAxisRecord {
  std::string mode;
  std::string role;
};

struct OccurrenceRecord {
  std::string term;
  std::size_t node = 0;
  std::optional<std::size_t> consumer;
  std::vector<std::string> home, enclosing;
  std::vector<AxisRecord> opens;
  /// the value's batched result modes at this occurrence, each Lockstep
  /// (read inside the loop instance that slices it) or Assembled (read
  /// where that instance is not running)
  std::vector<PerAxisRecord> roles;
  /// how the node at this occurrence reads the stored value: empty if it is
  /// not read as a time-reversal image, else "conj" (every mode's entry
  /// None: the conjugation alone), "outer" (an outer mode, one without proto
  /// indices, has its two halves exchanged), "inner" (a mode with proto
  /// indices has) or "both"
  std::string time_reversal;
};

struct ValueRecord {
  std::string id;
  /// the short name: the root's label (with "/<term index>" when the root
  /// has several terms) and the node ordinal of the id, "R12#3", or the id
  /// itself for a root's partial sum, "R12+1"
  std::string name;
  /// "<name>[<slices>] = <operands>": the value in the form it is produced
  /// in, then a leaf's tensor label or the two operands as the value reads
  /// them, each a leaf's tensor label or an intermediate's name, joined by
  /// " + " for a Sum, " ^ " for a Power (operand ^ exponent), else " * "; an
  /// Adjoint reads its one operand followed by "⁺", a Broadcast its one
  /// operand as "broadcast(<operand>)"
  std::string expr;
  std::string hash, key;
  bool leaf = false;
  std::vector<std::string> result_modes, home_modes, enclosing_modes,
      divergent_modes;
  std::size_t home_block = 0;
  int home_depth = 0;
  bool persistent = false;
  std::size_t first_use = 0, last_use = 0;
  /// bytes the cost model prices the value at, home-relative (a per-batch
  /// slab inside a loop; see peak_profile's cell_footprint); 0 when the
  /// recorder had no cost model
  std::size_t modeled_footprint = 0;
  /// bytes of the complete value under the same model (every mode at full
  /// extent); 0 when unpriced
  std::size_t modeled_size = 0;
  std::vector<std::string> build_site, home_floor, forced_split_axes;
  std::vector<PerAxisRecord> per_axis;
  std::vector<OccurrenceRecord> occurrences;
  std::vector<std::string> siblings;
};

struct StepRecord {
  std::optional<std::string> build;
  std::optional<std::size_t> block;
};

struct BlockRecord {
  std::size_t id = 0;
  std::optional<std::size_t> parent;
  std::optional<std::string> axis;
  std::string kind;  // "root" | "contracted" | "external"
  std::size_t depth = 0;
  int slot = 0, altitude = 0, pass = 0;
  std::vector<StepRecord> steps;
  /// (value id, "AccumulateSum"|"AccumulateScatter")
  std::vector<std::pair<std::string, std::string>> outputs;
  /// Parallel to \c outputs, or empty: the number of \c steps done before
  /// each output is assembled; empty means after all of them
  /// (ScopeBlock::output_after).
  std::vector<std::size_t> output_after;
};

struct LoopRecord {
  std::string space;
  std::size_t depth = 0;
  std::string kind;
};

struct EdgeRecord {
  std::string from, to;
  bool sliced = false;
};

struct DagRecord {
  std::vector<ValueRecord> values;
  std::vector<BlockRecord> blocks;
  std::vector<LoopRecord> loops;
  std::vector<std::tuple<LoopRecord, LoopRecord, std::size_t>> loop_order;
  std::vector<EdgeRecord> edges;
};

struct RunRecord {
  std::map<std::string, std::size_t> extents, batch_targets;  // by space
  std::map<std::size_t, std::size_t> n_batches;  // block id -> count
  /// value id -> bytes (largest result a production left in its cell: a
  /// per-batch slice or partial inside a loop block; a persistent value
  /// seeded from the previous run and not re-produced is measured at
  /// seeding, as the whole value it then holds)
  std::map<std::string, std::size_t> footprint;
  /// value id -> bytes of the complete value: the assembled result of a value
  /// produced per batch, else what its production left
  std::map<std::string, std::size_t> size;
  std::map<std::string, std::size_t> builds;  // value id -> build count
  /// value id -> bytes of a leaf as the executor fetched it or, persistent,
  /// seeded it (the largest form, when more than once); leaves are not
  /// productions,
  /// so they appear here and never in builds / footprint / size
  std::map<std::string, std::size_t> leaf_bytes;
  /// value id -> wall seconds of its productions in the run: its builds,
  /// and the Assemble steps that assemble it with the per-batch builds
  /// they run, on the clock of the rank that recorded; written only when
  /// not empty
  std::map<std::string, double> seconds;
  /// optimizer settings excluded from the fingerprint
  std::map<std::string, std::string> planner;
};

struct Document {
  std::string producer_version, producer_date;
  Fingerprint fingerprint;
  std::vector<RootRecord> roots;
  std::optional<DagRecord> dag;
  std::optional<RunRecord> run;
};

/// pretty (2-space indent), keys in struct order
std::string to_json(Document const&);
void write(Document const&, std::ostream&);

/// \throws sequant::Exception on malformed or invalid documents
Document from_json(std::string_view);
Document read(std::istream&);

/// a `run` section on its own (a JSON object with the RunRecord keys), as a
/// run file shipped separately from its document holds it
/// \throws sequant::Exception on malformed or invalid input
RunRecord run_from_json(std::string_view);
std::string to_json(RunRecord const&);

/// \p json with every '<' and every U+2028/U+2029 line terminator replaced by
/// its \uXXXX escape, so that the text can be inlined into an HTML <script>
/// element: a "</script>" inside a JSON string would otherwise end the
/// element. Denotes the same JSON value as \p json.
std::string escape_for_html_script(std::string_view json);

struct Difference {
  std::string path, left, right;
};

/// structural comparison; ignores `run`, `producer_*` and, on DAG values,
/// `hash`, `key`, `first_use`, `last_use`, `modeled_footprint`,
/// `modeled_size`
std::vector<Difference> compare(Document const& a, Document const& b);

/// "roots=<n> terms=<n> values=<n> blocks=<n> depth=<n>"; the last three are
/// "-" when the document has no `dag` section. depth = the deepest nesting of
/// the block tree (number of ancestors of a block), not BlockRecord::depth
std::string summary_line(Document const&);

/// The size audit: one row per dag value, ranked by its realized slab
/// (RunRecord::leaf_bytes for a leaf, else RunRecord::footprint), with the
/// modeled slab (ValueRecord::modeled_footprint), the modeled full size, the
/// realized full size, the build count and the realized/modeled slab ratio;
/// then the modeled and the realized combined peak, each with its static
/// point and its live value ids. Both peaks are the same interval sweep over
/// the dag's [first_use, last_use] liveness (eval::interval_peak_sweep), the
/// modeled one of modeled_footprint, the realized one of the realized slab:
/// structural liveness priced with the sizes the run measured, so the two are
/// comparable term for term. Neither sees memory outside the table's values
/// (an operand's buffer a backend task still reads, a transient inside a
/// production tree, a backend's own temporaries). Rows for values the run
/// never produced print 0 realized. Byte columns print as "<n> B" below 1e6
/// and in MB/GB above; the ratio with two decimals.
/// \throws Exception when the document has no dag or run section
std::string size_audit_table(Document const& doc);

}  // namespace sequant::eval::schedule

#endif  // SEQUANT_EVAL_SCHEDULE_DOCUMENT_HPP
