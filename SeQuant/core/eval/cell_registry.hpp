#ifndef SEQUANT_CORE_EVAL_CELL_REGISTRY_HPP
#define SEQUANT_CORE_EVAL_CELL_REGISTRY_HPP

#include <SeQuant/core/container.hpp>
#include <SeQuant/core/eval/cache_manager.hpp>  // BatchContext
#include <SeQuant/core/eval/cell_table.hpp>
#include <SeQuant/core/eval/ordered_dump.hpp>
#include <SeQuant/core/eval/result.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/macros.hpp>

#include <algorithm>
#include <functional>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>

namespace sequant::eval {

/// \c CacheManager<TreeNode, force_hash_collisions>::BatchContext does not
/// depend on either template parameter (see cache_manager.hpp), so this is
/// literally the same type under every instantiation -- naming it here lets
/// this header (and its tests) spell it without a CacheManager instance.
using BatchContextEntry = sequant::BatchContextEntry;
/// One entry per enclosing realized batch loop, outermost first.
using BatchContext = container::svector<BatchContextEntry>;
/// A batch loop's realized placement; see \c dag_scope.hpp.
using DagScopeLevel = sequant::DagScopeLevel;

/// Wiring \c CellRegistry needs from its owner (the ordered executor) but must
/// not construct itself: the cross-call \c PersistentValueStore (a \c
/// CacheManager member, one instance per top-level evaluation call, outliving
/// any one \c CellRegistry), the map from a table value id to the canonical
/// hash that the store and the \c CacheManager scope caches both key
/// persistence on, and an optional metering hook. Every field defaults to
/// "off": a \c CellRegistry built with a default-constructed \c
/// CellRegistryHooks does no persistence or bytes tracking (persistent cells
/// are never seeded or published, and \c live_bytes stays a bookkeeping-only
/// counter nobody observes).
struct CellRegistryHooks {
  /// Cross-call persistence store; \c seed_persistent reads it, \c set
  /// publishes to it. Null disables both.
  PersistentValueStore* persistent = nullptr;
  /// A table value id's canonical hash, the key \c persistent is addressed
  /// by. Required (alongside \c persistent) for seeding/publishing; a null
  /// function disables both exactly as a null \c persistent does.
  std::function<std::size_t(std::size_t value_id)> hash_of;
  /// Metering: invoked with the new \c live_bytes total after every change.
  /// May be empty -- \c CellRegistry does not require a metering consumer.
  /// Must not throw: it is also called while cells are released, which
  /// happens during stack unwinding too.
  std::function<void(std::size_t live_bytes)> on_bytes_changed;
  /// Invoked with a value about to be stored in a cell (\c set ); what it
  /// returns is stored in its place. Lets the owner store a value in another
  /// form (on disk, see \c Result::on_disk ). May be empty.
  std::function<ResultPtr(CellId, ResultPtr)> stored_form;
  /// Whether the value of a cell that is assembled from the batches of a
  /// loop should be assembled in its on-disk form from the start (see
  /// \c BackendArrayOps::make_zeros_on_disk ). Empty means never.
  std::function<bool(CellId)> assemble_on_disk;
  /// Accounting: invoked after a value is stored in a cell (\c set ), with
  /// the cell and the value. May be empty.
  std::function<void(CellId, ResultPtr const&)> on_set;
  /// Accounting: invoked when a consumer's operand read is served from a
  /// cell (\c CellReadResolver::fetch ), with the cell and the whole value
  /// it holds, before any slicing. May be empty.
  std::function<void(CellId, ResultPtr const&)> on_read;
  /// Whether a fill-once violation throws (see \c CellRegistry::set). The
  /// default is the process-wide env gate \c eval::strict_fill_once(), which
  /// is latched on its first call anywhere in the process -- so a test that
  /// needs strictness sets this field instead of the environment, which by
  /// then may be too late to have any effect.
  bool strict_fill_once = eval::strict_fill_once();
};

/// Runtime side of the cell table: the current result of each cell. This is
/// the owner of those results: it tracks the live byte
/// total across held slots, enforces fill-once (a non-persistent cell produced
/// twice without an intervening clear is a duplicate producer -- a bug, not a
/// legitimate replay), and seeds/publishes persistent cells through a \c
/// PersistentValueStore so they survive across top-level evaluation calls
/// without depending on the scope caches' own persistence. Bound cells
/// are cleared at the start of every batch of a loop instance they are bound
/// to (the per-batch scratch reset, expressed on cells).
///
/// Orientation convention, shared with the \c CacheManager scope caches: a cell
/// holds the value in its node's canonical orientation, and every reader
/// applies that node's own \c CanonTransform once. A producer therefore stores
/// \c convert_canon_orientation(node, result) -- a computed node's result
/// arrives oriented, and the transform is an involution -- matching \c
/// CacheManager::store_and_access. The whole transform converts, phase and
/// elementwise conjugation alike: converting by the phase alone would hand a
/// conjugation-bearing node back conjugated at every read, and storing the
/// oriented value instead would double-apply the transform at every read and
/// flip the sign of every value whose canonicalization needed an odd
/// permutation.
class CellRegistry {
 public:
  explicit CellRegistry(CellTable const& table, CellRegistryHooks hooks = {})
      : table_(&table), hooks_(std::move(hooks)) {
    slots_.resize(table.cells.size());
    for (CellId c = 0; c < table.cells.size(); ++c) {
      auto const& cell = table.cells[c];
      switch (cell.production.kind) {
        case ProductionKind::Build:
          build_at_[cell.value_id].push_back(c);
          break;
        case ProductionKind::Assemble:
          assemble_at_[cell.value_id].push_back(c);
          break;
        case ProductionKind::Leaf:
          leaf_of_[cell.value_id] = c;
          break;
      }
    }
  }

  /// Seeds every persistent cell whose canonical hash is currently held by
  /// \c hooks_.persistent with the store's value. A no-op for a cell the
  /// store does not (yet) hold, and
  /// entirely a no-op when \c hooks_.persistent or \c hooks_.hash_of is
  /// unset. Intended to run once, right after construction, before the first
  /// read of this evaluation call (see \c run_ordered_schedule_pre_results).
  void seed_persistent() {
    if (!hooks_.persistent || !hooks_.hash_of) return;
    for (CellId c = 0; c < slots_.size(); ++c) {
      TableCell const& cell = table_->cells[c];
      if (!cell.persistent) continue;
      ResultPtr v = hooks_.persistent->get(hooks_.hash_of(cell.value_id));
      if (!v) continue;
      Slot& s = slots_[c];
      assign(c, s, std::move(v));
      s.filled_since_clear = true;
    }
  }

  /// Production: overwrites the cell's current result. Fill-once: a
  /// non-persistent cell already holding a value that was neither taken,
  /// released nor cleared since (\c filled_since_clear) is a duplicate
  /// producer -- see \c
  /// CellRegistryHooks::strict_fill_once (throws a named \c
  /// Exception, defaulting to the \c SEQUANT_UT_STRICT_FILL_ONCE env
  /// gate; a plain \c SEQUANT_ASSERT otherwise). Persistent cells are excluded
  /// from this check, exactly as \c CacheManager::entry::store excludes its own
  /// persistent entries: they legitimately re-store across batch replays and
  /// repeated top-level evaluation calls (e.g. successive CC iterations), often
  /// with no table-declared clear between productions. A persistent cell is
  /// published to \c hooks_.persistent (when set) on every production,
  /// mirroring what it now holds.
  void set(CellId c, ResultPtr v) {
    auto& s = slot(c);
    TableCell const& cell = table_->cells[c];
    if (!cell.persistent && s.filled_since_clear) {
      if (hooks_.strict_fill_once)
        throw Exception(
            "CellRegistry::set: cell#" + std::to_string(c) + " (value " +
            std::to_string(cell.value_id) +
            ") filled twice without an intervening clear (duplicate "
            "producer) -- cache-fill-once violated");
      SEQUANT_ASSERT(!s.filled_since_clear &&
                     "CellRegistry::set: fill-once violated");
    }
    // Before the slot is touched: a throwing hook must leave it as it was.
    ResultPtr stored =
        hooks_.stored_form ? hooks_.stored_form(c, std::move(v)) : std::move(v);
    assign(c, s, std::move(stored));
    s.filled_since_clear = true;
    if (cell.persistent && hooks_.persistent && hooks_.hash_of)
      hooks_.persistent->put(hooks_.hash_of(cell.value_id), s.value);
    if (hooks_.on_set) hooks_.on_set(c, s.value);
  }

  /// \return whether the value of cell \p c , about to be assembled from the
  ///         batches of a loop, should be assembled on disk (see
  ///         \c CellRegistryHooks::assemble_on_disk )
  [[nodiscard]] bool assemble_on_disk(CellId c) const {
    return hooks_.assemble_on_disk && hooks_.assemble_on_disk(c);
  }

  /// Reports an operand read served from cell \p c to the accounting hook
  /// (\c CellRegistryHooks::on_read ); \p whole is the value the cell held.
  void note_read(CellId c, ResultPtr const& whole) const {
    if (hooks_.on_read) hooks_.on_read(c, whole);
  }

  /// The cell's current result, or null if unset; never throws.
  [[nodiscard]] ResultPtr peek(CellId c) const { return slot(c).value; }

  /// A read: the cell's current result, which stays in the cell for its
  /// later readers. Throws if the cell has none.
  [[nodiscard]] ResultPtr read(CellId c) {
    auto& s = slot(c);
    if (!s.value) throw no_result("read", c);
    return s.value;
  }

  /// The last read of the cell in its epoch (\c ReleasePlan::last_read, \c
  /// ReleasePlan::last_assemble): the reader takes the value over and the
  /// registry drops its own reference. Holding on would both pin the memory
  /// and make the buffer look shared to the reader that just took it -- the
  /// same thing \c CacheManager::entry::access() does at the same point for
  /// the scope cache. A later production of the cell is a fresh one. A
  /// persistent cell is never given away: for it this is \c read. Throws if
  /// the cell has no result.
  [[nodiscard]] ResultPtr take(CellId c) {
    auto& s = slot(c);
    if (!s.value) throw no_result("take", c);
    if (table_->cells[c].persistent) return s.value;
    s.filled_since_clear = false;
    ResultPtr out = s.value;
    assign(c, s, nullptr);
    return out;
  }

  /// Lets the cell's result go: the schedule has no reader of it left in this
  /// epoch (\c ReleasePlan::after). A no-op for a persistent cell and for a
  /// cell holding nothing (its last reader took it, or it was not produced
  /// this epoch).
  void release(CellId c) noexcept {
    if (c >= slots_.size() || table_->cells[c].persistent) return;
    Slot& s = slots_[c];
    if (!s.value) return;
    s.filled_since_clear = false;
    assign(c, s, nullptr);
  }

  /// Batch start: drops every cell bound to loop instance \p k -- the
  /// per-batch scratch reset, expressed on cells instead of on a whole
  /// scope's storage. A cell is bound to \p k either explicitly (\c
  /// detail::bound_instances: a carried \c sliced position or a \c
  /// partial_over reduction on \p k) or implicitly, for a non-persistent
  /// cell whose own declared home scope's deepest loop instance is \p k: the
  /// executor re-runs whatever this cell's tree position computes fresh
  /// every batch of that position's innermost enclosing loop (a step's own
  /// block for a Build; a block-close aggregation for an Assemble),
  /// independent of whether the value it holds happens to carry \p k as a
  /// mode or a reduced axis -- a "whole" cell unsliced and unsummed on its
  /// own home loop is still re-run every batch of it; how long the result
  /// is then read for is the release plan's business. A persistent
  /// cell is never cleared here (by definition it is bound to no loop
  /// instance -- see \c TableCell::persistent -- so neither check ever
  /// matches it; the explicit \c continue is a defensive redundant guard).
  /// A \c produce_if_absent cell is the one exception to the implicit rule:
  /// it is precisely a cell whose home scope sits inside a loop it is not
  /// bound to, and the table says it is produced on first visit and reused on
  /// every later batch of that loop (the executor's Build step skips its
  /// production while it is resident), so the implicit "its scope's innermost
  /// loop is \p k" clear would defeat the flag by dropping it at every batch
  /// boundary. Such a cell is cleared only on an instance it is genuinely
  /// bound to. Also resets the fill-once mark of every cell it clears: the
  /// boundary this crosses is exactly the one \c set's fill-once check must
  /// not treat as a duplicate producer across.
  void clear_bound_to(LoopKey const& k) {
    for (CellId c = 0; c < slots_.size(); ++c) {
      TableCell const& cell = table_->cells[c];
      if (cell.persistent) continue;
      bool bound = false;
      for (LoopKey const& b : detail::bound_instances(cell))
        if (detail::same_key(b, k)) {
          bound = true;
          break;
        }
      if (!bound && !cell.produce_if_absent && !cell.scope.path.empty() &&
          detail::same_key(cell.scope.path.back().first, k))
        bound = true;
      if (!bound) continue;
      Slot& s = slots_[c];
      assign(c, s, nullptr);
      s.filled_since_clear = false;
    }
  }

  /// \return the sum, over every slot currently holding a value (persistent
  /// and non-persistent alike), of the \c Result::size_in_bytes() it measured
  /// when stored. A value that grows while held (a pending view that
  /// materializes) is counted at its stored size.
  [[nodiscard]] std::size_t live_bytes() const { return live_bytes_; }

  /// Re-charges cell \p c's held value at \p bytes (what a measurement of it
  /// found) instead of what \c set charged: the ordered run recorder
  /// measures each production once (Result::measured_size_in_bytes, a
  /// collective on the TiledArray backend) and hands the number here, so
  /// live_bytes() is meaningful on an untraced build whenever a run is
  /// being recorded. A no-op for a cell holding no value.
  void recharge(CellId c, std::size_t bytes) {
    Slot& s = slot(c);
    if (!s.value) return;
    // the value stays (assign is the only writer of it); only what it is
    // charged changes
    account(-static_cast<std::ptrdiff_t>(s.charged_bytes));
    s.charged_bytes = bytes;
    account(static_cast<std::ptrdiff_t>(bytes));
  }

  /// value ids (TableCell::value_id) of every slot currently holding a value,
  /// each id once, in increasing cell order
  [[nodiscard]] container::svector<std::size_t> live_value_ids() const {
    container::svector<std::size_t> out;
    std::set<std::size_t> seen;
    for (CellId c : live_)
      if (seen.insert(table_->cells[c].value_id).second)
        out.push_back(table_->cells[c].value_id);
    return out;
  }

  /// Invokes \p f(CellId, ResultPtr const&) for every slot currently holding
  /// a value -- the registry-side source \c on_peak_liveset walks once
  /// storage moves fully onto the table. \p f must not change this registry
  /// (no \c set, \c take, \c release, ...): the walk iterates the set of
  /// live cells, which such a change would invalidate.
  template <typename F>
  void for_each_live(F&& f) const {
    for (CellId c : live_) {
      SEQUANT_ASSERT(slots_[c].value);
      f(c, slots_[c].value);
    }
  }

  /// \return whether some slot currently holds \p value (pointer identity).
  /// Read-only: spends no life.
  [[nodiscard]] bool holds(ResultPtr const& value) const {
    return value && cells_of_.contains(value.get());
  }

  /// \return whether some slot currently holds \p value (pointer identity)
  /// and \p pred(CellId) is true for its cell. Visits only the cells holding
  /// \p value. Read-only: spends no life.
  template <typename Pred>
  [[nodiscard]] bool holds_if(ResultPtr const& value, Pred&& pred) const {
    if (!value) return false;
    auto const it = cells_of_.find(value.get());
    return it != cells_of_.end() && std::ranges::any_of(it->second, pred);
  }

  /// \return whether cell \p c is a non-persistent cell holding no value:
  /// taken by its last reader, released, cleared, or not produced yet. A
  /// persistent cell is never given away, so it is never reported as drained
  /// even when it happens to hold no value yet (e.g. before its first
  /// production this evaluation).
  [[nodiscard]] bool drained(CellId c) const {
    return !table_->cells[c].persistent && !slot(c).value;
  }

  [[nodiscard]] CellTable const& table() const { return *table_; }

  [[nodiscard]] std::optional<CellId> build_cell_at(
      std::size_t vid, CellScope const& scope) const {
    return find_at(build_at_, vid, scope);
  }
  [[nodiscard]] std::optional<CellId> assemble_cell_at(
      std::size_t vid, CellScope const& scope) const {
    return find_at(assemble_at_, vid, scope);
  }
  [[nodiscard]] std::optional<CellId> leaf_cell(std::size_t vid) const {
    auto it = leaf_of_.find(vid);
    if (it == leaf_of_.end()) return std::nullopt;
    return it->second;
  }

  /// The value's form visible at \p scope, by residency (not exact scope
  /// equality) -- the table's own visibility contract, decided by the one
  /// shared rule \c detail::deepest_visible_form states (deepest resident
  /// form wins; at equal depth the earlier candidate does), which the table
  /// builder's read-source selection uses too. Build cells are offered
  /// first, which is how a tie prefers a Build. Leaf cells are not
  /// candidates here (see \c leaf_cell): a leaf has no scope in this sense.
  [[nodiscard]] std::optional<CellId> cell_of(std::size_t vid,
                                              CellScope const& scope) const {
    container::svector<CellId> candidates;
    if (auto it = build_at_.find(vid); it != build_at_.end())
      candidates.assign(it->second.begin(), it->second.end());
    if (auto it = assemble_at_.find(vid); it != assemble_at_.end())
      candidates.insert(candidates.end(), it->second.begin(), it->second.end());
    return detail::deepest_visible_form(*table_, candidates, scope);
  }

 private:
  struct Slot {
    ResultPtr value;
    /// Fill-once tripwire: true once \c value has been \c set() since the
    /// last time this slot was emptied (by \c clear_bound_to, \c take or
    /// \c release). See \c set.
    bool filled_since_clear = false;
    /// What \c value was charged to \c live_bytes_ when it was stored. A
    /// held result's size may change while held (a pending view materializes
    /// when a reader asks for its value), so releasing it must give back what
    /// was charged, not what it measures now.
    std::size_t charged_bytes = 0;
  };
  Slot& slot(CellId c) {
    if (c >= slots_.size())
      throw Exception("CellRegistry: cell id out of range");
    return slots_[c];
  }
  Slot const& slot(CellId c) const {
    return const_cast<CellRegistry*>(this)->slot(c);
  }
  [[nodiscard]] Exception no_result(char const* op, CellId c) const {
    return Exception(std::string("CellRegistry::") + op + ": cell#" +
                     std::to_string(c) + " (value " +
                     std::to_string(table_->cells[c].value_id) +
                     ") has no current result");
  }
  std::optional<CellId> find_at(
      std::unordered_map<std::size_t, container::svector<CellId>> const& m,
      std::size_t vid, CellScope const& scope) const {
    auto it = m.find(vid);
    if (it == m.end()) return std::nullopt;
    for (CellId c : it->second)
      if (table_->cells[c].scope == scope) return c;
    return std::nullopt;
  }

  /// Applies \p delta (signed) to \c live_bytes_ and, when \c
  /// hooks_.on_bytes_changed is set, reports the new total.
  void account(std::ptrdiff_t delta) {
    live_bytes_ = static_cast<std::size_t>(
        static_cast<std::ptrdiff_t>(live_bytes_) + delta);
    if (hooks_.on_bytes_changed) hooks_.on_bytes_changed(live_bytes_);
  }

  /// Replaces the value of slot \p s (of cell \p c) with \p v (null
  /// empties it). The only writer of \c Slot::value: it keeps \c
  /// live_bytes_, \c live_ and \c cells_of_ in step with the slots.
  void assign(CellId c, Slot& s, ResultPtr v) {
    // give back what the old value was charged
    account(-static_cast<std::ptrdiff_t>(s.charged_bytes));
    s.charged_bytes = 0;
    if (s.value) {
      auto it = cells_of_.find(s.value.get());
      SEQUANT_ASSERT(it != cells_of_.end());
      if (it != cells_of_.end()) {
        auto& cells = it->second;
        auto const pos = std::ranges::find(cells, c);
        SEQUANT_ASSERT(pos != cells.end());
        if (pos != cells.end()) {
          *pos = cells.back();
          cells.pop_back();
        }
        if (cells.empty()) cells_of_.erase(it);
      }
    }
    s.value = std::move(v);
    if (!s.value) {
      live_.erase(c);
      return;
    }
    live_.insert(c);
    cells_of_[s.value.get()].push_back(c);
    // a pending view (Result::is_buffer_alias()) owns no tiles: charged 0,
    // as the tracer charges it, although size_in_bytes() reports its logical
    // size
    s.charged_bytes = s.value->is_buffer_alias() ? 0 : s.value->size_in_bytes();
    account(static_cast<std::ptrdiff_t>(s.charged_bytes));
  }

  CellTable const* table_;
  CellRegistryHooks hooks_;
  container::vector<Slot> slots_;
  std::unordered_map<std::size_t, container::svector<CellId>> build_at_,
      assemble_at_;
  std::unordered_map<std::size_t, CellId> leaf_of_;
  std::size_t live_bytes_ = 0;
  /// The cells whose slot holds a value, in cell order.
  std::set<CellId> live_;
  /// For every buffer some slot holds, the cells whose slots hold it.
  std::unordered_map<Result const*, container::svector<CellId>> cells_of_;
};

/// Resolves one consumer cell's operand fetches to table reads. Installed on
/// a scratch cache for one consumer cell at a time (\c begin_consumer resets
/// the per-operand read cursors); \c fetch is consulted by \c evaluate_impl
/// ahead of every other probe.
///
/// Positional matching -- the invariant that makes a cursor per operand value
/// sufficient, and the reason a \c Read carries no leg number:
/// 1. the table emits a consumer's \c Read entries in production-tree leg
///    order (cell_table_builder.hpp walks \c CellTableInputs::operands_of,
///    which is per-leg with repetition, left leg then right leg);
/// 2. the executor fetches a consumer's legs in that same order
///    (\c evaluate_impl requests the left operand, then the right);
/// 3. therefore the i-th surviving \c Read of one value in \c cursor_ is the
///    i-th leg of that value, and popping the front matches legs to reads
///    with no leg index anywhere. \c begin_consumer asserts (1) by checking
///    each per-value cursor is ordered by table position;
/// 4. every table value in a consumer's production tree is a direct leg. A
///    non-leg intermediate node of that tree is a transient (not a value of
///    the table) and \c fetch reports it as such; a table value reached from
///    an intermediate node instead of a leg has no \c Read of its own and
///    \c fetch throws rather than borrowing another leg's read.
class CellReadResolver {
 public:
  CellReadResolver(
      CellRegistry& reg,
      std::function<std::optional<std::size_t>(std::size_t)> vid_of_hash)
      : reg_(&reg), vid_of_hash_(std::move(vid_of_hash)) {
    // Index the table's reads by consumer once: begin_consumer runs before
    // every build step and every per-batch output evaluation, and scanning
    // the whole read list there made each step cost O(all reads).
    auto const& t = reg_->table();
    reads_of_.resize(t.cells.size());
    for (std::size_t r = 0; r < t.reads.size(); ++r)
      reads_of_[t.reads[r].consumer].push_back(r);
  }

  /// Resets the per-operand read cursors to every \c Read of \p consumer, in
  /// table order -- i.e. in the consumer's production-tree leg order, which
  /// is what makes the front of a per-value cursor the next leg to fetch
  /// (see the positional-matching invariant on this class).
  void begin_consumer(CellId consumer) {
    consumer_ = consumer;
    cursor_.clear();
    auto const& t = reg_->table();
    if (consumer >= reads_of_.size()) return;  // a cell nothing reads for
    for (std::size_t r : reads_of_[consumer]) {
      auto& c = cursor_[t.reads[r].operand_value_id];
      // Leg order == table order (invariant 1): the index is built by
      // ascending read position, so each cursor must come out ordered.
      SEQUANT_ASSERT(
          (c.empty() || c.back() < r) &&
          "CellReadResolver: a consumer's reads of one value are out of "
          "production-tree leg order");
      c.push_back(r);
    }
  }
  [[nodiscard]] CellId consumer() const { return consumer_; }

  /// \return the positions in \c CellTable::reads of every \c Read of
  ///         \p consumer, in table order; empty for a cell nothing reads for
  [[nodiscard]] container::svector<std::size_t> const& reads_of(
      CellId consumer) const {
    static container::svector<std::size_t> const none;
    return consumer < reads_of_.size() ? reads_of_[consumer] : none;
  }

  /// Tells the resolver which reads are the last use of their source (\c
  /// ReleasePlan::last_read, indexed like \c CellTable::reads): such a read
  /// takes the value over. Unset (the default), no read does. The vector must
  /// outlive the resolver's use.
  void set_last_reads(container::vector<char> const* last_reads) noexcept {
    last_reads_ = last_reads;
  }

  /// The registry this resolver reads from -- the storage the table owns.
  /// Read-only: a caller that wants to observe what a cell currently holds
  /// (a test probe, a diagnostic) goes through here; production is the
  /// executor's business.
  [[nodiscard]] CellRegistry const& registry() const noexcept { return *reg_; }

  /// \return nullopt when \p operand_node_hash is not a value of the table
  /// (a transient of this production tree, evaluated in place by the
  /// caller), or when the matched Read's source is a leaf cell with no
  /// current result yet (first touch: the caller must evaluate the leaf and
  /// call \c record_leaf; the cursor entry is left unconsumed so the same
  /// Read is served -- and consumed -- by a later fetch once the leaf is
  /// recorded). Any other matched Read whose source has no current result
  /// throws naming the consumer cell, the source cell and the value -- a
  /// well-formed table guarantees a Build cell's own source is always resident
  /// when read (registry lookups go by residency, see \c CellRegistry::cell_of,
  /// and persistent cross-call values are seeded into the registry at entry,
  /// see \c run_ordered_schedule_pre_results), so this is a genuine table/tree
  /// or recording gap, never deferred. Otherwise the sliced source: each \c
  /// (pos, key) of the matched Read's \c slice is applied as \c
  /// slice_by_loop(pos, loop), \c loop the \p ctx entry whose \c level.key()
  /// equals \c key (its current block, a doublet block for a loop over a
  /// doublet axis). Throws when the consumer has no remaining
  /// Read of that value at all (table/tree disagreement), or when a declared
  /// slice names a loop instance absent from \p ctx.
  /// \param taken_over if given, set to the value the read took over from
  ///        its source cell when it was the cell's last read (before any
  ///        slice), unless the value is kept on disk or evaluated lazily (only
  ///        what is read of it is loaded); left alone otherwise. What the read
  ///        serves -- the value, a slice or a time-reversal view of it -- keeps
  ///        that value alive through the op that consumes it
  ///        (Result::holding_source).
  [[nodiscard]] std::optional<ResultPtr> fetch(
      std::size_t operand_node_hash, BatchContext const& ctx,
      ResultPtr* taken_over = nullptr) {
    auto const vid = vid_of_hash_(operand_node_hash);
    if (!vid) return std::nullopt;  // not a value of the table: a transient
    auto it = cursor_.find(*vid);
    if (it == cursor_.end() || it->second.empty())
      throw Exception(
          "CellReadResolver: consumer cell#" + std::to_string(consumer_) +
          " has no remaining read of value " + std::to_string(*vid));
    std::size_t const read_at = it->second.front();
    Read const& r = reg_->table().reads[read_at];
    TableCell const& src_cell = reg_->table().cells[r.source];
    if (!reg_->peek(r.source)) {
      if (src_cell.production.kind == ProductionKind::Leaf)
        return std::nullopt;  // leaf first touch: cursor left unconsumed
      throw Exception("CellReadResolver: consumer cell#" +
                      std::to_string(consumer_) + " source cell#" +
                      std::to_string(r.source) + " (value " +
                      std::to_string(*vid) + ") has no current result");
    }
    it->second.erase(it->second.begin());
    // the value is a slice along the positions its source cell is sliced at
    // (a form built inside a loop; the table leaves those out of the Read's
    // own slice) and along those the Read slices it at
    last_slicing_.clear();
    for (auto const& [pos, key] : src_cell.sliced)
      last_slicing_.push_back({pos, key});
    for (auto const& [pos, key] : r.slice) last_slicing_.push_back({pos, key});
    last_sliced_positions_.clear();
    for (auto const& [pos, key] : last_slicing_)
      last_sliced_positions_.push_back(pos);
    // Record which cell this vid's read was most recently served
    // from -- operand_drained() below asks the registry whether that cell
    // still holds its value instead of caching a bool, so it can never drift
    // from what the registry actually holds.
    last_served_source_[*vid] = r.source;
    // Diagnostic (SEQUANT_UT_READ_DIAG): every table-driven read, with its
    // consumer cell, the value, the source cell and the declared slices.
    if (static bool const read_diag =
            detail::dump_enabled("SEQUANT_UT_READ_DIAG");
        read_diag)
      detail::dump_read(
          consumer_, reg_->table().cells[consumer_], *vid, r, src_cell, ctx,
          [](auto const& a, auto const& b) { return detail::same_key(a, b); });
    bool const last =
        last_reads_ && read_at < last_reads_->size() && (*last_reads_)[read_at];
    ResultPtr v = last ? reg_->take(r.source) : reg_->read(r.source);
    reg_->note_read(r.source, v);
    // a read that took the value over (see taken_over)
    if (taken_over && last && reg_->drained(r.source) && !v->is_on_disk() &&
        !v->is_lazy())
      *taken_over = v;
    for (auto const& [pos, key] : r.slice) {
      BatchContextEntry const* loop = nullptr;
      for (auto const& e : ctx)
        if (detail::same_key(e.level.key(), key)) loop = &e;
      if (!loop)
        throw Exception("CellReadResolver: read of cell#" +
                        std::to_string(r.source) + " by cell#" +
                        std::to_string(consumer_) + " binds position " +
                        std::to_string(pos) +
                        " to a loop instance not in the batch context");
      v = slice_by_loop(*v, pos, *loop);
    }
    // a value kept on disk or evaluated lazily is used from memory: a read
    // that slices it has loaded just the slice, any other loads it whole
    if (v->is_on_disk() || v->is_lazy()) v = v->in_memory();
    ++served_;
    return v;
  }

  /// \return the positions of the modes along which the value the last
  ///         successful fetch() served is a slice: those its source cell is
  ///         sliced at (\c TableCell::sliced) and those its Read slices
  ///         (\c Read::slice)
  [[nodiscard]] container::svector<std::size_t> const& last_sliced_positions()
      const noexcept {
    return last_sliced_positions_;
  }

  /// \return last_sliced_positions() with the loop instance of each
  [[nodiscard]] container::svector<std::pair<std::size_t, LoopKey>> const&
  last_slicing() const noexcept {
    return last_slicing_;
  }

  /// Records a leaf's freshly evaluated result in the registry (called after
  /// the leaf evaluator runs on \p hash's first touch): a no-op if \p hash is
  /// not a value of the table or names no Leaf cell.
  void record_leaf(std::size_t hash, ResultPtr r) {
    if (auto vid = vid_of_hash_(hash))
      if (auto leaf = reg_->leaf_cell(*vid)) {
        reg_->set(*leaf, std::move(r));
        if (on_leaf_recorded) on_leaf_recorded(*vid, *leaf);
      }
  }

  /// Optional: invoked right after \c record_leaf stored a leaf's result,
  /// with the leaf's value id and cell, so a run recorder can measure the
  /// leaf like any other production (leaves are the largest values of a
  /// CSV residual's table). Empty by default.
  std::function<void(std::size_t vid, CellId leaf)> on_leaf_recorded;

  /// Whether \p operand_node_hash's operand is currently safe for
  /// in-place accumulation -- the registry-derived counterpart of the
  /// \c CacheManager::chain_holds_shared(f.left) check that \c eval.hpp's
  /// in-place gate applies on the forest path.
  ///
  /// True in exactly two cases:
  ///  - \p operand_node_hash is not a value of this table at all (a private
  ///    transient of the current production tree, e.g. an intermediate
  ///    running total of an accumulate-in-place \c Sum chain that was never
  ///    promoted to its own cell) -- no table cell could possibly be sharing
  ///    it, exactly as \c chain_holds_shared() reports "not held" for the
  ///    analogous untracked case; or
  ///  - it is a table value, has been \c fetch()'d at least once, and its
  ///    most recent fetch's source cell (\c last_served_source_) is
  ///    currently \c CellRegistry::drained -- i.e. that read was the last
  ///    use of the source (never true for a persistent cell, which is never
  ///    given away) and took the value over (\c CellRegistry::take), so
  ///    nothing will read it again.
  ///
  /// A table value never yet \c fetch()'d through this resolver (no entry in
  /// \c last_served_source_) is reported not drained -- the safe default. The
  /// registry may well be holding that value for other readers (it is a
  /// table cell, so some cell owns it), and this resolver has no evidence
  /// either way; answering "drained" would license an in-place mutation of a
  /// buffer this evaluation is going to read again. Out-of-place costs one
  /// allocation; the wrong answer corrupts a shared value.
  [[nodiscard]] bool operand_drained(std::size_t operand_node_hash) const {
    auto const vid = vid_of_hash_(operand_node_hash);
    if (!vid) return true;
    auto const it = last_served_source_.find(*vid);
    if (it == last_served_source_.end()) return false;
    return reg_->drained(it->second);
  }

  /// Diagnostic: the number of operand fetches this resolver has actually
  /// served (table-driven, sliced-per-Read) rather than deferring to the
  /// caller (a transient, a leaf's first touch, or a value this call's
  /// runtime cache-halt gate skipped -- see \c fetch's own doc comment).
  [[nodiscard]] std::size_t served() const noexcept { return served_; }

 private:
  CellRegistry* reg_;
  std::function<std::optional<std::size_t>(std::size_t)> vid_of_hash_;
  CellId consumer_ = 0;
  /// consumer cell id -> its \c Read positions, ascending (built once in the
  /// constructor; see \c begin_consumer).
  container::vector<container::svector<std::size_t>> reads_of_;
  std::unordered_map<std::size_t, container::svector<std::size_t>> cursor_;
  std::size_t served_ = 0;
  container::vector<char> const* last_reads_ = nullptr;
  /// value id -> the CellId its most recent \c fetch was served from (see
  /// \c operand_drained). Never reset per-consumer (begin_consumer leaves it
  /// alone): "most recent" is global across the whole resolver's lifetime,
  /// not scoped to one consumer's reads.
  std::unordered_map<std::size_t, CellId> last_served_source_;
  /// the positions of the last fetch()'s slice (see last_sliced_positions)
  container::svector<std::size_t> last_sliced_positions_;
  /// the same with their loop instances (see last_slicing)
  container::svector<std::pair<std::size_t, LoopKey>> last_slicing_;
};

}  // namespace sequant::eval

#endif  // SEQUANT_CORE_EVAL_CELL_REGISTRY_HPP
