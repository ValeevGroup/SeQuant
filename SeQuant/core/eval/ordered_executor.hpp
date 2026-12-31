#ifndef SEQUANT_EVAL_ORDERED_EXECUTOR_HPP
#define SEQUANT_EVAL_ORDERED_EXECUTOR_HPP

#include <SeQuant/core/batch_policy.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/eval/backend_array_ops.hpp>
#include <SeQuant/core/eval/cache_manager.hpp>
#include <SeQuant/core/eval/cell_table.hpp>
#include <SeQuant/core/eval/cell_table_builder.hpp>
#include <SeQuant/core/eval/eval.hpp>
#include <SeQuant/core/eval/eval_expr.hpp>
#include <SeQuant/core/eval/forest_combine.hpp>
#include <SeQuant/core/eval/loop_space_key.hpp>
#include <SeQuant/core/eval/op_counts.hpp>
#include <SeQuant/core/eval/ordered_dump.hpp>
#include <SeQuant/core/eval/ordered_schedule.hpp>
#include <SeQuant/core/eval/peak_profile.hpp>
#include <SeQuant/core/eval/release_plan.hpp>
#include <SeQuant/core/eval/result.hpp>
#include <SeQuant/core/eval/schedule_document.hpp>
#include <SeQuant/core/eval/value_node_map.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/tensor_canonicalizer.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/string.hpp>

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <format>
#include <functional>
#include <initializer_list>
#include <iomanip>
#include <optional>
#include <span>
#include <string>
#include <type_traits>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <variant>
#include <vector>

namespace sequant::eval {

namespace detail {

///
/// \brief Per-loop-instance (not per-type) batch count over the
/// whole \c ScopeBlock tree, for the run record. Keyed
/// by the \c LoopKey itself (the loop's stable depth+loop_slot identity, not
/// its canonical axis label, which a type-keyed count would collapse across
/// distinct same-key instances) so it is exact per realized loop.
///
[[nodiscard]] inline std::function<std::size_t(LoopKey const&)>
ordered_n_batches_by_loop(
    OrderedSchedule const& ordered,
    std::function<std::size_t(Index const&)> const& target,
    BackendArrayOps const* aops) {
  auto by_loop = std::make_shared<std::unordered_map<LoopKey, std::size_t>>();
  auto const add = [&](auto&& self, ScopeBlock const& b) -> void {
    LoopKey const key = b.level.key();
    if (!by_loop->count(key)) {
      // Refusal (not an invariant): the caller is required to install the
      // backend array-ops before a batched schedule runs. A throw, not an
      // assert -- SEQUANT_ASSERT is compiled out in non-Debug builds, and
      // without the ops there is nothing to fall back on.
      if (!aops)
        throw Exception(
            "ordered_n_batches_by_loop: a batched schedule requires backend "
            "array-ops (CacheManager::set_array_ops)");
      by_loop->emplace(key, aops->axis_batches(b.axis, target(b.axis)).size());
    }
    for (Step const& s : b.steps)
      if (auto const* child = std::get_if<ScopeBlock>(&s.value))
        self(self, *child);
  };
  for (Step const& s : ordered.root.steps)
    if (auto const* child = std::get_if<ScopeBlock>(&s.value)) add(add, *child);
  return [by_loop](LoopKey const& k) -> std::size_t {
    auto const it = by_loop->find(k);
    return it == by_loop->end() ? std::size_t{1} : it->second;
  };
}

/// The \c CellScope of the current point in the schedule walk --
/// enclosing loop instances outermost-first, one \c {level.key(),
/// level.latitude_ordinal} entry per already-opened \p ectx level, plus (the
/// two-argument overload) \p block's own \c {level.key(), latitude_ordinal}
/// entry appended last -- the one construction every table lookup this file
/// makes (\c build_cell_at / \c assemble_cell_at) goes through, so a scope a
/// lookup uses here and the scope \c cell_table_builder.hpp's \c emit_cells
/// recorded for the same point (an identical per-level construction) can
/// never drift apart. \c BatchContextEntry has no separate flat latitude
/// field (only \c level), so an enclosing entry reads
/// \c level.latitude_ordinal; \p block's own entry reads its flat
/// \c latitude_ordinal, mirroring \c emit_cells' \c child.latitude_ordinal
/// exactly (the two are the same value by construction, but this keeps the
/// two constructions textually identical rather than merely numerically
/// equal).
///
/// \note Qualified as \c eval::BatchContext (cell_registry.hpp), not the bare
/// \c BatchContext this namespace's own \c detail scope already binds to the
/// unrelated alias in peak_profile.hpp (a
/// \c svector<pair<Index,pair<size_t,size_t>>>) -- unqualified lookup from
/// inside \c sequant::eval::detail finds that closer name first, and it is
/// not the same type as \c CacheManager<N, FHC>::BatchContext (the type \p
/// ectx actually has at every call site here).
[[nodiscard]] inline CellScope current_scope(eval::BatchContext const& ectx) {
  CellScope s;
  for (auto const& e : ectx)
    s.path.push_back({e.level.key(), e.level.latitude_ordinal});
  return s;
}
/// \overload Extends the scope of \p ectx by \p block's own loop instance,
/// for a caller standing inside \p block.
[[nodiscard]] inline CellScope current_scope(eval::BatchContext const& ectx,
                                             ScopeBlock const& block) {
  CellScope s = current_scope(ectx);
  s.path.push_back({block.level.key(), block.latitude_ordinal});
  return s;
}

/// Cache-halt, computed once per evaluation call over the table: the set
/// of cells whose production this call may skip.
///
/// A cell is skipped when
///  1. it is persistent and the registry already holds it -- it survived from
///     a previous evaluation of this schedule through the persistent value
///     store and was seeded back in (\c CellRegistry::seed_persistent), so
///     re-producing it would be pure waste (and, for an accumulating
///     Assemble, would corrupt the held value by summing it into itself); or
///  2. every consumer of it is itself skipped -- nothing left this call will
///     read it. The consumers of a cell are the consumer cells of every
///     \c Read whose \c source is it, plus every \c Assemble whose \c
///     production.source is it. The edge is by source cell, not by value:
///     a read names the exact form it consumes and the resolver serves that
///     form and no other, so an in-block partial whose only reader is the
///     Assemble that closes it is dead as soon as that Assemble is -- even
///     though the assembled form of the same value is still read elsewhere.
///
/// The schedule's own results (\p kept: the cells the caller reads once the
/// walk is over) are never skipped by rule 2, whether nothing in the table
/// reads them or another result does: the caller is a reader no skip can
/// remove. Neither is any other cell with no consumer at all -- the closure
/// below only ever adds a cell all of whose consumers are skipped. Rule 1
/// does reach the results: a non-volatile forest root -- a constant term,
/// held by the persistent store from the previous evaluation -- is skipped
/// exactly as any other held persistent cell is, which is the whole point of
/// cache-halt. What the caller then receives for such a root is a private
/// copy of the held value, never the stored buffer itself (see the root
/// results in \c run_ordered_schedule_pre_results).
///
/// Rule 2 is a fixpoint over the table's dependency edges: skipping a
/// resident persistent composite makes its own prerequisites dead, and so on
/// down. This is the table-side statement of what forest descent does by
/// halting its descent at a cache hit.
[[nodiscard]] inline container::vector<char> ordered_skip_closure(
    CellTable const& table, container::vector<char> seed,
    container::vector<char> const& kept) {
  std::size_t const n = table.cells.size();
  SEQUANT_ASSERT(seed.size() == n);
  SEQUANT_ASSERT(kept.size() == n);
  container::vector<container::svector<CellId>> consumers(n);
  for (Read const& r : table.reads)
    if (r.source < n) consumers[r.source].push_back(r.consumer);
  for (CellId c = 0; c < n; ++c)
    if (table.cells[c].production.kind == ProductionKind::Assemble &&
        table.cells[c].production.source < n)
      consumers[table.cells[c].production.source].push_back(c);

  for (bool changed = true; changed;) {
    changed = false;
    for (CellId c = 0; c < n; ++c) {
      if (seed[c] || kept[c] || consumers[c].empty()) continue;
      bool all = true;
      for (CellId x : consumers[c])
        if (!seed[x]) {
          all = false;
          break;
        }
      if (all) {
        seed[c] = 1;
        changed = true;
      }
    }
  }
  return seed;
}

/// \overload The call-wide skip set: seeded by rule 1 (persistent and already
/// held after \c CellRegistry::seed_persistent) and closed under rule 2.
[[nodiscard]] inline container::vector<char> ordered_cache_halt_skip(
    CellTable const& table, CellRegistry const& registry,
    container::vector<char> const& kept) {
  container::vector<char> seed(table.cells.size(), 0);
  for (CellId c = 0; c < table.cells.size(); ++c)
    if (table.cells[c].persistent && registry.peek(c)) seed[c] = 1;
  return ordered_skip_closure(table, std::move(seed), kept);
}

/// Releases, when it goes out of scope, the cells the release plan lets go
/// once position \p pos of \p block's timeline is done: whatever became of
/// the step or output at that position -- run, skipped, or left by an
/// exception.
struct ReleaseAfter {
  ReleaseAfter(CellRegistry& registry, ReleasePlan const& plan,
               ScopeBlock const& block, std::size_t pos)
      : registry_(registry), cells_(plan.released_after(block, pos)) {}
  ReleaseAfter(ReleaseAfter const&) = delete;
  ReleaseAfter& operator=(ReleaseAfter const&) = delete;
  ~ReleaseAfter() {
    if (cells_)
      for (CellId c : *cells_) registry_.release(c);
  }

 private:
  CellRegistry& registry_;
  container::svector<CellId> const* cells_;
};

/// The per-thread slot behind \c ordered_last_block_skips.
inline std::size_t& ordered_last_block_skips_slot() {
  // thread_local, matching ordered_op_counts_slot(): the writer is on the
  // production path (run_ordered_schedule_pre_results, unconditionally), so a
  // process-global would be a data race between two concurrent ordered
  // evaluations, not merely a stale read.
  static thread_local std::size_t n = 0;
  return n;
}
/// Diagnostic: how many whole batch loops the most recent \c
/// run_ordered_schedule_pre_results call skipped outright -- a block every one
/// of whose productions was already resident, so it was not entered at all
/// (test-facing; per-thread).
[[nodiscard]] inline std::size_t ordered_last_block_skips() {
  return ordered_last_block_skips_slot();
}

/// Whether \p c may be seeded into a per-visit skip set (\c
/// run_ordered_contracted_block's own, at block entry).
///
/// Two conditions, and the second is the one that is easy to lose: the cell
/// must be \c produce_if_absent (its production is elided precisely while it
/// stays resident), and it must be bound to no loop instance. A per-visit set
/// is computed once at a block's entry and consulted across every batch of
/// that block and inside every nested block, while \c
/// CellRegistry::clear_bound_to empties the cells bound to a loop instance
/// whenever that loop advances -- this block's own loop at each of its
/// batches, a nested loop at each of its. A bound cell can therefore lose its
/// value under a mark that still says "skip", and its production would be
/// elided while its consumers still need it. An unbound \c produce_if_absent
/// cell is reachable by no clear at all (the implicit "its scope's innermost
/// loop" rule exempts exactly these), so a mark on it stays true.
[[nodiscard]] inline bool ordered_visit_skip_seedable(TableCell const& c) {
  return c.produce_if_absent && detail::bound_instances(c).empty();
}

/// \overload Seedable for a visit of a block whose enclosing scope is \p
/// parent_scope: a \c produce_if_absent cell bound only to instances that
/// enclose the visited block. Those loops cannot advance while this block
/// (and everything nested in it) runs, so no clear can empty the cell under
/// its mark; a cell bound to the block's own instance or to a nested one is
/// cleared per batch and stays unseedable. This is what lets a term's
/// complete partial -- bound to the term's own outer loops, produced once in
/// the first iteration of an interposed foreign loop -- skip the whole inner
/// nest on that loop's later iterations (see "Cell forms, reads, and
/// lifetimes" in doc/developer/batched_evaluation.rst).
[[nodiscard]] inline bool ordered_visit_skip_seedable(
    TableCell const& c, CellScope const& parent_scope) {
  if (!c.produce_if_absent) return false;
  for (LoopKey const& k : detail::bound_instances(c)) {
    bool enclosing = false;
    for (auto const& [pk, lat] : parent_scope.path)
      if (detail::same_key(pk, k)) enclosing = true;
    if (!enclosing) return false;
  }
  return true;
}

/// Whether the skip set \p skip covers every production \p block realizes --
/// its own \c BuildStep cells at \p parent_scope + \p block, every nested
/// block's productions (recursively), and the \c Assemble cell of each of its
/// outputs at \p parent_scope. Such a block has nothing to do this visit: its
/// results are all resident already and its whole batch loop is skipped. A
/// production the table has no cell for is reported not skipped, so the block
/// still runs and the step's own lookup raises the table/schedule
/// disagreement with its full diagnostic.
///
/// \p skip is the visit's skip set (the call-wide one plus the
/// \c produce_if_absent cells the registry currently holds, closed under the
/// same consumer rule -- see \c run_ordered_contracted_block), so a block
/// whose only output is a loop-invariant Assemble that is already assembled
/// is skipped whole on the enclosing loop's later batches, rather than
/// re-running every step to feed an Assemble that will not be performed.
[[nodiscard]] inline bool ordered_block_fully_skipped(
    CellRegistry const& registry, container::vector<char> const& skip,
    ScopeBlock const& block, CellScope const& parent_scope) {
  CellScope inner = parent_scope;
  inner.path.push_back({block.level.key(), block.latitude_ordinal});
  for (Step const& step : block.steps) {
    if (auto const* b = std::get_if<BuildStep>(&step.value)) {
      auto const c = registry.build_cell_at(b->value_id, inner);
      if (!c || !skip[*c]) return false;
    } else if (auto const* child = std::get_if<ScopeBlock>(&step.value)) {
      if (!ordered_block_fully_skipped(registry, skip, *child, inner))
        return false;
    } else {
      return false;
    }
  }
  for (auto const& [ovid, okind] : block.outputs) {
    (void)okind;
    auto const a = registry.assemble_cell_at(ovid, parent_scope);
    if (!a || !skip[*a]) return false;
  }
  return true;
}

/// The entry of loop instance \p key in \p ctx (the enclosing realized loops
/// plus, inside a block's batch loop, that block's own entry): its current
/// batch, and whether it is a loop over a doublet axis. Null when the loop is
/// not open here -- which every caller turns into a throw naming what it was
/// trying to bind.
[[nodiscard]] inline BatchContextEntry const* ordered_loop_of(
    eval::BatchContext const& ctx, LoopKey const& key) {
  for (auto const& e : ctx)
    if (detail::same_key(e.level.key(), key)) return &e;
  return nullptr;
}

/// \return the doublet blocks (DoubletBlock) of a value sliced at the
///         positions \p slicing by the loop instances of \p ctx: one per
///         position sliced by a loop over a doublet axis
///         (BatchContextEntry::doublet_shift), with that loop's current block
[[nodiscard]] inline container::svector<DoubletBlock> ordered_doublet_blocks(
    container::svector<std::pair<std::size_t, LoopKey>> const& slicing,
    eval::BatchContext const& ctx) {
  container::svector<DoubletBlock> out;
  for (auto const& [pos, key] : slicing)
    if (auto const* e = ordered_loop_of(ctx, key); e && e->doublet_shift != 0)
      out.push_back({.mode = pos,
                     .lo = e->range.first,
                     .hi = e->range.second,
                     .shift = e->doublet_shift});
  return out;
}

/// \throw SlicedTimeReversalImage if \p nd is read or stored as a
///        time-reversal image and
///        \p slicing slices it at a position by a loop instance of \p ctx
///        over another loop space than \p nd's own index there. The image of
///        a flavoured mode (entry None) is read at the partner flavour, so its
///        slice must be the one of the loop over the reader's own flavour: a
///        loop over the other flavour is another loop, whose block is not
///        this reader's, unless the Kramers-blind loop fusion makes the loops
///        over the two flavours one (see same_loop_space).
template <typename node_t>
void check_reversed_slicing_loops(
    node_t const& nd,
    container::svector<std::pair<std::size_t, LoopKey>> const& slicing,
    eval::BatchContext const& ctx) {
  if (!nd->canon_transform().time_reversed) return;
  auto const& ix = nd->canon_indices();
  for (auto const& [pos, key] : slicing) {
    if (pos >= ix.size())
      throw Exception(
          "evaluate_ordered_schedule: a sliced position beyond the modes of "
          "a node read as a time-reversal image");
    for (auto const& e : ctx)
      if (detail::same_key(e.level.key(), key) &&
          !same_loop_space(e.axis, ix[pos]))
        throw SlicedTimeReversalImage(
            "evaluate_ordered_schedule: a value read or stored as a "
            "time-reversal image (" +
                nd->label() + ") is sliced at " + toUtf8(ix[pos].full_label()) +
                " by the loop over " + toUtf8(e.axis.full_label()) +
                ", not a loop over its own index's space (the loops over the "
                "two Kramers flavours are one only under the Kramers-blind "
                "loop fusion)",
            ix[pos], SlicedTimeReversalImage::Cause::loop_over_other_flavour);
  }
}

/// How a build of a value that is its own time-reversal image is halved
/// (SelfImageHalving): the loop over a doublet axis it is halved along, and
/// the position of that loop's mode in the value if the value carries it
/// (else the value's production contracts it).
struct HalfBuild {
  LoopKey key;
  std::optional<std::size_t> carried;
};

/// \return how the build of \p node into the cell \p cell is halved (see
///         SelfImageHalving), or nullopt if it is built in full: always if
///         \p halving is null or not enabled. A value that is its own
///         time-reversal image, inside a loop over a doublet axis that
///         slices or reduces it, is halved along the innermost such loop L
///         if
///          - its image IS its network (EvalExpr::self_image_identical), it
///            is a tensor with a mode signature, and it is a Product or a
///            Sum whose production tree holds no Broadcast;
///          - L slices at most one of its modes, one the time reversal
///            exchanges;
///          - every other loop that slices one of its modes is over a
///            doublet axis or slices a mode the time reversal does not
///            exchange, and every other loop it is a partial sum over is
///            over a doublet axis or over a space that is no Kramers union
///            (kramers_union_index): the block of every other loop is mapped
///            onto itself;
///          - every operand read the table declares for it is sliced by L at
///            one position at most and is no partial sum over L, and one is
///            sliced by L;
///          - no custom evaluator can intercept a part of its production
///            (\p custom_evaluator).
///         Such a value that is not halved is counted in
///         SelfImageHalving::full.
template <typename node_t>
[[nodiscard]] std::optional<HalfBuild> half_build_of(
    node_t const& node, CellId cell, CellReadResolver const& resolver,
    eval::BatchContext const& ctx, SelfImageHalving* halving,
    bool custom_evaluator) {
  if (!halving || !halving->enabled || !node->self_image()) return std::nullopt;
  auto const& table = resolver.registry().table();
  TableCell const& c = table.cells[cell];
  auto const has_key = [](auto const& keys, LoopKey const& key) {
    return std::ranges::any_of(keys, [&key](auto const& k) {
      if constexpr (std::is_same_v<std::remove_cvref_t<decltype(k)>, LoopKey>)
        return detail::same_key(k, key);
      else
        return detail::same_key(k.second, key);
    });
  };
  // the innermost loop over a doublet axis that slices or reduces the value
  BatchContextEntry const* loop = nullptr;
  for (auto it = ctx.rbegin(); it != ctx.rend() && !loop; ++it)
    if (it->doublet_shift != 0 && (has_key(c.sliced, it->level.key()) ||
                                   has_key(c.partial_over, it->level.key())))
      loop = &*it;
  if (!loop) return std::nullopt;
  auto const full = [halving]() -> std::optional<HalfBuild> {
    ++halving->full;
    return std::nullopt;
  };
  auto const& sig = node->mode_signature();
  if (!node->self_image_identical() || !sig || !node->is_tensor() ||
      sig->size() != node->canon_indices().size() || custom_evaluator ||
      node.leaf() ||
      (node->op_type() != EvalOp::Product && node->op_type() != EvalOp::Sum))
    return full();
  // the production tree, walked with a stack of its own (a node's visit()
  // walks a whole tree, from its root)
  container::svector<node_t const*> stack{&node};
  while (!stack.empty()) {
    node_t const& n = *stack.back();
    stack.pop_back();
    if (n.leaf()) continue;
    if (n->op_type() == EvalOp::Broadcast) return full();
    stack.push_back(&n.left());
    if (!is_unary(*n->op_type())) stack.push_back(&n.right());
  }
  HalfBuild out{.key = loop->level.key(), .carried = std::nullopt};
  for (auto const& [pos, key] : c.sliced) {
    if (detail::same_key(key, out.key)) {
      if (out.carried || (*sig)[pos] == HalfExchange::None) return full();
      out.carried = pos;
      continue;
    }
    auto const* e = ordered_loop_of(ctx, key);
    if (!e || (e->doublet_shift == 0 && (*sig)[pos] != HalfExchange::None))
      return full();
  }
  auto const isr = get_default_context().index_basis_registry();
  for (LoopKey const& key : c.partial_over) {
    if (detail::same_key(key, out.key)) continue;
    auto const* e = ordered_loop_of(ctx, key);
    if (!e ||
        (e->doublet_shift == 0 && (!isr || kramers_union_index(e->axis, *isr))))
      return full();
  }
  bool read_sliced = false;
  for (std::size_t r : resolver.reads_of(cell)) {
    Read const& rd = table.reads[r];
    TableCell const& src = table.cells[rd.source];
    if (has_key(src.partial_over, out.key)) return full();
    std::size_t n = 0;
    for (auto const& [pos, key] : src.sliced)
      if (detail::same_key(key, out.key)) ++n;
    for (auto const& [pos, key] : rd.slice)
      if (detail::same_key(key, out.key)) ++n;
    if (n > 1) return full();
    read_sliced = read_sliced || n == 1;
  }
  if (!read_sliced) return full();
  return out;
}

/// \return the value \p node's build into the cell \p c makes of
///         \p part, its production over the up half of the block of the
///         loop \p half is halved along (see SelfImageHalving): with the
///         loop's mode carried, \p part joined with its image as the down
///         half (Result::join_doublet); with it contracted, \p part plus its
///         image. The image is \p node's time reversal through the backend
///         (BackendArrayOps::time_reverse), the loop's mode not exchanged
///         and its sign folded into the node's time_reversal_sign. Counted
///         in \p halving.
template <Trace EvalTrace, typename node_t, typename N, bool FHC>
[[nodiscard]] ResultPtr complete_half_build(node_t const& node,
                                            HalfBuild const& half,
                                            ResultPtr part, TableCell const& c,
                                            eval::BatchContext const& ctx,
                                            CacheManager<N, FHC>& cache,
                                            SelfImageHalving& halving) {
  auto const& sig = *node->mode_signature();
  CanonTransform image{.phase = node->time_reversal_sign(),
                       .time_reversed = sig};
  container::svector<std::size_t> sliced;
  for (auto const& [pos, key] : c.sliced) sliced.push_back(pos);
  auto doublets = ordered_doublet_blocks(c.sliced, ctx);
  if (half.carried) {
    auto const m = *half.carried;
    if (sig[m] == HalfExchange::Signed)
      image.phase = static_cast<std::int8_t>(-image.phase);
    (*image.time_reversed)[m] = HalfExchange::None;
    doublets.erase(
        std::remove_if(doublets.begin(), doublets.end(),
                       [m](DoubletBlock const& d) { return d.mode == m; }),
        doublets.end());
  }
  ResultPtr down;
  {
    eval::detail::TransformStoreScope const read{false};
    down = ::sequant::detail::transform_result(
        node, part, image, cache.array_ops(), {sliced.data(), sliced.size()},
        std::span<DoubletBlock const>{doublets.data(), doublets.size()});
  }
  ResultPtr out;
  if (half.carried) {
    out = part->join_doublet(*down, *half.carried);
    ++halving.carried;
  } else {
    std::array<std::any, 3> const ann{node->annot(), node->annot(),
                                      node->annot()};
    out = part->sum(*down, ann);
    ++halving.contracted;
  }
  // the block as the full build leaves it: what the join or the sum holds
  // stands for the up half and its image
  part.reset();
  down.reset();
  if constexpr (::sequant::detail::trace(EvalTrace))
    (void)cache.note_working_set(log::working_set(cache, out),
                                 node->hash_value());
  return out;
}

///
/// \brief Compute one cell's value, reading every operand through the cell
/// table.
///
/// \details The ordered executor's own compute step: what a Build cell (and
/// an Assemble's implicit per-batch source) is produced by. \p node is the
/// value's production node -- one op over its operands -- and \p cell is the
/// consumer the table resolves those operands against.
///
/// Each operand leg is a table \c Read of \p cell: \c
/// CellReadResolver::fetch names the source cell, reads it (taking the value
/// over when the read is the source's last) and applies the Read's declared
/// slices, and the value comes back in
/// the registry's canonical orientation, which this converts to the operand
/// node's own orientation (\c apply_canon_transform). Two cases do not resolve
/// to a held cell:
///   - a leaf's first touch: \c fetch defers (leaving the Read unconsumed),
///     the leaf evaluator runs on the whole leaf, the result is recorded as
///     that leaf's cell in the canonical orientation, and the Read is then
///     served -- which is what applies the declared slice. Serving the whole
///     leaf here instead would hand the consumer a whole operand where the
///     schedule says a batch slice;
///   - a node the table holds no cell for: a transient of this production
///     tree. It is computed here, in place, from its own operands
///     (recursively, by the same rules) -- the executor never hands a
///     production back to the tree-walking engine.
///
/// The op itself is \c apply_one_op_traced (the shaped-product hook, the
/// recompute tally and the per-op trace event included), or \c
/// sum_in_place_traced for an accumulating \c Sum whose left operand the
/// table says nothing will read again (\c CellReadResolver::operand_drained
/// -- the table-side answer to the provenance question \c evaluate_impl asks
/// the scope chain). The production's own node and every transient of its
/// tree go through the same gate (\c apply_op below).
///
/// \param ctx The batch context every declared slice is bound against: the
///        enclosing realized loops plus, inside a block's batch loop, that
///        block's own entry. Same context the caller put on \p cache.
/// \return \p node's own oriented result (the caller converts it to the
///         canonical orientation the registry stores).
///
template <Trace EvalTrace, typename node_t, typename F, typename N, bool FHC>
  requires meta::leaf_node_evaluator<node_t, F>
[[nodiscard]] ResultPtr compute_cell(node_t const& node, CellId cell,
                                     CellReadResolver& resolver,
                                     F const& leaf_evaluator,
                                     CacheManager<N, FHC>& cache,
                                     eval::BatchContext const& ctx) {
  SEQUANT_ASSERT(!node.leaf() &&
                 "compute_cell: a leaf is produced by its own Leaf cell (the "
                 "first touch of an operand read), never as a production");
  // B-full accounting (OrderedOpCounts) and the SEQUANT_UT_EVALIMPL body/gap
  // split: this call is one production, counted exactly as one evaluate_impl
  // call.
  ++ordered_op_counts_slot().builds;
  EvalImplTimeline::Scope const _tl_compute_cell;

  // The batch context a Broadcast node of this production slices the modes it
  // adds by: the cell's own sliced positions, spelled by the production
  // node's indices. ctx's axes are canonical block axes, which need not be
  // the labels this production carries a mode under.
  eval::BatchContext broadcast_ctx;
  for (auto const& [pos, key] : resolver.registry().table().cells[cell].sliced)
    for (auto const& e : ctx)
      if (detail::same_key(e.level.key(), key)) {
        SEQUANT_ASSERT(pos < node->canon_indices().size());
        broadcast_ctx.push_back({node->canon_indices()[pos], e.level, e.range,
                                 std::nullopt, e.doublet_shift});
        break;
      }

  // A value that is its own time-reversal image, inside a loop over a
  // doublet axis, is built over the up half of the loop's block only, the
  // rest rebuilt from it by the time reversal (SelfImageHalving): every
  // operand the loop slices is read as the up half of its doublet block.
  SelfImageHalving* const halving = cache.self_image_halving();
  std::optional<HalfBuild> const half =
      half_build_of(node, cell, resolver, ctx, halving,
                    static_cast<bool>(cache.custom_evaluator()));

  // The op, with the in-place accumulation gate: a marked \c Sum whose left
  // operand is an internal node (a leaf's buffer comes from the caller's own
  // evaluator, which may be memoizing) that the table says is drained -- the
  // read that produced \p l was the last use of its source and took the value
  // over, so nothing will read it again. \c operand_drained answers "yes" for
  // a value the table holds no cell for (nothing could be sharing it), which
  // is what keeps a transient Sum inside a production tree accumulating in
  // place, as it does in evaluate_impl. Shared by
  // the production's own node and by every transient of its tree, so the two
  // cannot answer the provenance question differently.
  auto const apply_op = [&](node_t const& nd, ResultPtr l,
                            ResultPtr const& r) -> ResultPtr {
    bool const inplace_eligible =
        nd->op_type() == EvalOp::Sum && nd->accumulate_in_place() &&
        !nd.left().leaf() && resolver.operand_drained(value_key_of(nd.left()));
    ResultPtr res =
        inplace_eligible
            ? sum_in_place_traced<EvalTrace>(nd, std::move(l), r, cache)
            : apply_one_op_traced<EvalTrace>(nd, l, r, cache, &broadcast_ctx);
    note_fresh_build(nd, cache);
    return res;
  };

  // Recursive, but bounded by cell boundaries rather than by tree depth --
  // given the schedule this executor is handed. The first `resolver.fetch`
  // below stops the descent at any child that is its own scheduled value, so
  // the depth is the height of one cell's private production subtree (a handful
  // of contractions), never the residual's Sum spine. That bound is a schedule
  // property, not a structural one: `fetch` returns an optional, and a miss on
  // a child that is a cell (not yet produced, or a read cursor out of step)
  // falls through to the transient arm below, which descends the whole subtree.
  // The schedule's topological order is what makes the miss impossible -- every
  // operand cell is produced before its consumer runs -- which is why this was
  // left out of the prepasses' spine-unwinding.
  auto const read_operand = [&](auto&& self, node_t const& child) -> ResultPtr {
    std::size_t const key = value_key_of(child);
    // a fetched value is a slice along the positions its source cell and its
    // read slice it at (CellReadResolver::last_sliced_positions); a whole
    // leaf is none
    auto const sliced = [&resolver] {
      auto const& at = resolver.last_sliced_positions();
      return std::span<std::size_t const>{at.data(), at.size()};
    };
    ResultPtr taken;  // the value a last read takes over, if any
    // What the read serves -- the value a last read took over, else what the
    // registry handed out: the resident value itself, a value loaded from
    // disk, or a slice -- stays alive beside the operand through the op when
    // the operand is a view of it (a read through a non-trivial transform),
    // as the TiledArray backend's view keeps its parent; the working set
    // counts it once, and not when it is resident (log::working_set_given)
    auto const served = [&](ResultPtr read) {
      ResultPtr const source = taken ? taken : read;
      // a slice by a loop over a doublet axis is a doublet block, which a
      // time reversal exchanges the halves of
      auto const doublets =
          ordered_doublet_blocks(resolver.last_slicing(), ctx);
      ResultPtr r = holding_source_of(
          apply_canon_transform<EvalTrace>(
              child, std::move(read), cache, false, sliced(),
              std::span<DoubletBlock const>{doublets.data(), doublets.size()}),
          source);
      // a half build reads the up half of the loop's doublet block
      if (half)
        for (auto const& [pos, key] : resolver.last_slicing())
          if (detail::same_key(key, half->key)) return r->doublet_half(pos, 0);
      return r;
    };
    if (auto v = resolver.fetch(key, ctx, &taken)) {
      check_reversed_slicing_loops(child, resolver.last_slicing(), ctx);
      return served(std::move(*v));
    }
    if (child.leaf()) {
      ResultPtr whole =
          fetch_leaf_traced<EvalTrace>(child, leaf_evaluator, cache);
      // A provider serves the array the leaf stores, which is already the
      // canonical orientation the registry keeps (see CellRegistry's own
      // doc), so it is recorded as fetched; a no-op if the leaf is not a
      // value of the table, in which case the whole leaf below is this leg's
      // value. Either way the leg's value is the leaf's own orientation, one
      // conversion away.
      resolver.record_leaf(key, whole);
      note_fresh_build(child, cache);
      if (auto v = resolver.fetch(key, ctx, &taken)) {
        check_reversed_slicing_loops(child, resolver.last_slicing(), ctx);
        return served(std::move(*v));
      }
      // a leaf that is no value of the table: nobody else holds it
      return holding_source_of(
          apply_canon_transform<EvalTrace>(child, whole, cache, false,
                                           std::span<std::size_t const>{}),
          whole);
    }
    // A transient of this production tree: computed in place from its own
    // operands. Its result is this leg's value directly -- a transient has no
    // cell, so nothing stores it and no canonical conversion applies.
    if (ResultPtr intercepted = try_custom_eval<EvalTrace>(child, cache)) {
      note_fresh_build(child, cache);
      return intercepted;
    }
    ResultPtr tl = self(self, child.left());
    ResultPtr const tr =
        is_unary(*child->op_type()) ? ResultPtr{} : self(self, child.right());
    return apply_op(child, std::move(tl), tr);
  };

  // The per-operand read cursors, reset to this consumer's Reads in
  // production-tree leg order -- which is the order the two fetches below
  // request them in (see CellReadResolver's positional-matching invariant).
  resolver.begin_consumer(cell);

  // The custom-evaluator seam, consulted exactly where the tree walk
  // consulted it for a production's own node: before any operand of it is
  // read. A non-null return replaces the production (its operands are never
  // read; they are released where the schedule places this step all the
  // same).
  if (ResultPtr intercepted = try_custom_eval<EvalTrace>(node, cache)) {
    note_fresh_build(node, cache);
    return intercepted;
  }

  ResultPtr left = read_operand(read_operand, node.left());
  // Unary (Adjoint, Power): the right child is a Constant sentinel, never
  // evaluated -- and so never read, exactly as the tree walk never read it.
  ResultPtr const right = is_unary(*node->op_type())
                              ? ResultPtr{}
                              : read_operand(read_operand, node.right());

  ResultPtr part = apply_op(node, std::move(left), right);
  if (!half) return part;
  return complete_half_build<EvalTrace>(node, *half, std::move(part),
                                        resolver.registry().table().cells[cell],
                                        ctx, cache, *halving);
}

/// \return the \c IndexBasis::base_key() of the modes in \p modes, comma-joined
///         without a trailing comma (the dag-scope trace format)
template <typename Modes>
[[nodiscard]] std::string dag_scope(Modes&& modes) {
  return join_strings<std::string>(
      std::forward<Modes>(modes), ",",
      [](Index const& m) { return toUtf8(loop_space_key(m)); });
}

/// value id -> forest node: the node of \p vmap whose value key is that of
/// \p rich's cell \p vid.
/// \throw Exception naming \p what if there is none, i.e. the schedule and
///        the forest disagree; throwing rather than asserting also keeps the
///        non-Debug build from dereferencing an end iterator.
template <typename ValueMap, typename Rich>
[[nodiscard]] auto const& resolve_value_node(ValueMap const& vmap,
                                             Rich const& rich, std::size_t vid,
                                             std::string const& what) {
  auto const it = vmap.find(value_key_of(rich.cells[vid]));
  if (it == vmap.end())
    throw Exception("evaluate_ordered_schedule: a " + what +
                    " was not found in the forest's value-node map (value " +
                    std::to_string(vid) + ")");
  // The map holds non-owning pointers into the forest, which outlives it (see
  // ValueNodeMap, value_node_map.hpp).
  return *it->second;
}

///
/// \brief Fills a \c schedule::RunRecord from one ordered run (wet or dry):
/// the size-dependent \c run section of a schedule document.
///
/// \details Constructed only when the caller asks for a record, so a run
/// without one pays a null check per production and nothing else. Fills
/// - \c n_batches: per non-root \c ScopeBlock, its loop's batch count (\c
///   ordered_n_batches_by_loop), keyed by
///   the block's preorder index over \c ordered.root -- \c record_dag's block
///   ids;
/// - \c builds: per value, the productions executed (\c compute_cell calls:
///   a \c BuildStep, a root-scope build, or an Assemble's implicit per-batch
///   build), so a value built once per batch of an N-batch block counts N; a
///   production skipped by cache-halt or \c produce_if_absent reuse does not
///   count;
/// - \c footprint: per value, the largest form a production of it left in
///   the registry, as \c Result::size_in_bytes reports it. No
///   \c dryrun::CostModel is reachable here (so \c cell_footprint cannot be
///   called) and the cell table carries no sizes; the measured size is what
///   \c cell_footprint would price -- a dry-run result reports
///   \c CostModel::memsize over its realized (batch-narrowed) extents -- and
///   on a wet run it is the backend's actual size, measured through
///   \c Result::measured_size_in_bytes (the TiledArray backend's plain
///   size_in_bytes is off untraced). Bytes, like \c memsize.
///   For a value assembled from per-batch partials (an Assemble step), this
///   is the largest per-batch partial, not the assembled size;
/// - \c size: per value, the complete value's bytes: the assembled result
///   once an Assemble step closes, else what the production left;
/// - \c seconds: per value, the wall seconds of its productions and Assemble
///   steps (\c timed).
/// A leaf's fetch is measured like a production but recorded apart, in
/// \c leaf_bytes (CellReadResolver::on_leaf_recorded): it is not a build.
/// A persistent value seeded from the previous run is measured at seeding,
/// into \c footprint and \c size (\c seeded) or, for a leaf, \c leaf_bytes,
/// and not counted as a build.
/// The record carries no peak of its own: the realized peak is the same
/// liveness sweep the modeled one is (schedule::size_audit_table), priced
/// with these measured sizes.
/// \c extents, \c batch_targets and \c planner are the caller's.
///
/// \p value_id_of maps an engine value id (an index into \c rich.cells) to
/// the document's value id; empty means the engine id in decimal.
struct OrderedRunRecorder {
  schedule::RunRecord& run;
  std::function<std::string(std::size_t)> value_id_of;

  void record_blocks(
      ScopeBlock const& root,
      std::function<std::size_t(LoopKey const&)> const& n_batches_of) {
    std::size_t next = 0;
    auto const visit = [&](auto const& self, ScopeBlock const& b) -> void {
      if (std::size_t const id = next++; id != 0)
        run.n_batches[id] = n_batches_of(b.level.key());
      for (Step const& s : b.steps)
        if (auto const* c = std::get_if<ScopeBlock>(&s.value)) self(self, *c);
    };
    visit(visit, root);
  }

  /// One executed production of value \p vid, which left \p r in its cell.
  void built(std::size_t vid, ResultPtr const& r) {
    std::string const id = value_id_of ? value_id_of(vid) : std::to_string(vid);
    ++run.builds[id];
    if (!r) return;
    std::size_t const bytes = r->measured_size_in_bytes();
    auto& f = run.footprint[id];
    f = std::max(f, bytes);
    // the complete value, until an Assemble step closes over it
    if (!run.size.count(id)) run.size[id] = bytes;
  }

  /// The Assemble step of value \p vid closed, leaving \p r in its cell.
  void assembled(std::size_t vid, ResultPtr const& r) {
    if (!r) return;
    std::string const id = value_id_of ? value_id_of(vid) : std::to_string(vid);
    run.size[id] = r->measured_size_in_bytes();
  }

  /// A leaf's result as the resolver fetched it: measured like a production
  /// but kept apart (RunRecord::leaf_bytes), since a fetch is not a build.
  void leaf(std::size_t vid, ResultPtr const& r) {
    if (!r) return;
    std::string const id = value_id_of ? value_id_of(vid) : std::to_string(vid);
    auto& f = run.leaf_bytes[id];
    f = std::max(f, r->measured_size_in_bytes());
  }

  /// A persistent non-leaf value \p r seeded into its cell from the previous
  /// run: measured into footprint and size like a production of it, but not
  /// a build (a production of it later in this run re-measures it). For a
  /// value assembled per batch this is the whole value, not a partial.
  void seeded(std::size_t vid, ResultPtr const& r) {
    if (!r) return;
    std::string const id = value_id_of ? value_id_of(vid) : std::to_string(vid);
    std::size_t const bytes = r->measured_size_in_bytes();
    auto& f = run.footprint[id];
    f = std::max(f, bytes);
    if (!run.size.count(id)) run.size[id] = bytes;
  }

  /// the clock of the step timings (RunRecord::seconds)
  using clock = std::chrono::steady_clock;
  /// the start of a timed step
  [[nodiscard]] static clock::time_point now() noexcept { return clock::now(); }
  /// The step of value \p vid that began at \p t0 -- a production, or an
  /// Assemble step with the per-batch build it runs -- ended now: its wall
  /// seconds are added to the value's (RunRecord::seconds). A production
  /// ends in the collective size measurement of built(), near a barrier,
  /// so one rank's clock stands for the others. The leaves a production
  /// fetches are fetched inside it, so their time is the production's.
  void timed(std::size_t vid, clock::time_point t0) {
    std::string const id = value_id_of ? value_id_of(vid) : std::to_string(vid);
    run.seconds[id] += std::chrono::duration<double>(clock::now() - t0).count();
  }
};

/// Makes the running results of a loop block's Assemble steps -- the summed
/// accumulators and the scattered-into destinations the block holds until it
/// closes, outside the registry -- count toward the peak metering for as long
/// as this object lives: it is the hierarchy's external store
/// (\c ExternalStore) on the chain root of the cache it is given, ahead of
/// the one it found installed there, which it restores on destruction.
///
/// A result is counted once, and only if nothing else counts it already (a
/// scope cache, the store found installed), and not while it is kept on disk.
///
/// \param cache a cache of the evaluation's chain
/// \param acc, dest the block's running results, one per output (null until
///        the output's first Assemble); may change while this object lives
/// \param hashes the hash of each output's node, aligned with \p acc and
///        \p dest
template <typename N, bool FHC>
class RunningResults {
 public:
  RunningResults(CacheManager<N, FHC>& cache,
                 container::vector<ResultPtr> const& acc,
                 container::vector<ResultPtr> const& dest,
                 container::vector<std::size_t> const& hashes)
      : root_{chain_root(cache)}, prev_{root_.external_store()} {
    auto const each = [&acc, &dest, &hashes, root = &root_,
                       prev = prev_](auto const& emit) {
      for (auto const* vs : {&acc, &dest})
        for (std::size_t k = 0; k != vs->size(); ++k) {
          ResultPtr const& v = (*vs)[k];
          if (!v || v->is_on_disk() || root->chain_holds(v) ||
              (prev && prev->holds && prev->holds(v)))
            continue;
          emit(k < hashes.size() ? hashes[k] : std::size_t{0},
               v->size_in_bytes());
        }
    };
    store_.bytes = [each, prev = prev_]() -> std::size_t {
      std::size_t bytes = prev && prev->bytes ? prev->bytes() : 0;
      each([&bytes](std::size_t, std::size_t b) { bytes += b; });
      return bytes;
    };
    store_.for_each =
        [each, prev = prev_](
            std::function<void(std::size_t, std::size_t)> const& emit) {
          if (prev && prev->for_each) prev->for_each(emit);
          each(emit);
        };
    store_.holds = [&acc, &dest, prev = prev_](ResultPtr const& value) {
      return (prev && prev->holds && prev->holds(value)) ||
             std::find(acc.begin(), acc.end(), value) != acc.end() ||
             std::find(dest.begin(), dest.end(), value) != dest.end();
    };
    root_.set_external_store(&store_);
  }
  ~RunningResults() { root_.set_external_store(prev_); }
  RunningResults(RunningResults const&) = delete;
  RunningResults& operator=(RunningResults const&) = delete;

 private:
  static CacheManager<N, FHC>& chain_root(CacheManager<N, FHC>& c) {
    CacheManager<N, FHC>* r = &c;
    while (r->parent()) r = r->parent();
    return *r;
  }

  CacheManager<N, FHC>& root_;
  ExternalStore const* prev_;
  ExternalStore store_;
};

///
/// \brief Realize one \c ScopeBlock's batch loop against \p parent_cache,
/// executed entirely on the cell table.
///
/// \details \p block's own \c steps are a topologically ordered interleaving
/// of \c BuildStep's (each one produces the value's Build cell at this
/// block's exact scope) and nested child \c ScopeBlock steps (realized
/// recursively, in full, once per batch of this loop). \p block's \c outputs
/// are its assemble steps: each names the cell -- at the parent scope -- that
/// this block's batches assemble, either by summing the per-batch partials
/// (\c AccumulateSum: a reduced axis) or by scattering them into disjoint
/// slices of one destination (\c AccumulateScatter: a carried axis). Both
/// read the per-batch form from the table (\c Production::source), like any
/// other read.
///
/// Per batch: every cell bound to this loop instance is dropped from the
/// registry (\c CellRegistry::clear_bound_to -- the per-batch reset,
/// expressed on cells), the batch context is extended by this block's axis
/// over the batch's element range, the steps run in schedule order, and each
/// output folds its per-batch partial into its running result; after each
/// step and each output, the cells the release plan lets go there are
/// released. At close each
/// output's running result becomes its Assemble cell's value. There is no
/// home walk, no home slot, no reuse table and no store into a scope cache:
/// the registry owns every result, and the table says where each lives and
/// how long.
///
/// The per-block scratch is a bare child cache: it holds no entries at all
/// (the table owns storage) and exists only to carry this block's batch
/// context and to let the hook lookups -- backend array-ops, the cell read
/// resolver, the peak monitor -- fall through to \p parent_cache.
///
/// \par A nest's pass blocks
/// A nest holding a forced-split axis realizes its loop as that nest's pass
/// blocks, one per pass (latitude = pass), as sibling \c ScopeBlock \c Step's
/// at the same nesting level rather than one nested inside the other, run in
/// schedule order. No special-casing is needed: sibling steps run
/// sequentially, and the root topological sort is dependency-driven (ties
/// broken by first use), not simply ascending by pass -- a later pass's
/// block is only guaranteed to follow an earlier pass's block of the same
/// nest where it actually reads that earlier block's production (every case
/// that matters: a materialization-rule escape, or a carried value's assembled
/// form); two pass blocks with no such dependency between them may come out
/// in either order, which is harmless since their scopes and cells are
/// distinct. A later pass's reads name an earlier pass's assembled cell
/// explicitly (scopes carry their latitude, so each pass's cells are
/// distinct).
///
/// \param skip The cache-halt skip set over cells (\c
///        ordered_cache_halt_skip), computed once per call; this block adds
///        the \c produce_if_absent cells currently held (its own visit's
///        seeds) and re-closes it.
/// \param release_plan Where the schedule lets each cell go, and which read
///        of a cell is its last (\c build_release_plan).
/// \param built The run-completeness ledger, marked at the exact site each
///        scheduled value is produced (or deliberately skipped).
/// \param recorder The run record being filled, or null (see \c
///        OrderedRunRecorder).
///
template <Trace EvalTrace, typename node_t, typename F, typename N, bool FHC,
          typename ScopeGuardFactory>
void run_ordered_contracted_block(
    ScopeBlock const& block, ValueNodeMap<node_t> const& vmap,
    RichSchedule const& rich, OrderedSchedule const& ordered,
    F const& leaf_evaluator, CacheManager<N, FHC>& parent_cache,
    std::function<std::size_t(Index const&)> const& target,
    typename CacheManager<N, FHC>::BatchContext const& ectx,
    container::vector<char>& built,
    std::function<bool(node_t const&)> const& is_volatile,
    CellTable const* table, CellRegistry& registry, CellReadResolver& resolver,
    container::vector<char> const& skip, ReleasePlan const& release_plan,
    ScopeGuardFactory const& make_scope_guard, OrderedRunRecorder* recorder) {
  using Cache = CacheManager<N, FHC>;
  using BatchContext = typename Cache::BatchContext;
  // Threaded for symmetry with the entry point and for the recursion below;
  // this block consults neither (the table already carries every
  // volatility-derived decision: persistence is its own).
  (void)is_volatile;
  // Refusal: an ill-formed call -- every cell id below indexes `table` but is
  // resolved through `registry`, so two different tables silently address
  // different cells. Throw (not SEQUANT_ASSERT, which is compiled out in
  // non-Debug builds).
  if (!table || &registry.table() != table)
    throw Exception(
        "run_ordered_contracted_block: the registry and the table passed here "
        "must be the same table");

  // Backend array-ops (zero destination + axis chunking), sourced from the
  // cache chain (the backend -- mpqc's registries or a test's leaf source --
  // wires the root cache). A batched block cannot be realized without it.
  BackendArrayOps const* const aops = parent_cache.array_ops();
  // Refusal: unsupported input -- a batched block cannot be realized at all
  // without the backend ops.
  if (!aops)
    throw Exception(
        "evaluate_ordered_schedule: batched eval requires backend array-ops "
        "(CacheManager::set_array_ops)");

  // Loud guard on this block's batch-mode kind. The batch-loop primitive
  // below realizes Contracted and External blocks uniformly (their difference
  // is carried entirely by each Assemble cell's own kind), so both are
  // supported; any other BatchModeType value is a schedule this executor
  // cannot interpret and must refuse loudly rather than silently mis-run.
  // Refusal, hence a throw: SEQUANT_ASSERT is compiled out in non-Debug
  // builds, which would turn the refusal into a mis-run.
  if (block.kind != BatchModeType::Contracted &&
      block.kind != BatchModeType::External)
    throw Exception(
        "evaluate_ordered_schedule: unsupported ScopeBlock batch-mode kind -- "
        "only Contracted/External are realizable");

  auto const resolve = [&](std::size_t vid) -> node_t const& {
    return resolve_value_node(vmap, rich, vid, "loop-block value_id");
  };

  // A cell holds the canonical orientation (see CellRegistry's own doc);
  // compute_cell returns the node's oriented result, so a production
  // converts it by the inverse of the node's transform (the phase,
  // conjugation and bra<->ket relabeling are involutions, a time reversal is
  // not). Every reader (the resolver's fetch, and pre_results) applies the
  // transform and so sees the oriented value again; a conjugation-bearing
  // node converted by its phase alone would be read back conjugated.
  // A production inside the block is a slice along the positions its cell
  // declares (a time reversal must not exchange the halves of one of them,
  // unless a loop over a doublet axis slices it, nor read a flavoured one
  // through another flavour's loop).
  auto const canonical = [aops, &registry](
                             node_t const& nd, ResultPtr r, CellId cell,
                             eval::BatchContext const& loops) -> ResultPtr {
    auto const& sliced = registry.table().cells[cell].sliced;
    check_reversed_slicing_loops(nd, sliced, loops);
    container::svector<std::size_t> at;
    for (auto const& [pos, key] : sliced) at.push_back(pos);
    auto const doublets = ordered_doublet_blocks(sliced, loops);
    return convert_canon_orientation(
        nd, std::move(r), aops, {at.data(), at.size()},
        std::span<DoubletBlock const>{doublets.data(), doublets.size()});
  };

  CellScope const parent_scope = current_scope(ectx);
  CellScope const block_scope = current_scope(ectx, block);

  // This visit's skip set: the call-wide one plus the `produce_if_absent`
  // cells the registry currently holds -- such a cell is not re-produced
  // while it is resident, so it is a skipped consumer for the purpose of
  // deciding whether anything downstream of it still has to run -- closed
  // under the same by-source consumer rule.
  //
  // A seed must be a cell that cannot lose its value while this set is in
  // use -- and this set is in use for every batch of this block and inside
  // every nested block, since it is handed down to them. That is exactly what
  // `ordered_visit_skip_seedable` decides (see its own doc comment). The
  // call-wide set is untouched by all this: it is decided from persistence
  // and consumer death, neither of which a per-batch clear can invalidate.
  container::vector<char> local_skip_storage;
  container::vector<char> const* skip_p = &skip;
  {
    bool seeded = false;
    for (CellId c = 0; c < table->cells.size(); ++c) {
      if (skip[c] ||
          !ordered_visit_skip_seedable(table->cells[c], parent_scope))
        continue;
      if (!registry.peek(c)) continue;
      if (!seeded) {
        local_skip_storage = skip;
        seeded = true;
      }
      local_skip_storage[c] = 1;
    }
    if (seeded) {
      local_skip_storage = ordered_skip_closure(
          *table, std::move(local_skip_storage), release_plan.kept);
      skip_p = &local_skip_storage;
    }
  }
  container::vector<char> const& vskip = *skip_p;

  // Cache-halt at block granularity: every production of this block (its own
  // steps', its descendants' and its outputs') is already resident, so the
  // whole batch loop is dead work this visit. Mark the productions accounted
  // for so the run-completeness ledger does not mistake the skip for a gap.
  if (ordered_block_fully_skipped(registry, vskip, block, parent_scope)) {
    ++ordered_last_block_skips_slot();
    container::vector<std::size_t> ids;
    collect_production_ids(block, ids);
    for (std::size_t vid : ids)
      if (vid < built.size()) built[vid] = 1;
    if (detail::dump_enabled("SEQUANT_UT_BLOCK_DIAG"))
      detail::dump_block_skipped(block.axis, block.level.depth,
                                 block.level.loop_slot);
    return;
  }

  // The value_ids this block builds with a step of its own: an output whose
  // per-batch source cell is a Build at this scope that no step builds is an
  // implicit per-batch build (the schedule fuses the reduction/scatter with an
  // operand contraction, so it emits no BuildStep of its own) and is evaluated
  // by the Assemble step itself.
  std::unordered_set<std::size_t> built_here;
  for (Step const& s : block.steps)
    if (auto const* b = std::get_if<BuildStep>(&s.value))
      built_here.insert(b->value_id);

  // This block's assemble steps: one cell per output entry, at the parent
  // scope, resolved once (a miss is a table/schedule disagreement, which must
  // be loud before any batch runs rather than half way through the loop).
  container::vector<CellId> out_cells(block.outputs.size(), 0);
  container::vector<char> out_skip(block.outputs.size(), 0);
  for (std::size_t k = 0; k != block.outputs.size(); ++k) {
    auto const vid = block.outputs[k].first;
    // Refusal: unsupported escape kind -- the assemble loop below implements
    // exactly AccumulateSum and AccumulateScatter.
    if (block.outputs[k].second != OutputKind::AccumulateSum &&
        block.outputs[k].second != OutputKind::AccumulateScatter)
      throw Exception(
          "evaluate_ordered_schedule: unsupported escape OutputKind for "
          "value " +
          std::to_string(vid));
    auto const a = registry.assemble_cell_at(vid, parent_scope);
    if (!a)
      throw Exception(
          "evaluate_ordered_schedule: no Assemble cell for escaping value " +
          std::to_string(vid) +
          " at the parent scope (cell table/schedule disagreement), block "
          "depth " +
          std::to_string(block.level.depth) + " slot " +
          std::to_string(block.level.loop_slot));
    out_cells[k] = *a;
    // Skip this Assemble step when the cache-halt set covers its cell, and
    // also when the cell is `produce_if_absent` and the registry already
    // holds it: such a cell is invariant to the loop its scope sits inside
    // (this block's parent loop), so the enclosing loop's later batches
    // re-enter this block and must reuse the assembled value rather than
    // assemble it a second time (the Build step's rule below, applied to the
    // other production kind).
    out_skip[k] = vskip[*a] || (table->cells[*a].produce_if_absent &&
                                registry.peek(*a) != nullptr);
  }

  // The per-block scratch: a bare child cache. It registers nothing and
  // stores nothing (the table owns storage; compute_cell neither probes nor
  // fills a scope cache); it carries this block's batch context and lets the
  // backend/resolver/monitor hooks fall through to the parent chain.
  auto bs_cache = Cache::empty();
  bs_cache.set_parent(&parent_cache);

  // Batch chunks over the loop axis, sourced per basis key by the backend (no
  // carrier array is consulted). Over a doublet axis they are blocks of the up
  // half of its space, and the loop slices every mode it slices as such a
  // block joined with its down partner block.
  container::svector<std::pair<std::size_t, std::size_t>> const batches =
      aops->axis_batches(block.axis, target(block.axis));
  std::size_t const doublet_shift = aops->doublet_shift(block.axis);

  if (log::printing()) {
    BatchContext s = ectx;
    s.push_back({block.axis, block.level, {0, 0}, std::nullopt, doublet_shift});
    log::log("BatchGroup", "Begin",
             std::format("{} steps over {} batches of {} {}",
                         block.steps.size(), batches.size(),
                         toUtf8(std::wstring(block.axis.basis().base_key())),
                         log::scope_annot(s)));
  }

  // Running results of this block's Assemble steps: a summed accumulator or a
  // scattered-into destination, one per output.
  container::vector<ResultPtr> acc(block.outputs.size());
  container::vector<ResultPtr> dest(block.outputs.size());
  // ... which are alive, and metered, until the block closes
  container::vector<std::size_t> out_hash(block.outputs.size());
  for (std::size_t k = 0; k != block.outputs.size(); ++k)
    out_hash[k] = resolve(block.outputs[k].first)->hash_value();
  RunningResults<N, FHC> const running_results{parent_cache, acc, dest,
                                               out_hash};

  // Backend scope guard for this loop's batches: e.g. MPQC lowers the
  // block-sparse screening threshold by the batch count while a partial over
  // 1/n of a reduced index is evaluated, since the screening bound of such a
  // partial is ~1/n of the full-sum bound (a result block kept over the full
  // extent would otherwise be dropped in every batch). Guards of nested
  // blocks stack (RAII).
  auto const scope_guard = make_scope_guard(batches.size());
  (void)scope_guard;

  for (auto const& [e_lo, e_hi] : batches) {
    if (e_lo == e_hi) continue;
    // The per-batch reset, expressed on cells: drop every cell bound to this
    // block's own loop instance (the batch just ended), so a stale prior-batch
    // cell is never read as this batch's.
    registry.clear_bound_to(block.level.key());
    BatchContext ctx = ectx;
    ctx.push_back(
        {block.axis, block.level, {e_lo, e_hi}, std::nullopt, doublet_shift});
    bs_cache.set_batch_context(ctx);

    // ---- Assemble step: fold this batch's partial into output k. Run at
    // the output's position among the steps (ScopeBlock::output_position).
    auto const assemble_output = [&](std::size_t k) {
      ReleaseAfter const release_after{registry, release_plan, block,
                                       block.steps.size() + k};
      // The Assemble is not performed this batch (nor, then, the implicit
      // per-batch build it would have run).
      if (out_skip[k]) return;
      auto const vid = block.outputs[k].first;
      auto const t0 = recorder ? OrderedRunRecorder::now()
                               : OrderedRunRecorder::clock::time_point{};
      TableCell const& a = table->cells[out_cells[k]];
      CellId const src = a.production.source;
      TableCell const& s = table->cells[src];
      static bool const block_diag_assemble =
          detail::dump_enabled("SEQUANT_UT_BLOCK_DIAG");
      if (block_diag_assemble)
        detail::dump_block_assemble(block.axis, e_lo, e_hi, vid, out_cells[k],
                                    src,
                                    a.production.assemble == AssembleKind::Sum);
      // An implicit per-batch build: the source is this value's own Build cell
      // at this block's scope, but no step of this block builds it (the
      // schedule fuses the reduction/scatter with an operand contraction, so
      // it emits no BuildStep). Produce it here, as its own consumer's step
      // would have.
      if (s.production.kind == ProductionKind::Build &&
          s.scope == block_scope && !built_here.count(vid)) {
        // Refusal: an ill-formed table -- the implicit per-batch build below
        // is produced from `resolve(vid)`, so a source naming a different
        // value would compute the wrong node into this Assemble's source.
        if (s.value_id != vid)
          throw Exception(
              "evaluate_ordered_schedule: an Assemble's per-batch source "
              "(cell#" +
              std::to_string(src) + ", value " + std::to_string(s.value_id) +
              ") names a different value than the Assemble (value " +
              std::to_string(vid) + ")");
        node_t const& part_node = resolve(vid);
        registry.set(src, canonical(part_node,
                                    compute_cell<EvalTrace>(
                                        part_node, src, resolver,
                                        leaf_evaluator, bs_cache, ctx),
                                    src, ctx));
        if (recorder) recorder->built(vid, registry.peek(src));
      }
      // The read the Assemble declares of its source. When the schedule has
      // no later use of the source in this batch, the Assemble takes the
      // partial over.
      ++ordered_op_counts_slot().assembles;  // B-full accounting
      bool const takes = release_plan.last_assemble[out_cells[k]] &&
                         !table->cells[src].persistent;
      ResultPtr part = takes ? registry.take(src) : registry.read(src);
      // what the accumulation or the scatter below copies, or keeps alive
      // while it copies (the dry run's pricing)
      eval::detail::last_op_transient_bytes() = 0;
      if (a.production.assemble == AssembleKind::Sum) {
        if (!acc[k]) {
          // The first batch's partial seeds the accumulator, which every later
          // batch then mutates in place. That is only safe when this read took
          // the partial over: a source with a later reader, or a persistent
          // one, is still going to be read again from the very same buffer.
          acc[k] = takes ? std::move(part) : part->clone();
        } else {
          acc[k]->add_inplace(*part);
        }
      } else {
        if (!dest[k]) {
          // The destination is sized from the assemble cell'S own form: the
          // value's full index list, narrowed to the current batch of every
          // loop instance the cell itself is sliced by (its enclosing loops --
          // the instance being assembled is in the scatter map, not here). No
          // inference from the escaped axis's position on the node.
          // A value that is to be kept on disk is assembled there, block by
          // block, where the backend can: it is then never whole in memory.
          if (aops->make_zeros_on_disk &&
              registry.assemble_on_disk(out_cells[k]))
            dest[k] = aops->make_zeros_on_disk(resolve(vid)->canon_indices());
          if (dest[k]) {
            if (auto* const spill = parent_cache.disk_spill())
              ++spill->n_assembled_on_disk;
          } else
            dest[k] = aops->make_zeros(resolve(vid)->canon_indices());
          for (auto const& [pos, key] : a.sliced) {
            auto const* loop = ordered_loop_of(ctx, key);
            if (!loop)
              throw Exception("evaluate_ordered_schedule: Assemble cell#" +
                              std::to_string(out_cells[k]) + " (value " +
                              std::to_string(vid) + ") slices position " +
                              std::to_string(pos) +
                              " on a loop instance not in the batch context");
            dest[k] = slice_by_loop(*dest[k], pos, *loop);
          }
        }
        if (a.production.scatter_map.empty())
          throw Exception("evaluate_ordered_schedule: Assemble cell#" +
                          std::to_string(out_cells[k]) + " (value " +
                          std::to_string(vid) + ") scatters nothing");
        // Exactly one scattered position per Assemble. The loop below writes
        // the same per-batch partial at every position of the map, which is
        // only the right thing when there is one: a source sliced at two
        // positions by one loop instance is a joint sub-block, and writing it
        // twice (once per position, each time over the full extent of the
        // other) would be wrong. The builder emits one entry per instance and
        // an instance slices one position of a value here, so a second entry
        // means a schedule shape this executor does not implement.
        // Refusal, hence a throw: with an elided assert the loop below would
        // write the same per-batch partial at each mapped position, each write
        // spanning the full extent of the other -- a silently wrong number.
        if (a.production.scatter_map.size() != 1)
          throw Exception(
              "evaluate_ordered_schedule: Assemble cell#" +
              std::to_string(out_cells[k]) + " (value " + std::to_string(vid) +
              ") scatters " + std::to_string(a.production.scatter_map.size()) +
              " positions; more than one would need a joint sub-block write "
              "(unsupported)");
        for (auto const& [pos, key] : a.production.scatter_map) {
          auto const* loop = ordered_loop_of(ctx, key);
          if (!loop)
            throw Exception("evaluate_ordered_schedule: Assemble cell#" +
                            std::to_string(out_cells[k]) + " (value " +
                            std::to_string(vid) + ") scatters position " +
                            std::to_string(pos) +
                            " from a loop instance not in the batch context");
          write_by_loop(*dest[k], *part, pos, *loop);
        }
      }
      // The Assemble's working set: the cells and the running results
      // (RunningResults), the per-batch partial it read, and what it copied
      if constexpr (::sequant::detail::trace(EvalTrace))
        bs_cache.note_working_set(log::working_set(bs_cache, part) +
                                      eval::detail::last_op_transient_bytes(),
                                  resolve(vid)->hash_value());
      if (recorder) recorder->timed(vid, t0);
    };
    auto const assemble_outputs_at = [&](std::size_t n_steps_done) {
      for (std::size_t k = 0; k != block.outputs.size(); ++k)
        if (block.output_position(k) == n_steps_done) assemble_output(k);
    };

    for (std::size_t at = 0; at != block.steps.size(); ++at) {
      assemble_outputs_at(at);
      Step const& step = block.steps[at];
      // Whatever becomes of this step -- run, skipped, or a whole nested loop
      // -- the cells whose last reader it holds are let go once it is done.
      ReleaseAfter const release_after{registry, release_plan, block, at};
      if (auto const* build = std::get_if<BuildStep>(&step.value)) {
        // This BuildStep's own Build cell -- at this exact scope (this block,
        // entered from ectx) -- is the consumer every operand fetch inside the
        // compute_cell call below resolves against (CellReadResolver::fetch).
        // A miss means the table and the schedule tree disagree about what
        // this step builds.
        auto const build_cell =
            registry.build_cell_at(build->value_id, block_scope);
        if (!build_cell)
          throw Exception(
              "evaluate_ordered_schedule: no Build cell for value " +
              std::to_string(build->value_id) +
              " at this scope (cell table/schedule disagreement), block "
              "depth " +
              std::to_string(block.level.depth) + " slot " +
              std::to_string(block.level.loop_slot));
        built[build->value_id] = 1;
        // A loop-invariant cell homed inside a loop is produced on its first
        // visit and reused by every later batch (the table's own flag; the
        // registry keeps it until an instance it is bound to clears it).
        // Residency decides this first, ahead of the skip set: a
        // `produce_if_absent` cell that a per-batch clear has emptied must be
        // re-produced, whatever an enclosing scope's per-visit set -- computed
        // before that clear -- still says about it.
        bool const pia_resident = table->cells[*build_cell].produce_if_absent &&
                                  registry.peek(*build_cell) != nullptr;
        // Cache-halt second: nothing reads this cell this visit. (A
        // `produce_if_absent` cell that is not resident still falls through to
        // here, so a cell the call-wide set has genuinely killed is not
        // rebuilt for nobody -- but a cell that is merely marked by some
        // enclosing scope's per-visit seed does not elide a production the
        // clear above made necessary, because such a cell is never seeded:
        // see the per-visit set at this block's entry.)
        // Resident and reused, or cache-halted.
        if (pia_resident || vskip[*build_cell]) continue;
        // Read the env once per translation unit, not once per step of every
        // batch of every block.
        static bool const block_diag_build =
            detail::dump_enabled("SEQUANT_UT_BLOCK_DIAG");
        if (block_diag_build)
          detail::dump_block_build(block.axis, e_lo, e_hi, build->value_id,
                                   *build_cell,
                                   rich.cells[build->value_id].hash % 100000u);
        node_t const& build_node = resolve(build->value_id);
        auto const t0 = recorder ? OrderedRunRecorder::now()
                                 : OrderedRunRecorder::clock::time_point{};
        registry.set(
            *build_cell,
            canonical(build_node,
                      compute_cell<EvalTrace>(build_node, *build_cell, resolver,
                                              leaf_evaluator, bs_cache, ctx),
                      *build_cell, ctx));
        if (recorder) {
          recorder->built(build->value_id, registry.peek(*build_cell));
          recorder->timed(build->value_id, t0);
        }
        // Diagnostic (SEQUANT_DUMP_ROOT_NORMS): root-scope builds by value
        // hash, for cross-schedule comparison of term values.
        if (static bool const dump_build_norms =
                detail::dump_enabled("SEQUANT_DUMP_ROOT_NORMS");
            dump_build_norms && ectx.empty())
          detail::dump_build_norm(build->value_id,
                                  rich.cells[build->value_id].hash,
                                  detail::dump_norm2_of([&] {
                                    return registry.peek(*build_cell);
                                  }));
      } else if (auto const* child = std::get_if<ScopeBlock>(&step.value)) {
        run_ordered_contracted_block<EvalTrace>(
            *child, vmap, rich, ordered, leaf_evaluator, bs_cache, target, ctx,
            built, is_volatile, table, registry, resolver, vskip, release_plan,
            make_scope_guard, recorder);
      } else {
        // The Step variant has exactly BuildStep/ScopeBlock alternatives;
        // a valueless-by-exception or future third alternative is a schedule
        // this executor cannot interpret. Refusal, hence a throw: an elided
        // assert would silently skip the step, dropping a production.
        throw Exception(
            "evaluate_ordered_schedule: unsupported Step variant in block at "
            "depth " +
            std::to_string(block.level.depth) + " slot " +
            std::to_string(block.level.loop_slot));
      }
    }

    assemble_outputs_at(block.steps.size());
  }

  // ---- Block close: each Assemble step's running result is its cell. ----
  for (std::size_t k = 0; k != block.outputs.size(); ++k) {
    auto const vid = block.outputs[k].first;
    built[vid] = 1;
    if (out_skip[k]) continue;  // cache-halt: the resident cell stands
    ResultPtr& out =
        table->cells[out_cells[k]].production.assemble == AssembleKind::Sum
            ? acc[k]
            : dest[k];
    // Refusal: with an elided assert this would `set` a null result and defer
    // the diagnostic to a crash at the first read of that cell.
    if (!out)
      throw Exception(
          "evaluate_ordered_schedule: a loop block realized zero batches for "
          "the Assemble step of value " +
          std::to_string(vid) + " (cell#" + std::to_string(out_cells[k]) + ")");
    registry.set(out_cells[k], std::move(out));
    if (recorder) recorder->assembled(vid, registry.peek(out_cells[k]));
    if constexpr (::sequant::detail::trace(EvalTrace))
      log::cache(resolve(vid), parent_cache,
                 log::label(resolve(vid), parent_cache.batch_context()) +
                     " [assembled]");
  }
}

/// The per-thread slot behind \c ordered_last_cell_table_size.
inline std::size_t& ordered_last_cell_table_size_slot() {
  // thread_local -- see ordered_last_block_skips_slot for why.
  static thread_local std::size_t n = 0;
  return n;
}
/// Diagnostic: number of cells in the table built by the most recent
/// \c run_ordered_schedule_pre_results call (test-facing; per-thread).
[[nodiscard]] inline std::size_t ordered_last_cell_table_size() {
  return ordered_last_cell_table_size_slot();
}

/// Diagnostic: what the cell registry was still holding when the most recent
/// \c run_ordered_schedule_pre_results call returned. \c live is the whole
/// live byte total; \c persistent is the part held by cells the table marks
/// persistent (they survive on purpose, into the next evaluation); \c roots
/// is the part held by the forest roots' own cells -- the exact cells the
/// results were taken from, not every cell of a root's value (the caller's \c
/// pre_results are private copies of them, and nobody in the table reads
/// them, so those cells keep holding their own until the registry dies with
/// the call). \c live beyond
/// those two is a non-persistent intermediate the release plan never let go:
/// a cell the table has a reader for but no release position.
struct OrderedRegistryResidency {
  std::size_t live = 0, persistent = 0, roots = 0;
};
/// The per-thread slot behind \c ordered_last_registry_residency.
inline OrderedRegistryResidency& ordered_last_registry_residency_slot() {
  // thread_local -- see ordered_last_block_skips_slot for why.
  static thread_local OrderedRegistryResidency r;
  return r;
}
/// \return the residency of the most recent \c
/// run_ordered_schedule_pre_results call (test-facing; per-thread).
[[nodiscard]] inline OrderedRegistryResidency
ordered_last_registry_residency() {
  return ordered_last_registry_residency_slot();
}

/// Assembles the \c CellTableInputs the cell table builder needs from what
/// \c run_ordered_schedule_pre_results already has in hand: the finished
/// schedule (\p ordered, \p rich), the seam it derives the per-occurrence
/// slicing facts from (\p sma), the value-id -> forest-node accessor every
/// homing site in this file already uses (\p resolve), and the node-level
/// volatility predicate (\p is_volatile, possibly empty). \c operands_of is
/// built here from the value's own production tree (its canonical node's two
/// children, resolved back to value ids via a hash -> value-id map built
/// once) so a value contracted with itself contributes one operand entry per
/// leg, matching the runtime's own per-leg home accesses (see \c
/// CellTableInputs::operands_of's own note on why the de-duplicated
/// dependency graph cannot express that).
template <typename Resolve, typename IsVolatile>
CellTableInputs make_cell_table_inputs(OrderedSchedule const& ordered,
                                       RichSchedule const& rich,
                                       SlicedModeAssignment const& sma,
                                       Resolve const& resolve,
                                       IsVolatile const& is_volatile) {
  CellTableInputs in;
  in.ordered = &ordered;
  in.rich = &rich;
  in.sliced = &sma;
  in.sliced_modes_of = [&](std::size_t vid) {
    auto const& nd = resolve(vid);
    return home_modes_in_cell_frame(rich, vid, nd);
  };
  in.volatile_of = [&](std::size_t vid) {
    return is_volatile && subtree_any(resolve(vid), is_volatile);
  };
  // Built once here (not per call of the lambda below), then captured by
  // value: a reference into this function's own stack would dangle once it
  // returns, and both the caller's use of CellTableInputs (build_cell_table)
  // and CellTableInputs itself never outlive this call chain, so a value copy
  // is cheap and correct.
  std::unordered_map<std::size_t, std::size_t> vid_of_key;
  for (auto const& vc : rich.cells)
    vid_of_key.emplace(value_key_of(vc), vc.value_id);
  in.operands_of = [&resolve, vid_of_key](std::size_t vid) {
    container::svector<std::size_t> out;
    auto const& nd = resolve(vid);
    if (nd.leaf()) return out;
    auto const add = [&](auto const& child) {
      if (auto it = vid_of_key.find(value_key_of(child));
          it != vid_of_key.end())
        out.push_back(it->second);
    };
    add(nd.left());
    // a unary op's right child is the Constant(1) sentinel, not an operand
    if (!nd->is_unary_op()) add(nd.right());
    return out;
  };
  return in;
}

///
/// \brief The shared core every ordered
/// whole-forest entry point (\c evaluate_ordered_schedule's forest-wide sum
/// and \c evaluate_ordered_multiroot's per-root map alike) delegates to --
/// walks \p ordered.root.steps (a root-level \c BuildStep built directly, a
/// root-level \c ScopeBlock realized via \c run_ordered_contracted_block)
/// and returns each
/// forest root's own unpermuted, already-built \c value_result, aligned
/// index-for-index with \p forest -- i.e. exactly the \c pre_results
/// \c combine_forest_roots expects, computed but not yet consumed by it. The
/// upstream logic (schedule walk, cell table derivation, the run-completeness
/// refusal) lives in the callers; see this file's own \note on why a
/// concatenated multi-root forest gets cross-root CSE for free from
/// \c compute_dag_boulevard's hash-keyed \c ValueCell bucketing (built
/// upstream of this function, in \p rich) with no new dedup logic needed
/// here: a value shared across two \e independent root trees is just another
/// repeated hash, indistinguishable from a value shared across two summands
/// of one root's own forest, which this same walk already builds once.
///
/// \param forest Same requirement as \c evaluate_ordered_schedule's \p
///        forest: the roots whose results are computed by this call -- either
///        the summand terms of one equation or several independent
///        equations' own root trees (the multi-root caller); this function
///        does not care which, since it produces one
///        unpermuted, unsummed result per element of \p forest either way.
/// \return Each element of \p forest's own already-built result, unpermuted,
///         same order and length as \p forest.
///
template <Trace EvalTrace = Trace::Default, meta::can_evaluate_range Nodes,
          typename F, typename N, bool FHC,
          typename ScopeGuardFactory = ::sequant::make_no_scope_guard>
  requires meta::leaf_node_evaluator<std::ranges::range_value_t<Nodes>, F>
[[nodiscard]] container::svector<ResultPtr> run_ordered_schedule_pre_results(
    Nodes const& forest, OrderedSchedule const& ordered,
    RichSchedule const& rich, F const& leaf_evaluator,
    CacheManager<N, FHC>& cache,
    std::function<std::size_t(Index const&)> const& target,
    [[maybe_unused]] ScopeGuardFactory const& make_scope_guard = {},
    std::function<bool(std::ranges::range_value_t<Nodes> const&)> const&
        is_volatile = {},
    schedule::RunRecord* run_record = nullptr,
    std::function<std::string(std::size_t)> const& value_id_of = {}) {
  using node_t = std::ranges::range_value_t<Nodes>;
  static_assert(std::is_same_v<node_t, N>,
                "the forest's node type and the cache's node type must match");

  // B-full accounting (see OrderedOpCounts, op_counts.hpp): this call's
  // own tally of what the walk did -- one `builds` per compute_cell, one
  // `assembles` per Assemble step performed, and `probes` counting entries
  // into the generic recursive evaluator, which a table-driven run never
  // makes.
  ordered_op_counts_slot() = OrderedOpCounts{};

  // The per-(value,sliced-mode)->loop facts (SlicedModeAssignment,
  // value_id-keyed) feed the cell table builder below
  // (make_cell_table_inputs): every ordered operand read goes through the
  // cell table's CellReadResolver (already-sliced cells, no runtime slice
  // inference).
  SlicedModeAssignment const sliced_mode_assignment =
      compute_sliced_mode_assignment(ordered, rich);

  // value id -> node, resolving a BuildStep's value_id (via
  // value_key_of(rich.cells[vid])) to a forest node of that value for
  // compute_cell to build. Non-owning (ValueNodeMap): `forest` is this
  // call's own parameter and outlives every use of `vmap`, including the
  // block walk below, which takes it by const reference.
  auto const vmap = build_value_key_node_map(forest);

  auto const resolve = [&](std::size_t vid) -> node_t const& {
    return resolve_value_node(vmap, rich, vid, "value_id");
  };

  // Explicit value cells: build and statically validate the cell
  // table once per call, consuming the sliced_mode_assignment seam just
  // built above -- before any block runs, so a schedule this table cannot
  // describe is refused up front rather than mis-executed. A fixture whose
  // table fails validation is a real finding on that fixture: the assertion
  // is not bypassed.
  CellTableInputs const cell_table_inputs = make_cell_table_inputs(
      ordered, rich, sliced_mode_assignment, resolve, is_volatile);
  CellTable const cell_table = build_cell_table(cell_table_inputs);
  assert_valid_cell_table(cell_table, ordered.root);
  if (!cell_table.unresolved.empty())
    throw Exception("evaluate_ordered_schedule: the cell table has " +
                    std::to_string(cell_table.unresolved.size()) +
                    " unresolved sliced positions (see CellTable::unresolved)");
  ordered_last_cell_table_size_slot() = cell_table.cells.size();
  ordered_last_block_skips_slot() = 0;

  // The optional run record (see OrderedRunRecorder): block batch counts now,
  // per-value builds and footprints as the walk below produces them.
  std::optional<OrderedRunRecorder> recorder;
  if (run_record) {
    recorder.emplace(*run_record, value_id_of);
    recorder->record_blocks(
        ordered.root,
        ordered_n_batches_by_loop(ordered, target, cache.array_ops()));
  }

  // The runtime side of the table -- CellRegistry (the owner of every
  // result) and CellReadResolver (the operand reads
  // compute_cell performs), the resolver also published on the top-level
  // cache for the duration of this call so a custom-evaluator hook can
  // observe it. vid_of_hash resolves a fetched node's hash to its rich.cells
  // slot (its value_id); a hash absent from this map is not a value of the
  // table (a transient of some production tree), which CellReadResolver::fetch
  // reports as nullopt rather than mis-resolving.
  //
  // The registry owns every result, and it is wired to the cache
  // handle's cross-call PersistentValueStore -- it publishes a persistent
  // cell there on every production and seeds itself from it at entry, so a
  // value that survives between repeated evaluations of this schedule (e.g.
  // successive iterations of an iterative solver) comes back without any
  // scope cache having to hold it. The store is keyed by the canonical hash
  // every value id resolves to.
  CellRegistryHooks registry_hooks;
  registry_hooks.persistent = &cache.persistent_values();
  registry_hooks.hash_of = [&rich](std::size_t vid) -> std::size_t {
    return rich.cells[vid].hash;
  };
  // Both default to the same process-wide env gate (\c eval::strict_fill_once,
  // latched on its first call anywhere in the process) but are otherwise
  // independent knobs; read \c cache's per-instance override here so a
  // caller's \c set_strict_fill_once actually governs the registry's own
  // fill-once check (\c CellRegistry::set), not just \c CacheManager's --
  // deterministic regardless of when in the process this call happens.
  registry_hooks.strict_fill_once = cache.strict_fill_once();

  // Disk-spill bookkeeping (see eval::DiskSpill): which cells the schedule
  // can keep on disk, and -- once a cell holds a value -- whether that value
  // is charged as on disk. Off (no cell qualifies) unless the caller wired a
  // DiskSpill onto the cache.
  DiskSpill* const disk_spill = cache.disk_spill();
  container::vector<char> const disk_eligible =
      disk_spill ? disk_eligible_cells(cell_table,
                                       [&](std::size_t vid) {
                                         auto const& nd = resolve(vid);
                                         return nd.leaf() && is_volatile &&
                                                is_volatile(nd);
                                       })
                 : container::vector<char>(cell_table.cells.size(), 0);
  auto const on_disk = [disk_spill, &disk_eligible](CellId c,
                                                    ResultPtr const& v) {
    return disk_spill && v && disk_eligible[c] &&
           (v->is_on_disk() || v->size_in_bytes() >= disk_spill->min_bytes);
  };
  if (disk_spill) {
    // A value assembled by scattering is assembled on disk if it was large
    // enough the last time it was stored (see DiskSpill::measured_bytes).
    registry_hooks.assemble_on_disk = [disk_spill, &disk_eligible, &rich,
                                       &cell_table](CellId c) {
      if (!disk_eligible[c]) return false;
      auto const it = disk_spill->measured_bytes.find(
          rich.cells[cell_table.cells[c].value_id].hash);
      return it != disk_spill->measured_bytes.end() &&
             it->second >= disk_spill->min_bytes;
    };
    // A value that qualifies is stored in its on-disk form, if its backend
    // has one (Result::on_disk); otherwise it stays in memory and is only
    // charged as on disk.
    // The size that decides is the measured one: size_in_bytes() may be
    // switched off (0) while no trace is printed, and what goes to disk must
    // not depend on tracing.
    registry_hooks.stored_form = [disk_spill, &disk_eligible, &rich,
                                  &cell_table, &cache](CellId c, ResultPtr v) {
      if (!v || !disk_eligible[c]) return v;
      // remember the size for the evaluations to come (an on-disk form
      // measures what it holds on disk)
      std::size_t const bytes =
          v->is_on_disk() ? v->size_in_bytes() : v->measured_size_in_bytes();
      disk_spill
          ->measured_bytes[rich.cells[cell_table.cells[c].value_id].hash] =
          bytes;
      if (v->is_on_disk() || bytes < disk_spill->min_bytes) return v;
      // a value with time-reversal half-signs or half maps pending is
      // materialized before its array is written: a transient copy beside
      // the value (eval::detail::last_op_transient_bytes, priced by the dry
      // run's on_disk())
      eval::detail::last_op_transient_bytes() = 0;
      ResultPtr disk = v->on_disk();
      if constexpr (::sequant::detail::trace(EvalTrace))
        if (auto const t = eval::detail::last_op_transient_bytes(); t != 0)
          (void)cache.note_working_set(log::working_set(cache, v) + t);
      return disk ? disk : v;
    };
    registry_hooks.on_set = [disk_spill, on_disk](CellId c,
                                                  ResultPtr const& v) {
      if (!on_disk(c, v)) return;
      ++disk_spill->n_writes;
      disk_spill->bytes_written += v->size_in_bytes();
    };
    registry_hooks.on_read = [disk_spill, on_disk](CellId c,
                                                   ResultPtr const& v) {
      if (!on_disk(c, v)) return;
      ++disk_spill->n_reads;
      disk_spill->bytes_read += v->size_in_bytes();
    };
  }
  CellRegistry registry(cell_table, std::move(registry_hooks));
  // Invariant: at most one persistent cell per value. The persistent store is
  // keyed by the value's canonical hash, so two persistent cells of one value
  // (a persistent Build inside a nest and a persistent Assemble at root, say)
  // would silently share one store slot: seeded from the same object, skipped
  // together by the cache-halt gate, and the last publisher would win.
  {
    std::unordered_map<std::size_t, container::svector<CellId>> per_value;
    for (CellId c = 0; c < cell_table.cells.size(); ++c)
      if (cell_table.cells[c].persistent)
        per_value[cell_table.cells[c].value_id].push_back(c);
    std::string offenders;
    for (auto const& [vid, cs] : per_value)
      if (cs.size() > 1) {
        offenders += " value " + std::to_string(vid) + ": cells";
        for (CellId c : cs)
          offenders +=
              " #" + std::to_string(c) + "(" +
              (cell_table.cells[c].production.kind == ProductionKind::Build
                   ? "Build"
               : cell_table.cells[c].production.kind == ProductionKind::Assemble
                   ? "Assemble"
                   : "Leaf") +
              ",depth=" +
              std::to_string(cell_table.cells[c].scope.path.size()) + ")";
      }
    if (!offenders.empty())
      throw Exception(
          "run_ordered_schedule_pre_results: several persistent cells share "
          "one value (one persistent-store slot):" +
          offenders);
  }
  registry.seed_persistent();
  // A persistent value seeded from the previous run is live in this one
  // without a production of its own; measure it like one (see
  // OrderedRunRecorder::seeded; a seeded leaf is a leaf, see leaf) so the
  // record prices every value the run holds, not only those it builds. Cell
  // order on every rank: the measurement is collective on the TiledArray
  // backend.
  if (recorder)
    registry.for_each_live([&](CellId c, ResultPtr const& r) {
      TableCell const& cell = cell_table.cells[c];
      if (cell.production.kind == ProductionKind::Leaf)
        recorder->leaf(cell.value_id, r);
      else
        recorder->seeded(cell.value_id, r);
    });
  // value id -> value_id: the resolver's operand lookup (the evaluator hands
  // it value_key_of(operand node), see eval.hpp's fetch/record_leaf/
  // operand_drained sites).
  std::unordered_map<std::size_t, std::size_t> const cell_vid_of_key = [&] {
    std::unordered_map<std::size_t, std::size_t> m;
    m.reserve(rich.cells.size());
    for (auto const& vc : rich.cells) m.emplace(value_key_of(vc), vc.value_id);
    return m;
  }();
  CellReadResolver resolver(
      registry,
      [&cell_vid_of_key](std::size_t k) -> std::optional<std::size_t> {
        auto const it = cell_vid_of_key.find(k);
        if (it == cell_vid_of_key.end()) return std::nullopt;
        return it->second;
      });
  // Leaves are stored by the resolver on first touch; measure them like any
  // other production (see OrderedRunRecorder::leaf).
  if (recorder)
    resolver.on_leaf_recorded = [&registry, &recorder](std::size_t vid,
                                                       CellId leaf) {
      recorder->leaf(vid, registry.peek(leaf));
    };
  struct CellReadResolverGuard {
    CacheManager<N, FHC>& c;
    CellReadResolver* prev;
    ~CellReadResolverGuard() { c.set_cell_read_resolver(prev); }
  } const cell_read_resolver_guard{cache, cache.cell_read_resolver()};
  cache.set_cell_read_resolver(&resolver);

  // Explicit value cells: the registry is the hierarchy's external store
  // (eval::ExternalStore), so its bytes feed the peak metering the same way
  // the scope caches' own cache_map_ entries do -- chain_residency() and
  // outer_residency() count them, note_working_set()'s liveset capture lists
  // them, and resident() recognizes an operand read whole from the registry
  // as already counted (a sliced / permuted / drained read is a distinct, or
  // no longer held, buffer and is still added as an operand). Values are
  // reported under resolve()'s own value_id -> hash convention (cell.value_id
  // indexes rich.cells, exactly as every other value_id in this function
  // does), so a live cell's hash matches the hash every other
  // liveset/coloring probe in this file already keys by.
  //
  // Double-counting guard: the table-driven path stores nothing in a scope
  // cache, but a caller's own cache handle may hold a buffer this registry
  // also holds (e.g. a value the caller stored itself before the run).
  // Counting the registry's bytes unconditionally would double the memory
  // those values already contribute via current_residency()'s walk of
  // cache_map_, so a live cell's bytes are only added here when no alive
  // scope-cache entry anywhere on the chain holds that same buffer by pointer
  // identity (cache.chain_held_buffers, read-only -- unlike
  // chain_holds_shared it decays no lifetime and does not care whether that
  // entry is shared).
  // Under the cell-read resolver the executor never stores into a scope
  // cache itself, so on a run this executor drives alone that test never
  // fires and every live cell is counted.
  auto const cell_hash = [&](CellId c) -> std::size_t {
    return rich.cells[cell_table.cells[c].value_id].hash;
  };
  // A cell charged as on disk (see on_disk above) is left out of all three:
  // it is not resident, so a read of it is charged to its consumer as an
  // operand like any other buffer the registry does not hold.
  ExternalStore const registry_store{
      .bytes = [&registry, &cache, on_disk, disk_spill,
                cell_hash]() -> std::size_t {
        std::size_t bytes = 0, disk_bytes = 0;
        auto const chain_held = cache.chain_held_buffers();
        registry.for_each_live([&](CellId c, ResultPtr const& v) {
          if (on_disk(c, v))
            disk_bytes += v->size_in_bytes();
          else if (!chain_held.contains(v.get()))
            bytes += v->size_in_bytes();
        });
        if (disk_spill) {
          disk_spill->bytes_on_disk = disk_bytes;
          if (disk_bytes > disk_spill->peak_bytes_on_disk) {
            disk_spill->peak_bytes_on_disk = disk_bytes;
            if (disk_spill->record_peak_on_disk) {
              disk_spill->peak_on_disk.clear();
              registry.for_each_live([&](CellId c, ResultPtr const& v) {
                if (on_disk(c, v))
                  disk_spill->peak_on_disk.emplace_back(cell_hash(c),
                                                        v->size_in_bytes());
              });
            }
          }
        }
        return bytes;
      },
      .for_each =
          [&registry, &cache, cell_hash,
           on_disk](std::function<void(std::size_t, std::size_t)> const& emit) {
            auto const chain_held = cache.chain_held_buffers();
            registry.for_each_live([&](CellId c, ResultPtr const& v) {
              if (!on_disk(c, v) && !chain_held.contains(v.get()))
                emit(cell_hash(c), v->size_in_bytes());
            });
          },
      .holds =
          [&registry, on_disk, disk_spill](ResultPtr const& value) {
            if (!disk_spill) return registry.holds(value);
            return registry.holds_if(
                value, [&](CellId c) { return !on_disk(c, value); });
          }};
  struct ExternalStoreGuard {
    CacheManager<N, FHC>& c;
    ExternalStore const* prev;
    ~ExternalStoreGuard() { c.set_external_store(prev); }
  } const external_store_guard{cache, cache.external_store()};
  cache.set_external_store(&registry_store);

  // Where the schedule lets each cell go, and which read of a cell is its
  // last (see ReleasePlan). The schedule's results are kept: the caller reads
  // them once the walk is over (the combine read below).
  ReleasePlan const release_plan = [&]() {
    PhaseTimer::Scope _pt("B.sched_setup");
    container::svector<CellId> results;
    for (auto const& root : forest)
      if (auto const it = cell_vid_of_key.find(value_key_of(root));
          it != cell_vid_of_key.end())
        if (auto const c = registry.cell_of(it->second, CellScope{}))
          results.push_back(*c);
    return build_release_plan(cell_table, ordered.root, results);
  }();
  resolver.set_last_reads(&release_plan.last_read);
  // Cache-halt: the skip set over cells, computed once here from the
  // table's own dependency edges against what the registry already holds
  // after the persistent seeding above (see ordered_cache_halt_skip): a
  // persistent cell that survived the previous evaluation is not re-produced,
  // and neither is any cell whose every consumer is itself skipped.
  container::vector<char> const skip = [&]() {
    PhaseTimer::Scope _pt("B.sched_setup");
    return ordered_cache_halt_skip(cell_table, registry, release_plan.kept);
  }();
  if (detail::dump_enabled("SEQUANT_UT_BLOCK_DIAG")) {
    std::size_t n_skip = 0;
    for (char const c : skip) n_skip += c ? 1 : 0;
    detail::dump_cache_halt_skips(n_skip, skip.size());
  }

  // Executor-side run-completeness ledger. Set to 1 at the exact site
  // each scheduled value is produced -- a root-scope BuildStep below, a
  // block-local BuildStep, or a block's Assemble step at its close (see
  // run_ordered_contracted_block) -- or where the cache-halt skip set
  // deliberately leaves it to the resident cell it already has.
  container::vector<char> built(ordered.num_values, 0);

  // -------- Walk the root block's own steps, in order. --------
  // A root-scope BuildStep produces that value's Build cell at the empty
  // scope; a child ScopeBlock (a realized batch loop, Contracted or External
  // alike) is run via detail::run_ordered_contracted_block, whose Assemble
  // steps produce the cells its outputs escape into. Every result lives in
  // the registry; nothing is homed in, or read back from, a scope cache.
  typename CacheManager<N, FHC>::BatchContext const root_ectx;

  for (std::size_t at = 0; at != ordered.root.steps.size(); ++at) {
    Step const& step = ordered.root.steps[at];
    ReleaseAfter const release_after{registry, release_plan, ordered.root, at};
    if (auto const* build = std::get_if<BuildStep>(&step.value)) {
      std::size_t const vid = build->value_id;
      // Invariant: the schedule's own value ids index rich.cells by
      // construction.
      SEQUANT_ASSERT(vid < rich.cells.size());
      auto const it = vmap.find(value_key_of(rich.cells[vid]));
      // Refusal: an ill-formed schedule (table/forest disagreement).
      if (it == vmap.end())
        throw Exception(
            "evaluate_ordered_schedule: BuildStep value not found in the "
            "forest's value-node map (value " +
            std::to_string(vid) + ")");
      // A root-scope BuildStep is a Build cell at the empty scope (the root,
      // never inside a batch loop). It is the consumer compute_cell resolves
      // this production's operand reads against.
      auto const root_cell = registry.build_cell_at(vid, CellScope{});
      if (!root_cell)
        throw Exception(
            "evaluate_ordered_schedule: no root Build cell for value " +
            std::to_string(vid) + " (cell table/schedule disagreement)");
      built[vid] = 1;  // produced, or deliberately skipped, either way
                       // accounted for.
      // Cache-halt: nothing reads it this call.
      if (skip[*root_cell] || (cell_table.cells[*root_cell].produce_if_absent &&
                               registry.peek(*root_cell)))
        continue;
      // The registry holds the canonical orientation (see CellRegistry's own
      // doc); compute_cell returns the oriented result, so a production
      // converts it by the inverse of the node's transform.
      {
        auto const t0 = recorder ? OrderedRunRecorder::now()
                                 : OrderedRunRecorder::clock::time_point{};
        ResultPtr r = compute_cell<EvalTrace>(*it->second, *root_cell, resolver,
                                              leaf_evaluator, cache, root_ectx);
        // A null result is recorded as null rather than dereferenced here, so
        // the diagnostic stays the "forest root was never produced" throw at
        // the combine below instead of a crash in the conversion.
        registry.set(*root_cell,
                     convert_canon_orientation(*it->second, std::move(r),
                                               cache.array_ops()));
        if (recorder) {
          recorder->built(vid, registry.peek(*root_cell));
          recorder->timed(vid, t0);
        }
        // Diagnostic (SEQUANT_DUMP_ROOT_NORMS): root-scope builds by value
        // hash, for cross-schedule comparison of term values.
        if (static bool const dump_build_norms =
                detail::dump_enabled("SEQUANT_DUMP_ROOT_NORMS");
            dump_build_norms)
          detail::dump_build_norm(
              vid, rich.cells[vid].hash,
              detail::dump_norm2_of([&] { return registry.peek(*root_cell); }));
      }
    } else if (auto const* block = std::get_if<ScopeBlock>(&step.value)) {
      run_ordered_contracted_block<EvalTrace>(
          *block, vmap, rich, ordered, leaf_evaluator, cache, target, root_ectx,
          built, is_volatile, &cell_table, registry, resolver, skip,
          release_plan, make_scope_guard, recorder ? &*recorder : nullptr);
    } else {
      // The Step variant has exactly BuildStep/ScopeBlock alternatives; any
      // other state is a schedule this executor cannot interpret. Refusal,
      // hence a throw: an elided assert would silently drop the step.
      throw Exception(
          "evaluate_ordered_schedule: unsupported Step variant at root scope");
    }
  }

  // Run-completeness. Every value_id the schedule promises to produce --
  // every BuildStep (root-level or loop-local Transient) and every block escape
  // output, enumerated by collect_production_ids -- must have been actually
  // built by the walk above. Complements well_formed's static single-producer
  // check, which checks no duplicate production but not completeness (see
  // ordered_schedule.hpp well_formed's \note). A gap here means the executor
  // skipped a scheduled value: a silent under-execution to refuse, not ignore.
  {
    container::vector<std::size_t> production_ids;
    collect_production_ids(ordered.root, production_ids);
    for (std::size_t const vid : production_ids) {
      // Invariant: the schedule's own production ids are in range by
      // construction.
      SEQUANT_ASSERT(vid < ordered.num_values &&
                     "evaluate_ordered_schedule: production value_id out of "
                     "range");
      // Refusal: a silent under-execution -- the walk skipped a value the
      // schedule promised to produce. Throw, so the non-Debug build refuses
      // too.
      if (!built[vid])
        throw Exception(
            "evaluate_ordered_schedule: scheduled value " +
            std::to_string(vid) +
            " was never produced during the run (incomplete execution)");
    }
  }

  // hash -> value_id, to resolve each forest root's own build above into the
  // per-root pre_results below.
  std::unordered_map<std::size_t, std::size_t> hash_to_vid;  // value id -> vid
  hash_to_vid.reserve(rich.cells.size());
  for (auto const& c : rich.cells)
    hash_to_vid.emplace(value_key_of(c), c.value_id);

  // Pointers into `forest` (this call's own parameter, which outlives them):
  // pushing nodes here deep-copied every root's whole subtree -- for a
  // single-root residual, the entire tree cloned once per evaluation -- purely
  // to enumerate the roots.
  container::svector<node_t const*> roots;
  for (auto const& n : forest) roots.push_back(&n);

  container::svector<ResultPtr> pre_results(roots.size());
  // The cells the roots' results were taken from -- the residency diagnostic
  // below buckets by these, not by the roots' value ids: another cell of a
  // root's value (an in-block form of it, say) is an ordinary intermediate
  // and its retention must not be excused as "that is just the root".
  container::set<CellId> root_cells;
  for (std::size_t i = 0; i != roots.size(); ++i) {
    auto const vid_it = hash_to_vid.find(value_key_of(*roots[i]));
    // Refusal: an ill-formed schedule -- it does not cover this forest root.
    if (vid_it == hash_to_vid.end())
      throw Exception("evaluate_ordered_schedule: forest root " +
                      std::to_string(i) +
                      " not found in the schedule's value map");
    std::size_t const vid = vid_it->second;
    // The combine below reads the forest root's cell, which the release plan
    // keeps for it whatever else in the table reads that cell, and which the
    // cache-halt set never counts as dead work. The cell
    // is the root's Build cell at the root scope, or, for a root produced
    // inside a batch loop and escaped out of it, the Assemble cell the
    // block's close produced at the same root scope.
    // By residency (cell_of), not by production scope: a root reduced over
    // its own loops inside another term's loop is produced there once and
    // homed at root (bound to no enclosing instance), the same form the
    // table's readers would see from the root scope.
    auto cell = registry.cell_of(vid, CellScope{});
    if (!cell)
      throw Exception(
          "evaluate_ordered_schedule: forest root value " +
          std::to_string(vid) +
          " has no form resident at the root scope (cell table/schedule "
          "disagreement)");
    root_cells.insert(*cell);
    ResultPtr ptr = registry.peek(*cell);
    if (!ptr)
      throw Exception("evaluate_ordered_schedule: forest root value " +
                      std::to_string(vid) + " (cell#" + std::to_string(*cell) +
                      ") holds no result at the combine read");
    // Never hand out a buffer the registry still holds. The read above is a
    // peek: it does not move the value out, so the cell -- and, for a
    // persistent cell, the PersistentValueStore it was published to, and any
    // caller cache entry holding the same buffer -- is still pointing at it.
    // The combine (forest_combine.hpp) accumulates the forest's roots in
    // place into the first one, so handing out the registry's own buffer
    // would mutate the stored value: a persistent root would then seed the
    // next evaluation from root0 + root1, and two forest roots resolving to
    // one cell would double one of them. Hand out a private copy. (The
    // conversion below is not a substitute: it is a no-op for a node whose
    // transform is trivial, and a backend may serve a converted value as a
    // shallow handle onto the same tiles.) Only
    // the first root's buffer is mutated (it becomes the accumulator); the
    // other roots are read-only addends, so they are handed out as-is: one
    // copy per evaluation, not one per root.
    if (i == 0) ptr = ptr->clone();
    // Diagnostic (SEQUANT_DUMP_ROOT_NORMS): every forest root's value at the
    // combine, by node hash, for cross-schedule comparison.
    if (static bool const dump_root_norms =
            detail::dump_enabled("SEQUANT_DUMP_ROOT_NORMS");
        dump_root_norms)
      detail::dump_root_norm(i, (*roots[i])->hash_value(), vid, *cell,
                             int((*roots[i])->canon_phase()),
                             detail::dump_norm2(ptr));
    // Orient the stored value to this root's own transform, matching the
    // canonical->orientation return convention every production uses.
    pre_results[i] =
        read_canon_orientation(*roots[i], std::move(ptr), cache.array_ops());
    if (!pre_results[i])
      throw Exception(
          "evaluate_ordered_schedule: forest root was never produced");
  }

  // Diagnostic: what the registry is still holding now that the walk is over
  // (see OrderedRegistryResidency). Computed before the registry dies with
  // this call, and only from what it already tracks.
  {
    OrderedRegistryResidency res;
    registry.for_each_live([&](CellId c, ResultPtr const& v) {
      std::size_t const b = v->size_in_bytes();
      res.live += b;
      if (cell_table.cells[c].persistent)
        res.persistent += b;
      else if (root_cells.count(c))
        res.roots += b;
    });
    ordered_last_registry_residency_slot() = res;
    if (detail::dump_enabled("SEQUANT_UT_BLOCK_DIAG"))
      detail::dump_registry_residency(res.live, res.persistent, res.roots);
  }

  // Diagnostic: how many operand reads the table-driven resolver
  // actually served this call (see CellReadResolver::served's own doc
  // comment for what does/doesn't count).
  if (detail::dump_enabled("SEQUANT_UT_BLOCK_DIAG"))
    detail::dump_resolver_served(resolver.served());

  return pre_results;
}

}  // namespace detail

///
/// \brief The ordered executor ("Executing the table", \c
/// doc/developer/batched_evaluation.rst).
/// Walks \c ordered.root.steps in sequence, building one
/// value per root-level \c BuildStep via \c detail::compute_cell (which reads
/// every operand through the cell table, so a value an earlier step already
/// produced is read from its cell rather than re-descended into -- see \c
/// compute_cell's doc comment) and one value per root-level \c ScopeBlock
/// (Contracted or External alike) via \c detail::run_ordered_contracted_block
/// (a realized batch loop, its own \c BuildStep's/nested child blocks
/// run per batch on a scratch cache, its \c AccumulateSum outputs summed
/// across batches; its \c AccumulateScatter outputs written into a
/// disjoint slice of a pre-sized destination each batch -- both kinds stored
/// at the level the block itself sits in on close, including a nest's own
/// pass-ordered sibling blocks (one per pass, latitude = pass), run in
/// schedule order like any other set of sibling steps), then combines the
/// forest roots' results into the final \c ResultPtr via the shared
/// root-combine loop \c combine_forest_roots (permute-to-\p layout +
/// cross-root \c add_inplace, with the Term/Permute/SumInplace trace
/// bookkeeping).
///
/// \param forest The forest whose per-root results are evaluated and summed.
/// \param ordered The \c OrderedSchedule (\c build_ordered_schedule) for
///        \p forest, built from \p rich / a \c LegalitySchedule over it.
/// \param rich The \c RichSchedule that produced \p ordered (\c
///        compute_dag_boulevard) -- used to resolve a \c BuildStep's
///        \c value_id back to a forest node via its \c ValueCell::hash and
///        \c build_value_node_map, and to resolve each forest root's own
///        \c value_id for the final combine.
/// \param layout The layout each root's result is permuted to before being
///        summed.
/// \param leaf_evaluator The leaf evaluator, as in \c sequant::evaluate.
/// \param cache The cache handle this run hangs its hooks off (backend
///        array-ops, the peak monitor, the persistent value store); the
///        table, not this cache, is where a value repeated across \c
///        BuildStep's operand needs is deduped.
/// \param target Per-index batch partition size (elements): the source of
///        each realized loop block's batch partition (\c
///        detail::run_ordered_contracted_block's \c mode_batches call).
/// \param make_scope_guard Backend scope-guard factory; unused here (no
///        backend screening relaxation is threaded into the loop-block walk),
///        threaded for interface symmetry with the forest-descent driver.
/// \param is_volatile node-level volatility predicate (empty means
///        "never volatile"), the lift of \c BatchPolicy::is_volatile_leaf
///        exactly as \c make_evaluator's own \c is_volatile_node lift
///        (eval.hpp) computes it -- threaded down through \c
///        detail::run_ordered_contracted_block's recursion but not consulted
///        here: classifying a home value volatile-vs-persistent via
///        \c subtree_any at the homing sites is left to the caller.
/// \param run_record Optional: when non-null, filled with this run's block
///        batch counts, per-value builds and footprints (see \c
///        detail::OrderedRunRecorder); its \c extents, \c batch_targets and
///        \c planner are left to the caller.
/// \param value_id_of Maps an engine value id (index into \p rich.cells) to
///        the record's value id (\c record_dag's); empty means decimal.
/// \return The summed, per-root-permuted result, as forest descent itself
///         would produce for the same (unbatched) \p forest.
///
template <Trace EvalTrace = Trace::Default, meta::can_evaluate_range Nodes,
          typename F, typename N, bool FHC,
          typename ScopeGuardFactory = ::sequant::make_no_scope_guard>
  requires meta::leaf_node_evaluator<std::ranges::range_value_t<Nodes>, F>
ResultPtr evaluate_ordered_schedule(
    Nodes const& forest, OrderedSchedule const& ordered,
    RichSchedule const& rich, auto const& layout, F const& leaf_evaluator,
    CacheManager<N, FHC>& cache,
    std::function<std::size_t(Index const&)> const& target,
    [[maybe_unused]] ScopeGuardFactory const& make_scope_guard = {},
    std::function<bool(std::ranges::range_value_t<Nodes> const&)> const&
        is_volatile = {},
    schedule::RunRecord* run_record = nullptr,
    std::function<std::string(std::size_t)> const& value_id_of = {}) {
  using node_t = std::ranges::range_value_t<Nodes>;

  // The schedule walk itself (plus the cell table
  // derivation and the run-completeness assert) is factored into
  // detail::run_ordered_schedule_pre_results, shared byte-for-byte with
  // evaluate_ordered_multiroot below -- see that function's own doc comment.
  // Nothing about the walk changes here; only what happens to its per-root
  // pre_results output differs (summed here, mapped there).
  container::svector<ResultPtr> pre_results =
      detail::run_ordered_schedule_pre_results<EvalTrace>(
          forest, ordered, rich, leaf_evaluator, cache, target,
          make_scope_guard, is_volatile, run_record, value_id_of);

  // Pointers, for the reason combine_forest_roots' own doc gives: pushing
  // nodes deep-copied every root's whole subtree. `forest` is this call's
  // parameter and outlives them.
  container::svector<node_t const*> roots;
  for (auto const& n : forest) roots.push_back(&n);

  // -------- Shared combine: permute each root to layout and sum. --------
  // combine_forest_roots (forest_combine.hpp) is shared with
  // evaluate_ordered_multiroot below, so both entry points emit the same
  // Term/Permute/SumInplace trace bookkeeping without a hand-synced second
  // copy.
  return combine_forest_roots<EvalTrace>(roots, pre_results, layout, cache);
}

///
/// \brief The multi-root
/// ordered entry point. Identical inputs to \c evaluate_ordered_schedule
/// (same \p roots/\p ordered/\p rich/\p leaf_evaluator/\p cache/\p target
/// contract -- \p ordered and \p rich must already have been built from the
/// same concatenated \p roots, e.g. via \c compute_dag_boulevard(roots, ...)
/// + \c build_ordered_schedule, exactly as any \c evaluate_ordered_schedule
/// caller already does for its own forest), except \p layout widens to \p
/// layouts, one entry per root: unlike a single summed
/// forest, independent roots need not share a layout (e.g. distinct CC
/// residual annotations R1 `{a;i}` vs R2 `{ab;ij}`). Returns a map instead
/// of a sum: each root's own (permuted to its own \p layouts entry, but not
/// cross-root-accumulated) result, aligned index-for-index with \p roots.
///
/// \details Runs the identical schedule walk \c evaluate_ordered_schedule
/// runs (via the same \c detail::run_ordered_schedule_pre_results this
/// function and \c evaluate_ordered_schedule both delegate to -- \c
/// the cell table derivation and the run-completeness assert
/// are unchanged, exercised over the combined schedule exactly as they
/// already are for a multi-summand forest), so a value shared across two
/// \e independent roots is built exactly once for the identical reason a
/// value shared across two summands of one root's own forest already is:
/// \c compute_dag_boulevard buckets by structural hash into one \c ValueCell
/// regardless of which root(s) reference it, and \c well_formed's static
/// single-producer invariant (plus this walk's own run-completeness assert)
/// guarantees the schedule realizes exactly one \c BuildStep for it. The
/// only change from \c evaluate_ordered_schedule is the tail: instead of one
/// forest-wide \c combine_forest_roots call (which sums every root into a
/// single \c ResultPtr), this calls \c combine_forest_roots once per root,
/// each with a singleton \c {roots[i]}/{pre_results[i]} pair -- reusing the
/// identical per-root Term/Permute trace bookkeeping \c combine_forest_roots
/// already emits for each root of a summed forest, but never reaching its
/// cross-root \c add_inplace (a singleton call never has a second root to
/// sum against), so no roots are summed together. For a single-root \p roots
/// input this reduces to a singleton \c combine_forest_roots call byte-
/// identical to what \c evaluate_ordered_schedule would run for that same
/// one-root forest -- the regression anchor: \c evaluate_ordered_multiroot(
/// {r}, ...) == { evaluate_ordered_schedule({r}, ...) }.
///
/// \param run_record, value_id_of As for \c evaluate_ordered_schedule.
/// \return One \c ResultPtr per element of \p roots, in \p roots' own order,
///         each permuted to its own \p layouts entry -- not summed together.
///
template <Trace EvalTrace = Trace::Default, meta::can_evaluate_range Nodes,
          typename F, typename N, bool FHC,
          typename ScopeGuardFactory = ::sequant::make_no_scope_guard>
  requires meta::leaf_node_evaluator<std::ranges::range_value_t<Nodes>, F>
[[nodiscard]] container::svector<ResultPtr> evaluate_ordered_multiroot(
    Nodes const& roots, OrderedSchedule const& ordered,
    RichSchedule const& rich, container::svector<std::string> const& layouts,
    F const& leaf_evaluator, CacheManager<N, FHC>& cache,
    std::function<std::size_t(Index const&)> const& target,
    [[maybe_unused]] ScopeGuardFactory const& make_scope_guard = {},
    std::function<bool(std::ranges::range_value_t<Nodes> const&)> const&
        is_volatile = {},
    schedule::RunRecord* run_record = nullptr,
    std::function<std::string(std::size_t)> const& value_id_of = {}) {
  using node_t = std::ranges::range_value_t<Nodes>;

  container::svector<ResultPtr> pre_results =
      detail::run_ordered_schedule_pre_results<EvalTrace>(
          roots, ordered, rich, leaf_evaluator, cache, target, make_scope_guard,
          is_volatile, run_record, value_id_of);

  // Pointers, same reason -- and here the copies were doubled: once into this
  // vector, once into the singleton passed to each combine below. `roots` is
  // this call's parameter and outlives them.
  container::svector<node_t const*> root_nodes;
  for (auto const& n : roots) root_nodes.push_back(&n);
  SEQUANT_ASSERT(pre_results.size() == root_nodes.size());
  SEQUANT_ASSERT(layouts.size() == root_nodes.size());

  // Per-root combine: reuses combine_forest_roots' Term/Permute bookkeeping
  // one root at a time (a singleton call never reaches its cross-root
  // add_inplace), so each root is permuted to its own layouts[i] exactly as
  // it would be as part of a summed forest, but no two roots are ever
  // accumulated together -- the map, not the sum.
  container::svector<ResultPtr> results(root_nodes.size());
  for (std::size_t i = 0; i != root_nodes.size(); ++i) {
    container::svector<node_t const*> one_root{root_nodes[i]};
    container::svector<ResultPtr> one_pre{std::move(pre_results[i])};
    results[i] =
        combine_forest_roots<EvalTrace>(one_root, one_pre, layouts[i], cache);
  }
  return results;
}

/// \brief Build a per-node trace-metadata provider from a \c RichSchedule.
///
/// \details Returns a callable, hash -> string, that annotates a value with its
/// schedule properties the running per-op annotation cannot see: the value's
/// home dag-scope and, for each of its use-sites, that use's dag-scope.
/// A dag-scope is the comma-joined \c IndexBasis::base_key() list of a mode
/// sequence (no trailing comma -- the same convention as \c log::scope_annot),
/// so the produced string is
///   `home={<home dag-scope>} uses=[{<use dag-scope>},{<use dag-scope>},...]`.
/// The map is built once from \c rich.cells (keyed by \c ValueCell::hash, which
/// equals a node's \c hash_value()), then captured by the returned lambda; an
/// unknown hash yields the empty string. Intended to be installed on
/// \c Logger::instance().eval.node_meta so \c log::slice_home_annot appends it.
inline std::function<std::string(std::size_t)> make_node_meta(
    RichSchedule const& rich) {
  std::unordered_map<std::size_t, std::string> map;
  map.reserve(rich.cells.size());
  for (auto const& cell : rich.cells) {
    std::string uses;
    for (auto const& occ : cell.occurrences) {
      if (!uses.empty()) uses += ",";
      uses += std::format(
          "{{{}}}",
          detail::dag_scope(occ.ectx | std::views::transform(
                                           [](auto const& e) -> auto const& {
                                             return e.first;
                                           })));
    }
    map.emplace(cell.hash,
                std::format("home={{{}}} uses=[{}]",
                            detail::dag_scope(cell.home_modes), uses));
  }
  return [map = std::move(map)](std::size_t hash) -> std::string {
    auto const it = map.find(hash);
    return it != map.end() ? it->second : std::string{};
  };
}

namespace detail {

/// Makes results the caller holds outside \p cache -- the roots \c
/// sequant::evaluate_each has finished and not yet returned -- count toward
/// the peak metering for as long as this object lives: it is the hierarchy's
/// external store (\c ExternalStore), ahead of the one it found installed,
/// which it restores on destruction.
///
/// A result is counted once, and only if nothing else counts it already:
/// not a scope cache (\c CacheManager::chain_holds), not the store found
/// installed, not an earlier entry of \p held.
///
/// \param cache the chain-root cache of the evaluation
/// \param held the results, in the order they were obtained; may grow while
///        this object lives
/// \param hashes the hash of the root each result belongs to, aligned with
///        \p held
template <typename N, bool FHC>
class HeldResults {
 public:
  HeldResults(CacheManager<N, FHC>& cache,
              container::svector<ResultPtr> const& held,
              container::svector<std::size_t> const& hashes)
      : cache_{cache}, prev_{cache.external_store()} {
    auto const each = [&cache, &held, &hashes, prev = prev_](auto const& emit) {
      for (std::size_t i = 0; i != held.size(); ++i) {
        ResultPtr const& v = held[i];
        if (!v || cache.chain_holds(v) ||
            (prev && prev->holds && prev->holds(v)))
          continue;
        if (std::find(held.begin(), held.begin() + i, v) != held.begin() + i)
          continue;
        emit(i < hashes.size() ? hashes[i] : std::size_t{0},
             v->size_in_bytes());
      }
    };
    store_.bytes = [each, prev = prev_]() -> std::size_t {
      std::size_t bytes = prev && prev->bytes ? prev->bytes() : 0;
      each([&bytes](std::size_t, std::size_t b) { bytes += b; });
      return bytes;
    };
    store_.for_each =
        [each, prev = prev_](
            std::function<void(std::size_t, std::size_t)> const& emit) {
          if (prev && prev->for_each) prev->for_each(emit);
          each(emit);
        };
    store_.holds = [&held, prev = prev_](ResultPtr const& value) {
      return (prev && prev->holds && prev->holds(value)) ||
             std::find(held.begin(), held.end(), value) != held.end();
    };
    cache_.set_external_store(&store_);
  }
  ~HeldResults() { cache_.set_external_store(prev_); }
  HeldResults(HeldResults const&) = delete;
  HeldResults& operator=(HeldResults const&) = delete;

 private:
  CacheManager<N, FHC>& cache_;
  ExternalStore const* prev_;
  ExternalStore store_;
};

/// Builds the ordered schedule of \p forest from its own placement, as \c
/// evaluate_ordered documents, and hands it to \p run as
/// `run(ordered, rich, is_volatile_node)`. The one place the summed and the
/// per-root ordered entries get their schedule from.
/// \return what \p run returns
template <meta::can_evaluate_range Nodes>
decltype(auto) with_ordered_schedule(
    Nodes const& forest, BatchPolicy const& policy,
    std::function<std::size_t(Index const&)> const& target,
    std::initializer_list<std::wstring> mode_order, auto&& run) {
  dryrun::SizeRegime const regime;
  dryrun::CostModel const cm{regime};
  RichSchedule const rich = compute_dag_boulevard(forest, cm, target);
  LegalitySchedule const legality = analyze_legality(rich, forest, policy);
  OrderedSchedule const ordered =
      build_ordered_schedule(rich, legality, policy, mode_order);

  // Node-level lift of policy.is_volatile_leaf, exactly as make_evaluator's
  // own is_volatile_node lift (eval.hpp) computes it. The ordered executor
  // consults it: it is the cell table's volatility predicate, and so decides
  // which cells are persistent (TableCell::persistent -- the frontier of the
  // invariant region) and what cache-halt may skip on a later evaluation.
  using node_t = std::ranges::range_value_t<Nodes>;
  auto is_volatile_node =
      [p = policy.is_volatile_leaf](node_t const& n) -> bool {
    if (!n.leaf() || !n->is_tensor()) return false;
    return p && p(n->as_tensor());
  };
  return run(ordered, rich, is_volatile_node);
}

}  // namespace detail

///
/// \brief The ordered arm of the \c sequant::evaluate(forest, policy, ...)
/// dispatch: builds the schedule \p forest's own placement implies and drives
/// \c evaluate_ordered_schedule with it.
///
/// \details Builds the \c RichSchedule (\c compute_dag_boulevard), the \c
/// LegalitySchedule (\c analyze_legality) and the \c OrderedSchedule (\c
/// build_ordered_schedule) from \p forest's own placement -- the \c
/// node_slice_mask() annotations a prior factorizer pass (e.g. \c optimize()
/// with a batched objective, or a test that stamps them directly) already
/// recorded on \p forest's nodes -- then runs the ordered executor with \p
/// policy.batch_target_size as the batch-partition source and \p
/// make_scope_guard forwarded verbatim. The throwaway \c
/// eval::dryrun::CostModel / \c SizeRegime built here are inert for \c
/// compute_dag_boulevard (its \c cm parameter is unused, kept only for
/// signature symmetry -- see its doc comment); they carry none of \p policy's
/// or the real backend's sizing information.
///
/// The runtime operand reads of the ordered executor are table-driven
/// (\c CellReadResolver, cell_registry.hpp), built inside \c
/// detail::run_ordered_schedule_pre_results from this same schedule's \c
/// compute_sliced_mode_assignment -- so they are correctly built and wired
/// regardless of caller; there is no separate runtime slice-inference seam.
///
/// \param mode_order Ranks the canonical chain order (outermost first; see
///        \c build_ordered_schedule). Empty (default) falls back to
///        alphabetical order per index type: chain order does not affect
///        numeric correctness (only which axis nests outer vs. inner -- a
///        performance, not correctness, concern), so the default is safe; a
///        caller that cares about nesting order (e.g. aux outer / occ inner,
///        for peak) passes it explicitly.
/// \param make_scope_guard Backend scope-guard factory, forwarded to
///        \c evaluate_ordered_schedule verbatim.
///
template <Trace EvalTrace = Trace::Default, meta::can_evaluate_range Nodes,
          typename F, typename N, bool FHC,
          typename ScopeGuardFactory = ::sequant::make_no_scope_guard>
  requires meta::leaf_node_evaluator<std::ranges::range_value_t<Nodes>, F>
ResultPtr evaluate_ordered(
    Nodes const& forest, BatchPolicy const& policy, auto const& layout,
    F const& leaf_evaluator, CacheManager<N, FHC>& cache,
    std::function<std::size_t(Index const&)> const& target,
    std::initializer_list<std::wstring> mode_order = {},
    ScopeGuardFactory make_scope_guard = {}) {
  return detail::with_ordered_schedule(
      forest, policy, target, mode_order,
      [&](OrderedSchedule const& ordered, RichSchedule const& rich,
          auto const& is_volatile_node) {
        return evaluate_ordered_schedule<EvalTrace>(
            forest, ordered, rich, layout, leaf_evaluator, cache, target,
            make_scope_guard, is_volatile_node);
      });
}

/// \brief As \c evaluate_ordered, but the roots of \p forest are not summed:
/// one result per root, each in its own canonical layout (\c
/// evaluate_ordered_multiroot). The roots still make one schedule, so a
/// value two of them share is built once.
///
/// \tparam Nodes a forward range: it is counted, then walked.
/// \return One \c ResultPtr per root of \p forest, in its order.
template <Trace EvalTrace = Trace::Default, meta::can_evaluate_range Nodes,
          typename F, typename N, bool FHC,
          typename ScopeGuardFactory = ::sequant::make_no_scope_guard>
  requires meta::leaf_node_evaluator<std::ranges::range_value_t<Nodes>, F> &&
           std::ranges::forward_range<Nodes const&>
container::svector<ResultPtr> evaluate_ordered_each(
    Nodes const& forest, BatchPolicy const& policy, F const& leaf_evaluator,
    CacheManager<N, FHC>& cache,
    std::function<std::size_t(Index const&)> const& target,
    std::initializer_list<std::wstring> mode_order = {},
    ScopeGuardFactory make_scope_guard = {}) {
  // an empty layout leaves a root as it was built
  container::svector<std::string> const layouts(std::ranges::distance(forest));
  return detail::with_ordered_schedule(
      forest, policy, target, mode_order,
      [&](OrderedSchedule const& ordered, RichSchedule const& rich,
          auto const& is_volatile_node) {
        return evaluate_ordered_multiroot<EvalTrace>(
            forest, ordered, rich, layouts, leaf_evaluator, cache, target,
            make_scope_guard, is_volatile_node);
      });
}

}  // namespace sequant::eval

namespace sequant {

///
/// \brief The batched-evaluation driver entry. Routes a whole-forest
/// evaluation to either the per-tree forest descent (\c
/// sequant::evaluate(Nodes const&, layout, leaf_evaluator, cache), eval.hpp
/// -- called unchanged) or the ordered executor (\c
/// eval::evaluate_ordered), selected by \p policy.scheduler.
///
/// \details \p policy.scheduler == BatchScheduler::forest_descent (the
/// default) is an unconditional forward to the existing \c
/// sequant::evaluate(Nodes const&, layout, leaf_evaluator, cache) overload --
/// no schedule is built, nothing else runs on this path. Because this is an
/// additive overload (distinguished by the extra \p policy argument), a caller
/// reaches this driver only by supplying a \c BatchPolicy explicitly; every
/// other call resolves to the policy-free overload.
///
/// \p policy.scheduler == BatchScheduler::ordered builds the schedule from
/// \p forest's own placement and drives the ordered executor -- see
/// \c eval::evaluate_ordered, to which \p mode_order and \p make_scope_guard
/// are forwarded verbatim.
///
/// \param mode_order Ranks the canonical loop-chain order (outermost first);
///        only consulted on the ordered arm. See \c eval::evaluate_ordered.
/// \param make_scope_guard Backend scope-guard factory; only consulted (and
///        only constructed) on the ordered arm.
///
template <Trace EvalTrace = Trace::Default, meta::can_evaluate_range Nodes,
          typename F, typename N, bool FHC,
          typename ScopeGuardFactory = make_no_scope_guard>
  requires meta::leaf_node_evaluator<std::ranges::range_value_t<Nodes>, F>
ResultPtr evaluate(Nodes const& forest, BatchPolicy const& policy,
                   auto const& layout, F const& leaf_evaluator,
                   CacheManager<N, FHC>& cache,
                   std::initializer_list<std::wstring> mode_order = {},
                   ScopeGuardFactory make_scope_guard = {}) {
  if (policy.scheduler != BatchScheduler::ordered)
    return evaluate<EvalTrace>(forest, layout, leaf_evaluator, cache);

  // An empty batch_target_size is guarded the same way make_evaluator(policy,
  // ...) guards it, rather than letting an empty std::function throw
  // std::bad_function_call out of compute_dag_boulevard /
  // evaluate_ordered_schedule. Note what the substitute means: a target of one
  // element, which axis_batches turns into one batch per tile -- maximal
  // slicing, not "no batching". It is unreachable in practice (the ordered arm
  // is only entered with a batching policy, and the DP opens no loop without a
  // finite peak_threshold, so there is no axis to partition), but it is not a
  // safe default: a caller reaching it with real batch axes would get the most
  // sliced schedule expressible, not the least.
  std::function<std::size_t(Index const&)> const target =
      policy.batch_target_size
          ? policy.batch_target_size
          : std::function<std::size_t(Index const&)>(
                [](Index const&) -> std::size_t { return 1; });

  return eval::evaluate_ordered<EvalTrace>(forest, policy, layout,
                                           leaf_evaluator, cache, target,
                                           mode_order, make_scope_guard);
}

///
/// \brief As \c evaluate(forest, policy, layout, ...), for a forest whose
/// roots are results in their own right (the residuals of different
/// equations, an energy) rather than the summands of one: the roots are not
/// summed, and each is returned as it was built.
///
/// \details The roots share \p cache either way. On the ordered arm they
/// also make one schedule (\c eval::evaluate_ordered_each); on the forest
/// descent each is evaluated in turn. Under an eval trace the results are
/// metered as the caller holds them: a finished root counts toward the
/// working set of every later one, and all of them at the end (\c
/// eval::detail::HeldResults), so \p cache must be the root of its chain.
///
/// \note Which multi-root entry to call:
/// - \c evaluate_each (this): the policy picks the scheduler and the
///   schedule is built here from the forest; results come back as built.
/// - \c eval::evaluate_ordered_multiroot: the ordered scheduler with a
///   schedule the caller built (and may reuse across evaluations), and a
///   layout per root.
/// - \c evaluate_multiroot (eval.hpp): the same, reached through the driver
///   a caller installed on the cache.
/// - \c evaluate(forest, policy, layout, ...): the roots are the summands of
///   one result, and are summed.
///
/// \tparam Nodes a forward range.
/// \return One \c ResultPtr per root of \p forest, in its order.
///
template <Trace EvalTrace = Trace::Default, meta::can_evaluate_range Nodes,
          typename F, typename N, bool FHC,
          typename ScopeGuardFactory = make_no_scope_guard>
  requires meta::leaf_node_evaluator<std::ranges::range_value_t<Nodes>, F> &&
           std::ranges::forward_range<Nodes const&>
container::svector<ResultPtr> evaluate_each(
    Nodes const& forest, BatchPolicy const& policy, F const& leaf_evaluator,
    CacheManager<N, FHC>& cache,
    std::initializer_list<std::wstring> mode_order = {},
    ScopeGuardFactory make_scope_guard = {}) {
  // What is returned is held by the caller, all of it at once: the metering
  // must see a finished root while the next is evaluated, and every root at
  // the end. The ordered walk holds its roots itself (in its cell registry)
  // until it returns; the forest descent hands them back one at a time.
  container::svector<ResultPtr> results;
  container::svector<std::size_t> hashes;
  auto const note_held = [&] {
    if constexpr (detail::trace(EvalTrace))
      (void)cache.note_working_set(log::working_set(cache, ResultPtr{}));
  };

  if (policy.scheduler != BatchScheduler::ordered) {
    std::optional<eval::detail::HeldResults<N, FHC>> held;
    if constexpr (detail::trace(EvalTrace))
      held.emplace(cache, results, hashes);
    for (auto const& root : forest) {
      ResultPtr r =
          evaluate<EvalTrace>(root, std::wstring{}, leaf_evaluator, cache);
      hashes.push_back(root->hash_value());
      results.push_back(std::move(r));
      note_held();
    }
    return results;
  }

  // one element per batch if the policy sizes none, as evaluate(forest,
  // policy, ...) has it
  std::function<std::size_t(Index const&)> const target =
      policy.batch_target_size
          ? policy.batch_target_size
          : std::function<std::size_t(Index const&)>(
                [](Index const&) -> std::size_t { return 1; });

  results = eval::evaluate_ordered_each<EvalTrace>(
      forest, policy, leaf_evaluator, cache, target, mode_order,
      make_scope_guard);
  if constexpr (detail::trace(EvalTrace)) {
    for (auto const& root : forest) hashes.push_back(root->hash_value());
    eval::detail::HeldResults<N, FHC> const held{cache, results, hashes};
    note_held();
  }
  return results;
}

}  // namespace sequant

#endif  // SEQUANT_EVAL_ORDERED_EXECUTOR_HPP
