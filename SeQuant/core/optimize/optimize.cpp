#include <SeQuant/core/binary_node.hpp>
#include <SeQuant/core/complex.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/eval/eval_expr.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/hash.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/index_basis_registry.hpp>
#include <SeQuant/core/optimize/cost_model.hpp>
#include <SeQuant/core/optimize/external_indices.hpp>
#include <SeQuant/core/optimize/factorize.hpp>
#include <SeQuant/core/optimize/fusion.hpp>
#include <SeQuant/core/optimize/global/detail.hpp>
#include <SeQuant/core/optimize/optimize.hpp>
#include <SeQuant/core/optimize/permutations.hpp>
#include <SeQuant/core/optimize/schedule_pin.hpp>
#include <SeQuant/core/optimize/single_term.hpp>
#include <SeQuant/core/optimize/sum.hpp>
#include <SeQuant/core/runtime.hpp>
#include <SeQuant/core/tensor_network.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/expr.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <SeQuant/core/utility/macros.hpp>

#include <range/v3/algorithm/all_of.hpp>
#include <range/v3/iterator/basic_iterator.hpp>
#include <range/v3/range/access.hpp>
#include <range/v3/range/conversion.hpp>
#include <range/v3/view/iota.hpp>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstddef>
#include <cstdlib>
#include <exception>
#include <functional>
#include <iostream>
#include <mutex>
#include <optional>
#include <random>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace sequant {

opt::FusionOptions opt::detail::fusion_options(OptimizeOptions const& opts) {
  return {.idx_to_extent = opts.idx_to_extent,
          .inner_pow = opts.inner_pow,
          .roofline = opts.roofline,
          .is_volatile_leaf = opts.batch_policy.is_volatile_leaf,
          .volatile_weight = opts.volatile_weight};
}

namespace {

index_to_extent_t default_idx_to_size() {
  return [](Index const& ix) { return ix.basis().extent(); };
}

/// Diagnostic (env SEQUANT_FACTORIZER_DEBUG): for the chosen factorization
/// \p result of a single term, log each intermediate's result footprint AS THE
/// COST MODEL SIZES IT (idx_to_extent + inner_pow), plus the peak (the value
/// the DenseSpaceTime objective minimizes), so one can see why the factorizer
/// accepted a given intermediate -- e.g. an under-sized multi-composite tensor.
/// Footprints in mega-elements; outer{...} lists each free outer index extent,
/// inner{Np:e,...} lists each CSV/PNO composite's proto-index count N and the
/// extent e the model assigns it.
void log_chosen_factorization(ExprPtr const& result,
                              OptimizeOptions const& opts) {
  if (!opts.idx_to_extent || !result) return;
  auto describe = [&](ExprPtr const& e) -> std::pair<double, std::string> {
    auto g = get_unique_indices(e);
    std::vector<Index> all;
    all.insert(all.end(), g.bra.begin(), g.bra.end());
    all.insert(all.end(), g.ket.begin(), g.ket.end());
    all.insert(all.end(), g.aux.begin(), g.aux.end());
    auto const tot = tot_indices(all);
    double const fp = opt::detail::inner_aware_volume(tot, opts.idx_to_extent,
                                                      opts.inner_pow);
    std::string s = "outer{";
    for (auto const& o : tot.outer)
      s += std::to_string(opts.idx_to_extent(o)) + ",";
    s += "} inner{";
    // a composite has no integer extent (see has_index_extent): report the
    // per-member inner_pow factor the model actually used (k=1), if any
    for (auto const& i : tot.inner)
      s += std::to_string(i.proto_indices().size()) + "p:" +
           (opts.inner_pow ? std::to_string(opts.inner_pow(i, 1)) : "?") + ",";
    s += "}";
    return {fp, std::move(s)};
  };
  double peak = 0.;
  std::string peak_s;
  std::function<void(ExprPtr const&)> rec = [&](ExprPtr const& e) {
    if (!e->is<Product>()) return;
    auto const desc = describe(e);
    std::clog << "[FACTORIZE-NODE] fp=" << desc.first / 1e6 << "Me "
              << desc.second << "\n";
    if (desc.first > peak) {
      peak = desc.first;
      peak_s = desc.second;
    }
    for (auto const& f : e->as<Product>().factors()) rec(f);
  };
  std::clog << "[FACTORIZE] -------- chosen tree --------\n";
  rec(result);
  std::clog << "[FACTORIZE] PEAK fp=" << peak / 1e6 << "Me " << peak_s << "\n";
  std::clog.flush();
}

/// The single-term DP on \p prod (Tensor and scalar factors only). The
/// batched objectives fill \p out_axes (one entry per contraction node,
/// left-first post-order) when it is non-null; the others never see it.
ExprPtr single_term_dp(Product const& prod, OptimizeOptions const& opts,
                       container::vector<NodeBatchAnnotation>* out_axes,
                       IndexSet const* externals) {
  bool const subnet_cse = opts.CSE.subnet;
  // Build the cost knobs field-by-field from OptimizeOptions / its BatchPolicy.
  // Batching config (both role predicates, batch_target_size, inner_pow,
  // batch_persistent_only) travels on CostParams.
  CostParams const cost = cost_params(opts);
  if (opts.objective_function == ObjectiveFunction::DenseFLOPs)
    return opt::single_term_opt<ObjectiveFunction::DenseFLOPs>(
        prod, opts.idx_to_extent, subnet_cse, cost, nullptr, nullptr,
        externals);
  if (opts.objective_function == ObjectiveFunction::DenseSize)
    return opt::single_term_opt<ObjectiveFunction::DenseSize>(
        prod, opts.idx_to_extent, subnet_cse, cost, nullptr, nullptr,
        externals);
  if (opts.objective_function == ObjectiveFunction::DenseSpaceTime)
    return opt::single_term_opt<ObjectiveFunction::DenseSpaceTime>(
        prod, opts.idx_to_extent, subnet_cse, cost, nullptr, nullptr,
        externals);
  if (opts.objective_function == ObjectiveFunction::DenseTimeSpace)
    return opt::single_term_opt<ObjectiveFunction::DenseTimeSpace>(
        prod, opts.idx_to_extent, subnet_cse, cost, nullptr, nullptr,
        externals);
  if (opts.objective_function == ObjectiveFunction::DenseSpaceTimeBatched)
    return opt::single_term_opt<ObjectiveFunction::DenseSpaceTimeBatched>(
        prod, opts.idx_to_extent, subnet_cse, cost, out_axes, nullptr,
        externals);
  SEQUANT_ASSERT(opts.objective_function ==
                 ObjectiveFunction::DenseTimeSpaceBatched);
  return opt::single_term_opt<ObjectiveFunction::DenseTimeSpaceBatched>(
      prod, opts.idx_to_extent, subnet_cse, cost, out_axes, nullptr, externals);
}

/// Stores \p node_axes under \p optimized in opts.term_batch_axes (non-null).
void store_term_axes(OptimizeOptions const& opts, Expr const* optimized,
                     container::vector<NodeBatchAnnotation> node_axes) {
  // optimize_impl optimizes a Sum's summands with sequant::for_each
  // (std::execution::par_unseq), so opt_pure_product runs concurrently across
  // summands -- and this insert into the shared term_batch_axes map is not
  // thread-safe (std::unordered_map: concurrent inserts race even on distinct
  // keys -- a rehash tears the structure). Serialize just the insert; the
  // heavy DP stays parallel. Without this the map is corrupted and the
  // downstream whole-Sum re-key reads a wrong-sized node_batch_axes, tripping
  // binarize's node_counter == size assertion (a nondeterministic, thread-
  // count-dependent SIGABRT, absent under a sequential par_unseq fallback
  // such as libc++).
  static std::mutex term_batch_axes_mutex;
  std::lock_guard<std::mutex> lock(term_batch_axes_mutex);
  (*opts.term_batch_axes)[optimized] = std::move(node_axes);
}

[[noreturn]] void throw_not_pinnable(std::string const& key) {
  throw Exception("schedule pin: term " + key +
                  ": only tensor products can be pinned");
}

/// A term (Product, Tensor, TensorPower or Constant) under schedule pinning or
/// recording (opts.pinned or opts.recording set): works on
/// canonical_term(term), keyed by term_key. Pinned: the term is rebuilt from
/// its record (the DP never runs); a miss leaves the canonical term unoptimized
/// and is reported by PinSession::finish. Otherwise the DP runs on the
/// canonical term, so the recorded labels are the output's labels. Recording
/// adds record_term of the result.
ExprPtr opt_scheduled_term(ExprPtr const& term, OptimizeOptions const& opts,
                           IndexSet const* externals) {
  auto canon = opt::schedule::canonical_term(term, externals);
  auto key = opt::schedule::term_key(canon);
  bool pure = opt::is_tensor_factor(*canon) || canon->is<Constant>();
  if (canon->is<Product>()) {
    pure = true;
    for (auto const& f : canon->as<Product>().factors())
      pure = pure && opt::is_tensor_factor(*f);
  }
  if (!pure) {
    // not a tensor product (a Variable here; a mixed Product never reaches
    // this function): a pin cannot rebuild it, a recording lists it as such
    if (opts.pinned) throw_not_pinnable(key);
    opts.recording->add(canon.get(),
                        opt::schedule::record_unpinnable_term(canon));
    return canon;
  }

  container::vector<NodeBatchAnnotation> node_axes;
  ExprPtr result;
  if (opts.pinned) {
    auto const* rec = opts.pinned->take(key);
    if (!rec) {
      opts.pinned->bind(canon.get(), std::move(key));
      return canon;
    }
    auto pinned = opt::schedule::rebuild_pinned_term(*rec, canon);
    result = std::move(pinned.expr);
    node_axes = std::move(pinned.nodes);
    opts.pinned->bind(result.get(), key);
  } else if (canon->is<Product>()) {
    result = single_term_dp(canon->as<Product>(), opts, &node_axes, externals);
  } else {
    result = canon;
  }
  if (opts.recording)
    opts.recording->add(result.get(),
                        opt::schedule::record_term(canon, result, node_axes));
  if (opts.term_batch_axes)
    store_term_axes(opts, result.get(), std::move(node_axes));
  if (std::getenv("SEQUANT_FACTORIZER_DEBUG"))
    log_chosen_factorization(result, opts);
  return result;
}

/// Optimize a Product that contains only tensor (opt::is_tensor_factor) and
/// scalar factors.
ExprPtr opt_pure_product(Product const& prod, OptimizeOptions const& opts,
                         IndexSet const* externals) {
  if (opts.pinned || opts.recording)
    return opt_scheduled_term(ex<Product>(prod), opts, externals);
  // Filled by either batched objective when term_batch_axes is set; every
  // other objective leaves it empty, so the term_batch_axes insertion below is
  // then a no-op-shaped empty-vector entry (harmless: the binarizer only
  // consumes entries for summands a batched objective annotated).
  container::vector<NodeBatchAnnotation> node_axes;
  ExprPtr result = single_term_dp(
      prod, opts, opts.term_batch_axes ? &node_axes : nullptr, externals);
  if (opts.term_batch_axes)
    store_term_axes(opts, result.get(), std::move(node_axes));
  if (std::getenv("SEQUANT_FACTORIZER_DEBUG"))
    log_chosen_factorization(result, opts);
  return result;
}

/// Deliberately non-identifier label prefix used to stand in for non-tensor,
/// non-scalar factors during single-term optimization. Chosen so that no
/// user-defined tensor label can collide with it.
inline constexpr std::wstring_view placeholder_label_prefix = L"@__opt_";

/// Optimize a Product that contains some non-tensor (opt::is_tensor_factor),
/// non-scalar factors by substituting placeholder tensors with target indices,
/// optimizing the resulting tensor-only product, then swapping the originals
/// back in.
ExprPtr opt_mixed_product(Product const& prod, OptimizeOptions const& opts,
                          IndexSet const* externals) {
  // a pin cannot rebuild a mixed product; a recording lists it as not
  // pinnable and optimizes it as usual, with the placeholder product below
  // kept out of the record (it is not a term of the root)
  if (opts.pinned)
    throw_not_pinnable(opt::schedule::term_key(
        opt::schedule::canonical_term(ex<Product>(prod), externals)));
  OptimizeOptions inner = opts;
  inner.recording = nullptr;
  container::svector<ExprPtr> non_tensors(prod.size());
  container::svector<ExprPtr> new_factors;
  new_factors.reserve(prod.size());

  for (std::size_t i = 0; i < prod.size(); ++i) {
    auto&& f = prod.factor(i);
    if (opt::is_tensor_factor(*f) || f->is_scalar()) {
      new_factors.emplace_back(f);
    } else {
      non_tensors[i] = f;
      IndexSet rest;
      if (externals)
        for (std::size_t j = 0; j < prod.size(); ++j)
          if (j != i) rest.merge(opt::exposed_atoms(prod.factor(j)));
      new_factors.emplace_back(opt::placeholder_tensor(
          std::wstring(placeholder_label_prefix) + std::to_wstring(i), f, rest,
          externals));
    }
  }

  auto result = opt_pure_product(
      Product{prod.scalar(), new_factors, Product::Flatten::No}, inner,
      externals);

  auto replacer = [&non_tensors](ExprPtr& out) {
    if (!out->is<Tensor>()) return;
    auto label = out->as<Tensor>().label();
    if (!label.starts_with(placeholder_label_prefix)) return;

    // The placeholder prefix is internal; anything carrying it must have been
    // emitted by this function, with a pure-decimal suffix indexing
    // non_tensors. Any deviation is a programming error.
    auto suffix_view = label.substr(placeholder_label_prefix.size());
    SEQUANT_ASSERT(!suffix_view.empty());
    std::size_t suffix = 0;
    for (wchar_t c : suffix_view) {
      SEQUANT_ASSERT(c >= L'0' && c <= L'9');
      suffix = suffix * 10 + static_cast<std::size_t>(c - L'0');
    }
    SEQUANT_ASSERT(suffix < non_tensors.size() && non_tensors[suffix]);
    out = non_tensors[suffix].clone();
  };

  result->visit(replacer, /* atoms_only = */ true);
  if (opts.recording)
    opts.recording->add(result.get(), opt::schedule::record_unpinnable_term(
                                          opt::schedule::canonical_term(
                                              ex<Product>(prod), externals)));
  return result;
}

/// Under schedule pinning, the optimized summands \p smands of a whole root
/// Sum permuted into the document order of \p session. Call after
/// PinSession::finish succeeded: every summand then has a key bound to it and
/// the keys' document positions are a permutation.
Sum::summands_type in_document_order(Sum::summands_type smands,
                                     opt::schedule::PinSession const& session) {
  Sum::summands_type result(smands.size());
  for (auto& s : smands) {
    auto const key = session.key_of(s.get());
    SEQUANT_ASSERT(key);
    auto const pos = session.document_position(*key);
    SEQUANT_ASSERT(pos && *pos < result.size() && !result[*pos]);
    result[*pos] = std::move(s);
  }
  return result;
}

/// Under schedule recording, tells \p session that opt::reorder replaced the
/// summands of \p before (in the flattened cluster \p order) by the summands
/// of \p after (clones, in the same order).
void relocate_records(
    opt::schedule::RecordSession& session, Sum const& before,
    container::vector<container::vector<std::size_t>> const& order,
    Sum const& after) {
  std::vector<std::pair<Expr const*, Expr const*>> moves;
  std::size_t k = 0;
  for (auto const& clstr : order)
    for (auto p : clstr) {
      if (k >= after.size())
        throw Exception(
            "schedule record: reorder emitted fewer summands than it was "
            "given");
      moves.emplace_back(before.summand(p).get(), after.summand(k++).get());
    }
  if (k != after.size())
    throw Exception(
        "schedule record: reorder emitted more summands than it was given");
  session.relocate(moves);
}

}  // namespace

std::pair<ExprPtr, container::vector<container::vector<std::size_t>>>
opt::detail::reorder_summands(Sum const& sum, IndexSet const* externals) {
  // Binarize once per summand and hand the nodes to reorder() so they aren't
  // re-built inside clusters()
  container::vector<FullBinaryNode<EvalExpr>> nodes;
  nodes.reserve(sum.size());
  if (externals) {
    for (auto const& s : sum.summands()) {
      std::size_t node_counter = 0;
      nodes.push_back(
          impl::binarize(s, *externals, BinarizationOptions{}, node_counter));
    }
  } else {
    // per-summand binarize for ordering only; positional head doesn't escape.
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    for (auto const& s : sum.summands()) nodes.push_back(binarize(s));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  }
  // Same (sum, nodes) opt::reorder consumes, so the flattened cluster order
  // equals the final summand order the reordered Sum emits.
  auto order = opt::clusters(sum, nodes);
  return {ex<Sum>(opt::reorder(sum, nodes)), std::move(order)};
}

namespace {

/// Recursive workhorse. \p parallel_outer controls whether the (single)
/// outermost Sum's summands are processed in parallel; nested recursive
/// calls always run sequentially to avoid `sequant::for_each` oversubscription.
ExprPtr optimize_impl(ExprPtr const& expr, OptimizeOptions const& opts,
                      bool reorder, bool parallel_outer,
                      IndexSet const* externals) {
  bool const scheduled = opts.pinned || opts.recording;
  // under pinning or recording, a lone Tensor or Constant is a term too
  if (scheduled && !expr->is<Product>() && !expr->is<Sum>())
    return opt_scheduled_term(expr, opts, externals);

  if (expr->is<Product>()) {
    auto const& prod = expr->as<Product>();
    bool pure = ranges::all_of(prod, [](auto&& x) {
      return opt::is_tensor_factor(*x) || x->is_scalar();
    });
    return pure ? opt_pure_product(prod, opts, externals)
                : opt_mixed_product(prod, opts, externals);
  }

  if (expr->is<Sum>()) {
    auto const& in_sum = expr->as<Sum>();
    if (scheduled)
      for (auto const& s : in_sum.summands())
        if (s->is<Sum>())
          throw Exception(
              "schedule pin: a summand of the root is a Sum; flatten the root "
              "so that every summand is a term");
    Sum::summands_type new_smands(in_sum.size());

    // Terms no schedule of which fits the peak budget (term, its smallest
    // modeled peak in bytes): collected over the whole sum and reported once,
    // so the caller learns the smallest budget every term fits rather than
    // meeting the terms one at a time.
    std::mutex infeasible_mutex;
    container::vector<std::pair<std::size_t, double>> infeasible;
    double infeasible_budget = 0;
    auto do_term = [&](std::size_t i) {
      try {
        new_smands[i] = optimize_impl(in_sum.summand(i), opts,
                                      /*reorder=*/false,
                                      /*parallel_outer=*/false, externals);
      } catch (PeakBudgetInfeasible const& e) {
        std::scoped_lock lock{infeasible_mutex};
        infeasible.emplace_back(i, e.min_peak_bytes);
        infeasible_budget = e.budget_bytes;
      }
    };

    // Thread-safety of the parallel branch rests on two invariants; do NOT
    // break them without re-auditing:
    //   1. Each task writes a distinct, pre-allocated new_smands[i] slot, and
    //      the work below (single_term_opt ->
    //      TensorNetwork::canonicalize_slots) operates on per-task *clones* of
    //      the input tensors. The lazily populated `mutable` caches on
    //      Expr/Index (hash_value_, label_, ...) are unsynchronized, so
    //      concurrent work must never read/write them on a shared (non-cloned)
    //      node. Index comparison touches only immutable members, so building
    //      index sets over shared indices is safe.
    //   2. The binarize() pass below DOES read Index::label() (a lazy cache
    //      write) on the optimized summands, so it is run *sequentially, after*
    //      for_each() has joined -- never inside do_term().
    // The default Context (including its cardinal tensor labels) must also be
    // configured before entering here (their writes are unsynchronized unless
    // SEQUANT_CONTEXT_MANIPULATION_THREADSAFE); optimize() only reads them.
    if (parallel_outer && in_sum.size() > 1) {
      auto indices = ranges::views::iota(std::size_t{0}, in_sum.size());
      sequant::for_each(indices, do_term);
    } else {
      for (std::size_t i = 0; i < in_sum.size(); ++i) do_term(i);
    }
    if (!infeasible.empty()) {
      std::sort(infeasible.begin(), infeasible.end());
      double need = 0;
      std::string list;
      for (auto const& [i, bytes] : infeasible) {
        need = std::max(need, bytes);
        list += (list.empty() ? "" : ", ") + std::to_string(i) + " (" +
                std::to_string(bytes) + ")";
      }
      throw PeakBudgetInfeasible(
          std::to_string(infeasible.size()) + " of " +
              std::to_string(in_sum.size()) +
              " terms have no schedule that fits the peak memory budget of " +
              std::to_string(infeasible_budget) +
              " bytes; the smallest budget all of them fit is " +
              std::to_string(need) +
              " bytes. Terms (smallest modeled peak, bytes): " + list +
              ". Raise the budget, make more index spaces batchable, or "
              "unset BatchPolicy::infeasible_is_error to schedule them over "
              "budget.",
          infeasible_budget, need);
    }

    // Pinned whole Sum (scheduled implies no nested Sum, so this is the root):
    // strictness first, then the document order instead of reorder.
    if (opts.pinned) {
      opts.pinned->finish();
      new_smands = in_document_order(std::move(new_smands), *opts.pinned);
      reorder = false;
    }

    Sum new_sum(std::move(new_smands), Sum::move_only_tag{});

    // Re-key the per-summand batch annotations onto the final reassembled Sum.
    // opt_pure_product keyed each summand's node_batch_axes (one entry per
    // contraction node, left-first post-order) by that optimized summand's
    // Product pointer. But the caller binarizes the whole reassembled Sum in
    // one call and looks the annotation up by the final Sum pointer -- and
    // under reorder, opt::reorder's clone-on-append (Sum::append clones) gives
    // the final summands new pointers while new_sum (which still holds the
    // keyed pointers) is destroyed on return. So gather the per-summand vectors
    // in the final summand order into one whole-tree vector -- binarize walks
    // the Sum-tree in that same order, one entry per contraction node, so the
    // flat node_batch_axes stays aligned with its node counter -- and store it
    // under the final Sum pointer, dropping the now-unreachable per-summand
    // entries. Without this, every batch annotation is silently lost and
    // over-budget intermediates materialize whole. `keyed` is the Sum holding
    // the keyed pointers (new_sum, or on the no-reorder path the final Sum it
    // was moved into); `order` is a list of clusters, each a list of positions
    // into `keyed`, flattened in emission order (identity for the no-reorder
    // path); it must match how the final Sum orders its summands.
    auto rekey_onto =
        [&](ExprPtr const& result, Sum const& keyed,
            container::vector<container::vector<std::size_t>> const& order) {
          if (!opts.term_batch_axes) return;
          container::vector<NodeBatchAnnotation> combined;
          for (auto const& clstr : order)
            for (auto p : clstr) {
              auto it = opts.term_batch_axes->find(keyed.summand(p).get());
              if (it == opts.term_batch_axes->end()) continue;
              combined.insert(combined.end(),
                              std::make_move_iterator(it->second.begin()),
                              std::make_move_iterator(it->second.end()));
              opts.term_batch_axes->erase(it);
            }
          (*opts.term_batch_axes)[result.get()] = std::move(combined);
        };

    if (!reorder) {
      container::vector<container::vector<std::size_t>> identity;
      identity.reserve(new_sum.size());
      for (std::size_t i = 0; i < new_sum.size(); ++i) identity.push_back({i});
      auto result = ex<Sum>(std::move(new_sum));
      // new_sum is moved from; the moved summands keep their pointers
      rekey_onto(result, result->as<Sum>(), identity);
      return result;
    }

    // NOTE: this runs sequentially by design -- see invariant (2) above.
    auto const [result, order] =
        opt::detail::reorder_summands(new_sum, externals);
    if (opts.recording)
      relocate_records(*opts.recording, new_sum, order, result->as<Sum>());
    rekey_onto(result, new_sum, order);
    return result;
  }

  return expr->clone();
}

}  // namespace

namespace {

/// Removes the (anti)symmetrizer that \p expr is multiplied with as a whole,
/// i.e. as a factor of it or of every one of its summands. \returns it, or null
ExprPtr pop_overall_symmetrizer(ExprPtr& expr) {
  const auto factor_of = [](const ExprPtr& e) -> ExprPtr {
    if (e->is<Product>())
      for (const ExprPtr& f : e->as<Product>().factors())
        if (opt::detail::is_symmetrization_operator(f)) return f;
    return {};
  };
  ExprPtr op;
  if (expr->is<Sum>()) {
    for (const ExprPtr& summand : expr->as<Sum>().summands()) {
      const ExprPtr mine = factor_of(summand);
      if (!mine || (op && *mine != *op)) return {};
      op = mine;
    }
  } else
    op = factor_of(expr);
  if (!op) return {};
  return pop_symmetrizer(expr).value();
}

/// Puts the summands of every sum in \p expr into a random order
void shuffle_summands(ExprPtr& expr, std::mt19937_64& rng) {
  if (expr->is<Sum>()) {
    std::vector<ExprPtr> summands(expr->as<Sum>().summands().begin(),
                                  expr->as<Sum>().summands().end());
    for (ExprPtr& summand : summands) shuffle_summands(summand, rng);
    // std::shuffle differs between standard libraries
    for (std::size_t i = summands.size(); i > 1; --i)
      std::swap(summands[i - 1], summands[rng() % i]);
    expr = ex<Sum>(summands.begin(), summands.end());
  } else if (expr->is<Product>()) {
    const auto& product = expr->as<Product>();
    std::vector<ExprPtr> factors(product.factors().begin(),
                                 product.factors().end());
    for (ExprPtr& factor : factors) shuffle_summands(factor, rng);
    expr = ex<Product>(product.scalar(), factors.begin(), factors.end(),
                       Product::Flatten::No);
  }
}

/// The joint optimization of \p roots, with the restarts that \p opts ask for
opt::GlobalOptimizationReport search_jointly(
    std::vector<ExprPtr>& roots, OptimizeOptions const& opts,
    std::vector<IndexSet> const& externals,
    std::vector<ExprPtr> const& symmetrizers) {
  const opt::Restarts restarts = opts.global->restarts;
  if (restarts.count == 0)
    return opt::detail::global::optimize_jointly(roots, opts, externals,
                                                 symmetrizers);

  struct Run {
    std::vector<ExprPtr> roots, symmetrizers;
    OptimizeOptions opts;
    opt::GlobalOptimizationReport report;
  };
  std::mutex progress_mutex;
  std::optional<sequant::intmax_t> best_cost;
  std::size_t finished = 0;
  const auto start = std::chrono::steady_clock::now();
  // everything that runs share is copied here, before they start: expressions
  // fill their caches when read
  std::vector<Run> runs(restarts.count + 1);
  for (std::size_t k = 0; k < runs.size(); ++k) {
    Run& run = runs[k];
    run.opts = opts;
    for (const ExprPtr& root : roots) run.roots.push_back(root->clone());
    for (const ExprPtr& s : symmetrizers)
      run.symmetrizers.push_back(s ? s->clone() : nullptr);
    if (k > 0) {
      std::seed_seq sequence{restarts.seed, restarts.seed >> 32,
                             std::uint64_t{k}};
      std::mt19937_64 rng(sequence);
      for (ExprPtr& root : run.roots) shuffle_summands(root, rng);
      const std::uint64_t seed = rng();
      if (auto* genetic = std::get_if<opt::Genetic>(&run.opts.global->method))
        genetic->seed = seed;
      if (auto* annealing =
              std::get_if<opt::Annealing>(&run.opts.global->acceptance))
        annealing->seed = seed;
    }
    if (const auto& report = opts.global->progress.report)
      run.opts.global->progress.report =
          [&progress_mutex, &best_cost, &finished, &report, &runs, start,
           k](const opt::GlobalOptimizationProgress& progress) {
            std::scoped_lock lock(progress_mutex);
            // done is the whole optimization, hence the last run to finish
            if (progress.stage ==
                    opt::GlobalOptimizationProgress::Stage::Done &&
                ++finished < runs.size())
              return;
            opt::GlobalOptimizationProgress of_run = progress;
            of_run.run = k;
            of_run.seconds = std::chrono::duration<double>(
                                 std::chrono::steady_clock::now() - start)
                                 .count();
            if (of_run.cost && (!best_cost || *of_run.cost < *best_cost))
              best_cost = of_run.cost;
            of_run.cost = best_cost;
            report(of_run);
          };
  }

  // a failure stops the runs that have not started
  std::atomic<std::size_t> next{0};
  std::atomic<bool> failed{false};
  std::vector<std::exception_ptr> errors(runs.size());
  const std::size_t threads = std::min(
      runs.size(), restarts.threads > 0
                       ? restarts.threads
                       : static_cast<std::size_t>(sequant::num_threads()));
  // threads of their own, as sequant::for_each is serial without a parallel
  // standard library
  sequant::parallel_do(
      [&](int) {
        for (std::size_t k = next++; k < runs.size() && !failed; k = next++) {
          Run& run = runs[k];
          try {
            run.report = opt::detail::global::optimize_jointly(
                run.roots, run.opts, externals, run.symmetrizers);
          } catch (...) {
            errors[k] = std::current_exception();
            failed = true;
          }
        }
      },
      static_cast<int>(threads));
  for (const std::exception_ptr& error : errors)
    if (error) std::rethrow_exception(error);

  // the first of the cheapest, whichever finished first
  std::size_t best = 0;
  std::vector<sequant::intmax_t> costs;
  for (std::size_t k = 0; k < runs.size(); ++k) {
    costs.push_back(runs[k].report.cost_global);
    if (costs[k] < costs[best]) best = k;
  }
  roots = std::move(runs[best].roots);
  opt::GlobalOptimizationReport report = std::move(runs[best].report);
  report.seed = runs.front().report.seed;
  report.restart_costs = std::move(costs);
  report.best_restart = best;
  return report;
}

/// Replaces every one of \p roots by its optimized version, all of them
/// optimized jointly (opts.global must be set). \p externals are those of the
/// \p roots.
opt::GlobalOptimizationReport optimize_jointly(
    std::vector<ExprPtr>& roots, OptimizeOptions const& opts,
    std::vector<IndexSet> const& externals) {
  // the output must not share nodes with the input
  for (ExprPtr& root : roots) root = root->clone();
  // kept apart: they are not contractions, and the images of the summands
  // under them can be fused too
  std::vector<ExprPtr> symmetrizers(roots.size());
  std::vector<Product::scalar_type> prefactors(roots.size(), 1);
  for (std::size_t i = 0; i < roots.size(); ++i) {
    ExprPtr& root = roots[i];
    symmetrizers[i] = pop_overall_symmetrizer(root);
    // the sum must be the root for its summands to be those of the result
    if (symmetrizers[i] && root->is<Product>() &&
        root->as<Product>().factors().size() == 1 &&
        root->as<Product>().factor(0)->is<Sum>()) {
      prefactors[i] = root->as<Product>().scalar();
      root = root->as<Product>().factor(0);
    }
  }
  auto report = search_jointly(roots, opts, externals, symmetrizers);
  if (opts.reorder == ReorderSum::Reorder)
    for (std::size_t i = 0; i < roots.size(); ++i)
      if (roots[i]->is<Sum>())
        roots[i] =
            opt::detail::reorder_summands(roots[i]->as<Sum>(), &externals[i])
                .first;
  for (std::size_t i = 0; i < roots.size(); ++i)
    if (symmetrizers[i]) {
      const ExprPtrList factors{symmetrizers[i], roots[i]};
      roots[i] = ex<Product>(prefactors[i], factors.begin(), factors.end(),
                             Product::Flatten::No);
    }
  return report;
}

/// \returns the indices and protoindices that \p expr leaves open
IndexSet inferred_atoms(ExprPtr const& expr) {
  IndexSet result = opt::exposed_atoms(expr);
  // those of an (anti)symmetrizer occur in it and in what it multiplies
  for (auto const& group : external_indices(expr))
    for (SlottedIndex const& slot : group) {
      result.insert(slot.index());
      for (Index const& proto : slot.index().proto_indices())
        result.insert(proto);
    }
  return result;
}

/// Optimizes \p expr (opts.idx_to_extent must be set); \p externals are its
/// external indices, or null if they are to be inferred
OptimizeResult optimize_root(ExprPtr const& expr, OptimizeOptions const& opts,
                             IndexSet const* externals) {
  if (opts.global) {
    std::vector<ExprPtr> roots{expr};
    std::vector<IndexSet> ext{externals ? *externals : inferred_atoms(expr)};
    auto report = optimize_jointly(roots, opts, ext);
    return {std::move(roots.front()), std::move(report)};
  }
  if (opts.fuse && (opts.term_batch_axes || opts.pinned || opts.recording))
    throw Exception(
        "optimize: fusion does not support term_batch_axes, pinned or "
        "recording");
  ExprPtr result =
      optimize_impl(expr, opts, opts.reorder == ReorderSum::Reorder,
                    /*parallel_outer=*/true, externals);
  if (opts.fuse) {
    const opt::FusionOptions options = opt::detail::fusion_options(opts);
    result = externals
                 ? opt::detail::fuse_with_externals(result, *externals, options)
                 : opt::fuse(result, options);
  }
  return {std::move(result)};
}

}  // namespace

ExprPtr optimize(ExprPtr const& expr, OptimizeOptions opts) {
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  return optimize_result(expr, std::move(opts)).expr;
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
}

OptimizeResult optimize_result(ExprPtr const& expr, OptimizeOptions opts) {
  if (!opts.idx_to_extent) opts.idx_to_extent = default_idx_to_size();
  return optimize_root(expr, opts, nullptr);
}

OptimizeResult optimize_result(ResultExpr const& expr, OptimizeOptions opts) {
  if (!opts.idx_to_extent) opts.idx_to_extent = default_idx_to_size();
  auto const externals = opt::head_indices(expr);
  return optimize_root(expr.expression(), opts, &externals);
}

OptimizeResults optimize_result(std::vector<ResultExpr> exprs,
                                OptimizeOptions opts) {
  OptimizeResults result{std::move(exprs)};
  if (!opts.idx_to_extent) opts.idx_to_extent = default_idx_to_size();
  if (!opts.global) {
    // every Sum finishes the session, which is single-use
    if (opts.pinned && result.results.size() > 1 &&
        ranges::any_of(result.results, [](ResultExpr const& expr) {
          return expr.expression()->is<Sum>();
        }))
      throw Exception(
          "optimize: a pin session covers one Sum; optimize the expressions "
          "one at a time, each with its own session");
    for (ResultExpr& expr : result.results)
      expr.expression() = optimize_result(expr, opts).expr;
    return result;
  }
  const auto jointly = [](std::vector<ResultExpr>& results,
                          const OptimizeOptions& opts) {
    std::vector<ExprPtr> roots;
    std::vector<IndexSet> externals;
    roots.reserve(results.size());
    externals.reserve(results.size());
    for (ResultExpr const& expr : results) {
      roots.push_back(expr.expression());
      externals.push_back(opt::head_indices(expr));
    }
    auto report = optimize_jointly(roots, opts, externals);
    for (std::size_t i = 0; i < roots.size(); ++i)
      results[i].expression() = std::move(roots[i]);
    return report;
  };
  std::vector<ResultExpr> factorized;
  if (opts.global->fuse && opts.global->factorize_start) {
    // factorize() before the input is replaced by its optimized version
    if (opts.global->progress.report) {
      opt::GlobalOptimizationProgress progress;
      progress.stage = opt::GlobalOptimizationProgress::Stage::Factorize;
      opts.global->progress.report(progress);
    }
    try {
      factorized =
          opt::factorize(result.results, opts,
                         {.recombine = true,
                          .groupings = opts.global->factorize_start_groupings});
    } catch (const opt::FactorizeUnsupported&) {
      // the direct search does without
    }
  }
  result.global = jointly(result.results, opts);
  if (!factorized.empty()) {
    // the search can lose some of what factorize() shares when it takes it in,
    // hence this is a candidate too
    std::vector<ResultExpr> unsearched = factorized;
    // the seed of the report reproduces both runs
    OptimizeOptions seeded = opts;
    if (auto* genetic = std::get_if<opt::Genetic>(&seeded.global->method))
      genetic->seed = result.global->seed;
    else if (auto* annealing =
                 std::get_if<opt::Annealing>(&seeded.global->acceptance))
      annealing->seed = result.global->seed;
    auto report = jointly(factorized, seeded);
    // the exported code is priced in FLOPs with intermediates computed once;
    // otherwise only the search itself knows what was asked for
    const bool exported =
        opts.objective_function == ObjectiveFunction::DenseFLOPs &&
        opts.global->share_subexpressions &&
        !opts.batch_policy.is_volatile_leaf;
    bool keep = false;
    if (!exported) {
      keep = report.cost_global < result.global->cost_global;
    } else {
      const double direct = opt::detail::factorized_cost(result.results, opts);
      double seeded_cost = opt::detail::factorized_cost(factorized, opts);
      const double as_is = opt::detail::factorized_cost(unsearched, opts);
      if (as_is < seeded_cost) {
        seeded_cost = as_is;
        factorized = std::move(unsearched);
        report.cost_global = static_cast<sequant::intmax_t>(std::round(as_is));
      }
      keep = seeded_cost < direct;
    }
    if (keep) {
      result.results = std::move(factorized);
      report.from_factorize = true;
      // the baselines are those of the input
      report.n_terms = result.global->n_terms;
      report.n_refactored = result.global->n_refactored;
      report.cost_single_term = result.global->cost_single_term;
      report.cost_single_term_cse = result.global->cost_single_term_cse;
      report.cost_standalone = result.global->cost_standalone;
      report.n_shared_nets = result.global->n_shared_nets;
      report.n_shared_nets_split = result.global->n_shared_nets_split;
      report.cost_split_distinct = result.global->cost_split_distinct;
      report.cost_split_best = result.global->cost_split_best;
      result.global = std::move(report);
    }
  }
  return result;
}

std::vector<ResultExpr> optimize(std::vector<ResultExpr> exprs,
                                 OptimizeOptions opts) {
  return optimize_result(std::move(exprs), std::move(opts)).results;
}

ResultExpr& optimize(ResultExpr& expr, OptimizeOptions opts) {
  expr.expression() = optimize_result(expr, std::move(opts)).expr;
  return expr;
}

ResultExpr& optimize(ResultExpr&& expr, OptimizeOptions opts) {
  return optimize(expr, std::move(opts));
}

// backwards compatibility overloads

namespace {
inline OptimizeOptions compatibility_opts(bool reorder_sum) {
  return OptimizeOptions{
      .reorder = reorder_sum ? ReorderSum::Reorder : ReorderSum::NoReorder,
      .inner_pow = {}};
}
}  // namespace

ExprPtr optimize(ExprPtr const& expr, bool reorder_sum) {
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  return optimize(expr, compatibility_opts(reorder_sum));
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
}

ResultExpr& optimize(ResultExpr& expr, bool reorder_sum) {
  return optimize(expr, compatibility_opts(reorder_sum));
}

ResultExpr& optimize(ResultExpr&& expr, bool reorder_sum) {
  return optimize(std::move(expr), compatibility_opts(reorder_sum));
}

bool opt::is_tensor_factor(Expr const& e) {
  return e.is<Tensor>() || e.is<TensorPower>();
}

}  // namespace sequant
