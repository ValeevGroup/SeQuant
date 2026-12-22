#ifndef SEQUANT_CORE_OPTIMIZE_SINGLE_TERM_HPP
#define SEQUANT_CORE_OPTIMIZE_SINGLE_TERM_HPP

// The shared DP helpers (cost counters, OptRes/EvalSequence, init_results)
// live in single_term_detail.hpp; the generic CostModel driver and the
// objective models live in cost_model.hpp (which includes the detail header).
// Including cost_model.hpp here brings both, then the public
// single_term_opt<Metric> entry points below route through run_single_term_opt.
#include <SeQuant/core/eval/node_batch_annotation.hpp>
#include <SeQuant/core/optimize/cost_model.hpp>
#include <SeQuant/core/optimize/options.hpp>
#include <SeQuant/core/optimize/single_term_detail.hpp>

#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/tensor_network.hpp>

#include <range/v3/view/filter.hpp>
#include <range/v3/view/reverse.hpp>

#include <functional>

namespace sequant::opt {
namespace detail {

///
/// \tparam Metric Objective function (ObjectiveFunction::DenseFLOPs or
///         ObjectiveFunction::DenseSize or ObjectiveFunction::DenseSpaceTime).
/// \tparam IdxToSz Invocable type mapping an Index to its extent.
/// \param network A TensorNetwork object.
/// \param idxsz An invocable on Index, that maps Index to its dimension.
/// \param subnet_cse Whether to recognize equivalent subnetworks to try
///        minimizing the ops counts.
/// \param cost Cost-model knobs (\ref CostParams): is_volatile_leaf,
///        volatile_weight, footprint_weight, peak_flops_tolerance, roofline.
///        is_volatile_leaf marks a leaf tensor as volatile (its value changes
///        on every replay); empty disables weighting. The predicate MUST be
///        invariant under slot/index canonicalization — key on tensor label or
///        structure, NOT on anonymous index identity — so that two subnetworks
///        deemed equivalent by the subnet-CSE canonicalization also agree on
///        volatility (the CSE path stores one cost per canonical subnet).
///        footprint_weight applies to DenseFLOPs only; volatile_weight applies
///        to DenseFLOPs and the peak objectives (primary mode for the
///        time-first ones, tie-break for the space-first ones); roofline
///        applies to the peak objectives only; peak_flops_tolerance applies to
///        DenseSpaceTime only (DenseSpaceTimeBatched's final selection is
///        instead threshold-gated by peak_threshold, which under the time-first
///        batched objective gates only external-mode emission, not root
///        selection). All batching config lives on \p cost (\ref CostParams):
///        is_batchable_contracted_index / is_batchable_external_index mark an
///        index as batchable (sliced) in the contracted / external role,
///        batch_target_size is the per-index per-batch slice-size upper bound,
///        inner_pow is the optional k-aware CSV/PNO composite extent, and
///        batch_persistent_only restricts batching to persistent subnetworks --
///        all ObjectiveFunction::DenseSpaceTimeBatched only.
/// \param externals The indices (and their protoindices) that stay open in
///        the result, in addition to those that occur once; null: only the
///        latter. Needed for an index that occurs several times in the network
///        but is kept, e.g. by the head of the equation.
/// \param out_axes When non-null and \p Metric ==
///        ObjectiveFunction::DenseSpaceTimeBatched, filled with the per-node
///        sliced-sets of the returned sequence's contraction (\c -1) nodes, in
///        the same left-first post-order the sequence itself was built in
///        (see \ref opt::detail::run_single_term_opt_axes). Cleared (left
///        empty) otherwise. Ignored (must stay null) for every other metric.
/// \return Optimal evaluation sequence under the chosen cost metric. If there
///         are equivalent optimal sequences then the result is the one that
///         keeps the order of tensors in the network as original as possible.
///
template <ObjectiveFunction Metric, has_index_extent IdxToSz>
EvalSequence single_term_opt(
    TensorNetwork const& network, IdxToSz&& idxsz, bool subnet_cse,
    CostParams const& cost = {},
    container::vector<NodeBatchAnnotation>* out_axes = nullptr,
    SubnetPool* pool = nullptr, IndexSet const* externals = nullptr) {
  if (out_axes) out_axes->clear();
  // the slot counts recover an external slot index on their own, but not an
  // index carried only as a protoindex of the externals, so declare them all
  IndexSet declared;
  if (externals) {
    declared = network.ext_indices();
    declared.insert(externals->begin(), externals->end());
  }
  auto const& tidxs = externals ? declared : network.ext_indices();
  // Unpack the cost knobs into the names the recurrence arms below use, so the
  // arms are unchanged. (void)-cast all, since each if-constexpr arm uses only
  // a subset.
  auto const& is_volatile_leaf = cost.is_volatile_leaf;
  double const volatile_weight = cost.volatile_weight;
  double const footprint_weight = cost.footprint_weight;
  double const peak_flops_tolerance = cost.peak_flops_tolerance;
  double const accumulation_factor = cost.accumulation_factor;
  RooflineParams const& roofline = cost.roofline;
  bool const prune_outer_products = cost.prune_outer_products;
  // Batching config travels on CostParams.
  auto const& is_batchable_contracted_index =
      cost.is_batchable_contracted_index;
  auto const& batch_target_size = cost.batch_target_size;
  auto const& inner_pow = cost.inner_pow;
  bool const batch_persistent_only = cost.batch_persistent_only;
  (void)is_volatile_leaf;
  (void)volatile_weight;
  (void)footprint_weight;
  (void)peak_flops_tolerance;
  (void)accumulation_factor;
  (void)roofline;

  // Volatility weighting is a DenseFLOPs-only notion (persistent intermediates
  // cost MORE memory, not less, so it is wrong-signed for DenseSize). Build the
  // volatile-leaf bitmask in network.tensors() bit order so it aligns with the
  // DP's subset bits.
  size_t volatile_mask = 0;
  double nr = 1.0;
  if constexpr (Metric == ObjectiveFunction::DenseSpaceTime ||
                Metric == ObjectiveFunction::DenseTimeSpace) {
    SEQUANT_ASSERT(
        (!subnet_cse || Metric == ObjectiveFunction::DenseTimeSpace) &&
        "subnet_cse not supported with DenseSpaceTime");
    SEQUANT_ASSERT(!out_axes &&
                   "out_axes only supported with the batched peak objectives");
    (void)is_batchable_contracted_index;
    (void)batch_target_size;
    (void)batch_persistent_only;
    (void)footprint_weight;  // peak objectives use the roofline tie-break
    // is_volatile_leaf / volatile_weight / roofline feed only the secondary
    // tie-break among equal-peak schedules (peak itself ignores them).
    // With a cross-term pool, candidate costs must compare exactly: use exact
    // integer costs there, plain doubles otherwise.
    auto const run = [&]<typename Cost, bool CSE>() {
      PeakModel<std::remove_cvref_t<IdxToSz>, Cost, CSE> model{
          idxsz,
          inner_pow,
          is_volatile_leaf,
          volatile_weight,
          roofline.machine_balance,
          roofline.fast_mem_elems,
          roofline.block_tiles,
          roofline.block_prefactor,
          peak_flops_tolerance};
      model.perf_first = (Metric == ObjectiveFunction::DenseTimeSpace);
      model.prune_outer_products = prune_outer_products;
      model.pool = pool;
      // CSE needs the identities of the subexpressions
      SubnetPool local_pool;
      if (CSE && !pool) model.pool = &local_pool;
      return run_single_term_opt(model, network, tidxs);
    };
    if constexpr (Metric == ObjectiveFunction::DenseTimeSpace) {
      if (subnet_cse)
        return pool ? run.template operator()<cost_t, true>()
                    : run.template operator()<double, true>();
    }
    return pool ? run.template operator()<cost_t, false>()
                : run.template operator()<double, false>();
  } else if constexpr (Metric == ObjectiveFunction::DenseSpaceTimeBatched ||
                       Metric == ObjectiveFunction::DenseTimeSpaceBatched) {
    SEQUANT_ASSERT(!subnet_cse &&
                   "subnet_cse not supported with the batched objectives");
    SEQUANT_ASSERT(!pool && "pool only supported with DenseTimeSpace");
    (void)footprint_weight;  // peak objectives use the roofline tie-break
    // is_volatile_leaf gates batching; volatile_weight / roofline feed the
    // secondary tie-break among equal-peak schedules.
    PeakBatchedModel model{idxsz,
                           batch_target_size,
                           is_volatile_leaf,
                           inner_pow,
                           volatile_weight,
                           roofline.machine_balance,
                           roofline.fast_mem_elems,
                           roofline.block_tiles,
                           roofline.block_prefactor,
                           batch_persistent_only,
                           peak_flops_tolerance,
                           accumulation_factor,
                           cost.peak_threshold};
    model.perf_first = (Metric == ObjectiveFunction::DenseTimeSpaceBatched);
    model.prune_outer_products = prune_outer_products;
    model.batch_spectator_indices = cost.batch_spectator_indices;
    model.hold = cost.hold;
    model.infeasible_peak_slack = cost.infeasible_peak_slack;
    model.infeasible_is_error = cost.infeasible_is_error;
    // Building blocks: the contracted-role predicate feeds the DP's contracted
    // filter; the external-role predicate feeds the external filter. Each
    // defaults to decline (returns false); there is no cross-role fallback, so
    // a mode is batchable in a role only if that role's predicate admits it.
    model.is_batchable_contracted_index = is_batchable_contracted_index;
    model.is_batchable_external_index = cost.is_batchable_external_index;
    // charge_batch_recompute defaults to true (see PeakBatchedModel): the batch
    // recomputation cost is always reflected on the flops/exec mode.
    if (out_axes) {
      auto [seq, modes] = run_single_term_opt_axes(model, network, tidxs);
      *out_axes = std::move(modes);
      return seq;
    }
    return run_single_term_opt(model, network, tidxs);
  } else if constexpr (Metric == ObjectiveFunction::DenseFLOPs) {
    SEQUANT_ASSERT(!out_axes &&
                   "out_axes only supported with DenseSpaceTimeBatched");
    if (is_volatile_leaf && volatile_weight > 1.0) {
      volatile_mask = leaf_volatile_mask(network, is_volatile_leaf);
      nr = volatile_weight;
    }
    (void)is_batchable_contracted_index;
    (void)batch_target_size;
    (void)batch_persistent_only;
    (void)peak_flops_tolerance;
    auto const run = [&]<typename Cost>() {
      AdditiveModel model{flops_counter_as<Cost>(idxsz, inner_pow),
                          footprint_counter_as<Cost>(idxsz, inner_pow),
                          volatile_mask,
                          nr,
                          footprint_weight,
                          subnet_cse};
      model.prune_outer_products = prune_outer_products;
      model.pool = pool;
      return run_single_term_opt(model, network, tidxs);
    };
    return pool ? run.template operator()<cost_t>()
                : run.template operator()<double>();
  } else {
    static_assert(Metric == ObjectiveFunction::DenseSize,
                  "Only DenseFLOPs, DenseSize, DenseSpaceTime, "
                  "DenseSpaceTimeBatched, DenseTimeSpace, and "
                  "DenseTimeSpaceBatched ObjectiveFunction supported.");
    SEQUANT_ASSERT(!out_axes &&
                   "out_axes only supported with DenseSpaceTimeBatched");
    (void)is_batchable_contracted_index;
    (void)batch_target_size;
    (void)batch_persistent_only;
    (void)peak_flops_tolerance;
    auto const run = [&]<typename Cost>() {
      AdditiveModel model{memsize_counter_as<Cost>(idxsz, inner_pow),
                          footprint_counter_as<Cost>(idxsz, inner_pow),
                          volatile_mask,
                          nr,
                          footprint_weight,
                          subnet_cse};
      model.prune_outer_products = prune_outer_products;
      model.pool = pool;
      return run_single_term_opt(model, network, tidxs);
    };
    return pool ? run.template operator()<cost_t>()
                : run.template operator()<double>();
  }
}

}  // namespace detail

///
/// \tparam Metric Objective function (DenseFLOPs by default; DenseSize
///         minimizes total operand storage rather than flops; DenseSpaceTime
///         minimizes peak memory over the evaluation schedule -- see
///         ObjectiveFunction).
/// \param prod  Product to be optimized.
/// \param idxsz An invocable object that maps an Index object to size.
/// \return Parenthesized product expression.
///
/// @note @c prod is assumed to consist of only Tensor expressions
/// @note The remaining parameters (\c subnet_cse, \c cost) are forwarded
///       verbatim to the detail \ref single_term_opt overload; see it for
///       their semantics. All batching config (contracted/external role
///       predicates, \c batch_target_size, \c inner_pow, \c
///       batch_persistent_only) lives on \ref CostParams.
/// \param out_axes When non-null and \p Metric ==
///        ObjectiveFunction::DenseSpaceTimeBatched, filled with the per-node
///        sliced-sets of the returned Product tree's contraction nodes, in
///        the same left-first post-order the nested Product below is built
///        in (so \c (*out_axes)[j] annotates the j-th Product node formed by
///        the \c -1-handling arm of the loop below). Left empty if \p prod
///        has fewer than 3 factors (no factorization is performed) or if
///        \p Metric != DenseSpaceTimeBatched.
/// \param externals see the detail \ref single_term_opt overload
///
template <ObjectiveFunction Metric = ObjectiveFunction::DenseFLOPs,
          has_index_extent IdxToSz>
ExprPtr single_term_opt(
    Product const& prod, IdxToSz&& idxsz, bool subnet_cse = false,
    CostParams const& cost = {},
    container::vector<NodeBatchAnnotation>* out_axes = nullptr,
    detail::SubnetPool* pool = nullptr, IndexSet const* externals = nullptr) {
  using ranges::views::filter;
  using ranges::views::reverse;

  if (out_axes) out_axes->clear();
  // The contraction of two tensors has no alternative, but the cross-term pool
  // wants to know what it costs and which subnetwork it computes
  if (prod.factors().size() < (pool ? 2 : 3)) {
    // No DP needed for < 3 factors, but out_axes must still carry one entry per
    // contraction node (= #tensor factors - 1), or the caller's concatenated
    // node_batch_axes ends up one short of what binarize emits (binarize folds
    // the tensor factors into #tensors-1 contraction nodes) and trips its
    // node_counter == node_batch_axes.size() assertion. This mirrors
    // run_single_term_opt_axes's nt==1 (empty) / nt==2 (one empty entry) cases;
    // a scalar*tensor product has one tensor -> zero contraction nodes.
    if (out_axes) {
      auto const nt = static_cast<std::size_t>(ranges::count_if(
          prod.factors(),
          [](ExprPtr const& e) { return is_tensor_factor(*e); }));
      if (nt >= 2) out_axes->assign(nt - 1, NodeBatchAnnotation{});
    }
    return ex<Product>(Product{prod.scalar(), prod.factors().begin(),
                               prod.factors().end(), Product::Flatten::No});
  }
  auto const tensors =
      prod | filter([](ExprPtr const& e) { return is_tensor_factor(*e); }) |
      ranges::to_vector;
  auto seq = detail::single_term_opt<Metric>(
      TensorNetwork{tensors}, std::forward<IdxToSz>(idxsz), subnet_cse, cost,
      out_axes, pool, externals);
  auto result = container::svector<ExprPtr>{};
  for (auto i : seq)
    if (i == -1) {
      auto rexpr = *result.rbegin();
      result.pop_back();
      auto lexpr = *result.rbegin();
      result.pop_back();
      auto p = Product{1, ExprPtrList{lexpr, rexpr}, Product::Flatten::No};
      result.push_back(ex<Product>(Product{
          1, p.factors().begin(), p.factors().end(), Product::Flatten::No}));
    } else {
      result.push_back(tensors.at(i));
    }

  auto& p_ = (*result.rbegin()).as<Product>();
  for (auto&& v :
       prod | reverse | filter([](const ExprPtr& e) { return e->is_scalar(); }))
    p_.prepend(1, v, Product::Flatten::No);

  p_.scale(prod.scalar());
  return *result.rbegin();
}

}  // namespace sequant::opt

#endif  // SEQUANT_CORE_OPTIMIZE_SINGLE_TERM_HPP
