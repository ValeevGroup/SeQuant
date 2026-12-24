#ifndef SEQUANT_CORE_OPTIMIZE_SINGLE_TERM_DETAIL_HPP
#define SEQUANT_CORE_OPTIMIZE_SINGLE_TERM_DETAIL_HPP

// Shared single-term-optimization detail: cost counters, OptRes/EvalSequence,
// init_results, and the subset/bipartition DP scaffolding. Split out of
// single_term.hpp so that cost_model.hpp can include just these helpers
// without the public single_term_opt<Metric> definitions (which themselves
// depend on cost_model.hpp). This breaks the single_term.hpp <-> cost_model.hpp
// include cycle and lets cost_model.hpp be included standalone.

#include <SeQuant/core/algorithm.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/optimize/options.hpp>
#include <SeQuant/core/optimize/saturating_uint128.hpp>
#include <SeQuant/core/rational.hpp>
#include <SeQuant/core/tensor_canonicalizer.hpp>
#include <SeQuant/core/tensor_network.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/string.hpp>

#include <range/v3/algorithm/contains.hpp>
#include <range/v3/algorithm/find.hpp>
#include <range/v3/view/concat.hpp>

#include <range/v3/view/filter.hpp>
#include <range/v3/view/indirect.hpp>
#include <range/v3/view/move.hpp>
#include <range/v3/view/reverse.hpp>
#include <range/v3/view/transform.hpp>

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <type_traits>
#include <vector>

namespace sequant::opt {

/// \brief An invocable giving the integer extent of a proto-free index.
///
/// The optimizer and the dry run invoke it only on indices without proto
/// indices (plain base-space modes: occupied, PAO, DF-aux, ...). A
/// proto-indexed composite (a CSV/PNO/OSV index such as `a<i,j>`) has no
/// single integer extent -- its size is a statistical quantity, a domain
/// power mean times a cluster-grid occupancy -- and is sized exclusively by
/// the separate, double-valued `inner_pow` hook (see \ref inner_aware_volume).
/// A backend therefore never has to invent an integer for a composite; every
/// call site goes through \ref detail::outer_extent, which refuses one.
template <typename F>
concept has_index_extent = std::is_invocable_r_v<size_t, F, Index const&>;

namespace detail {

/// \brief Exact integer used for operation counts and footprints by the
/// single-term and the cross-term (global) optimization, so that comparing the
/// cost of two candidates is exact. The batched objectives use \c double.
///
/// 128 bits where the compiler has them, unless SeQuant is configured with
/// \c SEQUANT_OPTIMIZE_ARBITRARY_PRECISION_COSTS.
#if defined(__SIZEOF_INT128__) && \
    !defined(SEQUANT_OPTIMIZE_ARBITRARY_PRECISION_COSTS)
using cost_t = SaturatingUint128;
#else
using cost_t = sequant::intmax_t;
#endif

/// \brief Converts a non-negative floating-point cost to \p Cost, rounding up
/// for an exact (integer) \p Cost.
template <typename Cost>
Cost cost_ceil(double x) {
  if constexpr (std::is_floating_point_v<Cost>) {
    return static_cast<Cost>(x);
  } else if constexpr (requires { Cost::ceil(x); }) {
    return Cost::ceil(x);
  } else {
    if (!std::isfinite(x)) throw Exception("a cost must be a finite number");
    return Cost(std::ceil(x));
  }
}

/// \brief Whether \p c is an actual cost, not the saturated value of a bounded
/// \p Cost
template <typename Cost>
bool is_representable(Cost const& c) {
  if constexpr (requires { c.is_representable(); })
    return c.is_representable();
  else
    return true;
}

/// \throw Exception if \p c, a cost of the result, is not representable
template <typename Cost>
void require_representable(Cost const& c) {
  if (!is_representable(c))
    throw Exception(
        "the cost of the optimized expression exceeds 128 bits; configure "
        "SeQuant with SEQUANT_OPTIMIZE_ARBITRARY_PRECISION_COSTS=ON");
}

/// \brief \p c scaled by the (replay) weight \p w; exact for integral weights,
/// rounded up otherwise (exact \p Cost only).
template <typename Cost>
Cost cost_scaled(Cost const& c, double w) {
  if constexpr (std::is_floating_point_v<Cost>) {
    return c * w;
  } else {
    if (!(w >= 0)) throw Exception("a cost weight must not be negative");
    if (w == 1.0 || !is_representable(c)) return c;
    if (w == std::floor(w)) return c * cost_ceil<Cost>(w);
    return cost_ceil<Cost>(c.template convert_to<double>() * w);
  }
}

/// \brief \p c as an exact integer (rounded up if it is floating point)
template <typename Cost>
cost_t to_cost_t(Cost const& c) {
  if constexpr (std::is_floating_point_v<Cost>)
    return cost_ceil<cost_t>(c);
  else
    return c;
}

/// \brief The integer extent of the proto-free index \p ix under \p ixex.
///
/// The single seam through which the cost models ask a backend for an integer
/// extent, so the \ref has_index_extent contract ("proto-free indices only")
/// is enforced in one place: a composite index is a programming error here,
/// not a request the backend has to answer.
template <typename Ixex>
std::size_t outer_extent(Ixex const& ixex, Index const& ix) {
  if (ix.has_proto_indices())
    throw Exception(
        "outer_extent: the integer index-extent hook was asked for a "
        "proto-indexed (CSV/PNO) composite index " +
        toUtf8(ix.full_label()) +
        " -- composites have no integer extent and are sized by inner_pow");
  return ixex(ix);
}

/// \brief Whether an "option-like" callable is engaged.
///
/// \c std::function and function pointers report their non-empty state via
/// contextual conversion to bool; any other callable (e.g. a plain lambda) has
/// no empty state and is always engaged. This lets cost helpers accept either a
/// (possibly empty) \c std::function or a bare lambda for optional callables
/// such as \c inner_pow, instead of requiring a bool-convertible type.
template <typename F>
constexpr bool option_engaged(F const& f) {
  if constexpr (std::is_constructible_v<bool, F const&>)
    return static_cast<bool>(f);
  else
    return true;
}

/// \brief Composite-aware extent product of a \ref tot_indices split.
///
/// Multiplies the extents of the outer indices (via \p ixex) by the extents of
/// the inner (CSV/PNO tensor-of-tensor) composites. Shared by all cost counters
/// (\ref flops_counter, \ref memsize_counter, \ref footprint_counter) so every
/// objective sizes CSV/PNO composites identically.
///
/// \param tot_idxs a \ref tot_indices split (\c outer plus \c inner
/// composites). \param ixex     invocable mapping an Index to its extent (sizes
/// \c outer and,
///                 when \p inner_pow is empty, \c inner too).
/// \param inner_pow optional invocable <tt>(composite, k) -> double</tt> giving
///                 the size of a composite that shares its proto-index set with
///                 \c k composites in the same tensor (the k-th power mean of
///                 the per-pair domain). When non-empty, composites are grouped
///                 by proto-index set and each member of a k-group is sized by
///                 \c inner_pow(composite, k); the outer \c nocc^N times the
///                 group product then equals the true block-sparse volume
///                 \c Sum_pairs d^k.
/// \return the extent product (element count).
/// \note When \p inner_pow is empty, composites fall back to \p ixex (i.e.
///       \c k=1), reproducing a single grid-averaged extent per composite,
///       which under-counts multi-composite tensors: for heavy-tailed domains
///       the mean of d^k far exceeds the k-th power of the mean of d.
template <typename Cost = double, typename Tot, typename Ixex,
          typename InnerPow>
Cost inner_aware_volume(Tot const& tot_idxs, Ixex const& ixex,
                        InnerPow const& inner_pow) {
  Cost mem = Cost(1);
  for (auto const& o : tot_idxs.outer) {
    if constexpr (std::is_floating_point_v<Cost>)
      mem *= static_cast<Cost>(outer_extent(ixex, o));
    else
      mem *= Cost(outer_extent(ixex, o));
  }
  if (option_engaged(inner_pow)) {
    for (auto const& c : tot_idxs.inner) {
      std::size_t k = 0;
      for (auto const& o : tot_idxs.inner)
        if (o.proto_indices() == c.proto_indices()) ++k;
      if constexpr (std::is_floating_point_v<Cost>)
        mem *= inner_pow(c, k);
      else
        mem *= cost_ceil<Cost>(inner_pow(c, k));
    }
  } else {
    // No inner_pow, but this tensor has composite (CSV/PNO tensor-of-tensor)
    // indices: sizing them by the base extent silently mis-sizes the tensor
    // (each composite counted at its full base-space extent instead of its
    // per-proto domain), which has repeatedly inverted factorization choices
    // (e.g. picking a 4-PAO integral). An empty inner_pow is only valid for a
    // network with no composites; refuse to guess here.
    if (!ranges::empty(tot_idxs.inner))
      throw Exception(
          "inner_aware_volume: composite (CSV/PNO) indices present but no "
          "inner_pow provided -- sizing composites by base extent is a bug. "
          "Pass a real inner_pow (e.g. SizeRegime::inner_pow_fn()).");
  }
  return mem;
}

/// \brief Cost function returning the flop count of a binary tensor
/// contraction.
///
/// The returned callable computes the product of extents over the union of
/// indices on \c lhs, \c rhs, and \c result. A product of 1 (scalar
/// contraction) is reported as zero flops.
///
/// \param ixex Invocable mapping an Index to its extent.
/// \param inner_pow Optional k-aware CSV/PNO composite extent; see
///        \ref inner_aware_volume. Empty (default) sizes composites by \p ixex.
/// \return A callable <tt>(lhs, rhs, result) -> double</tt> yielding the
/// flop count of the contraction.
template <typename Cost, typename Ixex, typename InnerPow>
struct FlopsCounter {
  Ixex ixex;
  InnerPow inner_pow;

  Cost operator()(meta::range_of<Index> auto const& lhs,
                  meta::range_of<Index> auto const& rhs,
                  meta::range_of<Index> auto const& result) const {
    using ranges::views::concat;
    // <IndexSet> is required here: concatenating the three operands repeats
    // every contracted/shared index, so it must be deduplicated before taking
    // the extent product (cf. MemsizeCounter, which processes each operand
    // separately and so can use the default vector container).
    auto tot_idxs = tot_indices<IndexSet>(concat(lhs, rhs, result));
    Cost total_flops = inner_aware_volume<Cost>(tot_idxs, ixex, inner_pow);
    // A product of exactly 1. means the index set was empty (the accumulation
    // init value), i.e. a scalar contraction => zero flops. Extents are
    // integer-valued, so this equality is exact.
    return total_flops == Cost(1) ? Cost(0) : total_flops;
  }
};

template <typename Cost, typename InnerPow>
auto flops_counter_as(has_index_extent auto&& ixex, InnerPow inner_pow) {
  return FlopsCounter<Cost, std::decay_t<decltype(ixex)>, InnerPow>{
      std::forward<decltype(ixex)>(ixex), std::move(inner_pow)};
}

template <typename InnerPow = std::function<double(Index const&, std::size_t)>>
auto flops_counter(has_index_extent auto&& ixex, InnerPow inner_pow = {}) {
  return flops_counter_as<double>(std::forward<decltype(ixex)>(ixex),
                                  std::move(inner_pow));
}

/// \brief Cost function returning the total memory footprint of a binary
/// tensor contraction.
///
/// The returned callable sums, over \c lhs, \c rhs, and \c result, the
/// product of extents of each operand's indices. Operands whose extent
/// product is 1 contribute zero.
///
/// \param ixex Invocable mapping an Index to its extent.
/// \param inner_pow Optional k-aware CSV/PNO composite extent; see
///        \ref inner_aware_volume. Empty (default) sizes composites by \p ixex.
/// \return A callable <tt>(lhs, rhs, result) -> double</tt> yielding the
/// summed memory size of the three operands.
template <typename Cost, typename Ixex, typename InnerPow>
struct MemsizeCounter {
  Ixex ixex;
  InnerPow inner_pow;

  Cost operator()(meta::range_of<Index> auto const& lhs,
                  meta::range_of<Index> auto const& rhs,
                  meta::range_of<Index> auto const& result) const {
    Cost total_mem{0};
    // Each operand is sized independently, so the default (vector) container of
    // tot_indices suffices -- a single operand's index list has no duplicates,
    // unlike the concatenated set FlopsCounter must dedup.
    for (auto&& tot_idxs :
         {tot_indices(lhs), tot_indices(rhs), tot_indices(result)}) {
      Cost mem = inner_aware_volume<Cost>(tot_idxs, ixex, inner_pow);
      // mem == 1. means this operand had no indices (the accumulation init
      // value), i.e. a scalar; it contributes no memory. Same exact-equality
      // convention as FlopsCounter above.
      if (mem != Cost(1)) total_mem += mem;
    }
    return total_mem;
  }
};

template <typename Cost, typename InnerPow>
auto memsize_counter_as(has_index_extent auto&& ixex, InnerPow inner_pow) {
  return MemsizeCounter<Cost, std::decay_t<decltype(ixex)>, InnerPow>{
      std::forward<decltype(ixex)>(ixex), std::move(inner_pow)};
}

template <typename InnerPow = std::function<double(Index const&, std::size_t)>>
auto memsize_counter(has_index_extent auto&& ixex, InnerPow inner_pow = {}) {
  return memsize_counter_as<double>(std::forward<decltype(ixex)>(ixex),
                                    std::move(inner_pow));
}

/// \brief Cost function returning the storage footprint (element count) of a
/// single result tensor.
///
/// Sizes the result's outer indices by \p ixex and its inner (CSV/PNO
/// tensor-of-tensor) composites by \p inner_pow (see \ref inner_aware_volume).
/// Used both as the peak objectives' per-subset footprint (\ref
/// subset_footprints) and as the additive objectives' per-intermediate
/// footprint penalty (see OptimizeOptions::footprint_weight). A scalar (no
/// indices) contributes zero.
///
/// \param ixex Invocable mapping an Index to its extent.
/// \param inner_pow Optional k-aware CSV/PNO composite extent; see
///        \ref inner_aware_volume. Empty (default) sizes composites by \p ixex,
///        which under-counts multi-composite tensors.
/// \return A callable <tt>(result) -> double</tt> yielding the element count of
/// the result tensor.
template <typename Cost, typename InnerPow>
auto footprint_counter_as(has_index_extent auto&& ixex, InnerPow inner_pow) {
  return [ixex = std::forward<decltype(ixex)>(ixex),
          inner_pow = std::move(inner_pow)](
             meta::range_of<Index> auto const& result) -> Cost {
    Cost mem = inner_aware_volume<Cost>(tot_indices(result), ixex, inner_pow);
    return mem == Cost(1) ? Cost(0) : mem;
  };
}

template <typename InnerPow = std::function<double(Index const&, std::size_t)>>
auto footprint_counter(has_index_extent auto&& ixex, InnerPow inner_pow = {}) {
  return footprint_counter_as<double>(std::forward<decltype(ixex)>(ixex),
                                      std::move(inner_pow));
}

/// \brief Flop counts of the contractions between subsets of one network, from
/// bitmasks of their open indices instead of index sets.
///
/// Every index atom of the network gets one bit: the outer atoms are the plain
/// indices and the protoindices of composites, the inner atoms the composites,
/// i.e. the split of \ref tot_indices. Bits are assigned in FullLabelCompare
/// order, so that the factors are multiplied in the order in which
/// \ref FlopsCounter multiplies them and the results are identical.
///
/// \tparam Cost the type of the flop counts, see \ref cost_t
template <typename Cost>
class SubsetFlops {
 public:
  /// the largest number of outer, and of inner, atoms that can be tabulated
  static constexpr std::size_t max_atoms = 64;

 private:
  struct Masks {
    std::uint64_t outer = 0;
    std::uint64_t inner = 0;
  };

 public:
  /// \param n_tensors The number of tensors of the network
  /// \param open Maps a subset (a bitmask of tensors) to its open indices; only
  /// the singletons, which must keep all of their slots, and the full network
  /// are asked for
  /// \param ixex Invocable mapping a proto-free Index to its extent
  /// \param inner_pow See \ref inner_aware_volume; required with composites
  /// \return false, leaving this unusable, if there are too many atoms
  template <typename Open, typename Ixex, typename InnerPow>
  bool build(std::size_t n_tensors, Open const& open, Ixex const& ixex,
             InnerPow const& inner_pow) {
    IndexSet outer, inner;
    for (std::size_t t = 0; t < n_tensors; ++t)
      for (auto const& ix : open(std::size_t{1} << t)) {
        if (ix.has_proto_indices()) {
          inner.insert(ix);
          for (auto const& p : ix.proto_indices()) outer.insert(p);
        } else {
          outer.insert(ix);
        }
      }
    if (outer.size() > max_atoms || inner.size() > max_atoms) return false;

    extents_.clear();
    for (auto const& ix : outer) extents_.push_back(outer_extent(ixex, ix));
    limits_.clear();
    for (auto const e : extents_)
      limits_.push_back(std::numeric_limits<std::uint64_t>::max() /
                        std::max<std::uint64_t>(e, 1));

    composites_.assign(inner.begin(), inner.end());
    groups_.assign(composites_.size(), 0);
    for (std::size_t i = 0; i < composites_.size(); ++i)
      for (std::size_t j = 0; j < composites_.size(); ++j)
        if (composites_[i].proto_indices() == composites_[j].proto_indices())
          groups_[i] |= std::uint64_t{1} << j;
    if (!composites_.empty()) {
      if (!option_engaged(inner_pow))
        throw Exception(
            "SubsetFlops: composite (CSV/PNO) indices present but no "
            "inner_pow provided -- sizing composites by base extent is a bug. "
            "Pass a real inner_pow (e.g. SizeRegime::inner_pow_fn()).");
      inner_pow_ = inner_pow;
    }

    auto bit = [](IndexSet const& atoms, Index const& ix) {
      auto const it = atoms.find(ix);
      SEQUANT_ASSERT(it != atoms.end());
      return std::uint64_t{1} << (it - atoms.begin());
    };
    // the atoms a tensor carries (see carried_atoms)
    container::vector<Masks> leaves(n_tensors);
    for (std::size_t t = 0; t < n_tensors; ++t)
      for (auto const& ix : open(std::size_t{1} << t)) {
        if (ix.has_proto_indices()) {
          leaves[t].inner |= bit(inner, ix);
          for (auto const& p : ix.proto_indices())
            leaves[t].outer |= bit(outer, p);
        } else {
          leaves[t].outer |= bit(outer, ix);
        }
      }
    // the protoindices of every composite
    container::vector<std::uint64_t> protos(composites_.size(), 0);
    for (std::size_t i = 0; i < composites_.size(); ++i)
      for (auto const& p : composites_[i].proto_indices())
        protos[i] |= bit(outer, p);
    // the external atoms are those the full network keeps open
    std::size_t const full = (std::size_t{1} << n_tensors) - 1;
    Masks external;
    for (auto const& ix : open(full)) {
      if (ix.has_proto_indices())
        external.inner |= bit(inner, ix);
      else
        external.outer |= bit(outer, ix);
    }

    container::vector<Masks> carried(full + 1);
    for (std::size_t n = 1; n <= full; ++n) {
      auto const& rest = carried[n & (n - 1)];
      auto const& low = leaves[std::countr_zero(n)];
      carried[n] = {rest.outer | low.outer, rest.inner | low.inner};
    }
    // the open_atoms rule; the protoindices of an open composite are open too
    masks_.assign(full + 1, {});
    for (std::size_t n = 1; n <= full; ++n) {
      auto const& part = carried[n];
      auto const& rest = carried[full ^ n];
      auto& m = masks_[n];
      if (std::has_single_bit(n))
        m = part;
      else
        m = {part.outer & (rest.outer | external.outer),
             part.inner & (rest.inner | external.inner)};
      for (auto in = m.inner; in; in &= in - 1)
        m.outer |= protos[std::countr_zero(in)];
    }
    return true;
  }

  /// \returns the flop count of the contraction of subsets \p lp and \p rp:
  /// the volume of the union of their open indices (which includes those of
  /// the result), 0 for a scalar contraction
  Cost operator()(std::size_t lp, std::size_t rp) const {
    return volume({masks_[lp].outer | masks_[rp].outer,
                   masks_[lp].inner | masks_[rp].inner});
  }

  /// \returns the number of elements of the result of subset \p n, 0 for a
  /// scalar
  Cost size(std::size_t n) const { return volume(masks_[n]); }

 private:
  Cost volume(Masks const& m_) const {
    Cost v = dimension(m_.outer);
    auto const inner = m_.inner;
    for (auto m = inner; m; m &= m - 1) {
      auto const i = std::countr_zero(m);
      double const d =
          inner_pow_(composites_[i], std::popcount(inner & groups_[i]));
      if constexpr (std::is_floating_point_v<Cost>)
        v *= d;
      else
        v *= cost_ceil<Cost>(d);
    }
    return v == Cost(1) ? Cost(0) : v;
  }

 public:
  /// \returns the smallest extent of the network's outer indices, at least 2
  std::size_t min_extent() const {
    std::size_t result = 0;
    for (auto e : extents_)
      if (e > 1 && (result == 0 || e < result)) result = e;
    return std::max<std::size_t>(result, 2);
  }

  /// \returns the outer atoms subset \p n keeps open, one bit each
  std::uint64_t legs(std::size_t n) const { return masks_[n].outer; }

  /// \returns the product of the extents of the outer atoms \p atoms
  Cost dimension(std::uint64_t atoms) const {
    if constexpr (std::is_floating_point_v<Cost>) {
      Cost v(1);
      for (; atoms; atoms &= atoms - 1)
        v *= static_cast<Cost>(extents_[std::countr_zero(atoms)]);
      return v;
    } else {
      // multiply in the native type for as long as that cannot overflow
      std::uint64_t native = 1;
      std::optional<Cost> wide;
      for (; atoms; atoms &= atoms - 1) {
        auto const i = std::countr_zero(atoms);
        if (native > limits_[i]) {
          wide = wide ? Cost(*wide * native) : Cost(native);
          native = 1;
        }
        native *= extents_[i];
      }
      return wide ? Cost(*wide * native) : Cost(native);
    }
  }

  /// \returns whether the network is connected, without composites, traces,
  /// hyperindices and extents below 2: each index is on two tensors, or on one
  /// if it is external
  bool is_simple_network() const {
    if (!composites_.empty()) return false;
    for (auto e : extents_)
      if (e < 2) return false;
    std::size_t const full = masks_.size() - 1;
    auto const external = masks_[full].outer;
    std::uint64_t once = 0, twice = 0, more = 0;
    for (auto rest = full; rest; rest &= rest - 1) {
      auto const atoms = masks_[rest & -rest].outer;
      more |= twice & atoms;
      twice |= once & atoms;
      once |= atoms;
    }
    if (more || (once & ~twice) != external) return false;
    // grow the part reached from the first tensor
    std::size_t reached = 1;
    auto atoms = masks_[1].outer;
    for (bool grew = true; grew;) {
      grew = false;
      for (auto rest = full & ~reached; rest; rest &= rest - 1) {
        auto const t = rest & -rest;
        if (!(masks_[t].outer & atoms)) continue;
        reached |= t;
        atoms |= masks_[t].outer;
        grew = true;
      }
    }
    return reached == full;
  }

  /// \returns whether subset \p n keeps any composite open
  bool has_composites(std::size_t n) const { return masks_[n].inner != 0; }

 private:
  container::vector<Masks> masks_;
  /// outer atom -> extent
  container::vector<std::size_t> extents_;
  /// outer atom -> the largest product its extent can multiply natively
  container::vector<std::uint64_t> limits_;
  /// inner atom -> composite Index
  container::vector<Index> composites_;
  /// inner atom -> the inner atoms with the same protoindices
  container::vector<std::uint64_t> groups_;
  std::function<double(Index const&, std::size_t)> inner_pow_;
};

/// \brief The costs of the contractions between subsets of one network under
/// \p CostFn; in general by calling it with the open indices of the subsets.
///
/// \c open maps a subset to its open indices, as for SubsetFlops::build.
template <typename CostFn>
struct SubsetCosts {
  template <typename Open>
  void build(CostFn const&, std::size_t /*n_tensors*/, Open const&) {}

  template <typename Open>
  auto operator()(CostFn const& cost_fn, Open const& open, std::size_t lp,
                  std::size_t rp) const {
    return cost_fn(open(lp), open(rp), open(lp | rp));
  }
};

/// Flop counts are computed from bitmasks if the network is small enough
template <typename Cost, typename Ixex, typename InnerPow>
struct SubsetCosts<FlopsCounter<Cost, Ixex, InnerPow>> {
  using CostFn = FlopsCounter<Cost, Ixex, InnerPow>;
  SubsetFlops<Cost> flops;
  bool tabulated = false;

  std::size_t min_growth() const { return tabulated ? flops.min_extent() : 2; }

  template <typename Open>
  void build(CostFn const& cost_fn, std::size_t n_tensors, Open const& open) {
    tabulated = flops.build(n_tensors, open, cost_fn.ixex, cost_fn.inner_pow);
  }

  template <typename Open>
  Cost operator()(CostFn const& cost_fn, Open const& open, std::size_t lp,
                  std::size_t rp) const {
    return tabulated ? flops(lp, rp)
                     : cost_fn(open(lp), open(rp), open(lp | rp));
  }
};

/// The size of every subset is computed once
template <typename Cost, typename Ixex, typename InnerPow>
struct SubsetCosts<MemsizeCounter<Cost, Ixex, InnerPow>> {
  using CostFn = MemsizeCounter<Cost, Ixex, InnerPow>;
  container::vector<Cost> sizes;

  std::size_t min_growth() const { return 2; }

  template <typename Open>
  void build(CostFn const& cost_fn, std::size_t n_tensors, Open const& open) {
    auto const size_of =
        footprint_counter_as<Cost>(cost_fn.ixex, cost_fn.inner_pow);
    sizes.assign(std::size_t{1} << n_tensors, Cost(0));
    for (std::size_t n = 1; n < sizes.size(); ++n) sizes[n] = size_of(open(n));
  }

  template <typename Open>
  Cost operator()(CostFn const&, Open const&, std::size_t lp,
                  std::size_t rp) const {
    return sizes[lp] + sizes[rp] + sizes[lp | rp];
  }
};

///
/// Represents a result of optimization on a range of expressions
/// for a binary evaluation
///
struct OptRes {
  /// Free indices remaining upon evaluation
  IndexSet indices;

  /// The operations count of evaluation
  double ops;

  /// The evaluation sequence
  EvalSequence sequence;

  /// Bitmask splits that resulted into this OptRes
  size_t lp = 0;
  size_t rp = 0;

  /// unique canonical subnets in the optimal tree for this bitmask
  container::vector<size_t> subnets;
};

/// \brief Footprint (dense element count) of every subset's result tensor.
///
/// \c S[n] is the product of extents of the open indices of subset \c n
/// (those remaining after contracting the tensors in \c n, given \c tidxs as
/// the final target indices). \c S[0] (empty subset) and any scalar result are
/// 0. Shared by the peak DP and its tests so both agree on per-subset sizes.
///
/// \param network The TensorNetwork.
/// \param tidxs   Target (open) indices of the network.
/// \param idxsz   Callable mapping an Index to its extent.
/// \param inner_pow Optional k-aware CSV/PNO composite extent forwarded to
///        \ref footprint_counter; see \ref inner_aware_volume.
/// \return \c S[n] = footprint of subset \c n's result tensor.
template <typename TIdxs, typename IdxToSz>
container::vector<double> subset_footprints(
    TensorNetwork const& network, TIdxs const& tidxs, IdxToSz&& idxsz,
    std::function<double(Index const&, std::size_t)> const& inner_pow = {},
    container::vector<char> const* connected = nullptr) {
  container::vector<OptRes> results((size_t{1} << network.tensors().size()));
  init_results(network, tidxs, results, connected);
  auto fp = footprint_counter(std::forward<IdxToSz>(idxsz), inner_pow);
  container::vector<double> S(results.size(), 0.0);
  for (size_t n = 0; n < results.size(); ++n)
    S[n] = (n == 0 || (connected && !(*connected)[n])) ? 0.0
                                                       : fp(results[n].indices);
  return S;
}

/// \brief Collects the distinct batchable indices (in appearance order) across
/// all tensors in \p network.
///
/// Iterates over every tensor slot (bra, ket, and aux) and appends an index to
/// the result the first time it is seen and \p is_batchable returns true for
/// it.  The returned list assigns each index a stable bit position: index at
/// position \c k is bit \c k of a sliced-set bitmask \c B.
///
/// In addition to the top-level slots, two more passes admit pure-occupied
/// indices that \p is_batchable never sees:
///
///  - the pure-occupied protoindices of composite (CSV/PNO/OSV
///    tensor-of-tensor) legs. A composite leg carries its external occupied
///    indices only as protoindices -- they never appear as a top-level
///    bra/ket/aux slot -- so the slot scan alone drops them.
///  - an explicit pure-occupied index that is open (external) on the network
///    root, i.e. a member of \c network.ext_indices(). Such an index is a
///    genuine top-level slot, but \p is_batchable is typically scoped to a
///    non-occupied space (e.g. DF/RI aux), so it would otherwise never be
///    admitted as a batching candidate. Contracted (internal) occupied
///    indices -- those that connect two or more tensors -- are not open on
///    the root and so are never admitted by this pass.
///
/// Admitting either lets the batched DP slice that external-occ external
/// mode (mirrored in \ref subset_open_aux). Both passes are guarded by index
/// space (only pure-occupied indices are admitted) so PAO/aux/internal-occ
/// recognition is unchanged.
///
/// \param network  The TensorNetwork to scan.
/// \param is_batchable  Predicate returning true for indices in a batchable
///        space (e.g. a DF/RI auxiliary space).
/// \return Ordered, deduplicated list of batchable indices.
/// \brief Candidate batchable modes: every index (and protoindex) whose space
/// is batchable in either role.
///
/// Batchability is role-based and caller-defined, keeping this layer
/// domain-generic (no index-space kind is named here):
/// - \p is_batchable admits a space batchable when the mode is contracted
///   (summed at some node);
/// - \p is_batchable_external admits a space batchable when the mode is
///   external (open on the term root -- a spectator carried to the result).
///
/// This returns the union of both roles. Each mode's actual role is resolved by
/// \ref PeakBatchedModel::build_context from the root open set, which then
/// drops any mode its role's predicate rejects -- e.g. a mode admitted only as
/// external but appearing contracted is not batchable, which keeps the 2^m
/// search space free of modes that can never be batched in the role they occur
/// in. Protoindices are candidates too: they become plain outer modes in the
/// array view.
inline container::vector<Index> batchable_mode_list(
    TensorNetwork const& network,
    std::function<bool(Index const&)> const& is_batchable,
    std::function<bool(Index const&)> const& is_batchable_external = {}) {
  container::vector<Index> aux;
  // This free function keeps empty-defaulted predicate params for direct
  // single-arg callers, so each is null-guarded below; an all-declining (or
  // all-empty) input yields an empty result naturally -- no early return.
  auto match = [&](Index const& ix) {
    return (is_batchable && is_batchable(ix)) ||
           (is_batchable_external && is_batchable_external(ix));
  };
  for (auto&& t : network.tensors()) {
    for (auto&& ix : slots(*t)) {
      if (match(ix) && ranges::find(aux, ix) == ranges::end(aux))
        aux.push_back(ix);
      for (auto&& p : ix.proto_indices())
        if (match(p) && ranges::find(aux, p) == ranges::end(aux))
          aux.push_back(p);
    }
  }
  return aux;
}

/// \brief Footprint tables for every sliced-set B of batchable indices.
///
/// Returns a vector of \c 2^m tables, where \c m = \c aux_list.size(). Table
/// \c B is the result of \ref subset_footprints evaluated with an extent
/// function that replaces the full extent of \c aux_list[k] with
/// \c min(full_extent, batch) whenever bit \c k is set in \c B.
///
/// \param network    The TensorNetwork.
/// \param tidxs      Target (open) indices of the network.
/// \param idxsz      Callable mapping an Index to its full extent.
/// \param is_batchable  Predicate identifying batchable indices.
/// \param batch_target_size  Per-index slice-size function (an upper bound): a
///        sliced batchable index \c ix contributes
///        min(full_extent, batch_target_size(aux_list[k])). This is a
///        conservative (over-)estimate of the realized whole-tile batch, which
///        the backend rounds *down* to a tile multiple (never above the
///        target).
/// \param aux_list   Ordered list of distinct batchable indices (as returned
///        by \ref batchable_mode_list).
/// \param inner_pow Optional k-aware CSV/PNO composite extent forwarded to each
///        per-\c B \ref subset_footprints call; see \ref inner_aware_volume.
///        Orthogonal to slicing (composites are not the batchable aux indices).
/// \return \c tables[B][n] = footprint of subset \c n under sliced-set \c B.
template <typename TIdxs, typename IdxToSz>
container::vector<container::vector<double>> sliced_footprints(
    TensorNetwork const& network, TIdxs const& tidxs, IdxToSz&& idxsz,
    std::function<bool(Index const&)> const& is_batchable,
    std::function<std::size_t(Index const&)> const& batch_target_size,
    container::vector<Index> const& aux_list,
    std::function<double(Index const&, std::size_t)> const& inner_pow = {},
    container::vector<char> const* connected = nullptr) {
  // Retained for API compatibility; shrinkability is decided by aux_list
  // membership (which spans all batchability roles), not by this predicate.
  (void)is_batchable;
  std::size_t const m = aux_list.size();
  container::vector<container::vector<double>> tables(std::size_t{1} << m);
  for (std::size_t B = 0; B < tables.size(); ++B) {
    auto extent = [&, B](Index const& ix) -> std::size_t {
      std::size_t e = outer_extent(idxsz, ix);
      // Membership in aux_list is the authoritative "this is a batchable mode"
      // test: that list spans all batchability roles (contracted and external).
      // Gating additionally on the contracted-role predicate silently makes a
      // slice of any mode admitted outside it a no-op -- the mode sits in the
      // sliced set B yet keeps its full extent, so the DP sees no benefit and
      // never batches it.
      if (auto const k = find_position(aux_list, ix)) {
        if (B & (std::size_t{1} << *k))
          return std::min(e, std::max<std::size_t>(batch_target_size(ix), 1));
      }
      return e;
    };
    tables[B] = subset_footprints(network, tidxs, extent, inner_pow, connected);
  }
  return tables;
}

/// \brief Bitmask of volatile leaf tensors in \p network.
///
/// Bit \c i is set if tensor \c i (in \c network.tensors() order) satisfies
/// \p is_volatile_leaf.  Returns 0 when the predicate is empty (no tensor is
/// volatile, weighting disabled).
///
/// \param network           The TensorNetwork.
/// \param is_volatile_leaf  Predicate identifying volatile leaf tensors; may
///        be empty.
/// \return Bitmask with bit i set iff tensor i is a volatile leaf, or a
///         TensorPower of one.
inline std::size_t leaf_volatile_mask(
    TensorNetwork const& network,
    std::function<bool(Tensor const&)> const& is_volatile_leaf) {
  std::size_t mask = 0;
  if (!is_volatile_leaf) return mask;
  std::size_t i = 0;
  for (auto&& t : network.tensors()) {
    // a power is as volatile as its base, the leaf the evaluator sees
    auto const* tp = dynamic_cast<Tensor const*>(t.get());
    if (auto const* pw = dynamic_cast<TensorPower const*>(t.get())) {
      // the base of a TensorPower is a c-number Tensor leaf
      tp = dynamic_cast<Tensor const*>(&pw->base_tensor());
      SEQUANT_ASSERT(tp);
    }
    if (tp && is_volatile_leaf(*tp)) mask |= (std::size_t{1} << i);
    ++i;
  }
  return mask;
}

struct SubNetHash {
  size_t operator()(
      TensorNetwork::SlotCanonicalizationMetadata const& data) const noexcept {
    return data.hash_value();
  }
};

struct SubNetEqual {
  bool operator()(
      TensorNetwork::SlotCanonicalizationMetadata const& left,
      TensorNetwork::SlotCanonicalizationMetadata const& right) const {
    return left.equivalent(right);
  }
};

/// Network-independent identity of a canonical subnetwork: two subnetworks (of
/// possibly different tensor networks) have equal keys iff their canonicalized
/// colored graphs are equal.
struct SubnetKey {
  TensorNetwork::SlotCanonicalizationMetadata meta;
  size_t hash = 0;
};

struct SubnetKeyHash {
  size_t operator()(SubnetKey const& k) const noexcept { return k.hash; }
};

struct SubnetKeyEqual {
  bool operator()(SubnetKey const& l, SubnetKey const& r) const {
    return l.hash == r.hash && l.meta.equivalent(r.meta);
  }
};

/// The contraction trees of one network: for every subset of its tensors the
/// splits that a tree may form it from, and what each of these contractions
/// costs. See \ref SubnetPool::lattice.
struct TermLattice {
  struct Split {
    std::uint32_t lp, rp;
    cost_t cost;
  };
  std::size_t n_tensors = 0;
  /// Canonical subnetwork id per subset (singletons included)
  container::vector<size_t> net_ids;
  /// Per subset; empty for singletons and for subsets that are never formed
  container::vector<container::vector<Split>> splits;
};

/// Cross-term common-subexpression context for the DenseTimeSpace single-term
/// DP.
///
/// Common subexpression elimination only merges subtrees that are structurally
/// identical, so what is shared across terms is identified by a structural id:
/// the canonical subnetwork of a node combined (commutatively) with the
/// structural ids of its two children. Nodes whose id is in \c available are
/// treated as already computed elsewhere: they and everything below them are
/// free (the root of a term never is). After the DP, \c used lists the nodes
/// of the chosen tree with their true (unshared) cost.
struct SubnetPool {
  /// Interns the canonical subnetwork \p key
  size_t net_id(SubnetKey const& key) {
    return nets.try_emplace(key, nets.size()).first->second;
  }
  /// Interns the structural identity (commutative in \p a, \p b)
  size_t struct_id(size_t net, size_t a, size_t b) {
    if (a > b) std::swap(a, b);
    return structs.try_emplace(std::array<size_t, 3>{net, a, b}, structs.size())
        .first->second;
  }
  /// \returns the id struct_id would return if it is interned already, no_id
  /// otherwise
  size_t find_struct_id(size_t net, size_t a, size_t b) const {
    if (a > b) std::swap(a, b);
    auto const it = structs.find({net, a, b});
    return it == structs.end() ? no_id : it->second;
  }
  static constexpr size_t no_id = std::numeric_limits<size_t>::max();
  static constexpr size_t no_child = std::numeric_limits<size_t>::max();

  container::unordered_set<size_t> available;

  /// What the DP asked about \c available and what it was told. It reads
  /// nothing else that changes during a search, so as long as answers_hold(),
  /// its result stays the same (given that \c forced is empty)
  struct Queries {
    std::vector<std::pair<size_t, bool>> ids;
    /// Nodes that had no structural id (hence were not available) yet
    std::vector<std::array<size_t, 3>> unknown;
  };
  Queries queries;

  /// Whether \p sid is in \c available, recorded in \c queries
  bool is_available(size_t sid) {
    bool const result = available.contains(sid);
    queries.ids.emplace_back(sid, result);
    return result;
  }
  /// \returns the structural id of the node if it is available, no_id
  /// otherwise; recorded in \c queries
  size_t find_available(size_t net, size_t a, size_t b) {
    size_t const sid = find_struct_id(net, a, b);
    if (sid == no_id) {
      queries.unknown.push_back({net, a, b});
      return no_id;
    }
    return is_available(sid) ? sid : no_id;
  }
  /// Whether \p asked would be answered as before
  bool answers_hold(Queries const& asked) const {
    for (auto const& [sid, answer] : asked.ids)
      if (available.contains(sid) != answer) return false;
    for (auto const& [net, a, b] : asked.unknown)
      if (available.contains(find_struct_id(net, a, b))) return false;
    return true;
  }

  /// If set, where the DP keeps the context of the term it optimizes, to reuse
  /// it the next time. All of it depends on the term alone, except what the
  /// cost model renews in \c restart.
  std::shared_ptr<void>* context = nullptr;

  /// If set, the DP is not run: the lattice of the network is written here and
  /// the returned sequence is empty
  TermLattice* lattice = nullptr;

  /// Canonical subnetworks that every network must contract as one block: a
  /// subset that partially overlaps the subset of a forced subnetwork is never
  /// formed. Used to try a shared subnetwork in several terms at once.
  container::unordered_set<size_t> forced;
  /// Filled by the cost models: the canonical subnetworks (>= 2 tensors) of the
  /// network optimized last
  container::vector<size_t> seen_nets;

  /// \returns the subsets of a network (with canonical subnetwork ids
  /// \p net_ids per subset) that are to be contracted as one block; records
  /// the canonical subnetworks of the network in seen_nets.
  container::vector<size_t> block_masks(
      container::vector<size_t> const& net_ids) {
    seen_nets.clear();
    container::vector<size_t> masks;
    for (size_t n = 0; n < net_ids.size(); ++n) {
      if (net_ids[n] == std::numeric_limits<size_t>::max() ||
          std::popcount(n) < 2)
        continue;
      seen_nets.push_back(net_ids[n]);
      if (!forced.contains(net_ids[n])) continue;
      bool ok = true;
      for (size_t f : masks) {
        size_t const m = f & n;
        if (m != 0 && m != f && m != n) {
          ok = false;
          break;
        }
      }
      if (ok) masks.push_back(n);
    }
    return masks;
  }
  /// \returns whether subset \p n partially overlaps one of \p masks
  static bool splits_block(container::vector<size_t> const& masks, size_t n) {
    for (size_t f : masks) {
      size_t const m = f & n;
      if (m != 0 && m != f && m != n) return true;
    }
    return false;
  }

  /// A node of the chosen tree (pre-order: parents precede their children;
  /// the root has parent -1) with its true, unshared cost.
  struct Entry {
    size_t sid;
    cost_t cost;
    int parent;
    size_t net;  // canonical subnetwork id (independent of the split)
  };
  container::vector<Entry> used;

 private:
  container::unordered_map<SubnetKey, size_t, SubnetKeyHash, SubnetKeyEqual>
      nets;
  std::map<std::array<size_t, 3>, size_t> structs;
};

/// \brief Seeds the DP table with per-subset open indices and singleton/empty
/// ops counts.
///
/// For each subset \c i of the input tensors, computes the indices that remain
/// open after evaluating that subset and stores them in \c results[i].indices.
/// Initializes \c results[i].ops to 0 for empty and singleton subsets, and
/// to \c max as a sentinel for subsets that will later be filled in by the DP.
/// Singleton subsets also get their one-element \c sequence pre-populated.
template <typename TIdxs>
void init_results(TensorNetwork const& network, TIdxs const& tidxs,
                  container::vector<OptRes>& results,
                  container::vector<char> const* connected = nullptr) {
  auto tensor_indices = network.tensors()          //
                        | ranges::views::indirect  //
                        | ranges::views::transform(slots);
  auto imed_indices = subset_target_indices(tensor_indices, tidxs, connected);
  SEQUANT_ASSERT(ranges::distance(imed_indices) == ranges::distance(results));
  for (size_t i = 0; i < results.size(); ++i) {
    // Outer-product pruning: a disconnected subset is never an intermediate the
    // DP forms; leave the sentinel. connected[i]==1 for singletons/empty, so
    // leaves are always computed. See outer_product_connectivity.
    if (connected && !(*connected)[i]) {
      results[i].ops = std::numeric_limits<decltype(OptRes::ops)>::max();
      continue;
    }
    results[i].indices = std::move(imed_indices[i]);
    results[i].ops = std::popcount(i) > 1
                         ? std::numeric_limits<decltype(OptRes::ops)>::max()
                         : 0;
    if (std::popcount(i) == 1)
      results[i].sequence.emplace_back(std::countr_zero(i));
    // else results[i].sequence is left uninitialized
  }
}

/// \brief Per-tensor adjacency bitmask over "contractible" shared indices.
///
/// `adj[i]` has bit `j` set iff tensors `i` and `j` share at least one
/// top-level (bra/ket/aux) index that is NOT a target index (`tidxs`) -- i.e.
/// an index that is summed somewhere in the term. Protoindices are never
/// compared, so two composites `a<i,j>`, `b<i,j>` that share only occupied
/// protos create no edge. A hyperedge (a contractible index on three-plus
/// tensors) makes all its carriers mutually adjacent. A tensor is never
/// adjacent to itself.
template <typename TIdxs>
inline container::vector<std::size_t> contractible_adjacency(
    TensorNetwork const& network, TIdxs const& tidxs) {
  std::size_t const nt = network.tensors().size();
  container::vector<std::size_t> adj(nt, 0);
  // carrier bitmask per contractible (non-target) top-level index
  container::map<Index, std::size_t, Index::FullLabelCompare> carriers;
  std::size_t i = 0;
  for (auto&& t : network.tensors()) {
    // Iterate the abstract-tensor slots (bra/ket/aux) directly rather than
    // casting to Tensor: TensorNetwork stores AbstractTensorPtr (not
    // necessarily Tensor), and slot bundles may carry null (empty) placeholder
    // indices -- a null carrier would be shared across every tensor with an
    // empty slot and create a spurious edge that needlessly disables pruning.
    // Mirrors init_results, which also enumerates indices via slots().
    for (auto&& ix : slots(*t)) {
      if (!ix.nonnull()) continue;                // skip empty slots
      if (ranges::contains(tidxs, ix)) continue;  // target/output: not summed
      carriers[ix] |= (std::size_t{1} << i);
    }
    ++i;
  }
  for (auto&& [ix, cm] : carriers) {
    if (std::popcount(cm) < 2) continue;  // appears on < 2 tensors
    std::size_t rest = cm;
    while (rest) {
      std::size_t const b = static_cast<std::size_t>(std::countr_zero(rest));
      adj[b] |= (cm & ~(std::size_t{1} << b));  // neighbors, excluding self
      rest &= rest - 1;
    }
  }
  return adj;
}

/// \brief `connected[n] == 1` iff the subgraph induced on the set bits of
/// subset mask `n` is connected under `adjacency` (from \ref
/// contractible_adjacency). Empty and singleton subsets are connected by
/// definition. Size `1 << nt`.
inline container::vector<char> connected_subsets(
    container::vector<std::size_t> const& adjacency, std::size_t nt) {
  container::vector<char> connected(std::size_t{1} << nt, 0);
  for (std::size_t n = 0; n < connected.size(); ++n) {
    if (std::popcount(n) <= 1) {
      connected[n] = 1;
      continue;
    }
    std::size_t const start = n & (~n + 1);  // lowest set bit
    std::size_t reached = start, frontier = start;
    while (frontier) {
      std::size_t next = 0, f = frontier;
      while (f) {
        next |= adjacency[static_cast<std::size_t>(std::countr_zero(f))];
        f &= f - 1;
      }
      next &= n & ~reached;
      reached |= next;
      frontier = next;
    }
    connected[n] = (reached == n) ? 1 : 0;
  }
  return connected;
}

/// \brief Outer-product pruning mask for a term. Returns \ref
/// connected_subsets over \ref contractible_adjacency, EXCEPT it returns an
/// all-connected mask when pruning is disabled (\p prune == false, or the env
/// `SEQUANT_DISABLE_OUTER_PRODUCT_PRUNING` force-override) or when the full
/// network is itself disconnected (a genuine product term -- never a CC
/// residual summand, by the linked-cluster theorem). Callers then apply one
/// uniform `if (!mask[n]) skip` test and get unpruned behavior in those cases.
/// \param prune Whether to prune (OptimizeOptions::prune_outer_products). When
///        false, the returned mask is all-connected (unpruned DP).
template <typename TIdxs>
inline container::vector<char> outer_product_connectivity(
    TensorNetwork const& network, TIdxs const& tidxs, bool prune = true) {
  std::size_t const nt = network.tensors().size();
  std::size_t const sz = std::size_t{1} << nt;
  const char* disable_env_var =
      std::getenv("SEQUANT_DISABLE_OUTER_PRODUCT_PRUNING");
  if (!prune || (disable_env_var && *disable_env_var != '\0'))
    return container::vector<char>(sz, 1);
  auto mask = connected_subsets(contractible_adjacency(network, tidxs), nt);
  if (!mask.empty() && !mask.back())  // full network disconnected: disable
    return container::vector<char>(sz, 1);
  return mask;
}

struct SubnetMetadata {
  /// meta_ids[n] is the canonical-subnet id of subset n, or
  /// numeric_limits<size_t>::max() for subsets with popcount < 2.
  container::vector<size_t> meta_ids;
  /// Network-independent key of each canonical subnet id, one per id.
  container::vector<SubnetKey> keys;
};

/// \brief Precomputes canonical-subnet identifiers for every subset of size
/// >= 2 so that structurally equivalent subnetworks share a CSE id.
///
/// Builds a `TensorNetwork` for each subset, canonicalizes it, and assigns a
/// dense integer id to each distinct canonical form.
///
/// Side effect: `results[n].indices` may be reordered by `canonicalize_slots`.
inline SubnetMetadata build_subnet_metadata(
    TensorNetwork const& network, container::vector<OptRes>& results,
    container::vector<char> const& connected, bool include_singletons = false) {
  SubnetMetadata out;
  // Use max as sentinel for entries with popcount < 2 (singletons/empty),
  // which are skipped below and never assigned a real meta ID.
  out.meta_ids.resize(results.size(), std::numeric_limits<size_t>::max());
  container::unordered_map<TensorNetwork::SlotCanonicalizationMetadata, size_t,
                           SubNetHash, SubNetEqual>
      meta_to_id;

  const auto ctx = get_default_context_snapshot();
  const auto& cardinal_tensor_labels = ctx.cardinal_tensor_labels();
  for (size_t n = 0; n < results.size(); ++n) {
    if (std::popcount(n) < (include_singletons ? 1 : 2)) continue;
    if (!connected[n]) continue;  // outer-product subset, never an intermediate
    auto ts = bits::on_bits_index(n) | bits::sieve(network.tensors());
    container::vector<ExprPtr> ts_expr;
    for (auto&& t : ts)
      ts_expr.emplace_back(std::dynamic_pointer_cast<Expr>(t)->clone());

    auto tn = TensorNetwork{ts_expr};
    auto meta =
        tn.canonicalize_slots(cardinal_tensor_labels, &results[n].indices);

    const size_t hash = meta.hash_value();
    auto [it, inserted] = meta_to_id.try_emplace(std::move(meta), 0);
    if (inserted) {
      it->second = meta_to_id.size() - 1;
      out.keys.push_back(SubnetKey{it->first, hash});
    }

    out.meta_ids[n] = it->second;
  }
  return out;
}

/// \brief Per-subset bitmask of batchable indices that are OPEN in that subset.
///
/// For each subset \c n of the input tensors, bit \c k of \c open_modes[n] is
/// set iff \c aux_list[k] is among the open (external) indices of subset \c n
/// (those that remain after contracting \c n's tensors, with \c tidxs as the
/// final targets). Used by the multi-mode batched DP and oracle to restrict the
/// sliced-set context to indices actually open in a sized subset, so that table
/// lookups (\ref sliced_footprints) are indexed consistently on both sides.
///
/// \param network   The TensorNetwork.
/// \param tidxs     Target (open) indices of the network.
/// \param aux_list  Ordered list of distinct batchable indices (as returned by
///        \ref batchable_mode_list); index \c k maps to bit \c k.
/// \return \c open_modes[n] for every subset \c n.
template <typename TIdxs>
container::vector<std::size_t> subset_open_aux(
    TensorNetwork const& network, TIdxs const& tidxs,
    container::vector<Index> const& aux_list) {
  container::vector<OptRes> results(
      (std::size_t{1} << network.tensors().size()));
  // Not pruned: is_external_mode consumes open_modes over the full subset
  // lattice (including disconnected subsets), so every entry must be real.
  init_results(network, tidxs, results);
  // A batchable mode may be open either directly (a top-level open index) or as
  // a protoindex of an open index: protoindices become plain outer modes in the
  // array view, so a mode carried as a proto of an open index is open too. Both
  // are checked structurally -- no index-space kind is consulted, keeping this
  // layer domain-generic.
  container::vector<std::size_t> open_modes(results.size(), 0);
  for (std::size_t n = 0; n < results.size(); ++n) {
    for (std::size_t k = 0; k < aux_list.size(); ++k) {
      Index const& ax = aux_list[k];
      bool open = ranges::find(results[n].indices, ax) !=
                  ranges::end(results[n].indices);
      if (!open) {
        for (auto const& ix : results[n].indices) {
          auto const& pr = ix.proto_indices();
          if (ranges::find(pr, ax) != ranges::end(pr)) {
            open = true;
            break;
          }
        }
      }
      if (open) open_modes[n] |= (std::size_t{1} << k);
    }
  }
  return open_modes;
}

/// Per-(subset, sliced-set) state for the multi-mode batched peak DP.
/// Indexed in the flat table by \c n*(2^m)+B (subset \c n, sliced-set \c B).
struct BatchedRes {
  double peak = std::numeric_limits<double>::max();  // min peak for (n, B)
  std::size_t lp = 0, rp = 0;  // winning bipartition (0 for singletons)
  bool lp_first = true;        // winning evaluation order
  std::size_t aprime = 0;  // winning subset of batchable indices sliced here
  double flops = std::numeric_limits<double>::max();  // tie-break (min work
                                                      // among equal-peak)
};

}  // namespace detail
}  // namespace sequant::opt

#endif  // SEQUANT_CORE_OPTIMIZE_SINGLE_TERM_DETAIL_HPP
