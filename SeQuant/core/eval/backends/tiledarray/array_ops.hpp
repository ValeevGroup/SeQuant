#ifndef SEQUANT_EVAL_BACKENDS_TILEDARRAY_ARRAY_OPS_HPP
#define SEQUANT_EVAL_BACKENDS_TILEDARRAY_ARRAY_OPS_HPP

#include <SeQuant/core/container.hpp>
#include <SeQuant/core/eval/backend_array_ops.hpp>
#include <SeQuant/core/eval/backends/tiledarray/result.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <SeQuant/core/utility/string.hpp>

#include <cstddef>
#include <functional>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace sequant {

/// The process map of a zero destination of a batched assembly over the outer
/// tiling \c outer, whose modes (the composite, i.e. inner, ones included) are
/// \c descriptor; null: the backend's choice (see make_ta_array_ops()).
using ZeroPmapFactory = std::function<std::shared_ptr<TA::Pmap const>(
    TA::World&, TA::TiledRange const& outer,
    container::vector<Index> const& descriptor)>;

namespace detail {

/// \return the annotation of a value whose modes are \p descriptor, as an
///         evaluation node spells it (EvalExpr::indices_annot()):
///         `outer,...[;inner,...]`, the inner modes those with proto-indices
[[nodiscard]] inline std::string descriptor_annot(
    container::vector<Index> const& descriptor) {
  container::svector<Index> outer, inner;
  for (auto const& ix : descriptor)
    (ix.has_proto_indices() ? inner : outer).push_back(ix);
  auto const in = csv_labels(inner);
  return csv_labels(outer) + (in.empty() ? "" : ";" + in);
}

/// \return the process map of a zero destination laid out \p outer whose modes
///         are \p descriptor: that of \p zero_pmap if it gives one; else, with
///         placement by key enabled (keyed_product_placement_enabled()), a
///         KeyedPmap of the destination's key modes if it has any; else null,
///         TiledArray's default map
[[nodiscard]] inline std::shared_ptr<TA::Pmap const> zero_destination_pmap(
    TA::World& world, TA::TiledRange const& outer,
    container::vector<Index> const& descriptor,
    ZeroPmapFactory const& zero_pmap) {
  if (zero_pmap)
    if (auto pmap = zero_pmap(world, outer, descriptor)) return pmap;
  if (!keyed_product_placement_enabled()) return nullptr;
  return keyed_pmap_of(world, outer, descriptor_annot(descriptor));
}

}  // namespace detail

/// \brief Build a \c BackendArrayOps for the TiledArray backend from a
/// per-basis-key tiling map.
///
/// \tparam FlatArray the flat (Tensor-of-Scalars) \c TA::DistArray type;
/// \tparam ToTArray  the nested (Tensor-of-Tensor) \c TA::DistArray type.
///
/// \param tr1_of_base IndexBasis::base_key() -> the basis' full \c
/// TA::TiledRange1. \param world       the World the zero destinations are
/// built in; it must
///                    outlive the returned closures' use.
/// \param doublet_bases the base keys of the Kramers-union spaces (blocked
///        [up half | down half]) whose batch loops iterate doublet blocks
///        (BackendArrayOps::axis_doublet_shift): such a space must be tiled
///        in two congruent halves (doublet_shift_of_trange1), its shift half
///        its extent, its batches blocks of its up half
///        (doublet_batches_of_trange1). Default: none.
/// \param zero_pmap chooses the process map of the zero destinations, in memory
///        and on disk; the assembled value keeps it. Where it gives none (or
///        is empty, the default), a destination that has key modes is kept by
///        key if placement by key is enabled
///        (detail::keyed_product_placement_enabled()), and every other one is
///        on TiledArray's default map.
/// \throw Exception if a space of \p doublet_bases has no tiling in
///        \p tr1_of_base or is not tiled in two congruent halves
///
/// \details The two closures are the TA realization of external-axis batching's
/// backend needs (see \c BackendArrayOps): \c make_zeros builds a zero
/// destination -- flat or nested per the descriptor's proto structure, with a
/// sparse result's shape all zero (given a positive SparseShape threshold) and
/// a dense nested result's inner tiles left empty for the scatter writes to
/// fill -- and \c axis_batches chunks an axis on its basis' tile boundaries
/// (a doublet axis its up half, see \p doublet_bases).
/// Tiling is a property of the basis, so both are sourced from \p tr1_of_base
/// alone; no array in the DAG is consulted. Both mpqc (from its orbital/basis
/// registries) and unit tests (from the tranges they build their leaves with)
/// supply the map and call this.
template <typename FlatArray, typename ToTArray = FlatArray>
[[nodiscard]] BackendArrayOps make_ta_array_ops(
    std::map<std::wstring, TA::TiledRange1> tr1_of_base, TA::World& world,
    std::set<std::wstring> doublet_bases = {}, ZeroPmapFactory zero_pmap = {}) {
  auto map = std::make_shared<std::map<std::wstring, TA::TiledRange1>>(
      std::move(tr1_of_base));
  // the doublet shift of every declared doublet space
  auto shifts = std::make_shared<std::map<std::wstring, std::size_t>>();
  for (auto const& base : doublet_bases) {
    auto const it = map->find(base);
    if (it == map->end())
      throw Exception("make_ta_array_ops: the doublet space " + toUtf8(base) +
                      " has no tiling");
    auto const shift = doublet_shift_of_trange1(it->second);
    if (shift == 0) {
      std::ostringstream os;
      os << it->second;
      throw Exception("make_ta_array_ops: the doublet space " + toUtf8(base) +
                      " is tiled " + os.str() +
                      ", not in two congruent halves");
    }
    shifts->emplace(base, shift);
  }
  BackendArrayOps aops;
  aops.axis_batches = [map, shifts](Index const& axis,
                                    std::size_t target_batch_size) {
    std::wstring const base(axis.basis().base_key());
    auto const& tr1 = map->at(base);
    return shifts->contains(base)
               ? doublet_batches_of_trange1(tr1, target_batch_size)
               : mode_batches_of_trange1(tr1, target_batch_size);
  };
  if (!shifts->empty())
    aops.axis_doublet_shift = [shifts](Index const& axis) -> std::size_t {
      auto const it = shifts->find(std::wstring(axis.basis().base_key()));
      return it == shifts->end() ? 0 : it->second;
    };
  aops.make_zeros =
      [map, &world,
       zero_pmap](container::vector<Index> const& descriptor) -> ResultPtr {
    std::vector<TA::TiledRange1> outer;
    bool nested = false;
    for (auto const& ix : descriptor) {
      if (ix.has_proto_indices()) {
        nested = true;  // an inner (nested) mode -- not an outer trange mode
        continue;
      }
      outer.push_back(map->at(std::wstring(ix.basis().base_key())));
    }
    TA::TiledRange otr(outer.begin(), outer.end());
    auto const pmap =
        detail::zero_destination_pmap(world, otr, descriptor, zero_pmap);
    // Under a sparse policy the destination holds no tiles, so neither it nor
    // a slice of it allocates; the scatter's block assignment adds the tiles
    // it writes to the shape.
    auto make_flat = [&]() -> ResultPtr {
      return eval_result<ResultTensorTA<FlatArray>>(
          detail::make_zero_array<FlatArray>(world, otr, pmap));
    };
    if constexpr (std::is_same_v<FlatArray, ToTArray>) {
      // Flat-only backend (default ToTArray == FlatArray): descriptors are
      // flat.
      SEQUANT_ASSERT(!nested &&
                     "flat-only TA array-ops asked for a nested zero result");
      return make_flat();
    } else {
      if (!nested) return make_flat();
      // Nested: the outer trange from the non-proto indices; the scatter's
      // write_into_slice fills in the real inner tensors per batch.
      auto r = eval_result<ResultTensorOfTensorTA<ToTArray>>(
          detail::make_zero_array<ToTArray>(world, otr, pmap));
      static_cast<ResultTensorOfTensorTA<ToTArray>&>(*r).note_inner_rank(0);
      return r;
    }
  };
  // The same zero value, on disk: an array without tiles, assembled by
  // write_into_slice. Offered under a sparse policy only.
  if constexpr (std::is_same_v<typename FlatArray::policy_type,
                               TA::SparsePolicy>) {
    aops.make_zeros_on_disk =
        [map, &world,
         zero_pmap](container::vector<Index> const& descriptor) -> ResultPtr {
      std::vector<TA::TiledRange1> outer;
      bool nested = false;
      for (auto const& ix : descriptor) {
        if (ix.has_proto_indices()) {
          nested = true;
          continue;
        }
        outer.push_back(map->at(std::wstring(ix.basis().base_key())));
      }
      TA::TiledRange otr(outer.begin(), outer.end());
      auto const pmap =
          detail::zero_destination_pmap(world, otr, descriptor, zero_pmap);
      if constexpr (std::is_same_v<FlatArray, ToTArray>) {
        SEQUANT_ASSERT(!nested &&
                       "flat-only TA array-ops asked for a nested zero result");
        return ResultOnDiskTA<ResultTensorTA<FlatArray>, FlatArray>::zero(
            world, otr, pmap);
      } else {
        if (!nested)
          return ResultOnDiskTA<ResultTensorTA<FlatArray>, FlatArray>::zero(
              world, otr, pmap);
        return ResultOnDiskTA<ResultTensorOfTensorTA<ToTArray>, ToTArray>::zero(
            world, otr, pmap);
      }
    };
  }
  // the time reversal of a value (a node read as a time-reversal image):
  // not implemented for this backend yet; the half exchange of a union mode
  // and its sign are tile operations (detail::signed_copy has the signs)
  aops.time_reverse = [](Result const&, Index::index_vector const&,
                         container::svector<HalfExchange> const&,
                         container::svector<DoubletBlock> const&) -> ResultPtr {
    throw Exception(
        "make_ta_array_ops: time_reverse is not implemented for the "
        "TiledArray backend");
  };
  return aops;
}

}  // namespace sequant

#endif  // SEQUANT_EVAL_BACKENDS_TILEDARRAY_ARRAY_OPS_HPP
