#ifndef SEQUANT_EVAL_BACKENDS_TILEDARRAY_ARRAY_OPS_HPP
#define SEQUANT_EVAL_BACKENDS_TILEDARRAY_ARRAY_OPS_HPP

#include <SeQuant/core/container.hpp>
#include <SeQuant/core/eval/backend_array_ops.hpp>
#include <SeQuant/core/eval/backends/tiledarray/result.hpp>
#include <SeQuant/core/index.hpp>

#include <cstddef>
#include <map>
#include <memory>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace sequant {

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
///
/// \details The two closures are the TA realization of external-axis batching's
/// backend needs (see \c BackendArrayOps): \c make_zeros builds a zero
/// destination -- flat or nested per the descriptor's proto structure, with a
/// sparse result's shape all zero (given a positive SparseShape threshold) and
/// a dense nested result's inner tiles left empty for the scatter writes to
/// fill -- and \c axis_batches chunks an axis on its basis' tile boundaries.
/// Tiling is a property of the basis, so both are sourced from \p tr1_of_base
/// alone; no array in the DAG is consulted. Both mpqc (from its orbital/basis
/// registries) and unit tests (from the tranges they build their leaves with)
/// supply the map and call this.
template <typename FlatArray, typename ToTArray = FlatArray>
[[nodiscard]] BackendArrayOps make_ta_array_ops(
    std::map<std::wstring, TA::TiledRange1> tr1_of_base, TA::World& world) {
  auto map = std::make_shared<std::map<std::wstring, TA::TiledRange1>>(
      std::move(tr1_of_base));
  BackendArrayOps aops;
  aops.axis_batches = [map](Index const& axis, std::size_t target_batch_size) {
    return mode_batches_of_trange1(
        map->at(std::wstring(axis.basis().base_key())), target_batch_size);
  };
  aops.make_zeros =
      [map, &world](container::vector<Index> const& descriptor) -> ResultPtr {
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
    // Under a sparse policy the destination holds no tiles, so neither it nor
    // a slice of it allocates; the scatter's block assignment adds the tiles
    // it writes to the shape.
    auto make_flat = [&]() -> ResultPtr {
      return eval_result<ResultTensorTA<FlatArray>>(
          detail::make_zero_array<FlatArray>(world, otr));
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
          detail::make_zero_array<ToTArray>(world, otr));
      static_cast<ResultTensorOfTensorTA<ToTArray>&>(*r).note_inner_rank(0);
      return r;
    }
  };
  // The same zero value, on disk: an array without tiles, assembled by
  // write_into_slice. Offered under a sparse policy only.
  if constexpr (std::is_same_v<typename FlatArray::policy_type,
                               TA::SparsePolicy>) {
    aops.make_zeros_on_disk =
        [map, &world](container::vector<Index> const& descriptor) -> ResultPtr {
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
      if constexpr (std::is_same_v<FlatArray, ToTArray>) {
        SEQUANT_ASSERT(!nested &&
                       "flat-only TA array-ops asked for a nested zero result");
        return ResultOnDiskTA<ResultTensorTA<FlatArray>, FlatArray>::zero(world,
                                                                          otr);
      } else {
        if (!nested)
          return ResultOnDiskTA<ResultTensorTA<FlatArray>, FlatArray>::zero(
              world, otr);
        return ResultOnDiskTA<ResultTensorOfTensorTA<ToTArray>, ToTArray>::zero(
            world, otr);
      }
    };
  }
  // the time reversal of a value (a node read as a time-reversal image):
  // not implemented for this backend yet; the half exchange of a union mode
  // and its sign are tile operations (detail::signed_copy has the signs)
  aops.time_reverse = [](Result const&, Index::index_vector const&,
                         container::svector<HalfExchange> const&) -> ResultPtr {
    throw Exception(
        "make_ta_array_ops: time_reverse is not implemented for the "
        "TiledArray backend");
  };
  return aops;
}

}  // namespace sequant

#endif  // SEQUANT_EVAL_BACKENDS_TILEDARRAY_ARRAY_OPS_HPP
