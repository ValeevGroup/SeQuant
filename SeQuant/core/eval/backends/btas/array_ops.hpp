#ifndef SEQUANT_EVAL_BACKENDS_BTAS_ARRAY_OPS_HPP
#define SEQUANT_EVAL_BACKENDS_BTAS_ARRAY_OPS_HPP

#ifdef SEQUANT_HAS_BTAS

#include <SeQuant/core/eval/backends/btas/result.hpp>
#include <SeQuant/core/eval/extent_array_ops.hpp>

#include <btas/btas.h>

#include <algorithm>
#include <cstddef>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace sequant {

/// \return the time reversal of the BTAS tensor \p in (see
///         BackendArrayOps::time_reverse): the elementwise conjugate of \p in
///         with the halves of every mode m for which \p exchange [m] is not
///         HalfExchange::None exchanged, out[up] = in[down] and out[down] =
///         -in[up] (Signed) or in[up] (Unsigned). A Kramers-union mode is
///         blocked [up half | down half], so its extent is even.
/// \throw Exception if \p exchange does not have one entry per mode of
///        \p in, or a mode it exchanges has an odd extent
template <typename T>
[[nodiscard]] T btas_time_reverse(
    T const& in, container::svector<HalfExchange> const& exchange) {
  using numeric_type = typename T::numeric_type;
  auto const& range = in.range();
  std::size_t const rank = range.rank();
  if (exchange.size() != rank)
    throw Exception("btas_time_reverse: one exchange kind per mode expected");
  container::svector<std::size_t> extents(rank), strides(rank);
  for (std::size_t m = 0; m != rank; ++m) {
    extents[m] = range.extent(m);
    if (exchange[m] != HalfExchange::None && extents[m] % 2 != 0)
      throw Exception(
          "btas_time_reverse: a Kramers-union mode has an even extent");
  }
  for (std::size_t m = rank, stride = 1; m-- != 0;) {
    strides[m] = stride;
    stride *= extents[m];
  }
  T out{range};
  auto const* src = in.data();
  auto* dst = out.data();
  container::svector<std::size_t> x(rank, 0);
  for (std::size_t ord = 0; ord != in.size(); ++ord) {
    // x is the (row-major) multi-index of ord
    std::size_t from = 0;
    bool negate = false;
    for (std::size_t m = 0; m != rank; ++m) {
      std::size_t y = x[m];
      if (exchange[m] != HalfExchange::None) {
        auto const half = extents[m] / 2;
        if (x[m] < half) {
          y = x[m] + half;
        } else {
          y = x[m] - half;
          if (exchange[m] == HalfExchange::Signed) negate = !negate;
        }
      }
      from += y * strides[m];
    }
    numeric_type v = src[from];
    if constexpr (meta::is_complex_v<numeric_type>) v = std::conj(v);
    dst[ord] = negate ? -v : v;
    for (std::size_t m = rank; m-- != 0;) {
      if (++x[m] != extents[m]) break;
      x[m] = 0;
    }
  }
  return out;
}

/// \throw Exception unless every outer mode of \p in that \p exchange
///        exchanges spans the whole Kramers-union space of its index in
///        \p indices, or is the doublet block \p doublets declares for it:
///        lower bound 0 (a BTAS slice is rebased to zero) and the extent
///        \p extent_of_base gives that space, or `2 (hi - lo)` for a declared
///        doublet block, whose shift must be half that space. Defence in
///        depth for the eval's slice guard: a contiguous block of a union
///        mode (a batch slice, possibly rebased to zero) has an even extent
///        but its halves are not Kramers partners; those of a doublet block
///        (an up block joined with its down partner block) are. A
///        proto-carrying (inner) mode is not checked: it is never a batch
///        axis and is ragged, every cell [up | down] on its own.
template <typename T>
void btas_check_whole_exchanged_modes(
    T const& in, Index::index_vector const& indices,
    container::svector<HalfExchange> const& exchange,
    std::map<std::wstring, std::size_t> const& extent_of_base,
    container::svector<DoubletBlock> const& doublets = {}) {
  auto const& range = in.range();
  for (std::size_t m = 0; m != exchange.size() && m != range.rank(); ++m) {
    if (exchange[m] == HalfExchange::None || m >= indices.size() ||
        indices[m].has_proto_indices())
      continue;
    auto const label = toUtf8(indices[m].full_label());
    auto const lo = range.lobound()[m];
    if (lo != 0)
      throw Exception("btas time reversal: the exchanged Kramers-union mode " +
                      label + " starts at element " + std::to_string(lo) +
                      ", not at the start of its space: the tensor is a "
                      "block of it, whose halves are not Kramers partners");
    auto const it =
        extent_of_base.find(std::wstring(indices[m].space().base_key()));
    if (it == extent_of_base.end())
      throw Exception(
          "btas time reversal: no extent for the space of the "
          "exchanged mode " +
          label);
    auto const extent = static_cast<std::size_t>(range.extent(m));
    if (auto const d = std::ranges::find(doublets, m, &DoubletBlock::mode);
        d != doublets.end()) {
      if (d->lo > d->hi || d->hi > d->shift || 2 * d->shift != it->second ||
          extent != 2 * (d->hi - d->lo))
        throw Exception(
            "btas time reversal: the exchanged Kramers-union mode " + label +
            " of extent " + std::to_string(extent) +
            " is not the doublet block [" + std::to_string(d->lo) + ", " +
            std::to_string(d->hi) + ") + " + std::to_string(d->shift) +
            " of its space of extent " + std::to_string(it->second) +
            " declared for it");
      continue;
    }
    if (extent != it->second)
      throw Exception("btas time reversal: the exchanged Kramers-union mode " +
                      label + " has extent " + std::to_string(extent) +
                      ", not its whole space's " + std::to_string(it->second) +
                      ": the tensor is a block of it, whose halves are not "
                      "Kramers partners");
  }
}

/// \brief Build a \c BackendArrayOps for the BTAS backend from a per-basis-key
/// extent map (see make_extent_array_ops), with the time reversal of a
/// tensor (btas_time_reverse), which exchanges the halves of a whole
/// Kramers-union mode or of a declared doublet block of one
/// (btas_check_whole_exchanged_modes).
///
/// \tparam T the \c btas::Tensor type of the zero arrays
/// \param extent_of_base IndexBasis::base_key() -> the extent of that basis
/// \param doublet_bases the base keys of the Kramers-union spaces declared
///        doublet axes (see make_extent_array_ops)
template <typename T>
[[nodiscard]] BackendArrayOps make_btas_array_ops(
    std::map<std::wstring, std::size_t> extent_of_base,
    std::set<std::wstring> doublet_bases = {}) {
  auto whole = extent_of_base;
  auto aops = make_extent_array_ops(
      std::move(extent_of_base),
      [](container::svector<std::size_t> const& extents) -> ResultPtr {
        T zeros{btas::Range{
            std::vector<std::size_t>(extents.begin(), extents.end())}};
        zeros.fill(typename T::numeric_type{0});
        return eval_result<ResultTensorBTAS<T>>(std::move(zeros));
      },
      std::move(doublet_bases));
  aops.time_reverse =
      [whole = std::move(whole)](
          Result const& operand, Index::index_vector const& indices,
          container::svector<HalfExchange> const& exchange,
          container::svector<DoubletBlock> const& doublets) -> ResultPtr {
    // a doublet block is [up block | down block]: its halves are exchanged
    // as a whole mode's are
    btas_check_whole_exchanged_modes(operand.get<T>(), indices, exchange, whole,
                                     doublets);
    return eval_result<ResultTensorBTAS<T>>(
        btas_time_reverse(operand.get<T>(), exchange));
  };
  return aops;
}

}  // namespace sequant

#endif  // SEQUANT_HAS_BTAS

#endif  // SEQUANT_EVAL_BACKENDS_BTAS_ARRAY_OPS_HPP
