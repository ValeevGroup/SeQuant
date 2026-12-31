#ifndef SEQUANT_EVAL_BACKEND_ARRAY_OPS_HPP
#define SEQUANT_EVAL_BACKEND_ARRAY_OPS_HPP

#include <SeQuant/core/container.hpp>
#include <SeQuant/core/eval/canon_transform.hpp>
#include <SeQuant/core/eval/result.hpp>
#include <SeQuant/core/index.hpp>

#include <cstddef>
#include <cstdint>
#include <functional>
#include <utility>

namespace sequant {

/// \brief One mode of a value that is a doublet block of a Kramers-union
/// space: the elements `[lo, hi)` of the up half joined with the congruent
/// elements `[lo + shift, hi + shift)` of the down half, the up part first
/// (Result::slice_mode_doublet), so the mode has extent `2 (hi - lo)`.
///
/// \details A batch loop over a space whose axes the backend declares
/// doublet axes (BackendArrayOps::axis_doublet_shift) iterates blocks
/// `[lo, hi)` of the up half and slices every mode it slices this way. The
/// halves of such a block are Kramers partners, as those of the whole
/// space are: time reversal exchanges them inside the block.
struct DoubletBlock {
  /// the position of the mode in the value
  std::size_t mode = 0;
  /// the up-half element range `[lo, hi)`
  std::size_t lo = 0, hi = 0;
  /// the element offset of the down block from the up block
  std::size_t shift = 0;

  friend bool operator==(DoubletBlock const&, DoubletBlock const&) = default;
};

/// \brief Backend-provided realizations of the two operations external-axis
/// batching needs but that are backend-specific: constructing a zero
/// destination array and chunking an axis into batches.
///
/// \details The neutral eval layer names only indices (which carry their
/// spaces); the backend (the "user", e.g. mpqc) supplies these closures, so no
/// backend artifact -- a TiledArray tiling has no meaning for, say, an on-disk
/// backend -- ever leaks into the eval layer.
///
/// Tiling is a property of the space, not of any one array, so it is sourced
/// once, backend-side, from the index alone rather than borrowed from whichever
/// array in the DAG carries that axis.
struct BackendArrayOps {
  /// Construct a sufficiently-initialized zero result shaped by \p descriptor
  /// -- a full (unsliced) index list, e.g. a node's \c canon_indices(). The
  /// backend maps each index's space to its own artifact and applies its own
  /// outer/inner split for proto-bearing (nested) indices, so flat-vs-nested
  /// is decided by the descriptor, not by any type reconciliation here.
  /// "Sufficiently initialized" is backend-defined (TA: a World + TiledRange,
  /// zero-filled; a nested result gets empty inner tiles, filled by the
  /// subsequent scatter writes).
  std::function<ResultPtr(container::vector<Index> const& descriptor)>
      make_zeros;

  /// Enumerate the half-open [lo,hi) element ranges chunking \p axis at
  /// ~\p target_batch_size. The backend owns the chunking rule (TA lands on
  /// tile boundaries). Per-space: two indices of one space chunk identically.
  /// For a doublet axis (axis_doublet_shift) the ranges are blocks of the up
  /// half of the space and \p target_batch_size still counts elements of the
  /// whole space: a target of 8 asks for blocks of 4 doublets.
  std::function<container::svector<std::pair<std::size_t, std::size_t>>(
      Index const& axis, std::size_t target_batch_size)>
      axis_batches;

  /// Optional: the doublet shift of \p axis, or 0. Non-zero declares \p axis
  /// an axis over a Kramers-union space [up half | down half] whose batch
  /// loops iterate doublet blocks (DoubletBlock): axis_batches gives blocks
  /// `[lo, hi)` of the up half, and the loop slices a mode as
  /// `[lo, hi)` joined with `[lo + shift, hi + shift)`, `shift` the value
  /// returned (the offset of the down half, half the extent of the space).
  /// Per-space, like axis_batches. Empty, or 0 for an axis: an ordinary
  /// axis, sliced by contiguous blocks. Only the ordered executor slices
  /// doublet blocks; the batched forest evaluator refuses a doublet axis.
  std::function<std::size_t(Index const& axis)> axis_doublet_shift;

  /// \return the doublet shift of \p axis (axis_doublet_shift), 0 if none is
  ///         declared
  [[nodiscard]] std::size_t doublet_shift(Index const& axis) const {
    return axis_doublet_shift ? axis_doublet_shift(axis) : 0;
  }

  /// Optional: like \c make_zeros , but the result is the on-disk form of
  /// the zero value (\c Result::is_on_disk ), to be assembled by
  /// \c write_into_slice without ever being whole in memory. Empty if the
  /// backend cannot.
  std::function<ResultPtr(container::vector<Index> const& descriptor)>
      make_zeros_on_disk;

  /// The time reversal of a value (CanonTransform::time_reversed): the
  /// elementwise conjugate of \p operand with the halves of its modes
  /// exchanged as \p exchange says, one entry per index of \p indices (the
  /// operand's modes, in the order of the canonical indices of its node,
  /// EvalExpr::canon_indices; a backend that lays outer modes out before
  /// inner ones maps them as it maps those indices). A Kramers-union mode is
  /// blocked [up half | down half]; per mode out[up] = in[down] and
  /// out[down] = -in[up] (HalfExchange::Signed) or out[down] = in[up]
  /// (HalfExchange::Unsigned); a mode with HalfExchange::None is left as it
  /// is (a flavoured mode reads the same block of its partner space). What a
  /// union axis IS (its blocking, tiling and half exchange) is the backend's
  /// ("user's") knowledge, so the operation lives here and not in the eval
  /// layer's array backends. Required by any run whose trees hold a node read
  /// as a time-reversal image (BinarizationOptions::
  /// kramers_fold_intermediates, CanonicalizeOptions::
  /// fold_kramers_eval_leaves).
  ///
  /// \p doublets lists the modes of \p operand that are doublet blocks
  /// (DoubletBlock, at most one entry per mode): the slices of a batch loop
  /// over a doublet axis. Such a mode is [up block | down block], its halves
  /// Kramers partners, and is exchanged as a whole mode is. An exchanged
  /// mode that is listed is a doublet block, of extent `2 (hi - lo)`; one
  /// that is not is the whole space. A backend that can check either
  /// refuses an exchanged mode that is neither.
  std::function<ResultPtr(Result const& operand,
                          Index::index_vector const& indices,
                          container::svector<HalfExchange> const& exchange,
                          container::svector<DoubletBlock> const& doublets)>
      time_reverse;

  /// True iff the two batching closures are installed (a batched run requires
  /// them); \c axis_doublet_shift , \c make_zeros_on_disk and
  /// \c time_reverse are optional.
  explicit operator bool() const noexcept {
    return static_cast<bool>(make_zeros) && static_cast<bool>(axis_batches);
  }
};

}  // namespace sequant

#endif  // SEQUANT_EVAL_BACKEND_ARRAY_OPS_HPP
