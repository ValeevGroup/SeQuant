#ifndef SEQUANT_CORE_EXPORT_CONTRACTED_BATCHING_HPP
#define SEQUANT_CORE_EXPORT_CONTRACTED_BATCHING_HPP

#include <SeQuant/core/export/export_node.hpp>
#include <SeQuant/core/index.hpp>

#include <cstddef>
#include <span>
#include <variant>
#include <vector>

namespace sequant {

/// Settings for the selection of the contracted indices to loop over (see
/// select_contracted_batch_indices). The criterion decides which expressions
/// get batched at all.
struct ContractedBatchingOptions {
  /// Batch every expression whose largest intermediate has at least this many
  /// elements
  struct AbsoluteSize {
    double min_elements = 1e9;
  };

  /// Batch every expression whose largest intermediate has more than the given
  /// factor times as many elements as the median (or mean) tensor occurring in
  /// any of the expressions
  struct RelativeSize {
    enum class Baseline { Median, Mean };

    double factor = 1;
    Baseline baseline = Baseline::Median;
  };

  /// Batch the expressions whose estimated peak memory exceeds the best that
  /// can be achieved for the whole set of expressions by the given factor. That
  /// best peak (the floor) is the largest peak of any expression after batching
  /// it over all of its candidate indices, as batching the other expressions
  /// can not lower the overall peak below it.
  /// With first_gap, the expressions with the largest peaks are batched
  /// instead, up to the first point where the next peak is smaller by at least
  /// the factor.
  struct PeakGap {
    double factor = 2;
    bool first_gap = false;
  };

  std::variant<AbsoluteSize, RelativeSize, PeakGap> criterion = AbsoluteSize{};

  /// The maximum number of indices to batch over per expression. The indices
  /// with the largest extents are chosen.
  std::size_t max_batched = 1;
};

/// The outcome for a single expression
struct ContractedBatchingResult {
  /// The indices to batch over (empty if the expression shall not be batched)
  std::vector<Index> indices;
  /// Whether the expression contains a sum (such expressions can't be batched)
  bool has_sum = false;
  /// Whether there are indices that the expression could be batched over
  bool batchable = false;
  /// Estimated peak number of elements without and with batching over all
  /// candidate indices (only determined for the PeakGap criterion)
  double peak = 0;
  double floor = 0;
};

/// Selects, for every expression, the contracted indices to loop over in order
/// to reduce the size of its largest intermediate. The result of the
/// expression is then accumulated over the iterations of that loop, which
/// shrinks the intermediate by the number of batches without increasing the
/// FLOP count.
///
/// The candidate indices are those of the largest intermediate that don't occur
/// in the result. Only expressions that are pure product chains can be batched:
/// the loop body is evaluated once per batch, so every contribution to the
/// result has to depend on the batched index.
///
/// @param trees The expression trees (their roots being the results)
/// @returns One result per tree
std::vector<ContractedBatchingResult> select_contracted_batch_indices(
    std::span<const ExportNode<> *const> trees,
    const ContractedBatchingOptions &options);

}  // namespace sequant

#endif  // SEQUANT_CORE_EXPORT_CONTRACTED_BATCHING_HPP
