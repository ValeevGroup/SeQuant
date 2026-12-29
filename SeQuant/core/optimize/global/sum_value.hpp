#ifndef SEQUANT_CORE_OPTIMIZE_GLOBAL_SUM_VALUE_HPP
#define SEQUANT_CORE_OPTIMIZE_GLOBAL_SUM_VALUE_HPP

#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/optimize/fusion/graph.hpp>

#include <cstddef>
#include <optional>
#include <string>
#include <unordered_map>

namespace sequant::opt::detail::global {

/// What a sum is equal to, independent of the order of its summands, of the
/// names of its indices and of a common factor
struct SumValue {
  /// Sums with equal forms (from the same ValueTable) are equal up to scale,
  /// with their open indices identified slot by slot
  std::wstring form;
  /// The open indices in the order of the form, by the kind of slot they are in
  container::svector<Index> bra, ket, aux;
  /// The sum is scale times the value that the form stands for
  Constant::scalar_type scale{1};
};

/// The forms of the sums that are factors within others, each with a number
using SumForms = std::unordered_map<std::wstring, std::size_t>;

/// \returns the value of \p sum, whose open indices and the kinds of slot they
/// are in are those of \p open, or nothing if it can not be told: a summand is
/// not a product of tensors, scalars and sums that have a value, it does not
/// have all open indices, or it uses a proto index of an open one that is not
/// open itself. Equal sums may get different forms if their tensors have
/// symmetries or if very many summands look alike, but different sums never get
/// equal ones
std::optional<SumValue> sum_value(fusion::ValueTable &values, SumForms &forms,
                                  const ExprPtr &sum, const Tensor &open);

}  // namespace sequant::opt::detail::global

#endif  // SEQUANT_CORE_OPTIMIZE_GLOBAL_SUM_VALUE_HPP
