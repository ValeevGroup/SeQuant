#include <SeQuant/core/io/serialization/serialization.hpp>

#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/complex.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/expressions/tensor_power.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/op.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/string.hpp>

#include <cstddef>
#include <string>
#include <utility>
#include <vector>

namespace sequant::io::serialization::v1 {

namespace detail {

template <typename Range>
std::wstring serialize_indices(Range&& indices,
                               const SerializationOptions& options) {
  return join_strings<std::wstring>(indices, L",", [&](const Index& idx) {
    return v1::to_string(idx, options);
  });
}

/// @return the mark of @p variance , empty if it is unspecified
std::wstring variance_mark(SlotVariance variance) {
  switch (variance) {
    case SlotVariance::Contravariant:
      return L"\u02C4";
    case SlotVariance::Covariant:
      return L"\u02C5";
    case SlotVariance::Unspecified:
      break;
  }
  return {};
}

/// like serialize_indices(), with each index preceded by the mark of the
/// variance of its slot, if specified
template <typename Range>
std::wstring serialize_slots(Range&& indices, SlotVarianceList variances,
                             const SerializationOptions& options) {
  std::size_t slot = 0;
  return join_strings<std::wstring>(indices, L",", [&](const Index& idx) {
    return variance_mark(variances[slot++]) + v1::to_string(idx, options);
  });
}

template <typename Range>
std::wstring serialize_ops(const Range& ops,
                           const SerializationOptions& options) {
  return join_strings<std::wstring>(ops, L",", [&](const auto& op) {
    return variance_mark(op.variance()) + v1::to_string(op.index(), options);
  });
}

std::wstring serialize_symm(Symmetry symm, const SerializationOptions&) {
  switch (symm) {
    case Symmetry::Symm:
      return L"S";
    case Symmetry::Antisymm:
      return L"A";
    case Symmetry::Nonsymm:
      return L"N";
  }

  SEQUANT_UNREACHABLE;
}

std::wstring serialize_symm(BraKetSymmetry symm, const SerializationOptions&) {
  switch (symm) {
    case BraKetSymmetry::Conjugate:
      return L"C";
    case BraKetSymmetry::Symm:
      return L"S";
    case BraKetSymmetry::Nonsymm:
      return L"N";
  }

  SEQUANT_UNREACHABLE;
}

std::wstring serialize_symm(ColumnSymmetry symm, const SerializationOptions&) {
  switch (symm) {
    case ColumnSymmetry::Symm:
      return L"S";
    case ColumnSymmetry::Nonsymm:
      return L"N";
  }

  SEQUANT_UNREACHABLE;
}

std::wstring serialize_scalar(const Constant::scalar_type& scalar,
                              const SerializationOptions&) {
  if (scalar == 0) {
    return L"0";
  }

  const auto& real = scalar.real();
  const auto& realNumerator = numerator(real);
  const auto& realDenominator = denominator(real);
  const auto& imag = scalar.imag();
  auto imagNumerator = numerator(imag);
  const auto& imagDenominator = denominator(imag);

  std::string serialized;
  if (realNumerator != 0) {
    serialized += realNumerator.str();

    if (realDenominator != 1) {
      serialized += "/" + realDenominator.str();
    }
  }
  if (imagNumerator != 0) {
    if (!serialized.empty()) {
      if (imagNumerator < 0) {
        serialized += " - i ";
        imagNumerator *= -1;
      } else {
        serialized += " + i ";
      }
    }

    serialized += imagNumerator.str();

    if (imagDenominator != 1) {
      serialized += "/" + imagDenominator.str();
    }
  }

  SEQUANT_ASSERT(!serialized.empty());

  return toUtf16(serialized);
}

std::wstring to_string(Tensor const& tensor,
                       const SerializationOptions& options) {
  return to_string(static_cast<const AbstractTensor&>(tensor), options);
}

std::wstring to_string(const Constant& constant,
                       const SerializationOptions& options) {
  return detail::serialize_scalar(constant.value(), options);
}

std::wstring to_string(const Variable& variable, const SerializationOptions&) {
  return std::wstring(variable.label()) + (variable.conjugated() ? L"^*" : L"");
}

static std::wstring serialize_exponent(const rational& exponent,
                                       const SerializationOptions& options) {
  return L"^(" + serialize_scalar(Constant::scalar_type{exponent}, options) +
         L")";
}

std::wstring to_string(const Power& power,
                       const SerializationOptions& options) {
  std::wstring core;
  const auto& base = power.base();
  // parenthesize bases for Constants and conjugated Variables
  const bool parenthesize_base =
      base->is<Constant>() ||
      (base->is<Variable>() && base->as<Variable>().conjugated());
  if (parenthesize_base) core += L"(";
  core += v1::to_string(*base, options);
  if (parenthesize_base) core += L")";
  core += serialize_exponent(power.exponent(), options);
  if (power.conjugated()) return L"(" + std::move(core) + L")^*";
  return core;
}

std::wstring to_string(const TensorPower& power,
                       const SerializationOptions& options) {
  return v1::to_string(*power.base(), options) +
         serialize_exponent(power.exponent(), options);
}

std::wstring to_string(Product const& prod,
                       const SerializationOptions& options) {
  std::wstring serialized;

  const auto& scal = prod.scalar();
  if (scal != Product::scalar_type{1}) {
    serialized += detail::serialize_scalar(scal, options) + L" ";
  }

  for (std::size_t i = 0; i < prod.size(); ++i) {
    const ExprPtr& current = prod[i];
    bool parenthesize = false;
    if (current->is<Product>() || current->is<Sum>()) {
      parenthesize = true;
      serialized += L"(";
    }

    serialized += to_string(current, options);

    if (parenthesize) {
      serialized += L")";
    }

    if (i + 1 < prod.size()) {
      serialized += L" * ";
    }
  }

  return serialized;
}

std::wstring to_string(Sum const& sum, const SerializationOptions& options) {
  std::wstring serialized;

  for (std::size_t i = 0; i < sum.size(); ++i) {
    const ExprPtr& current = sum[i];

    const bool parenthesize = current->is<Sum>();

    std::wstring current_serialized = to_string(current, options);

    bool is_negative = false;
    if (parenthesize) {
      current_serialized = L"(" + current_serialized + L")";
    } else {
      is_negative = current_serialized.front() == L'-';
    }

    if (i > 0) {
      if (is_negative) {
        serialized += L" - " + current_serialized.substr(1);
      } else {
        serialized += L" + " + current_serialized;
      }
    } else {
      serialized = std::move(current_serialized);
    }
  }
  return serialized;
}

}  // namespace detail

std::wstring to_string(const ExprPtr& expr,
                       const SerializationOptions& options) {
  if (!expr) return {};

  return v1::to_string(*expr, options);
}

std::wstring to_string(const Expr& expr, const SerializationOptions& options) {
  using namespace detail;
  if (expr.is<Tensor>())
    return detail::to_string(expr.as<Tensor>(), options);
  else if (expr.is<FNOperator>())
    return v1::to_string(expr.as<FNOperator>(), options);
  else if (expr.is<BNOperator>())
    return v1::to_string(expr.as<BNOperator>(), options);
  else if (expr.is<Sum>())
    return detail::to_string(expr.as<Sum>(), options);
  else if (expr.is<Product>())
    return detail::to_string(expr.as<Product>(), options);
  else if (expr.is<Constant>())
    return detail::to_string(expr.as<Constant>(), options);
  else if (expr.is<Variable>())
    return detail::to_string(expr.as<Variable>(), options);
  else if (expr.is<Power>())
    return detail::to_string(expr.as<Power>(), options);
  else if (expr.is<TensorPower>())
    return detail::to_string(expr.as<TensorPower>(), options);
  else
    throw Exception(
        expr.type_name() +
        " cannot be serialized; use LaTeX (to_latex or {:l}) if the "
        "type provides it");
}

std::wstring to_string(const ResultExpr& result,
                       const SerializationOptions& options) {
  std::wstring serialized;
  if (result.produces_tensor()) {
    serialized = detail::to_string(result.result_as_tensor(L"?"), options);
  } else {
    serialized = detail::to_string(result.result_as_variable(L"?"), options);
  }

  return serialized + L" = " + v1::to_string(result.expression(), options);
}

std::wstring to_string(const Index& index, const SerializationOptions&) {
  std::wstring serialized(index.label());

  const bool unnamed_instance = index.basis().unnamed_instance().has_value();
  if (index.has_proto_indices() || unnamed_instance) {
    serialized += L"<";
    serialized += join_strings<std::wstring>(
        index.proto_indices(), L",", [](const Index& proto) -> std::wstring {
          std::wstring label(proto.label());
          if (proto.basis().unnamed_instance())
            label += L"<" + proto.basis().instance_suffix() + L">";
          return label;
        });
    if (unnamed_instance) serialized += index.basis().instance_suffix();
    serialized += L">";
  }

  return serialized;
}

std::wstring to_string(AbstractTensor const& tensor,
                       const SerializationOptions& options) {
  const SlotVariances variances = tensor._slot_variances();
  std::wstring serialized(tensor._label());
  serialized +=
      L"{" + detail::serialize_slots(tensor._bra(), variances.bra, options);
  if (tensor._ket_rank() > 0) {
    serialized +=
        L";" + detail::serialize_slots(tensor._ket(), variances.ket, options);
  }
  if (tensor._aux_rank() > 0) {
    if (tensor._ket_rank() == 0) {
      serialized += L";";
    }
    serialized +=
        L";" + detail::serialize_slots(tensor._aux(), variances.aux, options);
  }
  serialized += L"}";

  if (options.annot_symm) {
    serialized += L":" + detail::serialize_symm(tensor._symmetry(), options);
    serialized +=
        L"-" + detail::serialize_symm(tensor._braket_symmetry(), options);
    serialized +=
        L"-" + detail::serialize_symm(tensor._column_symmetry(), options);
  }

  return serialized;
}

std::wstring to_string(Tensor const& tensor,
                       const SerializationOptions& options) {
  return v1::to_string(static_cast<const Expr&>(tensor), options);
}

template <Statistics S>
std::wstring to_string(NormalOperator<S> const& nop,
                       const SerializationOptions& options) {
  std::wstring serialized(nop.label());
  serialized += L"{" + detail::serialize_ops(nop.annihilators(), options);
  if (nop.ncreators() > 0) {
    serialized += L";" + detail::serialize_ops(nop.creators(), options);
  }
  serialized += L"}";

  return serialized;
}

template std::wstring to_string<Statistics::FermiDirac>(
    NormalOperator<Statistics::FermiDirac> const& nop,
    const SerializationOptions& options);
template std::wstring to_string<Statistics::BoseEinstein>(
    NormalOperator<Statistics::BoseEinstein> const& nop,
    const SerializationOptions& options);

}  // namespace sequant::io::serialization::v1
