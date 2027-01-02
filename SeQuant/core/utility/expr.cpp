#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/basis.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/expressions/abstract_tensor.hpp>
#include <SeQuant/core/expressions/complex.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/reserved.hpp>
#include <SeQuant/core/slotted_index.hpp>
#include <SeQuant/core/space.hpp>
#include <SeQuant/core/utility/expr.hpp>
#include <SeQuant/core/utility/expr_matcher.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/string.hpp>

#include <range/v3/algorithm/all_of.hpp>
#include <range/v3/algorithm/contains.hpp>
#include <range/v3/algorithm/copy.hpp>
#include <range/v3/range/conversion.hpp>
#include <range/v3/view/concat.hpp>
#include <range/v3/view/zip.hpp>

#include <algorithm>
#include <bitset>
#include <climits>
#include <iterator>
#include <optional>
#include <set>
#include <span>
#include <sstream>
#include <string>
#include <type_traits>
#include <utility>

namespace sequant {

// Top-level diff means a diff of the object instance itself without
// regard for any contained subexpressions

template <typename T>
std::string to_string(const Complex<T> &c) {
  std::stringstream stream;

  if (c.imag() == 0) {
    stream << c.real();
  } else if (c.real() == 0) {
    stream << c.imag() << "*i";
  } else if (c.imag() < 0) {
    stream << "(" << c.real() << " - " << (-c.imag()) << "*i)";
  } else {
    stream << "(" << c.real() << " + " << c.imag() << "*i)";
  }

  return stream.str();
}

std::string toplevel_diff(const Constant &lhs, const Constant &rhs) {
  if (lhs == rhs) {
    return {};
  }

  return to_string(lhs.value()) + " vs. " + to_string(rhs.value());
}

std::string toplevel_diff(const Variable &lhs, const Variable &rhs) {
  if (lhs == rhs) {
    return {};
  }

  if (lhs.label() != rhs.label()) {
    return toUtf8(lhs.label()) + " vs. " + toUtf8(rhs.label());
  }

  if (lhs.conjugation_parity() != rhs.conjugation_parity()) {
    auto name = [](ConjugationParity parity) -> std::string {
      switch (parity) {
        case ConjugationParity::Even:
          return "Even";
        case ConjugationParity::Odd:
          return "Odd";
        case ConjugationParity::None:
          return "None";
      }
      SEQUANT_UNREACHABLE;
    };
    return "Conjugation parity differs: " + name(lhs.conjugation_parity()) +
           " vs. " + name(rhs.conjugation_parity());
  }

  return (lhs.conjugated() ? "conjugated"
                           : "non-conjugated" + std::string(" vs. ")) +
         (rhs.conjugated() ? "conjugated" : "non-conjugated");
}

std::string toplevel_diff(const Index &lhs, const Index &rhs);

template <typename LRange, typename RRange>
std::string diff_indices(const LRange &lhs, const RRange &rhs) {
  auto lhs_size = std::distance(std::begin(lhs), std::end(lhs));
  auto rhs_size = std::distance(std::begin(rhs), std::end(rhs));

  if (lhs_size != rhs_size) {
    return std::to_string(lhs_size) + " indices vs. " +
           std::to_string(rhs_size) + " indices";
  }

  auto lhs_it = std::begin(lhs);
  auto rhs_it = std::begin(rhs);

  std::string diff;

  for (std::size_t i = 0; i < static_cast<std::size_t>(lhs_size); ++i) {
    const Index &lhs_idx = *lhs_it++;
    const Index &rhs_idx = *rhs_it++;

    std::string subdiff = toplevel_diff(lhs_idx, rhs_idx);

    if (subdiff.empty()) {
      continue;
    }

    if (!diff.empty()) {
      diff += ", ";
    }

    diff += "#" + std::to_string(i + 1) + ": " + subdiff;
  }

  return diff;
}

std::string diff_spaces(const IndexSpace &lhs, const IndexSpace &rhs) {
  if (lhs == rhs) {
    return {};
  }

  const auto &lhs_attrs = lhs.attr();
  const auto &rhs_attrs = rhs.attr();

  std::stringstream stream;

  using AttrSet = std::bitset<sizeof(std::uint32_t) * CHAR_BIT>;

  if (lhs_attrs.type() != rhs_attrs.type()) {
    stream << "Types differ: " << AttrSet(lhs.type().to_int32()) << " vs. "
           << AttrSet(rhs.type().to_int32());
  } else if (lhs_attrs.qns() != rhs_attrs.qns()) {
    stream << "QNs differ: " << AttrSet(lhs.qns().to_int32()) << " vs. "
           << AttrSet(rhs.qns().to_int32());
  } else if (lhs.base_key() != rhs.base_key()) {
    stream << "Base key differs: " << toUtf8(lhs.base_key()) << " vs. "
           << toUtf8(rhs.base_key());
  } else if (lhs.dimension() != rhs.dimension()) {
    stream << "Size differs: " << std::to_string(lhs.dimension()) << " vs. "
           << std::to_string(rhs.dimension());
  } else {
    SEQUANT_UNREACHABLE;
  }

  SEQUANT_ASSERT(!stream.str().empty());
  return stream.str();
}

std::string toplevel_diff(const Index &lhs, const Index &rhs) {
  if (lhs == rhs) {
    return {};
  }

  if (lhs.full_label() != rhs.full_label()) {
    return toUtf8(lhs.full_label()) + " vs. " + toUtf8(rhs.full_label());
  }

  if (lhs.space() != rhs.space()) {
    // No string representation of spaces, unfortunately
    return "Spaces differ: " + diff_spaces(lhs.space(), rhs.space());
  }

  if (lhs.has_proto_indices() != rhs.has_proto_indices()) {
    return (lhs.has_proto_indices() ? "with" : "without") +
           std::string(" vs. ") +
           (rhs.has_proto_indices() ? "with" : "without") + " proto-indices";
  }

  if (lhs.proto_indices() != rhs.proto_indices()) {
    return "Proto indices differ: " +
           diff_indices(lhs.proto_indices(), rhs.proto_indices());
  }

  // We have run out of ideas of what to check
  SEQUANT_ABORT("Unexpected difference between indices");
}

std::string toplevel_diff(const Tensor &lhs, const Tensor &rhs) {
  if (lhs == rhs) {
    return {};
  }

  if (lhs.label() != rhs.label()) {
    return "Names differ: " + toUtf8(lhs.label()) + " vs. " +
           toUtf8(rhs.label());
  }

  if (lhs.states_code() != rhs.states_code()) {
    return "Core states differ: " + toUtf8(lhs.decorated_label()) + " vs. " +
           toUtf8(rhs.decorated_label());
  }

  if (lhs.num_slots() != rhs.num_slots()) {
    return std::to_string(lhs.num_slots()) + " indices vs. " +
           std::to_string(rhs.num_slots()) + " indices";
  }

  if (lhs.symmetry() != rhs.symmetry()) {
    return "Symmetry differs: " + toUtf8(to_wstring(lhs.symmetry())) + " vs. " +
           toUtf8(to_wstring(rhs.symmetry()));
  }
  if (lhs.column_symmetry() != rhs.column_symmetry()) {
    return "Particle-Symmetry differs: " +
           toUtf8(to_wstring(lhs.column_symmetry())) + " vs. " +
           toUtf8(to_wstring(rhs.column_symmetry()));
  }
  if (lhs.braket_symmetry() != rhs.braket_symmetry()) {
    return "BraKet-Symmetry differs: " +
           toUtf8(to_wstring(lhs.braket_symmetry())) + " vs. " +
           toUtf8(to_wstring(rhs.braket_symmetry()));
  }
  if (lhs.conjugation_symmetry() != rhs.conjugation_symmetry()) {
    auto name = [](ConjugationSymmetry symmetry) -> std::string {
      switch (symmetry) {
        case ConjugationSymmetry::Symm:
          return "Symm";
        case ConjugationSymmetry::Antisymm:
          return "Antisymm";
        case ConjugationSymmetry::Nonsymm:
          return "Nonsymm";
      }
      SEQUANT_UNREACHABLE;
    };
    return "Conjugation symmetry differs: " + name(lhs.conjugation_symmetry()) +
           " vs. " + name(rhs.conjugation_symmetry());
  }

  if (lhs.bra() != rhs.bra()) {
    return "Bra indices differ: " + diff_indices(lhs.bra(), rhs.bra());
  }
  if (lhs.ket() != rhs.ket()) {
    return "Ket indices differ: " + diff_indices(lhs.bra(), rhs.bra());
  }
  if (lhs.aux() != rhs.aux()) {
    return "Aux indices differ: " + diff_indices(lhs.ket(), rhs.ket());
  }

  if (lhs.slot_variances() != rhs.slot_variances()) {
    return "Slot variances differ";
  }

  // Really, this shouldn't produce an empty diff as the objects compare as
  // non-equal but we have run out of ideas of what to check
  SEQUANT_ABORT("Unhandled difference between tensors");
}

std::string toplevel_diff(const TensorPower &lhs, const TensorPower &rhs) {
  if (lhs == rhs) {
    return {};
  }

  if (lhs.exponent() != rhs.exponent()) {
    return "Exponents differ: " + to_string(lhs.exponent()) + " vs. " +
           to_string(rhs.exponent());
  }

  return "Bases differ: " + diff(*lhs.base(), *rhs.base());
}

std::string toplevel_diff(const Sum & /*lhs*/, const Sum & /*rhs*/) {
  // There is no way two Sum objects can be different on the top-level
  return {};
}

std::string toplevel_diff(const Product &lhs, const Product &rhs) {
  if (lhs.scalar() != rhs.scalar()) {
    return "Prefactor differs: " +
           toplevel_diff(Constant(lhs.scalar()), Constant(rhs.scalar()));
  }

  return {};
}

std::string diff(const Expr &lhs, const Expr &rhs) {
  if (lhs == rhs) {
    return {};
  }

  if (lhs.type_id() != rhs.type_id()) {
    return std::string("Types differ: ") + typeid(lhs).name() + " (" +
           std::to_string(lhs.type_id()) + " vs. " + typeid(rhs).name() +
           std::to_string(rhs.type_id());
  }

  auto lhs_begin = std::begin(lhs);
  auto lhs_end = std::end(lhs);
  auto rhs_begin = std::begin(rhs);
  [[maybe_unused]] auto rhs_end = std::end(rhs);

  auto lhs_size = std::distance(lhs_begin, lhs_end);
  auto rhs_size = std::distance(lhs_begin, lhs_end);

  if (lhs_size != rhs_size) {
    return "Sizes differ: " + std::to_string(lhs_size) + " vs. " +
           std::to_string(rhs_size);
  }

  std::string diff_str;

  for (std::size_t i = 0; i < static_cast<std::size_t>(lhs_size); ++i) {
    const Expr &lhs_nested = *(*lhs_begin++);
    const Expr &rhs_nested = *(*rhs_begin++);

    std::string nested_diff = diff(lhs_nested, rhs_nested);

    if (nested_diff.empty()) {
      continue;
    }

    if (diff_str.empty()) {
      diff_str += "Subexpression diff begin:\n";
    }

    diff_str +=
        "Sub-Expr #" + std::to_string(i + 1) + ":\n" + nested_diff + "\n";
  }

  if (!diff_str.empty()) {
    diff_str += "Subexpression diff end";
    return diff_str;
  }

  if (lhs.is<Sum>()) {
    diff_str = toplevel_diff(lhs.as<Sum>(), rhs.as<Sum>());
  } else if (lhs.is<Product>()) {
    diff_str = toplevel_diff(lhs.as<Product>(), rhs.as<Product>());
  } else if (lhs.is<Tensor>()) {
    diff_str = toplevel_diff(lhs.as<Tensor>(), rhs.as<Tensor>());
  } else if (lhs.is<TensorPower>()) {
    diff_str = toplevel_diff(lhs.as<TensorPower>(), rhs.as<TensorPower>());
  } else if (lhs.is<Constant>()) {
    diff_str = toplevel_diff(lhs.as<Constant>(), rhs.as<Constant>());
  } else if (lhs.is<Variable>()) {
    diff_str = toplevel_diff(lhs.as<Variable>(), rhs.as<Variable>());
  } else {
    SEQUANT_ABORT("Unhandled expression type");
  }

  return diff_str;
}

#define SEQUANT_EXPR_INVALID(message) \
  if (msg) {                          \
    *msg = message;                   \
  }                                   \
  return false;

namespace {

/// Counts every index occurrence in @p expr, treating a proto-index of a
/// composite (CSV) index as an occurrence of that (bare) index in addition to
/// counting the composite index itself. The recursion descends through
/// Products/Sums down to the Tensor leaves; the indices of a TensorPower are
/// those of its base.
container::map<Index, std::size_t> index_occurrence_counts(const Expr &expr) {
  container::map<Index, std::size_t> counts;
  auto visit = [&counts](const Expr &e, auto &self) -> void {
    if (e.is<TensorPower>()) {
      self(*e.as<TensorPower>().base(), self);
    } else if (e.is<Tensor>()) {
      for (const Index &ix : e.as<Tensor>().const_braketaux()) {
        ++counts[ix];
        for (const Index &p : ix.proto_indices()) ++counts[p];
      }
    } else if (!e.is_atom()) {
      for (const ExprPtr &sub : e) self(*sub, self);
    }
  };
  visit(expr, visit);
  return counts;
}

/// The proto-aware external-index set of a term: those indices whose total
/// occurrence count (slot appearances + proto-index appearances, see
/// index_occurrence_counts) is odd. Unlike the slot-only get_unique_indices,
/// this set is invariant across the summands of a proto-indexed (CSV) residual
/// -- where a given occ index may appear standalone in one term and only inside
/// a composite's proto-index list in another -- so comparing it does not
/// spuriously flag "inconsistent external indices in sum".
container::set<Index> proto_aware_externals(
    const container::map<Index, std::size_t> &counts) {
  container::set<Index> ext;
  for (const auto &[ix, n] : counts)
    if (n % 2 == 1) ext.insert(ix);
  return ext;
}

/// A proto-indexed (CSV) summand carries occ indices both as tensor slots
/// and inside composite indices' proto-index lists; the slot-only
/// get_unique_indices is then not invariant across summands and
/// false-positives in has_uniform_externals. Detected from the reference
/// (first) summand.
bool is_proto_indexed(const Sum &sum) {
  const auto ref_counts = index_occurrence_counts(*sum.summand(0));
  return std::ranges::any_of(
      ref_counts, [](const auto &kv) { return kv.first.has_proto_indices(); });
}

/// @return whether all summands of @p sum have the same external indices,
/// compared as proto-aware externals if is_proto_indexed(sum)
bool has_uniform_externals(const Sum &sum) {
  if (is_proto_indexed(sum)) {
    const container::set<Index> ref =
        proto_aware_externals(index_occurrence_counts(*sum.summand(0)));
    return std::ranges::all_of(sum.summands(), [&ref](const ExprPtr &s) {
      return proto_aware_externals(index_occurrence_counts(*s)) == ref;
    });
  }

  auto extractor = [](const ExprPtr &expr) { return get_unique_indices(expr); };

  const IndexGroups<> ref = extractor(sum.summand(0));

  auto compare = [&ref](const IndexGroups<> &grps) {
    const bool bra_ok = std::ranges::is_permutation(ref.bra, grps.bra);
    const bool ket_ok = std::ranges::is_permutation(ref.ket, grps.ket);
    const bool aux_ok = std::ranges::is_permutation(ref.aux, grps.aux);

    if (bra_ok && ket_ok && aux_ok) {
      return true;
    }

    if (aux_ok && !bra_ok && !ket_ok) {
      // Bra and ket indices might have been swapped in case of braket
      // symmetry Let's just allow for that here without explicitly checking
      // the summand's symmetry
      auto combined_ref = ranges::views::concat(ref.bra, ref.ket);
      auto combined_cmp = ranges::views::concat(grps.bra, grps.ket);

      return std::ranges::is_permutation(combined_ref, combined_cmp);
    }

    return false;
  };

  return std::ranges::all_of(sum.summands(), compare, extractor);
}

/// Checks the terms of the rhs of @p result: the summands of a Sum, which may
/// broadcast, or else the rhs itself. Each term must supply a subset of the
/// result's indices and every one of its aux indices, and the terms together
/// all of them. A result index is never contracted, so a term that uses it in
/// several slots supplies it. The (anti)symmetrizers of the terms are
/// disregarded. Bra and ket indices are pooled, since a bra-ket symmetric term
/// may present them swapped. A broadcast term whose only non-scalar factor is
/// a tensor is broadcast as is, so it cannot trace over an index.
/// @param terms the terms of the rhs, each valid
/// @param is_sum whether @p terms are the summands of a Sum (for the messages)
bool is_valid_terms(const ResultExpr &result, std::span<const ExprPtr> terms,
                    bool is_sum, std::string *msg) {
  const std::string term_name = is_sum ? "Summand" : "Rhs";
  const auto n_result_indices = static_cast<std::size_t>(std::ranges::count_if(
      result.indices(), [](const Index &idx) { return idx.nonnull(); }));
  const auto result_braket = ranges::views::concat(result.bra(), result.ket());
  container::set<Index> covered;
  for (const ExprPtr &t : terms) {
    const ExprPtr term = detail::without_symmetrizers(t);
    const IndexGroups<> externals = get_unique_indices(term);

    auto check = [&](const Index &idx, const auto &allowed) {
      if (!ranges::contains(allowed, idx)) {
        SEQUANT_EXPR_INVALID(term_name + " index " + toUtf8(idx.full_label()) +
                             " is not an index of the result");
      }
      return true;
    };
    for (const Index &idx :
         ranges::views::concat(externals.bra, externals.ket)) {
      if (!check(idx, result_braket)) return false;
    }
    for (const Index &idx : externals.aux) {
      if (!check(idx, result.aux())) return false;
    }

    const auto supplied = detail::supplied_result_indices(result, *term);
    // broadcast is over bra and ket modes only
    for (const Index &idx : result.aux()) {
      if (idx.nonnull() && !supplied.contains(idx)) {
        SEQUANT_EXPR_INVALID(term_name + " does not supply result aux index " +
                             toUtf8(idx.full_label()));
      }
    }

    if (is_sum && supplied.size() != n_result_indices) {
      // a broadcast term is evaluated as is: a lone tensor cannot take its
      // trace
      const Expr *lone = term.get();
      if (term->is<Product>()) {
        lone = nullptr;
        std::size_t n_nonscalar = 0;
        for (const ExprPtr &factor : term->as<Product>().factors()) {
          if (factor->is_scalar()) continue;
          lone = factor.get();
          ++n_nonscalar;
        }
        if (n_nonscalar != 1) lone = nullptr;
      }
      if (lone && lone->is<AbstractTensor>()) {
        const auto slot_indices =
            get_used_indices<container::set<Index>,
                             SlotType::Bra | SlotType::Ket | SlotType::Aux>(
                *lone);
        for (const Index &idx : get_used_indices(*lone)) {
          if (!ranges::contains(result.indices(), idx)) {
            SEQUANT_EXPR_INVALID(
                term_name +
                (slot_indices.contains(idx) ? " traces over index "
                                            : " depends on protoindex ") +
                toUtf8(idx.full_label()) + " and cannot be broadcast");
          }
        }
      }
    }
    covered.insert(supplied.begin(), supplied.end());
  }

  for (const Index &idx :
       ranges::views::concat(result.bra(), result.ket(), result.aux())) {
    if (!covered.contains(idx)) {
      SEQUANT_EXPR_INVALID(
          "Result index " + toUtf8(idx.full_label()) +
          (is_sum ? " appears in no summand" : " does not appear in the rhs"));
    }
  }

  return true;
}

}  // namespace

bool is_valid(const ExprPtr &expr, std::string *msg) {
  if (!expr) {
    SEQUANT_EXPR_INVALID("Expression is null");
  }

  return is_valid(*expr, msg);
}

bool is_valid(const Expr &expr, std::string *msg) {
  if (!expr.is_atom()) {
    // Validate children first
    for (const ExprPtr &current : expr) {
      if (!is_valid(current, msg)) {
        return false;
      }
    }
  }

  if (expr.is<Variable>()) {
    // Nothing to validate
  } else if (expr.is<Constant>()) {
    const Constant &c = expr.as<Constant>();
    if (denominator(c.value().real()) == 0) {
      SEQUANT_EXPR_INVALID("Denominator of real part of constant is zero");
    }
    if (denominator(c.value().imag()) == 0) {
      SEQUANT_EXPR_INVALID("Denominator of imaginary part of constant is zero");
    }
  } else if (expr.is<Tensor>()) {
    // Nothing to validate
  } else if (expr.is<Product>()) {
    const Product &prod = expr.as<Product>();
    auto factor = prod.scalar();

    if (denominator(factor.real()) == 0) {
      SEQUANT_EXPR_INVALID(
          "Denominator of real part of product factor is zero");
    }
    if (denominator(factor.imag()) == 0) {
      SEQUANT_EXPR_INVALID(
          "Denominator of imaginary part of product factor is zero");
    }

    // Check that indices don't appear more than 2 times
    container::map<Index, std::size_t> index_counter;
    for (const ExprPtr &factor : prod.factors()) {
      IndexGroups<> indices = get_unique_indices(*factor);
      for (const Index &idx :
           ranges::views::concat(indices.bra, indices.ket, indices.aux)) {
        index_counter[idx] += 1;
      }
    }

    for (const auto &[idx, count] : index_counter) {
      if (count > 2) {
        SEQUANT_EXPR_INVALID("Index " + toUtf8(idx.full_label()) +
                             " appears more than 2 times");
      }
    }
  } else if (expr.is<Sum>()) {
    if (!has_uniform_externals(expr.as<Sum>())) {
      SEQUANT_EXPR_INVALID("Inconsistent external indices in sum");
    }
  } else if (expr.is<Power>()) {
    // A Power (base^exponent) is valid iff its base is valid; the exponent is a
    // rational and is always well-formed. Power is atomic (it exposes no
    // subexpressions to the children loop above), so validate the base here.
    if (!is_valid(expr.as<Power>().base(), msg)) return false;
  } else if (expr.is<TensorPower>()) {
    if (!is_valid(expr.as<TensorPower>().base(), msg)) return false;
  } else if (expr.is<RealPart>() || expr.is<ImagPart>()) {
    // the wrapped expression, the only child, is validated above
    const IndexGroups<> open = get_unique_indices(expr.front());
    if (!open.bra.empty() || !open.ket.empty() || !open.aux.empty()) {
      SEQUANT_EXPR_INVALID(
          "Real or imaginary part of an expression that is not a scalar");
    }
  } else {
    SEQUANT_ASSERT(false, "Unsupported expression type in is_valid");
  }

  return true;
}

bool is_valid(const ResultExpr &expr, std::string *msg) {
  // TODO: check whether specified symmetries of result are fulfilled in the rhs
  // expression
  const ExprPtr &rhs = expr.expression();
  if (!rhs->is<Sum>()) {
    if (!is_valid(rhs, msg)) return false;
    return is_valid_terms(expr, std::span(&rhs, 1), /*is_sum=*/false, msg);
  }

  // validated as is_valid(Expr) does, except that the summands may broadcast
  const Sum &sum = rhs->as<Sum>();
  for (const ExprPtr &summand : sum.summands()) {
    if (!is_valid(summand, msg)) {
      return false;
    }
  }
  // a proto-indexed sum does not broadcast
  if (!has_uniform_externals(sum) && is_proto_indexed(sum)) {
    SEQUANT_EXPR_INVALID("Inconsistent external indices in sum");
  }
  return is_valid_terms(expr, sum.summands(), /*is_sum=*/true, msg);
}

#undef SEQUANT_EXPR_INVALID

ExprPtr transform_expr(const ExprPtr &expr,
                       const container::map<Index, Index> &index_replacements,
                       Constant::scalar_type scaling_factor) {
  return transform_expr(*expr, index_replacements, scaling_factor);
}

ExprPtr transform_expr(const Expr &expr,
                       const container::map<Index, Index> &index_replacements,
                       Constant::scalar_type scaling_factor) {
  // a scalar Power's base is a Constant or Variable: it carries no indices
  if (expr.is<Constant>() || expr.is<Variable>() || expr.is<Power>()) {
    if (scaling_factor != 1) {
      return ex<Constant>(scaling_factor) * expr.clone();
    }

    return expr.clone();
  }

  auto transform_tensor = [&index_replacements](const Expr &tensor) -> ExprPtr {
    ExprPtr result = tensor.clone();
    auto &result_tensor = result->as<AbstractTensor>();
    transform_indices(result_tensor, index_replacements);
    return result;
  };

  auto transform_product = [&transform_tensor, &scaling_factor,
                            &index_replacements](const Product &product) {
    auto result = std::make_shared<Product>();
    result->scale(product.scalar());
    for (auto &&term : product) {
      if (term->is<AbstractTensor>()) {
        result->append(1, transform_tensor(*term));
      } else if (term->is<Variable>() || term->is<Constant>() ||
                 term->is<Power>()) {
        result->append(1, term->clone());
      } else if (term->is<Sum>() || term->is<Product>() ||
                 term->is<RealPart>() || term->is<ImagPart>()) {
        result->append(1, transform_expr(term, index_replacements),
                       Product::Flatten::No);
      } else {
        throw Exception("Invalid Expr type in transform_product: " +
                        term->type_name());
      }
    }
    result->scale(scaling_factor);
    return result;
  };

  if (expr.is<AbstractTensor>()) {
    auto result = transform_tensor(expr);
    if (scaling_factor != 1) {
      result = result * ex<Constant>(scaling_factor);
    }
    return result;
  } else if (expr.is<Product>()) {
    auto result = transform_product(expr.as<Product>());
    return result;
  } else if (expr.is<Sum>()) {
    auto result = std::make_shared<Sum>();
    for (auto &term : expr) {
      result->append(transform_expr(term, index_replacements, scaling_factor));
    }
    return result;
  } else if (expr.is<RealPart>() || expr.is<ImagPart>()) {
    // a projection is not linear over a complex scalar, so the scaling factor
    // stays outside of it
    ExprPtr inner = transform_expr(expr.front(), index_replacements);
    ExprPtr result = expr.is<RealPart>() ? ex<RealPart>(std::move(inner))
                                         : ex<ImagPart>(std::move(inner));
    if (scaling_factor != 1) {
      result = ex<Constant>(scaling_factor) * result;
    }
    return result;
  } else {
    throw Exception("Invalid Expr type in transform_expr: " + expr.type_name());
  }
}

namespace {

/// drop_terms_with_disjoint_kronecker() for a subexpression
/// @param permuted the indices of the index-permuting operators of the
/// products that @p expression is nested in
/// @return true if @p expression was changed
bool drop_terms_with_disjoint_kronecker(
    ExprPtr &expression, const container::svector<Index> &permuted) {
  auto const vanishing_delta = [](const Expr &e, auto const &permuted) {
    if (!e.is<Tensor>()) return false;
    const auto &t = e.as<Tensor>();
    return t.label() == reserved::kronecker_label() &&
           disjoint(t.bra()[0].space(), t.ket()[0].space()) &&
           !ranges::contains(permuted, t.bra()[0]) &&
           !ranges::contains(permuted, t.ket()[0]);
  };
  auto const set_to_zero = [&expression]() {
    expression = ex<Constant>(0);
    return true;
  };

  if (expression->is<Sum>()) {
    bool changed = false;
    Sum result{};
    for (ExprPtr &term : expression.as<Sum>()) {
      const bool term_changed =
          drop_terms_with_disjoint_kronecker(term, permuted);
      changed |= term_changed;
      if (!term_changed || !term->is_zero()) result.append(term);
    }
    if (!changed) return false;
    if (result.empty()) return set_to_zero();
    // a new Sum: another expression may hold this one
    expression = ex<Sum>(std::move(result));
    return true;
  }

  if (expression->is<Product>()) {
    // an operator anywhere in this product, its nested factors included, is
    // taken to permute the indices of all of it
    auto permuted_here = permuted;
    expression->visit(
        [&permuted_here](const ExprPtr &e) {
          if (!e.is<Tensor>()) return;
          const auto &t = e.as<Tensor>();
          if (reserved::is_symmetrizer_label(t.label()) ||
              t.label() == reserved::transposition_label())
            ranges::copy(t.const_braketaux(),
                         std::back_inserter(permuted_here));
        },
        true);
    bool changed = false;
    for (ExprPtr &factor : expression.as<Product>().factors()) {
      if (vanishing_delta(*factor, permuted_here)) return set_to_zero();
      if ((factor->is<Sum>() || factor->is<Product>()) &&
          drop_terms_with_disjoint_kronecker(factor, permuted_here)) {
        if (factor->is_zero()) return set_to_zero();
        changed = true;
      }
    }
    return changed;
  }

  return vanishing_delta(*expression, permuted) && set_to_zero();
}

/// @return true if pop_tensor(@p expression, @p label) would find a tensor,
/// i.e. one labeled @p label is reached through Sums and Products
bool has_poppable_tensor(const Expr &expression, std::wstring_view label) {
  if (expression.is<Sum>() || expression.is<Product>()) {
    for (const ExprPtr &e : expression) {
      if (has_poppable_tensor(*e, label)) return true;
    }
    return false;
  }
  return expression.is<Tensor>() && expression.as<Tensor>().label() == label;
}

}  // namespace

void drop_terms_with_disjoint_kronecker(ExprPtr &expression) {
  if (expression) drop_terms_with_disjoint_kronecker(expression, {});
}

std::optional<ExprPtr> pop_tensor(ExprPtr &expression,
                                  std::wstring_view label) {
  std::optional<ExprPtr> tensor;

  if (expression->is<Sum>()) {
    Sum result{};

    for (ExprPtr &term : expression.as<Sum>()) {
      std::optional<ExprPtr> popped = pop_tensor(term, label);
      if (!tensor.has_value()) {
        tensor = popped;
      }
      SEQUANT_ASSERT(tensor == popped);

      result.append(std::move(term));
    }

    expression.as<Sum>() = std::move(result);

    return tensor;
  }

  if (expression->is<Product>()) {
    Product result;
    result.scale(expression.as<Product>().scalar());

    for (ExprPtr &factor : expression.as<Product>().factors()) {
      std::optional<ExprPtr> popped = pop_tensor(factor, label);
      if (!tensor.has_value()) {
        tensor = popped;
      }
      SEQUANT_ASSERT(!popped.has_value() || tensor == popped);

      if (!factor.is<Constant>() || !factor.as<Constant>().is_zero()) {
        result.append(1, std::move(factor), Product::Flatten::No);
      }
    }

    if (result.size() > 1 || (result.size() == 1 && result.scalar() != 1)) {
      expression.as<Product>() = std::move(result);
    } else if (result.size() == 1) {
      expression = std::move(result.factor(0));
    } else {
      expression = ex<Constant>(0);
    }

    return tensor;
  }

  if (expression->is<Tensor>()) {
    if (expression.as<Tensor>().label() == label) {
      tensor = expression;
      expression = ex<Constant>(0);
    }

    return tensor;
  }

  // the base of a TensorPower is not a factor of the expression
  if (expression->is_scalar() || expression->is<TensorPower>()) {
    return tensor;
  }

  throw Exception("Unhandled expression type in pop_tensor");
}

std::optional<ExprPtr> pop_symmetrizer(ExprPtr &expression) {
  std::optional<ExprPtr> symmetrizer =
      pop_tensor(expression, reserved::symm_label());

  if (!symmetrizer.has_value()) {
    symmetrizer = pop_tensor(expression, reserved::antisymm_label());
  }

  return symmetrizer;
}

std::optional<ExprPtr> pop_symmetrizer(ResultExpr &expression) {
  return pop_symmetrizer(expression.expression());
}

void push_symmetrizer(ResultExpr &expression,
                      std::optional<ExprPtr> symmetrizer) {
  if (symmetrizer.has_value()) {
    expression.expression() =
        ex<Product>(ExprPtrList{std::move(symmetrizer.value()),
                                std::move(expression.expression())},
                    Product::Flatten::No);
  }
}

bool has_symmetrizer(const ExprPtr &expression) {
  bool contains_symmetrizer = false;
  expression->visit(
      [&contains_symmetrizer](const ExprPtr &expr) {
        // Symmetrizer operators are represented as tensors with a reserved name
        if (expr.is<Tensor>() &&
            expr.as<Tensor>().label() == reserved::symm_label()) {
          contains_symmetrizer = true;
        }
      },
      true);

  return contains_symmetrizer;
}

namespace {

ExprPtr result_symmetrization(
    std::wstring_view precursor_name,
    const IndexGroups<container::svector<Index>> &externals,
    const Tensor &ref) {
  SEQUANT_ASSERT(externals.bra.size() == externals.ket.size());

  // Note: we're only symmetrizing over bra-ket, not over auxiliary indices
  ExprPtr symmetrization = ex<Sum>(ExprPtrList{});
  for (std::size_t i = 0; i < externals.bra.size(); ++i) {
    container::svector<Index> sym_bra;
    container::svector<Index> sym_ket;

    for (std::size_t j = 0; j < externals.ket.size(); ++j) {
      sym_bra.push_back(externals.bra[(i + j) % externals.bra.size()]);
      sym_ket.push_back(externals.ket[(i + j) % externals.ket.size()]);
    }

    const SlotVariances variances =
        ref.slot_variances_of(sym_bra, sym_ket, externals.aux);
    // the precursor is what the result is, up to the symmetrization: it has
    // the traits and the core states of the result
    Tensor precursor =
        ref.with_slots(bra(std::move(sym_bra)), ket(std::move(sym_ket)),
                       aux(externals.aux), variances);
    precursor.set_label(std::wstring(precursor_name));
    symmetrization +=
        rational(1, externals.bra.size()) * ex<Tensor>(std::move(precursor));
  }

  return symmetrization;
}

}  // namespace

ExprPtr result_symmetrization(const Tensor &result,
                              std::wstring_view precursor_name) {
  SEQUANT_ASSERT(result.bra_rank() == result.ket_rank());

  IndexGroups<container::svector<Index>> externals;
  for (const auto [bra, ket] : ranges::views::zip(result.bra(), result.ket())) {
    externals.bra.push_back(bra);
    externals.ket.push_back(ket);
  }

  return result_symmetrization(precursor_name, externals, result);
}

ExprPtr result_symmetrization(const ResultExpr &result,
                              std::wstring_view precursor_name) {
  IndexGroups<container::svector<Index>> externals;
  for (const auto &[bra, ket] :
       result.index_particle_grouping<std::pair<Index, Index>>()) {
    externals.bra.push_back(bra);
    externals.ket.push_back(ket);
  }

  return result_symmetrization(precursor_name, externals,
                               result.result_as_tensor());
}

container::set<Index> detail::supplied_result_indices(const ResultExpr &result,
                                                      const Expr &term) {
  const auto used =
      get_used_indices<container::set<Index>,
                       SlotType::Bra | SlotType::Ket | SlotType::Aux>(term);
  container::set<Index> supplied;
  for (const Index &idx : result.indices()) {
    if (used.contains(idx)) supplied.insert(idx);
  }
  return supplied;
}

ExprPtr detail::without_symmetrizers(const ExprPtr &expression) {
  if (!has_poppable_tensor(*expression, reserved::antisymm_label()) &&
      !has_poppable_tensor(*expression, reserved::symm_label())) {
    return expression;
  }
  ExprPtr result = expression.clone();
  pop_tensor(result, reserved::antisymm_label());
  pop_tensor(result, reserved::symm_label());
  return result;
}

namespace {

/// @param expr an expression
/// @param[in,out] summed the indices that are summed within @p expr are
/// appended: those in two slots of a product, or of one tensor
/// @return the indices in the slots of @p expr that are not summed within it
container::svector<Index> free_indices(const Expr &expr,
                                       container::svector<Index> &summed) {
  container::svector<Index> free;
  auto add = [&free, &summed](const Index &idx) {
    if (ranges::contains(summed, idx)) return;
    if (auto it = std::ranges::find(free, idx); it != free.end()) {
      free.erase(it);
      summed.push_back(idx);
    } else {
      free.push_back(idx);
    }
  };
  if (expr.is<AbstractTensor>()) {
    for (const Index &idx : slots(expr.as<AbstractTensor>()))
      if (idx.nonnull()) add(idx);
  } else if (expr.is<Sum>()) {
    for (const ExprPtr &summand : expr.as<Sum>().summands())
      for (const Index &idx : free_indices(*summand, summed))
        if (!ranges::contains(free, idx)) free.push_back(idx);
  } else if (expr.is<Product>()) {
    for (const ExprPtr &factor : expr.as<Product>().factors())
      for (const Index &idx : free_indices(*factor, summed)) add(idx);
  }
  return free;
}

/// @param dummies indices to rename
/// @param replacements replacements of other indices
/// @param idxfac makes the fresh indices
/// @return @p replacements plus a fresh index for each of @p dummies, whose
/// protoindices are replaced as the result says
container::map<Index, Index> fresh_dummies(
    const container::svector<Index> &dummies,
    container::map<Index, Index> replacements, IndexFactory &idxfac) {
  for (const Index &dummy : dummies)
    replacements.emplace(dummy, idxfac.make(dummy));
  for (const Index &dummy : dummies) {
    if (!dummy.has_proto_indices()) continue;
    Index image = replacements.at(dummy);
    image.transform_proto_indices(replacements);
    replacements.at(dummy) = std::move(image);
  }
  return replacements;
}

}  // namespace

ExprPtr &replace(ExprPtr &expr, const ExprMatcher &target,
                 const Expr &replacement) {
  if (!target.expr().is_atom()) {
    throw Exception(
        "Replacement of composite expressions is not yet implemented");
  }

  container::svector<std::size_t> index_mapping;
  if (target.expr().is<AbstractTensor>()) {
    // Figure out which indices are being reused between target and replacement
    // (those are the ones we might need to perform replacements on)
    auto target_slots = slots(target.expr().as<AbstractTensor>());
    auto replacement_indices = get_used_indices(replacement);

    for (const auto &[i, slot] : ranges::views::enumerate(target_slots)) {
      const Index &idx = slot;
      if (!idx.nonnull()) {
        continue;
      }

      if (std::ranges::find(replacement_indices, idx) !=
          replacement_indices.end()) {
        index_mapping.emplace_back(i);
      }
    }
  }

  if (*expr == target) {
    expr = replacement.clone();
  } else {
    // the indices that are summed within the replacement: every match needs
    // its own, different from the indices of the expression. Those of an
    // (anti)symmetrizer are not summed with the rest
    container::svector<Index> replacement_dummies;
    std::set<Index, Index::LabelCompare> used_indices;
    {
      container::svector<Index> summed;
      free_indices(*detail::without_symmetrizers(replacement.clone()), summed);
      container::svector<Index> target_indices;
      if (target.expr().is<AbstractTensor>())
        for (const Index &idx : slots(target.expr().as<AbstractTensor>()))
          target_indices.push_back(idx);
      for (const Index &idx : summed)
        if (!ranges::contains(target_indices, idx))
          replacement_dummies.push_back(idx);
      if (!replacement_dummies.empty()) {
        for (const Index &idx : get_used_indices(replacement))
          used_indices.insert(idx);
        for (const Index &idx : get_used_indices(*expr))
          used_indices.insert(idx);
      }
    }
    IndexFactory idxfac(
        [&used_indices](const Index &idx) {
          return !used_indices.contains(idx);
        },
        1);

    expr->visit(
        [&](ExprPtr &current) {
          if (*current == target) {
            ExprPtr repl;

            if (index_mapping.empty() && replacement_dummies.empty()) {
              repl = replacement.clone();
            } else if (index_mapping.empty()) {
              repl = transform_expr(
                  replacement, fresh_dummies(replacement_dummies, {}, idxfac));
            } else {
              // Ensure that all indices shared between target and replacement
              // will also be shared with current and the actual replacement we
              // want to use for it (this becomes relevant if cmp compares only
              // equivalence instead of equality)
              SEQUANT_ASSERT(current->is<AbstractTensor>());
              SEQUANT_ASSERT(target.expr().is<AbstractTensor>());

              const auto &current_tensor = current->as<AbstractTensor>();
              const auto &target_tensor = target.expr().as<AbstractTensor>();

              SEQUANT_ASSERT(num_slots(current_tensor) ==
                             num_slots(target_tensor));

              auto current_slots = slots(current_tensor);
              auto target_slots = slots(target_tensor);

              container::map<Index, Index> replacements;
              for (std::size_t i : index_mapping) {
                const Index &target_idx = target_slots[i];
                const Index &current_idx = current_slots[i];
                if (target_idx != current_idx) {
                  replacements[target_idx] = current_idx;
                }
              }

              repl = transform_expr(
                  replacement, fresh_dummies(replacement_dummies,
                                             std::move(replacements), idxfac));
            }

            current = std::move(repl);
          }
        },
        /*only_atoms*/ true);
  }

  return expr;
}

ResultExpr &replace(ResultExpr &expr, const ExprMatcher &target,
                    const Expr &replacement) {
  const IndexGroups<> externals_before = get_unique_indices(expr.expression());

  replace(expr.expression(), target, replacement);

  // We have to check whether the external indices have been modified by the
  // replacement and if they did, adapt the indices in the result. The
  // comparison is against the externals before the replacement (instead of
  // the result's indices) since the result need not coincide with what
  // get_unique_indices deduces (e.g. in the presence of antisymmetrizers).
  IndexGroups<> externals = get_unique_indices(expr.expression());

  if (!std::ranges::equal(externals.bra, externals_before.bra) ||
      !std::ranges::equal(externals.ket, externals_before.ket) ||
      !std::ranges::equal(externals.aux, externals_before.aux)) {
    // Externals have changed -> update result
    // TODO: Is retaining result symmetry a reasonable thing to do? Generally
    // speaking, replacements could also change the result symmetry so in
    // principle we'd need a way to deduce result symmetry.
    // an index that is still external brings the variance of its slot; like
    // the symmetries, the other slots keep theirs
    SlotVariances variances;
    if (const SlotVariances old = expr.slot_variances(); old.specified()) {
      auto follow = [&expr](const auto &indices, SlotVarianceList kept) {
        SlotVarianceList result;
        std::size_t ordinal = 0;
        for (const Index &index : indices) {
          SlotVariance variance = kept[ordinal];
          for (const IndexSlot slot : expr.slots())
            if (slot.index() == index) {
              variance = slot.variance();
              break;
            }
          if (variance != SlotVariance::Unspecified)
            result.set(ordinal, variance);
          ++ordinal;
        }
        return result;
      };
      variances = {.bra = follow(externals.bra, old.bra),
                   .ket = follow(externals.ket, old.ket),
                   .aux = follow(externals.aux, old.aux)};
    }
    expr =
        ResultExpr(bra(std::move(externals.bra)), ket(std::move(externals.ket)),
                   aux(std::move(externals.aux)), expr.symmetry(),
                   expr.braket_symmetry(), expr.column_symmetry(),
                   expr.has_label() ? std::optional<std::wstring>(expr.label())
                                    : std::nullopt,
                   std::move(expr.expression()));
    expr.set_slot_variances(variances);
  }

  return expr;
}

namespace {

/// a slot that holds an index that is not summed over
struct OpenSlot {
  SlotVariance variance;
  /// the SlotType of the slot; the union of those of the summands of a Sum
  std::underlying_type_t<SlotType> types;
};

/// the slots that hold each index that is not summed over
using OpenSlots = container::map<Index, container::svector<OpenSlot, 2>>;

/// @return true if the sum over an index of @p field in slots @p a and @p b
/// does not depend on the basis: the slots have opposite variances and,
/// unless the field is real, one is a bra slot and the other is a ket slot,
/// so that one of the two transforms as the complex conjugate of the other.
/// An aux slot is array-like and does not tell whether it is conjugated, so
/// a pair with one is only held to the variances
bool invariant_sum(const OpenSlot &a, const OpenSlot &b, Field field) {
  if (a.variance == SlotVariance::Unspecified ||
      b.variance != opposite(a.variance))
    return false;
  using types_t = std::underlying_type_t<SlotType>;
  const auto bra = static_cast<types_t>(SlotType::Bra),
             ket = static_cast<types_t>(SlotType::Ket),
             aux = static_cast<types_t>(SlotType::Aux);
  if (field == Field::Real || ((a.types | b.types) & aux)) return true;
  return (a.types == bra && b.types == ket) ||
         (a.types == ket && b.types == bra);
}

/// @return the slots of the indices that @p expr does not sum over; the bases
/// of the indices that it sums over slots whose sum depends on the basis
/// (see invariant_sum()) are added to @p bases
OpenSlots collect_bases_orthonormal_for_covariance(
    const ExprPtr &expr, const container::set<Index> &external_indices,
    container::set<IndexBasis> &bases) {
  OpenSlots open;
  if (!expr) return open;
  if (expr->is<Sum>()) {
    // the summands have the same open indices; a slot whose variance differs
    // between them counts as one without a variance, and one whose type
    // differs as one of each of the types
    bool first = true;
    for (const ExprPtr &summand : expr->as<Sum>()) {
      auto summand_open = collect_bases_orthonormal_for_covariance(
          summand, external_indices, bases);
      if (std::exchange(first, false)) {
        open = std::move(summand_open);
        continue;
      }
      for (auto &[idx, slots] : summand_open) {
        auto [it, inserted] = open.try_emplace(idx, slots);
        if (inserted) continue;
        auto &merged = it->second;
        if (merged.size() != slots.size()) {
          merged.assign(std::max(merged.size(), slots.size()),
                        OpenSlot{SlotVariance::Unspecified, 0});
          continue;
        }
        for (std::size_t s = 0; s != slots.size(); ++s) {
          if (merged[s].variance != slots[s].variance)
            merged[s].variance = SlotVariance::Unspecified;
          merged[s].types |= slots[s].types;
        }
      }
    }
  } else if (expr->is<Product>()) {
    for (const ExprPtr &factor : expr->as<Product>())
      for (auto &[idx, slots] : collect_bases_orthonormal_for_covariance(
               factor, external_indices, bases)) {
        auto &all = open[idx];
        all.insert(all.end(), slots.begin(), slots.end());
      }
  } else if (expr->is<RealPart>() || expr->is<ImagPart>()) {
    // the sums are those of the wrapped expression
    return collect_bases_orthonormal_for_covariance(expr->front(),
                                                    external_indices, bases);
  } else if (const auto *tensor =
                 dynamic_cast<const AbstractTensor *>(expr.get())) {
    if (reserved::is_symmetrizer_label(tensor->_label())) return open;
    const SlotVariances variances = tensor->_slot_variances();
    auto add = [&](auto &&indices, SlotVarianceList list, SlotType type) {
      std::size_t slot = 0;
      for (const Index &idx : indices) {
        if (idx.nonnull())
          open[idx].push_back(
              {list[slot],
               static_cast<std::underlying_type_t<SlotType>>(type)});
        ++slot;
      }
    };
    add(tensor->_bra(), variances.bra, SlotType::Bra);
    add(tensor->_ket(), variances.ket, SlotType::Ket);
    add(tensor->_aux(), variances.aux, SlotType::Aux);
  }
  // an index in more than one slot is summed over, unless it is external
  for (auto it = open.begin(); it != open.end();) {
    const auto &slots = it->second;
    if (slots.size() < 2 || external_indices.contains(it->first)) {
      ++it;
      continue;
    }
    const IndexBasis basis = it->first.basis();
    if (slots.size() != 2 || !invariant_sum(slots[0], slots[1], basis.field()))
      bases.insert(basis);
    it = open.erase(it);
  }
  return open;
}

}  // namespace

container::set<IndexBasis> extract_bases_orthonormal_for_covariance(
    const ExprPtr &expr, const container::set<Index> &external_indices) {
  enforce_protoindices_named(external_indices);
  container::set<IndexBasis> bases;
  collect_bases_orthonormal_for_covariance(expr, external_indices, bases);
  return bases;
}

container::set<IndexBasis> extract_bases_orthonormal_for_covariance(
    const ResultExpr &result) {
  auto external_indices =
      result.indices() | ranges::to<container::set<Index>>();
  // the result depends on the protoindices of its indices as well
  for (const Index &idx : result.indices())
    external_indices.insert(idx.proto_indices().begin(),
                            idx.proto_indices().end());
  return extract_bases_orthonormal_for_covariance(result.expression(),
                                                  external_indices);
}

}  // namespace sequant
