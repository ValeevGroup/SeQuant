#include <SeQuant/core/optimize/external_indices.hpp>
#include <SeQuant/core/optimize/global/detail.hpp>
#include <SeQuant/core/optimize/global/sum_value.hpp>

#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/rational.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/string.hpp>

#include <algorithm>
#include <tuple>
#include <vector>

namespace sequant::opt::detail::global {

namespace {

using Scalar = Constant::scalar_type;

std::wstring to_wstring(const Scalar &s) {
  return toUtf16(s.real().str() + "," + s.imag().str());
}

/// A summand as the product of a number, scalars and one value
struct Summand {
  Scalar coefficient;
  /// the variables and powers, in a canonical order
  std::wstring scalars;
  /// all tensors, without an evaluation order
  fusion::Node product;
};

/// \returns \p expr with every sum among its factors replaced by a tensor that
/// is named after its value, or nothing if one has no value. \p outer are the
/// indices that are used around \p expr
std::optional<ExprPtr> without_sums(fusion::ValueTable &values, SumForms &forms,
                                    const ExprPtr &expr,
                                    const IndexSet &outer) {
  bool holds_sums = false;
  expr->visit([&holds_sums](const ExprPtr &e) { holds_sums |= e->is<Sum>(); });
  if (!expr->is<Product>() || !holds_sums) return expr;
  const Product &product = expr->as<Product>();
  auto result = std::make_shared<Product>();
  result->scale(product.scalar());
  bool changed = false;
  for (const ExprPtr &factor : product.factors()) {
    // what the sum keeps open: an index that it holds more than once stays one
    // if it is used elsewhere as well
    IndexSet rest = outer;
    for (const ExprPtr &other : product.factors())
      if (&other != &factor && !collect_tensor_indices(other, rest))
        return std::nullopt;
    if (factor->is<Sum>()) {
      const ExprPtr open = placeholder_tensor(L"@", factor, rest, &outer);
      const std::optional<SumValue> value =
          sum_value(values, forms, factor, open->as<Tensor>());
      if (!value) return std::nullopt;
      const std::size_t n =
          forms.try_emplace(value->form, forms.size()).first->second;
      result->scale(value->scale);
      result->append(
          1,
          ex<Tensor>(L"@" + std::to_wstring(n), bra(value->bra),
                     ket(value->ket), aux(value->aux), Symmetry::Nonsymm,
                     BraKetSymmetry::Nonsymm, ColumnSymmetry::Nonsymm),
          Product::Flatten::No);
      changed = true;
    } else {
      const std::optional<ExprPtr> inner =
          without_sums(values, forms, factor, rest);
      if (!inner) return std::nullopt;
      changed |= *inner != factor;
      result->append(1, *inner, Product::Flatten::No);
    }
  }
  if (!changed) return expr;
  return ExprPtr(result);
}

std::optional<Summand> summand_of(const ExprPtr &expr) {
  fusion::Term term = fusion::make_term(expr);
  if (!term.root || term.symmetrizer) return std::nullopt;
  std::vector<std::wstring> scalars;
  for (const ExprPtr &s : term.scalars) scalars.push_back(s->to_latex());
  std::ranges::sort(scalars);
  Summand result{
      .coefficient = term.coefficient,
      .scalars = {},
      .product = {
          .tensors = term.root->tensors, .left = nullptr, .right = nullptr}};
  for (const std::wstring &s : scalars) result.scalars += s + L';';
  return result;
}

/// The kind of slot of \p open that \p idx is in, or 0 if it is in none (a
/// proto index of an open one)
std::uint8_t kind_in(const Tensor &open, const Index &idx) {
  const auto has = [&idx](const auto &slots) {
    return std::ranges::find(slots, idx) != slots.end();
  };
  if (has(open.bra())) return fusion::Bra;
  if (has(open.ket())) return fusion::Ket;
  return has(open.aux()) ? fusion::Aux : 0;
}

/// Whether a summand depends on a single one of the indices that the open ones
/// only depend on (proto indices that are not slots of \p open), be it in a
/// slot or as part of another set of proto indices than theirs. The slots of \p
/// open do not tell these apart
bool refers_to_hidden_index(const std::vector<Summand> &summands,
                            const Tensor &open) {
  IndexSet hidden;
  // the sets of proto indices that the open indices have
  std::vector<container::svector<Index>> bundles;
  const auto add = [&](const auto &self, const Index &idx) -> void {
    if (!idx.has_proto_indices()) return;
    bundles.emplace_back(idx.proto_indices().begin(),
                         idx.proto_indices().end());
    for (const Index &proto : idx.proto_indices()) {
      if (!kind_in(open, proto)) hidden.insert(proto);
      self(self, proto);
    }
  };
  for (const Index &idx : open.braketaux())
    if (idx.nonnull()) add(add, idx);
  if (hidden.empty()) return false;

  const auto refers = [&](const auto &self, const Index &idx) -> bool {
    if (!idx.has_proto_indices()) return false;
    const auto &protos = idx.proto_indices();
    const bool known = std::ranges::any_of(bundles, [&protos](const auto &b) {
      return std::ranges::equal(b, protos);
    });
    return std::ranges::any_of(protos, [&](const Index &proto) {
      return (!known && hidden.contains(proto)) || self(self, proto);
    });
  };
  for (const Summand &s : summands)
    for (const ExprPtr &t : s.product.tensors)
      for (const Index &idx : t->as<Tensor>().const_braketaux())
        if (idx.nonnull() && (hidden.contains(idx) ||
                              (!kind_in(open, idx) && refers(refers, idx))))
          return true;
  return false;
}

/// The sum in the form that has the summand \p reference define the order of
/// the open indices, which are \p slots in that order
SumValue relative_to(fusion::ValueTable &values,
                     const std::vector<Summand> &summands,
                     const Summand &reference,
                     const container::svector<Index> &slots,
                     const Tensor &open) {
  // each open index gets a color of its own, such that it is told apart
  fusion::IndexColors colors;
  for (std::size_t p = 0; p < slots.size(); ++p)
    colors.emplace(slots[p], p + 1);

  const fusion::Value own =
      values.value(reference.product, reference.product, colors);
  SumValue result;
  result.scale = reference.coefficient * Scalar(own.phase);
  for (const Index &idx : own.slots) {
    const std::uint8_t kind = kind_in(open, idx);
    if (kind) {
      auto &group = kind == fusion::Bra   ? result.bra
                    : kind == fusion::Ket ? result.ket
                                          : result.aux;
      group.push_back(idx);
    }
    result.form += std::to_wstring(kind);
  }
  result.form += L'|';

  std::vector<std::wstring> terms;
  terms.reserve(summands.size());
  for (const Summand &s : summands) {
    const fusion::Value v = values.value(s.product, s.product, colors);
    const Scalar ratio = s.coefficient * Scalar(v.phase) / result.scale;
    terms.push_back(std::to_wstring(v.id) + L'*' + to_wstring(ratio) + L'*' +
                    s.scalars);
  }
  std::ranges::sort(terms);
  for (const std::wstring &term : terms) result.form += term + L'|';
  return result;
}

/// What tells apart, without canonicalizing anything anew, the summands that
/// can be the reference: how the others sit relative to \p reference. Equal
/// for equal choices unless tensors have symmetries
std::vector<std::wstring> glance(const std::vector<Summand> &summands,
                                 const std::vector<fusion::Value> &found,
                                 std::size_t reference) {
  const auto norm = [](const Scalar &c) -> rational {
    return c.real() * c.real() + c.imag() * c.imag();
  };
  const auto &slots = found[reference].slots;
  const auto own = norm(summands[reference].coefficient);
  std::vector<std::wstring> result;
  result.reserve(summands.size());
  for (std::size_t k = 0; k < summands.size(); ++k) {
    std::wstring term = std::to_wstring(found[k].id) + L'*' +
                        toUtf16((norm(summands[k].coefficient) / own).str()) +
                        L'*' + summands[k].scalars;
    for (const Index &idx : found[k].slots)
      term +=
          L',' + std::to_wstring(std::ranges::find(slots, idx) - slots.begin());
    result.push_back(std::move(term));
  }
  std::ranges::sort(result);
  return result;
}

}  // namespace

std::optional<SumValue> sum_value(fusion::ValueTable &values, SumForms &forms,
                                  const ExprPtr &sum, const Tensor &open) {
  // how many summands are tried as the reference at most: each costs a
  // canonicalization of every summand
  constexpr std::size_t max_references = 4;

  if (!sum->is<Sum>()) return std::nullopt;
  std::vector<Summand> summands;
  IndexSet outer;
  for (const Index &idx : open.braketaux())
    if (idx.nonnull()) outer.insert(idx);
  for (const ExprPtr &expr : sum->as<Sum>().summands()) {
    const std::optional<ExprPtr> flat =
        without_sums(values, forms, expr, outer);
    if (!flat) return std::nullopt;
    std::optional<Summand> summand = summand_of(*flat);
    if (!summand || summand->coefficient == Scalar{0}) return std::nullopt;
    summands.push_back(std::move(*summand));
  }

  if (refers_to_hidden_index(summands, open)) return std::nullopt;
  fusion::IndexColors alike;
  for (const Index &idx : open.braketaux())
    if (idx.nonnull()) alike.emplace(idx, 1);
  try {
    // The reference is one of the summands of the smallest (value, scalars):
    // equal sums have the same choice of them
    std::vector<fusion::Value> found;
    found.reserve(summands.size());
    for (const Summand &s : summands) {
      found.push_back(values.value(s.product, s.product, alike));
      if (found.back().slots.size() != alike.size()) return std::nullopt;
    }
    const auto rank = [&](std::size_t k) {
      return std::tie(found[k].id, summands[k].scalars);
    };
    std::vector<std::size_t> references{0};
    for (std::size_t k = 1; k < summands.size(); ++k) {
      if (rank(k) < rank(references.front())) references.clear();
      if (references.empty() || rank(k) == rank(references.front()))
        references.push_back(k);
    }
    if (references.size() > 1) {
      std::vector<std::wstring> smallest;
      std::vector<std::size_t> alikes;
      for (std::size_t k : references) {
        std::vector<std::wstring> seen = glance(summands, found, k);
        if (alikes.empty() || seen < smallest) {
          smallest = std::move(seen);
          alikes = {k};
        } else if (seen == smallest) {
          alikes.push_back(k);
        }
      }
      references = std::move(alikes);
      if (references.size() > max_references) references.resize(max_references);
    }

    std::optional<SumValue> best;
    for (std::size_t k : references) {
      SumValue value =
          relative_to(values, summands, summands[k], found[k].slots, open);
      if (!best || value.form < best->form) best = std::move(value);
    }
    return best;
  } catch (const Exception &) {
    // not a tensor network
    return std::nullopt;
  }
}

}  // namespace sequant::opt::detail::global
