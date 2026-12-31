#include <SeQuant/core/deriv/taylor_series.hpp>

#include <SeQuant/core/container.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/rational.hpp>
#include <SeQuant/core/reserved.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/string.hpp>

#include <string>
#include <utility>

namespace sequant::deriv {

namespace detail {

const ExprPtr& base_of(const ExprPtr& atom) {
  if (atom->is<TensorPower>()) return atom->as<TensorPower>().base();
  if (atom->is<Power>()) return atom->as<Power>().base();
  return atom;
}

ExprPtr tensor_like(const Tensor& model, std::wstring_view label,
                    container::svector<Index> b, container::svector<Index> k,
                    container::svector<Index> a) {
  auto result =
      ex<Tensor>(std::wstring(label), bra(std::move(b)), ket(std::move(k)),
                 aux(std::move(a)), model.symmetry(), model.braket_symmetry(),
                 model.column_symmetry());
  auto& t = result->as<Tensor>();
  for (const IndexSlot slot : model.slots()) {
    const auto rank = slot.type() == SlotType::Bra   ? t.bra_rank()
                      : slot.type() == SlotType::Ket ? t.ket_rank()
                                                     : t.aux_rank();
    if (slot.variance() != SlotVariance::Unspecified && slot.ordinal() < rank)
      t.set_slot_variance(slot.type(), slot.ordinal(), slot.variance());
  }
  return result;
}

ExprPtr substituted(const ExprPtr& expr,
                    const std::function<ExprPtr(const Tensor&)>& make) {
  auto result = expr->clone();
  for_each_atom(result, [&make](ExprPtr& leaf) {
    if (!leaf->is<Tensor>()) return;
    if (auto replacement = make(leaf->as<Tensor>()))
      leaf = std::move(replacement);
  });
  return result;
}

}  // namespace detail

namespace {

using Indices = container::svector<Index>;

/// the highest order the default coefficient labels reach
constexpr std::size_t max_default_order = superscript_digits.size() - 1;

/// the label of the coefficient of order @p k of the tensors labelled
/// @p label , from @p labeler if it is not empty
std::wstring coefficient_label(const TaylorCoefficientLabel& labeler,
                               std::wstring_view label, std::size_t k) {
  if (labeler) return labeler(label, k);
  SEQUANT_ASSERT(k <= max_default_order);
  return std::wstring(label) + superscript_digits[k];
}

/// the k-th coefficient of the leaf @p t , its base label being @p label ,
/// with the perturbation indices @p z after its own auxiliary indices; that
/// of p⁺ is the adjoint of that of p
ExprPtr coefficient(const Tensor& t, std::wstring_view label, std::size_t k,
                    const Indices& z, const TaylorCoefficientLabel& labeler) {
  auto c = coefficient_label(labeler, label, k);
  if (is_adjoint_label(t.label())) toggle_adjoint_label(c);
  Indices aux(t.aux().begin(), t.aux().end());
  aux.insert(aux.end(), z.begin(), z.end());
  return detail::tensor_like(t, c, {t.bra().begin(), t.bra().end()},
                             {t.ket().begin(), t.ket().end()}, std::move(aux));
}

}  // namespace

namespace detail {

std::function<Index(const IndexBasis&)> fresh_indices(const ExprPtr& expr) {
  return [unused = unused_label_validator(*expr)](const IndexBasis& basis) {
    Index result;
    do result = Index::make_tmp_index(basis);
    while (!unused(result));
    return result;
  };
}

void check_taylor_series(const ExprPtr& expr, std::wstring_view label,
                         const ExprPtr& strength, std::size_t order,
                         bool expanded, const TaylorCoefficientLabel& labeler) {
  const std::string where = "taylor_series: ";
  const auto reject = [&where](const std::string& text) {
    throw Exception(where + text);
  };
  if (!expr || !strength) reject("null argument");
  if (label.empty() || is_adjoint_label(label))
    reject("the label must be nonempty and not an adjoint label");
  if (label == reserved::kronecker_label() ||
      reserved::is_symmetrizer_label(label))
    reject(
        "the label must not be that of a Kronecker delta or of a "
        "symmetrizer, which do not depend on the strength");
  const bool scalar = strength->is<Variable>();
  const auto* s = strength->is<Tensor>() ? &strength->as<Tensor>() : nullptr;
  if (!scalar &&
      !(s && s->bra_rank() == 0 && s->ket_rank() == 0 && s->aux_rank() == 1))
    reject(
        "the strength must be a Variable or a tensor with one auxiliary index "
        "and no other slot");
  if (scalar && strength->as<Variable>().conjugated())
    reject("the strength must not be conjugated");
  if (s && s->aux().begin()->has_proto_indices())
    reject("the index of the strength must not carry protoindices");
  if (!labeler && order > max_default_order)
    reject("the order must be at most 9, not " + std::to_string(order));

  container::set<std::wstring> coefficients;
  for (std::size_t k = 1; k <= order; ++k) {
    auto c = coefficient_label(labeler, label, k);
    if (c.empty() || is_adjoint_label(c) || c == label ||
        c == reserved::kronecker_label() || reserved::is_symmetrizer_label(c) ||
        !coefficients.emplace(std::move(c)).second)
      reject(
          "the labels of the coefficients must be nonempty, distinct, not "
          "adjoint labels, and unlike the label, a Kronecker delta's and a "
          "symmetrizer's");
  }
  const auto strength_label = strip_adjoint_label(
      scalar ? strength->as<Variable>().label() : s->label());
  if (strength_label == label ||
      coefficients.contains(std::wstring(strength_label)))
    reject(
        "the strength must not be labelled like a tensor to expand or a "
        "coefficient");
  for_each_atom(expr, [&](const ExprPtr& leaf) {
    const auto& t = base_of(leaf);
    if (expanded && t->is<Variable>() && t->as<Variable>().label() == label)
      reject("the expression holds a Variable labelled " + toUtf8(label));
    if (!t->is<Tensor>()) return;
    const auto base = strip_adjoint_label(t->as<Tensor>().label());
    if (expanded && leaf->is<TensorPower>() && base == label)
      reject("a tensor to expand stands under a power");
    if (coefficients.contains(std::wstring(base)))
      reject("the expression already holds a tensor labelled " +
             toUtf8(t->as<Tensor>().label()));
  });
}

ExprPtr taylor_series_term(const Tensor& t, std::wstring_view label,
                           const ExprPtr& strength, std::size_t k,
                           const std::function<Index(const IndexBasis&)>& fresh,
                           const TaylorCoefficientLabel& labeler) {
  if (k == 0) return t.clone();
  const auto* s = strength->is<Tensor>() ? &strength->as<Tensor>() : nullptr;
  Indices z;
  if (s)
    for (std::size_t j = 0; j != k; ++j)
      z.push_back(fresh(s->aux().begin()->basis()));
  rational scale = 1;
  for (std::size_t j = 2; j <= k; ++j) scale /= j;
  container::svector<ExprPtr> factors{coefficient(t, label, k, z, labeler)};
  if (!s)
    factors.push_back(k == 1 ? strength->clone()
                             : ex<Power>(strength->clone(), rational(k)));
  for (const auto& zj : z)
    factors.push_back(tensor_like(*s, s->label(), {}, {}, {zj}));
  return ex<Product>(scale, std::move(factors));
}

}  // namespace detail

ExprPtr taylor_series(const ExprPtr& expr, std::wstring_view label,
                      const ExprPtr& strength, std::size_t order,
                      const TaylorCoefficientLabel& coefficient_label) {
  detail::check_taylor_series(expr, label, strength, order, /*expanded=*/true,
                              coefficient_label);
  // perturbation indices are named apart from every index of expr
  const auto fresh = detail::fresh_indices(expr);
  return detail::substituted(expr, [&](const Tensor& t) -> ExprPtr {
    if (strip_adjoint_label(t.label()) != label || order == 0) return nullptr;
    container::svector<ExprPtr> terms;
    for (std::size_t k = 0; k <= order; ++k)
      terms.push_back(detail::taylor_series_term(t, label, strength, k, fresh,
                                                 coefficient_label));
    return ex<Sum>(std::move(terms));
  });
}

}  // namespace sequant::deriv
