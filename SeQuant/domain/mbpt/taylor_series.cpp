#include <SeQuant/domain/mbpt/taylor_series.hpp>

#include <SeQuant/core/container.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/rational.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/string.hpp>
#include <SeQuant/domain/mbpt/op.hpp>
#include <SeQuant/domain/mbpt/op_registry.hpp>

#include <algorithm>
#include <string>
#include <utility>

namespace sequant::mbpt {

namespace detail {

const ExprPtr& base_of(const ExprPtr& atom) {
  if (atom->is<TensorPower>()) return atom->as<TensorPower>().base();
  if (atom->is<Power>()) return atom->as<Power>().base();
  return atom;
}

bool is_operator(const Expr& e) {
  return dynamic_cast<const FOperatorBase*>(&e) ||
         dynamic_cast<const BOperatorBase*>(&e);
}

ExprPtr tensor_like(const Tensor& model, std::wstring_view label,
                    container::svector<Index> b, container::svector<Index> k,
                    container::svector<Index> a) {
  return ex<Tensor>(std::wstring(label), bra(std::move(b)), ket(std::move(k)),
                    aux(std::move(a)), model.symmetry(),
                    model.braket_symmetry(), model.column_symmetry());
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

/// the k-th coefficient of the leaf @p t , its base label being @p label ,
/// with the perturbation indices @p z after its own auxiliary indices; that
/// of p⁺ is the adjoint of that of p
ExprPtr coefficient(const Tensor& t, std::wstring_view label, std::size_t k,
                    const Indices& z) {
  auto c = detail::decorate_with_pert_order(label, static_cast<int>(k));
  if (is_adjoint_label(t.label())) toggle_adjoint_label(c);
  Indices aux(t.aux().begin(), t.aux().end());
  aux.insert(aux.end(), z.begin(), z.end());
  return detail::tensor_like(t, c, {t.bra().begin(), t.bra().end()},
                             {t.ket().begin(), t.ket().end()}, std::move(aux));
}

constexpr std::size_t max_order = 9;

/// whether @p t has the slots of a strength tensor: one auxiliary index and
/// no other slot
bool strength_shaped(const Tensor& t) {
  return t.bra_rank() == 0 && t.ket_rank() == 0 && t.aux_rank() == 1;
}

/// throws, @p where in front of the message, for a nonnull @p strength that
/// taylor_series() rejects whatever its label and order
void check_strength(const std::string& where, const ExprPtr& strength) {
  const auto reject = [&where](const std::string& text) {
    throw Exception(where + text);
  };
  const bool scalar = strength->is<Variable>();
  const auto* s = strength->is<Tensor>() ? &strength->as<Tensor>() : nullptr;
  if (!scalar && !(s && strength_shaped(*s)))
    reject(
        "the strength must be a Variable or a tensor with one auxiliary index "
        "and no other slot");
  if (scalar && strength->as<Variable>().conjugated())
    reject("the strength must not be conjugated");
  if (s && s->aux().begin()->has_proto_indices())
    reject("the index of the strength must not carry protoindices");
}

/// throws, @p where in front of the message, for a null @p strength , and
/// for a @p label , @p strength or @p order that taylor_series() rejects
/// @return the labels of the coefficients of @p label through @p order
container::set<std::wstring> check_arguments(const std::string& where,
                                             std::wstring_view label,
                                             const ExprPtr& strength,
                                             std::size_t order) {
  const auto reject = [&where](const std::string& text) {
    throw Exception(where + text);
  };
  if (!strength) reject("null argument");
  if (label.empty() || is_adjoint_label(label))
    reject("the label must be nonempty and not an adjoint label");
  check_strength(where, strength);
  const bool scalar = strength->is<Variable>();
  const auto* s = strength->is<Tensor>() ? &strength->as<Tensor>() : nullptr;
  if (order > max_order)
    reject("the order must be at most " + std::to_string(max_order) + ", not " +
           std::to_string(order));

  container::set<std::wstring> coefficients;
  for (std::size_t k = 1; k <= order; ++k)
    coefficients.emplace(
        detail::decorate_with_pert_order(label, static_cast<int>(k)));
  const auto strength_label = strip_adjoint_label(
      scalar ? strength->as<Variable>().label() : s->label());
  if (strength_label == label ||
      coefficients.contains(std::wstring(strength_label)))
    reject(
        "the strength must not be labelled like a tensor to expand or a "
        "coefficient");
  return coefficients;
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
                         bool expanded) {
  const std::string where = "mbpt::taylor_series: ";
  const auto reject = [&where](const std::string& text) {
    throw Exception(where + text);
  };
  if (!expr) reject("null argument");
  const auto coefficients = check_arguments(where, label, strength, order);
  for_each_atom(expr, [&](const ExprPtr& leaf) {
    if (is_operator(*leaf))
      reject("the expression holds operators; expand its tensor form");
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

ExprPtr taylor_series_term(
    const Tensor& t, std::wstring_view label, const ExprPtr& strength,
    std::size_t k, const std::function<Index(const IndexBasis&)>& fresh) {
  if (k == 0) return t.clone();
  const auto* s = strength->is<Tensor>() ? &strength->as<Tensor>() : nullptr;
  Indices z;
  if (s)
    for (std::size_t j = 0; j != k; ++j)
      z.push_back(fresh(s->aux().begin()->basis()));
  rational scale = 1;
  for (std::size_t j = 2; j <= k; ++j) scale /= j;
  container::svector<ExprPtr> factors{coefficient(t, label, k, z)};
  if (!s)
    factors.push_back(k == 1 ? strength->clone()
                             : ex<Power>(strength->clone(), rational(k)));
  for (const auto& zj : z)
    factors.push_back(tensor_like(*s, s->label(), {}, {}, {zj}));
  return ex<Product>(scale, std::move(factors));
}

}  // namespace detail

ExprPtr taylor_series(const ExprPtr& expr, std::wstring_view label,
                      const ExprPtr& strength, std::size_t order) {
  detail::check_taylor_series(expr, label, strength, order);
  // perturbation indices are named apart from every index of expr
  const auto fresh = detail::fresh_indices(expr);
  return detail::substituted(expr, [&](const Tensor& t) -> ExprPtr {
    if (strip_adjoint_label(t.label()) != label || order == 0) return nullptr;
    container::svector<ExprPtr> terms;
    for (std::size_t k = 0; k <= order; ++k)
      terms.push_back(detail::taylor_series_term(t, label, strength, k, fresh));
    return ex<Sum>(std::move(terms));
  });
}

ExprPtr taylor_series_time_derivative(
    const ExprPtr& expr, std::wstring_view leaf, std::wstring_view label,
    const ExprPtr& strength, const ExprPtr& frequency, std::size_t order) {
  const std::string where = "mbpt::taylor_series_time_derivative: ";
  const auto reject = [&where](const std::string& text) {
    throw Exception(where + text);
  };
  if (!expr || !frequency) reject("null argument");
  const auto coefficients = check_arguments(where, label, strength, order);
  if (!strength->is<Tensor>())
    reject("the strength must be a tensor, not a Variable");
  if (leaf.empty() || is_adjoint_label(leaf))
    reject("the leaf label must be nonempty and not an adjoint label");
  const auto& s = strength->as<Tensor>();
  const auto& basis = s.aux().begin()->basis();
  const auto* w = frequency->is<Tensor>() ? &frequency->as<Tensor>() : nullptr;
  if (!(w && w->bra_rank() == 0 && w->ket_rank() == 0 && w->aux_rank() == 2))
    reject(
        "the frequency must be a tensor with two auxiliary indices and no "
        "other slot");
  for (const auto& i : w->aux())
    if (i.space() != s.aux().begin()->space())
      reject(
          "the indices of the frequency must be in the space of the index of "
          "the strength");
  const auto w_label = strip_adjoint_label(w->label());
  if (w_label == strip_adjoint_label(s.label()) || w_label == label ||
      w_label == leaf || coefficients.contains(std::wstring(w_label)))
    reject(
        "the frequency must be labelled unlike the strength, the label, its "
        "coefficients and the leaf");
  // the labels of every coefficient of label taylor_series() can write, with
  // orders
  container::map<std::wstring, std::size_t> coefficient_orders;
  for (std::size_t k = 1; k <= max_order; ++k)
    coefficient_orders.emplace(
        detail::decorate_with_pert_order(label, static_cast<int>(k)), k);
  if (leaf == strip_adjoint_label(s.label()) ||
      coefficient_orders.contains(std::wstring(leaf)))
    reject(
        "the leaf must be labelled unlike the strength and the coefficients "
        "of the label");
  std::size_t highest = 0;
  detail::for_each_atom(expr, [&](const ExprPtr& atom) {
    if (detail::is_operator(*atom))
      reject("the expression holds operators; expand its tensor form");
    const auto& b = detail::base_of(atom);
    if (b->is<Variable>() && b->as<Variable>().label() == leaf)
      reject("the expression holds a Variable labelled " + toUtf8(leaf));
    if (!b->is<Tensor>()) return;
    const auto& l = b->as<Tensor>().label();
    const auto base = strip_adjoint_label(l);
    if (base == leaf && l != leaf)
      reject("the expression holds the adjoint of the leaf");
    if (atom->is<TensorPower>() && l == leaf)
      reject("a leaf stands under a power");
    const auto c = coefficient_orders.find(std::wstring(base));
    if (c == coefficient_orders.end()) return;
    if (leaf == label)
      reject("the leaf is the label and the expression holds its coefficient " +
             toUtf8(l));
    highest = std::max(highest, c->second);
  });
  if (highest != 0 && highest != order)
    reject("the expression holds coefficients of " + toUtf8(label) +
           " through order " + std::to_string(highest) +
           ", the order given is " + std::to_string(order));

  const auto fresh = detail::fresh_indices(expr);
  return detail::substituted(expr, [&](const Tensor& t) -> ExprPtr {
    if (t.label() != leaf) return nullptr;
    if (order == 0) return ex<Constant>(0);
    container::svector<ExprPtr> terms;
    for (std::size_t k = 1; k <= order; ++k) {
      // the coefficient, then ε{;;z_1} … ε{;;z_k}
      const auto term =
          detail::taylor_series_term(t, label, strength, k, fresh);
      const auto& factors = term->as<Product>().factors();
      SEQUANT_ASSERT(factors.size() == k + 1);
      for (std::size_t j = 1; j <= k; ++j) {
        const auto u = fresh(basis);
        const auto& zj = *factors[j]->as<Tensor>().aux().begin();
        container::svector<ExprPtr> d;
        for (std::size_t f = 0; f != factors.size(); ++f)
          if (f != j) d.push_back(factors[f]->clone());
        d.push_back(detail::tensor_like(s, s.label(), {}, {}, {u}));
        d.push_back(detail::tensor_like(*w, w->label(), {}, {}, {u, zj}));
        terms.push_back(
            ex<Product>(term->as<Product>().scalar(), std::move(d)));
      }
    }
    return ex<Sum>(std::move(terms));
  });
}

ExprPtr truncate_taylor_series(const ExprPtr& expr, const ExprPtr& strength,
                               std::size_t degree) {
  const std::string where = "mbpt::truncate_taylor_series: ";
  const auto reject = [&where](const std::string& text) {
    throw Exception(where + text);
  };
  if (!expr || !strength) reject("null argument");
  check_strength(where, strength);
  const std::wstring_view label = strength->is<Variable>()
                                      ? strength->as<Variable>().label()
                                      : strength->as<Tensor>().label();

  // the number of factors of the strength in the atom a
  const auto factors_in = [&](const ExprPtr& a) -> std::size_t {
    const auto& b = detail::base_of(a);
    bool conjugated = a->is<Power>() && a->as<Power>().conjugated();
    if (b->is<Variable>() && strength->is<Variable>() &&
        b->as<Variable>().label() == label)
      conjugated = conjugated != b->as<Variable>().conjugated();
    else if (b->is<Tensor>() && strength->is<Tensor>() &&
             strength_shaped(b->as<Tensor>()) &&
             strip_adjoint_label(b->as<Tensor>().label()) ==
                 strip_adjoint_label(label))
      conjugated = b->as<Tensor>().label() != label;
    else
      return 0;
    if (conjugated) reject("the expression holds the adjoint of the strength");
    if (!a->is<Power>() && !a->is<TensorPower>()) return 1;
    const auto& e = a->is<Power>() ? a->as<Power>().exponent()
                                   : a->as<TensorPower>().exponent();
    if (denominator(e) != 1 || e < 0)
      reject("a power of the strength has an exponent that is not natural");
    return numerator(e).convert_to<std::size_t>();
  };
  detail::for_each_atom(expr, [&](const ExprPtr& a) { (void)factors_in(a); });

  container::svector<ExprPtr> kept;
  const auto keep = [&](const ExprPtr& product) {
    std::size_t n = 0;
    detail::for_each_atom(product,
                          [&](const ExprPtr& a) { n += factors_in(a); });
    if (n <= degree) kept.push_back(product);
  };
  // the degree of a product is known only after expansion
  const auto keep_products_of = [&](const ExprPtr& summand) {
    auto x = summand->clone();
    expand(x);
    if (x->is<Sum>())
      for (const auto& product : x->as<Sum>().summands()) keep(product);
    else
      keep(x);
  };
  if (expr->is<Sum>())
    for (const auto& summand : expr->as<Sum>().summands())
      keep_products_of(summand);
  else
    keep_products_of(expr);
  if (kept.empty()) return ex<Constant>(0);
  if (kept.size() == 1) return kept.front();
  return ex<Sum>(std::move(kept));
}

}  // namespace sequant::mbpt
