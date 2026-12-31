//
// Created by Eduard Valeyev on 10/9/25.
//

#include <SeQuant/core/wick.hpp>

#include <SeQuant/core/container.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/tensor_canonicalizer.hpp>
#include <SeQuant/core/wick.impl.hpp>

#include <range/v3/algorithm/all_of.hpp>

#include <memory>
#include <string>
#include <string_view>
#include <utility>

namespace sequant {

namespace detail {

ImplicitContextResetter<container::map<Statistics, Context>>
disable_tensor_canonicalization(
    const container::svector<std::wstring> &labels) {
  // the canonicalizers are looked up in the context for arbitrary statistics
  const auto current_ctx = get_default_context_snapshot();
  if (ranges::all_of(labels, [&current_ctx](const auto &label) {
        return std::dynamic_pointer_cast<NullTensorCanonicalizer>(
                   current_ctx.nondefault_tensor_canonicalizer_ptr(label)) !=
               nullptr;
      }))
    return {};
  // the shared instance, so that the scopes of successive calls have the
  // same canonicalization configuration, hence the same Context::version()
  return set_scoped_modified_default_context([&labels](Context &ctx) {
    for (const auto &label : labels)
      ctx.set_tensor_canonicalizer(label, NullTensorCanonicalizer::instance());
  });
}

}  // namespace detail

template class WickTheorem<Statistics::BoseEinstein>;
template class WickTheorem<Statistics::FermiDirac>;

namespace {

/// @return whether @p expr is or has a normal operator of statistics @p S
template <Statistics S>
bool has_nop(const ExprPtr &expr) {
  auto is_nop = [](const ExprPtr &e) {
    return e->is<NormalOperator<S>>() || e->is<NormalOperatorSequence<S>>();
  };
  bool found = is_nop(expr);
  if (!found)
    expr->visit([&](const ExprPtr &e) { found = found || is_nop(e); },
                /* atoms_only = */ true);
  return found;
}

}  // namespace

WickTheorem<Statistics::Arbitrary>::WickTheorem(ExprPtr expr_input)
    : expr_input_(std::move(expr_input)) {}

WickTheorem<Statistics::Arbitrary>::Options &
WickTheorem<Statistics::Arbitrary>::options(Statistics s,
                                            std::string_view caller) {
  if (s == Statistics::Arbitrary)
    throw Exception("WickTheorem::" + std::string(caller) +
                    ": the statistics of the operators must be FermiDirac or "
                    "BoseEinstein");
  return s == Statistics::FermiDirac ? fermi_options_ : bose_options_;
}

template <Statistics S>
ExprPtr WickTheorem<Statistics::Arbitrary>::contract(
    ExprPtr input, const Options &opts, const bool count_only,
    const bool skip_input_canonicalization) {
  WickTheorem<S> wick{std::move(input)};
  wick.full_contractions(opts.full_contractions)
      .use_topology(use_topology_)
      .set_nop_connections(opts.connect)
      .set_nop_avoided_connections(opts.avoid);
  auto result = wick.compute(count_only, skip_input_canonicalization);
  // Stats is a different type for each statistics
  stats_.num_attempted_contractions += wick.stats().num_attempted_contractions;
  stats_.num_useful_contractions += wick.stats().num_useful_contractions;
  return result;
}

ExprPtr WickTheorem<Statistics::Arbitrary>::compute(
    const bool count_only, const bool skip_input_canonicalization) {
  // see WickTheorem<S>::compute()
  const auto contexts_in_effect = pin_default_contexts();

  const bool fermi = has_nop<Statistics::FermiDirac>(expr_input_);
  const bool bose = has_nop<Statistics::BoseEinstein>(expr_input_);
  // the fermionic theorem also takes an input without operators
  if (!bose)
    return contract<Statistics::FermiDirac>(
        expr_input_, fermi_options_, count_only, skip_input_canonicalization);
  if (!fermi)
    return contract<Statistics::BoseEinstein>(
        expr_input_, bose_options_, count_only, skip_input_canonicalization);

  if (count_only) {
    // the terms of each statistics are counted by its theorem; a term
    // without operators goes where WickTheorem<S> would get it
    expand(expr_input_);
    container::svector<ExprPtr> fermi_terms, bose_terms;
    auto sort_term = [&](const ExprPtr &term) {
      const bool term_is_bose = has_nop<Statistics::BoseEinstein>(term);
      if (term_is_bose && has_nop<Statistics::FermiDirac>(term))
        throw Exception(
            "WickTheorem<Statistics::Arbitrary>::compute: count_only is not "
            "supported for a term with operators of both statistics");
      (term_is_bose ? bose_terms : fermi_terms).push_back(term);
    };
    if (expr_input_->is<Sum>())
      for (const auto &term : *expr_input_) sort_term(term);
    else
      sort_term(expr_input_);
    auto count =
        contract<Statistics::FermiDirac>(ex<Sum>(fermi_terms), fermi_options_,
                                         true, skip_input_canonicalization) +
        contract<Statistics::BoseEinstein>(ex<Sum>(bose_terms), bose_options_,
                                           true, skip_input_canonicalization);
    simplify(count);
    return count;
  }
  auto result = contract<Statistics::FermiDirac>(
      expr_input_, fermi_options_, false, skip_input_canonicalization);
  // the fermionic operators of a partial contraction stay as the fermionic
  // theorem left them
  const auto fnop_canonicalization_disabled =
      detail::disable_tensor_canonicalization(FNOperator::labels());
  return contract<Statistics::BoseEinstein>(
      std::move(result), bose_options_, false,
      /* skip_input_canonicalization = */ true);
}

}  // namespace sequant
