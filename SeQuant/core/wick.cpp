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

}  // namespace sequant
