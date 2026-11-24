#include "contexts.hpp"

#include <SeQuant/core/index_basis_registry.hpp>
#include <SeQuant/domain/mbpt/convention.hpp>
#include "csv_test_utils.hpp"

#include <utility>

namespace sequant::deriv::test {

ContextScope real_spaces(std::vector<std::wstring> keys) {
  auto registry = mbpt::make_sr_spaces();
  if (keys.empty())
    for (const auto& s : *registry)
      if (!s.base_key().empty()) keys.push_back(s.base_key());
  for (const auto& k : keys) registry->field(k, Field::Real);
  auto context = get_default_context();
  context.set(registry);
  return set_scoped_default_context(context);
}

ContextScope with_batching_spaces() {
  auto registry = mbpt::make_sr_spaces();
  mbpt::add_batching_spaces(registry);
  auto context = get_default_context();
  context.set(registry);
  return set_scoped_default_context(context);
}

ContextScope response_context() {
  auto registry = tests::csv::csv_cc_registry();
  mbpt::add_batching_spaces(registry);
  return set_scoped_default_context(
      tests::csv::csv_cc_context(std::move(registry)));
}

}  // namespace sequant::deriv::test
