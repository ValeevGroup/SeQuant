#include <benchmark/benchmark.h>

#include <SeQuant/core/basis.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/index_basis_registry.hpp>
#include <SeQuant/core/space.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/domain/mbpt/convention.hpp>
#include <SeQuant/domain/mbpt/space_qns.hpp>

#include <cstddef>
#include <memory>
#include <optional>
#include <string>
#include <string_view>

using namespace sequant;

namespace {

// The default context while a benchmark of this file runs has the registry of
// the single-reference convention with the AO basis `μ` and the PAO bases
// `μ̃`, `μ̃↑` and `μ̃↓`, plus state.range(0) more named basis instances of
// the particle space. Set up and torn down outside the benchmark's threads.
std::optional<Context> saved_context;

void setup(const benchmark::State &state) {
  constexpr std::wstring_view extra_labels = L"бгджзилпфцчшщэюя";
  auto ibr = mbpt::make_sr_spaces();
  mbpt::add_pao_basis(ibr, IndexSpace::QuantumNumbers{mbpt::Spin::any});
  const IndexSpace uocc = ibr->retrieve_space(L"a");
  for (std::size_t k = 0; k != static_cast<std::size_t>(state.range(0)); ++k)
    ibr->add(std::wstring(1, extra_labels.at(k)), uocc, k + 1,
             {.metric = IndexBasisMetric::General});
  saved_context = get_default_context();
  set_default_context(Context({.index_basis_registry_shared_ptr = ibr,
                               .vacuum = Vacuum::SingleProduct}));
}

void teardown(const benchmark::State &) {
  set_default_context(*saved_context);
  saved_context.reset();
}

// the ways to spell the basis an Index is built with
enum class Spelling {
  // a space, with no basis instance
  Space,
  // an entry of the registry, name and all
  Named,
  // the space and instance of a named entry, without its name
  Bare,
  // a named instance in a subspace of the space it is registered with
  Part,
  // a space and an instance that the registry does not know
  Unregistered
};

IndexBasis make_basis(Spelling spelling) {
  const auto &ibr = *get_default_context().index_basis_registry();
  const IndexBasis &pao = ibr.retrieve(L"μ̃");
  switch (spelling) {
    case Spelling::Space:
      return IndexBasis(pao.space());
    case Spelling::Named:
      return pao;
    case Spelling::Bare:
      return IndexBasis(pao.space(), pao.basis_instance());
    case Spelling::Part:
      return IndexBasis(ibr.retrieve_space(L"i"),
                        ibr.retrieve(L"μ").basis_instance());
    case Spelling::Unregistered:
      return IndexBasis(pao.space(), 1000);
  }
  SEQUANT_UNREACHABLE;
}

// the time per iteration is that of one IndexBasisRegistry::resolve() call
void resolve_basis(benchmark::State &state, Spelling spelling) {
  const auto ibr = get_default_context().index_basis_registry();
  const IndexBasis basis = make_basis(spelling);
  for (auto _ : state) benchmark::DoNotOptimize(ibr->resolve(basis));
  state.SetItemsProcessed(state.iterations());
}

// the time per iteration is that of constructing one Index from a basis
void index_from_basis(benchmark::State &state, Spelling spelling) {
  const IndexBasis basis = make_basis(spelling);
  for (auto _ : state) benchmark::DoNotOptimize(Index(basis, 1));
  state.SetItemsProcessed(state.iterations());
}

}  // namespace

#define SEQUANT_NAMED_BASIS_BENCHMARK(fn, spelling)   \
  BENCHMARK_CAPTURE(fn, spelling, Spelling::spelling) \
      ->ArgName("extra_named")                        \
      ->Arg(0)                                        \
      ->Arg(4)                                        \
      ->Arg(16)                                       \
      ->Setup(setup)                                  \
      ->Teardown(teardown)

SEQUANT_NAMED_BASIS_BENCHMARK(resolve_basis, Named);
SEQUANT_NAMED_BASIS_BENCHMARK(resolve_basis, Bare);
SEQUANT_NAMED_BASIS_BENCHMARK(resolve_basis, Part);
SEQUANT_NAMED_BASIS_BENCHMARK(resolve_basis, Unregistered);

SEQUANT_NAMED_BASIS_BENCHMARK(index_from_basis, Space)
    ->ThreadRange(1, 16)
    ->UseRealTime();
SEQUANT_NAMED_BASIS_BENCHMARK(index_from_basis, Named)
    ->ThreadRange(1, 16)
    ->UseRealTime();
SEQUANT_NAMED_BASIS_BENCHMARK(index_from_basis, Bare)
    ->ThreadRange(1, 16)
    ->UseRealTime();
SEQUANT_NAMED_BASIS_BENCHMARK(index_from_basis, Part)
    ->ThreadRange(1, 16)
    ->UseRealTime();
SEQUANT_NAMED_BASIS_BENCHMARK(index_from_basis, Unregistered)
    ->ThreadRange(1, 16)
    ->UseRealTime();
