#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/io/format.hpp>
#include <SeQuant/core/optimize/optimize.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/domain/mbpt/convention.hpp>

int main() {
  using namespace sequant;

  // start-snippet-1
  // registers the occupied ("i") / virtual ("a") spaces with concrete
  // extents, which optimize() needs to estimate contraction cost
  mbpt::load(mbpt::Convention::SR);

  // a chain of 3 tensors written as one flat Product; SeQuant does not
  // commit to a pairwise evaluation order until one is asked for
  auto expr = ex<Tensor>(L"A", bra{L"a_1"}, ket{L"i_1"}) *
              ex<Tensor>(L"B", bra{L"i_1"}, ket{L"i_2"}) *
              ex<Tensor>(L"C", bra{L"i_2"}, ket{L"a_2"});

  // the head of the result states the external indices, which are never
  // inferred from the expression
  ResultExpr result(Tensor(L"R", bra{L"a_1"}, ket{L"a_2"}), expr);

  // optimize() picks a pairwise contraction order (and, for a Sum, reorders
  // summands to share intermediates) that minimizes a cost metric -- by
  // default the total floating-point operation count, using
  // IndexBasis::extent() for index extents
  auto optimized = optimize(result).expression();

  std::wcout << optimized << std::endl;
  // end-snippet-1

  SEQUANT_ASSERT(optimized.is<Product>());

  {
    // start-snippet-2
    // results whose right-hand sides are optimized jointly; the head of each
    // is kept as it is
    std::vector<ResultExpr> results{
        ResultExpr(ex<Tensor>(L"R", bra{L"a_1"}, ket{L"a_2"})->as<Tensor>(),
                   optimized->clone())};

    OptimizeResults jointly = optimize_result(
        std::move(results),
        {.objective_function = ObjectiveFunction::DenseTimeSpace,
         .global = opt::GlobalOptimizationOptions{}});
    // end-snippet-2

    SEQUANT_ASSERT(jointly.global.has_value());
  }

  return 0;
}
