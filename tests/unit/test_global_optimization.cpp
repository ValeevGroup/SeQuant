#include <catch2/catch_test_macros.hpp>

#include "catch2_sequant.hpp"

#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/optimize/global_optimization.hpp>
#include <SeQuant/core/optimize/options.hpp>
#include <SeQuant/core/optimize/single_term.hpp>
#include <SeQuant/core/utility/exception.hpp>

#include <cstddef>
#include <vector>

namespace {
std::size_t count_tensors(const sequant::ExprPtr& expr) {
  using namespace sequant;
  if (expr.is<Tensor>()) return 1;
  std::size_t n = 0;
  if (expr.is<Product>() || expr.is<Sum>()) {
    for (const auto& f : *expr) n += count_tensors(f);
  }
  return n;
}
}  // namespace

TEST_CASE("objective function properties", "[optimize][global]") {
  using namespace sequant;
  STATIC_REQUIRE(properties(ObjectiveFunction::DenseFLOPs).additive);
  STATIC_REQUIRE(properties(ObjectiveFunction::DenseSize).additive);
  STATIC_REQUIRE(properties(ObjectiveFunction::DenseTimeSpace).additive);
  STATIC_REQUIRE_FALSE(properties(ObjectiveFunction::DenseSpaceTime).additive);
}

TEST_CASE("global optimization", "[optimize][global]") {
  using namespace sequant;

  SECTION("non-additive objectives are rejected") {
    std::vector<ExprPtr> roots{deserialize(L"A{a1;a2} B{a2;a3} C{a3;i1}")};
    opt::GlobalOptimizationOptions opts;
    opts.optimize.objective_function = ObjectiveFunction::DenseSpaceTime;
    REQUIRE_THROWS_AS(opt::global_optimize(roots, opts), sequant::Exception);
  }

  SECTION("forcing a block keeps the contraction order valid") {
    const auto expr = deserialize(L"A{a1;a2} B{a2;a3} C{a3;a4} D{a4;i1}");
    const auto extent = [](const Index&) -> std::size_t { return 10; };
    opt::detail::SubnetPool pool;
    opt::single_term_opt(expr.as<Product>(), extent, false, {}, nullptr, &pool);
    const std::vector<std::size_t> nets(pool.seen_nets.begin(),
                                        pool.seen_nets.end());
    REQUIRE(!nets.empty());
    for (std::size_t net : nets) {
      pool.forced = {net};
      const auto result = opt::single_term_opt(expr.as<Product>(), extent,
                                               false, {}, nullptr, &pool);
      REQUIRE(count_tensors(result) == 4);
    }
  }

  SECTION("shared subnetworks never get more expensive") {
    std::vector<ExprPtr> roots{deserialize(L"A{a1;a2} B{a2;a3} C{a3;i1}"),
                               deserialize(L"A{a1;a2} B{a2;a3} D{a3;i1}"),
                               deserialize(L"E{a1;a2} B{a2;a3} D{a3;i1}")};
    std::vector<std::size_t> leaves;
    for (const auto& r : roots) leaves.push_back(count_tensors(r));

    opt::GlobalOptimizationReport report = opt::global_optimize(roots);
    REQUIRE(report.n_terms == 3);
    REQUIRE(report.cost_global <= report.cost_standalone);
    REQUIRE(roots.size() == 3);
    for (std::size_t i = 0; i < roots.size(); ++i)
      REQUIRE(count_tensors(roots[i]) == leaves[i]);
  }
}
