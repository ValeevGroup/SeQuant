#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_range.hpp>

#include "catch2_sequant.hpp"
#include "optimize_utils.hpp"

#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/optimize/external_indices.hpp>
#include <SeQuant/core/optimize/factorize.hpp>
#include <SeQuant/core/optimize/global/detail.hpp>
#include <SeQuant/core/optimize/optimize.hpp>
#include <SeQuant/core/optimize/options.hpp>
#include <SeQuant/core/optimize/permutations.hpp>
#include <SeQuant/core/optimize/schedule_pin.hpp>
#include <SeQuant/core/optimize/single_term.hpp>
#include <SeQuant/core/optimize/single_term_detail.hpp>
#include <SeQuant/core/optimize/sum.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/expr.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/domain/mbpt/convention.hpp>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <random>
#include <set>
#include <string>
#include <thread>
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

/// Whether \p expr contains a product whose factors are exactly the tensors
/// with the labels \p x and \p y
bool has_block(const sequant::ExprPtr& expr, std::wstring_view x,
               std::wstring_view y) {
  using namespace sequant;
  if (expr.is<Product>()) {
    const auto& p = expr.as<Product>();
    if (p.factors().size() == 2 && p.factors()[0].is<Tensor>() &&
        p.factors()[1].is<Tensor>()) {
      const auto a = p.factors()[0].as<Tensor>().label();
      const auto b = p.factors()[1].as<Tensor>().label();
      if ((a == x && b == y) || (a == y && b == x)) return true;
    }
  }
  if (expr.is<Product>() || expr.is<Sum>())
    for (const auto& f : *expr)
      if (has_block(f, x, y)) return true;
  return false;
}

/// \p exprs as right-hand sides of results with the matching heads
std::vector<sequant::ResultExpr> as_results(
    const std::vector<sequant::ExprPtr>& exprs) {
  using namespace sequant;
  std::vector<ResultExpr> results;
  for (const ExprPtr& expr : exprs) {
    const auto idxs = get_unique_indices(expr);
    results.emplace_back(
        Tensor(L"R", bra(idxs.bra), ket(idxs.ket), aux(idxs.aux)),
        expr->clone());
  }
  return results;
}

/// Default options of a global optimization
sequant::OptimizeOptions global_options() {
  using namespace sequant;
  return {.objective_function = ObjectiveFunction::DenseTimeSpace,
          .reorder = ReorderSum::NoReorder,
          .global = opt::GlobalOptimizationOptions{}};
}

/// Jointly optimizes \p roots in place
sequant::opt::GlobalOptimizationReport optimize_jointly(
    std::vector<sequant::ExprPtr>& roots,
    const sequant::OptimizeOptions& opts = global_options()) {
  auto optimized = sequant::optimize_result(as_results(roots), opts);
  for (std::size_t i = 0; i < roots.size(); ++i)
    roots[i] = optimized.results.at(i).expression();
  return optimized.global.value();
}

/// A naive factorization of common factors, to test the alternatives of the
/// global optimization with: every two products of a sum that share a tensor,
/// `a b + a c -> a (b + c)`
std::vector<sequant::opt::SumAlternative> factor_pairs(
    const sequant::ExprPtr& sum, const sequant::IndexSet&) {
  using namespace sequant;
  const auto& summands = sum->as<Sum>().summands();
  const auto rest_of = [](const Product& p, std::size_t without) {
    std::vector<ExprPtr> factors;
    for (std::size_t k = 0; k < p.factors().size(); ++k)
      if (k != without) factors.push_back(p.factor(k)->clone());
    if (factors.size() == 1 && p.scalar() == 1) return factors.front();
    return ex<Product>(p.scalar(), factors.begin(), factors.end(),
                       Product::Flatten::No);
  };
  std::vector<opt::SumAlternative> result;
  for (std::size_t i = 0; i < summands.size(); ++i)
    for (std::size_t j = i + 1; j < summands.size(); ++j) {
      if (!summands[i]->is<Product>() || !summands[j]->is<Product>()) continue;
      const auto& a = summands[i]->as<Product>();
      const auto& b = summands[j]->as<Product>();
      for (std::size_t x = 0; x < a.factors().size(); ++x)
        for (std::size_t y = 0; y < b.factors().size(); ++y) {
          if (!a.factor(x)->is<Tensor>() || *a.factor(x) != *b.factor(y))
            continue;
          if (a.factors().size() < 2 || b.factors().size() < 2) continue;
          std::vector<ExprPtr> factors{
              a.factor(x)->clone(),
              ex<Sum>(ExprPtrList{rest_of(a, x), rest_of(b, y)})};
          result.push_back({{i, j},
                            ex<Product>(1, factors.begin(), factors.end(),
                                        Product::Flatten::No)});
        }
    }
  return result;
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
    OptimizeOptions opts = global_options();
    opts.objective_function = ObjectiveFunction::DenseSpaceTime;
    REQUIRE_THROWS_AS(optimize_jointly(roots, opts), sequant::Exception);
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

    opt::GlobalOptimizationReport report = optimize_jointly(roots);
    REQUIRE(report.n_terms == 3);
    REQUIRE(report.cost_global <= report.cost_standalone);
    REQUIRE(report.cost_single_term_cse < report.cost_single_term);
    REQUIRE(report.cost_global <= report.cost_single_term_cse);
    REQUIRE(roots.size() == 3);
    for (std::size_t i = 0; i < roots.size(); ++i)
      REQUIRE(count_tensors(roots[i]) == leaves[i]);
  }

  SECTION("terms are independent of each other without sharing") {
    const auto make = [] {
      // The second term computes exactly what the first one does
      return std::vector<ExprPtr>{deserialize(L"A{a1;a2} B{a2;a3} C{a3;i1}"),
                                  deserialize(L"A{a1;a2} B{a2;a3} C{a3;i1}")};
    };
    const std::vector<opt::GlobalMethod> methods{opt::CoordinateDescent{},
                                                 opt::ProgressiveFreeze{},
                                                 opt::Genetic{.seed = 1}};
    for (const opt::GlobalMethod& method : methods) {
      CAPTURE(method.index());
      OptimizeOptions opts = global_options();
      opts.global->method = method;
      auto shared_roots = make();
      const auto shared = optimize_jointly(shared_roots, opts);

      opts.global->share_subexpressions = false;
      auto independent_roots = make();
      const auto independent = optimize_jointly(independent_roots, opts);
      REQUIRE(independent.cost_global > shared.cost_global);
    }
  }
}

namespace {
/// Whether \p expr has a product with a sum of tensors of label \p label as a
/// factor
bool has_sum_of(const sequant::ExprPtr& expr, std::wstring_view label) {
  using namespace sequant;
  if (expr.is<Product>()) {
    for (const auto& f : expr.as<Product>().factors())
      if (f.is<Sum>() && f.as<Sum>().size() >= 2 &&
          std::ranges::all_of(f.as<Sum>().summands(), [&](const ExprPtr& t) {
            return (t.is<Product>() && t.as<Product>().factors().size() == 1 &&
                    t.as<Product>().factors()[0].is<Tensor>() &&
                    t.as<Product>().factors()[0].as<Tensor>().label() ==
                        label) ||
                   (t.is<Tensor>() && t.as<Tensor>().label() == label);
          }))
        return true;
  }
  if (expr.is<Product>() || expr.is<Sum>())
    for (const auto& f : *expr)
      if (has_sum_of(f, label)) return true;
  return false;
}

/// The methods that support fusion
const std::vector<sequant::opt::GlobalMethod>& fusion_methods() {
  using namespace sequant::opt;
  static const std::vector<GlobalMethod> methods{
      CoordinateDescent{}, CoordinateDescent{.block_moves = false},
      CoordinateDescent{.release_moves = false}, ProgressiveFreeze{},
      Genetic{.seed = 1}};
  return methods;
}
}  // namespace

TEST_CASE("fusion of permuted terms", "[optimize][global]") {
  using namespace sequant;
  const std::size_t method_index =
      GENERATE(range(std::size_t{0}, fusion_methods().size()));
  CAPTURE(method_index);

  const auto input = [](std::initializer_list<const wchar_t*> terms) {
    std::wstring text;
    for (const wchar_t* t : terms) text += t;
    return std::vector<ExprPtr>{deserialize(text)};
  };
  const wchar_t* t1 =
      L" + 4 A{a3,a4;a2}:N-N-N T1{a2;i2}:N-N-N g{i2,i1;a3,a1}:N-S-S";
  const wchar_t* t2 =
      L" - 2 A{a3,a4;a2}:N-N-N T1{a2;i2}:N-N-N g{i1,i2;a3,a1}:N-S-S";
  OptimizeOptions opts = global_options();
  opts.global->method = fusion_methods()[method_index];
  opts.global->fuse = true;

  SECTION("terms that share nothing are fused") {
    auto roots = input({t1, t2});
    opts.roofline.flops_per_element_access = 0;
    const auto report = optimize_jointly(roots, opts);
    REQUIRE(report.n_fused_groups == 1);
    REQUIRE(report.n_fusion_moves >= 1);
    REQUIRE(has_sum_of(roots.front(), L"g"));
    REQUIRE(report.cost_global < report.cost_standalone);
  }

  SECTION("the fused terms can be reordered") {
    auto roots = input({t1, t2, L" + B{i1;a2} C{a2,a4;a3} D{a3;a1}"});
    opts.reorder = ReorderSum::Reorder;
    opts.roofline.flops_per_element_access = 0;
    const auto report = optimize_jointly(roots, opts);
    REQUIRE(report.n_fused_groups == 1);
    REQUIRE(has_sum_of(roots.front(), L"g"));
  }

  SECTION("nothing is fused without the option") {
    auto roots = input({t1, t2});
    opts.global->fuse = false;
    const auto report = optimize_jointly(roots, opts);
    REQUIRE(report.n_fused_groups == 0);
    REQUIRE_FALSE(has_sum_of(roots.front(), L"g"));
  }

  SECTION("an expensive sum prevents the fusion") {
    auto roots = input({t1, t2});
    opts.roofline.flops_per_element_access = 1000000;
    opts.roofline.fast_mem_elems = 0;
    const auto report = optimize_jointly(roots, opts);
    REQUIRE(report.n_fused_groups == 0);
    REQUIRE_FALSE(has_sum_of(roots.front(), L"g"));
  }

  SECTION("the genetic algorithm is not worse than the descent") {
    opts.roofline.flops_per_element_access = 0;
    auto descent_roots = input({t1, t2});
    opts.global->method = opt::CoordinateDescent{};
    const auto descent = optimize_jointly(descent_roots, opts);
    auto genetic_roots = input({t1, t2});
    opts.global->method = opt::Genetic{.seed = 3};
    const auto genetic = optimize_jointly(genetic_roots, opts);
    REQUIRE(genetic.cost_global <= descent.cost_global);
  }

  SECTION("products that other expressions use as well are not given up") {
    // T1 g in both orders is needed on its own as well
    opts.roofline.flops_per_element_access = 0;
    std::vector<ExprPtr> roots{
        deserialize(L" + 4 T1{a2;i2}:N-N-N g{i2,i1;a2,a1}:N-S-S"
                    L" - 2 T1{a2;i2}:N-N-N g{i1,i2;a2,a1}:N-S-S"),
        deserialize(L"T1{a2;i2}:N-N-N g{i2,i1;a2,a1}:N-S-S"),
        deserialize(L"T1{a2;i2}:N-N-N g{i1,i2;a2,a1}:N-S-S")};
    const auto report = optimize_jointly(roots, opts);
    REQUIRE(report.n_fused_groups == 0);
    REQUIRE_FALSE(has_sum_of(roots.front(), L"g"));
  }
}

TEST_CASE("sums of permuted tensors in one product", "[optimize][global]") {
  using namespace sequant;
  const std::size_t method_index =
      GENERATE(range(std::size_t{0}, fusion_methods().size()));
  CAPTURE(method_index);
  // Both sums have the same structure but different indices: they must not be
  // mistaken for each other
  const ExprPtr original = deserialize(
      L"(g{i2,i1;a3,a1}:N-S-S - g{i1,i2;a3,a1}:N-S-S)"
      L" (g{i4,i3;a4,a2}:N-S-S - g{i3,i4;a4,a2}:N-S-S)"
      L" T1{a1;i3}:N-N-N T2{a2;i2}:N-N-N");
  for (const bool fuse : {false, true}) {
    CAPTURE(fuse);
    std::vector<ExprPtr> roots{original->clone()};
    OptimizeOptions opts = global_options();
    opts.global->method = fusion_methods()[method_index];
    opts.global->fuse = fuse;
    optimize_jointly(roots, opts);

    ExprPtr diff = ex<Sum>(ExprPtrList{
        roots.front()->clone(),
        ex<Product>(Constant::scalar_type{-1}, ExprPtrList{original->clone()},
                    Product::Flatten::No)});
    expand(diff);
    simplify(diff);
    REQUIRE(((diff.is<Constant>() && diff.as<Constant>().value() == 0) ||
             (diff.is<Sum>() && diff.as<Sum>().size() == 0)));
  }
}

TEST_CASE("sums that differ by a coefficient are not one sum factor",
          "[optimize][global]") {
  using namespace sequant;
  OptimizeOptions opts = global_options();
  opts.global->fuse = true;
  const auto cost_of = [&](const wchar_t* second_sum) {
    std::vector<ExprPtr> roots{
        deserialize(L"(A{a1;a2} + B{a1;a2}) X{a2;i1} Y{i1;i2}"),
        deserialize(std::wstring(second_sum) + L" X{a2;i1} Y{i1;i2}")};
    return optimize_jointly(roots, opts).cost_global;
  };
  // A - B is as different from A + B as C + D is
  REQUIRE(cost_of(L"(A{a1;a2} - B{a1;a2})") ==
          cost_of(L"(C{a1;a2} + D{a1;a2})"));
}

TEST_CASE("a sum factor is volatile if a tensor in it is",
          "[optimize][global]") {
  using namespace sequant;
  for (const bool fuse : {false, true}) {
    CAPTURE(fuse);
    const auto cost_with_volatile = [&](std::wstring_view label) {
      OptimizeOptions opts = global_options();
      opts.global->fuse = fuse;
      opts.volatile_weight = 10;
      opts.batch_policy.is_volatile_leaf = [label](const Tensor& t) {
        return t.label() == label;
      };
      std::vector<ExprPtr> roots{
          deserialize(L"(A{a1;a2} + B{a1;a2}) X{a2;i1} Y{i1;i2}")};
      return optimize_jointly(roots, opts).cost_global;
    };
    // the sum is formed (and contracted) again whenever A changes, and not
    // when only a tensor outside of it does
    REQUIRE(cost_with_volatile(L"A") > cost_with_volatile(L"Z"));
    REQUIRE(cost_with_volatile(L"B") == cost_with_volatile(L"A"));
  }
}

TEST_CASE("the sum factor of a fusion is sized by inner_pow",
          "[optimize][global][osv]") {
  using namespace sequant;
  // the integer extent hook must never be asked for a composite index
  OptimizeOptions opts = global_options();
  opts.idx_to_extent = [](const Index& ix) -> std::size_t {
    if (ix.has_proto_indices())
      throw Exception("integer extent asked for a composite");
    return 10;
  };
  opts.inner_pow = [](const Index&, std::size_t) -> double { return 7.0; };
  opts.global->fuse = true;
  opts.roofline.flops_per_element_access = 0;
  std::vector<ExprPtr> roots{
      deserialize(L" + 4 A{a3;a2} T1{a2;i2} g{i2,i1;a3,a1<i1,i2>}"
                  L" - 2 A{a3;a2} T1{a2;i2} g{i1,i2;a3,a1<i1,i2>}")};
  const auto report = optimize_jointly(roots, opts);
  REQUIRE(report.n_terms >= 2);
}

TEST_CASE("fusion without sharing", "[optimize][global]") {
  using namespace sequant;
  const std::size_t method_index =
      GENERATE(range(std::size_t{0}, fusion_methods().size()));
  CAPTURE(method_index);
  // The products T1 g are needed on their own as well, which is no reason to
  // keep the terms apart if nothing is computed once for several terms
  std::vector<ExprPtr> roots{
      deserialize(L" + 4 T1{a2,a3;i2}:N-N-N g{i2,i1;a2,a1}:N-S-S"
                  L" - 2 T1{a2,a3;i2}:N-N-N g{i1,i2;a2,a1}:N-S-S"),
      deserialize(L"T1{a2,a3;i2}:N-N-N g{i2,i1;a2,a1}:N-S-S"),
      deserialize(L"T1{a2,a3;i2}:N-N-N g{i1,i2;a2,a1}:N-S-S")};
  OptimizeOptions opts = global_options();
  opts.global->method = fusion_methods()[method_index];
  opts.global->fuse = true;
  opts.roofline.flops_per_element_access = 0;
  opts.global->share_subexpressions = false;
  const auto report = optimize_jointly(roots, opts);
  REQUIRE(report.n_fused_groups == 1);
  REQUIRE(has_sum_of(roots.front(), L"g"));
}

TEST_CASE("progressive freezing", "[optimize][global]") {
  using namespace sequant;

  // The example of Hartono et al.: v = c a d can be factorized as (c a) d or
  // c (a d) at the same cost. Only (c a) is shared with w = c a e (which on its
  // own prefers (a e)), so v (the more expensive term, fixed first) has to
  // choose (c a), and w then uses it.
  for (const bool reversed : {false, true}) {
    std::vector<ExprPtr> roots;
    if (!reversed) {
      roots = {deserialize(L"C{i1;a1} A{a1;a2} D{a2;i2}"),
               deserialize(L"C{i1;a1} A{a1;a2} E{a2;a3}")};
    } else {
      roots = {deserialize(L"E{a2;a3} A{a1;a2} C{i1;a1}"),
               deserialize(L"D{a2;i2} A{a1;a2} C{i1;a1}")};
    }
    OptimizeOptions opts = global_options();
    opts.idx_to_extent = [](const Index& ix) -> std::size_t {
      const auto label = ix.label();
      if (label == L"a3") return 5;
      return label.front() == L'i' ? 10 : 50;
    };
    opts.global->method = opt::ProgressiveFreeze{};
    const opt::GlobalOptimizationReport report = optimize_jointly(roots, opts);
    REQUIRE(report.n_terms == 2);
    REQUIRE(report.iterations == 2);
    // both use the shared block; the cheap alternative (a d) is not taken
    for (const auto& r : roots) REQUIRE(has_block(r, L"C", L"A"));
    REQUIRE(!has_block(roots[reversed ? 1 : 0], L"A", L"D"));
  }
}

TEST_CASE("block moves of subnetworks that no term computes",
          "[optimize][global]") {
  using namespace sequant;

  // Alone, each term is cheapest as (A B) C and (D B) C, respectively
  // (1600 against 1800 operations). Sharing B C costs 1000 + 800 + 800
  // operations in total, less than the 3200 of the two terms on their own, but
  // no single term gains by switching, and none computes B C to begin with.
  const auto run = [](opt::BlockMoveOptions::Subnetworks subnetworks) {
    std::vector<ExprPtr> roots{deserialize(L"A{i1;a1} B{a1;a2} C{a2;i2}"),
                               deserialize(L"D{i3;a1} B{a1;a2} C{a2;i2}")};
    OptimizeOptions opts = global_options();
    opts.objective_function = ObjectiveFunction::DenseFLOPs;
    opts.idx_to_extent = [](const Index& ix) -> std::size_t {
      const auto label = ix.label();
      return label == L"i1" || label == L"i3" ? 8 : 10;
    };
    opt::CoordinateDescent method;
    method.block_move_options.subnetworks = subnetworks;
    opts.global->method = method;
    optimize_jointly(roots, opts);
    return std::pair{has_block(roots[0], L"B", L"C"),
                     has_block(roots[1], L"B", L"C")};
  };

  REQUIRE(run(opt::BlockMoveOptions::Subnetworks::AlreadyComputed) ==
          std::pair{false, false});
  REQUIRE(run(opt::BlockMoveOptions::Subnetworks::AllShared) ==
          std::pair{true, true});
}

TEST_CASE("simulated annealing", "[optimize][global]") {
  using namespace sequant;

  const std::vector<opt::GlobalMethod> methods{
      opt::CoordinateDescent{}, opt::ProgressiveFreeze{},
      opt::Genetic{.generations = 2, .seed = 5}};
  using Rule = opt::Annealing::Rule;
  const auto run = [](const opt::GlobalMethod& method,
                      std::optional<std::uint64_t> seed,
                      Rule rule = Rule::Metropolis) {
    std::vector<ExprPtr> roots{deserialize(L"A{a1;a2} B{a2;a3} C{a3;i1}"),
                               deserialize(L"A{a1;a2} B{a2;a3} D{a3;i1}"),
                               deserialize(L"E{a1;a2} B{a2;a3} D{a3;i1}")};
    OptimizeOptions opts = global_options();
    opts.global->method = method;
    opts.global->fuse = true;
    opts.global->acceptance =
        opt::Annealing{.rule = rule, .temperature = 50, .seed = seed};
    return optimize_jointly(roots, opts);
  };

  for (const opt::GlobalMethod& method : methods) {
    for (const Rule rule : {Rule::Metropolis, Rule::Threshold}) {
      const auto first = run(method, 7, rule);
      const auto second = run(method, 7, rule);
      REQUIRE(first.cost_global == second.cost_global);
      REQUIRE(first.cost_global <= first.cost_standalone);
    }
  }
  REQUIRE(run(methods[0], 7).seed == 7);
  // the seed of the method is reported before that of the annealing
  REQUIRE(run(methods[2], 7).seed == 5);
  // without a seed a random one is drawn (and reported)
  REQUIRE(run(methods[0], std::nullopt).seed != 0);
  // 0 is a seed like any other
  REQUIRE(run(opt::Genetic{.generations = 2, .seed = 0}, std::nullopt).seed ==
          0);

  // the moves after freezing can only go up here (the tiny temperature accepts
  // little, the huge one anything), which must not lose the frozen state
  const auto freeze = [](const opt::Acceptance& acceptance) {
    std::vector<ExprPtr> roots{
        deserialize(L"X{i1;a1} Y{a1;a2} Z{a2;i2}"),
        deserialize(L"X{i1;a1} Y{a1;a2} W{a2;a3}"),
        deserialize(L"A{a1;a2} D{a2;a3} F{a3;i1} + A{a1;a2} D{a2;a3} E{a3;i1}"
                    " + A{a1;i2} C{i2;a3} E{a3;i1} + B{a1;a2} D{a2;i3} "
                    "F{i3;i1}"),
        deserialize(L"A{a1;i2} D{i2;a3} E{a3;i1} + B{a1;a2} C{a2;a3} E{a3;i1}"
                    " + B{a1;i2} C{i2;a3} F{a3;i1} + A{a1;a2} D{a2;a3} "
                    "E{a3;i1}")};
    OptimizeOptions opts = global_options();
    opts.idx_to_extent = [](const Index& idx) {
      return idx.space().base_key() == L"i" ? std::size_t{10} : std::size_t{50};
    };
    opts.global->method = opt::ProgressiveFreeze{};
    opts.global->fuse = true;
    opts.global->acceptance = acceptance;
    return optimize_jointly(roots, opts).cost_global;
  };
  const auto strict = freeze(opt::StrictAcceptance{});
  for (std::uint64_t seed : {1, 2, 3}) {
    for (const Rule rule : {Rule::Metropolis, Rule::Threshold})
      REQUIRE(
          freeze(opt::Annealing{
              .rule = rule, .temperature = 1000, .sweeps = 2, .seed = seed}) <=
          strict);
  }

  std::vector<ExprPtr> roots{deserialize(L"A{a1;a2} B{a2;a3} C{a3;i1}")};
  OptimizeOptions bad = global_options();
  bad.global->acceptance = opt::Annealing{.temperature = 0};
  REQUIRE_THROWS_AS(optimize_jointly(roots, bad), sequant::Exception);
  bad.global->acceptance = opt::Annealing{.cooling = 1.5};
  REQUIRE_THROWS_AS(optimize_jointly(roots, bad), sequant::Exception);
}

TEST_CASE("genetic algorithm", "[optimize][global]") {
  using namespace sequant;

  const auto run = [](std::uint64_t seed) {
    std::vector<ExprPtr> roots{deserialize(L"A{a1;a2} B{a2;a3} C{a3;i1}"),
                               deserialize(L"A{a1;a2} B{a2;a3} D{a3;i1}"),
                               deserialize(L"E{a1;a2} B{a2;a3} D{a3;i1}")};
    opt::Genetic method;
    method.population = 6;
    method.generations = 5;
    method.seed = seed;
    OptimizeOptions opts = global_options();
    opts.global->method = method;
    auto report = optimize_jointly(roots, opts);
    REQUIRE(roots.size() == 3);
    return report;
  };
  const auto first = run(3);
  REQUIRE(first.seed == 3);
  REQUIRE(first.cost_global <= first.cost_standalone);
  REQUIRE(first.cost_global == run(3).cost_global);

  // the best state survives even if all others are exchanged
  for (std::uint64_t seed : {1, 2, 3}) {
    std::vector<ExprPtr> exchanged{deserialize(L"A{a1;a2} B{a2;a3} C{a3;i1}"),
                                   deserialize(L"A{a1;a2} B{a2;a3} D{a3;i1}"),
                                   deserialize(L"E{a1;a2} B{a2;a3} D{a3;i1}")};
    opt::Genetic all_exchanged;
    all_exchanged.population = 4;
    all_exchanged.generations = 4;
    all_exchanged.exchange = 100;
    all_exchanged.seed = seed;
    OptimizeOptions options = global_options();
    options.global->method = all_exchanged;
    const auto report = optimize_jointly(exchanged, options);
    REQUIRE(report.cost_global <= report.cost_standalone);
  }

  OptimizeOptions bad = global_options();
  opt::Genetic method;
  method.population = 1;
  bad.global->method = method;
  std::vector<ExprPtr> roots{deserialize(L"A{a1;a2} B{a2;a3} C{a3;i1}")};
  REQUIRE_THROWS_AS(optimize_jointly(roots, bad), sequant::Exception);
}

TEST_CASE("global optimization through optimize()", "[optimize][global]") {
  using namespace sequant;

  const std::vector<ExprPtr> roots{deserialize(L"A{a1;a2} B{a2;a3} C{a3;i1}"),
                                   deserialize(L"A{a1;a2} B{a2;a3} D{a3;i1}")};
  const auto inputs = as_results(roots);

  SECTION("heads are kept and the input is left alone") {
    auto copies = as_results(roots);
    const auto results = optimize(copies, global_options());
    REQUIRE(results.size() == inputs.size());
    for (std::size_t i = 0; i < results.size(); ++i) {
      REQUIRE(results[i].result_as_tensor() == inputs[i].result_as_tensor());
      REQUIRE(*copies[i].expression() == *inputs[i].expression());
      REQUIRE(results[i].expression().get() != copies[i].expression().get());
    }
  }

  SECTION("without global, every expression is optimized on its own") {
    const OptimizeOptions opts{};
    const auto optimized = optimize_result(as_results(roots), opts);
    REQUIRE_FALSE(optimized.global.has_value());
    for (std::size_t i = 0; i < roots.size(); ++i)
      REQUIRE(*optimized.results[i].expression() ==
              *test::optimize_headless(roots[i]->clone(), opts));
  }

  SECTION("single expressions") {
    const auto from_expr =
        test::optimize_result_headless(roots[0], global_options());
    REQUIRE(from_expr.global.value().n_terms == 1);
    const auto from_result = optimize_result(inputs[0], global_options());
    REQUIRE(from_result.global.value().n_terms == 1);
    REQUIRE(*from_result.expr == *from_expr.expr);
    REQUIRE_FALSE(optimize_result(inputs[0]).global.has_value());
  }

  SECTION("options that are not supported are rejected") {
    OptimizeOptions opts = global_options();
    opts.term_batch_axes =
        std::make_shared<decltype(opts.term_batch_axes)::element_type>();
    REQUIRE_THROWS_AS(optimize_result(as_results(roots), opts),
                      sequant::Exception);
    opts = global_options();
    opt::schedule::RecordSession recording("R");
    opts.recording = &recording;
    REQUIRE_THROWS_AS(optimize_result(as_results(roots), opts),
                      sequant::Exception);
  }

  SECTION("the summands are reordered on request") {
    // the summands that share an intermediate are not adjacent in the input
    const ExprPtr sum = deserialize(
        L"A{a1;a2} B{a2;a3} C{a3;a4} + E{a1;a2} F{a2;a3} G{a3;a4}"
        L" + D{a1;a2} B{a2;a3} C{a3;a4}");
    OptimizeOptions opts = global_options();
    const auto unordered = test::optimize_headless(sum->clone(), opts);
    opts.reorder = ReorderSum::Reorder;
    const auto ordered = test::optimize_headless(sum->clone(), opts);
    REQUIRE(*ordered == *ex<Sum>(opt::reorder(unordered->as<Sum>())));
    REQUIRE_FALSE(*ordered == *unordered);
  }
}

TEST_CASE("sums that differ only in the order of their slots",
          "[optimize][global]") {
  using namespace sequant;
  // The second sum is the first one with the opposite sign; both have the same
  // placeholder indices up to the order of the slots
  const ExprPtr original = deserialize(
      L"C{i1;i2}:N-S-S (A{a1;a2}:N-S-S - A{a2;a1}:N-S-S)"
      L" (A{a2;a1}:N-S-S - A{a1;a2}:N-S-S)");
  std::vector<ExprPtr> roots{original->clone()};
  optimize_jointly(roots);

  const auto contains = [](const auto& self, const ExprPtr& expr,
                           const ExprPtr& sought) -> bool {
    if (*expr == *sought) return true;
    if (expr.is<Product>() || expr.is<Sum>())
      for (const auto& f : *expr)
        if (self(self, f, sought)) return true;
    return false;
  };
  // the first sum is kept as written, and the second is written like it
  REQUIRE(contains(contains, roots.front(), original.as<Product>().factor(1)));
  ExprPtr expected = original->clone();
  ExprPtr result = roots.front()->clone();
  expand(expected);
  expand(result);
  ExprPtr difference = expected - result;
  simplify(difference);
  REQUIRE(difference == ex<Constant>(0));
}

TEST_CASE("global optimization needs the external indices of every root",
          "[optimize][global][externals]") {
  using namespace sequant;
  if (assert_behavior() == AssertBehavior::Abort) return;

  std::vector<ExprPtr> roots{deserialize(L"A{a1;i1} B{i1;a2} C{a2;i2}")};
  REQUIRE_THROWS_AS(opt::detail::global::optimize_jointly(
                        roots, global_options(), /* externals = */ {}),
                    Exception);
}

TEST_CASE("global optimization takes the external indices from the heads",
          "[optimize][global][externals]") {
  using namespace sequant;

  // a_5 occurs on A and B, and the heads keep it (see test_optimize.cpp)
  OptimizeOptions opts = global_options();
  opts.idx_to_extent = [](const Index& ix) -> std::size_t {
    return ix.label() == L"i_2" ? 3 : 30;
  };
  auto result = deserialize<ResultExpr>(
      L"R{i1;i4;a5} = A{i1;i2;a5} B{i2;i3;a5} C{i3;i4}");
  const auto first_pair_is = [](const ExprPtr& expr, std::wstring_view x,
                                std::wstring_view y) {
    for (const ExprPtr& f : expr.as<Product>().factors())
      if (f.is<Product>()) {
        const auto& pair = f.as<Product>().factors();
        return pair.size() == 2 && pair[0].as<Tensor>().label() == x &&
               pair[1].as<Tensor>().label() == y;
      }
    return false;
  };

  SECTION("a product") {
    REQUIRE(first_pair_is(
        test::optimize_result_headless(result.expression(), opts).expr, L"A",
        L"B"));
    const auto optimized = optimize_result({result, result}, opts);
    for (const ResultExpr& r : optimized.results)
      REQUIRE(first_pair_is(r.expression(), L"B", L"C"));
  }

  SECTION("a sum factor that uses the index twice in a summand") {
    auto mixed = deserialize<ResultExpr>(
        L"R{i1;i4;a5} = (A{i1;i2;a5} B{i2;i3;a5} + D{i1;i3;a5}) C{i3;i4}");
    const auto optimized = optimize(mixed.clone(), opts).expression();
    REQUIRE(count_tensors(optimized) == count_tensors(mixed.expression()));
    REQUIRE(optimized.is<Product>());
    REQUIRE(optimized.as<Product>().factors().size() == 2);
  }

  SECTION("a sum of permuted tensors that uses an external index twice") {
    // i1 is open in the head and used twice by every summand
    auto permuted = deserialize<ResultExpr>(
        L"R{i1;a1} = (A{i1,i2;i1} + A{i2,i1;i1}) C{a1;i2}");
    const auto optimized = optimize(permuted.clone(), opts).expression();
    REQUIRE(count_tensors(optimized) == count_tensors(permuted.expression()));
  }
}

namespace {

/// A tree of a chain X0 X1 ... of matrices: what it computes, and the cost of
/// its contractions by that
struct ChainTree {
  std::wstring id;
  std::map<std::wstring, std::size_t> nodes;
};

/// All trees over the consecutive matrices [\p begin, \p end) of a chain
/// without outer products. \p labels are those of the matrices, matrix k
/// connects the dimensions \p dims[k] and \p dims[k+1]
std::vector<ChainTree> chain_trees(const std::wstring& labels,
                                   const std::vector<std::size_t>& dims,
                                   std::size_t begin, std::size_t end) {
  if (end - begin == 1) return {{labels.substr(begin, 1), {}}};
  std::vector<ChainTree> result;
  for (std::size_t mid = begin + 1; mid < end; ++mid)
    for (const ChainTree& l : chain_trees(labels, dims, begin, mid))
      for (const ChainTree& r : chain_trees(labels, dims, mid, end)) {
        ChainTree tree{L"(" + l.id + r.id + L")", l.nodes};
        tree.nodes.insert(r.nodes.begin(), r.nodes.end());
        tree.nodes[tree.id] = dims[begin] * dims[mid] * dims[end];
        result.push_back(std::move(tree));
      }
  return result;
}

/// The least cost of the distinct contractions of the chains \p terms, plus one
/// addition for every term whose value another term has too
std::size_t brute_force(const std::vector<std::wstring>& terms,
                        const std::vector<std::size_t>& dims) {
  std::vector<std::vector<ChainTree>> trees;
  for (const auto& t : terms)
    trees.push_back(chain_trees(t, dims, 0, t.size()));
  std::size_t best = std::numeric_limits<std::size_t>::max();
  std::map<std::wstring, std::size_t> nodes;
  std::map<std::wstring, std::size_t> results;
  const std::function<void(std::size_t)> visit = [&](std::size_t k) {
    if (k == trees.size()) {
      std::size_t sum = 0;
      for (const auto& [id, cost] : nodes) sum += cost;
      for (const auto& [id, count] : results)
        if (count >= 2) sum += count * dims.front() * dims.back();
      best = std::min(best, sum);
      return;
    }
    const auto saved = nodes;
    for (const ChainTree& tree : trees[k]) {
      nodes.insert(tree.nodes.begin(), tree.nodes.end());
      ++results[tree.id];
      visit(k + 1);
      if (--results[tree.id] == 0) results.erase(tree.id);
      nodes = saved;
    }
  };
  visit(0);
  return best;
}

}  // namespace

TEST_CASE("options of the genetic algorithm", "[optimize][global]") {
  using namespace sequant;
  using Genetic = opt::Genetic;

  const auto run = [](const Genetic& method) {
    std::vector<ExprPtr> roots{deserialize(L"A{a1;a2} B{a2;a3} C{a3;i1}"),
                               deserialize(L"A{a1;a2} B{a2;a3} D{a3;i1}"),
                               deserialize(L"E{a1;a2} B{a2;a3} D{a3;i1}")};
    OptimizeOptions opts = global_options();
    opts.global->method = method;
    const auto report = optimize_jointly(roots, opts);
    REQUIRE(report.cost_global <= report.cost_standalone);
    return report;
  };

  Genetic method{.seed = 2};
  method.crossover = Genetic::Crossover::Uniform;
  for (const auto moves :
       {Genetic::LocalSearchMoves::Terms, Genetic::LocalSearchMoves::Shared}) {
    method.local_search_moves = moves;
    method.local_search = 100;
    method.block_mutation = 100;
    method.min_mutation = 100;
    method.tournament = 1;
    run(method);
  }

  // without improvement the search stops after the restarts
  method = {.generations = 1000, .seed = 2};
  method.patience = 3;
  method.restarts = 1;
  REQUIRE(run(method).generations < 20);
  method.patience = 0;
  method.generations = 30;
  REQUIRE(run(method).generations == 30);
  method.time_limit = 1e-9;
  REQUIRE(run(method).generations == 0);

  const std::vector<Genetic> invalid{
      Genetic{.tournament = 0}, Genetic{.local_search = 101},
      Genetic{.time_limit = 0.0},
      Genetic{.initial_states = {.sequential = false,
                                 .coordinate_descent = false,
                                 .progressive_freeze = false}}};
  for (const Genetic& bad : invalid)
    REQUIRE_THROWS_AS(run(bad), sequant::Exception);
}

TEST_CASE("candidate spaces of the genetic algorithm", "[optimize][global]") {
  using namespace sequant;
  using Candidates = opt::Genetic::Candidates;

  SECTION("All holds every tree") {
    const std::vector<std::pair<std::wstring, std::size_t>> cases{
        {L"A{a1;a2} B{a2;a3} C{a3;i1}", 3},
        {L"A{a1;a2} B{a2;a3} C{a3;a4} D{a4;i1}", 15},
        {L"A{a1;a2} B{a2;a3} C{a3;a4} D{a4;a5} E{a5;i1}", 105}};
    for (const auto& [input, n_trees] : cases) {
      std::vector<ExprPtr> roots{deserialize(input)};
      OptimizeOptions opts = global_options();
      opts.prune_outer_products = false;
      opts.global->method = opt::Genetic{
          .candidates = Candidates::All, .generations = 1, .seed = 1};
      REQUIRE(optimize_jointly(roots, opts).n_candidates == n_trees);
    }
  }

  SECTION("an intermediate that one term computes twice is paid for once") {
    // without sharing between terms, both occurrences of A B still are one
    std::vector<ExprPtr> roots{
        deserialize(L"A{i1;a1} B{a1;i2} A{i2;a2} B{a2;i3}")};
    for (const auto space : {Candidates::Blocks, Candidates::Beam,
                             Candidates::Dominant, Candidates::All}) {
      std::vector<ExprPtr> descent{roots[0]->clone()};
      std::vector<ExprPtr> genetic{roots[0]->clone()};
      OptimizeOptions opts = global_options();
      opts.global->share_subexpressions = false;
      // small occupied and large virtual: (A B) (A B) is the optimum
      opts.idx_to_extent = [](const Index& i) -> std::size_t {
        return i.space() == Index(L"a1").space() ? 20 : 2;
      };
      const auto expected = optimize_jointly(descent, opts).cost_global;
      opts.global->method = opt::Genetic{.candidates = space, .seed = 1};
      REQUIRE(optimize_jointly(genetic, opts).cost_global <= expected);
    }
  }

  SECTION("too many candidates") {
    std::vector<ExprPtr> roots{
        deserialize(L"A{a1;a2} B{a2;a3} C{a3;a4} D{a4;i1}")};
    OptimizeOptions opts = global_options();
    opts.global->method = opt::Genetic{.candidates = Candidates::All,
                                       .max_candidates_per_term = 2};
    REQUIRE_THROWS_AS(optimize_jointly(roots, opts), sequant::Exception);
    opts.global->method = opt::Genetic{.candidates = Candidates::Beam,
                                       .max_candidates_per_term = 2};
    REQUIRE_NOTHROW(optimize_jointly(roots, opts));
    // a candidate of each of two terms is one too many
    roots.push_back(deserialize(L"A{a1;a2} B{a2;a3} E{a3;i1}"));
    opts.global->method = opt::Genetic{.max_candidates_total = 1};
    REQUIRE_THROWS_AS(optimize_jointly(roots, opts), sequant::Exception);
  }

  SECTION("the optimum of random matrix chains is found") {
    // X{k} of chain position k is one of two tensors
    const std::vector<std::wstring> positions{L"AE", L"BF", L"CG", L"DH"};
    const std::vector<std::wstring> indices{L"a1", L"i2", L"a3", L"i4", L"a5"};
    std::mt19937 rng(7);
    const std::vector<std::size_t> sizes{2, 3, 5, 11, 17, 41};
    // trials in which the coordinate descent does not find the optimum
    int descent_missed = 0;
    for (int trial = 0; trial < 20; ++trial) {
      // distinct extents, so that contraction orders differ in cost
      std::vector<std::size_t> dims;
      for (std::size_t k = 0; k < indices.size(); ++k)
        dims.push_back(sizes[rng() % sizes.size()]);
      const auto extent = [&](const Index& i) -> std::size_t {
        for (std::size_t k = 0; k < indices.size(); ++k)
          if (Index(indices[k]) == i) return dims[k];
        return 1;
      };
      std::vector<std::wstring> terms;
      std::vector<std::wstring> inputs;
      for (int t = 0; t < 5; ++t) {
        std::wstring term, input;
        for (std::size_t k = 0; k < positions.size(); ++k) {
          term += positions[k][rng() % 2];
          input += std::wstring(1, term.back()) + L"{" + indices[k] + L";" +
                   indices[k + 1] + L"} ";
        }
        terms.push_back(term);
        inputs.push_back(input);
      }
      CAPTURE(trial, inputs);
      const std::size_t best = brute_force(terms, dims);
      {
        std::vector<ExprPtr> roots;
        for (const auto& input : inputs) roots.push_back(deserialize(input));
        OptimizeOptions opts = global_options();
        opts.roofline.flops_per_element_access = 0;
        opts.idx_to_extent = extent;
        const auto report = optimize_jointly(roots, opts);
        if (report.cost_global.convert_to<std::size_t>() > best)
          ++descent_missed;
      }
      for (const Candidates space : {Candidates::Dominant, Candidates::All,
                                     Candidates::Blocks, Candidates::Beam}) {
        CAPTURE(static_cast<int>(space));
        std::vector<ExprPtr> roots;
        for (const auto& input : inputs) roots.push_back(deserialize(input));
        OptimizeOptions opts = global_options();
        opts.roofline.flops_per_element_access = 0;
        opts.idx_to_extent = extent;
        opts.global->method = opt::Genetic{.candidates = space, .seed = 1};
        const auto report = optimize_jointly(roots, opts);
        const auto cost = report.cost_global.convert_to<std::size_t>();
        if (space == Candidates::Dominant || space == Candidates::All)
          REQUIRE(cost == best);
        else
          REQUIRE(cost >= best);
      }
      // the search itself finds the optimum, without the help of the other
      // optimizers
      std::vector<ExprPtr> roots;
      for (const auto& input : inputs) roots.push_back(deserialize(input));
      OptimizeOptions opts = global_options();
      opts.roofline.flops_per_element_access = 0;
      opts.idx_to_extent = extent;
      opts.global->method =
          opt::Genetic{.initial_states = {.coordinate_descent = false,
                                          .progressive_freeze = false},
                       .polish = false,
                       .seed = 1};
      const auto report = optimize_jointly(roots, opts);
      REQUIRE(report.cost_global.convert_to<std::size_t>() == best);
    }
    REQUIRE(descent_missed > 0);
  }
}

TEST_CASE("alternatives from a sum rewriter", "[optimize][global]") {
  using namespace sequant;
  const std::vector<opt::GlobalMethod> methods{
      opt::CoordinateDescent{}, opt::ProgressiveFreeze{},
      opt::Genetic{.seed = 1},
      // only the genetic operators can select anything here
      opt::Genetic{.initial_states = {.coordinate_descent = false,
                                      .progressive_freeze = false},
                   .polish = false,
                   .seed = 1}};
  struct Case {
    std::wstring input;
    std::size_t n_selected;
  };
  const std::vector<Case> cases{
      // one common factor
      {L"A{a1;a3} B{a3;a2} + A{a1;a3} C{a3;a2}", 1},
      // two factorizations of the first summand that exclude each other
      {L"A{a1;a3} B{a3;a2} + A{a1;a3} C{a3;a2} + D{a1;a3} B{a3;a2}", 1},
      // a common factor inside the sum of a factorization
      {L"A{a1;a3} B{a3;a4} C{a4;a2} + A{a1;a3} B{a3;a4} D{a4;a2}", 2}};
  for (const auto& [input, n_selected] : cases)
    for (const auto& method : methods) {
      CAPTURE(toUtf8(input), method.index());
      const ExprPtr expr = deserialize(input);
      std::vector<ExprPtr> without{expr->clone()}, with{expr->clone()};
      OptimizeOptions opts = global_options();
      opts.idx_to_extent = [](const Index&) -> std::size_t { return 100; };
      opts.global->method = method;
      opts.roofline.flops_per_element_access = 1;
      // a source without proposals: the same costs are counted as below
      opts.global->rewrite_sum = [](const ExprPtr&, const IndexSet&) {
        return std::vector<opt::SumAlternative>{};
      };
      const auto before = optimize_jointly(without, opts);
      opts.global->rewrite_sum = factor_pairs;
      const auto after = optimize_jointly(with, opts);
      REQUIRE(after.cost_global < before.cost_global);
      // the nested one may or may not be worth selecting with the outer one
      REQUIRE(after.n_fused_groups >= 1);
      REQUIRE(after.n_fused_groups <= n_selected);
      ExprPtr difference = with[0] - expr->clone();
      expand(difference);
      simplify(difference);
      REQUIRE(difference == ex<Constant>(0));
    }
}

TEST_CASE("alternatives that cannot be applied are rejected",
          "[optimize][global]") {
  using namespace sequant;
  const ExprPtr expr = deserialize(L"A{a1;a3} B{a3;a2} + C{a1;a2}");
  const ExprPtr replacement = deserialize(L"A{a1;a3} B{a3;a2}");
  // no summand, one that is not there, one that is a bare tensor, no product
  for (const opt::SumAlternative& bad :
       {opt::SumAlternative{{}, replacement},
        opt::SumAlternative{{2}, replacement},
        opt::SumAlternative{{1}, replacement},
        opt::SumAlternative{{0}, deserialize(L"C{a1;a2}")}}) {
    std::vector<ExprPtr> roots{expr->clone()};
    OptimizeOptions opts = global_options();
    opts.global->rewrite_sum = [&bad](const ExprPtr&, const IndexSet&) {
      return std::vector<opt::SumAlternative>{bad};
    };
    REQUIRE_THROWS_AS(optimize_jointly(roots, opts), sequant::Exception);
  }
}

TEST_CASE("a sum is charged for the summands that are formed",
          "[optimize][global]") {
  using namespace sequant;
  const std::vector<opt::GlobalMethod> methods{opt::CoordinateDescent{},
                                               opt::ProgressiveFreeze{},
                                               opt::Genetic{.seed = 1}};
  // with extents of 100 and all data charged as in main memory, at the default
  // flops_per_element_access of 16
  struct Case {
    std::wstring input;
    opt::SumRewriter rewrite;
    sequant::intmax_t cost;
  };
  const std::vector<Case> cases{
      // A (B (C + D)): two contractions and only the inner sum is formed
      {L"A{a1;a3} B{a3;a4} C{a4;a2} + A{a1;a3} B{a3;a4} D{a4;a2}", factor_pairs,
       2'640'000},
      // a sum in a term that has nothing to re-factorize: its contractions
      // accumulate into the result, which hence costs no addition
      {L"1/2 (A{a1;a3} B{a3;a2} + C{a1;a3} D{a3;a2})",
       [](const ExprPtr&, const IndexSet&) {
         return std::vector<opt::SumAlternative>{};
       },
       2'000'000}};
  for (const auto& [input, rewrite, cost] : cases)
    for (const auto& method : methods) {
      CAPTURE(toUtf8(input), method.index());
      std::vector<ExprPtr> roots{deserialize(input)};
      OptimizeOptions opts = global_options();
      opts.idx_to_extent = [](const Index&) -> std::size_t { return 100; };
      opts.global->method = method;
      opts.global->rewrite_sum = rewrite;
      opts.roofline.fast_mem_elems = 0;
      REQUIRE(optimize_jointly(roots, opts).cost_global == cost);
    }
}

TEST_CASE("SubnetPool records what the DP asked", "[optimize][global]") {
  sequant::opt::detail::SubnetPool pool;
  // a node that has no id yet is not available ...
  REQUIRE(pool.find_available(1, 2, 3) == pool.no_id);
  const auto asked = pool.queries;
  REQUIRE(pool.answers_hold(asked));
  // ... until it gets one and is computed
  const std::size_t sid = pool.struct_id(1, 2, 3);
  REQUIRE(pool.answers_hold(asked));
  pool.available.insert(sid);
  REQUIRE_FALSE(pool.answers_hold(asked));

  pool.queries = {};
  REQUIRE(pool.find_available(1, 3, 2) == sid);
  REQUIRE(pool.answers_hold(pool.queries));
  pool.available.erase(sid);
  REQUIRE_FALSE(pool.answers_hold(pool.queries));
}

TEST_CASE("rolling back global optimization moves", "[optimize][global]") {
  using namespace sequant;
  namespace global = opt::detail::global;

  const std::vector<ExprPtr> roots{
      deserialize(
          L"4 A{a3,a4;a2}:N-N-N T1{a2;i2}:N-N-N g{i2,i1;a3,a1}:N-S-S "
          L"- 2 A{a3,a4;a2}:N-N-N T1{a2;i2}:N-N-N g{i1,i2;a3,a1}:N-S-S"),
      deserialize(L"A{a1;a2} B{a2;a3} C{a3;a4} D{a4;i1} + "
                  L"E{a1;a2} B{a2;a3} C{a3;a4} D{a4;i1}"),
      deserialize(L"A{a1;a2} B{a2;a3} F{a3;i1} + G{a1;a2} B{a2;a3} C{a3;i1} + "
                  L"A{a1;a2} B{a2;a3} C{a3;i1}")};
  std::vector<IndexSet> externals;
  for (const ResultExpr& r : as_results(roots)) {
    IndexSet& indices = externals.emplace_back();
    for (const auto& slots : {r.bra(), r.ket()})
      for (const Index& i : slots) indices.insert(i);
  }

  OptimizeOptions opts = global_options();
  opts.idx_to_extent = [](const Index& i) -> std::size_t {
    return i.space().base_key() == L"i" ? 5 : 20;
  };
  opts.roofline.flops_per_element_access = 0;
  opts.global->fuse = true;
  global::Structure s;
  global::collect_structure(s, roots, externals, opts);
  global::price_sum_factors(s, opts);
  REQUIRE(!s.alternatives.empty());

  opt::GlobalOptimizationReport report;
  global::SearchState state(s, opts, /*share=*/true, report);
  state.optimize_sequentially();
  state.find_shared_nets();

  // every subnetwork of every term, to have different contraction orders to
  // switch between
  std::vector<std::vector<std::size_t>> nets(s.terms.size());
  for (std::size_t ti = 0; ti < s.terms.size(); ++ti) {
    if (!s.terms[ti].flat) continue;
    const auto lattice = state.lattice(s.terms[ti]);
    for (std::size_t n = 0; n < lattice.splits.size(); ++n)
      if (!lattice.splits[n].empty()) nets[ti].push_back(lattice.net_ids[n]);
  }
  const auto number = [](const opt::detail::cost_t& c) {
    const std::string digits = std::to_string(
        static_cast<std::size_t>(c.template convert_to<sequant::intmax_t>()));
    return std::wstring(digits.begin(), digits.end());
  };
  // everything that a rollback restores
  const auto snapshot = [&] {
    std::wstring text = number(state.total());
    for (const global::Term& t : s.terms) {
      text += t.active ? L"\n+" : L"\n-";
      for (std::size_t k = 0; k < t.owned.size(); ++k)
        text +=
            L" " + std::to_wstring(t.owned[k]) + L":" + number(t.owned_cost[k]);
      text += L" |";
      for (const auto& n : t.nodes) text += L" " + std::to_wstring(n.sid);
      if (t.result) text += L" | " + t.result->to_latex();
    }
    std::set<global::Key> available(state.pool().available.begin(),
                                    state.pool().available.end());
    text += L"#";
    for (global::Key k : available) text += L" " + std::to_wstring(k);
    return text;
  };

  std::mt19937_64 rng(1);
  const auto pick = [&rng](std::size_t n) { return rng() % n; };
  const auto random_move = [&] {
    if (pick(3) == 0) {
      state.alternative_move(pick(s.alternatives.size()));
      return;
    }
    const std::size_t ti = pick(s.terms.size());
    global::Term& t = s.terms[ti];
    if (!t.flat || nets[ti].empty()) return;
    // forces a subnetwork into the term, whatever it costs
    const std::vector<global::Key> old_owned = t.owned;
    state.release(t);
    global::Term candidate = t;
    candidate.optimized.reset();
    if (state.optimize_term_with_block(candidate,
                                       nets[ti][pick(nets[ti].size())]))
      state.adopt_factorization(ti, std::move(candidate));
    state.claim(t);
    state.repair(state.unavailable(old_owned), ti);
  };
  // the total is what the distinct nodes that terms own cost, the sums, and
  // the additions of the values that are used more than once
  const auto recounted = [&] {
    std::map<global::Key, opt::detail::cost_t> distinct;
    global::Uses uses;
    for (const global::Term& t : s.terms) {
      for (std::size_t k = 0; k < t.owned.size(); ++k)
        if (distinct.emplace(t.owned[k], t.owned_cost[k]).second)
          for (const global::Key child : t.owned_children[k])
            if (child != std::numeric_limits<global::Key>::max())
              uses.operand(child, true);
      if (!t.owned.empty())
        uses.summand(t.owned.front(), s.sum_charges[t.site], t.site, true);
    }
    opt::detail::cost_t total = state.sums() + uses.total();
    for (const auto& [key, cost] : distinct) total += cost;
    return total;
  };

  // the terms only, which is what the best state holds
  const auto terms = [&] {
    std::wstring text = snapshot();
    return text.substr(text.find(L'\n'), text.find(L'#') - text.find(L'\n'));
  };
  state.save_as_best();
  std::wstring best = terms();

  std::size_t n_changed = 0;
  for (std::size_t round = 0; round < 100; ++round) {
    CAPTURE(round);
    const std::wstring before = snapshot();
    const auto outer = state.checkpoint();
    for (std::size_t i = pick(4); i-- > 0;) random_move();
    const std::wstring between = snapshot();
    const auto inner = state.checkpoint();
    for (std::size_t i = 1 + pick(4); i-- > 0;) random_move();
    CHECK((state.total() == recounted()));
    if (snapshot() != between) ++n_changed;
    if (pick(2) == 0) {
      state.rollback(inner);
      CHECK(snapshot() == between);
    } else {
      state.commit(inner);
    }
    if (pick(3) == 0) {
      state.commit(outer);
    } else {
      state.rollback(outer);
      CHECK(snapshot() == before);
    }
    // only the changed terms are copied
    if (pick(8) == 0) {
      state.save_as_best();
      best = terms();
    }
  }
  // the moves did something
  CHECK(n_changed > 5);
  const auto total = state.total();
  state.reclaim();
  CHECK((state.total() == total));

  state.save_as_best();
  best = terms();
  for (std::size_t i = 0; i < 20; ++i) random_move();
  state.restore_best();
  CHECK(terms() == best);
}

TEST_CASE("alternatives added during the global optimization",
          "[optimize][global]") {
  using namespace sequant;
  namespace global = opt::detail::global;

  const std::vector<ExprPtr> inputs{
      // the replacement of the summands has a sum in a sum
      deserialize(L"A{a1;a2} (B{a2;a3} + C{a2;a3}) D{a3;i1} + "
                  L"A{a1;a2} E{a2;a3} D{a3;i1} + A{a1;a2} F{a2;i1}"),
      deserialize(L"A{a1;a2} B{a2;a3} F{a3;i1} + G{a1;a2} B{a2;a3} C{a3;i1} + "
                  L"A{a1;a2} B{a2;a3} C{a3;i1}")};
  std::vector<IndexSet> externals;
  for (const ResultExpr& r : as_results(inputs)) {
    IndexSet& indices = externals.emplace_back();
    for (const auto& slots : {r.bra(), r.ket()})
      for (const Index& i : slots) indices.insert(i);
  }

  // what a structure, its search state and the choice of alternatives are
  struct Search {
    OptimizeOptions opts;
    bool propose = true;
    global::Structure s;
    opt::GlobalOptimizationReport report;
    std::unique_ptr<global::SearchState> state;

    Search(const std::vector<ExprPtr>& roots,
           const std::vector<IndexSet>& externals, bool from_start)
        : opts(global_options()), propose(from_start) {
      opts.idx_to_extent = [](const Index& i) -> std::size_t {
        return i.space().base_key() == L"i" ? 5 : 20;
      };
      opts.global->rewrite_sum = [this](const ExprPtr& sum,
                                        const IndexSet& ext) {
        return propose ? factor_pairs(sum, ext)
                       : std::vector<opt::SumAlternative>{};
      };
      global::collect_structure(s, roots, externals, opts);
      global::price_sum_factors(s, opts);
      state = std::make_unique<global::SearchState>(s, opts, /*share=*/true,
                                                    report);
      state->optimize_sequentially();
      state->find_shared_nets();
      propose = true;
    }
  };

  Search reference(inputs, externals, /*from_start=*/true);
  Search search(inputs, externals, /*from_start=*/false);
  REQUIRE(search.s.alternatives.empty());
  REQUIRE((search.state->total() == reference.state->total()));

  struct Sizes {
    std::size_t nodes, terms, alternatives, charges;
    bool operator==(const Sizes&) const = default;
  };
  const auto sizes = [&] {
    return Sizes{search.s.nodes.size(), search.s.terms.size(),
                 search.s.alternatives.size(), search.s.sum_charges.size()};
  };
  const auto expressions = [](const global::Structure& s) {
    std::wstring result;
    for (std::size_t root : s.roots)
      result += global::rebuild(s, root)->to_latex();
    return result;
  };

  const Sizes before = sizes();
  const auto total = search.state->total();
  const std::wstring output = expressions(search.s);
  std::size_t n_added = 0, n_kept = 0;
  const auto checkpoint = search.state->checkpoint();
  for (std::size_t r = 0; r < inputs.size(); ++r)
    for (opt::SumAlternative& a : factor_pairs(inputs[r], externals[r])) {
      const std::size_t id = search.state->add_alternative(
          search.s.roots[r], std::move(a), externals[r]);
      // added ones are not selected
      CHECK_FALSE(search.state->selected(id));
      ++n_added;
    }
  REQUIRE(n_added > 1);
  // the alternatives of the roots, including those their replacements brought
  CHECK(search.s.alternatives.size() == reference.s.alternatives.size());
  CHECK(search.s.sum_charges.size() == reference.s.sum_charges.size());
  CHECK((search.state->total() == total));

  for (std::size_t a = 0; a < search.s.alternatives.size(); ++a) {
    CAPTURE(a);
    const bool kept = search.state->alternative_move(a);
    CHECK(kept == reference.state->alternative_move(a));
    n_kept += kept;
    CHECK((search.state->total() == reference.state->total()));
  }
  CHECK(n_kept > 0);
  CHECK(expressions(search.s) == expressions(reference.s));

  search.state->rollback(checkpoint);
  CHECK(sizes() == before);
  CHECK((search.state->total() == total));
  CHECK(expressions(search.s) == output);
  for (const global::Term& t : search.s.terms) {
    CHECK(t.needs.empty());
    CHECK(t.unless.empty());
  }
  // what was removed can be added and selected again
  for (std::size_t r = 0; r < inputs.size(); ++r)
    for (opt::SumAlternative& a : factor_pairs(inputs[r], externals[r]))
      search.state->add_alternative(search.s.roots[r], std::move(a),
                                    externals[r]);
  for (std::size_t a = 0; a < search.s.alternatives.size(); ++a)
    search.state->alternative_move(a);
  CHECK((search.state->total() == reference.state->total()));
}

TEST_CASE("fusion factors out sums that two common factors leave behind",
          "[optimize][global]") {
  using namespace sequant;
  // (f + c g) (t + u) takes one contraction, but is not found from the
  // summands, each of which has only one tensor in common with another one
  for (const std::wstring c : {L"", L"-2 "}) {
    CAPTURE(toUtf8(c));
    const ExprPtr input = deserialize(
        std::wstring(L"f{a1;a2} t{a2;i1} + f{a1;a2} u{a2;i1} + ") +
        (c.empty() ? L"g{a1;a2} t{a2;i1} + g{a1;a2} u{a2;i1}"
                   : L"-2 g{a1;a2} t{a2;i1} - 2 g{a1;a2} u{a2;i1}"));
    OptimizeOptions opts = global_options();
    opts.idx_to_extent = [](const Index&) -> std::size_t { return 100; };
    opts.global->fuse = true;
    std::vector<ExprPtr> roots{input->clone()};
    optimize_jointly(roots, opts);

    // a single product of two sums
    REQUIRE(roots.front()->is<Product>());
    CHECK(ranges::count_if(roots.front()->as<Product>().factors(),
                           [](const ExprPtr& f) { return f->is<Sum>(); }) == 2);
    ExprPtr difference = roots.front()->clone() - input->clone();
    expand(difference);
    rapid_simplify(difference);
    simplify(difference);
    CHECK(difference == ex<Constant>(0));
  }
}

TEST_CASE("factoring out common sums keeps signs and index names apart",
          "[optimize][global]") {
  using namespace sequant;
  struct Case {
    std::wstring head, input;
  };
  const std::vector<Case> cases{
      // the images of an antisymmetrizer come with a sign
      {L"R{i1,i2;a1,a2}",
       L"Â{i1,i2;a1,a2} (y{i3;i1} M{a1,a2;i3,i2} + y{i3;i1} N{a1,a2;i3,i2} + "
       L"z{i3;i2} M{a1,a2;i3,i1} + z{i3;i2} N{a1,a2;i3,i1})"},
      // x1 and x2 are not private to the terms of the sums
      {L"R{a1,a3;i1,i2}",
       L"y{a1;a2;x1} t{a2;i1;x1} v{a3;i2;x1} + "
       L"y{a1;a2;x1} u{a2;i1;x1} w{a3;i2;x1} + "
       L"z{a1;a2;x2} t{a2;i1;x2} v{a3;i2;x2} + "
       L"z{a1;a2;x2} u{a2;i1;x2} w{a3;i2;x2}"},
      // both factors of the result use a4 as a dummy
      {L"R{a1;i1}",
       L"y{a1;a3} r{a3;a4} s{a4;i1} + y{a1;a3} h{a3;i1} + "
       L"p{a1;a4} q{a4;a3} r{a3;a5} s{a5;i1} + p{a1;a4} q{a4;a3} h{a3;i1}"}};
  for (std::size_t k = 0; k < cases.size(); ++k) {
    CAPTURE(k);
    const ExprPtr input = deserialize(cases[k].input);
    OptimizeOptions opts = global_options();
    opts.idx_to_extent = [](const Index&) -> std::size_t { return 100; };
    opts.global->fuse = true;
    ExprPtr written = input->clone();
    const std::optional<ExprPtr> op = pop_symmetrizer(written);
    const auto head = deserialize(cases[k].head)->as<Tensor>();
    std::vector<ResultExpr> results{ResultExpr(head, input->clone())};
    ExprPtr output =
        optimize_result(results, opts).results.front().expression()->clone();
    REQUIRE(pop_symmetrizer(output) == op);

    const std::vector<opt::detail::Image> images =
        op ? opt::detail::images_of((*op)->as<Tensor>())
           : std::vector<opt::detail::Image>(1);
    ExprPtr difference = ex<Constant>(0);
    for (const opt::detail::Image& image : images)
      difference +=
          ex<Constant>(image.sign) * (opt::detail::permuted(output, image) -
                                      opt::detail::permuted(written, image));
    expand(difference);
    rapid_simplify(difference);
    simplify(difference);
    CHECK(difference == ex<Constant>(0));
  }
}

TEST_CASE("fusion under a symmetrizer uses the images of the summands",
          "[optimize][global]") {
  using namespace sequant;
  // the second summand has T in common with the first one only under the
  // permutation of the (anti)symmetrizer
  const std::vector<std::wstring> inputs{
      L"Ŝ{i1,i2;a1,a2} (A{a1;a3} T{a3,a2;i1,i2} + B{a2;a3} T{a3,a1;i2,i1})",
      L"Â{i1,i2;a1,a2} (A{a1;a3} T{a3,a2;i1,i2} + B{a2;a3} T{a3,a1;i1,i2})"};
  for (std::size_t k = 0; k < inputs.size(); ++k) {
    CAPTURE(k);
    const ExprPtr input = deserialize(inputs[k]);
    OptimizeOptions opts = global_options();
    opts.idx_to_extent = [](const Index&) -> std::size_t { return 100; };
    opts.global->fuse = true;
    // the indices of the (anti)symmetrizer occur twice in the input
    ExprPtr written = input->clone();
    const std::optional<ExprPtr> op = pop_symmetrizer(written);
    REQUIRE(op);
    const Tensor& s = (*op)->as<Tensor>();
    const ResultExpr head(Tensor(L"R", bra(s.bra()), ket(s.ket())),
                          input->clone());
    std::vector<ResultExpr> results{head};
    const auto optimized = optimize_result(results, opts);
    CHECK(optimized.global->n_fused_groups == 1);

    // the (anti)symmetrizer is still there, applied to the factored sum
    ExprPtr output = optimized.results.front().expression()->clone();
    REQUIRE(pop_symmetrizer(output) == op);

    // equal under the (anti)symmetrizer, not term by term
    const auto vanishes = [&op](const ExprPtr& a, const ExprPtr& b) {
      ExprPtr difference = ex<Constant>(0);
      for (const auto& image : opt::detail::images_of((*op)->as<Tensor>()))
        difference +=
            ex<Constant>(image.sign) *
            (opt::detail::permuted(a, image) - opt::detail::permuted(b, image));
      expand(difference);
      rapid_simplify(difference);
      simplify(difference);
      return difference == ex<Constant>(0);
    };
    CHECK(vanishes(output, written));

    // the externals are inferred if there is no head, and a prefactor of the
    // whole does not keep the images from being used
    const ExprPtr scaled = ex<Constant>(rational{1, 2}) * input->clone();
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    const auto headless = optimize_result(scaled, opts);
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    CHECK(headless.global->n_fused_groups == 1);
    ExprPtr bare = headless.expr->clone();
    REQUIRE(pop_symmetrizer(bare) == op);
    CHECK(vanishes(bare, ex<Constant>(rational{1, 2}) * written));
  }
}

TEST_CASE("sums that are equal up to names and a factor are shared",
          "[optimize][global]") {
  using namespace sequant;

  // the sum of the second term is -2 times that of the first, with other names
  // of the indices and its summands in another order
  const std::vector<std::wstring> input{
      L"F{i1;a0} H{a0;a1} (A{a1;a3} B{a3;i2} - C{a1;a4} D{a4;i2})",
      L"G{i1;a8} H{a8;a1} (2 C{a1;a6} D{a6;i2} - 2 A{a1;a7} B{a7;i2})"};
  const auto optimize = [](const std::vector<std::wstring>& input) {
    std::vector<ExprPtr> roots;
    for (const std::wstring& s : input) roots.push_back(deserialize(s));
    const auto report = optimize_jointly(roots);
    return std::pair{roots, report.cost_global};
  };

  const auto [roots, cost] = optimize(input);
  // a sum that is not a multiple of the first one is formed on its own
  const auto [other_roots, other_cost] = optimize(
      {input[0],
       L"G{i1;a8} H{a8;a1} (2 C{a1;a6} D{a6;i2} - 3 A{a1;a7} B{a7;i2})"});
  REQUIRE(cost < other_cost);

  for (std::size_t i = 0; i < roots.size(); ++i) {
    ExprPtr expected = deserialize(input[i]);
    ExprPtr result = roots[i]->clone();
    expand(expected);
    expand(result);
    ExprPtr difference = expected - result;
    simplify(difference);
    REQUIRE(difference == ex<Constant>(0));
  }

  // both outputs contain the sum written alike, such that common
  // subexpression elimination can merge it
  const auto sum_of = [](const auto& self, const ExprPtr& expr) -> ExprPtr {
    if (expr->is<Sum>()) return expr;
    if (expr->is<Product>())
      for (const ExprPtr& factor : expr->as<Product>().factors())
        if (ExprPtr sum = self(self, factor)) return sum;
    return {};
  };
  const ExprPtr a = sum_of(sum_of, roots[0]), b = sum_of(sum_of, roots[1]);
  REQUIRE(a);
  REQUIRE(b);
  ExprPtr difference = a->clone() - b->clone();
  simplify(difference);
  REQUIRE(difference == ex<Constant>(0));
}

TEST_CASE("equal sums get equal placeholders", "[optimize][global]") {
  using namespace sequant;
  namespace global = opt::detail::global;

  // \returns the placeholder labels of the sums of F S, one S per root
  const auto labels = [](const std::vector<std::wstring>& sums) {
    global::Structure s;
    std::vector<ExprPtr> roots;
    std::vector<IndexSet> externals;
    for (const std::wstring& sum : sums) {
      roots.push_back(deserialize(L"F{a5;a6} (" + sum + L")"));
      externals.push_back(opt::exposed_atoms(roots.back()));
    }
    global::collect_structure(s, roots, externals, global_options());
    std::set<std::wstring> result;
    for (const global::Term& t : s.terms)
      for (const std::wstring& label : t.sub_labels) result.insert(label);
    return result;
  };

  // one sum under different names and orders of indices and summands, of a
  // tensor with symmetric columns
  const std::wstring t = L"T{a1,a2;i1,i2}:N-C-S";
  const std::wstring u = L"T{a1,a2;i2,i1}:N-C-S";
  REQUIRE(labels({L"2 " + t + L" - " + u,
                  L"2 T{a2,a3;i3,i1}:N-C-S - T{a2,a3;i1,i3}:N-C-S",
                  L"- T{a7,a4;i2,i5}:N-C-S + 2 T{a7,a4;i5,i2}:N-C-S",
                  L"4 T{a4,a3;i1,i2}:N-C-S - 2 T{a3,a4;i1,i2}:N-C-S"})
              .size() == 1);
  // and of a product with one
  REQUIRE(labels({L"g{a1,a2;a3,a4}:N-C-S T{a3,a4;i1,i2}:N-C-S - " + t,
                  L"g{a2,a1;a4,a3}:N-C-S T{a4,a3;i4,i3}:N-C-S - "
                  L"T{a2,a1;i4,i3}:N-C-S",
                  L"T{a8,a9;i2,i1}:N-C-S - g{a8,a9;a3,a7}:N-C-S "
                  L"T{a3,a7;i2,i1}:N-C-S"})
              .size() == 1);
}

TEST_CASE("sum placeholders keep slot kinds and tell proto indices apart",
          "[optimize][global]") {
  using namespace sequant;
  namespace global = opt::detail::global;

  // the summands of the second sum hold their indices on different sides, as
  // braket symmetry allows; the first sum interns one of them first
  std::vector<ExprPtr> roots{
      deserialize(L"Z{i3;a3}:N-N Q{a3;i4}:N-N (k{i1;a1}:N-S + 2 h{i1;a1}:N-S) "
                  "R{a1;i1}:N-N"),
      deserialize(L"X{i1;a1}:N-N Y{i2;a2}:N-N (g{a1;i1}:N-S + h{i1;a1}:N-S) "
                  "W{a2;i5}:N-N")};
  REQUIRE_NOTHROW(optimize_jointly(roots));

  // the sums depend on different proto indices
  const auto n_labels = [](const std::vector<std::wstring>& input) {
    global::Structure s;
    std::vector<ExprPtr> proto;
    std::vector<IndexSet> externals;
    for (const std::wstring& root : input) {
      proto.push_back(deserialize(root));
      externals.push_back(opt::exposed_atoms(proto.back()));
    }
    global::collect_structure(s, proto, externals, global_options());
    std::set<std::wstring> labels;
    for (const global::Term& t : s.terms)
      for (const std::wstring& label : t.sub_labels) labels.insert(label);
    return labels.size();
  };
  // in a slot
  REQUIRE(n_labels({L"X{i3;a1<i1,i2>} Y{i3;i4} (F{i1;i1} t{a1<i1,i2>;i3} + "
                    "G{a1<i1,i2>;i3})",
                    L"X{i3;a1<i1,i2>} Y{i3;i4} (F{i2;i2} t{a1<i1,i2>;i3} + "
                    "G{a1<i1,i2>;i3})"}) == 2);
  // or as a proto index of a summed one
  REQUIRE(n_labels({L"X{i3;a1<i1,i2>} Y{i3;i4} (g{a1<i1,i2>;a3<i1>} "
                    "t{a3<i1>;i3} + G{a1<i1,i2>;i3})",
                    L"X{i3;a1<i1,i2>} Y{i3;i4} (g{a1<i1,i2>;a3<i2>} "
                    "t{a3<i2>;i3} + G{a1<i1,i2>;i3})"}) == 2);
  // a summed index that depends on what an open one does is no obstacle
  REQUIRE(n_labels({L"X{i3;a1<i1,i2>} Y{i3;i4} (g{a1<i1,i2>;a3<i1,i2>} "
                    "t{a3<i1,i2>;i3} + G{a1<i1,i2>;i3})",
                    L"Z{i3;a1<i1,i2>} Y{i3;i4} (G{a1<i1,i2>;i3} + "
                    "g{a1<i1,i2>;a4<i1,i2>} t{a4<i1,i2>;i3})"}) == 1);
}

TEST_CASE("factor moves propose from what has been factored",
          "[optimize][global]") {
  using namespace sequant;
  namespace global = opt::detail::global;

  // the dummy a5 is used on both sides of the factor that is taken out
  const std::vector<std::wstring> summands{L"A{a1;a2} P{a2;a5} Q{a5;i1}",
                                           L"A{a1;a2} Y{a2;i1}",
                                           L"A{a1;a3} Z{a3;a5} W{a5;i1}"};
  const ExprPtr input =
      deserialize(summands[0] + L" + " + summands[1] + L" + " + summands[2]);
  const IndexSet externals = opt::exposed_atoms(input);

  OptimizeOptions opts = global_options();
  opts.global->fuse = true;
  opts.idx_to_extent = [](const Index& idx) {
    return idx.space().base_key() == L"i" ? std::size_t{10} : std::size_t{50};
  };
  global::Structure s;
  global::collect_structure(s, {input}, {externals}, opts);
  global::price_sum_factors(s, opts);
  opt::GlobalOptimizationReport report;
  global::SearchState state(s, opts, /*share=*/true, report);
  state.optimize_sequentially();

  // nothing has been factored yet, so there is nothing new to offer
  REQUIRE(global::factor_proposals(s, opts, s.roots[0], externals).empty());
  state.add_alternative(
      s.roots[0],
      {.summands = {0, 1},
       .replacement = deserialize(L"A{a1;a2} (P{a2;a5} Q{a5;i1} + Y{a2;i1})")},
      externals);
  // selecting it pays off
  REQUIRE(state.alternative_move(s.alternatives.size() - 1));

  const auto proposals =
      global::factor_proposals(s, opts, s.roots[0], externals);
  REQUIRE_FALSE(proposals.empty());
  for (const opt::SumAlternative& proposal : proposals) {
    ExprPtr expected = ex<Constant>(0);
    for (std::size_t k : proposal.summands)
      expected = expected + deserialize(summands.at(k));
    ExprPtr difference = proposal.replacement->clone();
    expand(difference);
    difference = difference - expected;
    simplify(difference);
    REQUIRE(difference == ex<Constant>(0));
  }
}

TEST_CASE("every strategy factors the sums of the input further",
          "[optimize][global]") {
  using namespace sequant;

  const ExprPtr input =
      deserialize(L"A{a1;a10} (B{a10;i1} + C{a10;i1}) + A{a1;a11} D{a11;i1}");
  for (const opt::GlobalMethod& method :
       {opt::GlobalMethod{opt::CoordinateDescent{}},
        opt::GlobalMethod{opt::ProgressiveFreeze{}},
        opt::GlobalMethod{opt::Genetic{}}}) {
    OptimizeOptions opts = global_options();
    opts.global->method = method;
    opts.global->fuse = true;
    std::vector<ExprPtr> roots{input->clone()};
    const auto report = optimize_jointly(roots, opts);
    CAPTURE(method.index(), report.n_fusion_moves, report.n_changed,
            toUtf8(serialize(roots[0])));
    // one product, with A taken out of all of it
    REQUIRE(roots[0]->is<Product>());
  }
}

TEST_CASE("alternatives can be added to sums inside terms",
          "[optimize][global]") {
  using namespace sequant;
  namespace global = opt::detail::global;

  // the summands of the inner sum have no factor in common, hence there is
  // nothing to propose for it up front
  const ExprPtr input = deserialize(
      L"A{a1;a2} (B{a2;a3} C{a3;i1} + D{a2;a4} E{a4;i1}) + H{a1;a5} J{a5;i1}");
  const std::vector<IndexSet> externals{opt::exposed_atoms(input)};
  // not equal to what it replaces, which the structure does not care about
  const auto cheaper = [] {
    return opt::SumAlternative{
        .summands = {0, 1}, .replacement = deserialize(L"F{a2;a6} G{a6;i1}")};
  };

  struct Search {
    OptimizeOptions opts = global_options();
    global::Structure s;
    opt::GlobalOptimizationReport report;
    std::unique_ptr<global::SearchState> state;
    std::size_t owner = 0, sum = 0;
    IndexSet inner;
    bool propose;

    Search(const ExprPtr& input, const std::vector<IndexSet>& externals,
           const std::function<opt::SumAlternative()>& alternative,
           bool from_start)
        : propose(from_start) {
      opts.idx_to_extent = [](const Index& i) -> std::size_t {
        return i.space().base_key() == L"i" ? 5 : 20;
      };
      opts.global->fuse = true;
      opts.global->rewrite_sum = [this, alternative](const ExprPtr& e,
                                                     const IndexSet&) {
        std::vector<opt::SumAlternative> result;
        // the inner sum is the one without A
        if (propose && to_latex(e).find(L"A") == std::wstring::npos)
          result.push_back(alternative());
        return result;
      };
      global::collect_structure(s, {input}, externals, opts);
      global::price_sum_factors(s, opts);
      state = std::make_unique<global::SearchState>(s, opts, /*share=*/true,
                                                    report);
      state->optimize_sequentially();
      for (const global::Node& node : s.nodes) {
        if (node.kind != global::Node::Kind::Term ||
            s.terms[node.term].sub_exprs.empty())
          continue;
        owner = node.term;
        sum = node.children.front();
        for (const Index& i : s.terms[node.term]
                                  .sub_placeholders.front()
                                  ->as<Tensor>()
                                  .braketaux())
          inner.insert(i);
      }
    }
  };

  Search reference(input, externals, cheaper, /*from_start=*/true);
  Search search(input, externals, cheaper, /*from_start=*/false);
  REQUIRE(reference.s.alternatives.size() == 1);
  REQUIRE(search.s.alternatives.empty());

  const auto total = search.state->total();
  const std::size_t n_terms = search.s.terms.size();
  const std::wstring output =
      to_latex(global::rebuild(search.s, search.s.roots.front()));
  const auto checkpoint = search.state->checkpoint();

  const std::size_t id = search.state->add_alternative(
      search.sum, cheaper(), search.inner, search.owner);
  CHECK((search.state->total() == total));
  REQUIRE((reference.state->total() == total));
  REQUIRE(reference.state->alternative_move(0));
  REQUIRE(search.state->alternative_move(id));
  CHECK((search.state->total() == reference.state->total()));
  CHECK((search.state->total() < total));

  search.state->rollback(checkpoint);
  CHECK(search.s.terms.size() == n_terms);
  CHECK(search.s.alternatives.empty());
  CHECK((search.state->total() == total));
  CHECK(to_latex(global::rebuild(search.s, search.s.roots.front())) == output);
  // what was removed can be added again
  REQUIRE(search.state->alternative_move(search.state->add_alternative(
      search.sum, cheaper(), search.inner, search.owner)));
  CHECK((search.state->total() == reference.state->total()));
}

TEST_CASE("factoring inner sums keeps the dummies around them apart",
          "[optimize][global]") {
  using namespace sequant;
  const ExprPtr input = deserialize(
      L"A{a1;a10} (B{a10;a14} (A{a14;a17} D{a17;i1} "
      L"+ C{a14;a19} A{a19;a18} D{a18;i1}) + A{a10;a11} B{a11;i1}) "
      L"+ A{a1;a10} B{a10;a19} B{a19;a21} A{a21;a18} D{a18;i1}");
  OptimizeOptions opts = global_options();
  opts.global->fuse = true;
  opts.idx_to_extent = [](const Index& i) -> std::size_t {
    return i.space().base_key() == L"i" ? 8 : 40;
  };
  std::vector<ExprPtr> roots{input->clone()};
  optimize_jointly(roots, opts);

  ExprPtr difference = roots.front()->clone() - input->clone();
  // throws if a dummy is used by an inner sum and around it
  expand(difference);
  rapid_simplify(difference);
  simplify(difference);
  CHECK(difference == ex<Constant>(0));
}

TEST_CASE("the heuristics for factor moves can be turned off and explored past",
          "[optimize][global]") {
  using namespace sequant;
  const ExprPtr input = deserialize(
      L"A{a1;a10} (B{a10;i1} + C{a10;i1}) + A{a1;a11} D{a11;i1} "
      L"+ E{a1;a12} D{a12;i1}");
  for (const bool factored_first : {true, false}) {
    CAPTURE(factored_first);
    OptimizeOptions opts = global_options();
    opts.global->fuse = true;
    opts.global->factored_first = factored_first;
    opts.global->acceptance = opt::Annealing{.seed = 7, .exploration = 1};
    std::vector<ExprPtr> roots{input->clone()};
    optimize_jointly(roots, opts);

    ExprPtr difference = roots.front()->clone() - input->clone();
    expand(difference);
    rapid_simplify(difference);
    simplify(difference);
    CHECK(difference == ex<Constant>(0));
  }
}

TEST_CASE("mutations of the genetic algorithm discover factorizations",
          "[optimize][global]") {
  using namespace sequant;
  const ExprPtr input = deserialize(
      L"A{a1;a10} (B{a10;a11} C{a11;i1} + B{a10;a12} D{a12;i1}) "
      L"+ A{a1;a13} E{a13;i1} + F{a1;a14} E{a14;i1}");
  OptimizeOptions opts = global_options();
  opts.global->fuse = true;
  opts.global->method =
      opt::Genetic{.generations = 10, .discovery = 100, .seed = 3};
  std::vector<ExprPtr> roots{input->clone()};
  const auto report = optimize_jointly(roots, opts);
  CHECK(report.n_discovered > 0);

  ExprPtr difference = roots.front()->clone() - input->clone();
  expand(difference);
  rapid_simplify(difference);
  simplify(difference);
  CHECK(difference == ex<Constant>(0));
}

TEST_CASE("discovered factorizations keep dummies of sum factors apart",
          "[optimize][global]") {
  using namespace sequant;
  // the factorizations of the two sum factors can be found by different
  // children while the term that has them takes no part
  const auto x = [](const std::wstring& p, const std::wstring& q,
                    const std::wstring& d) {
    return L"(K{" + p + L";" + d + L"} M{" + d + L";" + q + L"} + N{" + p +
           L";" + d + L"} O{" + d + L";" + q + L"})";
  };
  const std::wstring s1 = L"(A{a1;a2} " + x(L"a2", L"a3", L"a20") +
                          L" + B{a1;a2} " + x(L"a2", L"a3", L"a21") + L")";
  const std::wstring s2 = L"(C{a3;a4} " + x(L"a4", L"a5", L"a22") +
                          L" + D{a3;a4} " + x(L"a4", L"a5", L"a23") + L")";
  const ExprPtr input = deserialize(
      L"G{a1;a9} " + x(L"a9", L"a10", L"a8") + L" H{a10;i1} + " + s1 + L" " +
      s2 + L" F{a5;i1} + " + s1 + L" " + s2 + L" E{a5;i1}");
  ExprPtr expected = input->clone();
  expand(expected);
  for (std::uint64_t seed = 1; seed <= 6; ++seed) {
    CAPTURE(seed);
    OptimizeOptions opts = global_options();
    opts.global->fuse = true;
    opts.global->method = opt::Genetic{
        .population = 6, .generations = 4, .discovery = 100, .seed = seed};
    opts.idx_to_extent = [](const Index& i) -> std::size_t {
      return i.space().base_key() == L"i" ? 8 : 40;
    };
    std::vector<ExprPtr> roots{input->clone()};
    optimize_jointly(roots, opts);

    ExprPtr difference = roots.front()->clone();
    expand(difference);
    difference = difference - expected->clone();
    rapid_simplify(difference);
    simplify(difference);
    CHECK(difference == ex<Constant>(0));
  }
}

TEST_CASE("factor moves reach the sums of a single product",
          "[optimize][global]") {
  using namespace sequant;
  const ExprPtr input = deserialize(
      L"G{a1;a9} (A{a9;a10} (B{a10;i1} + C{a10;i1}) + A{a9;a11} D{a11;i1})");
  OptimizeOptions opts = global_options();
  opts.global->fuse = true;
  opts.idx_to_extent = [](const Index& i) -> std::size_t {
    return i.space().base_key() == L"i" ? 8 : 40;
  };
  std::vector<ExprPtr> roots{input->clone()};
  const auto report = optimize_jointly(roots, opts);
  CAPTURE(toUtf8(serialize(roots.front())), report.n_fusion_moves);

  // A is taken out of all of the inner sum
  REQUIRE(roots.front()->is<Product>());
  std::size_t n_tensors = 0;
  roots.front()->visit(
      [&n_tensors](const ExprPtr& atom) { n_tensors += atom->is<Tensor>(); },
      /*atoms_only=*/true);
  CHECK(n_tensors == 5);
  ExprPtr difference = roots.front()->clone() - input->clone();
  expand(difference);
  rapid_simplify(difference);
  simplify(difference);
  CHECK(difference == ex<Constant>(0));
}

TEST_CASE("sums that share a value are factored together",
          "[optimize][global]") {
  using namespace sequant;
  // B{i;i} B{a;a} is computed once for both sums, hence factoring one of them
  // alone saves nothing
  const ExprPtr input = deserialize(
      L"t{a2,a3;i2,i3} (B{i3;i1;a9} B{a1;a4;a9}"
      L" + B{a1;a4;a9} (B{i3;a5;a9} t{a5;i1}))"
      L" + t{a2,a4;i4,i1} (B{i4;i2;a9} B{a1;a3;a9}"
      L" + B{a1;a3;a9} (B{i4;a5;a9} t{a5;i2}))");
  OptimizeOptions opts = global_options();
  opts.global->fuse = true;
  opts.idx_to_extent = [](const Index& i) -> std::size_t {
    if (i.space().base_key() == L"i") return 80;
    return i.label().ends_with(L"9") ? 2400 : 800;
  };
  std::vector<ExprPtr> roots{input->clone()};
  const auto report = optimize_jointly(roots, opts);
  CAPTURE(toUtf8(serialize(roots.front())));
  CHECK(report.n_fusion_moves >= 2);

  ExprPtr difference = roots.front()->clone() - input->clone();
  expand(difference);
  rapid_simplify(difference);
  simplify(difference);
  CHECK(difference == ex<Constant>(0));
}

TEST_CASE("joint factor moves keep dummies apart across nested sums",
          "[optimize][global]") {
  using namespace sequant;
  const auto w = [](const std::wstring& p, const std::wstring& q,
                    const std::wstring& d) {
    return L" (K{" + p + L";" + d + L"} M{" + d + L";" + q + L"} + N{" + p +
           L";" + d + L"} O{" + d + L";" + q + L"}) ";
  };
  const auto v = [](const std::wstring& p, const std::wstring& q,
                    const std::wstring& d) {
    return L" (P{" + p + L";" + d + L"} S{" + d + L";" + q + L"} + T{" + p +
           L";" + d + L"} U{" + d + L";" + q + L"}) ";
  };
  // the factorizations of the first sum factor and of the sum inside the
  // second one end up in one product
  const std::wstring first = L" (B{i1;a5}" + w(L"a5", L"a3", L"a21") +
                             L"+ B{i1;a6}" + v(L"a6", L"a3", L"a31") + L") ";
  const std::wstring inner = L" (B{i3;a8}" + w(L"a8", L"a7", L"a23") +
                             L"+ B{i3;a9}" + v(L"a9", L"a7", L"a33") + L") ";
  const ExprPtr input = deserialize(
      L"Z{i1;a1}" + w(L"a1", L"a2", L"a20") + v(L"a2", L"a3", L"a30") +
      L"Y{a3;i2} + " + first + L" (" + inner + L"F{a3,a7;i3,i2} + E{a3;i2})");
  OptimizeOptions opts = global_options();
  opts.global->fuse = true;
  opts.objective_function = ObjectiveFunction::DenseFLOPs;
  opts.idx_to_extent = [](const Index& i) -> std::size_t {
    return i.space().base_key() == L"i" ? 36 : 40;
  };
  std::vector<ExprPtr> roots{input->clone()};
  optimize_jointly(roots, opts);
  CAPTURE(toUtf8(serialize(roots.front())));

  ExprPtr difference = roots.front()->clone();
  expand(difference);
  ExprPtr expected = input->clone();
  expand(expected);
  difference = difference - expected;
  rapid_simplify(difference);
  simplify(difference);
  CHECK(difference == ex<Constant>(0));
}

TEST_CASE("sum factors of the output keep their dummies apart",
          "[optimize][global]") {
  using namespace sequant;
  const std::vector<std::wstring> inputs{
      // the alternatives of both factors are there from the start
      L"(K{a11;a20} N{a20;a12} + K{a11;a21} O{a21;a20} P{a20;a12})"
      L" (K{a12;a30} N{a30;a13} + K{a12;a31} O{a31;a30} P{a30;a13})"
      L" Y{a13;i1}",
      // an alternative inside must avoid what is used around it
      L"G{a1;a9} (K{a9;a20} N{a20;a2} + K{a9;a21} O{a21;a20} P{a20;a2}"
      L" + K{a9;a22} Q{a22;a2}) Z{a2;i1}"};
  for (const std::wstring& input : inputs) {
    ExprPtr expected = deserialize(input);
    expand(expected);
    for (const bool factor_moves : {false, true}) {
      OptimizeOptions opts = global_options();
      opts.global->fuse = true;
      opts.global->factor_moves = factor_moves;
      opts.objective_function = ObjectiveFunction::DenseFLOPs;
      opts.idx_to_extent = [](const Index& i) -> std::size_t {
        return i.space().base_key() == L"i" ? 8 : 40;
      };
      std::vector<ExprPtr> roots{deserialize(input)};
      optimize_jointly(roots, opts);
      CAPTURE(factor_moves, toUtf8(serialize(roots.front())));

      ExprPtr difference = roots.front()->clone();
      expand(difference);
      difference = difference - expected->clone();
      rapid_simplify(difference);
      simplify(difference);
      CHECK(difference == ex<Constant>(0));
    }
  }
}

TEST_CASE("global optimization can start from factorize() too",
          "[optimize][global]") {
  using namespace sequant;
  const std::wstring input =
      L"R{a1;i1} = t{a2;i2} B{i2;a2;a9} B{a1;i1;a9} + t{a2;i1} B{a1;a2;a9}"
      L" B{i3;a3;a9} t{a3;i3} + t{a2;i1} t{a1;i2} B{i2;a2;a9} B{i3;a3;a9}"
      L" t{a3;i3} + B{a1;i1;a9} B{i3;a3;a9} t{a3;i3}";
  OptimizeOptions opts = global_options();
  // the outputs are compared by the cost of the exported code
  opts.objective_function = ObjectiveFunction::DenseFLOPs;
  opts.global->fuse = true;
  opts.idx_to_extent = [](const Index& i) -> std::size_t {
    return i.space().base_key() == L"i" ? 8 : 40;
  };
  const std::vector<ResultExpr> results{deserialize<ResultExpr>(input)};
  const auto cost = [&opts](const std::vector<ResultExpr>& r) {
    return opt::detail::factorized_cost(r, opts);
  };
  const auto plain = optimize_result(results, opts);
  const auto factorized = opt::factorize(results, opts);
  opts.global->factorize_start = true;
  const auto both = optimize_result(results, opts);

  CHECK(cost(both.results) <= cost(plain.results));
  CHECK(cost(both.results) <= cost(factorized));
  ExprPtr difference = both.results.front().expression()->clone() -
                       results.front().expression()->clone();
  expand(difference);
  rapid_simplify(difference);
  simplify(difference);
  CHECK(difference == ex<Constant>(0));
  // the baselines are those of the input, whichever start wins
  CHECK(both.global->n_terms == plain.global->n_terms);
  CHECK(both.global->cost_single_term == plain.global->cost_single_term);

  // the groupings of factorize_start are those of that factorize() run
  opts.global->factorize_start_groupings = 4;
  const auto grouped = optimize_result(results, opts);
  CHECK(cost(grouped.results) <=
        cost(opt::factorize(results, opts, {.groupings = 4})));

  // factorize() does not support a symmetrizer on only some of the summands
  const std::vector<ResultExpr> mixed{deserialize<ResultExpr>(
      L"R{a1,a2;i1,i2} = Ŝ{i1,i2;a1,a2} f{a1;a3} t{a3,a2;i1,i2}"
      L" + g{a1,a2;i1,i2}")};
  REQUIRE_THROWS_AS(opt::factorize(mixed, opts), opt::FactorizeUnsupported);
  CHECK_NOTHROW(optimize_result(mixed, opts));
}

TEST_CASE("a global optimization reports its progress", "[optimize][global]") {
  using namespace sequant;
  using Stage = opt::GlobalOptimizationProgress::Stage;
  const std::vector<ResultExpr> results{deserialize<ResultExpr>(
      L"R{a1;i1} = t{a2;i2} B{i2;a2;a9} B{a1;i1;a9} + t{a2;i1} B{a1;a2;a9}"
      L" B{i3;a3;a9} t{a3;i3} + t{a2;i1} t{a1;i2} B{i2;a2;a9} B{i3;a3;a9}"
      L" t{a3;i3} + B{a1;i1;a9} B{i3;a3;a9} t{a3;i3}")};
  const std::vector<opt::GlobalMethod> methods{
      opt::CoordinateDescent{}, opt::ProgressiveFreeze{},
      opt::Genetic{.population = 4, .generations = 3, .seed = 1}};
  for (const opt::GlobalMethod& method : methods) {
    for (const bool annealing : {false, true}) {
      CAPTURE(method.index(), annealing);
      OptimizeOptions opts = global_options();
      opts.global->method = method;
      opts.global->fuse = true;
      if (annealing) opts.global->acceptance = opt::Annealing{.seed = 1};
      const auto silent = optimize_result(results, opts);

      std::vector<opt::GlobalOptimizationProgress> seen;
      opts.global->progress = {
          .report =
              [&seen](const opt::GlobalOptimizationProgress& p) {
                seen.push_back(p);
              },
          .interval = 0};
      const auto followed = optimize_result(results, opts);

      CHECK(*followed.results.front().expression() ==
            *silent.results.front().expression());
      REQUIRE(seen.size() > 2);
      CHECK(seen.front().stage == Stage::Setup);
      CHECK_FALSE(seen.front().cost.has_value());
      CHECK(seen.back().stage == Stage::Done);
      CHECK(seen.back().cost == followed.global->cost_global);
      std::optional<sequant::intmax_t> previous;
      for (const auto& p : seen) {
        CHECK_FALSE(opt::to_string(p.stage).empty());
        if (p.total > 0) CHECK(p.done < p.total);
        // once there is a cost it stays, never gets worse and is never below
        // that of the result
        if (previous) REQUIRE(p.cost.has_value());
        if (p.cost) {
          if (previous) CHECK(*p.cost <= *previous);
          CHECK(*p.cost >= followed.global->cost_global);
          previous = p.cost;
        }
      }

      // only the first and the last with an interval that does not pass
      seen.clear();
      opts.global->progress.interval = 1e9;
      optimize_result(results, opts);
      CHECK(seen.size() == 2);
    }
  }
}

TEST_CASE("sum factors with protoindices keep their dummies apart",
          "[optimize][global]") {
  using namespace sequant;
  struct Case {
    const wchar_t* result;
    const wchar_t* input;
    // the input with dummies that are unique, to compare with
    const wchar_t* expected;
  };
  const std::vector<Case> cases{
      // i1 is external and in a slot of the sum, a2<i1> is open in it
      {L"R{a2<i1>;i1}",
       L"(F{a2<i1>;a1<i1>} + H{a2<i1>;a1<i1>;i1}) t{a1<i1>;i1}",
       L"(F{a2<i1>;a1<i1>} + H{a2<i1>;a1<i1>;i1}) t{a1<i1>;i1}"},
      // each factor sums over its own i3 and what depends on it
      {L"R{a1;a4}",
       L"(K{a1,i3;a3<i3>} p{a3<i3>;a2,i3} + M{a1;a2})"
       L" (N{a2,i4;a5<i4>} q{a5<i4>;a4,i4} + O{a2;a4})",
       L"(K{a1,i3;a3<i3>} p{a3<i3>;a2,i3} + M{a1;a2})"
       L" (N{a2,i4;a5<i4>} q{a5<i4>;a4,i4} + O{a2;a4})"},
      // the sum only depends on i3, which a single tensor outside binds
      {L"R{a1;a4}", L"(K{a1;a3<i3>} p{a3<i3>;a2} + M{a1;a2}) g{a2,i3;a4,i3}",
       L"(K{a1;a3<i3>} p{a3<i3>;a2} + M{a1;a2}) g{a2,i3;a4,i3}"}};
  for (const Case& c : cases) {
    for (const bool fuse : {false, true}) {
      OptimizeOptions opts = global_options();
      opts.global->fuse = fuse;
      opts.idx_to_extent = [](const Index& i) -> std::size_t {
        return i.space().base_key() == L"i" ? 8 : 40;
      };
      opts.inner_pow = [](const Index&, std::size_t k) -> double {
        return std::pow(20.0, static_cast<double>(k));
      };
      const ResultExpr input(deserialize(c.result)->as<Tensor>(),
                             deserialize(c.input));
      const auto output = optimize_result(input, opts);
      CAPTURE(fuse, toUtf8(serialize(output.expr)));

      ExprPtr difference = output.expr->clone();
      expand(difference);
      ExprPtr expected = deserialize(c.expected);
      expand(expected);
      difference = difference - expected;
      rapid_simplify(difference);
      simplify(difference);
      CHECK(difference == ex<Constant>(0));
    }
  }
}

TEST_CASE("a sum of bra-ket symmetric factors gets the sides it needs",
          "[optimize][global][eval]") {
  using namespace sequant;
  Context context = get_default_context();
  context.set(mbpt::make_mr_spaces());
  auto resetter = set_scoped_default_context(context);
  // the factors of the sum leave open which of u3 and u4 is bra and which ket
  for (const auto* sum :
       {L"(DF{u4;u3;i1}:N-S-S + G{u3;a1;i1}:N-S-S D{a1;u4}:N-S-S)",
        L"(G{u3;a1;i1}:N-S-S D{a1;u4}:N-S-S + DF{u4;u3;i1}:N-S-S)",
        L"(G{u3;a1;i1}:N-S-S D{a1;u4}:N-S-S + DF{u3;u4;i1}:N-S-S)",
        L"(DF{u3;u4;i1}:N-S-S + G{u3;a1;i1}:N-S-S D{a1;u4}:N-S-S)",
        L"(3 G{u3;a1;i1}:N-S-S D{a1;u4}:N-S-S + 2 DF{u4;u3;i1}:N-S-S)"}) {
    for (const auto* outer : {L"Y{u1;u3}:N-N-S ", L"Y{u3;u1}:N-N-S "}) {
      const std::wstring head = outer[2] == L'u' && outer[3] == L'1'
                                    ? L"R{u1;u4;i1} = "
                                    : L"R{u4;u1;i1} = ";
      const std::wstring input = head + outer + sum;
      CAPTURE(toUtf8(input));
      CHECK_NOTHROW(binarize(deserialize<ResultExpr>(input)));
    }
  }
  // a side that a summand determines is not changed
  CHECK_THROWS_AS(binarize(deserialize<ResultExpr>(
                      L"R{u1;u4;i1} = Y{u1;u3}:N-N-S (H{u4;u3;i1}:N-N-S"
                      L" + DF{u3;u4;i1}:N-S-S:N-S-S)")),
                  Exception);
  // only the open indices of a sum determine sides, not a name that another sum
  // contracts itself
  CHECK_NOTHROW(binarize(deserialize<ResultExpr>(
      L"R{u1,u3;u2,u4} = (P{u3;a1} Q{a1;u4} + W{u3;u4})"
      L" (DF{u1;a2}:N-S-S D{a2;a1}:N-S-S + G{u1;a1}:N-S-S) X{a1;u2}")));
  // a side that a summand determines holds, wherever that summand is
  for (const auto* sum : {L"(DF{u3;u4;i1}:N-S-S + H{u4;u3;i1}:N-N-S)",
                          L"(H{u4;u3;i1}:N-N-S + DF{u3;u4;i1}:N-S-S)"}) {
    CAPTURE(toUtf8(sum));
    CHECK_NOTHROW(binarize(deserialize<ResultExpr>(
        std::wstring(L"R{u4;u1;i1} = Y{u3;u1}:N-N-S ") + sum)));
  }
  // an inlined equation keeps its head
  {
    const std::vector<ResultExpr> system{
        deserialize<ResultExpr>(L"X{u3;u4}:N-S-S = DF{u3;u4}:N-S-S"
                                L" + G{u3;a1}:N-S-S D{a1;u4}:N-S-S"),
        deserialize<ResultExpr>(L"R{u1;u4} = Y{u3;u1}:N-N-S (X{u3;u4}:N-S-S"
                                L" + G{u3;a2}:N-S-S D{a2;u4}:N-S-S)")};
    const auto trees = binarize(system, BinarizationOptions{});
    bool found = false;
    for (const auto& tree : trees.trees)
      tree.visit(
          [&found](auto const& node) {
            if (node->is_equation_boundary())
              found = node->as_tensor().label() == L"X";
          },
          TreeTraversal::PreOrder);
    CHECK(found);
  }
  // fusion can lead a sum with such a product although the input has none
  OptimizeOptions opts = global_options();
  opts.global->fuse = true;
  const std::vector<ResultExpr> results{deserialize<ResultExpr>(
      L"R{u1,u2;;i1} = Y{u1;u3} (-3 DF{u3;u4;i1}:N-S-S"
      L" - 3 DF{u4;u3;i1}:N-S-S) (-2 DF{u5;u4;i2}:N-S-S"
      L" - 2 DF{u4;u5;i2}:N-S-S) B{;;i2} Z{u2;u5}"
      L" + Y{u1;u3} Z{u2;u4} (-2 DF{u3;u4;i1}:N-S-S - DF{u3;u4;i1}:N-S-S)"
      L" + Y{u1;u3} Z{u2;u4} (-DF{u3;u4;i1}:N-S-S - DF{u4;u3;i1}:N-S-S)")};
  const auto optimized = optimize_result(results, opts);
  CHECK_NOTHROW(binarize(optimized.results.front()));
}

TEST_CASE("equal sum factors with different open indices are told apart",
          "[optimize][global]") {
  using namespace sequant;
  Context context = get_default_context();
  context.set(mbpt::make_mr_spaces());
  auto resetter = set_scoped_default_context(context);
  // the nested sum leaves no value to identify the sum by; the same sum is
  // needed with i2 open in one term and i3 in the other
  const std::wstring sum =
      L"(B{u3;a1;i2} C{a1;u4;i2} K{;;i3} L{;;i3}"
      L" + E{u3;u4;i2} F{;;i2} M{;;i3} (N{;;i3} + O{;;i3}))";
  const std::vector<ResultExpr> results{deserialize<ResultExpr>(
      L"R{u1;u2} = Y{u1;u3} W{;;i2} " + sum + L" Z{u4;u2} + Y{u1;u3} W{;;i3} " +
      sum + L" Z{u4;u2}")};
  OptimizeOptions opts = global_options();
  opts.global->fuse = true;
  const auto optimized = optimize_result(results, opts);
  ExprPtr difference = optimized.results.front().expression()->clone() -
                       results.front().expression()->clone();
  expand(difference);
  rapid_simplify(difference);
  simplify(difference);
  CHECK(difference == ex<Constant>(0));
}

TEST_CASE("an index shared by the sum factors of a product stays shared",
          "[optimize][global]") {
  using namespace sequant;
  Context context = get_default_context();
  context.set(mbpt::make_mr_spaces());
  auto resetter = set_scoped_default_context(context);
  // as in tensor hypercontraction, u5 occurs in more than two tensors, and a
  // sum can hold it more than once without being the one that sums over it
  for (const auto* input :
       {// twice in every summand of both sums
        L"R{u1;u2} = (A{u1;u3;u5} B{u3;;u5} + C{u1;u3;u5} H{u3;;u5})"
        L" (D{;u2;u5} E{;;u5} + G{;u2;u5} F{;;u5})",
        // twice in some summands
        L"R{u1;u2} = (A{u1;u3;u5} B{u3;;u5} + C{u1;;u5})"
        L" (D{;u2;u5} E{;;u5} + G{;u2;u5})",
        // in a sum inside a sum
        L"R{u1;u2} = (A{u1;u3;u5} B{u3;;u5} + C{u1;;u5})"
        L" (M{;u4} (D{u4;u2;u5} E{;;u5} + G{u4;u2;u5} F{;;u5})"
        L" + N{;u2;u5} O{;;u5})",
        // twice in every summand of a sum inside a sum
        L"R{u1;u2} = (A{u1;u3;u5} B{u3;;u5} + C{u1;u3;u5} H{u3;;u5})"
        L" (M{;u4} (D{u4;u2;u5} E{;;u5} + G{u4;u2;u5} F{;;u5})"
        L" + N{;u2;u5} O{;;u5})",
        // factored out of a sum that holds it twice
        L"R{u1;u2} = X{u1;;u5} (Y{u2;u3;u5} Z{u3;;u5}"
        L" + W{u2;u3;u5} V{u3;;u5}) + X{u1;;u5} K{u2;;u5}"}) {
    CAPTURE(toUtf8(input));
    const std::vector<ResultExpr> results{deserialize<ResultExpr>(input)};
    OptimizeOptions opts = global_options();
    for (const bool fuse : {false, true}) {
      CAPTURE(fuse);
      opts.global->fuse = fuse;
      const auto optimized = optimize_result(results, opts);
      ExprPtr difference = optimized.results.front().expression()->clone() -
                           results.front().expression()->clone();
      expand(difference);
      rapid_simplify(difference);
      simplify(difference);
      CHECK(difference == ex<Constant>(0));
    }
  }
}

TEST_CASE("nested sums that sum over different indices are told apart",
          "[optimize][global]") {
  using namespace sequant;
  Context context = get_default_context();
  context.set(mbpt::make_mr_spaces());
  auto resetter = set_scoped_default_context(context);
  // the inner sum of the first term is elementwise in the external u5, that of
  // the second sums over an index of its own
  const std::vector<ResultExpr> results{deserialize<ResultExpr>(
      L"R{u1;u2;u5} = X{u1;u3} (G{u3;u2;u5} (A{;;u5} B{;;u5} + C{;;u5} D{;;u5})"
      L" + E{u3;u2;u5}) + Y{u1;u3} (G{u3;u2;u5} (A{;;u6} B{;;u6}"
      L" + C{;;u6} D{;;u6}) + E{u3;u2;u5})")};
  OptimizeOptions opts = global_options();
  opts.objective_function = ObjectiveFunction::DenseFLOPs;
  opts.global->fuse = true;
  opts.idx_to_extent = [](const Index&) -> std::size_t { return 10; };
  const auto optimized = optimize_result(results, opts);
  ExprPtr difference = optimized.results.front().expression()->clone() -
                       results.front().expression()->clone();
  expand(difference);
  rapid_simplify(difference);
  simplify(difference);
  CHECK(difference == ex<Constant>(0));
}

TEST_CASE("global optimization recombines the contractions of a sum",
          "[optimize][global]") {
  using namespace sequant;
  // a 3 x 3 table of contractions of rank 2, in which every operand has another
  // combination: factoring out leaves three contractions
  const std::vector<ResultExpr> results{deserialize<ResultExpr>(
      L"R{i1;i2} = P{i1;a1} D{a1;i2} + P{i1;a1} E{a1;i2}"
      L" + 2 P{i1;a1} F{a1;i2} + Q{i1;a1} D{a1;i2} + 2 Q{i1;a1} E{a1;i2}"
      L" + 3 Q{i1;a1} F{a1;i2} + 2 C{i1;a1} D{a1;i2} + 3 C{i1;a1} E{a1;i2}"
      L" + 5 C{i1;a1} F{a1;i2}")};
  OptimizeOptions opts = global_options();
  opts.objective_function = ObjectiveFunction::DenseFLOPs;
  opts.global->fuse = true;
  opts.idx_to_extent = [](const Index& i) -> std::size_t {
    return i.space().base_key() == L"i" ? 80 : 600;
  };
  const auto cost = [&opts](const std::vector<ResultExpr>& r) {
    return opt::detail::factorized_cost(r, opts);
  };
  opts.global->table_moves = false;
  opts.global->rebuild_moves = false;
  const auto without = optimize_result(results, opts);
  CHECK(without.global->n_table_moves == 0);

  // either of the two kinds of move finds it
  const bool rebuild = GENERATE(false, true);
  CAPTURE(rebuild);
  opts.global->table_moves = !rebuild;
  opts.global->rebuild_moves = rebuild;
  const auto with = optimize_result(results, opts);

  CHECK(with.global->n_table_moves > 0);
  CHECK((with.global->n_rebuild_moves > 0) == rebuild);
  CHECK(cost(with.results) < cost(without.results));
  CHECK(with.global->cost_global.convert_to<double>() == cost(with.results));
  ExprPtr difference = with.results.front().expression()->clone() -
                       results.front().expression()->clone();
  expand(difference);
  rapid_simplify(difference);
  simplify(difference);
  CHECK(difference == ex<Constant>(0));
}

TEST_CASE("restarts of the global optimization", "[optimize][global]") {
  using namespace sequant;
  const std::vector<ResultExpr> results{deserialize<ResultExpr>(
      L"R{i1;i2} = P{i1;a1} D{a1;i2} + P{i1;a1} E{a1;i2}"
      L" + 2 P{i1;a1} F{a1;i2} + Q{i1;a1} D{a1;i2} + 2 Q{i1;a1} E{a1;i2}"
      L" + 3 Q{i1;a1} F{a1;i2} + 2 C{i1;a1} D{a1;i2} + 3 C{i1;a1} E{a1;i2}"
      L" + 5 C{i1;a1} F{a1;i2} + P{i1;a1} G{a1;a2} H{a2;i2}")};
  const std::vector<std::pair<opt::GlobalMethod, opt::Acceptance>> searches{
      {opt::CoordinateDescent{}, opt::StrictAcceptance{}},
      {opt::CoordinateDescent{}, opt::Annealing{.seed = 1}},
      {opt::ProgressiveFreeze{}, opt::StrictAcceptance{}},
      {opt::Genetic{.generations = 3, .seed = 1}, opt::StrictAcceptance{}}};
  for (const auto& [method, acceptance] : searches) {
    OptimizeOptions opts = global_options();
    opts.objective_function = ObjectiveFunction::DenseFLOPs;
    opts.global->method = method;
    opts.global->acceptance = acceptance;
    opts.global->fuse = true;
    opts.idx_to_extent = [](const Index& i) -> std::size_t {
      return i.space().base_key() == L"i" ? 80 : 600;
    };
    const auto once = optimize_result(results, opts);
    CHECK(once.global->restart_costs.empty());

    std::vector<OptimizeResults> restarted;
    for (const std::size_t threads : {1, 4}) {
      std::set<std::size_t> reporting;
      std::set<std::thread::id> used;
      std::size_t n_done = 0;
      opts.global->restarts = {.count = 3, .seed = 7, .threads = threads};
      opts.global->progress = {
          .report =
              [&](const opt::GlobalOptimizationProgress& p) {
                reporting.insert(p.run);
                used.insert(std::this_thread::get_id());
                if (p.stage == opt::GlobalOptimizationProgress::Stage::Done)
                  ++n_done;
              },
          .interval = 0};
      restarted.push_back(optimize_result(results, opts));
      CHECK(reporting == std::set<std::size_t>{0, 1, 2, 3});
      CHECK(n_done == 1);
      CHECK(used.size() <= threads);

      // what the callback throws comes out as it is
      struct Cancel {};
      opts.global->progress.report =
          [](const opt::GlobalOptimizationProgress&) { throw Cancel{}; };
      CHECK_THROWS_AS(optimize_result(results, opts), Cancel);
    }
    const auto& report = *restarted.front().global;
    REQUIRE(report.restart_costs.size() == 4);
    CHECK(report.restart_costs.front() == once.global->cost_global);
    CHECK(report.cost_global == report.restart_costs[report.best_restart]);
    CHECK(report.cost_global ==
          *std::ranges::min_element(report.restart_costs));
    CHECK(report.seed == once.global->seed);
    CHECK(restarted.back().global->restart_costs == report.restart_costs);
    CHECK(serialize(restarted.back().results.front().expression()) ==
          serialize(restarted.front().results.front().expression()));
    ExprPtr difference =
        restarted.front().results.front().expression()->clone() -
        results.front().expression()->clone();
    expand(difference);
    rapid_simplify(difference);
    simplify(difference);
    CHECK(difference == ex<Constant>(0));
  }
}

TEST_CASE("how a bra-ket symmetric tensor is written does not matter",
          "[optimize][global]") {
  using namespace sequant;
  // two terms with a common factor, g written one way and the other
  const std::wstring first =
      L"R{a1,a2;i1,i2} = -4 g{a3,a4;i3,i4}:N-S-S t{a1,a3;i3,i1}"
      L" t{a2,a4;i2,i4}";
  OptimizeOptions opts = global_options();
  opts.objective_function = ObjectiveFunction::DenseFLOPs;
  opts.global->fuse = true;
  opts.idx_to_extent = [](const Index& i) -> std::size_t {
    return i.space().base_key() == L"i" ? 80 : 600;
  };
  std::vector<double> global, factorized;
  for (const wchar_t* g : {L"g{a3,a4;i3,a2}", L"g{i3,a2;a3,a4}"}) {
    const std::vector<ResultExpr> results{deserialize<ResultExpr>(
        first + L" - 2 " + g + L":N-S-S t{a4;i2} t{a1,a3;i3,i1}")};
    global.push_back(opt::detail::factorized_cost(
        optimize_result(results, opts).results, opts));
    factorized.push_back(
        opt::detail::factorized_cost(opt::factorize(results, opts, {}), opts));
  }
  CHECK(global[0] == global[1]);
  CHECK(factorized[0] == factorized[1]);
}

TEST_CASE("the global optimization counts what the exported code costs",
          "[optimize][global]") {
  using namespace sequant;
  Context context = get_default_context();
  context.set(mbpt::make_mr_spaces());
  auto resetter = set_scoped_default_context(context);
  const std::vector<std::vector<std::wstring>> cases{
      // plain summands of a result, and a value used by two results
      {L"R{u1;u2} = A{u1;a1} B{a1;u2} + C{u1;u2} + D{u1;u2}",
       L"T{u1;u2} = A{u1;a1} B{a1;u2} + C{u1;u2}"},
      // a sum inside a product, which occurs twice
      {L"R{u1;u2} = E{u1;a2} (t{a2;u2} + P{a2;a1} Q{a1;u2})",
       L"T{u1;u2} = F{u1;a2} (t{a2;u2} + P{a2;a1} Q{a1;u2})"},
      // parts of contractions that several terms have
      {L"R{u1;u2} = A{u1;a1} B{a1;a2} C{a2;u2} + D{u1;u2}",
       L"T{u1;u2} = A{u1;a1} B{a1;a2} E{a2;u2} + A{u1;a1} B{a1;a2} F{a2;u2}",
       L"V{u1;a2} = A{u1;a1} B{a1;a2}"},
      // a symmetrizer is no contraction
      {L"R{a1,a2;i1,i2} = Ŝ{i1,i2;a1,a2} A{a1;i1} A{a2;i2}"},
      {L"R{a1,a2;i1,i2} = Ŝ{i1,i2;a1,a2} (A{a1;i1} A{a2;i2}"
       L" + B{a1;i1} B{a2;i2})"},
      // sums within sum factors that differ by the names of their externals
      {L"R{a1,a2;i1,i2} = t{a1,a3;i3,i2} (g{i3,i4;a4,a3} (2 t{a4;i1} t{a2;i4}"
       L" + t{a2,a4;i4,i1}) + g{i3,a2;i1,a3}) + t{a1,a3;i3,i1} (g{i3,i4;a4,a3}"
       L" (2 t{a4;i2} t{a2;i4} + t{a2,a4;i4,i2}) + g{i3,a2;i2,a3})"}};
  const std::vector<opt::GlobalMethod> methods{opt::CoordinateDescent{},
                                               opt::ProgressiveFreeze{},
                                               opt::Genetic{.seed = 1}};
  for (const auto& texts : cases)
    for (const auto& method : methods)
      for (const bool fuse : {false, true}) {
        CAPTURE(toUtf8(texts.front()), method.index(), fuse);
        std::vector<ResultExpr> results;
        for (const auto& text : texts)
          results.push_back(deserialize<ResultExpr>(text));
        OptimizeOptions opts = global_options();
        opts.global->method = method;
        opts.global->fuse = fuse;
        const auto out = optimize_result(results, opts);
        CHECK(out.global->cost_global.convert_to<double>() ==
              opt::detail::factorized_cost(out.results, opts));
      }
}

TEST_CASE("the genetic algorithm keeps the values of unshared terms apart",
          "[optimize][global]") {
  using namespace sequant;
  Context context = get_default_context();
  context.set(mbpt::make_mr_spaces());
  auto resetter = set_scoped_default_context(context);
  // two terms, the values of which were told apart by a hash that collided
  const std::vector<ResultExpr> results{deserialize<ResultExpr>(
      L"R{a1;i1} = A{i12;i1}:N-N-N B{i13;i14}:N-N-N A{a11;i12}:N-N-N "
      L"A{a1;a11}:N-N-N B{i14;i13}:N-N-N + A{a13;i14}:N-N-N B{i14;a15}:N-N-N "
      L"A{i12;i1}:N-N-N B{a1;i11}:N-N-N A{i11;i12}:N-N-N A{a15;a13}:N-N-N")};
  for (const bool fuse : {false, true}) {
    CAPTURE(fuse);
    OptimizeOptions opts = global_options();
    opts.idx_to_extent = [](const Index& i) -> std::size_t {
      return i.space().base_key() == L"i" ? 3 : 7;
    };
    opts.global->fuse = fuse;
    opts.global->share_subexpressions = false;
    opts.global->method = opt::Genetic{
        .population = 8, .generations = 8, .restarts = 1, .seed = 1};
    // the search asserts that the state that it adopts costs what it counted
    CHECK_NOTHROW(optimize_result(results, opts));
  }
}

TEST_CASE("sum factors are placed in the slots that their contraction needs",
          "[optimize][global]") {
  using namespace sequant;
  Context context = get_default_context();
  context.set(mbpt::make_mr_spaces());
  auto resetter = set_scoped_default_context(context);
  // DF is bra-ket symmetric, so the first summand does not say which of the
  // open indices are bra and which are ket
  const std::wstring input =
      L"R{u1;u4;i1} = Ym2{u1,u3;u2,u4}:N-N-S (DF{u3;u2;i1}:N-S-S"
      L" - 2 T2{a2,u2;i3,u3}:N-N-S DF{i3;a2;i1}:N-S-S)";
  OptimizeOptions opts = global_options();
  const std::vector<ResultExpr> results{deserialize<ResultExpr>(input)};
  for (const bool fuse : {false, true}) {
    CAPTURE(fuse);
    opts.global->fuse = fuse;
    const auto optimized = optimize_result(results, opts);
    ExprPtr difference = optimized.results.front().expression()->clone() -
                         results.front().expression()->clone();
    expand(difference);
    rapid_simplify(difference);
    simplify(difference);
    CHECK(difference == ex<Constant>(0));
  }
  // one sum of symmetric tensors, needed with its slots either way round and
  // with different factors, keeps its factor when fusion puts it back
  {
    const std::vector<ResultExpr> both{
        deserialize<ResultExpr>(
            L"R{u1;u2;i1} = Y{u1;u3}:N-N-S Z{u4;u2}:N-N-S "
            L"(DF{u3;u4;i1}:N-S-S + G{u3;a1;i1}:N-S-S D{a1;u4}:N-S-S)"),
        deserialize<ResultExpr>(
            L"Q{u2;u1;i1} = Y{u3;u1}:N-N-S Z{u2;u4}:N-N-S "
            L"(3 DF{u3;u4;i1}:N-S-S + 3 G{u3;a1;i1}:N-S-S D{a1;u4}:N-S-S)"
            L" + Y{u3;u1}:N-N-S Z{u2;u4}:N-N-S H{u4;u3;i1}:N-N-S")};
    opts.global->fuse = true;
    const auto optimized = optimize_result(both, opts);
    for (std::size_t r = 0; r < both.size(); ++r) {
      CAPTURE(r);
      ExprPtr difference = optimized.results[r].expression()->clone() -
                           both[r].expression()->clone();
      expand(difference);
      rapid_simplify(difference);
      simplify(difference);
      CHECK(difference == ex<Constant>(0));
    }
  }
  // a sum led by a bare symmetric tensor must be written the right way round,
  // or the export takes its sides from it
  const std::vector<ResultExpr> bare{deserialize<ResultExpr>(
      L"R{u1;u2;i1} = Y{u1;u3}:N-N-S (DF{u2;u3;i1}:N-S-S"
      L" + G{u2;a1;i1}:N-S-S D{a1;u3}:N-S-S)")};
  opts.global->fuse = true;
  const auto exported = optimize_result(bare, opts);
  CHECK_NOTHROW(binarize(exported.results.front()));

  CHECK_NOTHROW(optimize_result(results.front(), global_options()));
  opts.global.reset();
  CHECK_NOTHROW(optimize_result(results, opts));
}
