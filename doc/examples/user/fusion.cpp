#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/optimize/factorize.hpp>
#include <SeQuant/core/optimize/fusion.hpp>
#include <SeQuant/core/optimize/optimize.hpp>
#include <SeQuant/core/optimize/representatives.hpp>
#include <SeQuant/core/utility/expr.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/domain/mbpt/convention.hpp>

#include <iostream>

int main() {
  using namespace sequant;
  mbpt::load(mbpt::Convention::SR);

  {
    // start-snippet-1
    // two terms with a common factor A
    const ExprPtr expr = deserialize(L"A{i1;a1} B{a1;i2} + A{i1;a2} C{a2;i2}");

    opt::FusionStats stats;
    const ExprPtr fused =
        opt::fuse(expr, {.roofline = {.flops_per_element_access = 1}}, &stats);
    // A{i1;a1} (B{a1;i2} + C{a1;i2})
    std::wcout << serialize(fused) << std::endl;
    // end-snippet-1

    SEQUANT_ASSERT(fused->is<Product>());
    SEQUANT_ASSERT(stats.groups == 1);
    SEQUANT_ASSERT(stats.cost_after < stats.cost_before);
  }

  {
    // start-snippet-2
    // read left to right, this is (g t) t: g is not an operand of the last
    // contraction and can not be taken out ...
    const ExprPtr flat = deserialize(
        L"g{a1,a2;a3,a4} t{a3,a4;i1,i2} + g{a1,a2;a3,a4} t{a3;i1} t{a4;i2}");
    // ... whereas this contracts the amplitudes first
    const ExprPtr nested = deserialize(
        L"g{a1,a2;a3,a4} t{a3,a4;i1,i2} + g{a1,a2;a3,a4} (t{a3;i1} t{a4;i2})");

    const ExprPtr kept =
        opt::fuse(flat, {.roofline = {.flops_per_element_access = 1}});
    const ExprPtr fused =
        opt::fuse(nested, {.roofline = {.flops_per_element_access = 1}});
    // end-snippet-2

    SEQUANT_ASSERT(kept == flat);
    SEQUANT_ASSERT(fused->is<Product>());
  }

  {
    // start-snippet-3
    // fusion is applied to the sums it forms as well
    const ExprPtr expr = deserialize(
        L"A{i1;a1} B{a1;i2} + A{i1;a1} C{a1;i2} "
        L"+ D{i1;a1} B{a1;i2} + D{i1;a1} C{a1;i2}");
    // (A + D) (B + C)
    const ExprPtr fused =
        opt::fuse(expr, {.roofline = {.flops_per_element_access = 1}});
    // end-snippet-3

    SEQUANT_ASSERT(fused->is<Product>());
    SEQUANT_ASSERT(fused->as<Product>().factors().size() == 2);
  }

  {
    // start-snippet-4
    // the externals are those of the head of the result, and the extents of
    // the indices are given by the caller
    const auto result = deserialize<ResultExpr>(
        L"R{i1;i2} = A{i1;a1} B{a1;i2} + A{i1;a1} C{a1;i2}");
    const ResultExpr fused = opt::fuse(
        result, {.idx_to_extent = [](const Index &idx) -> std::size_t {
                   return idx.space().base_key() == L"i" ? 100 : 1000;
                 },
                 .roofline = {.flops_per_element_access = 16}});
    // end-snippet-4

    SEQUANT_ASSERT(fused.expression()->is<Product>());
  }

  {
    // start-snippet-5
    // t is unchanged if both its columns are exchanged, t{a,b;i,j} = t{b,a;j,i}
    auto result = deserialize<ResultExpr>(
        L"R{a1,a2;i1,i2} = Ŝ{i1,i2;a1,a2} (f{a1;a3} t{a3,a2;i1,i2}:N-N-S "
        L"+ h{a2;a3} t{a1,a3;i1,i2}:N-N-S)");
    const OptimizeOptions options{.roofline = {.flops_per_element_access = 1},
                                  .fuse = true};

    // the symmetrizer is applied after the rest has been evaluated, hence it is
    // taken off and passed on
    const std::optional<ExprPtr> symmetrizer = pop_symmetrizer(result);
    ResultExpr selected =
        opt::select_representatives(result, options, {}, symmetrizer.value());
    // (f + h) t
    optimize(selected, options);
    // end-snippet-5

    SEQUANT_ASSERT(selected.expression()->is<Product>());
    SEQUANT_ASSERT(selected.expression()->as<Product>().factors().size() == 2);
  }

  {
    // start-snippet-6
    // A (B C) + A (B D): taken on its own, a term may be cheapest in another
    // order than (A B) C, factorize() finds the factor A B nevertheless
    const auto result = deserialize<ResultExpr>(
        L"R{i1;i2} = A{i1;a1} B{a1;a2} C{a2;i2} + A{i1;a1} B{a1;a2} D{a2;i2}");

    opt::FactorizationStats stats;
    const std::vector<ResultExpr> factorized =
        opt::factorize({result}, {.roofline = {.flops_per_element_access = 1}},
                       {.trials = 8}, &stats);
    // (A B) (C + D)
    std::wcout << serialize(factorized.front().expression()) << std::endl;
    // end-snippet-6

    SEQUANT_ASSERT(factorized.front().expression()->is<Product>());
    SEQUANT_ASSERT(stats.cost < stats.cost_single_term);
  }

  return 0;
}
