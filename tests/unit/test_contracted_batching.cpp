#include <catch2/catch_test_macros.hpp>

#include "catch2_sequant.hpp"

#include <SeQuant/core/export/contracted_batching.hpp>
#include <SeQuant/core/export/export.hpp>
#include <SeQuant/core/export/export_node.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/io/shorthands.hpp>

#include <algorithm>
#include <vector>

using namespace sequant;

namespace {

ExportNode<> tree_of(std::wstring_view expression) {
  return to_export_tree(deserialize<ResultExpr>(expression));
}

std::vector<ContractedBatchingResult> select(
    const std::vector<ExportNode<>> &trees,
    const ContractedBatchingOptions &options) {
  std::vector<const ExportNode<> *> pointers;
  for (const ExportNode<> &tree : trees) pointers.push_back(&tree);
  return select_contracted_batch_indices(pointers, options);
}

ContractedBatchingOptions absolute(double min_elements,
                                   std::size_t max_batched = 1) {
  ContractedBatchingOptions options;
  options.criterion = ContractedBatchingOptions::AbsoluteSize{min_elements};
  options.max_batched = max_batched;
  return options;
}

}  // namespace

TEST_CASE("contracted batching", "[export][contracted_batching]") {
  // The intermediate A*B has the external indices a_1, i_2 and the indices
  // a_3, i_4 that are contracted with C
  const std::wstring_view chain =
      L"R{a1;i2} = A{a1,a2;i2,i3} B{i3,i4;a2,a3} C{a3;i4}";

  SECTION("absolute size") {
    const std::vector<ExportNode<>> trees = {tree_of(chain)};

    SECTION("indices of the largest intermediate that are not in the result") {
      const auto result = select(trees, absolute(1, 2)).front();
      REQUIRE(result.batchable);
      REQUIRE(result.indices.size() == 2);
      REQUIRE(std::ranges::find(result.indices, Index(L"a_3")) !=
              result.indices.end());
      REQUIRE(std::ranges::find(result.indices, Index(L"i_4")) !=
              result.indices.end());
    }

    SECTION("number of indices") {
      REQUIRE(select(trees, absolute(1, 0)).front().indices.empty());
      REQUIRE(select(trees, absolute(1)).front().indices.size() == 1);
    }

    SECTION("threshold") {
      const auto result = select(trees, absolute(1e30)).front();
      REQUIRE(result.indices.empty());
      REQUIRE(result.batchable);
    }
  }

  SECTION("relative size") {
    const std::vector<ExportNode<>> trees = {tree_of(chain)};
    ContractedBatchingOptions options;

    options.criterion = ContractedBatchingOptions::RelativeSize{1e-3};
    REQUIRE_FALSE(select(trees, options).front().indices.empty());

    options.criterion = ContractedBatchingOptions::RelativeSize{
        1e30, ContractedBatchingOptions::RelativeSize::Baseline::Mean};
    REQUIRE(select(trees, options).front().indices.empty());
  }

  SECTION("peak gap") {
    // The first expression's peak is dominated by the large intermediate, the
    // second one is a plain product without any intermediate
    const std::vector<ExportNode<>> trees = {
        tree_of(chain), tree_of(L"S{a1;i1} = A{a1,a2;i1,i2} C{i2;a2}")};
    ContractedBatchingOptions options;
    options.criterion = ContractedBatchingOptions::PeakGap{1.5};

    const auto results = select(trees, options);
    REQUIRE(results.size() == 2);
    REQUIRE(results[0].peak >= results[0].floor);
    REQUIRE(results[1].peak == results[1].floor);
    // Batching the expression with the largest peak lowers it to the floor
    // of the whole set only if that peak exceeds the floor by the factor
    REQUIRE(
        results[0].indices.empty() ==
        (results[0].peak < 1.5 * std::max(results[0].floor, results[1].floor)));

    options.criterion = ContractedBatchingOptions::PeakGap{1.0, true};
    REQUIRE_NOTHROW(select(trees, options));
  }

  SECTION("sums are not batched") {
    const std::vector<ExportNode<>> trees = {tree_of(
        L"R{a1;i2} = A{a1,a2;i2,i3} B{i3,i4;a2,a3} C{a3;i4} + D{a1;i2}")};
    const auto result = select(trees, absolute(1)).front();
    REQUIRE(result.has_sum);
    REQUIRE(result.indices.empty());
  }

  SECTION("leaves are not batched") {
    const std::vector<ExportNode<>> trees = {tree_of(L"R{a1;i1} = A{a1;i1}")};
    const auto result = select(trees, absolute(1)).front();
    REQUIRE_FALSE(result.batchable);
    REQUIRE(result.indices.empty());
  }
}
