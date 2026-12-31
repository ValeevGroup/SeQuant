#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "catch2_sequant.hpp"
#include "tensor_power_fixtures.hpp"

#include <SeQuant/core/batch_policy.hpp>
#include <SeQuant/core/binary_node.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/eval/backends/btas/array_ops.hpp>
#include <SeQuant/core/eval/backends/btas/eval_expr.hpp>
#include <SeQuant/core/eval/backends/btas/result.hpp>
#include <SeQuant/core/eval/backends/dryrun/cost_model_object.hpp>
#include <SeQuant/core/eval/backends/dryrun/size_regime.hpp>
#include <SeQuant/core/eval/eval.hpp>
#include <SeQuant/core/eval/legality.hpp>
#include <SeQuant/core/eval/ordered_executor.hpp>
#include <SeQuant/core/eval/ordered_schedule.hpp>
#include <SeQuant/core/eval/schedule_dag_record.hpp>
#include <SeQuant/core/expressions/expr_algorithms.hpp>
#include <SeQuant/core/expressions/result_expr.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/logger.hpp>
#include <SeQuant/core/optimize/optimize.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <SeQuant/domain/mbpt/biorthogonalization.hpp>
#include <SeQuant/domain/mbpt/convention.hpp>
#include <SeQuant/domain/mbpt/models/cc.hpp>
#include <SeQuant/domain/mbpt/space_qns.hpp>  // mbpt::Spin
#include <SeQuant/domain/mbpt/spin.hpp>
#include <SeQuant/domain/mbpt/spinor.hpp>

#include <btas/btas.h>
#include <btas/tensor_func.h>

#include <boost/regex.hpp>

#include <range/v3/algorithm/all_of.hpp>
#include <range/v3/view/all.hpp>
#include <range/v3/view/repeat_n.hpp>
#include <range/v3/view/split.hpp>
#include <range/v3/view/transform.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <functional>
#include <initializer_list>
#include <map>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <vector>

namespace {

auto eval_node(sequant::ExprPtr const& expr) {
  using namespace sequant;
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  return binarize<EvalExprBTAS>(expr);
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
}

static auto const idx_rgx = boost::wregex{L"([ia])([↑↓])?_?(\\d+)"};
auto tensor_to_key(sequant::Tensor const& tnsr) {
  auto formatter = [](boost::wsmatch mo) -> std::wstring {
    return (mo[1].str() == L"i" ? L"o" : L"v") + mo[2].str();
  };

  auto const tnsr_deparsed =
      sequant::serialize(tnsr.clone(), {.annot_symm = false});
  return boost::regex_replace(tnsr_deparsed, idx_rgx, formatter);
}

[[maybe_unused]] auto tensor_to_key(std::wstring_view spec) {
  return tensor_to_key(
      sequant::deserialize<sequant::ExprPtr>(
          spec, {.def_perm_symm = sequant::Symmetry::Nonsymm,
                 .def_braket_symm = sequant::Hermiticity::NonHermitian})
          ->as<sequant::Tensor>());
}

template <typename Tensor_t>
class rand_tensor_yield {
 private:
  size_t const nocc_;
  size_t const nvirt_;
  mutable std::map<std::wstring, sequant::ResultPtr> label_to_tnsr_;

 public:
  rand_tensor_yield(size_t noccupied, size_t nvirtual)
      : nocc_{noccupied}, nvirt_{nvirtual} {}

  /// Serve \p r for every occurrence of tensor \p tnsr (by tensor_to_key);
  /// \p r must be in the tensor's slot layout.
  void set_leaf(sequant::Tensor const& tnsr, sequant::ResultPtr r) {
    label_to_tnsr_.insert_or_assign(tensor_to_key(tnsr), std::move(r));
  }

  [[nodiscard]] Tensor_t make_rand_tensor(sequant::Tensor const& tnsr) const {
    using ranges::views::repeat_n;
    using ranges::views::transform;
    using sequant::IndexSpace;
    auto ibr = sequant::get_default_context().index_basis_registry();

    SEQUANT_ASSERT(
        ranges::all_of(tnsr.const_braket_indices(),
                       [&ibr](auto const& idx) {
                         return idx.space() == ibr->retrieve_space(L"i") ||
                                idx.space() == ibr->retrieve_space(L"a");
                       }) &&
        "Unsupported IndexSpace type found while generating tensor.");

    auto rng = btas::Range{
        tnsr.const_braket_indices() | transform([this, &ibr](auto const& idx) {
          return idx.space() == ibr->retrieve_space(L"i") ? nocc_ : nvirt_;
        }) |
        ranges::to_vector};

    auto result = Tensor_t{rng};
    using numeric_type = typename Tensor_t::numeric_type;
    result.generate([]() -> numeric_type {
      auto const re = static_cast<double>(std::rand()) / RAND_MAX;
      if constexpr (sequant::meta::is_complex_v<numeric_type>) {
        // genuinely complex data so a missing conjugation is observable
        auto const im = static_cast<double>(std::rand()) / RAND_MAX;
        return numeric_type(re, im);
      } else {
        return static_cast<numeric_type>(re);
      }
    });
    return result;
  }

  /// array ops sizing the occupied and the virtual space as this yield's
  /// tensors
  [[nodiscard]] sequant::BackendArrayOps array_ops() const {
    auto ibr = sequant::get_default_context().index_basis_registry();
    auto const bk = [&ibr](wchar_t const* l) {
      return std::wstring(ibr->retrieve_space(l).base_key());
    };
    return sequant::make_btas_array_ops<Tensor_t>(
        {{bk(L"i"), nocc_}, {bk(L"a"), nvirt_}});
  }

  sequant::ResultPtr operator()(sequant::Tensor const& tnsr) const {
    using namespace sequant;
    std::wstring const label = tensor_to_key(tnsr);
    if (auto&& found = label_to_tnsr_.find(label);
        found != label_to_tnsr_.end()) {
      //      std::wcout << "label = [" << label << "] FOUND in cache.
      //      Returning.."
      //                 << std::endl;
      return found->second;
    }
    auto t = make_rand_tensor(tnsr);
    auto&& success = label_to_tnsr_.emplace(
        label, eval_result<ResultTensorBTAS<Tensor_t>>(std::move(t)));
    SEQUANT_ASSERT(success.second && "couldn't store tensor!");
    //    std::wcout << "label = [" << label << "] NotFound in cache.
    //    Creating.."
    //               << std::endl;
    return success.first->second;
  }

  sequant::ResultPtr operator()(
      sequant::meta::can_evaluate auto const& node) const {
    using namespace sequant;
    if (node->result_type() == sequant::ResultType::Tensor) {
      SEQUANT_ASSERT(node->expr()->template is<sequant::Tensor>());
      return (*this)(node->expr()->template as<sequant::Tensor>());
    }

    using result_t = ResultScalar<double>;

    SEQUANT_ASSERT(node->expr()->template is<sequant::Constant>());
    auto d = node->as_constant().template value<double>();
    return eval_result<result_t>(d);
  }

  ///
  /// \param label eg. t{v,v;o,o}, f{o;v}
  /// \return const ref to Tensor_t type tensor
  /// \note The tensor should be already present in the yielder cache
  ///       otherwise throws assertion error. To avoid that use the other
  ///       overload of operator() that takes sequant::Tensor const&
  sequant::ResultPtr operator()(std::wstring_view label) const {
    auto&& found = label_to_tnsr_.find(std::wstring{label});
    if (found == label_to_tnsr_.end()) {
      SEQUANT_ASSERT(false && "attempted access of non-existent tensor!");
    }
    return found->second;
  }
};

// Like rand_tensor_yield but aux-aware: lays out tensor axes in full
// bra-ket-aux order (const_braketaux_indices) and sizes indices by space,
// including the batching space z. Used to evaluate expressions that carry an
// auxiliary/batching hyperindex (Laplace-MP2 / THC style) end to end.
template <typename Tensor_t>
class aux_rand_tensor_yield {
 private:
  size_t const nocc_, nvirt_, nz_;
  mutable std::map<std::wstring, sequant::ResultPtr> cache_;

  static std::wstring key(sequant::Tensor const& t) {
    // normalize away specific index ordinals within a space so a canonicalized
    // leaf and the original deserialized tensor map to the same entry
    return boost::regex_replace(
        sequant::serialize(t.clone(), {.annot_symm = false}),
        boost::wregex{L"([iaz])[↑↓]?_?\\d+"}, L"$1");
  }

  size_t extent(sequant::Index const& idx) const {
    auto ibr = sequant::get_default_context().index_basis_registry();
    if (idx.space() == ibr->retrieve_space(L"i")) return nocc_;
    if (idx.space() == ibr->retrieve_space(L"a")) return nvirt_;
    if (idx.space() == ibr->retrieve_space(L"z")) return nz_;
    SEQUANT_ASSERT(false && "aux_rand_tensor_yield: unsupported IndexSpace");
    return 0;
  }

 public:
  aux_rand_tensor_yield(size_t nocc, size_t nvirt, size_t nz)
      : nocc_{nocc}, nvirt_{nvirt}, nz_{nz} {}

  sequant::ResultPtr operator()(sequant::Tensor const& tnsr) const {
    using namespace sequant;
    auto const k = key(tnsr);
    if (auto it = cache_.find(k); it != cache_.end()) return it->second;
    auto rng = btas::Range{tnsr.const_braketaux_indices() |
                           ranges::views::transform(
                               [this](auto const& ix) { return extent(ix); }) |
                           ranges::to_vector};
    Tensor_t t{rng};
    t.generate([]() { return static_cast<double>(std::rand()) / RAND_MAX; });
    return cache_
        .emplace(k, eval_result<ResultTensorBTAS<Tensor_t>>(std::move(t)))
        .first->second;
  }

  sequant::ResultPtr operator()(
      sequant::meta::can_evaluate auto const& node) const {
    using namespace sequant;
    if (node->result_type() == ResultType::Tensor)
      return (*this)(node->expr()->template as<Tensor>());
    SEQUANT_ASSERT(node->expr()->template is<Constant>());
    return eval_result<ResultScalar<double>>(
        node->as_constant().template value<double>());
  }
};

using namespace sequant;

template <
    typename Iterable,
    std::enable_if_t<
        std::is_convertible_v<sequant::meta::range_value_t<Iterable>, Index> &&
            !sequant::meta::is_statically_castable_v<
                Iterable const&, std::wstring>  // prefer the ctor taking the
                                                // std::wstring
        ,
        bool> = true>
container::svector<long> tidxs(Iterable const& indices) noexcept {
  return sequant::EvalExprBTAS::index_hash(indices) |
         ranges::to<container::svector<long>>;
}

container::svector<long> tidxs(Tensor const& tnsr) noexcept {
  return sequant::EvalExprBTAS::layout(tnsr);
}

container::svector<long> tidxs(
    ExprPtr expr, std::initializer_list<size_t> tnsr_coords) noexcept {
  auto tnsr_p = expr;
  for (auto i : tnsr_coords) tnsr_p = tnsr_p->at(i);
  SEQUANT_ASSERT(tnsr_p->is<Tensor>());
  return tidxs(tnsr_p->as<Tensor>());
}

auto terse_index = [](std::wstring const& spec) {
  auto formatter = [](boost::wsmatch mo) -> std::wstring {
    return mo[1].str() + mo[2].str() + L"_" + mo[3].str();
  };
  return boost::regex_replace(spec, idx_rgx, formatter);
};

container::svector<long> tidxs(std::wstring const& csv) noexcept {
  using ranges::views::all;
  using ranges::views::split;
  using ranges::views::transform;
  auto const detersed = terse_index(csv);
  return tidxs(detersed | split(L',') |
               transform([](auto&& v) { return ranges::to<std::wstring>(v); }));
}

/// Leaf yielder backed by pre-built arrays, so that a symmetry relation
/// between two spellings of the same tensor (d{a;i} = -conj(d{i;a}) for an
/// anti-Hermitian d) holds exactly in the data. rand_tensor_yield draws the
/// two spellings independently, which no sign convention could then satisfy.
template <typename Tensor_t>
class pinned_tensor_yield {
 private:
  std::map<std::wstring, sequant::ResultPtr> label_to_tnsr_;

 public:
  void put(sequant::Tensor const& tnsr, Tensor_t data) {
    [[maybe_unused]] auto success = label_to_tnsr_.emplace(
        tensor_to_key(tnsr),
        sequant::eval_result<sequant::ResultTensorBTAS<Tensor_t>>(
            std::move(data)));
    SEQUANT_ASSERT(success.second && "couldn't store tensor!");
  }

  sequant::ResultPtr operator()(sequant::Tensor const& tnsr) const {
    auto found = label_to_tnsr_.find(tensor_to_key(tnsr));
    if (found == label_to_tnsr_.end())
      throw sequant::Exception("pinned_tensor_yield: no data for leaf " +
                               sequant::toUtf8(tensor_to_key(tnsr)));
    return found->second;
  }

  sequant::ResultPtr operator()(
      sequant::meta::can_evaluate auto const& node) const {
    using namespace sequant;
    if (node->result_type() == ResultType::Tensor) {
      SEQUANT_ASSERT(node->expr()->template is<Tensor>());
      return (*this)(node->expr()->template as<Tensor>());
    }
    SEQUANT_ASSERT(node->expr()->template is<Constant>());
    using numeric_type = typename Tensor_t::numeric_type;
    return eval_result<ResultScalar<numeric_type>>(
        node->as_constant().template value<numeric_type>());
  }
};

}  // namespace

TEST_CASE("eval_with_btas", "[eval_btas]") {
  using ranges::views::transform;
  using namespace sequant;
  using namespace sequant;

  using BTensorD = btas::Tensor<double>;

  auto norm = [](BTensorD const& tnsr) {
    return std::sqrt(btas::dotc(tnsr, tnsr));
  };

  std::srand(2023);
  const size_t nocc = 2, nvirt = 20;
  auto yield_ = rand_tensor_yield<BTensorD>{nocc, nvirt};
  auto yield = [&yield_](std::wstring_view lbl) -> BTensorD const& {
    return yield_(lbl)->get<BTensorD>();
  };

  auto eval = [&yield_](sequant::ExprPtr const& expr,
                        container::svector<long> const& target_labels) {
    return evaluate(eval_node(expr), target_labels, yield_)->get<BTensorD>();
  };

  auto eval_symm = [&yield_](sequant::ExprPtr const& expr,
                             container::svector<long> const& target_labels) {
    return evaluate_symm(eval_node(expr), target_labels, yield_)
        ->get<BTensorD>();
  };

  auto eval_antisymm = [&yield_](
                           sequant::ExprPtr const& expr,
                           container::svector<long> const& target_labels) {
    return evaluate_antisymm(eval_node(expr), target_labels, yield_)
        ->get<BTensorD>();
  };

  auto eval_biorthogonal_nns_project =
      [&yield_](sequant::ExprPtr const& expr,
                container::svector<long> const& target_labels) {
        auto result = evaluate(eval_node(expr), target_labels, yield_);
        return mbpt::biorthogonal_nns_project(
            result->get<BTensorD>(), eval_node(expr)->as_tensor().bra_rank());
      };

  auto parse_antisymm = [](auto const& xpr) {
    return deserialize<sequant::ExprPtr>(
        xpr, {.def_perm_symm = sequant::Symmetry::Antisymm,
              .def_braket_symm = sequant::Hermiticity::NonHermitian});
  };

  SECTION("Summation") {
    auto expr1 = parse_antisymm(L"t_{a1}^{i1} + f_{i1}^{a1}");
    auto const tidx1 = tidxs(expr1, {0});
    auto eval1 = eval(expr1, tidx1);

    auto man1 = yield(L"t{v;o}");
    man1 += BTensorD{btas::permute(yield(L"f{o;v}"), {1, 0})};

    REQUIRE(norm(eval1) == Catch::Approx(norm(man1)));

    auto expr2 = parse_antisymm(L"2 * t_{a1}^{i1} + 3/2 * f_{i1}^{a1}");
    auto const tidx2 = tidxs(expr2, {0, 0});
    auto eval2 = eval(expr2, tidx2);

    auto man2 = yield(L"t{v;o}");
    btas::scal(2.0, man2);
    auto temp = BTensorD{btas::permute(yield(L"f{o;v}"), {1, 0})};
    btas::scal(1.5, temp);
    man2 += temp;

    REQUIRE(norm(eval2) == Catch::Approx(norm(man2)));
  }

  SECTION("Product") {
    auto expr1 =
        parse_antisymm(L"1/2 * g_{i2,i4}^{a2,a4} * t_{a1,a2}^{ i1, i2}");
    auto const tidx1 = tidxs(L"i1,i4,a1,a4");
    auto eval1 = eval(expr1, tidx1);

    // mnemonics
    // ===
    // i looks like 1
    // a looks like 7

    BTensorD man1;
    auto const& g = yield(L"g{o,o;v,v}");
    auto const& t2 = yield(L"t{v,v;o,o}");
    btas::contract(0.5, g, {12, 14, 72, 74}, t2, {71, 72, 11, 12}, 0.0, man1,
                   {11, 14, 71, 74});
    REQUIRE(norm(eval1) == Catch::Approx(norm(man1)));

    auto expr2 = parse_antisymm(
        L"-1/4 * g_{i3,i4}^{a3,a4} * t_{a1,a3}^{i3,i4} * t_{a2,a4}^{ i1, i2}");
    auto tidx2 = tidxs(L"i1,i2,a1,a2");
    auto eval2 = eval(expr2, tidx2);

    BTensorD man2, temp;
    btas::contract(1.0, g, {13, 14, 73, 74}, t2, {71, 73, 13, 14}, 0.0, temp,
                   {71, 74});
    btas::contract(-0.25, temp, {71, 74}, t2, {72, 74, 11, 12}, 0.0, man2,
                   {11, 12, 71, 72});
    REQUIRE(norm(eval2) == Catch::Approx(norm(man2)));

    // the layout of a head: its indices as written, sorted or not
    const Tensor head =
        deserialize<sequant::ExprPtr>(L"X{i1,a4;a1,i4}")->as<Tensor>();
    REQUIRE(EvalExprBTAS::layout(head) == tidxs(L"i1,a4,a1,i4"));
    const auto node_of_head =
        binarize<EvalExprBTAS>(sequant::ResultExpr(head, expr1));
    const auto in_head =
        evaluate(node_of_head, EvalExprBTAS::layout(head), yield_)
            ->get<BTensorD>();
    const auto expected = eval(expr1, tidxs(L"i1,a4,a1,i4"));
    REQUIRE(in_head.range().extent(0) == nocc);
    REQUIRE(in_head.range().extent(1) == nvirt);
    REQUIRE(in_head.range().extent(2) == nvirt);
    REQUIRE(in_head.range().extent(3) == nocc);
    REQUIRE(std::equal(in_head.begin(), in_head.end(), expected.begin()));
  }

  SECTION("Antisymmetrization of a scalar-wrapped adjointed root") {
    // the root is the scalar-wrap Product of t⁺{i;a,a}: its placeholder is
    // spelled in the denoted orientation while its transform carries the
    // leaf's bra/ket exchange, so the antisymmetrizer must act on the denoted
    // bra rank 1, not on the ket rank of the stored t{a,a;i}
    auto marked =
        eval_antisymm(parse_antisymm(L"2 * t⁺{i1;a1,a2}"), tidxs(L"i1,a1,a2"));
    // over real data the adjoint is the plain bra/ket exchange, so the same
    // value is the antisymmetrized bare tensor laid out the other way round
    auto bare =
        eval_antisymm(parse_antisymm(L"2 * t{a1,a2;i1}"), tidxs(L"a1,a2,i1"));
    auto expected = BTensorD{btas::permute(bare, {2, 0, 1})};
    REQUIRE(expected.range() == marked.range());
    expected -= marked;
    REQUIRE(norm(expected) == Catch::Approx(0).margin(1e-12));
  }

  SECTION("Summation and Product") {
    auto expr1 = parse_antisymm(
        L"-1/4 * g_{i3,i4}^{a3,a4} * t_{a2,a4}^{i1,i2} * t_{a1,a3}^{i3,i4}"
        " + "
        " 1/16 * g_{i3,i4}^{a3,a4} * t_{a1,a2}^{i3,i4} * t_{a3,a4}^{i1,i2}");
    auto tidx1 = tidxs(L"i1,i2,a1,a2");
    auto eval1 = eval(expr1, tidx1);

    auto const& g = yield(L"g{o,o;v,v}");
    auto const& t2 = yield(L"t{v,v;o,o}");
    BTensorD temp1, man1;
    btas::contract(1.0, g, {13, 14, 73, 74}, t2, {71, 73, 13, 14}, 0.0, temp1,
                   {71, 74});
    btas::contract((-1 / 4.0), temp1, {71, 74}, t2, {72, 74, 11, 12}, 0.0, man1,
                   {11, 12, 71, 72});
    temp1.clear();
    btas::contract(1.0, g, {13, 14, 73, 74}, t2, {73, 74, 11, 12}, 0.0, temp1,
                   {11, 12, 13, 14});
    BTensorD temp2;
    btas::contract((1 / 16.0), temp1, {11, 12, 13, 14}, t2, {71, 72, 13, 14},
                   0.0, temp2, {11, 12, 71, 72});
    man1 += temp2;
    temp1.clear();
    temp2.clear();
    REQUIRE(norm(eval1) == Catch::Approx(norm(man1)));
  }

  SECTION("Antisymmetrization") {
    using btas::permute;

    auto expr1 = parse_antisymm(L"g_{i1, i2}^{a1, a2}");
    auto tidx1 = tidxs(L"i_1,i_2,a_1,a_2");
    auto eval1 = eval_antisymm(expr1, tidx1);

    auto const& g = yield(L"g{o,o;v,v}");
    BTensorD man1{g.range()}, temp{g.range()};
    man1.fill(0);
    temp.fill(0);

    man1 += BTensorD{permute(g, {0, 1, 2, 3})};

    temp += BTensorD{permute(g, {1, 0, 2, 3})};
    btas::scal(-1.0, temp);
    man1 += temp;

    temp.fill(0);
    temp += BTensorD{permute(g, {0, 1, 3, 2})};
    btas::scal(-1.0, temp);
    man1 += temp;

    temp.clear();
    man1 += BTensorD{permute(g, {1, 0, 3, 2})};

    btas::scal(0.25, man1);

    REQUIRE(norm(eval1) == Catch::Approx(norm(man1)));

    auto expr2 = parse_antisymm(L"R_{a1,a2}^{i1}");
    auto tidx2 = tidxs(L"a_1,a_2,i_1");
    auto eval2 = eval_antisymm(expr2, tidx2);

    auto const& r = yield(L"R{v,v;o}");
    BTensorD man2{r.range()}, temp2{r.range()};
    man2.fill(0.0);
    temp2.fill(0.0);

    man2 += BTensorD{permute(r, {0, 1, 2})};

    temp2 += BTensorD{permute(r, {1, 0, 2})};
    btas::scal(-1.0, temp2);
    man2 += temp2;
    btas::scal(0.5, man2);
    temp2.clear();

    REQUIRE(norm(eval2) == Catch::Approx(norm(man2)));
  }

  SECTION("Symmetrization") {
    using btas::permute;

    auto expr1 = parse_antisymm(L"g_{i1, i2}^{a1, a2}");
    auto tidx1 = tidxs(L"i_1,i_2,a_1,a_2");
    auto eval1 = eval_symm(expr1, tidx1);

    auto const& g = yield(L"g{o,o;v,v}");

    BTensorD man1{g.range()};
    man1.fill(0);

    man1 += BTensorD{permute(g, {0, 1, 2, 3})};
    man1 += BTensorD{permute(g, {1, 0, 3, 2})};
    btas::scal(0.5, man1);

    REQUIRE(norm(eval1) == Catch::Approx(norm(man1)));
  }

  SECTION("Biorthogonal Cleanup") {
    using btas::permute;
    // low-rank residuals: skip cleanup
    auto expr1 = parse_antisymm(L"R_{a1, a2}^{i1, i2}");
    auto tidx1 = tidxs(L"a_1,a_2,i_1,i_2");
    auto eval1 = eval_biorthogonal_nns_project(expr1, tidx1);
    auto const& r1 =
        yield(L"R{v,v;o,o}");  // Assuming v = virtual, o = occupied

    BTensorD man1{r1.range()};
    man1.fill(0);
    man1 = r1;

    REQUIRE(norm(eval1) == Catch::Approx(norm(man1)));

    BTensorD zero1{r1.range()};
    zero1 = man1 - eval1;
    REQUIRE(norm(zero1) == Catch::Approx(0).margin(
                               100 * std::numeric_limits<double>::epsilon()));

    // high-rank residuals: cleanup applies:
    // result = 5/6 * identity - 1/6 * sum of the other ket permutations
    // (the idempotent NNS projector row)
    auto expr2 = parse_antisymm(L"R_{a1, a2, a3}^{i1, i2, i3}");
    auto tidx2 = tidxs(L"a_1,a_2,a_3,i_1,i_2,i_3");
    auto eval2 = eval_biorthogonal_nns_project(expr2, tidx2);
    auto const& r2 = yield(L"R{v,v,v;o,o,o}");

    BTensorD man2{r2.range()};
    man2.fill(0);
    man2 = r2;
    btas::scal(5.0 / 6.0, man2);

    BTensorD perm_sum{r2.range()};
    perm_sum.fill(0);

    perm_sum += BTensorD{permute(r2, {0, 1, 2, 3, 5, 4})};
    perm_sum += BTensorD{permute(r2, {0, 1, 2, 4, 3, 5})};
    perm_sum += BTensorD{permute(r2, {0, 1, 2, 4, 5, 3})};
    perm_sum += BTensorD{permute(r2, {0, 1, 2, 5, 3, 4})};
    perm_sum += BTensorD{permute(r2, {0, 1, 2, 5, 4, 3})};

    btas::scal(1.0 / 6.0, perm_sum);
    man2 -= perm_sum;
    REQUIRE(norm(eval2) == Catch::Approx(norm(man2)));

    BTensorD zero2{r2.range()};
    zero2 = man2 - eval2;
    REQUIRE(norm(zero2) == Catch::Approx(0).margin(
                               100 * std::numeric_limits<double>::epsilon()));
  }

  SECTION("Others") {
    auto expr1 = parse_antisymm(
        L"-1/4 * g_{i3,i4}^{a3,a4} * t_{a2,a4}^{i1,i2} * t_{a1,a3}^{i3,i4}"
        " + "
        " 1/16 * g_{i3,i4}^{a3,a4} * t_{a1,a2}^{i3,i4} * t_{a3,a4}^{i1,i2}");

    auto tidx1 = tidxs(L"i1,i2,a1,a2");

    auto const eval1 =
        evaluate(eval_node(expr1), tidx1, yield_)->get<BTensorD>();

    auto nodes1 = *expr1 | ranges::views::transform([](auto&& x) {
      return eval_node(x);
    }) | ranges::to_vector;

    auto const eval2 = evaluate(nodes1, tidx1, yield_)->get<BTensorD>();

    REQUIRE(norm(eval1) == Catch::Approx(norm(eval2)));

    BTensorD zero2{eval2.range()};
    zero2 = eval1 - eval2;
    REQUIRE(norm(zero2) == Catch::Approx(0).margin(
                               100 * std::numeric_limits<double>::epsilon()));
  }
}

// A Sum node marked accumulate_in_place()
// (binarize()'s mark on the left-accumulator chain of a folded
// N-ary Sum) must evaluate via Result::add_inplace() into the left operand's
// own buffer rather than the allocating Result::sum() -- EXCEPT when its left
// child is a leaf: a leaf's ResultPtr comes straight out of the caller's
// leaf_evaluator (rand_tensor_yield here memoizes by label, standing in for a
// production evaluator that reuses/caches AO integrals or amplitudes across
// calls), so this engine cannot know whether mutating it would corrupt some
// OTHER, unrelated read. This was found empirically: an earlier version of
// this fix (no leaf exclusion) newly broke the pre-existing "eval_with_btas /
// Summation" test, which reads a leaf back out of the SAME yield_ after
// evaluating a marked Sum that used it as the chain seed -- the leaf came
// back already mutated. So for the chain (((t1+t2)+t3)+t4), all 3 Sum nodes
// are STILL marked (a static property, unaffected), but only the two
// OUTER ones (whose left child is itself a Sum result, never a leaf) actually
// evaluate in place; the innermost (t1+t2), whose left child t1 is a leaf,
// falls back to the allocating sum() -- one bounded extra allocation for the
// whole chain, not per term.
//
// Verified two ways: (1) the eval trace's per-op mode tally (a real counter,
// via Logger::instance().eval.stream when eval.level > 0) confirms exactly
// which 2 of the 3 marked Sum nodes actually ran the in-place path
// (SumInplace) versus the allocating one (Sum) -- this observes the executed
// branch directly, so it does not depend on inferring anything from pointer
// values. Additionally, the leaf-exclusion safety fix itself is directly
// exercised: every leaf's buffer is byte-identical before and after the
// marked evaluation (nothing was corrupted), and the marked result's pointer
// aliases none of the 4 leaves (no accidental leaf mutation slipped through).
// (2) Numeric equality against an unmarked reference (the SAME chain with
// every mark forced off, reproducing the always-allocate path).
TEST_CASE("eval_sum_accumulate_in_place_btas", "[eval_btas]") {
  using namespace sequant;
  using BTensorD = btas::Tensor<double>;

  auto norm = [](BTensorD const& tnsr) {
    return std::sqrt(btas::dotc(tnsr, tnsr));
  };

  // Counts non-overlapping occurrences of `needle` in `haystack` -- used to
  // tally "| Sum |" vs "| SumInplace |" trace lines. The two are
  // distinguished unambiguously: "| SumInplace |" never matches "| Sum |"
  // (the character right after "Sum" differs, 'I' vs ' '), so no collision.
  auto count_substr = [](std::string const& haystack,
                         std::string const& needle) {
    std::size_t n = 0, pos = 0;
    while ((pos = haystack.find(needle, pos)) != std::string::npos) {
      ++n;
      pos += needle.size();
    }
    return n;
  };

  std::srand(2024);
  const size_t nocc = 2, nvirt = 3;
  auto yield_ = rand_tensor_yield<BTensorD>{nocc, nvirt};

  auto sum = deserialize(L"t1{i1;a1} + t2{i1;a1} + t3{i1;a1} + t4{i1;a1}");
  REQUIRE(sum->is<Sum>());
  auto const& summands = sum->as<Sum>().summands();
  REQUIRE(summands.size() == 4);

  // Pre-populate (and capture) every leaf's buffer BEFORE either tree is
  // evaluated, so both evaluations below see the SAME leaf inputs and each
  // leaf's pristine value is known ahead of time for the safety check below.
  container::svector<ResultPtr> leaves;
  container::svector<BTensorD> leaves_pristine;
  for (auto const& s : summands) {
    leaves.push_back(yield_(s->as<Tensor>()));
    leaves_pristine.push_back(leaves.back()->get<BTensorD>());
  }

  auto marked = eval_node(sum);
  auto unmarked = eval_node(sum);

  // Sanity on the marking itself: the whole 3-Sum chain is marked.
  std::size_t total_sum = 0, inplace = 0;
  marked.visit([&](auto const& n) {
    if (!n->is_sum()) return;
    ++total_sum;
    if (n->accumulate_in_place()) ++inplace;
  });
  REQUIRE(total_sum == 3);
  REQUIRE(inplace == 3);

  // Force the SAME chain unmarked, reproducing the always-allocate
  // sum() path, to serve as the reference. The chain is left-leaning
  // (fold_left_to_node): unmarked = ((t1+t2)+t3)+t4, so the 3 Sum nodes are
  // unmarked, unmarked.left(), and unmarked.left().left().
  unmarked->set_accumulate_in_place(false);
  unmarked.left()->set_accumulate_in_place(false);
  unmarked.left().left()->set_accumulate_in_place(false);
  REQUIRE_FALSE(unmarked->accumulate_in_place());
  REQUIRE_FALSE(unmarked.left()->accumulate_in_place());
  REQUIRE_FALSE(unmarked.left().left()->accumulate_in_place());

  auto& logger = Logger::instance();
  auto const prev_level = logger.eval.level;
  auto* const prev_stream = logger.eval.stream;

  // Evaluate the unmarked reference FIRST: sum() never mutates its operands,
  // so this leaves every leaf's buffer untouched for the marked run below.
  std::ostringstream trace_unmarked;
  logger.eval.level = 1;
  logger.eval.stream = &trace_unmarked;
  ResultPtr const result_unmarked = evaluate<Trace::On>(unmarked, yield_);
  logger.eval.level = prev_level;
  logger.eval.stream = prev_stream;

  REQUIRE(count_substr(trace_unmarked.str(), "| Sum |") == 3);
  REQUIRE(count_substr(trace_unmarked.str(), "| SumInplace |") == 0);

  // Now the marked run: 2 of the 3 marked Sum nodes (the two whose left
  // child is itself a Sum result, never a leaf) accumulate in place; the
  // innermost (t1+t2), leaf-seeded, falls back to the allocating sum().
  std::ostringstream trace_marked;
  logger.eval.level = 1;
  logger.eval.stream = &trace_marked;
  ResultPtr const result_marked = evaluate<Trace::On>(marked, yield_);
  logger.eval.level = prev_level;
  logger.eval.stream = prev_stream;

  REQUIRE(count_substr(trace_marked.str(), "| SumInplace |") == 2);
  REQUIRE(count_substr(trace_marked.str(), "| Sum |") == 1);

  // (1a) Safety: no leaf was mutated as a side effect -- every leaf's buffer
  // is still byte-identical to its pristine value, and the marked result
  // does not alias any of them.
  for (std::size_t i = 0; i < leaves.size(); ++i) {
    BTensorD const diff = leaves[i]->get<BTensorD>() - leaves_pristine[i];
    REQUIRE(norm(diff) == Catch::Approx(0).margin(
                              100 * std::numeric_limits<double>::epsilon()));
    REQUIRE(result_marked.get() != leaves[i].get());
  }
  REQUIRE(result_marked.get() != result_unmarked.get());

  // (2) Numeric correctness: marked (in-place) equals unmarked (allocating).
  BTensorD zero =
      result_marked->get<BTensorD>() - result_unmarked->get<BTensorD>();
  REQUIRE(norm(zero) == Catch::Approx(0).margin(
                            100 * std::numeric_limits<double>::epsilon()));
}

TEST_CASE("eval_sum_in_place_shared_operand_btas", "[eval_btas]") {
  using namespace sequant;
  using BTensorD = btas::Tensor<double>;

  std::srand(2026);
  const size_t nocc = 3, nvirt = 4;
  auto yield_ = rand_tensor_yield<BTensorD>{nocc, nvirt};
  auto tensor = [](std::wstring const& label,
                   std::initializer_list<std::wstring> b,
                   std::initializer_list<std::wstring> k) {
    return ex<Tensor>(label, bra(b), ket(k),
                      TensorSymmetries{.perm = Symmetry::Nonsymm});
  };
  // the ordered executor answers the question of who holds an operand from
  // its cell table, and passes these cases as it is: they pin that
  BatchPolicy ordered;
  ordered.scheduler = BatchScheduler::ordered;

  SECTION("a pending operand of a product") {
    // p + q is one value, read as a factor and then, for the last time, as
    // what the chain p + q + g accumulates into
    auto pq = [&](std::wstring const& a, std::wstring const& i) {
      return tensor(L"p", {a}, {i}) + tensor(L"q", {a}, {i});
    };
    auto const node = eval_node(ex<Product>(
        ExprPtrList{pq(L"a_2", L"i_5"),
                    pq(L"a_1", L"i_3") + tensor(L"g", {L"a_1"}, {L"i_3"}),
                    tensor(L"W", {L"i_3", L"i_5"}, {L"a_1", L"a_2"})},
        Product::Flatten::No));
    std::vector const nodes{node};
    auto const alone = evaluate(node, yield_)->get<double>();
    auto cache = cache_manager(nodes);
    CHECK(evaluate(node, yield_, cache)->get<double>() ==
          Catch::Approx(alone).margin(1e-10));
    auto ordered_cache = cache_manager(nodes);
    CHECK(evaluate_each(nodes, ordered, yield_, ordered_cache)[0]
              ->get<double>() == Catch::Approx(alone).margin(1e-10));
  }

  SECTION("a result the caller holds") {
    // f t is the first root and what the second accumulates g into
    auto const ft =
        tensor(L"f", {L"a_1"}, {L"a_2"}) * tensor(L"t", {L"a_2"}, {L"i_1"});
    std::vector const nodes{eval_node(ft),
                            eval_node(ft + tensor(L"g", {L"a_1"}, {L"i_1"}))};
    REQUIRE(nodes[1].left()->hash_value() == nodes[0]->hash_value());
    std::array const alone{evaluate(nodes[0], yield_)->get<BTensorD>(),
                           evaluate(nodes[1], yield_)->get<BTensorD>()};
    auto differs = [](BTensorD const& a, BTensorD const& b) {
      BTensorD const d = a - b;
      return std::sqrt(btas::dotc(d, d)) > 1e-10;
    };
    REQUIRE(differs(alone[0], alone[1]));

    auto cache = cache_manager(nodes);
    std::array const cached{evaluate(nodes[0], yield_, cache),
                            evaluate(nodes[1], yield_, cache)};
    auto ordered_cache = cache_manager(nodes);
    auto const scheduled = evaluate_each(nodes, ordered, yield_, ordered_cache);
    for (std::size_t k : {0, 1}) {
      CAPTURE(k);
      CHECK_FALSE(differs(cached[k]->get<BTensorD>(), alone[k]));
      CHECK_FALSE(differs(scheduled[k]->get<BTensorD>(), alone[k]));
    }
  }

  SECTION("the first root of a summed forest") {
    using annot_t = EvalExprBTAS::annot_t;
    auto const Z = tensor(L"Z", {L"i_1"}, {L"a_1"});
    auto const g = tensor(L"g", {L"a_1"}, {L"i_1"});
    auto const ft =
        tensor(L"f", {L"a_1"}, {L"a_2"}) * tensor(L"t", {L"a_2"}, {L"i_1"});
    auto forests = [&](auto const& nodes) {
      auto cache = cache_manager(nodes);
      auto ordered_cache = cache_manager(nodes);
      return std::array{
          evaluate(nodes, annot_t{}, yield_, cache),
          evaluate(nodes, ordered, annot_t{}, yield_, ordered_cache)};
    };

    // E0 + E1 + E0: the value of E0 is cached for its second use
    std::vector const scalars{eval_node(ft * Z), eval_node(g * Z),
                              eval_node(ft * Z)};
    auto const sum = 2 * evaluate(scalars[0], yield_)->get<double>() +
                     evaluate(scalars[1], yield_)->get<double>();
    for (auto const& r : forests(scalars))
      CHECK(r->get<double>() == Catch::Approx(sum).margin(1e-10));

    // a first root that is a leaf belongs to the leaf evaluator
    auto const leaf = yield_(g->as<Tensor>());
    BTensorD const pristine = leaf->get<BTensorD>();
    std::vector const tensors{eval_node(g), eval_node(g), eval_node(g)};
    auto cache = cache_manager(tensors);
    auto const r = evaluate(tensors, annot_t{}, yield_, cache);
    BTensorD const d = leaf->get<BTensorD>() - pristine;
    CHECK(std::sqrt(btas::dotc(d, d)) < 1e-10);
    BTensorD const e = r->get<BTensorD>() - pristine - pristine - pristine;
    CHECK(std::sqrt(btas::dotc(e, e)) < 1e-10);
  }
}

TEST_CASE("eval_adjoint_complex_btas", "[eval_btas]") {
  using namespace sequant;
  using BTensorC = btas::Tensor<std::complex<double>>;

  std::srand(2023);
  const size_t nocc = 2, nvirt = 5;
  auto yield_ = rand_tensor_yield<BTensorC>{nocc, nvirt};

  // A non-Hermitian tensor's adjoint() swaps bra/ket and sets the adjointed
  // state (spelled with a trailing '⁺'); binarize lowers that to a leaf whose
  // CanonTransform conjugate-transposes the operand on retrieval. With
  // genuinely complex data the conjugation is observable (a missing conj
  // would leave imaginary parts unflipped; a pure transpose would still pass
  // a norm-only check).
  Tensor t(L"t", bra{L"a_1"}, ket{L"i_1"}, Symmetry::Nonsymm,
           BraKetSymmetry::Nonsymm, ColumnSymmetry::Nonsymm);
  Tensor t_adj = t;
  REQUIRE(t_adj.adjoint() == 1);
  REQUIRE(t_adj.label() == L"t");
  REQUIRE(t_adj.adjointed());

  auto node = eval_node(ex<Tensor>(t_adj));
  REQUIRE(node.leaf());
  REQUIRE(node->canon_transform().conj);
  REQUIRE(node->canon_transform().braket_swap);

  // the provider is asked for the bare array 't{a_1;i_1}': shape
  // [nvirt, nocc], indexed (a, i)
  auto const& src = yield_(node->as_tensor())->get<BTensorC>();
  REQUIRE_FALSE(node->as_tensor().adjointed());
  REQUIRE(src.extent(0) == nvirt);
  REQUIRE(src.extent(1) == nocc);

  // the transform is applied on retrieval and permutes nothing
  // (apply_canon_transform passes the node's own annot twice), so the served
  // buffer's modes keep their own labels: the requested layout is the stored
  // array's and the value is elementwise conj(src)
  auto const adj = evaluate(node, tidxs(L"a_1,i_1"), yield_)->get<BTensorC>();
  REQUIRE(adj.extent(0) == nvirt);
  REQUIRE(adj.extent(1) == nocc);

  for (size_t a = 0; a < nvirt; ++a)
    for (size_t i = 0; i < nocc; ++i) {
      auto const expected = std::conj(src(a, i));
      auto const got = adj(a, i);
      CHECK(got.real() == Catch::Approx(expected.real()).margin(1e-12));
      CHECK(got.imag() == Catch::Approx(expected.imag()).margin(1e-12));
    }
}

// A real-field odd-parity Hermitian tensor is antisymmetric under the whole
// bra<->ket exchange, p{a;i} = -p{i;a}. At the eval boundary a flat leaf keeps
// such a signed orientation as written: the leaf canonicalizer does not trade
// a bra<->ket exchange for a sign (fold_signed_braket is false), so the
// provider is asked for the spelling as written and the leaf's transform
// carries no phase. The two orientations are therefore distinct leaves, each
// with phase +1, and a sum that uses both evaluates to the denoted value, with
// and without a cache. (The orientations differ in space because the pinned
// yielder keys leaves by label and slot spaces only.)
TEST_CASE("eval_signed_leaf_phase_btas", "[eval_btas]") {
  using namespace sequant;
  using BTensorD = btas::Tensor<double>;

  // an Index whose space carries a real field (the default field is Complex)
  auto ridx = [](std::wstring_view label) {
    Index i(label);
    IndexSpace sp = i.space();
    sp.field(Field::Real);
    return Index(label, sp);
  };
  auto p = [&ridx](std::wstring_view b, std::wstring_view k) {
    return ex<Tensor>(
        L"p", bra{ridx(b)}, ket{ridx(k)},
        TensorSymmetries{.hermiticity = Hermiticity::Hermitian,
                         .conjugation_parity = ConjugationParity::Odd});
  };
  auto t = [&ridx](std::wstring_view lbl, std::wstring_view b,
                   std::wstring_view k) {
    return ex<Tensor>(lbl, bra{ridx(b)}, ket{ridx(k)});
  };
  REQUIRE(p(L"i_1", L"a_1")->as<Tensor>().braket_symmetry() ==
          BraKetSymmetry::Antisymm);

  const std::size_t nocc = 3, nvirt = 4;
  std::srand(2025);
  auto rnd = []() { return static_cast<double>(std::rand()) / RAND_MAX - 0.5; };
  // the swapped spelling reads the same array with the slots exchanged, at
  // the sign the trait asserts: p{a_1;i_1}(a, i) = -p{i_1;a_1}(i, a)
  BTensorD P{btas::Range{nocc, nvirt}};
  P.generate(rnd);
  BTensorD Pswapped{btas::Range{nvirt, nocc}};
  for (std::size_t i = 0; i < nocc; ++i)
    for (std::size_t a = 0; a < nvirt; ++a) Pswapped(a, i) = -P(i, a);
  BTensorD U{btas::Range{nvirt, nocc}};
  U.generate(rnd);
  BTensorD V{btas::Range{nvirt, nocc}};
  V.generate(rnd);

  pinned_tensor_yield<BTensorD> yield;
  yield.put(p(L"i_1", L"a_1")->as<Tensor>(), P);
  yield.put(p(L"a_1", L"i_1")->as<Tensor>(), Pswapped);
  yield.put(t(L"u", L"a_1", L"i_3")->as<Tensor>(), U);
  yield.put(t(L"v", L"a_1", L"i_3")->as<Tensor>(), V);

  // r{i_1;i_3} = p{i_1;a_1} u{a_1;i_3} + p{a_1;i_1} v{a_1;i_3}
  auto e = p(L"i_1", L"a_1") * t(L"u", L"a_1", L"i_3") +
           p(L"a_1", L"i_1") * t(L"v", L"a_1", L"i_3");
  auto node = eval_node(e);

  // the two p leaves keep their spellings: distinct hashes, no phase
  using NodeT = decltype(node);
  container::svector<NodeT const*> p_leaves;
  auto collect = [&p_leaves](auto& self, NodeT const& nd) -> void {
    if (nd.leaf()) {
      if (nd->is_tensor() && nd->as_tensor().label() == L"p")
        p_leaves.push_back(&nd);
      return;
    }
    self(self, nd.left());
    self(self, nd.right());
  };
  collect(collect, node);
  REQUIRE(p_leaves.size() == 2);
  REQUIRE((*p_leaves[0])->hash_value() != (*p_leaves[1])->hash_value());
  REQUIRE((*p_leaves[0])->canon_phase() == 1);
  REQUIRE((*p_leaves[1])->canon_phase() == 1);
  REQUIRE((*p_leaves[0])->as_tensor().bra()[0].label() == L"i_1");
  REQUIRE((*p_leaves[1])->as_tensor().bra()[0].label() == L"a_1");
  REQUIRE(node->canon_phase() == 1);

  BTensorD ref{btas::Range{nocc, nocc}};
  ref.fill(0.0);
  for (std::size_t i1 = 0; i1 < nocc; ++i1)
    for (std::size_t i3 = 0; i3 < nocc; ++i3)
      for (std::size_t a = 0; a < nvirt; ++a)
        ref(i1, i3) += P(i1, a) * U(a, i3) + Pswapped(a, i1) * V(a, i3);

  // the root is evaluated in its own canonical layout
  auto const& root_ix = node->canon_indices();
  REQUIRE(root_ix.size() == 2);
  const bool i1_first = root_ix[0].label() == L"i_1";
  auto check = [&](BTensorD const& got) {
    for (std::size_t i1 = 0; i1 < nocc; ++i1)
      for (std::size_t i3 = 0; i3 < nocc; ++i3) {
        const double g = i1_first ? got(i1, i3) : got(i3, i1);
        CHECK(g == Catch::Approx(ref(i1, i3)).margin(1e-12));
      }
  };

  SECTION("without a cache") {
    check(evaluate(node, node->annot(), yield)->get<BTensorD>());
  }

  SECTION("through a shared cache") {
    auto cache =
        cache_manager(std::array{node}, [](auto const&) { return false; });
    check(evaluate(node, node->annot(), yield, cache)->get<BTensorD>());
  }
}

// A flat leaf whose written slot order is not the block-canonical one is
// stored under the canonical spelling and carries the canonicalization's sign
// in its CanonTransform. That sign reaches the value: a leaf's transform is
// applied once on the way out of the retrieval, so the engine hands up the
// written spelling's value, phase and all, and the two spellings share one
// provider array and one cache slot while denoting values that differ by the
// sign. (t{a_1,i_3;i_1,i_2} is Antisymm with symmetric columns, so sorting its
// bra costs one transposition.)
TEST_CASE("eval_leaf_phase_reaches_the_value_btas", "[eval_btas]") {
  using namespace sequant;
  using BTensorD = btas::Tensor<double>;

  const std::size_t nocc = 2, nvirt = 3;
  std::srand(7);
  auto rnd = [](std::vector<std::size_t> const& extents) {
    BTensorD r{btas::Range{extents}};
    r.generate(
        []() { return static_cast<double>(std::rand()) / RAND_MAX - 0.5; });
    return r;
  };
  auto isr = get_default_context().index_basis_registry();
  auto extents_of = [&isr, nocc, nvirt](Tensor const& tn) {
    std::vector<std::size_t> e;
    for (auto const& ix : tn.const_braket_indices())
      e.push_back(ix.space() == isr->retrieve_space(L"i") ? nocc : nvirt);
    return e;
  };

  auto t = [](std::wstring_view b0, std::wstring_view b1) {
    return ex<Tensor>(L"t", bra{Index{b0}, Index{b1}},
                      ket{Index{L"i_1"}, Index{L"i_2"}}, Symmetry::Antisymm,
                      BraKetSymmetry::Nonsymm, ColumnSymmetry::Symm);
  };
  auto t_as_written = t(L"a_1", L"i_3");
  auto t_canon = t(L"i_3", L"a_1");
  auto v = ex<Tensor>(L"v", bra{L"i_1", L"i_2"}, ket{L"a_1", L"i_3"});
  auto u = ex<Tensor>(L"u", bra{L"i_1", L"i_2"}, ket{L"i_3", L"a_1"});

  auto leaf = eval_node(t_as_written);
  auto leaf_canon = eval_node(t_canon);
  REQUIRE(leaf.leaf());
  // one slot, two phases: the stored spelling is the canonical one
  REQUIRE(leaf->hash_value() == leaf_canon->hash_value());
  REQUIRE(leaf->canon_phase() == -1);
  REQUIRE(leaf_canon->canon_phase() == 1);
  REQUIRE(leaf->as_tensor().bra()[0].label() == L"i_3");
  REQUIRE(leaf->as_tensor().bra()[1].label() == L"a_1");
  REQUIRE(leaf->as_tensor().ket()[0].label() == L"i_1");
  REQUIRE(leaf->as_tensor().ket()[1].label() == L"i_2");
  REQUIRE(leaf->annot() == leaf_canon->annot());

  // T is the provider's array for the stored spelling t{i_3,a_1;i_1,i_2},
  // laid out (i_3, a_1, i_1, i_2)
  BTensorD T = rnd(extents_of(leaf->as_tensor()));
  BTensorD V = rnd({nocc, nocc, nvirt, nocc});  // v{i_1,i_2;a_1,i_3}
  BTensorD U = rnd({nocc, nocc, nocc, nvirt});  // u{i_1,i_2;i_3,a_1}
  pinned_tensor_yield<BTensorD> yield;
  yield.put(leaf->as_tensor(), T);
  yield.put(v->as<Tensor>(), V);
  yield.put(u->as<Tensor>(), U);

  auto scalar_of = [](ResultPtr const& res) {
    REQUIRE(res->is<ResultScalar<double>>());
    return res->as<ResultScalar<double>>().value();
  };
  // each network is checked with no cache and then twice through one shared
  // CacheManager, so that the second read of a slot both spellings share
  // would surface a conversion applied the wrong number of times
  auto check_scalar = [&scalar_of](auto const& node, auto const& leaf_yield,
                                   double ref) {
    auto check = [&scalar_of, ref](ResultPtr const& res) {
      CHECK(scalar_of(res) == Catch::Approx(ref).margin(1e-12));
    };
    check(evaluate(node, node->annot(), leaf_yield));
    auto cache =
        cache_manager(std::array{node}, [](auto const&) { return false; });
    check(evaluate(node, node->annot(), leaf_yield, cache));
    check(evaluate(node, node->annot(), leaf_yield, cache));
  };

  SECTION("the leaf alone is the stored array times its phase") {
    auto const got = evaluate(leaf, leaf->annot(), yield)->get<BTensorD>();
    REQUIRE(got.range() == T.range());
    for (std::size_t k = 0; k < nocc; ++k)
      for (std::size_t a = 0; a < nvirt; ++a)
        for (std::size_t i = 0; i < nocc; ++i)
          for (std::size_t j = 0; j < nocc; ++j)
            CHECK(got(k, a, i, j) ==
                  Catch::Approx(-T(k, a, i, j)).margin(1e-12));
  }

  // Σ over all four slots; the as-written spelling contributes -T
  double ref_v = 0., ref_u = 0.;
  for (std::size_t k = 0; k < nocc; ++k)
    for (std::size_t a = 0; a < nvirt; ++a)
      for (std::size_t i = 0; i < nocc; ++i)
        for (std::size_t j = 0; j < nocc; ++j) {
          ref_v += -T(k, a, i, j) * V(i, j, a, k);
          ref_u += T(k, a, i, j) * U(i, j, k, a);
        }

  SECTION("a closed product carries the leaf's phase") {
    auto node = eval_node(t_as_written * v);
    REQUIRE(node->is_scalar());
    check_scalar(node, yield, ref_v);
  }

  SECTION("both spellings in one sum, one leaf slot, two phases") {
    auto node = eval_node(t_as_written * v + t_canon * u);
    REQUIRE(node->is_scalar());
    REQUIRE(node.left().left()->hash_value() ==
            node.right().left()->hash_value());
    check_scalar(node, yield, ref_v + ref_u);
  }
}

// A product whose last combination is scalar-valued (scalar * scalar) has
// opaque children: nothing is flattened, so each child hands up the value it
// denotes, and the node's transform must carry what the slot hash leaves out
// of its children -- their phases and the conjugation a hoisted prefix
// strips. Two spellings that share the slot are read through one cache, so
// the second read surfaces a transform the node failed to record.
TEST_CASE("eval_scalar_product_node_carries_its_children_transform_btas",
          "[eval_btas]") {
  using namespace sequant;
  using C = std::complex<double>;

  SECTION("a uniformly conjugated scalar pair hoists onto the bare slot") {
    auto x = ex<Variable>(L"x"), y = ex<Variable>(L"y");
    auto xs = x->clone(), ys = y->clone();
    xs->as<Variable>().conjugate();
    ys->as<Variable>().conjugate();
    auto n_conj = eval_node(xs * ys);
    auto n_bare = eval_node(x * y);
    REQUIRE(n_conj->is_scalar());
    REQUIRE(n_conj->hash_value() == n_bare->hash_value());
    REQUIRE(n_conj->canon_transform() == CanonTransform{.conj = true});
    REQUIRE(n_bare->canon_transform().trivial());

    auto yield = [](auto const& n) -> ResultPtr {
      REQUIRE(n->is_variable());
      return eval_result<ResultScalar<C>>(
          n->as_variable().label() == L"x" ? C(1, 2) : C(3, -1));
    };
    auto scalar_of = [](ResultPtr const& res) {
      REQUIRE(res->is<ResultScalar<C>>());
      return res->as<ResultScalar<C>>().value();
    };
    auto close_to = [](C got, C ref) {
      CHECK(got.real() == Catch::Approx(ref.real()).margin(1e-12));
      CHECK(got.imag() == Catch::Approx(ref.imag()).margin(1e-12));
    };
    C const xy = C(1, 2) * C(3, -1);
    auto cache = cache_manager(std::array{n_conj, n_bare});
    close_to(scalar_of(evaluate(n_conj, n_conj->annot(), yield, cache)),
             std::conj(xy));
    // the bare spelling reads the slot the conjugated one filled
    close_to(scalar_of(evaluate(n_bare, n_bare->annot(), yield, cache)), xy);
    close_to(scalar_of(evaluate(n_bare, n_bare->annot(), yield)), xy);
  }

  SECTION("a scalar-valued product child's phase reaches the node") {
    using BTensorD = btas::Tensor<double>;
    const std::size_t nocc = 2, nvirt = 3;
    std::srand(13);
    auto rnd = [](std::vector<std::size_t> const& extents) {
      BTensorD r{btas::Range{extents}};
      r.generate(
          []() { return static_cast<double>(std::rand()) / RAND_MAX - 0.5; });
      return r;
    };
    auto t = [](std::wstring_view b0, std::wstring_view b1) {
      return ex<Tensor>(L"t", bra{Index{b0}, Index{b1}},
                        ket{Index{L"i_1"}, Index{L"i_2"}}, Symmetry::Antisymm,
                        BraKetSymmetry::Nonsymm, ColumnSymmetry::Symm);
    };
    auto v = ex<Tensor>(L"v", bra{L"i_1", L"i_2"}, ket{L"a_1", L"i_3"});
    auto y = ex<Variable>(L"y");
    // (t v) y, with t in the two slot orders the antisymmetry relates
    auto p_w = eval_node(ex<Product>(ExprPtrList{t(L"a_1", L"i_3"), v, y},
                                     Product::Flatten::No));
    auto p_c = eval_node(ex<Product>(ExprPtrList{t(L"i_3", L"a_1"), v, y},
                                     Product::Flatten::No));
    REQUIRE(p_w->is_scalar());
    REQUIRE(p_w.left()->is_scalar());
    // the inner products share a slot with opposite phases ...
    REQUIRE(p_w.left()->hash_value() == p_c.left()->hash_value());
    REQUIRE(p_w.left()->canon_phase() == -1);
    REQUIRE(p_c.left()->canon_phase() == 1);
    // ... and so do the outer nodes, whose transform carries that phase
    REQUIRE(p_w->hash_value() == p_c->hash_value());
    REQUIRE(p_w->canon_phase() == -1);
    REQUIRE(p_c->canon_phase() == 1);

    // T is the provider's array for the stored spelling t{i_3,a_1;i_1,i_2}
    BTensorD T = rnd({nocc, nvirt, nocc, nocc});
    BTensorD V = rnd({nocc, nocc, nvirt, nocc});  // v{i_1,i_2;a_1,i_3}
    pinned_tensor_yield<BTensorD> tensors;
    tensors.put(p_c.left().left()->as_tensor(), T);
    tensors.put(v->as<Tensor>(), V);
    auto yield = [&tensors](auto const& n) -> ResultPtr {
      if (n->is_variable()) return eval_result<ResultScalar<double>>(2.0);
      return tensors(n);
    };
    double ref_c = 0.;
    for (std::size_t k = 0; k < nocc; ++k)
      for (std::size_t a = 0; a < nvirt; ++a)
        for (std::size_t i = 0; i < nocc; ++i)
          for (std::size_t j = 0; j < nocc; ++j)
            ref_c += T(k, a, i, j) * V(i, j, a, k);
    ref_c *= 2.0;
    auto scalar_of = [](ResultPtr const& res) {
      REQUIRE(res->is<ResultScalar<double>>());
      return res->as<ResultScalar<double>>().value();
    };
    auto cache = cache_manager(std::array{p_w, p_c});
    CHECK(scalar_of(evaluate(p_w, p_w->annot(), yield, cache)) ==
          Catch::Approx(-ref_c).margin(1e-12));
    // the canonical spelling reads the slot the as-written one filled
    CHECK(scalar_of(evaluate(p_c, p_c->annot(), yield, cache)) ==
          Catch::Approx(ref_c).margin(1e-12));
    CHECK(scalar_of(evaluate(p_c, p_c->annot(), yield)) ==
          Catch::Approx(ref_c).margin(1e-12));
  }
}

// A scalar-valued factor is opaque to the network an enclosing product
// canonicalizes: it contributes no spelling, so that network's
// canonicalization phase knows nothing of it. A closed sum of antisymmetric
// contractions, written in the two orientations its antisymmetry relates, is
// two values that differ by a sign: a Sum has phase 1 and its hash tells the
// signs of its summands apart, so the two sums, and the two products they
// lead, are two slots.
TEST_CASE("eval_scalar_sum_factor_phase_reaches_the_product_btas",
          "[eval_btas]") {
  using namespace sequant;
  using BTensorD = btas::Tensor<double>;
  const std::size_t nocc = 2, nvirt = 3;

  auto t = [](std::wstring_view b0, std::wstring_view b1, std::wstring_view k0,
              std::wstring_view k1) {
    return ex<Tensor>(L"t", bra{Index{b0}, Index{b1}},
                      ket{Index{k0}, Index{k1}}, Symmetry::Antisymm,
                      BraKetSymmetry::Nonsymm, ColumnSymmetry::Symm);
  };
  auto const v = ex<Tensor>(L"v", bra{L"i_1", L"i_2"}, ket{L"a_1", L"i_3"});
  auto const w = ex<Tensor>(L"w", bra{L"i_4", L"i_5"}, ket{L"a_2", L"i_6"});
  auto const A = ex<Tensor>(L"A", bra{L"i_7"}, ket{L"a_3"});
  auto const B = ex<Tensor>(L"B", bra{L"a_3"}, ket{L"i_8"});
  auto closed = [](ExprPtr const& l, ExprPtr const& r) {
    return ex<Product>(ExprPtrList{l, r}, Product::Flatten::No);
  };
  // the summands as written carry the antisymmetric reorder's sign; the same
  // sum spelled in slot order carries none
  auto sum = [&](bool as_written) {
    return ex<Sum>(
        ExprPtrList{closed(as_written ? t(L"a_1", L"i_3", L"i_1", L"i_2")
                                      : t(L"i_3", L"a_1", L"i_1", L"i_2"),
                           v),
                    closed(as_written ? t(L"a_2", L"i_6", L"i_4", L"i_5")
                                      : t(L"i_6", L"a_2", L"i_4", L"i_5"),
                           w)});
  };
  auto const p_w = eval_node(
      ex<Product>(ExprPtrList{sum(true), A, B}, Product::Flatten::No));
  auto const p_c = eval_node(
      ex<Product>(ExprPtrList{sum(false), A, B}, Product::Flatten::No));

  // the summands of the two scalar sums are one value each, of opposite
  // phases, so the sums are not one value ...
  auto const& s_w = p_w.left().left();
  auto const& s_c = p_c.left().left();
  REQUIRE(s_w->op_type() == EvalOp::Sum);
  REQUIRE(s_w->is_scalar());
  REQUIRE(s_w.right()->hash_value() == s_c.right()->hash_value());
  REQUIRE(s_w.right()->canon_phase() == -s_c.right()->canon_phase());
  REQUIRE(s_w->hash_value() != s_c->hash_value());
  REQUIRE(s_w->canon_phase() == 1);
  REQUIRE(s_c->canon_phase() == 1);
  // ... and neither are the products that multiply them by a tensor network
  // whose own canonicalization is blind to them
  REQUIRE(p_w->hash_value() != p_c->hash_value());
  REQUIRE(p_w->canon_phase() == p_c->canon_phase());

  std::srand(19);
  rand_tensor_yield<BTensorD> yield{nocc, nvirt};
  auto const free_w = evaluate(p_w, p_w->annot(), yield)->get<BTensorD>();
  auto const free_c = evaluate(p_c, p_c->annot(), yield)->get<BTensorD>();
  REQUIRE(free_w.rank() == 2);
  REQUIRE(free_w.extent(0) == nocc);
  REQUIRE(free_w.extent(1) == nocc);
  // the two spellings are each other's negative
  for (std::size_t i = 0; i < nocc; ++i)
    for (std::size_t j = 0; j < nocc; ++j)
      REQUIRE(free_w(i, j) == Catch::Approx(-free_c(i, j)).margin(1e-12));
  REQUIRE(std::abs(free_w(0, 0)) > 1e-8);

  // both read through one cache, in either order, keep their cache-free value
  auto cache = cache_manager(std::array{p_w, p_c});
  auto const got_w = evaluate(p_w, p_w->annot(), yield, cache)->get<BTensorD>();
  auto const got_c = evaluate(p_c, p_c->annot(), yield, cache)->get<BTensorD>();
  for (std::size_t i = 0; i < nocc; ++i)
    for (std::size_t j = 0; j < nocc; ++j) {
      CHECK(got_w(i, j) == Catch::Approx(free_w(i, j)).margin(1e-12));
      CHECK(got_c(i, j) == Catch::Approx(free_c(i, j)).margin(1e-12));
    }
}

// The default simplify() folds conjugate pairs of scalar-valued summands
// only, so a tensor-valued sum with a conjugate pair reaches the evaluator as
// the sum it was written as, whose adjointed summand is a network of leaves
// stored bare under the adjoint channel.
TEST_CASE("eval_tensor_valued_conjugate_pair_btas", "[eval_btas]") {
  using namespace sequant;
  using C = std::complex<double>;
  using BTensorC = btas::Tensor<C>;

  Context ctx = get_default_context();
  ctx.set(AssertStrictBraKetSymmetry::No);
  auto resetter = set_scoped_default_context(ctx);
  REQUIRE(Index{L"a_1"}.space().field() == Field::Complex);

  const std::size_t nocc = 2, nvirt = 3;
  std::srand(17);
  auto rnd = [](std::vector<std::size_t> const& extents) {
    BTensorC r{btas::Range{extents}};
    r.generate([]() {
      return C(static_cast<double>(std::rand()) / RAND_MAX - 0.5,
               static_cast<double>(std::rand()) / RAND_MAX - 0.5);
    });
    return r;
  };

  auto const u = ex<Tensor>(L"u", bra{L"a_1"}, ket{L"a_2"});
  auto const v = ex<Tensor>(L"v", bra{L"a_2"}, ket{L"i_1"});
  auto sum = u * v + conjugate(u * v);
  simplify(sum);
  REQUIRE(sum->is<Sum>());
  REQUIRE(sum->as<Sum>().summands().size() == 2);

  auto node = eval_node(sum);
  REQUIRE(node->op_type() == EvalOp::Sum);
  REQUIRE(node->is_tensor());

  BTensorC U = rnd({nvirt, nvirt});  // u{a_1;a_2}: U(a1, a2)
  BTensorC V = rnd({nvirt, nocc});   // v{a_2;i_1}: V(a2, i)
  pinned_tensor_yield<BTensorC> yield;
  yield.put(u->as<Tensor>(), U);
  yield.put(v->as<Tensor>(), V);

  auto const got =
      evaluate(node, tidxs(std::vector<Index>{Index{L"a_1"}, Index{L"i_1"}}),
               yield)
          ->get<BTensorC>();
  REQUIRE(got.rank() == 2);
  REQUIRE(got.extent(0) == nvirt);
  REQUIRE(got.extent(1) == nocc);
  for (std::size_t a = 0; a < nvirt; ++a)
    for (std::size_t i = 0; i < nocc; ++i) {
      C x{0., 0.};
      for (std::size_t b = 0; b < nvirt; ++b) x += U(a, b) * V(b, i);
      C const ref = x + std::conj(x);
      CHECK(got(a, i).real() == Catch::Approx(ref.real()).margin(1e-12));
      CHECK(got(a, i).imag() == Catch::Approx(0.).margin(1e-12));
    }
}

// The cell table holds a value in its canonical orientation while every
// reader wants the node's own, and the conversion is the node's whole
// CanonTransform: a node that carries a hoisted elementwise conjugation
// (t꙳ g꙳ over a real basis, whose two factors are both hoistable, so the
// intermediate carries {conj} and shares the unconjugated t g slot) must come
// back out of the table conjugated. Two roots sharing that intermediate make
// it a cell of its own rather than a transient of one production tree, which
// is what puts the store side's conversion on the path.
TEST_CASE("eval_ordered_conj_node_is_converted_whole_btas",
          "[eval_btas][ordered]") {
  using namespace sequant;
  using C = std::complex<double>;
  using BTensorC = btas::Tensor<C>;

  Context ctx = get_default_context();
  ctx.set(AssertStrictBraKetSymmetry::No);
  auto resetter = set_scoped_default_context(ctx);

  const std::size_t nocc = 2, nvirt = 3;
  std::srand(11);
  auto rnd = [](std::vector<std::size_t> const& extents) {
    BTensorC r{btas::Range{extents}};
    r.generate([]() {
      return C(static_cast<double>(std::rand()) / RAND_MAX - 0.5,
               static_cast<double>(std::rand()) / RAND_MAX - 0.5);
    });
    return r;
  };
  // an Index whose space carries a real field (the default field is Complex)
  auto ridx = [](std::wstring_view label) {
    Index i(label);
    IndexSpace sp = i.space();
    sp.field(Field::Real);
    return Index(label, sp);
  };
  // parity None keeps the '꙳' over a real basis; the default Even consumes it
  auto starred = [&ridx](std::wstring_view lbl, std::wstring_view b,
                         std::wstring_view k) {
    Tensor t(lbl, bra{ridx(b)}, ket{ridx(k)},
             TensorSymmetries{.conjugation_parity = ConjugationParity::None});
    REQUIRE(t.kconjugate() == 1);
    REQUIRE(t.kconjugated());
    return ex<Tensor>(std::move(t));
  };
  auto bare = [&ridx](std::wstring_view lbl, std::wstring_view b,
                      std::wstring_view k) {
    return ex<Tensor>(lbl, bra{ridx(b)}, ket{ridx(k)});
  };

  auto const t_ = starred(L"t", L"a_1", L"i_1");
  auto const g_ = starred(L"g", L"i_1", L"a_2");
  auto const v_ = bare(L"v", L"a_2", L"a_1");
  auto const u_ = bare(L"u", L"a_2", L"a_1");

  auto root1 = eval_node(t_->clone() * g_->clone() * v_->clone());
  auto root2 = eval_node(t_->clone() * g_->clone() * u_->clone());
  using NodeT = decltype(root1);
  REQUIRE(root1->is_scalar());
  REQUIRE(root2->is_scalar());
  // the two-factor prefix hoists the conj; v and u break the three-factor one
  REQUIRE_FALSE(root1->canon_transform().conj);
  REQUIRE_FALSE(root2->canon_transform().conj);
  auto const& imed = root1.left();
  REQUIRE(imed->is_tensor());
  REQUIRE(imed->canon_transform() == CanonTransform{.conj = true});
  // one cell, shared by both roots
  REQUIRE(imed->hash_value() == root2.left()->hash_value());

  // the stored (bare) spellings the provider is asked for
  auto const& tl = imed.left();
  auto const& gl = imed.right();
  REQUIRE(tl.leaf());
  REQUIRE(gl.leaf());
  REQUIRE(tl->canon_transform() == CanonTransform{.conj = true});
  REQUIRE(gl->canon_transform() == CanonTransform{.conj = true});
  REQUIRE_FALSE(tl->as_tensor().kconjugated());
  REQUIRE_FALSE(gl->as_tensor().kconjugated());
  REQUIRE(tl->as_tensor().bra()[0].label() == L"a_1");
  REQUIRE(tl->as_tensor().ket()[0].label() == L"i_1");
  REQUIRE(gl->as_tensor().bra()[0].label() == L"i_1");
  REQUIRE(gl->as_tensor().ket()[0].label() == L"a_2");

  BTensorC T = rnd({nvirt, nocc});   // t{a_1;i_1}: T(a1, i)
  BTensorC G = rnd({nocc, nvirt});   // g{i_1;a_2}: G(i, a2)
  BTensorC V = rnd({nvirt, nvirt});  // v{a_2;a_1}: V(a2, a1)
  BTensorC U = rnd({nvirt, nvirt});  // u{a_2;a_1}: U(a2, a1)
  pinned_tensor_yield<BTensorC> yield;
  yield.put(tl->as_tensor(), T);
  yield.put(gl->as_tensor(), G);
  yield.put(v_->as<Tensor>(), V);
  yield.put(u_->as<Tensor>(), U);

  // A(a1, a2) = Σ_i conj(T(a1, i)) conj(G(i, a2)); the roots close it
  C ref1{0., 0.}, ref2{0., 0.};
  for (std::size_t a1 = 0; a1 < nvirt; ++a1)
    for (std::size_t a2 = 0; a2 < nvirt; ++a2) {
      C a{0., 0.};
      for (std::size_t i = 0; i < nocc; ++i)
        a += std::conj(T(a1, i)) * std::conj(G(i, a2));
      ref1 += a * V(a2, a1);
      ref2 += a * U(a2, a1);
    }

  auto scalar_of = [](ResultPtr const& res) {
    REQUIRE(res->is<ResultScalar<C>>());
    return res->as<ResultScalar<C>>().value();
  };
  auto close_to = [](C got, C ref) {
    CHECK(got.real() == Catch::Approx(ref.real()).margin(1e-12));
    CHECK(got.imag() == Catch::Approx(ref.imag()).margin(1e-12));
  };

  SECTION("the tree-walking engine agrees with the hand reference") {
    close_to(scalar_of(evaluate(root1, root1->annot(), yield)), ref1);
    close_to(scalar_of(evaluate(root2, root2->annot(), yield)), ref2);
  }

  SECTION("the ordered executor reads the shared conj node back conjugated") {
    BatchPolicy const policy;
    eval::dryrun::SizeRegime const regime;
    eval::dryrun::CostModel const cm{regime};
    auto const block_of = [](Index const&) -> std::size_t { return 1; };
    std::function<std::size_t(Index const&)> const target =
        [](Index const&) -> std::size_t { return 1; };

    container::svector<NodeT> const roots{root1, root2};
    auto const rich = eval::compute_dag_boulevard(roots, cm, block_of);
    auto const legality = eval::analyze_legality(rich, roots, policy);
    auto const ordered =
        eval::build_ordered_schedule(rich, legality, policy, {});
    auto cache = CacheManager<NodeT>::empty();
    // one schedule over both roots: the forest form sums them, so the
    // reference is ref1 + ref2
    auto const got = eval::evaluate_ordered_schedule(
        roots, ordered, rich, EvalExprBTAS::annot_t{}, yield, cache, target);
    close_to(scalar_of(got), ref1 + ref2);
  }
}

TEST_CASE("eval_tensor_power_btas", "[eval_btas]") {
  using namespace sequant;
  using BTensorD = btas::Tensor<double>;

  std::srand(2024);
  const size_t nocc = 2, nvirt = 3;
  auto yield_ = rand_tensor_yield<BTensorD>{nocc, nvirt};

  // the harness fills tensors with values in [0, 1], so every exponent applies
  const TensorSymmetries dsym{.perm = Symmetry::Symm,
                              .braket = BraKetSymmetry::Symm,
                              .column = ColumnSymmetry::Symm};
  auto D = ex<Tensor>(L"D", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"}, dsym);
  auto M = ex<Tensor>(L"M", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"},
                      TensorSymmetries{.perm = Symmetry::Antisymm});
  auto const target = tidxs(D->as<Tensor>());

  auto eval_at = [&](ExprPtr const& expr) {
    return evaluate(eval_node(expr), target, yield_)->get<BTensorD>();
  };
  // every element of got == f(element of ref), in lockstep (same layout)
  auto check_elementwise = [](BTensorD const& got, BTensorD const& ref,
                              auto const& f) {
    REQUIRE(got.range() == ref.range());
    auto g = got.begin();
    for (auto r = ref.begin(); r != ref.end(); ++r, ++g)
      CHECK(*g == Catch::Approx(f(*r)).margin(1e-12));
  };

  auto node = eval_node(pow(D, rational{-1}));
  REQUIRE(node->op_type() == EvalOp::Power);
  auto const src = yield_(node.left()->as_tensor())->get<BTensorD>();
  auto const d = eval_at(D);

  check_elementwise(eval_at(pow(D, rational{-1})), d,
                    [](double x) { return 1 / x; });
  check_elementwise(eval_at(pow(D, rational{0})), d,
                    [](double) { return 1.0; });
  check_elementwise(eval_at(pow(D, rational{2})), d,
                    [](double x) { return x * x; });
  check_elementwise(eval_at(pow(D, rational{1, 2})), d,
                    [](double x) { return std::sqrt(x); });

  // ℓ = M ⊙ D^-1, a Hadamard product
  auto const m = eval_at(M);
  ResultExpr ell(Tensor(L"ℓ", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"},
                        TensorSymmetries{.perm = Symmetry::Antisymm}),
                 M * pow(D, rational{-1}));
  auto const got_ell =
      evaluate(binarize<EvalExprBTAS>(ell), target, yield_)->get<BTensorD>();
  {
    BTensorD expected = m;
    auto di = d.begin();
    for (auto& x : expected) x /= *di++;
    check_elementwise(got_ell, expected, [](double x) { return x; });
  }

  // E = L · (M ⊙ D^-1): every index appears on three tensors
  {
    auto ctx = get_default_context();
    ctx.set(AssertStrictBraKetSymmetry::No);
    auto _ = set_scoped_default_context(ctx);
    auto L = ex<Tensor>(L"L", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"},
                        TensorSymmetries{.perm = Symmetry::Antisymm});
    ResultExpr E(Variable(L"E"), L * M * pow(D, rational{-1}));
    auto const got_E =
        evaluate(binarize<EvalExprBTAS>(E), container::svector<long>{}, yield_)
            ->get<double>();
    auto const l = eval_at(L);
    double expected = 0;
    auto mi = m.begin();
    auto di = d.begin();
    for (auto li = l.begin(); li != l.end(); ++li, ++mi, ++di)
      expected += *li * *mi / *di;
    CHECK(got_E == Catch::Approx(expected).margin(1e-10));
  }

  // M ⊙ D^-1 + D^-1, with D^-1 as either summand, evaluates correctly and
  // leaves the cached D untouched
  for (bool const power_first : {false, true}) {
    auto const hadamard = M * pow(D, rational{-1});
    auto const power = pow(D, rational{-1});
    ResultExpr sum(Tensor(L"ℓ", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"},
                          TensorSymmetries{.perm = Symmetry::Nonsymm}),
                   power_first ? power + hadamard : hadamard + power);
    auto const got_sum =
        evaluate(binarize<EvalExprBTAS>(sum), target, yield_)->get<BTensorD>();
    BTensorD expected = m;
    auto di = d.begin();
    for (auto& x : expected) {
      x = (x + 1) / *di;
      ++di;
    }
    check_elementwise(got_sum, expected, [](double x) { return x; });
    check_elementwise(yield_(node.left()->as_tensor())->get<BTensorD>(), src,
                      [](double x) { return x; });
  }

  // an antisymmetric base spelled out of canonical order: its leaf
  // canonicalizes with phase -1 and the power node carries that phase raised
  // to the exponent; in the base's own layout pow(A, e) is the element-wise
  // power of A as A evaluates there, the negative of its canonical spelling
  // (eval_leaf_reordered_with_a_sign_btas pins that sign).
  {
    auto A = ex<Tensor>(L"A", bra{L"a_1", L"i_1"}, ket{L"i_2", L"a_2"},
                        TensorSymmetries{.perm = Symmetry::Antisymm});
    REQUIRE(eval_node(pow(A, rational{2})).left()->canon_phase() == -1);
    REQUIRE(eval_node(pow(A, rational{2}))->canon_phase() == 1);
    REQUIRE(eval_node(pow(A, rational{-1}))->canon_phase() == -1);
    auto const a_target = tidxs(A->as<Tensor>());
    auto const at_a = [&](ExprPtr const& expr) {
      return evaluate(eval_node(expr), a_target, yield_)->get<BTensorD>();
    };
    auto const a = at_a(A);
    check_elementwise(at_a(pow(A, rational{2})), a,
                      [](double x) { return x * x; });
    check_elementwise(at_a(pow(A, rational{-1})), a,
                      [](double x) { return 1 / x; });
  }
}

TEST_CASE("eval_broadcast_sum_btas", "[eval_btas][broadcast]") {
  using namespace sequant;
  using BTensorD = btas::Tensor<double>;

  std::srand(2024);
  const size_t nocc = 2, nvirt = 3;
  auto yield_ = rand_tensor_yield<BTensorD>{nocc, nvirt};
  // a Broadcast node shapes the modes it adds through the array ops
  auto const aops = yield_.array_ops();
  auto eval_aops = [&](auto const& node, auto const& layout) {
    auto cache = CacheManager<std::remove_cvref_t<decltype(node)>>::empty();
    cache.set_array_ops(&aops);
    return evaluate(node, layout, yield_, cache);
  };

  auto eps_a = [](wchar_t const* a) { return ex<Tensor>(L"ε", bra{}, ket{a}); };
  auto eps_i = [](wchar_t const* i) { return ex<Tensor>(L"ε", bra{i}, ket{}); };
  // every ket-ε occurrence shares one yielded array by key, likewise every
  // bra-ε occurrence
  auto const ea = yield_(eps_a(L"a_1")->as<Tensor>())->get<BTensorD>();
  auto const ei = yield_(eps_i(L"i_1")->as<Tensor>())->get<BTensorD>();
  REQUIRE(ea.size() == nvirt);
  REQUIRE(ei.size() == nocc);

  const TensorSymmetries dsym{.perm = Symmetry::Symm,
                              .braket = BraKetSymmetry::Symm,
                              .column = ColumnSymmetry::Symm};
  Tensor const head(L"D", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"}, dsym);
  ResultExpr res(head,
                 eps_a(L"a_1") + eps_a(L"a_2") - eps_i(L"i_1") - eps_i(L"i_2"));
  auto const got =
      eval_aops(binarize<EvalExprBTAS>(res), tidxs(head))->get<BTensorD>();
  REQUIRE(got.range() == btas::Range{nocc, nocc, nvirt, nvirt});
  for (std::size_t i1 = 0; i1 < nocc; ++i1)
    for (std::size_t i2 = 0; i2 < nocc; ++i2)
      for (std::size_t a1 = 0; a1 < nvirt; ++a1)
        for (std::size_t a2 = 0; a2 < nvirt; ++a2)
          CHECK(got(i1, i2, a1, a2) ==
                Catch::Approx(ea(a1) + ea(a2) - ei(i1) - ei(i2)).margin(1e-12));

  // distinct leaves and a nonsymmetric head: the expected tensor changes under
  // any mode swap, so this pins the result layout
  {
    auto const e1 = ex<Tensor>(L"ε1", bra{}, ket{L"a_1"});
    auto const e2 = ex<Tensor>(L"ε2", bra{}, ket{L"a_2"});
    auto const e3 = ex<Tensor>(L"ε3", bra{L"i_1"}, ket{});
    auto const e4 = ex<Tensor>(L"ε4", bra{L"i_2"}, ket{});
    auto vec = [&](ExprPtr const& e) {
      return yield_(e->as<Tensor>())->get<BTensorD>();
    };
    auto const v1 = vec(e1), v2 = vec(e2), v3 = vec(e3), v4 = vec(e4);
    const TensorSymmetries nsym{.perm = Symmetry::Nonsymm,
                                .braket = BraKetSymmetry::Nonsymm,
                                .column = ColumnSymmetry::Nonsymm};
    Tensor const nhead(L"D'", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"}, nsym);
    ResultExpr nres(nhead, e1 + e2 - e3 - e4);
    auto const ngot =
        eval_aops(binarize<EvalExprBTAS>(nres), tidxs(nhead))->get<BTensorD>();
    REQUIRE(ngot.range() == btas::Range{nocc, nocc, nvirt, nvirt});
    for (std::size_t i1 = 0; i1 < nocc; ++i1)
      for (std::size_t i2 = 0; i2 < nocc; ++i2)
        for (std::size_t a1 = 0; a1 < nvirt; ++a1)
          for (std::size_t a2 = 0; a2 < nvirt; ++a2)
            CHECK(
                ngot(i1, i2, a1, a2) ==
                Catch::Approx(v1(a1) + v2(a2) - v3(i1) - v4(i2)).margin(1e-12));
  }

  // a constant summand is broadcast over every head mode
  {
    Tensor const chead(L"D", bra{L"i_1"}, ket{L"a_1"});
    ResultExpr cres(
        chead, eps_a(L"a_1") - eps_i(L"i_1") + ex<Constant>(rational{3, 2}));
    auto const cnode = binarize<EvalExprBTAS>(cres);
    REQUIRE(cnode.right()->is_broadcast());
    REQUIRE(cnode.right().left()->is_constant());
    auto const cgot = eval_aops(cnode, tidxs(chead))->get<BTensorD>();
    REQUIRE(cgot.range() == btas::Range{nocc, nvirt});
    for (std::size_t i1 = 0; i1 < nocc; ++i1)
      for (std::size_t a1 = 0; a1 < nvirt; ++a1)
        CHECK(cgot(i1, a1) ==
              Catch::Approx(ea(a1) - ei(i1) + 1.5).margin(1e-12));
  }
}

TEST_CASE("eval_inlined_system_btas", "[eval_btas][inline]") {
  using namespace sequant;
  namespace tp = sequant::tests::tensor_power;
  namespace data = tp::data;
  using BTensorD = btas::Tensor<double>;
  using System = container::svector<ResultExpr>;
  using Flags = container::svector<bool>;

  // three occupied orbitals: with two, an antisymmetric pair leaves E{i_2;i_3}
  // diagonal
  const size_t nocc = 3, nvirt = 3;
  auto yield_ = rand_tensor_yield<BTensorD>{nocc, nvirt};
  // a Broadcast node shapes the modes it adds through the array ops
  auto const aops = yield_.array_ops();
  auto eval_aops = [&](auto const& node, auto const& layout) {
    auto cache = CacheManager<std::remove_cvref_t<decltype(node)>>::empty();
    cache.set_array_ops(&aops);
    return evaluate(node, layout, yield_, cache);
  };
  // serves f(slot ordinals of \p tnsr) for every occurrence of the leaf
  // \p tnsr, in either orientation: a leaf node of a bra-ket symmetric tensor
  // may hold either
  auto pin = [&](ExprPtr const& tnsr, auto f) {
    Tensor const& t = tnsr->as<Tensor>();
    auto const nb = t.bra_rank();
    auto pin_as = [&](Tensor const& as, bool swapped) {
      std::vector<std::size_t> extents;
      for (Index const& ix : as.const_braket_indices())
        extents.push_back(ix.space().base_key() == L"i" ? nocc : nvirt);
      BTensorD arr{btas::Range{extents}};
      auto it = arr.begin();
      for (auto const& idx : arr.range()) {
        std::vector<std::size_t> x(idx.begin(), idx.end());
        if (swapped) std::rotate(x.begin(), x.end() - nb, x.end());
        *it++ = f(x);
      }
      yield_.set_leaf(as, eval_result<ResultTensorBTAS<BTensorD>>(arr));
    };
    pin_as(t, false);
    pin_as(Tensor(t.label(), bra(t.ket()), ket(t.bra()), aux(t.aux()),
                  TensorSymmetries{.perm = t.symmetry(),
                                   .braket = t.braket_symmetry(),
                                   .column = t.column_symmetry()}),
           true);
  };
  using Ordinals = std::vector<std::size_t>;
  pin(tp::antisymm(L"M", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"}),
      [](Ordinals const& x) { return data::M(x[0], x[1], x[2], x[3]); });
  pin(tp::contractor(),
      [](Ordinals const& x) { return data::L(x[0], x[1], x[2], x[3]); });

  auto const e_layout = tidxs(tp::head(L"E"));
  // the value of the one root of a system
  auto eval_system = [&](System const& sys) {
    auto const res = binarize<EvalExprBTAS>(sys);
    REQUIRE(res.roots().size() == 1);
    return eval_aops(res.roots()[0].get(), e_layout)->get<BTensorD>();
  };
  // E{i_2;i_3} of consumer_E()
  auto check_E = [&](BTensorD const& got) {
    REQUIRE(got.range() == btas::Range{nocc, nocc});
    for (std::size_t i2 = 0; i2 < nocc; ++i2)
      for (std::size_t i3 = 0; i3 < nocc; ++i3)
        CHECK(got(i2, i3) == Catch::Approx(data::contract_with_ell(
                                               data::L, i3, i2, nocc, nvirt))
                                 .margin(1e-12));
  };

  SECTION("inlined E equals the driver-chained E and the direct form") {
    pin(tp::power_base(),
        [](Ordinals const& x) { return data::D(x[0], x[1], x[2], x[3]); });
    System const sys{tp::ell_definition(), tp::consumer_E()};
    REQUIRE(binarize(sys).consumed == Flags{true, false});
    auto const inlined = eval_system(sys);
    check_E(inlined);

    // ℓ evaluated by itself, then served as the leaf E reads, in either
    // orientation (see pin)
    for (Tensor const& use :
         {tp::relabelled(tp::ell_definition().result_as_tensor(),
                         bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"}),
          tp::relabelled(tp::ell_definition().result_as_tensor(),
                         bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"})})
      yield_.set_leaf(use,
                      evaluate(binarize<EvalExprBTAS>(tp::ell_definition()),
                               tidxs(use), yield_));
    auto same = [&inlined](BTensorD const& got) {
      REQUIRE(got.range() == inlined.range());
      auto g = got.begin();
      for (auto r = inlined.begin(); r != inlined.end(); ++r, ++g)
        CHECK(*g == Catch::Approx(*r).margin(1e-12));
    };
    same(evaluate(binarize<EvalExprBTAS>(tp::consumer_E()), e_layout, yield_)
             ->get<BTensorD>());
    // the direct form contracts L with M and D in one network, which the
    // strict bra-ket rule rejects
    auto _ = set_scoped_default_context(tp::lax_braket_context());
    same(evaluate(binarize<EvalExprBTAS>(tp::hadamard_power_term()), e_layout,
                  yield_)
             ->get<BTensorD>());
  }

  SECTION("three levels: ε into D into ℓ into E") {
    pin(ex<Tensor>(L"ε", bra{}, ket{L"a_1"}),
        [](Ordinals const& x) { return data::eps_virt(x[0]); });
    pin(ex<Tensor>(L"ε", bra{L"i_1"}, ket{}),
        [](Ordinals const& x) { return data::eps_occ(x[0]); });
    System const sys{tp::D_broadcast(), tp::ell_definition(), tp::consumer_E()};
    REQUIRE(binarize(sys).consumed == Flags{true, true, false});
    check_E(eval_system(sys));
  }
}

// A product that contracts every index of both operands is a bilinear dot,
// sum_k L[k] R[k], with no conjugation: SeQuant spells a conjugated operand
// explicitly (an adjointed or K-conjugated state, lowered to a leaf whose
// CanonTransform conjugates), so the backend must not conjugate on its own.
// BTAS's
// btas::dot is dotc (BLAS zdotc, the first operand conjugated), which is only
// observable on complex data.
TEST_CASE("eval_dot_complex_btas", "[eval_btas]") {
  using namespace sequant;
  using C = std::complex<double>;
  using BTensorC = btas::Tensor<C>;

  // arbitrary distinct annotation labels; x is a batch axis
  const long k = 3, x = 9;
  const std::size_t nk = 4, nx = 3;

  // deterministic fill with nonzero imaginary parts, distinct per element
  auto make = [](std::initializer_list<std::size_t> ext, double phase) {
    BTensorC t{btas::Range{container::svector<std::size_t>{ext}}};
    double v = 0.0;
    t.generate([&v, phase]() {
      v += 1.0;
      return C{std::cos(v * phase) * v / 7.0, std::sin(v * phase) * v / 5.0};
    });
    return t;
  };
  auto annots = [](container::svector<long> l, container::svector<long> r,
                   container::svector<long> c) {
    return std::array<std::any, 3>{std::move(l), std::move(r), std::move(c)};
  };
  auto prod = [](BTensorC const& L, BTensorC const& R,
                 std::array<std::any, 3> const& ann) {
    ResultPtr lr = eval_result<ResultTensorBTAS<BTensorC>>(L);
    ResultPtr rr = eval_result<ResultTensorBTAS<BTensorC>>(R);
    return lr->prod(*rr, ann, DeNest::False);
  };

  SECTION("full contraction: L[k] R[k] -> scalar") {
    auto L = make({nk}, 0.7), R = make({nk}, 1.3);
    auto res = prod(L, R, annots({k}, {k}, {}));
    REQUIRE(res->is<ResultScalar<C>>());
    C ref{0.0, 0.0};
    for (std::size_t ik = 0; ik < nk; ++ik) ref += L(ik) * R(ik);
    auto const got = res->as<ResultScalar<C>>().value();
    CHECK(got.real() == Catch::Approx(ref.real()).margin(1e-12));
    CHECK(got.imag() == Catch::Approx(ref.imag()).margin(1e-12));
  }

  SECTION("batch-full-contraction") {
    auto L = make({nk, nx}, 0.7), R = make({nk, nx}, 1.3);
    auto res = prod(L, R, annots({k, x}, {k, x}, {x}));
    REQUIRE(res->is<ResultTensorBTAS<BTensorC>>());
    auto const& got = res->get<BTensorC>();
    REQUIRE(got.rank() == 1);
    REQUIRE(got.extent(0) == nx);
    for (std::size_t ix = 0; ix < nx; ++ix) {
      C ref{0.0, 0.0};
      for (std::size_t ik = 0; ik < nk; ++ik) ref += L(ik, ix) * R(ik, ix);
      CHECK(got(ix).real() == Catch::Approx(ref.real()).margin(1e-12));
      CHECK(got(ix).imag() == Catch::Approx(ref.imag()).margin(1e-12));
    }
  }
}

// A high-order hyperindex is an index shared among MORE than two tensor slots.
// When such an index is also *external* (named -- it survives into the result),
// TensorNetworkV3::canonicalize_slots used to assert that every named-index
// edge connects at most two vertices, so binarizing an expression carrying a
// batching/auxiliary index across many factors threw. This reproduces the
// Laplace-transform MP2 energy denominator, where the batching index z1 rides
// in the aux slot of every factor and of the result E{;;z1}.
//
// NB This only exercises tree construction (what the reported failure did):
// binarize<EvalExprBTAS>(deserialize<ResultExpr>(...)). Actually *evaluating*
// the tree is a separate matter -- every node is a batched (Hadamard)
// contraction over z1, which the BTAS backend's btas::contract (an index in
// both operands is always summed, never batched) does not support.
TEST_CASE("binarize_highorder_aux_hyperindex", "[eval_btas][hyperindex]") {
  using namespace sequant;

  // register the OBS AO space (μ) and the batching space (z) on top of the
  // standard single-reference spaces
  auto ibr = mbpt::make_sr_spaces();
  mbpt::add_ao_basis(ibr, mbpt::Spin::any);  // μ (OBS AO)
  mbpt::add_batching_spaces(ibr);            // z (batching)
  auto ctx_resetter =
      set_scoped_default_context(Context{get_default_context()}.set(ibr));

  const std::wstring e_a_expr =
      L"E{;;z1} = w{;;z1} * g{μ5,μ6;μ7,μ8;z1} * c{μ1;i1;z1} * ć{i1;μ5;z1} * "
      L"d{μ7;μ3;z1} * c{μ2;i2;z1} * ć{i2;μ6;z1} * d{μ8;μ4;z1} * "
      L"g{μ3,μ4;μ1,μ2;z1}"
      L" - w{;;z1} * g{μ5,μ6;μ7,μ8;z1} * c{μ1;i1;z1} * ć{i1;μ5;z1} * "
      L"d{μ7;μ3;z1} * c{μ2;i2;z1} * ć{i2;μ6;z1} * d{μ8;μ4;z1} * "
      L"g{μ4,μ3;μ1,μ2;z1}";

  auto res = deserialize<ResultExpr>(
      e_a_expr, {.def_braket_symm = sequant::Hermiticity::NonHermitian});

  // the regression: this used to throw
  //   SEQUANT_ASSERT(edge_it->vertex_count() == 2) in canonicalize_slots
  REQUIRE_NOTHROW(binarize<EvalExprBTAS>(res));
  auto node = binarize<EvalExprBTAS>(res);

  const auto z1 = Index{L"z_1"};
  auto has_aux_z1 = [&z1](Tensor const& t) {
    return ranges::any_of(t.aux(), [&z1](Index const& ix) { return ix == z1; });
  };

  // the result carries z1 in its (only) aux slot ...
  REQUIRE(node->is_tensor());
  CHECK(node->as_tensor().aux_rank() == 1);
  CHECK(has_aux_z1(node->as_tensor()));

  // ... and z1 rides in the aux slot of every tensor node of the tree (leaves
  // and contraction intermediates alike): the batching index is never
  // contracted away.
  std::size_t tensor_nodes = 0;
  node.visit(
      [&](auto const& n) {
        if (n->is_tensor()) {
          ++tensor_nodes;
          CHECK(has_aux_z1(n->as_tensor()));
        }
      },
      TreeTraversal::PreOrder);
  // 9 leaves + 8 contraction intermediates per summand, plus the sum head and
  // the (-1) scaling node -- comfortably more than a handful of tensor nodes.
  CHECK(tensor_nodes > 10);
}

// Directly exercises ResultTensorBTAS::prod on a contraction that carries a
// batch (Hadamard) axis -- a label shared by both operands AND the result. A
// plain btas::contract cannot express one (it always sums an index common to
// both operands), so prod() detects the batch axis and slices over it. Every
// slice shape that batched_contract() must handle is covered: a genuine
// contraction, a dot (result-remainder empty), and a scalar*tensor (one
// operand-remainder empty).
TEST_CASE("btas_batched_contract", "[eval_btas][hyperindex]") {
  using namespace sequant;
  using BTensorD = btas::Tensor<double>;

  // arbitrary distinct annotation labels; x is the batch axis
  const long a = 1, b = 2, k = 3, x = 9;
  const std::size_t na = 2, nb = 4, nk = 3, nx = 5;

  auto make = [](std::initializer_list<std::size_t> ext) {
    BTensorD t{btas::Range{container::svector<std::size_t>{ext}}};
    // deterministic, non-trivial fill: distinct value per element
    double v = 0.0;
    t.generate([&v]() { return (v += 1.0) / 7.0; });
    return t;
  };
  auto annots = [](container::svector<long> l, container::svector<long> r,
                   container::svector<long> c) {
    return std::array<std::any, 3>{std::move(l), std::move(r), std::move(c)};
  };
  auto prod = [](BTensorD const& L, BTensorD const& R,
                 std::array<std::any, 3> const& ann) {
    ResultPtr lr = eval_result<ResultTensorBTAS<BTensorD>>(L);
    ResultPtr rr = eval_result<ResultTensorBTAS<BTensorD>>(R);
    return lr->prod(*rr, ann, DeNest::False)->get<BTensorD>();
  };

  SECTION("contraction + batch: L[a,k,x] R[k,b,x] -> C[a,b,x]") {
    auto L = make({na, nk, nx}), R = make({nk, nb, nx});
    auto C = prod(L, R, annots({a, k, x}, {k, b, x}, {a, b, x}));
    REQUIRE(C.rank() == 3);
    CHECK(C.extent(0) == na);
    CHECK(C.extent(1) == nb);
    CHECK(C.extent(2) == nx);
    for (std::size_t ia = 0; ia < na; ++ia)
      for (std::size_t ib = 0; ib < nb; ++ib)
        for (std::size_t ix = 0; ix < nx; ++ix) {
          double ref = 0.0;
          for (std::size_t ik = 0; ik < nk; ++ik)
            ref += L(ia, ik, ix) * R(ik, ib, ix);
          CHECK(C(ia, ib, ix) == Catch::Approx(ref));
        }
  }

  SECTION("dot + batch (empty result remainder): L[k,x] R[k,x] -> C[x]") {
    auto L = make({nk, nx}), R = make({nk, nx});
    auto C = prod(L, R, annots({k, x}, {k, x}, {x}));
    REQUIRE(C.rank() == 1);
    CHECK(C.extent(0) == nx);
    for (std::size_t ix = 0; ix < nx; ++ix) {
      double ref = 0.0;
      for (std::size_t ik = 0; ik < nk; ++ik) ref += L(ik, ix) * R(ik, ix);
      CHECK(C(ix) == Catch::Approx(ref));
    }
  }

  SECTION("scalar*tensor + batch (empty operand remainder): L[x] R[b,x]") {
    auto L = make({nx}), R = make({nb, nx});
    auto C = prod(L, R, annots({x}, {b, x}, {b, x}));
    REQUIRE(C.rank() == 2);
    CHECK(C.extent(0) == nb);
    CHECK(C.extent(1) == nx);
    for (std::size_t ib = 0; ib < nb; ++ib)
      for (std::size_t ix = 0; ix < nx; ++ix)
        CHECK(C(ib, ix) == Catch::Approx(L(ix) * R(ib, ix)));
  }

  SECTION("batch-result-axis-order") {
    auto L = make({na, nx}), R = make({nb, nx});
    auto C = prod(L, R, annots({a, x}, {b, x}, {x, a, b}));
    REQUIRE(C.rank() == 3);
    CHECK(C.extent(0) == nx);
    CHECK(C.extent(1) == na);
    CHECK(C.extent(2) == nb);
    for (std::size_t ix = 0; ix < nx; ++ix)
      for (std::size_t ia = 0; ia < na; ++ia)
        for (std::size_t ib = 0; ib < nb; ++ib)
          CHECK(C(ix, ia, ib) == Catch::Approx(L(ia, ix) * R(ib, ix)));
  }
}

// End-to-end through binarize + evaluate: a batched-over-aux contraction whose
// batching index z1 is shared by 3 tensors (the >2-tensor case the TNv3 fix
// unlocks) and carried into the result. Every contraction node evaluates via
// the batched prod() path, and the answer must match a hand-computed reference.
//   R{;;z1} = A{;a1;z1} * B{a1;a2;z1} * C{a2;;z1}
//   R[z] = sum_{a1,a2} A[a1,z] * B[a1,a2,z] * C[a2,z]
TEST_CASE("eval_btas_batched_over_aux", "[eval_btas][hyperindex]") {
  using namespace sequant;
  using BTensorD = btas::Tensor<double>;

  auto ibr = mbpt::make_sr_spaces();
  mbpt::add_batching_spaces(ibr);  // z
  auto ctx_resetter =
      set_scoped_default_context(Context{get_default_context()}.set(ibr));

  // Nonsymm so bra<->ket orientation is never folded by canonicalization: the
  // leaf identities (hence the yielder cache keys) stay put.
  const io::serialization::DeserializationOptions opts{
      .def_perm_symm = Symmetry::Nonsymm,
      .def_braket_symm = BraKetSymmetry::Nonsymm};

  std::srand(42);
  const size_t nocc = 2, nvirt = 3, nz = 5;
  aux_rand_tensor_yield<BTensorD> yield_{nocc, nvirt, nz};

  auto res = deserialize<ResultExpr>(
      L"R{;;z1} = A{;a1;z1} * B{a1;a2;z1} * C{a2;;z1}", opts);
  auto node = binarize<EvalExprBTAS>(res);

  auto got = evaluate(node, node->annot(), yield_)->get<BTensorD>();
  REQUIRE(got.rank() == 1);
  REQUIRE(got.extent(0) == nz);

  auto leaf = [&](std::wstring_view s) -> BTensorD const& {
    return yield_(deserialize<ExprPtr>(s, opts)->as<Tensor>())->get<BTensorD>();
  };
  auto const& A = leaf(L"A{;a1;z1}");    // [a1, z]
  auto const& B = leaf(L"B{a1;a2;z1}");  // [a1, a2, z]
  auto const& C = leaf(L"C{a2;;z1}");    // [a2, z]

  for (size_t z = 0; z < nz; ++z) {
    double ref = 0.0;
    for (size_t a1 = 0; a1 < nvirt; ++a1)
      for (size_t a2 = 0; a2 < nvirt; ++a2)
        ref += A(a1, z) * B(a1, a2, z) * C(a2, z);
    CHECK(got(z) == Catch::Approx(ref));
  }
}

TEST_CASE("eval_signed_network_btas", "[eval_btas]") {
  using namespace sequant;
  using C = std::complex<double>;
  using BTensorC = btas::Tensor<C>;

  // A leaf keeps its as-written orientation, and the states ride the leaf's
  // retrieval transform over the bare array: '⁺' as {conj, braket_swap} (the
  // adjoint of the stored array -- the bundles are exchanged in the leaf's
  // spelling, the modes keep their own labels), a '꙳' over a real basis as
  // {conj} alone (a pure elementwise conjugation, identity layout). A stated
  // tensor never carries a sign; signs live in scalars. Symbolic
  // canonicalization never exchanges a Conjugate tensor's bundles, so a
  // network keeps its value through it.
  Context ctx = get_default_context();
  ctx.set(AssertStrictBraKetSymmetry::No);
  auto resetter = set_scoped_default_context(ctx);

  std::srand(2024);
  const size_t nocc = 2, nvirt = 3;
  auto rnd = []() {
    return C(static_cast<double>(std::rand()) / RAND_MAX,
             static_cast<double>(std::rand()) / RAND_MAX);
  };

  // d is anti-Hermitian: the two spellings are related exactly by
  // d{a_1;i_1} = -conj(d{i_1;a_1}), which the yielder below pins in the data
  BTensorC D{btas::Range{nocc, nvirt}};
  D.generate(rnd);
  BTensorC Dswapped{btas::Range{nvirt, nocc}};
  for (size_t i = 0; i < nocc; ++i)
    for (size_t a = 0; a < nvirt; ++a) Dswapped(a, i) = -std::conj(D(i, a));
  BTensorC U{btas::Range{nvirt, nocc}};  // generic u{a_1;i_2}
  U.generate(rnd);
  BTensorC V{btas::Range{nocc, nvirt}};  // generic v{i_1;a_1}
  V.generate(rnd);

  auto d = [](std::wstring_view b, std::wstring_view k) {
    return ex<Tensor>(
        L"d", bra{b}, ket{k},
        TensorSymmetries{.hermiticity = Hermiticity::AntiHermitian});
  };
  auto u2 = [] { return ex<Tensor>(L"u", bra{L"a_1"}, ket{L"i_2"}); };
  auto v = [] { return ex<Tensor>(L"v", bra{L"i_1"}, ket{L"a_1"}); };

  pinned_tensor_yield<BTensorC> yield;
  yield.put(d(L"i_1", L"a_1")->as<Tensor>(), D);
  yield.put(d(L"a_1", L"i_1")->as<Tensor>(), Dswapped);
  yield.put(u2()->as<Tensor>(), U);
  yield.put(v()->as<Tensor>(), V);

  // The engine returns the root's value in the requested layout; no node
  // here has a canonicalization phase, since a leaf keeps its orientation
  // and the networks are spelled in their canonical form.
  auto eval_open = [&yield](ExprPtr const& expr,
                            container::svector<long> const& layout) {
    auto node = eval_node(expr);
    REQUIRE(node->canon_phase() == 1);
    return evaluate(node, layout, yield)->get<BTensorC>();
  };

  SECTION("a contraction keeps its value through canonicalization") {
    // r{i_1;i_2} = d{i_1;a_1} u{a_1;i_2}; an open contraction, so the check
    // runs through btas::contract.
    BTensorC ref{btas::Range{nocc, nocc}};
    ref.fill(C{0., 0.});
    for (size_t i = 0; i < nocc; ++i)
      for (size_t j = 0; j < nocc; ++j)
        for (size_t a = 0; a < nvirt; ++a) ref(i, j) += D(i, a) * U(a, j);

    auto e = d(L"i_1", L"a_1") * u2();
    auto const layout = tidxs(L"i_1,i_2");
    auto const as_written = eval_open(e, layout);
    auto const canonicalized = eval_open(canonicalize(e->clone()), layout);
    for (size_t i = 0; i < nocc; ++i)
      for (size_t j = 0; j < nocc; ++j) {
        CHECK(as_written(i, j).real() ==
              Catch::Approx(ref(i, j).real()).margin(1e-12));
        CHECK(as_written(i, j).imag() ==
              Catch::Approx(ref(i, j).imag()).margin(1e-12));
        CHECK(canonicalized(i, j).real() ==
              Catch::Approx(ref(i, j).real()).margin(1e-12));
        CHECK(canonicalized(i, j).imag() ==
              Catch::Approx(ref(i, j).imag()).margin(1e-12));
      }
  }

  SECTION("a sum keeps its value through canonicalization") {
    auto e = d(L"i_1", L"a_1") + v();
    auto const got = eval_open(canonicalize(e->clone()), tidxs(L"i_1,a_1"));
    for (size_t i = 0; i < nocc; ++i)
      for (size_t a = 0; a < nvirt; ++a) {
        auto const expected = D(i, a) + V(i, a);
        CHECK(got(i, a).real() == Catch::Approx(expected.real()).margin(1e-12));
        CHECK(got(i, a).imag() == Catch::Approx(expected.imag()).margin(1e-12));
      }
  }

  // t{a_1;i_1} and its partner in a closed network; T(a, i) is t's array
  BTensorC T{btas::Range{nvirt, nocc}};
  T.generate(rnd);
  BTensorC W{btas::Range{nocc, nvirt}};  // W(i, a)
  W.generate(rnd);
  // Σ_{a,i} conj(T(a, i)) W(i, a)
  C ref_conj{0., 0.};
  for (size_t a = 0; a < nvirt; ++a)
    for (size_t i = 0; i < nocc; ++i) ref_conj += std::conj(T(a, i)) * W(i, a);
  // the root is checked against the reference without a cache, then twice
  // through one shared cache, so that a cache-slot collision between the
  // bare leaf and its stated spelling (t and t꙳ over a real basis, or t and
  // t⁺ -- each pair shares one slot) would surface on the second read
  auto check_closed = [&ref_conj](auto const& node, auto const& leaf_yield) {
    REQUIRE(node->is_scalar());
    REQUIRE(node->canon_phase() == 1);
    auto check = [&ref_conj](ResultPtr const& res) {
      REQUIRE(res->template is<ResultScalar<C>>());
      auto const got = res->template as<ResultScalar<C>>().value();
      CHECK(got.real() == Catch::Approx(ref_conj.real()).margin(1e-12));
      CHECK(got.imag() == Catch::Approx(ref_conj.imag()).margin(1e-12));
    };
    check(evaluate(node, node->annot(), leaf_yield));
    auto cache =
        cache_manager(std::array{node}, [](auto const&) { return false; });
    check(evaluate(node, node->annot(), leaf_yield, cache));
    check(evaluate(node, node->annot(), leaf_yield, cache));
  };

  SECTION("a K-conjugated leaf over a real basis is the conjugate array") {
    // over a real basis with complex data, t꙳{a_1;i_1} w{i_1;a_1} evaluates
    // to Σ conj(T(a, i)) W(i, a): the K-conjugate of t is the elementwise
    // conjugate of its array, served by a {conj} transform over the bare
    // leaf, which permutes nothing
    auto ridx = [](std::wstring_view label) {
      Index i(label);
      IndexSpace sp = i.space();
      sp.field(Field::Real);
      return Index(label, sp);
    };
    // parity None keeps the '꙳'; under the default Even it normalizes away
    Tensor t(L"t", bra{ridx(L"a_1")}, ket{ridx(L"i_1")},
             TensorSymmetries{.conjugation_parity = ConjugationParity::None});
    Tensor w(L"w", bra{ridx(L"i_1")}, ket{ridx(L"a_1")});
    REQUIRE(t.base_field() == Field::Real);
    pinned_tensor_yield<BTensorC> ryield;
    ryield.put(t, T);
    ryield.put(w, W);

    // the conjugate of a matrix element over a real basis is the K-conjugate
    // with the slots in place
    auto tk = conjugate(ex<Tensor>(t));
    REQUIRE(tk->is<Tensor>());
    REQUIRE(tk->as<Tensor>().kconjugated());
    REQUIRE_FALSE(tk->as<Tensor>().adjointed());
    REQUIRE(tk->as<Tensor>().bra()[0].label() == L"a_1");

    auto node = eval_node(tk * ex<Tensor>(w));
    REQUIRE(node->op_type() == EvalOp::Product);
    auto const& kn = node.left();
    REQUIRE(kn.leaf());
    REQUIRE(kn->canon_transform() == CanonTransform{.conj = true});
    REQUIRE_FALSE(kn->as_tensor().kconjugated());

    check_closed(node, ryield);
  }

  SECTION("an adjointed leaf over a complex basis rides the transform") {
    // over a complex basis conjugate(t{a_1;i_1}) is t⁺{i_1;a_1}, a leaf whose
    // transform conjugate-transposes: t⁺{i_1;a_1} w'{a_1;i_1} = Σ conj(T(a, i))
    // W'(a, i), with W'(a, i) = W(i, a) so that the reference is the same
    Tensor t(L"t", bra{L"a_1"}, ket{L"i_1"});
    Tensor w(L"w", bra{L"a_1"}, ket{L"i_1"});
    REQUIRE(t.base_field() == Field::Complex);
    BTensorC Wt{btas::Range{nvirt, nocc}};
    for (size_t a = 0; a < nvirt; ++a)
      for (size_t i = 0; i < nocc; ++i) Wt(a, i) = W(i, a);
    pinned_tensor_yield<BTensorC> cyield;
    cyield.put(t, T);
    cyield.put(w, Wt);

    auto tadj = adjoint(ex<Tensor>(t));
    REQUIRE(tadj->is<Tensor>());
    REQUIRE(tadj->as<Tensor>().adjointed());
    REQUIRE_FALSE(tadj->as<Tensor>().kconjugated());
    REQUIRE(tadj->as<Tensor>().bra()[0].label() == L"i_1");
    REQUIRE(*conjugate(ex<Tensor>(t)) == *tadj);

    auto node = eval_node(tadj * ex<Tensor>(w));
    REQUIRE(node->op_type() == EvalOp::Product);
    auto const& an = node.left();
    REQUIRE(an.leaf());
    REQUIRE_FALSE(an->as_tensor().adjointed());
    REQUIRE(an->as_tensor().bra()[0].label() == L"a_1");
    REQUIRE(an->canon_transform().conj);
    REQUIRE(an->canon_transform().braket_swap);

    check_closed(node, cyield);
  }
}

TEST_CASE("result_size_in_bytes_btas", "[eval_btas]") {
  using namespace sequant;
  using BTensorD = btas::Tensor<double>;

  BTensorD t{btas::Range{container::svector<std::size_t>{2, 3}}};
  ResultPtr r = eval_result<ResultTensorBTAS<BTensorD>>(std::move(t));
  REQUIRE(r->size_in_bytes() == 6 * sizeof(double));
}

TEST_CASE("eval_btas_annotation_tells_basis_instances_apart",
          "[eval_btas][basis]") {
  using namespace sequant;
  const Index a1(L"a_1");
  const std::vector<Index> idxs{a1, a1.replace_basis_instance(1),
                                a1.replace_basis_instance(2)};
  const auto annot =
      sequant::EvalExprBTAS::index_hash(idxs) | ranges::to<std::vector<long>>;
  CHECK(annot[0] != annot[1]);
  CHECK(annot[0] != annot[2]);
  CHECK(annot[1] != annot[2]);
}

TEST_CASE("eval_leaf_reordered_with_a_sign_btas", "[eval_btas]") {
  using namespace sequant;
  using BTensorD = btas::Tensor<double>;

  std::srand(2026);
  const size_t nocc = 2, nvirt = 3;
  auto yield_ = rand_tensor_yield<BTensorD>{nocc, nvirt};

  // an antisymmetric leaf whose bra holds two spaces: the canonical order of
  // the bundle is i_3, a_1, so the leaf as written is its negative
  const TensorSymmetries antisymm{.perm = Symmetry::Antisymm};
  auto written =
      ex<Tensor>(L"t", bra{L"a_1", L"i_3"}, ket{L"i_1", L"i_2"}, antisymm);
  auto sorted =
      ex<Tensor>(L"t", bra{L"i_3", L"a_1"}, ket{L"i_1", L"i_2"}, antisymm);
  // one layout for both: a_1, i_3, i_1, i_2
  auto const target = tidxs(written->as<Tensor>());
  auto eval_at = [&](ExprPtr const& expr) {
    return evaluate(eval_node(expr), target, yield_)->get<BTensorD>();
  };

  auto const t_written = eval_at(written);
  auto const t_sorted = eval_at(sorted);
  REQUIRE(t_written.range() == t_sorted.range());
  double norm = 0;
  auto s = t_sorted.begin();
  for (auto w = t_written.begin(); w != t_written.end(); ++w, ++s) {
    norm += *s * *s;
    CHECK(*w == Catch::Approx(-*s).margin(1e-12));
  }
  REQUIRE(norm > 0.1);

  // and under a contraction
  auto W = ex<Tensor>(L"W", bra{L"i_1", L"i_2"}, ket{L"a_1", L"i_3"},
                      TensorSymmetries{.perm = Symmetry::Nonsymm});
  auto scalar_of = [&](ExprPtr const& expr) {
    return evaluate(eval_node(expr), yield_)->get<double>();
  };
  auto const e_written = scalar_of(written * W);
  auto const e_sorted = scalar_of(sorted * W);
  REQUIRE(std::abs(e_sorted) > 1e-3);
  CHECK(e_written == Catch::Approx(-e_sorted).margin(1e-12));
}

TEST_CASE("eval_cached_intermediate_of_reordered_leaf_btas", "[eval_btas]") {
  using namespace sequant;
  using BTensorD = btas::Tensor<double>;

  std::srand(2026);
  const size_t nocc = 2, nvirt = 3;
  auto yield_ = rand_tensor_yield<BTensorD>{nocc, nvirt};

  // the two spellings of eval_leaf_reordered_with_a_sign_btas: the leaf as
  // written is the negative of the sorted one, and their nodes hash alike
  const TensorSymmetries antisymm{.perm = Symmetry::Antisymm};
  const TensorSymmetries nonsymm{.perm = Symmetry::Nonsymm};
  auto written =
      ex<Tensor>(L"t", bra{L"a_1", L"i_3"}, ket{L"i_1", L"i_2"}, antisymm);
  auto sorted =
      ex<Tensor>(L"t", bra{L"i_3", L"a_1"}, ket{L"i_1", L"i_2"}, antisymm);
  auto scalar_of = [&](ExprPtr const& expr) {
    return evaluate(eval_node(expr), yield_)->get<double>();
  };
  // evaluates both expressions with one cache, so that an intermediate of the
  // first is the second's if their nodes hash alike
  auto with_shared_cache = [&](ExprPtr const& first, ExprPtr const& second) {
    std::vector nodes{eval_node(first), eval_node(second)};
    auto cache = cache_manager(nodes);
    auto const v1 = evaluate(nodes[0], yield_, cache)->get<double>();
    auto const v2 = evaluate(nodes[1], yield_, cache)->get<double>();
    return std::pair{v1, v2};
  };

  SECTION("a product") {
    auto W =
        ex<Tensor>(L"W", bra{L"i_1", L"i_2"}, ket{L"i_3", L"a_2"}, nonsymm);
    auto V = ex<Tensor>(L"V", bra{L"a_2"}, ket{L"a_1"}, nonsymm);
    // the nodes of the two t W have one hash and opposite phases
    auto const n_sorted = eval_node(sorted * W * V);
    auto const n_written = eval_node(written * W * V);
    REQUIRE(n_sorted.left()->hash_value() == n_written.left()->hash_value());
    REQUIRE(n_sorted.left()->canon_phase() == -n_written.left()->canon_phase());

    auto const e = scalar_of(sorted * W * V);
    REQUIRE(std::abs(e) > 1e-3);
    for (bool sorted_first : {true, false}) {
      auto const [e1, e2] =
          sorted_first ? with_shared_cache(sorted * W * V, written * W * V)
                       : with_shared_cache(written * W * V, sorted * W * V);
      CHECK(e1 == Catch::Approx(sorted_first ? e : -e).margin(1e-12));
      CHECK(e2 == Catch::Approx(sorted_first ? -e : e).margin(1e-12));
    }
  }

  SECTION("a sum") {
    auto Y =
        ex<Tensor>(L"Y", bra{L"a_1", L"i_3"}, ket{L"i_1", L"i_2"}, nonsymm);
    auto Z =
        ex<Tensor>(L"Z", bra{L"i_1", L"i_2"}, ket{L"a_1", L"i_3"}, nonsymm);
    // the two sums differ in the sign of a summand, hence in value
    REQUIRE(eval_node((sorted + Y) * Z).left()->hash_value() !=
            eval_node((written + Y) * Z).left()->hash_value());

    auto const t = scalar_of(sorted * Z);
    auto const y = scalar_of(Y * Z);
    REQUIRE(std::abs(t) > 1e-3);
    for (bool sorted_first : {true, false}) {
      auto const [e1, e2] =
          sorted_first ? with_shared_cache((sorted + Y) * Z, (written + Y) * Z)
                       : with_shared_cache((written + Y) * Z, (sorted + Y) * Z);
      CHECK(e1 == Catch::Approx(sorted_first ? y + t : y - t).margin(1e-12));
      CHECK(e2 == Catch::Approx(sorted_first ? y - t : y + t).margin(1e-12));
    }
  }
}

TEST_CASE("eval_ordered_reordered_leaf_btas", "[eval_btas]") {
  using namespace sequant;
  using BTensorD = btas::Tensor<double>;

  std::srand(2026);
  const size_t nocc = 2, nvirt = 3;
  auto yield_ = rand_tensor_yield<BTensorD>{nocc, nvirt};

  // the two spellings of eval_leaf_reordered_with_a_sign_btas as roots of one
  // schedule: the leaf and t W are one value each, read with opposite signs
  const TensorSymmetries antisymm{.perm = Symmetry::Antisymm};
  const TensorSymmetries nonsymm{.perm = Symmetry::Nonsymm};
  auto written =
      ex<Tensor>(L"t", bra{L"a_1", L"i_3"}, ket{L"i_1", L"i_2"}, antisymm);
  auto sorted =
      ex<Tensor>(L"t", bra{L"i_3", L"a_1"}, ket{L"i_1", L"i_2"}, antisymm);
  auto W = ex<Tensor>(L"W", bra{L"i_1", L"i_2"}, ket{L"i_3", L"a_2"}, nonsymm);
  auto V = ex<Tensor>(L"V", bra{L"a_2"}, ket{L"a_1"}, nonsymm);

  auto const e = evaluate(eval_node(sorted * W * V), yield_)->get<double>();
  REQUIRE(std::abs(e) > 1e-3);

  BatchPolicy policy;
  policy.scheduler = BatchScheduler::ordered;
  for (bool sorted_first : {true, false}) {
    std::vector nodes{eval_node((sorted_first ? sorted : written) * W * V),
                      eval_node((sorted_first ? written : sorted) * W * V)};
    REQUIRE(nodes[0].left()->hash_value() == nodes[1].left()->hash_value());
    auto cache = cache_manager(nodes);
    auto const results = evaluate_each(nodes, policy, yield_, cache);
    REQUIRE(results.size() == 2);
    CHECK(results[0]->get<double>() ==
          Catch::Approx(sorted_first ? e : -e).margin(1e-12));
    CHECK(results[1]->get<double>() ==
          Catch::Approx(sorted_first ? -e : e).margin(1e-12));
  }
}

TEST_CASE("eval_adjoint_of_reordered_leaf_btas", "[eval_btas]") {
  using namespace sequant;
  using BTensorD = btas::Tensor<double>;

  std::srand(2026);
  const size_t nocc = 2, nvirt = 3;
  auto yield_ = rand_tensor_yield<BTensorD>{nocc, nvirt};

  // the adjoints of the two spellings of eval_leaf_reordered_with_a_sign_btas
  // differ by the sign their operands do. An adjointed leaf is a leaf here:
  // its '⁺' is decoded into the leaf's transform ({conj, braket_swap}, see
  // EvalExpr::leaf_transform) and no Adjoint node is minted, so the two
  // spellings store one spelling in one layout and are one value, read with
  // opposite signs
  auto adjoint_of = [](std::initializer_list<std::wstring> bra_labels) {
    Tensor t(L"t", bra(bra_labels), ket{L"i_1", L"i_2"}, Symmetry::Antisymm,
             BraKetSymmetry::Nonsymm, ColumnSymmetry::Symm);
    REQUIRE(t.adjoint() == 1);
    return ex<Tensor>(std::move(t));
  };
  auto written = adjoint_of({L"a_1", L"i_3"});
  auto sorted = adjoint_of({L"i_3", L"a_1"});
  auto W = ex<Tensor>(L"W", bra{L"a_1", L"i_3"}, ket{L"i_1", L"i_2"},
                      TensorSymmetries{.perm = Symmetry::Nonsymm});
  for (auto const& spelling : {written, sorted}) {
    auto const leaf = eval_node(spelling);
    REQUIRE(leaf.leaf());
    REQUIRE(leaf->leaf_transform().conj);
    REQUIRE(leaf->leaf_transform().braket_swap);
  }
  REQUIRE(eval_node(written)->hash_value() == eval_node(sorted)->hash_value());
  REQUIRE(eval_node(written)->annot() == eval_node(sorted)->annot());
  REQUIRE(eval_node(written)->leaf_phase() == -eval_node(sorted)->leaf_phase());

  auto scalar_of = [&](ExprPtr const& expr) {
    return evaluate(eval_node(expr), yield_)->get<double>();
  };
  auto const e = scalar_of(sorted * W);
  REQUIRE(std::abs(e) > 1e-3);
  CHECK(scalar_of(written * W) == Catch::Approx(-e).margin(1e-12));

  // each spelling twice, so that every node is a value of the cache or of the
  // schedule; a root of a schedule is the result of an operation, hence the
  // scalar (the node that applies it carries the transform of its leaf)
  auto const two = ex<Constant>(2);
  for (bool ordered : {false, true})
    for (bool sorted_first : {true, false}) {
      CAPTURE(ordered, sorted_first);
      std::vector nodes{eval_node(two * (sorted_first ? sorted : written)),
                        eval_node(two * (sorted_first ? written : sorted)),
                        eval_node(two * (sorted_first ? sorted : written)),
                        eval_node(two * (sorted_first ? written : sorted))};
      REQUIRE_FALSE(nodes[0].leaf());
      REQUIRE(nodes[0]->hash_value() == nodes[1]->hash_value());
      REQUIRE(nodes[0]->canon_phase() == -nodes[1]->canon_phase());
      auto cache = cache_manager(nodes);
      BatchPolicy policy;
      if (ordered) policy.scheduler = BatchScheduler::ordered;
      auto const results = evaluate_each(nodes, policy, yield_, cache);
      for (int k : {0, 1}) {
        // one layout for both, that of the stored spelling
        auto const& s =
            results[sorted_first ? k * 2 : k * 2 + 1]->get<BTensorD>();
        auto const& w =
            results[sorted_first ? k * 2 + 1 : k * 2]->get<BTensorD>();
        REQUIRE(s.range() == w.range());
        double norm = 0;
        auto si = s.begin();
        for (auto wi = w.begin(); wi != w.end(); ++wi, ++si) {
          norm += *si * *si;
          CHECK(*wi == Catch::Approx(-*si).margin(1e-12));
        }
        REQUIRE(norm > 0.1);
      }
    }
}

TEST_CASE("eval_inlined_equation_phase_btas", "[eval_btas][inline]") {
  using namespace sequant;
  using BTensorD = btas::Tensor<double>;
  using Labels = std::initializer_list<std::wstring>;

  std::srand(2026);
  const size_t nocc = 3, nvirt = 4;
  auto yield_ = rand_tensor_yield<BTensorD>{nocc, nvirt};
  const TensorSymmetries antisymm{.perm = Symmetry::Antisymm};
  const TensorSymmetries nonsymm{.perm = Symmetry::Nonsymm};

  // the scalar roots of a system, alone, with one cache and as one schedule,
  // against \p expected
  auto check = [&](container::svector<ResultExpr> const& sys,
                   std::array<double, 2> const& expected) {
    auto const res = binarize<EvalExprBTAS>(sys);
    std::vector<EvalNode<EvalExprBTAS>> nodes;
    for (auto const& r : res.roots())
      if (r.get()->is_scalar()) nodes.push_back(r.get());
    REQUIRE(nodes.size() == 2);
    // the two consumers are one canonical value, of opposite phases
    REQUIRE(nodes[0].left()->hash_value() == nodes[1].left()->hash_value());
    REQUIRE(nodes[0].left()->canon_phase() == -nodes[1].left()->canon_phase());
    auto cache = cache_manager(nodes);
    BatchPolicy ordered;
    ordered.scheduler = BatchScheduler::ordered;
    auto ordered_cache = cache_manager(nodes);
    auto const scheduled = evaluate_each(nodes, ordered, yield_, ordered_cache);
    for (std::size_t k : {0, 1}) {
      CAPTURE(k);
      CHECK(evaluate(nodes[k], yield_)->get<double>() ==
            Catch::Approx(expected[k]).margin(1e-10));
      CHECK(evaluate(nodes[k], yield_, cache)->get<double>() ==
            Catch::Approx(expected[k]).margin(1e-10));
      CHECK(scheduled[k]->get<double>() ==
            Catch::Approx(expected[k]).margin(1e-10));
    }
  };
  auto scalar_of = [&](ExprPtr const& expr) {
    return evaluate(eval_node(expr), yield_)->get<double>();
  };

  SECTION("a tensor equation read with its head's labels permuted") {
    // I is antisymmetric, so I{a_2,a_1;...} is its negative: the inlined
    // subtrees have one hash and opposite phases, and the head, as written,
    // carries that sign into the network of the consumer
    auto antisymmetric = [&](ExprPtr const& t, std::size_t n01,
                             std::size_t n23) {
      btas::Range const range{n01, n01, n23, n23};
      BTensorD r{range}, a{range};
      for (auto& x : r) x = double(std::rand()) / RAND_MAX - 0.5;
      for (auto const& x : range)
        a(x[0], x[1], x[2], x[3]) =
            r(x[0], x[1], x[2], x[3]) - r(x[1], x[0], x[2], x[3]) -
            r(x[0], x[1], x[3], x[2]) + r(x[1], x[0], x[3], x[2]);
      yield_.set_leaf(t->as<Tensor>(),
                      eval_result<ResultTensorBTAS<BTensorD>>(a));
    };
    auto I = [&](Labels b) {
      return ex<Tensor>(L"I", bra(b), ket{L"i_1", L"i_2"}, antisymm);
    };
    auto u =
        ex<Tensor>(L"u", bra{L"a_1", L"a_2"}, ket{L"a_3", L"a_4"}, antisymm);
    auto v =
        ex<Tensor>(L"v", bra{L"a_3", L"a_4"}, ket{L"i_1", L"i_2"}, antisymm);
    antisymmetric(u, nvirt, nvirt);
    antisymmetric(v, nvirt, nocc);
    auto W =
        ex<Tensor>(L"W", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_5"}, nonsymm);
    auto Z = ex<Tensor>(L"Z", bra{L"a_5"}, ket{L"a_2"}, nonsymm);

    auto const e = scalar_of(u * v * W * Z);
    REQUIRE(std::abs(e) > 1e-3);
    Labels const a12{L"a_1", L"a_2"}, a21{L"a_2", L"a_1"};
    for (bool as_defined_first : {true, false}) {
      CAPTURE(as_defined_first);
      Labels const first = as_defined_first ? a12 : a21;
      Labels const second = as_defined_first ? a21 : a12;
      check({ResultExpr(I({L"a_1", L"a_2"})->as<Tensor>(), u * v),
             ResultExpr(Variable(L"R1"), I(first) * W * Z),
             ResultExpr(Variable(L"R2"), I(second) * W * Z)},
            {as_defined_first ? e : -e, as_defined_first ? -e : e});
    }
  }

  SECTION("scalar equations that differ by a sign") {
    // the two t W have one hash and opposite phases (see
    // eval_cached_intermediate_of_reordered_leaf_btas), and a scalar is no
    // factor of the network of its consumer
    auto t = [&](Labels b) {
      return ex<Tensor>(L"t", bra(b), ket{L"i_1", L"i_2"}, antisymm);
    };
    auto W =
        ex<Tensor>(L"W", bra{L"i_1", L"i_2"}, ket{L"a_1", L"i_3"}, nonsymm);
    auto X = ex<Tensor>(L"X", bra{L"a_2"}, ket{L"i_4"}, nonsymm);
    auto Y = ex<Tensor>(L"Y", bra{L"i_4"}, ket{L"a_3"}, nonsymm);
    auto Z = ex<Tensor>(L"Z", bra{L"a_3"}, ket{L"a_2"}, nonsymm);
    auto E = [](std::wstring label) { return ex<Variable>(label); };

    auto const e = scalar_of(t({L"a_1", L"i_3"}) * W) * scalar_of(X * Y * Z);
    REQUIRE(std::abs(e) > 1e-3);
    for (bool written_first : {true, false}) {
      CAPTURE(written_first);
      check({ResultExpr(Variable(L"E1"), t({L"a_1", L"i_3"}) * W),
             ResultExpr(Variable(L"E2"), t({L"i_3", L"a_1"}) * W),
             ResultExpr(Variable(L"R1"),
                        E(written_first ? L"E1" : L"E2") * X * Y * Z),
             ResultExpr(Variable(L"R2"),
                        E(written_first ? L"E2" : L"E1") * X * Y * Z)},
            {written_first ? e : -e, written_first ? -e : e});
    }
  }
}

TEST_CASE("eval_slot_alignment_btas", "[eval_btas]") {
  // a real-basis registry: a section below pins BraKetSymmetry::Symm, which
  // over the (default) complex basis no trait derives
  [[maybe_unused]] auto const real_basis_scope = scoped_real_field_context();
  using namespace sequant;
  using BTensorD = btas::Tensor<double>;
  using Labels = std::initializer_list<std::wstring>;

  std::srand(2026);
  const size_t nocc = 3, nvirt = 4;
  auto yield_ = rand_tensor_yield<BTensorD>{nocc, nvirt};
  // no tensor has a symmetry: the two orders of a_1, a_2 are different values
  auto tensor = [](std::wstring const& label, Labels b, Labels k) {
    return ex<Tensor>(label, bra(b), ket(k),
                      TensorSymmetries{.perm = Symmetry::Nonsymm});
  };
  Labels const a12{L"a_1", L"a_2"}, a21{L"a_2", L"a_1"}, i12{L"i_1", L"i_2"};
  auto g = [&](Labels b) { return tensor(L"g", b, i12); };
  auto h = [&](Labels b) { return tensor(L"h", b, i12); };
  auto const W = tensor(L"W", i12, a12);
  auto const X = tensor(L"X", {L"a_3"}, {L"i_3"});
  auto const Y = tensor(L"Y", {L"i_3"}, {L"a_3"});
  // (f W) (X Y): f W is an intermediate of the tree
  auto consumer = [&](ExprPtr const& f) {
    return eval_node(ex<Product>(
        ExprPtrList{ex<Product>(ExprPtrList{f, W}, Product::Flatten::No),
                    X * Y},
        Product::Flatten::No));
  };
  // two trees that differ in value evaluate with one cache as each does alone
  auto check_nodes = [&](EvalNode<EvalExprBTAS> const& n1,
                         EvalNode<EvalExprBTAS> const& n2) {
    std::vector nodes{n1, n2};
    std::array const alone{evaluate(nodes[0], yield_)->get<double>(),
                           evaluate(nodes[1], yield_)->get<double>()};
    REQUIRE(std::abs(alone[0] - alone[1]) > 1e-3);
    auto cache = cache_manager(nodes);
    for (std::size_t k : {0, 1})
      CHECK(evaluate(nodes[k], yield_, cache)->get<double>() ==
            Catch::Approx(alone[k]).margin(1e-10));
  };
  auto check = [&](ExprPtr const& f1, ExprPtr const& f2) {
    check_nodes(consumer(f1), consumer(f2));
  };

  SECTION("summands aligned differently") {
    check(g(a12) + h(a12), g(a12) + h(a21));
    check(g(a12) + h(a12) + g(a21), g(a12) + h(a21) + g(a21));
  }

  SECTION("factors that differ in the labels of their slots") {
    check(g(a12) + h(a12), g(a21) + h(a21));
    check(pow(g(a12), rational{3}), pow(g(a21), rational{3}));
  }

  SECTION("two factors that are results of operations") {
    // (p + q) (r + s) and (r + s) (p + q), contracted alike
    auto m = [&](std::wstring const& label, Labels b, Labels k) {
      return tensor(label, b, k);
    };
    auto pq = [&](Labels b, Labels k) { return m(L"p", b, k) + m(L"q", b, k); };
    auto rs = [&](Labels b, Labels k) { return m(L"r", b, k) + m(L"s", b, k); };
    auto pw = [&](std::wstring const& label, Labels b, Labels k, int e) {
      return pow(m(label, b, k), rational{e});
    };
    auto const Z = tensor(L"Z", {L"a_5"}, {L"a_1"});
    Labels const a1{L"a_1"}, a4{L"a_4"}, a5{L"a_5"};
    auto two = [&](ExprPtr const& f1, ExprPtr const& f2) {
      return eval_node(ex<Product>(
          ExprPtrList{ex<Product>(ExprPtrList{f1, f2}, Product::Flatten::No),
                      Z},
          Product::Flatten::No));
    };
    check_nodes(two(pq(a1, a4), rs(a4, a5)), two(rs(a1, a4), pq(a4, a5)));
    check_nodes(two(pw(L"p", a1, a4, 2), pw(L"q", a4, a5, 3)),
                two(pw(L"q", a1, a4, 3), pw(L"p", a4, a5, 2)));
  }

  SECTION("bra and ket of a factor exchanged by a bra-ket symmetry") {
    // f and e are symmetric matrices: the sums f e + q of the two trees are
    // one value, laid out a_1, a_2 in one and a_2, a_1 in the other, so a_1 is
    // the bra of one and the ket of the other
    auto symmetric = [&](std::wstring const& label, Labels b, Labels k) {
      auto t = ex<Tensor>(label, bra(b), ket(k),
                          TensorSymmetries{.perm = Symmetry::Nonsymm,
                                           .braket = BraKetSymmetry::Symm});
      BTensorD r{btas::Range{nvirt, nvirt}}, m{btas::Range{nvirt, nvirt}};
      for (auto& x : r) x = double(std::rand()) / RAND_MAX - 0.5;
      for (std::size_t c = 0; c < nvirt; ++c)
        for (std::size_t d = 0; d < nvirt; ++d) m(c, d) = r(c, d) + r(d, c);
      yield_.set_leaf(t->as<Tensor>(),
                      eval_result<ResultTensorBTAS<BTensorD>>(m));
      return t;
    };
    Labels const a1{L"a_1"}, a2{L"a_2"}, a6{L"a_6"};
    auto const Z = tensor(L"Z", a2, a1);
    auto with_Z = [&](ExprPtr const& f) {
      return eval_node(ex<Product>(
          ExprPtrList{ex<Product>(ExprPtrList{f, Z}, Product::Flatten::No),
                      X * Y},
          Product::Flatten::No));
    };
    check_nodes(with_Z(symmetric(L"f", a1, a6) * symmetric(L"e", a6, a2) +
                       tensor(L"q", a1, a2)),
                with_Z(symmetric(L"f", a6, a2) * symmetric(L"e", a1, a6) +
                       tensor(L"q", a2, a1)));
  }
}

namespace trs_numeric {

using Cplx = std::complex<double>;
using BT = btas::Tensor<Cplx>;
using Node = sequant::FullBinaryNode<sequant::EvalExprBTAS>;
using Extents = std::vector<std::size_t>;

constexpr std::size_t n_occ = 2, n_vir = 3, n_df = 3;
/// the general space [o↑ o↓ v↑ v↓] every Kramers mode of a master is over
constexpr std::size_t n_gen = 2 * (n_occ + n_vir);

/// the occupied and the virtual space with their Kramers flavours registered
/// as partners (i↑/i↓ and a↑/a↓, whose unions are i and a), the
/// density-fitting space Κ, and the leaf fold on (@p leaf_fold) or off
sequant::Context context(bool leaf_fold) {
  using namespace sequant;
  auto isr = mbpt::make_min_sr_spaces(mbpt::SpinConvention::None);
  mbpt::add_fermi_spin(*isr);
  mbpt::add_df_spaces(isr);
  Context ctx = get_default_context();
  ctx.set(isr);
  ctx.set(CanonicalizeOptions{
      .fold_kramers_eval_leaves =
          leaf_fold ? CanonicalizeOptions::FoldKramersEvalLeaves::Yes
                    : CanonicalizeOptions::FoldKramersEvalLeaves::No});
  return ctx;
}

/// where the slot of an index reads a mode of a master tensor: the range
/// [offset, offset + extent) of the general space (a union index reads its
/// two halves, up then down), or of the density-fitting space
struct Mode {
  std::size_t offset, extent;
  bool df;
};

Mode mode_of(sequant::Index const& ix) {
  auto const isr = sequant::get_default_context().index_basis_registry();
  auto const is = [&](wchar_t const* l) {
    return ix.space() == isr->retrieve_space(l);
  };
  if (is(L"i")) return {0, 2 * n_occ, false};
  if (is(L"i↑")) return {0, n_occ, false};
  if (is(L"i↓")) return {n_occ, n_occ, false};
  if (is(L"a")) return {2 * n_occ, 2 * n_vir, false};
  if (is(L"a↑")) return {2 * n_occ, n_vir, false};
  if (is(L"a↓")) return {2 * n_occ + n_vir, n_vir, false};
  if (is(L"Κ")) return {0, n_df, true};
  throw std::runtime_error("trs_numeric: the space of " +
                           sequant::toUtf8(ix.full_label()) + " (" +
                           sequant::to_string(ix.space()) + ")");
}

/// the time-reversal partner of coordinate @p c of the general space, and
/// whether @p c is in an up half
std::pair<std::size_t, bool> partner(std::size_t c) {
  if (c < n_occ) return {c + n_occ, true};
  if (c < 2 * n_occ) return {c - n_occ, false};
  auto const v = c - 2 * n_occ;
  if (v < n_vir) return {c + n_vir, true};
  return {c - n_vir, false};
}

Extents extents_of(BT const& t) {
  Extents e;
  for (std::size_t m = 0; m != t.range().rank(); ++m)
    e.push_back(t.range().extent(m));
  return e;
}

/// calls @p f(x, ordinal) for every (row-major) multi-index x of @p extents
template <typename F>
void for_each_index(Extents const& extents, F&& f) {
  std::size_t total = 1;
  for (auto e : extents) total *= e;
  Extents x(extents.size(), 0);
  for (std::size_t ord = 0; ord != total; ++ord) {
    f(x, ord);
    for (std::size_t m = extents.size(); m-- != 0;) {
      if (++x[m] != extents[m]) break;
      x[m] = 0;
    }
  }
}

std::size_t ordinal_of(Extents const& extents, Extents const& x) {
  std::size_t o = 0;
  for (std::size_t m = 0; m != extents.size(); ++m) o = o * extents[m] + x[m];
  return o;
}

/// conj(T M), T acting on each mode flagged in @p on: (T v)[↓ k] = v[↑ k],
/// (T v)[↑ k] = -v[↓ k] (the convention T up = down, T down = -up)
BT time_reversal(BT const& m, std::vector<bool> const& on) {
  auto const ext = extents_of(m);
  BT out{m.range()};
  for_each_index(ext, [&](Extents const& x, std::size_t ord) {
    Extents y = x;
    bool negate = false;
    for (std::size_t k = 0; k != ext.size(); ++k) {
      if (!on[k]) continue;
      auto const [p, up] = partner(x[k]);
      y[k] = p;
      if (up) negate = !negate;
    }
    auto const v = std::conj(m.data()[ordinal_of(ext, y)]);
    out.data()[ord] = negate ? -v : v;
  });
  return out;
}

/// @p m with its modes @p a and @p b exchanged
BT exchanged(BT const& m, std::size_t a, std::size_t b) {
  auto const ext = extents_of(m);
  BT out{m.range()};
  for_each_index(ext, [&](Extents const& x, std::size_t ord) {
    Extents y = x;
    std::swap(y[a], y[b]);
    out.data()[ord] = m.data()[ordinal_of(ext, y)];
  });
  return out;
}

BT combined(BT const& a, BT const& b, Cplx fa, Cplx fb) {
  BT out{a.range()};
  for (std::size_t k = 0; k != a.size(); ++k)
    out.data()[k] = fa * a.data()[k] + fb * b.data()[k];
  return out;
}

double max_abs(BT const& t) {
  double r = 0;
  for (auto const& x : t) r = std::max(r, std::abs(x));
  return r;
}

double max_diff(BT const& a, BT const& b) {
  REQUIRE(extents_of(a) == extents_of(b));
  double r = 0;
  for (std::size_t k = 0; k != a.size(); ++k)
    r = std::max(r, std::abs(a.data()[k] - b.data()[k]));
  return r;
}

/// The leaf provider: every tensor label (with its shape) has a random
/// complex master over the general space (and the density-fitting space),
/// time-reversal symmetric -- M = conj(T M), T on every Kramers mode that is
/// not Kramers-blind (the projection (M + conj(T M))/2 of a random tensor;
/// an even number of such modes, else M = 0) -- and with the declared slot
/// symmetries: antisymmetric bundles (of two slots), a Hermitian bra-ket
/// exchange, and a Kramers-blind slot, whose down half repeats the up half.
/// A leaf is served as the block of its master its slots select.
struct Leaves {
  /// whether slot @p slot of the tensor labeled @p label is Kramers-blind
  std::function<bool(std::wstring_view, std::size_t)> blind =
      [](std::wstring_view, std::size_t) { return false; };
  mutable std::map<std::wstring, BT> masters;
  mutable std::mt19937 rng{20261202};

  BT const& master(sequant::Tensor const& t) const {
    using namespace sequant;
    std::size_t const nb = t.bra_rank(), nk = t.ket_rank(), na = t.aux_rank();
    std::wstring key = std::wstring(t.label()) + L"/" + std::to_wstring(nb) +
                       L"," + std::to_wstring(nk) + L"," + std::to_wstring(na);
    std::vector<bool> df;
    for (Index const& ix : t.const_slots()) {
      df.push_back(mode_of(ix).df);
      key += df.back() ? L"K" : L"g";
    }
    if (auto const it = masters.find(key); it != masters.end())
      return it->second;
    Extents ext;
    for (bool d : df) ext.push_back(d ? n_df : n_gen);
    BT m{btas::Range{ext}};
    std::uniform_real_distribution<double> u(-0.5, 0.5);
    for (auto& x : m) x = Cplx(u(rng), u(rng));
    // the time-reversal symmetry over the Kramers modes that are not blind
    std::vector<bool> on, blind_modes;
    std::size_t n_on = 0;
    for (std::size_t k = 0; k != df.size(); ++k) {
      blind_modes.push_back(!df[k] && blind(t.label(), k));
      on.push_back(!df[k] && !blind_modes.back());
      n_on += on.back();
    }
    REQUIRE(n_on % 2 == 0);
    m = combined(m, time_reversal(m, on), 0.5, 0.5);
    if (t.symmetry() == Symmetry::Antisymm) {
      REQUIRE(nb <= 2);
      REQUIRE(nk <= 2);
      if (nb == 2) m = combined(m, exchanged(m, 0, 1), 0.5, -0.5);
      if (nk == 2) m = combined(m, exchanged(m, nb, nb + 1), 0.5, -0.5);
    }
    if (t.braket_symmetry() == BraKetSymmetry::Conjugate ||
        t.braket_symmetry() == BraKetSymmetry::AntiConjugate) {
      // Hermitian: M = conj(M) with bra and ket exchanged; anti-Hermitian:
      // M = -conj(M) with bra and ket exchanged
      REQUIRE(nb == nk);
      BT swapped = m;
      for (std::size_t k = 0; k != nb; ++k)
        swapped = exchanged(swapped, k, nb + k);
      for (auto& x : swapped) x = std::conj(x);
      m = combined(
          m, swapped, 0.5,
          t.braket_symmetry() == BraKetSymmetry::Conjugate ? 0.5 : -0.5);
    }
    // a blind mode: the down half repeats the up half
    for (std::size_t k = 0; k != df.size(); ++k) {
      if (!blind_modes[k]) continue;
      BT b = m;
      for_each_index(ext, [&](Extents const& x, std::size_t ord) {
        auto const [p, up] = partner(x[k]);
        if (up) return;
        Extents y = x;
        y[k] = p;
        b.data()[ord] = m.data()[ordinal_of(ext, y)];
      });
      m = std::move(b);
    }
    return masters.emplace(key, std::move(m)).first->second;
  }

  /// the block of the master of @p t its slots select, in its slot order
  BT slice(sequant::Tensor const& t) const {
    auto const& m = master(t);
    auto const mext = extents_of(m);
    std::vector<Mode> modes;
    Extents ext;
    for (Index const& ix : t.const_slots()) {
      modes.push_back(mode_of(ix));
      ext.push_back(modes.back().extent);
    }
    BT out{btas::Range{ext}};
    for_each_index(ext, [&](Extents const& x, std::size_t ord) {
      Extents y = x;
      for (std::size_t k = 0; k != x.size(); ++k) y[k] += modes[k].offset;
      out.data()[ord] = m.data()[ordinal_of(mext, y)];
    });
    return out;
  }

  sequant::ResultPtr operator()(
      sequant::meta::can_evaluate auto const& node) const {
    using namespace sequant;
    if (node->is_tensor()) {
      auto const& t = node->expr()->template as<Tensor>();
      REQUIRE_FALSE(t.adjointed());
      REQUIRE_FALSE(t.kconjugated());
      return eval_result<ResultTensorBTAS<BT>>(slice(t));
    }
    REQUIRE(node->is_constant());
    return eval_result<ResultScalar<Cplx>>(
        node->as_constant().template value<Cplx>());
  }
};

/// the base keys of the Kramers-union spaces, declared doublet axes
/// (BackendArrayOps::axis_doublet_shift): a batch loop over one of them
/// iterates blocks of its up half, each joined with its down partner block
std::set<std::wstring> doublet_spaces() { return {L"i", L"a"}; }

/// the array ops of the BTAS backend, with its time reversal (the eager
/// reference half exchange), the union spaces declared doublet axes
sequant::BackendArrayOps const& array_ops() {
  // the extents of every space: the time reversal checks an exchanged mode
  // against its whole space
  static auto const aops = sequant::make_btas_array_ops<BT>({{L"i↑", n_occ},
                                                             {L"i↓", n_occ},
                                                             {L"i", 2 * n_occ},
                                                             {L"a↑", n_vir},
                                                             {L"a↓", n_vir},
                                                             {L"a", 2 * n_vir},
                                                             {L"Κ", n_df}},
                                                            doublet_spaces());
  return aops;
}

/// the evaluation tree of @p e with the indices @p open kept open, the
/// time-reversal identity on (@p opts) or off
Node tree(sequant::ExprPtr const& e, sequant::IndexSet const& open,
          sequant::BinarizationOptions const& opts) {
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  return sequant::binarize<sequant::EvalExprBTAS>(e, open, opts);
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
}

/// the value of @p node in the layout @p layout, evaluated on its own (no
/// value shared with another tree)
sequant::ResultPtr own_value(Node const& node,
                             sequant::EvalExprBTAS::annot_t const& layout,
                             Leaves const& leaves) {
  auto cache = sequant::cache_manager(std::array{node},
                                      [](auto const&) { return false; });
  cache.set_array_ops(&array_ops());
  return sequant::evaluate(node, layout, leaves, cache);
}

/// a relation other than that of @p t: its first signed half exchange
/// unsigned, or else its first unsigned one signed, or else its sign flipped
sequant::CanonTransform wrong(sequant::CanonTransform t) {
  using sequant::HalfExchange;
  if (t.time_reversed) {
    for (auto& h : *t.time_reversed)
      if (h == HalfExchange::Signed) {
        h = HalfExchange::Unsigned;
        return t;
      }
    for (auto& h : *t.time_reversed)
      if (h == HalfExchange::Unsigned) {
        h = HalfExchange::Signed;
        return t;
      }
  }
  t.phase = static_cast<std::int8_t>(-t.phase);
  return t;
}

/// @p member (identity on) is one value with @p rep (identity on): read
/// through the one cache slot the two trees share, and from the array
/// stored for @p rep through its transform, it equals @p direct (the member
/// binarized with the identity off) to 1e-12; through a wrong relation it
/// does not
void check_shared(Node const& rep, Node const& member, Node const& direct,
                  Leaves const& leaves) {
  using namespace sequant;
  INFO("rep: " << toUtf8(rep->label())
               << " member: " << toUtf8(member->label()));
  REQUIRE(rep->hash_value() == member->hash_value());
  auto const& aops = array_ops();
  auto const ref = own_value(direct, direct->annot(), leaves);
  auto const& ref_t = ref->get<BT>();
  REQUIRE(max_abs(ref_t) > 0.05);
  // the two trees through one cache: the member reads the rep's slot
  {
    std::vector forest{rep, member};
    auto cache = cache_manager(forest);
    cache.set_array_ops(&aops);
    (void)evaluate(forest[0], forest[0]->annot(), leaves, cache);
    auto const got = evaluate(forest[1], direct->annot(), leaves, cache);
    CHECK(max_diff(got->get<BT>(), ref_t) < 1e-12);
  }
  // the array stored for the rep, read as the member
  auto const stored = convert_canon_orientation(
      rep, own_value(rep, rep->annot(), leaves), &aops);
  std::array<std::any, 2> const to_direct{member->annot(), direct->annot()};
  auto const read = read_canon_orientation(member, stored, &aops);
  CHECK(max_diff(read->permute(to_direct)->get<BT>(), ref_t) < 1e-12);
  auto const bad = detail::transform_result(
      member, stored, wrong(member->canon_transform()), &aops);
  CHECK(max_diff(bad->permute(to_direct)->get<BT>(), ref_t) >
        0.1 * max_abs(ref_t));
}

/// @p on (identity on) evaluates to the value of @p off (identity off)
void check_value(Node const& on, Node const& off, Leaves const& leaves) {
  auto const ref = own_value(off, off->annot(), leaves)->get<BT>();
  REQUIRE(max_abs(ref) > 0.05);
  CHECK(max_diff(own_value(on, off->annot(), leaves)->get<BT>(), ref) < 1e-12);
}

/// the tensor spelled @p s, time-reversal symmetric, with no other symmetry
sequant::ExprPtr T(std::wstring_view s) {
  using namespace sequant;
  auto const t = deserialize(s, {.def_perm_symm = Symmetry::Nonsymm,
                                 .def_braket_symm = BraKetSymmetry::Nonsymm,
                                 .def_col_symm = ColumnSymmetry::Nonsymm})
                     ->as<Tensor>();
  return ex<Tensor>(t.label(), bra(t.bra()), ket(t.ket()), aux(t.aux()),
                    Symmetry::Nonsymm, BraKetSymmetry::Nonsymm,
                    ColumnSymmetry::Nonsymm, KramersSymmetry::TimeReversal);
}

/// the tensor spelled @p s, time-reversal symmetric, with the bra-ket
/// symmetry @p bks and no other symmetry
sequant::ExprPtr TB(std::wstring_view s, sequant::BraKetSymmetry bks) {
  using namespace sequant;
  auto const t = deserialize(s, {.def_perm_symm = Symmetry::Nonsymm,
                                 .def_braket_symm = BraKetSymmetry::Nonsymm,
                                 .def_col_symm = ColumnSymmetry::Nonsymm})
                     ->as<Tensor>();
  return ex<Tensor>(t.label(), bra(t.bra()), ket(t.ket()), aux(t.aux()),
                    Symmetry::Nonsymm, bks, ColumnSymmetry::Nonsymm,
                    KramersSymmetry::TimeReversal);
}

sequant::ExprPtr P(std::initializer_list<std::wstring_view> factors) {
  sequant::container::svector<sequant::ExprPtr> fs;
  for (auto f : factors) fs.push_back(T(f));
  return sequant::ex<sequant::Product>(fs);
}

sequant::IndexSet indices(std::initializer_list<std::wstring_view> labels) {
  sequant::IndexSet result;
  for (auto l : labels) result.insert(sequant::Index(l));
  return result;
}

bool reversed(Node const& n) {
  return n->canon_transform().time_reversed.has_value();
}

/// the optimizer's batch annotations of the binarization of @p e (open
/// indices @p open, options @p opts): every product node carrying one of
/// @p axes is sliced on it as an external mode, the root opens the loops (a
/// contracted one over @p contracted_at_root, if given)
sequant::container::vector<sequant::NodeBatchAnnotation> external_axes(
    sequant::ExprPtr const& e, sequant::IndexSet const& open,
    sequant::BinarizationOptions const& opts,
    std::initializer_list<sequant::Index> axes,
    std::optional<sequant::Index> contracted_at_root = std::nullopt) {
  using namespace sequant;
  auto const plain = tree(e, open, opts);
  container::vector<NodeBatchAnnotation> out;
  auto walk = [&](auto&& self, Node const& n) -> void {
    if (n.leaf()) return;
    self(self, n.left());
    if (!n->is_unary_op()) self(self, n.right());
    if (!n->is_product()) return;
    NodeBatchAnnotation a;
    for (auto const& ix : axes)
      if (index_position(n, ix).has_value())
        a.axes.push_back({ix, BatchModeType::External});
    out.push_back(std::move(a));
  };
  walk(walk, plain);
  REQUIRE(!out.empty());
  // a loop over an index the root contracts opens at the root, as a
  // contracted loop
  if (contracted_at_root)
    out.back().axes = {{*contracted_at_root, BatchModeType::Contracted}};
  out.back().opened_here = out.back().axes;
  return out;
}

/// a node, for messages: its hash, whether it is reversed, its layout and
/// its spelling
std::string describe(Node const& n) {
  std::string out = std::to_string(n->hash_value()) +
                    (n->canon_transform().time_reversed ? " reversed [" : " [");
  for (auto const& ix : n->canon_indices())
    out += sequant::toUtf8(ix.full_label()) + " ";
  return out + "] " +
         sequant::toUtf8(sequant::io::serialization::to_string(n->expr()));
}

/// the extents of the spaces of the trs_numeric masters, by base key
std::map<std::wstring, std::size_t> space_extents() {
  return {{L"i↑", n_occ}, {L"i↓", n_occ},    {L"i", 2 * n_occ}, {L"a↑", n_vir},
          {L"a↓", n_vir}, {L"a", 2 * n_vir}, {L"Κ", n_df}};
}

/// the result of the ordered executor over @p forest, laid out as
/// @p layout, with the loops over the indices @p batchable accepts, in
/// batches of @p batch elements (one by default); @p assembles receives the
/// number of assemble steps of the run; the spaces @p doublets (base keys)
/// are declared doublet axes of the backend ops (none by default: a loop
/// over a union space slices contiguous blocks of it); @p halving, if
/// given, is installed on the cache (eval::SelfImageHalving)
sequant::ResultPtr evaluate_ordered_batched_result(
    sequant::container::svector<Node> const& forest,
    sequant::EvalExprBTAS::annot_t const& layout, Leaves const& leaves,
    std::function<bool(sequant::Index const&)> batchable,
    std::size_t* assembles = nullptr,
    std::function<std::size_t(sequant::Index const&)> batch = {},
    std::set<std::wstring> const& doublets = {},
    sequant::eval::SelfImageHalving* halving = nullptr) {
  using namespace sequant;
  BatchPolicy policy;
  policy.is_batchable_contracted_index = batchable;
  policy.is_batchable_external_index = std::move(batchable);
  std::function<std::size_t(Index const&)> const target =
      batch ? batch : [](Index const&) -> std::size_t { return 1; };
  policy.batch_target_size = target;
  eval::dryrun::SizeRegime regime;
  for (auto const& [k, e] : space_extents()) regime.space_extent[k] = e;
  eval::dryrun::CostModel const cm{regime};
  auto const rich = eval::compute_dag_boulevard(forest, cm, target);
  auto const legality = eval::analyze_legality(rich, forest, policy);
  auto const ordered = eval::build_ordered_schedule(
      rich, legality, policy, std::initializer_list<std::wstring>{});
  REQUIRE(eval::well_formed(ordered));
  auto aops = make_btas_array_ops<BT>(space_extents(), doublets);
  auto cache = CacheManager<Node>::empty();
  cache.set_array_ops(&aops);
  if (halving) cache.set_self_image_halving(halving);
  auto got = eval::evaluate_ordered_schedule(forest, ordered, rich, layout,
                                             leaves, cache, target);
  if (assembles) *assembles = eval::detail::ordered_op_counts().assembles;
  return got;
}

/// evaluate_ordered_batched_result of a tensor-valued forest
BT evaluate_ordered_batched(
    sequant::container::svector<Node> const& forest,
    sequant::EvalExprBTAS::annot_t const& layout, Leaves const& leaves,
    std::function<bool(sequant::Index const&)> batchable,
    std::size_t* assembles = nullptr,
    std::function<std::size_t(sequant::Index const&)> batch = {},
    std::set<std::wstring> const& doublets = {},
    sequant::eval::SelfImageHalving* halving = nullptr) {
  return evaluate_ordered_batched_result(forest, layout, leaves,
                                         std::move(batchable), assembles,
                                         std::move(batch), doublets, halving)
      ->get<BT>();
}

}  // namespace trs_numeric

TEST_CASE("eval_time_reversal_identity_btas", "[eval_btas][time-reversal]") {
  // Test 4 of the time-reversal identity: flat networks (BTAS evaluates no
  // tensor of tensors), evaluated with the identity on, every member read
  // through the value its family shares, against the member evaluated with
  // the identity off. The leaves are random, complex, time-reversal
  // symmetric (see trs_numeric::Leaves).
  using namespace sequant;
  using namespace trs_numeric;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  BinarizationOptions const on{.kramers_fold_intermediates = true};
  BinarizationOptions const off{};
  Leaves leaves;
  // the trees of @p e with the identity on and off
  auto const both_with = [&](ExprPtr const& e, IndexSet const& open,
                             BinarizationOptions const& o) {
    Node t_on = [&] {
      auto scope = set_scoped_default_context(context(true));
      return tree(e, open, o);
    }();
    Node t_off = [&] {
      auto scope = set_scoped_default_context(context(false));
      return tree(e, open, off);
    }();
    return std::pair{std::move(t_on), std::move(t_off)};
  };
  auto const both = [&](ExprPtr const& e, IndexSet const& open) {
    return both_with(e, open, on);
  };
  auto scope = set_scoped_default_context(context(true));

  SECTION("a family of mixed flavours, all four spellings") {
    auto const N1 = both(P({L"C{a_4;a_5}", L"t{a_5;i↑_1}", L"g{i_1;i↓_2;Κ_1}",
                            L"g{i_2;a_4;Κ_1}"}),
                         indices({L"i_1", L"i_2", L"i↑_1", L"i↓_2"}));
    auto const N2 = both(P({L"C{a_4;a_5}", L"t{a_5;i↓_1}", L"g{i_1;i↑_2;Κ_1}",
                            L"g{i_2;a_4;Κ_1}"}),
                         indices({L"i_1", L"i_2", L"i↓_1", L"i↑_2"}));
    auto const N3 = both(P({L"C{a_6;a_7}", L"t{a_7;i↑_3}", L"g{i_2;i↓_4;Κ_2}",
                            L"g{i_1;a_6;Κ_2}"}),
                         indices({L"i_1", L"i_2", L"i↑_3", L"i↓_4"}));
    auto const N4 = both(P({L"C{a_6;a_7}", L"t{a_7;i↓_3}", L"g{i_2;i↑_4;Κ_2}",
                            L"g{i_1;a_6;Κ_2}"}),
                         indices({L"i_1", L"i_2", L"i↓_3", L"i↑_4"}));
    CHECK(reversed(N1.first) != reversed(N2.first));
    auto const& rep = reversed(N1.first) ? N2 : N1;
    for (auto const* m : {&N1, &N2, &N3, &N4}) {
      if (m == &rep) continue;
      check_shared(rep.first, m->first, m->second, leaves);
    }
  }
  SECTION("a node that is its own image") {
    auto const S1 = both(P({L"g{i_1;i↓_2;Κ_1}", L"g{i_2;i↑_1;Κ_1}"}),
                         indices({L"i_1", L"i_2", L"i↑_1", L"i↓_2"}));
    auto const S2 = both(P({L"g{i_1;i↑_2;Κ_1}", L"g{i_2;i↓_1;Κ_1}"}),
                         indices({L"i_1", L"i_2", L"i↑_2", L"i↓_1"}));
    CHECK(S1.first->self_image());
    check_shared(S1.first, S2.first, S2.second, leaves);
    check_value(S1.first, S1.second, leaves);
  }
  SECTION("a leaf pair") {
    auto const X = both(T(L"g{i_1;i↑_1;Κ_1}"), {});
    auto const Y = both(T(L"g{i_1;i↓_2;Κ_1}"), {});
    REQUIRE(Y.first.leaf());
    CHECK(reversed(Y.first));
    check_shared(X.first, Y.first, Y.second, leaves);
  }
  SECTION("the Sum hoist-or-salt quartet") {
    auto const A = [](std::wstring const& x) {
      return P({L"f{a_2;" + x + L"}", L"k{" + x + L";a_3}"});
    };
    auto const B = [](std::wstring const& x) {
      return P({L"m{a_2;" + x + L"}", L"n{" + x + L";a_3}"});
    };
    auto const S = [&](std::wstring const& xa, std::wstring const& xb) {
      return both(ex<Sum>(ExprPtrList{A(xa), B(xb)}),
                  indices({L"a_2", L"a_3"}));
    };
    auto const S1 = S(L"a↑_1", L"a↑_1"), S2 = S(L"a↑_1", L"a↓_1"),
               S3 = S(L"a↓_1", L"a↑_1"), S4 = S(L"a↓_1", L"a↓_1");
    REQUIRE(S1.first->op_type() == EvalOp::Sum);
    CHECK(reversed(S4.first));
    check_shared(S1.first, S4.first, S4.second, leaves);
    auto const& rep = reversed(S2.first) ? S3 : S2;
    auto const& member = reversed(S2.first) ? S2 : S3;
    check_shared(rep.first, member.first, member.second, leaves);
  }
  SECTION("a Sum standing in a product") {
    auto const Q = [](std::wstring const& xa, std::wstring const& xb) {
      auto const s = ex<Sum>(
          ExprPtrList{P({L"f{a_2;" + xa + L"}", L"k{" + xa + L";a_3}"}),
                      P({L"m{a_2;" + xb + L"}", L"n{" + xb + L";a_3}"})});
      return ex<Product>(
          Product{1, ExprPtrList{s, T(L"Y{a_3;a_4}")}, Product::Flatten::No});
    };
    auto const open = indices({L"a_2", L"a_4"});
    auto const Q1 = both(Q(L"a↑_1", L"a↑_1"), open);
    auto const Q2 = both(Q(L"a↑_1", L"a↓_1"), open);
    auto const Q3 = both(Q(L"a↓_1", L"a↑_1"), open);
    auto const Q4 = both(Q(L"a↓_1", L"a↓_1"), open);
    REQUIRE(Q1.first->op_type() == EvalOp::Product);
    CHECK(reversed(Q4.first));
    check_shared(Q1.first, Q4.first, Q4.second, leaves);
    auto const& rep = reversed(Q2.first) ? Q3 : Q2;
    auto const& member = reversed(Q2.first) ? Q2 : Q3;
    check_shared(rep.first, member.first, member.second, leaves);
  }
  SECTION("Kramers-blind slots carry no sign") {
    // the plain occupied slots of the projector C are blind: its value does
    // not depend on their flavour (its master repeats the up half)
    leaves.blind = [](std::wstring_view label, std::size_t slot) {
      return label == L"C" && slot < 2;
    };
    BinarizationOptions blind_on = on;
    blind_on.kramers_blindness = {
        .blind_slot =
            [](Tensor const& t, std::size_t slot) {
              return t.label() == L"C" && slot < 2;
            },
        .erase_space =
            [](IndexSpace const& s) {
              if ((s.qns().to_int32() & mbpt::mask_v<mbpt::Spin>) == 0)
                return s;
              if (mbpt::to_spin(s.qns()) == mbpt::Spin::any) return s;
              return mbpt::make_spinalpha(Index(s, 1)).space();
            }};
    auto const H = [&](std::wstring const& i1, std::wstring const& i2,
                       std::wstring const& c) {
      return both_with(
          P({L"g{a_1;a_2}", L"C{" + i1 + L"," + i2 + L",a_1;" + c + L"}"}),
          indices({i1, i2, L"a_2", c}), blind_on);
    };
    auto const Hu = H(L"i↑_1", L"i↓_2", L"a↑_3");
    auto const Hd = H(L"i↑_1", L"i↓_2", L"a↓_3");
    auto const Hd2 = H(L"i↑_1", L"i↑_2", L"a↓_3");
    CHECK_FALSE(reversed(Hu.first));
    CHECK(reversed(Hd.first));
    check_shared(Hu.first, Hd.first, Hd.second, leaves);
    check_shared(Hu.first, Hd2.first, Hd2.second, leaves);
  }
  SECTION("an imaginary scale pins, a real one does not") {
    auto const X = [](std::wstring const& c) {
      return P({L"g{a_1;a_2}", L"C{a_1;" + c + L"}"});
    };
    auto const scaled = [&](Constant::scalar_type s, std::wstring const& c) {
      auto const sx =
          ex<Product>(Product{s, ExprPtrList{X(c)}, Product::Flatten::No});
      return ex<Product>(
          Product{1, ExprPtrList{sx, T(L"Y{a_2;a_4}")}, Product::Flatten::No});
    };
    auto const open_u = indices({L"a_4", L"a↑_3"});
    auto const open_d = indices({L"a_4", L"a↓_3"});
    Constant::scalar_type const i{0, 1};
    auto const iu = both(scaled(i, L"a↑_3"), open_u);
    auto const id = both(scaled(i, L"a↓_3"), open_d);
    // pinned: two values, each evaluated correctly
    CHECK(iu.first->hash_value() != id.first->hash_value());
    CHECK_FALSE(reversed(id.first));
    check_value(iu.first, iu.second, leaves);
    check_value(id.first, id.second, leaves);
    // the contraction under the scale is still one value
    check_shared(iu.first.left().left(), id.first.left().left(),
                 id.second.left().left(), leaves);
    auto const ru = both(scaled(2, L"a↑_3"), open_u);
    auto const rd = both(scaled(2, L"a↓_3"), open_d);
    check_shared(ru.first, rd.first, rd.second, leaves);
  }
  SECTION("an unsigned exchange") {
    // the union index i_3 kept open in the aux slots of both factors: its
    // two exchanges cancel their signs, value(X↓) = conj(S X↑) with S the
    // unsigned exchange of the halves of i_3
    auto const X = [](std::wstring const& f) {
      return P({L"f{a" + f + L"_1;;i_3}", L"k{a" + f + L"_1;;i_3}"});
    };
    auto const open = indices({L"i_3"});
    auto const up = both(X(L"↑"), open);
    auto const dn = both(X(L"↓"), open);
    REQUIRE(reversed(dn.first));
    REQUIRE(dn.first->canon_transform().time_reversed ==
            sequant::container::svector<HalfExchange>{HalfExchange::Unsigned});
    check_shared(up.first, dn.first, dn.second, leaves);
  }
  SECTION("Hermitian partners") {
    // the two partners of a Hermitian leaf are one stored spelling (the
    // time-reversal orientation before the up-row bra<->ket exchange), and
    // so the products holding them are one value
    auto const H = [](std::wstring_view s) {
      auto const t = T(s)->as<Tensor>();
      return ex<Tensor>(t.label(), bra(t.bra()), ket(t.ket()), aux(t.aux()),
                        Symmetry::Nonsymm, BraKetSymmetry::Conjugate,
                        ColumnSymmetry::Nonsymm, KramersSymmetry::TimeReversal);
    };
    for (auto const& [u, d] : {std::pair{L"f{i↑_1;a_2}", L"f{i↓_1;a_2}"},
                               std::pair{L"f{a_2;i↑_1}", L"f{a_2;i↓_1}"}}) {
      INFO(toUtf8(u) << " / " << toUtf8(d));
      auto const up = both(H(u), indices({L"i↑_1", L"a_2"}));
      auto const dn = both(H(d), indices({L"i↓_1", L"a_2"}));
      REQUIRE(up.first.leaf());
      REQUIRE_FALSE(reversed(up.first));
      REQUIRE(reversed(dn.first));
      check_shared(up.first, dn.first, dn.second, leaves);
    }
    auto const X = [&](std::wstring const& f) {
      return ex<Product>(
          ExprPtrList{H(L"f{i" + f + L"_1;a_2}"), H(L"k{a_2;a_3}")});
    };
    auto const up = both(X(L"↑"), indices({L"i↑_1", L"a_3"}));
    auto const dn = both(X(L"↓"), indices({L"i↓_1", L"a_3"}));
    REQUIRE_FALSE(reversed(up.first));
    REQUIRE(reversed(dn.first));
    check_shared(up.first, dn.first, dn.second, leaves);
  }
  SECTION("a conjugation hoisted over a reversed product") {
    // both factors K-conjugated over a real basis (each read as the
    // elementwise conjugate of its stored array): the product hoists the
    // conjugation, its stored array being the product of the bare spellings;
    // the down spelling is read as the time reversal of the up one, with the
    // conjugation on top
    auto const starred = [](std::wstring_view s) {
      auto const t = T(s)->as<Tensor>();
      Tensor u(t.label(), bra(t.bra()), ket(t.ket()), aux(t.aux()),
               TensorSymmetries{.perm = Symmetry::Nonsymm,
                                .braket = BraKetSymmetry::Nonsymm,
                                .conjugation_parity = ConjugationParity::None,
                                .column = ColumnSymmetry::Nonsymm,
                                .kramers = KramersSymmetry::TimeReversal});
      REQUIRE(u.kconjugate() == 1);
      REQUIRE(u.kconjugated());
      return ex<Tensor>(std::move(u));
    };
    // the tree of t꙳{a_2;i f_1} g꙳{i f_1;a_3} over the real basis, the
    // identity on or off
    auto const X = [&](std::wstring const& f, bool fold) {
      auto scope = set_scoped_default_context(context(fold));
      auto real = sequant::tests::scoped_real_basis();
      auto const e = ex<Product>(ExprPtrList{starred(L"t{a_2;i" + f + L"_1}"),
                                             starred(L"g{i" + f + L"_1;a_3}")});
      return tree(e, indices({L"a_2", L"a_3"}), fold ? on : off);
    };
    std::pair const up{X(L"↑", true), X(L"↑", false)};
    std::pair const dn{X(L"↓", true), X(L"↓", false)};
    REQUIRE(reversed(up.first) != reversed(dn.first));
    auto const& rep = reversed(up.first) ? dn : up;
    auto const& member = reversed(up.first) ? up : dn;
    CHECK(member.first->canon_transform().conj);
    CHECK(rep.first->canon_transform().conj);
    for (auto const* leaf : {&member.first.left(), &member.first.right()}) {
      CHECK(reversed(*leaf));
      CHECK((*leaf)->canon_transform().conj);
      CHECK_FALSE((*leaf)->as_tensor().kconjugated());
    }
    auto real = sequant::tests::scoped_real_basis();
    check_shared(rep.first, member.first, member.second, leaves);
    check_value(rep.first, rep.second, leaves);
  }
  SECTION("relabeled twins") {
    // the twins of twins_whose_composites_carry_the_swapped_externals, flat:
    // the second is the first with i_1 and i_2 exchanged
    auto const open = indices({L"i_1", L"i_2", L"a_1", L"a_2"});
    auto const F1 = both(P({L"f{i_1;i_3}", L"t{a_1,a_2;i_3,i_2}"}), open);
    auto const F2 = both(P({L"f{i_2;i_3}", L"t{a_1,a_2;i_3,i_1}"}), open);
    check_shared(F1.first, F2.first, F2.second, leaves);
  }
}

TEST_CASE("eval_antihermitian_uprow_leaf_values_btas",
          "[eval_btas][time-reversal]") {
  // The value of an anti-Hermitian Kramers leaf read through a sign
  // (review round 9, check 1). X is an anti-Hermitian, time-reversal
  // symmetric leaf C with a down-flavoured bra slot and Y its up-row partner
  // (the bundles exchanged): one stored value. X and Y are each evaluated in
  // a product with F, the two through one cache, and compared with the
  // products contracted by hand from explicit data: random, complex,
  // time-reversal symmetric and anti-Hermitian (trs_numeric::Leaves). Two
  // leaves: C{a↓_1,i↑_1;a↑_2,i↑_2}, whose image has more down slots, so the
  // up-row exchange takes it to Y's spelling, read through {-1, conj, swap}
  // (anti-Hermitian: C{b;a} = -conj C{a;b}; its network carries the leaf
  // phase +1, the -1 its re-marking consumes being the transform's); and
  // C{a↓_1;a↑_2}, which the time reversal orients instead. BTAS evaluates no
  // tensor of tensors, so the composite of the production leaf
  // C{a↓;a↑<i↑>} is left out: the up-row exchange of an anti-Hermitian leaf
  // does not depend on it.
  using namespace sequant;
  using namespace trs_numeric;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto scope = set_scoped_default_context(context(true));
  BinarizationOptions const on{.kramers_fold_intermediates = true};
  Leaves leaves;
  auto const A = [](std::wstring_view sp) {
    return TB(sp, BraKetSymmetry::AntiConjugate);
  };
  auto const N = [](std::wstring_view sp) {
    return TB(sp, BraKetSymmetry::Nonsymm);
  };
  // the extent of the space of @p ix
  auto const extent = [](Index const& ix) { return mode_of(ix).extent; };
  // P(rows, frows) = sum_cols C(rows, cols) F(cols, frows), C's slots its
  // rows then its columns, F's the columns then its own open indices, in the
  // layout of @p p's canon indices
  auto const by_hand = [&](Node const& p, BT const& c, BT const& f,
                           std::vector<Index> const& rows,
                           std::vector<Index> const& cols,
                           std::vector<Index> const& frows) {
    auto const& ix = p->canon_indices();
    std::vector<Index> open = rows;
    open.insert(open.end(), frows.begin(), frows.end());
    REQUIRE(ix.size() == open.size());
    std::vector<std::size_t> at;  // the position of each open index in p
    Extents pext;
    for (Index const& i : ix) pext.push_back(extent(i));
    for (Index const& r : open) {
      auto const it = std::ranges::find(ix, r);
      REQUIRE(it != ix.end());
      at.push_back(static_cast<std::size_t>(std::distance(ix.begin(), it)));
    }
    Extents oext, cext;
    for (Index const& r : open) oext.push_back(extent(r));
    for (Index const& k : cols) cext.push_back(extent(k));
    std::size_t const nr = rows.size();
    BT out{btas::Range{pext}};
    for_each_index(oext, [&](Extents const& ox, std::size_t) {
      Cplx v = 0;
      for_each_index(cext, [&](Extents const& kx, std::size_t) {
        Extents cx(ox.begin(), ox.begin() + nr);
        cx.insert(cx.end(), kx.begin(), kx.end());
        Extents fx = kx;
        fx.insert(fx.end(), ox.begin() + nr, ox.end());
        v += c.data()[ordinal_of(extents_of(c), cx)] *
             f.data()[ordinal_of(extents_of(f), fx)];
      });
      Extents px(ox.size());
      for (std::size_t k = 0; k != ox.size(); ++k) px[at[k]] = ox[k];
      out.data()[ordinal_of(pext, px)] = v;
    });
    return out;
  };
  // X, Y, the F of each and their open (row) and contracted (column) indices
  auto const run = [&](std::wstring_view xs, std::wstring_view ys,
                       std::wstring_view f1s, std::wstring_view f2s,
                       std::vector<Index> const& xrows,
                       std::vector<Index> const& yrows,
                       std::vector<Index> const& frows,
                       std::optional<CanonTransform> const& x_read) {
    auto const X = A(xs), Y = A(ys), F1 = N(f1s), F2 = N(f2s);
    IndexSet open1(xrows.begin(), xrows.end()),
        open2(yrows.begin(), yrows.end());
    open1.insert(frows.begin(), frows.end());
    open2.insert(frows.begin(), frows.end());
    auto const P1 =
        tree(ex<Product>(ExprPtrList{X, F1}, Product::Flatten::No), open1, on);
    auto const P2 =
        tree(ex<Product>(ExprPtrList{Y, F2}, Product::Flatten::No), open2, on);
    auto const c_leaf = [](Node const& p) -> Node const& {
      REQUIRE_FALSE(p.leaf());
      return p.left()->is_tensor() && p.left()->as_tensor().label() == L"C"
                 ? p.left()
                 : p.right();
    };
    auto const& x = c_leaf(P1);
    auto const& y = c_leaf(P2);
    auto const& xt = x->canon_transform();
    INFO("X read through phase "
         << int(xt.phase) << " conj " << xt.conj << " swap " << xt.braket_swap
         << " time-reversed " << xt.time_reversed.has_value() << ", leaf phase "
         << int(x->leaf_phase()));
    // one stored value, read as X through a sign
    REQUIRE(x->hash_value() == y->hash_value());
    CHECK(xt.phase == -1);
    if (x_read) CHECK(xt == *x_read);
    // the explicit data, as written
    BT const xd = leaves.slice(X->as<Tensor>());
    BT const yd = leaves.slice(Y->as<Tensor>());
    BT const f1 = leaves.slice(F1->as<Tensor>());
    BT const f2 = leaves.slice(F2->as<Tensor>());
    REQUIRE(max_abs(xd) > 0.05);
    // anti-Hermitian: Y(cols, rows) = -conj X(rows, cols), element by element
    std::size_t const nr = xrows.size();
    double herm = 0;
    for_each_index(extents_of(xd), [&](Extents const& x_ix, std::size_t o) {
      Extents y_ix(x_ix.begin() + nr, x_ix.end());
      y_ix.insert(y_ix.end(), x_ix.begin(), x_ix.begin() + nr);
      herm =
          std::max(herm, std::abs(yd.data()[ordinal_of(extents_of(yd), y_ix)] +
                                  std::conj(xd.data()[o])));
    });
    CHECK(herm < 1e-15);
    std::vector<Index> xcols, ycols;
    for (Index const& i : yrows) xcols.push_back(i);
    for (Index const& i : xrows) ycols.push_back(i);
    BT const ref1 = by_hand(P1, xd, f1, xrows, xcols, frows);
    BT const ref2 = by_hand(P2, yd, f2, yrows, ycols, frows);
    REQUIRE(max_abs(ref1) > 0.05);
    REQUIRE(max_abs(ref2) > 0.05);
    // both through one cache
    std::vector forest{P1, P2};
    auto cache = cache_manager(forest);
    cache.set_array_ops(&array_ops());
    auto const got1 = evaluate(forest[0], forest[0]->annot(), leaves, cache);
    auto const got2 = evaluate(forest[1], forest[1]->annot(), leaves, cache);
    CHECK(max_diff(got1->get<BT>(), ref1) < 1e-14);
    CHECK(max_diff(got2->get<BT>(), ref2) < 1e-14);
  };
  SECTION("the up-row exchange: C{a↓_1,i↑_1;a↑_2,i↑_2}") {
    run(L"C{a↓_1,i↑_1;a↑_2,i↑_2}", L"C{a↑_2,i↑_2;a↓_1,i↑_1}", L"F{a↑_2;i↑_2}",
        L"F{a↓_1;i↑_1}", {Index(L"a↓_1"), Index(L"i↑_1")},
        {Index(L"a↑_2"), Index(L"i↑_2")}, {},
        CanonTransform{.phase = -1, .conj = true, .braket_swap = true});
  }
  SECTION("the time reversal: C{a↓_1;a↑_2}") {
    run(L"C{a↓_1;a↑_2}", L"C{a↑_2;a↓_1}", L"F{a↑_2;i↑_3}", L"F{a↓_1;i↑_3}",
        {Index(L"a↓_1")}, {Index(L"a↑_2")}, {Index(L"i↑_3")}, std::nullopt);
  }
}

TEST_CASE("eval_kramers_traced_ccsd_identity_btas",
          "[eval_btas][time-reversal][spinor]") {
  // Test 5b of the time-reversal identity: the canonical Kramers-traced path
  // (dense CCk, no CSV). The CCSD residual blocks of
  // closed_shell_kramers_CC_trace (every index flavoured, no union index, no
  // blindness), with random time-reversal symmetric integrals, Fock matrix
  // and amplitudes, evaluated with the identity on (the leaves and the
  // intermediates oriented) and off: equal values, fewer distinct values.
  using namespace sequant;
  using namespace trs_numeric;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto const ctx_of = [](bool on) {
    auto ctx = context(on);
    ctx.set(CanonicalizeOptions{
        .method = CanonicalizationMethod::Complete,
        .fold_kramers_eval_leaves =
            on ? CanonicalizeOptions::FoldKramersEvalLeaves::Yes
               : CanonicalizeOptions::FoldKramersEvalLeaves::No});
    return ctx;
  };
  container::svector<ExprPtr> blocks;
  {
    auto scope = set_scoped_default_context(ctx_of(false));
    auto const R = mbpt::CC{2}.t();
    for (std::size_t rank : {1, 2})
      for (auto&& b : mbpt::closed_shell_kramers_CC_trace(R.at(rank)))
        blocks.push_back(b);
  }
  REQUIRE(blocks.size() == 2 + 5);

  // the trees of the blocks with the identity on and off
  auto const trees = [&](bool on) {
    auto scope = set_scoped_default_context(ctx_of(on));
    std::vector<Node> result;
    for (auto const& b : blocks) {
      IndexSet open;
      for (auto const& group : external_indices(*b))
        for (auto const& sidx : group) open.insert(sidx.index());
      result.push_back(
          tree(b, open, BinarizationOptions{.kramers_fold_intermediates = on}));
    }
    return result;
  };
  auto const on = trees(true);
  auto const off = trees(false);
  auto scope = set_scoped_default_context(ctx_of(true));

  // the distinct values of a forest (one per hash), of its intermediates and
  // of its tensor leaves
  auto const distinct = [](std::vector<Node> const& forest) {
    container::set<std::size_t> internal, leaves;
    for (auto const& root : forest)
      root.visit(
          [&](Node const& n) {
            if (!n->is_tensor()) return;
            (n.leaf() ? leaves : internal).insert(n->hash_value());
          },
          TreeTraversal::PreOrder);
    return std::pair{internal.size(), leaves.size()};
  };
  auto const [internal_on, leaves_on] = distinct(on);
  auto const [internal_off, leaves_off] = distinct(off);
  INFO("distinct intermediates on " << internal_on << ", off " << internal_off);
  INFO("distinct leaves on " << leaves_on << ", off " << leaves_off);
  CHECK(internal_on < internal_off);
  CHECK(leaves_on < leaves_off);

  // every block, each forest through one cache, equal values
  Leaves leaves;
  auto const& aops = array_ops();
  auto cache_on = cache_manager(on);
  cache_on.set_array_ops(&aops);
  auto cache_off = cache_manager(off);
  cache_off.set_array_ops(&aops);
  double worst = 0;
  for (std::size_t k = 0; k != blocks.size(); ++k) {
    INFO("block " << k);
    auto const ref =
        evaluate(off[k], off[k]->annot(), leaves, cache_off)->get<BT>();
    auto const got =
        evaluate(on[k], off[k]->annot(), leaves, cache_on)->get<BT>();
    auto const scale = max_abs(ref);
    REQUIRE(scale > 0.05);
    worst = std::max(worst, max_diff(got, ref) / scale);
    CHECK(max_diff(got, ref) < 1e-12 * scale);
  }
  INFO("largest relative difference " << worst);
  CHECK(worst < 1e-12);

  // the wrong rule: a member of a family read with its sign flipped
  Node const* member = nullptr;
  Node const* rep = nullptr;
  {
    std::map<std::size_t, Node const*> unreversed;
    for (auto const& root : on)
      root.visit(
          [&](Node const& n) {
            if (n.leaf() || !n->is_tensor() || reversed(n)) return;
            unreversed.emplace(n->hash_value(), &n);
          },
          TreeTraversal::PreOrder);
    for (auto const& root : on)
      root.visit(
          [&](Node const& n) {
            if (member || n.leaf() || !n->is_tensor() || !reversed(n)) return;
            if (auto const it = unreversed.find(n->hash_value());
                it != unreversed.end()) {
              member = &n;
              rep = it->second;
            }
          },
          TreeTraversal::PreOrder);
  }
  REQUIRE(member);
  auto const own = own_value(*member, (*member)->annot(), leaves)->get<BT>();
  auto const stored = convert_canon_orientation(
      *rep, own_value(*rep, (*rep)->annot(), leaves), &aops);
  CHECK(max_diff(read_canon_orientation(*member, stored, &aops)->get<BT>(),
                 own) < 1e-12 * max_abs(own));
  auto flipped = (*member)->canon_transform();
  flipped.phase = static_cast<std::int8_t>(-flipped.phase);
  CHECK(
      max_diff(
          detail::transform_result(*member, stored, flipped, &aops)->get<BT>(),
          own) > 0.1 * max_abs(own));
}

TEST_CASE("eval_time_reversal_refuses_a_sliced_exchanged_mode",
          "[eval_btas][time-reversal]") {
  // A value read or stored inside a batch loop is a slice along the modes the
  // loop slices. A time reversal that exchanges the halves of a sliced
  // (Kramers-union) mode would exchange them inside the block: refused. A
  // sliced flavoured mode (entry None) or mode of no Kramers space, and an
  // exchanged mode the loop does not slice, are not.
  using namespace sequant;
  using namespace trs_numeric;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto scope = set_scoped_default_context(context(true));
  BinarizationOptions const on{.kramers_fold_intermediates = true};
  // the leaf g{i_1;i↓_2;Κ_1}, read as the image of g{i_1;i↑_2;Κ_1}: the union
  // mode i_1 is exchanged with a sign
  auto const Y = tree(T(L"g{i_1;i↓_2;Κ_1}"), {}, on);
  REQUIRE(Y.leaf());
  REQUIRE(reversed(Y));
  REQUIRE(Y->canon_indices() ==
          Index::index_vector{Index(L"i_1"), Index(L"i↓_2"), Index(L"Κ_1")});
  REQUIRE((*Y->canon_transform().time_reversed)[0] == HalfExchange::Signed);
  REQUIRE((*Y->canon_transform().time_reversed)[1] == HalfExchange::None);
  Leaves leaves;
  auto const stored =
      eval_result<ResultTensorBTAS<BT>>(leaves.slice(Y->expr()->as<Tensor>()));
  auto const& aops = array_ops();
  // the forest descent: a loop slices the mode whose index is its exact axis
  auto read_in = [&](Index const& axis) {
    auto cache =
        cache_manager(std::array{Y}, [](auto const&) { return false; });
    cache.set_array_ops(&aops);
    cache.set_batch_context(
        {BatchContextEntry{.axis = axis, .range = {0, 1}, .exact_axis = axis}});
    return apply_canon_transform<Trace::Off>(Y, stored, cache);
  };
  CHECK_THROWS_AS(read_in(Index(L"i_1")), Exception);
  CHECK_NOTHROW(read_in(Index(L"i↓_2")));
  CHECK_NOTHROW(read_in(Index(L"Κ_1")));
  CHECK_NOTHROW(read_in(Index(L"i_3")));  // the union space, not a mode of Y
  // the ordered executor's reads and stores: the positions a cell declares
  using pos_t = std::span<std::size_t const>;
  std::size_t const union_mode[] = {0}, flavoured_mode[] = {1};
  CHECK_THROWS_AS(
      convert_canon_orientation(Y, stored, &aops, pos_t{union_mode}),
      Exception);
  CHECK_THROWS_AS(read_canon_orientation(Y, stored, &aops, pos_t{union_mode}),
                  Exception);
  CHECK_NOTHROW(
      convert_canon_orientation(Y, stored, &aops, pos_t{flavoured_mode}));
  CHECK_NOTHROW(
      read_canon_orientation(Y, stored, &aops, pos_t{flavoured_mode}));
  // the refusal is typed, and names the value and the sliced mode, so that
  // a caller can say which batched space to change
  {
    std::optional<SlicedTimeReversalImage> refusal;
    try {
      (void)read_canon_orientation(Y, stored, &aops, pos_t{union_mode});
    } catch (SlicedTimeReversalImage const& e) {
      refusal.emplace(e);
    }
    REQUIRE(refusal);
    CHECK(refusal->mode() == Index(L"i_1"));
    CHECK_THAT(std::string(refusal->what()),
               Catch::Matchers::ContainsSubstring(Y->label()) &&
                   Catch::Matchers::ContainsSubstring("i_1"));
  }
  // A doublet block of the union mode (the slice of a batch loop over a
  // doublet axis: an up block joined with its down partner block) is closed
  // under the half exchange. Declared at the sliced position, the read and
  // the store go through and give the doublet blocks of what the whole value
  // is read and stored as; a doublet block declared at another position
  // licenses no slice of the union mode.
  {
    using dbl_t = std::span<DoubletBlock const>;
    DoubletBlock const dbl[] = {{.mode = 0, .lo = 1, .hi = 2, .shift = n_occ}};
    DoubletBlock const elsewhere[] = {
        {.mode = 1, .lo = 0, .hi = 1, .shift = 1}};
    auto const block = stored->slice_mode_doublet(0, 1, 2, n_occ);
    auto const doublet_of = [](ResultPtr const& whole) {
      return whole->slice_mode_doublet(0, 1, 2, n_occ)->get<BT>();
    };
    auto const read =
        read_canon_orientation(Y, block, &aops, pos_t{union_mode}, dbl_t{dbl});
    CHECK(max_diff(read->get<BT>(), doublet_of(read_canon_orientation(
                                        Y, stored, &aops))) < 1e-14);
    auto const store = convert_canon_orientation(Y, block, &aops,
                                                 pos_t{union_mode}, dbl_t{dbl});
    CHECK(max_diff(store->get<BT>(), doublet_of(convert_canon_orientation(
                                         Y, stored, &aops))) < 1e-14);
    CHECK_NOTHROW(detail::check_unsliced_exchange(
        Y, Y->canon_transform(), pos_t{union_mode}, dbl_t{dbl}));
    CHECK_THROWS_AS(
        detail::check_unsliced_exchange(Y, Y->canon_transform(),
                                        pos_t{union_mode}, dbl_t{elsewhere}),
        SlicedTimeReversalImage);
    CHECK_THROWS_AS(read_canon_orientation(Y, block, &aops, pos_t{union_mode},
                                           dbl_t{elsewhere}),
                    SlicedTimeReversalImage);
    auto cache =
        cache_manager(std::array{Y}, [](auto const&) { return false; });
    cache.set_array_ops(&aops);
    CHECK(max_diff(apply_canon_transform<Trace::Off>(
                       Y, block, cache, false, pos_t{union_mode}, dbl_t{dbl})
                       ->get<BT>(),
                   read->get<BT>()) < 1e-14);
  }
  // the batched forest evaluator's hoisted invariants: their leaves are
  // sliced by label along the enclosing loops, so a node of the tree read as
  // an image must not have an exchanged mode labeled by a loop axis
  {
    auto const tree_of = tree(P({L"g{i_1;i↓_2;Κ_1}", L"k{i↓_2;i_3}"}),
                              indices({L"i_1", L"i_3", L"Κ_1"}), on);
    REQUIRE(reversed(tree_of.left()));
    auto const loop = [](Index const& axis) {
      return container::svector<BatchContextEntry>{
          BatchContextEntry{.axis = axis, .range = {0, 1}}};
    };
    CHECK_THROWS_AS(
        detail::check_unsliced_subtree(tree_of, loop(Index(L"i_1"))),
        Exception);
    CHECK_NOTHROW(detail::check_unsliced_subtree(tree_of, loop(Index(L"Κ_1"))));
    CHECK_NOTHROW(
        detail::check_unsliced_subtree(tree_of, loop(Index(L"i↓_2"))));
  }
  {
    auto cache =
        cache_manager(std::array{Y}, [](auto const&) { return false; });
    cache.set_array_ops(&aops);
    CHECK_THROWS_AS(apply_canon_transform<Trace::Off>(Y, stored, cache, false,
                                                      pos_t{union_mode}),
                    Exception);
    CHECK_THROWS_AS(apply_canon_transform<Trace::Off>(Y, stored, cache, true,
                                                      pos_t{union_mode}),
                    Exception);
    CHECK_NOTHROW(apply_canon_transform<Trace::Off>(Y, stored, cache, false,
                                                    pos_t{flavoured_mode}));
  }
}

TEST_CASE("eval_ordered_time_reversal_batched_btas",
          "[eval_btas][ordered][time-reversal]") {
  // The ordered executor with the time-reversal identity on and a batch loop:
  // N = p{a_2;a↓_1} q{a↓_1;i↓_5}, read as the image of its ↑ spelling with
  // one signed exchange (the union mode a_2), is produced per batch of the
  // flavoured external loop over i↓_5 (entry None: the loop may slice it)
  // and assembled over the loop; every per-batch partial is stored through
  // the inverse of N's transform, and the assembled value is read through
  // the transform. The result equals the unbatched evaluation with the
  // identity on and the evaluation with it off.
  using namespace sequant;
  using namespace trs_numeric;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto const expr = [] { return P({L"p{a_2;a↓_1}", L"q{a↓_1;i↓_5}"}); };
  // the forest-evaluated references, laid out as the tree without the
  // identity lays the root out
  Leaves leaves;
  auto scope = set_scoped_default_context(context(true));
  Node const off_root = [&] {
    auto scope = set_scoped_default_context(context(false));
    return tree(expr(), indices({L"a_2", L"i↓_5"}), {});
  }();
  auto const layout = off_root->annot();
  auto const ref = own_value(off_root, layout, leaves)->get<BT>();
  REQUIRE(max_abs(ref) > 0.05);

  Index const i5(L"i↓_5");
  BinarizationOptions on{.kramers_fold_intermediates = true};
  on.node_batch_axes = {
      NodeBatchAnnotation{.axes = {{i5, BatchModeType::External}},
                          .opened_here = {{i5, BatchModeType::External}}}};
  container::svector<Node> const forest{
      tree(expr(), indices({L"a_2", L"i↓_5"}), on)};
  Node const& N = forest.front();
  REQUIRE(reversed(N));
  REQUIRE(N->canon_transform().n_signed() % 2 == 1);
  {
    auto const pos = index_position(N, i5);
    REQUIRE(pos);
    REQUIRE((*N->canon_transform().time_reversed)[*pos] == HalfExchange::None);
  }
  auto const& aops0 = array_ops();
  CHECK(max_diff(own_value(N, layout, leaves)->get<BT>(), ref) <
        1e-12 * max_abs(ref));

  // the schedule: one external loop over i↓_5, in batches of one element
  auto const isr = get_default_context().index_basis_registry();
  auto const flavoured_occ = isr->retrieve_space(L"i↓");
  BatchPolicy policy;
  policy.is_batchable_contracted_index = [](Index const&) { return false; };
  policy.is_batchable_external_index = [flavoured_occ](Index const& ix) {
    return ix.space() == flavoured_occ;
  };
  policy.batch_target_size = [](Index const&) -> std::size_t { return 1; };
  eval::dryrun::SizeRegime regime;
  for (auto const& [k, e] : space_extents()) regime.space_extent[k] = e;
  eval::dryrun::CostModel const cm{regime};
  auto const block_of = [](Index const&) -> std::size_t { return 1; };
  auto const rich = eval::compute_dag_boulevard(forest, cm, block_of);
  auto const legality = eval::analyze_legality(rich, forest, policy);
  auto const ordered = eval::build_ordered_schedule(
      rich, legality, policy, std::initializer_list<std::wstring>{});
  REQUIRE(eval::well_formed(ordered));
  std::function<std::size_t(Index const&)> const target = block_of;
  // the backend ops of a batched evaluation (zero destinations, loop
  // chunking) with the BTAS time reversal
  auto aops = make_btas_array_ops<BT>(space_extents());
  REQUIRE(aops.time_reverse);
  (void)aops0;
  auto cache = CacheManager<Node>::empty();
  cache.set_array_ops(&aops);
  auto const got = eval::evaluate_ordered_schedule(
                       forest, ordered, rich, layout, leaves, cache, target)
                       ->get<BT>();
  // the value was assembled over the loop: one partial per batch
  CHECK(eval::detail::ordered_op_counts().assembles == n_occ);
  CHECK(max_diff(got, ref) < 1e-12 * max_abs(ref));
}

TEST_CASE("eval_ordered_time_reversal_refuses_sliced_union_reads",
          "[eval_btas][ordered][time-reversal]") {
  // Real batched runs of the ordered executor with the time-reversal
  // identity on and an external loop over the Kramers-union mode a_2, in
  // blocks of two elements (even, so the backend's own check of the halves
  // does not stop a wrong exchange). V = p{a_2;a↑_1} q{a↑_1;i↑_5} and V' =
  // p{a_2;a↓_1} q{a↓_1;i↓_5}, its time-reversal image with a signed exchange
  // of a_2, are one value. Whatever reads or stores V as V' inside the loop
  // would exchange the halves of a_2 inside one block: refused, naming the
  // time reversal.
  using namespace sequant;
  using namespace trs_numeric;
  using Catch::Matchers::ContainsSubstring;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  Leaves leaves;
  auto const root = [](std::wstring const& f, std::wstring const& r) {
    return P({L"p{a_2;a" + f + L"_1}", L"q{a" + f + L"_1;i" + f + L"_5}",
              r + L"{i" + f + L"_5;i_7}"});
  };
  // the expressions are spelled in the context of the trees
  using exprs_t = std::function<std::vector<ExprPtr>()>;
  using annotate_t = std::function<container::vector<NodeBatchAnnotation>(
      ExprPtr const&, IndexSet const&, BinarizationOptions const&)>;
  // every product node carrying a_2 sliced on it, the root opening the loop
  annotate_t const outer_only = [](ExprPtr const& e, IndexSet const& open,
                                   BinarizationOptions const& o) {
    return external_axes(e, open, o, {Index(L"a_2")});
  };
  auto const forest_of = [&](bool fold, exprs_t const& make,
                             annotate_t const& annotate) {
    auto scope = set_scoped_default_context(context(fold));
    auto const exprs = make();
    auto const open = indices({L"a_2", L"i_7"});
    BinarizationOptions opts{.kramers_fold_intermediates = fold};
    container::svector<Node> f;
    for (auto const& e : exprs) {
      opts.node_batch_axes = annotate(e, open, opts);
      f.push_back(tree(e, open, opts));
    }
    return f;
  };
  auto const reference = [&](exprs_t const& exprs,
                             EvalExprBTAS::annot_t const& layout) {
    auto const off = forest_of(false, exprs, outer_only);
    auto scope = set_scoped_default_context(context(false));
    BT total;
    for (auto const& r : off) {
      auto const v = own_value(r, layout, leaves)->get<BT>();
      total = total.empty() ? v : combined(total, v, 1, 1);
    }
    return total;
  };
  auto const batchable = [](Index const& ix) {
    auto const isr = get_default_context().index_basis_registry();
    return ix.space() == isr->retrieve_space(L"a") ||
           ix.space() == isr->retrieve_space(L"i↑") ||
           ix.space() == isr->retrieve_space(L"i↓");
  };
  // a_2 in blocks of two of its six elements, the occupied indices in blocks
  // of one
  auto const blocks = [](Index const& ix) -> std::size_t {
    return ix.label() == L"a_2" ? 2 : 1;
  };
  auto const message = ContainsSubstring("time-reversal image");
  exprs_t const family = [&] {
    return std::vector<ExprPtr>{root(L"↑", L"r"), root(L"↓", L"s")};
  };

  // scalars R1 = V r, R2 = V' s, each contracting a_2 at its root (a
  // contracted loop over a_2 opened there): R2 is a scalar, so not an image
  // itself, and its closing factor has no time-reversal symmetry (read as it
  // is), so V' is the only image read in the loop
  auto const plain = [](std::wstring const& str) {
    auto const t = T(str)->as<Tensor>();
    return ex<Tensor>(t.label(), bra(t.bra()), ket(t.ket()), aux(t.aux()),
                      Symmetry::Nonsymm, BraKetSymmetry::Nonsymm,
                      ColumnSymmetry::Nonsymm, KramersSymmetry::Nonsymm);
  };
  auto const closed = [&](std::wstring const& f, std::wstring const& r) {
    return ex<Product>(ExprPtrList{T(L"p{a_2;a" + f + L"_1}"),
                                   T(L"q{a" + f + L"_1;i" + f + L"_5}"),
                                   plain(r + L"{i" + f + L"_5;a_2}")});
  };
  // @p occ_loop: V is also produced over its own external loop over the
  // occupied index, opened at V (and so assembled inside the loop over a_2)
  auto const make_scalars = [&](bool fold, bool occ_loop) {
    auto scope = set_scoped_default_context(context(fold));
    BinarizationOptions opts{.kramers_fold_intermediates = fold};
    container::svector<Node> f;
    for (auto const& [fl, r] : {std::pair{L"↑", L"r"}, std::pair{L"↓", L"s"}}) {
      auto const e = closed(fl, r);
      opts.node_batch_axes =
          external_axes(e, {}, opts, {Index(L"a_2")}, Index(L"a_2"));
      if (occ_loop) {
        REQUIRE(opts.node_batch_axes.size() == 2);
        Index const occ(std::wstring(L"i") + fl + L"_5");
        opts.node_batch_axes[0].axes.push_back({occ, BatchModeType::External});
        opts.node_batch_axes[0].opened_here = {{occ, BatchModeType::External}};
      }
      f.push_back(tree(e, {}, opts));
    }
    return f;
  };
  auto const scalar_reference = [&](bool occ_loop) {
    auto const off = make_scalars(false, occ_loop);
    auto scope = set_scoped_default_context(context(false));
    Cplx ref = 0;
    for (auto const& r : off)
      ref += own_value(r, r->annot(), leaves)->get<Cplx>();
    return ref;
  };

  SECTION(
      "a reversed member reads, inside the loop, the slice its "
      "representative produced") {
    // V is built once per block of a_2, a slice along it; R2 reads it as V'
    auto const forest = make_scalars(true, false);
    auto scope = set_scoped_default_context(context(true));
    auto const& V = forest[0].left();
    auto const& Vr = forest[1].left();
    INFO("V " << describe(V) << "\nV' " << describe(Vr) << "\nR2 "
              << describe(forest[1]));
    REQUIRE(V->hash_value() == Vr->hash_value());
    REQUIRE_FALSE(reversed(V));
    REQUIRE(reversed(Vr));
    REQUIRE_FALSE(reversed(forest[1]));
    REQUIRE(std::abs(scalar_reference(false)) > 0.05);
    CHECK_THROWS_WITH(
        evaluate_ordered_batched_result(forest, forest[0]->annot(), leaves,
                                        batchable, nullptr, blocks),
        message);
  }

  SECTION("the reversed member reads the value assembled over a loop") {
    // V is also produced over the occupied loop and assembled. (Asked to,
    // the schedule escapes the assembled V out of the loop over a_2 and reads
    // it in a second loop over a_2, so this run reads it through the Read's
    // own slice; an Assemble cell read inside its enclosing loop is the
    // resolver test "a read is sliced where its source cell is".) The loops
    // over i↑_5 and i↓_5 are one loop (the Kramers-blind loop fusion), else
    // V and V' would be two values, one per loop.
    struct ErasureGuard {
      ~ErasureGuard() { eval::set_loop_space_erasure(nullptr); }
    } const erasure_guard;
    eval::set_loop_space_erasure([](IndexSpace const& sp) {
      if ((sp.qns().to_int32() & mbpt::mask_v<mbpt::Spin>) == 0) return sp;
      if (mbpt::to_spin(sp.qns()) == mbpt::Spin::any) return sp;
      return mbpt::make_spinalpha(Index(sp, 1)).space();
    });
    auto const forest = make_scalars(true, true);
    auto scope = set_scoped_default_context(context(true));
    REQUIRE(forest[0].left()->hash_value() == forest[1].left()->hash_value());
    REQUIRE(reversed(forest[1].left()));
    REQUIRE_FALSE(reversed(forest[1]));
    REQUIRE(std::abs(scalar_reference(true)) > 0.05);
    std::size_t assembles = 0;
    CHECK_THROWS_WITH(
        evaluate_ordered_batched_result(forest, forest[0]->annot(), leaves,
                                        batchable, &assembles, blocks),
        message);
  }

  SECTION("a reversed production stored per batch along the union mode") {
    exprs_t const member = [&] {
      return std::vector<ExprPtr>{root(L"↓", L"s")};
    };
    auto const forest = forest_of(true, member, outer_only);
    auto scope = set_scoped_default_context(context(true));
    REQUIRE(reversed(forest[0].left()));
    CHECK_THROWS_WITH(
        evaluate_ordered_batched(forest, forest[0]->annot(), leaves, batchable,
                                 nullptr, blocks),
        message);
  }

  SECTION("without the time-reversal identity the same runs are exact") {
    auto const forest = forest_of(false, family, outer_only);
    auto scope = set_scoped_default_context(context(false));
    auto const layout = forest[0]->annot();
    auto const ref = reference(family, layout);
    std::size_t assembles = 0;
    auto const got = evaluate_ordered_batched(forest, layout, leaves, batchable,
                                              &assembles, blocks);
    CHECK(assembles > 0);
    CHECK(max_diff(got, ref) < 1e-12 * max_abs(ref));
  }
}

TEST_CASE("eval_ordered_time_reversal_doublet_loops",
          "[eval_btas][ordered][time-reversal]") {
  // Real batched runs of the ordered executor with the time-reversal
  // identity on and a loop over a Kramers-union index declared a doublet
  // axis (BackendArrayOps::axis_doublet_shift): a batch is a block of the up
  // half, and the loop slices every mode it slices as that block joined with
  // its down partner block, [up block | down block], which the half exchange
  // maps onto itself. A value read or stored as a time-reversal image inside
  // the loop is then the image of the block: the runs that
  // eval_ordered_time_reversal_refuses_sliced_union_reads refuses with
  // contiguous blocks go through. Over the union occupied index i_2 (two
  // doublets, in blocks of one) and the union virtual index a_2 (three
  // doublets, in blocks of two: one block of two doublets, one of one), with
  // V = p{u_2;u↑_1} q{u↑_1;o↑_5} and its image V' = p{u_2;u↓_1}
  // q{u↓_1;o↓_5} (a signed exchange of the union mode u_2) one value, the
  // numbers are those of the unbatched evaluation without the identity.
  using namespace sequant;
  using namespace trs_numeric;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  Leaves leaves;
  /// the union index u_2 of space u, the flavoured index o f_5 of the other
  /// space o, and the batch target of the loop over u_2 (elements of the
  /// union space)
  struct Case {
    std::wstring u, o;
    std::size_t target;
    std::wstring name() const { return u + L"_2"; }
  };
  std::vector<Case> const cases{{L"i", L"a", 2}, {L"a", L"i", 4}};
  auto const p_of = [](Case const& c, std::wstring const& f) {
    return L"p{" + c.u + L"_2;" + c.u + f + L"_1}";
  };
  auto const q_of = [](Case const& c, std::wstring const& f) {
    return L"q{" + c.u + f + L"_1;" + c.o + f + L"_5}";
  };
  auto const flavoured = [](Case const& c, std::wstring const& f) {
    return Index(c.o + f + L"_5");
  };
  // the loops: over the union index, in blocks of the case's target, and
  // over the flavoured indices of the other space, in blocks of one
  auto const batchable = [](Case const& c) {
    return [c](Index const& ix) {
      auto const isr = get_default_context().index_basis_registry();
      return ix.space() == isr->retrieve_space(c.u) ||
             ix.space() == isr->retrieve_space(c.o + L"↑") ||
             ix.space() == isr->retrieve_space(c.o + L"↓");
    };
  };
  auto const blocks = [](Case const& c) {
    return std::function<std::size_t(Index const&)>{
        [c](Index const& ix) -> std::size_t {
          return ix.label() == c.name() ? c.target : 1;
        }};
  };
  auto const plain = [](std::wstring const& str) {
    auto const t = T(str)->as<Tensor>();
    return ex<Tensor>(t.label(), bra(t.bra()), ket(t.ket()), aux(t.aux()),
                      Symmetry::Nonsymm, BraKetSymmetry::Nonsymm,
                      ColumnSymmetry::Nonsymm, KramersSymmetry::Nonsymm);
  };

  // scalars R1 = V r, R2 = V' s: the closing factors have no time-reversal
  // symmetry (read as they are), so V' is the only image read
  enum class Loops {
    /// a contracted loop over u_2 opened at the roots: V is built per
    /// doublet block and R2 reads it as V' in the loop
    union_at_root,
    /// an external loop over u_2 opened at V: V is assembled over the loop
    /// and R2 reads it whole, as V', after the loop
    union_at_V,
    /// union_at_root, and an external loop over the flavoured o f_5 opened
    /// at V, inside the loop over u_2
    union_outside_flavoured,
    /// a contracted loop over the flavoured o f_5 opened at the roots, and an
    /// external loop over u_2 opened at V, inside it
    flavoured_outside_union
  };
  auto const make_scalars = [&](Case const& c, bool fold, Loops loops) {
    auto scope = set_scoped_default_context(context(fold));
    BinarizationOptions opts{.kramers_fold_intermediates = fold};
    container::svector<Node> f;
    for (auto const& [fl, r] : {std::pair{L"↑", L"r"}, std::pair{L"↓", L"s"}}) {
      auto const e = ex<Product>(
          ExprPtrList{T(p_of(c, fl)), T(q_of(c, fl)),
                      plain(r + (L"{" + c.o + fl + L"_5;" + c.u + L"_2}"))});
      Index const U(c.name()), O = flavoured(c, fl);
      switch (loops) {
        case Loops::union_at_root:
          opts.node_batch_axes = external_axes(e, {}, opts, {U}, U);
          break;
        case Loops::union_at_V:
          opts.node_batch_axes = external_axes(e, {}, opts, {U});
          REQUIRE(opts.node_batch_axes.size() == 2);
          opts.node_batch_axes[0].opened_here = opts.node_batch_axes[0].axes;
          break;
        case Loops::union_outside_flavoured:
          opts.node_batch_axes = external_axes(e, {}, opts, {U}, U);
          REQUIRE(opts.node_batch_axes.size() == 2);
          opts.node_batch_axes[0].axes.push_back({O, BatchModeType::External});
          opts.node_batch_axes[0].opened_here = {{O, BatchModeType::External}};
          break;
        case Loops::flavoured_outside_union:
          opts.node_batch_axes = external_axes(e, {}, opts, {O}, O);
          REQUIRE(opts.node_batch_axes.size() == 2);
          opts.node_batch_axes[0].axes.push_back({U, BatchModeType::External});
          opts.node_batch_axes[0].opened_here = {{U, BatchModeType::External}};
          break;
      }
      f.push_back(tree(e, {}, opts));
    }
    return f;
  };
  auto const scalar_reference = [&](Case const& c, Loops loops) {
    auto const off = make_scalars(c, false, loops);
    auto scope = set_scoped_default_context(context(false));
    Cplx ref = 0;
    for (auto const& r : off)
      ref += own_value(r, r->annot(), leaves)->get<Cplx>();
    return ref;
  };
  // the scalar runs of @p loops: the batched sum of R1 and R2 is the
  // reference; @return the number of assemble steps
  auto const check_scalars = [&](Case const& c, Loops loops) {
    auto const forest = make_scalars(c, true, loops);
    auto scope = set_scoped_default_context(context(true));
    auto const& V = forest[0].left();
    auto const& Vr = forest[1].left();
    INFO("V " << describe(V) << "\nV' " << describe(Vr));
    REQUIRE(V->hash_value() == Vr->hash_value());
    REQUIRE(reversed(V) != reversed(Vr));
    REQUIRE_FALSE(reversed(forest[0]));
    REQUIRE_FALSE(reversed(forest[1]));
    auto const ref = scalar_reference(c, loops);
    REQUIRE(std::abs(ref) > 0.05);
    std::size_t assembles = 0;
    auto const got = evaluate_ordered_batched_result(
                         forest, forest[0]->annot(), leaves, batchable(c),
                         &assembles, blocks(c), doublet_spaces())
                         ->get<Cplx>();
    CHECK(std::abs(got - ref) < 1e-12 * std::abs(ref));
    return assembles;
  };

  SECTION(
      "a reversed member reads, inside the loop, the doublet block its "
      "representative produced") {
    for (auto const& c : cases) {
      INFO("loop over " << toUtf8(c.name()));
      CHECK(check_scalars(c, Loops::union_at_root) > 0);
      // with contiguous blocks of the union space, refused
      auto const forest = make_scalars(c, true, Loops::union_at_root);
      auto scope = set_scoped_default_context(context(true));
      CHECK_THROWS_AS(
          evaluate_ordered_batched_result(forest, forest[0]->annot(), leaves,
                                          batchable(c), nullptr, blocks(c)),
          SlicedTimeReversalImage);
    }
  }

  SECTION("the reversed member reads the value assembled over the loop") {
    for (auto const& c : cases) {
      INFO("loop over " << toUtf8(c.name()));
      CHECK(check_scalars(c, Loops::union_at_V) > 0);
    }
  }

  SECTION("an image stored per doublet block and assembled") {
    // R{u_2,o_7} = V' t{o↓_5;o_7}, the root batched over u_2 (an external
    // loop opened at the root): V', a reversed production, is stored per
    // block through the inverse of its transform, and the root is assembled
    // over the loop
    for (auto const& c : cases) {
      INFO("loop over " << toUtf8(c.name()));
      auto const root = [&] {
        return P({p_of(c, L"↓"), q_of(c, L"↓"),
                  L"t{" + c.o + L"↓_5;" + c.o + L"_7}"});
      };
      auto const forest_of = [&](bool fold) {
        auto scope = set_scoped_default_context(context(fold));
        auto const e = root();
        auto const open = indices({c.name(), c.o + L"_7"});
        BinarizationOptions opts{.kramers_fold_intermediates = fold};
        opts.node_batch_axes = external_axes(e, open, opts, {Index(c.name())});
        return container::svector<Node>{tree(e, open, opts)};
      };
      auto const off = forest_of(false);
      auto const layout = off[0]->annot();
      BT const ref = [&] {
        auto scope = set_scoped_default_context(context(false));
        return own_value(off[0], layout, leaves)->get<BT>();
      }();
      REQUIRE(max_abs(ref) > 0.05);
      auto const forest = forest_of(true);
      auto scope = set_scoped_default_context(context(true));
      REQUIRE(reversed(forest[0].left()));
      std::size_t assembles = 0;
      auto const got =
          evaluate_ordered_batched(forest, layout, leaves, batchable(c),
                                   &assembles, blocks(c), doublet_spaces());
      CHECK(assembles > 0);
      CHECK(max_diff(got, ref) < 1e-12 * max_abs(ref));
    }
  }

  SECTION("two union modes sliced by two nested doublet loops") {
    // R{i_2,a_3} = p{i_2;i↓_1} q{i↓_1;a_3}, the image of its ↑ spelling,
    // batched over both of its union modes (external loops opened at the
    // root, one inside the other): its leaves are read as images inside the
    // loops, and its partials are doublet blocks along both modes
    auto const root = [] { return P({L"p{i_2;i↓_1}", L"q{i↓_1;a_3}"}); };
    auto const forest_of = [&](bool fold) {
      auto scope = set_scoped_default_context(context(fold));
      auto const e = root();
      auto const open = indices({L"i_2", L"a_3"});
      BinarizationOptions opts{.kramers_fold_intermediates = fold};
      opts.node_batch_axes =
          external_axes(e, open, opts, {Index(L"i_2"), Index(L"a_3")});
      REQUIRE(opts.node_batch_axes.back().opened_here.size() == 2);
      return container::svector<Node>{tree(e, open, opts)};
    };
    auto const off = forest_of(false);
    auto const layout = off[0]->annot();
    BT const ref = [&] {
      auto scope = set_scoped_default_context(context(false));
      return own_value(off[0], layout, leaves)->get<BT>();
    }();
    REQUIRE(max_abs(ref) > 0.05);
    auto const forest = forest_of(true);
    auto scope = set_scoped_default_context(context(true));
    INFO("R " << describe(forest[0]));
    REQUIRE((reversed(forest[0].left()) || reversed(forest[0].right())));
    auto const batchable = [](Index const& ix) {
      auto const isr = get_default_context().index_basis_registry();
      return ix.space() == isr->retrieve_space(L"i") ||
             ix.space() == isr->retrieve_space(L"a");
    };
    // i_2 in blocks of one doublet, a_3 in blocks of two
    std::function<std::size_t(Index const&)> const blocks =
        [](Index const& ix) -> std::size_t {
      return ix.label() == L"a_3" ? 4 : 2;
    };
    std::size_t assembles = 0;
    auto const got =
        evaluate_ordered_batched(forest, layout, leaves, batchable, &assembles,
                                 blocks, doublet_spaces());
    // a partial per batch of the inner loop in each batch of the outer, and
    // one per batch of the outer: 2 * 2 + 2
    CHECK(assembles == 6);
    CHECK(max_diff(got, ref) < 1e-12 * max_abs(ref));
  }

  SECTION("nested with a fused loop over a flavoured index") {
    // under the Kramers-blind loop fusion the loops over o↑_5 and o↓_5 are
    // one loop; V is sliced by it and by the loop over u_2, in either order
    struct ErasureGuard {
      ~ErasureGuard() { eval::set_loop_space_erasure(nullptr); }
    } const erasure_guard;
    eval::set_loop_space_erasure([](IndexSpace const& sp) {
      if ((sp.qns().to_int32() & mbpt::mask_v<mbpt::Spin>) == 0) return sp;
      if (mbpt::to_spin(sp.qns()) == mbpt::Spin::any) return sp;
      return mbpt::make_spinalpha(Index(sp, 1)).space();
    });
    for (auto const& c : cases) {
      INFO("loop over " << toUtf8(c.name()));
      {
        INFO("the loop over the union index outside");
        CHECK(check_scalars(c, Loops::union_outside_flavoured) > 0);
      }
      {
        INFO("the loop over the union index inside");
        CHECK(check_scalars(c, Loops::flavoured_outside_union) > 0);
      }
    }
  }
}

TEST_CASE("eval_ordered_self_image_halving_btas",
          "[eval_btas][ordered][time-reversal][doublet]") {
  // The ordered executor's half builds of values that are their own
  // time-reversal image (eval::SelfImageHalving) on the BTAS backend, whose
  // time reversal is the eager reference half exchange: the forests of the
  // TiledArray test ordered_self_image_halving, batched over the union
  // spaces declared doublet axes in blocks of one doublet, against the
  // unbatched evaluation without the identity.
  using namespace sequant;
  using namespace trs_numeric;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  Leaves leaves;
  leaves.blind = [](std::wstring_view label, std::size_t slot) {
    return label == L"C" && slot < 2;
  };
  BinarizationOptions on{.kramers_fold_intermediates = true};
  on.kramers_blindness = {
      .blind_slot =
          [](Tensor const& t, std::size_t slot) {
            return t.label() == L"C" && slot < 2;
          },
      .erase_space =
          [](IndexSpace const& sp) {
            if ((sp.qns().to_int32() & mbpt::mask_v<mbpt::Spin>) == 0)
              return sp;
            if (mbpt::to_spin(sp.qns()) == mbpt::Spin::any) return sp;
            return mbpt::make_spinalpha(Index(sp, 1)).space();
          }};
  std::function<std::size_t(Index const&)> const one_doublet =
      [](Index const&) -> std::size_t { return 2; };
  auto const union_spaces = [](Index const& ix) {
    auto const isr = get_default_context().index_basis_registry();
    return ix.space() == isr->retrieve_space(L"i") ||
           ix.space() == isr->retrieve_space(L"a");
  };
  /// runs @p e (open indices @p open) with the annotations @p anns, with
  /// the switch on and off, against the unbatched evaluation without the
  /// identity; @return the counts of the half builds
  auto const check = [&](ExprPtr const& e, IndexSet const& open,
                         container::vector<NodeBatchAnnotation> anns) {
    BT ref;
    EvalExprBTAS::annot_t layout;
    {
      auto scope = set_scoped_default_context(context(false));
      auto const t = tree(e, open, BinarizationOptions{});
      layout = t->annot();
      ref = own_value(t, layout, leaves)->get<BT>();
    }
    REQUIRE(max_abs(ref) > 0.05);
    auto scope = set_scoped_default_context(context(true));
    auto opts = on;
    opts.node_batch_axes = std::move(anns);
    container::svector<Node> const forest{tree(e, open, opts)};
    eval::SelfImageHalving h{.enabled = true};
    auto const got =
        evaluate_ordered_batched(forest, layout, leaves, union_spaces, nullptr,
                                 one_doublet, doublet_spaces(), &h);
    INFO("halved: carried " << h.carried << " contracted " << h.contracted
                            << " full " << h.full);
    CHECK(max_diff(got, ref) < 1e-12 * max_abs(ref));
    eval::SelfImageHalving h_off;
    auto const off =
        evaluate_ordered_batched(forest, layout, leaves, union_spaces, nullptr,
                                 one_doublet, doublet_spaces(), &h_off);
    CHECK(h_off.carried + h_off.contracted + h_off.full == 0);
    CHECK(max_diff(off, ref) < 1e-12 * max_abs(ref));
    return h;
  };
  auto scope = set_scoped_default_context(context(true));
  auto const gg_y = P({L"g{i_1;i_3;Κ_1}", L"g{i_3;i_2;Κ_1}", L"y{i_2;a_4}"});
  auto const gg_y_open = indices({L"i_1", L"a_4"});

  SECTION("the loop's mode carried") {
    auto const h = check(gg_y, gg_y_open,
                         external_axes(gg_y, gg_y_open, on, {Index(L"i_1")}));
    CHECK(h.carried == 2 * 2);
    CHECK(h.contracted == 0);
    CHECK(h.full == 0);
  }
  SECTION("the loop's mode contracted") {
    // a contracted loop over i_3 opened at g g
    auto anns = external_axes(gg_y, gg_y_open, on, {});
    REQUIRE(anns.size() == 2);
    anns[0].axes = {{Index(L"i_3"), BatchModeType::Contracted}};
    anns[0].opened_here = anns[0].axes;
    anns[1] = {};
    auto const h = check(gg_y, gg_y_open, anns);
    CHECK(h.carried == 0);
    CHECK(h.contracted == 2);
    CHECK(h.full == 0);
  }
  SECTION("nested doublet loops") {
    auto const gg = P({L"g{i_1;i_3;Κ_1}", L"g{i_3;i_2;Κ_1}"});
    auto const open = indices({L"i_1", L"i_2"});
    auto const h = check(
        gg, open, external_axes(gg, open, on, {Index(L"i_1"), Index(L"i_2")}));
    CHECK(h.carried == 2 * 2);
  }
  SECTION("Kramers-blind flavoured indices") {
    auto const e = P({L"g{a_1;a_2}", L"C{i↑_1,i↓_2,a_1;a_3}", L"z{a_2;i↑_1}"});
    auto const open = indices({L"i↓_2", L"a_3"});
    auto const h = check(e, open, external_axes(e, open, on, {Index(L"a_3")}));
    // W = g C in each of the three blocks of a_3
    CHECK(h.carried == 3);
    CHECK(h.full == 0);
  }
  SECTION("a value that is its own image by a renaming is built in full") {
    auto const e = P({L"g{i_1;i↓_2;Κ_1}", L"g{i_2;i↑_1;Κ_1}", L"t{i↑_1;a_4}"});
    auto const open = indices({L"i_1", L"i_2", L"i↓_2", L"a_4"});
    auto const h = check(e, open, external_axes(e, open, on, {Index(L"i_1")}));
    CHECK(h.carried == 0);
    CHECK(h.contracted == 0);
    CHECK(h.full == 2);
  }
}

TEST_CASE("eval_forest_hoisted_invariant_with_time_reversal",
          "[eval_btas][time-reversal]") {
  // The batched forest evaluator builds an intermediate invariant to its
  // batch loop once, on a fresh cache. Here that invariant, I = g h, holds a
  // leaf read as a time-reversal image (g{i_1;i↓_2;Κ_2}, a signed exchange
  // of the union mode i_1): the build needs the backend's time reversal (it
  // threw for want of one), and gives the numbers of the evaluation without
  // batching and without the identity. Its exchanged mode is not sliced by
  // the loop (Κ_1); were it, the build is refused.
  using namespace sequant;
  using namespace trs_numeric;
  using Catch::Matchers::ContainsSubstring;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  Leaves leaves;
  auto scope = set_scoped_default_context(context(true));
  auto const expr = [] {
    auto const keep = Product::Flatten::No;
    auto const I = ex<Product>(
        ExprPtrList{T(L"g{i_1;i↓_2;Κ_2}"), T(L"h{i_3;i_1;Κ_2}")}, keep);
    auto const M = ex<Product>(ExprPtrList{I, T(L"w{i↓_2;i_5;Κ_1}")}, keep);
    return ex<Product>(ExprPtrList{M, T(L"p{i_6;i_3;Κ_1}")}, keep);
  };
  auto const open = [] { return indices({L"i_5", L"i_6"}); };
  Node const off = [&] {
    auto s = set_scoped_default_context(context(false));
    return tree(expr(), open(), {});
  }();
  auto const layout = off->annot();
  auto const ref = own_value(off, layout, leaves)->get<BT>();
  REQUIRE(max_abs(ref) > 0.05);

  BinarizationOptions const on{.kramers_fold_intermediates = true};
  auto node = tree(expr(), open(), on);
  auto& I = node.left().left();
  REQUIRE(reversed(I.left()));  // g, read as an image
  auto const df =
      get_default_context().index_basis_registry()->retrieve_space(L"Κ");
  auto const accept_df = [df](Index const& ix) { return ix.space() == df; };
  // the root batches over Κ_1, contracted there; I contracts Κ_2 and is
  // invariant to the loop: hoisted, built once
  node->set_node_slice_mask({{Index(L"Κ_1"), BatchModeType::Contracted}});
  I->set_node_slice_mask({{Index(L"Κ_2"), BatchModeType::Contracted}});
  I->set_batch_order_aware(true);
  auto aops = make_btas_array_ops<BT>(space_extents());
  // counts the fetches of g, which only I holds: one if I is hoisted
  int g_fetches = 0;
  std::function<ResultPtr(Node const&)> const counting =
      [&leaves, &g_fetches](Node const& n) {
        if (n->is_tensor() && n->as_tensor().label() == L"g") ++g_fetches;
        return leaves(n);
      };
  auto cache = CacheManager<Node>::empty();
  cache.set_array_ops(&aops);
  cache.set_custom_evaluator(make_batched_custom_evaluator(
      counting, [](Index const&) -> std::size_t { return 1; }, accept_df,
      make_no_scope_guard{}, never_volatile{}));
  auto const got = evaluate(node, layout, counting, cache)->get<BT>();
  CHECK(g_fetches == 1);
  CHECK(max_diff(got, ref) < 1e-12 * max_abs(ref));
}

TEST_CASE("btas_result_slice_mode_and_write_into_slice", "[eval_btas]") {
  // the element slices the batched executors take and assemble with
  using namespace sequant;
  using BTensorD = btas::Tensor<double>;
  BTensorD t(3, 4, 5);
  double v = 0;
  for (auto& x : t) x = (v += 1.25);
  ResultPtr const r = eval_result<ResultTensorBTAS<BTensorD>>(t);
  for (std::size_t mode : {0, 1, 2}) {
    std::size_t const lo = 1, hi = mode == 0 ? 3 : 4;
    auto const s = r->slice_mode(mode, lo, hi)->get<BTensorD>();
    REQUIRE(s.extent(mode) == hi - lo);
    for (std::size_t i = 0; i != s.extent(0); ++i)
      for (std::size_t j = 0; j != s.extent(1); ++j)
        for (std::size_t k = 0; k != s.extent(2); ++k)
          CHECK(s(i, j, k) == t(i + (mode == 0 ? lo : 0),
                                j + (mode == 1 ? lo : 0),
                                k + (mode == 2 ? lo : 0)));
    // writing every slice of a partition back into a zero result rebuilds
    // the whole
    ResultPtr const z =
        eval_result<ResultTensorBTAS<BTensorD>>(BTensorD(t.range(), 0.0));
    std::size_t const n = t.extent(mode);
    for (std::size_t b = 0; b < n; b += 2) {
      std::size_t const e = std::min(n, b + 2);
      z->write_into_slice(*r->slice_mode(mode, b, e), mode, b, e);
    }
    auto const& w = z->get<BTensorD>();
    CHECK(std::equal(w.begin(), w.end(), t.begin()));
  }
  CHECK_THROWS_AS(r->slice_mode(1, 2, 5), Exception);
  CHECK_THROWS_AS(r->slice_mode(3, 0, 1), Exception);
  ResultPtr const z =
      eval_result<ResultTensorBTAS<BTensorD>>(BTensorD(t.range(), 0.0));
  CHECK_THROWS_AS(z->write_into_slice(*r->slice_mode(1, 0, 2), 1, 0, 3),
                  Exception);
}

TEST_CASE("btas_result_slice_mode_doublet_and_write_into_slice_doublet",
          "[eval_btas]") {
  // the doublet blocks a batch loop over a doublet axis takes and assembles:
  // a block [lo, hi) of the up half of a mode joined with its partner block
  // [lo + shift, hi + shift) of the down half, up part first
  using namespace sequant;
  using BTensorD = btas::Tensor<double>;
  BTensorD t(4, 6, 3);
  double v = 0;
  for (auto& x : t) x = (v += 1.25);
  ResultPtr const r = eval_result<ResultTensorBTAS<BTensorD>>(t);
  for (std::size_t mode : {0, 1}) {
    INFO("mode " << mode);
    std::size_t const half = t.extent(mode) / 2;
    for (std::size_t lo = 0; lo != half; ++lo)
      for (std::size_t hi = lo + 1; hi <= half; ++hi) {
        INFO("[" << lo << ", " << hi << ")");
        std::size_t const n = hi - lo;
        auto const s =
            r->slice_mode_doublet(mode, lo, hi, half)->get<BTensorD>();
        auto const up = r->slice_mode(mode, lo, hi)->get<BTensorD>();
        auto const dn =
            r->slice_mode(mode, lo + half, hi + half)->get<BTensorD>();
        REQUIRE(s.extent(mode) == 2 * n);
        for (std::size_t m = 0; m != 3; ++m)
          if (m != mode) REQUIRE(s.extent(m) == t.extent(m));
        // the two plain slices joined along the mode
        for (std::size_t i = 0; i != s.extent(0); ++i)
          for (std::size_t j = 0; j != s.extent(1); ++j)
            for (std::size_t k = 0; k != s.extent(2); ++k) {
              std::size_t const x = mode == 0 ? i : j;
              std::size_t const y = x < n ? x : x - n;
              auto const& part = x < n ? up : dn;
              CHECK(s(i, j, k) ==
                    part(mode == 0 ? y : i, mode == 1 ? y : j, k));
            }
      }
    // writing the doublet block of every batch of a partition of the up half
    // (blocks of two doublets, the last of one when the half is odd) back
    // into a zero result rebuilds the whole
    ResultPtr const z =
        eval_result<ResultTensorBTAS<BTensorD>>(BTensorD(t.range(), 0.0));
    for (std::size_t b = 0; b < half; b += 2) {
      std::size_t const e = std::min(half, b + 2);
      z->write_into_slice_doublet(*r->slice_mode_doublet(mode, b, e, half),
                                  mode, b, e, half);
    }
    auto const& w = z->get<BTensorD>();
    CHECK(std::equal(w.begin(), w.end(), t.begin()));
  }
  // the two blocks overlap, the partner block runs past the mode, no such
  // mode
  CHECK_THROWS_AS(r->slice_mode_doublet(1, 0, 4, 3), Exception);
  CHECK_THROWS_AS(r->slice_mode_doublet(1, 2, 4, 3), Exception);
  CHECK_THROWS_AS(r->slice_mode_doublet(3, 0, 1, 1), Exception);
  // a block that is not the doublet block written
  ResultPtr const z =
      eval_result<ResultTensorBTAS<BTensorD>>(BTensorD(t.range(), 0.0));
  CHECK_THROWS_AS(
      z->write_into_slice_doublet(*r->slice_mode(1, 0, 2), 1, 0, 2, 3),
      Exception);
  CHECK_THROWS_AS(z->write_into_slice_doublet(
                      *r->slice_mode_doublet(1, 0, 2, 3), 1, 0, 1, 3),
                  Exception);
}

TEST_CASE("btas time reversal refuses a block of an exchanged union mode",
          "[eval_btas][time-reversal]") {
  // Defence in depth for the slice guard: the backend's time reversal
  // exchanges the halves of a Kramers-union mode only over the whole space
  // (its extent, from the backend's extents, and lower bound 0). A
  // contiguous sub-block, a block symmetric about the midpoint and a block
  // rebased to zero are even, so the extent-parity check passes them, but
  // their halves are not Kramers partners. (A proto-carrying, inner mode is
  // not checked: never a batch axis, ragged, every cell [⇑ | ⇓] on its own;
  // the BTAS backend has no inner modes.)
  using namespace sequant;
  using namespace trs_numeric;
  using Catch::Matchers::ContainsSubstring;
  auto scope = set_scoped_default_context(context(true));
  auto aops = make_btas_array_ops<BT>(space_extents());
  Index::index_vector const ix{Index(L"a_2"), Index(L"i↑_5")};
  std::size_t const N = 2 * n_vir;  // the union a: [a↑ | a↓]
  // a tensor over (union a, i↑) of extent n along a, starting at lo
  auto const make = [&](long lo, std::size_t n) {
    BT t(btas::Range(std::vector<long>{lo, 0},
                     std::vector<long>{lo + static_cast<long>(n),
                                       static_cast<long>(n_occ)}));
    double v = 0;
    for (auto& x : t) {
      v += 0.5;
      x = Cplx(v, 1 - v);
    }
    return eval_result<ResultTensorBTAS<BT>>(std::move(t));
  };
  for (auto x : {HalfExchange::Signed, HalfExchange::Unsigned}) {
    INFO("entry " << static_cast<int>(x));
    container::svector<HalfExchange> const ex{x, HalfExchange::None};
    auto const whole = make(0, N);
    BT const ref = btas_time_reverse(whole->get<BT>(), ex);
    BT const got = aops.time_reverse(*whole, ix, ex, {})->get<BT>();
    CHECK(std::equal(got.begin(), got.end(), ref.begin()));
    // the first batch: [0, 2)
    CHECK_THROWS_WITH(aops.time_reverse(*make(0, 2), ix, ex, {}),
                      ContainsSubstring("not its whole space"));
    // a block symmetric about the midpoint: [1, 5)
    CHECK_THROWS_WITH(aops.time_reverse(*make(1, N - 2), ix, ex, {}),
                      ContainsSubstring("not at the start of its space"));
    // that block rebased to zero: [0, 4)
    CHECK_THROWS_WITH(aops.time_reverse(*make(0, N - 2), ix, ex, {}),
                      ContainsSubstring("not its whole space"));
    // the whole extent moved off 0
    CHECK_THROWS_WITH(aops.time_reverse(*make(1, N), ix, ex, {}),
                      ContainsSubstring("not at the start of its space"));

    // A doublet block (the slice of a batch loop over a doublet axis):
    // [up block | down block], whose halves are Kramers partners. Declared,
    // it is exchanged as the whole mode is: the doublet block of the
    // image.
    using dbl_t = container::svector<DoubletBlock>;
    for (auto const& [lo, hi] :
         std::vector<std::pair<std::size_t, std::size_t>>{
             {0, 1}, {1, 3}, {0, 3}}) {
      INFO("doublet block [" << lo << ", " << hi << ")");
      auto const block = whole->slice_mode_doublet(0, lo, hi, n_vir);
      dbl_t const declared{
          DoubletBlock{.mode = 0, .lo = lo, .hi = hi, .shift = n_vir}};
      BT const image = aops.time_reverse(*block, ix, ex, declared)->get<BT>();
      ResultPtr const ref_image = eval_result<ResultTensorBTAS<BT>>(ref);
      BT const want =
          ref_image->slice_mode_doublet(0, lo, hi, n_vir)->get<BT>();
      REQUIRE(extents_of(image) == extents_of(want));
      CHECK(std::equal(image.begin(), image.end(), want.begin()));
      // undeclared, it is a block of the space (unless it is the doublet
      // block of the whole up half, the whole space)
      if (hi - lo != n_vir)
        CHECK_THROWS_WITH(aops.time_reverse(*block, ix, ex, {}),
                          ContainsSubstring("not its whole space"));
    }
    // declared, but not of the declared extent 2 (hi - lo)
    CHECK_THROWS_WITH(
        aops.time_reverse(
            *make(0, 2), ix, ex,
            dbl_t{DoubletBlock{.mode = 0, .lo = 0, .hi = 2, .shift = n_vir}}),
        ContainsSubstring("doublet block"));
    // declared with a shift that is not half the space
    CHECK_THROWS_WITH(
        aops.time_reverse(
            *make(0, 2), ix, ex,
            dbl_t{DoubletBlock{.mode = 0, .lo = 0, .hi = 1, .shift = 2}}),
        ContainsSubstring("doublet block"));
    // declared, but moved off 0 (a BTAS slice starts at 0)
    CHECK_THROWS_WITH(
        aops.time_reverse(
            *make(1, 2), ix, ex,
            dbl_t{DoubletBlock{.mode = 0, .lo = 0, .hi = 1, .shift = n_vir}}),
        ContainsSubstring("not at the start of its space"));
    // a doublet block declared for another mode licenses no block of this one
    CHECK_THROWS_WITH(
        aops.time_reverse(
            *make(0, 2), ix, ex,
            dbl_t{DoubletBlock{.mode = 1, .lo = 0, .hi = 1, .shift = 1}}),
        ContainsSubstring("not its whole space"));
  }
  // a mode the time reversal does not exchange may be any block
  container::svector<HalfExchange> const none{HalfExchange::None,
                                              HalfExchange::None};
  CHECK_NOTHROW(aops.time_reverse(*make(1, 2), ix, none, {}));
}

TEST_CASE("schedule document records the time-reversal kind of each read",
          "[eval_btas][schedule-document][time-reversal]") {
  // record_dag spells, per occurrence, how the node at that point reads the
  // stored value: not an image (empty), an image with every mode None
  // ("conj", the conjugation alone), with an exchanged outer union mode
  // ("outer"), an exchanged inner union mode ("inner"), or both ("both")
  using namespace sequant;
  using namespace trs_numeric;
  namespace sched = sequant::eval::schedule;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto scope = set_scoped_default_context(context(true));
  auto const plain = [](std::wstring const& str) {
    auto const t = T(str)->as<Tensor>();
    return ex<Tensor>(t.label(), bra(t.bra()), ket(t.ket()), aux(t.aux()),
                      Symmetry::Nonsymm, BraKetSymmetry::Nonsymm,
                      ColumnSymmetry::Nonsymm, KramersSymmetry::Nonsymm);
  };
  auto const keep = Product::Flatten::No;
  // R1 = (p{a_2;a↓_1} q{a↓_1;i↓_5}) s{i↓_5;a_2}: V' an image (outer a_2),
  // q one with every mode None, s and the scalar R1 no image
  auto const r1 = ex<Product>(
      ExprPtrList{
          ex<Product>(ExprPtrList{T(L"p{a_2;a↓_1}"), T(L"q{a↓_1;i↓_5}")}, keep),
          plain(L"s{i↓_5;a_2}")},
      keep);
  // R2 = u{a_3<i↓_6>;i↓_6} w{i↓_6;a_3<i↓_6>}: the composite a_3<i↓_6> of the
  // union virtual space is an inner union mode
  auto const r2 = ex<Product>(
      ExprPtrList{T(L"u{a_3<i↓_6>;i↓_6}"), plain(L"w{i↓_6;a_3<i↓_6>}")}, keep);
  BinarizationOptions const on{.kramers_fold_intermediates = true};
  container::svector<Node> const forest{tree(r1, {}, on), tree(r2, {}, on)};
  // the kind each node's own transform says, independently of the record
  auto const kind_of = [](Node const& n) -> std::string {
    auto const& tr = n->canon_transform().time_reversed;
    if (!tr) return {};
    bool outer = false, inner = false;
    auto const& ix = n->canon_indices();
    for (std::size_t k = 0; k != tr->size(); ++k)
      if ((*tr)[k] != HalfExchange::None)
        (ix[k].has_proto_indices() ? inner : outer) = true;
    return outer && inner ? "both" : outer ? "outer" : inner ? "inner" : "conj";
  };
  REQUIRE(kind_of(forest[0].left()) == "outer");
  REQUIRE(kind_of(forest[0].left().right()) == "conj");
  REQUIRE(kind_of(forest[0].right()).empty());
  REQUIRE(kind_of(forest[0]).empty());
  INFO("u " << kind_of(forest[1].left()));
  CHECK(kind_of(forest[1].left()) == "inner");

  BatchPolicy policy;
  eval::dryrun::SizeRegime regime;
  for (auto const& [k, e] : space_extents()) regime.space_extent[k] = e;
  eval::dryrun::CostModel const cm{regime};
  std::function<std::size_t(Index const&)> const block_of =
      [](Index const&) -> std::size_t { return 1; };
  auto const rich = eval::compute_dag_boulevard(forest, cm, block_of);
  auto const legality = eval::analyze_legality(rich, forest, policy);
  auto const ordered = eval::build_ordered_schedule(
      rich, legality, policy, std::initializer_list<std::wstring>{});
  std::vector<sched::RootRecord> roots(2);
  for (std::size_t r = 0; r != 2; ++r) {
    roots[r].label = "R" + std::to_string(r + 1);
    roots[r].terms.resize(1);
    roots[r].terms[0].key = roots[r].label;
  }
  auto const dag = sched::record_dag(rich, legality, ordered, forest, roots);
  // every occurrence of every value: the kind of the node at that point
  std::map<std::string, std::size_t> seen;
  std::size_t n_occ = 0;
  for (auto const& v : dag.values)
    for (auto const& o : v.occurrences) {
      ++n_occ;
      ++seen[o.time_reversal];
    }
  INFO("kinds recorded: " << [&] {
    std::string s;
    for (auto const& [k, c] : seen)
      s += "'" + k + "' x" + std::to_string(c) + " ";
    return s;
  }());
  REQUIRE(n_occ > 0);
  CHECK(seen.count("outer"));
  CHECK(seen.count("conj"));
  CHECK(seen.count(""));
  CHECK(seen.count("inner"));
  // value by value, against the node's own transform (the record lists the
  // occurrences in the order of their points; the first is the value's id)
  for (auto const& v : dag.values)
    for (auto const& o : v.occurrences) {
      auto const& node = [&]() -> Node const& {
        std::size_t const t = o.term == "R1" ? 0 : 1;
        // the node with this ordinal in the term's post-order
        std::vector<Node const*> post;
        auto walk = [&](auto&& self, Node const& n) -> void {
          if (!n.leaf()) {
            self(self, n.left());
            self(self, n.right());
          }
          post.push_back(&n);
        };
        walk(walk, forest[t]);
        REQUIRE(o.node < post.size());
        return *post[o.node];
      }();
      CHECK(o.time_reversal == kind_of(node));
    }
}

TEST_CASE("eval_forest_time_reversal_batched_reads",
          "[eval_btas][time-reversal]") {
  // The batched forest evaluator, a real run: the scalar R = V' s with
  // V' = p{a_2;a↓_1} q{a↓_1;i↓_5}, read as the image of its ↑ spelling (a
  // signed exchange of the union mode a_2, entry None on i↓_5), and s without
  // time-reversal symmetry (read as it is). The root contracts a_2 and i↓_5
  // and is batched over one of them; V' is evaluated per block and read
  // through its transform as a slice along the loop's axis. Along the
  // flavoured i↓_5 that is the image of the block: the numbers are those of
  // the evaluation without batching and without the identity. Along the union
  // a_2 the halves exchanged inside a block are not the time reversal: the
  // read is refused.
  using namespace sequant;
  using namespace trs_numeric;
  using Catch::Matchers::ContainsSubstring;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  Leaves leaves;
  auto scope = set_scoped_default_context(context(true));
  auto const plain = [](std::wstring const& str) {
    auto const t = T(str)->as<Tensor>();
    return ex<Tensor>(t.label(), bra(t.bra()), ket(t.ket()), aux(t.aux()),
                      Symmetry::Nonsymm, BraKetSymmetry::Nonsymm,
                      ColumnSymmetry::Nonsymm, KramersSymmetry::Nonsymm);
  };
  auto const expr = [&] {
    auto const keep = Product::Flatten::No;
    auto const V =
        ex<Product>(ExprPtrList{T(L"p{a_2;a↓_1}"), T(L"q{a↓_1;i↓_5}")}, keep);
    return ex<Product>(ExprPtrList{V, plain(L"s{i↓_5;a_2}")}, keep);
  };
  Cplx const ref = [&] {
    auto s = set_scoped_default_context(context(false));
    auto const off = tree(expr(), {}, {});
    return own_value(off, off->annot(), leaves)->get<Cplx>();
  }();
  REQUIRE(std::abs(ref) > 0.05);
  auto const run = [&](Index const& axis, std::size_t block,
                       std::set<std::wstring> const& doublets = {}) {
    BinarizationOptions const on{.kramers_fold_intermediates = true};
    auto node = tree(expr(), {}, on);
    REQUIRE(reversed(node.left()));
    REQUIRE_FALSE(reversed(node));
    node->set_node_slice_mask({{axis, BatchModeType::Contracted}});
    auto aops = make_btas_array_ops<BT>(space_extents(), doublets);
    auto cache = CacheManager<Node>::empty();
    cache.set_array_ops(&aops);
    cache.set_custom_evaluator(make_batched_custom_evaluator(
        std::function<ResultPtr(Node const&)>{
            [&leaves](Node const& n) { return leaves(n); }},
        [block](Index const&) -> std::size_t { return block; },
        [axis](Index const& ix) { return ix.space() == axis.space(); },
        make_no_scope_guard{}, never_volatile{}));
    return evaluate(node, node->annot(), leaves, cache)->get<Cplx>();
  };
  SECTION("batched over the flavoured mode") {
    for (std::size_t block : {1, 2})
      CHECK(std::abs(run(Index(L"i↓_5"), block) - ref) < 1e-12 * std::abs(ref));
  }
  SECTION("batched over the union mode") {
    // refused by the loop's axis: the reversed leaf p{a_2;a↓_1} is read in
    // the loop over a_2. (The forest fetches a leaf whole, reads it through
    // its transform and slices it afterwards, so in this run the unguarded
    // read would be right; the guard refuses every read of an exchanged mode
    // inside a loop over it, as a union batch axis is not supported.)
    CHECK_THROWS_WITH(run(Index(L"a_2"), 2),
                      ContainsSubstring("time-reversal image") &&
                          ContainsSubstring("Kramers-union mode"));
  }
  SECTION("batched over the union mode declared a doublet axis") {
    // the forest slices a value by contiguous blocks of the batches: over a
    // doublet axis those are blocks of the up half, which would cover half
    // the space. Refused when the loop over it is picked, whatever it reads;
    // a loop over another axis is not
    CHECK_THROWS_WITH(run(Index(L"a_2"), 2, doublet_spaces()),
                      ContainsSubstring("doublet axis"));
    CHECK(std::abs(run(Index(L"i↓_5"), 1, doublet_spaces()) - ref) <
          1e-12 * std::abs(ref));
  }
  SECTION("a reversed root batched over its own modes") {
    // V' itself the root, batched over an open index (an external loop)
    auto const V = [] { return P({L"p{a_2;a↓_1}", L"q{a↓_1;i↓_5}"}); };
    auto const open = [] { return indices({L"a_2", L"i↓_5"}); };
    Node const off_root = [&] {
      auto s = set_scoped_default_context(context(false));
      return tree(V(), open(), {});
    }();
    auto const layout = off_root->annot();
    auto const vref = own_value(off_root, layout, leaves)->get<BT>();
    REQUIRE(max_abs(vref) > 0.05);
    auto const run_root = [&](Index const& axis) {
      BinarizationOptions const on{.kramers_fold_intermediates = true};
      auto node = tree(V(), open(), on);
      REQUIRE(reversed(node));
      node->set_node_slice_mask({{axis, BatchModeType::External}});
      auto aops = make_btas_array_ops<BT>(space_extents());
      auto cache = CacheManager<Node>::empty();
      cache.set_array_ops(&aops);
      cache.set_custom_evaluator(make_batched_custom_evaluator(
          std::function<ResultPtr(Node const&)>{
              [&leaves](Node const& n) { return leaves(n); }},
          [](Index const&) -> std::size_t { return 2; },
          [axis](Index const& ix) { return ix.space() == axis.space(); },
          make_no_scope_guard{}, never_volatile{}));
      return evaluate(node, layout, leaves, cache)->get<BT>();
    };
    CHECK(max_diff(run_root(Index(L"i↓_5")), vref) < 1e-12 * max_abs(vref));
    CHECK_THROWS_WITH(run_root(Index(L"a_2")),
                      ContainsSubstring("time-reversal image") &&
                          ContainsSubstring("Kramers-union mode"));
  }
}

TEST_CASE("eval_ordered_time_reversal_flavoured_loops",
          "[eval_btas][ordered][time-reversal]") {
  // A family over flavoured loops: V↑ = p{a_2;a↑_1} q{a↑_1;i↑_5} and its
  // image V↓ in two roots that contract the occupied index with r and s, each
  // root batched over its own flavour of it (a contracted loop opened at the
  // root; V sliced on it, entry None). Under the Kramers-blind loop fusion
  // the ↑ and ↓ loops are one loop: V is built once per block inside it and
  // the member reads that slice. Without the fusion they are two loops: V,
  // shared by both, is built whole outside them and each member reads it
  // sliced by its own loop. Either way the numbers are those of the
  // evaluation without batching and without the identity. (A value sliced by
  // the loop over one flavour and read as an image inside the loop over the
  // other is refused: see eval_ordered_time_reversal_flavour_loop_check.)
  using namespace sequant;
  using namespace trs_numeric;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  Leaves leaves;
  auto const root = [](std::wstring const& f, std::wstring const& r) {
    return P({L"p{a_2;a" + f + L"_1}", L"q{a" + f + L"_1;i" + f + L"_5}",
              r + L"{i" + f + L"_5;a_7}"});
  };
  auto const forest_of = [&](bool fold) {
    auto scope = set_scoped_default_context(context(fold));
    // the expressions are spelled in the context of the trees
    std::vector<ExprPtr> const exprs{root(L"↑", L"r"), root(L"↓", L"s")};
    auto const open = indices({L"a_2", L"a_7"});
    BinarizationOptions opts{.kramers_fold_intermediates = fold};
    container::svector<Node> f;
    for (std::size_t k = 0; k != 2; ++k) {
      Index const occ(k == 0 ? L"i↑_5" : L"i↓_5");
      opts.node_batch_axes = external_axes(exprs[k], open, opts, {occ}, occ);
      f.push_back(tree(exprs[k], open, opts));
    }
    return f;
  };
  auto const flavoured_occ = [](Index const& ix) {
    auto const isr = get_default_context().index_basis_registry();
    return ix.space() == isr->retrieve_space(L"i↑") ||
           ix.space() == isr->retrieve_space(L"i↓");
  };
  struct ErasureGuard {
    ~ErasureGuard() { eval::set_loop_space_erasure(nullptr); }
  } const erasure_guard;

  auto scope = set_scoped_default_context(context(true));
  auto const off = forest_of(false);
  auto const layout = off[0]->annot();
  BT ref;
  for (auto const& r : off) {
    auto const v = own_value(r, layout, leaves)->get<BT>();
    ref = ref.empty() ? v : combined(ref, v, 1, 1);
  }
  REQUIRE(max_abs(ref) > 0.05);
  auto const forest = forest_of(true);
  REQUIRE(forest[0].left()->hash_value() == forest[1].left()->hash_value());
  REQUIRE(reversed(forest[0].left()) != reversed(forest[1].left()));

  SECTION("with the loop fusion") {
    // MPQC's Kramers-blind loop fusion: the erased space of either flavour is
    // the ↑ one
    eval::set_loop_space_erasure([](IndexSpace const& s) {
      if ((s.qns().to_int32() & mbpt::mask_v<mbpt::Spin>) == 0) return s;
      if (mbpt::to_spin(s.qns()) == mbpt::Spin::any) return s;
      return mbpt::make_spinalpha(Index(s, 1)).space();
    });
    std::size_t assembles = 0;
    auto const got = evaluate_ordered_batched(forest, layout, leaves,
                                              flavoured_occ, &assembles);
    CHECK(max_diff(got, ref) < 1e-12 * max_abs(ref));
  }

  SECTION("without the loop fusion") {
    std::size_t assembles = 0;
    auto const got = evaluate_ordered_batched(forest, layout, leaves,
                                              flavoured_occ, &assembles);
    CHECK(max_diff(got, ref) < 1e-12 * max_abs(ref));
  }
}

TEST_CASE("eval_ordered_time_reversal_flavour_loop_check",
          "[eval_btas][ordered][time-reversal]") {
  // The ordered executor's check of a value read or stored as an image: a
  // flavoured position (entry None) sliced by the loop over the reader's own
  // flavour passes; sliced by the loop over the other flavour it is refused,
  // unless the Kramers-blind loop fusion makes the two loops one. A node
  // that is not an image is not checked.
  using namespace sequant;
  using namespace trs_numeric;
  using Catch::Matchers::ContainsSubstring;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  auto scope = set_scoped_default_context(context(true));
  BinarizationOptions const on{.kramers_fold_intermediates = true};
  auto const open = indices({L"a_2", L"i↓_5"});
  auto const Vr = tree(P({L"p{a_2;a↓_1}", L"q{a↓_1;i↓_5}"}), open, on);
  REQUIRE(reversed(Vr));
  auto const pos = index_position(Vr, Index(L"i↓_5"));
  REQUIRE(pos);
  auto const loop = [](wchar_t const* axis, wchar_t const* space) {
    return BatchContextEntry{
        .axis = Index(axis),
        .level = DagScopeLevel{.depth = 1, .space = space, .loop_slot = 0},
        .range = {0, 1}};
  };
  auto const check = [&](BatchContextEntry const& e) {
    eval::BatchContext const ctx{e};
    container::svector<std::pair<std::size_t, LoopKey>> const slicing{
        {*pos, e.level.key()}};
    eval::detail::check_reversed_slicing_loops(Vr, slicing, ctx);
  };
  CHECK_NOTHROW(check(loop(L"i↓_7", L"i↓")));
  CHECK_THROWS_WITH(check(loop(L"i↑_7", L"i↑")),
                    ContainsSubstring("Kramers-blind loop fusion") &&
                        ContainsSubstring(Vr->label()));
  CHECK_THROWS_AS(check(loop(L"i↑_7", L"i↑")), SlicedTimeReversalImage);
  {
    struct ErasureGuard {
      ~ErasureGuard() { eval::set_loop_space_erasure(nullptr); }
    } const erasure_guard;
    eval::set_loop_space_erasure([](IndexSpace const& s) {
      if ((s.qns().to_int32() & mbpt::mask_v<mbpt::Spin>) == 0) return s;
      if (mbpt::to_spin(s.qns()) == mbpt::Spin::any) return s;
      return mbpt::make_spinalpha(Index(s, 1)).space();
    });
    CHECK_NOTHROW(check(loop(L"i↑_7", L"i↑")));
  }
  // the representative is not an image: no check
  auto const V = tree(P({L"p{a_2;a↑_1}", L"q{a↑_1;i↑_5}"}),
                      indices({L"a_2", L"i↑_5"}), on);
  REQUIRE_FALSE(reversed(V));
  eval::BatchContext const ctx{loop(L"i↓_7", L"i↓")};
  container::svector<std::pair<std::size_t, LoopKey>> const slicing{
      {*index_position(V, Index(L"i↑_5")), ctx.front().level.key()}};
  CHECK_NOTHROW(eval::detail::check_reversed_slicing_loops(V, slicing, ctx));
}

TEST_CASE("eval_ordered_time_reversal_btas",
          "[eval_btas][ordered][time-reversal]") {
  // The ordered executor with the time-reversal identity on, over three roots
  // laid out (a_2, i↓_5): operands read as images (the reversed leaves); a
  // root read as an image, N = p{a_2;a↓_1} q{a↓_1;i↓_5}, whose one signed
  // exchange (the union mode a_2) makes the inverse a store applies differ
  // from the transform a read applies; the same value inside a second root,
  // relabeled (i↓_9 for i↓_5), and as its image p{a_2;a↑_1} q{a↑_1;i↑_9}
  // inside a third. The sum of the roots equals that of the forest
  // evaluation with the identity on and that with the identity off; a wrong
  // relation does not.
  using namespace sequant;
  using namespace trs_numeric;
  auto lax = sequant::tests::scoped_lax_braket_pairing();
  BinarizationOptions const on{.kramers_fold_intermediates = true};
  BinarizationOptions const off{};
  auto const forest = [&](bool fold) {
    auto scope = set_scoped_default_context(context(fold));
    // the indices are read in the context of the trees
    auto const open = indices({L"a_2", L"i↓_5"});
    container::svector<Node> roots;
    for (auto const& e :
         {P({L"p{a_2;a↓_1}", L"q{a↓_1;i↓_5}"}),
          P({L"p{a_2;a↓_1}", L"q{a↓_1;i↓_9}", L"r{i↓_9;i↓_5}"}),
          P({L"p{a_2;a↑_1}", L"q{a↑_1;i↑_9}", L"u{i↑_9;i↓_5}"})})
      roots.push_back(tree(e, open, fold ? on : off));
    return roots;
  };
  auto const on_roots = forest(true);
  auto const off_roots = forest(false);
  auto scope = set_scoped_default_context(context(true));
  // N, a root read as its image with one signed exchange, is one value with
  // the first factor of the other two roots
  auto const& N = on_roots[0];
  REQUIRE(reversed(N));
  REQUIRE(N->canon_transform().n_signed() % 2 == 1);
  REQUIRE(N->hash_value() == on_roots[1].left()->hash_value());
  REQUIRE(N->hash_value() == on_roots[2].left()->hash_value());
  REQUIRE(reversed(on_roots[1].left()));
  REQUIRE_FALSE(reversed(on_roots[2].left()));

  Leaves leaves;
  auto const& aops = array_ops();
  auto const layout = off_roots[0]->annot();
  auto const sum_of = [&](container::svector<Node> const& roots, bool shared) {
    auto cache = cache_manager(roots);
    cache.set_array_ops(&aops);
    BT total;
    for (auto const& r : roots) {
      auto const v = shared ? evaluate(r, layout, leaves, cache)
                            : own_value(r, layout, leaves);
      if (total.empty())
        total = v->get<BT>();
      else
        total = combined(total, v->get<BT>(), 1, 1);
    }
    return total;
  };
  auto const ref = sum_of(off_roots, false);
  REQUIRE(max_abs(ref) > 0.05);
  CHECK(max_diff(sum_of(on_roots, true), ref) < 1e-12 * max_abs(ref));

  // the ordered executor over the three roots
  BatchPolicy const policy;
  eval::dryrun::SizeRegime const regime;
  eval::dryrun::CostModel const cm{regime};
  auto const block_of = [](Index const&) -> std::size_t { return 1; };
  std::function<std::size_t(Index const&)> const target =
      [](Index const&) -> std::size_t { return 1; };
  auto const rich = eval::compute_dag_boulevard(on_roots, cm, block_of);
  auto const legality = eval::analyze_legality(rich, on_roots, policy);
  auto const ordered = eval::build_ordered_schedule(rich, legality, policy, {});
  auto cache = CacheManager<Node>::empty();
  cache.set_array_ops(&aops);
  auto const got = eval::evaluate_ordered_schedule(
                       on_roots, ordered, rich, layout, leaves, cache, target)
                       ->get<BT>();
  CHECK(max_diff(got, ref) < 1e-12 * max_abs(ref));

  // a wrong relation: the reversed root read from the stored value of its
  // image with the opposite sign
  auto const& rep = on_roots[2].left();
  auto const& member = N;
  auto const stored = convert_canon_orientation(
      rep, own_value(rep, rep->annot(), leaves), &aops);
  std::array<std::any, 2> const to_layout{member->annot(), layout};
  auto const right =
      read_canon_orientation(member, stored, &aops)->permute(to_layout);
  auto const bad = detail::transform_result(
                       member, stored, wrong(member->canon_transform()), &aops)
                       ->permute(to_layout);
  auto const wrong_total =
      combined(ref, combined(bad->get<BT>(), right->get<BT>(), 1, -1), 1, 1);
  CHECK(max_diff(got, wrong_total) > 0.1 * max_abs(ref));
}

TEST_CASE("a leaf evaluator declares that it reads slot variances",
          "[eval_btas]") {
  using namespace sequant;
  using BTensorD = btas::Tensor<double>;
  using Catch::Matchers::ContainsSubstring;

  std::srand(2023);
  auto yield = rand_tensor_yield<BTensorD>{2, 4};
  const auto layout =
      EvalExprBTAS::layout(deserialize<ExprPtr>(L"X{a1;i1}")->as<Tensor>());

  // leaves without variances are fetched from any leaf evaluator
  const auto plain = eval_node(deserialize(L"t{a1;a2} * f{a2;i1}"));
  REQUIRE_NOTHROW(evaluate(plain, layout, yield));
  REQUIRE_NOTHROW(evaluate(plain, layout, variance_aware(std::ref(yield))));

  // a leaf with a variance only from one that declares that it reads them
  const auto marked = eval_node(deserialize(L"t{a1;˄a2} * f{˅a2;i1}"));
  REQUIRE_THROWS_WITH(evaluate(marked, layout, yield),
                      ContainsSubstring("variance_aware"));
  const auto aware = variance_aware(std::ref(yield));
  REQUIRE_NOTHROW(evaluate(marked, layout, aware));
  // a reference to an evaluator declares what the evaluator does
  REQUIRE_NOTHROW(evaluate(marked, layout, std::ref(aware)));
  static_assert(sequant::meta::variance_aware_leaf_evaluator<decltype(aware)&>);
  static_assert(!sequant::meta::variance_aware_leaf_evaluator<
                std::reference_wrapper<rand_tensor_yield<BTensorD>>>);
}
