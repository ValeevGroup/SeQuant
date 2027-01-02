#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "catch2_sequant.hpp"

#include <SeQuant/core/context.hpp>
#include <SeQuant/core/eval/backends/tapp/array_ops.hpp>
#include <SeQuant/core/eval/backends/tapp/eval_expr.hpp>
#include <SeQuant/core/eval/backends/tapp/result.hpp>
#include <SeQuant/core/eval/eval.hpp>
#include <SeQuant/core/expressions/result_expr.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/optimize/optimize.hpp>
#include <SeQuant/domain/mbpt/biorthogonalization.hpp>

#include <boost/regex.hpp>

#include <range/v3/algorithm/all_of.hpp>
#include <range/v3/view/all.hpp>
#include <range/v3/view/split.hpp>
#include <range/v3/view/transform.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <string>
#include <vector>

namespace {

auto eval_node(sequant::ExprPtr const& expr) {
  using namespace sequant;
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  return binarize<EvalExprTAPP>(expr);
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
      sequant::deserialize(
          spec, {.def_perm_symm = sequant::Symmetry::Nonsymm,
                 .def_braket_symm = sequant::Hermiticity::NonHermitian})
          ->as<sequant::Tensor>());
}

using TAPPTensorD = sequant::TAPPTensor<double>;

template <typename Tensor_t>
class rand_tensor_yield {
 private:
  size_t const nocc_;
  size_t const nvirt_;
  mutable std::map<std::wstring, sequant::ResultPtr> label_to_tnsr_;

 public:
  rand_tensor_yield(size_t noccupied, size_t nvirtual)
      : nocc_{noccupied}, nvirt_{nvirtual} {}

  [[nodiscard]] Tensor_t make_rand_tensor(sequant::Tensor const& tnsr) const {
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

    auto extents =
        tnsr.const_braket_indices() | transform([this, &ibr](auto const& idx) {
          return static_cast<int64_t>(
              idx.space() == ibr->retrieve_space(L"i") ? nocc_ : nvirt_);
        }) |
        ranges::to<sequant::container::svector<int64_t>>;

    auto result = Tensor_t{extents};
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
    return sequant::make_tapp_array_ops<Tensor_t>(
        {{bk(L"i"), nocc_}, {bk(L"a"), nvirt_}});
  }

  sequant::ResultPtr operator()(sequant::Tensor const& tnsr) const {
    using namespace sequant;
    std::wstring const label = tensor_to_key(tnsr);
    if (auto&& found = label_to_tnsr_.find(label);
        found != label_to_tnsr_.end()) {
      return found->second;
    }
    auto t = make_rand_tensor(tnsr);
    auto&& success = label_to_tnsr_.emplace(
        label, eval_result<ResultTensorTAPP<Tensor_t>>(std::move(t)));
    SEQUANT_ASSERT(success.second && "couldn't store tensor!");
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
container::svector<int64_t> tidxs(Iterable const& indices) noexcept {
  return sequant::EvalExprTAPP::index_hash(indices) |
         ranges::to<container::svector<int64_t>>;
}

container::svector<int64_t> tidxs(Tensor const& tnsr) noexcept {
  return sequant::EvalExprTAPP::layout(tnsr);
}

container::svector<int64_t> tidxs(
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

container::svector<int64_t> tidxs(std::wstring const& csv) noexcept {
  using ranges::views::all;
  using ranges::views::split;
  using ranges::views::transform;
  auto const detersed = terse_index(csv);
  return tidxs(detersed | split(L',') |
               transform([](auto&& v) { return ranges::to<std::wstring>(v); }));
}

}  // namespace

TEST_CASE("eval_with_tapp", "[eval_tapp]") {
  using ranges::views::transform;
  using namespace sequant;

  auto norm = [](TAPPTensorD const& tnsr) {
    return std::sqrt(tapp_ops::dotc(tnsr, tnsr));
  };

  std::srand(2023);
  const size_t nocc = 2, nvirt = 20;
  auto yield_ = rand_tensor_yield<TAPPTensorD>{nocc, nvirt};
  auto yield = [&yield_](std::wstring_view lbl) -> TAPPTensorD const& {
    return yield_(lbl)->get<TAPPTensorD>();
  };

  auto eval = [&yield_](sequant::ExprPtr const& expr,
                        container::svector<int64_t> const& target_labels) {
    return evaluate(eval_node(expr), target_labels, yield_)->get<TAPPTensorD>();
  };

  auto eval_symm = [&yield_](sequant::ExprPtr const& expr,
                             container::svector<int64_t> const& target_labels) {
    return evaluate_symm(eval_node(expr), target_labels, yield_)
        ->get<TAPPTensorD>();
  };

  auto eval_antisymm = [&yield_](
                           sequant::ExprPtr const& expr,
                           container::svector<int64_t> const& target_labels) {
    return evaluate_antisymm(eval_node(expr), target_labels, yield_)
        ->get<TAPPTensorD>();
  };

  auto eval_biorthogonal_nns_project =
      [&yield_](sequant::ExprPtr const& expr,
                container::svector<int64_t> const& target_labels) {
        auto result = evaluate(eval_node(expr), target_labels, yield_);
        return mbpt::biorthogonal_nns_project(
            result->get<TAPPTensorD>(),
            eval_node(expr)->as_tensor().bra_rank());
      };

  auto parse_antisymm = [](auto const& xpr) {
    return deserialize(xpr,
                       {.def_perm_symm = sequant::Symmetry::Antisymm,
                        .def_braket_symm = sequant::Hermiticity::NonHermitian});
  };

  SECTION("Summation") {
    auto expr1 = parse_antisymm(L"t_{a1}^{i1} + f_{i1}^{a1}");
    auto const tidx1 = tidxs(expr1, {0});
    auto eval1 = eval(expr1, tidx1);

    auto man1 = yield(L"t{v;o}");
    TAPPTensorD f_permuted;
    tapp_ops::permute(yield(L"f{o;v}"), {0, 1}, f_permuted, {1, 0});
    man1 += f_permuted;

    REQUIRE(norm(eval1) == Catch::Approx(norm(man1)));

    auto expr2 = parse_antisymm(L"2 * t_{a1}^{i1} + 3/2 * f_{i1}^{a1}");
    auto const tidx2 = tidxs(expr2, {0, 0});
    auto eval2 = eval(expr2, tidx2);

    auto man2 = yield(L"t{v;o}");
    tapp_ops::scal(2.0, man2);
    TAPPTensorD temp;
    tapp_ops::permute(yield(L"f{o;v}"), {0, 1}, temp, {1, 0});
    tapp_ops::scal(1.5, temp);
    man2 += temp;

    REQUIRE(norm(eval2) == Catch::Approx(norm(man2)));
  }

  SECTION("Product") {
    auto expr1 =
        parse_antisymm(L"1/2 * g_{i2,i4}^{a2,a4} * t_{a1,a2}^{ i1, i2}");
    auto const tidx1 = tidxs(L"i1,i4,a1,a4");
    auto eval1 = eval(expr1, tidx1);

    // the layout of a head: its indices as written, sorted or not
    {
      const auto head =
          deserialize<sequant::ExprPtr>(L"X{i1,a4;a1,i4}")->as<Tensor>();
      REQUIRE(EvalExprTAPP::layout(head) == tidxs(L"i1,a4,a1,i4"));
      const auto in_head =
          evaluate(binarize<EvalExprTAPP>(sequant::ResultExpr(head, expr1)),
                   EvalExprTAPP::layout(head), yield_)
              ->get<TAPPTensorD>();
      const auto expected = eval(expr1, tidxs(L"i1,a4,a1,i4"));
      REQUIRE(in_head.extents() == expected.extents());
      REQUIRE(in_head.extents() != eval1.extents());
      // element by element: the extents do not tell apart a swap of modes of
      // the same space, nor does a norm
      REQUIRE(std::equal(in_head.data(), in_head.data() + in_head.volume(),
                         expected.data()));
    }

    // mnemonics
    // ===
    // i looks like 1
    // a looks like 7

    TAPPTensorD man1;
    auto const& g = yield(L"g{o,o;v,v}");
    auto const& t2 = yield(L"t{v,v;o,o}");
    tapp_ops::contract(0.5, g, {12, 14, 72, 74}, t2, {71, 72, 11, 12}, 0.0,
                       man1, {11, 14, 71, 74});
    REQUIRE(norm(eval1) == Catch::Approx(norm(man1)));

    auto expr2 = parse_antisymm(
        L"-1/4 * g_{i3,i4}^{a3,a4} * t_{a1,a3}^{i3,i4} * t_{a2,a4}^{ i1, "
        L"i2}");
    auto tidx2 = tidxs(L"i1,i2,a1,a2");
    auto eval2 = eval(expr2, tidx2);

    TAPPTensorD man2, temp2;
    tapp_ops::contract(1.0, g, {13, 14, 73, 74}, t2, {71, 73, 13, 14}, 0.0,
                       temp2, {71, 74});
    tapp_ops::contract(-0.25, temp2, {71, 74}, t2, {72, 74, 11, 12}, 0.0, man2,
                       {11, 12, 71, 72});
    REQUIRE(norm(eval2) == Catch::Approx(norm(man2)));
  }

  SECTION("Summation and Product") {
    auto expr1 = parse_antisymm(
        L"-1/4 * g_{i3,i4}^{a3,a4} * t_{a2,a4}^{i1,i2} * t_{a1,a3}^{i3,i4}"
        " + "
        " 1/16 * g_{i3,i4}^{a3,a4} * t_{a1,a2}^{i3,i4} * "
        "t_{a3,a4}^{i1,i2}");
    auto tidx1 = tidxs(L"i1,i2,a1,a2");
    auto eval1 = eval(expr1, tidx1);

    auto const& g = yield(L"g{o,o;v,v}");
    auto const& t2 = yield(L"t{v,v;o,o}");
    TAPPTensorD temp1, man1;
    tapp_ops::contract(1.0, g, {13, 14, 73, 74}, t2, {71, 73, 13, 14}, 0.0,
                       temp1, {71, 74});
    tapp_ops::contract((-1 / 4.0), temp1, {71, 74}, t2, {72, 74, 11, 12}, 0.0,
                       man1, {11, 12, 71, 72});
    temp1.clear();
    tapp_ops::contract(1.0, g, {13, 14, 73, 74}, t2, {73, 74, 11, 12}, 0.0,
                       temp1, {11, 12, 13, 14});
    TAPPTensorD temp2;
    tapp_ops::contract((1 / 16.0), temp1, {11, 12, 13, 14}, t2,
                       {71, 72, 13, 14}, 0.0, temp2, {11, 12, 71, 72});
    man1 += temp2;
    temp1.clear();
    temp2.clear();
    REQUIRE(norm(eval1) == Catch::Approx(norm(man1)));
  }

  SECTION("Antisymmetrization") {
    auto expr1 = parse_antisymm(L"g_{i1, i2}^{a1, a2}");
    auto tidx1 = tidxs(L"i_1,i_2,a_1,a_2");
    auto eval1 = eval_antisymm(expr1, tidx1);

    auto const& g = yield(L"g{o,o;v,v}");
    TAPPTensorD man1{g.extents()};
    man1.fill(0);
    TAPPTensorD temp_as{g.extents()};
    temp_as.fill(0);

    TAPPTensorD perm_res;
    tapp_ops::permute(g, {0, 1, 2, 3}, perm_res, {0, 1, 2, 3});
    man1 += perm_res;

    tapp_ops::permute(g, {0, 1, 2, 3}, perm_res, {1, 0, 2, 3});
    tapp_ops::scal(-1.0, perm_res);
    man1 += perm_res;

    tapp_ops::permute(g, {0, 1, 2, 3}, perm_res, {0, 1, 3, 2});
    tapp_ops::scal(-1.0, perm_res);
    man1 += perm_res;

    tapp_ops::permute(g, {0, 1, 2, 3}, perm_res, {1, 0, 3, 2});
    man1 += perm_res;

    tapp_ops::scal(0.25, man1);

    REQUIRE(norm(eval1) == Catch::Approx(norm(man1)));

    auto expr2 = parse_antisymm(L"R_{a1,a2}^{i1}");
    auto tidx2 = tidxs(L"a_1,a_2,i_1");
    auto eval2 = eval_antisymm(expr2, tidx2);

    auto const& r = yield(L"R{v,v;o}");
    TAPPTensorD man2{r.extents()};
    man2.fill(0.0);
    TAPPTensorD temp2_as{r.extents()};
    temp2_as.fill(0.0);

    tapp_ops::permute(r, {0, 1, 2}, perm_res, {0, 1, 2});
    man2 += perm_res;

    tapp_ops::permute(r, {0, 1, 2}, perm_res, {1, 0, 2});
    tapp_ops::scal(-1.0, perm_res);
    man2 += perm_res;
    tapp_ops::scal(0.5, man2);

    REQUIRE(norm(eval2) == Catch::Approx(norm(man2)));
  }

  SECTION("Symmetrization") {
    auto expr1 = parse_antisymm(L"g_{i1, i2}^{a1, a2}");
    auto tidx1 = tidxs(L"i_1,i_2,a_1,a_2");
    auto eval1 = eval_symm(expr1, tidx1);

    auto const& g = yield(L"g{o,o;v,v}");

    TAPPTensorD man1{g.extents()};
    man1.fill(0);

    TAPPTensorD perm_res;
    tapp_ops::permute(g, {0, 1, 2, 3}, perm_res, {0, 1, 2, 3});
    man1 += perm_res;
    tapp_ops::permute(g, {0, 1, 2, 3}, perm_res, {1, 0, 3, 2});
    man1 += perm_res;
    tapp_ops::scal(0.5, man1);

    REQUIRE(norm(eval1) == Catch::Approx(norm(man1)));
  }

  SECTION("Biorthogonal Cleanup") {
    // low-rank residuals: skip cleanup
    auto expr1 = parse_antisymm(L"R_{a1, a2}^{i1, i2}");
    auto tidx1 = tidxs(L"a_1,a_2,i_1,i_2");
    auto eval1 = eval_biorthogonal_nns_project(expr1, tidx1);
    auto const& r1 = yield(L"R{v,v;o,o}");

    TAPPTensorD man1{r1.extents()};
    man1.fill(0);
    // copy r1 data
    for (size_t i = 0; i < r1.volume(); ++i)
      const_cast<double*>(man1.data())[i] = r1.data()[i];

    REQUIRE(norm(eval1) == Catch::Approx(norm(man1)));

    TAPPTensorD zero1 = man1 - eval1;
    REQUIRE(norm(zero1) == Catch::Approx(0).margin(
                               100 * std::numeric_limits<double>::epsilon()));

    // high-rank residuals: cleanup applies:
    // result = 5/6 * identity - 1/6 * sum of the other ket permutations
    // (the idempotent NNS projector row)
    auto expr2 = parse_antisymm(L"R_{a1, a2, a3}^{i1, i2, i3}");
    auto tidx2 = tidxs(L"a_1,a_2,a_3,i_1,i_2,i_3");
    auto eval2 = eval_biorthogonal_nns_project(expr2, tidx2);
    auto const& r2 = yield(L"R{v,v,v;o,o,o}");

    TAPPTensorD man2{r2.extents()};
    for (size_t i = 0; i < r2.volume(); ++i)
      const_cast<double*>(man2.data())[i] = r2.data()[i];
    tapp_ops::scal(5.0 / 6.0, man2);

    TAPPTensorD perm_sum{r2.extents()};
    perm_sum.fill(0);

    TAPPTensorD perm_res;
    tapp_ops::permute(r2, {0, 1, 2, 3, 4, 5}, perm_res, {0, 1, 2, 3, 5, 4});
    perm_sum += perm_res;
    tapp_ops::permute(r2, {0, 1, 2, 3, 4, 5}, perm_res, {0, 1, 2, 4, 3, 5});
    perm_sum += perm_res;
    tapp_ops::permute(r2, {0, 1, 2, 3, 4, 5}, perm_res, {0, 1, 2, 4, 5, 3});
    perm_sum += perm_res;
    tapp_ops::permute(r2, {0, 1, 2, 3, 4, 5}, perm_res, {0, 1, 2, 5, 3, 4});
    perm_sum += perm_res;
    tapp_ops::permute(r2, {0, 1, 2, 3, 4, 5}, perm_res, {0, 1, 2, 5, 4, 3});
    perm_sum += perm_res;

    tapp_ops::scal(1.0 / 6.0, perm_sum);
    auto man2_result = man2 - perm_sum;
    REQUIRE(norm(eval2) == Catch::Approx(norm(man2_result)));

    TAPPTensorD zero2 = man2_result - eval2;
    REQUIRE(norm(zero2) == Catch::Approx(0).margin(
                               100 * std::numeric_limits<double>::epsilon()));
  }

  SECTION("Others") {
    auto expr1 = parse_antisymm(
        L"-1/4 * g_{i3,i4}^{a3,a4} * t_{a2,a4}^{i1,i2} * t_{a1,a3}^{i3,i4}"
        " + "
        " 1/16 * g_{i3,i4}^{a3,a4} * t_{a1,a2}^{i3,i4} * "
        "t_{a3,a4}^{i1,i2}");

    auto tidx1 = tidxs(L"i1,i2,a1,a2");

    auto const eval1 =
        evaluate(eval_node(expr1), tidx1, yield_)->get<TAPPTensorD>();

    auto nodes1 = *expr1 | ranges::views::transform([](auto&& x) {
      return eval_node(x);
    }) | ranges::to_vector;

    auto const eval2 = evaluate(nodes1, tidx1, yield_)->get<TAPPTensorD>();

    REQUIRE(norm(eval1) == Catch::Approx(norm(eval2)));

    TAPPTensorD zero2 = eval1 - eval2;
    REQUIRE(norm(zero2) == Catch::Approx(0).margin(
                               100 * std::numeric_limits<double>::epsilon()));
  }
}

TEST_CASE("eval_adjoint_complex_tapp", "[eval_tapp]") {
  using namespace sequant;
  using TAPPTensorC = sequant::TAPPTensor<std::complex<double>>;

  std::srand(2023);
  const size_t nocc = 2, nvirt = 5;
  auto yield_ = rand_tensor_yield<TAPPTensorC>{nocc, nvirt};

  // A Nonsymm-braket tensor's adjoint() sets the adjointed state (spelled
  // with '⁺') and swaps bra/ket; binarize lowers that to a leaf whose
  // CanonTransform conjugate-transposes the operand on retrieval. With
  // genuinely complex data the conjugation is observable (a missing conj
  // would leave imaginary parts unflipped — a pure transpose would still pass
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
  auto const& src = yield_(node->as_tensor())->get<TAPPTensorC>();
  REQUIRE_FALSE(node->as_tensor().adjointed());
  REQUIRE(src.extents()[0] == static_cast<int64_t>(nvirt));
  REQUIRE(src.extents()[1] == static_cast<int64_t>(nocc));

  // the transform is applied on retrieval and permutes nothing
  // (apply_canon_transform passes the node's own annot twice), so the served
  // buffer's modes keep their own labels: the requested layout is the stored
  // array's and the value is elementwise conj(src)
  auto const adj =
      evaluate(node, tidxs(L"a_1,i_1"), yield_)->get<TAPPTensorC>();
  REQUIRE(adj.extents()[0] == static_cast<int64_t>(nvirt));
  REQUIRE(adj.extents()[1] == static_cast<int64_t>(nocc));

  for (size_t a = 0; a < nvirt; ++a)
    for (size_t i = 0; i < nocc; ++i) {
      auto const expected = std::conj(src(a, i));
      auto const got = adj(a, i);
      CHECK(got.real() == Catch::Approx(expected.real()).margin(1e-12));
      CHECK(got.imag() == Catch::Approx(expected.imag()).margin(1e-12));
    }
}

TEST_CASE("eval_tensor_power_tapp", "[eval_tapp]") {
  using namespace sequant;

  // D is a real array (Symm), derivable only over a real basis
  auto real_basis = tests::scoped_real_basis();

  std::srand(2024);
  const size_t nocc = 2, nvirt = 3;
  auto yield_ = rand_tensor_yield<TAPPTensorD>{nocc, nvirt};

  // the harness fills tensors with values in [0, 1], so every exponent applies
  const TensorSymmetries dsym{.perm = Symmetry::Symm,
                              .braket = BraKetSymmetry::Symm,
                              .column = ColumnSymmetry::Symm};
  auto D = ex<Tensor>(L"D", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"}, dsym);
  auto M = ex<Tensor>(L"M", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"},
                      TensorSymmetries{.perm = Symmetry::Antisymm});
  auto const target = tidxs(D->as<Tensor>());

  auto eval_at = [&](ExprPtr const& expr) {
    return evaluate(eval_node(expr), target, yield_)->get<TAPPTensorD>();
  };
  // every element of got == f(element of ref), in lockstep (same layout)
  auto check_elementwise = [](TAPPTensorD const& got, TAPPTensorD const& ref,
                              auto const& f) {
    REQUIRE(got.extents() == ref.extents());
    auto g = got.begin();
    for (auto r = ref.begin(); r != ref.end(); ++r, ++g)
      CHECK(*g == Catch::Approx(f(*r)).margin(1e-12));
  };

  auto node = eval_node(pow(D, rational{-1}));
  REQUIRE(node->op_type() == EvalOp::Power);
  auto const src = yield_(node.left()->as_tensor())->get<TAPPTensorD>();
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
      evaluate(binarize<EvalExprTAPP>(ell), target, yield_)->get<TAPPTensorD>();
  {
    TAPPTensorD expected = m;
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
    auto const got_E = evaluate(binarize<EvalExprTAPP>(E),
                                container::svector<int64_t>{}, yield_)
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
    auto const got_sum = evaluate(binarize<EvalExprTAPP>(sum), target, yield_)
                             ->get<TAPPTensorD>();
    TAPPTensorD expected = m;
    auto di = d.begin();
    for (auto& x : expected) {
      x = (x + 1) / *di;
      ++di;
    }
    check_elementwise(got_sum, expected, [](double x) { return x; });
    check_elementwise(yield_(node.left()->as_tensor())->get<TAPPTensorD>(), src,
                      [](double x) { return x; });
  }
}

TEST_CASE("eval_broadcast_sum_tapp", "[eval_tapp][broadcast]") {
  using namespace sequant;

  std::srand(2024);
  const size_t nocc = 2, nvirt = 3;
  auto yield_ = rand_tensor_yield<TAPPTensorD>{nocc, nvirt};
  // a Broadcast node shapes the modes it adds through the array ops
  auto const aops = yield_.array_ops();
  auto eval_aops = [&](ResultExpr const& res) {
    auto const node = binarize<EvalExprTAPP>(res);
    auto cache = CacheManager<std::remove_cvref_t<decltype(node)>>::empty();
    cache.set_array_ops(&aops);
    return evaluate(node, tidxs(res.result_as_tensor()), yield_, cache)
        ->get<TAPPTensorD>();
  };
  auto const extents = container::svector<int64_t>{
      int64_t(nocc), int64_t(nocc), int64_t(nvirt), int64_t(nvirt)};
  auto vec = [&](ExprPtr const& e) {
    return yield_(e->as<Tensor>())->get<TAPPTensorD>();
  };

  SECTION("four-term denominator") {
    // D is a real array (Symm), derivable only over a real basis
    auto real_basis = tests::scoped_real_basis();
    auto eps_a = [](wchar_t const* a) {
      return ex<Tensor>(L"ε", bra{}, ket{a});
    };
    auto eps_i = [](wchar_t const* i) {
      return ex<Tensor>(L"ε", bra{i}, ket{});
    };
    // every ket-ε occurrence shares one yielded array by key, likewise every
    // bra-ε occurrence
    auto const ea = vec(eps_a(L"a_1"));
    auto const ei = vec(eps_i(L"i_1"));
    const TensorSymmetries dsym{.perm = Symmetry::Symm,
                                .braket = BraKetSymmetry::Symm,
                                .column = ColumnSymmetry::Symm};
    ResultExpr res(
        Tensor(L"D", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"}, dsym),
        eps_a(L"a_1") + eps_a(L"a_2") - eps_i(L"i_1") - eps_i(L"i_2"));
    auto const got = eval_aops(res);
    REQUIRE(got.extents() == extents);
    for (std::size_t i1 = 0; i1 < nocc; ++i1)
      for (std::size_t i2 = 0; i2 < nocc; ++i2)
        for (std::size_t a1 = 0; a1 < nvirt; ++a1)
          for (std::size_t a2 = 0; a2 < nvirt; ++a2)
            CHECK(
                got(i1, i2, a1, a2) ==
                Catch::Approx(ea(a1) + ea(a2) - ei(i1) - ei(i2)).margin(1e-12));
  }

  SECTION("asymmetric head and a constant summand") {
    // distinct leaves and a nonsymmetric head: the expected tensor changes
    // under any mode swap, so this pins the result layout
    auto const e1 = ex<Tensor>(L"ε1", bra{}, ket{L"a_1"});
    auto const e2 = ex<Tensor>(L"ε2", bra{}, ket{L"a_2"});
    auto const e3 = ex<Tensor>(L"ε3", bra{L"i_1"}, ket{});
    auto const e4 = ex<Tensor>(L"ε4", bra{L"i_2"}, ket{});
    auto const v1 = vec(e1), v2 = vec(e2), v3 = vec(e3), v4 = vec(e4);
    const TensorSymmetries nsym{.perm = Symmetry::Nonsymm,
                                .braket = BraKetSymmetry::Nonsymm,
                                .column = ColumnSymmetry::Nonsymm};
    ResultExpr res(
        Tensor(L"D'", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"}, nsym),
        e1 + e2 - e3 - e4 + ex<Constant>(rational{3, 2}));
    auto const got = eval_aops(res);
    REQUIRE(got.extents() == extents);
    for (std::size_t i1 = 0; i1 < nocc; ++i1)
      for (std::size_t i2 = 0; i2 < nocc; ++i2)
        for (std::size_t a1 = 0; a1 < nvirt; ++a1)
          for (std::size_t a2 = 0; a2 < nvirt; ++a2)
            CHECK(got(i1, i2, a1, a2) ==
                  Catch::Approx(v1(a1) + v2(a2) - v3(i1) - v4(i2) + 1.5)
                      .margin(1e-12));
  }
}

// Custom-evaluator interception (the pruning mechanism batched eval relies on),
// exercised on the plain non-batched code path: evaluate() must consult the
// cache's custom evaluator on each non-leaf node before its standard scheme,
// and a non-null return must short-circuit the subtree -- its children are
// never evaluated. The iterative traversal must preserve this exactly.
TEST_CASE("evaluate consults the custom evaluator and short-circuits",
          "[eval_tapp][custom-evaluator]") {
  using namespace sequant;

  std::srand(2023);
  const size_t nocc = 2, nvirt = 20;
  auto yield_ = rand_tensor_yield<TAPPTensorD>{nocc, nvirt};

  // A two-tensor product binarizes to a single non-leaf (Product) root with two
  // tensor leaves.
  auto node =
      eval_node(deserialize(L"g_{i1,i2}^{a1,a2} * t_{a1,a2}^{i1,i2}",
                            {.def_perm_symm = Symmetry::Antisymm,
                             .def_braket_symm = Hermiticity::NonHermitian}));
  REQUIRE_FALSE(node.leaf());

  // Leaf evaluator that counts how many leaves get evaluated.
  size_t leaf_calls = 0;
  auto counting_leaf = [&](auto const& n) -> ResultPtr {
    ++leaf_calls;
    return yield_(n);
  };

  SECTION("non-null result short-circuits: children are never evaluated") {
    auto cache = cache_manager(std::vector{node});
    size_t intercept_calls = 0;
    ResultPtr const marker = eval_result<ResultScalar<double>>(42.0);
    cache.set_custom_evaluator([&](auto const&, auto&) -> ResultPtr {
      ++intercept_calls;
      return marker;  // "I evaluated this subtree myself"
    });

    auto const result = evaluate(node, counting_leaf, cache);
    CHECK(intercept_calls == 1);  // consulted once, on the only non-leaf (root)
    CHECK(leaf_calls == 0);       // children never descended into
    CHECK(result == marker);      // the custom result is used as-is
  }

  SECTION("declines-to-standard") {
    auto cache = cache_manager(std::vector{node});
    size_t decline_calls = 0;
    cache.set_custom_evaluator([&](auto const&, auto&) -> ResultPtr {
      ++decline_calls;
      return nullptr;  // decline
    });

    auto const result = evaluate(node, counting_leaf, cache);
    CHECK(decline_calls == 1);  // consulted once on the root (non-leaf)
    CHECK(leaf_calls == 2);     // both tensor leaves evaluated
    REQUIRE(result);
  }
}

TEST_CASE("eval_tapp_annotation_tells_basis_instances_apart",
          "[eval_tapp][basis]") {
  using namespace sequant;
  const Index a1(L"a_1");
  const std::vector<Index> idxs{a1, a1.replace_basis_instance(1),
                                a1.replace_basis_instance(2)};
  const auto annot = sequant::EvalExprTAPP::index_hash(idxs) |
                     ranges::to<std::vector<int64_t>>;
  CHECK(annot[0] != annot[1]);
  CHECK(annot[0] != annot[2]);
  CHECK(annot[1] != annot[2]);
}
