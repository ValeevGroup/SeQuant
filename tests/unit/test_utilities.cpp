#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_all.hpp>

#include "catch2_sequant.hpp"

#include <SeQuant/core/algorithm.hpp>
#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/expressions/complex.hpp>
#include <SeQuant/core/expressions/result_expr.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/reserved.hpp>
#include <SeQuant/core/slotted_index.hpp>
#include <SeQuant/core/tensor_network/utils.hpp>
#include <SeQuant/core/utility/conversion.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/expr.hpp>
#include <SeQuant/core/utility/expr_filter.hpp>
#include <SeQuant/core/utility/expr_matcher.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/permutation.hpp>
#include <SeQuant/core/utility/singleton.hpp>
#include <SeQuant/core/utility/strong.hpp>
#include <SeQuant/core/utility/tensor.hpp>
#include <SeQuant/core/utility/topological.hpp>

#include <range/v3/view/transform.hpp>

#include <algorithm>
#include <compare>
#include <limits>
#include <numeric>
#include <ranges>
#include <span>
#include <string>
#include <string_view>
#include <thread>
#include <type_traits>
#include <utility>
#include <vector>

namespace sequant::singleton {

enum Tag { EnableDefaultCtor, DisableDefaultCtor };
template <Tag T>
class S : public sequant::Singleton<S<T>> {
 public:
  int s() const { return s_; }

 private:
  friend class sequant::Singleton<S>;

  template <Tag U = T, typename = std::enable_if_t<U == EnableDefaultCtor>>
  S() {}

  S(int s) : s_(s) {}

  int s_ = 0;
};

}  // namespace sequant::singleton

struct Entry {
  std::size_t id;
  std::vector<std::size_t> deps;

  bool operator==(const Entry& other) const { return id == other.id; }

  std::strong_ordering operator<=>(const Entry& other) const {
    return id <=> other.id;
  }

  friend std::ostream& operator<<(std::ostream& stream, const Entry& e) {
    stream << "{.id=" << e.id << ", .deps={";
    for (std::size_t i = 0; i < e.deps.size(); ++i) {
      stream << e.deps[i];
      if (i + 1 < e.deps.size()) {
        stream << ", ";
      }
    }
    stream << "}}";
    return stream;
  };
};

sequant::Tensor parse_tensor(std::wstring_view str) {
  return sequant::deserialize<sequant::ExprPtr>(str)->as<sequant::Tensor>();
}

TEST_CASE("bubble_sort_parity", "[utilities]") {
  using namespace sequant;

  auto make = [](std::initializer_list<int> values) {
    container::svector<SwapCountable<int>> result;
    for (int v : values) result.emplace_back(v);
    return result;
  };
  auto as_ints = [](const auto& rng) {
    return rng | ranges::views::transform([](int v) { return v; }) |
           ranges::to<std::vector<int>>;
  };

  auto sorted = make({1, 2, 3});
  REQUIRE(bubble_sort_parity(sorted) == +1);

  auto odd = make({2, 1, 3});
  REQUIRE(bubble_sort_parity(odd) == -1);
  REQUIRE(as_ints(odd) == std::vector<int>{1, 2, 3});

  auto even = make({3, 1, 2});
  REQUIRE(bubble_sort_parity(even) == +1);
  REQUIRE(as_ints(even) == std::vector<int>{1, 2, 3});

  auto descending = make({1, 2, 3});
  REQUIRE(bubble_sort_parity(descending, std::greater<>{}) == -1);
  REQUIRE(as_ints(descending) == std::vector<int>{3, 2, 1});
}

TEST_CASE("permutation_parity", "[utilities]") {
  using namespace sequant;

  // reference: parity of the number of inversions
  auto inversion_parity = [](const std::vector<std::size_t>& p) {
    std::size_t ninv = 0;
    for (std::size_t i = 0; i < p.size(); ++i)
      for (std::size_t j = i + 1; j < p.size(); ++j)
        if (p[i] > p[j]) ++ninv;
    return ninv % 2 == 0 ? 1 : -1;
  };

  for (std::size_t n = 0; n <= 5; ++n) {
    std::vector<std::size_t> p(n);
    std::iota(p.begin(), p.end(), 0);
    do {
      auto copy = p;
      REQUIRE(permutation_parity(std::span(copy)) == inversion_parity(p));
      copy = p;
      REQUIRE(permutation_parity(std::span(copy), true) == inversion_parity(p));
      REQUIRE(copy == p);
    } while (std::next_permutation(p.begin(), p.end()));
  }
}

TEST_CASE("adjoint_label", "[utilities]") {
  using namespace sequant;

  const std::wstring adj = std::wstring(L"t") + adjoint_label;
  REQUIRE(is_adjoint_label(adj));
  REQUIRE_FALSE(is_adjoint_label(L"t"));
  REQUIRE_FALSE(is_adjoint_label(L""));

  REQUIRE(strip_adjoint_label(adj) == L"t");
  REQUIRE(strip_adjoint_label(L"t") == L"t");
  REQUIRE(strip_adjoint_label(L"").empty());

  std::wstring label = L"t";
  toggle_adjoint_label(label);
  REQUIRE(label == adj);
  toggle_adjoint_label(label);
  REQUIRE(label == L"t");
}

TEST_CASE("has_duplicates", "[utilities]") {
  using namespace sequant;

  REQUIRE_FALSE(has_duplicates(std::vector<int>{}));
  REQUIRE_FALSE(has_duplicates(std::vector<int>{1, 2, 3}));
  REQUIRE(has_duplicates(std::vector<int>{1, 2, 1}));
  REQUIRE(
      has_duplicates(std::vector<std::pair<int, int>>{{0, 1}, {1, 2}, {0, 1}}));
  REQUIRE_FALSE(
      has_duplicates(std::vector<std::pair<int, int>>{{0, 1}, {1, 0}}));
  // sentinel type differs from iterator type
  REQUIRE_FALSE(has_duplicates(std::views::iota(0) | std::views::take(3)));
}

TEST_CASE("find_position", "[utilities]") {
  using namespace sequant;

  const std::vector<int> v{4, 7, 4};
  REQUIRE(find_position(v, 4) == std::optional<std::size_t>{0});
  REQUIRE(find_position(v, 7) == std::optional<std::size_t>{1});
  REQUIRE_FALSE(find_position(v, 5).has_value());
  REQUIRE_FALSE(find_position(std::vector<int>{}, 4).has_value());
}

TEST_CASE("join_strings", "[utilities]") {
  using namespace sequant;

  REQUIRE(join_strings<std::string>(std::vector<std::string>{}, ",").empty());
  REQUIRE(join_strings<std::string>(std::vector<std::string>{"a"}, ",") == "a");
  REQUIRE(join_strings<std::wstring>(std::vector<std::wstring>{L"a", L"b"},
                                     L", ") == L"a, b");
  REQUIRE(join_strings<std::string>(std::vector<int>{1, 2, 3}, "-", [](int i) {
            return std::to_string(i);
          }) == "1-2-3");
}

TEST_CASE("utf-conversion", "[utilities]") {
  using namespace sequant;

  // BMP and astral-plane (a surrogate pair in UTF-16) characters
  for (const std::wstring& str : {std::wstring(L"t_1"), std::wstring(L"Âδγ"),
                                  std::wstring(L"𝟙"), std::wstring(L"a𝟙b")}) {
    const std::string utf8 = toUtf8(str);
    REQUIRE(toUtf16(utf8) == str);
    REQUIRE(toUtf8(toUtf16(utf8)) == utf8);
  }
  REQUIRE(toUtf8(std::wstring(L"𝟙")) == "\xF0\x9D\x9F\x99");
  REQUIRE(toUtf16(std::string("\xF0\x9D\x9F\x99")) == L"𝟙");
}

TEST_CASE("pop_symmetrizer", "[utilities]") {
  using namespace sequant;

  auto t = ex<Tensor>(L"t", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"});
  ExprPtr expr = ex<Tensor>(reserved::antisymm_label(), bra{L"i_1", L"i_2"},
                            ket{L"a_1", L"a_2"}, Symmetry::Antisymm) *
                 t;
  auto symmetrizer = pop_symmetrizer(expr);
  REQUIRE(symmetrizer.has_value());
  REQUIRE((*symmetrizer)->as<Tensor>().label() == reserved::antisymm_label());
  REQUIRE_FALSE(has_tensor(expr, reserved::antisymm_label()));
  REQUIRE(has_tensor(expr, L"t"));

  REQUIRE_FALSE(pop_symmetrizer(expr).has_value());

  // a TensorPower holds no symmetrizer
  auto D = ex<Tensor>(L"D", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"});
  expr = ex<Tensor>(reserved::antisymm_label(), bra{L"i_1", L"i_2"},
                    ket{L"a_1", L"a_2"}, Symmetry::Antisymm) *
         t * pow(D, rational{-1});
  REQUIRE(pop_symmetrizer(expr).has_value());
  REQUIRE(*expr == *(t * pow(D, rational{-1})));
}

TEST_CASE("push_symmetrizer", "[utilities]") {
  using namespace sequant;

  auto t = ex<Tensor>(L"t", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"});
  ExprPtr expr = ex<Tensor>(reserved::antisymm_label(), bra{L"i_1", L"i_2"},
                            ket{L"a_1", L"a_2"}, Symmetry::Antisymm) *
                 t;
  ResultExpr result(Tensor(L"R", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"}),
                    expr->clone());
  ExprPtr original = result.expression()->clone();

  push_symmetrizer(result, std::nullopt);
  REQUIRE(result.expression() == original);

  std::optional<ExprPtr> symmetrizer = pop_symmetrizer(result);
  REQUIRE(symmetrizer.has_value());
  REQUIRE_FALSE(has_tensor(result.expression(), reserved::antisymm_label()));

  push_symmetrizer(result, std::move(symmetrizer));
  REQUIRE(has_tensor(result.expression(), reserved::antisymm_label()));
  REQUIRE(has_tensor(result.expression(), L"t"));
}

TEST_CASE("has_symmetrizer", "[utilities]") {
  using namespace sequant;

  auto t = ex<Tensor>(L"t", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"});
  ExprPtr symmetrizer = ex<Tensor>(reserved::symm_label(), bra{L"i_1", L"i_2"},
                                   ket{L"a_1", L"a_2"});

  REQUIRE_FALSE(has_symmetrizer(t));
  REQUIRE(has_symmetrizer(symmetrizer * t));
}

TEST_CASE("drop_terms_with_disjoint_kronecker", "[utilities]") {
  using namespace sequant;

  const Index a_up(L"a↑_1"), b_up(L"a↑_2"), a_down(L"a↓_1"), b_down(L"a↓_2"),
      i_up(L"i↑_1"), i_down(L"i↓_1");
  REQUIRE(disjoint(a_up.space(), a_down.space()));
  auto const t = ex<Tensor>(L"t", bra{a_up}, ket{i_up});
  auto const u = ex<Tensor>(L"u", bra{a_down}, ket{i_up});
  auto const dropped = [](ExprPtr const& expr) {
    auto result = expr->clone();
    drop_terms_with_disjoint_kronecker(result);
    return result;
  };
  auto const is_zero = [&](ExprPtr const& expr) {
    auto const result = dropped(expr);
    return result->is<Constant>() && result->is_zero();
  };
  auto const unchanged = [&](ExprPtr const& expr) {
    return *dropped(expr) == *expr;
  };

  // no orbital is of both spins
  const auto zero_delta = make_kronecker(a_down, a_up);
  REQUIRE(is_zero(zero_delta));
  REQUIRE(is_zero(zero_delta * t));
  REQUIRE(is_zero(ex<Constant>(2) * t * zero_delta));
  // a delta of indices of one space, or of a space and a subspace, stands
  REQUIRE(unchanged(make_kronecker(b_up, a_up) * t));
  REQUIRE(unchanged(make_kronecker(Index(L"p↑_1"), a_up) * t));
  REQUIRE(unchanged(t));
  REQUIRE(unchanged(ex<Constant>(2)));
  ExprPtr null;
  drop_terms_with_disjoint_kronecker(null);
  REQUIRE(!null);

  // only the terms that vanish are removed
  {
    const auto result = dropped(zero_delta * t + u + zero_delta * t);
    REQUIRE(result->is<Sum>());
    REQUIRE(result->size() == 1);
    REQUIRE(*result->at(0) == *u);
  }
  REQUIRE(is_zero(zero_delta * t + zero_delta * t));
  REQUIRE(unchanged(u + make_kronecker(b_up, a_up) * t));
  // a term that is zero for another reason is not this function's to remove
  REQUIRE(unchanged(ex<Product>(
      ExprPtrList{u, ex<Product>(0, ExprPtrList{t}, Product::Flatten::No)},
      Product::Flatten::No)));
  // also in a sum that is a factor of a product
  {
    const auto v = ex<Tensor>(L"v", bra{i_up}, ket{a_down});
    const auto nested = [&](ExprPtr const& sum) {
      return ex<Product>(ExprPtrList{v, sum}, Product::Flatten::No);
    };
    const auto result = dropped(nested(zero_delta * t + u));
    REQUIRE(result->is<Product>());
    REQUIRE(*result->at(1) == *ex<Sum>(ExprPtrList{u}));
    REQUIRE(is_zero(nested(zero_delta * t + zero_delta * t)));
  }

  // a permutation of the indices of an (anti)symmetrizer or a transposition
  // operator can put an index of another space into the delta: the product
  // is not known to vanish
  for (auto const& op :
       {ex<Tensor>(reserved::antisymm_label(), bra{a_down, b_up},
                   ket{i_down, i_up}, Symmetry::Antisymm),
        ex<Tensor>(reserved::symm_label(), bra{a_down, b_up},
                   ket{i_down, i_up}),
        ex<Tensor>(reserved::transposition_label(), bra{a_down, b_up},
                   ket{i_down, i_up})}) {
    // δ{a↓_1;a↑_1}: a↓_1 is an index of the operator
    const auto w = ex<Tensor>(L"w", bra{a_up, b_up}, ket{i_down, i_up});
    REQUIRE(unchanged(op * zero_delta * w));
    REQUIRE(unchanged(op * zero_delta * w + u));
    // also if the delta is in a sum that is a factor of the product
    REQUIRE(
        unchanged(ex<Product>(ExprPtrList{op, zero_delta * w + zero_delta * w},
                              Product::Flatten::No)));
    // whichever slot of the delta has the index of the operator
    REQUIRE(unchanged(op * make_kronecker(a_up, a_down) * w));
    // also if the delta is in a product that is a factor of the product
    REQUIRE(unchanged(ex<Product>(
        ExprPtrList{
            op, ex<Product>(ExprPtrList{zero_delta, w}, Product::Flatten::No)},
        Product::Flatten::No)));
    // or the operator is in a factor of the product of the delta
    REQUIRE(unchanged(ex<Product>(ExprPtrList{zero_delta, op * w + op * w},
                                  Product::Flatten::No)));
    // an operator of another term does not matter
    REQUIRE(*dropped(op * w + zero_delta * w) == *ex<Sum>(ExprPtrList{op * w}));
    // a delta of indices that the operator does not have vanishes
    const Index c_up(L"a↑_3"), c_down(L"a↓_3");
    const auto x =
        ex<Tensor>(L"x", bra{a_down, b_up, c_up}, ket{i_down, i_up, c_down});
    REQUIRE(is_zero(op * make_kronecker(c_down, c_up) * x));
  }
}

TEST_CASE("result_symmetrization", "[utilities]") {
  using namespace sequant;

  Tensor result(L"R", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"});

  ExprPtr expected =
      ex<Constant>(rational(1, 2)) *
          ex<Tensor>(L"Ru", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"}) +
      ex<Constant>(rational(1, 2)) *
          ex<Tensor>(L"Ru", bra{L"a_2", L"a_1"}, ket{L"i_2", L"i_1"});

  REQUIRE(result_symmetrization(result, L"Ru") == expected);

  // the indices bring the variances of their slots with them
  const SlotVarianceList xc{SlotVariance::Contravariant,
                            SlotVariance::Covariant};
  const SlotVarianceList cx{SlotVariance::Covariant,
                            SlotVariance::Contravariant};
  auto with_variances = [](const SlotVarianceList& bra_variances, auto... a) {
    return ex<Tensor>(L"Ru", bra{a...}, ket{L"i_1", L"i_2"},
                      TensorSymmetries{.variance = {.bra = bra_variances}});
  };
  REQUIRE(result_symmetrization(
              Tensor(L"R", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"},
                     TensorSymmetries{.variance = {.bra = xc}}),
              L"Ru") ==
          ex<Constant>(rational(1, 2)) * with_variances(xc, L"a_1", L"a_2") +
              ex<Constant>(rational(1, 2)) *
                  ex<Tensor>(L"Ru", bra{L"a_2", L"a_1"}, ket{L"i_2", L"i_1"},
                             TensorSymmetries{.variance = {.bra = cx}}));
  REQUIRE(result_symmetrization(ResultExpr(result, ex<Constant>(0)), L"Ru") ==
          expected);

  // the precursor has the traits and the core states of the result
  const auto precursors = [](const Tensor& symmetrized) {
    std::vector<Tensor> tensors;
    result_symmetrization(symmetrized, L"Ru")
        ->visit(
            [&tensors](const ExprPtr& e) {
              if (e->is<Tensor>()) tensors.push_back(e->as<Tensor>());
            },
            /*atoms_only=*/true);
    REQUIRE(tensors.size() == 2);
    return tensors;
  };
  Tensor marked(
      L"R", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"},
      TensorSymmetries{.conjugation_parity = ConjugationParity::None});
  REQUIRE(marked.set_states(true, true) == 1);
  for (const Tensor& precursor : precursors(marked)) {
    REQUIRE(precursor.label() == L"Ru");
    REQUIRE(precursor.adjointed());
    REQUIRE(precursor.kconjugated());
    REQUIRE(precursor.conjugation_parity() == ConjugationParity::None);
  }
  const Tensor imaginary(
      L"R", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"},
      TensorSymmetries{.hermiticity = Hermiticity::AntiHermitian,
                       .conjugation_parity = ConjugationParity::Odd});
  for (const Tensor& precursor : precursors(imaginary)) {
    REQUIRE(precursor.hermiticity() == Hermiticity::AntiHermitian);
    REQUIRE(precursor.conjugation_parity() == ConjugationParity::Odd);
  }
}

TEST_CASE("diff of tensors", "[utilities]") {
  using namespace sequant;

  // an adjoint and the tensor it is the adjoint of have one label
  const ExprPtr t = deserialize(L"t{a1;i1}");
  REQUIRE(diff(*t, *deserialize(L"t⁺{a1;i1}")) ==
          toUtf8(L"Core states differ: t vs. t⁺"));
  REQUIRE(diff(*deserialize(L"t꙳{a1;i1}:N-N-N-N"),
               *deserialize(L"t⁺꙳{a1;i1}:N-N-N-N")) ==
          toUtf8(L"Core states differ: t꙳ vs. t⁺꙳"));
  REQUIRE(diff(*t, *t->clone()).empty());

  // over a real basis a real array differs from a complex one
  auto real_basis = tests::scoped_real_basis();
  const auto tensor = [](ConjugationParity parity) {
    return ex<Tensor>(L"t", bra{L"a_1"}, ket{L"i_1"},
                      TensorSymmetries{.conjugation_parity = parity});
  };
  REQUIRE(diff(*tensor(ConjugationParity::Even),
               *tensor(ConjugationParity::None)) ==
          "Conjugation symmetry differs: Symm vs. Nonsymm");
}

TEST_CASE("covariance of a real or imaginary part", "[utilities]") {
  using namespace sequant;

  // the sums inside of Re and Im are sums of the expression: those over slots
  // without variances depend on the basis
  const container::set<IndexBasis> summed{Index(L"i_1").basis(),
                                          Index(L"a_1").basis()};
  for (const auto& expr :
       {L"f{i_1;a_1} t{a_1;i_1}", L"Re[f{i_1;a_1} t{a_1;i_1}]",
        L"Im[f{i_1;a_1} t{a_1;i_1}]", L"Re[f{i_1;a_1} t{a_1;i_1}] g{a_2;a_3}",
        L"Re[f{i_1;a_1} t{a_1;i_1}] + x"}) {
    CAPTURE(toUtf8(expr));
    REQUIRE(extract_bases_orthonormal_for_covariance(deserialize(expr)) ==
            summed);
  }
}

TEST_CASE("ExpressionFilter", "[utilities]") {
  using namespace sequant;

  ExprPtr t = ex<Tensor>(L"t", bra{L"a_1"}, ket{L"i_1"});
  ExprPtr f = ex<Tensor>(L"f", bra{L"i_1"}, ket{L"a_1"});
  ExprPtr g = ex<Tensor>(L"g", bra{L"i_1"}, ket{L"a_1"});
  ExprPtr expr = t * f + g;

  ExpressionFilter filter;
  filter.add_rule(
      std::make_unique<LabelRule>(std::vector<std::wregex>{std::wregex(L"t")}));
  REQUIRE(filter.matches(*expr));
  REQUIRE_FALSE(filter.matches(*g));

  ExpressionFilter contains;
  contains.add_rule(std::make_unique<ContainsRule>(ExprMatcher(*g)));
  REQUIRE(contains.matches(*expr));
  REQUIRE_FALSE(contains.matches(*t));

  ExpressionFilter any;
  any.set_require_all(false);
  any.add_rule(std::make_unique<ContainsRule>(ExprMatcher(*g)));
  any.add_rule(std::make_unique<ContainsRule>(ExprMatcher(*t)));
  REQUIRE(any.matches(*g));
  REQUIRE_FALSE(any.matches(*f));

  // Only the summand containing t is kept
  REQUIRE(prune_to_matches(*expr, filter) == ex<Sum>(ExprPtrList{t * f}));

  // the adjoint of t is matched by the label of the array and by the name it
  // is printed under, t itself by the former only
  const ExprPtr t_adj = ex<Tensor>(L"t⁺", bra{L"i_1"}, ket{L"a_1"});
  REQUIRE(t_adj->as<Tensor>().adjointed());
  const auto patterns = [](const wchar_t* pattern) {
    return std::vector<std::wregex>{std::wregex(pattern)};
  };
  const std::vector<IndexSpaceCount> any_count;
  for (const ExprPtr& adjoint : {t_adj, t_adj * f + g}) {
    REQUIRE(LabelRule(patterns(L"t")).matches(*adjoint));
    REQUIRE(LabelRule(patterns(L"t⁺")).matches(*adjoint));
    REQUIRE(IndexSpaceCountRule(any_count, patterns(L"t")).matches(*adjoint));
    REQUIRE(IndexSpaceCountRule(any_count, patterns(L"t⁺")).matches(*adjoint));
  }
  REQUIRE_FALSE(LabelRule(patterns(L"t⁺")).matches(*expr));
  REQUIRE_FALSE(IndexSpaceCountRule(any_count, patterns(L"t⁺")).matches(*expr));
}

TEST_CASE("utilities", "[utilities]") {
  using namespace sequant;

  SECTION("get_uncontracted_indices") {
    SECTION("dot_product") {
      std::vector<std::pair<std::wstring, std::wstring>> inputs = {
          {L"t{}", L"t{}"},
          {L"t{i1}", L"t{;i1}"},
          {L"t{;i1}", L"t{i1}"},
          {L"t{i1;a1}", L"t{a1;i1}"},
          {L"t{i1;a1;x1}", L"t{a1;i1;x1}"},
          {L"t{;i1;x1}", L"t{i1;;x1}"},
          {L"t{i1;;x1}", L"t{;i1;x1}"},
          {L"t{;;x1}", L"t{;;x1}"},
      };

      for (auto [left, right] : inputs) {
        auto [bra, ket, aux] =
            get_uncontracted_indices(parse_tensor(left), parse_tensor(right));

        REQUIRE(bra.size() == 0);
        REQUIRE(ket.size() == 0);
        REQUIRE(aux.size() == 0);
      }
    }

    SECTION("partial_contraction") {
      auto [bra, ket, aux] = get_uncontracted_indices<std::vector<Index>>(
          parse_tensor(L"t{i1,i2;a1,a2;x1,x2}"), parse_tensor(L"t{a1;i2;x2}"));

      std::vector<Index> expectedBra = {Index(L"i_1")};
      std::vector<Index> expectedKet = {Index(L"a_2")};
      std::vector<Index> expectedAux = {Index(L"x_1")};

      REQUIRE_THAT(bra, Catch::Matchers::UnorderedEquals(expectedBra));
      REQUIRE_THAT(ket, Catch::Matchers::UnorderedEquals(expectedKet));
      REQUIRE_THAT(aux, Catch::Matchers::UnorderedEquals(expectedAux));
    }
  }

  SECTION("get_unique_indices") {
    using namespace Catch::Matchers;

    SECTION("Constant") {
      auto const expression = deserialize(L"5");

      auto const indices = get_unique_indices(expression);

      REQUIRE(indices.bra.empty());
      REQUIRE(indices.ket.empty());
      REQUIRE(indices == get_unique_indices(expression->as<Constant>()));
    }
    SECTION("Variable") {
      auto const expression = ex<Variable>(L"x");

      auto const indices = get_unique_indices(expression);

      REQUIRE(indices.bra.empty());
      REQUIRE(indices.ket.empty());
      REQUIRE(indices == get_unique_indices(expression->as<Variable>()));
    }
    SECTION("Tensor") {
      auto expression = deserialize(L"t{i1;a1,a2;x1}");

      auto indices = get_unique_indices(expression);

      REQUIRE_THAT(indices.bra, UnorderedEquals(std::vector<Index>{{L"i_1"}}));
      REQUIRE_THAT(indices.ket,
                   UnorderedEquals(std::vector<Index>{{L"a_1", L"a_2"}}));
      REQUIRE_THAT(indices.aux, UnorderedEquals(std::vector<Index>{{L"x_1"}}));
      REQUIRE(indices == get_unique_indices(expression->as<Tensor>()));

      expression = deserialize(L"t{i1,i2;a1,a2}");

      indices = get_unique_indices(expression);

      REQUIRE_THAT(indices.bra,
                   UnorderedEquals(std::vector<Index>{{L"i_1"}, {L"i_2"}}));
      REQUIRE_THAT(indices.ket,
                   UnorderedEquals(std::vector<Index>{{L"a_1", L"a_2"}}));
      REQUIRE(indices.aux.size() == 0);
      REQUIRE(indices == get_unique_indices(expression->as<Tensor>()));

      expression = deserialize(L"t{i1,i2;a1,i1}");

      indices = get_unique_indices(expression);

      REQUIRE_THAT(indices.bra, UnorderedEquals(std::vector<Index>{{L"i_2"}}));
      REQUIRE_THAT(indices.ket, UnorderedEquals(std::vector<Index>{{L"a_1"}}));
      REQUIRE(indices == get_unique_indices(expression->as<Tensor>()));
    }
    SECTION("Product") {
      auto expression = deserialize(L"t{i1;a1,a2} p{a2;i2;x1}");

      auto indices = get_unique_indices(expression);

      REQUIRE_THAT(indices.bra, UnorderedEquals(std::vector<Index>{{L"i_1"}}));
      REQUIRE_THAT(indices.ket,
                   UnorderedEquals(std::vector<Index>{{L"a_1", L"i_2"}}));
      REQUIRE_THAT(indices.aux, UnorderedEquals(std::vector<Index>{{L"x_1"}}));
      REQUIRE(indices == get_unique_indices(expression->as<Product>()));

      expression = deserialize(L"1/8 g{a3,a4;i3,i4;x1} t{a1,a4;i1,i4;x1}");

      indices = get_unique_indices(expression);

      REQUIRE_THAT(indices.bra,
                   UnorderedEquals(std::vector<Index>{{L"a_3"}, {L"a_1"}}));
      REQUIRE_THAT(indices.ket,
                   UnorderedEquals(std::vector<Index>{{L"i_3", L"i_1"}}));
      REQUIRE(indices.aux.size() == 0);
      REQUIRE(indices == get_unique_indices(expression->as<Product>()));
    }
    SECTION("Sum") {
      auto expression = deserialize(L"t{i1;a2;x1} + g{i1;a2;x1}");

      auto indices = get_unique_indices(expression);

      REQUIRE_THAT(indices.bra, UnorderedEquals(std::vector<Index>{{L"i_1"}}));
      REQUIRE_THAT(indices.ket, UnorderedEquals(std::vector<Index>{{L"a_2"}}));
      REQUIRE_THAT(indices.aux, UnorderedEquals(std::vector<Index>{{L"x_1"}}));
      REQUIRE(indices == get_unique_indices(expression->as<Sum>()));

      expression = deserialize(L"t{i1;a2} t{i1;a1} + t{i1;a1} g{i1;a2}");

      indices = get_unique_indices(expression);

      REQUIRE(indices.bra.empty());
      REQUIRE_THAT(indices.ket,
                   UnorderedEquals(std::vector<Index>{{L"a_1"}, {L"a_2"}}));
      REQUIRE(indices.aux.empty());
      REQUIRE(indices == get_unique_indices(expression->as<Sum>()));
    }
  }

  SECTION("Singleton") {
    using namespace sequant::singleton;

    constexpr auto nthreads = 5;

    // default-constructible Singleton
    {
      std::vector<std::thread> threads;
      std::vector<int> thread_results(nthreads, -1);
      for (int t = 0; t != nthreads; ++t) {
        threads.emplace_back([&result = thread_results[t]]() {
          result = Singleton<S<EnableDefaultCtor>>::instance().s();
        });
      }
      for (auto&& thr : threads) thr.join();
      for (auto result : thread_results) CHECK(result == 0);
      CHECK_THROWS_AS(Singleton<S<EnableDefaultCtor>>::set_instance(1),
                      sequant::Exception);
      CHECK(Singleton<S<EnableDefaultCtor>>::instance().s() == 0);
    }
    // non-default-constructible Singleton
    {
      {
        std::vector<std::thread> threads;
        std::vector<int> thread_results(nthreads, -1);
        for (int t = 0; t != nthreads; ++t) {
          threads.emplace_back([&result = thread_results[t]]() {
            try {
              Singleton<S<DisableDefaultCtor>>::instance().s();
            } catch (sequant::Exception&) {
              result = 0;
              return;
            } catch (...) {
              result = 1;
              return;
            }
            result = 2;
          });
        }
        for (auto&& thr : threads) thr.join();
        CHECK(Singleton<S<DisableDefaultCtor>>::instance_ptr() == nullptr);
        for (auto result : thread_results) CHECK(result == 0);
        CHECK_NOTHROW(Singleton<S<DisableDefaultCtor>>::set_instance(1));
        {
          std::vector<std::thread> threads;
          std::vector<int> thread_results(nthreads, -1);
          for (int t = 0; t != nthreads; ++t) {
            threads.emplace_back([&result = thread_results[t]]() {
              result = Singleton<S<DisableDefaultCtor>>::instance().s();
            });
          }
          for (auto&& thr : threads) thr.join();
          for (auto result : thread_results) CHECK(result == 1);
          CHECK(Singleton<S<DisableDefaultCtor>>::instance().s() == 1);
        }
      }
    }
  }

  SECTION("StrongType") {
    using namespace sequant::detail;

    struct A : strong_type_base<int, A> {
      using strong_type_base::strong_type_base;
    };

    struct B : strong_type_base<int, B> {
      using strong_type_base::strong_type_base;
    };

    struct C : strong_type_base<double, C> {
      using strong_type_base::strong_type_base;
    };

    A a{1};
    B b{2};
    C c0, c1;

    CHECK(a.value() == 1);
    CHECK(int(a) == 1);
    CHECK(b.value() == 2);
    CHECK(c0.value() == double(c1));
    CHECK(double(c0) == std::move(c1).value());

    struct nondefault_constructible_int {
      nondefault_constructible_int() = delete;
      nondefault_constructible_int(int i) : value(i) {}
      int value;
    };

    struct D : strong_type_base<nondefault_constructible_int, C> {
      using strong_type_base::strong_type_base;
    };

    // "D d;" does not compile, but this does
    D d(1);
  }

  SECTION("transform_expr") {
    {
      ExprPtr expr =
          deserialize(L"- g{a1,i2;a2,i1} t{a2;i2} + 2 g{a1,i2;i1,a2} t{a2;i2}");
      container::map<Index, Index> idxmap = {{Index{L"i_1"}, Index{L"i_2"}},
                                             {Index{L"i_2"}, Index{L"i_1"}}};
      auto transformed_result = transform_expr(expr, idxmap);
      REQUIRE(transformed_result->is<Sum>());
      REQUIRE(transformed_result->size() == 2);
      REQUIRE_THAT(
          transformed_result,
          EquivalentTo(
              "- g{a1,i1;a2,i2} t{a2;i1} + 2 g{a1,i1;i2,a2} t{a2;i1}"));
    }
    {
      ExprPtr expr =
          deserialize(L"- g{i2,a1;i1,a2} + 2 g{i2,a1;a2,i1} t{a2;i2}");
      container::map<Index, Index> idxmap = {{Index{L"i_1"}, Index{L"i_2"}},
                                             {Index{L"i_2"}, Index{L"i_1"}}};
      auto transformed_result = transform_expr(expr, idxmap);
      REQUIRE_THAT(
          transformed_result,
          EquivalentTo("- g{i1,a1;i2,a2} + 2 g{i1,a1;a2,i2} t{a2;i1}"));
    }
    {  // nested Sum / Product factors are rewritten, and stay nested
      container::map<Index, Index> idxmap = {{Index{L"i_1"}, Index{L"i_2"}},
                                             {Index{L"i_2"}, Index{L"i_1"}}};
      auto nested_sum =
          ex<Product>(ExprPtrList{deserialize(L"f{a1;i1}"),
                                  deserialize(L"t{a2;i2} + s{a2;i2}")},
                      Product::Flatten::No);
      auto r1 = transform_expr(nested_sum, idxmap);
      CHECK(r1->at(1)->is<Sum>());
      REQUIRE_THAT(r1, EquivalentTo("f{a1;i2} (t{a2;i1} + s{a2;i1})"));

      auto nested_prod = ex<Product>(
          ExprPtrList{deserialize(L"f{a1;i1}"),
                      ex<Product>(ExprPtrList{deserialize(L"t{a2;i2}"),
                                              deserialize(L"s{a2;i1}")},
                                  Product::Flatten::No)},
          Product::Flatten::No);
      auto r2 = transform_expr(nested_prod, idxmap);
      CHECK(r2->at(1)->is<Product>());
      CHECK(r2->at(1)->at(0)->as<Tensor>().ket().at(0).label() == L"i_1");
    }
    {  // real and imaginary parts are rewritten inside, alone and as factors
      container::map<Index, Index> idxmap = {{Index{L"i_1"}, Index{L"i_2"}},
                                             {Index{L"i_2"}, Index{L"i_1"}}};
      const auto factor = deserialize(L"h{a2;i1}");
      const auto transformed_factor = deserialize(L"h{a2;i2}");
      for (const auto& [part, transformed] :
           {std::pair{deserialize(L"Re[f{i1;a1} t{a1;i1}]"),
                      deserialize(L"Re[f{i2;a1} t{a1;i2}]")},
            std::pair{deserialize(L"Im[f{i1;a1} t{a1;i1}]"),
                      deserialize(L"Im[f{i2;a1} t{a1;i2}]")}}) {
        REQUIRE((part->is<RealPart>() || part->is<ImagPart>()));
        CHECK(*transform_expr(part, idxmap) == *transformed);
        // Re(2i z) is not 2i Re(z): the scaling factor stays outside
        const Constant::scalar_type two_i{0, 2};
        CHECK(*transform_expr(part, idxmap, two_i) ==
              *(ex<Constant>(two_i) * transformed));
        CHECK(*transform_expr(part * factor, idxmap) ==
              *(transformed * transformed_factor));
        CHECK(*transform_expr(part + ex<Variable>(L"x"), idxmap) ==
              *(transformed + ex<Variable>(L"x")));
      }
    }
  }

  SECTION("TensorBlockComparator") {
    SECTION("TensorBlockEqualComparator") {
      const TensorBlockEqualComparator cmp;

      std::vector<std::tuple<std::wstring, std::wstring, bool>> test_cases = {
          {L"A{a1}", L"B{a2}", false},
          {L"t{a1}", L"t{a2}", true},
          {L"t{;i1}", L"t{;i8}", true},
          {L"t{;;p3}", L"t{;;p4}", true},
          {L"t{a1;i1;p3}", L"t{a1;i1;p4}", true},
          {L"t{a1;}", L"t{;a1}", true},
          {L"t{a1;}", L"t{;;a1}", true},
          {L"t{a1;i1}", L"t{a1;p1}", false},
          {L"t{a1;i1}", L"t{a1;i1}", true},
          {L"t{a4;i3;p2}", L"t{a2;i1;p6}", true},
          {L"I{;;a2,i2}", L"I{;;a1,i1}", true},
          // the core states are part of the block: t, t⁺, t꙳ and
          // t⁺꙳ name four different arrays over the same slots
          {L"t⁺{a1;i1}", L"t{a1;i1}", false},
          {L"t⁺{a1;i1}", L"t⁺{a2;i2}", true},
          {L"t꙳{a1;i1}:N-N-N-N", L"t{a1;i1}", false},
          {L"t꙳{a1;i1}:N-N-N-N", L"t⁺{a1;i1}", false},
          {L"t⁺꙳{a1;i1}:N-N-N-N", L"t⁺{a1;i1}", false},
          {L"t⁺꙳{a1;i1}:N-N-N-N", L"t⁺꙳{a2;i2}:N-N-N-N", true},
      };

      for (const auto& [lhs, rhs, equal] : test_cases) {
        CAPTURE(toUtf8(lhs));
        CAPTURE(toUtf8(rhs));

        const Tensor lhs_tensor = deserialize(lhs)->as<Tensor>();
        const Tensor rhs_tensor = deserialize(rhs)->as<Tensor>();
        REQUIRE(cmp(lhs_tensor, rhs_tensor) == equal);
      }
    }

    SECTION("TensorBlockLessThanComparator") {
      const TensorBlockLessThanComparator cmp;
      const TensorBlockEqualComparator equal_cmp;

      REQUIRE(Index(L"i_1").space() < Index(L"p_1").space());

      std::vector<std::tuple<std::wstring, std::wstring, bool>> test_cases = {
          {L"A{a1}", L"B{a2}", true},
          {L"t{a1}", L"t{a2}", false},
          {L"t{;i1}", L"t{;i8}", false},
          {L"t{;;p3}", L"t{;;p4}", false},
          {L"t{a1;i1;p3}", L"t{a1;i1;p4}", false},
          {L"t{a1;i1;p3}", L"t{a1;p4;i2}", true},
          {L"t{a1;}", L"t{;a1}", false},
          {L"t{a1;}", L"t{;;a1}", false},
          {L"t{a1;i1}", L"t{a1;p1}", true},
          {L"t{a1;i1}", L"t{a1;i1}", false},
          {L"t{a4;i3;p2}", L"t{a2;i1;p6}", false},
          {L"I{;;a2,i2}", L"I{;a1;i1}", false},
          // the states order t < t⁺ < t꙳ < t⁺꙳, after the
          // bare label and ahead of the slots
          {L"t{a1;i1}", L"t⁺{a1;i1}", true},
          {L"t⁺{a1;i1}", L"t꙳{a1;i1}:N-N-N-N", true},
          {L"t꙳{a1;i1}:N-N-N-N", L"t⁺꙳{a1;i1}:N-N-N-N", true},
          {L"t⁺{a1;p1}", L"t{a1;i1}", false},
          {L"t⁺{a1;i1}", L"u{a1;i1}", true},
      };

      for (const auto& [lhs, rhs, less] : test_cases) {
        CAPTURE(toUtf8(lhs));
        CAPTURE(toUtf8(rhs));

        const Tensor lhs_tensor = deserialize(lhs)->as<Tensor>();
        const Tensor rhs_tensor = deserialize(rhs)->as<Tensor>();
        REQUIRE(cmp(lhs_tensor, rhs_tensor) == less);

        if (equal_cmp(lhs_tensor, rhs_tensor)) {
          REQUIRE(less == false);
          REQUIRE(cmp(rhs_tensor, lhs_tensor) == less);
        } else {
          REQUIRE(cmp(rhs_tensor, lhs_tensor) == !less);
        }
      }
    }

    SECTION("basis instance") {
      const Index a1(L"a_1", {L"i_1", L"i_2"});
      const auto t = [&a1](IndexBasis::instance_type inst) {
        return Tensor(L"t", bra{a1.replace_basis_instance(inst)},
                      ket{Index(L"i_1")});
      };
      CHECK_FALSE(TensorBlockEqualComparator{}(t(1), t(2)));
      CHECK(TensorBlockLessThanComparator{}(t(1), t(2)));
      CHECK_FALSE(TensorBlockLessThanComparator{}(t(2), t(1)));
    }

    SECTION("the core states are part of the block") {
      // the mark lives in the states, not in the label, so a comparator that
      // reads label() alone sees one block where there are four
      const Tensor plain = deserialize(L"t{a1;i1}")->as<Tensor>();
      const Tensor adj = deserialize(L"t⁺{a1;i1}")->as<Tensor>();
      const Tensor conj = deserialize(L"t꙳{a1;i1}:N-N-N-N")->as<Tensor>();
      const Tensor both = deserialize(L"t⁺꙳{a1;i1}:N-N-N-N")->as<Tensor>();
      for (const Tensor& t : {plain, adj, conj, both})
        REQUIRE(t.label() == L"t");  // the bare label is the same for all four
      REQUIRE_FALSE(plain.adjointed());
      REQUIRE_FALSE(plain.kconjugated());
      REQUIRE(adj.adjointed());
      REQUIRE_FALSE(adj.kconjugated());
      REQUIRE_FALSE(conj.adjointed());
      REQUIRE(conj.kconjugated());
      REQUIRE(both.adjointed());
      REQUIRE(both.kconjugated());

      const std::vector<Tensor> ordered{plain, adj, conj, both};
      const TensorBlockEqualComparator equal_cmp;
      const TensorBlockLessThanComparator less_cmp;
      const IndexSpecificTensorBlockEqualComparator ix_equal_cmp;
      const IndexSpecificTensorBlockLessThanComparator ix_less_cmp;
      for (std::size_t i = 0; i < ordered.size(); ++i) {
        for (std::size_t j = 0; j < ordered.size(); ++j) {
          CAPTURE(i, j);
          const Tensor& l = ordered[i];
          const Tensor& r = ordered[j];
          REQUIRE(equal_cmp(l, r) == (i == j));
          REQUIRE(ix_equal_cmp(l, r) == (i == j));
          REQUIRE(less_cmp(l, r) == (i < j));
          REQUIRE(ix_less_cmp(l, r) == (i < j));
        }
      }
      // a marked tensor is still ordered by its bare label first
      const Tensor other = deserialize(L"u{a1;i1}")->as<Tensor>();
      REQUIRE(less_cmp(both, other));
      REQUIRE_FALSE(less_cmp(other, both));

      // the same goes for the order of the blocks of a tensor network, where
      // the states of a power are those of its base
      const TensorBlockCompare network_cmp;
      const auto square = [](const Tensor& t) { return pow(ex<Tensor>(t), 2); };
      for (std::size_t i = 0; i < ordered.size(); ++i) {
        for (std::size_t j = 0; j < ordered.size(); ++j) {
          CAPTURE(i, j);
          REQUIRE(network_cmp(ordered[i], ordered[j]) == (i < j));
          REQUIRE(network_cmp(square(ordered[i])->as<AbstractTensor>(),
                              square(ordered[j])->as<AbstractTensor>()) ==
                  (i < j));
        }
      }
      REQUIRE(network_cmp(both, other));
      REQUIRE_FALSE(network_cmp(other, both));
      // the states rank ahead of the ranks and of the type
      const Tensor pair = deserialize(L"t{a1,a2;i1,i2}")->as<Tensor>();
      REQUIRE(network_cmp(pair, adj));
      REQUIRE_FALSE(network_cmp(adj, pair));
      REQUIRE(network_cmp(square(plain)->as<AbstractTensor>(), adj));
      REQUIRE_FALSE(network_cmp(adj, square(plain)->as<AbstractTensor>()));
    }

    SECTION("slot variance") {
      auto tensor = [](std::wstring_view spec) {
        return deserialize(spec)->as<Tensor>();
      };
      const Tensor overlap = tensor(L"s{˅a1;˅a2}");
      const Tensor inverse = tensor(L"s{˄a1;˄a2}");
      const Tensor unmarked = tensor(L"s{a1;a2}");
      const TensorBlockEqualComparator equal;
      const TensorBlockLessThanComparator less;
      CHECK(equal(inverse, tensor(L"s{˄a3;˄a4}")));
      CHECK_FALSE(less(inverse, tensor(L"s{˄a3;˄a4}")));
      for (const auto& [lhs, rhs] :
           {std::pair{overlap, inverse}, std::pair{overlap, unmarked},
            std::pair{inverse, unmarked}}) {
        CHECK_FALSE(equal(lhs, rhs));
        CHECK(less(lhs, rhs) != less(rhs, lhs));
      }
    }
  }

  SECTION("ExprMatcher") {
    SECTION("composite") {
      // Composite expressions not yet supported
      REQUIRE_THROWS_AS(ExprMatcher(*deserialize("A + B")), Exception);
      REQUIRE_THROWS_AS(ExprMatcher(*deserialize("A * B")), Exception);
    }
    SECTION("non-tensor") {
      Constant c1(1);
      Constant c2(2);

      REQUIRE(c1 < c2);

      SECTION("same_type") {
        ExprMatcher c1_matcher(c1);

        REQUIRE(c1_matcher == c1);
        REQUIRE(c1 == c1_matcher);
        REQUIRE(c1_matcher != c2);
        REQUIRE(c2 != c1_matcher);
        REQUIRE(c1_matcher <= c1);
        REQUIRE(c1 <= c1_matcher);
        REQUIRE(c1_matcher >= c1);
        REQUIRE(c1 >= c1_matcher);
        REQUIRE(c1_matcher < c2);
        REQUIRE(c2 > c1_matcher);
      }
      SECTION("cross_type") {
        Tensor t("t", bra({"a1"}), ket({"i1"}));
        Variable var("a");
        const bool var_is_less = var < c1;
        const bool tensor_is_less = t < c1;
        REQUIRE((var < c2) == var_is_less);

        ExprMatcher m1(c1, {.tensor_cmp = TensorComparison::Block,
                            .cross_comparisons = true});
        ExprMatcher m2(c1, {.cross_comparisons = false});

        REQUIRE((var <=> m1) == (var_is_less ? std::partial_ordering::less
                                             : std::partial_ordering::greater));
        REQUIRE((m1 <=> var) == (var_is_less ? std::partial_ordering::greater
                                             : std::partial_ordering::less));
        REQUIRE((var <=> m2) == std::partial_ordering::unordered);
        REQUIRE((m2 <=> var) == std::partial_ordering::unordered);

        REQUIRE((t <=> m1) == (tensor_is_less
                                   ? std::partial_ordering::less
                                   : std::partial_ordering::greater));
        REQUIRE((m1 <=> t) == (tensor_is_less ? std::partial_ordering::greater
                                              : std::partial_ordering::less));
        REQUIRE((t <=> m2) == std::partial_ordering::unordered);
        REQUIRE((m2 <=> t) == std::partial_ordering::unordered);

        REQUIRE(m1 != var);
        REQUIRE(m1 == c1);
        REQUIRE(m1 != c2);
        REQUIRE((m1 < var) == !var_is_less);
        REQUIRE((m1 > var) == var_is_less);
        // the cross comparison mirrors the Expr ordering, whichever way the
        // type ids happen to order Variable and Constant in this run
        REQUIRE((var < m1) == var_is_less);
        REQUIRE((var > m1) == !var_is_less);

        REQUIRE(m2 != var);
        REQUIRE_FALSE(m2 == var);
        REQUIRE(m2 == c1);
        REQUIRE(m2 != c2);
        REQUIRE_FALSE(m2 < var);
        REQUIRE_FALSE(m2 > var);
        REQUIRE_FALSE(var < m2);
        REQUIRE_FALSE(var > m2);
        REQUIRE_FALSE(m2 <= var);
        REQUIRE_FALSE(m2 >= var);
      }
    }
    SECTION("tensor") {
      Tensor t1 = deserialize("T{a1;i1}")->as<Tensor>();
      Tensor t2 = deserialize("T{a2;i2}")->as<Tensor>();

      ExprMatcher m1(t1, {.tensor_cmp = TensorComparison::Identity,
                          .cross_comparisons = false});

      REQUIRE(t1 == m1);
      REQUIRE(m1 == t1);
      REQUIRE(t1 >= m1);
      REQUIRE(m1 <= t1);
      REQUIRE(t2 != m1);
      REQUIRE(m1 != t2);
      REQUIRE(t2 > m1);
      REQUIRE(m1 < t2);

      ExprMatcher m2(t1, {.tensor_cmp = TensorComparison::Block});

      REQUIRE(t1 == m2);
      REQUIRE(m2 == t1);
      REQUIRE(t1 >= m2);
      REQUIRE(m2 <= t1);
      REQUIRE(t2 == m2);
      REQUIRE(m2 == t2);
      REQUIRE_FALSE(t2 < m2);
      REQUIRE_FALSE(m2 < t2);
      REQUIRE_FALSE(t2 > m2);
      REQUIRE_FALSE(m2 > t2);

      Variable var("a");
      REQUIRE(m1 != var);
      REQUIRE(var != m1);
      REQUIRE_FALSE(m1 < var);
      REQUIRE_FALSE(m1 <= var);
      REQUIRE_FALSE(m1 > var);
      REQUIRE_FALSE(m1 >= var);
      REQUIRE(var != m1);
    }
  }

  SECTION("get_used_indices") {
    for (const auto& [input, expected] :
         std::vector<std::tuple<std::wstring, std::vector<std::wstring>>>{
             {L"Var", {}},
             {L"t{a1;a2}", {L"a_1", L"a_2"}},
             {L"t{a1;a2} f{a2;a1}", {L"a_1", L"a_2"}},
             {L"t{a1;a2} - (Var * (B{p1} T{a1,a2;p1}) + t{a1;a2})",
              {L"a_1", L"a_2", L"p_1"}},
         }) {
      ExprPtr expr = deserialize(input);
      auto indices =
          expected | std::ranges::views::transform(
                         [](const std::wstring& idx) { return Index(idx); });

      REQUIRE_THAT(get_used_indices(expr),
                   Catch::Matchers::UnorderedRangeEquals(indices));
    }

    SECTION("restricted") {
      const ExprPtr expr = deserialize("A{a1;a2;a3} B{i1<i2>;i3} C{i3}");

      std::vector<Index> expected = {"a1", Index("i1", {"i2"}), "i3"};
      std::vector<Index> actual =
          get_used_indices<std::vector<Index>, SlotType::Bra>(expr);
      REQUIRE_THAT(actual, Catch::Matchers::UnorderedRangeEquals(expected));

      expected = {"a2", "i3"};
      actual = get_used_indices<std::vector<Index>, SlotType::Ket>(expr);
      REQUIRE_THAT(actual, Catch::Matchers::UnorderedRangeEquals(expected));

      expected = {"a3"};
      actual = get_used_indices<std::vector<Index>, SlotType::Aux>(expr);
      REQUIRE_THAT(actual, Catch::Matchers::UnorderedRangeEquals(expected));

      expected = {"i2"};
      actual = get_used_indices<std::vector<Index>, SlotType::Proto>(expr);
      REQUIRE_THAT(actual, Catch::Matchers::UnorderedRangeEquals(expected));

      expected = {"i2", "a3"};
      actual =
          get_used_indices<std::vector<Index>, SlotType::Proto | SlotType::Aux>(
              expr);
      REQUIRE_THAT(actual, Catch::Matchers::UnorderedRangeEquals(expected));

      expected = {"i2", "a3", "a2", "i3"};
      actual =
          get_used_indices<std::vector<Index>, SlotType::Proto | SlotType::Aux |
                                                   SlotType::Ket>(expr);
      REQUIRE_THAT(actual, Catch::Matchers::UnorderedRangeEquals(expected));

      expected = {"i2", "a3", "a2", "i3", "a1", Index("i1", {"i2"})};
      actual = get_used_indices<std::vector<Index>,
                                SlotType::Proto | SlotType::Aux |
                                    SlotType::Ket | SlotType::Bra>(expr);
      REQUIRE_THAT(actual, Catch::Matchers::UnorderedRangeEquals(expected));
    }
  }

  SECTION("replace") {
    SECTION("Expr") {
      for (const auto& [input_str, target_str, replacement_str, expected_str] :
           std::vector<std::tuple<std::wstring, std::wstring, std::wstring,
                                  std::wstring>>{
               {L"Var", L"t{a1;i1}", L"Test", L"Var"},
               {L"Var", L"Var", L"Test", L"Test"},
               {L"t{a1;i1} Var", L"Var", L"Test", L"t{a1;i1} Test"},
               {L"t{a1;i1} Var", L"Var", L"K{;;p1,p2}", L"t{a1;i1} K{;;p1,p2}"},
               {L"t{a1;i1} Var", L"t{a1;i1}", L"K{p1} - 1", L"(K{p1} - 1) Var"},
               {L"g{p1,p2;p3,p4} t{p3,p4;p1,p2}", L"t{p5,p6;p7,p8}",
                L"T{p5,p6;p7,p8}", L"g{p1,p2;p3,p4} T{p3,p4;p1,p2}"},
               {L"g{p1,p2;p3,p4} t{p3,p4;p1,p2}", L"t{p5,p6;p1,p2}",
                L"T{p5,p6;p7,p8}", L"g{p1,p2;p3,p4} T{p3,p4;p7,p8}"},
           }) {
        CAPTURE(toUtf8(input_str));
        CAPTURE(toUtf8(target_str));
        CAPTURE(toUtf8(replacement_str));
        CAPTURE(toUtf8(expected_str));

        ExprPtr input = deserialize(input_str);
        ExprPtr input2 = deserialize(input_str);
        const ExprPtr target = deserialize(target_str);
        const ExprPtr replacement = deserialize(replacement_str);

        ExprMatcher matcher(
            *target, ExprMatcherOptions{.tensor_cmp = TensorComparison::Block});

        replace(input, matcher, *replacement);

        REQUIRE_THAT(input, EquivalentTo(expected_str));

        SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
        replace<TensorBlockEqualComparator>(input2, target, replacement);
        SEQUANT_PRAGMA_IGNORE_DEPRECATED_END

        REQUIRE_THAT(input2, EquivalentTo(expected_str));
      }
    }
    SECTION("ResultExpr") {
      // The big difference to replacing on plain expressions is that the result
      // (indices) are updated as well (if needed)
      for (const auto& [input_str, target_str, replacement_str, expected_str] :
           std::vector<std::tuple<std::wstring, std::wstring, std::wstring,
                                  std::wstring>>{
               {L"R = Var", L"t{a1;i1}", L"Test", L"R = Var"},
               {L"R = Var", L"Var", L"Test", L"R = Test"},
               {L"R{a1;i1} = t{a1;i1} Var", L"Var", L"Test",
                L"R{a1;i1} = t{a1;i1} Test"},
               {L"R{a1;i1} = t{a1;i1} Var", L"Var", L"K{;;p1,p2}",
                L"R{a1;i1;p1,p2} = t{a1;i1} K{;;p1,p2}"},
               {L"R{a1;i1} = t{a1;i1} Var", L"t{a1;i1}", L"K{p1} - 1",
                L"R{p1} = (K{p1} - 1) Var"},
               {L"R = g{p1,p2;p3,p4} t{p3,p4;p1,p2}", L"t{p5,p6;p7,p8}",
                L"T{p5,p6;p7,p8}", L"R = g{p1,p2;p3,p4} T{p3,p4;p1,p2}"},
               {L"R = g{p1,p2;p3,p4} t{p3,p4;p1,p2}", L"t{p5,p6;p1,p2}",
                L"T{p5,p6;p7,p8}",
                L"R{p1,p2;p7,p8}:N-N-N = g{p1,p2;p3,p4} T{p3,p4;p7,p8}"},
           }) {
        CAPTURE(toUtf8(input_str));
        CAPTURE(toUtf8(target_str));
        CAPTURE(toUtf8(replacement_str));
        CAPTURE(toUtf8(expected_str));

        ResultExpr input = deserialize<ResultExpr>(input_str);
        ResultExpr input2 = deserialize<ResultExpr>(input_str);
        const ExprPtr target = deserialize(target_str);
        const ExprPtr replacement = deserialize(replacement_str);

        ExprMatcher matcher(
            *target, ExprMatcherOptions{.tensor_cmp = TensorComparison::Block});

        replace(input, matcher, *replacement);

        REQUIRE_THAT(input, EquivalentTo(expected_str));

        SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
        replace<TensorBlockEqualComparator>(input2, target, replacement);
        SEQUANT_PRAGMA_IGNORE_DEPRECATED_END

        REQUIRE_THAT(input2, EquivalentTo(expected_str));
      }
    }
  }

  SECTION("replace renames the summed indices of the replacement") {
    const ExprMatcher matcher(
        *deserialize(L"t{a_1;a_2}"),
        ExprMatcherOptions{.tensor_cmp = TensorComparison::Block});
    const ExprPtr replacement = deserialize(L"r{a_1;a_5} u{a_5;a_2}");

    SECTION("in every match") {
      ExprPtr input = deserialize(L"t{a_1;a_2} t{a_3;a_4}");
      replace(input, matcher, *replacement);
      REQUIRE_THAT(input,
                   EquivalentTo("r{a_1;a_5} u{a_5;a_2} r{a_3;a_6} u{a_6;a_4}"));
    }
    SECTION("if the expression has an index of that label") {
      ExprPtr input = deserialize(L"X{a_5;i_1} t{a_3;a_4}");
      replace(input, matcher, *replacement);
      REQUIRE_THAT(input, EquivalentTo("X{a_5;i_1} r{a_3;a_6} u{a_6;a_4}"));
    }
    SECTION("in every term") {
      ExprPtr input =
          deserialize(L"X{a_5;a_1} t{a_1;a_2} + Var Y{a_6;a_3} t{a_3;a_4}");
      replace(input, matcher, *replacement);
      REQUIRE_THAT(input, EquivalentTo("X{a_5;a_1} r{a_1;a_7} u{a_7;a_2} + "
                                       "Var Y{a_6;a_3} r{a_3;a_8} u{a_8;a_4}"));
    }
    SECTION("if the target has no indices") {
      ExprPtr input = deserialize(L"Var X{a_5;a_1} + Var Var");
      replace(input, ExprMatcher(*deserialize(L"Var")),
              *deserialize(L"r{a_3;a_5} u{a_5;a_3}"));
      REQUIRE_THAT(input,
                   EquivalentTo("r{a_3;a_6} u{a_6;a_3} X{a_5;a_1} + r{a_3;a_6} "
                                "u{a_6;a_3} r{a_4;a_7} u{a_7;a_4}"));
    }
    SECTION("but not the indices of a symmetrizer") {
      ResultExpr input = deserialize<ResultExpr>(L"R{a_1,a_2;i_1,i_2} = 2 Var");
      replace(input, ExprMatcher(*deserialize(L"Var")),
              *deserialize(L"Â{i_1,i_2;a_1,a_2} t{a_1,a_2;i_1,i_2}"));
      REQUIRE_THAT(input.expression(),
                   EquivalentTo("2 Â{i_1,i_2;a_1,a_2} t{a_1,a_2;i_1,i_2}"));
    }
    SECTION("with its protoindices") {
      ExprPtr input = deserialize(L"t{i_2;a_1<i_2>} t{i_3;a_4<i_3>}");
      replace(input,
              ExprMatcher(
                  *deserialize(L"t{i_1;a_1<i_1>}"),
                  ExprMatcherOptions{.tensor_cmp = TensorComparison::Block}),
              *deserialize(L"r{i_1;a_2<i_1>} u{a_2<i_1>;a_1<i_1>}"));
      REQUIRE_THAT(input, EquivalentTo("r{i_2;a_2<i_2>} u{a_2<i_2>;a_1<i_2>} "
                                       "r{i_3;a_3<i_3>} u{a_3<i_3>;a_4<i_3>}"));
    }
  }

  SECTION("replace keeps result indices if externals are unaffected") {
    ResultExpr input = deserialize<ResultExpr>(
        L"R{a1,p3;p1,p2} = Â{p1,p2;} Y{p3,p4;p1,p2} T{a1;p4}");
    const ExprPtr target = deserialize(L"T{a1;p4}");
    const ExprPtr replacement = deserialize(L"S{a1;p4}");

    replace(
        input,
        ExprMatcher(*target,
                    ExprMatcherOptions{.tensor_cmp = TensorComparison::Block}),
        *replacement);

    const ResultExpr expected = deserialize<ResultExpr>(
        L"R{a1,p3;p1,p2} = Â{p1,p2;} Y{p3,p4;p1,p2} S{a1;p4}");
    REQUIRE(std::ranges::equal(input.bra(), expected.bra()));
    REQUIRE(std::ranges::equal(input.ket(), expected.ket()));
    REQUIRE(std::ranges::equal(input.aux(), expected.aux()));
  }

  SECTION("replace keeps the slot variances of the external indices") {
    constexpr auto C = SlotVariance::Covariant;
    constexpr auto X = SlotVariance::Contravariant;
    ResultExpr input(Tensor(L"R", bra{L"a_2", L"a_1"}, ket{L"i_1", L"i_2"},
                            TensorSymmetries{.variance = {.bra = {X, C}}}),
                     deserialize(L"t{a_1,a_2;i_1,i_2}:N-N-N"));
    const ExprPtr target = deserialize(L"t{a_1,a_2;i_1,i_2}:N-N-N");
    replace(
        input,
        ExprMatcher(*target,
                    ExprMatcherOptions{.tensor_cmp = TensorComparison::Block}),
        *deserialize(L"u{a_1,a_2;i_1,i_3}:N-N-N"));
    // whatever the order of the new external indices is
    std::size_t nchecked = 0;
    for (const IndexSlot slot : input.slots()) {
      if (slot.index() == Index{L"a_1"}) {
        REQUIRE(slot.variance() == C);
        ++nchecked;
      } else if (slot.index() == Index{L"a_2"}) {
        REQUIRE(slot.variance() == X);
        ++nchecked;
      }
    }
    REQUIRE(nchecked == 2);
  }

  SECTION("is_valid") {
    SECTION("Expr") {
      for (auto [expr_str, msg] :
           std::vector<std::pair<std::wstring, std::string>>{
               {L"Var", ""},
               {L"3/8", ""},
               {L"t{a1,a2;;i3}", ""},
               {L"2 Var", ""},
               {L"Var + Other", ""},
               {L"Var + 3", ""},
               {L"1 + t{}", ""},
               {L"t{a1} t{a1} t{a1}", "Index a_1 appears more than 2 times"},
               {L"1 + t{a1} t{a1} t{a1}",
                "Index a_1 appears more than 2 times"},
               // Allow bra/ket inconsistencies in external indices
               {L"t{;a1} + t{a1}", ""},
               // the indices of a real or imaginary part are summed within it
               {L"Re[f{i1;a1} t{a1;i1}]", ""},
               {L"2 Im[f{i1;a1} t{a1;i1}] + Re[x]", ""},
               {L"Re[t{a1} t{a1} t{a1}]",
                "Index a_1 appears more than 2 times"},
               {L"Re[t{a1;i1}]",
                "Real or imaginary part of an expression that is not a "
                "scalar"},
           }) {
        CAPTURE(toUtf8(expr_str));

        ExprPtr expr = deserialize(expr_str);

        const bool expected = msg.empty();

        std::string actual_msg;
        bool actual = is_valid(expr, &actual_msg);

        REQUIRE(actual_msg == msg);
        REQUIRE(actual == expected);

        IndexGroups<> externals = get_unique_indices(expr);
        // TODO: use proper symmetries
        ResultExpr res(bra(externals.bra), ket(externals.ket),
                       aux(externals.aux), Symmetry::Nonsymm,
                       BraKetSymmetry::Nonsymm, ColumnSymmetry::Nonsymm, L"R",
                       expr);

        actual_msg.clear();
        actual = is_valid(res, &actual_msg);

        REQUIRE(actual_msg == msg);
        REQUIRE(actual == expected);
      }

      // without a head, a Sum whose summands have different external indices
      // is invalid even when it could broadcast under one (see ResultExpr)
      for (const auto& expr_str :
           {L"1 + t{a1}", L"ε{;a_1} + ε{;a_2} - ε{i_1;} - ε{i_2;}"}) {
        CAPTURE(toUtf8(expr_str));
        std::string msg;
        REQUIRE_FALSE(is_valid(deserialize(expr_str), &msg));
        REQUIRE(msg == "Inconsistent external indices in sum");
      }
    }
    SECTION("ResultExpr") {
      for (const auto& [expr_str, msg] :
           std::vector<std::pair<std::wstring, std::string>>{
               {L"R{a1;a2} = t{a1;i1} t{i1;a2}", ""},
               {L"R{a1,a2;i1,i2} = Â{i1,i2;a1,a2} t{a1,a2;i1,i2}", ""},
               {L"R{a2,a1;i1,i2} = Ŝ{i1,i2;a1,a2} t{a1,a2;i1,i2}", ""},
               {L"R{a1} = Var", "Result index a_1 does not appear in the rhs"},
               {L"R{;a1} = Var", "Result index a_1 does not appear in the rhs"},
               {L"R{;;a1} = Var", "Rhs does not supply result aux index a_1"},
               {L"R{a1} = t{a2}",
                "Rhs index a_2 is not an index of the result"},
               // Allow bra/ket inconsistencies in external indices
               {L"R{a2;a1} = t{a1;i1} t{i1;a2}", ""},
               // a Sum under a head may broadcast: each summand covers a
               // subset of the result's indices, all of them together
               {L"D{i_1,i_2;a_1,a_2} = ε{;a_1} + ε{;a_2} - ε{i_1;} - ε{i_2;}",
                ""},
               {L"D{i_1;a_1} = ε{;a_1} - ε{i_1;} - E", ""},
               {L"R{a1} = 1 + t{a1}", ""},
               // a Sum nested in a factor does not broadcast
               {L"R{i_1;} = (f{i_1;} + g{i_1;}) c", ""},
               // a summand's (anti)symmetrizer does not count
               {L"R{a1,a2;i1,i2} = Â{i1,i2;a1,a2} t{a1,a2;i1,i2} + ε{a1;}", ""},
               {L"R{a1,a2;i1,i2} = 1/2 (Â{i1,i2;a1,a2} t{a1,a2;i1,i2} + "
                L"Â{i1,i2;a1,a2} u{a1,a2;i1,i2})",
                ""},
               {L"D{i_1;a_1} = ε{a_1;} - ε{i_1;}", ""},
               {L"D{i_1;a_1} = ε{;a_1} + ε{;a_2}",
                "Summand index a_2 is not an index of the result"},
               {L"D{i_1,i_2;a_1,a_2} = ε{;a_1} + ε{;a_2}",
                "Result index i_1 appears in no summand"},
               {L"D{i_1;a_1} = ε{;a_1} - E",
                "Result index i_1 appears in no summand"},
               {L"R{} = 1 + t{a1}",
                "Summand index a_1 is not an index of the result"},
               // a result index is never contracted: a summand that uses it
               // in several slots supplies it
               {L"R{i1} = f{i1;} + g{i1;i2} h{i2;i1}", ""},
               {L"R{i_1;a_1} = f{i_1;a_1} + M{i_1;a_1} D{a_1;i_1}", ""},
               // aux modes cannot be broadcast over
               {L"R{i_1;;a_2} = f{i_1;;a_2} + g{i_1;}",
                "Summand does not supply result aux index a_2"},
               {L"R{i_1,i_2;;a_2} = f{i_1;;a_2} + g{i_2;;a_2}", ""},
               // ... as does a lone term or one of a uniformly indexed Sum
               {L"R{i1} = g{i1;i2} h{i2;i1}", ""},
               {L"R{a_1;i_1} = f{a_1;i_1} g{i_1;}", ""},
               {L"R{a_1;i_1} = f{a_1;i_1} g{i_1;} + k{a_1;}", ""},
               {L"R{a_1;i_1} = f{a_1;i_1} g{i_1;} + k{a_1;i_2} m{i_2;}", ""},
               // a broadcast summand is broadcast as is, so a lone tensor in
               // it cannot trace over an index ...
               {L"R{i_1;a_1} = f{i_1;a_1} + h{i_2;i_2}",
                "Summand traces over index i_2 and cannot be broadcast"},
               {L"R{i_1;a_1} = f{i_1;a_1} + x h{i_2;i_2}^(-1)",
                "Summand traces over index i_2 and cannot be broadcast"},
               {L"R{i_1;a_1} = f{a_1;} + h{i_1,i_2;i_2}",
                "Summand traces over index i_2 and cannot be broadcast"},
               // ... nor depend on an index that is not the result's
               {L"R{a_1<i_1>;a_2} = f{;a_2} + g{a_1<i_1>;}",
                "Summand depends on protoindex i_1 and cannot be broadcast"},
               // ... but a product is evaluated before it is broadcast
               {L"R{i_1;a_1} = f{a_1;} + g{i_1;} h{i_2;i_2}", ""},
               // a summand that is not broadcast may trace
               {L"R{i_1;a_1} = f{i_1;a_1} + g{i_1;a_1} h{i_2;i_2}", ""},
           }) {
        CAPTURE(toUtf8(expr_str));

        ResultExpr expr = deserialize<ResultExpr>(expr_str);

        const bool expected = msg.empty();

        std::string actual_msg;
        bool actual = is_valid(expr, &actual_msg);

        REQUIRE(actual_msg == msg);
        REQUIRE(actual == expected);
      }
    }
  }

  SECTION("external_indices") {
    for (const auto& [input, expected] : std::vector<
             std::pair<std::wstring, std::vector<std::vector<SlottedIndex>>>>{
             {L"1/2", {}},
             {L"t", {}},
             {L"t{}", {}},
             {L"t{i1;a1}",
              {{{L"i_1", SlotType::Bra}, {L"a_1", SlotType::Ket}}}},
             {L"t{i1,i2;a1,a2}",
              {{{L"i_1", SlotType::Bra}, {L"a_1", SlotType::Ket}},
               {{L"i_2", SlotType::Bra}, {L"a_2", SlotType::Ket}}}},
             {L"t{i1,i2;a2,a1}",
              {{{L"i_1", SlotType::Bra}, {L"a_2", SlotType::Ket}},
               {{L"i_2", SlotType::Bra}, {L"a_1", SlotType::Ket}}}},
             {L"t{;;i1,i2}",
              {{{L"i_2", SlotType::Aux}}, {{L"i_1", SlotType::Aux}}}},
             {L"t{a1;a2;i1,i2}",
              {{{L"a_1", SlotType::Bra}, {L"a_2", SlotType::Ket}},
               {{L"i_1", SlotType::Aux}},
               {{L"i_2", SlotType::Aux}}}},
             {L"t{a1,a2;a3,a4;i1,i2}",
              {{{L"a_1", SlotType::Bra}, {L"a_3", SlotType::Ket}},
               {{L"a_2", SlotType::Bra}, {L"a_4", SlotType::Ket}},
               {{L"i_1", SlotType::Aux}},
               {{L"i_2", SlotType::Aux}}}},
             {L"g{a3;a2;i2} t{a1,a2;a3,a4;i1,i2}",
              {{{L"a_1", SlotType::Bra}, {L"a_4", SlotType::Ket}},
               {{L"i_1", SlotType::Aux}}}},
             // an index in two slots of a lone tensor is summed over, as it is
             // in a product
             {L"δ{a1;a1}", {}},
             {L"t{a1,i1;a2,a1}",
              {{{L"i_1", SlotType::Bra}, {L"a_2", SlotType::Ket}}}},
             {L"t{a1,a2;i1,i2} + t{a1;i1} t{a2;i2}",
              {{{L"a_1", SlotType::Bra}, {L"i_1", SlotType::Ket}},
               {{L"a_2", SlotType::Bra}, {L"i_2", SlotType::Ket}}}},
             // When present, external indices are deduced from the symmetrizer
             // (though bra/ket will be swapped)
             {L"Â{a1;i1} t{i1;a1}",
              {{{L"i_1", SlotType::Bra}, {L"a_1", SlotType::Ket}}}},
             {L"Â{a1,a2;i1,i2} t{i1;a1} t{i2;a2}",
              {{{L"i_1", SlotType::Bra}, {L"a_1", SlotType::Ket}},
               {{L"i_2", SlotType::Bra}, {L"a_2", SlotType::Ket}}}},
             {L"Ŝ{a1;i1} t{i1;a1}",
              {{{L"i_1", SlotType::Bra}, {L"a_1", SlotType::Ket}}}},
             {L"Ŝ{a1,a2;i1,i2} t{i1;a1} t{i2;a2}",
              {{{L"i_1", SlotType::Bra}, {L"a_1", SlotType::Ket}},
               {{L"i_2", SlotType::Bra}, {L"a_2", SlotType::Ket}}}},
             // We still want the "swap" behavior when called on an isolated
             // symmetrizer Note: this is the inverse behavior to a regular
             // tensor
             {L"Ŝ{a1,a2;i1,i2}",
              {{{L"i_1", SlotType::Bra}, {L"a_1", SlotType::Ket}},
               {{L"i_2", SlotType::Bra}, {L"a_2", SlotType::Ket}}}},
             {L"Â{a1;i1}",
              {{{L"i_1", SlotType::Bra}, {L"a_1", SlotType::Ket}}}},
             // For number-non-conserving antisymmetrizer (bra_rank !=
             // ket_rank), which appears in EOM-IP / EOM-EA expressions, the
             // bra<->ket conjugation must still hold and unpaired indices get
             // their slot type flipped.
             {L"Â{i1,i2;a1}",
              {{{L"a_1", SlotType::Bra}, {L"i_1", SlotType::Ket}},
               {{L"i_2", SlotType::Ket}}}},
             {L"Â{a1;i1,i2}",
              {{{L"i_1", SlotType::Bra}, {L"a_1", SlotType::Ket}},
               {{L"i_2", SlotType::Bra}}}},
             {L"Â{i1,i2;} R{;i1,i2}",
              {{{L"i_1", SlotType::Ket}}, {{L"i_2", SlotType::Ket}}}},
         }) {
      CAPTURE(toUtf8(input));

      ExprPtr expr = deserialize(input);
      SlottedIndexGroupContainer auto actual =
          external_indices<std::vector, std::vector>(expr);

      REQUIRE_THAT(actual, ::Catch::Matchers::UnorderedRangeEquals(expected));
    }
  }

  SECTION("conversion") {
    using namespace Catch::Matchers;

    SECTION("integral") {
      REQUIRE(string_to<int>("4") == 4);
      REQUIRE(string_to<std::int8_t>("-4") == -4);
      REQUIRE(string_to<std::uint64_t>("8236491630465033923") ==
              8236491630465033923);

      REQUIRE_THROWS_MATCHES(
          string_to<std::uint64_t>("-4"), ConversionException,
          MessageMatches(ContainsSubstring("'-4' is not a valid")));

      REQUIRE_THROWS_MATCHES(
          string_to<std::uint8_t>("256"), ConversionException,
          MessageMatches(ContainsSubstring("'256' is out of range for type")));

      REQUIRE_THROWS_MATCHES(
          string_to<std::uint8_t>(" 4"), ConversionException,
          MessageMatches(ContainsSubstring("' 4' is not a valid")));

      REQUIRE_THROWS_MATCHES(
          string_to<std::uint8_t>("abc"), ConversionException,
          MessageMatches(ContainsSubstring("'abc' is not a valid")));

      REQUIRE_THROWS_MATCHES(string_to<std::uint8_t>("4 "), ConversionException,
                             MessageMatches(ContainsSubstring(
                                 "'4 ' could not be fully parsed as a")));
    }
    SECTION("float") {
      if constexpr (string_to_supports<float>) {
        REQUIRE_THAT(string_to<float>("42"),
                     WithinAbs(42, std::numeric_limits<float>::epsilon()));
        REQUIRE_THAT(string_to<float>("3.14"),
                     WithinAbs(3.14, std::numeric_limits<float>::epsilon()));
        REQUIRE_THAT(
            string_to<float>("-3.14159"),
            WithinAbs(-3.14159, std::numeric_limits<float>::epsilon()));
        if constexpr (string_to_supports<double>) {
          REQUIRE_THAT(string_to<double>("2.7182818284590"),
                       WithinAbs(2.7182818284590,
                                 std::numeric_limits<double>::epsilon()));
        }

        REQUIRE_THROWS_MATCHES(
            string_to<float>(" 3.14"), ConversionException,
            MessageMatches(ContainsSubstring("' 3.14' is not a valid")));
        REQUIRE_THROWS_MATCHES(
            string_to<float>("abc"), ConversionException,
            MessageMatches(ContainsSubstring("'abc' is not a valid")));
        REQUIRE_THROWS_MATCHES(string_to<float>("2.718 "), ConversionException,
                               MessageMatches(ContainsSubstring(
                                   "'2.718 ' could not be fully parsed as a")));
      }
    }
  }

  SECTION("SQ_STRLIT") {
    STATIC_REQUIRE(
        std::is_same_v<decltype(SQ_STRLIT(char, "alpha")), const char(&)[6]>);
    STATIC_REQUIRE(std::is_same_v<decltype(SQ_STRLIT(wchar_t, "alpha")),
                                  const wchar_t(&)[6]>);
    STATIC_REQUIRE(std::is_same_v<decltype(SQ_STRLIT(char8_t, "alpha")),
                                  const char8_t(&)[6]>);
    STATIC_REQUIRE(std::is_same_v<decltype(SQ_STRLIT(char16_t, "alpha")),
                                  const char16_t(&)[6]>);
    STATIC_REQUIRE(std::is_same_v<decltype(SQ_STRLIT(char32_t, "alpha")),
                                  const char32_t(&)[6]>);

    STATIC_REQUIRE(
        std::is_same_v<decltype(SQ_STRLIT(char, "ɑ")), const char(&)[3]>);
    STATIC_REQUIRE(
        std::is_same_v<decltype(SQ_STRLIT(wchar_t, "ɑ")), const wchar_t(&)[2]>);
    STATIC_REQUIRE(
        std::is_same_v<decltype(SQ_STRLIT(char8_t, "ɑ")), const char8_t(&)[3]>);
    STATIC_REQUIRE(std::is_same_v<decltype(SQ_STRLIT(char16_t, "ɑ")),
                                  const char16_t(&)[2]>);
    STATIC_REQUIRE(std::is_same_v<decltype(SQ_STRLIT(char32_t, "ɑ")),
                                  const char32_t(&)[2]>);
  }

  SECTION("as_index_group_view") {
    std::vector<SlottedIndex> indices;

    SECTION("as-is") {
      SECTION("mutable") {
        indices = {{L"a_1", SlotType::Bra}, {L"i_1", SlotType::Ket}};

        auto group_view = as_index_group_view(indices);

        REQUIRE(get_bra_idx(group_view) == Index(L"a_1"));
        REQUIRE(get_ket_idx(group_view) == Index(L"i_1"));
      }
      SECTION("const") {
        indices = {{L"a_1", SlotType::Bra}, {L"i_1", SlotType::Ket}};

        auto group_view = as_index_group_view(std::as_const(indices));

        REQUIRE(get_bra_idx(group_view) == Index(L"a_1"));
        REQUIRE(get_ket_idx(group_view) == Index(L"i_1"));
      }
    }
    SECTION("reordering") {
      SECTION("mutable") {
        indices = {{L"a_1", SlotType::Ket}, {L"i_1", SlotType::Bra}};

        auto group_view = as_index_group_view(indices);

        REQUIRE(get_bra_idx(group_view) == Index(L"i_1"));
        REQUIRE(get_ket_idx(group_view) == Index(L"a_1"));
      }
      if (sequant::assert_behavior() == sequant::AssertBehavior::Throw) {
        SECTION("const") {
          indices = {{L"a_1", SlotType::Ket}, {L"i_1", SlotType::Bra}};

          // Since the indices are not in the expected order but the range is
          // passed as const, the assertions will trigger due to uncorrectable
          // ordering.
          REQUIRE_THROWS_AS(as_index_group_view(std::as_const(indices)),
                            Exception);
        }
      }
    }
  }

  SECTION("as_view_of_index_groups") {
    std::vector<container::svector<SlottedIndex>> groups;

    SECTION("as-is") {
      SECTION("mutable") {
        groups = {
            {{L"a_1", SlotType::Bra}, {L"i_1", SlotType::Ket}},
            {{L"a_2", SlotType::Bra}, {L"i_2", SlotType::Ket}},
        };

        auto groups_view = as_view_of_index_groups(groups);

        REQUIRE(get_bra_idx(groups_view[0]) == Index(L"a_1"));
        REQUIRE(get_ket_idx(groups_view[0]) == Index(L"i_1"));
        REQUIRE(get_bra_idx(groups_view[1]) == Index(L"a_2"));
        REQUIRE(get_ket_idx(groups_view[1]) == Index(L"i_2"));
      }
      SECTION("const") {
        groups = {
            {{L"a_1", SlotType::Bra}, {L"i_1", SlotType::Ket}},
            {{L"a_2", SlotType::Bra}, {L"i_2", SlotType::Ket}},
        };

        auto groups_view = as_view_of_index_groups(std::as_const(groups));

        REQUIRE(get_bra_idx(groups_view[0]) == Index(L"a_1"));
        REQUIRE(get_ket_idx(groups_view[0]) == Index(L"i_1"));
        REQUIRE(get_bra_idx(groups_view[1]) == Index(L"a_2"));
        REQUIRE(get_ket_idx(groups_view[1]) == Index(L"i_2"));
      }
    }
    SECTION("reordering") {
      SECTION("mutable") {
        groups = {
            {{L"a_1", SlotType::Bra}, {L"i_1", SlotType::Ket}},
            {{L"a_2", SlotType::Ket}, {L"i_2", SlotType::Bra}},
        };

        auto groups_view = as_view_of_index_groups(groups);

        REQUIRE(get_bra_idx(groups_view[0]) == Index(L"a_1"));
        REQUIRE(get_ket_idx(groups_view[0]) == Index(L"i_1"));
        REQUIRE(get_bra_idx(groups_view[1]) == Index(L"i_2"));
        REQUIRE(get_ket_idx(groups_view[1]) == Index(L"a_2"));
      }
      SECTION("const") {
        groups = {
            {{L"a_1", SlotType::Bra}, {L"i_1", SlotType::Ket}},
            {{L"a_2", SlotType::Ket}, {L"i_2", SlotType::Bra}},
        };

        auto groups_view = as_view_of_index_groups(std::as_const(groups));

        // Note: due to the lazy evaluation of ranges, we get the assert error
        // only once we actually attempt to access the second group
        REQUIRE(get_bra_idx(groups_view[0]) == Index(L"a_1"));
        REQUIRE(get_ket_idx(groups_view[0]) == Index(L"i_1"));

        if (sequant::assert_behavior() == sequant::AssertBehavior::Throw) {
          REQUIRE_THROWS_AS(get_bra_idx(groups_view[1]), Exception);
        }
      }
    }
  }

  SECTION("topological") {
    std::vector<std::pair<std::vector<Entry>, std::vector<std::size_t>>> tests;
    // Tests with unique topological order
    tests.emplace_back(
        std::vector<Entry>{
            {.id = 2, .deps = {1}},
            {.id = 0, .deps = {}},
            {.id = 1, .deps = {0}},
        },
        std::vector<std::size_t>{1, 2, 0});
    tests.emplace_back(
        std::vector<Entry>{
            {.id = 2, .deps = {0}},
            {.id = 0, .deps = {}},
            {.id = 1, .deps = {0, 2}},
        },
        std::vector<std::size_t>{1, 0, 2});
    tests.emplace_back(
        std::vector<Entry>{
            {.id = 2, .deps = {0}},
            {.id = 3, .deps = {1}},
            {.id = 0, .deps = {}},
            {.id = 1, .deps = {0, 2}},
        },
        std::vector<std::size_t>{2, 0, 3, 1});

    // Tests with ambiguous topological order
    const std::size_t ambiguous_start = tests.size();
    tests.emplace_back(
        std::vector<Entry>{
            {.id = 0, .deps = {}},
            {.id = 1, .deps = {}},
            {.id = 2, .deps = {1}},
            {.id = 3, .deps = {0}},
        },
        std::vector<std::size_t>{0, 1, 2, 3});
    tests.emplace_back(
        std::vector<Entry>{
            {.id = 0, .deps = {}},
            {.id = 1, .deps = {}},
            {.id = 2, .deps = {0, 1, 3}},
            {.id = 3, .deps = {0}},
        },
        std::vector<std::size_t>{0, 1, 3, 2});

    SECTION("order") {
      for (std::size_t i = 0; i < tests.size(); ++i) {
        const auto& [entries, expected_order] = tests.at(i);
        CAPTURE(entries);

        auto get_deps = [&](const Entry& entry) {
          return entry.deps |
                 std::ranges::views::transform(
                     [&](std::size_t idx) -> decltype(auto) {
                       return *std::ranges::find(entries, idx, &Entry::id);
                     });
        };

        if (i < ambiguous_start) {
          REQUIRE(topological_order(entries, get_deps) == expected_order);
        }

        // Our tests are set up such that in case of ambiguity the entries
        // are listed in increasing order
        REQUIRE(topological_order(entries, get_deps, std::less<>{}) ==
                expected_order);

        if (i >= ambiguous_start) {
          // Test validity of order by simulating an execution
          std::set<std::size_t> processed;
          const auto order =
              topological_order(entries, get_deps, std::greater<>{});
          REQUIRE(order != expected_order);

          for (std::size_t current_idx : order) {
            const Entry& current = entries.at(current_idx);
            REQUIRE(processed.find(current.id) == processed.end());
            for (std::size_t dep : current.deps) {
              REQUIRE(processed.find(dep) != processed.end());
            }

            processed.emplace(current.id);
          }
        }
      }
    }
  }

  SECTION("strongly_connected_components_indexed") {
    // 0 -> 1 -> 2 -> 0 is one component; 3 depends on 1 and on 4; 4 -> 5
    // -> 4 is another; 6 depends on nothing.
    std::vector<std::vector<std::size_t>> const deps{{1}, {2}, {0}, {1, 4},
                                                     {5}, {4}, {}};
    auto const get_deps = [&](std::size_t i) -> const auto& {
      return deps.at(i);
    };
    auto const c = strongly_connected_components_indexed(deps.size(), get_deps);
    REQUIRE(c.size() == deps.size());
    CHECK(c[0] == c[1]);
    CHECK(c[1] == c[2]);
    CHECK(c[4] == c[5]);
    CHECK(c[0] != c[4]);
    CHECK(c[3] != c[0]);
    CHECK(c[3] != c[4]);
    CHECK(c[6] != c[3]);
    // a component completes after the components it depends on
    CHECK(c[3] > c[0]);
    CHECK(c[3] > c[4]);
    std::size_t n_components = 0;
    for (std::size_t x : c) n_components = std::max(n_components, x + 1);
    CHECK(n_components == 4);
    CHECK(strongly_connected_components_indexed(0, get_deps).empty());
  }

  SECTION("topological_order_indexed") {
    std::vector<std::pair<std::vector<std::vector<std::size_t>>,
                          std::vector<std::size_t>>>
        tests;
    // Tests with unique topological order (same graphs as the "topological"
    // section above, but with dependencies expressed directly as indices)
    tests.emplace_back(
        std::vector<std::vector<std::size_t>>{
            {2},
            {},
            {1},
        },
        std::vector<std::size_t>{1, 2, 0});
    tests.emplace_back(
        std::vector<std::vector<std::size_t>>{
            {1},
            {},
            {1, 0},
        },
        std::vector<std::size_t>{1, 0, 2});
    tests.emplace_back(
        std::vector<std::vector<std::size_t>>{
            {2},
            {3},
            {},
            {2, 0},
        },
        std::vector<std::size_t>{2, 0, 3, 1});

    // Tests with ambiguous topological order
    const std::size_t ambiguous_start = tests.size();
    tests.emplace_back(
        std::vector<std::vector<std::size_t>>{
            {},
            {},
            {1},
            {0},
        },
        std::vector<std::size_t>{0, 1, 2, 3});
    tests.emplace_back(
        std::vector<std::vector<std::size_t>>{
            {},
            {},
            {0, 1, 3},
            {0},
        },
        std::vector<std::size_t>{0, 1, 3, 2});

    for (std::size_t i = 0; i < tests.size(); ++i) {
      const auto& [deps, expected_order] = tests.at(i);
      CAPTURE(i);

      auto get_deps = [&](std::size_t idx) -> const std::vector<std::size_t>& {
        return deps.at(idx);
      };

      if (i < ambiguous_start) {
        REQUIRE(topological_order_indexed(deps.size(), get_deps) ==
                expected_order);
      }

      // Our tests are set up such that in case of ambiguity the indices
      // are listed in increasing order
      REQUIRE(topological_order_indexed(deps.size(), get_deps, std::less<>{}) ==
              expected_order);

      if (i >= ambiguous_start) {
        // Test validity of order by simulating an execution
        std::set<std::size_t> processed;
        const auto order =
            topological_order_indexed(deps.size(), get_deps, std::greater<>{});
        REQUIRE(order != expected_order);

        for (std::size_t current_idx : order) {
          REQUIRE(processed.find(current_idx) == processed.end());
          for (std::size_t dep : deps.at(current_idx)) {
            REQUIRE(processed.find(dep) != processed.end());
          }

          processed.emplace(current_idx);
        }
      }
    }

    SECTION("cycle detection") {
      auto get_deps = [](std::size_t idx) -> std::vector<std::size_t> {
        switch (idx) {
          case 0:
            return {1};
          case 1:
            return {0};
          default:
            return {};
        }
      };

      REQUIRE_THROWS_AS(topological_order_indexed(2, get_deps), Exception);
    }
  }
}
