#include <catch2/catch_test_macros.hpp>

#include "catch2_sequant.hpp"

#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/optimize/factorize.hpp>
#include <SeQuant/core/optimize/optimize.hpp>

#include <algorithm>
#include <cmath>
#include <map>
#include <random>
#include <string>
#include <vector>

using namespace sequant;

// factorize() compared with every possible factorization of small sums. The
// terms are chains of matrices, in which common factors are those of equal
// names, such that all of them can be enumerated independently of the code
// under test.
namespace {

/// a term: the names of the matrices of a chain
using Chain = std::vector<std::string>;

/// a way to write a chain or a sum of chains
using Ways = std::vector<std::string>;

/// The indices at the joints of a chain, `spaces[k]` being that left of the
/// k-th matrix
struct Shape {
  std::string spaces;

  std::string index(std::size_t joint) const {
    return std::string(1, spaces[joint]) + std::to_string(joint + 1);
  }

  std::string matrix(const std::string &name, std::size_t at) const {
    return name + "{" + index(at) + ";" + index(at + 1) + "}:N-N-N";
  }
};

/// all orders of contracting the matrices [begin, end) of @p chain, which
/// starts at joint @p at
Ways orders(const Shape &shape, const Chain &chain, std::size_t at,
            std::size_t begin, std::size_t end) {
  if (end - begin == 1) return {shape.matrix(chain[begin], at + begin)};
  Ways result;
  for (std::size_t mid = begin + 1; mid < end; ++mid)
    for (const std::string &l : orders(shape, chain, at, begin, mid))
      for (const std::string &r : orders(shape, chain, at, mid, end))
        result.push_back("(" + l + " " + r + ")");
  return result;
}

/// all factorizations of the sum of @p chains, which start at joint @p at
Ways factorizations(const Shape &shape, std::vector<Chain> chains,
                    std::size_t at) {
  if (chains.empty()) return {""};
  const Chain first = chains.back();
  chains.pop_back();
  const std::size_t n = first.size();
  Ways result;
  const auto combine = [&result](const Ways &here, const Ways &rest) {
    for (const std::string &h : here)
      for (const std::string &r : rest)
        result.push_back(r.empty() ? h : h + " + " + r);
  };

  // the first term on its own
  combine(orders(shape, first, at, 0, n), factorizations(shape, chains, at));

  // or with a prefix or a suffix that others have too
  for (std::size_t length = 1; length < n; ++length)
    for (const bool prefix : {true, false}) {
      const std::size_t begin = prefix ? 0 : n - length;
      std::vector<std::size_t> partners;
      for (std::size_t c = 0; c < chains.size(); ++c)
        if (std::equal(first.begin() + begin, first.begin() + begin + length,
                       chains[c].begin() + begin))
          partners.push_back(c);
      for (std::size_t mask = 1; mask < (std::size_t{1} << partners.size());
           ++mask) {
        const auto rest_of = [&](const Chain &chain) {
          return prefix ? Chain(chain.begin() + length, chain.end())
                        : Chain(chain.begin(), chain.end() - length);
        };
        std::vector<Chain> residuals{rest_of(first)}, others;
        for (std::size_t c = 0, p = 0; c < chains.size(); ++c) {
          if (p < partners.size() && partners[p] == c && (mask >> p++ & 1))
            residuals.push_back(rest_of(chains[c]));
          else
            others.push_back(chains[c]);
        }
        const Ways factors = orders(shape, first, at, begin, begin + length);
        const Ways sums =
            factorizations(shape, residuals, prefix ? at + length : at);
        Ways products;
        for (const std::string &f : factors)
          for (const std::string &s : sums)
            products.push_back(prefix ? f + " (" + s + ")"
                                      : "(" + s + ") " + f);
        // a product in a sum must be parenthesized
        for (std::string &p : products) p = "(" + p + ")";
        combine(products, factorizations(shape, others, at));
      }
    }

  // or with the first term as part of (l1 + l2 + ...) (r1 + r2 + ...), all
  // products of which are terms of the sum
  for (std::size_t length = 1; length < n; ++length) {
    const auto left = [&](const Chain &c) {
      return Chain(c.begin(), c.begin() + length);
    };
    const auto right = [&](const Chain &c) {
      return Chain(c.begin() + length, c.end());
    };
    std::vector<Chain> lefts, rights;
    for (const Chain &c : chains) {
      if (left(c) != left(first) && right(c) == right(first))
        lefts.push_back(left(c));
      if (right(c) != right(first) && left(c) == left(first))
        rights.push_back(right(c));
    }
    for (std::size_t lm = 1; lm < (std::size_t{1} << lefts.size()); ++lm)
      for (std::size_t rm = 1; rm < (std::size_t{1} << rights.size()); ++rm) {
        std::vector<Chain> ls{left(first)}, rs{right(first)};
        for (std::size_t i = 0; i < lefts.size(); ++i)
          if (lm >> i & 1) ls.push_back(lefts[i]);
        for (std::size_t i = 0; i < rights.size(); ++i)
          if (rm >> i & 1) rs.push_back(rights[i]);
        std::vector<Chain> others = chains;
        bool complete = true;
        for (const Chain &l : ls)
          for (const Chain &r : rs) {
            Chain term = l;
            term.insert(term.end(), r.begin(), r.end());
            if (term == first) continue;
            const auto it = std::ranges::find(others, term);
            if (it == others.end())
              complete = false;
            else
              others.erase(it);
          }
        if (!complete) continue;
        Ways products;
        for (const std::string &l : factorizations(shape, ls, at))
          for (const std::string &r : factorizations(shape, rs, at + length))
            products.push_back("((" + l + ") (" + r + "))");
        combine(products, factorizations(shape, others, at));
      }
  }
  return result;
}

ResultExpr result_of(const Shape &shape, std::size_t which,
                     const std::string &sum) {
  const std::string head = "R" + std::to_string(which) + "{" + shape.index(0) +
                           ";" + shape.index(shape.spaces.size() - 1) + "} = ";
  return deserialize<ResultExpr>(toUtf16(head + sum));
}

OptimizeOptions oracle_options() {
  return {.idx_to_extent = [](const Index &idx) -> std::size_t {
    return idx.space().base_key() == L"i" ? 80 : 600;
  }};
}

/// Evaluates expressions by summing over every value of every index, with
/// matrices of random elements
class Evaluator {
 public:
  using Env = std::map<std::wstring, int>;

  static int extent(const Index &idx) {
    return idx.space().base_key() == L"i" ? 2 : 3;
  }

  /// @returns the value of @p result at all values of its two indices
  std::vector<double> operator()(const ResultExpr &result) {
    const Index row = result.bra()[0], column = result.ket()[0];
    std::vector<double> values;
    for (int r = 0; r < extent(row); ++r)
      for (int c = 0; c < extent(column); ++c) {
        Env env{{std::wstring(row.label()), r},
                {std::wstring(column.label()), c}};
        values.push_back(value(result.expression(), env));
      }
    return values;
  }

 private:
  std::map<std::wstring, std::vector<double>> matrices_;
  std::mt19937 rng_{42};

  /// the indices of @p expr that are not summed over within it
  static std::map<std::wstring, Index> open(const ExprPtr &expr) {
    std::map<std::wstring, Index> result;
    if (expr->is<Tensor>()) {
      for (const Index &idx : expr->as<Tensor>().const_braket_indices())
        result.emplace(idx.label(), idx);
    } else if (expr->is<Sum>()) {
      for (const ExprPtr &s : *expr) result.merge(open(s));
    } else if (expr->is<Product>()) {
      std::map<std::wstring, int> uses;
      for (const ExprPtr &f : *expr)
        for (const auto &[label, idx] : open(f)) {
          ++uses[label];
          result.emplace(label, idx);
        }
      for (const auto &[label, n] : uses)
        if (n > 1) result.erase(label);
    }
    return result;
  }

  double value(const ExprPtr &expr, Env &env) {
    if (expr->is<Constant>())
      return expr->as<Constant>().value().real().convert_to<double>();
    if (expr->is<Sum>()) {
      double result = 0;
      for (const ExprPtr &s : *expr) result += value(s, env);
      return result;
    }
    if (expr->is<Tensor>()) {
      const Tensor &t = expr->as<Tensor>();
      const Index row = t.bra()[0], column = t.ket()[0];
      auto &m = matrices_[std::wstring(t.label()) +
                          std::wstring(row.space().base_key()) +
                          std::wstring(column.space().base_key())];
      while (m.size() < 9)
        m.push_back(std::uniform_real_distribution<double>(0.5, 1.5)(rng_));
      return m[env.at(std::wstring(row.label())) * 3 +
               env.at(std::wstring(column.label()))];
    }
    const Product &product = expr->as<Product>();
    // the indices that two factors share are summed over here
    std::map<std::wstring, int> uses;
    std::map<std::wstring, Index> indices;
    for (const ExprPtr &f : product.factors())
      for (const auto &[label, idx] : open(f)) {
        ++uses[label];
        indices.emplace(label, idx);
      }
    std::vector<std::pair<std::wstring, int>> summed;
    for (const auto &[label, n] : uses)
      if (n > 1 && !env.contains(label))
        summed.emplace_back(label, extent(indices.at(label)));
    double result = 0;
    const auto loop = [&](const auto &self, std::size_t k) -> void {
      if (k == summed.size()) {
        double term = 1;
        for (const ExprPtr &f : product.factors()) term *= value(f, env);
        result += term;
        return;
      }
      for (int v = 0; v < summed[k].second; ++v) {
        env[summed[k].first] = v;
        self(self, k + 1);
      }
      env.erase(summed[k].first);
    };
    loop(loop, 0);
    return result * product.scalar().real().convert_to<double>();
  }
};

/// a result written in one way, and what it costs on its own
struct Priced {
  double cost;
  ResultExpr result;
};

/// @returns @p ways of result @p which, the cheapest first
std::vector<Priced> priced(const Shape &shape, std::size_t which,
                           const Ways &ways) {
  std::vector<Priced> result;
  for (const std::string &way : ways) {
    ResultExpr expr = result_of(shape, which, way);
    const double cost = opt::detail::factorized_cost({expr}, oracle_options());
    result.push_back({cost, std::move(expr)});
  }
  std::ranges::sort(result, {}, &Priced::cost);
  return result;
}

/// @returns the cheapest pair of one way of each of two results, what they
/// share computed once. A pair costs no less than either of them, which prunes
/// the search without losing any optimum.
std::pair<double, std::vector<ResultExpr>> cheapest(
    const std::vector<Priced> &first, const std::vector<Priced> &second) {
  std::pair<double, std::vector<ResultExpr>> best{-1, {}};
  for (const Priced &x : first) {
    if (best.first >= 0 && x.cost >= best.first) break;
    for (const Priced &y : second) {
      if (best.first >= 0 && y.cost >= best.first) break;
      const double cost =
          opt::detail::factorized_cost({x.result, y.result}, oracle_options());
      if (best.first < 0 || cost < best.first)
        best = {cost, {x.result, y.result}};
    }
  }
  return best;
}

/// all ways to write the sum of @p chains without factoring anything out
Ways unfactored(const Shape &shape, const std::vector<Chain> &chains) {
  Ways result{""};
  for (const Chain &chain : chains) {
    Ways next;
    for (const std::string &head : result)
      for (const std::string &o : orders(shape, chain, 0, 0, chain.size()))
        next.push_back(head.empty() ? o : head + " + " + o);
    result = std::move(next);
  }
  return result;
}

/// checks that each of @p actual has the value of that of @p expected
void check_values(const std::vector<ResultExpr> &expected,
                  const std::vector<ResultExpr> &actual) {
  Evaluator evaluate;
  REQUIRE(actual.size() == expected.size());
  for (std::size_t r = 0; r < expected.size(); ++r) {
    const std::vector<double> x = evaluate(expected[r]),
                              y = evaluate(actual[r]);
    for (std::size_t k = 0; k < x.size(); ++k)
      CHECK(std::abs(y[k] - x[k]) <= 1e-10 * std::abs(x[k]) + 1e-10);
  }
}

/// the global optimization of @p input comes close to @p best by its own
/// search, and closer if it starts from factorize() too
void check_global(const std::vector<ResultExpr> &input, double best) {
  for (const bool both : {false, true}) {
    CAPTURE(both);
    OptimizeOptions options = oracle_options();
    options.reorder = ReorderSum::NoReorder;
    options.global = opt::GlobalOptimizationOptions{};
    options.global->fuse = true;
    options.global->factorize_start = both;
    const std::vector<ResultExpr> output =
        optimize_result(input, options).results;
    check_values(input, output);
    CHECK(opt::detail::factorized_cost(output, oracle_options()) <=
          best * (both ? 1.005 : 1.05));
  }
}

}  // namespace

TEST_CASE("factorize against all factorizations", "[optimize]") {
  std::mt19937 rng(2026);
  const auto coin = [&rng] { return rng() % 2 == 0; };
  for (int sample = 0; sample < 12; ++sample) {
    // chains of three matrices between indices of random spaces
    Shape shape;
    for (int joint = 0; joint < 4; ++joint) shape.spaces += coin() ? 'i' : 'a';

    // two results of up to four terms of few matrices, such that many are
    // shared
    std::vector<ResultExpr> input;
    std::vector<Ways> ways;
    for (std::size_t r = 0; r < 2; ++r) {
      std::vector<Chain> chains;
      while (chains.size() < 3 + rng() % 2) {
        const Chain chain{coin() ? "A" : "B", coin() ? "C" : "D",
                          coin() ? "E" : "F"};
        if (std::ranges::find(chains, chain) == chains.end())
          chains.push_back(chain);
      }
      std::string sum;
      for (const Chain &chain : chains) {
        if (!sum.empty()) sum += " + ";
        sum += orders(shape, chain, 0, 0, 3).front();
      }
      input.push_back(result_of(shape, r, sum));
      ways.push_back(factorizations(shape, chains, 0));
    }
    CAPTURE(sample, toUtf8(serialize(input[0].expression())),
            toUtf8(serialize(input[1].expression())), ways[0].size(),
            ways[1].size());

    const auto [best, optimum] =
        cheapest(priced(shape, 0, ways[0]), priced(shape, 1, ways[1]));
    check_values(input, optimum);

    const std::vector<ResultExpr> output =
        opt::factorize(input, oracle_options(), {.trials = 16, .moves = 400});
    const double cost = opt::detail::factorized_cost(output, oracle_options());
    CAPTURE(toUtf8(serialize(output[0].expression())),
            toUtf8(serialize(output[1].expression())), best, cost);
    // the search is not exhaustive
    CHECK(cost <= best * 1.03);
    check_values(input, output);
    check_global(input, best);
  }
}

// Sharing intermediates and factoring can rule each other out. These are sums
// found among random ones where only one of the two, or only a mix, reaches the
// optimum.
TEST_CASE("factorize where sharing and factoring compete", "[optimize]") {
  enum class Wins { sharing, factoring, both };
  struct Case {
    Wins wins;
    std::string spaces;
    std::vector<std::vector<Chain>> results;
  };
  const auto chains = [](std::initializer_list<const char *> names) {
    std::vector<Chain> result;
    for (const std::string name : names)
      result.push_back(
          {name.substr(0, 1), name.substr(1, 1), name.substr(2, 1)});
    return result;
  };
  const std::vector<Case> cases{
      {Wins::sharing,
       "aaaa",
       {chains({"BDE", "ACF"}), chains({"ACF", "ACE", "BDE"})}},
      {Wins::factoring,
       "aiai",
       {chains({"BDF", "ADE", "BCF"}), chains({"ACE", "BCE", "ADF", "ACF"})}},
      {Wins::factoring,
       "iaaa",
       {chains({"ADF", "ACE", "BCF"}), chains({"BDF", "ADF", "ACF"})}},
      {Wins::both,
       "aiia",
       {chains({"ADF", "ACF", "BCF"}), chains({"ACE", "BCE", "ACF", "BDF"})}},
      {Wins::both,
       "aaaa",
       {chains({"BDE", "BDF"}), chains({"BDF", "BCF", "ACF", "ADE"})}}};

  for (std::size_t c = 0; c < cases.size(); ++c) {
    CAPTURE(c);
    const Shape shape{cases[c].spaces};
    std::vector<ResultExpr> input;
    std::vector<std::vector<Priced>> all, plain;
    for (std::size_t r = 0; r < 2; ++r) {
      const std::vector<Chain> &terms = cases[c].results[r];
      const Ways ways = unfactored(shape, terms);
      input.push_back(result_of(shape, r, ways.front()));
      plain.push_back(priced(shape, r, ways));
      all.push_back(priced(shape, r, factorizations(shape, terms, 0)));
    }
    const auto [best, optimum] = cheapest(all[0], all[1]);
    check_values(input, optimum);

    // sharing without factoring, and factoring each result on its own
    const double sharing = cheapest(plain[0], plain[1]).first;
    const double factoring = opt::detail::factorized_cost(
        {all[0].front().result, all[1].front().result}, oracle_options());
    CAPTURE(best, sharing, factoring);
    const auto optimal = [best](double cost) { return cost <= best * 1.001; };
    CHECK(optimal(sharing) == (cases[c].wins == Wins::sharing));
    CHECK(optimal(factoring) == (cases[c].wins == Wins::factoring));

    const std::vector<ResultExpr> output =
        opt::factorize(input, oracle_options(), {.trials = 16, .moves = 400});
    check_values(input, output);
    CHECK(opt::detail::factorized_cost(output, oracle_options()) <=
          best * 1.005);
    check_global(input, best);
  }
}

// Sums in which no single switch of a factorization pays although several
// together do
TEST_CASE("global optimization switches factorizations", "[optimize]") {
  struct Case {
    std::string spaces;
    std::vector<std::string> terms;
  };
  const std::vector<Case> cases{
      // two factors have to take the place of one
      {"iiai", {"ACG", "ADE", "ADF", "ACF"}},
      // a factor of all terms, once another one is taken
      {"iiaa", {"ACE", "ADF", "ACF"}},
      // the value to share exists only after the term that shares it is ordered
      {"iiii", {"ADF", "BDF", "ACE"}}};

  for (const auto &[spaces, names] : cases) {
    CAPTURE(spaces, names);
    const Shape shape{spaces};
    std::vector<Chain> terms;
    for (const std::string &n : names)
      terms.push_back({n.substr(0, 1), n.substr(1, 1), n.substr(2, 1)});
    const Ways ways = unfactored(shape, terms);
    const std::vector<ResultExpr> input{result_of(shape, 0, ways.front())};
    OptimizeOptions options = oracle_options();
    options.reorder = ReorderSum::NoReorder;
    options.global = opt::GlobalOptimizationOptions{};
    options.global->fuse = true;
    options.global->factorize_start = false;
    const std::vector<ResultExpr> output =
        optimize_result(input, options).results;
    check_values(input, output);
    const double reference = opt::detail::factorized_cost(
        opt::factorize(input, oracle_options(), {.recombine = false}),
        oracle_options());
    CHECK(opt::detail::factorized_cost(output, oracle_options()) <=
          reference * 1.001);
  }
}

// Sums that take fewer operations only after a canceling pair of products is
// put in, which recombination finds from the summands as they are given
TEST_CASE("global optimization completes products", "[optimize]") {
  struct Case {
    std::string spaces;
    std::vector<std::string> terms;
  };
  const std::vector<Case> cases{{"iiii", {"ADF", "BCE", "BDE", "ACE"}},
                                {"iaii", {"BDG", "ACE", "ACG", "BCE"}}};

  for (const auto &[spaces, names] : cases) {
    CAPTURE(spaces, names);
    const Shape shape{spaces};
    std::vector<Chain> terms;
    for (const std::string &n : names)
      terms.push_back({n.substr(0, 1), n.substr(1, 1), n.substr(2, 1)});
    const Ways ways = unfactored(shape, terms);
    const std::vector<ResultExpr> input{result_of(shape, 0, ways.front())};
    OptimizeOptions options = oracle_options();
    options.reorder = ReorderSum::NoReorder;
    options.global = opt::GlobalOptimizationOptions{};
    options.global->fuse = true;
    options.global->factorize_start = false;
    const double reference = opt::detail::factorized_cost(
        opt::factorize(input, oracle_options()), oracle_options());
    // whether the summands are reordered depends on how many there may be
    for (const std::optional<std::size_t> limit :
         {std::optional<std::size_t>{}, std::optional<std::size_t>{4},
          std::optional<std::size_t>{0}}) {
      CAPTURE(limit.value_or(999));
      options.global->max_summands_for_costly_moves = limit;
      const std::vector<ResultExpr> output =
          optimize_result(input, options).results;
      check_values(input, output);
      const double cost =
          opt::detail::factorized_cost(output, oracle_options());
      if (limit == std::size_t{0})
        CHECK(cost > reference * 1.001);
      else
        CHECK(cost <= reference * 1.001);
    }
  }
}

// Recombination of the summands as they are given, where an alternative has
// replaced summands of a sum inside one of them
TEST_CASE("global optimization recombines inputs with sums in them",
          "[optimize]") {
  const std::vector<ResultExpr> input{deserialize<ResultExpr>(
      toUtf16(std::string("R{i1;i2} = P{i1;a1} (G{a1;i2} + 2 E{a1;i2}) "
                          "+ P{i1;a1} G{a1;a2} G{a2;i2}")))};
  OptimizeOptions options = oracle_options();
  options.reorder = ReorderSum::NoReorder;
  options.global = opt::GlobalOptimizationOptions{};
  options.global->fuse = true;
  options.global->factorize_start = false;
  check_values(input, optimize_result(input, options).results);
}

// Preferring factors without some of the tensors (see
// OptimizeOptions::is_hamiltonian_tensor) changes the order of the search only
TEST_CASE("factorization prefers factors without Hamiltonian tensors",
          "[optimize]") {
  const std::vector<std::string> names{"ADF", "BCE", "BDE",
                                       "ACE", "ADE", "BCF"};
  const Shape shape{"iaii"};
  std::vector<Chain> terms;
  for (const std::string &n : names)
    terms.push_back({n.substr(0, 1), n.substr(1, 1), n.substr(2, 1)});
  const Ways ways = unfactored(shape, terms);
  const std::vector<ResultExpr> input{result_of(shape, 0, ways.front())};
  OptimizeOptions options = oracle_options();
  options.is_hamiltonian_tensor = [](const Tensor &t) {
    return t.label() == L"A" || t.label() == L"B";
  };
  check_values(input, opt::factorize(input, options));

  options.global = opt::GlobalOptimizationOptions{};
  options.global->fuse = true;
  options.global->factorize_start = false;
  check_values(input, optimize_result(input, options).results);
}
