#include <catch2/catch_test_macros.hpp>

#include "catch2_sequant.hpp"

#include <SeQuant/core/context.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/expressions/complex.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/index_basis_registry.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/optimize/factor_outer.hpp>
#include <SeQuant/core/utility/indices.hpp>

#include <algorithm>
#include <numeric>
#include <set>
#include <span>
#include <string>
#include <vector>

namespace {

using namespace sequant;
using opt::factor_shared_outer;

/// the boundary is exactly four occupied indices without proto-indices
bool four_occupied(std::span<ExprPtr const>, std::span<Index const> boundary) {
  auto const isr = get_default_context().index_basis_registry();
  return boundary.size() == 4 &&
         std::ranges::all_of(boundary, [&](Index const& idx) {
           return !idx.has_proto_indices() &&
                  isr->is_pure_occupied(idx.space());
         });
}

ExprPtr sum_of(std::vector<std::wstring> const& terms) {
  auto result = std::make_shared<Sum>();
  for (auto const& t : terms) result->append(deserialize(t));
  return result;
}

/// canonicalization that depends on neither the spelling nor the labels
auto complete_canonicalization() {
  auto ctx = get_default_context();
  ctx.set(CanonicalizeOptions::default_options().copy_and_set(
      CanonicalizationMethod::Complete));
  return set_scoped_default_context(std::move(ctx));
}

ExprPtr canonical(ExprPtr const& e) {
  auto const scope = complete_canonicalization();
  auto x = e->clone();
  expand(x);
  flatten(x);
  return canonicalize(std::move(x));
}

/// @p x expands to the same canonical expression as @p y
void check_same_value(ExprPtr const& x, ExprPtr const& y) {
  CHECK(canonical(x) == canonical(y));
  auto const scope = complete_canonicalization();
  auto d = x->clone() - y->clone();
  simplify(d);
  CHECK(d->is_zero());
}

std::vector<ExprPtr> summands_of(ExprPtr const& e) {
  if (!e->is<Sum>()) return {e};
  auto const& s = e->as<Sum>().summands();
  return {s.begin(), s.end()};
}

/// the products of @p e with a Sum factor
std::vector<ExprPtr> factored(ExprPtr const& e) {
  std::vector<ExprPtr> result;
  for (auto const& s : summands_of(e))
    if (s->is<Product>() &&
        std::ranges::any_of(s->as<Product>().factors(),
                            [](ExprPtr const& f) { return f->is<Sum>(); }))
      result.push_back(s);
  return result;
}

/// the only Sum factor of @p product
Sum const& sum_factor(ExprPtr const& product) {
  Sum const* result = nullptr;
  for (auto const& f : product->as<Product>().factors())
    if (f->is<Sum>()) {
      REQUIRE(result == nullptr);
      result = &f->as<Sum>();
    }
  REQUIRE(result);
  return *result;
}

/// equal as sets of summands
bool same_summands(ExprPtr const& x, ExprPtr const& y) {
  auto const xs = summands_of(x);
  auto ys = summands_of(y);
  if (xs.size() != ys.size()) return false;
  for (auto const& s : xs) {
    auto it =
        std::ranges::find_if(ys, [&](ExprPtr const& t) { return *s == *t; });
    if (it == ys.end()) return false;
    ys.erase(it);
  }
  return true;
}

Tensor const& tensor_labelled(ExprPtr const& e, std::wstring_view label) {
  if (e->is<Tensor>()) {
    REQUIRE(e->as<Tensor>().label() == label);
    return e->as<Tensor>();
  }
  for (auto const& f : e->as<Product>().factors())
    if (f->is<Tensor>() && f->as<Tensor>().label() == label)
      return f->as<Tensor>();
  FAIL("no tensor with the label");
  throw 0;
}

rational scalar_of(ExprPtr const& e) {
  return e->is<Product>() ? e->as<Product>().scalar().real() : rational{1};
}

}  // namespace

TEST_CASE("factor_shared_outer merges terms with one outer part",
          "[optimize][factor_outer]") {
  // the outer part t{a1,a2;p,q} is antisymmetric in p,q: the third term,
  // spelled over i6,i5, carries a sign relative to the others
  std::vector<std::wstring> const terms{
      L"1/2 t{a1,a2;i3,i4}:A-N-S g{i3,i4;i1,i2}:N-N-N",
      L"1/4 t{a1,a2;i3,i4}:A-N-S g{i3,i4;a3,a4}:N-N-N t{a3,a4;i1,i2}:A-N-S",
      L"1/3 t{a1,a2;i6,i5}:A-N-S h{i5,i6;i1,i2}:N-N-N",
      L"1/5 t{a1;i3} t{a2;i4} g{i3,i4;i1,i2}:N-N-N"};
  auto const in = sum_of(terms);
  auto const out = factor_shared_outer(in, four_occupied);

  REQUIRE(summands_of(out).size() == 2);
  auto const products = factored(out);
  REQUIRE(products.size() == 1);
  REQUIRE(products[0]->as<Product>().size() == 2);
  CHECK(products[0]->as<Product>().scalar() == 1);
  auto const& inner = sum_factor(products[0]);
  REQUIRE(inner.size() == 3);

  // the scalar of each summand, read relative to the order in which the
  // outer part carries the two contracted indices
  auto const& t = tensor_labelled(products[0], L"t");
  std::set<rational> scalars;
  for (auto const& s : inner.summands()) {
    bool const is_h =
        s->is<Tensor>() ? s->as<Tensor>().label() == L"h"
                        : std::ranges::any_of(
                              s->as<Product>().factors(), [](auto const& f) {
                                return f->template as<Tensor>().label() == L"h";
                              });
    auto const& w = tensor_labelled(s, is_h ? L"h" : L"g");
    bool const same = w.bra()[0] == t.ket()[0] && w.bra()[1] == t.ket()[1];
    bool const swapped = w.bra()[0] == t.ket()[1] && w.bra()[1] == t.ket()[0];
    REQUIRE((same || swapped));
    rational c = scalar_of(s) * (same ? 1 : -1);
    // the order of a1,a2 in the outer part
    if (t.bra()[0] != Index(L"a_1")) c = -c;
    // the antisymmetric amplitude of the second term
    if (s->is<Product>() && s->as<Product>().size() == 2) {
      auto const& t2 = tensor_labelled(s, L"t");
      if (t2.bra()[0] != w.ket()[0]) c = -c;
      if (t2.ket()[0] != Index(L"i_1")) c = -c;
    }
    scalars.insert(c);
  }
  CHECK(scalars ==
        std::set<rational>{rational{1, 2}, rational{1, 4}, rational{-1, 3}});

  // the term with another outer part is the original one
  CHECK(std::ranges::any_of(summands_of(out), [&](ExprPtr const& s) {
    return *s == *deserialize(terms[3]);
  }));
  check_same_value(out, in);

  // no dependence on the order of the input
  std::vector<std::size_t> perm(terms.size());
  std::iota(perm.begin(), perm.end(), 0);
  do {
    std::vector<std::wstring> permuted;
    for (auto p : perm) permuted.push_back(terms[p]);
    auto const x = factor_shared_outer(sum_of(permuted), four_occupied);
    CHECK(same_summands(x, out));
    REQUIRE(factored(x).size() == 1);
    CHECK(*factored(x)[0] == *products[0]);
  } while (std::next_permutation(perm.begin(), perm.end()));
}

TEST_CASE("factor_shared_outer does not depend on the names of the dummies",
          "[optimize][factor_outer]") {
  auto const a =
      factor_shared_outer(sum_of({L"t{a1,a2;i3,i4}:N-N-S g{i3,i4;i1,i2}:N-N-S",
                                  L"t{a1,a2;i3,i4}:N-N-S g{i3,i4;a3,a4}:N-N-S "
                                  L"t{a3,a4;i1,i2}:N-N-S"}),
                          four_occupied);
  auto const b =
      factor_shared_outer(sum_of({L"t{a2,a1;i8,i5}:N-N-S g{i5,i8;i1,i2}:N-N-S",
                                  L"g{i3,i9;a7,a4}:N-N-S t{a4,a7;i2,i1}:N-N-S "
                                  L"t{a1,a2;i3,i9}:N-N-S"}),
                          four_occupied);
  REQUIRE(a->is<Product>());
  CHECK(sum_factor(a).size() == 2);
  CHECK(*a == *b);
}

TEST_CASE("factor_shared_outer keeps the indices of a symmetrizer",
          "[optimize][factor_outer]") {
  // the slots of the symmetrizer name the external indices, though each of
  // them occurs twice in a term
  for (std::wstring const S :
       {L"Ŝ{i1,i2;a1,a2}:N-N-S ", L"Â{i1,i2;a1,a2}:A-N-S "}) {
    auto const in = sum_of(
        {S + L"t{a1,a2;i3,i4}:N-N-S g{i3,i4;i1,i2}:N-N-S",
         S + L"t{a1,a2;i7,i5}:N-N-S g{i7,i5;a3,a4}:N-N-S t{a3,a4;i1,i2}:N-N-S",
         S + L"f{a1;a3} t{a3,a2;i1,i2}:N-N-S"});
    auto const out = factor_shared_outer(in, four_occupied);
    REQUIRE(factored(out).size() == 1);
    CHECK(sum_factor(factored(out)[0]).size() == 2);
    REQUIRE(summands_of(out).size() == 2);
    auto const given = deserialize(S);
    for (auto const& s : summands_of(out))
      CHECK(tensor_labelled(s, given->as<Tensor>().label()) ==
            given->as<Tensor>());
    check_same_value(out, in);
  }
}

TEST_CASE("factor_shared_outer settles the names and the sign of the sum",
          "[optimize][factor_outer]") {
  // y is x with a1 and a2 exchanged; the inner parts of the two sums differ in
  // their sign. An antisymmetric tensor in the outer part takes that sign, so
  // that the sum of the inner parts is the same one; without such a tensor
  // the sums differ
  std::wstring const g = L" g{i3,i4;i1,i2}:N-N-N";
  std::wstring const h = L" h{i4,i3;i1,i2}:N-N-N";
  for (std::wstring_view chain :
       {L"t{a5,a6;i3,i4}:A-N-S", L"t{a5;i3} t{a6;i4}"}) {
    auto const t = std::wstring(chain);
    auto const x = L"C{a1;a5} D{a2;a6} " + t, y = L"C{a1;a6} D{a2;a5} " + t;
    auto const in_x = sum_of({x + g, L"-1/3 " + x + h});
    auto const in_y = sum_of({L"-1 " + y + g, L"1/3 " + y + h});
    auto const out_x = factor_shared_outer(in_x, four_occupied);
    auto const out_y = factor_shared_outer(in_y, four_occupied);
    REQUIRE(factored(out_x).size() == 1);
    REQUIRE(factored(out_y).size() == 1);
    if (t.ends_with(L"S")) CHECK(sum_factor(out_x) == sum_factor(out_y));
    check_same_value(out_x, in_x);
    check_same_value(out_y, in_y);
  }
}

TEST_CASE("factor_shared_outer leaves an ambiguous cut alone",
          "[optimize][factor_outer]") {
  // {A} and {B} are both admissible and of the same (maximal) size
  auto const in =
      sum_of({L"A{i3,i4;i1,i2} B{i7,i8;i5,i6} "
              L"T{a1,a2,a3,a4;i3,i4,i7,i8}",
              L"D{i3,i4;i1,i2} B{i7,i8;i5,i6} "
              L"T{a1,a2,a3,a4;i3,i4,i7,i8}"});
  std::set<std::wstring> accepted;
  auto const out = factor_shared_outer(
      in, [&](std::span<ExprPtr const> inner, std::span<Index const> boundary) {
        bool const ok = four_occupied(inner, boundary);
        if (ok && inner.size() == 1)
          accepted.emplace(inner[0]->as<Tensor>().label());
        return ok;
      });
  CHECK(accepted == std::set<std::wstring>{L"A", L"B", L"D"});
  CHECK(*out == *in);
}

TEST_CASE("factor_shared_outer needs an outer part and a second term",
          "[optimize][factor_outer]") {
  // all the external indices of the first two terms are occupied, so the
  // whole term would pass as an inner part
  auto const in = sum_of(
      {L"g{i3,i4;a3,a4} t{a3,a4;i1,i2}", L"h{i3,i4;a3,a4} t{a3,a4;i1,i2}"});
  std::size_t largest = 0;
  auto const out = factor_shared_outer(
      in, [&](std::span<ExprPtr const> inner, std::span<Index const> boundary) {
        largest = std::max(largest, inner.size());
        return four_occupied(inner, boundary);
      });
  CHECK(largest == 1);
  CHECK(*out == *in);

  // one term with a cut, one without
  auto const lone = sum_of(
      {L"1/3 t{a1,a2;i9,i7} g{i9,i7;i1,i2}", L"f{a1;a7} t{a7,a2;i1,i2}"});
  CHECK(*factor_shared_outer(lone, four_occupied) == *lone);
}

TEST_CASE("factor_shared_outer with a predicate that accepts nothing",
          "[optimize][factor_outer]") {
  auto const in = sum_of({L"t{a1,a2;i3,i4} g{i3,i4;i1,i2}",
                          L"t{a1,a2;i3,i4} g{i3,i4;a3,a4} t{a3,a4;i1,i2}"});
  auto const never = [](std::span<ExprPtr const>, std::span<Index const>) {
    return false;
  };
  CHECK(*factor_shared_outer(in, never) == *in);
  // nor is an expression that is not a Sum rewritten
  auto const term = deserialize(L"t{a1,a2;i3,i4} g{i3,i4;i1,i2}");
  CHECK(*factor_shared_outer(term, four_occupied) == *term);
}

TEST_CASE("factor_shared_outer passes other summands through",
          "[optimize][factor_outer]") {
  auto const t = deserialize(L"t{a1,a2;i3,i4}");
  auto const g = deserialize(L"g{i3,i4;i1,i2}");
  auto const h = deserialize(L"h{i3,i4;i1,i2}");
  auto product = [](std::vector<ExprPtr> const& factors) {
    auto p = std::make_shared<Product>();
    for (auto const& f : factors)
      p->append(1, f->clone(), Product::Flatten::No);
    return ExprPtr(p);
  };
  std::vector<ExprPtr> const other{
      deserialize(L"g{a1,a2;i1,i2}"),  // a tensor
      product({t, ex<Sum>(ExprPtrList{g->clone(), h->clone()})}),
      product({t, product({g, ex<Constant>(2)})}),
      product({ex<Variable>(L"x"), t, g}),
      product({ex<RealPart>(deserialize(L"f{i5;a5} t{a5;i5}")), t, g})};
  auto sum = std::make_shared<Sum>();
  for (auto const& x : other) sum->append(x);
  CHECK(*factor_shared_outer(sum, four_occupied) == *sum);

  sum->append(product({t, g}));
  sum->append(product({t, h}));
  auto const out = factor_shared_outer(sum, four_occupied);
  auto const got = summands_of(out);
  REQUIRE(got.size() == other.size() + 1);
  for (auto const& x : other)
    CHECK(std::ranges::any_of(got, [&](ExprPtr const& s) { return *s == *x; }));
  CHECK(factored(out).size() == 2);  // the new product and the given one
}

TEST_CASE("factor_shared_outer merges equal inner parts",
          "[optimize][factor_outer]") {
  std::wstring const tg = L" t{a1,a2;i3,i4} g{i3,i4;i1,i2}";
  std::wstring const tg_renamed = L" t{a1,a2;i8,i5} g{i8,i5;i1,i2}";
  std::wstring const th = L" t{a1,a2;i3,i4} h{i3,i4;i1,i2}";
  SECTION("the scalars add up") {
    auto const in = sum_of({L"1/2" + tg, L"1/4" + tg_renamed, L"1/7" + th});
    auto const out = factor_shared_outer(in, four_occupied);
    REQUIRE(out->is<Product>());
    std::multiset<rational> scalars;
    for (auto const& s : sum_factor(out).summands())
      scalars.insert(scalar_of(s));
    CHECK(scalars == std::multiset<rational>{rational{3, 4}, rational{1, 7}});
    check_same_value(out, in);
  }
  SECTION("a cancellation that leaves one inner part") {
    auto const in = sum_of({L"1/2" + tg, L"-1/2" + tg_renamed, L"1/7" + th});
    auto const out = factor_shared_outer(in, four_occupied);
    CHECK(summands_of(out).size() == 1);
    CHECK(factored(out).empty());
    CHECK(scalar_of(out) == rational{1, 7});
    check_same_value(out, in);
  }
  SECTION("equal terms leave one inner part") {
    auto const in = sum_of({L"1/2" + tg, L"1/4" + tg_renamed});
    auto const out = factor_shared_outer(in, four_occupied);
    CHECK(summands_of(out).size() == 1);
    CHECK(factored(out).empty());
    CHECK(scalar_of(out) == rational{3, 4});
    check_same_value(out, in);
  }
  SECTION("a cancellation that leaves nothing") {
    auto const in = sum_of({L"1/2" + tg, L"-1/2" + tg_renamed});
    CHECK(factor_shared_outer(in, four_occupied)->is_zero());
  }
  SECTION("equal terms over an outer part with a symmetry of its own") {
    // i3 <-> i4 maps the outer part onto itself and one inner part onto the
    // other: the two terms are one
    auto const in = sum_of({L"t{a1,a2;i3,i4}:S-N-S g{i3,i4;i1,i2}:N-N-N",
                            L"t{a1,a2;i3,i4}:S-N-S g{i4,i3;i1,i2}:N-N-N",
                            L"t{a1,a2;i3,i4}:S-N-S h{i4,i3;i1,i2}:N-N-N"});
    auto const out = factor_shared_outer(in, four_occupied);
    REQUIRE(out->is<Product>());
    CHECK(sum_factor(out).size() == 2);
    check_same_value(out, in);
  }
}

TEST_CASE("factor_shared_outer sees a boundary index among proto-indices",
          "[optimize][factor_outer]") {
  // i4 occurs in the inner part only as a proto-index of a3
  std::wstring const outer = L" M{a1,a5;i3,i4} N{i4,a2;a5} ";
  auto const in =
      sum_of({outer + L"K{i3;a3<i3,i4>} L{a3<i3,i4>;i1,i2}",
              L"1/2" + outer + L"D{i3;a3<i3,i4>} L{a3<i3,i4>;i1,i2}"});
  std::vector<std::vector<std::wstring>> boundaries;
  auto const out = factor_shared_outer(
      in, [&](std::span<ExprPtr const> inner, std::span<Index const> boundary) {
        std::set<std::wstring> labels;
        for (auto const& f : inner) labels.emplace(f->as<Tensor>().label());
        if (labels == std::set<std::wstring>{L"K", L"L"}) {
          boundaries.emplace_back();
          for (auto const& idx : boundary)
            boundaries.back().emplace_back(idx.space().base_key());
        }
        return four_occupied(inner, boundary);
      });
  REQUIRE_FALSE(boundaries.empty());
  for (auto const& b : boundaries)
    CHECK(b == std::vector<std::wstring>(4, L"i"));
  REQUIRE(out->is<Product>());
  CHECK(sum_factor(out).size() == 2);
  // the pair of a3 is the pair the outer part carries
  std::set<Index> outer_ket;
  for (auto const& f : out->as<Product>().factors())
    if (f->is<Tensor>() && f->as<Tensor>().label() == L"M")
      for (auto const& idx : f->as<Tensor>().ket()) outer_ket.insert(idx);
  for (auto const& s : sum_factor(out).summands()) {
    auto const& l = tensor_labelled(s, L"L");
    auto const& protos = l.bra()[0].proto_indices();
    CHECK(std::set<Index>(protos.begin(), protos.end()) == outer_ket);
  }
  check_same_value(out, in);
}

TEST_CASE("factor_shared_outer names the summed inner parts",
          "[optimize][factor_outer]") {
  auto const in = sum_of({L"1/2 t{a1,a2;i3,i4}:A-N-S g{i3,i4;i1,i2}:N-N-N",
                          L"-1/3 t{a1,a2;i6,i5}:A-N-S h{i5,i6;i1,i2}:N-N-N",
                          L"t{a1;i3} t{a2;i4} g{i3,i4;i1,i2}:N-N-N",
                          L"1/5 t{a1;i3} t{a2;i4} h{i3,i4;i1,i2}:N-N-N",
                          L"f{a1;a3} t{a3,a2;i1,i2}:A-N-S"});
  auto const plain = factor_shared_outer(in, four_occupied);
  REQUIRE(factored(plain).size() == 2);

  std::vector<ExprPtr> sums, names;
  auto const named = factor_shared_outer(
      in, four_occupied,
      [&](ExprPtr const& sum, std::span<Index const> boundary) {
        REQUIRE(sum->is<Sum>());
        // the indices the sum shares with the rest of the term, in the order
        // of Index
        CHECK(boundary.size() == 4);
        CHECK(std::ranges::is_sorted(boundary));
        auto const free = get_unique_indices(sum);
        std::set<Index> all(free.bra.begin(), free.bra.end());
        all.insert(free.ket.begin(), free.ket.end());
        CHECK(std::ranges::equal(boundary, all));
        sums.push_back(sum->clone());
        std::vector<Index> const b(boundary.begin(), boundary.end());
        names.push_back(ex<Tensor>(L"W" + std::to_wstring(names.size() + 1),
                                   bra{b[0], b[1]}, ket{b[2], b[3]}, aux{}));
        return names.back();
      });
  // once per group; the names stand where the sums stood
  REQUIRE(sums.size() == 2);
  CHECK(factored(named).empty());
  REQUIRE(summands_of(named).size() == summands_of(plain).size());
  auto restored = named->clone();
  std::size_t replaced = 0;
  restored->visit(
      [&](ExprPtr& x) {
        for (std::size_t k = 0; k != names.size(); ++k)
          if (x->is<Tensor>() && *x == *names[k]) {
            x = sums[k]->clone();
            ++replaced;
            return;
          }
      },
      /* atoms_only = */ true);
  CHECK(replaced == 2);
  CHECK(*restored == *plain);
  check_same_value(restored, in);

  // no function: the sums stay
  CHECK(*factor_shared_outer(in, four_occupied, {}) == *plain);
}
