#include "test_eval_ta_fixtures.hpp"

#include <tuple>

using namespace sequant::tests::eval_ta;

// The doublet blocks of the TiledArray backend: a block [lo, hi) of the up
// half of a Kramers-union mode joined with its partner block
// [lo + shift, hi + shift) of the down half (Result::slice_mode_doublet), an
// alias of the value's tiles; the write-back of such a block
// (Result::write_into_slice_doublet); the time reversal of a doublet block;
// the on-disk and lazy forms; the TiledRange1 helpers and the array ops that
// declare doublet axes; an ordered run that batches a space by doublet
// blocks.

namespace {

using Bounds = std::vector<std::size_t>;
using Tiles4 = std::array<std::size_t, 4>;
using sequant::container::svector;
using Z = std::complex<double>;
using batches_t = svector<std::pair<std::size_t, std::size_t>>;

/// the value of a flat test array at the element \p idx: distinct for every
/// element, with an imaginary part for a complex array
template <typename T, typename Idx>
T flat_value(Idx const& idx) {
  double re = 1.0;
  for (auto const c : idx) re = re * 31.0 + static_cast<double>(c) + 1.0;
  if constexpr (TA::detail::is_complex_v<T>)
    return T(re, 0.5 * re + 1.0);
  else
    return T(re);
}

/// an array over \p tr whose tiles are \p tile_of(range); the tiles whose
/// ordinals are in \p zeros are zero (not stored) under a sparse policy; on
/// the process map \p pmap (null: the default map)
template <typename ArrayT, typename TileOf>
ArrayT build_array(TA::World& world, TA::TiledRange const& tr, TileOf tile_of,
                   std::vector<std::size_t> const& zeros = {},
                   std::shared_ptr<TA::Pmap const> const& pmap = {}) {
  using shape_type = typename ArrayT::shape_type;
  ArrayT a;
  if constexpr (shape_type::is_dense()) {
    a = ArrayT(world, tr, pmap);
  } else {
    TA::Tensor<float> norms(tr.tiles_range(), 1.0f);
    for (auto const o : zeros) norms.data()[o] = 0.0f;
    a = ArrayT(world, tr, shape_type(norms, tr), pmap);
  }
  for (auto it = a.begin(); it != a.end(); ++it)
    if (a.is_local(it.index())) *it = world.taskq.add(tile_of, it.make_range());
  world.gop.fence();
  return a;
}

/// a flat array over \p tr of the values flat_value()
template <typename ArrayT>
ArrayT make_flat(TA::World& world, TA::TiledRange const& tr,
                 std::vector<std::size_t> const& zeros = {},
                 std::shared_ptr<TA::Pmap const> const& pmap = {}) {
  using T = typename ArrayT::numeric_type;
  return build_array<ArrayT>(
      world, tr,
      [](TA::Range const& r) {
        typename ArrayT::value_type t(r);
        for (auto const& idx : r) t(idx) = flat_value<T>(idx);
        return t;
      },
      zeros, pmap);
}

/// a nested array over \p tr whose cells all span \p inner
template <typename ArrayT>
ArrayT make_nested(TA::World& world, TA::TiledRange const& tr,
                   TA::Range const& inner,
                   std::vector<std::size_t> const& zeros = {},
                   std::shared_ptr<TA::Pmap const> const& pmap = {}) {
  using T = typename ArrayT::numeric_type;
  return build_array<ArrayT>(
      world, tr,
      [inner](TA::Range const& r) {
        return make_tot_tile<T>(
            r, [&](std::size_t) { return inner; },
            [&](std::size_t o, std::size_t k) {
              return flat_value<T>(r.idx(o)) * 100.0 + static_cast<double>(k);
            });
      },
      zeros, pmap);
}

/// the sum of the squared moduli of the elements of \p a (of its inner
/// cells', for a nested array); collective
template <typename ArrayT>
double sq_norm(ArrayT const& a) {
  double n = 0;
  for (auto it = a.begin(); it != a.end(); ++it) {
    auto const tile = it->get();
    if constexpr (TA::detail::is_tensor_of_tensor_v<
                      typename ArrayT::value_type>) {
      for (std::size_t c = 0; c != tile.range().volume(); ++c) {
        auto const& cell = tile.data()[c];
        for (std::size_t e = 0; e != cell.size(); ++e)
          n += std::norm(cell.data()[e]);
      }
    } else {
      for (std::size_t e = 0; e != tile.size(); ++e)
        n += std::norm(tile.data()[e]);
    }
  }
  a.world().gop.sum(n);
  return n;
}

/// the norm of \p a - \p b, two arrays of one layout; \p annot names their
/// modes (`outer;inner` for a nested array)
template <typename ArrayT>
double diff_norm(ArrayT const& a, ArrayT const& b, std::string const& annot) {
  REQUIRE(a.trange() == b.trange());
  ArrayT d;
  d(annot) = a(annot) - b(annot);
  a.world().gop.fence();
  return std::sqrt(sq_norm(d));
}

/// the norm of the difference of the tile block [alo, ahi) of \p a and the
/// tile block [blo, bhi) of \p b, both rebased to zero
template <typename ArrayT>
double block_diff(ArrayT const& a, Bounds const& alo, Bounds const& ahi,
                  ArrayT const& b, Bounds const& blo, Bounds const& bhi,
                  std::string const& annot) {
  ArrayT d;
  d(annot) = a(annot).block(alo, ahi) - b(annot).block(blo, bhi);
  a.world().gop.fence();
  return std::sqrt(sq_norm(d));
}

/// the tile bounds of every mode of \p tr (all of its tiles)
inline std::pair<Bounds, Bounds> whole_tiles(TA::TiledRange const& tr) {
  Bounds lo(tr.rank(), 0), hi;
  for (std::size_t m = 0; m != tr.rank(); ++m)
    hi.push_back(tr.dim(m).tile_extent());
  return {lo, hi};
}

/// the tiled range of the doublet block of \p tr's mode \p mode over its
/// tiles \p t = {up_lo, up_hi, dn_lo, dn_hi}: the up tiles at their element
/// coordinates, the down tiles following on; every other mode m its tiles
/// [lo[m], hi[m]) at their element coordinates (all of them if \p lo is
/// empty)
inline TA::TiledRange doublet_layout(TA::TiledRange const& tr, std::size_t mode,
                                     Tiles4 const& t, Bounds lo = {},
                                     Bounds hi = {}) {
  if (lo.empty()) std::tie(lo, hi) = whole_tiles(tr);
  std::vector<TA::TiledRange1> dims;
  for (std::size_t m = 0; m != tr.rank(); ++m) {
    auto const& d = tr.dim(m);
    std::vector<std::size_t> b;
    if (m == mode) {
      b.push_back(d.tile(t[0]).first);
      for (auto u = t[0]; u < t[1]; ++u) b.push_back(d.tile(u).second);
      for (auto u = t[2]; u < t[3]; ++u)
        b.push_back(b.back() + (d.tile(u).second - d.tile(u).first));
    } else {
      b.push_back(d.tile(lo[m]).first);
      for (auto u = lo[m]; u < hi[m]; ++u) b.push_back(d.tile(u).second);
    }
    dims.emplace_back(b.begin(), b.end());
  }
  return TA::TiledRange(dims.begin(), dims.end());
}

/// checks that \p got is the doublet block of \p src along \p mode over the
/// tiles \p t (see doublet_layout), the tiles [lo[m], hi[m]) of \p src along
/// every other mode m: its layout, the values of its two halves and its zero
/// tiles
template <typename ArrayT>
void check_doublet(ArrayT const& got, ArrayT const& src, std::size_t mode,
                   Tiles4 const& t, std::string const& annot, Bounds lo = {},
                   Bounds hi = {}) {
  if (lo.empty()) std::tie(lo, hi) = whole_tiles(src.trange());
  REQUIRE(got.trange() == doublet_layout(src.trange(), mode, t, lo, hi));
  auto const nu = t[1] - t[0];
  REQUIRE(t[3] - t[2] == nu);
  auto const [glo, ghi] = whole_tiles(got.trange());
  for (std::size_t half = 0; half != 2; ++half) {
    auto gl = glo, gh = ghi, sl = lo, sh = hi;
    gl[mode] = half * nu;
    gh[mode] = (half + 1) * nu;
    sl[mode] = t[2 * half];
    sh[mode] = t[2 * half + 1];
    CHECK(block_diff(got, gl, gh, src, sl, sh, annot) == 0.0);
  }
  // the zero tiles are the source's (the shape is replicated)
  auto const& tiles = got.trange().tiles_range();
  for (std::size_t ord = 0; ord != tiles.volume(); ++ord) {
    auto idx = tiles.idx(ord);
    for (std::size_t m = 0; m != idx.size(); ++m) {
      auto const x = static_cast<std::size_t>(idx[m]);
      idx[m] = m != mode ? lo[m] + x : x < nu ? t[0] + x : t[2] + (x - nu);
    }
    CHECK(got.is_zero(ord) == src.is_zero(idx));
  }
}

/// The tiles a consuming TiledArray expression receives from the result
/// \p r (what its with_expr() hands over, evaluated by TiledArray's engine in
/// \p r's stored mode order): its tiled range and the (ordinal, tile) pairs
/// of this rank's nonzero tiles
template <typename ResultT>
auto consumer_tiles(ResultT const& r, std::string const& annot) {
  return r.with_expr(annot, [&](auto&& expr) {
    using Expr = std::decay_t<decltype(expr)>;
    typename TA::expressions::ExprTrait<Expr>::engine_type engine(expr);
    engine.init(TA::get_default_world(), {},
                TA::expressions::BipartiteIndexList(expr.annotation()));
    auto dist_eval = engine.make_dist_eval();
    dist_eval.eval();
    using Tile = typename decltype(dist_eval)::eval_type;
    std::vector<std::pair<std::size_t, Tile>> tiles;
    for (auto ord : *dist_eval.pmap())
      if (!dist_eval.is_zero(ord))
        tiles.emplace_back(ord, static_cast<Tile>(dist_eval.get(ord).get()));
    dist_eval.wait();
    return std::make_pair(dist_eval.trange(), std::move(tiles));
  });
}

/// whether there are tiles in \p tiles (of consumer_tiles, over \p tr) and
/// every one IS the tile of \p src at the tile index \p source(its tile
/// index): the same buffer, on the same rank. Collective.
template <typename ArrayT, typename Tiles, typename Source>
bool shares_tiles(ArrayT const& src, TA::TiledRange const& tr,
                  Tiles const& tiles, Source source) {
  std::array<std::size_t, 2> n{0, 0};  // {tiles, copies}
  for (auto const& [ord, tile] : tiles) {
    ++n[0];
    auto const idx = source(tr.tiles_range().idx(ord));
    if (!src.is_local(idx) ||
        static_cast<void const*>(tile.data()) !=
            static_cast<void const*>(src.find_local(idx).get().data()))
      ++n[1];
  }
  src.world().gop.sum(n.data(), n.size());
  return n[0] > 0 && n[1] == 0;
}

auto annot2(std::string pre, std::string post) {
  return std::array<std::any, 2>{std::move(pre), std::move(post)};
}

auto annot3(std::string l, std::string r, std::string c) {
  return std::array<std::any, 3>{std::move(l), std::move(r), std::move(c)};
}

// The arrays of the tests: A(p,q,r), p a union mode of 10 elements tiled
// {2, 3 | 2, 3} (shift 5), q an ordinary mode {3, 3}, r a union mode of 8
// elements tiled {2, 2 | 2, 2} (shift 4); 4 x 2 x 4 tiles.
inline TA::TiledRange const tr_pqr{
    {0, 2, 5, 7, 10}, {0, 3, 6}, {0, 2, 4, 6, 8}};
// the zero tiles of the sparse arrays: ordinals of (p, q, r) tiles
// (0,0,1), (2,1,3), (1,0,2)
inline std::vector<std::size_t> const zero_tiles{1, 23, 10};

}  // namespace

TEMPLATE_TEST_CASE("ta_doublet_slice_flat", "[eval][ta][doublet]",
                   TA::TSpArrayD, TA::TArrayD) {
  using ArrayT = TestType;
  using ResultT = sequant::ResultTensorTA<ArrayT>;
  using sequant::eval_result;
  using sequant::ResultPtr;
  auto& world = TA::get_default_world();
  std::string const ann = "p,q,r";
  ArrayT const A = make_flat<ArrayT>(world, tr_pqr, zero_tiles);
  ResultPtr const rA = eval_result<ResultT>(A);

  SECTION("the doublet slice is the two plain slices joined") {
    // along p: [0, 2) + [5, 7), [2, 5) + [7, 10), [0, 5) + [5, 10)
    for (auto const& [lo, hi, t] : {std::tuple{0, 2, Tiles4{0, 1, 2, 3}},
                                    std::tuple{2, 5, Tiles4{1, 2, 3, 4}},
                                    std::tuple{0, 5, Tiles4{0, 2, 2, 4}}}) {
      auto const s = rA->slice_mode_doublet(0, lo, hi, 5);
      REQUIRE(s->is_buffer_alias());
      // the layout it reports, without materializing: the mode starts at
      // the up block's first element and is twice as long
      auto const layout = s->template as<ResultT>().logical_trange();
      CHECK(layout.dim(0).elements_range().first == lo);
      CHECK(layout.dim(0).extent() == static_cast<std::size_t>(2 * (hi - lo)));
      CHECK(layout == doublet_layout(A.trange(), 0, t));
      REQUIRE(s->is_buffer_alias());
      check_doublet(s->template get<ArrayT>(), A, 0, t, ann);
    }
    // along r, a union mode of uniform tiles
    auto const s = rA->slice_mode_doublet(2, 2, 4, 4);
    check_doublet(s->template get<ArrayT>(), A, 2, Tiles4{1, 2, 3, 4}, ann);
    // within a block the value already is along the mode
    auto const sb = rA->slice_mode(0, 0, 7)->slice_mode_doublet(0, 0, 2, 5);
    REQUIRE(sb->is_buffer_alias());
    check_doublet(sb->template get<ArrayT>(), A, 0, Tiles4{0, 1, 2, 3}, ann);
    // A is untouched
    CHECK(A.trange() == tr_pqr);
  }

  SECTION("a doublet slice copies no tile") {
    sequant::reset_ta_copy_counts(world);
    auto const s = rA->slice_mode_doublet(0, 2, 5, 5);
    // the tiles a consumer reads are A's own
    auto const [tr, tiles] = consumer_tiles(s->template as<ResultT>(), ann);
    CHECK(shares_tiles(A, tr, tiles, [](auto idx) {
      idx[0] = idx[0] == 0 ? 1 : 3;
      return idx;
    }));
    // so does a product that takes it, and a further view of it
    auto const p =
        s->permute(annot2(ann, "q,p,r"))
            ->prod(*rA->slice_mode_doublet(0, 2, 5, 5),
                   annot3("q,p,r", "p,q,r", "q,r"), sequant::DeNest::False);
    (void)p->template get<ArrayT>();
    CHECK(sequant::ta_copy_counts(world).total_count() == 0);
    CHECK(s->is_buffer_alias());
    // and a slice the trace prices like a plain slice: no bytes of its own
    // while A is held
    CHECK(s->measured_size_in_bytes() == 0);
  }

  SECTION("the write-back of the doublet blocks of a partition") {
    for (auto const& [mode, shift, target] :
         {std::tuple{std::size_t{0}, std::size_t{5}, std::size_t{4}},
          std::tuple{std::size_t{2}, std::size_t{4}, std::size_t{4}},
          std::tuple{std::size_t{2}, std::size_t{4}, std::size_t{1}}}) {
      auto const batches =
          sequant::doublet_batches_of_trange1(A.trange().dim(mode), target);
      REQUIRE(batches.size() > 1);
      ResultPtr const dest = eval_result<ResultT>(
          sequant::detail::make_zero_array<ArrayT>(world, A.trange()));
      for (auto const& [lo, hi] : batches)
        dest->write_into_slice_doublet(
            *rA->slice_mode_doublet(mode, lo, hi, shift), mode, lo, hi, shift);
      CHECK(diff_norm(dest->template get<ArrayT>(), A, ann) == 0.0);
      // the zero tiles are A's
      if constexpr (!ArrayT::shape_type::is_dense())
        for (auto const o : zero_tiles)
          CHECK(dest->template get<ArrayT>().is_zero(o));
    }
  }

  SECTION("a block that is a pending view is written as the value it is") {
    // B(q,p,r) stored, read relabeled as (p,q,r) and scaled by -1
    ArrayT B;
    B("q,p,r") = A("p,q,r");
    world.gop.fence();
    auto const v = eval_result<ResultT>(B)
                       ->permute(annot2("q,p,r", "p,q,r"))
                       ->mult_by_phase(-1);
    REQUIRE(v->is_buffer_alias());
    // the destination is itself a pending view: it is materialized, its
    // parent untouched
    auto const zero = sequant::detail::make_zero_array<ArrayT>(world, tr_pqr);
    ResultPtr const dest =
        eval_result<ResultT>(zero)->permute(annot2(ann, ann));
    REQUIRE(dest->is_buffer_alias());
    for (auto const& [lo, hi] :
         sequant::doublet_batches_of_trange1(tr_pqr.dim(0), 4))
      dest->write_into_slice_doublet(*v->slice_mode_doublet(0, lo, hi, 5), 0,
                                     lo, hi, 5);
    ArrayT minusA;
    minusA(ann) = -1.0 * A(ann);
    world.gop.fence();
    CHECK(diff_norm(dest->template get<ArrayT>(), minusA, ann) == 0.0);
    CHECK(sq_norm(zero) == 0.0);
    CHECK(v->is_buffer_alias());
  }

  SECTION("misaligned, overlapping, out-of-range and incongruent requests") {
    using Catch::Matchers::ContainsSubstring;
    // a bound not on a tile boundary: [1, 2), [0, 3), the partner [4, 6)
    CHECK_THROWS_AS(rA->slice_mode_doublet(0, 1, 2, 5), sequant::Exception);
    CHECK_THROWS_WITH(
        rA->slice_mode_doublet(0, 1, 2, 5),
        ContainsSubstring("mode 0") && ContainsSubstring("[1, 2)"));
    CHECK_THROWS_AS(rA->slice_mode_doublet(0, 0, 3, 5), sequant::Exception);
    CHECK_THROWS_AS(rA->slice_mode_doublet(0, 0, 2, 4), sequant::Exception);
    // the two blocks overlap
    CHECK_THROWS_AS(rA->slice_mode_doublet(0, 0, 5, 2), sequant::Exception);
    // the partner block runs past the mode
    CHECK_THROWS_WITH(
        rA->slice_mode_doublet(0, 2, 5, 7),
        ContainsSubstring("mode 0") && ContainsSubstring("[9, 12)"));
    // empty
    CHECK_THROWS_AS(rA->slice_mode_doublet(0, 2, 2, 5), sequant::Exception);
    // no such mode
    CHECK_THROWS_AS(rA->slice_mode_doublet(3, 0, 2, 5), sequant::Exception);
    // the partner lies outside the block the value already is along the mode
    CHECK_THROWS_AS(rA->slice_mode(0, 0, 5)->slice_mode_doublet(0, 0, 2, 5),
                    sequant::Exception);
    // the halves are tiled differently: {2, 3} and {3, 2}
    ArrayT const C =
        make_flat<ArrayT>(world, TA::TiledRange{{0, 2, 5, 8, 10}, {0, 3}});
    auto const rC = eval_result<ResultT>(C);
    CHECK_THROWS_WITH(rC->slice_mode_doublet(0, 0, 5, 5),
                      ContainsSubstring("mode 0") &&
                          ContainsSubstring("[0, 5)") &&
                          ContainsSubstring("congruent"));
    // a write-back of a block of another layout, or misaligned
    ResultPtr const dest = eval_result<ResultT>(
        sequant::detail::make_zero_array<ArrayT>(world, A.trange()));
    CHECK_THROWS_AS(
        dest->write_into_slice_doublet(*rA->slice_mode(0, 0, 2), 0, 0, 2, 5),
        sequant::Exception);
    CHECK_THROWS_AS(dest->write_into_slice_doublet(
                        *rA->slice_mode_doublet(0, 0, 2, 5), 0, 2, 5, 5),
                    sequant::Exception);
    CHECK_THROWS_AS(dest->write_into_slice_doublet(
                        *rA->slice_mode_doublet(0, 0, 2, 5), 0, 1, 2, 5),
                    sequant::Exception);
  }
}

TEMPLATE_TEST_CASE("ta_doublet_slice_nested", "[eval][ta][doublet]",
                   (TA::DistArray<tot_tile_t<double>, TA::SparsePolicy>),
                   (TA::DistArray<tot_tile_t<double>, TA::DensePolicy>)) {
  using ArrayT = TestType;
  using ResultT = sequant::ResultTensorOfTensorTA<ArrayT>;
  using sequant::eval_result;
  using sequant::ResultPtr;
  auto& world = TA::get_default_world();
  std::string const ann = "p,q,r;x,y";
  TA::Range const inner(std::array<std::size_t, 2>{4, 3});
  ArrayT const A = make_nested<ArrayT>(world, tr_pqr, inner, zero_tiles);
  ResultPtr const rA = eval_result<ResultT>(A);

  SECTION("the doublet slice is the two plain slices joined") {
    for (auto const& [lo, hi, t] : {std::tuple{0, 2, Tiles4{0, 1, 2, 3}},
                                    std::tuple{2, 5, Tiles4{1, 2, 3, 4}}}) {
      auto const s = rA->slice_mode_doublet(0, lo, hi, 5);
      REQUIRE(s->is_buffer_alias());
      CHECK(s->template as<ResultT>().logical_trange() ==
            doublet_layout(A.trange(), 0, t));
      check_doublet(s->template get<ArrayT>(), A, 0, t, ann);
    }
    // a doublet slice copies no tile
    auto const s = rA->slice_mode_doublet(2, 0, 2, 4);
    auto const [tr, tiles] = consumer_tiles(s->template as<ResultT>(), ann);
    CHECK(shares_tiles(A, tr, tiles, [](auto idx) {
      idx[2] = idx[2] == 0 ? 0 : 2;
      return idx;
    }));
  }

  SECTION("the write-back of the doublet blocks of a partition") {
    auto const zero = [&] {
      auto r = eval_result<ResultT>(
          sequant::detail::make_zero_array<ArrayT>(world, A.trange()));
      r->template as<ResultT>().note_inner_rank(0);
      return r;
    };
    for (auto const& [mode, shift] :
         {std::pair{std::size_t{0}, std::size_t{5}},
          std::pair{std::size_t{2}, std::size_t{4}}}) {
      ResultPtr const dest = zero();
      for (auto const& [lo, hi] :
           sequant::doublet_batches_of_trange1(A.trange().dim(mode), 4))
        dest->write_into_slice_doublet(
            *rA->slice_mode_doublet(mode, lo, hi, shift), mode, lo, hi, shift);
      CHECK(diff_norm(dest->template get<ArrayT>(), A, ann) == 0.0);
    }
    // a block that is a relabeled (outer and inner), scaled view
    ArrayT B;
    B("q,p,r;y,x") = A("p,q,r;x,y");
    world.gop.fence();
    auto const v = eval_result<ResultT>(B)
                       ->permute(annot2("q,p,r;y,x", "p,q,r;x,y"))
                       ->mult_by_phase(-1);
    ResultPtr const dest = zero();
    for (auto const& [lo, hi] :
         sequant::doublet_batches_of_trange1(tr_pqr.dim(0), 4))
      dest->write_into_slice_doublet(*v->slice_mode_doublet(0, lo, hi, 5), 0,
                                     lo, hi, 5);
    ArrayT minusA;
    minusA(ann) = -1.0 * A(ann);
    world.gop.fence();
    CHECK(diff_norm(dest->template get<ArrayT>(), minusA, ann) == 0.0);
  }

  SECTION("incongruent requests") {
    CHECK_THROWS_AS(rA->slice_mode_doublet(0, 1, 2, 5), sequant::Exception);
    CHECK_THROWS_AS(rA->slice_mode_doublet(2, 0, 6, 4), sequant::Exception);
  }
}

// The doublet slice of a pending view is the same slice of the value the
// view stands for: a relabeling, a conjugation, a factor, a block along
// another mode, the half-signs of a time reversal; nothing is copied until
// the value is asked for.
TEST_CASE("ta_doublet_slice_of_views", "[eval][ta][doublet]") {
  using ArrayT = TA::TSpArrayZ;
  using ResultT = sequant::ResultTensorTA<ArrayT>;
  using sequant::eval_result;
  using sequant::ResultPtr;
  auto& world = TA::get_default_world();
  ArrayT const A = make_flat<ArrayT>(world, tr_pqr, zero_tiles);
  ResultPtr const rA = eval_result<ResultT>(A);
  // the same chain of slices of a view and of the value it stands for, held
  auto const same = [&](ResultPtr const& view, auto const& chain,
                        std::string const& ann) {
    REQUIRE(view->is_buffer_alias());
    auto const held = view->clone();
    REQUIRE_FALSE(held->is_buffer_alias());
    sequant::reset_ta_copy_counts(world);
    auto const got = chain(view);
    CHECK(sequant::ta_copy_counts(world).total_count() == 0);
    CHECK(got->is_buffer_alias());
    auto const& g = got->template get<ArrayT>();
    auto const ref = chain(held);
    auto const& h = ref->template get<ArrayT>();
    CHECK(diff_norm(g, h, ann) < 1e-12);
    CHECK(sq_norm(g) > 0);
  };

  // relabeled (p,q,r) -> (r,p,q), conjugated, scaled by -1
  auto const v =
      rA->apply_transform(sequant::CanonTransform{.phase = -1, .conj = true},
                          annot2("p,q,r", "r,p,q"));
  std::string const ann = "r,p,q";

  SECTION("a relabeled, conjugated, scaled view") {
    same(
        v, [](ResultPtr const& x) { return x->slice_mode_doublet(1, 2, 5, 5); },
        ann);
    same(
        v, [](ResultPtr const& x) { return x->slice_mode_doublet(0, 0, 4, 4); },
        ann);
  }

  SECTION("the write-back of a relabeled, conjugated, scaled view") {
    auto const held = v->clone();
    auto const& value = held->get<ArrayT>();
    ResultPtr const dest = eval_result<ResultT>(
        sequant::detail::make_zero_array<ArrayT>(world, value.trange()));
    for (auto const& [lo, hi] :
         sequant::doublet_batches_of_trange1(tr_pqr.dim(0), 4))
      dest->write_into_slice_doublet(*v->slice_mode_doublet(1, lo, hi, 5), 1,
                                     lo, hi, 5);
    CHECK(diff_norm(dest->get<ArrayT>(), value, ann) == 0.0);
    CHECK(v->is_buffer_alias());
  }

  SECTION("with a block on another mode") {
    // a plain slice of q, then a doublet slice of p
    same(
        v,
        [](ResultPtr const& x) {
          return x->slice_mode(2, 3, 6)->slice_mode_doublet(1, 0, 2, 5);
        },
        ann);
    // a doublet slice of p, then a plain slice of q
    same(
        v,
        [](ResultPtr const& x) {
          return x->slice_mode_doublet(1, 0, 2, 5)->slice_mode(2, 0, 3);
        },
        ann);
    // two union modes doublet-sliced one after the other
    same(
        v,
        [](ResultPtr const& x) {
          return x->slice_mode_doublet(1, 2, 5, 5)
              ->slice_mode_doublet(0, 2, 4, 4);
        },
        ann);
    same(
        v,
        [](ResultPtr const& x) {
          return x->slice_mode(2, 3, 6)
              ->slice_mode_doublet(0, 0, 2, 4)
              ->slice_mode_doublet(1, 2, 5, 5);
        },
        ann);
  }

  SECTION("with half-signs on the sliced mode and on another mode") {
    // the sign on the down half of p and of r, as a time reversal leaves
    // them on its view
    ResultT::view_type signed_view{.signed_halves = {0, 2}};
    ResultPtr const s = eval_result<ResultT>(A, signed_view);
    for (auto const& [lo, hi] : {std::pair{0, 2}, std::pair{2, 5}}) {
      same(
          s,
          [lo, hi](ResultPtr const& x) {
            return x->slice_mode_doublet(0, lo, hi, 5);
          },
          "p,q,r");
      same(
          s,
          [lo, hi](ResultPtr const& x) {
            return x->slice_mode_doublet(0, lo, hi, 5)
                ->slice_mode_doublet(2, 2, 4, 4);
          },
          "p,q,r");
    }
    // the signs, relabeled and conjugated
    auto const sv = s->apply_transform(sequant::CanonTransform{.conj = true},
                                       annot2("p,q,r", "q,r,p"));
    same(
        sv,
        [](ResultPtr const& x) {
          return x->slice_mode(0, 0, 3)->slice_mode_doublet(2, 0, 2, 5);
        },
        "q,r,p");
  }
}

// The time reversal of a doublet slice (the ordered executor slices first and
// transforms second): the halves of the joined mode are Kramers partners, so
// the image of a doublet slice is the doublet slice of the image of the whole
// value. And the other order: a value that carries a time reversal pending is
// doublet-sliced.
TEST_CASE("ta_doublet_time_reversal", "[eval][ta][doublet]") {
  using sequant::eval_result;
  using sequant::HalfExchange;
  using sequant::ResultPtr;
  using HX = svector<HalfExchange>;
  auto& world = TA::get_default_world();

  SECTION("flat") {
    using ArrayT = TA::TSpArrayZ;
    using ResultT = sequant::ResultTensorTA<ArrayT>;
    std::string const ann = "p,q,r";
    ArrayT const W = make_flat<ArrayT>(world, tr_pqr, zero_tiles);
    ResultPtr const rW = eval_result<ResultT>(W);
    auto const image = [](ResultPtr const& x, HX const& outer) -> ResultPtr {
      return x->as<ResultT>().time_reversed(outer, swap_halves);
    };

    // the test's alias function: the image of the whole value is the
    // conjugate with the halves of p exchanged, the down half signed
    {
      auto const rI = image(
          rW, HX{HalfExchange::Signed, HalfExchange::None, HalfExchange::None});
      auto const& I = rI->get<ArrayT>();
      ArrayT d;
      d(ann) = I(ann).block(Bounds{0, 0, 0}, Bounds{2, 2, 4}) -
               W(ann).block(Bounds{2, 0, 0}, Bounds{4, 2, 4}).conj();
      world.gop.fence();
      CHECK(std::sqrt(sq_norm(d)) < 1e-12);
      CHECK(sq_norm(I) > 0);
      ArrayT e;
      e(ann) = I(ann).block(Bounds{2, 0, 0}, Bounds{4, 2, 4}) +
               W(ann).block(Bounds{0, 0, 0}, Bounds{2, 2, 4}).conj();
      world.gop.fence();
      CHECK(std::sqrt(sq_norm(e)) < 1e-12);
    }

    HX const exch{HalfExchange::Signed, HalfExchange::None,
                  HalfExchange::Unsigned};
    auto const img = image(rW, exch);
    auto const check_same = [&](ResultPtr const& x, ResultPtr const& y,
                                std::string const& a) {
      auto const& gx = x->get<ArrayT>();
      auto const& gy = y->get<ArrayT>();
      CHECK(diff_norm(gx, gy, a) < 1e-12);
      CHECK(sq_norm(gx) > 0);
    };

    // the image of a doublet slice is the doublet slice of the image
    for (auto const& [lo, hi] : {std::pair{0, 2}, std::pair{2, 5}}) {
      check_same(image(rW->slice_mode_doublet(0, lo, hi, 5), exch),
                 img->slice_mode_doublet(0, lo, hi, 5), ann);
      check_same(
          image(rW->slice_mode_doublet(0, lo, hi, 5)
                    ->slice_mode_doublet(2, 2, 4, 4),
                exch),
          img->slice_mode_doublet(0, lo, hi, 5)->slice_mode_doublet(2, 2, 4, 4),
          ann);
      // with a block on the mode no exchange touches
      check_same(
          image(rW->slice_mode(1, 0, 3)->slice_mode_doublet(0, lo, hi, 5),
                exch),
          img->slice_mode(1, 0, 3)->slice_mode_doublet(0, lo, hi, 5), ann);
    }
    // relabeled first: (p,q,r) -> (r,p,q), the exchanges follow the labels
    {
      auto const rel = rW->permute(annot2("p,q,r", "r,p,q"));
      HX const rexch{HalfExchange::Unsigned, HalfExchange::Signed,
                     HalfExchange::None};
      check_same(image(rel->slice_mode_doublet(1, 2, 5, 5), rexch),
                 image(rel, rexch)->slice_mode_doublet(1, 2, 5, 5), "r,p,q");
    }

    // the other order: a stored image read back (its half-signs on p and r
    // and its conjugation pending) is doublet-sliced, and imaged again
    HX const signed_pr{HalfExchange::Signed, HalfExchange::None,
                       HalfExchange::Signed};
    auto const img2 = image(rW, signed_pr);
    REQUIRE(img2->as<ResultT>().view().signed_halves.size() == 2);
    auto const held = img2->clone();
    HX const p_only{HalfExchange::Signed, HalfExchange::None,
                    HalfExchange::None};
    for (auto const& [lo, hi] : {std::pair{0, 2}, std::pair{2, 5}}) {
      check_same(img2->slice_mode_doublet(0, lo, hi, 5),
                 held->slice_mode_doublet(0, lo, hi, 5), ann);
      check_same(image(img2->slice_mode_doublet(0, lo, hi, 5), exch),
                 image(held->slice_mode_doublet(0, lo, hi, 5), exch), ann);
      check_same(image(img2->slice_mode_doublet(0, lo, hi, 5), p_only),
                 image(held->slice_mode_doublet(0, lo, hi, 5), p_only), ann);
      // only p exchanged, while r carries a half-sign and is a block of one
      // of its halves: the sign on r stays where it was
      for (auto const& [rlo, rhi] : {std::pair{0, 4}, std::pair{4, 8}})
        check_same(
            image(
                img2->slice_mode(2, rlo, rhi)->slice_mode_doublet(0, lo, hi, 5),
                p_only),
            image(
                held->slice_mode(2, rlo, rhi)->slice_mode_doublet(0, lo, hi, 5),
                p_only),
            ann);
    }
  }

  SECTION("nested") {
    using ArrayT = TA::DistArray<tot_tile_t<Z>, TA::SparsePolicy>;
    using ResultT = sequant::ResultTensorOfTensorTA<ArrayT>;
    std::string const ann = "p,q,r;x,y";
    // the inner mode x is a union mode too: [up | down] in every cell
    TA::Range const inner(std::array<std::size_t, 2>{4, 3});
    ArrayT const W = make_nested<ArrayT>(world, tr_pqr, inner, zero_tiles);
    ResultPtr const rW = eval_result<ResultT>(W);
    auto const image = [](ResultPtr const& x, HX const& outer,
                          HX const& in) -> ResultPtr {
      return x->as<ResultT>().time_reversed(outer, in, swap_halves);
    };
    HX const exch{HalfExchange::Signed, HalfExchange::None,
                  HalfExchange::Unsigned};
    HX const iexch{HalfExchange::Signed, HalfExchange::None};
    auto const img = image(rW, exch, iexch);
    auto const held = img->clone();
    auto const check_same = [&](ResultPtr const& x, ResultPtr const& y) {
      auto const& gx = x->get<ArrayT>();
      auto const& gy = y->get<ArrayT>();
      CHECK(diff_norm(gx, gy, ann) < 1e-12);
      CHECK(sq_norm(gx) > 0);
    };
    for (auto const& [lo, hi] : {std::pair{0, 2}, std::pair{2, 5}}) {
      check_same(image(rW->slice_mode_doublet(0, lo, hi, 5), exch, iexch),
                 img->slice_mode_doublet(0, lo, hi, 5));
      check_same(image(rW->slice_mode_doublet(0, lo, hi, 5)
                           ->slice_mode_doublet(2, 0, 2, 4),
                       exch, iexch),
                 img->slice_mode_doublet(0, lo, hi, 5)
                     ->slice_mode_doublet(2, 0, 2, 4));
      check_same(img->slice_mode_doublet(0, lo, hi, 5),
                 held->slice_mode_doublet(0, lo, hi, 5));
      check_same(image(img->slice_mode_doublet(0, lo, hi, 5), exch, iexch),
                 image(held->slice_mode_doublet(0, lo, hi, 5), exch, iexch));
    }
  }
}

// The on-disk and the lazy form: a doublet slice reads the two blocks and
// joins them; a value assembled on disk by doublet writes reads back whole.
TEST_CASE("ta_doublet_on_disk_and_lazy", "[eval][ta][doublet][disk]") {
  using sequant::eval_result;
  using sequant::ResultPtr;
  auto& world = TA::get_default_world();
  auto const disk_reads = [&world] {
    world.gop.fence();
    std::size_t n = TA::disk_io_stats().tiles_read;
    world.gop.sum(n);
    return n;
  };

  SECTION("flat") {
    using ArrayT = TA::TSpArrayD;
    using ResultT = sequant::ResultTensorTA<ArrayT>;
    using OnDisk = sequant::ResultOnDiskTA<ResultT, ArrayT>;
    std::string const ann = "p,q,r";
    ArrayT const A = make_flat<ArrayT>(world, tr_pqr, zero_tiles);
    ResultPtr const rA = eval_result<ResultT>(A);
    ResultPtr const d = rA->on_disk();
    REQUIRE(d);
    REQUIRE(d->is_on_disk());
    for (auto const& [lo, hi, t] : {std::tuple{0, 2, Tiles4{0, 1, 2, 3}},
                                    std::tuple{2, 5, Tiles4{1, 2, 3, 4}}}) {
      TA::reset_disk_io_stats();
      world.gop.fence();
      auto const s = d->slice_mode_doublet(0, lo, hi, 5);
      CHECK_FALSE(s->is_on_disk());
      check_doublet(s->get<ArrayT>(), A, 0, t, ann);
      // only the tiles of the two blocks are read: 2 x 4 per tile of p,
      // less A's zero tiles among them
      std::size_t n = 0;
      for (std::size_t o = 0; o != tr_pqr.tiles_range().volume(); ++o) {
        auto const ip = tr_pqr.tiles_range().idx(o)[0];
        if (!A.is_zero(o) &&
            ((ip >= t[0] && ip < t[1]) || (ip >= t[2] && ip < t[3])))
          ++n;
      }
      CHECK(disk_reads() == n);
    }
    // the never-written value slices the zero value
    auto const zs = OnDisk::zero(world, tr_pqr)->slice_mode_doublet(0, 2, 5, 5);
    CHECK(zs->as<ResultT>().logical_trange() ==
          doublet_layout(tr_pqr, 0, Tiles4{1, 2, 3, 4}));
    CHECK(sq_norm(zs->get<ArrayT>()) == 0.0);
    // misaligned requests throw
    CHECK_THROWS_AS(d->slice_mode_doublet(0, 1, 2, 5), sequant::Exception);

    // assembled on disk by doublet writes, from views and from held blocks
    for (auto const& [mode, shift] :
         {std::pair{std::size_t{0}, std::size_t{5}},
          std::pair{std::size_t{2}, std::size_t{4}}}) {
      ResultPtr const dest = OnDisk::zero(world, tr_pqr);
      REQUIRE(dest);
      for (auto const& [lo, hi] :
           sequant::doublet_batches_of_trange1(tr_pqr.dim(mode), 4)) {
        auto const b = rA->slice_mode_doublet(mode, lo, hi, shift);
        dest->write_into_slice_doublet(mode == 0 ? *b : *b->clone(), mode, lo,
                                       hi, shift);
      }
      CHECK(dest->is_on_disk());
      CHECK(diff_norm(dest->in_memory()->get<ArrayT>(), A, ann) == 0.0);
    }
    // a block of another layout is refused
    ResultPtr const dest = OnDisk::zero(world, tr_pqr);
    CHECK_THROWS_AS(
        dest->write_into_slice_doublet(*rA->slice_mode(0, 0, 2), 0, 0, 2, 5),
        sequant::Exception);
  }

  SECTION("nested") {
    using ArrayT = TA::DistArray<tot_tile_t<double>, TA::SparsePolicy>;
    using ResultT = sequant::ResultTensorOfTensorTA<ArrayT>;
    using OnDisk = sequant::ResultOnDiskTA<ResultT, ArrayT>;
    std::string const ann = "p,q,r;x,y";
    TA::Range const inner(std::array<std::size_t, 2>{2, 3});
    ArrayT const A = make_nested<ArrayT>(world, tr_pqr, inner, zero_tiles);
    ResultPtr const rA = eval_result<ResultT>(A);
    ResultPtr const d = rA->on_disk();
    REQUIRE(d);
    auto const s = d->slice_mode_doublet(2, 2, 4, 4);
    check_doublet(s->get<ArrayT>(), A, 2, Tiles4{1, 2, 3, 4}, ann);
    ResultPtr const dest = OnDisk::zero(world, tr_pqr);
    for (auto const& [lo, hi] :
         sequant::doublet_batches_of_trange1(tr_pqr.dim(0), 4))
      dest->write_into_slice_doublet(*rA->slice_mode_doublet(0, lo, hi, 5), 0,
                                     lo, hi, 5);
    CHECK(diff_norm(dest->in_memory()->get<ArrayT>(), A, ann) == 0.0);
  }

  SECTION("lazy") {
    // a lazy array: TiledArray's disk tiles evaluate when read
    using ArrayT = TA::TSpArrayZ;
    using ResultT = sequant::ResultTensorTA<ArrayT>;
    using LazyArrayT = TA::DiskArray<TA::Tensor<Z>, TA::SparsePolicy>;
    using Lazy = sequant::ResultLazyTA<ResultT, ArrayT, LazyArrayT>;
    std::string const ann = "p,q,r";
    ArrayT const A = make_flat<ArrayT>(world, tr_pqr, zero_tiles);
    LazyArrayT L;
    L(ann) = A(ann);
    world.gop.fence();
    for (auto const& pending :
         {sequant::CanonTransform{},
          sequant::CanonTransform{.phase = -1, .conj = true}}) {
      ResultPtr const l = eval_result<Lazy>(L, ann, pending);
      REQUIRE(l->is_lazy());
      for (auto const& [lo, hi] : {std::pair{0, 2}, std::pair{2, 5}}) {
        auto const s = l->slice_mode_doublet(0, lo, hi, 5);
        CHECK_FALSE(s->is_lazy());
        auto const& g = s->get<ArrayT>();
        CHECK(
            diff_norm(
                g,
                l->in_memory()->slice_mode_doublet(0, lo, hi, 5)->get<ArrayT>(),
                ann) < 1e-12);
        CHECK(sq_norm(g) > 0);
      }
    }
  }
}

TEST_CASE("ta_doublet_trange1_helpers", "[eval][ta][doublet]") {
  using sequant::doublet_batches_of_trange1;
  using sequant::doublet_shift_of_trange1;

  SECTION("the doublet shift of a tiling") {
    CHECK(doublet_shift_of_trange1(TA::TiledRange1{0, 2, 5, 7, 10}) == 5);
    CHECK(doublet_shift_of_trange1(
              TA::TiledRange1{0, 1, 2, 3, 4, 5, 6, 7, 8}) == 4);
    // with a lower bound
    CHECK(doublet_shift_of_trange1(TA::TiledRange1{3, 5, 8, 10, 13}) == 5);
    // the halves tiled differently, an odd tile count, one tile
    CHECK(doublet_shift_of_trange1(TA::TiledRange1{0, 2, 5, 8, 10}) == 0);
    CHECK(doublet_shift_of_trange1(TA::TiledRange1{0, 2, 4, 6}) == 0);
    CHECK(doublet_shift_of_trange1(TA::TiledRange1{0, 4}) == 0);
  }

  SECTION("the doublet batches of a tiling") {
    TA::TiledRange1 const u8{0, 1, 2, 3, 4, 5, 6, 7, 8};
    // blocks of the up half [0, 4), of at most target / 2 elements
    CHECK((doublet_batches_of_trange1(u8, 4) == batches_t{{0, 2}, {2, 4}}));
    CHECK((doublet_batches_of_trange1(u8, 8) == batches_t{{0, 4}}));
    CHECK((doublet_batches_of_trange1(u8, 100) == batches_t{{0, 4}}));
    CHECK((doublet_batches_of_trange1(u8, 6) == batches_t{{0, 3}, {3, 4}}));
    CHECK((doublet_batches_of_trange1(u8, 1) ==
           batches_t{{0, 1}, {1, 2}, {2, 3}, {3, 4}}));
    // whole tiles: a tile larger than the target is a block of its own
    TA::TiledRange1 const t10{0, 2, 5, 7, 10};
    CHECK((doublet_batches_of_trange1(t10, 4) == batches_t{{0, 2}, {2, 5}}));
    CHECK((doublet_batches_of_trange1(t10, 10) == batches_t{{0, 5}}));
    // in the range's element coordinates
    CHECK((doublet_batches_of_trange1(TA::TiledRange1{3, 5, 8, 10, 13}, 4) ==
           batches_t{{3, 5}, {5, 8}}));
    // not two congruent halves
    CHECK_THROWS_AS(
        doublet_batches_of_trange1(TA::TiledRange1{0, 2, 5, 8, 10}, 4),
        sequant::Exception);
  }

  SECTION("the array ops declare the doublet spaces") {
    auto& world = TA::get_default_world();
    auto const ibr = sequant::get_default_context().index_basis_registry();
    auto const bk = [&](wchar_t const* l) {
      return std::wstring(ibr->retrieve_space(l).base_key());
    };
    sequant::Index const i1(L"i_1"), a1(L"a_1");
    std::map<std::wstring, TA::TiledRange1> m{
        {bk(L"i"), TA::TiledRange1{0, 2, 5, 7, 10}},
        {bk(L"a"), TA::TiledRange1{0, 2, 4, 6}}};
    auto const plain = sequant::make_ta_array_ops<TA::TSpArrayD>(m, world);
    CHECK_FALSE(plain.axis_doublet_shift);
    CHECK((plain.doublet_shift(i1) == 0));
    CHECK((plain.axis_batches(i1, 5) == batches_t{{0, 5}, {5, 10}}));

    auto const declared =
        sequant::make_ta_array_ops<TA::TSpArrayD>(m, world, {bk(L"i")});
    REQUIRE(declared.axis_doublet_shift);
    CHECK((declared.doublet_shift(i1) == 5));
    CHECK((declared.doublet_shift(a1) == 0));
    CHECK((declared.axis_batches(i1, 4) == batches_t{{0, 2}, {2, 5}}));
    CHECK((declared.axis_batches(a1, 4) == batches_t{{0, 4}, {4, 6}}));
    // a declared space whose halves are not congruent, or without a tiling
    CHECK_THROWS_AS(
        sequant::make_ta_array_ops<TA::TSpArrayD>(m, world, {bk(L"a")}),
        sequant::Exception);
    CHECK_THROWS_AS(
        sequant::make_ta_array_ops<TA::TSpArrayD>(m, world, {bk(L"x")}),
        sequant::Exception);
  }
}

// An ordered run batched by doublet blocks over a declared union space (the
// occupied space i, extent 8 in tiles of 2: halves [0, 4) and [4, 8)): the
// loop over i_1 slices every leaf and scatters every result by blocks of the
// up half joined with their partners, [0, 2) + [4, 6) and [2, 4) + [6, 8).
// No time reversal is involved; batched equals unbatched.
TEST_CASE("ordered_doublet_loop_ta", "[eval][ordered-executor][doublet]") {
  using sequant::evaluate;
  using sequant::eval::analyze_legality;
  using sequant::eval::build_ordered_schedule;
  using sequant::eval::compute_dag_boulevard;
  using sequant::eval::evaluate_ordered_schedule;
  using sequant::eval::OrderedSchedule;
  using sequant::eval::RichSchedule;
  using sequant::eval::ScopeBlock;
  using TArrayD = TA::TSpArrayD;
  using node_t = sequant::FullBinaryNode<sequant::EvalExprTA>;

  auto& world = TA::get_default_world();
  rand_tensor_yield<double, TA::SparsePolicy> yield_{world, 8, 6, 12};
  yield_.set_max_tile(2);
  auto const occ =
      sequant::get_default_context().index_basis_registry()->retrieve_space(
          L"i");

  auto const t1 = sequant::deserialize<sequant::ExprPtr>(
      L"(g{a_2;i_1} * h{a_3;a_2}) * (p{a_4;a_5} * q{a_6;a_4})");
  auto const t2 = sequant::deserialize<sequant::ExprPtr>(
      L"(g{a_2;i_1} * h{a_3;a_2}) * (r{a_4;a_5} * w{a_6;a_4})");
  std::string const target = "i_1,a_3,a_5,a_6";
  std::vector<node_t> forest{eval_node(t1), eval_node(t2)};
  auto const ref = evaluate(forest, target, yield_)->get<TArrayD>();

  sequant::Index const i1{L"i_1"};
  for (auto& nd : forest) {
    nd->set_node_slice_mask({{i1, sequant::BatchModeType::External}});
    nd->set_batch_loops_opened_here({{i1, sequant::BatchModeType::External}});
  }
  sequant::BatchPolicy policy;
  policy.is_batchable_contracted_index = [](sequant::Index const&) {
    return false;
  };
  policy.is_batchable_external_index = [occ](sequant::Index const& ix) {
    return ix.space() == occ;
  };
  sequant::eval::dryrun::SizeRegime const regime;
  sequant::eval::dryrun::CostModel const cm{regime};
  auto const block_of = [](sequant::Index const&) -> std::size_t { return 4; };
  RichSchedule const rich = compute_dag_boulevard(forest, cm, block_of);
  auto const legality = analyze_legality(rich, forest, policy);
  OrderedSchedule const ordered =
      build_ordered_schedule(rich, legality, policy, {L"i"});
  ScopeBlock const* i_block = nullptr;
  for (auto const& step : ordered.root.steps)
    if (auto const* b = std::get_if<ScopeBlock>(&step.value)) i_block = b;
  REQUIRE(i_block != nullptr);

  // the occupied space declared a doublet space: blocks of 2 of its up half
  auto aops = yield_.array_ops({std::wstring(occ.base_key())});
  REQUIRE((aops.doublet_shift(i1) == 4));
  REQUIRE((aops.axis_batches(i1, 4) == batches_t{{0, 2}, {2, 4}}));
  // the executor asks whether the loop is over a doublet axis
  std::size_t doublet_queries = 0;
  aops.axis_doublet_shift = [inner = aops.axis_doublet_shift,
                             &doublet_queries](sequant::Index const& ix) {
    auto const s = inner(ix);
    if (s != 0) ++doublet_queries;
    return s;
  };

  auto cache = sequant::CacheManager<node_t>::empty();
  cache.set_array_ops(&aops);
  std::function<std::size_t(sequant::Index const&)> const target_batch =
      [](sequant::Index const&) -> std::size_t { return 4; };
  auto const got = evaluate_ordered_schedule(forest, ordered, rich, target,
                                             yield_, cache, target_batch)
                       ->get<TArrayD>();
  CHECK(doublet_queries > 0);
  REQUIRE(got.trange() == ref.trange());
  TArrayD diff;
  diff(target) = got(target) - ref(target);
  double const rel = TA::norm2(diff) / TA::norm2(ref);
  INFO("relative L2 diff = " << rel);
  CHECK(rel < 1e-10);
}

// The halves of a doublet block (Result::doublet_half) and the doublet block
// joined from its two halves (Result::join_doublet): a half is a view of the
// block's tiles, the up half the plain slice of the up block, the down half
// the down block's, following the up half in the block's coordinates; the
// join is laid out as the doublet slice and copies no tile of a held half.
TEMPLATE_TEST_CASE("ta_doublet_half_and_join", "[eval][ta][doublet]",
                   TA::TSpArrayD, TA::TArrayD) {
  using ArrayT = TestType;
  using ResultT = sequant::ResultTensorTA<ArrayT>;
  using sequant::eval_result;
  using sequant::ResultPtr;
  auto& world = TA::get_default_world();
  std::string const ann = "p,q,r";
  ArrayT const A = make_flat<ArrayT>(world, tr_pqr, zero_tiles);
  ResultPtr const rA = eval_result<ResultT>(A);
  auto const whole = [](ResultPtr const& r) {
    return whole_tiles(r->template as<ResultT>().logical_trange());
  };

  SECTION("the halves of a doublet block, and the block joined again") {
    for (auto const& [mode, lo, hi, shift, t] :
         {std::tuple{std::size_t{0}, std::size_t{0}, std::size_t{2},
                     std::size_t{5}, Tiles4{0, 1, 2, 3}},
          std::tuple{std::size_t{0}, std::size_t{2}, std::size_t{5},
                     std::size_t{5}, Tiles4{1, 2, 3, 4}},
          std::tuple{std::size_t{2}, std::size_t{2}, std::size_t{4},
                     std::size_t{4}, Tiles4{1, 2, 3, 4}}}) {
      INFO("mode " << mode << " [" << lo << ", " << hi << ") + " << shift);
      auto const s = rA->slice_mode_doublet(mode, lo, hi, shift);
      sequant::reset_ta_copy_counts(world);
      auto const up = s->doublet_half(mode, 0);
      auto const dn = s->doublet_half(mode, 1);
      CHECK(sequant::ta_copy_counts(world).total_count() == 0);
      CHECK(up->is_buffer_alias());
      CHECK(dn->is_buffer_alias());
      // the up half is the plain slice of the up block
      auto const pu = rA->slice_mode(mode, lo, hi);
      CHECK(up->template as<ResultT>().logical_trange() ==
            pu->template as<ResultT>().logical_trange());
      CHECK(diff_norm(up->template get<ArrayT>(), pu->template get<ArrayT>(),
                      ann) == 0.0);
      // the down half is the down block, following the up half
      auto const pd = rA->slice_mode(mode, lo + shift, hi + shift);
      CHECK(dn->template as<ResultT>()
                .logical_trange()
                .dim(mode)
                .elements_range()
                .first == static_cast<long>(hi));
      {
        auto const [dlo, dhi] = whole(dn);
        auto const [plo, phi] = whole(pd);
        CHECK(block_diff(dn->template get<ArrayT>(), dlo, dhi,
                         pd->template get<ArrayT>(), plo, phi, ann) == 0.0);
      }
      // joined again: the doublet block, as the doublet slice lays it out
      check_doublet(up->join_doublet(*dn, mode)->template get<ArrayT>(), A,
                    mode, t, ann);
      // a down half placed anywhere along the mode: the down block itself,
      // and held copies of the two halves
      check_doublet(up->join_doublet(*pd, mode)->template get<ArrayT>(), A,
                    mode, t, ann);
      auto const hu = pu->clone(), hd = pd->clone();
      sequant::reset_ta_copy_counts(world);
      auto const j = hu->join_doublet(*hd, mode);
      // held halves: no tile is copied
      CHECK(sequant::ta_copy_counts(world).total_count() == 0);
      CHECK_FALSE(j->is_buffer_alias());
      check_doublet(j->template get<ArrayT>(), A, mode, t, ann);
    }
    // within a block along another mode
    auto const sb = rA->slice_mode(1, 3, 6)->slice_mode_doublet(0, 2, 5, 5);
    check_doublet(sb->doublet_half(0, 0)
                      ->join_doublet(*sb->doublet_half(0, 1), 0)
                      ->template get<ArrayT>(),
                  A, 0, Tiles4{1, 2, 3, 4}, ann, Bounds{0, 1, 0},
                  Bounds{4, 2, 4});
  }

  SECTION("misuse") {
    auto const s = rA->slice_mode_doublet(0, 0, 2, 5);
    CHECK_THROWS_AS(s->doublet_half(0, 2), sequant::Exception);
    CHECK_THROWS_AS(s->doublet_half(3, 0), sequant::Exception);
    // an odd number of tiles along the mode: [0, 7) is 3 tiles
    CHECK_THROWS_AS(rA->slice_mode(0, 0, 7)->doublet_half(0, 0),
                    sequant::Exception);
    // halves tiled differently: {2, 3} and {3, 2}
    ArrayT const C =
        make_flat<ArrayT>(world, TA::TiledRange{{0, 2, 5, 8, 10}, {0, 3}});
    CHECK_THROWS_AS(eval_result<ResultT>(C)->doublet_half(0, 0),
                    sequant::Exception);
    // a down half of another tiling along the mode, or another layout
    // along another mode
    auto const up = s->doublet_half(0, 0);
    CHECK_THROWS_AS(up->join_doublet(*rA->slice_mode(0, 5, 10), 0),
                    sequant::Exception);
    CHECK_THROWS_AS(
        up->join_doublet(*rA->slice_mode(0, 5, 7)->slice_mode(1, 0, 3), 0),
        sequant::Exception);
    CHECK_THROWS_AS(up->join_doublet(*s->doublet_half(0, 1), 3),
                    sequant::Exception);
  }
}

// The halves of a pending view of a doublet block are views of the value it
// stands for (a relabeling, a conjugation, a factor, the half-signs of a
// time reversal): no tile is copied, and a half-sign on the halved mode
// becomes a factor of the down half. The half of the image of a doublet
// block, its halved mode not exchanged, is the image of the half.
TEST_CASE("ta_doublet_half_of_views", "[eval][ta][doublet]") {
  using ArrayT = TA::TSpArrayZ;
  using ResultT = sequant::ResultTensorTA<ArrayT>;
  using sequant::eval_result;
  using sequant::HalfExchange;
  using sequant::ResultPtr;
  using HX = svector<HalfExchange>;
  auto& world = TA::get_default_world();
  ArrayT const A = make_flat<ArrayT>(world, tr_pqr, zero_tiles);
  ResultPtr const rA = eval_result<ResultT>(A);
  // the halves of the view and of the value it stands for, held
  auto const same_halves = [&](ResultPtr const& block, std::size_t mode,
                               std::string const& ann) {
    REQUIRE(block->is_buffer_alias());
    auto const held = block->clone();
    for (std::size_t h = 0; h != 2; ++h) {
      sequant::reset_ta_copy_counts(world);
      auto const got = block->doublet_half(mode, h);
      CHECK(sequant::ta_copy_counts(world).total_count() == 0);
      CHECK(got->is_buffer_alias());
      auto const& g = got->get<ArrayT>();
      CHECK(diff_norm(g, held->doublet_half(mode, h)->get<ArrayT>(), ann) <
            1e-12);
      CHECK(sq_norm(g) > 0);
    }
  };

  SECTION("a relabeled, conjugated, scaled view") {
    auto const v =
        rA->apply_transform(sequant::CanonTransform{.phase = -1, .conj = true},
                            annot2("p,q,r", "r,p,q"));
    same_halves(v->slice_mode_doublet(1, 2, 5, 5), 1, "r,p,q");
    same_halves(v->slice_mode_doublet(0, 0, 2, 4), 0, "r,p,q");
    same_halves(v->slice_mode(2, 3, 6)->slice_mode_doublet(1, 0, 2, 5), 1,
                "r,p,q");
  }

  SECTION("the image of a doublet block") {
    // signed on the doublet block's mode p and on r, as a time reversal
    // leaves them on its view
    auto const s = rA->slice_mode_doublet(0, 2, 5, 5);
    auto const img = s->as<ResultT>().time_reversed(
        HX{HalfExchange::Signed, HalfExchange::None, HalfExchange::Signed},
        swap_halves);
    REQUIRE_FALSE(img->as<ResultT>().view().signed_halves.empty());
    same_halves(img, 0, "p,q,r");
    // the sign on the halved mode is gone from both halves' views
    for (std::size_t h = 0; h != 2; ++h) {
      auto const& sh = img->doublet_half(0, h)->as<ResultT>().view();
      CHECK(std::ranges::find(sh.signed_halves, std::size_t{0}) ==
            sh.signed_halves.end());
    }
  }

  SECTION("the half of an image is the image of the half") {
    // a doublet block along p, r exchanged whole (with and without a sign),
    // p not exchanged
    auto const s = rA->slice_mode_doublet(0, 0, 2, 5);
    for (auto const x : {HalfExchange::Signed, HalfExchange::Unsigned}) {
      HX const exch{HalfExchange::None, HalfExchange::None, x};
      auto const img = s->as<ResultT>().time_reversed(exch, swap_halves);
      for (std::size_t h = 0; h != 2; ++h) {
        auto const a = img->doublet_half(0, h);
        auto const b = s->doublet_half(0, h)->as<ResultT>().time_reversed(
            exch, swap_halves);
        CHECK(diff_norm(a->get<ArrayT>(), b->get<ArrayT>(), "p,q,r") < 1e-12);
        CHECK(sq_norm(a->get<ArrayT>()) > 0);
      }
    }
  }
}

TEST_CASE("ta_doublet_half_and_join_nested", "[eval][ta][doublet]") {
  using ArrayT = TA::DistArray<tot_tile_t<double>, TA::SparsePolicy>;
  using ResultT = sequant::ResultTensorOfTensorTA<ArrayT>;
  using sequant::eval_result;
  using sequant::ResultPtr;
  auto& world = TA::get_default_world();
  std::string const ann = "p,q,r;x,y";
  TA::Range const inner(std::array<std::size_t, 2>{4, 3});
  ArrayT const A = make_nested<ArrayT>(world, tr_pqr, inner, zero_tiles);
  ResultPtr const rA = eval_result<ResultT>(A);
  for (auto const& [mode, lo, hi, shift, t] :
       {std::tuple{std::size_t{0}, std::size_t{2}, std::size_t{5},
                   std::size_t{5}, Tiles4{1, 2, 3, 4}},
        std::tuple{std::size_t{2}, std::size_t{0}, std::size_t{2},
                   std::size_t{4}, Tiles4{0, 1, 2, 3}}}) {
    auto const s = rA->slice_mode_doublet(mode, lo, hi, shift);
    sequant::reset_ta_copy_counts(world);
    auto const up = s->doublet_half(mode, 0);
    auto const dn = s->doublet_half(mode, 1);
    CHECK(sequant::ta_copy_counts(world).total_count() == 0);
    CHECK(diff_norm(up->get<ArrayT>(),
                    rA->slice_mode(mode, lo, hi)->get<ArrayT>(), ann) == 0.0);
    check_doublet(up->join_doublet(*dn, mode)->get<ArrayT>(), A, mode, t, ann);
    auto const hu = up->clone(), hd = dn->clone();
    sequant::reset_ta_copy_counts(world);
    auto const j = hu->join_doublet(*hd, mode);
    CHECK(sequant::ta_copy_counts(world).total_count() == 0);
    check_doublet(j->get<ArrayT>(), A, mode, t, ann);
  }
  // a relabeled (outer and inner), scaled view
  ArrayT B;
  B("q,p,r;y,x") = A("p,q,r;x,y");
  world.gop.fence();
  auto const v = eval_result<ResultT>(B)
                     ->permute(annot2("q,p,r;y,x", "p,q,r;x,y"))
                     ->mult_by_phase(-1);
  auto const s = v->slice_mode_doublet(0, 0, 2, 5);
  ArrayT minusA;
  minusA(ann) = -1.0 * A(ann);
  world.gop.fence();
  check_doublet(s->doublet_half(0, 0)
                    ->join_doublet(*s->doublet_half(0, 1), 0)
                    ->get<ArrayT>(),
                minusA, 0, Tiles4{0, 1, 2, 3}, ann);
}

// A doublet block read from a value on disk or from a lazy value is held in
// memory, and so are its halves; a doublet block kept on disk, or lazy, is
// read before it is halved.
TEST_CASE("ta_doublet_half_on_disk_and_lazy", "[eval][ta][doublet][disk]") {
  using sequant::eval_result;
  using sequant::ResultPtr;
  auto& world = TA::get_default_world();

  SECTION("flat on disk") {
    using ArrayT = TA::TSpArrayD;
    using ResultT = sequant::ResultTensorTA<ArrayT>;
    std::string const ann = "p,q,r";
    ArrayT const A = make_flat<ArrayT>(world, tr_pqr, zero_tiles);
    ResultPtr const rA = eval_result<ResultT>(A);
    auto const s = rA->on_disk()->slice_mode_doublet(0, 2, 5, 5);
    REQUIRE_FALSE(s->is_on_disk());
    check_doublet(s->doublet_half(0, 0)
                      ->join_doublet(*s->doublet_half(0, 1), 0)
                      ->get<ArrayT>(),
                  A, 0, Tiles4{1, 2, 3, 4}, ann);
    // the doublet block itself kept on disk
    auto const sd = s->clone()->on_disk();
    REQUIRE(sd);
    REQUIRE(sd->is_on_disk());
    for (std::size_t h = 0; h != 2; ++h) {
      auto const got = sd->doublet_half(0, h);
      CHECK_FALSE(got->is_on_disk());
      CHECK(diff_norm(got->get<ArrayT>(), s->doublet_half(0, h)->get<ArrayT>(),
                      ann) == 0.0);
    }
  }

  SECTION("nested on disk") {
    using ArrayT = TA::DistArray<tot_tile_t<double>, TA::SparsePolicy>;
    using ResultT = sequant::ResultTensorOfTensorTA<ArrayT>;
    std::string const ann = "p,q,r;x,y";
    TA::Range const inner(std::array<std::size_t, 2>{2, 3});
    ArrayT const A = make_nested<ArrayT>(world, tr_pqr, inner, zero_tiles);
    auto const s =
        eval_result<ResultT>(A)->on_disk()->slice_mode_doublet(2, 2, 4, 4);
    check_doublet(s->doublet_half(2, 0)
                      ->join_doublet(*s->doublet_half(2, 1), 2)
                      ->get<ArrayT>(),
                  A, 2, Tiles4{1, 2, 3, 4}, ann);
    auto const sd = s->clone()->on_disk();
    REQUIRE(sd);
    CHECK(diff_norm(sd->doublet_half(2, 1)->get<ArrayT>(),
                    s->doublet_half(2, 1)->get<ArrayT>(), ann) == 0.0);
  }

  SECTION("lazy") {
    using ArrayT = TA::TSpArrayZ;
    using ResultT = sequant::ResultTensorTA<ArrayT>;
    using LazyArrayT = TA::DiskArray<TA::Tensor<Z>, TA::SparsePolicy>;
    using Lazy = sequant::ResultLazyTA<ResultT, ArrayT, LazyArrayT>;
    std::string const ann = "p,q,r";
    ArrayT const A = make_flat<ArrayT>(world, tr_pqr, zero_tiles);
    LazyArrayT L;
    L(ann) = A(ann);
    world.gop.fence();
    auto const pending = sequant::CanonTransform{.phase = -1, .conj = true};
    ResultPtr const l = eval_result<Lazy>(L, ann, pending);
    auto const s = l->slice_mode_doublet(0, 0, 2, 5);
    auto const ref = l->in_memory()->slice_mode_doublet(0, 0, 2, 5);
    for (std::size_t h = 0; h != 2; ++h)
      CHECK(diff_norm(s->doublet_half(0, h)->get<ArrayT>(),
                      ref->doublet_half(0, h)->get<ArrayT>(), ann) < 1e-12);
    // a lazy doublet block
    LazyArrayT LB;
    LB(ann) = ref->get<ArrayT>()(ann);
    world.gop.fence();
    ResultPtr const lb = eval_result<Lazy>(LB, ann);
    for (std::size_t h = 0; h != 2; ++h)
      CHECK(diff_norm(lb->doublet_half(0, h)->get<ArrayT>(),
                      ref->doublet_half(0, h)->get<ArrayT>(), ann) < 1e-12);
  }
}

// Where the tiles of a joined doublet block live: its up half's tiles are
// the up half's own (shared, on their ranks), its down half's those of the
// down half, here the image of the up half by the tests' image rule, which
// places each tile on the rank of the up half's tile it is the image of.
// Meaningful on two ranks or more.
TEST_CASE("ta_doublet_join_placement", "[eval][ta][doublet]") {
  using ArrayT = TA::TSpArrayZ;
  using ResultT = sequant::ResultTensorTA<ArrayT>;
  using sequant::eval_result;
  using sequant::HalfExchange;
  using sequant::ResultPtr;
  using HX = svector<HalfExchange>;
  auto& world = TA::get_default_world();
  std::string const ann = "p,q,r";
  ArrayT const A = make_flat<ArrayT>(world, tr_pqr, zero_tiles);
  ResultPtr const rA = eval_result<ResultT>(A);
  // the up half of a doublet block of p, held as a build leaves it
  auto const U =
      rA->slice_mode_doublet(0, 2, 5, 5)->doublet_half(0, 0)->clone();
  auto const& u = U->get<ArrayT>();
  REQUIRE(u.trange().dim(0).tile_extent() == 1);
  // its image, r exchanged
  auto const D = U->as<ResultT>().time_reversed(
      HX{HalfExchange::None, HalfExchange::None, HalfExchange::Signed},
      swap_halves);
  auto const J = U->join_doublet(*D, 0);
  auto const& j = J->get<ArrayT>();
  auto const& jt = j.trange().tiles_range();
  auto const& ut = u.trange().tiles_range();
  std::size_t const r_half = u.trange().dim(2).tile_extent() / 2;
  std::size_t misplaced = 0;
  for (std::size_t ord = 0; ord != jt.volume(); ++ord) {
    auto idx = jt.idx(ord);
    bool const down = idx[0] != 0;
    idx[0] = 0;
    // the tile of the up half it is, or that its image is taken from
    if (down) idx[2] = idx[2] < r_half ? idx[2] + r_half : idx[2] - r_half;
    if (j.pmap()->owner(ord) != u.pmap()->owner(ut.ordinal(idx))) ++misplaced;
  }
  CHECK(misplaced == 0);
  // the up half's tiles are shared
  auto const [tr, tiles] = consumer_tiles(J->as<ResultT>(), ann);
  std::remove_cvref_t<decltype(tiles)> up_tiles;
  for (auto const& t : tiles)
    if (tr.tiles_range().idx(t.first)[0] == 0) up_tiles.push_back(t);
  CHECK(shares_tiles(u, tr, up_tiles, [](auto idx) { return idx; }));
  // and the value is U joined with its image
  CHECK(diff_norm(J->doublet_half(0, 0)->get<ArrayT>(), u, ann) == 0.0);
  auto const dn = J->doublet_half(0, 1);
  auto const d = D->clone();
  auto const [dlo, dhi] = whole_tiles(dn->as<ResultT>().logical_trange());
  CHECK(block_diff(dn->get<ArrayT>(), dlo, dhi, d->get<ArrayT>(), dlo, dhi,
                   ann) == 0.0);
  CHECK(sq_norm(d->get<ArrayT>()) > 0);
}

// Where the tiles of a block read from a value on disk, or from a lazy value,
// live: each on the rank that holds its source tile, so that no tile is read
// on one rank and sent to another. The source is dealt to the ranks unlike
// TiledArray's default map would deal it or the block. Meaningful on two
// ranks or more.
TEST_CASE("ta_block_read_placement", "[eval][ta][doublet][disk]") {
  using sequant::eval_result;
  using sequant::ResultPtr;
  auto& world = TA::get_default_world();
  std::size_t const nproc = world.size();
  std::size_t const n_tiles = tr_pqr.tiles_range().volume();
  auto const owner = [nproc, n_tiles](std::size_t ord) {
    return (n_tiles - 1 - ord) % nproc;
  };
  std::size_t n_local = 0;
  for (std::size_t ord = 0; ord != n_tiles; ++ord)
    if (owner(ord) == static_cast<std::size_t>(world.rank())) ++n_local;
  auto const pmap = std::make_shared<TA::detail::UserPmap const>(
      world, n_tiles, n_local, owner);

  // Checks the blocks that the value v, whose tiles the array src holds,
  // reads, against those of the same value held in memory.
  auto const check_reads = [&]<typename ArrayT>(
                               std::type_identity<ArrayT>, ResultPtr const& v,
                               auto const& src, std::string const& ann) {
    for (std::size_t ord = 0; ord != n_tiles; ++ord)
      REQUIRE(src.pmap()->owner(ord) == pmap->owner(ord));
    ResultPtr const whole = v->in_memory();
    // the block got, the source tile of its tile idx being at source(idx)
    auto const check = [&](ArrayT const& got, ArrayT const& ref, auto source) {
      REQUIRE(got.trange() == ref.trange());
      auto const& tiles = got.trange().tiles_range();
      std::size_t misplaced = 0, mis_shaped = 0;
      for (std::size_t ord = 0; ord != tiles.volume(); ++ord) {
        auto const so = tr_pqr.tiles_range().ordinal(source(tiles.idx(ord)));
        if (got.pmap()->owner(ord) != src.pmap()->owner(so)) ++misplaced;
        if (got.is_zero(ord) != src.is_zero(so)) ++mis_shaped;
      }
      CHECK(misplaced == 0);
      CHECK(mis_shaped == 0);
      CHECK(diff_norm(got, ref, ann) == 0.0);
      CHECK(sq_norm(got) > 0.0);
    };
    // {mode, first element, end element, first tile}
    for (auto const& [mode, lo, hi, t_lo] :
         {std::array<std::size_t, 4>{0, 2, 7, 1},
          std::array<std::size_t, 4>{1, 3, 6, 1},
          std::array<std::size_t, 4>{2, 2, 6, 1}}) {
      INFO("slice of mode " << mode);
      auto const got = v->slice_mode(mode, lo, hi);
      auto const ref = whole->slice_mode(mode, lo, hi);
      check(got->get<ArrayT>(), ref->get<ArrayT>(),
            [m = mode, t = t_lo](auto idx) {
              idx[m] += t;
              return idx;
            });
    }
    // {mode, first element, end element, shift, first up tile, first down
    // tile}, blocks of one tile per half
    for (auto const& [mode, lo, hi, shift, up, dn] :
         {std::array<std::size_t, 6>{0, 2, 5, 5, 1, 3},
          std::array<std::size_t, 6>{2, 2, 4, 4, 1, 3}}) {
      INFO("doublet slice of mode " << mode);
      auto const got = v->slice_mode_doublet(mode, lo, hi, shift);
      auto const ref = whole->slice_mode_doublet(mode, lo, hi, shift);
      check(got->get<ArrayT>(), ref->get<ArrayT>(),
            [m = mode, u = up, d = dn](auto idx) {
              idx[m] = idx[m] == 0 ? u : d;
              return idx;
            });
    }
  };

  auto const check_on_disk = [&]<typename ResultT, typename ArrayT>(
                                 std::type_identity<ResultT>, ArrayT const& A,
                                 std::string const& ann) {
    using OnDisk = sequant::ResultOnDiskTA<ResultT, ArrayT>;
    ResultPtr const d = eval_result<ResultT>(A)->on_disk();
    REQUIRE(d);
    REQUIRE(d->is_on_disk());
    check_reads(std::type_identity<ArrayT>{}, d,
                d->get<typename OnDisk::disk_array_type>(), ann);
  };

  SECTION("flat, block-sparse, on disk") {
    using ArrayT = TA::TSpArrayD;
    check_on_disk(std::type_identity<sequant::ResultTensorTA<ArrayT>>{},
                  make_flat<ArrayT>(world, tr_pqr, zero_tiles, pmap), "p,q,r");
  }

  SECTION("flat, dense, on disk") {
    using ArrayT = TA::TArrayD;
    check_on_disk(std::type_identity<sequant::ResultTensorTA<ArrayT>>{},
                  make_flat<ArrayT>(world, tr_pqr, {}, pmap), "p,q,r");
  }

  SECTION("nested, on disk") {
    using ArrayT = TA::DistArray<tot_tile_t<double>, TA::SparsePolicy>;
    TA::Range const inner(std::array<std::size_t, 2>{2, 3});
    check_on_disk(std::type_identity<sequant::ResultTensorOfTensorTA<ArrayT>>{},
                  make_nested<ArrayT>(world, tr_pqr, inner, zero_tiles, pmap),
                  "p,q,r;x,y");
  }

  SECTION("lazy") {
    // a lazy array: TiledArray's disk tiles evaluate when read
    using ArrayT = TA::TSpArrayZ;
    using ResultT = sequant::ResultTensorTA<ArrayT>;
    using LazyArrayT = TA::DiskArray<TA::Tensor<Z>, TA::SparsePolicy>;
    using Lazy = sequant::ResultLazyTA<ResultT, ArrayT, LazyArrayT>;
    std::string const ann = "p,q,r";
    ArrayT const A = make_flat<ArrayT>(world, tr_pqr, zero_tiles, pmap);
    LazyArrayT L;
    L(ann) = A(ann);
    world.gop.fence();
    for (auto const& pending :
         {sequant::CanonTransform{},
          sequant::CanonTransform{.phase = -1, .conj = true}})
      check_reads(std::type_identity<ArrayT>{},
                  eval_result<Lazy>(L, ann, pending), L, ann);
  }

  SECTION("a replicated source gives the block no map") {
    using ArrayT = TA::TSpArrayD;
    using Tiles = svector<std::size_t>;
    auto A = make_flat<ArrayT>(world, tr_pqr, zero_tiles, pmap);
    Tiles const lo{1, 0, 0}, hi{3, 2, 4};
    CHECK(sequant::detail::block_source_pmap(A, lo, hi));
    A.make_replicated();
    world.gop.fence();
    if (A.pmap()->is_replicated())
      CHECK_FALSE(sequant::detail::block_source_pmap(A, lo, hi));
    else
      CHECK(nproc == 1);
  }
}
