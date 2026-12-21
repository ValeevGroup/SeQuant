#include "test_eval_ta_fixtures.hpp"

#include <any>
#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <set>
#include <string>
#include <string_view>
#include <tuple>
#include <vector>

using namespace sequant::tests::eval_ta;

// The placement of products by key in the TiledArray backend: the process map
// detail::KeyedPmap, which owns a tile by the element bounds of its tiles
// along chosen (key) modes; the decision detail::keyed_product_decision(),
// made from the annotations of a product alone; detail::is_proto_of(), which
// tells the key modes of an annotation; the maps keyed_product_placement()
// builds; and the results' on_keyed_pmap(). Every test passes on any number of
// ranks.

namespace {

using sequant::container::svector;
using sequant::detail::KeyedPmap;
using bools = svector<bool>;

// the tilings of the tests: no two of them share an inner tile boundary, so
// tiles of different modes have different element lower bounds; t_i is a
// union mode of 10 elements tiled {2, 3 | 2, 3} (doublet shift 5)
inline TA::TiledRange1 const t_i{0, 2, 5, 7, 10};
inline TA::TiledRange1 const t_j{0, 3, 6};
inline TA::TiledRange1 const t_k{0, 4, 8, 12};
inline TA::TiledRange1 const t_a{0, 1, 3, 6, 10, 15};

/// the number of tiles of \p d
std::size_t ext(TA::TiledRange1 const& d) {
  return static_cast<std::size_t>(d.tile_extent());
}

/// the modes of \p tr
std::vector<TA::TiledRange1> dims_of(TA::TiledRange const& tr) {
  std::vector<TA::TiledRange1> dims;
  for (std::size_t m = 0; m != tr.rank(); ++m) dims.push_back(tr.dim(m));
  return dims;
}

/// the (row-major) ordinal of the tile of tile index \p idx (0-based along
/// every mode) over the modes \p dims
std::size_t ord(std::vector<TA::TiledRange1> const& dims,
                std::vector<std::size_t> const& idx) {
  std::size_t o = 0;
  for (std::size_t m = 0; m != dims.size(); ++m) o = o * ext(dims[m]) + idx[m];
  return o;
}

/// the number of ranks of \p world, as a Pmap counts them
std::size_t nranks(TA::World& world) {
  return static_cast<std::size_t>(world.size());
}

auto annot2(std::string pre, std::string post) {
  return std::array<std::any, 2>{std::move(pre), std::move(post)};
}

/// \p s, a wide string literal, in UTF-8: the encoding of the annotations
/// (sequant::csv_labels())
std::string utf8(std::wstring_view s) { return sequant::toUtf8(s); }

}  // namespace

TEST_CASE("ta_keyed_pmap", "[eval][ta][keyed_pmap]") {
  auto& world = TA::get_default_world();
  std::vector<TA::TiledRange1> const ijk{t_i, t_j, t_k};
  KeyedPmap const p_ijk(world, ijk, bools{true, true, false});

  SECTION("the owner depends only on the key modes") {
    std::set<std::uint64_t> keys;
    for (std::size_t i = 0; i != ext(t_i); ++i)
      for (std::size_t j = 0; j != ext(t_j); ++j) {
        auto const o0 = ord(ijk, {i, j, 0});
        keys.insert(p_ijk.key(o0));
        for (std::size_t k = 0; k != ext(t_k); ++k) {
          auto const o = ord(ijk, {i, j, k});
          CHECK(p_ijk.key(o) == p_ijk.key(o0));
          CHECK(p_ijk.owner(o) == p_ijk.owner(o0));
        }
      }
    // and on the key modes: every pair of key tiles has a key of its own
    // (the pairs of element lower bounds all differ)
    CHECK(keys.size() == ext(t_i) * ext(t_j));
  }

  SECTION("maps with the same key modes agree, whatever their other modes") {
    std::vector<TA::TiledRange1> const ija{t_i, t_j, t_a};
    KeyedPmap const p_ija(world, ija, bools{true, true, false});
    for (std::size_t i = 0; i != ext(t_i); ++i)
      for (std::size_t j = 0; j != ext(t_j); ++j) {
        auto const o0 = ord(ijk, {i, j, 0});
        for (std::size_t a = 0; a != ext(t_a); ++a) {
          auto const o = ord(ija, {i, j, a});
          CHECK(p_ija.key(o) == p_ijk.key(o0));
          CHECK(p_ija.owner(o) == p_ijk.owner(o0));
        }
      }
  }

  SECTION("the order of the key modes does not matter") {
    // the key modes in the reverse order, a non-key mode between them
    std::vector<TA::TiledRange1> const jai{t_j, t_a, t_i};
    KeyedPmap const p_jai(world, jai, bools{true, false, true});
    for (std::size_t i = 0; i != ext(t_i); ++i)
      for (std::size_t j = 0; j != ext(t_j); ++j) {
        auto const o0 = ord(ijk, {i, j, 0});
        for (std::size_t a = 0; a != ext(t_a); ++a) {
          auto const o = ord(jai, {j, a, i});
          CHECK(p_jai.key(o) == p_ijk.key(o0));
          CHECK(p_jai.owner(o) == p_ijk.owner(o0));
        }
      }
  }

  SECTION("a tile block agrees with its parent") {
    TA::TiledRange const parent{t_i, t_j, t_a};
    // tiles [1, 3) of the key mode i, all of j, [2, 4) of a: the tiled range
    // of a batch slice of an operand (its element bounds kept)
    auto const block =
        sequant::detail::logical_trange(parent, {}, {1, 0, 2}, {3, 2, 4});
    REQUIRE(block.dim(0).tile(0).first == t_i.tile(1).first);
    REQUIRE(block.dim(2).tile(0).first == t_a.tile(2).first);
    auto const pd = dims_of(parent);
    auto const bd = dims_of(block);
    KeyedPmap const p_parent(world, pd, bools{true, true, false});
    KeyedPmap const p_block(world, bd, bools{true, true, false});
    for (std::size_t i = 0; i != ext(bd[0]); ++i)
      for (std::size_t j = 0; j != ext(bd[1]); ++j)
        for (std::size_t a = 0; a != ext(bd[2]); ++a) {
          auto const ob = ord(bd, {i, j, a});
          auto const op = ord(pd, {i + 1, j, a + 2});
          CHECK(p_block.key(ob) == p_parent.key(op));
          CHECK(p_block.owner(ob) == p_parent.owner(op));
        }
  }

  SECTION("every owner is a rank, and is_local() agrees with owner()") {
    CHECK(p_ijk.size() == ext(t_i) * ext(t_j) * ext(t_k));
    CHECK(p_ijk.procs() == nranks(world));
    std::size_t n_local = 0;
    for (std::size_t o = 0; o != p_ijk.size(); ++o) {
      CHECK(p_ijk.owner(o) < nranks(world));
      bool const mine =
          p_ijk.owner(o) == static_cast<std::size_t>(world.rank());
      CHECK(p_ijk.is_local(o) == mine);
      if (mine) ++n_local;
    }
    // the local tiles a TiledArray array visits are those
    std::size_t n_visited = 0;
    for (auto it = p_ijk.begin(); it != p_ijk.end(); ++it) {
      CHECK(p_ijk.is_local(*it));
      ++n_visited;
    }
    CHECK(n_visited == n_local);
  }
}

TEST_CASE("ta_keyed_is_proto_of", "[eval][ta][keyed_pmap]") {
  using sequant::detail::is_proto_of;
  // an inner label is its own label followed by those of its proto-indices
  CHECK(is_proto_of("i_1", "a_1i_1i_2"));
  CHECK(is_proto_of("i_2", "a_1i_1i_2"));
  CHECK_FALSE(is_proto_of("i_3", "a_1i_1i_2"));
  // the inner label's own label is not a proto-index
  CHECK_FALSE(is_proto_of("a_1", "a_1i_1i_2"));
  // "i_1" does not match inside "i_12"
  CHECK_FALSE(is_proto_of("i_1", "a_1i_12"));
  CHECK_FALSE(is_proto_of("i_1", "a_1i_12i_2"));
  CHECK(is_proto_of("i_12", "a_1i_12i_2"));
  CHECK(is_proto_of("i_1", "a_1i_12i_1"));
  CHECK_FALSE(is_proto_of("", "a_1i_1"));
  // Kramers labels: the arrow is part of the label
  auto const in = utf8(L"a↑_2i↑_1i↓_1");
  CHECK(is_proto_of(utf8(L"i↑_1"), in));
  CHECK(is_proto_of(utf8(L"i↓_1"), in));
  CHECK_FALSE(is_proto_of(utf8(L"i_1"), in));
  CHECK_FALSE(is_proto_of(utf8(L"i↑_2"), in));
  CHECK_FALSE(is_proto_of(utf8(L"a↑_2"), in));
  CHECK_FALSE(is_proto_of(utf8(L"i↑_1"), utf8(L"a↑_2i↑_12i↓_1")));
}

TEST_CASE("ta_keyed_product_decision", "[eval][ta][keyed_pmap]") {
  using sequant::detail::keyed_product_decision;

  SECTION("every key mode fused, an operand keyed: slabs and result by key") {
    // I(i_1,i_2,x_1;a_1<i_1,i_2>) =
    //   T(i_1,i_2;a_1<i_1,i_2>,a_2<i_1,i_2>) * B(i_1,i_2,x_1;a_2<i_1,i_2>)
    auto const d = keyed_product_decision("i_1,i_2;a_1i_1i_2,a_2i_1i_2",
                                          "i_1,i_2,x_1;a_2i_1i_2",
                                          "i_1,i_2,x_1;a_1i_1i_2", true);
    CHECK((d.result_key == bools{true, true, false}));
    CHECK((d.fused == bools{true, true, false}));
    CHECK((d.any_key == bools{true, true, false}));
    CHECK(d.slabs_by_key);
    CHECK(d.result_by_key);
  }

  SECTION("the same with no operand keyed: TiledArray's maps") {
    auto const d = keyed_product_decision("i_1,i_2;a_1i_1i_2,a_2i_1i_2",
                                          "i_1,i_2,x_1;a_2i_1i_2",
                                          "i_1,i_2,x_1;a_1i_1i_2", false);
    CHECK((d.result_key == bools{true, true, false}));
    CHECK((d.fused == bools{true, true, false}));
    CHECK((d.any_key == bools{true, true, false}));
    CHECK_FALSE(d.slabs_by_key);
    CHECK_FALSE(d.result_by_key);
  }

  SECTION("an inner contraction: slabs by key, the flat result not keyed") {
    // E(i_1,i_2) = T(i_1,i_2;a_1<i_1,i_2>) . B(i_1,i_2;a_1<i_1,i_2>)
    auto const d = keyed_product_decision("i_1,i_2;a_1i_1i_2",
                                          "i_1,i_2;a_1i_1i_2", "i_1,i_2", true);
    CHECK((d.result_key == bools{false, false}));
    CHECK((d.fused == bools{true, true}));
    CHECK((d.any_key == bools{true, true}));
    CHECK(d.slabs_by_key);
    CHECK_FALSE(d.result_by_key);
  }

  SECTION("no fused modes: the result by key only") {
    // I(i_1,i_2;a_1<i_1,i_2>) = C(i_1,i_2,x_1;a_1<i_1,i_2>) * d(x_1)
    for (bool const keyed : {false, true}) {
      auto const d = keyed_product_decision("i_1,i_2,x_1;a_1i_1i_2", "x_1",
                                            "i_1,i_2;a_1i_1i_2", keyed);
      CHECK((d.result_key == bools{true, true}));
      CHECK((d.fused == bools{false, false}));
      CHECK((d.any_key == bools{true, true}));
      CHECK_FALSE(d.slabs_by_key);
      CHECK(d.result_by_key);
    }
  }

  SECTION("a key mode that is not fused: no slab map") {
    // R(i_1,i_2,i_3;a_1<i_1,i_2>) = T(i_1,i_2;a_1<i_1,i_2>) * F(i_2,i_3):
    // the key mode i_1 is not fused; the result keeps TiledArray's map, as
    // its product has a fused mode
    auto const d = keyed_product_decision("i_1,i_2;a_1i_1i_2", "i_2,i_3",
                                          "i_1,i_2,i_3;a_1i_1i_2", true);
    CHECK((d.result_key == bools{true, true, false}));
    CHECK((d.fused == bools{false, true, false}));
    CHECK((d.any_key == bools{true, true, false}));
    CHECK_FALSE(d.slabs_by_key);
    CHECK_FALSE(d.result_by_key);
  }

  SECTION("no key modes: nothing") {
    // a contraction and a Hadamard product of flat operands
    for (auto const& [l, r, c, fused] :
         {std::tuple{"i_1,a_1", "a_1,i_2", "i_1,i_2", bools{false, false}},
          std::tuple{"i_1,i_2", "i_1,i_2", "i_1,i_2", bools{true, true}}}) {
      for (bool const keyed : {false, true}) {
        auto const d = keyed_product_decision(l, r, c, keyed);
        CHECK((d.result_key == bools{false, false}));
        CHECK((d.fused == fused));
        CHECK((d.any_key == bools{false, false}));
        CHECK_FALSE(d.slabs_by_key);
        CHECK_FALSE(d.result_by_key);
      }
    }
  }

  SECTION("Kramers labels") {
    // as the first section, the occupied labels with arrows
    auto const d =
        keyed_product_decision(utf8(L"i↑_1,i↓_1;a↑_1i↑_1i↓_1,a↓_2i↑_1i↓_1"),
                               utf8(L"i↑_1,i↓_1,x_1;a↓_2i↑_1i↓_1"),
                               utf8(L"i↑_1,i↓_1,x_1;a↑_1i↑_1i↓_1"), true);
    CHECK((d.result_key == bools{true, true, false}));
    CHECK((d.fused == bools{true, true, false}));
    CHECK((d.any_key == bools{true, true, false}));
    CHECK(d.slabs_by_key);
    CHECK(d.result_by_key);
    // labels that differ by the arrow only, or by a trailing digit: the inner
    // mode depends on i↓_1 and i↑_12, not on i↑_1, which is not fused and so
    // does not stop the slabs from being computed by key
    auto const e = keyed_product_decision(
        utf8(L"i↑_1,i↓_1,i↑_12;a↑_1i↓_1i↑_12"), utf8(L"i↓_1,i↑_12"),
        utf8(L"i↑_1,i↓_1,i↑_12;a↑_1i↓_1i↑_12"), true);
    CHECK((e.result_key == bools{false, true, true}));
    CHECK((e.fused == bools{false, true, true}));
    CHECK((e.any_key == bools{false, true, true}));
    CHECK(e.slabs_by_key);
    CHECK(e.result_by_key);
  }

  SECTION("the maps keyed_product_placement() builds") {
    using sequant::detail::keyed_product_placement;
    auto& world = TA::get_default_world();
    std::vector<TA::TiledRange1> const ijx{t_i, t_j, t_k};
    TA::TiledRange const ltr{t_i, t_j};
    TA::TiledRange const rtr{t_i, t_j, t_k};
    auto const place = keyed_product_placement(
        world, ltr, "i_1,i_2;a_1i_1i_2,a_2i_1i_2", rtr, "i_1,i_2,x_1;a_2i_1i_2",
        "i_1,i_2,x_1;a_1i_1i_2", true);
    if (!sequant::detail::keyed_product_placement_enabled() ||
        world.size() == 1) {
      CHECK(place.result_pmap == nullptr);
      CHECK(place.slab_pmap == nullptr);
    } else {
#ifdef TILEDARRAY_HAS_EXPR_SLAB_PMAP
      // the result over (i_1, i_2, x_1), the slabs over (i_1, i_2), both
      // keyed on (i_1, i_2): a slab and its result tiles share a rank
      REQUIRE(place.result_pmap != nullptr);
      REQUIRE(place.slab_pmap != nullptr);
      CHECK(place.result_pmap->size() == ext(t_i) * ext(t_j) * ext(t_k));
      CHECK(place.slab_pmap->size() == ext(t_i) * ext(t_j));
      std::vector<TA::TiledRange1> const ij{t_i, t_j};
      for (std::size_t i = 0; i != ext(t_i); ++i)
        for (std::size_t j = 0; j != ext(t_j); ++j)
          for (std::size_t x = 0; x != ext(t_k); ++x)
            CHECK(place.result_pmap->owner(ord(ijx, {i, j, x})) ==
                  place.slab_pmap->owner(ord(ij, {i, j})));
#else
      // the slabs cannot be computed by key: neither map
      CHECK(place.result_pmap == nullptr);
      CHECK(place.slab_pmap == nullptr);
#endif
    }
  }
}

TEST_CASE("ta_keyed_pmap_of_results", "[eval][ta][keyed_pmap]") {
  using ArrayT = TA::TSpArrayD;
  using ResultT = sequant::ResultTensorTA<ArrayT>;
  using sequant::eval_result;
  using sequant::ResultPtr;
  using sequant::detail::is_keyed;
  auto& world = TA::get_default_world();
  TA::TiledRange const tr{t_i, t_j, t_a};
  TA::Tensor<float> const norms(tr.tiles_range(), 1.0f);
  auto const make = [&](std::shared_ptr<TA::Pmap const> const& pmap) {
    ArrayT arr(world, tr, TA::SparseShape<float>(norms, tr), pmap);
    arr.fill_local(1.0);
    world.gop.fence();
    return arr;
  };
  ArrayT const keyed = make(std::make_shared<KeyedPmap>(
      world, dims_of(tr), bools{true, true, false}));
  ArrayT const plain = make(nullptr);

  CHECK(is_keyed(keyed));
  CHECK_FALSE(is_keyed(plain));
  CHECK_FALSE(is_keyed(ArrayT{}));

  ResultPtr const rk = eval_result<ResultT>(keyed);
  CHECK(rk->as<ResultT>().on_keyed_pmap());
  CHECK_FALSE(eval_result<ResultT>(plain)->as<ResultT>().on_keyed_pmap());
  // views read the keyed array's own tiles: a batch slice, a relabeling, a
  // factor
  CHECK(rk->slice_mode(0, 2, 7)->as<ResultT>().on_keyed_pmap());
  CHECK(rk->permute(annot2("p,q,r", "q,p,r"))->as<ResultT>().on_keyed_pmap());
  CHECK(rk->mult_by_phase(-1)->as<ResultT>().on_keyed_pmap());
  // a copy keeps the map
  CHECK(rk->clone()->as<ResultT>().on_keyed_pmap());
  // a doublet slice reads an alias of the tiles, on a map of its own
  CHECK_FALSE(
      rk->slice_mode_doublet(0, 0, 2, 5)->as<ResultT>().on_keyed_pmap());
  world.gop.fence();
}
