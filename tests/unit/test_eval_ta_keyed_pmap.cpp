#include "test_eval_ta_fixtures.hpp"

#include <any>
#include <array>
#include <cstddef>
#include <cstdint>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <string_view>
#include <tuple>
#include <typeinfo>
#include <utility>
#include <vector>

using namespace sequant::tests::eval_ta;

// The placement of products by key in the TiledArray backend: the process map
// detail::KeyedPmap, which owns a tile by the coordinates of its tiles along
// chosen (key) modes (by default their element lower bounds, else as a rule
// the application installs says: detail::set_keyed_tile_coordinates()); the
// decision detail::keyed_product_decision(), made from the annotations of a
// product alone; detail::is_proto_of(), which tells the key modes of an
// annotation; the maps keyed_product_placement() builds; the results'
// on_keyed_pmap(); and the aliases of an array kept by key (an alias that
// exchanges tiles, a doublet slice), which are kept by key when the rule says
// their tiles are owned where their source tiles are
// (detail::keyed_alias_pmap()); the owners the application names
// (detail::set_keyed_owner_table()); and the arrays the backend makes from
// arrays kept by key, or for values that have key modes: slices of stored and
// lazy values, materialized views, sums, zero destinations, products; and the
// key labels the application installs (detail::set_key_labels()), under which
// the outer modes with these labels are the key modes of any value, a product
// is computed by key where its operands and its result have the same ones, and
// an operand is moved to its owners once; and the mode of the placement the
// application installs (detail::set_keyed_placement_mode()), under each of
// which the cases that depend on it run. Every test passes on any number of
// ranks.

namespace {

using sequant::container::svector;
using sequant::detail::KeyedPmap;
using bools = svector<bool>;
using labels_t = svector<std::string>;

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

/// Installs \p f as the rule for the coordinates of the tiles of key modes
/// (detail::set_keyed_tile_coordinates()) while the guard lives, and the rule
/// installed before it after
class TileCoordinatesGuard {
 public:
  explicit TileCoordinatesGuard(sequant::detail::KeyedTileCoordinates f)
      : saved_(sequant::detail::set_keyed_tile_coordinates(std::move(f))) {}
  TileCoordinatesGuard(TileCoordinatesGuard const&) = delete;
  TileCoordinatesGuard& operator=(TileCoordinatesGuard const&) = delete;
  ~TileCoordinatesGuard() {
    sequant::detail::set_keyed_tile_coordinates(std::move(saved_));
  }

 private:
  sequant::detail::KeyedTileCoordinates saved_;
};

/// the element lower bounds of the tiles of \p d
std::vector<std::uint64_t> lower_bounds(TA::TiledRange1 const& d) {
  std::vector<std::uint64_t> c;
  for (std::size_t t = 0; t != ext(d); ++t)
    c.push_back(static_cast<std::uint64_t>(d.tile(t).first));
  return c;
}

/// A made-up rule of the tests for the coordinates of the tiles of a key
/// mode: along a mode labeled `i_<n>` the elements p and p + 5 of t_i share a
/// coordinate (its tiles t and t + 2 are owned alike), and so do the
/// elements p and p + n of a block of t_i joined as Result::
/// slice_mode_doublet() lays one out (a first part at its element
/// coordinates [L, L + n), the second following on at [L + n, L + 2n));
/// along every other mode, the element lower bounds
std::vector<std::uint64_t> fold_i(std::string_view label,
                                  TA::TiledRange1 const& d) {
  auto c = lower_bounds(d);
  if (!label.starts_with("i_")) return c;
  bool const whole = d == t_i;
  auto const first = static_cast<std::uint64_t>(d.elements_range().first);
  auto const n = static_cast<std::uint64_t>(d.extent()) / 2;
  auto const at = whole ? std::uint64_t{5} : first + n;
  auto const shift = whole ? std::uint64_t{5} : n;
  for (auto& x : c)
    if (x >= at) x -= shift;
  return c;
}

/// an array over \p tr on the process map \p pmap (TiledArray's default if
/// null), every tile nonzero, its elements all different
template <typename ArrayT>
ArrayT make_valued(TA::World& world, TA::TiledRange const& tr,
                   std::shared_ptr<TA::Pmap const> const& pmap) {
  TA::Tensor<float> const norms(tr.tiles_range(), 1.0f);
  ArrayT a(world, tr, TA::SparseShape<float>(norms, tr), pmap);
  for (auto it = a.begin(); it != a.end(); ++it) {
    typename ArrayT::value_type t(it.make_range());
    for (auto const& idx : t.range()) {
      double v = 1.0;
      for (auto const x : idx) v = 0.37 * v + static_cast<double>(x) + 1.0;
      t(idx) = v;
    }
    *it = t;
  }
  world.gop.fence();
  return a;
}

/// an alias of \p arr (detail::alias_tiles()) whose tiles along \p mode,
/// which has an even tile count, are \p arr's with the two halves exchanged
template <typename ArrayT>
ArrayT exchange_halves(ArrayT const& arr, std::size_t mode) {
  auto const& tr = arr.trange();
  sequant::detail::TileAlias map;
  map.tiles.resize(tr.rank());
  map.starts.resize(tr.rank());
  for (std::size_t m = 0; m != tr.rank(); ++m) {
    auto const n = ext(tr.dim(m));
    map.starts[m] = static_cast<std::int64_t>(tr.dim(m).tile(0).first);
    for (std::size_t t = 0; t != n; ++t)
      map.tiles[m].push_back(m != mode ? t : (t + n / 2) % n);
  }
  return sequant::detail::alias_tiles<ArrayT>({&arr, nullptr}, std::move(map));
}

/// whether every tile of \p arr is owned where a KeyedPmap of its modes,
/// keyed on \p is_key and labeled \p labels, puts it (under the rule
/// installed)
template <typename ArrayT>
bool owned_by_key(ArrayT const& arr, bools const& is_key,
                  labels_t const& labels) {
  KeyedPmap const k(arr.world(), dims_of(arr.trange()), is_key, labels);
  for (std::size_t o = 0; o != k.size(); ++o)
    if (arr.pmap()->owner(o) != k.owner(o)) return false;
  return true;
}

/// Installs \p table as the owners of the keys (detail::
/// set_keyed_owner_table()) while the guard lives, and the table installed
/// before it after
class OwnerTableGuard {
 public:
  using table_t = sequant::detail::KeyedOwnerTable;
  explicit OwnerTableGuard(table_t table)
      : saved_(sequant::detail::set_keyed_owner_table(
            std::make_shared<table_t const>(std::move(table)))) {}
  OwnerTableGuard(OwnerTableGuard const&) = delete;
  OwnerTableGuard& operator=(OwnerTableGuard const&) = delete;
  ~OwnerTableGuard() {
    sequant::detail::set_keyed_owner_table(std::move(saved_));
  }

 private:
  std::shared_ptr<table_t const> saved_;
};

/// the key of the tiles whose coordinates along the key modes are \p c
std::uint64_t key_of(std::vector<std::uint64_t> const& c) {
  return sequant::detail::keyed_key(c);
}

/// a flat array and its results
using FlatArray = TA::TSpArrayD;
using FlatResult = sequant::ResultTensorTA<FlatArray>;

using Mode = sequant::detail::KeyedPlacementMode;
using sequant::detail::ScopedKeyedPlacementMode;

/// the modes of the placement by key, one after the other (a Catch2 generator)
Mode any_mode() {
  auto const mode =
      GENERATE(Mode::none, Mode::key_labels, Mode::proto_index_fallback);
  return mode;
}

/// whether values are kept and products placed by key under the mode and the
/// key labels installed
bool switch_on() { return sequant::detail::keyed_placement_in_effect(); }

/// a nested array and its results
using NestedArray = TA::DistArray<tot_tile_t<double>, TA::SparsePolicy>;
using NestedResult = sequant::ResultTensorOfTensorTA<NestedArray>;

/// a nested array over \p tr on the process map \p pmap (TiledArray's default
/// if null), its cells spanning \p inner, every tile nonzero, its elements
/// all different
NestedArray make_nested(TA::World& world, TA::TiledRange const& tr,
                        TA::Range const& inner,
                        std::shared_ptr<TA::Pmap const> const& pmap) {
  TA::Tensor<float> const norms(tr.tiles_range(), 1.0f);
  NestedArray a(world, tr, TA::SparseShape<float>(norms, tr), pmap);
  for (auto it = a.begin(); it != a.end(); ++it) {
    auto const r = it.make_range();
    *it = make_tot_tile<double>(
        r, [&](std::size_t) { return inner; },
        [&](std::size_t o, std::size_t k) {
          double v = 1.0;
          for (auto const x : r.idx(o))
            v = 0.37 * v + static_cast<double>(x) + 1.0;
          return v + 0.01 * static_cast<double>(k);
        });
  }
  world.gop.fence();
  return a;
}

/// the norm of \p a - \p b, two arrays of one layout (collective)
template <typename ArrayT>
double diff_norm(ArrayT const& a, ArrayT const& b, std::string const& annot) {
  REQUIRE(a.trange() == b.trange());
  ArrayT d;
  d(annot) = a(annot) - b(annot);
  a.world().gop.fence();
  return static_cast<double>(TA::norm2(d));
}

/// whether every tile of \p block, the tiles from \p lo on of \p src, is owned
/// where its source tile is
template <typename BlockT, typename SourceT>
bool owned_as_source(BlockT const& block, SourceT const& src,
                     std::vector<std::size_t> const& lo) {
  auto const& bt = block.trange().tiles_range();
  auto const& st = src.trange().tiles_range();
  for (std::size_t o = 0; o != bt.volume(); ++o) {
    auto idx = bt.idx(o);
    for (std::size_t m = 0; m != lo.size(); ++m)
      idx[m] += static_cast<TA::Range::index1_type>(lo[m]);
    if (block.pmap()->owner(o) != src.pmap()->owner(st.ordinal(idx)))
      return false;
  }
  return true;
}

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
    // a dense array asks for their number
    CHECK(p_ijk.known_local_size());
    CHECK(p_ijk.local_size() == n_local);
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
  ScopedKeyedPlacementMode const mode(Mode::proto_index_fallback);
  using sequant::detail::keyed_product_decision;
  using Case = sequant::detail::KeyedProductCase;

  SECTION("equal keys, both operands keyed: slabs and result by key") {
    // I(i_1,i_2,x_1;a_1<i_1,i_2>) =
    //   T(i_1,i_2;a_1<i_1,i_2>,a_2<i_1,i_2>) * B(i_1,i_2,x_1;a_2<i_1,i_2>)
    auto const d = keyed_product_decision("i_1,i_2;a_1i_1i_2,a_2i_1i_2",
                                          "i_1,i_2,x_1;a_2i_1i_2",
                                          "i_1,i_2,x_1;a_1i_1i_2", true, true);
    CHECK((d.result_key == bools{true, true, false}));
    CHECK((d.fused == bools{true, true, false}));
    CHECK((d.any_key == bools{true, true, false}));
    CHECK(d.kind == Case::EqualKey);
    CHECK(d.slabs_by_key);
    CHECK(d.result_by_key);
  }

  SECTION("the same with an operand not keyed: the result by key only") {
    for (auto const& [l, r] : {std::pair{false, false}, std::pair{true, false},
                               std::pair{false, true}}) {
      auto const d = keyed_product_decision("i_1,i_2;a_1i_1i_2,a_2i_1i_2",
                                            "i_1,i_2,x_1;a_2i_1i_2",
                                            "i_1,i_2,x_1;a_1i_1i_2", l, r);
      CHECK((d.result_key == bools{true, true, false}));
      CHECK((d.fused == bools{true, true, false}));
      CHECK((d.any_key == bools{true, true, false}));
      CHECK(d.kind == Case::EqualKeyOperandNotKeyed);
      CHECK_FALSE(d.slabs_by_key);
      CHECK(d.result_by_key);
    }
  }

  SECTION("a contracted key mode of both operands") {
    // I(i_1;a_1<i_1>) = T(i_1,i_2;a_1<i_1>,a_2<i_1,i_2>)
    //                   * B(i_1,i_2;a_2<i_1,i_2>):
    // i_2, a key mode of both operands, is no mode of the result; the key
    // modes that are, i_1, are the result's
    auto const d =
        keyed_product_decision("i_1,i_2;a_1i_1,a_2i_1i_2", "i_1,i_2;a_2i_1i_2",
                               "i_1;a_1i_1", true, true);
    CHECK((d.result_key == bools{true}));
    CHECK((d.fused == bools{true}));
    CHECK((d.any_key == bools{true}));
    CHECK(d.kind == Case::EqualOperandKeysResultFewer);
    CHECK(d.slabs_by_key);
    CHECK(d.result_by_key);
    // a further key mode in one operand only
    auto const e = keyed_product_decision(
        "i_1,i_2;a_1i_1,a_2i_1i_2", "i_1,i_2;a_2i_1", "i_1;a_1i_1", true, true);
    CHECK(e.kind == Case::EqualOperandKeysResultFewer);
    CHECK(e.slabs_by_key);
    // and with an operand not kept by key
    auto const n =
        keyed_product_decision("i_1,i_2;a_1i_1,a_2i_1i_2", "i_1,i_2;a_2i_1i_2",
                               "i_1;a_1i_1", true, false);
    CHECK(n.kind == Case::EqualKeyOperandNotKeyed);
    // the same key modes, a contracted mode that is no key: equal keys
    auto const q = keyed_product_decision(
        "i_1,x_1;a_1i_1,a_2i_1", "i_1,x_1;a_2i_1", "i_1;a_1i_1", true, true);
    CHECK(q.kind == Case::EqualKey);
  }

  SECTION("an operand lacks a key mode of the result") {
    // I(i_1,i_2;a_1<i_1,i_2>) = T(i_1,i_2;a_1<i_1,i_2>,a_2<i_1>)
    //                           * C(i_1;a_2<i_1>)
    auto const d =
        keyed_product_decision("i_1,i_2;a_1i_1i_2,a_2i_1", "i_1;a_2i_1",
                               "i_1,i_2;a_1i_1i_2", true, true);
    CHECK((d.result_key == bools{true, true}));
    CHECK((d.fused == bools{true, false}));
    CHECK((d.any_key == bools{true, true}));
    CHECK(d.kind == Case::OtherKeyedResult);
    CHECK_FALSE(d.slabs_by_key);
    CHECK(d.result_by_key);
  }

  SECTION("a mode of the result that is a key mode of an operand only") {
    // I(i_1,i_2;a_1<i_1>) = T(i_1,i_2;a_1<i_1>,a_2<i_1,i_2>)
    //                       * B(i_1,i_2;a_2<i_1,i_2>)
    auto const d =
        keyed_product_decision("i_1,i_2;a_1i_1,a_2i_1i_2", "i_1,i_2;a_2i_1i_2",
                               "i_1,i_2;a_1i_1", true, true);
    CHECK((d.result_key == bools{true, false}));
    CHECK((d.fused == bools{true, true}));
    CHECK((d.any_key == bools{true, true}));
    CHECK(d.kind == Case::OtherKeyedResult);
    CHECK_FALSE(d.slabs_by_key);
    CHECK(d.result_by_key);
  }

  SECTION("an inner contraction: slabs by key, the flat result not keyed") {
    // E(i_1,i_2) = T(i_1,i_2;a_1<i_1,i_2>) . B(i_1,i_2;a_1<i_1,i_2>)
    // (one operand kept by key is enough)
    for (bool const right_keyed : {false, true}) {
      auto const d =
          keyed_product_decision("i_1,i_2;a_1i_1i_2", "i_1,i_2;a_1i_1i_2",
                                 "i_1,i_2", true, right_keyed);
      CHECK((d.result_key == bools{false, false}));
      CHECK((d.fused == bools{true, true}));
      CHECK((d.any_key == bools{true, true}));
      CHECK(d.kind == Case::NoKeyModes);
      CHECK(d.slabs_by_key);
      CHECK_FALSE(d.result_by_key);
    }
  }

  SECTION("no fused modes: the result by key only") {
    // I(i_1,i_2;a_1<i_1,i_2>) = C(i_1,i_2,x_1;a_1<i_1,i_2>) * d(x_1)
    for (bool const keyed : {false, true}) {
      auto const d = keyed_product_decision("i_1,i_2,x_1;a_1i_1i_2", "x_1",
                                            "i_1,i_2;a_1i_1i_2", keyed, false);
      CHECK(d.kind == Case::OtherKeyedResult);
      CHECK((d.result_key == bools{true, true}));
      CHECK((d.fused == bools{false, false}));
      CHECK((d.any_key == bools{true, true}));
      CHECK_FALSE(d.slabs_by_key);
      CHECK(d.result_by_key);
    }
  }

  SECTION("a key mode that is not fused: no slab map") {
    // R(i_1,i_2,i_3;a_1<i_1,i_2>) = T(i_1,i_2;a_1<i_1,i_2>) * F(i_2,i_3):
    // the key mode i_1 is not fused; the result goes on its key map
    auto const d = keyed_product_decision("i_1,i_2;a_1i_1i_2", "i_2,i_3",
                                          "i_1,i_2,i_3;a_1i_1i_2", true, false);
    CHECK(d.kind == Case::OtherKeyedResult);
    CHECK((d.result_key == bools{true, true, false}));
    CHECK((d.fused == bools{false, true, false}));
    CHECK((d.any_key == bools{true, true, false}));
    CHECK_FALSE(d.slabs_by_key);
    CHECK(d.result_by_key);
  }

  SECTION("no key modes: nothing") {
    // a contraction and a Hadamard product of flat operands
    for (auto const& [l, r, c, fused] :
         {std::tuple{"i_1,a_1", "a_1,i_2", "i_1,i_2", bools{false, false}},
          std::tuple{"i_1,i_2", "i_1,i_2", "i_1,i_2", bools{true, true}}}) {
      for (bool const keyed : {false, true}) {
        auto const d = keyed_product_decision(l, r, c, keyed, keyed);
        CHECK(d.kind == Case::NoKeyModes);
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
                               utf8(L"i↑_1,i↓_1,x_1;a↑_1i↑_1i↓_1"), true, true);
    CHECK((d.result_key == bools{true, true, false}));
    CHECK((d.fused == bools{true, true, false}));
    CHECK((d.any_key == bools{true, true, false}));
    CHECK(d.slabs_by_key);
    CHECK(d.result_by_key);
    // labels that differ by the arrow only, or by a trailing digit: the inner
    // mode depends on i↓_1 and i↑_12, not on i↑_1, which is not fused; the
    // flat operand carries no key modes, so the slabs are not computed by key
    auto const e = keyed_product_decision(
        utf8(L"i↑_1,i↓_1,i↑_12;a↑_1i↓_1i↑_12"), utf8(L"i↓_1,i↑_12"),
        utf8(L"i↑_1,i↓_1,i↑_12;a↑_1i↓_1i↑_12"), true, false);
    CHECK((e.result_key == bools{false, true, true}));
    CHECK((e.fused == bools{false, true, true}));
    CHECK((e.any_key == bools{false, true, true}));
    CHECK(e.kind == Case::OtherKeyedResult);
    CHECK_FALSE(e.slabs_by_key);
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
        "i_1,i_2,x_1;a_1i_1i_2", true, true);
    if (world.size() == 1) {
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
  // a doublet slice reads an alias of the tiles; under the element lower
  // bounds its second part, re-based, has other coordinates than its source
  // tiles, so the alias is not kept by key (see ta_keyed_alias)
  CHECK_FALSE(
      rk->slice_mode_doublet(0, 0, 2, 5)->as<ResultT>().on_keyed_pmap());
  world.gop.fence();
}

TEST_CASE("ta_keyed_tile_coordinates", "[eval][ta][keyed_pmap]") {
  using sequant::detail::keyed_tile_coordinates;
  auto& world = TA::get_default_world();

  SECTION("by default the element lower bounds, else the installed rule") {
    CHECK(keyed_tile_coordinates("i_1", t_i) == lower_bounds(t_i));
    CHECK(keyed_tile_coordinates("", t_a) == lower_bounds(t_a));
    {
      TileCoordinatesGuard const g(fold_i);
      CHECK(keyed_tile_coordinates("i_1", t_i) ==
            std::vector<std::uint64_t>{0, 2, 0, 2});
      CHECK(keyed_tile_coordinates("j_1", t_j) == lower_bounds(t_j));
      CHECK(keyed_tile_coordinates("", t_i) == lower_bounds(t_i));
    }
    // the rule installed before is back
    CHECK(keyed_tile_coordinates("i_1", t_i) == lower_bounds(t_i));
  }

  SECTION("a rule that does not give one coordinate per tile is refused") {
    TileCoordinatesGuard const g([](std::string_view, TA::TiledRange1 const&) {
      return std::vector<std::uint64_t>{0};
    });
    CHECK_THROWS_AS(keyed_tile_coordinates("i_1", t_i), sequant::Exception);
  }

  SECTION("tiles whose coordinates are equal are owned alike") {
    TileCoordinatesGuard const g(fold_i);
    std::vector<TA::TiledRange1> const ijk{t_i, t_j, t_k};
    KeyedPmap const p(world, ijk, bools{true, true, false},
                      labels_t{"i_1", "j_1", "k_1"});
    std::set<std::uint64_t> keys;
    for (std::size_t i = 0; i != ext(t_i) / 2; ++i)
      for (std::size_t j = 0; j != ext(t_j); ++j)
        for (std::size_t k = 0; k != ext(t_k); ++k) {
          auto const o = ord(ijk, {i, j, k});
          auto const o2 = ord(ijk, {i + ext(t_i) / 2, j, k});
          CHECK(p.key(o) == p.key(o2));
          CHECK(p.owner(o) == p.owner(o2));
          keys.insert(p.key(o));
        }
    CHECK(keys.size() == ext(t_i) / 2 * ext(t_j));
    // a joined block of t_i, [2, 5) followed by [7, 10) re-based to [5, 8):
    // its tiles have the keys of the tiles of t_i they hold
    std::vector<TA::TiledRange1> const joined_j{TA::TiledRange1{2, 5, 8}, t_j};
    KeyedPmap const q(world, joined_j, bools{true, true},
                      labels_t{"i_1", "j_1"});
    for (std::size_t j = 0; j != ext(t_j); ++j) {
      CHECK(q.key(ord(joined_j, {0, j})) == p.key(ord(ijk, {1, j, 0})));
      CHECK(q.key(ord(joined_j, {1, j})) == p.key(ord(ijk, {3, j, 0})));
    }
    // an unlabeled mode is keyed by its element lower bounds
    KeyedPmap const u(world, ijk, bools{true, true, false});
    CHECK(u.key(ord(ijk, {0, 0, 0})) != u.key(ord(ijk, {2, 0, 0})));
  }

  SECTION("a map remembers its key modes and labels") {
    KeyedPmap const p(world, {t_i, t_j}, bools{true, false},
                      labels_t{"i_1", "j_1"});
    CHECK((p.is_key() == bools{true, false}));
    CHECK((p.labels() == labels_t{"i_1", "j_1"}));
    KeyedPmap const u(world, {t_i, t_j}, bools{true, false});
    CHECK((u.labels() == labels_t{"", ""}));
  }
}

TEST_CASE("ta_keyed_alias", "[eval][ta][keyed_pmap]") {
  using ArrayT = TA::TSpArrayD;
  using ResultT = sequant::ResultTensorTA<ArrayT>;
  using sequant::eval_result;
  using sequant::ResultPtr;
  using sequant::detail::is_keyed;
  auto& world = TA::get_default_world();
  TA::TiledRange const tr{t_i, t_j, t_k};
  labels_t const labels{"i_1", "j_1", "k_1"};
  bools const ij{true, true, false};
  // a map of tr keyed on is_key, under the rule installed now
  auto const keyed_map = [&](bools const& is_key) {
    return std::make_shared<KeyedPmap const>(world, dims_of(tr), is_key,
                                             labels);
  };
  // the ordinal of the tile of tr whose halves along i are exchanged
  auto const partner = [&](std::size_t o) {
    auto idx = tr.tiles_range().idx(o);
    auto const h = static_cast<TA::Range::index1_type>(ext(t_i) / 2);
    idx[0] = idx[0] < h ? idx[0] + h : idx[0] - h;
    return static_cast<std::size_t>(tr.tiles_range().ordinal(idx));
  };

  SECTION("an alias that exchanges the halves of a key mode") {
    // under a rule that owns the two halves alike: kept by key, every tile
    // where its source tile is
    {
      TileCoordinatesGuard const g(fold_i);
      auto const A = make_valued<ArrayT>(world, tr, keyed_map(ij));
      REQUIRE(is_keyed(A));
      auto const I = exchange_halves(A, 0);
      CHECK(is_keyed(I));
      CHECK(owned_by_key(I, ij, labels));
      for (std::size_t o = 0; o != tr.tiles_range().volume(); ++o)
        CHECK(I.pmap()->owner(o) == A.pmap()->owner(partner(o)));
    }
    // under the element lower bounds the halves are owned apart: the alias
    // asks its source's map, as an alias of an array not kept by key does
    {
      auto const A = make_valued<ArrayT>(world, tr, keyed_map(ij));
      auto const I = exchange_halves(A, 0);
      CHECK_FALSE(is_keyed(I));
      for (std::size_t o = 0; o != tr.tiles_range().volume(); ++o)
        CHECK(I.pmap()->owner(o) == A.pmap()->owner(partner(o)));
    }
    {
      TileCoordinatesGuard const g(fold_i);
      auto const A = make_valued<ArrayT>(world, tr, nullptr);
      CHECK_FALSE(is_keyed(exchange_halves(A, 0)));
    }
  }

  SECTION("an alias that exchanges the halves of a mode that is no key") {
    bools const j_only{false, true, false};
    auto const A = make_valued<ArrayT>(world, tr, keyed_map(j_only));
    auto const I = exchange_halves(A, 0);
    CHECK(is_keyed(I));
    CHECK(owned_by_key(I, j_only, labels));
  }

  SECTION("a doublet slice") {
    TileCoordinatesGuard const g(fold_i);
    auto const A = make_valued<ArrayT>(world, tr, keyed_map(ij));
    ResultPtr const rA = eval_result<ResultT>(A);
    for (auto const& [lo, hi] :
         {std::pair{0, 2}, std::pair{2, 5}, std::pair{0, 5}}) {
      INFO("the doublet slice [" << lo << ", " << hi << ") + [" << lo + 5
                                 << ", " << hi + 5 << ")");
      CHECK(
          rA->slice_mode_doublet(0, lo, hi, 5)->as<ResultT>().on_keyed_pmap());
      sequant::detail::ArrayView<double> v;
      auto const S = sequant::detail::doublet_alias(A, v, 0, lo, hi, 5, "test");
      CHECK(is_keyed(S));
      CHECK(owned_by_key(S, ij, labels));
    }
  }

  SECTION("products that read the aliases give the same numbers placed") {
    // C(i,j,a) = L(i,j,k) R(i,j,k,a), computed on the maps
    // keyed_product_placement() builds for it (the result over (i,j,a), the
    // slabs over (i,j), keyed on (i,j)) and on TiledArray's own; R is not
    // kept by key
    TileCoordinatesGuard const g(fold_i);
    auto const A = make_valued<ArrayT>(world, tr, keyed_map(ij));
    auto const R =
        make_valued<ArrayT>(world, TA::TiledRange{t_i, t_j, t_k, t_a}, nullptr);
    auto const product = [&](ArrayT const& L, ArrayT const& Rr, bool placed) {
      sequant::detail::KeyedProductPlacement place;
      if (placed) {
        std::vector<TA::TiledRange1> const res{
            L.trange().dim(0), L.trange().dim(1), Rr.trange().dim(3)};
        place.result_pmap = std::make_shared<KeyedPmap const>(
            world, res, bools{true, true, false},
            labels_t{"i_1", "j_1", "a_1"});
        place.slab_pmap = std::make_shared<KeyedPmap const>(
            world, std::vector<TA::TiledRange1>{res[0], res[1]},
            bools{true, true}, labels_t{"i_1", "j_1"});
      }
      ArrayT C;
      C("i,j,a") = sequant::detail::place_product_by_key(
          L("i,j,k") * Rr("i,j,k,a"), place);
      world.gop.fence();
      return C;
    };
    auto const check = [&](ArrayT const& L, ArrayT const& Rr) {
      auto const placed = product(L, Rr, true);
      auto const plain = product(L, Rr, false);
      REQUIRE(placed.trange() == plain.trange());
      // the result is left where its key puts it
      CHECK(owned_by_key(placed, bools{true, true, false},
                         labels_t{"i_1", "j_1", "a_1"}));
      ArrayT d;
      d("i,j,a") = placed("i,j,a") - plain("i,j,a");
      world.gop.fence();
      auto const n = TA::norm2(plain);
      CHECK(n > 0);
      CHECK(TA::norm2(d) <= 1e-12 * n);
    };
    // an operand read as an alias that exchanges the halves of i
    {
      auto const I = exchange_halves(A, 0);
      REQUIRE(is_keyed(I));
      check(I, R);
    }
    // both operands doublet slices along i
    for (auto const& [lo, hi] : {std::pair{0, 2}, std::pair{2, 5}}) {
      INFO("the doublet slice [" << lo << ", " << hi << ") + [" << lo + 5
                                 << ", " << hi + 5 << ")");
      sequant::detail::ArrayView<double> v, w;
      auto const S = sequant::detail::doublet_alias(A, v, 0, lo, hi, 5, "test");
      auto const T = sequant::detail::doublet_alias(R, w, 0, lo, hi, 5, "test");
      REQUIRE(is_keyed(S));
      check(S, T);
    }
  }
  world.gop.fence();
}

TEST_CASE("ta_keyed_owner_table", "[eval][ta][keyed_pmap]") {
  using sequant::detail::is_keyed;
  using sequant::detail::keyed_key;
  using table_t = OwnerTableGuard::table_t;
  auto& world = TA::get_default_world();
  auto const P = nranks(world);
  std::vector<TA::TiledRange1> const ijk{t_i, t_j, t_k};
  bools const ij{true, true, false};
  KeyedPmap const hashed(world, ijk, ij);
  auto const ci = lower_bounds(t_i), cj = lower_bounds(t_j);

  SECTION("the key of a list of coordinates is the key of the tile") {
    for (std::size_t i = 0; i != ext(t_i); ++i)
      for (std::size_t j = 0; j != ext(t_j); ++j) {
        CHECK(key_of({ci[i], cj[j]}) == hashed.key(ord(ijk, {i, j, 1})));
        CHECK(key_of({cj[j], ci[i]}) == key_of({ci[i], cj[j]}));
      }
  }

  // a table that names every owner but those of the keys (i, 1), another
  // rank than the hash does; ranks past the last one wrap around
  auto const named = [&](std::size_t i, std::size_t j) {
    return hashed.owner(ord(ijk, {i, j, 0})) + 1 + (i % 2) * P;
  };
  table_t table;
  for (std::size_t i = 0; i != ext(t_i); ++i)
    table.emplace(key_of({ci[i], cj[0]}), named(i, 0));

  SECTION("the owners follow the table, a missing key the hash") {
    CHECK(sequant::detail::installed_keyed_owner_table() == nullptr);
    {
      OwnerTableGuard const g(table);
      REQUIRE(sequant::detail::installed_keyed_owner_table() != nullptr);
      CHECK(*sequant::detail::installed_keyed_owner_table() == table);
      KeyedPmap const p(world, ijk, ij);
      std::vector<TA::TiledRange1> const jai{t_j, t_a, t_i};
      KeyedPmap const q(world, jai, bools{true, false, true});
      for (std::size_t i = 0; i != ext(t_i); ++i)
        for (std::size_t k = 0; k != ext(t_k); ++k) {
          auto const o = ord(ijk, {i, 0, k}), o1 = ord(ijk, {i, 1, k});
          CHECK(p.key(o) == hashed.key(o));
          CHECK(p.owner(o) == named(i, 0) % P);
          CHECK(p.owner(o1) == hashed.owner(o1));
          bool const mine =
              p.owner(o) == static_cast<std::size_t>(world.rank());
          CHECK(p.is_local(o) == mine);
          // an array of the same key modes and other ones agrees
          for (std::size_t a = 0; a != ext(t_a); ++a) {
            CHECK(q.owner(ord(jai, {0, a, i})) == p.owner(o));
            CHECK(q.owner(ord(jai, {1, a, i})) == p.owner(o1));
          }
        }
    }
    // cleared
    CHECK(sequant::detail::installed_keyed_owner_table() == nullptr);
    KeyedPmap const p(world, ijk, ij);
    for (std::size_t o = 0; o != p.size(); ++o)
      CHECK(p.owner(o) == hashed.owner(o));
  }

  SECTION("a map keeps the table it was made with") {
    std::vector<std::size_t> before;
    std::unique_ptr<KeyedPmap const> p;
    {
      OwnerTableGuard const g(table);
      p = std::make_unique<KeyedPmap const>(world, ijk, ij);
      for (std::size_t o = 0; o != p->size(); ++o)
        before.push_back(p->owner(o));
      OwnerTableGuard const other(
          table_t{{key_of({ci[0], cj[0]}), named(0, 0) + 1}});
      KeyedPmap const q(world, ijk, ij);
      CHECK(q.owner(0) == (named(0, 0) + 1) % P);
      for (std::size_t o = 0; o != p->size(); ++o)
        CHECK(p->owner(o) == before[o]);
    }
    for (std::size_t o = 0; o != p->size(); ++o)
      CHECK(p->owner(o) == before[o]);
  }

  SECTION("an alias of an array kept by key is kept by key") {
    TA::TiledRange const tr{t_i, t_j, t_k};
    bools const j_only{false, true, false};
    std::optional<OwnerTableGuard> g(
        std::in_place, table_t{{key_of({cj[0]}), 1}, {key_of({cj[1]}), 2}});
    auto const A = make_valued<FlatArray>(
        world, tr, std::make_shared<KeyedPmap const>(world, ijk, j_only));
    for (bool const installed : {true, false}) {
      // also once the table is gone: the alias takes its source's
      if (!installed) g.reset();
      auto const I = exchange_halves(A, 0);
      CHECK(is_keyed(I));
      for (std::size_t o = 0; o != I.pmap()->size(); ++o)
        CHECK(I.pmap()->owner(o) ==
              (tr.tiles_range().idx(o)[1] == 0 ? 1u : 2u) % P);
    }
    world.gop.fence();
  }
}

TEST_CASE("ta_keyed_block_reads", "[eval][ta][keyed_pmap]") {
  ScopedKeyedPlacementMode const mode(any_mode());
  using sequant::eval_result;
  using sequant::ResultPtr;
  using sequant::detail::is_keyed;
  auto& world = TA::get_default_world();
  TA::TiledRange const tr{t_i, t_j, t_k};
  labels_t const labels{"i_1", "j_1", "k_1"};
  bools const ij{true, true, false};
  std::string const ann = "p,q,r";
  using DiskArrayT = TA::DiskArray<TA::Tensor<double>, TA::SparsePolicy>;
  using OnDisk = sequant::ResultOnDiskTA<FlatResult, FlatArray>;
  using Lazy = sequant::ResultLazyTA<FlatResult, FlatArray, DiskArrayT>;

  for (auto const& [keyed, fold] :
       {std::pair{true, false}, std::pair{true, true},
        std::pair{false, false}}) {
    // the element lower bounds are the rule under which a block of a key mode
    // keeps its keys, fold_i the one under which a doublet block does
    std::optional<TileCoordinatesGuard> g;
    if (fold) g.emplace(fold_i);
    auto const A = make_valued<FlatArray>(
        world, tr,
        keyed
            ? std::make_shared<KeyedPmap const>(world, dims_of(tr), ij, labels)
            : nullptr);
    DiskArrayT D;
    D(ann) = A(ann);
    world.gop.fence();
    REQUIRE(is_keyed(D) == keyed);
    // TiledArray's disk tiles evaluate when read: an array of them is a lazy
    // array too
    for (ResultPtr const& v :
         {eval_result<OnDisk>(D, ann), eval_result<Lazy>(D, ann)}) {
      INFO((v->is_lazy() ? "lazy" : "on disk")
           << ", keyed = " << keyed << ", fold = " << fold);
      // tiles [1, 3) of the key mode i, tile 1 of the other mode k
      auto const si = v->slice_mode(0, 2, 7);
      auto const sk = v->slice_mode(2, 4, 8);
      CHECK(si->as<FlatResult>().on_keyed_pmap() ==
            (keyed && !fold && switch_on()));
      CHECK(sk->as<FlatResult>().on_keyed_pmap() == (keyed && switch_on()));
      CHECK(owned_as_source(si->get<FlatArray>(), D, {1, 0, 0}));
      CHECK(owned_as_source(sk->get<FlatArray>(), D, {0, 0, 1}));
      CHECK(
          diff_norm(
              si->get<FlatArray>(),
              eval_result<FlatResult>(A)->slice_mode(0, 2, 7)->get<FlatArray>(),
              ann) == 0.0);
      // doublet slices: the tiles 1 and 3 of i joined, and all of them (the
      // rule misreads the halves, read as blocks of their own, not the whole)
      for (auto const& [lo, hi] : {std::pair{2, 5}, std::pair{0, 5}}) {
        auto const sd = v->slice_mode_doublet(0, lo, hi, 5);
        CHECK(sd->as<FlatResult>().on_keyed_pmap() ==
              (keyed && (fold || lo == 0) && switch_on()));
        if (keyed && fold && switch_on())
          CHECK(owned_by_key(sd->get<FlatArray>(), ij, labels));
        auto const ref =
            eval_result<FlatResult>(A)->slice_mode_doublet(0, lo, hi, 5);
        CHECK(diff_norm(sd->get<FlatArray>(), ref->get<FlatArray>(), ann) ==
              0.0);
      }
      // the whole value stays where it is stored
      CHECK(v->in_memory()->as<FlatResult>().on_keyed_pmap() == keyed);
    }
  }

  SECTION("nested") {
    using NestedDisk = TA::DiskArray<tot_tile_t<double>, TA::SparsePolicy>;
    auto const A = make_nested(
        world, tr, TA::Range{2, 3},
        std::make_shared<KeyedPmap const>(world, dims_of(tr), ij, labels));
    std::string const nann = "p,q,r;a,b";
    NestedDisk D;
    D(nann) = A(nann);
    world.gop.fence();
    ResultPtr const v =
        eval_result<sequant::ResultOnDiskTA<NestedResult, NestedArray>>(D,
                                                                        nann);
    auto const s = v->slice_mode(0, 2, 7);
    CHECK(s->as<NestedResult>().on_keyed_pmap() == switch_on());
    CHECK(owned_as_source(s->get<NestedArray>(), D, {1, 0, 0}));
  }

  SECTION("under a rule that moves the block's keys: on the source's ranks") {
    // a rule that is not consistent for blocks: the tile index, not the
    // element coordinates
    TileCoordinatesGuard const bad(
        [](std::string_view, TA::TiledRange1 const& d) {
          std::vector<std::uint64_t> c(ext(d));
          for (std::size_t t = 0; t != c.size(); ++t) c[t] = t;
          return c;
        });
    auto const A = make_valued<FlatArray>(
        world, tr,
        std::make_shared<KeyedPmap const>(world, dims_of(tr), ij, labels));
    DiskArrayT D;
    D(ann) = A(ann);
    world.gop.fence();
    auto const s = eval_result<OnDisk>(D, ann)->slice_mode(0, 2, 7);
    CHECK_FALSE(s->as<FlatResult>().on_keyed_pmap());
    CHECK(owned_as_source(s->get<FlatArray>(), D, {1, 0, 0}));
  }
  world.gop.fence();
}

TEST_CASE("ta_keyed_zero_destinations", "[eval][ta][keyed_pmap]") {
  ScopedKeyedPlacementMode const mode(any_mode());
  using sequant::Index;
  using sequant::ResultPtr;
  using sequant::detail::is_keyed;
  using NestedDisk = TA::DiskArray<tot_tile_t<double>, TA::SparsePolicy>;
  using FlatDisk = TA::DiskArray<TA::Tensor<double>, TA::SparsePolicy>;
  auto& world = TA::get_default_world();
  auto const ibr = sequant::get_default_context().index_basis_registry();
  auto const bk = [&](wchar_t const* l) {
    return std::wstring(ibr->retrieve_space(l).base_key());
  };
  std::map<std::wstring, TA::TiledRange1> const m{
      {bk(L"i"), t_i}, {bk(L"a"), t_a}, {bk(L"x"), t_k}};
  Index const i1(L"i_1"), i2(L"i_2"), x1(L"x_1");
  // i_1, i_2 are the key modes of (i_1, x_1, i_2; a_1<i_1, i_2>)
  sequant::container::vector<Index> const nested{i1, x1, i2,
                                                 Index(L"a_1", {i1, i2})};
  sequant::container::vector<Index> const flat{i1, x1, i2};
  std::vector<TA::TiledRange1> const dims{t_i, t_k, t_i};
  bools const key{true, false, true};
  labels_t const labels{"i_1", "x_1", "i_2"};
  auto const default_map =
      TA::SparsePolicy::default_pmap(world, ext(t_i) * ext(t_k) * ext(t_i));
  auto const same_owners = [](TA::Pmap const& p, TA::Pmap const& q) {
    if (p.size() != q.size()) return false;
    for (std::size_t o = 0; o != p.size(); ++o)
      if (p.owner(o) != q.owner(o)) return false;
    return true;
  };

  SECTION("no map given: by key if there are key modes") {
    // also when the application's factory leaves the choice
    for (bool const with_factory : {false, true}) {
      auto const aops = sequant::make_ta_array_ops<FlatArray, NestedArray>(
          m, world, {},
          with_factory
              ? sequant::ZeroPmapFactory(
                    [](TA::World&, TA::TiledRange const&,
                       sequant::container::vector<Index> const&)
                        -> std::shared_ptr<TA::Pmap const> { return nullptr; })
              : sequant::ZeroPmapFactory{});
      ResultPtr const z = aops.make_zeros(nested);
      ResultPtr const zd = aops.make_zeros_on_disk(nested);
      auto const& a = z->get<NestedArray>();
      auto const& d = zd->get<NestedDisk>();
      CHECK(is_keyed(a) == switch_on());
      CHECK(is_keyed(d) == switch_on());
      if (switch_on()) {
        CHECK(owned_by_key(a, key, labels));
        CHECK(owned_by_key(d, key, labels));
      } else {
        CHECK(same_owners(*a.pmap(), *default_map));
        CHECK(same_owners(*d.pmap(), *default_map));
      }
      // a value never written to is read as a zero kept as it is
      CHECK(zd->in_memory()->as<NestedResult>().on_keyed_pmap() == switch_on());
      CHECK(is_keyed(zd->slice_mode(0, 2, 7)->get<NestedArray>()) ==
            switch_on());
      // without key modes: the default map
      ResultPtr const f = aops.make_zeros(flat);
      ResultPtr const fd = aops.make_zeros_on_disk(flat);
      CHECK_FALSE(is_keyed(f->get<FlatArray>()));
      CHECK_FALSE(is_keyed(fd->get<FlatDisk>()));
      CHECK(same_owners(*f->get<FlatArray>().pmap(), *default_map));
      CHECK(same_owners(*fd->get<FlatDisk>().pmap(), *default_map));
    }
  }

  SECTION("the application's map") {
    auto const P = nranks(world);
    auto const owner = [P](std::size_t o) { return (o / 3 + 1) % P; };
    auto const aops = sequant::make_ta_array_ops<FlatArray, NestedArray>(
        m, world, {},
        [&](TA::World& w, TA::TiledRange const& tr,
            sequant::container::vector<Index> const&) {
          auto const n = tr.tiles_range().volume();
          std::size_t n_local = 0;
          for (std::size_t o = 0; o != n; ++o)
            if (owner(o) == static_cast<std::size_t>(w.rank())) ++n_local;
          return std::shared_ptr<TA::Pmap const>(
              std::make_shared<TA::detail::UserPmap>(w, n, n_local, owner));
        });
    ResultPtr const z = aops.make_zeros(nested);
    ResultPtr const zd = aops.make_zeros_on_disk(nested);
    CHECK_FALSE(is_keyed(z->get<NestedArray>()));
    CHECK_FALSE(is_keyed(zd->get<NestedDisk>()));
    for (std::size_t o = 0; o != default_map->size(); ++o) {
      CHECK(z->get<NestedArray>().pmap()->owner(o) == owner(o));
      CHECK(zd->get<NestedDisk>().pmap()->owner(o) == owner(o));
    }
  }
}

TEST_CASE("ta_keyed_views_and_sums", "[eval][ta][keyed_pmap]") {
  ScopedKeyedPlacementMode const mode(any_mode());
  using sequant::eval_result;
  using sequant::ResultPtr;
  using sequant::detail::is_keyed;
  auto& world = TA::get_default_world();
  TA::TiledRange const tr{t_i, t_j, t_k};
  labels_t const labels{"i_1", "j_1", "k_1"}, jik{"j_1", "i_1", "k_1"};
  bools const ij{true, true, false};
  bools const i_only{true, false, false}, i_second{false, true, false};
  auto const map_of = [&](bools const& key) {
    return std::make_shared<KeyedPmap const>(world, dims_of(tr), key, labels);
  };
  auto const annot3 = [](std::string l, std::string r, std::string c) {
    return std::array<std::any, 3>{std::move(l), std::move(r), std::move(c)};
  };

  auto const check = [&]<typename ResultT, typename ArrayT>(
                         ResultT const*, ArrayT const& K, ArrayT const& N,
                         ArrayT const& S, std::string const& in) {
    // K keyed on (i, j), S keyed on i alone, N not kept by key
    ResultPtr const k = eval_result<ResultT>(K), n = eval_result<ResultT>(N),
                    s = eval_result<ResultT>(S);
    bool const on = switch_on();
    // materialized blocks: of a key mode, of the other mode; a clone; a
    // relabeled value, whose key modes move
    CHECK(is_keyed(k->slice_mode(0, 2, 7)->template get<ArrayT>()) == on);
    CHECK(is_keyed(k->slice_mode(2, 4, 8)->template get<ArrayT>()) == on);
    CHECK(is_keyed(k->slice_mode(0, 2, 7)->clone()->template get<ArrayT>()) ==
          on);
    CHECK_FALSE(is_keyed(n->slice_mode(0, 2, 7)->template get<ArrayT>()));
    if (on) {
      CHECK(owned_as_source(k->slice_mode(0, 2, 7)->template get<ArrayT>(), K,
                            {1, 0, 0}));
      CHECK(owned_as_source(k->slice_mode(2, 4, 8)->template get<ArrayT>(), K,
                            {0, 0, 1}));
      auto const r = s->permute(annot2("i,j,k" + in, "j,i,k" + in));
      CHECK(owned_by_key(r->template get<ArrayT>(), i_second, jik));
      auto const rb =
          s->permute(annot2("i,j,k" + in, "j,i,k" + in))->slice_mode(1, 2, 7);
      CHECK(owned_by_key(rb->template get<ArrayT>(), i_second, jik));
    }
    // on disk
    CHECK(k->slice_mode(0, 2, 7)
              ->on_disk()
              ->in_memory()
              ->template as<ResultT>()
              .on_keyed_pmap() == on);
    // sums whose left operand is a block view
    auto const ann = "i,j,k" + in;
    auto const kb = k->slice_mode(0, 2, 7), nb = n->slice_mode(0, 2, 7);
    auto const kn = kb->sum(*nb, annot3(ann, ann, ann));
    auto const nk = nb->sum(*kb, annot3(ann, ann, ann));
    auto const nn = nb->sum(*nb, annot3(ann, ann, ann));
    CHECK(kn->template as<ResultT>().on_keyed_pmap() == on);
    CHECK(nk->template as<ResultT>().on_keyed_pmap() == on);
    CHECK_FALSE(nn->template as<ResultT>().on_keyed_pmap());
    CHECK(diff_norm(kn->template get<ArrayT>(), nn->template get<ArrayT>(),
                    ann) == 0.0);
    CHECK(diff_norm(nk->template get<ArrayT>(), nn->template get<ArrayT>(),
                    ann) == 0.0);
    // the sum laid out in another mode order
    auto const sb = s->slice_mode(0, 2, 7);
    auto const p = sb->sum(*nb, annot3(ann, ann, "j,i,k" + in));
    if (on) CHECK(owned_by_key(p->template get<ArrayT>(), i_second, jik));
    CHECK(diff_norm(
              p->template get<ArrayT>(),
              nn->permute(annot2(ann, "j,i,k" + in))->template get<ArrayT>(),
              ann) == 0.0);
  };

  SECTION("flat") {
    check(static_cast<FlatResult const*>(nullptr),
          make_valued<FlatArray>(world, tr, map_of(ij)),
          make_valued<FlatArray>(world, tr, nullptr),
          make_valued<FlatArray>(world, tr, map_of(i_only)), std::string{});
  }
  SECTION("nested") {
    TA::Range const inner{2, 3};
    check(static_cast<NestedResult const*>(nullptr),
          make_nested(world, tr, inner, map_of(ij)),
          make_nested(world, tr, inner, nullptr),
          make_nested(world, tr, inner, map_of(i_only)), std::string{";a,b"});
  }
  SECTION("slice_array_over_mode") {
    auto const K = make_valued<FlatArray>(world, tr, map_of(ij));
    auto const s = sequant::slice_array_over_mode(K, 0, 1, 3);
    CHECK(is_keyed(s) == switch_on());
    if (switch_on()) CHECK(owned_as_source(s, K, {1, 0, 0}));
  }
  SECTION("a destination sized after a value kept by key") {
    ResultPtr const k = eval_result<NestedResult>(
        make_nested(world, tr, TA::Range{2, 3}, map_of(ij)));
    auto const z = k->slice_mode(0, 2, 7)->pre_sized_zeros_over_mode(0, *k, 0);
    CHECK(z->as<NestedResult>().on_keyed_pmap() == switch_on());
    CHECK(z->as<NestedResult>().logical_trange() == tr);
  }
  world.gop.fence();
}

TEST_CASE("ta_keyed_copy", "[eval][ta][keyed_pmap]") {
  ScopedKeyedPlacementMode const mode(any_mode());
  using sequant::detail::is_keyed;
  using sequant::detail::to_keyed_pmap;
  auto& world = TA::get_default_world();
  TA::TiledRange const tr{t_i, t_j, t_k};
  TA::Range const inner{2, 3};
  std::string const ann = "i_1,j_1,k_1;a_1i_1j_1,b_1i_1j_1";
  labels_t const labels{"i_1", "j_1", "k_1"};
  bools const ij{true, true, false};

  auto const N = make_nested(world, tr, inner, nullptr);
  auto const K = to_keyed_pmap(N, ann);
  CHECK(is_keyed(K) == switch_on());
  CHECK((K.id() == N.id()) == !switch_on());
  if (switch_on()) CHECK(owned_by_key(K, ij, labels));
  CHECK(diff_norm(K, N, ann) == 0.0);
  // already kept by key
  CHECK(to_keyed_pmap(K, ann).id() == K.id());
  // kept by key, but not of the key modes the annotation gives
  auto const I =
      make_nested(world, tr, inner,
                  std::make_shared<KeyedPmap const>(
                      world, dims_of(tr), bools{true, false, false}, labels));
  if (switch_on()) CHECK(owned_by_key(to_keyed_pmap(I, ann), ij, labels));
  // no key modes: inner modes that depend on none of the outer ones, a flat
  // array
  CHECK(to_keyed_pmap(N, "i_1,j_1,k_1;a_1,b_1").id() == N.id());
  auto const F = make_valued<FlatArray>(world, tr, nullptr);
  CHECK(to_keyed_pmap(F, "i_1,j_1,k_1").id() == F.id());
  world.gop.fence();
}

TEST_CASE("ta_keyed_products", "[eval][ta][keyed_pmap]") {
  ScopedKeyedPlacementMode const mode(any_mode());
  // C(i,j,x;a<i,j>) = L(i,j;a<i,j>,b<i,j>) * R(i,j,x;b<i,j>)
  using sequant::DeNest;
  using sequant::eval_result;
  using sequant::ResultPtr;
  using sequant::detail::keyed_product_counts;
  auto& world = TA::get_default_world();
  auto const uniform = [](std::size_t n, std::size_t tile) {
    std::vector<std::size_t> b;
    for (std::size_t x = 0; x <= n; x += tile) b.push_back(x);
    return TA::TiledRange1(b.begin(), b.end());
  };
  auto const o = uniform(16, 2), x = uniform(64, 16);
  TA::TiledRange const ltr{o, o}, rtr{o, o, x};
  std::string const la = "i_1,i_2;a_1i_1i_2,b_1i_1i_2",
                    ra = "i_1,i_2,x_1;b_1i_1i_2", ca = "i_1,i_2,x_1;a_1i_1i_2";
  std::array<std::any, 3> const annot{la, ra, ca};
  labels_t const labels{"i_1", "i_2", "x_1"};
  bools const key{true, true, false};
  std::size_t constexpr n = 24;
  TA::Range const lin{n, n}, rin{n};
  bool const placed = switch_on() && world.size() > 1;

  auto const L0 = make_nested(world, ltr, lin, nullptr);
  auto const R0 = make_nested(world, rtr, rin, nullptr);
  auto const L = make_nested(
      world, ltr, lin,
      std::make_shared<KeyedPmap const>(world, dims_of(ltr), bools{true, true},
                                        labels_t{"i_1", "i_2"}));
  auto const R = make_nested(
      world, rtr, rin,
      std::make_shared<KeyedPmap const>(world, dims_of(rtr), key, labels));
  double const operand_bytes =
      sizeof(double) * (16. * 16 * n * n + 16. * 16 * 64 * n);
  // every rank owns tiles of the result
  {
    KeyedPmap const p(world, dims_of(rtr), key, labels);
    std::set<std::size_t> owners;
    for (std::size_t t = 0; t != p.size(); ++t) owners.insert(p.owner(t));
    REQUIRE(owners.size() == nranks(world));
  }

  // the bytes the ranks send each other as active messages while f runs
  auto const sent_by = [&](auto&& f) {
    world.gop.fence();
    auto const before = madness::RMI::get_stats().nbyte_sent;
    f();
    world.gop.fence();
    double sent =
        static_cast<double>(madness::RMI::get_stats().nbyte_sent - before);
    world.gop.sum(sent);
    return sent;
  };
  NestedArray plain;
  double const sent_plain = sent_by([&] {
    // the product as the backend emits it with placement by key disabled
    plain(ca) = L0(la) * R0(ra);
  });
  if (world.size() > 1) CHECK(sent_plain > 0.2 * operand_bytes);

  auto const product = [&](NestedArray const& l, NestedArray const& r) {
    return eval_result<NestedResult>(l)->prod(*eval_result<NestedResult>(r),
                                              annot, DeNest::False);
  };

  SECTION("equal keys, both operands kept by key: nothing is sent") {
    keyed_product_counts(true);
    ResultPtr c;
    double const sent = sent_by([&] { c = product(L, R); });
    INFO("sent " << sent << " of " << operand_bytes << " operand bytes ("
                 << sent_plain << " with placement by key disabled)");
    auto const& C = c->get<NestedArray>();
    CHECK(diff_norm(C, plain, ca) <= 1e-12 * TA::norm2(plain));
    if (placed) {
      CHECK(c->as<NestedResult>().on_keyed_pmap());
      CHECK(owned_by_key(C, key, labels));
      CHECK(sent <= 0.01 * operand_bytes);
    }
    auto const counts = keyed_product_counts();
    CHECK(counts.equal_key == (placed ? 1 : 0));
    CHECK(counts.equal_operand_keys_result_fewer == 0);
    CHECK(counts.equal_key_operand_not_keyed == 0);
    CHECK(counts.other_keyed_result == 0);
    CHECK(counts.no_key_modes == 0);
    // reading with a reset returns the counts and clears them
    CHECK(keyed_product_counts(true).equal_key == counts.equal_key);
    CHECK(keyed_product_counts().equal_key == 0);
  }

  SECTION("equal keys, an operand not kept by key: the result is") {
    for (auto const& [l, r] :
         {std::pair{&L0, &R0}, std::pair{&L, &R0}, std::pair{&L0, &R}}) {
      keyed_product_counts(true);
      auto const c = product(*l, *r);
      auto const& C = c->get<NestedArray>();
      CHECK(diff_norm(C, plain, ca) <= 1e-12 * TA::norm2(plain));
      if (placed) CHECK(owned_by_key(C, key, labels));
      auto const counts = keyed_product_counts();
      CHECK(counts.equal_key == 0);
      CHECK(counts.equal_key_operand_not_keyed == (placed ? 1 : 0));
    }
  }

  SECTION("other products") {
    keyed_product_counts(true);
    // a flat operand with a fused mode: C(i,j,x;a) = R(i,j,x;a) * F(j,x)
    auto const F = make_valued<FlatArray>(world, TA::TiledRange{o, x}, nullptr);
    std::string const fr = "i_1,i_2,x_1;a_1i_1i_2", ff = "i_2,x_1";
    auto const c = eval_result<NestedResult>(R)->prod(
        *eval_result<FlatResult>(F), std::array<std::any, 3>{fr, ff, fr},
        DeNest::False);
    NestedArray ref;
    ref(fr) = R0(fr) * F(ff);
    CHECK(diff_norm(c->get<NestedArray>(), ref, fr) <= 1e-12 * TA::norm2(ref));
    if (placed) CHECK(owned_by_key(c->get<NestedArray>(), key, labels));
    // no key modes: an inner contraction, a flat product
    std::string const rr = "i_1,i_2,x_1;a_1i_1i_2";
    auto const e = eval_result<NestedResult>(R)->prod(
        *eval_result<NestedResult>(R),
        std::array<std::any, 3>{rr, rr, std::string("i_1,i_2,x_1")},
        DeNest::True);
    CHECK(e->is<FlatResult>());
    auto const f = eval_result<FlatResult>(F)->prod(
        *eval_result<FlatResult>(F),
        std::array<std::any, 3>{std::string("i_1,x_1"), std::string("i_2,x_1"),
                                std::string("i_1,i_2")},
        DeNest::False);
    CHECK_FALSE(f->as<FlatResult>().on_keyed_pmap());
    auto const counts = keyed_product_counts(true);
    CHECK(counts.other_keyed_result == (placed ? 1 : 0));
    CHECK(counts.no_key_modes == (placed ? 2 : 0));
    CHECK(counts.equal_key == 0);
    CHECK(counts.equal_key_operand_not_keyed == 0);
  }
  world.gop.fence();
}

TEST_CASE("ta_keyed_placement_mode", "[eval][ta][keyed_pmap]") {
  using sequant::detail::installed_keyed_placement_mode;
  using sequant::detail::keyed_placement_in_effect;
  using sequant::detail::keyed_product_decision;
  using sequant::detail::keyed_product_placement;
  using sequant::detail::keyed_product_placement_enabled;
  using sequant::detail::moves_operands_to_owners;
  using sequant::detail::ScopedKeyLabels;
  using Case = sequant::detail::KeyedProductCase;
  auto& world = TA::get_default_world();
  TA::TiledRange const ltr{t_i, t_j}, rtr{t_i, t_j, t_k};
  std::string const l = "i_1,i_2;a_1i_1i_2,a_2i_1i_2",
                    r = "i_1,i_2,x_1;a_2i_1i_2", c = "i_1,i_2,x_1;a_1i_1i_2";

  SECTION("a scope installs a mode and restores the one before") {
    CHECK(installed_keyed_placement_mode() == Mode::none);
    CHECK_FALSE(keyed_product_placement_enabled());
    {
      ScopedKeyedPlacementMode const outer(Mode::key_labels);
      CHECK(keyed_product_placement_enabled());
      {
        ScopedKeyedPlacementMode const inner(Mode::none);
        CHECK_FALSE(keyed_product_placement_enabled());
        ScopedKeyedPlacementMode const innermost(Mode::proto_index_fallback);
        CHECK(installed_keyed_placement_mode() == Mode::proto_index_fallback);
      }
      CHECK(installed_keyed_placement_mode() == Mode::key_labels);
    }
    CHECK(installed_keyed_placement_mode() == Mode::none);
  }

  SECTION("nothing is requested with the mode none, nor without key labels") {
    for (auto const& [m, labeled] :
         {std::pair{Mode::none, false}, std::pair{Mode::none, true},
          std::pair{Mode::key_labels, false}}) {
      ScopedKeyedPlacementMode const scope(m);
      std::optional<ScopedKeyLabels> labels;
      if (labeled) labels.emplace(sequant::detail::KeyLabels{"i_1", "i_2"});
      CHECK_FALSE(keyed_placement_in_effect());
      auto const d = keyed_product_decision(l, r, c, true, true);
      CHECK(d.kind == Case::NoKeyModes);
      CHECK_FALSE(d.result_by_key);
      CHECK_FALSE(d.slabs_by_key);
      CHECK((d.result_key == bools{false, false, false}));
      CHECK((d.any_key == bools{false, false, false}));
      CHECK((d.fused == bools{true, true, false}));
      (void)sequant::detail::keyed_product_counts(true);
      auto const place =
          keyed_product_placement(world, ltr, l, rtr, r, c, true, true);
      CHECK(place.result_pmap == nullptr);
      CHECK(place.slab_pmap == nullptr);
      CHECK(sequant::detail::keyed_product_counts(true).no_key_modes == 0);
      CHECK_FALSE(moves_operands_to_owners(l, r, c));
      // no array is moved
      CHECK(sequant::detail::keyed_pmap_of(world, rtr, r) == nullptr);
      auto const N = make_nested(world, rtr, TA::Range{2}, nullptr);
      CHECK(sequant::detail::to_keyed_pmap(N, r).id() == N.id());
    }
  }

  SECTION("with key labels the modes that are not none decide alike") {
    ScopedKeyLabels const labels({"i_1", "i_2"});
    for (auto const m : {Mode::key_labels, Mode::proto_index_fallback}) {
      ScopedKeyedPlacementMode const scope(m);
      CHECK(keyed_placement_in_effect());
      // whether or not the operands are kept by key
      auto const d = keyed_product_decision(l, r, c, false, false);
      CHECK(d.kind == Case::EqualKey);
      CHECK(d.result_by_key);
      CHECK(d.slabs_by_key);
    }
  }

  SECTION("without key labels the fallback goes by the proto-indices") {
    ScopedKeyedPlacementMode const scope(Mode::proto_index_fallback);
    CHECK(keyed_placement_in_effect());
    CHECK(keyed_product_decision(l, r, c, true, true).kind == Case::EqualKey);
    CHECK(keyed_product_decision(l, r, c, true, false).kind ==
          Case::EqualKeyOperandNotKeyed);
  }
  world.gop.fence();
}

namespace {

using sequant::detail::ScopedKeyLabels;

/// Installs the owners of the pairs and of the single tiles of the modes i_1
/// and i_2 of the products below, tiled \p o: the unordered pair of tiles
/// (s, t) is dealt to the ranks in turn, a single tile owned as its diagonal
/// pair, so that no owner is the one the hash of the key gives by design
OwnerTableGuard::table_t pair_table(TA::TiledRange1 const& o, std::size_t P) {
  OwnerTableGuard::table_t table;
  auto const c = lower_bounds(o);
  std::size_t r = 0;
  for (std::size_t s = 0; s != ext(o); ++s)
    for (std::size_t t = s; t != ext(o); ++t, ++r) {
      table.emplace(key_of({c[s], c[t]}), r % P);
      if (s == t) table.emplace(key_of({c[t]}), r % P);
    }
  return table;
}

/// whether every tile of \p arr is owned by the rank \p table names for the
/// tiles of its modes \p key_modes, whose coordinates are their element lower
/// bounds
template <typename ArrayT>
bool owned_by_table(ArrayT const& arr, std::vector<std::size_t> const& modes,
                    OwnerTableGuard::table_t const& table) {
  auto const& tiles = arr.trange().tiles_range();
  for (std::size_t o = 0; o != tiles.volume(); ++o) {
    auto const idx = tiles.idx(o);
    std::vector<std::uint64_t> c;
    for (auto const m : modes)
      c.push_back(
          static_cast<std::uint64_t>(arr.trange().dim(m).tile(idx[m]).first));
    if (arr.pmap()->owner(o) != table.at(key_of(c))) return false;
  }
  return true;
}

/// the type of the process map of \p arr
template <typename ArrayT>
std::string pmap_type(ArrayT const& arr) {
  auto const& p = *arr.pmap();
  return typeid(p).name();
}

}  // namespace

TEST_CASE("ta_key_labels", "[eval][ta][keyed_pmap]") {
  ScopedKeyedPlacementMode const mode(any_mode());
  using sequant::detail::annot_key_modes;
  using sequant::detail::installed_key_labels;
  using sequant::detail::installed_keyed_tile_coordinates;
  using sequant::detail::is_keyed;
  using sequant::detail::keyed_pmap_of;
  using sequant::detail::KeyLabels;
  using sequant::detail::to_keyed_pmap;
  auto& world = TA::get_default_world();
  // an external pair and a further one (the summed pair of a residual's term)
  std::string const further = "i_7,i_8,i_1,i_2;a_1i_1i_2,b_1i_7i_8";

  SECTION("a scope installs them and restores the ones before") {
    REQUIRE(installed_key_labels() == nullptr);
    {
      ScopedKeyLabels const outer({"i_1", "i_2"});
      REQUIRE(installed_key_labels() != nullptr);
      CHECK(*installed_key_labels() == KeyLabels{"i_1", "i_2"});
      {
        ScopedKeyLabels const inner(KeyLabels{});
        REQUIRE(installed_key_labels() != nullptr);
        CHECK(installed_key_labels()->empty());
      }
      CHECK(*installed_key_labels() == KeyLabels{"i_1", "i_2"});
    }
    CHECK(installed_key_labels() == nullptr);
    // so is the rule for the coordinates of the tiles
    REQUIRE_FALSE(installed_keyed_tile_coordinates());
    {
      sequant::detail::ScopedKeyedTileCoordinates const outer(fold_i);
      CHECK(sequant::detail::keyed_tile_coordinates("i_1", t_i) ==
            std::vector<std::uint64_t>{0, 2, 0, 2});
      {
        sequant::detail::ScopedKeyedTileCoordinates const inner({});
        CHECK(sequant::detail::keyed_tile_coordinates("i_1", t_i) ==
              lower_bounds(t_i));
      }
      CHECK(sequant::detail::keyed_tile_coordinates("i_1", t_i) ==
            std::vector<std::uint64_t>{0, 2, 0, 2});
    }
    CHECK_FALSE(installed_keyed_tile_coordinates());
  }

  SECTION("the key modes are the outer modes with a key label") {
    // with none installed: those an inner mode depends on
    CHECK((annot_key_modes(further) == bools{true, true, true, true}));
    CHECK((annot_key_modes("i_1,x_1,i_2") == bools{false, false, false}));
    ScopedKeyLabels const g({"i_1", "i_2", utf8(L"i↑_1")});
    CHECK((annot_key_modes(further) == bools{false, false, true, true}));
    // a flat value, one key label, none; a label that only begins as one does
    CHECK((annot_key_modes("i_1,x_1,i_2") == bools{true, false, true}));
    CHECK((annot_key_modes("i_7,i_1;a_1i_1i_7") == bools{false, true}));
    CHECK((annot_key_modes("i_7,i_8;a_1i_7i_8") == bools{false, false}));
    CHECK((annot_key_modes("i_12,i_2") == bools{false, true}));
    CHECK((annot_key_modes("") == bools{}));
    // the arrow is part of the label
    CHECK((annot_key_modes(utf8(L"i↑_1,i↓_1,i_1;a↑_1i↓_1")) ==
           bools{true, false, true}));
    // an inner mode is none, whatever it depends on
    CHECK((annot_key_modes("x_1;i_1i_2") == bools{false}));
  }

  SECTION("a value is kept where the table puts its key labels") {
    auto const P = nranks(world);
    auto const table = pair_table(t_i, P);
    OwnerTableGuard const owners(table);
    ScopedKeyLabels const g({"i_1", "i_2"});
    // (i_7, i_8, i_1, i_2): four modes, a key of two coordinates
    TA::TiledRange const tr4{t_j, t_k, t_i, t_i};
    TA::TiledRange const tr3{t_i, t_k, t_i}, tr2{t_k, t_i};
    CHECK((keyed_pmap_of(world, tr4, further) != nullptr) == switch_on());
    auto const nested = to_keyed_pmap(
        make_nested(world, tr4, TA::Range{2, 3}, nullptr), further);
    auto const flat = to_keyed_pmap(make_valued<FlatArray>(world, tr3, nullptr),
                                    "i_2,x_1,i_1");
    auto const single =
        to_keyed_pmap(make_nested(world, tr2, TA::Range{2, 3}, nullptr),
                      "i_7,i_1;a_1i_1i_7,b_1i_1i_7");
    auto const none =
        to_keyed_pmap(make_nested(world, tr2, TA::Range{2, 3}, nullptr),
                      "i_7,i_8;a_1i_7i_8,b_1i_7i_8");
    CHECK(is_keyed(nested) == switch_on());
    CHECK(is_keyed(flat) == switch_on());
    CHECK(is_keyed(single) == switch_on());
    CHECK_FALSE(is_keyed(none));
    if (switch_on()) {
      CHECK(owned_by_table(nested, {2, 3}, table));
      CHECK(owned_by_table(flat, {0, 2}, table));
      CHECK(owned_by_table(single, {1}, table));
    }
    CHECK(keyed_pmap_of(world, tr2, "i_7,i_8;a_1i_7i_8") == nullptr);
  }

  SECTION("zero destinations") {
    using sequant::Index;
    auto const ibr = sequant::get_default_context().index_basis_registry();
    auto const bk = [&](wchar_t const* l) {
      return std::wstring(ibr->retrieve_space(l).base_key());
    };
    auto const aops = sequant::make_ta_array_ops<FlatArray, NestedArray>(
        {{bk(L"i"), t_i}, {bk(L"a"), t_a}, {bk(L"x"), t_k}}, world);
    Index const i1(L"i_1"), i2(L"i_2"), i3(L"i_3"), x1(L"x_1");
    ScopedKeyLabels const g({"i_1", "i_2"});
    // an array of the pair (i_1, i_2), one of the pair (i_3, i_2), a flat one
    auto const a = aops.make_zeros({i1, x1, i2, Index(L"a_1", {i1, i2})});
    auto const b = aops.make_zeros({i3, x1, i2, Index(L"a_1", {i3, i2})});
    auto const f = aops.make_zeros({i1, x1, i2});
    auto const n = aops.make_zeros({i3, x1, Index(L"a_1", {i3})});
    labels_t const l{"i_1", "x_1", "i_2"};
    CHECK(is_keyed(a->get<NestedArray>()) == switch_on());
    CHECK(is_keyed(b->get<NestedArray>()) == switch_on());
    CHECK(is_keyed(f->get<FlatArray>()) == switch_on());
    CHECK_FALSE(is_keyed(n->get<NestedArray>()));
    if (switch_on()) {
      CHECK(owned_by_key(a->get<NestedArray>(), bools{true, false, true}, l));
      CHECK(owned_by_key(b->get<NestedArray>(), bools{false, false, true}, l));
      CHECK(owned_by_key(f->get<FlatArray>(), bools{true, false, true}, l));
    }
  }
  world.gop.fence();
}

TEST_CASE("ta_key_label_product_decision", "[eval][ta][keyed_pmap]") {
  ScopedKeyedPlacementMode const mode(
      GENERATE(Mode::key_labels, Mode::proto_index_fallback));
  using sequant::detail::keyed_product_decision;
  using Case = sequant::detail::KeyedProductCase;
  ScopedKeyLabels const g({"i_1", "i_2"});

  // l * r -> c placed, whether or not the operands are kept by key
  auto const by_key = [](std::string const& l, std::string const& r,
                         std::string const& c, bools const& key) {
    INFO(l << " * " << r << " -> " << c);
    for (bool const lk : {false, true})
      for (bool const rk : {false, true}) {
        auto const d = keyed_product_decision(l, r, c, lk, rk);
        CHECK(d.kind == Case::EqualKey);
        CHECK(d.slabs_by_key);
        CHECK(d.result_by_key);
        CHECK((d.result_key == key));
        CHECK((d.any_key == key));
      }
  };
  // l * r -> c left to TiledArray
  auto const left_alone = [](std::string const& l, std::string const& r,
                             std::string const& c, Case kind) {
    INFO(l << " * " << r << " -> " << c);
    for (bool const lk : {false, true})
      for (bool const rk : {false, true}) {
        auto const d = keyed_product_decision(l, r, c, lk, rk);
        CHECK(d.kind == kind);
        CHECK_FALSE(d.slabs_by_key);
        CHECK_FALSE(d.result_by_key);
      }
  };

  SECTION("the operands and the result have the same key labels") {
    by_key("i_1,i_2;a_1i_1i_2,b_1i_1i_2", "i_1,i_2,x_1;b_1i_1i_2",
           "i_1,i_2,x_1;a_1i_1i_2", bools{true, true, false});
    // a further pair, contracted or fused; one key label
    by_key("i_7,i_1,i_2;a_1i_1i_2,b_1i_1i_7", "i_1,i_7,i_2;b_1i_1i_7",
           "i_1,i_2;a_1i_1i_2", bools{true, true});
    by_key("i_7,i_1,i_2;a_1i_1i_2,b_1i_1i_7", "i_1,i_7,i_2;b_1i_1i_7",
           "i_1,i_7,i_2;a_1i_1i_2", bools{true, false, true});
    by_key("i_7,i_1;b_1i_1i_7", "i_1,i_7;b_1i_1i_7", "i_1", bools{true});
    // flat operands and results
    by_key("i_1,i_2,x_1;a_1i_1i_2", "i_2,i_1,x_1", "i_1,i_2;a_1i_1i_2",
           bools{true, true});
    by_key("i_1,i_2,x_1", "i_2,i_1,x_1", "i_1,i_2", bools{true, true});
  }

  SECTION("an operand lacks a key label of the result, or has a further one") {
    left_alone("i_1,i_2;a_1i_1i_2,b_1i_1", "i_1;b_1i_1", "i_1,i_2;a_1i_1i_2",
               Case::OtherKeyedResult);
    left_alone("i_1,i_2,x_1;a_1i_1i_2", "x_1,x_2", "i_1,i_2,x_2;a_1i_1i_2",
               Case::OtherKeyedResult);
    left_alone("i_1,x_1", "i_2,x_1", "i_1,i_2", Case::OtherKeyedResult);
    left_alone("i_1,i_2;a_1i_1,b_1i_1i_2", "i_1,i_2;b_1i_1i_2", "i_1;a_1i_1",
               Case::OtherKeyedResult);
  }

  SECTION("the result has no key label") {
    // the proto indices i_7 and i_8 are no key labels
    left_alone("i_7,i_8;a_1i_7i_8,b_1i_7i_8", "i_7,i_8,x_1;b_1i_7i_8",
               "i_7,i_8,x_1;a_1i_7i_8", Case::NoKeyModes);
    left_alone("i_1,i_2;a_1i_1i_2", "i_1,i_2;a_1i_1i_2", "", Case::NoKeyModes);
    left_alone("i_1,x_1", "i_1,x_2", "x_1,x_2", Case::NoKeyModes);
  }
}

TEST_CASE("ta_key_label_products", "[eval][ta][keyed_pmap]") {
  ScopedKeyedPlacementMode const mode(any_mode());
  using sequant::DeNest;
  using sequant::eval_result;
  using sequant::ResultPtr;
  using sequant::detail::is_keyed;
  using sequant::detail::keyed_product_counts;
  auto& world = TA::get_default_world();
  auto const uniform = [](std::size_t n, std::size_t tile) {
    std::vector<std::size_t> b;
    for (std::size_t x = 0; x <= n; x += tile) b.push_back(x);
    return TA::TiledRange1(b.begin(), b.end());
  };
  // i_1, i_2: 6 tiles; i_7: 2 tiles; x: 3 tiles
  auto const o = uniform(12, 2), s = uniform(4, 2), x = uniform(48, 16);
  auto const P = nranks(world);
  auto const table = pair_table(o, P);
  OwnerTableGuard const owners(table);
  ScopedKeyLabels const g({"i_1", "i_2"});
  bool const placed = switch_on() && world.size() > 1;
  std::size_t constexpr n = 16;
  TA::Range const sq{n, n}, line{n};

  // the bytes the ranks send each other as active messages while f runs
  auto const sent_by = [&](auto&& f) {
    world.gop.fence();
    auto const before = madness::RMI::get_stats().nbyte_sent;
    f();
    world.gop.fence();
    double sent =
        static_cast<double>(madness::RMI::get_stats().nbyte_sent - before);
    world.gop.sum(sent);
    return sent;
  };
  auto const annot3 = [](std::string l, std::string r, std::string c) {
    return std::array<std::any, 3>{std::move(l), std::move(r), std::move(c)};
  };
  // what a product of nothing sends: the messages of its collective calls
  double const overhead = [&] {
    auto const zero = sequant::detail::make_zero_array<FlatArray>(
        world, TA::TiledRange{o, o, x});
    ResultPtr const z = eval_result<FlatResult>(zero);
    double most = 0;
    for (int k = 0; k != 3; ++k)
      most = std::max(most, sent_by([&] {
                        auto const p = z->prod(
                            *z, annot3("i_1,i_2,x_1", "i_1,i_2,x_1", "i_1,i_2"),
                            DeNest::False);
                      }));
    return most;
  }();

  // the product of l and r (results of their arrays as given), its result
  // that of the TiledArray expression off() and, placed, on the owners of the
  // modes `key`; evaluated again it sends nothing (it makes `n_arrays` arrays,
  // each of which costs the messages of an empty product). Returns what it sent
  // first.
  auto const check = [&](ResultPtr const& l, ResultPtr const& r,
                         std::string const& la, std::string const& ra,
                         std::string const& ca,
                         std::vector<std::size_t> const& key, auto&& off,
                         bool de_nest = false, int n_arrays = 1) {
    INFO(la << " * " << ra << " -> " << ca);
    auto ref = off();
    using ArrayT = decltype(ref);
    using ResultT = std::conditional_t<std::is_same_v<ArrayT, FlatArray>,
                                       FlatResult, NestedResult>;
    auto const norm = TA::norm2(ref);
    REQUIRE(norm > 0);
    double first = 0;
    for (int k = 0; k != 2; ++k) {
      keyed_product_counts(true);
      ResultPtr c;
      double const sent = sent_by([&] {
        c = l->prod(*r, annot3(la, ra, ca),
                    de_nest ? DeNest::True : DeNest::False);
      });
      REQUIRE(c->is<ResultT>());
      auto const& C = c->get<ArrayT>();
      CHECK(diff_norm(C, ref, ca) <= 1e-12 * norm);
      auto const counts = keyed_product_counts(true);
      CHECK(counts.equal_key == (placed ? 1 : 0));
      if (k == 0) first = sent;
      if (placed) {
        CHECK(is_keyed(C));
        CHECK(owned_by_table(C, key, table));
        INFO("sent " << sent << " bytes, an empty product " << overhead);
        if (k == 1) CHECK(sent <= n_arrays * overhead);
      }
    }
    return first;
  };

  std::string const la = "i_1,i_2;a_1i_1i_2,b_1i_1i_2",
                    ra = "i_1,i_2,x_1;b_1i_1i_2", ca = "i_1,i_2,x_1;a_1i_1i_2";
  auto const L = make_nested(world, TA::TiledRange{o, o}, sq, nullptr);
  auto const R = make_nested(world, TA::TiledRange{o, o, x}, line, nullptr);
  auto const off = [&] {
    NestedArray c;
    c(ca) = L(la) * R(ra);
    return c;
  };

  SECTION("the operands on their owners") {
    auto const l = eval_result<NestedResult>(
                   sequant::detail::to_keyed_pmap(L, la)),
               r = eval_result<NestedResult>(
                   sequant::detail::to_keyed_pmap(R, ra));
    double const sent = check(l, r, la, ra, ca, {0, 1}, off);
    if (placed) CHECK(sent <= overhead);
  }

  SECTION("the operands on TiledArray's map: moved once") {
    auto const l = eval_result<NestedResult>(L),
               r = eval_result<NestedResult>(R);
    CHECK_FALSE(l->as<NestedResult>().on_keyed_pmap());
    double const sent = check(l, r, la, ra, ca, {0, 1}, off);
    if (placed) CHECK(sent > overhead);
    for (auto const& [v, a] : {std::pair{l, L}, std::pair{r, R}}) {
      CHECK(v->as<NestedResult>().on_keyed_pmap() == placed);
      if (placed) CHECK(owned_by_table(v->get<NestedArray>(), {0, 1}, table));
      // the array it was made from stays as it was
      CHECK_FALSE(is_keyed(a));
    }
    CHECK(diff_norm(l->get<NestedArray>(), L, la) == 0.0);
    CHECK(diff_norm(r->get<NestedArray>(), R, ra) == 0.0);
  }

  SECTION("flat operands") {
    auto const A =
        make_valued<FlatArray>(world, TA::TiledRange{o, x, o}, nullptr);
    auto const B =
        make_valued<FlatArray>(world, TA::TiledRange{o, o, x, x}, nullptr);
    {
      // a flat operand of a nested one, in either order
      std::string const fa = "i_2,x_1,i_1", rc = "i_1,i_2;b_1i_1i_2";
      auto const off_rf = [&] {
        NestedArray c;
        c(rc) = R(ra) * A(fa);
        return c;
      };
      check(eval_result<NestedResult>(R), eval_result<FlatResult>(A), ra, fa,
            rc, {0, 1}, off_rf);
      auto const a = eval_result<FlatResult>(A);
      check(a, eval_result<NestedResult>(R), fa, ra, rc, {0, 1}, off_rf);
      CHECK(a->as<FlatResult>().on_keyed_pmap() == placed);
    }
    {
      // flat operands and result: C(i_1, i_2, x_2)
      std::string const fa = "i_2,x_1,i_1", fb = "i_1,i_2,x_1,x_2";
      for (std::string const& fc : {"i_1,i_2,x_2", "x_2,i_2,i_1"}) {
        auto const a = eval_result<FlatResult>(A),
                   b = eval_result<FlatResult>(B);
        std::vector<std::size_t> const key =
            fc[0] == 'i' ? std::vector<std::size_t>{0, 1}
                         : std::vector<std::size_t>{1, 2};
        check(a, b, fa, fb, fc, key, [&] {
          FlatArray c;
          c(fc) = A(fa) * B(fb);
          return c;
        });
        CHECK(a->as<FlatResult>().on_keyed_pmap() == placed);
        CHECK(b->as<FlatResult>().on_keyed_pmap() == placed);
      }
    }
  }

  SECTION("the same outer modes in the operands and the result") {
    // laid out alike, as one operand is, and as neither operand is
    auto const F =
        make_valued<FlatArray>(world, TA::TiledRange{o, o, x}, nullptr);
    auto const G =
        make_valued<FlatArray>(world, TA::TiledRange{x, o, o}, nullptr);
    std::string const f = "i_1,i_2,x_1", q = "x_1,i_2,i_1";
    for (auto const& [r1, l2, r2] :
         {std::tuple{&F, f, f}, std::tuple{&G, f, q}}) {
      for (std::string const& t :
           {"i_1,i_2,x_1", "x_1,i_2,i_1", "i_2,x_1,i_1"}) {
        std::vector<std::size_t> const key =
            t == f   ? std::vector<std::size_t>{0, 1}
            : t == q ? std::vector<std::size_t>{1, 2}
                     : std::vector<std::size_t>{0, 2};
        auto const& Y = *r1;
        check(eval_result<FlatResult>(F), eval_result<FlatResult>(Y), l2, r2, t,
              key, [&] {
                FlatArray c;
                c(t) = F(l2) * Y(r2);
                return c;
              });
        // with a shape imposed on the result: that of the reference with a
        // tile taken out
        FlatArray ref;
        ref(t) = F(l2) * Y(r2);
        world.gop.fence();
        TA::Tensor<float> norms = ref.shape().data().clone();
        norms.data()[norms.size() - 2] = 0;
        TA::SparseShape<float> const shape(norms, ref.trange(),
                                           /*do_not_scale=*/true);
        FlatArray cut;
        cut(t) = (F(l2) * Y(r2)).set_shape(shape);
        world.gop.fence();
        auto const c = eval_result<FlatResult>(F)->as<FlatResult>().shaped_prod(
            *eval_result<FlatResult>(Y), annot3(l2, r2, t), shape);
        auto const& C = c->get<FlatArray>();
        CHECK(C.is_zero(norms.size() - 2));
        CHECK(diff_norm(C, cut, t) <= 1e-12 * TA::norm2(cut));
        if (placed) CHECK(owned_by_table(C, key, table));
      }
    }
    // nested: the result's inner modes in another order too
    std::string const l = "i_1,i_2,x_1;a_1i_1i_2,b_1i_1i_2",
                      r = "i_1,i_2,x_1;b_1i_1i_2,c_1i_1i_2",
                      c = "x_1,i_1,i_2;c_1i_1i_2,a_1i_1i_2";
    auto const M = make_nested(world, TA::TiledRange{o, o, x}, sq, nullptr);
    check(
        eval_result<NestedResult>(M), eval_result<NestedResult>(M), l, r, c,
        {1, 2},
        [&] {
          // the engine emits the natural order of the inner modes
          NestedArray t, res;
          t("x_1,i_1,i_2;a_1i_1i_2,c_1i_1i_2") = M(l) * M(r);
          res(c) = t("x_1,i_1,i_2;a_1i_1i_2,c_1i_1i_2");
          return res;
        },
        /*de_nest=*/false, /*n_arrays=*/3);
    // the inner modes contracted
    check(
        eval_result<NestedResult>(R), eval_result<NestedResult>(R), ra, ra, q,
        {1, 2},
        [&] {
          FlatArray res;
          res(q) = R(ra).dot_inner(R(ra));
          return res;
        },
        /*de_nest=*/true, /*n_arrays=*/2);
  }

  SECTION("operands that carry further proto labels") {
    std::string const l = "i_7,i_1,i_2;a_1i_1i_2,b_1i_1i_7",
                      r = "i_1,i_7,i_2;b_1i_1i_7";
    auto const L7 = make_nested(world, TA::TiledRange{s, o, o}, sq, nullptr);
    auto const R7 = make_nested(world, TA::TiledRange{o, s, o}, line, nullptr);
    for (std::string const& c :
         {"i_1,i_2;a_1i_1i_2", "i_1,i_7,i_2;a_1i_1i_2"}) {
      std::vector<std::size_t> const key = c[6] == '2'
                                               ? std::vector<std::size_t>{0, 1}
                                               : std::vector<std::size_t>{0, 2};
      check(eval_result<NestedResult>(L7), eval_result<NestedResult>(R7), l, r,
            c, key, [&] {
              NestedArray res;
              res(c) = L7(l) * R7(r);
              return res;
            });
    }
    // the inner modes contracted: a flat result
    std::string const c = "i_1,i_2";
    check(
        eval_result<NestedResult>(R7), eval_result<NestedResult>(R7), r, r, c,
        {0, 1},
        [&] {
          FlatArray res;
          res(c) = R7(r).dot_inner(R7(r));
          return res;
        },
        /*de_nest=*/true);
  }

  SECTION("an operand that holds no array of its own stays where it is") {
    // the block of a value: the value keeps its map
    auto const r = eval_result<NestedResult>(R);
    auto const block = r->slice_mode(2, 16, 48);
    REQUIRE(block->as<NestedResult>().is_view());
    auto const l = eval_result<NestedResult>(L);
    NestedArray ref;
    ref(ca) = L(la) * R(ra).block({0, 0, 1}, {6, 6, 3}, TA::preserve_lobound);
    for (int k = 0; k != 2; ++k) {
      auto const c = l->prod(*block, annot3(la, ra, ca), DeNest::False);
      auto const& C = c->get<NestedArray>();
      CHECK(diff_norm(C, ref, ca) <= 1e-12 * TA::norm2(ref));
      if (placed) CHECK(owned_by_table(C, {0, 1}, table));
      CHECK(block->as<NestedResult>().is_view());
      CHECK_FALSE(block->as<NestedResult>().on_keyed_pmap());
      CHECK_FALSE(r->as<NestedResult>().on_keyed_pmap());
      CHECK(l->as<NestedResult>().on_keyed_pmap() == placed);
    }
  }

  SECTION("a value kept by another key stays there") {
    // read as (i_1, i_2) by one product and as (i_1, i_8) by the next: it is
    // moved by the first and not sent back and forth
    auto const r = eval_result<NestedResult>(R);
    auto const l = eval_result<NestedResult>(L);
    check(l, r, la, ra, ca, {0, 1}, off);
    std::string const r8 = "i_1,i_8,x_1;b_1i_1i_8", c8 = "i_1,x_1,x_2";
    auto const id = r->get<NestedArray>().id();
    for (int k = 0; k != 2; ++k) {
      auto const c =
          r->prod(*r, annot3(r8, "i_1,i_8,x_2;b_1i_1i_8", c8), DeNest::True);
      FlatArray ref;
      ref(c8) = R(r8).dot_inner(R("i_1,i_8,x_2;b_1i_1i_8"));
      CHECK(diff_norm(c->get<FlatArray>(), ref, c8) <= 1e-12 * TA::norm2(ref));
      if (placed) CHECK(owned_by_table(c->get<FlatArray>(), {0}, table));
      CHECK(r->get<NestedArray>().id() == id);
    }
  }

  SECTION("an operand lacks a key label of the result: nothing requested") {
    auto const F = make_valued<FlatArray>(world, TA::TiledRange{o, x}, nullptr);
    auto const A =
        make_valued<FlatArray>(world, TA::TiledRange{o, x, o}, nullptr);
    // C(i_1,i_2,x_1;a) = R(i_1,i_2,x_1;a) * F(i_2,x_1); a key label in the
    // operands alone; no key label at all; flat operands
    auto const same = [&](ResultPtr const& l, ResultPtr const& r,
                          std::string const& lx, std::string const& rx,
                          std::string const& cx, auto&& off_x, bool de_nest) {
      INFO(lx << " * " << rx << " -> " << cx);
      decltype(off_x()) ref;
      double const sent_off = sent_by([&] { ref = off_x(); });
      using ArrayT = decltype(ref);
      ResultPtr c;
      keyed_product_counts(true);
      double const sent = sent_by([&] {
        c = l->prod(*r, annot3(lx, rx, cx),
                    de_nest ? DeNest::True : DeNest::False);
      });
      auto const& C = c->get<ArrayT>();
      CHECK(pmap_type(C) == pmap_type(ref));
      for (std::size_t t = 0; t != ref.pmap()->size(); ++t)
        CHECK(C.pmap()->owner(t) == ref.pmap()->owner(t));
      CHECK(diff_norm(C, ref, cx) <= 1e-12 * TA::norm2(ref));
      INFO("sent " << sent << " bytes, " << sent_off
                   << " with placement off, an empty product " << overhead);
      CHECK(std::abs(sent - sent_off) <= overhead);
      auto const counts = keyed_product_counts(true);
      CHECK(counts.equal_key == 0);
      CHECK(counts.other_keyed_result + counts.no_key_modes ==
            (placed ? 1 : 0));
    };
    std::string const fr = "i_1,i_2,x_1;a_1i_1i_2", ff = "i_2,x_1";
    auto const r = eval_result<NestedResult>(R);
    auto const f = eval_result<FlatResult>(F), a = eval_result<FlatResult>(A);
    same(
        r, f, fr, ff, fr,
        [&] {
          NestedArray c;
          c(fr) = R(fr) * F(ff);
          return c;
        },
        false);
    std::string const r7 = "i_7,i_8,x_1;a_1i_7i_8", c7 = "i_7,x_1";
    same(
        r, r, r7, r7, c7,
        [&] {
          FlatArray c;
          c(c7) = R(r7).dot_inner(R(r7));
          return c;
        },
        true);
    std::string const r2 = "i_1,i_2,x_1;a_1i_1i_2", c1 = "i_1,x_1";
    same(
        r, r, r2, r2, c1,
        [&] {
          FlatArray c;
          c(c1) = R(r2).dot_inner(R(r2));
          return c;
        },
        true);
    std::string const f1 = "i_1,x_1", c2 = "i_1,i_2";
    same(
        f, f, f1, ff, c2,
        [&] {
          FlatArray c;
          c(c2) = F(f1) * F(ff);
          return c;
        },
        false);
    std::string const a1 = "i_1,x_1,i_2", c3 = "i_1,x_2,i_2";
    same(
        a, a, a1, "i_7,x_1,i_8", "i_1,i_2,i_7,i_8",
        [&] {
          FlatArray c;
          c("i_1,i_2,i_7,i_8") = A(a1) * A("i_7,x_1,i_8");
          return c;
        },
        false);
    // the operands stay where they were
    CHECK_FALSE(r->as<NestedResult>().on_keyed_pmap());
    CHECK_FALSE(f->as<FlatResult>().on_keyed_pmap());
    CHECK_FALSE(a->as<FlatResult>().on_keyed_pmap());
  }
  world.gop.fence();
}
