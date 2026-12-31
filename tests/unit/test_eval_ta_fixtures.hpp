//
// Shared prelude of the TiledArray-backend unit tests (test_eval_ta*.cpp):
// the includes, the random-array fixtures and the array comparison helpers.
//
// The tests are spread over several translation units because a single one
// needed more compiler memory than a CI runner has. Everything lives in a
// named namespace (not an anonymous one) with `inline` functions so that no
// translation unit warns about helpers it does not use.
//

#ifndef SEQUANT_TESTS_UNIT_TEST_EVAL_TA_FIXTURES_HPP
#define SEQUANT_TESTS_UNIT_TEST_EVAL_TA_FIXTURES_HPP

#include <SeQuant/core/expressions/complex.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_template_test_macros.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "catch2_sequant.hpp"
#include "tensor_power_fixtures.hpp"

#include <SeQuant/core/context.hpp>
#include <SeQuant/core/eval/backends/dryrun/cost_model_object.hpp>
#include <SeQuant/core/eval/backends/dryrun/size_regime.hpp>
#include <SeQuant/core/eval/backends/tiledarray/array_ops.hpp>
#include <SeQuant/core/eval/backends/tiledarray/eval_context.hpp>
#include <SeQuant/core/eval/backends/tiledarray/eval_expr.hpp>
#include <SeQuant/core/eval/backends/tiledarray/result.hpp>
#include <SeQuant/core/eval/eval.hpp>
#include <SeQuant/core/eval/lifetime_mask.hpp>
#include <SeQuant/core/eval/node_batch_annotation.hpp>
#include <SeQuant/core/eval/ordered_executor.hpp>
#include <SeQuant/core/eval/peak_profile.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/expressions/result_expr.hpp>
#include <SeQuant/core/io/serialization/serialization.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/logger.hpp>
#include <SeQuant/core/optimize/optimize.hpp>
#include <SeQuant/core/optimize/options.hpp>
#include <SeQuant/core/tensor_canonicalizer.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/domain/mbpt/biorthogonalization.hpp>
#include <SeQuant/domain/mbpt/convention.hpp>
#include <SeQuant/domain/mbpt/space_qns.hpp>
#include <SeQuant/domain/mbpt/spin.hpp>
#include <cstddef>
#include <utility>

#include <TiledArray/pmap/user_pmap.h>
#include <TiledArray/tensor/arena_kernels.h>
#include <TiledArray/tensor/arena_tensor.h>
#include <tiledarray.h>
#include <boost/regex.hpp>

#include <data_info.hpp>
#include <eval_utils.hpp>

#include <range/v3/algorithm/contains.hpp>
#include <range/v3/view/concat.hpp>
#include <range/v3/view/intersperse.hpp>
#include <range/v3/view/join.hpp>
#include <range/v3/view/single.hpp>
#include <range/v3/view/transform.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <map>
#include <random>
#include <set>
#include <string>
#include <vector>

// Force compile-instantiation of the complex tensor-of-tensors Result so its
// apply_transform() override (`result(annot) = arr(annot).conj()`, relying on
// TA's recursive conj for nested tiles) is type-checked; the
// ta_tot_conj_complex test below runtime-checks the underlying TA conj while
// this instantiation compile-checks the override.
template class sequant::ResultTensorOfTensorTA<
    TA::DistArray<TA::Tensor<TA::Tensor<std::complex<double>>>>>;

namespace TiledArray {
template <typename>
constexpr bool is_tnsr_expr_v{};

template <typename Arg, auto... Args>
constexpr bool is_tnsr_expr_v<expressions::TsrExpr<Arg, Args...>> = true;

template <typename T>
concept tnsr_expr = is_tnsr_expr_v<T>;

template <typename T>
concept array = TA::detail::array_tos<T> || TA::detail::array_tot<T>;

}  // namespace TiledArray

namespace sequant::tests::eval_ta {

/// Restores the eval-trace settings of the Logger when it goes out of scope, so
/// that a failed check cannot leave them pointing at a section's locals.
class EvalLogGuard {
 public:
  EvalLogGuard() : saved_(sequant::Logger::instance().eval) {}
  EvalLogGuard(EvalLogGuard const&) = delete;
  EvalLogGuard& operator=(EvalLogGuard const&) = delete;
  ~EvalLogGuard() { sequant::Logger::instance().eval = saved_; }

 private:
  decltype(sequant::Logger::eval) saved_;
};

/// A process map whose demangled class name carries template arguments.
template <typename T>
class ProbePmap : public TA::detail::BlockedPmap {
 public:
  using TA::detail::BlockedPmap::BlockedPmap;
};

///
/// \brief Represents the outer indices and the inner indices of a nested
/// tensor.
///
/// \note The nested tensor is a concept that generalizes the sequant::Tensor
/// with and without proto indices. sequant::Tensors with proto indices have
/// outer and inner indices, whereas, those without proto indices only have
/// outer indices.
///
struct NestedTensorIndices {
  sequant::container::svector<sequant::Index> outer, inner;

  explicit NestedTensorIndices(sequant::Tensor const& tnsr) {
    using ranges::views::join;
    using ranges::views::transform;
    using namespace sequant;

    auto append_unique = [](auto& cont, auto const& el) {
      if (!ranges::contains(cont, el)) cont.emplace_back(el);
    };

    for (Index const& ix : tnsr.const_braket_indices()) {
      append_unique(ix.has_proto_indices() ? inner : outer, ix);
    }

    for (Index const& ix :
         tnsr.const_braket_indices() | transform(&Index::proto_indices) | join)
      append_unique(outer, ix);

    for (auto&& ix : tnsr.aux()) {
      SEQUANT_ASSERT(!ix.has_proto_indices() &&
                     "Aux indices with proto indices not supported");
      outer.emplace_back(ix);
    }
  }

  [[nodiscard]] auto outer_inner() const noexcept {
    return ranges::views::concat(outer, inner);
  }
};

inline auto to_ta_node(sequant::FullBinaryNode<sequant::EvalExpr> node) {
  using namespace sequant;
  // The array-mode list of every node is its canon_indices() (outer modes
  // first, then the proto-carrying inner ones), as produced by the core
  // canonicalizer; EvalExprTA derives its annotation from that list. No
  // per-node re-derivation from the tensor's slots.
  return transform_node(node, [](auto&& val) { return EvalExprTA(val); });
}

inline auto eval_node(sequant::ExprPtr const& expr) {
  // sequant::binarize(ExprPtr) is deprecated for caller-visible head
  // construction; this helper exists for legacy test sections that don't
  // depend on the head's bra/ket layout.
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  return to_ta_node(sequant::binarize(expr));
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
}

inline auto eval_node(sequant::ResultExpr const& res) {
  return to_ta_node(sequant::binarize(res));
}

inline auto tensor_to_key(sequant::Tensor const& tnsr) {
  // One random tensor per tensor LABEL and index STRUCTURE (spaces, spins,
  // proto pattern), independent of the index names: that is the DAG's own
  // value identity (a CSE-shared leaf is one array), so forest references
  // and the ordered executor agree. The PAO-like `m` space is normalized too.
  static auto const idx_rgx = boost::wregex{L"([iaxm])([↑↓])?(_?\\d+)"};
  auto formatter = [](boost::wsmatch mo) -> std::wstring {
    return (mo[1].str() == L"i"   ? L"o"
            : mo[1].str() == L"a" ? L"v"
            : mo[1].str() == L"m" ? L"m"
                                  : L"x") +
           mo[2].str();
  };

  // leaves are stored and served in their _canonical_ spelling, so normalize
  // the orientation (and drop any state) before keying -- this makes literal
  // test spellings and ctor-canonicalized leaves agree
  auto canon = tnsr.clone();
  {
    auto& ct = canon->as<sequant::Tensor>();
    sequant::TensorBlockCanonicalizer{/*fold_signed_braket=*/false}.apply(ct);
    [[maybe_unused]] auto const sign = ct.set_states(false, false);
  }
  NestedTensorIndices oixs{canon->as<sequant::Tensor>()};
  if (oixs.inner.empty()) {
    auto const tnsr_deparsed = sequant::serialize(canon, {.annot_symm = false});
    return boost::regex_replace(tnsr_deparsed, idx_rgx, formatter);
  } else {
    using ranges::views::intersperse;
    using ranges::views::join;
    using ranges::views::transform;
    using namespace sequant;

    auto ix_lbl = [&formatter](Index const& ix) -> std::wstring {
      std::wstring lbl(ix.label().data());
      return boost::regex_replace(lbl, idx_rgx, formatter);
    };

    auto ixs_lbl = [&ix_lbl](auto const& ixs) -> std::wstring {
      return ixs | transform(ix_lbl) | intersperse(L",") | join |
             ranges::to<std::wstring>;
    };

    std::wstring result(canon->as<sequant::Tensor>().label());
    result += L"{" + ixs_lbl(oixs.outer) + L";" + ixs_lbl(oixs.inner) + L"}";
    return result;
  }
}

inline auto tensor_to_key(std::wstring_view spec) {
  return tensor_to_key(
      sequant::deserialize<sequant::ExprPtr>(
          spec, {.def_perm_symm = sequant::Symmetry::Nonsymm,
                 .def_braket_symm = sequant::Hermiticity::NonHermitian})
          ->as<sequant::Tensor>());
}

template <typename NumericT>
auto random_tensor(TA::Range const& rng) {
  TA::Tensor<NumericT> result{rng};
  std::generate(result.begin(), result.end(),
                TA::detail::MakeRandom<NumericT>::generate_value);
  return result;
}

/// The inner tile of every nested (ToT) array in these tests: the arena-pinned
/// view a CSV/PNO array stores (the inner tile SeQuant-eval-ta instantiates its
/// nested Result for), not an owning TA::Tensor<T>. An arena cell is a view
/// into its outer tile's slab, so a nested tile is built in one pass through
/// make_tot_tile() instead of by assigning inner tensors into an outer tile.
template <typename NumericT>
using tot_inner_t = TA::ArenaTensor<NumericT>;
template <typename NumericT>
using tot_tile_t = TA::Tensor<tot_inner_t<NumericT>>;

/// A nested tile over \p outer_rng whose inner cell at outer ordinal \c o spans
/// \c inner_rng(o) (a TA::Range; zero volume leaves the cell empty) and holds
/// \c fill(o, k) at its ordinal \c k. An arena cell's range is zero-based, so
/// only the extents of \c inner_rng(o) carry over.
template <typename NumericT, typename InnerRangeFn, typename FillFn>
tot_tile_t<NumericT> make_tot_tile(TA::Range const& outer_rng,
                                   InnerRangeFn&& inner_rng, FillFn&& fill) {
  using inner_range_t = typename tot_inner_t<NumericT>::range_type;
  return TA::detail::make_nested_tile<tot_tile_t<NumericT>>(
      outer_rng,
      [&](auto const& idx) {
        // extent() is a view into the range, which must outlive it; the arena
        // range type is built from an extent vector, not from a TA::Range.
        TA::Range const r = inner_rng(outer_rng.ordinal(idx));
        auto const ext = r.extent();
        return inner_range_t(std::vector<std::size_t>(ext.begin(), ext.end()));
      },
      [&](auto& cell, auto const& idx) {
        auto const o = outer_rng.ordinal(idx);
        for (std::size_t k = 0; k < cell.size(); ++k)
          cell.data()[k] = fill(o, k);
      });
}

// note: all the inner tensors (elements of the outer tensor)
//       have the same @c inner_rng
template <typename NumericT>
auto random_tensor_of_tensor(TA::Range const& outer_rng,
                             TA::Range const& inner_rng) {
  return make_tot_tile<NumericT>(
      outer_rng, [&inner_rng](std::size_t) { return inner_rng; },
      [](std::size_t, std::size_t) {
        return TA::detail::MakeRandom<NumericT>::generate_value();
      });
}

template <typename NumericT = double, typename TAPolicyT = TA::SparsePolicy>
class rand_tensor_yield {
  TA::World& world;
  size_t nocc_;
  size_t nvirt_;
  size_t naux_;
  // max tile size along each mode; the default (~0) makes a single tile per
  // mode (the original behavior). Set smaller to produce multi-tile arrays.
  size_t max_tile_ = ~size_t{0};
  mutable sequant::container::map<std::wstring, sequant::ResultPtr>
      label_to_er_;
  /// the TA annotation (layout) of the array stored under a tensor key
  mutable sequant::container::map<std::wstring, std::string> layout_of_;

 public:
  /// Produce arrays whose modes are tiled in blocks of at most \p n.
  /// \p n must be positive (0 would make the tiling loop in make_tr1 spin).
  void set_max_tile(size_t n) {
    REQUIRE(n > 0);
    max_tile_ = n;
  }

  /// Forget the cached tensor for label \p lbl so the next yield regenerates a
  /// fresh (different) random value -- models an amplitude tensor changing
  /// between CC iterations (a "volatile" leaf), while every other leaf stays
  /// fixed. Used to test cross-iteration cache correctness.
  void reset_label(std::wstring const& lbl) {
    label_to_er_.erase(lbl);
    layout_of_.erase(lbl);
  }

  /// Serve \p r for every occurrence of tensor \p tnsr (by tensor_to_key);
  /// \p r must be in the tensor's slot layout. For tests that need leaf data
  /// they choose: same-shaped random arrays may hold identical values.
  void set_leaf(sequant::Tensor const& tnsr, sequant::ResultPtr r) {
    label_to_er_.insert_or_assign(tensor_to_key(tnsr), std::move(r));
  }

  using array_type = TA::DistArray<TA::Tensor<NumericT>, TAPolicyT>;

  /// Serve f(slot ordinals of \p tnsr) for every occurrence of the leaf
  /// \p tnsr, in either orientation: a leaf node of a bra-ket symmetric
  /// tensor may hold either. Occupied (i) modes have nocc elements, all others
  /// nvirt.
  template <typename F>
  void pin(sequant::Tensor const& tnsr, F f) {
    using namespace sequant;
    // The array a leaf provider serves is the STORED (block-canonical)
    // spelling's, in its slot layout (see EvalExpr(Tensor const&)): both
    // orientations of a bra-ket symmetric tensor are one stored spelling and
    // one key (tensor_to_key). The elements are assigned by index role, so a
    // slot the canonicalizer moved (a bra<->ket exchange, a reorder) reads
    // the element \p f defines for \p tnsr's slot order; the sign of a
    // reorder is applied on retrieval, so the stored array carries its
    // inverse.
    EvalExprTA const canon{tnsr};
    Tensor const& stored = canon.as_tensor();
    auto const written =
        tnsr.const_braket_indices() | ranges::to<std::vector<Index>>;
    std::vector<std::size_t> role;  // stored slot k -> position in tnsr
    for (Index const& ix : stored.const_braket_indices()) {
      auto const it = std::find_if(
          written.begin(), written.end(),
          [&ix](Index const& w) { return w.full_label() == ix.full_label(); });
      SEQUANT_ASSERT(it != written.end());
      role.push_back(static_cast<std::size_t>(it - written.begin()));
    }
    auto const phase = static_cast<NumericT>(canon.canon_transform().phase);
    std::vector<TA::TiledRange1> tr1s;
    for (Index const& ix : stored.const_braket_indices())
      tr1s.push_back(
          tr1_for(L"", ix.space().base_key() == L"i" ? nocc_ : nvirt_));
    array_type arr(world, TA::TiledRange(tr1s.begin(), tr1s.end()));
    arr.init_tiles([f, role, phase](TA::Range const& r) {
      TA::Tensor<NumericT> tile(r);
      for (auto const& idx : r) {
        std::vector<std::size_t> x(role.size());
        for (std::size_t k = 0; k < role.size(); ++k) x[role[k]] = idx[k];
        tile(idx) = phase * f(x);
      }
      return tile;
    });
    // f may refer to the caller's locals, and nothing else waits for the
    // tiles of a leaf that no evaluation reads
    world.gop.fence();
    set_leaf(stored, eval_result<ResultTensorTA<array_type>>(arr));
  }

  using array_tot_type = TA::DistArray<tot_tile_t<NumericT>, TAPolicyT>;
  using numeric_type = NumericT;

  rand_tensor_yield(TA::World& world_, size_t nocc, size_t nvirt)
      : world{world_}, nocc_{nocc}, nvirt_{nvirt}, naux_{nvirt * 2} {}

  rand_tensor_yield(TA::World& world_, size_t nocc, size_t nvirt, size_t naux)
      : world{world_}, nocc_{nocc}, nvirt_{nvirt}, naux_{naux} {}

  /// Backend array-ops (zero destination + axis chunking) for a batched eval
  /// driven by this yield, built from THIS yield's OWN per-space tranges (i ->
  /// nocc, a/m -> nvirt, x -> naux, tiled in blocks of max_tile_). Nothing is
  /// read out of the eval DAG; the leaf source owns the tilings, exactly as
  /// mpqc's registries do in production. \tparam ToTArray the nested array type
  /// when a scatter destination is nested (defaults to flat).
  /// Per-space tile size override (SEQUANT_UT_TILE_<space base key>, e.g.
  /// SEQUANT_UT_TILE_i=1 SEQUANT_UT_TILE_x=168); falls back to max_tile_.
  size_t tile_for(std::wstring const& bk) const {
    std::string key = "SEQUANT_UT_TILE_" + sequant::toUtf8(bk);
    if (char const* e = std::getenv(key.c_str()); e && std::atol(e) > 0)
      return static_cast<size_t>(std::atol(e));
    return max_tile_;
  }
  TA::TiledRange1 tr1_for(std::wstring const& bk, size_t e) const {
    size_t const t = tile_for(bk);
    sequant::container::svector<size_t> b;
    for (size_t x = 0; x < e; x += t) b.push_back(x);
    b.push_back(e);
    return TA::TiledRange1(b.begin(), b.end());
  }

  /// \param doublet_bases the base keys of the spaces whose batch loops
  ///        iterate doublet blocks (see make_ta_array_ops)
  template <typename ToTArray = array_type>
  sequant::BackendArrayOps array_ops(
      std::set<std::wstring> doublet_bases = {}) const {
    auto ibr = sequant::get_default_context().index_basis_registry();
    std::map<std::wstring, TA::TiledRange1> m;
    auto const bk = [&](wchar_t const* l) {
      return std::wstring(ibr->retrieve_space(l).base_key());
    };
    m[bk(L"i")] = tr1_for(bk(L"i"), nocc_);
    m[bk(L"a")] = tr1_for(bk(L"a"), nvirt_);
    m[bk(L"x")] = tr1_for(bk(L"x"), naux_);
    m[bk(L"m")] = tr1_for(bk(L"m"), nvirt_);
    return sequant::make_ta_array_ops<array_type, ToTArray>(
        std::move(m), world, std::move(doublet_bases));
  }

  sequant::ResultPtr operator()(sequant::Variable const& var) const {
    using result_t = sequant::ResultScalar<NumericT>;

    auto make_var = []() {
      return sequant::eval_result<result_t>(
          TA::detail::MakeRandom<NumericT>::generate_value());
    };

    return label_to_er_.try_emplace(std::wstring{var.label()}, make_var())
        .first->second;
  }

  sequant::ResultPtr operator()(sequant::Power const& pw) const {
    using result_t = sequant::ResultScalar<NumericT>;

    // evaluate base
    NumericT base_val;
    if (pw.base()->template is<sequant::Constant>()) {
      base_val = pw.base()
                     ->template as<sequant::Constant>()
                     .template value<NumericT>();
    } else {
      SEQUANT_ASSERT(pw.base()->template is<sequant::Variable>());
      auto base_result = (*this)(pw.base()->template as<sequant::Variable>());
      base_val = base_result->template get<NumericT>();
    }

    auto exp_val = static_cast<double>(pw.exponent());
    return sequant::eval_result<result_t>(
        static_cast<NumericT>(std::pow(base_val, exp_val)));
  }

  sequant::ResultPtr operator()(
      sequant::meta::can_evaluate auto const& node) const {
    using namespace sequant;
    if (node->is_tensor())
      return (*this)(node->as_tensor(), node->canon_indices(),
                     std::string(node->annot()));

    if (node->is_variable()) return (*this)(node->as_variable());

    if (node->is_power()) return (*this)(node->as_power());

    SEQUANT_ASSERT(node->is_constant());

    using result_t = ResultScalar<NumericT>;

    auto d = (node->as_constant()).template value<NumericT>();
    return eval_result<result_t>(d);
  }

  /// A tensor leaf by itself: laid out per its own canonical node.
  sequant::ResultPtr operator()(sequant::Tensor const& tnsr) const {
    sequant::EvalExprTA const canon{tnsr};
    return (*this)(canon.as_tensor(), canon.canon_indices(), canon.annot());
  }

  /// Slot layout of a tensor: outer modes = the proto-free bra/ket/aux
  /// indices in slot order followed by the composites' proto atoms (each
  /// once, by label, in slot order); inner modes = the composites in slot
  /// order. The one physical layout every occurrence of a tensor is
  /// generated in; a node's canon_indices() is a permutation of it.
  struct SlotLayout {
    sequant::container::svector<sequant::Index> outer, inner;
  };
  static SlotLayout slot_layout(sequant::Tensor const& tnsr) {
    using namespace sequant;
    SlotLayout out;
    auto has = [](auto const& cont, Index const& ix) {
      return ranges::any_of(cont, [&ix](Index const& x) {
        return x.full_label() == ix.full_label();
      });
    };
    for (Index const& ix : tnsr.const_braket_indices())
      if (ix.has_proto_indices()) {
        if (!has(out.inner, ix)) out.inner.push_back(ix);
      } else if (!has(out.outer, ix)) {
        out.outer.push_back(ix);
      }
    for (Index const& ix : tnsr.const_braket_indices())
      for (Index const& pr : ix.proto_indices())
        if (!has(out.outer, pr)) out.outer.push_back(pr);
    for (Index const& ix : tnsr.aux()) {
      SEQUANT_ASSERT(!ix.has_proto_indices() &&
                     "Aux indices with proto indices not supported");
      if (!has(out.outer, ix)) out.outer.push_back(ix);
    }
    return out;
  }
  /// TA annotation naming modes by slot id: "s0,s1,...;c0,..."
  static std::string slot_annot(SlotLayout const& sl) {
    std::string a;
    for (std::size_t k = 0; k < sl.outer.size(); ++k)
      a += (k ? "," : "") + std::string("s") + std::to_string(k);
    for (std::size_t k = 0; k < sl.inner.size(); ++k)
      a += (k ? "," : ";") + std::string("c") + std::to_string(k);
    return a;
  }
  /// The requested layout (\p canon, the node's canon_indices()) in slot ids.
  static std::string canon_slot_annot(
      SlotLayout const& sl, sequant::EvalExpr::index_vector const& canon) {
    using namespace sequant;
    auto pos = [](auto const& cont,
                  Index const& ix) -> std::optional<std::size_t> {
      for (std::size_t k = 0; k < cont.size(); ++k)
        if (cont[k].full_label() == ix.full_label()) return k;
      return std::nullopt;
    };
    std::string outer, inner;
    for (Index const& ix : canon) {
      if (ix.has_proto_indices()) {
        auto k = pos(sl.inner, ix);
        SEQUANT_ASSERT(k && "canonical composite not among the tensor's slots");
        inner +=
            (inner.empty() ? ";" : ",") + std::string("c") + std::to_string(*k);
      } else {
        auto k = pos(sl.outer, ix);
        SEQUANT_ASSERT(k && "canonical index not among the tensor's slots");
        outer +=
            (outer.empty() ? "" : ",") + std::string("s") + std::to_string(*k);
      }
    }
    return outer + inner;
  }

  /// The leaf array for \p tnsr laid out per \p canon (the requesting node's
  /// canon_indices()). One random array per tensor (keyed by tensor_to_key)
  /// generated in slot layout; a request is served as a permutation of it to
  /// the requested layout (cached per layout), so every occurrence sees the
  /// same tensor.
  sequant::ResultPtr operator()(sequant::Tensor const& tnsr,
                                sequant::EvalExpr::index_vector const& canon,
                                std::string const& /*annot*/) const {
    using namespace ranges::views;
    using namespace sequant;

    std::wstring const label = tensor_to_key(tnsr);
    SlotLayout const sl = slot_layout(tnsr);
    std::string const requested = canon_slot_annot(sl, canon);
    std::string const stored = slot_annot(sl);
    auto const serve = [&](ResultPtr const& base) -> ResultPtr {
      if (std::getenv("SEQUANT_UT_YIELD_DIAG"))
        std::cerr << "[yield] key=" << sequant::toUtf8(label)
                  << " stored=" << stored << " requested=" << requested
                  << " base_layout=" << base->layout_desc() << std::endl;
      if (requested == stored) return base;
      std::wstring const key =
          label + L"|" + std::wstring(requested.begin(), requested.end());
      if (auto&& f2 = label_to_er_.find(key); f2 != label_to_er_.end())
        return f2->second;
      auto permuted = base->permute(std::array<std::any, 2>{stored, requested});
      label_to_er_.emplace(key, permuted);
      return permuted;
    };
    if (auto&& found = label_to_er_.find(label); found != label_to_er_.end())
      return serve(found->second);

    // generate in slot layout
    struct {
      container::svector<Index> outer, inner;
    } nested{sl.outer, sl.inner};

    ResultPtr result{nullptr};
    auto ibr = get_default_context().index_basis_registry();

    auto make_extents = [this, &ibr](auto&& ixs) -> container::svector<size_t> {
      return ixs | transform([this, &ibr](auto const& ix) -> size_t {
               SEQUANT_ASSERT(ix.space() == ibr->retrieve_space(L"i") ||
                              ix.space() == ibr->retrieve_space(L"a") ||
                              ix.space() == ibr->retrieve_space(L"x") ||
                              ix.space() == ibr->retrieve_space(L"m"));
               return ix.space() == ibr->retrieve_space(L"i")   ? nocc_
                      : ix.space() == ibr->retrieve_space(L"a") ? nvirt_
                      : ix.space() == ibr->retrieve_space(L"x")
                          ? naux_
                          : nvirt_;  // m (flat
                                     // PAO-like
                                     // leg)
             }) |
             ranges::to<container::svector<size_t>>;
    };

    auto const outer_extent = make_extents(nested.outer);

    auto const outer_tr = [&outer_extent, &nested, this]() {
      container::vector<TA::TiledRange1> tr1s;
      tr1s.reserve(outer_extent.size());
      std::size_t k = 0;
      for (auto const& ix : nested.outer) {
        tr1s.emplace_back(
            tr1_for(std::wstring(ix.space().base_key()), outer_extent[k]));
        ++k;
      }
      return TA::TiledRange(tr1s.begin(), tr1s.end());
    }();

    auto const outer_r = TA::Range(outer_extent);

    if (nested.inner.empty()) {
      // regular tensor
      using ArrayT = TA::DistArray<TA::Tensor<NumericT>, TAPolicyT>;
      ArrayT array{world, outer_tr};
      // SEQUANT_UT_YIELD_SPARSITY=<p>: under a sparse policy, leave a
      // deterministic fraction p of the tiles ZERO (real block sparsity), so
      // sparse-shape estimation and truncation are exercised.
      static double const sparsity = [] {
        char const* e = std::getenv("SEQUANT_UT_YIELD_SPARSITY");
        return e ? std::atof(e) : 0.0;
      }();
      std::size_t ord = 0;
      for (auto it = array.begin(); it != array.end(); ++it, ++ord) {
        if (!array.is_local(it.index())) continue;
        bool const zero =
            sparsity > 0.0 &&
            (static_cast<double>((ord * 2654435761u) % 1000u) / 1000.0 <
             sparsity);
        if (zero)
          *it = world.taskq.add(
              [](TA::Range const& r) {
                return TA::Tensor<NumericT>(r, NumericT{0});
              },
              it.make_range());
        else
          *it = world.taskq.add(random_tensor<NumericT>, it.make_range());
      }
      if constexpr (!std::is_same_v<TAPolicyT, TA::DensePolicy>)
        if (sparsity > 0.0) array.truncate();
      result = eval_result<ResultTensorTA<ArrayT>>(array);
    } else {
      // tensor of tensor
      using ArrayT = TA::DistArray<tot_tile_t<NumericT>, TAPolicyT>;

      auto const inner_extent = make_extents(nested.inner);
      auto const inner_r = TA::Range(inner_extent);

      auto make_tile = [inner_r](TA::Range const& orng) {
        return random_tensor_of_tensor<NumericT>(orng, inner_r);
      };

      ArrayT array{world, outer_tr};

      for (auto it = array.begin(); it != array.end(); ++it)
        if (array.is_local(it.index()))
          *it = world.taskq.add(make_tile, it.make_range());

      result = eval_result<ResultTensorOfTensorTA<ArrayT>>(array);
    }

    auto success = label_to_er_.emplace(label, result);
    SEQUANT_ASSERT(success.second && "couldn't store ResultPtr!");
    SEQUANT_ASSERT(success.first->second);
    return serve(success.first->second);
  }

  ///
  /// \param label eg.
  ///  - 't_vvoo', 'f_ov' for generic tensor key strings
  ///  - 't{a1,a2;i1,i2}', 'f{i1;a1}' supported by sequant::parse_expr
  ///
  /// \return ResultPtr
  ///
  /// \note The ResultPtr should already exist in the cache otherwise throws.
  ///       This overload is only intended to access already existing ERPtrs
  ///       from the cache. To create a new cache entry use the
  ///       operator()(Tensor const&) overload.
  ///
  sequant::ResultPtr operator()(std::wstring_view label) const {
    auto&& found = label_to_er_.find(label.data());
    if (found != label_to_er_.end()) return found->second;
    found = label_to_er_.find(tensor_to_key(label));
    if (found == label_to_er_.end())
      throw sequant::Exception{"attempted access of non-existent ResultPtr!"};
    // stored arrays are _canonical_-spelling shaped; serve the literal spelling
    // by applying its full leaf transform (orientation relabel + conj/phase),
    // exactly as evaluation would. A label with no slot list is not a tensor
    // spelling: hand it back as stored.
    if (label.find(L'{') == std::wstring_view::npos) return found->second;
    auto lt = sequant::deserialize<sequant::ExprPtr>(std::wstring(label))
                  ->as<sequant::Tensor>();
    auto annot_of = [](sequant::Tensor const& t) -> std::string {
      // mirror EvalExpr::indices_annot's convention: outer = proto-free,
      // inner = proto-carrying, tokens via to_label_annotation
      using ranges::views::filter;
      using ranges::views::intersperse;
      using ranges::views::join;
      using ranges::views::transform;
      auto lbl = [](sequant::Index const& ix) {
        // label + proto labels concatenated (to_label_annotation convention)
        std::string r = sequant::toUtf8(ix.label());
        for (auto const& pix : ix.proto_indices())
          r += sequant::toUtf8(pix.label());
        return r;
      };
      NestedTensorIndices const nti{t};
      std::string outer = nti.outer | transform(lbl) |
                          intersperse(std::string{","}) | join |
                          ranges::to<std::string>;
      std::string inner = nti.inner | transform(lbl) |
                          intersperse(std::string{","}) | join |
                          ranges::to<std::string>;
      return outer + (inner.empty() ? "" : (";" + inner));
    };
    auto const post = annot_of(lt);    // requested (as-written) mode order
    sequant::EvalExprTA const ev{lt};  // canonicalizes; computes the map
    // canonical (stored) mode order from the tensor's _slots_ (ev.annot() is
    // md-ordered for ToT leaves and may include proto-only named indices)
    auto const pre = annot_of(ev.expr()->as<sequant::Tensor>());
    auto const tr = ev.canon_transform();
    if (tr.trivial() && pre == post) return found->second;
    auto r =
        found->second->apply_transform(tr, {std::any{pre}, std::any{post}});
    // cache under the literal key: the fixture owns the transformed variant
    auto [it2, ok] = label_to_er_.emplace(std::wstring(label), std::move(r));
    return it2->second;
  }
};

enum struct ErrorTol : int { Loose = 1000, Normal = 100, Tight = 2 };

using enum ErrorTol;

template <ErrorTol Tol, std::floating_point T>
constexpr bool approx_equal(T val1, T val2) {
  constexpr auto margin =
      static_cast<int>(Tol) * std::numeric_limits<T>::epsilon();
  return (val1 - val2) == Catch::Approx(0.).margin(margin);
}

template <ErrorTol Tol = Normal, TA::tnsr_expr ArrExpr>
bool equal_tarrays(ArrExpr const& arr1, ArrExpr const& arr2) {
  typename ArrExpr::array_type diff;
  diff(arr1.annotation()) = arr1 - arr2;
  return approx_equal<Tol>(TA::norm2(diff), 0.);
}

template <ErrorTol Tol = Normal, TA::array Array>
bool equal_tarrays(Array arr1, Array arr2, std::string const& annot1,
                   std::string const& annot2) {
  return equal_tarrays<Tol>(arr1(annot1), arr2(annot2));
}

template <ErrorTol Tol = Normal, TA::array Array>
bool equal_tarrays(Array const& arr1,  //
                   Array const& arr2,  //
                   std::string const& annot) {
  return equal_tarrays<Tol>(arr1, arr2, annot, annot);
}

template <ErrorTol Tol = Normal, TA::detail::array_tos Array>
bool equal_tarrays(Array const& arr1, Array const& arr2) {
  return equal_tarrays<Tol>(arr1, arr2,
                            TA::detail::dummy_annotation(rank(arr1)),
                            TA::detail::dummy_annotation(rank(arr2)));
}

/// The halves of the stored modes \p modes of \p arr exchanged, as a host's
/// alias function does it for ResultTensorTA::time_reversed: the tile at a
/// tile index is the partner tile across the middle of each such mode (its
/// tile count / 2), shared, re-based onto this tile's range, on the rank
/// that holds the partner. The tiling and the shape's norms carry over.
template <typename ArrayT>
ArrayT swap_alias(ArrayT const& arr,
                  sequant::container::svector<std::size_t> const& modes) {
  using value_type = typename ArrayT::value_type;
  using shape_type = typename ArrayT::shape_type;
  using index1_type = typename TA::Range::index1_type;
  auto& world = arr.world();
  auto const& tr = arr.trange();
  TA::Range const tiles = tr.tiles_range();
  sequant::container::svector<index1_type> half(tr.rank(), 0);
  for (auto const m : modes) {
    REQUIRE(tr.dim(m).tile_extent() % 2 == 0);
    half[m] = static_cast<index1_type>(tr.dim(m).tile_extent() / 2);
  }
  auto const partner = [half, modes, tiles](std::size_t ord) {
    auto idx = tiles.idx(ord);
    for (auto const m : modes)
      idx[m] = idx[m] < half[m] ? idx[m] + half[m] : idx[m] - half[m];
    return static_cast<std::size_t>(tiles.ordinal(idx));
  };
  shape_type shape;
  if constexpr (!shape_type::is_dense()) {
    auto const& src_norms = arr.shape().data();
    TA::Tensor<typename shape_type::value_type> norms(tiles, 0);
    for (std::size_t ord = 0; ord != tiles.volume(); ++ord)
      norms.data()[ord] = src_norms.data()[partner(ord)];
    shape = shape_type(norms, tr, /*do_not_scale=*/true);
  }
  auto const src_pmap = arr.pmap();
  auto const owner = [src_pmap, partner](std::size_t ord) {
    return src_pmap->owner(partner(ord));
  };
  std::size_t n_local = 0;
  for (std::size_t ord = 0; ord != tiles.volume(); ++ord)
    if (owner(ord) == world.rank()) ++n_local;
  auto pmap = std::make_shared<TA::detail::UserPmap>(world, tiles.volume(),
                                                     n_local, owner);
  ArrayT dst(world, tr, shape, pmap);
  for (auto it = pmap->begin(); it != pmap->end(); ++it) {
    auto const ord = *it;
    if (dst.is_zero(ord)) continue;
    auto const range = tr.make_tile_range(ord);
    dst.set(ord, world.taskq.add(
                     [range](value_type const& src) -> value_type {
                       value_type out = src;
                       typename TA::Range::index_type shift(range.rank());
                       for (std::size_t d = 0; d < range.rank(); ++d)
                         shift[d] =
                             static_cast<index1_type>(range.lobound(d)) -
                             static_cast<index1_type>(out.range().lobound(d));
                       out.shift_to(shift);
                       return out;
                     },
                     arr.find(partner(ord))));
  }
  return dst;
}

/// the alias function the time reversals of these tests take
inline auto const swap_halves =
    [](auto const& arr, sequant::container::svector<std::size_t> const& modes) {
      return swap_alias(arr, modes);
    };

/// Time-reversal symmetric leaves for the TiledArray backend: the port of
/// the BTAS tests' trs_numeric fixture (test_eval_btas.cpp). Every tensor
/// label (with its shape) has a random complex master over the general
/// space [o↑ o↓ v↑ v↓] (and the density-fitting space), time-reversal
/// symmetric (the projection (M + conj(T M))/2, T on every Kramers mode that
/// is not Kramers-blind), and a leaf is served as the block of its master
/// its slots select, as a TiledArray array tiled by space (tilings()). The
/// time reversal of a value is these tests' image rule: the halves of the
/// exchanged modes swapped by an alias of their tiles (swap_alias), the
/// conjugation and the signs pending on the view
/// (ResultTensorTA::time_reversed).
namespace trs {

using Cplx = std::complex<double>;
using ArrayZ = TA::TSpArrayZ;
using ResultZ = sequant::ResultTensorTA<ArrayZ>;
using Node = sequant::FullBinaryNode<sequant::EvalExprTA>;
using Extents = std::vector<std::size_t>;

inline constexpr std::size_t n_occ = 4, n_vir = 2, n_df = 4;
/// the general space [o↑ o↓ v↑ v↓] every Kramers mode of a master is over
inline constexpr std::size_t n_gen = 2 * (n_occ + n_vir);

/// the occupied and the virtual space with their Kramers flavours registered
/// as partners (i↑/i↓ and a↑/a↓, whose unions are i and a), the
/// density-fitting space Κ, and the leaf fold on (@p leaf_fold) or off
inline sequant::Context context(bool leaf_fold) {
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

/// the base key of the space labeled @p label
inline std::wstring base_key(wchar_t const* label) {
  return std::wstring(sequant::get_default_context()
                          .index_basis_registry()
                          ->retrieve_space(label)
                          .base_key());
}

/// the tiling of each space, by base key: a union space in two congruent
/// halves (a doublet space)
inline std::map<std::wstring, TA::TiledRange1> tilings() {
  return {{base_key(L"i"), TA::TiledRange1{0, 2, 4, 6, 8}},
          {base_key(L"i↑"), TA::TiledRange1{0, 2, 4}},
          {base_key(L"i↓"), TA::TiledRange1{0, 2, 4}},
          {base_key(L"a"), TA::TiledRange1{0, 1, 2, 3, 4}},
          {base_key(L"a↑"), TA::TiledRange1{0, 1, 2}},
          {base_key(L"a↓"), TA::TiledRange1{0, 1, 2}},
          {base_key(L"Κ"), TA::TiledRange1{0, 2, 4}}};
}

/// the extents of the spaces, by base key (the dry run's size regime)
inline std::map<std::wstring, std::size_t> space_extents() {
  std::map<std::wstring, std::size_t> out;
  for (auto const& [k, tr1] : tilings())
    out[k] = static_cast<std::size_t>(tr1.elements_range().second -
                                      tr1.elements_range().first);
  return out;
}

/// where the slot of an index reads a mode of a master tensor: the range
/// [offset, offset + extent) of the general space (a union index reads its
/// two halves, up then down), or of the density-fitting space
struct Mode {
  std::size_t offset, extent;
  bool df;
};

inline Mode mode_of(sequant::Index const& ix) {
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
  throw std::runtime_error("trs: the space of " +
                           sequant::toUtf8(ix.full_label()));
}

/// the time-reversal partner of coordinate @p c of the general space, and
/// whether @p c is in an up half
inline std::pair<std::size_t, bool> partner(std::size_t c) {
  if (c < n_occ) return {c + n_occ, true};
  if (c < 2 * n_occ) return {c - n_occ, false};
  auto const v = c - 2 * n_occ;
  if (v < n_vir) return {c + n_vir, true};
  return {c - n_vir, false};
}

/// a dense row-major array of extents ext
struct Dense {
  Extents ext;
  std::vector<Cplx> data;
  explicit Dense(Extents e) : ext(std::move(e)) {
    std::size_t n = 1;
    for (auto x : ext) n *= x;
    data.assign(n, Cplx(0));
  }
};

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

inline std::size_t ordinal_of(Extents const& extents, Extents const& x) {
  std::size_t o = 0;
  for (std::size_t m = 0; m != extents.size(); ++m) o = o * extents[m] + x[m];
  return o;
}

/// conj(T M), T acting on each mode flagged in @p on: (T v)[↓ k] = v[↑ k],
/// (T v)[↑ k] = -v[↓ k]
inline Dense time_reversal(Dense const& m, std::vector<bool> const& on) {
  Dense out(m.ext);
  for_each_index(m.ext, [&](Extents const& x, std::size_t ord) {
    Extents y = x;
    bool negate = false;
    for (std::size_t k = 0; k != m.ext.size(); ++k) {
      if (!on[k]) continue;
      auto const [p, up] = partner(x[k]);
      y[k] = p;
      if (up) negate = !negate;
    }
    auto const v = std::conj(m.data[ordinal_of(m.ext, y)]);
    out.data[ord] = negate ? -v : v;
  });
  return out;
}

/// @p m with its modes @p a and @p b exchanged
inline Dense exchanged(Dense const& m, std::size_t a, std::size_t b) {
  Dense out(m.ext);
  for_each_index(m.ext, [&](Extents const& x, std::size_t ord) {
    Extents y = x;
    std::swap(y[a], y[b]);
    out.data[ord] = m.data[ordinal_of(m.ext, y)];
  });
  return out;
}

inline Dense combined(Dense const& a, Dense const& b, Cplx fa, Cplx fb) {
  Dense out(a.ext);
  for (std::size_t k = 0; k != a.data.size(); ++k)
    out.data[k] = fa * a.data[k] + fb * b.data[k];
  return out;
}

/// The leaf provider (see the namespace): the masters with the declared
/// slot symmetries -- antisymmetric bundles (of two slots), a Hermitian
/// bra-ket exchange, and a Kramers-blind slot, whose down half repeats the
/// up half.
struct Leaves {
  /// whether slot @p slot of the tensor labeled @p label is Kramers-blind
  std::function<bool(std::wstring_view, std::size_t)> blind =
      [](std::wstring_view, std::size_t) { return false; };
  mutable std::map<std::wstring, Dense> masters;
  mutable std::mt19937 rng{20261221};

  Dense const& master(sequant::Tensor const& t) const {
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
    Dense m(ext);
    std::uniform_real_distribution<double> u(-0.5, 0.5);
    for (auto& x : m.data) x = Cplx(u(rng), u(rng));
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
      REQUIRE(nb == nk);
      Dense swapped = m;
      for (std::size_t k = 0; k != nb; ++k)
        swapped = exchanged(swapped, k, nb + k);
      for (auto& x : swapped.data) x = std::conj(x);
      m = combined(
          m, swapped, 0.5,
          t.braket_symmetry() == BraKetSymmetry::Conjugate ? 0.5 : -0.5);
    }
    for (std::size_t k = 0; k != df.size(); ++k) {
      if (!blind_modes[k]) continue;
      Dense b = m;
      for_each_index(ext, [&](Extents const& x, std::size_t ord) {
        auto const [p, up] = partner(x[k]);
        if (up) return;
        Extents y = x;
        y[k] = p;
        b.data[ord] = m.data[ordinal_of(ext, y)];
      });
      m = std::move(b);
    }
    return masters.emplace(key, std::move(m)).first->second;
  }

  /// the block of the master of @p t its slots select, in its slot order
  Dense slice(sequant::Tensor const& t) const {
    auto const& m = master(t);
    std::vector<Mode> modes;
    Extents ext;
    for (Index const& ix : t.const_slots()) {
      modes.push_back(mode_of(ix));
      ext.push_back(modes.back().extent);
    }
    Dense out(ext);
    for_each_index(ext, [&](Extents const& x, std::size_t ord) {
      Extents y = x;
      for (std::size_t k = 0; k != x.size(); ++k) y[k] += modes[k].offset;
      out.data[ord] = m.data[ordinal_of(m.ext, y)];
    });
    return out;
  }

  /// the leaf @p t as an array tiled by the spaces of its slots
  ArrayZ array(sequant::Tensor const& t) const {
    auto const d = slice(t);
    auto const tiling = tilings();
    std::vector<TA::TiledRange1> dims;
    for (Index const& ix : t.const_slots())
      dims.push_back(tiling.at(std::wstring(ix.space().base_key())));
    TA::TiledRange const tr(dims.begin(), dims.end());
    return TA::make_array<ArrayZ>(
        TA::get_default_world(), tr,
        [&d](TA::Tensor<Cplx>& tile, TA::Range const& r) -> double {
          tile = TA::Tensor<Cplx>(r);
          double n = 0;
          for (auto const& idx : r) {
            Extents x(idx.begin(), idx.end());
            auto const v = d.data[ordinal_of(d.ext, x)];
            tile(idx) = v;
            n += std::norm(v);
          }
          return std::sqrt(n);
        });
  }

  template <sequant::meta::can_evaluate NodeT>
  sequant::ResultPtr operator()(NodeT const& node) const {
    using namespace sequant;
    if (node->is_tensor())
      return eval_result<ResultZ>(array(node->expr()->template as<Tensor>()));
    REQUIRE(node->is_constant());
    return eval_result<ResultScalar<Cplx>>(
        node->as_constant().template value<Cplx>());
  }
};

/// the time reversal of a value by these tests' image rule (see the
/// namespace), a value on disk or evaluated lazily read first
inline sequant::ResultPtr time_reverse(
    sequant::Result const& operand,
    sequant::container::svector<sequant::HalfExchange> const& exchange) {
  if (operand.is_lazy() || operand.is_on_disk())
    return time_reverse(*operand.in_memory(), exchange);
  return operand.as<ResultZ>().time_reversed(exchange, swap_halves);
}

/// the array ops of these tests: the spaces tiled by tilings(), those whose
/// labels are @p doublets declared doublet axes, the time reversal by the
/// image rule
inline sequant::BackendArrayOps array_ops(
    std::set<std::wstring> const& doublets = {}) {
  std::set<std::wstring> keys;
  for (auto const& l : doublets) keys.insert(base_key(l.c_str()));
  auto aops = sequant::make_ta_array_ops<ArrayZ>(
      tilings(), TA::get_default_world(), std::move(keys));
  aops.time_reverse =
      [](sequant::Result const& operand, sequant::Index::index_vector const&,
         sequant::container::svector<sequant::HalfExchange> const& exchange,
         sequant::container::svector<sequant::DoubletBlock> const&) {
        return time_reverse(operand, exchange);
      };
  return aops;
}

/// the evaluation tree of @p e with the indices @p open kept open
inline Node tree(sequant::ExprPtr const& e, sequant::IndexSet const& open,
                 sequant::BinarizationOptions const& opts) {
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  return sequant::binarize<sequant::EvalExprTA>(e, open, opts);
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
}

/// the tensor spelled @p s, time-reversal symmetric, with no other symmetry
inline sequant::ExprPtr T(std::wstring_view s) {
  using namespace sequant;
  auto const t = deserialize(s, {.def_perm_symm = Symmetry::Nonsymm,
                                 .def_braket_symm = BraKetSymmetry::Nonsymm,
                                 .def_col_symm = ColumnSymmetry::Nonsymm})
                     ->as<Tensor>();
  return ex<Tensor>(t.label(), bra(t.bra()), ket(t.ket()), aux(t.aux()),
                    Symmetry::Nonsymm, BraKetSymmetry::Nonsymm,
                    ColumnSymmetry::Nonsymm, KramersSymmetry::TimeReversal);
}

/// the product of the tensors spelled @p factors, unflattened
inline sequant::ExprPtr P(std::initializer_list<std::wstring_view> factors) {
  sequant::container::svector<sequant::ExprPtr> fs;
  for (auto f : factors) fs.push_back(T(f));
  return sequant::ex<sequant::Product>(fs);
}

inline sequant::IndexSet indices(
    std::initializer_list<std::wstring_view> labels) {
  sequant::IndexSet result;
  for (auto l : labels) result.insert(sequant::Index(l));
  return result;
}

/// the Kramers-blind identity of the projector C: its first two slots blind
inline sequant::eval::KramersBlindness c_blindness() {
  using namespace sequant;
  return {.blind_slot =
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
}

/// the value of @p node, evaluated on its own in its own layout
inline sequant::ResultPtr own_value(Node const& node, Leaves const& leaves) {
  auto const aops = array_ops();
  auto cache = sequant::cache_manager(std::array{node},
                                      [](auto const&) { return false; });
  cache.set_array_ops(&aops);
  return sequant::evaluate(node, node->annot(), leaves, cache);
}

/// the norm of the difference of the tile blocks of @p a and @p b along all
/// their tiles, both re-based to zero (two arrays of one tile structure, the
/// element coordinates aside); collective
inline double rebased_diff(ArrayZ const& a, ArrayZ const& b) {
  auto const rank = a.trange().rank();
  REQUIRE(b.trange().rank() == rank);
  std::vector<std::size_t> alo(rank, 0), ahi(rank), blo(rank, 0), bhi(rank);
  for (std::size_t m = 0; m != rank; ++m) {
    ahi[m] = a.trange().dim(m).tile_extent();
    bhi[m] = b.trange().dim(m).tile_extent();
    REQUIRE(ahi[m] == bhi[m]);
  }
  auto const ann = TA::detail::dummy_annotation(rank);
  ArrayZ d;
  d(ann) = a(ann).block(alo, ahi) - b(ann).block(blo, bhi);
  a.world().gop.fence();
  return TA::norm2(d);
}

}  // namespace trs

}  // namespace sequant::tests::eval_ta

#endif  // SEQUANT_TESTS_UNIT_TEST_EVAL_TA_FIXTURES_HPP
