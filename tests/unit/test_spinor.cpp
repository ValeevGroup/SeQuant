//
// Kramers tracer (spinor.{hpp,cpp}) unit tests.
//

#include <algorithm>
#include <bit>
#include <catch2/catch_test_macros.hpp>
#include <complex>
#include <iostream>
#include <numeric>
#include <random>

#include "catch2_sequant.hpp"

#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/expressions/expr_algorithms.hpp>
#include <SeQuant/core/expressions/tensor.hpp>
#include <SeQuant/core/io/serialization/serialization.hpp>
#include <SeQuant/core/rational.hpp>
#include <SeQuant/core/tensor_canonicalizer.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <SeQuant/core/utility/string.hpp>
#include <SeQuant/domain/mbpt/context.hpp>
#include <SeQuant/domain/mbpt/convention.hpp>
#include <SeQuant/domain/mbpt/models/cc.hpp>
#include <SeQuant/domain/mbpt/rules/csv.hpp>
#include <SeQuant/domain/mbpt/rules/df.hpp>
#include <SeQuant/domain/mbpt/spin.hpp>
#include <SeQuant/domain/mbpt/spinor.hpp>

#include <cstddef>
#include <memory>

TEST_CASE("kramers_trace", "[spinor]") {
  using namespace sequant;
  using namespace sequant::mbpt;

  auto ctx = get_default_context();
  ctx.set(CanonicalizeOptions{.method = CanonicalizationMethod::Complete});
  auto _ = set_scoped_default_context(ctx);

  // counts RealPart nodes anywhere in the expression tree
  auto count_realparts = [](const ExprPtr& expr) {
    std::size_t n = 0;
    expr->visit(
        [&n](const ExprPtr& current) {
          if (current->is<RealPart>()) ++n;
        },
        /* atoms_only = */ false);
    return n;
  };

  SECTION("MP2 energy") {
    // E = 1/4 g-bar^{a1 a2}_{i1 i2} t-bar^{i1 i2}_{a1 a2}  (Kramers-free)
    const auto E = ex<Constant>(rational{1, 4}) *
                   ex<Tensor>(L"g", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"},
                              Symmetry::Antisymm, Hermiticity::Hermitian,
                              ColumnSymmetry::Symm) *
                   ex<Tensor>(L"t", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"},
                              Symmetry::Antisymm, Hermiticity::NonHermitian,
                              ColumnSymmetry::Symm);

    ExprPtr result;
    REQUIRE_NOTHROW(result = closed_shell_kramers_trace(E));
    REQUIRE(result);

    INFO("closed_shell_kramers_trace(E_MP2) =\n" << toUtf8(to_latex(result)));

    REQUIRE(result->is<Sum>());

    // Each summand is `c * Re[1/2 g . t-bar]`, one per TRS-canonical Kramers
    // representative. With the global-T (whole-config) fold and sigma handled
    // by canonicalize — but the internal-T-reach (self-complementary block
    // fold) deferred — the MP2 energy yields 7 representatives: the 6-term form
    // plus the unfolded self-complementary pair (g^{a^ a_} and -g^{a_ a^}).
    REQUIRE(result->size() == 7);
    REQUIRE(count_realparts(result) == 7);

    // Coefficient bookkeeping: every summand is `c * Re[s * g . t-bar]` and
    // stands for c * s T-orbits of Kramers configurations (the T-fold pairs
    // the 2^n = 16 configurations into 8 orbits, and sigma merges some of
    // them). A real scalar can sit on either side of the wrapper -- RealPart's
    // canonical form hoists it out -- so the weight is the product c * s.
    std::size_t n_single = 0, n_doubled = 0, n_signed = 0;
    for (const auto& term : *result) {
      REQUIRE(term->is<Product>());
      const auto& prod = term->as<Product>();
      auto weight = prod.scalar();
      for (const auto& f : prod.factors())
        if (f->is<RealPart>() && f->as<RealPart>().inner()->is<Product>())
          weight *= f->as<RealPart>().inner()->as<Product>().scalar();
      if (weight == Constant::scalar_type{1})
        ++n_single;
      else if (weight == Constant::scalar_type{2})
        ++n_doubled;
      else if (weight == Constant::scalar_type{-1})
        ++n_signed;
    }
    // five single orbits, one orbit doubled by sigma, and the unfolded
    // self-complementary partner, spelled g^{a_ a^} with its antisymmetry
    // sign: 5 + 2 + 1 = 8 orbits, every one of the 16 configurations
    REQUIRE(n_single == 5);
    REQUIRE(n_doubled == 1);
    REQUIRE(n_signed == 1);
  }

  SECTION("kramers_config_orbits: doubles external + direct folds") {
    using Perm = container::svector<std::size_t>;
    // bit layout (KR-MP2 notes): s_i=bit3, s_j=bit2, s_a=bit1, s_b=bit0.
    const Perm P_ij = {0, 1, 3, 2};   // swap occ pair (bits 3<->2)
    const Perm P_ab = {1, 0, 2, 3};   // swap virt pair (bits 1<->0)
    const Perm SIGMA = {1, 0, 3, 2};  // particle interchange (both pairs)

    auto canon_set = [](const auto& orbits) {
      container::set<std::uint64_t> c;
      for (const auto& o : orbits) c.insert(o.front());  // front = orbit-min
      return c;
    };
    auto total_members = [](const auto& orbits) {
      std::size_t n = 0;
      for (const auto& o : orbits) n += o.size();
      return n;
    };

    // External / R2 antisymmetry: <P_ab, P_ij, T> -> exactly 5 blocks
    // {0,15},{3,12},{1,2,13,14},{4,7,8,11},{5,6,9,10} (canonicals 0,1,3,4,5).
    auto ext = kramers_config_orbits(4, {P_ab, P_ij}, /*use_T=*/true);
    REQUIRE(ext.size() == 5);
    REQUIRE(total_members(ext) == 16);
    REQUIRE(canon_set(ext) == container::set<std::uint64_t>{0, 1, 3, 4, 5});

    // MP2 direct: Klein-four <sigma, T> -> 6 orbits.
    auto direct = kramers_config_orbits(4, {SIGMA}, /*use_T=*/true);
    REQUIRE(direct.size() == 6);
    REQUIRE(total_members(direct) == 16);

    // Sanity: no folding (no generators, no T) -> 16 singleton orbits.
    auto none = kramers_config_orbits(4, {}, /*use_T=*/false);
    REQUIRE(none.size() == 16);
  }

  SECTION("kramers_config_orbits: rank-general external fold (1/2/3)") {
    using Perm = container::svector<std::size_t>;
    // The helper makes no rank assumption: external blocks = orbits of
    // (#down-occ, #down-virt) in {0..k}^2 under T -> singles 2, doubles 5,
    // triples 8. Generators are the S_k transpositions of each external group.

    // Singles (rank-1): n=2 (a,i), no within-group swap, just T -> 2.
    REQUIRE(kramers_config_orbits(2, {}, /*use_T=*/true).size() == 2);
    REQUIRE(kramers_config_orbits(2, {}, /*use_T=*/false).size() == 4);

    // Triples (rank-3): n=6, S_3 on the virtual triple (bits 5,4,3) and on the
    // occupied triple (bits 2,1,0) via adjacent transpositions, plus T -> 8.
    const Perm v_54 = {0, 1, 2, 3, 5, 4};
    const Perm v_43 = {0, 1, 2, 4, 3, 5};
    const Perm o_21 = {0, 2, 1, 3, 4, 5};
    const Perm o_10 = {1, 0, 2, 3, 4, 5};
    auto triples =
        kramers_config_orbits(6, {v_54, v_43, o_21, o_10}, /*use_T=*/true);
    std::size_t triples_members = 0;
    for (const auto& o : triples) triples_members += o.size();
    REQUIRE(triples_members == 64);
    REQUIRE(triples.size() == 8);
  }

  SECTION("CC external fold: CCD R2 driver -> 5 labeled blocks") {
    using sequant::reserved::antisymm_label;
    // driver:  Â^{a1 a2}_{i1 i2} * g-bar^{a1 a2}_{i1 i2}  (all indices
    // external)
    auto A = ex<Tensor>(antisymm_label(), bra{L"a_1", L"a_2"},
                        ket{L"i_1", L"i_2"}, Symmetry::Antisymm);
    auto g = ex<Tensor>(L"g", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"},
                        Symmetry::Antisymm, Hermiticity::Hermitian,
                        ColumnSymmetry::Symm);
    auto driver = A * g;

    container::svector<ExprPtr> blocks;
    REQUIRE_NOTHROW(blocks = closed_shell_kramers_CC_trace(driver));

    INFO("CCD driver external blocks:");
    for (const auto& b : blocks) INFO("  " << toUtf8(to_latex(b)));

    // doubles external antisymmetry + T -> 5 symmetry-unique blocks
    REQUIRE(blocks.size() == 5);

    // Â is factored out; each block's remaining tensors carry fully
    // Kramers-labeled indices (every index has an up/down spin annotation)
    auto all_labeled = [](const ExprPtr& b) {
      bool ok = true;
      b->visit(
          [&ok](const ExprPtr& cur) {
            if (!cur->is<Tensor>()) return;
            const auto& t = cur->as<Tensor>();
            auto check = [&ok](const Index& idx) {
              const auto s = mbpt::to_spin(idx.space().qns());
              if (s != mbpt::Spin::alpha && s != mbpt::Spin::beta) ok = false;
            };
            for (const auto& idx : t.bra()) check(idx);
            for (const auto& idx : t.ket()) check(idx);
          },
          /* atoms_only = */ true);
      return ok;
    };
    for (const auto& b : blocks) REQUIRE(all_labeled(b));
  }

  SECTION("CC internal fold: CCD pp-ladder -> 5 blocks, internal classes") {
    using sequant::reserved::antisymm_label;
    // pp-ladder:  1/2 Â^{a1a2}_{i1i2} * g-bar^{a1a2}_{a3a4} *
    // t-bar^{a3a4}_{i1i2}
    //   external a1,a2 (virt), i1,i2 (occ); internal (contracted) a3,a4 (virt).
    auto A = ex<Tensor>(antisymm_label(), bra{L"a_1", L"a_2"},
                        ket{L"i_1", L"i_2"}, Symmetry::Antisymm);
    auto g = ex<Tensor>(L"g", bra{L"a_1", L"a_2"}, ket{L"a_3", L"a_4"},
                        Symmetry::Antisymm, Hermiticity::Hermitian,
                        ColumnSymmetry::Symm);
    auto t = ex<Tensor>(L"t", bra{L"a_3", L"a_4"}, ket{L"i_1", L"i_2"},
                        Symmetry::Antisymm, Hermiticity::NonHermitian,
                        ColumnSymmetry::Symm);
    auto ppladder = ex<Constant>(rational{1, 2}) * A * g * t;

    container::svector<ExprPtr> blocks;
    REQUIRE_NOTHROW(blocks = closed_shell_kramers_CC_trace(ppladder));

    // external fold is universal -> still 5 blocks
    REQUIRE(blocks.size() == 5);

    // each block sums the internal Kramers configs of (c1,c2); every index
    // (external + internal) is Kramers-labeled, and the block is non-empty.
    auto term_count = [](const ExprPtr& b) -> std::size_t {
      return b->is<Sum>() ? b->as<Sum>().size() : 1;
    };
    for (const auto& b : blocks) {
      REQUIRE(b);
      INFO("pp-ladder block (" << term_count(b)
                               << " terms): " << toUtf8(to_latex(b)));
      REQUIRE(term_count(b) >= 1);
      bool labeled = true;
      b->visit(
          [&labeled](const ExprPtr& cur) {
            if (!cur->is<Tensor>()) return;
            const auto& tt = cur->as<Tensor>();
            for (const auto& idx : tt.bra())
              if (mbpt::to_spin(idx.space().qns()) == mbpt::Spin::any)
                labeled = false;
            for (const auto& idx : tt.ket())
              if (mbpt::to_spin(idx.space().qns()) == mbpt::Spin::any)
                labeled = false;
          },
          /* atoms_only = */ true);
      REQUIRE(labeled);
    }
  }

  SECTION("CC internal fold: heterogeneous contraction (ring) -> 4 classes") {
    using sequant::reserved::antisymm_label;
    // A heterogeneous internal pair (one virtual a3, one occupied i3) is
    // contracted between g and t. sigma = swap(a3,i3) maps virt<->occ, so it is
    // NOT a symmetry (canonicalize won't merge) -> 4 internal classes in a
    // generic external block, vs the pp-ladder's 3 (homogeneous pair).
    auto A = ex<Tensor>(antisymm_label(), bra{L"a_1", L"a_2"},
                        ket{L"i_1", L"i_2"}, Symmetry::Antisymm);
    auto g = ex<Tensor>(L"g", bra{L"a_1", L"a_2"}, ket{L"a_3", L"i_3"},
                        Symmetry::Nonsymm, Hermiticity::Hermitian,
                        ColumnSymmetry::Symm);
    auto t = ex<Tensor>(L"t", bra{L"a_3", L"i_3"}, ket{L"i_1", L"i_2"},
                        Symmetry::Nonsymm, Hermiticity::NonHermitian,
                        ColumnSymmetry::Symm);
    auto ring = A * g * t;

    container::svector<ExprPtr> blocks;
    REQUIRE_NOTHROW(blocks = closed_shell_kramers_CC_trace(ring));
    REQUIRE(blocks.size() == 5);

    auto term_count = [](const ExprPtr& b) -> std::size_t {
      return b->is<Sum>() ? b->as<Sum>().size() : 1;
    };
    // the Kramers labels of a term's internal pair, the two indices its g and
    // t share, as (virtual label, occupied label)
    auto internal_class = [](const ExprPtr& term) {
      const Tensor* g = nullptr;
      const Tensor* t = nullptr;
      for (const auto& f : term->as<Product>().factors()) {
        if (!f->is<Tensor>()) continue;
        const auto& tnsr = f->as<Tensor>();
        if (tnsr.label() == L"g") g = &tnsr;
        if (tnsr.label() == L"t") t = &tnsr;
      }
      REQUIRE(g);
      REQUIRE(t);
      auto slots_of = [](const Tensor& tnsr) {
        container::svector<Index> slots;
        for (const auto& idx : tnsr.bra()) slots.push_back(idx);
        for (const auto& idx : tnsr.ket()) slots.push_back(idx);
        return slots;
      };
      std::pair<mbpt::Spin, mbpt::Spin> cls{mbpt::Spin::any, mbpt::Spin::any};
      for (const auto& gi : slots_of(*g))
        for (const auto& ti : slots_of(*t))
          if (gi == ti)
            (gi.label().front() == L'a' ? cls.first : cls.second) =
                mbpt::to_spin(gi.space().qns());
      return cls;
    };
    // generic external blocks: 4 internal classes (no sigma fold); at least
    // one block must show all 4 distinct internal configs. Â is expanded in
    // full (KramersAExpansion::full, the default) and g and t are not
    // antisymmetric here, so the 4 signed external permutations, 1/(2! 2!)
    // each, do not merge: each carries its own copy of every internal class.
    std::size_t max_classes = 0;
    for (const auto& b : blocks) {
      INFO("ring block (" << term_count(b) << " terms)");
      REQUIRE(b->is<Sum>());
      container::set<std::pair<mbpt::Spin, mbpt::Spin>> classes;
      for (const auto& term : *b) {
        REQUIRE(term->is<Product>());
        const auto c = term->as<Product>().scalar();
        REQUIRE(c * c == Constant::scalar_type{rational{1, 16}});
        classes.insert(internal_class(term));
      }
      REQUIRE(term_count(b) == 4 * classes.size());
      max_classes = std::max(max_classes, classes.size());
    }
    REQUIRE(max_classes == 4);
  }

  SECTION("CC internal fold: separable T2^2 quad -> 10 classes (9-vs-10)") {
    using sequant::reserved::antisymm_label;
    // separable quad: 1/4 Â g-bar^{a3a4}_{i3i4} t-bar^{a3a4}_{i1i2}
    //                       t-bar^{a1a2}_{i3i4}
    //   two homogeneous internal pairs (a3,a4 virt; i3,i4 occ). The surviving
    //   internal symmetry is the COMBINED sigma=(i3 i4)(a3 a4) -> 10 classes;
    //   two independent swaps would (wrongly) give 9. canonicalize must merge
    //   only via valid same-Kramers dummy relabels.
    auto A = ex<Tensor>(antisymm_label(), bra{L"a_1", L"a_2"},
                        ket{L"i_1", L"i_2"}, Symmetry::Antisymm);
    auto g = ex<Tensor>(L"g", bra{L"i_3", L"i_4"}, ket{L"a_3", L"a_4"},
                        Symmetry::Antisymm, Hermiticity::Hermitian,
                        ColumnSymmetry::Symm);
    auto t1 = ex<Tensor>(L"t", bra{L"a_3", L"a_4"}, ket{L"i_1", L"i_2"},
                         Symmetry::Antisymm, Hermiticity::NonHermitian,
                         ColumnSymmetry::Symm);
    auto t2 = ex<Tensor>(L"t", bra{L"a_1", L"a_2"}, ket{L"i_3", L"i_4"},
                         Symmetry::Antisymm, Hermiticity::NonHermitian,
                         ColumnSymmetry::Symm);
    auto quad = ex<Constant>(rational{1, 4}) * A * g * t1 * t2;

    container::svector<ExprPtr> blocks;
    REQUIRE_NOTHROW(blocks = closed_shell_kramers_CC_trace(quad));
    REQUIRE(blocks.size() == 5);

    auto term_count = [](const ExprPtr& b) -> std::size_t {
      return b->is<Sum>() ? b->as<Sum>().size() : 1;
    };
    std::size_t max_terms = 0;
    for (const auto& b : blocks) {
      INFO("quad block (" << term_count(b) << " terms)");
      max_terms = std::max(max_terms, term_count(b));
    }
    // The notes' emit-and-reconstruct strategy counts 10 internal classes under
    // the COMBINED sigma=(i3i4)(a3a4) (independent swaps excluded for a single
    // signed config). This tracer instead sums all 16 internal configs and lets
    // canonicalize merge: for the SUMMED contraction each independent
    // homogeneous-pair swap IS a symmetry (the double antisymmetry of g and the
    // amplitude cancels the two signs), so canonicalize folds under the full
    // Klein-4 -> 9. canonicalize only merges provably-equal terms and the
    // 16-config sum is value-exact, so 9 is value-preserving (the 9-vs-10
    // hazard only affects external reconstruction, which is eval-time). The
    // definitive value check is the numeric CCk validation.
    REQUIRE(max_terms == 9);
  }

  SECTION("kramers_external_blocks: doubles reconstruction transforms") {
    using Perm = container::svector<std::size_t>;
    const Perm P_ab = {1, 0, 2, 3};  // swap virt bits 0,1
    const Perm P_ij = {0, 1, 3, 2};  // swap occ bits 2,3
    auto blocks = kramers_external_blocks(4, {P_ab, P_ij}, /*use_T=*/true);
    REQUIRE(blocks.size() == 5);

    auto apply_perm = [](const Perm& p, std::uint64_t m) {
      std::uint64_t out = 0;
      for (std::size_t k = 0; k < p.size(); ++k)
        if ((m >> k) & 1u) out |= (std::uint64_t{1} << p[k]);
      return out;
    };
    const std::uint64_t full = 15;

    std::size_t total = 0;
    for (const auto& b : blocks) {
      total += b.members.size();
      bool found_canonical = false;
      for (const auto& mem : b.members) {
        // perm/conj must reproduce the member's config from the canonical:
        // bit-permutation commutes with complement, so the config is
        // apply_perm(perm, canonical), complemented iff conj (an odd # of T's).
        const auto pc = apply_perm(mem.perm, b.canonical);
        const auto expected = mem.conj ? ((~pc) & full) : pc;
        REQUIRE(mem.config == expected);
        if (mem.config == b.canonical) {
          found_canonical = true;
          REQUIRE(mem.sign == 1);
          REQUIRE(!mem.conj);
        }
      }
      REQUIRE(found_canonical);
    }
    REQUIRE(total == 16);

    // unambiguous T-pair members: block(complement) = +conj(block(canonical))
    // for canonicals 0000 (#down 0) and 0011 (#down 2), both even -> sign +1.
    auto find_member = [&](std::uint64_t canon,
                           std::uint64_t cfg) -> const KramersBlockMember* {
      for (const auto& b : blocks)
        if (b.canonical == canon)
          for (const auto& m : b.members)
            if (m.config == cfg) return &m;
      return nullptr;
    };
    const auto* m15 = find_member(0, 15);
    REQUIRE(m15);
    REQUIRE(m15->conj);
    REQUIRE(m15->sign == 1);
    const auto* m12 = find_member(3, 12);
    REQUIRE(m12);
    REQUIRE(m12->conj);
    REQUIRE(m12->sign == 1);
  }

  SECTION("kramers_external_blocks: symmetric (raw g) generators") {
    using Perm = container::svector<std::size_t>;
    // A raw, non-antisymmetrized integral g^{ab}_{ij} folds under particle
    // interchange sigma (swap BOTH pairs, sign +1) and T -> 6 blocks (vs the
    // antisymmetrized ḡ[as]'s 5). sigma is passed as a symm_perm (sign +1).
    const Perm SIGMA = {1, 0, 3, 2};  // swap virt pair AND occ pair
    auto blocks =
        kramers_external_blocks(4, /*antisym=*/{}, /*use_T=*/true, {SIGMA});
    REQUIRE(blocks.size() == 6);

    auto apply_perm = [](const Perm& p, std::uint64_t m) {
      std::uint64_t out = 0;
      for (std::size_t k = 0; k < p.size(); ++k)
        if ((m >> k) & 1u) out |= (std::uint64_t{1} << p[k]);
      return out;
    };
    const std::uint64_t full = 15;

    std::size_t total = 0;
    for (const auto& b : blocks) {
      total += b.members.size();
      for (const auto& mem : b.members) {
        // same perm/conj <-> config invariant as the antisymm case.
        const auto pc = apply_perm(mem.perm, b.canonical);
        REQUIRE(mem.config == (mem.conj ? ((~pc) & full) : pc));
        // a pure-sigma member (no T, i.e. conj=false, non-identity perm) must
        // carry sign +1 (sigma is a symmetry, not an antisymmetry).
        if (!mem.conj && mem.config != b.canonical) REQUIRE(mem.sign == 1);
      }
    }
    REQUIRE(total == 16);
  }
}

TEST_CASE("kramers_transform_bit_engine", "[orbit-transform]") {
  // Semantic validation of the on-the-fly bit-representation transform
  // (kramers_transform) against (a) the table generator
  // (kramers_external_blocks) and (b) flavor blocks extracted directly from a
  // synthetic spinor tensor that is antisymmetric within the virtual and
  // occupied external groups and exactly T-symmetric. Rank-general: r = 1..3.
  using namespace sequant;
  using namespace sequant::mbpt;
  constexpr std::size_t d = 2;       // orbitals per Kramers flavor
  constexpr std::size_t sd = 2 * d;  // spinor slot dimension
  using C = std::complex<double>;

  for (std::size_t r : {std::size_t{1}, std::size_t{2}, std::size_t{3}}) {
    INFO("rank r = " << r);
    const std::size_t n = 2 * r;
    std::size_t vol = 1;
    for (std::size_t k = 0; k < n; ++k) vol *= sd;

    std::mt19937 rng(42 + static_cast<int>(r));
    std::uniform_real_distribution<double> u(-1, 1);
    std::vector<C> T0(vol);
    for (auto& x : T0) x = C{u(rng), u(rng)};

    auto components = [&](std::size_t flat) {
      std::vector<std::size_t> idx(n);
      for (std::size_t k = 0; k < n; ++k) {
        idx[k] = flat % sd;
        flat /= sd;
      }
      return idx;
    };
    auto flat_of = [&](const std::vector<std::size_t>& idx) {
      std::size_t f = 0;
      for (std::size_t k = n; k-- > 0;) f = f * sd + idx[k];
      return f;
    };

    // signed permutations of m elements
    auto perms_of = [](std::size_t m) {
      std::vector<std::pair<std::vector<std::size_t>, int>> out;
      std::vector<std::size_t> p(m);
      std::iota(p.begin(), p.end(), std::size_t{0});
      do {
        int inv = 0;
        for (std::size_t a = 0; a < m; ++a)
          for (std::size_t b = a + 1; b < m; ++b)
            if (p[a] > p[b]) ++inv;
        out.emplace_back(p, (inv % 2) ? -1 : +1);
      } while (std::next_permutation(p.begin(), p.end()));
      return out;
    };
    const auto P = perms_of(r);

    // antisymmetrize within the vir group [0,r) and the occ group [r,2r)
    std::vector<C> A(vol, C{0, 0});
    for (std::size_t f = 0; f < vol; ++f) {
      const auto idx = components(f);
      for (const auto& [p1, s1] : P)
        for (const auto& [p2, s2] : P) {
          std::vector<std::size_t> jdx(n);
          for (std::size_t k = 0; k < r; ++k) jdx[k] = idx[p1[k]];
          for (std::size_t k = 0; k < r; ++k) jdx[r + k] = idx[r + p2[k]];
          A[f] += static_cast<double>(s1 * s2) * T0[flat_of(jdx)];
        }
    }

    // T-projection: (Theta A)[..up_o..] = -conj(A[..down_o..]),
    //               (Theta A)[..down_o..] = +conj(A[..up_o..]); n is even so
    // Theta^2 = +1 and (A + Theta A)/2 is the T-even projection.
    auto theta = [&](const std::vector<C>& X) {
      std::vector<C> Y(vol);
      for (std::size_t f = 0; f < vol; ++f) {
        auto idx = components(f);
        int sgn = 1;
        for (std::size_t k = 0; k < n; ++k) {
          if (idx[k] < d) {
            idx[k] += d;
            sgn = -sgn;
          } else {
            idx[k] -= d;
          }
        }
        Y[f] = static_cast<double>(sgn) * std::conj(X[flat_of(idx)]);
      }
      return Y;
    };
    {
      const auto At = theta(A);
      for (std::size_t f = 0; f < vol; ++f) A[f] = 0.5 * (A[f] + At[f]);
      // idempotence sanity
      const auto At2 = theta(A);
      double dmax = 0, amax = 0;
      for (std::size_t f = 0; f < vol; ++f) {
        dmax = std::max(dmax, std::abs(A[f] - At2[f]));
        amax = std::max(amax, std::abs(A[f]));
      }
      REQUIRE(amax > 1e-8);
      REQUIRE(dmax < 1e-12 * std::max(1.0, amax));
    }

    // flavor-block extraction: component o_k in [0,d), spinor = o_k + d*bit_k
    const std::size_t bvol = std::size_t(1) << n;  // d=2: d^n = 2^n
    std::size_t bvol_full = 1;
    for (std::size_t k = 0; k < n; ++k) bvol_full *= d;
    REQUIRE(bvol == bvol_full);
    auto block_of = [&](std::uint64_t cfg) {
      std::vector<C> B(bvol_full);
      for (std::size_t fb = 0; fb < bvol_full; ++fb) {
        std::size_t rem = fb;
        std::vector<std::size_t> idx(n);
        for (std::size_t k = 0; k < n; ++k) {
          const std::size_t o = rem % d;
          rem /= d;
          idx[k] = o + d * ((cfg >> k) & 1u);
        }
        B[fb] = A[flat_of(idx)];
      }
      return B;
    };
    auto bcomponents = [&](std::size_t fb) {
      std::vector<std::size_t> idx(n);
      for (std::size_t k = 0; k < n; ++k) {
        idx[k] = fb % d;
        fb /= d;
      }
      return idx;
    };
    auto bflat = [&](const std::vector<std::size_t>& idx) {
      std::size_t f = 0;
      for (std::size_t k = n; k-- > 0;) f = f * d + idx[k];
      return f;
    };
    // out[idx] = sign*[conj]*in[jdx], jdx[p] = idx[perm[p]] (the einsum
    // convention `blk(std) = rep(perm-labels)`)
    auto apply = [&](const std::vector<C>& in, int sign, bool cnj,
                     const container::svector<std::size_t>& perm) {
      std::vector<C> out(bvol_full);
      for (std::size_t fb = 0; fb < bvol_full; ++fb) {
        const auto idx = bcomponents(fb);
        std::vector<std::size_t> jdx(n);
        for (std::size_t p = 0; p < n; ++p) jdx[p] = idx[perm[p]];
        C v = in[bflat(jdx)];
        if (cnj) v = std::conj(v);
        out[fb] = static_cast<double>(sign) * v;
      }
      return out;
    };
    auto close = [&](const std::vector<C>& X, const std::vector<C>& Y) {
      double dmax = 0;
      for (std::size_t f = 0; f < bvol_full; ++f)
        dmax = std::max(dmax, std::abs(X[f] - Y[f]));
      return dmax;
    };

    const auto gens = kramers_external_generators(r);
    const auto groups = kramers_external_groups(r);
    const auto blocks = kramers_external_blocks(n, gens, /*use_T=*/true);
    for (const auto& blk : blocks) {
      const auto Bc = block_of(blk.canonical);
      for (const auto& m : blk.members) {
        INFO("canonical=" << blk.canonical << " config=" << m.config);
        const auto Bd = block_of(m.config);
        // (a) the table transform must reproduce the directly extracted block
        const auto Bt = apply(Bc, m.sign, m.conj, m.perm);
        CHECK(close(Bt, Bd) < 1e-12);
        // (b) the on-the-fly transform must too
        const auto t2 = kramers_transform(n, groups, /*use_T=*/true,
                                          blk.canonical, m.config);
        REQUIRE(t2.has_value());
        const auto B2 = apply(Bc, t2->sign, t2->conj, t2->perm);
        {
          std::ostringstream oss;
          oss << "table: sign=" << m.sign << " conj=" << m.conj << " perm=[";
          for (auto q : m.perm) oss << q << " ";
          oss << "]  mine: sign=" << t2->sign << " conj=" << t2->conj
              << " perm=[";
          for (auto q : t2->perm) oss << q << " ";
          oss << "]";
          INFO(oss.str());
          CHECK(close(B2, Bd) < 1e-12);
        }
      }
    }
    // (c) configs in different orbits are rejected
    if (blocks.size() >= 2) {
      const auto miss = kramers_transform(
          n, groups, /*use_T=*/true, blocks[0].canonical, blocks[1].canonical);
      CHECK(!miss.has_value());
    }
    // (d) arbitrary re-basing: the transform between ANY two orbit members
    // (canon = an arbitrary member, not the orbit minimum) must be
    // value-correct. This is exactly how a consumer re-bases an orbit onto a
    // stored representative that is not the orbit minimum (MPQC's kr_recon:
    // spincase reps). The engine's order-preserving matching may differ from
    // the table's composed transform by a stabilizer element, which acts
    // trivially on a group-antisymmetric block — hence a value test, and both
    // fold modes (with/without T) are covered.
    for (const bool uT : {true, false}) {
      const auto blks = kramers_external_blocks(n, gens, uT);
      for (const auto& blk : blks) {
        for (const auto& mA : blk.members) {
          const auto BA = block_of(mA.config);
          for (const auto& mB : blk.members) {
            INFO("rebase " << mA.config << " -> " << mB.config
                           << " use_T=" << uT);
            const auto t =
                kramers_transform(n, groups, uT, mA.config, mB.config);
            REQUIRE(t.has_value());
            const auto BB = apply(BA, t->sign, t->conj, t->perm);
            CHECK(close(BB, block_of(mB.config)) < 1e-12);
          }
        }
      }
    }
    // (e) the T-self-stabilizer decomposition used for the stored-rep
    // projection: cfg is T-self-conjugate iff a direct (no-T) matching
    // cfg -> ~cfg exists; then S = t_sign*sign_d * conj ∘ perm_d must map the
    // block to itself (Jacobi updates need not preserve this — consumers
    // enforce it by averaging T <- (T + S(T))/2).
    {
      const std::uint64_t full_mask = (std::uint64_t{1} << n) - 1;
      std::size_t n_self = 0;
      for (std::uint64_t cfg = 0; cfg <= full_mask; ++cfg) {
        const std::uint64_t pre = (~cfg) & full_mask;
        const auto md = kramers_transform(n, groups, /*use_T=*/false, cfg, pre);
        if (!md) continue;
        ++n_self;
        const int t_sign = (std::popcount(pre) & 1) ? -1 : +1;
        const auto B = block_of(cfg);
        const auto SB = apply(B, md->sign * t_sign, true, md->perm);
        INFO("T-self-stabilizer cfg=" << cfg);
        CHECK(close(SB, B) < 1e-12);
      }
      // every config with equal per-group up/down counts is self-conjugate;
      // rank 2 has 4 (the (ud,ud) class), rank 1 none, rank 3 none (odd group
      // size cannot split evenly)
      CHECK(n_self == (r == 2 ? 4u : 0u));
    }
  }
}

TEST_CASE("kramers_trace_internal_union", "[spinor][kramers][union]") {
  using namespace sequant;
  using namespace sequant::mbpt;
  using sequant::reserved::antisymm_label;

  auto ctx = get_default_context();
  ctx.set(CanonicalizeOptions{.method = CanonicalizationMethod::Complete});
  auto _ = set_scoped_default_context(ctx);

  // the number of Kramers-FLAVOURED indices a term uses (a union index --
  // the spin-free union of ↑ and ↓ -- carries no flavour)
  auto n_flavoured = [](const ExprPtr& term) {
    std::size_t n = 0;
    for (const auto& idx :
         get_used_indices<container::set<Index, Index::LabelCompare>>(term))
      if (to_spin(idx.space().qns()) != Spin::any) ++n;
    return n;
  };
  auto n_terms = [](const ExprPtr& e) {
    return e->is<Sum>() ? e->size() : std::size_t{1};
  };
  auto for_each_term = [](const ExprPtr& e, auto&& f) {
    if (e->is<Sum>())
      for (const auto& t : *e) f(t);
    else
      f(e);
  };
  auto count_realparts = [](const ExprPtr& expr) {
    std::size_t n = 0;
    expr->visit(
        [&n](const ExprPtr& current) {
          if (current->is<RealPart>()) ++n;
        },
        /* atoms_only = */ false);
    return n;
  };

  SECTION("CC residual: the internal indices stay the union (spin-free)") {
    // pp-ladder: 1/2 Â^{a1a2}_{i1i2} g^{a1a2}_{a3a4} t^{a3a4}_{i1i2};
    // a3, a4 internal
    auto A = ex<Tensor>(antisymm_label(), bra{L"a_1", L"a_2"},
                        ket{L"i_1", L"i_2"}, Symmetry::Antisymm);
    auto g = ex<Tensor>(L"g", bra{L"a_1", L"a_2"}, ket{L"a_3", L"a_4"},
                        Symmetry::Antisymm, Hermiticity::Hermitian,
                        ColumnSymmetry::Symm);
    auto t = ex<Tensor>(L"t", bra{L"a_3", L"a_4"}, ket{L"i_1", L"i_2"},
                        Symmetry::Antisymm, Hermiticity::NonHermitian,
                        ColumnSymmetry::Symm);
    auto ppladder = ex<Constant>(rational{1, 2}) * A * g * t;

    auto split = closed_shell_kramers_CC_trace(ppladder, /*expand_g=*/true);
    auto joined = closed_shell_kramers_CC_trace(
        ppladder, /*expand_g=*/true, /*use_T=*/true,
        /*drop_mixed_kramers_fock=*/false, KramersAExpansion::full,
        /*internal_union=*/true);
    // the external fold is untouched: 5 blocks either way
    REQUIRE(split.size() == 5);
    REQUIRE(joined.size() == 5);
    // the split path enumerates the internal pair: some term carries 6
    // flavoured indices (4 externals + a3, a4)
    bool any_six = false;
    for (const auto& b : split)
      for_each_term(b, [&](const ExprPtr& term) {
        if (n_flavoured(term) == 6) any_six = true;
      });
    REQUIRE(any_six);
    for (std::size_t b = 0; b < 5; ++b) {
      INFO("block " << b << ":\n" << toUtf8(to_latex(joined[b])));
      // union: every term carries exactly the 4 flavoured externals, the
      // internals are spin-free
      for_each_term(joined[b], [&](const ExprPtr& term) {
        REQUIRE(n_flavoured(term) == 4);
      });
      // and no more terms than the flavour-enumerated block
      REQUIRE(n_terms(joined[b]) <= n_terms(split[b]));
    }
  }

  SECTION("energy: nothing to enumerate, no Re fold") {
    // E = 1/4 g-bar^{a1 a2}_{i1 i2} t-bar^{i1 i2}_{a1 a2}
    const auto E = ex<Constant>(rational{1, 4}) *
                   ex<Tensor>(L"g", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"},
                              Symmetry::Antisymm, Hermiticity::Hermitian,
                              ColumnSymmetry::Symm) *
                   ex<Tensor>(L"t", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"},
                              Symmetry::Antisymm, Hermiticity::NonHermitian,
                              ColumnSymmetry::Symm);
    auto r = closed_shell_kramers_trace(E, {}, /*fold_T=*/false,
                                        /*expand_g=*/true,
                                        /*drop_mixed_kramers_fock=*/false,
                                        /*internal_union=*/true);
    INFO(toUtf8(to_latex(r)));
    REQUIRE(count_realparts(r) == 0);
    for_each_term(
        r, [&](const ExprPtr& term) { REQUIRE(n_flavoured(term) == 0); });
    // the raw-g expansion of ONE union term (the flavour-enumerated form has
    // 7 representatives, see kramers_trace)
    REQUIRE(n_terms(r) <= 2);
  }
}

TEST_CASE("drop_mixed_kramers_fock_terms", "[spinor]") {
  using namespace sequant;
  using namespace sequant::mbpt;

  auto ctx = get_default_context();
  ctx.set(CanonicalizeOptions{.method = CanonicalizationMethod::Complete});
  auto _ = set_scoped_default_context(ctx);

  // f between the two indices, each labelled with the requested Kramers spin
  auto kr = [](std::wstring_view label, Spin s) {
    return s == Spin::alpha ? make_spinalpha(Index{label})
                            : make_spinbeta(Index{label});
  };
  auto fock = [&kr](std::wstring_view b, Spin sb, std::wstring_view k,
                    Spin sk) {
    return ex<Tensor>(L"f", sequant::bra{kr(b, sb)}, sequant::ket{kr(k, sk)},
                      Symmetry::Nonsymm, Hermiticity::Hermitian,
                      ColumnSymmetry::Symm);
  };
  auto g_pure = [&kr](std::wstring_view i, std::wstring_view a) {
    return ex<Tensor>(L"g", sequant::bra{kr(i, Spin::alpha)},
                      sequant::ket{kr(a, Spin::alpha)}, Symmetry::Nonsymm,
                      Hermiticity::Hermitian, ColumnSymmetry::Symm);
  };

  SECTION("a mixed-Kramers f kills its term, a pure one survives") {
    auto pure = fock(L"i_1", Spin::alpha, L"i_2", Spin::alpha);
    auto mixed_occ = fock(L"i_1", Spin::alpha, L"i_2", Spin::beta);
    auto mixed_vir = fock(L"a_1", Spin::beta, L"a_2", Spin::alpha);
    // occ-virt block is subject to the same rule
    auto mixed_ov = fock(L"i_1", Spin::alpha, L"a_1", Spin::beta);

    CHECK(drop_mixed_kramers_fock_terms(pure)->is<Tensor>());
    for (const auto& mixed : {mixed_occ, mixed_vir, mixed_ov}) {
      auto out = drop_mixed_kramers_fock_terms(mixed);
      REQUIRE(out->is<Constant>());
      CHECK(out->as<Constant>().is_zero());
    }
  }

  SECTION("only the offending summands are removed") {
    auto sum = ex<Sum>(ExprPtrList{
        fock(L"i_1", Spin::alpha, L"i_2", Spin::alpha),  // keep
        fock(L"i_1", Spin::alpha, L"i_2", Spin::beta),   // drop
        g_pure(L"i_1", L"a_1"),                          // keep (g is exempt)
        fock(L"a_1", Spin::beta, L"a_2", Spin::alpha),   // drop
    });
    REQUIRE(sum->size() == 4);
    auto out = drop_mixed_kramers_fock_terms(sum);
    REQUIRE(out->is<Sum>());
    CHECK(out->size() == 2);
  }

  SECTION("one mixed factor annihilates a whole product") {
    auto prod = ex<Product>(ExprPtrList{
        g_pure(L"i_1", L"a_1"), fock(L"i_1", Spin::alpha, L"i_2", Spin::beta)});
    auto out = drop_mixed_kramers_fock_terms(prod);
    REQUIRE(out->is<Constant>());
    CHECK(out->as<Constant>().is_zero());

    // ... but a product of only pure factors is untouched
    auto keep = ex<Product>(
        ExprPtrList{g_pure(L"i_1", L"a_1"),
                    fock(L"i_1", Spin::alpha, L"i_2", Spin::alpha)});
    CHECK(drop_mixed_kramers_fock_terms(keep)->is<Product>());
  }

  SECTION("everything dropped yields zero") {
    auto sum = ex<Sum>(ExprPtrList{
        fock(L"i_1", Spin::alpha, L"i_2", Spin::beta),
        fock(L"a_1", Spin::beta, L"a_2", Spin::alpha),
    });
    auto out = drop_mixed_kramers_fock_terms(sum);
    REQUIRE(out->is<Constant>());
    CHECK(out->as<Constant>().is_zero());
  }
}

TEST_CASE("kramers_trace_csv_no_slot_duplication", "[spinor]") {
  // Regression for the h2o PNS-MP1 derive crash: the CSV-proto'd MP1 energy
  // traced with fold_T=false must not produce summands with a repeated index
  // inside one bundle (TNv3 Edge::add_vertex throws on such a tensor). Root
  // cause was the lexicographic rewrite's positional named-edge skip meeting
  // a pure proto (named non-edge) index under the Conjugate braket fold.
  using namespace sequant;
  using namespace sequant::mbpt;

  auto ctx = get_default_context();
  ctx.set(CanonicalizeOptions{.method = CanonicalizationMethod::Complete});
  auto _ = set_scoped_default_context(ctx);

  const Index i1{L"i_1"}, i2{L"i_2"};
  const Index a1 = Index(L"a_1", {i1, i2});
  const Index a2 = Index(L"a_2", {i1, i2});

  const auto E = ex<Constant>(rational{1, 4}) *
                 ex<Tensor>(L"g", bra{i1, i2}, ket{a1, a2}, Symmetry::Antisymm,
                            BraKetSymmetry::Conjugate, ColumnSymmetry::Symm) *
                 ex<Tensor>(L"t", bra{a1, a2}, ket{i1, i2}, Symmetry::Antisymm,
                            BraKetSymmetry::Nonsymm, ColumnSymmetry::Symm);

  ExprPtr E_kr;
  REQUIRE_NOTHROW(E_kr = closed_shell_kramers_trace(E, {}, /*fold_T=*/false,
                                                    /*expand_g=*/true, false));
  expand(E_kr);
  flatten(E_kr);

  auto check_no_repeats = [](ExprPtr const& term) -> std::string {
    std::string bad;
    term->visit(
        [&](ExprPtr const& node) {
          if (!node->is<Tensor>()) return;
          auto const& t = node->as<Tensor>();
          auto scan = [&](auto const& rng) {
            std::vector<std::wstring> labels;
            for (auto const& ix : rng) labels.emplace_back(ix.full_label());
            std::sort(labels.begin(), labels.end());
            if (std::adjacent_find(labels.begin(), labels.end()) !=
                labels.end())
              bad = toUtf8(to_latex(node));
          };
          scan(t.bra());
          scan(t.ket());
        },
        /*atoms_only=*/true);
    return bad;
  };

  REQUIRE(E_kr->is<Sum>());
  std::size_t k = 0;
  for (auto const& term : *E_kr) {
    INFO("summand " << k << " = " << toUtf8(to_latex(term)));
    CHECK(check_no_repeats(term).empty());
    ++k;
  }

  ExprPtr folded;
  // the deprecated fold is exercised on purpose (the spin-flip pairing map)
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  REQUIRE_NOTHROW(
      folded = fold_conjugate_pairs_of_real_sum(
          E_kr, [](ExprPtr const& s) { return mbpt::swap_spin(s); }));
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
}

TEST_CASE("csv_df_commute", "[spinor][kramers]") {
  // density_fit and csv_transform must commute: the CSV projection acts on
  // index slots, the DF split on the (bra[k], ket[k]) electron pairs, so
  // splitting an integral before or after projecting its slots is the same
  // expression. Measured order dependence (h2o tpns=0 PNS-CCD, 2026-09-03)
  // says otherwise on the Kramers path, so pin the identity here.
  using namespace sequant;
  using namespace sequant::mbpt;

  auto isr = std::make_shared<IndexBasisRegistry>(
      *get_default_context().index_basis_registry());
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  if (!isr->retrieve_ptr(L"\u03bc\u0303")) add_pao_spaces(isr, Spin::any);
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  if (!isr->retrieve_ptr(L"\u039a")) add_df_spaces(isr);
  auto ctx = get_default_context();
  ctx.set(isr);
  ctx.set(CanonicalizeOptions{.method = CanonicalizationMethod::Complete});
  auto _ = set_scoped_default_context(ctx);

  const IndexBasis csv_basis = isr->retrieve(L"\u03bc\u0303");
  const IndexSpace df_basis = isr->retrieve_space(L"\u039a");
  const container::svector<std::wstring> csv_labels = {
      L"f", L"g", std::wstring(reserved::overlap_label())};

  auto csv = [&](ExprPtr const& e, bool kramers) {
    return csv_transform(e, csv_basis, L"C", csv_labels,
                         SlotVariance::Covariant, kramers);
  };
  auto df = [&](ExprPtr const& e) {
    return density_fit(e, df_basis, L"g", L"g");
  };
  auto norm = [](ExprPtr e) {
    expand(e);
    flatten(e);
    simplify(e);
    return e;
  };

  // print compactly and ONLY on failure: the expanded Kramers forms are large
  // enough that eagerly rendering them overflows the stack
  auto brief = [](ExprPtr const& e) {
    auto s = toUtf8(io::serialization::to_string(e));
    return s.size() > 3000 ? s.substr(0, 3000) + " ..." : s;
  };
  auto check_commutes = [&](ExprPtr const& input, bool kramers,
                            std::string const& what) {
    auto df_first = norm(csv(df(input->clone()), kramers));
    auto csv_first = norm(df(csv(input->clone(), kramers)));
    auto diff = norm(df_first - csv_first);
    const bool zero = diff->is<Constant>() && diff->as<Constant>().is_zero();
    if (!zero) {
      std::cout << "\n=== " << what << " DOES NOT COMMUTE\n"
                << "  df-then-csv: " << brief(df_first) << "\n"
                << "  csv-then-df: " << brief(csv_first) << "\n"
                << "  difference : " << brief(diff) << "\n";
    }
    CHECK(zero);
  };

  SECTION("spin-free CSV expansion") {
    const Index i1{L"i_1"}, i2{L"i_2"};
    const Index a1 = Index(L"a_1", {i1, i2});
    const Index a2 = Index(L"a_2", {i1, i2});
    auto e = ex<Tensor>(L"g", bra{i1, i2}, ket{a1, a2}, Symmetry::Nonsymm,
                        BraKetSymmetry::Conjugate, ColumnSymmetry::Symm) *
             ex<Tensor>(L"t", bra{a1, a2}, ket{i1, i2}, Symmetry::Nonsymm,
                        BraKetSymmetry::Nonsymm, ColumnSymmetry::Symm);
    check_commutes(e, /*kramers=*/false, "spin-free (oo|vv) . t");
  }

  SECTION("Kramers CSV expansion, contracted virtuals") {
    const Index i1{L"i_1"}, i2{L"i_2"};
    const Index a1 = Index(L"a_1", {i1, i2});
    const Index a2 = Index(L"a_2", {i1, i2});
    const auto E =
        ex<Constant>(rational{1, 4}) *
        ex<Tensor>(L"g", bra{i1, i2}, ket{a1, a2}, Symmetry::Antisymm,
                   BraKetSymmetry::Conjugate, ColumnSymmetry::Symm) *
        ex<Tensor>(L"t", bra{a1, a2}, ket{i1, i2}, Symmetry::Antisymm,
                   BraKetSymmetry::Nonsymm, ColumnSymmetry::Symm);
    ExprPtr E_kr;
    REQUIRE_NOTHROW(E_kr =
                        closed_shell_kramers_trace(E, {}, /*fold_T=*/false,
                                                   /*expand_g=*/true, false));
    expand(E_kr);
    flatten(E_kr);
    REQUIRE(E_kr->is<Sum>());
    std::size_t k = 0;
    for (auto const& term : *E_kr) {
      check_commutes(term, /*kramers=*/true,
                     "Kramers MP2 energy term " + std::to_string(k));
      ++k;
    }
  }
}

TEST_CASE("kramers_symmetry_propagation", "[spinor][kramers]") {
  auto lax_braket = sequant::tests::scoped_lax_braket_pairing();
  // Task 5 of the TRS canonicalizer: every c-number leaf emitted by the
  // Kramers trace carries KramersSymmetry::TimeReversal, the CSV and DF
  // transforms propagate it to the tensors they mint (C, DF factors), the
  // network fold (CanonicalizeOptions::fold_kramers) never increases the
  // number of down-first leaves and is idempotent.
  using namespace sequant;
  using namespace sequant::mbpt;

  auto isr = std::make_shared<IndexBasisRegistry>(
      *get_default_context().index_basis_registry());
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  if (!isr->retrieve_ptr(L"μ̃")) add_pao_spaces(isr, Spin::any);
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  if (!isr->retrieve_ptr(L"Κ")) add_df_spaces(isr);
  REQUIRE(isr->kramers_partner(isr->retrieve_space(L"a↑")));
  auto ctx = get_default_context();
  ctx.set(isr);
  ctx.set(CanonicalizeOptions{
      .method = CanonicalizationMethod::Complete,
      .fold_kramers = CanonicalizeOptions::FoldKramers::Yes});
  auto _ = set_scoped_default_context(ctx);
  const auto fold = CanonicalizeOptions::default_options().copy_and_set(
      CanonicalizeOptions::FoldKramers::Yes);

  auto n_non_trs = [](const ExprPtr& e) {
    std::size_t n = 0;
    e->visit(
        [&](const ExprPtr& node) {
          if (node->is<Tensor>() && node->as<Tensor>().kramers_symmetry() !=
                                        KramersSymmetry::TimeReversal)
            ++n;
        },
        /*atoms_only=*/true);
    return n;
  };
  auto n_tensors = [](const ExprPtr& e, auto pred) {
    std::size_t n = 0;
    e->visit(
        [&](const ExprPtr& node) {
          if (node->is<Tensor>() && pred(node->as<Tensor>())) ++n;
        },
        true);
    return n;
  };
  // down-first leaves of the VALUE spelling: a kept adjoint state exchanges
  // the bundles (the mark, see kramers_conjugate_mark), and a tensor whose
  // bra<->ket exchange the fold may spell (a definite hermiticity: the mark
  // is the exchange itself) counts only when neither orientation starts
  // with an up slot
  auto first_flavor = [&](auto slots) -> int {  // 1 up, -1 down, 0 none
    for (const Index& idx : slots)
      if (isr->kramers_partner(idx.space()))
        return isr->kramers_canonical(idx.space()) ? 1 : -1;
    return 0;
  };
  auto n_down_first = [&](const ExprPtr& e) {
    return n_tensors(e, [&](const Tensor& t) {
      int bra = first_flavor(t.bra()), ket = first_flavor(t.ket());
      const int aux = first_flavor(t.aux());
      if (t.adjointed()) std::swap(bra, ket);
      auto down_first = [&](int b, int k) {
        return (b ? b : (k ? k : aux)) < 0;
      };
      if (kramers_orientation_free(t))
        return down_first(bra, ket) && down_first(ket, bra);
      return down_first(bra, ket);
    });
  };

  const Index i1{L"i_1"}, i2{L"i_2"};
  const Index a1 = Index(L"a_1", {i1, i2});
  const Index a2 = Index(L"a_2", {i1, i2});
  const auto E = ex<Constant>(rational{1, 4}) *
                 ex<Tensor>(L"g", bra{i1, i2}, ket{a1, a2}, Symmetry::Antisymm,
                            BraKetSymmetry::Conjugate, ColumnSymmetry::Symm) *
                 ex<Tensor>(L"t", bra{a1, a2}, ket{i1, i2}, Symmetry::Antisymm,
                            BraKetSymmetry::Nonsymm, ColumnSymmetry::Symm);

  ExprPtr E_kr;
  REQUIRE_NOTHROW(E_kr = closed_shell_kramers_trace(E, {}, /*fold_T=*/false,
                                                    /*expand_g=*/true, false));
  expand(E_kr);
  flatten(E_kr);
  REQUIRE(E_kr->is<Sum>());
  REQUIRE(n_non_trs(E_kr) == 0);

  auto csv =
      csv_transform(E_kr, isr->retrieve(L"μ̃"), L"C",
                    {L"f", L"g", std::wstring(reserved::overlap_label())},
                    SlotVariance::Covariant, /*kramers=*/true);
  expand(csv);
  flatten(csv);
  REQUIRE(n_tensors(csv, [](const Tensor& t) { return t.label() == L"C"; }) >
          0);
  REQUIRE(n_non_trs(csv) == 0);

  auto df = density_fit(csv, isr->retrieve_space(L"Κ"), L"g", L"g");
  expand(df);
  flatten(df);
  REQUIRE(n_tensors(df, [](const Tensor& t) { return t.aux_rank() == 1; }) > 0);
  REQUIRE(n_non_trs(df) == 0);

  // the network fold: never more down-first leaves than the input, and
  // idempotent; canonicalization (fold on or off), conjugation and the
  // conjugate-pair fold must all preserve the attribute
  REQUIRE(df->is<Sum>());
  {
    auto nofold = df->clone();
    {
      auto scope =
          sequant::tests::scoped_canonicalize_options(CanonicalizeOptions{});
      canonicalize(nofold);
    }
    REQUIRE(n_non_trs(nofold) == 0);
    auto conj = sequant::conjugate(df->clone());
    REQUIRE(n_non_trs(conj) == 0);
    auto scope = sequant::tests::scoped_canonicalize_options(fold);
    auto folded = fold_conjugate_pairs(
        df->clone(), [](ExprPtr const& e) { return sequant::conjugate(e); });
    REQUIRE(n_non_trs(folded) == 0);
  }
  for (auto const& term : *df) {
    auto once = term->clone();
    {
      auto scope = sequant::tests::scoped_canonicalize_options(fold);
      canonicalize(once);
    }
    REQUIRE(n_non_trs(once) == 0);
    REQUIRE(n_down_first(once) <= n_down_first(term));
    auto twice = once->clone();
    {
      auto scope = sequant::tests::scoped_canonicalize_options(fold);
      canonicalize(twice);
    }
    REQUIRE(twice == once);
  }

  // dch energy term 0 (all-down component) must flip to all-up under the fold
  {
    auto e = deserialize(
        L"1/2 C{a↓_1<i↓_1,i↓_2>;a↑_1}:N-C-N * C{a↓_2<i↓_1,i↓_2>;a↑_2}:N-C-N * "
        L"g{a↑_1;i↓_1;Κ_1}:N-C-S * g{a↑_2;i↓_2;Κ_1}:N-C-S * "
        L"t⁺{i↓_1,i↓_2;a↓_1<i↓_1,i↓_2>,a↓_2<i↓_1,i↓_2>}:A-N-S");
    e = mark_kramers_symmetric(e);
    INFO("before: " << toUtf8(to_latex(e)) << " down-first "
                    << n_down_first(e));
    {
      auto scope = sequant::tests::scoped_canonicalize_options(fold);
      canonicalize(e);
    }
    INFO("after: " << toUtf8(to_latex(e)));
    REQUIRE(n_down_first(e) == 0);
  }
  // dch energy twin pairs that failed to pair (2026-09-02): each pair is
  // the flavor flip of the other (up to dummy relabeling and slot order in
  // the antisymmetric t); under the fold both must land on ONE spelling
  // up to the conjugation marks so the conjugate-pair fold can pair them
  {
    const wchar_t* pairs[][2] = {
        {L"-1 C{a↑_1;a↑_2<i↓_1,i↓_2>}:N-C-N * C{a↑_3;a↓_1<i↓_1,i↓_2>}:N-C-N * "
         L"g{i↓_2;a↑_1;Κ_1}:N-C-S * g{i↓_1;a↑_3;Κ_1}:N-C-S * "
         L"t{a↑_2<i↓_1,i↓_2>,a↓_1<i↓_1,i↓_2>;i↓_1,i↓_2}:A-N-S",
         L"C{a↓_2;a↓_3<i↑_1,i↑_2>}:N-C-N * C{a↓_1;a↑_1<i↑_1,i↑_2>}:N-C-N * "
         L"g{i↑_1;a↓_1;Κ_1}:N-C-S * g{i↑_2;a↓_2;Κ_1}:N-C-S * "
         L"t{a↑_1<i↑_1,i↑_2>,a↓_3<i↑_1,i↑_2>;i↑_1,i↑_2}:A-N-S"},
        {L"1/2 C{a↓_1<i↓_1,i↓_2>;a↑_1}:N-C-N * "
         L"C{a↓_2<i↓_1,i↓_2>;a↑_2}:N-C-N * "
         L"g{a↑_1;i↓_1;Κ_1}:N-C-S * g{a↑_2;i↓_2;Κ_1}:N-C-S * "
         L"t⁺{i↓_1,i↓_2;a↓_1<i↓_1,i↓_2>,a↓_2<i↓_1,i↓_2>}:A-N-S",
         L"1/2 C{a↓_1;a↑_1<i↑_1,i↑_2>}:N-C-N * "
         L"C{a↓_2;a↑_2<i↑_1,i↑_2>}:N-C-N * "
         L"g{i↑_1;a↓_1;Κ_1}:N-C-S * g{i↑_2;a↓_2;Κ_1}:N-C-S * "
         L"t{a↑_1<i↑_1,i↑_2>,a↑_2<i↑_1,i↑_2>;i↑_1,i↑_2}:A-N-S"},
        {L"1/2 C{a↓_2<i↑_1,i↑_2>;a↓_1}:N-C-N * "
         L"C{a↓_4<i↑_1,i↑_2>;a↓_3}:N-C-N * "
         L"g{a↓_1;i↑_1;Κ_1}:N-C-S * g{a↓_3;i↑_2;Κ_1}:N-C-S * "
         L"t⁺{i↑_1,i↑_2;a↓_2<i↑_1,i↑_2>,a↓_4<i↑_1,i↑_2>}:A-N-S",
         L"1/2 C{a↑_1;a↑_2<i↓_1,i↓_2>}:N-C-N * C{a↑_3;a↑_4<i↓_1,i↓_2>}:N-C-N * "
         L"g{i↓_1;a↑_1;Κ_1}:N-C-S * g{i↓_2;a↑_3;Κ_1}:N-C-S * "
         L"t{a↑_2<i↓_1,i↓_2>,a↑_4<i↓_1,i↓_2>;i↓_1,i↓_2}:A-N-S"}};
    int ip = 0;
    for (auto const& pr : pairs) {
      auto A = mark_kramers_symmetric(deserialize(pr[0]));
      auto B = mark_kramers_symmetric(deserialize(pr[1]));
      {
        auto scope = sequant::tests::scoped_canonicalize_options(fold);
        canonicalize(A);
      }
      {
        auto scope = sequant::tests::scoped_canonicalize_options(fold);
        canonicalize(B);
      }
      INFO("pair " << ip++ << "\nA = " << toUtf8(to_latex(A))
                   << "\nB = " << toUtf8(to_latex(B)));
      // strip marks and scalars, compare the networks: the mark is the
      // adjoint state with the bundles exchanged, toggled off by adjoint()
      // on a rigid tensor; a definite hermiticity consumed it into the
      // exchange itself, so those tensors are compared modulo orientation
      // (a label-independent bundle key picks one)
      auto bundle_key = [](auto slots) {
        std::wstring k;
        for (const Index& i : slots)
          k += std::wstring(i.space().base_key()) + L"<" +
               std::to_wstring(i.proto_indices().size()) + L">";
        return k;
      };
      auto bare = [&](ExprPtr e) {
        auto p = std::make_shared<Product>();
        for (auto& f : e->as<Product>()) {
          auto t = f->as<Tensor>();
          if (t.adjointed()) (void)t.adjoint();
          if (t.kconjugated()) (void)t.set_states(false, false);
          if ((t.braket_symmetry() == BraKetSymmetry::Conjugate ||
               t.braket_symmetry() == BraKetSymmetry::AntiConjugate) &&
              bundle_key(t.ket()) < bundle_key(t.bra()))
            (void)t.adjoint();  // consumed: the bundle exchange
          p->append(1, ex<Tensor>(std::move(t)), Product::Flatten::No);
        }
        ExprPtr out(p);
        canonicalize(out);  // relabel: the marked spelling exchanged bundles
        return out;
      };
      REQUIRE(*bare(A) == *bare(B));
    }
  }
}

TEST_CASE("fold_stripped_antisymmetrizer_exchange_driver",
          "[spinor][kramers][fold]") {
  // The two exchange partners of a CSV doubles driver in a block whose
  // external virtuals share a flavour,
  //   g{a_1,a_2;i↑_2,i↓_1} C{a↑_2<..>;a_1} C{a↑_1<..>;a_2}
  // - g{a_1,a_2;i↑_2,i↓_1} C{a↑_1<..>;a_1} C{a↑_2<..>;a_2},
  // are each other's signed swap image under a↑_1 <-> a↑_2: the fold keeps
  // ONE of them with the factor 2. Neither is its own image (g is rigid in
  // its bra pair and column-symmetric only), so neither is dead: dropping
  // one (HSeOH PNS-CCSD, 2026-10-21: the ↑↓ and ↓↑ blocks each lost a
  // driver) is the regression this guards.
  using namespace sequant;
  using namespace sequant::mbpt;
  auto isr = std::make_shared<IndexBasisRegistry>(
      *get_default_context().index_basis_registry());
  auto ctx = get_default_context();
  ctx.set(isr);
  auto _ = set_scoped_default_context(ctx);

  // spelled as the CSV-CCk pipeline hands them to the fold: the tensors are
  // time-reversal symmetric (:...-E-T), which the Kramers fold acts on
  auto const t1 = deserialize(
      L"g{a_1,a_2;i↑_2,i↓_1}:N-H-S-E-T * C{a↑_2<i↑_2,i↓_1>;a_1}:N-N-N-E-T * "
      L"C{a↑_1<i↑_2,i↓_1>;a_2}:N-N-N-E-T");
  auto const t2 = deserialize(
      L"-1 * g{a_1,a_2;i↑_2,i↓_1}:N-H-S-E-T * "
      L"C{a↑_1<i↑_2,i↓_1>;a_1}:N-N-N-E-T * C{a↑_2<i↑_2,i↓_1>;a_2}:N-N-N-E-T");
  REQUIRE(t1);
  REQUIRE(t2);
  auto block = ex<Sum>(ExprPtrList{t1, t2});
  container::svector<std::pair<Index, Index>> groups;
  Index i2(L"i↑_2"), i1(L"i↓_1");
  groups.emplace_back(Index(L"a↑_1", {i2, i1}), Index(L"a↑_2", {i2, i1}));
  // MPQC canonicalizes with the Complete method (the unit tests default to
  // Topological), and its CSV-CCk hands the fold its Kramers options
  auto opts = CanonicalizeOptions::default_options();
  SECTION("default options") {}
  SECTION("Kramers network fold on") {
    opts.fold_kramers = CanonicalizeOptions::FoldKramers::Yes;
  }
  SECTION("Complete method, Kramers network fold on") {
    opts = opts.copy_and_set(CanonicalizationMethod::Complete);
    opts.fold_kramers = CanonicalizeOptions::FoldKramers::Yes;
  }
  auto fold = fold_stripped_antisymmetrizer(block, groups, opts);
  INFO("folded = " << toUtf8(to_latex(fold.expr)));
  CHECK(fold.n_in == 2);
  CHECK(fold.n_dead == 0);
  CHECK(fold.n_merged == 1);
  REQUIRE(fold.n_out == 1);
  // the survivor (a Sum of one Product, or the Product) carries the factor 2
  ExprPtr const survivor =
      fold.expr->is<Sum>() ? fold.expr->as<Sum>().summand(0) : fold.expr;
  REQUIRE(survivor->is<Product>());
  CHECK(survivor->as<Product>().scalar() == Product::scalar_type{2});
}

TEST_CASE("fold_stripped_antisymmetrizer_exchange_driver_csv_composites",
          "[spinor][kramers][fold]") {
  // The same exchange-partner pair as the fold sees it in CSV-CCk: BEFORE the
  // CSV transform, the drivers carry the CSV composites on g itself,
  //   g{a↑_2<..>,a↑_1<..>;i↑_2,i↓_1} - g{a↑_1<..>,a↑_2<..>;i↑_2,i↓_1},
  // each the signed swap image of the other under a↑_1 <-> a↑_2. The fold
  // keeps ONE with the factor 2 (HSeOH PNS-MP1/CCSD 2026-10-21: the fold
  // dropped one, leaving a single driver at weight 1 in the ↑↓ and ↓↑ blocks).
  using namespace sequant;
  using namespace sequant::mbpt;
  auto isr = std::make_shared<IndexBasisRegistry>(
      *get_default_context().index_basis_registry());
  auto ctx = get_default_context();
  ctx.set(isr);
  auto _ = set_scoped_default_context(ctx);

  auto const t1 =
      deserialize(L"g{a↑_2<i↑_2,i↓_1>,a↑_1<i↑_2,i↓_1>;i↑_2,i↓_1}:N-H-S-E-T");
  auto const t2 = deserialize(
      L"-1 * g{a↑_1<i↑_2,i↓_1>,a↑_2<i↑_2,i↓_1>;i↑_2,i↓_1}:N-H-S-E-T");
  REQUIRE(t1);
  REQUIRE(t2);
  auto block = ex<Sum>(ExprPtrList{t1, t2});
  container::svector<std::pair<Index, Index>> groups;
  Index i2(L"i↑_2"), i1(L"i↓_1");
  groups.emplace_back(Index(L"a↑_1", {i2, i1}), Index(L"a↑_2", {i2, i1}));
  // MPQC canonicalizes with the Complete method (the unit tests default to
  // Topological), and its CSV-CCk hands the fold its Kramers options
  auto opts = CanonicalizeOptions::default_options();
  SECTION("default options") {}
  SECTION("Kramers network fold on") {
    opts.fold_kramers = CanonicalizeOptions::FoldKramers::Yes;
  }
  SECTION("Complete method") {
    opts = opts.copy_and_set(CanonicalizationMethod::Complete);
  }
  SECTION("Complete method, Kramers network fold on") {
    opts = opts.copy_and_set(CanonicalizationMethod::Complete);
    opts.fold_kramers = CanonicalizeOptions::FoldKramers::Yes;
  }
  auto fold = fold_stripped_antisymmetrizer(block, groups, opts);
  INFO("folded = " << toUtf8(to_latex(fold.expr)));
  CHECK(fold.n_in == 2);
  // neither term is dead (its own signed image), whether or not the
  // canonicalizer pairs the two (a pair it does not recognize stays, which
  // is exact too); what the consumer's (1-P) sees is the same either way
  CHECK(fold.n_dead == 0);
  CHECK((fold.n_out == 1 || fold.n_out == 2));
  CHECK(fold.n_out + fold.n_merged == 2);
  auto antisymmetrized = [&](ExprPtr const& e) {
    auto const [p, q] = groups[0];
    auto out = std::make_shared<Sum>();
    container::svector<ExprPtr> terms;
    if (e->is<Sum>())
      for (auto const& t : e->as<Sum>().summands()) terms.push_back(t);
    else
      terms.push_back(e);
    for (auto const& t : terms) {
      out->append(t);
      // the signed swap image, through the fold's own relabeling
      container::map<Index, Index> swap{{p, q}, {q, p}};
      auto im = t->clone();
      im->visit(
          [&swap](ExprPtr& x) {
            if (!x->is<Tensor>()) return;
            Tensor tt{x->as<Tensor>()};
            tt.transform_indices(swap);
            x = ex<Tensor>(std::move(tt));
          },
          /* atoms_only = */ true);
      out->append(ex<Constant>(-1) * im);
    }
    return ExprPtr(out);
  };
  auto diff = antisymmetrized(fold.expr) - antisymmetrized(block);
  simplify(diff);
  INFO("(1-P)[folded] - (1-P)[block] = " << toUtf8(to_latex(diff)));
  REQUIRE(diff->is<Constant>());
  CHECK(diff->as<Constant>().is_zero());
}

TEST_CASE("fold_stripped_antisymmetrizer", "[spinor][kramers][fold]") {
  auto lax_braket = sequant::tests::scoped_lax_braket_pairing();
  // Partial-A Kramers blocks keep, for every external group whose Â was
  // stripped (same-flavour pair, antisymmetrized numerically by the consumer),
  // both a term and its signed swap image. Under the numerical ½(1-P) both
  // contribute identically, so the pair folds into one term. The fold must be
  // exact: (1-P)[folded] == (1-P)[original] symbolically.
  using namespace sequant;
  using namespace sequant::mbpt;

  auto isr = std::make_shared<IndexBasisRegistry>(
      *get_default_context().index_basis_registry());
  auto ctx = get_default_context();
  ctx.set(isr);
  // externals stay distinguishable: the fold's canonical keys must be unique
  ctx.set(
      CanonicalizeOptions{.method = CanonicalizationMethod::Complete,
                          .ignore_named_index_labels =
                              CanonicalizeOptions::IgnoreNamedIndexLabel::No});
  auto _ = set_scoped_default_context(ctx);
  auto _m =
      sequant::mbpt::set_scoped_default_mbpt_context(sequant::mbpt::Context(
          {.csv = sequant::mbpt::CSV::Yes,
           .op_registry_ptr = sequant::mbpt::make_legacy_registry()}));

  auto nterms = [](const ExprPtr& e) -> std::size_t {
    if (!e) return 0;
    if (e->is<Sum>()) return e->as<Sum>().size();
    if (e->is<Constant>() && e->as<Constant>().is_zero()) return 0;
    return 1;
  };
  auto has_t1 = [](const ExprPtr& term) {
    bool found = false;
    term->visit(
        [&found](const ExprPtr& e) {
          if (!e->is<Tensor>()) return;
          const auto& t = e->as<Tensor>();
          if (t.label() == L"t" && t.bra_rank() == 1) found = true;
        },
        /* atoms_only = */ true);
    return found;
  };
  // independent reference implementation of a signed external swap: every
  // occurrence of the pair is exchanged, proto bundles included
  auto swap_image = [](const ExprPtr& term, const Index& p,
                       const Index& q) -> ExprPtr {
    container::map<Index, Index> ext{{p, q}, {q, p}};
    container::set<Index> all;
    term->visit(
        [&all](const ExprPtr& e) {
          if (!e->is<Tensor>()) return;
          for (const auto& idx : e->as<Tensor>().const_indices())
            all.insert(idx);
        },
        /* atoms_only = */ true);
    container::map<Index, Index> repl;
    for (const auto& idx : all) {
      if (auto it = ext.find(idx); it != ext.end()) {
        repl.emplace(idx, it->second);
        continue;
      }
      if (!idx.has_proto_indices()) continue;
      auto protos = idx.proto_indices();
      bool changed = false;
      for (auto& pr : protos)
        if (auto it = ext.find(pr); it != ext.end()) {
          pr = it->second;
          changed = true;
        }
      if (changed)
        repl.emplace(idx, idx.with_basis(idx.basis(), std::move(protos)));
    }
    auto out = std::make_shared<Product>();
    if (term->is<Product>()) out->scale(term->as<Product>().scalar());
    container::svector<ExprPtr> factors;
    if (term->is<Product>())
      for (const auto& f : term->as<Product>().factors()) factors.push_back(f);
    else
      factors.push_back(term);
    for (const auto& f : factors) {
      if (f->is<Tensor>()) {
        Tensor t{f->as<Tensor>()};
        t.transform_indices(repl);
        out->append(1, ex<Tensor>(std::move(t)), Product::Flatten::No);
      } else {
        out->append(1, f, Product::Flatten::No);
      }
    }
    return out;
  };
  // (1-P) over every group, applied term by term
  auto antisymmetrize =
      [&](const ExprPtr& e,
          const container::svector<std::pair<Index, Index>>& groups)
      -> ExprPtr {
    container::svector<ExprPtr> terms;
    if (e->is<Sum>())
      for (const auto& t : e->as<Sum>().summands()) terms.push_back(t);
    else
      terms.push_back(e);
    for (const auto& [p, q] : groups) {
      container::svector<ExprPtr> next;
      for (const auto& t : terms) {
        next.push_back(t);
        next.push_back(ex<Constant>(-1) * swap_image(t, p, q));
      }
      terms = std::move(next);
    }
    auto out = std::make_shared<Sum>();
    for (auto& t : terms) out->append(t);
    return out;
  };

  auto R2 = CC{2}.t().at(2);
  {
    auto out = std::make_shared<Sum>();
    for (const auto& s : R2->as<Sum>().summands())
      if (!has_t1(s)) out->append(s);
    R2 = out;
  }
  auto blocks = closed_shell_kramers_CC_trace(
      R2->clone(), /*expand_g=*/true, /*use_T=*/true,
      /*drop_mixed_kramers_fock=*/true, KramersAExpansion::partial);
  REQUIRE(blocks.size() == 5);

  std::size_t total_in = 0, total_out = 0;
  for (std::size_t b = 0; b < blocks.size(); ++b) {
    // same-flavour external groups = the ones whose Â the tracer stripped
    container::svector<Index> occ, vir;
    for (auto const& group : sequant::external_indices(*blocks[b]))
      for (auto const& sidx : group)
        if (sidx.slot_type() != SlotType::Proto) {
          const Index& idx = sidx.index();
          (isr->is_pure_occupied(idx.space()) ? occ : vir).push_back(idx);
        }
    REQUIRE(occ.size() == 2);
    REQUIRE(vir.size() == 2);
    auto spin = [](const Index& i) { return to_spin(i.space().qns()); };
    container::svector<std::pair<Index, Index>> groups;
    if (spin(vir[0]) == spin(vir[1])) groups.emplace_back(vir[0], vir[1]);
    if (spin(occ[0]) == spin(occ[1])) groups.emplace_back(occ[0], occ[1]);

    auto blk = blocks[b]->clone();
    expand(blk);
    const auto n_in = nterms(blk);
    auto fold = fold_stripped_antisymmetrizer(blk, groups);
    const auto n_out = nterms(fold.expr);
    INFO("block " << b << ": " << n_in << " -> " << n_out << " (merged "
                  << fold.n_merged << ", dead " << fold.n_dead << ", groups "
                  << groups.size() << ")");
    CHECK(fold.n_in == n_in);
    CHECK(fold.n_out == n_out);
    if (groups.empty()) {
      CHECK(n_out == n_in);  // nothing to fold in the self-complementary block
    } else {
      // every partial-A block with a stripped group has twins to fold
      CHECK(n_out < n_in);
      // exactness under the consumer's numerical antisymmetrization
      auto diff =
          antisymmetrize(fold.expr, groups) - antisymmetrize(blk, groups);
      simplify(diff);
      CHECK(diff->is<Constant>());
      if (diff->is<Constant>()) CHECK(diff->as<Constant>().is_zero());
    }
    total_in += n_in;
    total_out += n_out;
  }
  // HSeOH PNS-CCD term study (2026-09-07): 493 of the 2201 terms are such
  // twins; the fold must remove at least the ~470 the canonical keys pair
  CHECK(total_in - total_out >= 450);
}

TEST_CASE("kramers_trace_index_free_term", "[spinor][kramers]") {
  using namespace sequant;
  using namespace sequant::mbpt;

  auto ctx = get_default_context();
  ctx.set(CanonicalizeOptions{.method = CanonicalizationMethod::Complete});
  auto _ = set_scoped_default_context(ctx);

  auto count_realparts = [](const ExprPtr& expr) {
    std::size_t n = 0;
    expr->visit(
        [&n](const ExprPtr& current) {
          if (current->is<RealPart>()) ++n;
        },
        /* atoms_only = */ false);
    return n;
  };
  // true if a - b simplifies to zero
  auto same = [](const ExprPtr& a, const ExprPtr& b) {
    auto d = a - b;
    simplify(d);
    return d->is<Constant>() && d->as<Constant>().is_zero();
  };

  // an index-free product has a single Kramers configuration, which is its
  // own time-reversal partner: the trace is the term itself, once, complex
  // part included
  const auto x3 = ex<Constant>(3) * ex<Variable>(L"x");

  SECTION("a bare index-free product") {
    auto r = closed_shell_kramers_trace(x3, {}, /*fold_T=*/true);
    INFO(toUtf8(to_latex(r)));
    REQUIRE(count_realparts(r) == 0);
    REQUIRE(same(r, x3));
  }

  SECTION("an index-free summand of a sum") {
    const auto E =
        ex<Constant>(rational{1, 4}) *
            ex<Tensor>(L"g", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"},
                       Symmetry::Antisymm, Hermiticity::Hermitian,
                       ColumnSymmetry::Symm) *
            ex<Tensor>(L"t", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"},
                       Symmetry::Antisymm, Hermiticity::NonHermitian,
                       ColumnSymmetry::Symm) +
        x3;
    auto r = closed_shell_kramers_trace(E, {}, /*fold_T=*/true);
    INFO(toUtf8(to_latex(r)));
    REQUIRE(r->is<Sum>());
    container::svector<ExprPtr> scalar_terms;
    for (const auto& term : *r)
      if (count_realparts(term) == 0) scalar_terms.push_back(term);
    REQUIRE(scalar_terms.size() == 1);
    REQUIRE(same(scalar_terms.front(), x3));
  }
}

TEST_CASE("kramers_CC_trace_rejects_malformed_residual", "[spinor][kramers]") {
  using namespace sequant;
  using namespace sequant::mbpt;
  using sequant::reserved::antisymm_label;

  auto ctx = get_default_context();
  ctx.set(CanonicalizeOptions{.method = CanonicalizationMethod::Complete});
  auto _ = set_scoped_default_context(ctx);

  SECTION("no antisymmetrizer") {
    auto g = ex<Tensor>(L"g", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"},
                        Symmetry::Antisymm, Hermiticity::Hermitian,
                        ColumnSymmetry::Symm);
    REQUIRE_THROWS_AS(closed_shell_kramers_CC_trace(g), sequant::Exception);
  }

  SECTION("antisymmetrizer with unequal bra and ket ranks") {
    auto A = ex<Tensor>(antisymm_label(), bra{L"a_1", L"a_2"}, ket{L"i_1"},
                        Symmetry::Antisymm);
    auto g = ex<Tensor>(L"g", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"},
                        Symmetry::Antisymm, Hermiticity::Hermitian,
                        ColumnSymmetry::Symm);
    auto t = ex<Tensor>(L"t", bra{L"i_2"}, ket{}, Symmetry::Nonsymm);
    REQUIRE_THROWS_AS(closed_shell_kramers_CC_trace(A * g * t),
                      sequant::Exception);
  }
}

TEST_CASE("kramers_CC_trace_keeps_composite_basis_instance",
          "[spinor][kramers][basis]") {
  using namespace sequant;
  using namespace sequant::mbpt;
  using sequant::reserved::antisymm_label;

  auto ctx = get_default_context();
  ctx.set(CanonicalizeOptions{.method = CanonicalizationMethod::Complete});
  auto _ = set_scoped_default_context(ctx);

  // CSV pp-ladder over composites of a basis instance (a pair-natural basis
  // is one): the trace re-labels each composite's pair proto indices per
  // Kramers configuration and must keep the composite's basis instance
  const Index i1{L"i_1"}, i2{L"i_2"};
  auto csv = [&](const wchar_t* label) {
    return Index(label, {i1, i2}).replace_basis_instance(1);
  };
  const Index a1 = csv(L"a_1"), a2 = csv(L"a_2"), a3 = csv(L"a_3"),
              a4 = csv(L"a_4");

  auto A = ex<Tensor>(antisymm_label(), bra{a1, a2}, ket{i1, i2},
                      Symmetry::Antisymm);
  auto g = ex<Tensor>(L"g", bra{a1, a2}, ket{a3, a4}, Symmetry::Antisymm,
                      Hermiticity::Hermitian, ColumnSymmetry::Symm);
  auto t = ex<Tensor>(L"t", bra{a3, a4}, ket{i1, i2}, Symmetry::Antisymm,
                      Hermiticity::NonHermitian, ColumnSymmetry::Symm);
  auto ppladder = ex<Constant>(rational{1, 2}) * A * g * t;

  container::svector<ExprPtr> blocks;
  REQUIRE_NOTHROW(blocks = closed_shell_kramers_CC_trace(ppladder));
  REQUIRE(blocks.size() == 5);
  std::size_t n_composites = 0, n_without_instance = 0;
  for (const auto& b : blocks)
    b->visit(
        [&](const ExprPtr& node) {
          if (!node->is<Tensor>()) return;
          for (const Index& idx : node->as<Tensor>().const_slots()) {
            if (!idx.has_proto_indices()) continue;
            ++n_composites;
            if (idx.basis().basis_instance() != 1) ++n_without_instance;
          }
        },
        /* atoms_only = */ true);
  REQUIRE(n_composites > 0);
  REQUIRE(n_without_instance == 0);
}

TEST_CASE("kramers_CC_trace_tmp_ordinal_composites", "[spinor][kramers]") {
  using namespace sequant;
  using namespace sequant::mbpt;
  using sequant::reserved::antisymm_label;

  auto ctx = get_default_context();
  ctx.set(CanonicalizeOptions{.method = CanonicalizationMethod::Complete});
  auto _ = set_scoped_default_context(ctx);

  // CSV pp-ladder whose internal (contracted) virtuals are generated
  // composites, as csv_transform and the Kramers flip mint them: their
  // ordinals are in the temporary range
  const Index i1{L"i_1"}, i2{L"i_2"};
  const Index a1 = Index(L"a_1", {i1, i2});
  const Index a2 = Index(L"a_2", {i1, i2});
  const Index a3 =
      Index::make_tmp_index(a1.basis(), Index::index_vector{i1, i2});
  const Index a4 =
      Index::make_tmp_index(a1.basis(), Index::index_vector{i1, i2});
  REQUIRE(*a3.ordinal() >= Index::min_tmp_index());

  auto A = ex<Tensor>(antisymm_label(), bra{a1, a2}, ket{i1, i2},
                      Symmetry::Antisymm);
  auto g = ex<Tensor>(L"g", bra{a1, a2}, ket{a3, a4}, Symmetry::Antisymm,
                      Hermiticity::Hermitian, ColumnSymmetry::Symm);
  auto t = ex<Tensor>(L"t", bra{a3, a4}, ket{i1, i2}, Symmetry::Antisymm,
                      Hermiticity::NonHermitian, ColumnSymmetry::Symm);
  auto ppladder = ex<Constant>(rational{1, 2}) * A * g * t;

  container::svector<ExprPtr> blocks;
  REQUIRE_NOTHROW(blocks = closed_shell_kramers_CC_trace(ppladder));
  REQUIRE(blocks.size() == 5);
}
