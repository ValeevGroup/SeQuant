#include <catch2/catch_test_macros.hpp>

#include "catch2_sequant.hpp"
#include "csv_test_utils.hpp"

#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/hash.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/logger.hpp>
#include <SeQuant/core/op.hpp>
#include <SeQuant/core/rational.hpp>
#include <SeQuant/core/tensor_canonicalizer.hpp>
#include <SeQuant/domain/mbpt/convention.hpp>
#include <SeQuant/domain/mbpt/space_qns.hpp>  // mbpt::Spin
#include <SeQuant/domain/mbpt/spin.hpp>

#include <SeQuant/core/bliss.hpp>
#include <SeQuant/core/eval/eval_expr.hpp>
#include <SeQuant/core/eval/eval_node.hpp>
#include <SeQuant/core/eval/eval_node_compare.hpp>
#include <SeQuant/core/tensor_network.hpp>
#include <SeQuant/core/tensor_network/v3.hpp>
#include <SeQuant/core/utility/expr.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/tensor.hpp>
#include <SeQuant/external/bliss/graph.hh>

#include "data/sf_r2_direct_real_inc.hpp"

#include <memory>
#include <string>
#include <string_view>
#include <type_traits>
#include <vector>

// the `particle_symmetric` symmetry pack (column = Symm) is defined in
// catch2_sequant.hpp and shared across the MBPT test TUs
using namespace sequant::tests;

TEST_CASE("canonicalization", "[algorithms]") {
  using namespace sequant;

  auto ibr = sequant::mbpt::make_legacy_spaces();
  mbpt::add_pao_basis(ibr, mbpt::Spin::any);
  auto ctx = get_default_context();
  ctx.set(ibr);
  auto ctx_resetter = set_scoped_default_context(ctx);

  SECTION("Tensors") {
    {
      auto op = ex<Tensor>(L"g", bra{L"p_1", L"p_2"}, ket{L"p_3", L"p_4"},
                           particle_symmetric);
      canonicalize(op);
      REQUIRE_THAT(op, SimplifiesTo("g{p1,p2;p3,p4}"));
    }
    {
      auto op = ex<Tensor>(L"g", bra{L"p_2", L"p_1"}, ket{L"p_3", L"p_4"},
                           particle_symmetric);
      canonicalize(op);
      REQUIRE_THAT(op, SimplifiesTo("g{p1,p2;p4,p3}"));
    }
    {
      auto op = ex<Tensor>(L"g", bra{L"p_1", L"p_2"}, ket{L"p_4", L"p_3"},
                           particle_symmetric);
      canonicalize(op);
      REQUIRE_THAT(op, SimplifiesTo("g{p1,p2;p4,p3}"));
    }
    {
      auto op = ex<Tensor>(L"g", bra{L"p_2", L"p_1"}, ket{L"p_4", L"p_3"},
                           particle_symmetric);
      canonicalize(op);
      REQUIRE_THAT(op, SimplifiesTo("g{p1,p2;p3,p4}"));
    }
    {
      auto op = ex<Tensor>(L"g", bra{L"p_1", L"p_2"}, ket{L"p_4", L"p_3"},
                           Symmetry::Symm);
      canonicalize(op);
      REQUIRE_THAT(op, SimplifiesTo("g{p1,p2;p3,p4}:S"));
    }
    {
      auto op = ex<Tensor>(L"g", bra{L"p_1", L"p_2"}, ket{L"p_4", L"p_3"},
                           Symmetry::Antisymm);
      canonicalize(op);
      REQUIRE_THAT(op, SimplifiesTo("-g{p1,p2;p3,p4}:A"));
    }

    // aux indices
    {
      auto op = ex<Tensor>(L"B", bra{L"p_1"}, ket{L"p_2"}, aux{L"p_3"},
                           particle_symmetric);
      canonicalize(op);
      REQUIRE_THAT(op, SimplifiesTo("B{p1;p2;p3}"));
    }
    {
      auto op = ex<Tensor>(L"B", bra{L"p_1", L"p_2"}, ket{L"p_4", L"p_3"},
                           aux{L"p_5"}, particle_symmetric);
      canonicalize(op);
      REQUIRE_THAT(op, SimplifiesTo("B{p1,p2;p4,p3;p5}"));
    }
    {
      auto op = ex<Tensor>(L"B", bra{L"p_1", L"p_2"}, ket{L"p_4", L"p_3"},
                           aux{L"p_5"}, Symmetry::Symm);
      canonicalize(op);
      REQUIRE_THAT(op, SimplifiesTo("B{p1,p2;p3,p4;p5}:S"));
    }
    {
      auto op = ex<Tensor>(L"B", bra{L"p_1", L"p_2"}, ket{L"p_4", L"p_3"},
                           aux{L"p_5"}, Symmetry::Antisymm);
      canonicalize(op);
      REQUIRE_THAT(op, SimplifiesTo("-B{p1,p2;p3,p4;p5}:A"));
    }
  }

  SECTION("Products") {
    // P.S. ref outputs produced with complete canonicalization
    auto ctx = get_default_context();
    ctx.set(CanonicalizeOptions{.method = CanonicalizationMethod::Complete});
    auto _ = set_scoped_default_context(ctx);

    {
      // amplitudes are not Hermitian, so declare them
      // BraKetSymmetry::Nonsymm rather than take the default (Hermitian ->
      // Conjugate over a complex field)
      auto input =
          ex<Tensor>(reserved::symm_label(), bra{L"a_1", L"a_2"},
                     ket{L"i_1", L"i_2"}, particle_symmetric) *
          ex<Tensor>(L"f", bra{L"a_5"}, ket{L"i_5"}, particle_symmetric) *
          ex<Tensor>(L"t", bra{L"i_5"}, ket{L"a_1"}, particle_symmetric) *
          ex<Tensor>(L"t", bra{L"i_1", L"i_2"}, ket{L"a_5", L"a_2"},
                     particle_symmetric);
      canonicalize(input);
      REQUIRE_THAT(input, SimplifiesTo("Ŝ{a1,a2;i1,i2} f{a3;i3} t{i3;a2}:N-N-S "
                                       "t{i1,i2;a1,a3}:N-N-S"));
    }
    {
      auto input =
          ex<Tensor>(reserved::symm_label(), bra{L"a_1", L"a_2"},
                     ket{L"i_1", L"i_2"}, particle_symmetric) *
          ex<Tensor>(L"f", bra{L"a_5"}, ket{L"i_5"}, particle_symmetric) *
          ex<Tensor>(L"t", bra{L"i_1"}, ket{L"a_5"}, particle_symmetric) *
          ex<Tensor>(L"t", bra{L"i_5", L"i_2"}, ket{L"a_1", L"a_2"},
                     particle_symmetric);
      canonicalize(input);
      REQUIRE_THAT(input,
                   SimplifiesTo("Ŝ{a_1,a_2;i_1,i_2} f{a_3;i_3} "
                                "t{i_2;a_3}:N-N-S t{i_1,i_3;a_1,a_2}:N-N-S"));
    }
    {  // Azam's example:
      // two spellings of one product, which differ by permutations of the
      // columns of its column-symmetric tensors; they canonicalize alike
      // whether or not named index labels are ignored
      for (auto ignore_named_index_labels : {true, false}) {
        auto scope = scoped_canonicalize_options(
            {.method = CanonicalizationMethod::Topological,
             .ignore_named_index_labels =
                 static_cast<CanonicalizeOptions::IgnoreNamedIndexLabel>(
                     ignore_named_index_labels)});
        auto input1 =
            deserialize(L"1/2 t{a3,a1,a2;i4,i5,i2}:N-C-S g{i4,i5;i3,i1}:N-C-S");
        //      auto input1 = deserialize(L"1/2
        //      t{a1,a2,a3;i5,i2,i4}:N-C-S g{i4,i5;i3,i1}:N-C-S");
        auto input2 =
            deserialize(L"1/2 t{a1,a3,a2;i5,i4,i2}:N-C-S g{i5,i4;i1,i3}:N-C-S");
        canonicalize(input1);
        canonicalize(input2);
        REQUIRE(input1 == input2);
      }
    }

    {  // Product containing Variables
      auto q2 = ex<Variable>(L"q2");
      REQUIRE(q2->adjoint() == 1);
      auto input =
          ex<Tensor>(reserved::symm_label(), bra{L"a_1", L"a_2"},
                     ket{L"i_1", L"i_2"}, particle_symmetric) *
          q2 * ex<Tensor>(L"f", bra{L"a_5"}, ket{L"i_5"}, particle_symmetric) *
          ex<Variable>(L"p") *
          ex<Tensor>(L"t", bra{L"i_1"}, ket{L"a_5"}, particle_symmetric) *
          ex<Variable>(L"q1") *
          ex<Tensor>(L"t", bra{L"i_5", L"i_2"}, ket{L"a_1", L"a_2"},
                     particle_symmetric);
      canonicalize(input);
      REQUIRE_THAT(input,
                   SimplifiesTo("p q1 q2꙳ Ŝ{a_1,a_2;i_1,i_2} f{a_3;i_3} "
                                "t{i_2;a_3}:N-N-S t{i_1,i_3;a_1,a_2}:N-N-S"));
    }
    {  // Product containing adjoint of a Tensor
      auto f2 = ex<Tensor>(L"f", bra{L"a_1", L"a_2"}, ket{L"i_5", L"i_2"},
                           Symmetry::Nonsymm, BraKetSymmetry::Nonsymm,
                           ColumnSymmetry::Symm);
      REQUIRE(f2->adjoint() == 1);
      auto input1 =
          ex<Tensor>(reserved::symm_label(), bra{L"a_1", L"a_2"},
                     ket{L"i_1", L"i_2"}, particle_symmetric) *
          ex<Tensor>(L"f", bra{L"a_5"}, ket{L"i_5"}, particle_symmetric) *
          ex<Tensor>(L"t", bra{L"i_1"}, ket{L"a_5"}, particle_symmetric) * f2;
      canonicalize(input1);
      REQUIRE_THAT(input1,
                   SimplifiesTo("Ŝ{a_1,a_2;i_1,i_2} f{a_3;i_3} "
                                "f⁺{i_1,i_3;a_1,a_2}:N-N-S t{i_2;a_3}:N-N-S"));
      auto input2 =
          ex<Tensor>(reserved::symm_label(), bra{L"a_1", L"a_2"},
                     ket{L"i_1", L"i_2"}, particle_symmetric) *
          ex<Tensor>(L"f", bra{L"a_5"}, ket{L"i_5"}, particle_symmetric) *
          ex<Tensor>(L"t", bra{L"i_1"}, ket{L"a_5"}, particle_symmetric) * f2 *
          ex<Variable>(L"w") * ex<Constant>(rational{1, 2});
      canonicalize(input2);
      REQUIRE_THAT(input2,
                   SimplifiesTo("1/2 w Ŝ{a_1,a_2;i_1,i_2} f{a_3;i_3} "
                                "f⁺{i_1,i_3;a_1,a_2}:N-N-S t{i_2;a_3}:N-N-S"));
    }
    // with aux indices
    {
      auto input =
          ex<Constant>(rational{1, 2}) *
          ex<Tensor>(L"B", bra{L"p_2"}, ket{L"p_4"}, aux{L"p_5"},
                     particle_symmetric) *
          ex<Tensor>(L"B", bra{L"p_1"}, ket{L"p_3"}, aux{L"p_5"},
                     particle_symmetric) *
          ex<Tensor>(L"t", bra{L"p_4"}, ket{L"p_2"}, particle_symmetric) *
          ex<Tensor>(L"t", bra{L"p_3"}, ket{L"p_1"}, particle_symmetric);
      canonicalize(input);
      // because bra and ket are in same space dummy renaming flips the bra and
      // ket even though the tensors are not bra-ket symmetric
      REQUIRE_THAT(
          input, EquivalentTo("1/2 t{p1;p3} t{p2;p4} B{p3;p1;p5} B{p4;p2;p5}"));
    }
    // with bra-ket symmetry
    {
      // B is a real array: declared through the basis field, which makes the
      // explicit Symm exchange derivable
      auto real_basis = scoped_real_basis();
      // TN is invariant wrt flipping one if the tensors
      // N.B. it's not possible purely to canonicalize each tensor since bra and
      // ket slots are equivalent, only the overall TN topology determines
      // whether bra/ket swap should occur for each tensor
      auto input = ex<Constant>(rational{1, 2}) *
                   ex<Tensor>(L"B", bra{L"p_2"}, ket{L"p_1"}, aux{L"p_5"},
                              Symmetry::Nonsymm, BraKetSymmetry::Symm,
                              ColumnSymmetry::Symm) *
                   ex<Tensor>(L"B", bra{L"p_1"}, ket{L"p_2"}, aux{L"p_5"},
                              Symmetry::Nonsymm, BraKetSymmetry::Symm,
                              ColumnSymmetry::Symm);
      REQUIRE_THAT(input, EquivalentTo("1/2 B{p1;p2;p5}:N-S B{p1;p2;p5}:N-S"));
    }
    // SF R2 ±pair extracted from the real-field CCSD doubles. Under
    // make_min_sr_spaces + Real-field + Spinfree + SingleProduct (the srcc
    // SF context), the two terms are swap∘column-equivalent for a Symm braket
    // and must collapse to a single 16· term. Before the bundle-vertex fix at
    // v3.cpp (canonical_bra_ket_bundle_order was being read from the last
    // bra/ket slot's canon_perm value instead of from the bra/ket bundle
    // vertex), bliss's input-order-dependent labeling among same-color
    // column-bundle vertices made these two orientations canonicalize to
    // different symbolic forms and not merge under min_sr.
    {
      auto sr_reg = mbpt::make_min_sr_spaces(mbpt::SpinConvention::None);
      std::vector<std::wstring> keys;
      for (auto const& s : *sr_reg) keys.push_back(s.base_key());
      for (auto const& k : keys)
        if (!k.empty()) sr_reg->field(k, Field::Real);
      // Disable strict bra↔ket-symmetry policy: this expression has a_3 in
      // g.bra and t.bra under one term's orientation (a bra-bra contraction,
      // legitimate for Symm-braket g), which the default-context Conjugate
      // policy would reject.
      auto srcc_resetter = set_scoped_default_context(
          Context({.index_basis_registry_shared_ptr = sr_reg,
                   .vacuum = Vacuum::SingleProduct,
                   .spbasis = SPBasis::Spinfree})
              .set(AssertStrictBraKetSymmetry::No));
      auto input = deserialize(
          L"8 * Ŝ{i_1,i_2;a_1,a_2} * g{i_3,a_1;a_3,i_1}:N-S-S "
          L"* t{a_2,a_3;i_2,i_3}:N-N-S "
          L"+ 8 * Ŝ{i_1,i_2;a_1,a_2} * g{i_1,a_3;a_1,i_3}:N-S-S "
          L"* t{a_2,a_3;i_2,i_3}:N-N-S");
      simplify(input);
      const std::size_t n =
          input ? (input->is<Sum>() ? input->size() : std::size_t{1}) : 0;
      INFO("pair-1 under srcc context → " << n << " terms (1=merged, 2=not)");
      REQUIRE(n == 1);
    }
    // Structural invariant for the same ±pair: build each term as its own
    // TensorNetworkV3 and verify that the canonicalized bliss::Graph objects
    // returned by canonicalize_slots() compare equal via Graph::cmp. This
    // checks the graph encoding (colors + topology) independently of the
    // downstream slot/column/braket reordering applied at v3.cpp:352-411 —
    // if cmp != 0 we'd know the encoding (not the consumer) is at fault.
    {
      auto sr_reg = mbpt::make_min_sr_spaces(mbpt::SpinConvention::None);
      declare_real_basis(*sr_reg);
      Context ctx_min = get_default_context();
      ctx_min.set(sr_reg);
      ctx_min.set(AssertStrictBraKetSymmetry::No);
      auto resetter = set_scoped_default_context(ctx_min);
      auto exA = deserialize(
          L"8 * Ŝ{i_1,i_2;a_1,a_2} * g{i_3,a_1;a_3,i_1}:N-S-S "
          L"* t{a_2,a_3;i_2,i_3}:N-N-S");
      auto exB = deserialize(
          L"8 * Ŝ{i_1,i_2;a_1,a_2} * g{i_1,a_3;a_1,i_3}:N-S-S "
          L"* t{a_2,a_3;i_2,i_3}:N-N-S");
      REQUIRE(exA);
      REQUIRE(exB);
      TensorNetworkV3 tnA(exA);
      TensorNetworkV3 tnB(exB);
      TensorNetworkV3::NamedIndexSet named{Index(L"i_1"), Index(L"i_2"),
                                           Index(L"a_1"), Index(L"a_2")};
      auto mdA = tnA.canonicalize_slots({.named_indices = &named});
      auto mdB = tnB.canonicalize_slots({.named_indices = &named});
      REQUIRE(mdA.graph);
      REQUIRE(mdB.graph);
      const int cmpAB = mdA.graph->cmp(*mdB.graph);
      INFO("canonical bliss graph cmp(A, B) = " << cmpAB << " (0 = equal)");
      REQUIRE(cmpAB == 0);
    }
    // PNO-CCSD duplicate-intermediate regression (real PAO/PNO/Κ spaces).
    // A real DF factor g(μ̃,μ̃,Κ) transformed PAO->PNO on its bra vs its ket leg
    // yields equivalent half-transformed intermediates that must dedup to one,
    // both as leaf coefficients (C{a;μ̃} ≡ C{μ̃;a}) and as g·C products. Before
    // the fix the eval cache compared stored tensors by bra/ket slot order and
    // saw the two orientations as distinct, recomputing the (large)
    // intermediate.
    {
      auto sr_reg = mbpt::make_min_sr_spaces(mbpt::SpinConvention::None);
      mbpt::add_pao_basis(sr_reg, mbpt::Spin::any);  // μ̃ (PAO)
      mbpt::add_df_spaces(sr_reg);                   // Κ  (DF aux)
      std::vector<std::wstring> keys;
      for (auto const& s : *sr_reg) keys.push_back(s.base_key());
      for (auto const& k : keys)
        if (!k.empty()) sr_reg->field(k, Field::Real);
      Context ctx = get_default_context();
      ctx.set(sr_reg);
      ctx.set(AssertStrictBraKetSymmetry::No);
      auto resetter = set_scoped_default_context(ctx);

      auto graph_cmp = [](std::wstring a, std::wstring b) {
        auto exA = deserialize(a), exB = deserialize(b);
        REQUIRE(exA);
        REQUIRE(exB);
        TensorNetworkV3 tnA(exA), tnB(exB);
        auto mdA =
            tnA.canonicalize_slots(TensorNetworkV3::CanonicalizeSlotsOptions{});
        auto mdB =
            tnB.canonicalize_slots(TensorNetworkV3::CanonicalizeSlotsOptions{});
        REQUIRE(mdA.graph);
        REQUIRE(mdB.graph);
        return mdA.graph->cmp(*mdB.graph);
      };
      auto nodes_equal = [](std::wstring a, std::wstring b) {
        auto exA = deserialize(a), exB = deserialize(b);
        REQUIRE(exA);
        REQUIRE(exB);
        // binarize(ExprPtr) is deprecated (builds a positional head); here we
        // only need the eval node to compare, so suppress as other eval tests
        // do
        SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
        auto na = binarize(exA);
        auto nb = binarize(exB);
        SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
        TreeNodeEqualityComparator<std::remove_cvref_t<decltype(na)>> eq;
        // sanity: the eval-node hashes fold (the comparator must be consistent)
        CHECK(na->hash_value() == nb->hash_value());
        return eq(na, nb);
      };

      // the proto-indexed leaf coefficient folds under bra<->ket swap ...
      CHECK(graph_cmp(L"C{a_1<i_1,i_2>;μ̃_1}:N-S-S",
                      L"C{μ̃_1;a_1<i_1,i_2>}:N-S-S") == 0);
      // ... and so does the g·C product network ...
      CHECK(graph_cmp(L"g{μ̃_1;μ̃_2;Κ_1}:N-S-S * C{a_1<i_1,i_2>;μ̃_1}:N-S-S",
                      L"g{μ̃_1;μ̃_2;Κ_1}:N-S-S * C{μ̃_2;a_1<i_1,i_2>}:N-S-S") ==
            0);

      // ... and, crucially, the bra- vs ket-transform g·C eval nodes compare
      // EQUAL (so the cache deduplicates them): both when the surviving PNO
      // external is the same (a_1) and when it differs but shares the space and
      // pair domain (a_1 vs a_4 — residual target vs internal dummy in CCSD).
      CHECK(nodes_equal(L"g{μ̃_1;μ̃_2;Κ_1}:N-S-S * C{a_1<i_1,i_2>;μ̃_1}:N-S-S",
                        L"g{μ̃_1;μ̃_2;Κ_1}:N-S-S * C{μ̃_2;a_1<i_1,i_2>}:N-S-S"));
      CHECK(nodes_equal(L"g{μ̃_1;μ̃_2;Κ_1}:N-S-S * C{a_1<i_1,i_2>;μ̃_1}:N-S-S",
                        L"g{μ̃_1;μ̃_2;Κ_1}:N-S-S * C{μ̃_2;a_4<i_1,i_2>}:N-S-S"));
    }
    // Top-level regression: the 113-term SF R2 direct-path (real field)
    // residual extracted byte-for-byte from `srcc 2 t std sf real`. The
    // spin-traced reference collapses to 110 terms; before the fix the direct
    // path produced 113 and refused to merge the 3 ±pairs that exercised the
    // bra↔ket-swap canonicalization under bliss's ambiguous labeling of
    // same-color bundle vertices.
    {
      auto sr_reg = mbpt::make_min_sr_spaces(mbpt::SpinConvention::None);
      std::vector<std::wstring> keys;
      for (auto const& s : *sr_reg) keys.push_back(s.base_key());
      for (auto const& k : keys)
        if (!k.empty()) sr_reg->field(k, Field::Real);
      auto srcc_resetter = set_scoped_default_context(
          Context({.index_basis_registry_shared_ptr = sr_reg,
                   .vacuum = Vacuum::SingleProduct,
                   .spbasis = SPBasis::Spinfree})
              .set(AssertStrictBraKetSymmetry::No));
      auto input = deserialize(tests::data::sf_r2_direct_real());
      REQUIRE(input);
      const std::size_t n_before =
          input->is<Sum>() ? input->size() : std::size_t{1};
      REQUIRE(n_before == 113);
      simplify(input);
      const std::size_t n_after =
          input ? (input->is<Sum>() ? input->size() : std::size_t{1}) : 0;
      INFO("after simplify: " << n_after
                              << " terms (expected 110 if merge works)");
      REQUIRE(n_after == 110);
    }
  }

  SECTION("Sum of Variables") {
    {
      auto input =
          ex<Variable>(L"q1") + ex<Variable>(L"q1") + ex<Variable>(L"q2");
      simplify(input);
      canonicalize(input);
      REQUIRE_THAT(input, EquivalentTo("q2 + 2 q1"));
    }

    {
      auto input =
          ex<Variable>(L"q1") * ex<Variable>(L"q1") + ex<Variable>(L"q2");
      simplify(input);
      canonicalize(input);
      REQUIRE_THAT(input, EquivalentTo("q2 + q1 * q1"));
    }
  }

  SECTION("Powers in Products") {
    const auto f = deserialize(L"f{p_1;p_2}:A-C-S * ã{p_2;p_1}");
    const auto t1 = deserialize(L"t{a_1;i_1}:A-C-S * ã{i_1;a_1}");
    const auto pw = ex<Power>(ex<Variable>(L"x"), rational{1, 2});

    auto expr1 = f * t1 * pw;
    simplify(expr1);
    REQUIRE_THAT(expr1, EquivalentTo(L"x^(1/2) * ã{p_2;p_1} * ã{i_1;a_1} * "
                                     L"t{a_1;i_1}:A-C-S * f{p_1;p_2}:A-C-S"));

    auto expr2 = ex<Constant>(rational{1, 2}) * f * t1 * pw;
    simplify(expr2);
    REQUIRE_THAT(expr2, EquivalentTo(L"1/2 x^(1/2) * ã{p_2;p_1} * ã{i_1;a_1} * "
                                     L"t{a_1;i_1}:A-C-S * f{p_1;p_2}:A-C-S"));

    auto expr3 = f * t1 * ex<Power>(2, 3);
    simplify(expr3);
    REQUIRE_THAT(expr3, EquivalentTo(L"8 * ã{p_2;p_1} * ã{i_1;a_1} * "
                                     L"t{a_1;i_1}:A-C-S * f{p_1;p_2}:A-C-S"));
  }

  SECTION("Sum of Powers") {
    const auto vx = ex<Variable>(L"x");

    // x^{1/2} + x^{1/2} = 2 * x^{1/2}
    auto pw1 = ex<Power>(vx, rational{1, 2});
    auto pw2 = ex<Power>(vx, rational{1, 2});
    auto sum_expr = pw1 + pw2;
    simplify(sum_expr);
    REQUIRE(sum_expr->is<Product>());
    REQUIRE(sum_expr->as<Product>().scalar() == 2);

    // 2 x^{1/2} + 3 x^{1/2} = 5 x^{1/2}
    auto s1 = ex<Constant>(2) * ex<Power>(vx, rational{1, 2});
    auto s2 = ex<Constant>(3) * ex<Power>(vx, rational{1, 2});
    auto sum2 = s1 + s2;
    simplify(sum2);
    REQUIRE(sum2->is<Product>());
    REQUIRE(sum2->as<Product>().scalar() == 5);
  }

  SECTION("Sum of Products") {
    // P.S. ref outputs produced with complete canonicalization
    auto ctx = get_default_context();
    ctx.set(CanonicalizeOptions{.method = CanonicalizationMethod::Complete});
    auto _ = set_scoped_default_context(ctx);

    {
      // CASE 1: Non-symmetric tensors
      auto input =
          ex<Constant>(rational{1, 2}) *
              ex<Tensor>(L"g", bra{L"p_1", L"p_2"}, ket{L"p_3", L"p_4"},
                         particle_symmetric) *
              ex<Tensor>(L"t", bra{L"p_3"}, ket{L"p_1"}, particle_symmetric) *
              ex<Tensor>(L"t", bra{L"p_4"}, ket{L"p_2"}, particle_symmetric) +
          ex<Constant>(rational{1, 2}) *
              ex<Tensor>(L"g", bra{L"p_2", L"p_1"}, ket{L"p_4", L"p_3"},
                         particle_symmetric) *
              ex<Tensor>(L"t", bra{L"p_3"}, ket{L"p_1"}, particle_symmetric) *
              ex<Tensor>(L"t", bra{L"p_4"}, ket{L"p_2"}, particle_symmetric);
      simplify(input);
      canonicalize(input);
      REQUIRE_THAT(input,
                   EquivalentTo("g{p_1,p_2;p_3,p_4} t{p_3;p_1} t{p_4;p_2}"));
    }

    // CASE 2: Symmetric tensors
    {
      auto input =
          ex<Constant>(rational{1, 2}) *
              ex<Tensor>(L"g", bra{L"p_1", L"p_2"}, ket{L"p_3", L"p_4"},
                         Symmetry::Symm) *
              ex<Tensor>(L"t", bra{L"p_3"}, ket{L"p_1"}, particle_symmetric) *
              ex<Tensor>(L"t", bra{L"p_4"}, ket{L"p_2"}, particle_symmetric) +
          ex<Constant>(rational{1, 2}) *
              ex<Tensor>(L"g", bra{L"p_2", L"p_1"}, ket{L"p_4", L"p_3"},
                         Symmetry::Symm) *
              ex<Tensor>(L"t", bra{L"p_3"}, ket{L"p_1"}, particle_symmetric) *
              ex<Tensor>(L"t", bra{L"p_4"}, ket{L"p_2"}, particle_symmetric);
      canonicalize(input);
      REQUIRE_THAT(input, EquivalentTo("g{p2,p3;p1,p4}:S t{p1;p2} t{p4;p3}"));
    }

    // Case 3: Anti-symmetric tensors
    {
      auto input =
          ex<Constant>(rational{1, 2}) *
              ex<Tensor>(L"g", bra{L"p_1", L"p_2"}, ket{L"p_3", L"p_4"},
                         Symmetry::Antisymm) *
              ex<Tensor>(L"t", bra{L"p_3"}, ket{L"p_1"}, particle_symmetric) *
              ex<Tensor>(L"t", bra{L"p_4"}, ket{L"p_2"}, particle_symmetric) +
          ex<Constant>(rational{1, 2}) *
              ex<Tensor>(L"g", bra{L"p_2", L"p_1"}, ket{L"p_4", L"p_3"},
                         Symmetry::Antisymm) *
              ex<Tensor>(L"t", bra{L"p_3"}, ket{L"p_1"}, particle_symmetric) *
              ex<Tensor>(L"t", bra{L"p_4"}, ket{L"p_2"}, particle_symmetric);
      canonicalize(input);
      REQUIRE_THAT(input, EquivalentTo("g{p2,p3;p1,p4}:A t{p1;p2} t{p4;p3}"));
    }

    // Case 4: permuted indices
    {
      auto input =
          ex<Constant>(rational{4, 3}) *
              ex<Tensor>(L"g", bra{L"i_3", L"i_4"}, ket{L"a_3", L"i_1"},
                         Symmetry::Antisymm) *
              ex<Tensor>(L"t", bra{L"a_2"}, ket{L"i_3"}, particle_symmetric) *
              ex<Tensor>(L"t", bra{L"a_1", L"a_3"}, ket{L"i_4", L"i_2"},
                         Symmetry::Antisymm) -
          ex<Constant>(rational{1, 3}) *
              ex<Tensor>(L"g", bra{L"i_3", L"i_4"}, ket{L"i_1", L"a_3"},
                         Symmetry::Antisymm) *
              ex<Tensor>(L"t", bra{L"a_2"}, ket{L"i_4"}, particle_symmetric) *
              ex<Tensor>(L"t", bra{L"a_1", L"a_3"}, ket{L"i_3", L"i_2"},
                         Symmetry::Antisymm);
      canonicalize(input);
      // the summands merge into one term, which canonicalization returns
      REQUIRE(input->is<Product>());
      REQUIRE_THAT(input,
                   EquivalentTo("g{i3,i4;i1,a3}:A t{a2;i3} t{a1,a3;i2,i4}:A"));
    }

    // Case 4: permuted indices from CCSD R2 biorthogonal configuration
    {
      auto input =
          ex<Constant>(rational{4, 3}) *
              ex<Tensor>(L"g", bra{L"i_3", L"i_4"}, ket{L"a_3", L"i_1"},
                         particle_symmetric) *
              ex<Tensor>(L"t", bra{L"a_2"}, ket{L"i_3"}, particle_symmetric) *
              ex<Tensor>(L"t", bra{L"a_1", L"a_3"}, ket{L"i_4", L"i_2"},
                         particle_symmetric) -
          ex<Constant>(rational{1, 3}) *
              ex<Tensor>(L"g", bra{L"i_3", L"i_4"}, ket{L"i_1", L"a_3"},
                         particle_symmetric) *
              ex<Tensor>(L"t", bra{L"a_2"}, ket{L"i_4"}, particle_symmetric) *
              ex<Tensor>(L"t", bra{L"a_1", L"a_3"}, ket{L"i_3", L"i_2"},
                         particle_symmetric);

      canonicalize(input);
      // the summands merge into one term, which canonicalization returns
      REQUIRE(input->is<Product>());
      REQUIRE_THAT(input,
                   EquivalentTo("g{i3,i4;i1,a3} t{a2;i4} t{a1,a3;i3,i2}"));
    }

    {  // Case 5: CCSDT R3: S3 * F * T3

      {  // Terms 1 and 6 from spin-traced result
        auto input =
            ex<Constant>(-4) *
                ex<Tensor>(reserved::symm_label(), bra{L"i_1", L"i_2", L"i_3"},
                           ket{L"a_1", L"a_2", L"a_3"}, particle_symmetric) *
                ex<Tensor>(L"f", bra{L"i_4"}, ket{L"i_1"}, particle_symmetric) *
                ex<Tensor>(L"t", bra{L"a_1", L"a_2", L"a_3"},
                           ket{L"i_3", L"i_2", L"i_4"}, particle_symmetric) +
            ex<Constant>(-4) *
                ex<Tensor>(reserved::symm_label(), bra{L"i_1", L"i_2", L"i_3"},
                           ket{L"a_1", L"a_2", L"a_3"}, particle_symmetric) *
                ex<Tensor>(L"f", bra{L"i_4"}, ket{L"i_1"}, particle_symmetric) *
                ex<Tensor>(L"t", bra{L"a_1", L"a_2", L"a_3"},
                           ket{L"i_2", L"i_4", L"i_3"}, particle_symmetric);
        canonicalize(input);
        REQUIRE_THAT(
            input,
            EquivalentTo(
                "-8 Ŝ{i1,i2,i3;a1,a2,a3} f{i4;i3} t{a1,a2,a3;i1,i4,i2}"));
      }

      {
        auto term1 =
            ex<Constant>(-4) *
            ex<Tensor>(reserved::symm_label(), bra{L"i_1", L"i_2", L"i_3"},
                       ket{L"a_1", L"a_2", L"a_3"}, particle_symmetric) *
            ex<Tensor>(L"f", bra{L"i_4"}, ket{L"i_1"}, particle_symmetric) *
            ex<Tensor>(L"t", bra{L"a_1", L"a_2", L"a_3"},
                       ket{L"i_3", L"i_2", L"i_4"}, particle_symmetric);
        auto term2 =
            ex<Constant>(-4) *
            ex<Tensor>(reserved::symm_label(), bra{L"i_1", L"i_2", L"i_3"},
                       ket{L"a_1", L"a_2", L"a_3"}, particle_symmetric) *
            ex<Tensor>(L"f", bra{L"i_4"}, ket{L"i_1"}, particle_symmetric) *
            ex<Tensor>(L"t", bra{L"a_1", L"a_2", L"a_3"},
                       ket{L"i_2", L"i_4", L"i_3"}, particle_symmetric);
        canonicalize(term1);
        canonicalize(term2);
        REQUIRE_THAT(term1,
                     EquivalentTo("-4 Ŝ{i_1,i_2,i_3;a_1,a_2,a_3} f{i_4;i_3} "
                                  "t{a_1,a_2,a_3;i_1,i_4,i_2}"));
        REQUIRE_THAT(term2,
                     EquivalentTo("-4 Ŝ{i_1,i_2,i_3;a_1,a_2,a_3} f{i_4;i_3} "
                                  "t{a_1,a_2,a_3;i_1,i_4,i_2}"));
        auto sum_of_terms = term1 + term2;
        simplify(sum_of_terms);
        REQUIRE_THAT(
            sum_of_terms,
            EquivalentTo(
                "-8 Ŝ{i1,i2,i3;a1,a2,a3} f{i4;i3} t{a1,a2,a3;i1,i4,i2}"));
      }

      {  // Terms 2 and 4 from spin-traced result
        auto input =
            ex<Constant>(2) *
                ex<Tensor>(reserved::symm_label(), bra{L"i_1", L"i_2", L"i_3"},
                           ket{L"a_1", L"a_2", L"a_3"}, particle_symmetric) *
                ex<Tensor>(L"f", bra{L"i_4"}, ket{L"i_1"}, particle_symmetric) *
                ex<Tensor>(L"t", bra{L"a_1", L"a_2", L"a_3"},
                           ket{L"i_3", L"i_4", L"i_2"}, particle_symmetric) +
            ex<Constant>(2) *
                ex<Tensor>(reserved::symm_label(), bra{L"i_1", L"i_2", L"i_3"},
                           ket{L"a_1", L"a_2", L"a_3"}, particle_symmetric) *
                ex<Tensor>(L"f", bra{L"i_4"}, ket{L"i_1"}, particle_symmetric) *
                ex<Tensor>(L"t", bra{L"a_1", L"a_2", L"a_3"},
                           ket{L"i_2", L"i_3", L"i_4"}, particle_symmetric);
        canonicalize(input);
        REQUIRE_THAT(
            input, EquivalentTo(
                       "4 Ŝ{i1,i2,i3;a1,a2,a3} f{i4;i3} t{a1,a2,a3;i4,i1,i2}"));
      }
    }

    // Case 6: Case 4 w/ aux indices
    {
      auto input =
          ex<Constant>(rational{4, 3}) *
              ex<Tensor>(L"B", bra{L"i_3"}, ket{L"a_3"}, aux{L"p_5"},
                         particle_symmetric) *
              ex<Tensor>(L"B", bra{L"i_4"}, ket{L"i_1"}, aux{L"p_5"},
                         particle_symmetric) *
              ex<Tensor>(L"t", bra{L"a_2"}, ket{L"i_3"}, particle_symmetric) *
              ex<Tensor>(L"t", bra{L"a_1", L"a_3"}, ket{L"i_4", L"i_2"},
                         particle_symmetric) -
          ex<Constant>(rational{1, 3}) *
              ex<Tensor>(L"B", bra{L"i_3"}, ket{L"i_1"}, aux{L"p_5"},
                         particle_symmetric) *
              ex<Tensor>(L"B", bra{L"i_4"}, ket{L"a_3"}, aux{L"p_5"},
                         particle_symmetric) *
              ex<Tensor>(L"t", bra{L"a_2"}, ket{L"i_4"}, particle_symmetric) *
              ex<Tensor>(L"t", bra{L"a_1", L"a_3"}, ket{L"i_3", L"i_2"},
                         particle_symmetric);

      canonicalize(input);
      simplify(input);
      REQUIRE_THAT(
          input,
          EquivalentTo("t{a2;i4} t{a1,a3;i3,i2} B{i3;i1;p5} B{i4;a3;p5}"));
    }
  }
}

TEST_CASE("braket_symmetric_half_tensor_canonicalization", "[algorithms]") {
  using namespace sequant;

  // X is a real array: the `S` braket letter is derivable only over a real
  // basis
  auto real_basis = scoped_real_basis();

  auto canon_hash = [](std::wstring spec) {
    auto e = deserialize(spec);
    ExprPtrList tl{e};
    TensorNetwork tn(tl);
    return tn.canonicalize_slots(get_default_context().cardinal_tensor_labels())
        .hash_value();
  };

  // A braket-symmetric tensor is invariant under bra<->ket exchange, so a
  // half-tensor with the orbital in bra must canonicalize identically to the
  // form with the orbital in ket (regression: the vertex painter's tensor
  // "shade" hashed bra_rank/ket_rank in fixed order, distinguishing them).
  CHECK(canon_hash(L"X{a1;;i1}:N-S-N") == canon_hash(L"X{;a1;i1}:N-S-N"));
  // Without braket symmetry the two forms must remain distinct.
  CHECK(canon_hash(L"X{a1;;i1}:N-N-N") != canon_hash(L"X{;a1;i1}:N-N-N"));
}

TEST_CASE("context_tensor_canonicalizers", "[algorithms]") {
  using namespace sequant;

  auto Q = [](std::initializer_list<std::wstring_view> b,
              std::initializer_list<std::wstring_view> k) {
    return ex<Tensor>(L"Q", bra(b), ket(k), Symmetry::Antisymm);
  };

  SECTION("tensor-default-canonicalizer") {
    {
      auto scoped = set_scoped_default_context(
          Context(get_default_context())
              .set_tensor_canonicalizer(
                  L"", std::make_shared<NullTensorCanonicalizer>()));
      auto q = Q({L"i_2", L"i_1"}, {L"a_1", L"a_2"});
      CHECK(q->as<Tensor>().canonicalize() == nullptr);
      CHECK(*q == *Q({L"i_2", L"i_1"}, {L"a_1", L"a_2"}));
    }
    auto q = Q({L"i_2", L"i_1"}, {L"a_1", L"a_2"});
    const auto bp = q->as<Tensor>().canonicalize();
    REQUIRE(bp);
    CHECK(bp->as<Constant>().value<int>() == -1);
    CHECK(*q == *Q({L"i_1", L"i_2"}, {L"a_1", L"a_2"}));
  }

  SECTION("TN canonicalization uses the context's label canonicalizer") {
    auto canonicalized = [&Q] {
      TensorNetwork tn(ExprPtrList{Q({L"i_2", L"i_1"}, {L"a_1", L"a_2"})});
      const auto byproduct =
          tn.canonicalize(get_default_context().cardinal_tensor_labels(),
                          {.method = CanonicalizationMethod::Complete});
      const int phase = byproduct ? byproduct->as<Constant>().value<int>() : 1;
      return std::make_pair(std::dynamic_pointer_cast<Expr>(tn.tensors().at(0)),
                            phase);
    };
    {
      // a canonicalizer registered for label Q, which leaves Q as is and
      // counts its uses
      struct CountingCanonicalizer : NullTensorCanonicalizer {
        std::shared_ptr<int> calls = std::make_shared<int>(0);
        ExprPtr apply(AbstractTensor&) const override {
          ++*calls;
          return {};
        }
      };
      const auto counting = std::make_shared<CountingCanonicalizer>();
      auto scoped = set_scoped_default_context(
          Context(get_default_context())
              .set_tensor_canonicalizer(L"Q", counting));
      const auto [tensor, phase] = canonicalized();
      CHECK(*counting->calls > 0);
      // the graph-based pass alone places the named indices in label order
      CHECK(*tensor == *Q({L"i_1", L"i_2"}, {L"a_1", L"a_2"}));
      CHECK(phase == -1);
    }
    const auto [tensor, phase] = canonicalized();
    CHECK(*tensor == *Q({L"i_1", L"i_2"}, {L"a_1", L"a_2"}));
    CHECK(phase == -1);
  }

  SECTION("DefaultTensorCanonicalizer uses the context's index comparer") {
    const auto default_cmp = TensorCanonicalizer::default_index_comparer();
    {
      auto scoped = set_scoped_default_context(
          Context(get_default_context())
              .set_index_comparer(
                  [default_cmp](const Index& idx1, const Index& idx2) {
                    return default_cmp(idx2, idx1);
                  }));
      auto q = Q({L"i_1", L"i_2"}, {L"a_1", L"a_2"});
      q->as<Tensor>().canonicalize();
      CHECK(*q == *Q({L"i_2", L"i_1"}, {L"a_2", L"a_1"}));
    }
    auto q = Q({L"i_1", L"i_2"}, {L"a_1", L"a_2"});
    CHECK(q->as<Tensor>().canonicalize() == nullptr);
    CHECK(*q == *Q({L"i_1", L"i_2"}, {L"a_1", L"a_2"}));
  }

  SECTION("product-cardinal-labels") {
    auto canonical_labels = [] {
      auto product = ex<Tensor>(L"Z", bra{L"i_1"}, ket{L"a_1"}) *
                     ex<Tensor>(L"Y", bra{L"a_1"}, ket{L"i_1"});
      auto scope = scoped_canonicalize_options(
          CanonicalizeOptions::default_options().copy_and_set(
              CanonicalizationMethod::Complete));
      canonicalize(product);
      REQUIRE(product->is<Product>());
      std::vector<std::wstring> labels;
      for (const auto& factor : product->as<Product>().factors())
        labels.emplace_back(factor->as<Tensor>().label());
      return labels;
    };
    const std::vector<std::wstring> y_first{L"Y", L"Z"};
    const std::vector<std::wstring> z_first{L"Z", L"Y"};
    CHECK(canonical_labels() == y_first);
    {
      auto scoped = set_scoped_default_context(
          Context(get_default_context()).set_cardinal_tensor_labels({L"Z"}));
      CHECK(canonical_labels() == z_first);
    }
    CHECK(canonical_labels() == y_first);
  }
}

TEST_CASE("canonicalization_zero_by_symmetry", "[algorithms][canonicalize]") {
  using namespace sequant;

  auto ibr = sequant::mbpt::make_legacy_spaces();
  auto ctx = get_default_context();
  ctx.set(ibr);
  auto ctx_resetter = set_scoped_default_context(ctx);

  auto is_zero = [](const ExprPtr& expr) {
    return expr->is<Constant>() && expr->as<Constant>().is_zero();
  };

  // a1<->a2 is an automorphism; it permutes the (symmetric) bra of t and
  // the (antisymmetric) creators of the operator, so the term equals minus
  // itself
  SECTION("symmetric tensor contracted with fermionic operator") {
    auto make = [](Symmetry symm) {
      return ex<Tensor>(L"t", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"}, symm) *
             ex<FNOperator>(cre({L"a_1", L"a_2"}), ann({L"i_1", L"i_2"}));
    };
    auto zero = make(Symmetry::Symm);
    canonicalize(zero);
    REQUIRE(zero->is_zero());
    // a zero product keeps no factors, so zeros of different inputs agree
    REQUIRE(zero->as<Product>().factors().empty());
    {
      ExprPtr other_zero =
          ex<Tensor>(L"t", bra{L"a_2", L"a_1"}, ket{L"i_2", L"i_1"},
                     Symmetry::Symm) *
          ex<FNOperator>(cre({L"a_2", L"a_1"}), ann({L"i_1", L"i_2"}));
      canonicalize(other_zero);
      REQUIRE(*other_zero == *zero);
      REQUIRE(other_zero->hash_value() == zero->hash_value());
    }
    simplify(zero);
    REQUIRE(is_zero(zero));

    auto nonzero = make(Symmetry::Antisymm);
    simplify(nonzero);
    REQUIRE(!nonzero->is_zero());
  }

  SECTION("symmetric tensor contracted with antisymmetric tensor") {
    // dummy indices only
    {
      auto expr = ex<Tensor>(L"g", bra{L"p_1", L"p_2"}, ket{L"p_3", L"p_4"},
                             Symmetry::Antisymm) *
                  ex<Tensor>(L"h", bra{L"p_3", L"p_4"}, ket{L"p_1", L"p_2"},
                             Symmetry::Symm);
      simplify(expr);
      REQUIRE(is_zero(expr));
    }
    // named indices are not permuted, the contracted pair is
    {
      auto make = [] {
        return ex<Tensor>(L"g", bra{L"p_1", L"p_2"}, ket{L"p_3", L"p_4"},
                          Symmetry::Antisymm) *
               ex<Tensor>(L"w", bra{L"p_5", L"p_6"}, ket{L"p_1", L"p_2"},
                          Symmetry::Symm);
      };
      auto expr = make();
      simplify(expr);
      REQUIRE(is_zero(expr));

      // in a sum named index labels are meaningful
      auto sum = make() + ex<Tensor>(L"f", bra{L"p_3", L"p_4"},
                                     ket{L"p_5", L"p_6"}, Symmetry::Antisymm);
      simplify(sum);
      REQUIRE_THAT(sum, EquivalentTo("f{p3,p4;p5,p6}:A"));
    }
  }

  SECTION("nonzero terms are unchanged") {
    // swapping identical antisymmetric tensors (with their slots) is even
    {
      auto expr = ex<Tensor>(L"t", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"},
                             Symmetry::Antisymm) *
                  ex<Tensor>(L"t", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"},
                             Symmetry::Antisymm);
      simplify(expr);
      REQUIRE(!expr->is_zero());
      REQUIRE_THAT(expr, EquivalentTo("t{a1,a2;i1,i2}:A t{i1,i2;a1,a2}:A"));
    }
    // CCD quadratic term: nontrivial automorphisms, all of them even
    {
      auto expr = ex<Tensor>(L"g", bra{L"i_3", L"i_4"}, ket{L"a_3", L"a_4"},
                             Symmetry::Antisymm) *
                  ex<Tensor>(L"t", bra{L"a_3", L"a_4"}, ket{L"i_1", L"i_2"},
                             Symmetry::Antisymm) *
                  ex<Tensor>(L"t", bra{L"a_1", L"a_2"}, ket{L"i_3", L"i_4"},
                             Symmetry::Antisymm);
      simplify(expr);
      REQUIRE(!expr->is_zero());
      REQUIRE_THAT(expr, EquivalentTo("g{i3,i4;a3,a4}:A t{a3,a4;i1,i2}:A "
                                      "t{a1,a2;i3,i4}:A"));
    }
    // a lone antisymmetric tensor: swapping its named indices is not a
    // symmetry of the term
    {
      auto expr = ex<Tensor>(L"g", bra{L"p_1", L"p_2"}, ket{L"p_3", L"p_4"},
                             Symmetry::Antisymm);
      simplify(expr);
      REQUIRE(!expr->is_zero());
      REQUIRE_THAT(expr, EquivalentTo("g{p1,p2;p3,p4}:A"));
    }
    // automorphisms permuting antisymmetric bundles of unequal or odd size
    // in pairs are even
    for (std::wstring spec :
         {L"t{a1,a2;i1}:A u{;a1,a2}:A", L"X{a1,a2,a3;i1}:A Y{;a1,a2,a3}:A"}) {
      auto expr = deserialize(spec);
      simplify(expr);
      REQUIRE(!expr->is_zero());
      REQUIRE_THAT(expr, EquivalentTo(spec));
    }
    {
      auto sum = deserialize(L"t{a1,a2;i1}:A u{;a1,a2}:A + w{;i1}:A");
      simplify(sum);
      REQUIRE(sum->is<Sum>());
      REQUIRE(sum->size() == 2);
    }
  }

  // a bra<->ket symmetric tensor's bra bundle can map onto its ket bundle:
  // p1<->p3, p2<->p4 maps g onto itself (+1) and is odd on u
  SECTION("automorphism exchanging the bra and ket of a tensor") {
    // a pinned bra/ket exchange symmetry is derivable over a real basis only
    auto real_basis = scoped_real_basis();
    auto make = [](Symmetry w_symm) {
      return ex<Tensor>(L"g", bra{L"p_1", L"p_2"}, ket{L"p_3", L"p_4"}, aux{},
                        Symmetry::Antisymm, BraKetSymmetry::Symm) *
             ex<Tensor>(L"u", bra{L"p_1", L"p_3"}, ket{}, Symmetry::Antisymm) *
             ex<Tensor>(L"w", bra{L"p_2", L"p_4"}, ket{}, w_symm);
    };
    auto zero = make(Symmetry::Symm);
    simplify(zero);
    REQUIRE(is_zero(zero));

    // w antisymmetric too: the exchange is even
    auto nonzero = make(Symmetry::Antisymm);
    simplify(nonzero);
    REQUIRE(!nonzero->is_zero());
  }

  // only topological canonicalization looks for automorphisms
  SECTION("rapid canonicalization does not detect a zero") {
    auto expr = ex<Tensor>(L"t", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"},
                           Symmetry::Symm) *
                ex<FNOperator>(cre({L"a_1", L"a_2"}), ann({L"i_1", L"i_2"}));
    expr->canonicalize(CanonicalizeOptions::default_options().copy_and_set(
        CanonicalizationMethod::Rapid));
    REQUIRE(!expr->is_zero());
    canonicalize(expr);
    REQUIRE(expr->is_zero());
  }

  // odd-size bundles: antisymmetric in a1,a2,a3 against symmetric
  SECTION("odd-size antisymmetric bundle contracted with symmetric one") {
    auto expr = deserialize(L"X{a1,a2,a3;i1}:A Y{;a1,a2,a3}:S");
    simplify(expr);
    REQUIRE(is_zero(expr));
  }
}

TEST_CASE("canonicalize_named_index_automorphisms", "[algorithms]") {
  using namespace sequant;

  // Topological canonicalization with named index labels ignored: automorphisms
  // of the network that permute named indices leave their placement to the
  // labels, so that every spelling of an expression canonicalizes alike and
  // canonicalizing again changes nothing (#666)
  const CanonicalizeOptions opts{
      .method = CanonicalizationMethod::Topological,
      .ignore_named_index_labels =
          CanonicalizeOptions::IgnoreNamedIndexLabel::Yes};
  auto scope = scoped_canonicalize_options(opts);
  // pairs of spellings of one expression
  for (const auto& [x, y] :
       std::initializer_list<std::pair<std::wstring_view, std::wstring_view>>{
           // identical tensors
           {L"X{i_1;a_1} * X{i_2;a_2}", L"X{i_2;a_2} * X{i_1;a_1}"},
           {L"X{i_1;a_1} * X{i_2;a_2} * Y{i_3;a_3}",
            L"Y{i_3;a_3} * X{i_2;a_2} * X{i_1;a_1}"},
           // antisymmetric slots, dummies renamed
           {L"g{i_1,i_2;a_3,a_4}:A * t{a_3,a_4;i_3,i_4}:A",
            L"t{a_5,a_6;i_3,i_4}:A * g{i_1,i_2;a_5,a_6}:A"},
           {L"f{i_1;a_3} * t{a_3,a_1;i_2,i_3}:A",
            L"-1 f{i_1;a_5} * t{a_1,a_5;i_2,i_3}:A"},
           // columns of a column-symmetric tensor
           {L"X{i_3,i_5;a_1,a_2}:N-N-S", L"X{i_5,i_3;a_2,a_1}:N-N-S"},
           {L"X{i_3,i_5,i_6;a_1,a_2,a_4}:A-N-S",
            L"X{i_6,i_3,i_5;a_4,a_1,a_2}:A-N-S"}}) {
    auto canonicalized = [](std::wstring_view input) {
      ExprPtr e = deserialize(input);
      // a lone tensor is canonicalized as a network only within a Product
      if (!e->is<Product>()) e = ex<Product>(ExprPtrList{e});
      canonicalize(e);
      return e;
    };
    const auto cx = canonicalized(x);
    CAPTURE(x, y, serialize(cx));
    REQUIRE(cx == canonicalized(y));
    auto again = cx->clone();
    canonicalize(again);
    REQUIRE(again == cx);
  }
}

TEST_CASE("canonicalize_options_equality", "[algorithms]") {
  using namespace sequant;
  const CanonicalizeOptions opts{.method = CanonicalizationMethod::Complete};
  REQUIRE(opts == CanonicalizeOptions{opts});
  // every member takes part, not only the method
  REQUIRE(!(opts == opts.copy_and_set(CanonicalizationMethod::Rapid)));
  REQUIRE(!(opts == opts.copy_and_set(container::set<Index>{Index{L"i_1"}})));
  REQUIRE(!(opts ==
            opts.copy_and_set(CanonicalizeOptions::IgnoreNamedIndexLabel::No)));
  REQUIRE(!(opts ==
            opts.copy_and_set(CanonicalizeOptions::FoldConjugatePairs::Yes)));
  REQUIRE(opts.copy_and_set(container::set<Index>{Index{L"i_1"}}) ==
          opts.copy_and_set(container::set<Index>{Index{L"i_1"}}));
}

// the hooks of a lone tensor with a repeated index (a tensor network) default
// to the context's options; with no index named every index is a dummy, so
// the once-occurring a_5 is relabeled, which the deduced named indices (a_5
// among them) would not do
TEST_CASE("canonicalize_hook_defaults", "[algorithms]") {
  using namespace sequant;
  auto make_tensor = [] {
    return ex<Tensor>(L"t", bra{L"i_3"}, ket{L"i_3", L"a_5"});
  };
  const auto all_dummy = CanonicalizeOptions::default_options().copy_and_set(
      container::set<Index>{});

  SECTION("Tensor::canonicalize") {
    auto expected = make_tensor();
    expected->as<Tensor>().canonicalize(all_dummy);
    auto deduced = make_tensor();
    deduced->as<Tensor>().canonicalize(CanonicalizeOptions::default_options());
    REQUIRE(*expected != *deduced);

    auto scope = scoped_canonicalize_options(all_dummy);
    auto t = make_tensor();
    t->as<Tensor>().canonicalize();
    REQUIRE(*t == *expected);
  }

  SECTION("Expr::rapid_canonicalize forwards its options") {
    auto expected = make_tensor();
    expected->canonicalize(
        all_dummy.copy_and_set(CanonicalizationMethod::Rapid));
    auto deduced = make_tensor();
    deduced->canonicalize(CanonicalizeOptions::default_options().copy_and_set(
        CanonicalizationMethod::Rapid));
    REQUIRE(*expected != *deduced);

    auto t = make_tensor();
    t->rapid_canonicalize(all_dummy);
    REQUIRE(*t == *expected);
  }
}

// a named index that the network does not contain (e.g. one named for a
// whole sum, or by the context for a whole computation) does not affect
// the canonicalization of the network; the lexicographic pass relabels the
// anonymous indices in the order of the tensors they connect
TEST_CASE("canonicalize_named_index_absent", "[algorithms]") {
  using namespace sequant;
  const auto input = L"t{p_1;m_2} u{m_2;p_3} v{p_4;m_1} w{m_1;p_5}";
  const auto named = container::set<Index>{Index{L"p_1"}, Index{L"p_3"},
                                           Index{L"p_4"}, Index{L"p_5"}};
  auto canonicalized = [&](container::set<Index> named_indices) {
    auto scope = scoped_canonicalize_options(
        {.method = CanonicalizationMethod::Lexicographic,
         .named_indices = std::move(named_indices)});
    auto e = deserialize(input);
    canonicalize(e);
    return e;
  };
  const auto expected =
      deserialize(L"t{p_1;m_1} u{m_1;p_3} v{p_4;m_2} w{m_2;p_5}");
  REQUIRE(canonicalized(named) == expected);
  auto with_absent = named;
  with_absent.emplace(L"p_2");
  REQUIRE(canonicalized(with_absent) == expected);
}

// a label names one index of a term: indices of one label that differ by
// their protoindices would become one index where the protoindices are
// replaced by one index
TEST_CASE("one_index_per_label", "[algorithms]") {
  using namespace sequant;
  const Index i1{L"i_1"}, i2{L"i_2"}, i5{L"i_5"};
  const auto uocc = Index{L"a_1"}.space();
  const Index a1(uocc, 1), a1_i1(uocc, 1, {i1}), a1_i5(uocc, 1, {i5}),
      a2_i5(uocc, 2, {i5});

  REQUIRE_NOTHROW(enforce_one_index_per_label(
      container::svector<Index>{a1_i1, a1_i1, a2_i5, i1, i5}));
  REQUIRE_NOTHROW(
      enforce_one_index_per_label(container::svector<Index>{a1, a1, i1}));
  // an unnamed basis instance is not part of the label, and the rule is
  // about protoindices only
  REQUIRE_NOTHROW(enforce_one_index_per_label(
      container::svector<Index>{a1, a1.replace_basis_instance(2)}));

  // a dummy that keeps its label while its protoindex is relabeled is not
  // taken for another dummy: a_2<i_5> stays a_2 where i_5 becomes i_2
  const auto x =
      deserialize(L"f{a_2<i_5>;a_2<i_5>} g{a_1<i_1>;a_1<i_1>} t{i_5;i_1}");
  const auto y =
      deserialize(L"f{a_1<i_1>;a_1<i_1>} g{a_2<i_5>;a_2<i_5>} t{i_1;i_5}");
  for (const auto method :
       {CanonicalizationMethod::Topological, CanonicalizationMethod::Complete,
        CanonicalizationMethod::Lexicographic}) {
    auto scope = scoped_canonicalize_options(
        {.method = method, .named_indices = container::set<Index>{}});
    auto cx = x->clone();
    canonicalize(cx);
    auto cy = y->clone();
    canonicalize(cy);
    CAPTURE(to_wstring(method), serialize(cx));
    REQUIRE(cx == cy);
    container::set<Index> slots;
    for (const auto& factor : cx->as<Product>()) {
      const auto& t = factor->as<Tensor>();
      slots.insert(t.const_indices().begin(), t.const_indices().end());
    }
    REQUIRE(slots == container::set<Index>{i1, i2, Index(uocc, 1, {i1}),
                                           Index(uocc, 2, {i2})});
  }

  // SEQUANT_ENFORCE aborts if asserts do
  if (assert_behavior() == AssertBehavior::Abort) return;
  using sequant::tests::csv::message_contains;
  REQUIRE_THROWS_MATCHES(
      enforce_one_index_per_label(container::svector<Index>{a1_i1, i1, a1_i5}),
      Exception,
      message_contains("a_1<i_1>") && message_contains("a_1<i_5>") &&
          message_contains("have one label and different protoindices"));
  // also an index without protoindices and one with
  REQUIRE_THROWS_AS(
      enforce_one_index_per_label(container::svector<Index>{a1, a1_i1}),
      Exception);
  // the label of an index without an ordinal
  REQUIRE_THROWS_AS(enforce_one_index_per_label(container::svector<Index>{
                        Index(uocc, {i1}), Index(uocc, {i5})}),
                    Exception);
  // an unnamed basis instance is not part of the label
  REQUIRE_THROWS_AS(enforce_one_index_per_label(container::svector<Index>{
                        a1_i1, a1_i5.replace_basis_instance(2)}),
                    Exception);
  // the indices of a tensor network are checked
  for (const auto method :
       {CanonicalizationMethod::Topological, CanonicalizationMethod::Complete,
        CanonicalizationMethod::Lexicographic}) {
    auto scope = scoped_canonicalize_options(
        {.method = method, .named_indices = container::set<Index>{}});
    auto e =
        deserialize(L"f{a_1<i_5>;a_1<i_5>} g{a_1<i_1>;a_1<i_1>} t{i_5;i_1}");
    REQUIRE_THROWS_MATCHES(
        canonicalize(e), Exception,
        message_contains("a_1<i_1>") && message_contains("a_1<i_5>") &&
            message_contains("have one label and different protoindices"));
    e = deserialize(L"C{a_1;a_1<i_1>} t{a_1<i_1>;i_1}");
    REQUIRE_THROWS_AS(canonicalize(e), Exception);
  }
}

// a named index is not summed over; it depends on its protoindices, so a set
// of named indices is valid only if it names them too
TEST_CASE("named_indices_name_protoindices", "[algorithms]") {
  using namespace sequant;
  const Index i5{L"i_5"};
  const Index a1(Index{L"a_1"}.space(), 1, {i5});
  const container::set<Index> valid{a1, i5}, invalid{a1};
  REQUIRE_NOTHROW(enforce_protoindices_named(valid));
  REQUIRE_NOTHROW(enforce_protoindices_named(container::set<Index>{i5}));
  {
    auto scope = scoped_canonicalize_options({.named_indices = valid});
    auto e = deserialize(L"f{a_1<i_5>;i_5} g{i_7;i_7}");
    canonicalize(e);
    REQUIRE(e == deserialize(L"f{a_1<i_5>;i_5} g{i_1;i_1}"));
  }
  // the indices of a result are external together with their protoindices
  REQUIRE_NOTHROW(extract_bases_orthonormal_for_covariance(deserialize<
                                                           ResultExpr>(
      L"R{a_1<i_1>;a_2<i_1>} = f{a_1<i_1>;a_3<i_1>} t{a_3<i_1>;a_2<i_1>}")));
  if (assert_behavior() != AssertBehavior::Abort) {
    using sequant::tests::csv::message_contains;
    REQUIRE_THROWS_MATCHES(
        enforce_protoindices_named(invalid), Exception,
        message_contains("a_1<i_5>") && message_contains("which is not named"));
    // the takers of a set of named (external) indices reject such a set
    const CanonicalizeOptions opts{.named_indices = invalid};
    REQUIRE_THROWS_AS(scoped_canonicalize_options(opts), Exception);
    REQUIRE_THROWS_AS(Context({.canonicalization_options = opts}), Exception);
    const auto e = deserialize(L"f{a_1<i_5>;i_5} g{i_7;i_7}");
    REQUIRE_THROWS_AS(e->clone()->canonicalize(opts), Exception);
    const TensorNetworkV3::NamedIndexSet invalid_named(invalid.begin(),
                                                       invalid.end());
    REQUIRE_THROWS_AS(
        TensorNetworkV3(*e).canonicalize_slots({}, &invalid_named), Exception);
    REQUIRE_THROWS_AS(
        TensorNetworkV3(*e).create_graph({.named_indices = &invalid_named}),
        Exception);
    REQUIRE_THROWS_AS(DefaultTensorCanonicalizer(invalid), Exception);
    REQUIRE_THROWS_AS(extract_bases_orthonormal_for_covariance(e, invalid),
                      Exception);
  }
}

// an index that occurs only as a protoindex is a dummy unless it is named; a
// dummy one is relabeled like any other dummy, and no dummy takes the label
// of a named one
TEST_CASE("canonicalize_pure_protoindices", "[algorithms]") {
  using namespace sequant;
  const auto methods = {CanonicalizationMethod::Topological,
                        CanonicalizationMethod::Complete,
                        CanonicalizationMethod::Lexicographic};
  auto canonicalized = [](const ExprPtr& input, CanonicalizationMethod method,
                          const container::set<Index>& named) {
    auto scope =
        scoped_canonicalize_options({.method = method, .named_indices = named});
    auto e = input->clone();
    canonicalize(e);
    auto again = e->clone();
    canonicalize(again);
    REQUIRE(again == e);
    return e;
  };
  auto slot_indices = [](const ExprPtr& e) {
    container::set<Index> result;
    for (const auto& factor : e->as<Product>()) {
      const auto& t = factor->as<Tensor>();
      result.insert(t.const_indices().begin(), t.const_indices().end());
    }
    return result;
  };
  const Index i1{L"i_1"}, i2{L"i_2"}, i3{L"i_3"}, i5{L"i_5"}, i7{L"i_7"};
  const auto uocc = Index{L"a_1"}.space();

  SECTION("protoindex of a summed index") {
    // i_1 is a protoindex of the named a_1<i_1> and a_2<i_1>; the summed
    // a_3<i_2> has the only occurrences of i_2 (i_9 in the second form)
    const auto x =
        deserialize(L"f{a_1<i_1>;a_3<i_2>} t{a_3<i_2>;i_7} g{i_7;a_2<i_1>}");
    const auto y =
        deserialize(L"f{a_1<i_1>;a_5<i_9>} t{a_5<i_9>;i_4} g{i_4;a_2<i_1>}");
    const Index a1(uocc, 1, {i1}), a2(uocc, 2, {i1});
    for (const auto method : methods) {
      {
        const container::set<Index> named{a1, a2, i1};
        const auto cx = canonicalized(x, method, named);
        CAPTURE(to_wstring(method), serialize(cx));
        REQUIRE(cx == canonicalized(y, method, named));
        // the summed index does not take the label of a named one
        REQUIRE(slot_indices(cx) ==
                container::set<Index>{a1, a2, i2, Index(uocc, 3, {i3})});
      }
      // a named i_2 is not
      const container::set<Index> named{a1, a2, i1, i2};
      const auto cx = canonicalized(x, method, named);
      CAPTURE(to_wstring(method), serialize(cx));
      REQUIRE(cx != canonicalized(y, method, named));
      REQUIRE(slot_indices(cx) ==
              container::set<Index>{a1, a2, i3, Index(uocc, 3, {i2})});
    }
  }

  SECTION("summed protoindex only") {
    const auto x = deserialize(L"f{a_1<i_1>;a_2<i_1>} g{a_2<i_1>;a_1<i_1>}");
    const auto y = deserialize(L"f{a_3<i_5>;a_4<i_5>} g{a_4<i_5>;a_3<i_5>}");
    for (const auto method : methods) {
      const auto cx = canonicalized(x, method, {});
      CAPTURE(to_wstring(method), serialize(cx));
      REQUIRE(cx == canonicalized(y, method, {}));
      REQUIRE(slot_indices(cx) == container::set<Index>{Index(uocc, 1, {i1}),
                                                        Index(uocc, 2, {i1})});
      // so the two are one term of a sum
      {
        auto scope = scoped_canonicalize_options(
            {.method = method, .named_indices = container::set<Index>{}});
        ExprPtr sum = x->clone() + y->clone();
        simplify(sum);
        REQUIRE(sum == ex<Constant>(2) * cx);
      }
      const auto cy = canonicalized(y, method, {i5});
      REQUIRE(slot_indices(cy) == container::set<Index>{Index(uocc, 1, {i5}),
                                                        Index(uocc, 2, {i5})});
    }
  }

  SECTION("several protoindices") {
    // the two protoindices are told apart by g only
    const auto x =
        deserialize(L"f{a_1<i_2,i_9>;a_1<i_2,i_9>} g{a_2<i_9>;a_2<i_9>}");
    const auto y =
        deserialize(L"f{a_1<i_2,i_9>;a_1<i_2,i_9>} g{a_2<i_2>;a_2<i_2>}");
    for (const auto method : {CanonicalizationMethod::Topological,
                              CanonicalizationMethod::Complete}) {
      const auto cx = canonicalized(x, method, {});
      CAPTURE(to_wstring(method), serialize(cx));
      REQUIRE(cx == canonicalized(y, method, {}));
    }
  }

  SECTION("several summed protoindices") {
    const auto x = deserialize(L"f{a_2<i_5>;a_2<i_5>} g{a_1<i_1>;a_1<i_1>}");
    const auto y = deserialize(L"f{a_1<i_1>;a_1<i_1>} g{a_2<i_5>;a_2<i_5>}");
    const auto z = deserialize(L"f{a_3<i_2>;a_3<i_2>} g{a_4<i_3>;a_4<i_3>}");
    for (const auto method : methods) {
      const auto cx = canonicalized(x, method, {});
      CAPTURE(to_wstring(method), serialize(cx));
      REQUIRE(slot_indices(cx) == container::set<Index>{Index(uocc, 1, {i1}),
                                                        Index(uocc, 2, {i2})});
      REQUIRE(cx == canonicalized(y, method, {}));
      REQUIRE(cx == canonicalized(z, method, {}));
    }
  }

  SECTION("protoindices of named indices") {
    for (const auto method : methods) {
      // also of one that is not an index of the network
      const auto absent =
          canonicalized(deserialize(L"f{a_3<i_9>;a_3<i_9>} g{i_7;i_7}"), method,
                        {Index(uocc, 1, {i1}), i1});
      CAPTURE(to_wstring(method), serialize(absent));
      REQUIRE(slot_indices(absent) ==
              container::set<Index>{Index(uocc, 2, {i3}), i2});
    }
  }

  SECTION("basis instances") {
    // a dummy does not take the label of a named protoindex, also if the two
    // differ by basis instance
    for (const auto& [proto, dummy] :
         {std::pair{i1.replace_basis_instance(1), i7},
          std::pair{i1, i7.replace_basis_instance(1)}}) {
      const Index a1(uocc, 1, {proto}), a2(uocc, 2, {proto});
      const ExprPtr x = ex<Tensor>(L"f", bra{a1}, ket{dummy}) *
                        ex<Tensor>(L"g", bra{dummy}, ket{a2});
      for (const auto method : methods) {
        const auto cx = canonicalized(x, method, {a1, a2, proto});
        CAPTURE(to_wstring(method), serialize(cx));
        const auto slots = slot_indices(cx);
        REQUIRE(slots.size() == 3);
        REQUIRE(slots.contains(a1));
        REQUIRE(slots.contains(a2));
        for (const auto& idx : slots) REQUIRE(idx.label() != i1.label());
      }
    }
  }
}

TEST_CASE("current_contexts_version", "[algorithms]") {
  using namespace sequant;
  const auto version = current_contexts_version();

  // any change to the canonicalization configuration of the context in
  // effect for any Statistics changes the version, for as long as it is in
  // effect
  auto changed_by = [&](auto&& modify, Statistics s = Statistics::Arbitrary) {
    Context ctx(get_default_context(s));
    modify(ctx);
    auto resetter = set_scoped_default_context({{s, ctx}});
    return current_contexts_version() != version;
  };
  CHECK(
      changed_by([](Context& ctx) { ctx.set_cardinal_tensor_labels({L"Z"}); }));
  CHECK(changed_by([](Context& ctx) {
    ctx.set_tensor_canonicalizer(L"version_test",
                                 std::make_shared<NullTensorCanonicalizer>());
  }));
  CHECK(changed_by([](Context& ctx) {
    ctx.set_index_comparer(TensorCanonicalizer::default_index_comparer());
  }));
  for (auto s : {Statistics::FermiDirac, Statistics::BoseEinstein,
                 Statistics::Arbitrary}) {
    CHECK(changed_by(
        [](Context& ctx) {
          ctx.set_cardinal_tensor_labels(container::vector<std::wstring>{L"Z"});
        },
        s));
  }
  // settings that canonicalization does not read do not change it
  CHECK(!changed_by([](Context& ctx) {
    ctx.set(ctx.vacuum() == Vacuum::Physical ? Vacuum::SingleProduct
                                             : Vacuum::Physical);
  }));
  // the scoped contexts have ended
  CHECK(current_contexts_version() == version);

  // an unmodified copy of a context keeps the version
  CHECK(!changed_by([](Context&) {}));

  // a change of the default context changes it until the default is restored
  const auto bose_einstein = get_default_context(Statistics::BoseEinstein);
  // a copy given its own registry, which is a configuration of its own
  auto changed = bose_einstein;
  changed.set(IndexBasisRegistry(*bose_einstein.index_basis_registry()));
  set_default_context(changed, Statistics::BoseEinstein);
  CHECK(current_contexts_version() != version);
  set_default_context(bose_einstein, Statistics::BoseEinstein);
  CHECK(current_contexts_version() == version);
}

TEST_CASE("canonicalize_canonical", "[algorithms]") {
  using namespace sequant;

  // only Complete canonicalization marks its result
  auto complete_ctx = get_default_context();
  complete_ctx.set(
      CanonicalizeOptions{.method = CanonicalizationMethod::Complete});
  auto complete_resetter = set_scoped_default_context(complete_ctx);

  auto make_product = [] {
    return ex<Constant>(rational{1, 2}) *
           ex<Tensor>(L"g", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"},
                      Symmetry::Antisymm) *
           ex<Tensor>(L"t", bra{L"a_1", L"a_2"}, ket{L"i_2", L"i_1"},
                      Symmetry::Antisymm);
  };
  auto make_sum = [&] {
    return make_product() +
           ex<Tensor>(L"f", bra{L"i_1"}, ket{L"a_1"}) *
               ex<Tensor>(L"t", bra{L"a_1"}, ket{L"i_1"}) +
           ex<Constant>(3);
  };
  const auto opts = CanonicalizeOptions::default_options();

  SECTION("canonicalize marks its result") {
    for (auto e : {make_product(), make_sum()}) {
      canonicalize(e);
      REQUIRE(e->is_canonical());
      REQUIRE(e->is_canonical(opts));
    }
    // also when the byproduct is absorbed into a new Product
    auto t = ex<Tensor>(L"g", bra{L"i_2", L"i_1"}, ket{L"a_1", L"a_2"},
                        Symmetry::Antisymm);
    canonicalize(t);
    REQUIRE(t.is<Product>());
    REQUIRE(t->is_canonical());
    REQUIRE(t->as<Product>().factor(0)->is_canonical());
  }

  SECTION("rapid canonicalization does not mark") {
    auto e = make_sum();
    {
      auto scope = scoped_canonicalize_options(
          opts.copy_and_set(CanonicalizationMethod::Rapid));
      canonicalize(e);
      REQUIRE(!e->is_canonical());
    }
    e->rapid_canonicalize();
    REQUIRE(!e->is_canonical());
    // and invalidates the mark
    canonicalize(e);
    REQUIRE(e->is_canonical());
    e->rapid_canonicalize();
    REQUIRE(!e->is_canonical());
  }

  SECTION("mutation invalidates, canonicalize marks again") {
    auto e = make_product();
    canonicalize(e);
    REQUIRE(e->is_canonical());
    e->as<Product>().append(1, ex<Tensor>(L"f", bra{L"i_3"}, ket{L"i_4"}));
    REQUIRE(!e->is_canonical());
    canonicalize(e);
    REQUIRE(e->is_canonical());
    e->as<Product>().scale(2);
    REQUIRE(!e->is_canonical());
    canonicalize(e);
    REQUIRE(e->is_canonical());
    // in-place mutation of a factor leaves the memoized hash of the Product
    // stale, but must neither throw nor leave the mark valid
    e->hash_value();
    auto& t = e->as<Product>().factor(1)->as<Tensor>();
    t.transform_indices(
        container::map<Index, Index>{{Index{L"i_1"}, Index{L"i_5"}}});
    REQUIRE(!e->is_canonical());
    canonicalize(e);
    REQUIRE(e->is_canonical());
  }

  SECTION("in-place mutation of a summand's factor invalidates") {
    auto e = make_sum();
    canonicalize(e);
    e->hash_value();
    // the first summand that is a Product, wherever canonical order puts it
    auto product = ranges::find_if(e->as<Sum>().summands(), [](const auto& s) {
      return s->template is<Product>();
    });
    REQUIRE(product != ranges::end(e->as<Sum>().summands()));
    auto& t = (*product)->as<Product>().factor(0)->as<Tensor>();
    t.transform_indices(
        container::map<Index, Index>{{Index{L"i_1"}, Index{L"i_5"}}});
    REQUIRE(!e->is_canonical());
    REQUIRE_NOTHROW(canonicalize(e));
    REQUIRE(e->is_canonical());
  }

  SECTION("canonicalizing a canonical expression is a no-op") {
    for (auto e : {make_product(), make_sum()}) {
      REQUIRE(count_product_canonicalizations([&] { canonicalize(e); }) > 0);
      const auto* ptr = e.get();
      const auto latex = to_latex(e);
      const auto hash = e->hash_value();
      REQUIRE(count_product_canonicalizations([&] { canonicalize(e); }) == 0);
      REQUIRE(count_product_canonicalizations([&] { e->canonicalize(); }) == 0);
      REQUIRE(e.get() == ptr);
      REQUIRE(to_latex(e) == latex);
      REQUIRE(e->hash_value() == hash);
    }
    // simplify() canonicalizes, so a simplified expression is not
    // canonicalized again
    auto e = make_sum();
    simplify(e);
    REQUIRE(e->is_canonical());
    REQUIRE(count_product_canonicalizations([&] { simplify(e); }) == 0);
  }

  SECTION("Topological canonicalization alone does not mark") {
    auto topological_ctx = get_default_context();
    topological_ctx.set(
        CanonicalizeOptions{.method = CanonicalizationMethod::Topological});
    auto topological_resetter = set_scoped_default_context(topological_ctx);
    // a lone tensor and the same tensor scaled are spelled differently by
    // Topological canonicalization alone, so a summand it leaves behind must
    // still merge with a fresh copy
    ExprPtr z = deserialize(L"X{i_1;a_1} - X{i_6,i_3,i_5;a_1,a_2,a_4}:A-C-S");
    simplify(z);
    REQUIRE(!z->is_canonical());
    ExprPtr d = z - deserialize(serialize(z));
    REQUIRE(simplify(d) == ex<Constant>(0));
  }

  SECTION("canonicalizing a Sum leaves its canonical summands alone") {
    auto e = make_sum();
    canonicalize(e);
    const auto extra = ex<Tensor>(L"h", bra{L"i_1"}, ket{L"a_1"}) *
                       ex<Tensor>(L"t", bra{L"a_1"}, ket{L"i_1"});
    e->as<Sum>().append(extra);
    REQUIRE(!e->is_canonical());
    // only the new summand is canonicalized, in the rapid and in the full pass
    REQUIRE(count_product_canonicalizations([&] { canonicalize(e); }) == 2);
    REQUIRE(e->is_canonical());
    // the result is that of canonicalizing from scratch
    auto reference = make_sum() + extra->clone();
    canonicalize(reference);
    REQUIRE(to_latex(e) == to_latex(reference));
  }

  SECTION("a change of global state invalidates") {
    auto e = make_sum();
    canonicalize(e);
    REQUIRE(e->is_canonical());
    {
      auto ctx = get_default_context();
      auto labels = ctx.cardinal_tensor_labels();
      labels.push_back(L"canonical_test");
      ctx.set_cardinal_tensor_labels(std::move(labels));
      auto _ = set_scoped_default_context(ctx);
      REQUIRE(!e->is_canonical());
      REQUIRE(count_product_canonicalizations([&] { canonicalize(e); }) > 0);
      REQUIRE(e->is_canonical());
    }
    REQUIRE(!e->is_canonical());
    canonicalize(e);
    REQUIRE(e->is_canonical());

    {
      auto _ = set_scoped_default_context(
          Context(get_default_context())
              .set_tensor_canonicalizer(
                  L"canonical_test",
                  std::make_shared<DefaultTensorCanonicalizer>()));
      REQUIRE(!e->is_canonical());
      canonicalize(e);
      REQUIRE(e->is_canonical());
    }
    REQUIRE(!e->is_canonical());

    // a setting canonicalization does not read does not invalidate
    canonicalize(e);
    {
      auto ctx = get_default_context();
      ctx.set(ctx.vacuum() == Vacuum::Physical ? Vacuum::SingleProduct
                                               : Vacuum::Physical);
      auto _ = set_scoped_default_context(ctx);
      REQUIRE(e->is_canonical());
    }
  }

  SECTION("different options invalidate") {
    auto e = make_sum();
    canonicalize(e);
    const auto other_opts =
        opts.copy_and_set(container::set<Index>{Index{L"i_1"}});
    REQUIRE(!e->is_canonical(other_opts));
    {
      auto scope = scoped_canonicalize_options(other_opts);
      REQUIRE(!e->is_canonical());
      REQUIRE(count_product_canonicalizations([&] { canonicalize(e); }) > 0);
      REQUIRE(e->is_canonical());
    }
    REQUIRE(!e->is_canonical());
  }

  SECTION("a clone of a canonical expression is canonical") {
    for (auto e : {make_product(), make_sum()}) {
      canonicalize(e);
      auto c = e->clone();
      REQUIRE(c->is_canonical());
      REQUIRE(count_product_canonicalizations([&] { canonicalize(c); }) == 0);
      REQUIRE(c == e);
    }
  }
}

TEST_CASE("canonicalize_tensor_with_repeated_index", "[algorithms]") {
  using namespace sequant;

  for (const auto method : {CanonicalizationMethod::Topological,
                            CanonicalizationMethod::Complete}) {
    auto ctx = get_default_context();
    ctx.set(CanonicalizeOptions{.method = method});
    auto resetter = set_scoped_default_context(ctx);

    // two spellings of one tensor network, differing in dummy names
    auto require_equal = [](const ExprPtr& x, const ExprPtr& y) {
      REQUIRE(simplify(x - y) == ex<Constant>(0));
    };
    // a slot index repeated in bra and ket
    require_equal(ex<Tensor>(L"h", bra{L"i_7"}, ket{L"i_7"}),
                  ex<Tensor>(L"h", bra{L"i_1"}, ket{L"i_1"}));
    // ... next to a named index
    require_equal(ex<Tensor>(L"h", bra{L"i_7", L"i_2"}, ket{L"i_7", L"a_1"}),
                  ex<Tensor>(L"h", bra{L"i_1", L"i_2"}, ket{L"i_1", L"a_1"}));
    // a repeated index carrying protoindices
    require_equal(ex<Tensor>(L"X", bra{Index(L"a_1", {L"i_1"})},
                             ket{Index(L"a_1", {L"i_1"})}),
                  ex<Tensor>(L"X", bra{Index(L"a_2", {L"i_1"})},
                             ket{Index(L"a_2", {L"i_1"})}));
    // an index repeated only as a protoindex: its lone and scaled spellings
    // merge
    {
      auto x = [] {
        return ex<Tensor>(L"X", bra{Index(L"a_1", {L"i_1"})},
                          ket{Index(L"a_2", {L"i_1"})});
      };
      REQUIRE(simplify(x() - ex<Constant>(2) * x()) ==
              simplify(ex<Constant>(-1) * x()));
    }
    // a lone and a scaled spelling merge
    REQUIRE(simplify(ex<Tensor>(L"h", bra{L"i_7"}, ket{L"i_7"}) -
                     ex<Constant>(2) *
                         ex<Tensor>(L"h", bra{L"i_1"}, ket{L"i_1"})) ==
            simplify(ex<Constant>(-1) *
                     ex<Tensor>(L"h", bra{L"i_1"}, ket{L"i_1"})));
  }
}

TEST_CASE("canonicalize_lone_term", "[algorithms]") {
  using namespace sequant;

  for (const auto method : {CanonicalizationMethod::Topological,
                            CanonicalizationMethod::Complete}) {
    auto ctx = get_default_context();
    ctx.set(CanonicalizeOptions{.method = method});
    auto resetter = set_scoped_default_context(ctx);

    auto x = [](std::initializer_list<const wchar_t*> bra_idxs) {
      return ex<Tensor>(L"X", bra(bra_idxs), ket{L"a_1", L"a_2", L"a_4"},
                        Symmetry::Antisymm, BraKetSymmetry::Conjugate,
                        ColumnSymmetry::Symm);
    };
    // the summands of a Sum that merge into one term, and a Product of one
    // factor with a unit scalar, are canonicalized as that term
    for (auto input :
         {x({L"i_6", L"i_3", L"i_5"}) +
              ex<Constant>(2) * x({L"i_3", L"i_6", L"i_5"}),
          ex<Product>(1, ExprPtrList{x({L"i_6", L"i_3", L"i_5"})}),
          ex<Product>(-1, ExprPtrList{x({L"i_6", L"i_3", L"i_5"})})}) {
      simplify(input);
      REQUIRE(!input->is<Sum>());
      const auto once = serialize(input);
      simplify(input);
      REQUIRE(serialize(input) == once);
    }
  }
}

TEST_CASE("csv_equivalent_tn_merge", "[algorithms][csv-canon]") {
  // Reproducer: CSV (PNO/PNS) flavor-expansion terms that are identical up to
  // DUMMY relabeling (large tmp-style ordinals, as minted by csv_transform)
  // and factor order MUST canonicalize to identical expressions, or
  // like-term merging cannot collapse the 2^N flavor Cartesian product.
  using namespace sequant;
  auto sr_reg = mbpt::make_min_sr_spaces(mbpt::SpinConvention::None);
  // the Kramers-flavoured PAO spaces of this test are spaces of their own
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  mbpt::add_pao_spaces(sr_reg, mbpt::Spin::any);  // μ̃
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  Context ctx = get_default_context();
  ctx.set(sr_reg);
  ctx.set(AssertStrictBraKetSymmetry::No);
  auto resetter = set_scoped_default_context(ctx);

  // the invariant that matters for like-term merging: with named-index labels
  // treated as meaningful (as Sum::canonicalize_impl and transform_sum_expr
  // do), equivalent TNs must canonicalize to IDENTICAL expressions
  auto canon_str = [](std::wstring s) {
    auto e = deserialize(s);
    REQUIRE(e);
    {
      auto scope = sequant::tests::scoped_canonicalize_options(
          CanonicalizeOptions::default_options().copy_and_set(
              CanonicalizeOptions::IgnoreNamedIndexLabel::No));
      canonicalize(e);
    }
    return toUtf8(to_latex(e));
  };

  auto canon_str_m = [](std::wstring s, CanonicalizationMethod m) {
    auto e = deserialize(s);
    REQUIRE(e);
    {
      auto scope = sequant::tests::scoped_canonicalize_options(
          CanonicalizeOptions{.method = m}.copy_and_set(
              CanonicalizeOptions::IgnoreNamedIndexLabel::No));
      canonicalize(e);
    }
    return toUtf8(to_latex(e));
  };
  const std::wstring sA =
      L"g{i_1,i_2;μ̃_7,μ̃_8}:N-C-S"
      L" * C{μ̃_7;a_1<i_1,i_2>}:N-C-S"
      L" * C{μ̃_8;a_2<i_1,i_2>}:N-C-S";
  const std::wstring sB =
      L"C{μ̃_19;a_2<i_1,i_2>}:N-C-S"
      L" * g{i_1,i_2;μ̃_17,μ̃_19}:N-C-S"
      L" * C{μ̃_17;a_1<i_1,i_2>}:N-C-S";

  SECTION("complete") {
    auto A = canon_str(sA), B = canon_str(sB);
    INFO("canon(A) = " << A);
    INFO("canon(B) = " << B);
    CHECK(A == B);
  }
  SECTION("topological only") {
    auto A = canon_str_m(sA, CanonicalizationMethod::Topological);
    auto B = canon_str_m(sB, CanonicalizationMethod::Topological);
    INFO("canonT(A) = " << A);
    INFO("canonT(B) = " << B);
    CHECK(A == B);
  }
  SECTION("debug log A") {
    sequant::Logger::instance().canonicalize = true;
    sequant::Logger::instance().canonicalize_input_graph = true;
    auto A = canon_str_m(sA, CanonicalizationMethod::Topological);
    sequant::Logger::instance().canonicalize = false;
    sequant::Logger::instance().canonicalize_input_graph = false;
    std::cout << "FINAL_A: " << A << "\n";
  }
  SECTION("debug log B") {
    sequant::Logger::instance().canonicalize = true;
    sequant::Logger::instance().canonicalize_input_graph = true;
    auto B = canon_str_m(sB, CanonicalizationMethod::Topological);
    sequant::Logger::instance().canonicalize = false;
    sequant::Logger::instance().canonicalize_input_graph = false;
    std::cout << "FINAL_B: " << B << "\n";
  }
  SECTION("transform_sum_expr merges equivalent summands") {
    auto exA = deserialize(sA), exB = deserialize(sB);
    REQUIRE(exA);
    REQUIRE(exB);
    std::vector<ExprPtr> summands{exA, exB};
    auto merged = transform_sum_expr(
        summands, [](ExprPtr const& x) { return x->clone(); });
    INFO("merged = " << toUtf8(to_latex(merged)));
    // the two summands are the same TN => must collapse to 2 * (one term)
    REQUIRE(merged->is<Product>());
    CHECK(merged->as<Product>().scalar() == rational{2});
  }
  SECTION("canonical graphs equal") {
    auto exA = deserialize(sA), exB = deserialize(sB);
    REQUIRE(exA);
    REQUIRE(exB);
    TensorNetworkV3 tnA(exA), tnB(exB);
    auto mdA = tnA.canonicalize_slots();
    auto mdB = tnB.canonicalize_slots();
    REQUIRE(mdA.graph);
    REQUIRE(mdB.graph);
    const int cmpAB = mdA.graph->cmp(*mdB.graph);
    INFO("canonical bliss graph cmp(A,B) = " << cmpAB << " (0 = equal)");
    CHECK(cmpAB == 0);
  }
  SECTION("lexicographic only") {
    auto A = canon_str_m(sA, CanonicalizationMethod::Lexicographic);
    auto B = canon_str_m(sB, CanonicalizationMethod::Lexicographic);
    INFO("canonL(A) = " << A);
    INFO("canonL(B) = " << B);
    CHECK(A == B);
  }
}

TEST_CASE("csv_proto_dummy_fold", "[algorithms][csv-canon][!shouldfail]") {
  // Reproducer for the CSV/PNS term-count inflation (MPQC Kramers-traced
  // energy): two terms identical under the dummy exchange i_1 <-> i_2 -- the
  // symmetric proto bundle <i_1,i_2> maps onto itself, the g/t occupied legs
  // map onto each other -- MUST canonicalize identically so like-term merging
  // can fold them. Today they do NOT: in term A the bundle member i_1 occurs
  // only as decoration and is promoted to a named (non-renameable) index by
  // TensorNetworkV3::init_edges (pure-proto promotion), in term B it is i_2
  // that gets pinned, so the canonical forms retain different labels.
  // [!shouldfail] documents the current defect; drop the tag once bundle
  // members rename with their legs.
  using namespace sequant;
  auto sr_reg = mbpt::make_min_sr_spaces(mbpt::SpinConvention::None);
  Context ctx = get_default_context();
  ctx.set(sr_reg);
  ctx.set(AssertStrictBraKetSymmetry::No);
  auto resetter = set_scoped_default_context(ctx);

  // the traced-energy pair (spin decorations dropped: the third occupied
  // dummy i_3 plays the role of i(down)_1)
  const std::wstring sA =
      L"g{a_1<i_1,i_2>,a_2<i_1,i_2>;i_2,i_3}:N-C-S"
      L" * t{i_2,i_3;a_1<i_1,i_2>,a_2<i_1,i_2>}:N-C-S";
  const std::wstring sB =
      L"g{a_1<i_1,i_2>,a_2<i_1,i_2>;i_1,i_3}:N-C-S"
      L" * t{i_1,i_3;a_1<i_1,i_2>,a_2<i_1,i_2>}:N-C-S";

  auto canon_str = [](std::wstring s) {
    auto e = deserialize(s);
    REQUIRE(e);
    {
      auto scope = sequant::tests::scoped_canonicalize_options(
          CanonicalizeOptions::default_options().copy_and_set(
              CanonicalizeOptions::IgnoreNamedIndexLabel::No));
      canonicalize(e);
    }
    return toUtf8(to_latex(e));
  };

  SECTION("canonical forms equal") {
    auto A = canon_str(sA), B = canon_str(sB);
    INFO("canon(A) = " << A);
    INFO("canon(B) = " << B);
    CHECK(A == B);
  }
  SECTION("transform_sum_expr folds the pair") {
    auto exA = deserialize(sA), exB = deserialize(sB);
    REQUIRE(exA);
    REQUIRE(exB);
    std::vector<ExprPtr> summands{exA, exB};
    auto merged = transform_sum_expr(
        summands, [](ExprPtr const& x) { return x->clone(); });
    INFO("merged = " << toUtf8(to_latex(merged)));
    REQUIRE(merged->is<Product>());
    CHECK(merged->as<Product>().scalar() == rational{2});
  }
}

TEST_CASE("csv_proto_dummy_fold_normalized", "[algorithms][csv-canon]") {
  // The same pair as csv_proto_dummy_fold but with NORMALIZED proto bundles
  // (each bundle = the tensor's own occupied legs, the reset_csv_protos
  // invariant): no bundle member is decoration-only, so nothing is pinned by
  // the pure-proto promotion, and folding must work with the machinery as is.
  using namespace sequant;
  auto sr_reg = mbpt::make_min_sr_spaces(mbpt::SpinConvention::None);
  Context ctx = get_default_context();
  ctx.set(sr_reg);
  ctx.set(AssertStrictBraKetSymmetry::No);
  auto resetter = set_scoped_default_context(ctx);

  const std::wstring sA =
      L"g{a_1<i_2,i_3>,a_2<i_2,i_3>;i_2,i_3}:N-C-S"
      L" * t{i_2,i_3;a_1<i_2,i_3>,a_2<i_2,i_3>}:N-C-S";
  const std::wstring sB =
      L"g{a_1<i_1,i_3>,a_2<i_1,i_3>;i_1,i_3}:N-C-S"
      L" * t{i_1,i_3;a_1<i_1,i_3>,a_2<i_1,i_3>}:N-C-S";

  auto canon_str = [](std::wstring s) {
    auto e = deserialize(s);
    REQUIRE(e);
    {
      auto scope = sequant::tests::scoped_canonicalize_options(
          CanonicalizeOptions::default_options().copy_and_set(
              CanonicalizeOptions::IgnoreNamedIndexLabel::No));
      canonicalize(e);
    }
    return toUtf8(to_latex(e));
  };

  SECTION("canonical forms equal") {
    auto A = canon_str(sA), B = canon_str(sB);
    INFO("canon(A) = " << A);
    INFO("canon(B) = " << B);
    CHECK(A == B);
  }
  SECTION("transform_sum_expr folds the pair") {
    auto exA = deserialize(sA), exB = deserialize(sB);
    REQUIRE(exA);
    REQUIRE(exB);
    std::vector<ExprPtr> summands{exA, exB};
    auto merged = transform_sum_expr(
        summands, [](ExprPtr const& x) { return x->clone(); });
    INFO("merged = " << toUtf8(to_latex(merged)));
    REQUIRE(merged->is<Product>());
    CHECK(merged->as<Product>().scalar() == rational{2});
  }
}

// the deprecated fold is exercised on purpose: it is the reference for the
// symmetric fold this suite compares against
SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
TEST_CASE("fold_conjugate_pairs_of_real_sum", "[conjugate-fold]") {
  // Symbolic-layer counterpart of the eval-layer Conjugate leaf fold:
  // in a sum whose VALUE the caller asserts to be real, a summand and its
  // adjoint contribute Re(s + s*) = Re(2 s), so the pair folds into a single
  // summand with a doubled scalar. Adjointness is detected via canonical
  // forms, so it is robust to dummy-index renaming and factor reordering.
  using namespace sequant;
  auto sr_reg = mbpt::make_min_sr_spaces(mbpt::SpinConvention::None);
  Context ctx = get_default_context();
  ctx.set(sr_reg);
  ctx.set(AssertStrictBraKetSymmetry::No);
  auto resetter = set_scoped_default_context(ctx);

  // a fully-contracted (energy-like) summand of BraKetSymmetry::Conjugate
  // tensors, and its adjoint written independently: real scalar kept,
  // factor order reversed, bra<->ket swapped, dummies renamed
  auto term = deserialize(L"1/2 h{i_1;a_1}:N-C-S t{a_1;i_1}:N-C-S");
  auto term_adj = deserialize(L"1/2 t{i_2;a_2}:N-C-S h{a_2;i_2}:N-C-S");
  // a manifestly real (self-adjoint) summand: its adjoint (factors reversed,
  // each one's bundles exchanged) is itself
  auto self_adj = deserialize(L"1/4 f{i_1;a_1}:N-C-S f{a_1;i_1}:N-C-S");

  {  // a conjugate pair folds onto its first member with a doubled scalar
    auto sum = term->clone() + term_adj->clone();
    auto folded = fold_conjugate_pairs_of_real_sum(sum);
    auto expected = ex<Constant>(2) * term->clone();
    simplify(folded);
    simplify(expected);
    REQUIRE(folded == expected);
  }

  {  // unpaired and self-adjoint summands stay untouched (in particular the
     // self-adjoint one must NOT be doubled)
    auto sum = self_adj->clone() + term->clone();
    auto folded = fold_conjugate_pairs_of_real_sum(sum);
    auto expected = self_adj->clone() + term->clone();
    simplify(folded);
    simplify(expected);
    REQUIRE(folded == expected);
  }

  {  // mixed sum: the pair folds, the self-adjoint bystander survives
    auto sum = term->clone() + self_adj->clone() + term_adj->clone();
    auto folded = fold_conjugate_pairs_of_real_sum(sum);
    auto expected = ex<Constant>(2) * term->clone() + self_adj->clone();
    simplify(folded);
    simplify(expected);
    REQUIRE(folded == expected);
  }

  {  // custom conjugate_op: a domain identity may express a summand's complex
     // conjugate as an index RELABELING of another summand instead of the
     // algebraic adjoint (e.g. leaves whose label-flipped blocks equal the
     // complex conjugate). Such pairs are invisible to the default (adjoint)
     // pairing and are recognized when the caller supplies the map.
    auto spin_ctx = get_default_context();
    spin_ctx.set(mbpt::make_min_sr_spaces());  // spin-annotated spaces
    auto spin_resetter = set_scoped_default_context(spin_ctx);

    auto term_up = deserialize(L"1/2 h{i↑_1;a↑_1}:N-C-S t{a↑_1;i↑_1}:N-C-S");
    auto term_dn = deserialize(L"1/2 h{i↓_1;a↓_1}:N-C-S t{a↓_1;i↓_1}:N-C-S");

    {  // default (adjoint) pairing finds nothing: the summands differ by a
       // label flip, not by a bra<->ket swap
      auto sum = term_up->clone() + term_dn->clone();
      auto folded = fold_conjugate_pairs_of_real_sum(sum);
      auto expected = term_up->clone() + term_dn->clone();
      simplify(folded);
      simplify(expected);
      REQUIRE(folded == expected);
    }
    {  // with the label-flip map the pair folds onto the first member
      auto sum = term_up->clone() + term_dn->clone();
      auto folded = fold_conjugate_pairs_of_real_sum(
          sum, [](ExprPtr const& s) { return mbpt::swap_spin(s); });
      auto expected = ex<Constant>(2) * term_up->clone();
      simplify(folded);
      simplify(expected);
      REQUIRE(folded == expected);
    }
  }
}
SEQUANT_PRAGMA_IGNORE_DEPRECATED_END

TEST_CASE("conjugate_fold_skips_operators", "[algorithms][conjugate]") {
  // The Conjugate fold is a VALUE identity (T{q;p} = conj(T{p;q})) and only
  // applies to c-number tensors. Operator-valued AbstractTensors (e.g.
  // NormalOperator) also report BraKetSymmetry::Conjugate, but reorienting
  // them would exchange creators and annihilators; the canonicalizer must
  // leave them alone (regression: canonicalize_graph used to call
  // _swap_bra_ket on a NormalOperator and abort).
  using namespace sequant;
  auto sr_reg = mbpt::make_min_sr_spaces(mbpt::SpinConvention::None);
  Context ctx = get_default_context();
  ctx.set(sr_reg);
  auto resetter = set_scoped_default_context(ctx);

  auto ex_op = ex<FNOperator>(cre({L"a_1"}), ann({L"i_1"})) *
               ex<Tensor>(L"t", bra{L"a_1"}, ket{L"i_1"}, Symmetry::Nonsymm);
  REQUIRE_NOTHROW(canonicalize(ex_op));
  // no tensor in the result acquired a conjugation marker
  bool any_conj = false;
  for (auto const& f : ex_op->as<Product>().factors())
    if (f->is<Tensor>() && f->as<Tensor>().kconjugated()) any_conj = true;
  REQUIRE_FALSE(any_conj);
}

TEST_CASE("lexicographic rewrite with named non-edge (pure proto) indices",
          "[canonicalize][proto]") {
  // Regression: the lexicographic dummy rewrite skipped "named" edges by
  // _position_ (loop started at named_indices.size()). A named index that is
  // not an edge -- e.g. a pure proto index -- shifted that cutoff onto an
  // anonymous edge; its skipped ordinal was then handed to another edge of
  // the same space, duplicating a slot index (both t virtuals became a_1).
  using namespace sequant;

  auto ctx = get_default_context();
  ctx.set(CanonicalizeOptions{.method = CanonicalizationMethod::Complete});
  auto resetter = set_scoped_default_context(ctx);

  const Index i1{L"i_1"}, i2{L"i_2"}, i3{L"i_3"};
  // i_2 is a _pure_ proto: it decorates the virtuals but is no tensor slot
  const Index a1 = Index(L"a_1", {i2, i3});
  const Index a2 = Index(L"a_2", {i2, i3});

  auto term = ex<Tensor>(L"g", bra{i1, i3}, ket{a1, a2}, Symmetry::Antisymm,
                         BraKetSymmetry::Conjugate, ColumnSymmetry::Symm) *
              ex<Tensor>(L"t", bra{a1, a2}, ket{i1, i3}, Symmetry::Antisymm,
                         BraKetSymmetry::Nonsymm, ColumnSymmetry::Symm);

  canonicalize(term);

  // no tensor may hold the same index in two slots of one bundle
  bool duplicate = false;
  term->visit(
      [&](ExprPtr const& node) {
        if (!node->is<Tensor>()) return;
        auto const& t = node->as<Tensor>();
        auto scan = [&](auto const& rng) {
          std::vector<std::wstring> labels;
          for (auto const& ix : rng) labels.emplace_back(ix.full_label());
          std::sort(labels.begin(), labels.end());
          if (std::adjacent_find(labels.begin(), labels.end()) != labels.end())
            duplicate = true;
        };
        scan(t.bra());
        scan(t.ket());
      },
      /*atoms_only=*/true);
  CHECK(!duplicate);
}

TEST_CASE("kramers_block_fold", "[canonicalize][kramers]") {
  // single-tensor Kramers (time-reversal) fold: a down-first tensor is
  // respelled as its all-flipped partner with the conjugation marker and
  // phase (-1)^(#slots flipped from down); up-first and non-Kramers tensors
  // are untouched; unflavored slots (e.g. a DF auxiliary) never flip
  using namespace sequant;
  auto isr = mbpt::make_min_sr_spaces(mbpt::SpinConvention::None);
  mbpt::add_fermi_spin(*isr);
  mbpt::add_df_spaces(isr);
  Context ctx = get_default_context();
  ctx.set(isr);
  auto resetter = set_scoped_default_context(ctx);
  const auto& a_up = isr->retrieve_space(L"a↑");
  const auto& a_dn = isr->retrieve_space(L"a↓");
  const auto& i_up = isr->retrieve_space(L"i↑");
  const auto& i_dn = isr->retrieve_space(L"i↓");
  auto mk = [](std::wstring_view lbl, std::wstring_view b, std::wstring_view k,
               KramersSymmetry ks = KramersSymmetry::TimeReversal) {
    return Tensor(lbl, bra{Index(b)}, ket{Index(k)}, Symmetry::Nonsymm,
                  BraKetSymmetry::Nonsymm, ColumnSymmetry::Nonsymm, ks);
  };

  SECTION("down-first, one down slot: flipped, marked, phase -1") {
    auto f = mk(L"f", L"a↓_1", L"i↑_1");
    auto ph = TensorBlockCanonicalizer{}.fold_kramers(true).apply(f);
    // the mark is the adjoint state with the bundles exchanged: conj f{a↑;i↓}
    // is spelled f⁺{i↓;a↑}
    REQUIRE(f.adjointed());
    REQUIRE(f.bra()[0].space() == i_dn);
    REQUIRE(f.ket()[0].space() == a_up);
    REQUIRE(ph);  // -1
    // idempotent: the marked spelling is read in its value orientation
    auto ph2 = TensorBlockCanonicalizer{}.fold_kramers(true).apply(f);
    REQUIRE(f.adjointed());
    REQUIRE(f.bra()[0].space() == i_dn);
    REQUIRE(f.ket()[0].space() == a_up);
    REQUIRE(!ph2);
  }
  SECTION("down-first, two down slots: flipped, marked, phase +1") {
    auto f = mk(L"f", L"a↓_1", L"i↓_1");
    auto ph = TensorBlockCanonicalizer{}.fold_kramers(true).apply(f);
    REQUIRE(f.adjointed());
    REQUIRE(f.bra()[0].space() == i_up);
    REQUIRE(f.ket()[0].space() == a_up);
    REQUIRE(!ph);
  }
  SECTION("up-first: untouched") {
    auto f = mk(L"f", L"a↑_1", L"i↓_1");
    auto ph = TensorBlockCanonicalizer{}.fold_kramers(true).apply(f);
    REQUIRE(!f.adjointed());
    REQUIRE(f.bra()[0].space() == a_up);
    REQUIRE(f.ket()[0].space() == i_dn);
    REQUIRE(!ph);
  }
  SECTION("Hermitian tensor: the mark is the consumed exchange") {
    // a definite hermiticity consumes the adjoint state into the bundle
    // exchange (C{b;a} = conj C{a;b}), so the marked spelling is bare
    auto C = Tensor(L"C", bra{Index(L"a↓_1")},
                    ket{Index(L"a↑_1", {Index(L"i↑_1"), Index(L"i↑_2")})},
                    Symmetry::Nonsymm, BraKetSymmetry::Conjugate,
                    ColumnSymmetry::Nonsymm, KramersSymmetry::TimeReversal);
    // one down slot in either orientation: a tie, decided by the flavor
    // key, which orders the bundles canonically for such a tensor -- no fold
    auto ph = TensorBlockCanonicalizer{}.fold_kramers(true).apply(C);
    REQUIRE(!C.adjointed());
    REQUIRE(C.bra()[0].space() == a_dn);
    REQUIRE(!ph);
    // all-down: flipped, the mark exchanges the bundles, phase +1
    auto D = Tensor(L"C", bra{Index(L"a↓_1")},
                    ket{Index(L"a↓_2", {Index(L"i↓_1"), Index(L"i↓_2")})},
                    Symmetry::Nonsymm, BraKetSymmetry::Conjugate,
                    ColumnSymmetry::Nonsymm, KramersSymmetry::TimeReversal);
    auto phD = TensorBlockCanonicalizer{}.fold_kramers(true).apply(D);
    REQUIRE(!D.adjointed());
    REQUIRE(D.bra()[0].space() == a_up);
    REQUIRE(D.bra()[0].has_proto_indices());
    REQUIRE(D.ket()[0].space() == a_up);
    REQUIRE(!phD);
  }
  SECTION("up-row exchange: eval-boundary respelling of a Hermitian tensor") {
    // the up-row bra of a Hermitian Kramers tensor is reached by the bundle
    // exchange, which for such a tensor is the adjoint (consumed); the leaf
    // normalization records {conj, swap} for it. Not a symbolic respelling:
    // the two orientations are two values
    // A Hermitian tensor with composite slots on one side only is oriented by
    // the composite rule instead (composites in the ket, see
    // kramers_composite_ket_exchange): the up-row exchange leaves it as it
    // is, or it would undo that orientation
    auto C = Tensor(L"C", bra{Index(L"a↓_1")},
                    ket{Index(L"a↑_1", {Index(L"i↑_1"), Index(L"i↑_2")})},
                    Symmetry::Nonsymm, BraKetSymmetry::Conjugate,
                    ColumnSymmetry::Nonsymm, KramersSymmetry::TimeReversal);
    auto const C0 = C;
    REQUIRE(!kramers_uprow_exchange(C).first);
    REQUIRE(C == C0);
    REQUIRE(!kramers_composite_ket_exchange(C).first);
    // its adjoint spelling is brought to it by the composite rule
    auto Ca = Tensor(
        L"C", bra{Index(L"a↑_1", {Index(L"i↑_1"), Index(L"i↑_2")})},
        ket{Index(L"a↓_1")}, Symmetry::Nonsymm, BraKetSymmetry::Conjugate,
        ColumnSymmetry::Nonsymm, KramersSymmetry::TimeReversal);
    REQUIRE(!kramers_uprow_exchange(Ca).first);
    const auto [exchanged, sign] = kramers_composite_ket_exchange(Ca);
    REQUIRE(exchanged);
    REQUIRE(sign == 1);
    REQUIRE(!Ca.adjointed());
    REQUIRE(Ca == C0);
    // idempotent
    REQUIRE(!kramers_composite_ket_exchange(Ca).first);
    // an up-row bra stays as written
    auto g =
        Tensor(L"g", bra{Index(L"a↑_1")}, ket{Index(L"i↓_1")},
               aux{Index(L"Κ_1")}, Symmetry::Nonsymm, BraKetSymmetry::Conjugate,
               ColumnSymmetry::Nonsymm, KramersSymmetry::TimeReversal);
    REQUIRE(!kramers_uprow_exchange(g).first);
    REQUIRE(g.bra()[0].space() == a_up);
    // the exchanged spelling of the same value swaps back to it
    auto gs =
        Tensor(L"g", bra{Index(L"i↓_1")}, ket{Index(L"a↑_1")},
               aux{Index(L"Κ_1")}, Symmetry::Nonsymm, BraKetSymmetry::Conjugate,
               ColumnSymmetry::Nonsymm, KramersSymmetry::TimeReversal);
    REQUIRE(kramers_uprow_exchange(gs).first);
    REQUIRE(gs == g);
    // a rigid tensor's two orientations are two arrays: never exchanged
    auto f = mk(L"f", L"a↓_1", L"i↑_1");
    REQUIRE(!kramers_uprow_exchange(f).first);
    REQUIRE(f.bra()[0].space() == a_dn);
    // no Kramers symmetry: untouched
    auto Cn = Tensor(L"C", bra{Index(L"a↓_1")},
                     ket{Index(L"a↑_1", {Index(L"i↑_1"), Index(L"i↑_2")})},
                     Symmetry::Nonsymm, BraKetSymmetry::Conjugate,
                     ColumnSymmetry::Nonsymm, KramersSymmetry::Nonsymm);
    REQUIRE(!kramers_uprow_exchange(Cn).first);
  }
  SECTION("default block canonicalizer never folds (network safety)") {
    // inside a network the per-tensor fold would flip one tensor's dummies
    // but not its partner's, so the fold is opt-in at the block level
    auto f = mk(L"f", L"a↓_1", L"i↑_1");
    TensorBlockCanonicalizer{}.apply(f);
    REQUIRE(!f.adjointed());
    REQUIRE(f.bra()[0].space() == a_dn);
    REQUIRE(f.ket()[0].space() == i_up);
  }
  SECTION("no Kramers symmetry: untouched") {
    auto f = mk(L"f", L"a↓_1", L"i↑_1", KramersSymmetry::Nonsymm);
    TensorBlockCanonicalizer{}.fold_kramers(true).apply(f);
    REQUIRE(!f.adjointed());
    REQUIRE(f.bra()[0].space() == a_dn);
  }
  SECTION("proto indices flip with their referent; unflavored aux stays") {
    Index a2(L"a↑_2", {Index(L"i↑_1"), Index(L"i↓_1")});
    Tensor C(L"C", bra{Index(L"a↓_1")}, ket{a2}, aux{Index(L"a_9")},
             Symmetry::Nonsymm, BraKetSymmetry::Nonsymm,
             ColumnSymmetry::Nonsymm, KramersSymmetry::TimeReversal);
    auto ph = TensorBlockCanonicalizer{}.fold_kramers(true).apply(C);
    // flipped to C{a↑;a↓<i↓,i↑>;a_9}, marked as C⁺{a↓<i↓,i↑>;a↑;a_9}
    REQUIRE(C.adjointed());
    REQUIRE(C.bra()[0].space() == a_dn);
    REQUIRE(C.ket()[0].space() == a_up);
    const auto& protos = C.bra()[0].proto_indices();
    REQUIRE(protos.size() == 2);
    bool has_dn = false, has_up = false;
    for (auto const& pr : protos) {
      has_dn |= pr.space() == i_dn;
      has_up |= pr.space() == i_up;
    }
    REQUIRE((has_dn && has_up));
    REQUIRE(C.aux()[0].space() == isr->retrieve_space(L"a"));
    REQUIRE(ph);  // one down slot flipped -> -1
  }
}

TEST_CASE("kramers_network_fold", "[canonicalize][kramers]") {
  // network Kramers (time-reversal) fold: a connected component of tensors
  // joined by shared flavored dummies is ONE orientation unit (flipping a
  // tensor flips every flavored slot, so every partner sharing a dummy
  // flips too); components touching a named (external) index are pinned.
  // A free component takes the orientation with fewer down-first leaves
  // (tie: label/flavor fingerprint), every flipped tensor acquiring the
  // conjugation marker and the phase (-1)^(#down slots) -- a closed
  // component's phase is always +1 (each dummy is down in two slots).
  using namespace sequant;
  auto isr = mbpt::make_min_sr_spaces(mbpt::SpinConvention::None);
  mbpt::add_fermi_spin(*isr);
  Context ctx = get_default_context();
  ctx.set(isr);
  auto resetter = set_scoped_default_context(ctx);
  const auto& a_up = isr->retrieve_space(L"a↑");
  const auto& a_dn = isr->retrieve_space(L"a↓");
  const auto& i_up = isr->retrieve_space(L"i↑");
  const auto& i_dn = isr->retrieve_space(L"i↓");
  auto T = [](std::wstring_view lbl, std::vector<std::wstring_view> b,
              std::vector<std::wstring_view> k) {
    container::svector<Index> bv, kv;
    for (auto l : b) bv.emplace_back(l);
    for (auto l : k) kv.emplace_back(l);
    return ex<Tensor>(lbl, bra(std::move(bv)), ket(std::move(kv)),
                      Symmetry::Nonsymm, BraKetSymmetry::Nonsymm,
                      ColumnSymmetry::Nonsymm, KramersSymmetry::TimeReversal);
  };
  auto leaves = [](const ExprPtr& e) {
    std::vector<const Tensor*> out;
    for (auto& f : e->as<Product>()) out.push_back(&f->as<Tensor>());
    return out;
  };
  // the mark is the adjoint state with the bundles exchanged (an involution):
  // toggle it off every factor
  auto unmark = [](const ExprPtr& e) {
    auto c = e->clone();
    for (auto& f : c->as<Product>())
      if (f->as<Tensor>().adjointed()) (void)f->as<Tensor>().adjoint();
    return c;
  };
  // down-first leaves of the VALUE spelling (marks toggled off)
  auto n_down_first = [&](const ExprPtr& e0) {
    auto e = unmark(e0);
    int n = 0;
    for (auto* t : leaves(e))
      for (Index const& idx : t->const_slots())
        if (isr->kramers_partner(idx.space())) {
          if (!isr->kramers_canonical(idx.space())) ++n;
          break;
        }
    return n;
  };
  const auto fold = CanonicalizeOptions::default_options().copy_and_set(
      CanonicalizeOptions::FoldKramers::Yes);

  SECTION("free component: all-down spelling folds onto all-up + conj") {
    auto up = T(L"g", {L"i↑_1", L"i↑_2"}, {L"a↑_1", L"a↑_2"}) *
              T(L"t", {L"a↑_1", L"a↑_2"}, {L"i↑_1", L"i↑_2"});
    auto dn = T(L"g", {L"i↓_1", L"i↓_2"}, {L"a↓_1", L"a↓_2"}) *
              T(L"t", {L"a↓_1", L"a↓_2"}, {L"i↓_1", L"i↓_2"});
    {
      auto scope = sequant::tests::scoped_canonicalize_options(fold);
      canonicalize(up);
    }
    {
      auto scope = sequant::tests::scoped_canonicalize_options(fold);
      canonicalize(dn);
    }
    REQUIRE(n_down_first(dn) == 0);
    for (auto* t : leaves(dn)) REQUIRE(t->adjointed());
    for (auto* t : leaves(up)) REQUIRE(!t->adjointed());
    REQUIRE(dn->as<Product>().scalar() == up->as<Product>().scalar());
    // apart from the marks the two are the same network (the marked
    // spelling exchanges every bundle, so relabel canonically to compare)
    auto dn_unmarked = unmark(dn);
    canonicalize(dn_unmarked);
    REQUIRE(dn_unmarked == up);
  }
  SECTION("free component: mixed spelling picks the up-first orientation") {
    auto up = T(L"g", {L"i↑_1", L"i↓_1"}, {L"a↑_1", L"a↓_1"}) *
              T(L"t", {L"a↑_1", L"a↓_1"}, {L"i↑_1", L"i↓_1"});
    auto dn = T(L"g", {L"i↓_1", L"i↑_1"}, {L"a↓_1", L"a↑_1"}) *
              T(L"t", {L"a↓_1", L"a↑_1"}, {L"i↓_1", L"i↑_1"});
    {
      auto scope = sequant::tests::scoped_canonicalize_options(fold);
      canonicalize(up);
    }
    {
      auto scope = sequant::tests::scoped_canonicalize_options(fold);
      canonicalize(dn);
    }
    // every invariant of this component coincides with its flip's, so the
    // canonical-hash tie-break decides; whichever wins, both spellings
    // land on it, one of them fully marked
    bool up_marked = leaves(up)[0]->adjointed();
    for (auto* t : leaves(up)) REQUIRE(t->adjointed() == up_marked);
    for (auto* t : leaves(dn)) REQUIRE(t->adjointed() == !up_marked);
    auto dn_unmarked = unmark(dn);
    canonicalize(dn_unmarked);
    auto up_unmarked = unmark(up);
    canonicalize(up_unmarked);
    REQUIRE((dn_unmarked == up || dn == up_unmarked));
  }
  SECTION("tied component: an unmarked flavor twin folds onto conj of it") {
    // g{i↑,i↓;a↑,a↓} t{a↓,a↑;i↓,i↑} has ONE down-first tensor in either
    // orientation (tie). Its twin in a traced sum is the flavor-flipped
    // spelling WITHOUT markers (it equals phase*conj of the marked flip),
    // so the tie-break must ignore markers for both to land on one
    // orientation, i.e. twin == conj(canonical) up to the markers
    auto A = T(L"g", {L"i↑_1", L"i↓_1"}, {L"a↑_1", L"a↓_1"}) *
             T(L"t", {L"a↓_1", L"a↑_1"}, {L"i↓_1", L"i↑_1"});
    auto B = T(L"g", {L"i↓_1", L"i↑_1"}, {L"a↓_1", L"a↑_1"}) *
             T(L"t", {L"a↑_1", L"a↓_1"}, {L"i↑_1", L"i↓_1"});
    {
      auto scope = sequant::tests::scoped_canonicalize_options(fold);
      canonicalize(A);
    }
    {
      auto scope = sequant::tests::scoped_canonicalize_options(fold);
      canonicalize(B);
    }
    REQUIRE(n_down_first(A) == 1);
    REQUIRE(n_down_first(B) == 1);
    bool a_marked = leaves(A)[0]->adjointed();
    for (auto* t : leaves(A)) REQUIRE(t->adjointed() == a_marked);
    for (auto* t : leaves(B)) REQUIRE(t->adjointed() == !a_marked);
    auto B_toggled = B->clone();
    for (auto& f : B_toggled->as<Product>()) (void)f->as<Tensor>().adjoint();
    canonicalize(B_toggled);
    REQUIRE(B_toggled == A);
  }
  SECTION("pinned component: externals fix the orientation") {
    // a↑_1 and i↑_1 are external; f is down-first but shares a↓_2 with t,
    // which holds the externals -> nothing may flip
    auto e = T(L"f", {L"a↓_2"}, {L"a↑_1"}) * T(L"t", {L"i↑_1"}, {L"a↓_2"});
    {
      auto scope = sequant::tests::scoped_canonicalize_options(fold);
      canonicalize(e);
    }
    REQUIRE(n_down_first(e) == 1);
    for (auto* t : leaves(e)) REQUIRE(!t->adjointed());
  }
  SECTION("default options do not fold") {
    auto dn = T(L"g", {L"i↓_1", L"i↓_2"}, {L"a↓_1", L"a↓_2"}) *
              T(L"t", {L"a↓_1", L"a↓_2"}, {L"i↓_1", L"i↓_2"});
    canonicalize(dn);
    REQUIRE(n_down_first(dn) == 2);
    for (auto* t : leaves(dn)) REQUIRE(!t->adjointed());
  }
  SECTION("idempotent") {
    auto dn = T(L"g", {L"i↓_1", L"i↑_1"}, {L"a↓_1", L"a↑_1"}) *
              T(L"t", {L"a↓_1", L"a↑_1"}, {L"i↓_1", L"i↑_1"});
    {
      auto scope = sequant::tests::scoped_canonicalize_options(fold);
      canonicalize(dn);
    }
    auto once = dn->clone();
    {
      auto scope = sequant::tests::scoped_canonicalize_options(fold);
      canonicalize(dn);
    }
    REQUIRE(dn == once);
  }
  SECTION("canonicalize_slots: byproduct and hash") {
    auto up = T(L"g", {L"i↑_1", L"i↑_2"}, {L"a↑_1", L"a↑_2"}) *
              T(L"t", {L"a↑_1", L"a↑_2"}, {L"i↑_1", L"i↑_2"});
    auto dn = T(L"g", {L"i↓_1", L"i↓_2"}, {L"a↓_1", L"a↓_2"}) *
              T(L"t", {L"a↓_1", L"a↓_2"}, {L"i↓_1", L"i↓_2"});
    // the value identity is dn = conj(up): compare against the MARKED up
    for (auto& f : up->as<Product>()) (void)f->as<Tensor>().adjoint();
    TensorNetworkV3 tn_up(up->as<Product>().factors());
    TensorNetworkV3 tn_dn(dn->as<Product>().factors());
    auto md_up = tn_up.canonicalize_slots(
        TensorNetworkV3::CanonicalizeSlotsOptions{.fold_kramers = true});
    auto md_dn = tn_dn.canonicalize_slots(
        TensorNetworkV3::CanonicalizeSlotsOptions{.fold_kramers = true});
    REQUIRE(md_up.kramers_flipped_tensors.empty());
    REQUIRE(md_dn.kramers_flipped_tensors.size() == 2);
    REQUIRE(md_dn.phase == md_up.phase);
    REQUIRE(md_up.hash_value() == md_dn.hash_value());
    // and without the fold the two stay distinct
    TensorNetworkV3 tn_dn2(dn->as<Product>().factors());
    auto md_dn2 =
        tn_dn2.canonicalize_slots(TensorNetworkV3::CanonicalizeSlotsOptions{});
    REQUIRE(md_dn2.kramers_flipped_tensors.empty());
    REQUIRE(md_up.hash_value() != md_dn2.hash_value());
  }
  (void)a_up;
  (void)a_dn;
  (void)i_up;
  (void)i_dn;
}

TEST_CASE("canonicalize_options_equality", "[canonicalize][kramers][context]") {
  using namespace sequant;
  // a scoped context that differs from the current one _only_ in a
  // CanonicalizeOptions field must take effect (set_scoped_implicit_context
  // skips contexts that compare equal, so equality must see every field)
  auto base = get_default_context();
  base.set(CanonicalizeOptions::default_options().copy_and_set(
      CanonicalizeOptions::IgnoreNamedIndexLabel::Yes));
  auto outer = set_scoped_default_context(base);
  REQUIRE(CanonicalizeOptions::default_options().ignore_named_index_labels ==
          CanonicalizeOptions::IgnoreNamedIndexLabel::Yes);
  {
    auto ctx = Context(get_default_context());
    ctx.set(CanonicalizeOptions::default_options().copy_and_set(
        CanonicalizeOptions::IgnoreNamedIndexLabel::No));
    auto inner = set_scoped_default_context(ctx);
    REQUIRE(CanonicalizeOptions::default_options().ignore_named_index_labels ==
            CanonicalizeOptions::IgnoreNamedIndexLabel::No);
  }
  REQUIRE(CanonicalizeOptions::default_options().ignore_named_index_labels ==
          CanonicalizeOptions::IgnoreNamedIndexLabel::Yes);
  auto so = CanonicalizeOptions::default_options();
  auto so2 = so;
  so2.fold_conjugate_pairs = CanonicalizeOptions::FoldConjugatePairs::Yes;
  REQUIRE_FALSE(so == so2);
  REQUIRE(CanonicalizeOptions::default_options().fold_kramers_eval_leaves ==
          CanonicalizeOptions::FoldKramersEvalLeaves::No);
}

TEST_CASE("kramers_union_index", "[canonicalize][kramers]") {
  // a union index is the spin-free parent of a Kramers-partnered pair of the
  // SAME type whose quantum numbers differ from the parent's in the spin
  // sector only; a flavoured index is never a union; a spin-free space that
  // carries a different trait bit than every flavoured pair (an AO/PAO-like
  // space without partners of its own) is not a union either
  using namespace sequant;
  auto isr = mbpt::make_min_sr_spaces(mbpt::SpinConvention::None);
  mbpt::add_fermi_spin(*isr);
  mbpt::add_df_spaces(isr);
  const auto spin_any = IndexSpace::QuantumNumbers{mbpt::Spin::any};
  const auto a = isr->retrieve_space(L"a");
  // a PAO-like space with a non-spin trait bit (the PAO basis is a named
  // basis instance upstream, so a factorization trait bit stands in for the
  // former LCAO one: only the spin sector matters here) and its flavoured,
  // partnered clones
  const IndexSpace pao{L"μ̃", a.type(),
                       spin_any | mbpt::TensorFactorizationQNS::df};
  const IndexSpace pao_up{L"μ̃↑", a.type(),
                          IndexSpace::QuantumNumbers{mbpt::Spin::alpha} |
                              mbpt::TensorFactorizationQNS::df};
  const IndexSpace pao_dn{L"μ̃↓", a.type(),
                          IndexSpace::QuantumNumbers{mbpt::Spin::beta} |
                              mbpt::TensorFactorizationQNS::df};
  isr->add(pao);
  isr->add(pao_up);
  isr->add(pao_dn);
  isr->add_kramers_partners(pao_up, pao_dn);
  // an AO-like space of the same type with another trait bit and NO
  // flavoured clones
  const IndexSpace ao{L"x", a.type(),
                      spin_any | mbpt::TensorFactorizationQNS::thc};
  isr->add(ao);

  CHECK(kramers_union_index(Index(L"a_1", a), *isr));
  CHECK_FALSE(
      kramers_union_index(Index(L"a↑_1", isr->retrieve_space(L"a↑")), *isr));
  CHECK(kramers_union_index(Index(L"μ̃_1", pao), *isr));
  CHECK_FALSE(kramers_union_index(Index(L"μ̃↑_1", pao_up), *isr));
  CHECK_FALSE(kramers_union_index(Index(L"μ̃↓_1", pao_dn), *isr));
  // no partnered pair differs from x in the spin sector alone
  CHECK_FALSE(kramers_union_index(Index(L"x_1", ao), *isr));
  // a space with no spin sector at all
  CHECK_FALSE(
      kramers_union_index(Index(L"Κ_1", isr->retrieve_space(L"Κ")), *isr));
}

TEST_CASE("kramers_network_fold_union_composite", "[canonicalize][kramers]") {
  // a Kramers-union CSV composite a<i↓,j↓> (spin-free, union of a↑ and a↓)
  // carries flavored pair labels as proto indices; the same occupieds appear
  // as plain slots elsewhere in the term. The network fold ties the tensors
  // through both occurrences, so flipping the component must flip the pair
  // labels inside the composite too: otherwise the plain slots read i↑ while
  // the composite still names i↓ and the term no longer contracts the pair it
  // was written with.
  using namespace sequant;
  auto isr = mbpt::make_min_sr_spaces(mbpt::SpinConvention::None);
  mbpt::add_fermi_spin(*isr);
  Context ctx = get_default_context();
  ctx.set(isr);
  auto resetter = set_scoped_default_context(ctx);
  auto T = [](std::wstring_view lbl, container::svector<Index> b,
              container::svector<Index> k) {
    return ex<Tensor>(lbl, bra(std::move(b)), ket(std::move(k)),
                      Symmetry::Nonsymm, BraKetSymmetry::Nonsymm,
                      ColumnSymmetry::Nonsymm, KramersSymmetry::TimeReversal);
  };
  auto unmark = [](const ExprPtr& e) {
    auto c = e->clone();
    for (auto& f : c->as<Product>())
      if (f->as<Tensor>().adjointed()) (void)f->as<Tensor>().adjoint();
    return c;
  };
  // every proto index of a composite slot is a plain slot of the term
  auto protos_follow_slots = [](const ExprPtr& e) {
    container::set<Index> plain, protos;
    for (auto& f : e->as<Product>())
      for (const Index& idx : f->as<Tensor>().const_slots()) {
        plain.insert(idx);
        for (const auto& p : idx.proto_indices()) protos.insert(p);
      }
    for (const auto& p : protos)
      if (!plain.contains(p)) return false;
    return true;
  };
  const auto fold = CanonicalizeOptions::default_options().copy_and_set(
      CanonicalizeOptions::FoldKramers::Yes);

  auto term = [&](wchar_t const* i1, wchar_t const* i2) {
    const Index o1{i1}, o2{i2};
    const Index a1(L"a_1", {o1, o2});
    REQUIRE(kramers_union_index(a1, *isr));
    return T(L"t", {a1}, {o1, o2}) * T(L"g", {o1, o2}, {a1});
  };
  auto up = term(L"i↑_1", L"i↑_2");
  auto dn = term(L"i↓_1", L"i↓_2");
  {
    auto scope = sequant::tests::scoped_canonicalize_options(fold);
    canonicalize(up);
  }
  {
    auto scope = sequant::tests::scoped_canonicalize_options(fold);
    canonicalize(dn);
  }
  INFO("up: " << toUtf8(to_latex(up)));
  INFO("dn: " << toUtf8(to_latex(dn)));
  REQUIRE(protos_follow_slots(up));
  REQUIRE(protos_follow_slots(dn));
  // the all-down spelling folds onto the all-up one (apart from the marks)
  auto dn_unmarked = unmark(dn);
  canonicalize(dn_unmarked);
  REQUIRE(dn_unmarked == up);
}
TEST_CASE("tensor_power_canonicalization", "[algorithms]") {
  using namespace sequant;
  auto ibr = mbpt::make_legacy_spaces();
  auto ctx = get_default_context();
  ctx.set(ibr);
  auto ctx_resetter = set_scoped_default_context(ctx);
  // a real-basis registry: the tensors here pin BraKetSymmetry::Symm, which
  // over the (default) complex basis no trait derives
  [[maybe_unused]] auto const real_basis_scope = scoped_real_field_context();
  const TensorSymmetries dsym{.perm = Symmetry::Symm,
                              .braket = BraKetSymmetry::Symm,
                              .column = ColumnSymmetry::Symm};
  auto D = ex<Tensor>(L"D", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"}, dsym);
  auto Dp = ex<Tensor>(L"D", bra{L"i_2", L"i_1"}, ket{L"a_1", L"a_2"}, dsym);
  auto M = ex<Tensor>(L"M", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"},
                      TensorSymmetries{.perm = Symmetry::Antisymm});
  auto Mp = ex<Tensor>(L"M", bra{L"i_2", L"i_1"}, ket{L"a_1", L"a_2"},
                       TensorSymmetries{.perm = Symmetry::Antisymm});
  auto named = CanonicalizeOptions::default_options();
  named.named_indices = container::set<Index>{Index{L"i_1"}, Index{L"i_2"},
                                              Index{L"a_1"}, Index{L"a_2"}};

  // every product below has its externals in two slots of the same kind, so
  // without named indices they are deduced as dummies and three covariant
  // slots trip the strict bra-ket rule in TensorNetworkV3; canonicalize with
  // the externals named, as a ResultExpr head would
  auto canon = [&](ExprPtr e) {
    e->canonicalize(named);
    return e;
  };
  SECTION("Hadamard product with named externals canonicalizes") {
    auto e1 = canon(M * pow(D, rational{-1}));
    // i_1<->i_2 in both factors: M antisymm, D symm => e2 == -e1
    auto e2 = canon(Mp * pow(Dp, rational{-1}));
    REQUIRE(e1->is<Product>());
    REQUIRE(e2->is<Product>());
    // Product absorbs the phase into its scalar
    CHECK(e2->as<Product>().scalar() == -e1->as<Product>().scalar());
    CHECK(ranges::equal(e1->as<Product>().factors(),
                        e2->as<Product>().factors(),
                        [](auto const& x, auto const& y) { return *x == *y; }));
  }
  SECTION("power and base of the same label order uniquely") {
    auto a = canon(pow(D, rational{-1}) * pow(D, rational{2}) * M);
    auto b = canon(pow(D, rational{2}) * pow(D, rational{-1}) * M);
    CHECK(*a == *b);
    auto c = canon(D * pow(D, rational{-1}) * M);
    auto d = canon(pow(D, rational{-1}) * D * M);
    CHECK(*c == *d);
    CHECK(
        (D->as<AbstractTensor>() <
         pow(D, rational{-1})->as<AbstractTensor>()) !=
        (pow(D, rational{-1})->as<AbstractTensor>() < D->as<AbstractTensor>()));
  }
  SECTION("a power is not identified with its base by the network") {
    auto e = canon(D * pow(D, rational{-1}));
    REQUIRE(e->is<Product>());
    CHECK(e->as<Product>().factors().size() == 2);
    CHECK(canon(D * D)->hash_value() != e->hash_value());
  }
  SECTION("a lone power canonicalizes like a tensor") {
    auto p = pow(Dp, rational{-1});
    auto ref = pow(D, rational{-1});
    CHECK(!p->canonicalize());
    CHECK(!ref->canonicalize());
    CHECK(*p == *ref);

    auto s = pow(Dp, rational{-1}) - pow(D, rational{-1});
    simplify(s);
    CHECK(s->is_zero());

    auto t = ex<Tensor>(L"t", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"},
                        Symmetry::Antisymm);
    auto tp = ex<Tensor>(L"t", bra{L"i_2", L"i_1"}, ket{L"a_1", L"a_2"},
                         Symmetry::Antisymm);
    auto canon_with_phase = [](ExprPtr e) {
      auto bp = e->canonicalize();
      return bp ? bp * e : e;
    };
    // even exponent: the phase squares to +1
    auto even = canon_with_phase(pow(tp, rational{2}));
    CHECK(*even == *canon_with_phase(pow(t, rational{2})));
    // odd exponent: the phase survives
    auto odd = canon_with_phase(pow(tp, rational{3}));
    CHECK(*odd == *(ex<Constant>(-1) * canon_with_phase(pow(t, rational{3}))));

    auto s2 = pow(tp, rational{3}) + pow(t, rational{3});
    simplify(s2);
    CHECK(s2->is_zero());
  }
  SECTION("lexicographic canonicalization tells a power from its base") {
    // no cardinal labels, so that the order of the D factors is decided by
    // the tensor comparison
    auto lex_ctx = get_default_context();
    lex_ctx.set_cardinal_tensor_labels({});
    auto lex_ctx_resetter = set_scoped_default_context(lex_ctx);
    auto opts = CanonicalizeOptions::default_options().copy_and_set(
        CanonicalizationMethod::Lexicographic);
    auto X =
        pow(ex<Tensor>(L"D", bra{L"i_3"}, ket{L"a_3"}, dsym), rational{-1});
    auto Y = ex<Tensor>(L"D", bra{L"i_4"}, ket{L"a_4"}, dsym);
    auto Z = ex<Tensor>(L"t", bra{L"a_3", L"a_4"}, ket{L"i_3", L"i_4"});
    auto canon_lex = [&](ExprPtr e) {
      auto bp = e->canonicalize(opts);
      return bp ? bp * e : e;
    };
    auto A = canon_lex(X->clone() * Y->clone() * Z->clone());
    auto B = canon_lex(Y->clone() * X->clone() * Z->clone());
    CHECK(*A == *B);
    // rapid canonicalization of a Sum canonicalizes its summands
    // lexicographically and merges them
    auto diff = X->clone() * Y->clone() * Z->clone() -
                Y->clone() * X->clone() * Z->clone();
    diff->rapid_canonicalize();
    REQUIRE(diff->is<Sum>());
    CHECK(diff->as<Sum>().summands().empty());

    // two powers of one base differ only in the exponent
    auto Y2 =
        pow(ex<Tensor>(L"D", bra{L"i_4"}, ket{L"a_4"}, dsym), rational{2});
    auto A2 = canon_lex(X->clone() * Y2->clone() * Z->clone());
    auto B2 = canon_lex(Y2->clone() * X->clone() * Z->clone());
    CHECK(*A2 == *B2);
    auto diff2 = X->clone() * Y2->clone() * Z->clone() -
                 Y2->clone() * X->clone() * Z->clone();
    diff2->rapid_canonicalize();
    REQUIRE(diff2->is<Sum>());
    CHECK(diff2->as<Sum>().summands().empty());
  }
  SECTION("relabelled duplicates merge in a sum") {
    // == M D^-1 - M D^-1 == 0
    auto s = M * pow(D, rational{-1}) + Mp * pow(Dp, rational{-1});
    simplify(s);
    CHECK(s->is_zero());
  }
}
