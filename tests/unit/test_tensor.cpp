//
// Created by Eduard Valeyev on 3/23/18.
//

#include <catch2/catch_test_macros.hpp>

#include "catch2_sequant.hpp"

#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/density.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/hash.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/index_basis_registry.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/meta.hpp>
#include <SeQuant/core/op.hpp>
#include <SeQuant/core/slotted_index.hpp>
#include <SeQuant/core/utility/expr.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <SeQuant/core/utility/string.hpp>

#include <range/v3/algorithm/equal.hpp>
#include <range/v3/iterator/operations.hpp>

#include <algorithm>
#include <cstddef>
#include <functional>
#include <initializer_list>
#include <map>
#include <ranges>
#include <string>
#include <string_view>
#include <type_traits>
#include <vector>

// the `particle_symmetric` symmetry pack (column = Symm) is defined in
// catch2_sequant.hpp and shared across the MBPT test TUs
using namespace sequant::tests;

TEST_CASE("tensor", "[elements]") {
  using namespace sequant;

  SECTION("constructors") {
    REQUIRE_NOTHROW(Tensor{});
    auto t1 = Tensor{};
    REQUIRE(!t1);
    REQUIRE(t1.bra_rank() == 0);
    REQUIRE(t1.ket_rank() == 0);
    REQUIRE(t1.aux_rank() == 0);
    REQUIRE(t1.bra_net_rank() == 0);
    REQUIRE(t1.ket_net_rank() == 0);
    REQUIRE(t1.rank() == 0);
    REQUIRE(t1.symmetry() == Symmetry::Nonsymm);
    REQUIRE(t1.braket_symmetry() == BraKetSymmetry::Nonsymm);
    REQUIRE(t1.column_symmetry() == ColumnSymmetry::Nonsymm);
    REQUIRE(t1.label() == L"");

    REQUIRE_NOTHROW(Tensor(L"F", bra{L"i_1"}, ket{L"i_1"}));
    auto t2 = Tensor(L"F", bra{L"i_1"}, ket{L"i_1"});
    REQUIRE(t2);
    REQUIRE(t2.bra_rank() == 1);
    REQUIRE(t2.ket_rank() == 1);
    REQUIRE(t2.aux_rank() == 0);
    REQUIRE(t2.rank() == 1);
    REQUIRE(t2.const_braketaux().size() == 2);
    REQUIRE(t2.const_slots().size() == 2);
    REQUIRE(t2.num_slots() == 2);
    REQUIRE(t2.num_indices() == 2);
    REQUIRE(ranges::distance(t2.const_braketaux_indices().begin(),
                             t2.const_braketaux_indices().end()) == 2);
    REQUIRE(ranges::distance(t2.const_indices().begin(),
                             t2.const_indices().end()) == 2);
    REQUIRE(t2.symmetry() == Symmetry::Nonsymm);
    // programmatic ctor defaults are fixed and Context-independent: braket
    // symmetry derives from the default NonHermitian -> Nonsymm, and column
    // symmetry defaults to the safe Nonsymm (the Context's Symm default applies
    // only to deserialized tensors)
    REQUIRE(t2.braket_symmetry() == BraKetSymmetry::Nonsymm);
    REQUIRE(t2.column_symmetry() == ColumnSymmetry::Nonsymm);
    REQUIRE(t2.label() == L"F");

    // bra/kets of different rank
    REQUIRE_NOTHROW(Tensor(L"N", bra{L"i_1"}, ket{}, aux{L"a_1"}));
    auto t3 = Tensor(L"N", bra{L"i_1"}, ket{}, aux{L"a_1"});
    REQUIRE(t3);
    REQUIRE(t3.bra_rank() == 1);
    REQUIRE(t3.ket_rank() == 0);
    REQUIRE(t3.aux_rank() == 1);
    REQUIRE(t3.bra_net_rank() == 1);
    REQUIRE(t3.ket_net_rank() == 0);
    REQUIRE_THROWS(t3.rank());
    REQUIRE(t3.const_braketaux().size() == 2);
    REQUIRE(t3.const_slots().size() == 2);
    REQUIRE(t3.num_slots() == 2);
    REQUIRE(t3.num_indices() == 2);
    REQUIRE(ranges::distance(t3.const_braketaux_indices().begin(),
                             t3.const_braketaux_indices().end()) == 2);
    REQUIRE(ranges::distance(t3.const_indices().begin(),
                             t3.const_indices().end()) == 2);
    REQUIRE(t3.symmetry() == Symmetry::Nonsymm);
    REQUIRE(t3.braket_symmetry() == BraKetSymmetry::Nonsymm);
    REQUIRE(t3.column_symmetry() == ColumnSymmetry::Nonsymm);
    REQUIRE(t3.label() == L"N");

    // an explicit Symm bra/ket exchange is derivable only over a real basis
    REQUIRE_THROWS_AS(Tensor(L"g", bra{Index{L"i_1"}, Index{L"i_2"}},
                             ket{Index{L"i_3"}, Index{L"i_4"}},
                             aux{Index{L"i_5"}}, Symmetry::Nonsymm,
                             BraKetSymmetry::Symm, ColumnSymmetry::Nonsymm),
                      Exception);
    {
      auto real_basis = scoped_real_basis();
      REQUIRE_NOTHROW(Tensor(L"g", bra{Index{L"i_1"}, Index{L"i_2"}},
                             ket{Index{L"i_3"}, Index{L"i_4"}},
                             aux{Index{L"i_5"}}, Symmetry::Nonsymm,
                             BraKetSymmetry::Symm, ColumnSymmetry::Nonsymm));
      auto t4 = Tensor(L"g", bra{Index{L"i_1"}, Index{L"i_2"}},
                       ket{Index{L"i_3"}, Index{L"i_4"}}, aux{Index{L"i_5"}},
                       Symmetry::Nonsymm, BraKetSymmetry::Symm,
                       ColumnSymmetry::Nonsymm);
      REQUIRE(t4);
      REQUIRE(t4.bra_rank() == 2);
      REQUIRE(t4.ket_rank() == 2);
      REQUIRE(t4.aux_rank() == 1);
      REQUIRE(t4.rank() == 2);
      REQUIRE(ranges::size(t4.const_braketaux()) == 5);
      REQUIRE(ranges::size(t4.const_slots()) == 5);
      REQUIRE(t4.num_slots() == 5);
      REQUIRE(t4.symmetry() == Symmetry::Nonsymm);
      REQUIRE(t4.braket_symmetry() == BraKetSymmetry::Symm);
      REQUIRE(t4.column_symmetry() == ColumnSymmetry::Nonsymm);
      REQUIRE(t4.label() == L"g");
    }

    SECTION("null indices") {
      // null indices ok in asymmetric bra or ket
      REQUIRE_NOTHROW(Tensor(L"N", bra{L"i_2", L"", L"i_3"},
                             ket{L"", L"i_1", L""}, aux{}, particle_symmetric));
      REQUIRE_NOTHROW(Tensor(L"N", bra{L"", L"i_1", L""},
                             ket{L"i_2", L"", L"i_3"}, aux{},
                             particle_symmetric));

      REQUIRE_NOTHROW(
          Tensor(L"N", bra{L""}, ket{L"i_1"}, aux{}, particle_symmetric));
      Tensor t(L"N", bra{L""}, ket{L"i_1"}, aux{}, particle_symmetric);
      REQUIRE(t.bra_rank() == 0);
      REQUIRE(t.ket_rank() == 1);
      REQUIRE(t.bra_net_rank() == 0);
      REQUIRE(t.ket_net_rank() == 1);
      REQUIRE(t.num_slots() == 1);
      REQUIRE(t.num_indices() == 1);

      // in fact slots of asymmetric particle-symmetric tensors are kept in
      // canonical order
      REQUIRE(Tensor(L"N", bra{L""}, ket{L"i_1"}, aux{}, particle_symmetric) ==
              Tensor(L"N", bra{}, ket{L"i_1"}, aux{}, particle_symmetric));
      REQUIRE(Tensor(L"N", bra{L"i_2", L"", L"i_3"}, ket{L"", L"i_1", L""},
                     aux{}, particle_symmetric) ==
              Tensor(L"N", bra{L"i_2", L"i_3"}, ket{L"", L"", L"i_1"}, aux{},
                     particle_symmetric));
      REQUIRE(Tensor(L"N", bra{L"", L"i_1", L""}, ket{L"i_2", L"", L"i_3"},
                     aux{}, particle_symmetric) ==
              Tensor(L"N", bra{L"i_1", L"", L""}, ket{L"", L"i_2", L"i_3"},
                     aux{}, particle_symmetric));
      REQUIRE(
          Tensor(L"N", bra{L"", L"i_1", L"", L"i_4"},
                 ket{L"i_2", L"", L"i_3", L"i_5"}, aux{}, particle_symmetric) ==
          Tensor(L"N", bra{L"i_4", L"i_1", L"", L""},
                 ket{L"i_5", L"", L"i_2", L"i_3"}, aux{}, particle_symmetric));
      // in fact unnecessary null indices are dropped in canonicalization
      REQUIRE(
          Tensor(L"N", bra{L"", L"i_1", L"", L"i_4"},
                 ket{L"i_2", L"", L"i_3", L"i_5"}, aux{}, particle_symmetric) ==
          Tensor(L"N", bra{L"i_4", L"i_1"}, ket{L"i_5", L"", L"i_2", L"i_3"},
                 aux{}, particle_symmetric));
      Tensor t5(L"N", bra{L"", L"i_1", L"", L"i_4"},
                ket{L"i_2", L"", L"i_3", L"i_5"}, aux{}, particle_symmetric);
      REQUIRE(t5.bra_rank() == 2);
      REQUIRE(t5.bra_net_rank() == 2);
      REQUIRE(t5.bra()[0] == L"i_4");
      REQUIRE(t5.bra()[1] == L"i_1");
      REQUIRE(t5.ket_rank() == 4);
      REQUIRE(t5.ket_net_rank() == 3);
      REQUIRE(t5.ket()[0] == L"i_5");
      REQUIRE(t5.ket()[1].nonnull() == false);
      REQUIRE(t5.ket()[2] == L"i_2");
      REQUIRE(t5.ket()[3] == L"i_3");

      // but asymmetric particle-NONsymmetric tensors are kept in given order
      REQUIRE(Tensor(L"N", bra{L""}, ket{L"i_1"}, aux{}, Symmetry::Nonsymm,
                     BraKetSymmetry::Conjugate, ColumnSymmetry::Nonsymm) !=
              Tensor(L"N", bra{}, ket{L"i_1"}, aux{}, Symmetry::Nonsymm,
                     BraKetSymmetry::Conjugate, ColumnSymmetry::Nonsymm));
      REQUIRE(Tensor(L"N", bra{L"", L"i_1", L"", L"i_4"},
                     ket{L"i_2", L"", L"i_3", L"i_5"}, aux{}, Symmetry::Nonsymm,
                     BraKetSymmetry::Conjugate, ColumnSymmetry::Nonsymm) !=
              Tensor(L"N", bra{L"i_4", L"i_1", L"", L""},
                     ket{L"i_5", L"", L"i_2", L"i_3"}, aux{}, Symmetry::Nonsymm,
                     BraKetSymmetry::Conjugate, ColumnSymmetry::Nonsymm));
      Tensor t6(L"N", bra{L"", L"i_1", L"", L"i_4"},
                ket{L"i_2", L"", L"i_3", L"i_5"}, aux{}, Symmetry::Nonsymm,
                BraKetSymmetry::Conjugate, ColumnSymmetry::Nonsymm);
      REQUIRE(t6.bra_rank() == 4);
      REQUIRE(t6.bra_net_rank() == 2);
      REQUIRE(t6.bra()[0].nonnull() == false);
      REQUIRE(t6.bra()[1] == L"i_1");
      REQUIRE(t6.bra()[2].nonnull() == false);
      REQUIRE(t6.bra()[3] == L"i_4");
      REQUIRE(t6.ket_rank() == 4);
      REQUIRE(t6.ket_net_rank() == 3);
      REQUIRE(t6.ket()[0] == L"i_2");
      REQUIRE(t6.ket()[1].nonnull() == false);
      REQUIRE(t6.ket()[2] == L"i_3");
      REQUIRE(t6.ket()[3] == L"i_5");
      REQUIRE(t6.num_slots() == 8);
      REQUIRE(t6.num_indices() == 5);

      // check errors
      if (sequant::assert_behavior() == sequant::AssertBehavior::Throw) {
        // no null indices in antisymmetric bra or ket
        REQUIRE_THROWS_AS(
            Tensor(L"N", bra{L""}, ket{L"i_1"}, aux{}, Symmetry::Antisymm),
            sequant::Exception);
        REQUIRE_THROWS_AS(
            Tensor(L"N", bra{L"i_1"}, ket{L""}, aux{}, Symmetry::Antisymm),
            sequant::Exception);

        // no null indices in symmetric bra or ket
        REQUIRE_THROWS_AS(
            Tensor(L"N", bra{L""}, ket{L"i_1"}, aux{}, Symmetry::Symm),
            sequant::Exception);
        REQUIRE_THROWS_AS(
            Tensor(L"N", bra{L"i_1"}, ket{L""}, aux{}, Symmetry::Symm),
            sequant::Exception);

        // no paired null indices in asymmetric bra/ket
        REQUIRE_THROWS_AS(Tensor(L"N", bra{L"i_2", L""}, ket{L"i_1", L""},
                                 aux{}, Symmetry::Nonsymm),
                          sequant::Exception);

        // no unpaired null indices in asymmetric bra/ket
        REQUIRE_THROWS_AS(Tensor(L"N", bra{L"i_2"}, ket{L"i_1", L""}, aux{},
                                 Symmetry::Nonsymm),
                          sequant::Exception);
        REQUIRE_THROWS_AS(Tensor(L"N", bra{L"i_2", L""}, ket{L"i_1"}, aux{},
                                 Symmetry::Nonsymm),
                          sequant::Exception);

        // no null aux indices
        REQUIRE_THROWS_AS(Tensor(L"N", bra{L"i_1"}, ket{}, aux{L""}),
                          sequant::Exception);
      }
    }

    SECTION("duplicate indices") {
      // no duplicate indices allowed in bra, in ket, or in aux
      // but duplicates OK across the bundles
      REQUIRE_NOTHROW(Tensor(L"N", bra{L"i_1"}, ket{L"i_1"}, aux{L"i_2"}));
      // null indices are ignored in duplicate checks
      REQUIRE_NOTHROW(Tensor(L"N", bra{L"", L"", L"i_1"},
                             ket{L"i_1", L"i_2", L""}, aux{L"i_3"}));
      if (sequant::assert_behavior() == sequant::AssertBehavior::Throw) {
        REQUIRE_THROWS_AS(Tensor(L"N", bra{L"i_1", L"i_1"}, ket{}, aux{}),
                          sequant::Exception);
        REQUIRE_THROWS_AS(Tensor(L"N", bra{}, ket{L"i_1", L"i_1"}, aux{}),
                          sequant::Exception);
        REQUIRE_THROWS_AS(Tensor(L"N", bra{}, ket{}, aux{L"i_1", L"i_1"}),
                          sequant::Exception);
      }
    }
  }  // SECTION("constructors")

  SECTION("index transformation") {
    auto t = Tensor(L"g", bra{Index{L"i_1"}, Index{L"i_2"}},
                    ket{Index{L"i_3"}, Index{L"i_4"}}, aux{Index{L"i_5"}},
                    Symmetry::Antisymm);
    // index renaming preserves slot pointers
    const auto* slot_b0 = &(t.bra()[0]);
    const auto* slot_b1 = &(t.bra()[1]);
    const auto* slot_k0 = &(t.ket()[0]);
    const auto* slot_k1 = &(t.ket()[1]);
    const auto b0 = t.bra()[0];
    const auto b1 = t.bra()[1];
    std::map<Index, Index> idxmap = {{Index{L"i_1"}, Index{L"i_2"}},
                                     {Index{L"i_2"}, Index{L"i_1"}}};
    REQUIRE(t.transform_indices(idxmap));
    REQUIRE(slot_b0 == &(t.bra()[0]));
    REQUIRE(slot_b1 == &(t.bra()[1]));
    REQUIRE(slot_k0 == &(t.ket()[0]));
    REQUIRE(slot_k1 == &(t.ket()[1]));
    REQUIRE(b1 == t.bra()[0]);
    REQUIRE(b0 == t.bra()[1]);

    REQUIRE(t == Tensor(L"g", bra{Index{L"i_2"}, Index{L"i_1"}},
                        ket{Index{L"i_3"}, Index{L"i_4"}}, aux{Index{L"i_5"}},
                        Symmetry::Antisymm));
    // the swap is applied simultaneously, so applying it again undoes it
    REQUIRE(t.transform_indices(idxmap));
    REQUIRE(t == Tensor(L"g", bra{Index{L"i_1"}, Index{L"i_2"}},
                        ket{Index{L"i_3"}, Index{L"i_4"}}, aux{Index{L"i_5"}},
                        Symmetry::Antisymm));
    // nothing to replace
    REQUIRE(!t.transform_indices(
        std::map<Index, Index>{{Index{L"i_6"}, Index{L"i_7"}}}));

    SECTION("proto indices") {
      Tensor tensor = deserialize(L"g{i2,a1<i1>;a2<i2>,i1}")->as<Tensor>();

      const auto* slot_b0 = &(tensor.bra()[0]);
      const auto* slot_b1 = &(tensor.bra()[1]);
      const auto* slot_k0 = &(tensor.ket()[0]);
      const auto* slot_k1 = &(tensor.ket()[1]);

      // Swap columns of g
      std::map<Index, Index> idxmap = {
          {Index{L"i_2"}, Index{L"a_1", {L"i_1"}}},
          {Index{L"a_1", {L"i_1"}}, Index{L"i_2"}},
          {Index{L"a_2", {L"i_2"}}, Index{L"i_1"}},
          {Index{L"i_1"}, Index{L"a_2", {L"i_2"}}},
      };

      const Tensor expected =
          deserialize(L"g{a1<i1>,i2;i1,a2<i2>}")->as<Tensor>();
      tensor.transform_indices(idxmap);

      REQUIRE(tensor == expected);

      // verify slot stability
      REQUIRE(slot_b0 == &(tensor.bra()[0]));
      REQUIRE(slot_b1 == &(tensor.bra()[1]));
      REQUIRE(slot_k0 == &(tensor.ket()[0]));
      REQUIRE(slot_k1 == &(tensor.ket()[1]));
    }

    SECTION("protoindices of images") {
      const Tensor input = deserialize(L"g{a1<i1>,a3<i1>;i1,i2}")->as<Tensor>();

      // a_1<i_1> is replaced by its image, whose protoindex is in the map;
      // a_3<i_1> is not in the map, but a_3<i_3> is once its protoindex is
      // replaced
      std::map<Index, Index> idxmap = {
          {Index{L"i_1"}, Index{L"i_3"}},
          {Index{L"a_1", {L"i_1"}}, Index{L"a_2", {L"i_1"}}},
          {Index{L"a_3", {L"i_3"}}, Index{L"a_4", {L"i_1"}}},
      };

      // an image is not replaced further
      Tensor plain = input;
      REQUIRE(plain.transform_indices(idxmap));
      CHECK(plain == deserialize(L"g{a2<i1>,a4<i1>;i3,i2}")->as<Tensor>());

      const auto closed_map = replace_proto_indices_of_images(idxmap);
      CHECK(closed_map.at(Index{L"a_1", {L"i_1"}}) == Index{L"a_2", {L"i_3"}});
      CHECK(closed_map.at(Index{L"i_1"}) == Index{L"i_3"});

      Tensor closed = input;
      REQUIRE(closed.transform_indices(closed_map));
      CHECK(closed == deserialize(L"g{a2<i3>,a4<i3>;i3,i2}")->as<Tensor>());

      // the type-erased interface accepts maps other than container::map
      Tensor erased = input;
      REQUIRE(transform_indices(erased, closed_map));
      CHECK(erased == closed);
    }
  }  // SECTION("index transformation")

  SECTION("hash") {
    auto t1 = Tensor(L"F", bra{L"i_1"}, ket{L"i_2"});
    REQUIRE_NOTHROW(hash_value(t1));
    size_t t1_hash = hash_value(t1);

    auto t2 = Tensor(L"F", bra{L"i_2"}, ket{L"i_1"});
    REQUIRE_NOTHROW(hash_value(t2));
    size_t t2_hash = hash_value(t2);

    REQUIRE(t1_hash != t2_hash);

    auto t3 = Tensor(L"F", bra{L"i_2"}, ket{L"i_1"}, aux{L"i_3"});
    REQUIRE_NOTHROW(hash_value(t3));
    size_t t3_hash = hash_value(t3);
    REQUIRE(t2_hash != t3_hash);
    REQUIRE(t1_hash != t3_hash);

  }  // SECTION("hash")

  SECTION("latex") {
    auto t1 = Tensor(L"F", bra{L"i_1"}, ket{L"i_2"});
    auto t2 = Tensor(L"F", bra{L"i_1"}, ket{L"i_2"}, aux{L"i_3"});
    auto t3 = Tensor(L"F", bra{L"i_1"}, ket{L"i_2"}, aux{L"i_3", L"i_4"});
    auto t4 = Tensor(L"F", bra{Index(L"i_1", {L"i_5", L"i_6"}), Index{}},
                     ket{L"", L"i_2"}, aux{L"i_3", L"i_4"}, particle_symmetric);
    auto h1 = ex<Tensor>(L"F", bra{L"i_1"}, ket{L"i_2"}) *
              ex<FNOperator>(cre({L"i_1"}), ann({L"i_2"}));

    SECTION("default (brasub, naive) typesetting") {
      REQUIRE(to_latex(t1) == L"{F^{{i_2}}_{{i_1}}}");
      REQUIRE(to_latex(t2) == L"{F^{{i_2}}_{{i_1}}[{i_3}]}");
      REQUIRE(to_latex(t3) == L"{F^{{i_2}}_{{i_1}}[{i_3},{i_4}]}");
      REQUIRE(to_latex(t4) ==
              L"{F^{\\textvisiblespace{i_2}}_{{i_1^{{i_5}{i_6}}}"
              L"}[{i_3},{i_4}]}");
      REQUIRE(to_latex(h1) ==
              L"{{F^{{i_2}}_{{i_1}}}{\\tilde{a}^{{i_1}}_{{i_2}}}}");
    }

    SECTION("tensor typesetting") {
      Context ctx = get_default_context();
      REQUIRE(get_default_context().braket_slot_typesetting() ==
              BraKetSlotTypesetting::Naive);
      ctx.set(BraKetSlotTypesetting::TensorPackage);
      auto resetter = set_scoped_default_context(ctx);
      REQUIRE(get_default_context().braket_slot_typesetting() ==
              BraKetSlotTypesetting::TensorPackage);

      REQUIRE(to_latex(t1) == L"{\\tensor*{F}{*^{i_2}_{i_1}}}");
      REQUIRE(to_latex(t2) == L"{\\tensor*{F}{*^{i_2}_{i_1}}[{i_3}]}");
      REQUIRE(to_latex(t3) == L"{\\tensor*{F}{*^{i_2}_{i_1}}[{i_3},{i_4}]}");
      REQUIRE(
          to_latex(t4) ==
          L"{\\tensor*{F}{*^{}_{i_1^{{i_5}{i_6}}}*^{i_2}_{}}[{i_3},{i_4}]}");
      REQUIRE(to_latex(h1) ==
              L"{{\\tensor*{F}{*^{i_2}_{i_1}}}{\\tensor*{\\tilde{a}}{*^{i_1}_{"
              L"i_2}}}}");
    }

  }  // SECTION("latex")

  SECTION("adjoint") {
    auto f1 = Tensor(L"F", bra{L"i_1", L"i_2"}, ket{L"i_3", L"i_4"});
    REQUIRE_NOTHROW(f1.adjoint());
    // F is now non-Hermitian by default (braket Nonsymm), so its adjoint is
    // typeset with the dagger superscript
    REQUIRE(to_latex(f1) == L"{{F^{\\dagger}}^{{i_1}{i_2}}_{{i_3}{i_4}}}");

    auto t1 = Tensor(L"t", bra{L"a_1"}, ket{L"i_1"}, Symmetry::Nonsymm,
                     BraKetSymmetry::Nonsymm);
    REQUIRE_NOTHROW(t1.adjoint());
    REQUIRE(to_latex(t1) == L"{{t^{\\dagger}}^{{a_1}}_{{i_1}}}");
    REQUIRE(t1.adjoint() == 1);
    REQUIRE(to_latex(t1) == L"{t^{{i_1}}_{{a_1}}}");

    auto h1 = ex<Tensor>(L"F", bra{L"i_1"}, ket{L"i_2"}) *
              ex<FNOperator>(cre{L"i_1"}, ann{L"i_2"});
    h1 = adjoint(h1);
    REQUIRE(to_latex(h1) ==
            L"{{\\tilde{a}^{{i_2}}_{{i_1}}}{{F^{\\dagger}}^{{i_1}}_{{i_2}}}}");
    h1 = adjoint(h1);
    REQUIRE(to_latex(h1) ==
            L"{{F^{{i_2}}_{{i_1}}}{\\tilde{a}^{{i_1}}_{{i_2}}}}");

  }  // SECTION("adjoint")

  SECTION("is_kronecker_equivalent") {
    const Index i1(L"i_1"), i2(L"i_2");
    // symmetric protoindices are kept sorted, ordered ones as given
    const Index a1(L"a_1", {i2, i1}), a2(L"a_2", {i1, i2}, false),
        a3(L"a_3", {i2, i1}, false);
    REQUIRE(is_kronecker_equivalent(a1, a2));
    REQUIRE(!is_kronecker_equivalent(a1, a3));
    REQUIRE(!is_kronecker_equivalent(a2, a3));
    // an index in a non-orthonormal basis overlaps, never identifies
    REQUIRE(is_kronecker_equivalent(
        a1, Index(IndexBasis{a1.space(), 1}, 1, {i2, i1})));
    auto registry = std::make_shared<IndexBasisRegistry>(
        *get_default_context().index_basis_registry());
    registry->add(L"ã", a1.space(), 1, {.metric = IndexBasisMetric::General});
    const IndexBasis general = registry->retrieve(L"ã");
    Context ctx = get_default_context();
    ctx.set(registry);
    auto scoped = set_scoped_default_context(ctx);
    const Index a1g(general, 1, {i2, i1}), a2g(general, 2, {i2, i1});
    REQUIRE(!is_kronecker_equivalent(a1g, a2g));
    REQUIRE(!is_kronecker_equivalent(a1, a1g));
  }
}

TEST_CASE("tensor_hermiticity", "[elements]") {
  using namespace sequant;

  SECTION("field<->hermiticity helpers") {
    REQUIRE(to_braket_symmetry(Hermiticity::Hermitian, Field::Real) ==
            BraKetSymmetry::Symm);
    REQUIRE(to_braket_symmetry(Hermiticity::Hermitian, Field::Complex) ==
            BraKetSymmetry::Conjugate);
    REQUIRE(to_braket_symmetry(Hermiticity::NonHermitian, Field::Real) ==
            BraKetSymmetry::Nonsymm);
    REQUIRE(to_braket_symmetry(Hermiticity::NonHermitian, Field::Complex) ==
            BraKetSymmetry::Nonsymm);
    // signed derivations
    using CP = ConjugationParity;
    REQUIRE(to_braket_symmetry(Hermiticity::AntiHermitian, Field::Real) ==
            BraKetSymmetry::Antisymm);
    REQUIRE(to_braket_symmetry(Hermiticity::AntiHermitian, Field::Complex) ==
            BraKetSymmetry::AntiConjugate);
    REQUIRE(to_braket_symmetry(Hermiticity::Hermitian, CP::Odd, Field::Real) ==
            BraKetSymmetry::Antisymm);
    REQUIRE(to_braket_symmetry(Hermiticity::AntiHermitian, CP::Odd,
                               Field::Real) == BraKetSymmetry::Symm);
    REQUIRE(to_braket_symmetry(Hermiticity::Hermitian, CP::None, Field::Real) ==
            BraKetSymmetry::Conjugate);
    REQUIRE(to_braket_symmetry(Hermiticity::Hermitian, CP::Odd,
                               Field::Complex) == BraKetSymmetry::Conjugate);
    REQUIRE(to_conjugation_symmetry(CP::Even, Field::Real) ==
            ConjugationSymmetry::Symm);
    REQUIRE(to_conjugation_symmetry(CP::Odd, Field::Real) ==
            ConjugationSymmetry::Antisymm);
    REQUIRE(to_conjugation_symmetry(CP::None, Field::Real) ==
            ConjugationSymmetry::Nonsymm);
    REQUIRE(to_conjugation_symmetry(CP::Even, Field::Complex) ==
            ConjugationSymmetry::Nonsymm);
    REQUIRE(to_hermiticity(BraKetSymmetry::Antisymm) ==
            Hermiticity::AntiHermitian);
    REQUIRE(to_hermiticity(BraKetSymmetry::Antisymm, CP::Odd) ==
            Hermiticity::Hermitian);
    REQUIRE(to_hermiticity(BraKetSymmetry::Symm, CP::Odd) ==
            Hermiticity::AntiHermitian);
    REQUIRE(to_hermiticity(BraKetSymmetry::AntiConjugate) ==
            Hermiticity::AntiHermitian);
    REQUIRE(braket_swap_sign(BraKetSymmetry::Antisymm) == -1);
    REQUIRE_FALSE(braket_swap_sign(BraKetSymmetry::Conjugate).has_value());
    REQUIRE(braket_conjugate_swap_sign(BraKetSymmetry::AntiConjugate) == -1);
    REQUIRE(conjugation_sign(ConjugationSymmetry::Antisymm) == -1);
    REQUIRE(braket_swap_sign(BraKetSymmetry::Symm) == 1);
    REQUIRE_FALSE(braket_swap_sign(BraKetSymmetry::Nonsymm).has_value());
    REQUIRE(braket_conjugate_swap_sign(BraKetSymmetry::Conjugate) == 1);
    REQUIRE(conjugation_sign(ConjugationSymmetry::Symm) == 1);

    REQUIRE(to_hermiticity(BraKetSymmetry::Symm) == Hermiticity::Hermitian);
    REQUIRE(to_hermiticity(BraKetSymmetry::Conjugate) ==
            Hermiticity::Hermitian);
    REQUIRE(to_hermiticity(BraKetSymmetry::Nonsymm) ==
            Hermiticity::NonHermitian);

    REQUIRE(to_conjugation_parity(BraKetSymmetry::Conjugate, Field::Real) ==
            CP::None);
    REQUIRE(to_conjugation_parity(BraKetSymmetry::AntiConjugate, Field::Real) ==
            CP::None);
    REQUIRE(to_conjugation_parity(BraKetSymmetry::Conjugate, Field::Complex) ==
            CP::Even);
    REQUIRE(to_conjugation_parity(BraKetSymmetry::Symm, Field::Real) ==
            CP::Even);
  }

  SECTION("braket_symmetry is derived from Hermiticity + base_field") {
    // an index whose space is forced to a given Field (field is non-identity
    // IndexSpace metadata, so the index still denotes the same space)
    auto idx = [](std::wstring_view label, Field f) {
      Index i{label};
      IndexSpace space = i.space();
      space.field(f);
      return Index(space, i.ordinal());
    };
    // an explicitly non-Hermitian tensor is bra-ket nonsymmetric regardless of
    // the field
    {
      auto t = Tensor(L"t", bra{idx(L"i_1", Field::Real)},
                      ket{idx(L"a_1", Field::Real)}, Symmetry::Nonsymm,
                      Hermiticity::NonHermitian);
      REQUIRE(t.hermiticity() == Hermiticity::NonHermitian);
      REQUIRE(t.braket_symmetry() == BraKetSymmetry::Nonsymm);
    }
    // a Hermitian tensor over real spaces is bra-ket Symm ...
    {
      auto g = Tensor(L"g", bra{idx(L"i_1", Field::Real)},
                      ket{idx(L"i_2", Field::Real)}, Symmetry::Nonsymm,
                      Hermiticity::Hermitian);
      REQUIRE(g.hermiticity() == Hermiticity::Hermitian);
      REQUIRE(g.base_field() == Field::Real);
      REQUIRE(g.braket_symmetry() == BraKetSymmetry::Symm);
    }
    // ... and bra-ket Conjugate over complex spaces (the default)
    {
      auto g = Tensor(L"g", bra{idx(L"i_1", Field::Complex)},
                      ket{idx(L"i_2", Field::Complex)}, Symmetry::Nonsymm,
                      Hermiticity::Hermitian);
      REQUIRE(g.base_field() == Field::Complex);
      REQUIRE(g.braket_symmetry() == BraKetSymmetry::Conjugate);
    }
    // base_field ORs the spaces: any complex space makes the tensor complex
    {
      auto g = Tensor(L"g", bra{idx(L"i_1", Field::Real)},
                      ket{idx(L"i_2", Field::Complex)}, Symmetry::Nonsymm,
                      Hermiticity::Hermitian);
      REQUIRE(g.base_field() == Field::Complex);
      REQUIRE(g.braket_symmetry() == BraKetSymmetry::Conjugate);
    }
    // AntiHermitian over a real field derives the signed Antisymm state (its
    // even-parity default: T{q;p} = -T{p;q})
    {
      auto w = Tensor(L"w", bra{idx(L"i_1", Field::Real)},
                      ket{idx(L"i_2", Field::Real)}, Symmetry::Nonsymm,
                      Hermiticity::AntiHermitian);
      REQUIRE(w.hermiticity() == Hermiticity::AntiHermitian);
      REQUIRE(w.braket_symmetry() == BraKetSymmetry::Antisymm);
    }
  }

  SECTION("legacy BraKetSymmetry ctor back-fills Hermiticity") {
    // Symm is what a Hermitian tensor derives over a real basis; over the
    // default complex basis, where the exchange conjugates, it is refused
    REQUIRE_THROWS_AS(Tensor(L"g", bra{L"i_1"}, ket{L"i_2"}, Symmetry::Nonsymm,
                             BraKetSymmetry::Symm),
                      Exception);
    {
      auto real_basis = scoped_real_basis();
      auto g = Tensor(L"g", bra{L"i_1"}, ket{L"i_2"}, Symmetry::Nonsymm,
                      BraKetSymmetry::Symm);
      REQUIRE(g.braket_symmetry() == BraKetSymmetry::Symm);
      REQUIRE(g.hermiticity() == Hermiticity::Hermitian);
    }
    auto t = Tensor(L"t", bra{L"i_1"}, ket{L"a_1"}, Symmetry::Nonsymm,
                    BraKetSymmetry::Nonsymm);
    REQUIRE(t.hermiticity() == Hermiticity::NonHermitian);
  }

  // The payoff: over real spaces a Hermitian integral is bra<->ket symmetric,
  // so g_{i1}^{i2} and the bra<->ket-swapped g_{i2}^{i1} canonicalize to the
  // same tensor and cancel; over complex spaces (Conjugate) they do not.
  SECTION("bra-ket-symmetric integral collapses swapped contraction") {
    auto idx = [](std::wstring_view label, Field f) {
      Index i{label};
      IndexSpace space = i.space();
      space.field(f);
      return Index(space, i.ordinal());
    };
    auto make_diff = [&idx](Field f) {
      auto a = ex<Tensor>(L"g", bra{idx(L"i_1", f)}, ket{idx(L"i_2", f)},
                          Symmetry::Nonsymm, Hermiticity::Hermitian,
                          ColumnSymmetry::Symm);
      auto b = ex<Tensor>(L"g", bra{idx(L"i_2", f)}, ket{idx(L"i_1", f)},
                          Symmetry::Nonsymm, Hermiticity::Hermitian,
                          ColumnSymmetry::Symm);
      ExprPtr diff = a - b;
      simplify(diff);
      return diff;
    };

    // real spaces -> Symm -> the swapped copies are equal and cancel
    REQUIRE(make_diff(Field::Real) == ex<Constant>(0));
    // complex spaces -> Conjugate -> the two orientations remain distinct
    REQUIRE_FALSE(make_diff(Field::Complex) == ex<Constant>(0));
  }

  SECTION("braket and hermiticity must agree when both are given") {
    // the two spell the same underlying trait, so a contradicting pair is a
    // caller error rather than something to silently resolve one way (over a
    // real basis, where Symm by itself is derivable)
    {
      auto real_basis = scoped_real_basis();
      REQUIRE_THROWS_AS(
          Tensor(L"g", bra{L"i_1"}, ket{L"a_1"},
                 TensorSymmetries{.braket = BraKetSymmetry::Symm,
                                  .hermiticity = Hermiticity::NonHermitian}),
          Exception);
    }
    // AntiHermitian over the default (complex) field derives AntiConjugate;
    // pinning it alongside its correctly-derived braket symmetry stays legal
    REQUIRE_NOTHROW(
        Tensor(L"g", bra{L"i_1"}, ket{L"a_1"},
               TensorSymmetries{.braket = BraKetSymmetry::AntiConjugate,
                                .hermiticity = Hermiticity::AntiHermitian}));
  }

  SECTION("programmatic ctor defaults are Context-independent") {
    // The Context's default symmetries govern *deserialization* only (see
    // test_parse). A programmatic Tensor ctor always resolves unspecified
    // attributes against fixed library defaults -- fully non-symmetric /
    // non-Hermitian -- regardless of the active Context. Set the Context
    // defaults to non-default values and confirm they are ignored here.
    auto ctx = get_default_context();
    ctx.set(Symmetry::Antisymm)
        .set(Hermiticity::Hermitian)
        .set(ColumnSymmetry::Symm);
    auto resetter = set_scoped_default_context(ctx);

    auto g = Tensor(L"g", bra{L"i_1", L"i_2"}, ket{L"i_3", L"i_4"});
    REQUIRE(g.symmetry() == Symmetry::Nonsymm);
    REQUIRE(g.hermiticity() == Hermiticity::NonHermitian);
    REQUIRE(g.column_symmetry() == ColumnSymmetry::Nonsymm);
    REQUIRE(g.braket_symmetry() ==
            to_braket_symmetry(Hermiticity::NonHermitian, g.base_field()));

    // explicitly-specified symmetries override the fixed defaults
    auto t = Tensor(L"t", bra{L"a_1"}, ket{L"i_1"}, Symmetry::Nonsymm,
                    BraKetSymmetry::Nonsymm, ColumnSymmetry::Symm);
    REQUIRE(t.braket_symmetry() == BraKetSymmetry::Nonsymm);
    REQUIRE(t.hermiticity() == Hermiticity::NonHermitian);
    REQUIRE(t.column_symmetry() == ColumnSymmetry::Symm);
  }

  SECTION("(anti)symmetric bra/ket implies column symmetry") {
    // the implication holds for ordinary tensors too, not just the reserved
    // (anti)symmetrizers: an unspecified column symmetry is supplied, ...
    for (auto s : {Symmetry::Symm, Symmetry::Antisymm}) {
      REQUIRE(Tensor(L"t", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"},
                     TensorSymmetries{.perm = s})
                  .column_symmetry() == ColumnSymmetry::Symm);
      // ... while a spelled-out one that contradicts it is rejected rather
      // than silently promoted
      REQUIRE_THROWS_AS(
          Tensor(
              L"t", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"},
              TensorSymmetries{.perm = s, .column = ColumnSymmetry::Nonsymm}),
          Exception);
    }
    // a Nonsymm bra/ket implies nothing, so an explicit Nonsymm column stands
    REQUIRE(Tensor(L"t", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"},
                   TensorSymmetries{.perm = Symmetry::Nonsymm,
                                    .column = ColumnSymmetry::Nonsymm})
                .column_symmetry() == ColumnSymmetry::Nonsymm);
  }
}

TEST_CASE("(anti)symmetrizer factories", "[elements]") {
  using namespace sequant;

  SECTION("defining symmetries") {
    const auto S = make_symmetrizer(bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"});
    REQUIRE(S->as<Tensor>().label() == reserved::symm_label());
    REQUIRE(S->as<Tensor>().symmetry() == Symmetry::Nonsymm);
    REQUIRE(S->as<Tensor>().braket_symmetry() == BraKetSymmetry::Nonsymm);
    REQUIRE(S->as<Tensor>().column_symmetry() == ColumnSymmetry::Symm);

    const auto A =
        make_antisymmetrizer(bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"});
    REQUIRE(A->as<Tensor>().label() == reserved::antisymm_label());
    REQUIRE(A->as<Tensor>().symmetry() == Symmetry::Antisymm);
    REQUIRE(A->as<Tensor>().braket_symmetry() == BraKetSymmetry::Nonsymm);
    REQUIRE(A->as<Tensor>().column_symmetry() == ColumnSymmetry::Symm);

    // the factories agree with what the deserializer produces
    REQUIRE(*S == *deserialize<ExprPtr>(L"Ŝ{i_1,i_2;a_1,a_2}"));
    REQUIRE(*A == *deserialize<ExprPtr>(L"Â{i_1,i_2;a_1,a_2}"));

    // ... and with the aux-index overloads
    REQUIRE_NOTHROW(make_symmetrizer(bra{L"i_1"}, ket{L"a_1"}, aux{L"x_1"}));
    REQUIRE_NOTHROW(
        make_antisymmetrizer(bra{L"i_1"}, ket{L"a_1"}, aux{L"x_1"}));
  }

  SECTION("ctor rejects contradicting symmetries") {
    // braket symmetry, like column symmetry below, is a defining property of a
    // reserved (anti)symmetrizer, not a free parameter (over a real basis,
    // where Symm by itself is derivable)
    {
      auto real_basis = scoped_real_basis();
      REQUIRE_THROWS_AS(
          Tensor(reserved::symm_label(), bra{L"i_1", L"i_2"},
                 ket{L"a_1", L"a_2"},
                 TensorSymmetries{.braket = BraKetSymmetry::Symm}),
          Exception);
    }
    REQUIRE_THROWS_AS(
        Tensor(reserved::symm_label(), bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"},
               TensorSymmetries{.column = ColumnSymmetry::Nonsymm}),
        Exception);
    // ... and Â is rejected too: Antisymm bra/ket permutational symmetry
    // implies column symmetry for any tensor, reserved or not, so a spelled-out
    // Nonsymm column contradicts the request either way
    REQUIRE_THROWS_AS(
        Tensor(reserved::antisymm_label(), bra{L"i_1", L"i_2"},
               ket{L"a_1", L"a_2"},
               TensorSymmetries{.perm = Symmetry::Antisymm,
                                .column = ColumnSymmetry::Nonsymm}),
        Exception);
    REQUIRE_THROWS_AS(
        Tensor(reserved::antisymm_label(), bra{L"i_1", L"i_2"},
               ket{L"a_1", L"a_2"},
               TensorSymmetries{.perm = Symmetry::Nonsymm,
                                .column = ColumnSymmetry::Nonsymm}),
        Exception);

    // the defining bra/ket permutational symmetry is likewise not a free
    // parameter: Ŝ symmetrizes the {bra,ket} columns (so it is perm-Nonsymm),
    // Â additionally antisymmetrizes within bra and within ket
    REQUIRE_THROWS_AS(
        Tensor(reserved::symm_label(), bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"},
               TensorSymmetries{.perm = Symmetry::Antisymm}),
        Exception);
    REQUIRE_THROWS_AS(
        Tensor(reserved::antisymm_label(), bra{L"i_1", L"i_2"},
               ket{L"a_1", L"a_2"}, TensorSymmetries{.perm = Symmetry::Symm}),
        Exception);
    // an unspecified perm symmetry is supplied, as for column symmetry
    REQUIRE(Tensor(reserved::antisymm_label(), bra{L"i_1", L"i_2"},
                   ket{L"a_1", L"a_2"})
                .symmetry() == Symmetry::Antisymm);

    // an *unspecified* column symmetry is silently supplied, so that the
    // library's Context-independent column default (Nonsymm) does not produce
    // a symmetrizer that differs from the deserialized one
    const auto S = Tensor(reserved::symm_label(), bra{L"i_1", L"i_2"},
                          ket{L"a_1", L"a_2"});
    REQUIRE(S.column_symmetry() == ColumnSymmetry::Symm);
    REQUIRE(S == make_symmetrizer(bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"})
                     ->as<Tensor>());
  }
}

TEST_CASE("density labels", "[elements]") {
  using namespace sequant;

  SECTION("ctors reject a density without its defining symmetries") {
    for (const auto& label : reserved::density_labels()) {
      CAPTURE(toUtf8(label));
      REQUIRE_THROWS_AS(ex<Tensor>(label, bra{L"i_1"}, ket{L"i_2"}), Exception);
      REQUIRE_THROWS_AS(
          ex<Tensor>(label, bra{L"i_1", L"i_3"}, ket{L"i_2", L"i_4"},
                     Symmetry::Nonsymm, Hermiticity::NonHermitian,
                     ColumnSymmetry::Symm),
          Exception);
      REQUIRE_THROWS_AS(
          ex<Tensor>(label, bra{L"i_1", L"i_3"}, ket{L"i_2", L"i_4"},
                     Symmetry::Symm, Hermiticity::Hermitian,
                     ColumnSymmetry::Symm),
          Exception);
      // the bra-ket symmetry is pinned too: Hermitian derives Conjugate over
      // the (default) complex field, not Symm
      REQUIRE_THROWS_AS(
          Tensor(label, bra{L"i_1"}, ket{L"i_2"}, aux{},
                 TensorSymmetries{.braket = BraKetSymmetry::Symm,
                                  .column = ColumnSymmetry::Symm}),
          Exception);
      // ... but accept one that has them, which is what the factory builds
      const auto syms = density::symmetries(label, 1);
      REQUIRE(*ex<Tensor>(label, bra{L"i_1"}, ket{L"i_2"}, syms) ==
              *density::make_density(label, bra{L"i_1"}, ket{L"i_2"}));
      // an aux-only tensor (e.g. an export layout) is not a density
      REQUIRE_NOTHROW(Tensor(label, bra{}, ket{}, aux{L"i_1", L"i_2"}));
    }
    // the error says what is expected and how to build it
    REQUIRE_THROWS_WITH(
        ex<Tensor>(reserved::rdm_label(), bra{L"i_1"}, ket{L"i_2"}),
        "Tensor: γ is a reserved density label; a rank-1 γ must have equal bra "
        "and ket ranks, no aux indices and be perm-nonsymmetric, Hermitian "
        "(bra-ket symmetric over a real field, conjugate over a complex one) "
        "and column-symmetric; build it with density::make_rdm "
        "(SeQuant/core/density.hpp)");
    // a multi-body spin-orbital density is antisymmetric, or nonsymmetric as a
    // spin component (what spin tracing produces); a spin-free one is
    // nonsymmetric
    for (const auto& label : {reserved::rdm_label(), reserved::hole_rdm_label(),
                              reserved::cumulant_label()}) {
      CAPTURE(toUtf8(label));
      REQUIRE_NOTHROW(ex<Tensor>(label, bra{L"i_1", L"i_3"},
                                 ket{L"i_2", L"i_4"}, density::rdm_symmetries));
    }
    REQUIRE_THROWS_AS(
        ex<Tensor>(reserved::spinfree_rdm_label(), bra{L"i_1", L"i_3"},
                   ket{L"i_2", L"i_4"}, density::cumulant_symmetries),
        Exception);
  }

  SECTION("a rank-1 density's permutational symmetry is immaterial") {
    // the perm symmetry of a rank-1 tensor is void, so a spelled-out one is
    // accepted and normalized away rather than rejected: the γ{u1;u2}:A of
    // old inputs still parses, and equals the factory's γ
    const auto gamma = density::make_rdm(Index(L"i_1"), Index(L"i_2"));
    REQUIRE(*deserialize<ExprPtr>(L"γ{i_1;i_2}:A") == *gamma);
    REQUIRE(*deserialize<ExprPtr>(L"γ{i_1;i_2}:S") == *gamma);
    REQUIRE(*ex<Tensor>(reserved::rdm_label(), bra{L"i_1"}, ket{L"i_2"},
                        TensorSymmetries{.perm = Symmetry::Antisymm,
                                         .hermiticity = Hermiticity::Hermitian,
                                         .column = ColumnSymmetry::Symm}) ==
            *gamma);
    // the other defining symmetries are still required
    REQUIRE_THROWS_AS(deserialize<ExprPtr>(L"γ{i_1;i_2}:A-N-S"), Exception);
  }

  SECTION("relabeling a tensor to a density label checks its symmetries") {
    auto h = Tensor(L"h", bra{L"i_1"}, ket{L"i_2"});
    REQUIRE_THROWS_AS(h.set_label(reserved::rdm_label()), Exception);
    auto gamma = density::make_rdm(Index(L"i_1"), Index(L"i_2"))->as<Tensor>();
    REQUIRE_NOTHROW(gamma.set_label(reserved::hole_rdm_label()));
    REQUIRE(gamma ==
            density::make_hole_rdm(Index(L"i_1"), Index(L"i_2"))->as<Tensor>());
    REQUIRE_NOTHROW(gamma.set_label(L"h"));
  }

  SECTION("deserialization gives a density its defining symmetries") {
    // bra = annihilators = the first index group
    REQUIRE(*deserialize<ExprPtr>(L"γ{i_1;i_2}") ==
            *density::make_rdm(Index(L"i_1"), Index(L"i_2")));
    REQUIRE(*deserialize<ExprPtr>(L"η{i_1;i_2}") ==
            *density::make_hole_rdm(Index(L"i_1"), Index(L"i_2")));
    REQUIRE(*deserialize<ExprPtr>(L"κ{i_1,i_3;i_2,i_4}") ==
            *density::make_cumulant(bra{L"i_1", L"i_3"}, ket{L"i_2", L"i_4"}));
    REQUIRE(*deserialize<ExprPtr>(L"Γ{i_1,i_3;i_2,i_4}") ==
            *density::make_density(reserved::spinfree_rdm_label(),
                                   bra{L"i_1", L"i_3"}, ket{L"i_2", L"i_4"}));
    // a spelled-out symmetry may restate the defining one ...
    REQUIRE(*deserialize<ExprPtr>(L"κ{i_1,i_3;i_2,i_4}:A-C-S") ==
            *deserialize<ExprPtr>(L"κ{i_1,i_3;i_2,i_4}"));
    // ... or spell a multi-body spin component ...
    REQUIRE(deserialize<ExprPtr>(L"κ{i_1,i_3;i_2,i_4}:N")
                ->as<Tensor>()
                .symmetry() == Symmetry::Nonsymm);
    // ... but not contradict it
    REQUIRE_THROWS_AS(deserialize<ExprPtr>(L"κ{i_1,i_3;i_2,i_4}:S"), Exception);
    REQUIRE_THROWS_AS(deserialize<ExprPtr>(L"γ{i_1;i_2}:N-N-S"), Exception);
    REQUIRE_THROWS_AS(deserialize<ExprPtr>(L"γ{i_1;i_2}:N-S-S"), Exception);
    REQUIRE_THROWS_AS(deserialize<ExprPtr>(L"η{i_1;i_2}:N-H-N"), Exception);
    // ... and a factory-built density round-trips
    for (const auto& d :
         {density::make_rdm(Index(L"i_1"), Index(L"i_2")),
          density::make_cumulant(bra{L"i_1", L"i_3"}, ket{L"i_2", L"i_4"})})
      REQUIRE(*deserialize<ExprPtr>(serialize(d)) == *d);
  }
}

TEST_CASE("overlap and Kronecker delta labels", "[elements]") {
  using namespace sequant;

  // an overlap or Kronecker delta is an identity between two indices
  for (const auto& label :
       {reserved::overlap_label(), reserved::kronecker_label()}) {
    CAPTURE(toUtf8(label));
    REQUIRE_NOTHROW(Tensor(label, bra{L"i_1"}, ket{L"i_2"}));
    REQUIRE_THROWS_AS(Tensor(label, bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"}),
                      Exception);
    REQUIRE_THROWS_AS(Tensor(label, bra{}, ket{L"i_1"}), Exception);
    REQUIRE_THROWS_AS(Tensor(label, bra{L"i_1"}, ket{}), Exception);
    REQUIRE_THROWS_AS(Tensor(label, bra{L"i_1"}, ket{L"i_2"}, aux{L"x_1"}),
                      Exception);

    // also when relabeled to one
    auto t = Tensor(L"t", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"});
    REQUIRE_THROWS_AS(t.set_label(label), Exception);
    REQUIRE(t.label() == L"t");
    auto f = Tensor(L"f", bra{L"i_1"}, ket{L"i_2"});
    REQUIRE_NOTHROW(f.set_label(label));
  }
}

TEST_CASE("Kronecker delta over a complex basis", "[elements][conjugate]") {
  using namespace sequant;

  // a Kronecker delta is a real array in any basis, so it is bra-ket
  // symmetric over the default complex spaces
  const Index i1(L"i_1"), i2(L"i_2");
  REQUIRE(i1.basis().field() == Field::Complex);
  const auto delta_ptr = make_kronecker(i1, i2);
  const auto& delta = delta_ptr->as<Tensor>();
  REQUIRE(delta.braket_symmetry() == BraKetSymmetry::Symm);
  REQUIRE(delta.hermiticity() == Hermiticity::Hermitian);
  REQUIRE(delta == deserialize(L"δ{i_1;i_2}")->as<Tensor>());

  const TensorSymmetries symm{.perm = Symmetry::Nonsymm,
                              .braket = BraKetSymmetry::Symm,
                              .column = ColumnSymmetry::Symm};
  // a state mark on the label does not hide the delta
  for (const auto label : {L"δ꙳", L"δ⁺"}) {
    CAPTURE(toUtf8(label));
    Tensor marked(label, bra{i1}, ket{i2}, symm);
    REQUIRE(marked.label() == reserved::kronecker_label());
    REQUIRE(marked.braket_symmetry() == BraKetSymmetry::Symm);
    REQUIRE(marked.conjugation_symmetry() == delta.conjugation_symmetry());
  }

  // relabeling to or from the delta resolves the symmetries anew
  Tensor h(L"h", bra{i1}, ket{i2},
           TensorSymmetries{.perm = Symmetry::Nonsymm,
                            .hermiticity = Hermiticity::Hermitian,
                            .column = ColumnSymmetry::Symm});
  REQUIRE(h.braket_symmetry() == BraKetSymmetry::Conjugate);
  h.set_label(std::wstring(reserved::kronecker_label()));
  REQUIRE(h == delta);
  Tensor g = delta;
  g.set_label(L"g");
  REQUIRE(g.braket_symmetry() == BraKetSymmetry::Conjugate);
  REQUIRE(g.conjugation_symmetry() ==
          Tensor(L"g", bra{i1}, ket{i2},
                 TensorSymmetries{.perm = Symmetry::Nonsymm,
                                  .hermiticity = Hermiticity::Hermitian,
                                  .column = ColumnSymmetry::Symm})
              .conjugation_symmetry());
}

TEST_CASE("tensor_conjugation", "[elements][conjugate]") {
  using namespace sequant;

  // for a tensor of indefinite parity the K-conjugated state is a first-class
  // atom (no slot reordering), spelled after the label

  auto t =
      Tensor(L"t", bra{L"i_1"}, ket{L"a_1"},
             TensorSymmetries{.braket = BraKetSymmetry::Conjugate,
                              .conjugation_parity = ConjugationParity::None,
                              .column = ColumnSymmetry::Symm});

  SECTION("toggle, identity, ordering") {
    REQUIRE(!t.kconjugated());
    const auto h0 = t.hash_value();
    const auto latex0 = t.to_latex();

    Tensor tc{t};
    REQUIRE(tc.kconjugate() == 1);
    REQUIRE(tc.kconjugated());
    REQUIRE(tc.hash_value() != h0);  // conj is first-class identity
    REQUIRE(!(t == tc));             // not equal to the bare tensor
    REQUIRE(t < tc);                 // T orders before conj(T)
    REQUIRE(tc.to_latex().find(L"^{*}") != std::wstring::npos);
    REQUIRE(latex0.find(L"^{*}") == std::wstring::npos);

    // toggling back restores everything bit-for-bit
    REQUIRE(tc.kconjugate() == 1);
    REQUIRE(!tc.kconjugated());
    REQUIRE(tc.hash_value() == h0);
    REQUIRE(t == tc);
  }

  SECTION("clone preserves the state") {
    Tensor tc{t};
    REQUIRE(tc.kconjugate() == 1);
    auto cloned = tc.clone();
    REQUIRE(cloned->as<Tensor>().kconjugated());
    REQUIRE(cloned->as<Tensor>() == tc);
  }

  SECTION("serialization spells label꙳") {
    Tensor tc{t};
    REQUIRE(tc.kconjugate() == 1);
    auto s = serialize(tc);
    REQUIRE(s.find(L"t꙳{") == 0);  // mark directly after the label
    REQUIRE(serialize(Tensor{t}).find(L"꙳") == std::wstring::npos);
  }

  SECTION("adjoint commutes with the K state for Conjugate braket symmetry") {
    // for BraKetSymmetry::Conjugate, adjoint() is a pure bra<->ket swap (the
    // adjointed state normalizes away), so it must leave the K state alone
    Tensor tc{t};
    REQUIRE(tc.kconjugate() == 1);
    REQUIRE(tc.adjoint() == 1);
    REQUIRE(tc.kconjugated());
    REQUIRE(tc.bra().at(0).label() == L"a_1");  // swapped
  }

  SECTION("adjoint and the K state commute (Klein four-group)") {
    // the two states commute, so kconjugate() and adjoint() commute on the
    // spelling too. For Conjugate braket symmetry adjoint() is a pure
    // bra<->ket swap and leaves the K state alone; for Nonsymm, adjoint()
    // sets the adjointed state, so kconjugate(adjoint(u)) is u⁺꙳, a state
    // distinct from both u꙳ and u⁺.
    for (auto bks : {BraKetSymmetry::Conjugate, BraKetSymmetry::Nonsymm}) {
      auto u =
          Tensor(L"u", bra{L"i_1"}, ket{L"a_1"},
                 TensorSymmetries{.braket = bks,
                                  .conjugation_parity = ConjugationParity::None,
                                  .column = ColumnSymmetry::Nonsymm});
      // conj then adjoint
      Tensor ca{u};
      REQUIRE(ca.kconjugate() == 1);
      REQUIRE(ca.adjoint() == 1);
      // adjoint then conj
      Tensor ac{u};
      REQUIRE(ac.adjoint() == 1);
      REQUIRE(ac.kconjugate() == 1);
      REQUIRE(ca == ac);  // the K state commutes with adjoint()
      REQUIRE(ca.bra().at(0).label() == L"a_1");  // swapped
      if (bks == BraKetSymmetry::Conjugate) {
        REQUIRE(ca.kconjugated());
        REQUIRE_FALSE(ca.adjointed());
      } else {
        REQUIRE(ca.kconjugated());
        REQUIRE(ca.adjointed());
        REQUIRE(ca.label() == L"u");
        REQUIRE(ca.decorated_label() == L"u⁺꙳");
      }
      // adjoint is an involution that leaves the K state as it found it
      REQUIRE(ca.adjoint() == 1);
      REQUIRE(ca.kconjugated());
      REQUIRE(ca.bra().at(0).label() == L"i_1");
      Tensor uc{u};
      REQUIRE(uc.kconjugate() == 1);
      REQUIRE(ca == uc);
    }
  }
}

TEST_CASE("slots", "[elements]") {
  using namespace sequant;

  const Tensor t(L"B", bra{L"a_1", L"a_2"}, ket{L"i_1"}, aux{L"x_1"});
  const auto check = [&](auto s) {
    REQUIRE(s.size() == 4);
    // each slot refers to the Index that the tensor holds
    REQUIRE(&s[0].index() == &t.bra()[0]);
    REQUIRE(&s[1].index() == &t.bra()[1]);
    REQUIRE(&s[2].index() == &t.ket()[0]);
    REQUIRE(&s[3].index() == &t.aux()[0]);
    REQUIRE(s[0].type() == SlotType::Bra);
    REQUIRE(s[1].type() == SlotType::Bra);
    REQUIRE(s[2].type() == SlotType::Ket);
    REQUIRE(s[3].type() == SlotType::Aux);
    REQUIRE(s[0].ordinal() == 0);
    REQUIRE(s[1].ordinal() == 1);
    REQUIRE(s[2].ordinal() == 0);
    REQUIRE(s[3].ordinal() == 0);
    // a slot converts to its Index
    const Index& i = s[2];
    REQUIRE(i == Index{L"i_1"});
    REQUIRE(SlottedIndex(s[2]) == SlottedIndex(Index{L"i_1"}, SlotType::Ket));
  };
  check(t.slots());
  check(slots(static_cast<const AbstractTensor&>(t)));

  // the indices alone
  REQUIRE(ranges::equal(
      t.slots(), container::svector<Index>{L"a_1", L"a_2", L"i_1", L"x_1"},
      std::equal_to<Index>{}));
  REQUIRE(
      ranges::equal(as_indices(t.slots()),
                    container::svector<Index>{L"a_1", L"a_2", L"i_1", L"x_1"}));
  REQUIRE(&as_indices(slots(static_cast<const AbstractTensor&>(t)))[2] ==
          &t.ket()[0]);
  // a view of the slots can be held and iterated as const
  const auto t_slots = t.slots();
  std::size_t count = 0;
  for (const Index& idx : t_slots) count += idx.nonnull();
  REQUIRE(count == 4);

  // the standard library accepts the view as a range and its iterators
  static_assert(std::ranges::random_access_range<decltype(t.slots())>);
  REQUIRE(std::ranges::all_of(t.slots(),
                              [](const Index& idx) { return idx.nonnull(); }));
  REQUIRE(std::vector<Index>(t_slots.begin(), t_slots.end()).size() == 4);

  // an empty slot is a slot
  const Tensor u(L"u", bra{Index{L"a_1"}, Index{}},
                 ket{Index{L"i_1"}, Index{L"i_2"}});
  const auto u_slots = u.slots();
  REQUIRE(u_slots.size() == 4);
  REQUIRE_FALSE(u_slots[1].index().nonnull());

  // other tensor types have slots too
  const auto op = ex<FNOperator>(cre{L"a_1"}, ann{L"i_1"});
  auto op_slots = slots(op->as<AbstractTensor>());
  REQUIRE(op_slots.size() == 2);
  REQUIRE(op_slots[0].type() == SlotType::Bra);
  REQUIRE(op_slots[0].index() == Index{L"i_1"});
  REQUIRE(op_slots[1].type() == SlotType::Ket);
  REQUIRE(op_slots[1].index() == Index{L"a_1"});

  const auto p = ex<TensorPower>(ex<Tensor>(L"t", bra{L"a_1"}, ket{L"i_1"}), 2);
  auto p_slots = slots(p->as<AbstractTensor>());
  REQUIRE(p_slots.size() == 2);
  REQUIRE(p_slots[1].index() == Index{L"i_1"});
}

TEST_CASE("slot variance", "[elements]") {
  using namespace sequant;
  constexpr auto U = SlotVariance::Unspecified;
  constexpr auto C = SlotVariance::Covariant;
  constexpr auto X = SlotVariance::Contravariant;
  // for a tensor with 1 bra and 1 ket slot
  const SlotVariances contra{.bra = {X}, .ket = {X}};
  const SlotVariances mixed{.bra = {X}, .ket = {C}};

  SECTION("set_slot_variance") {
    Tensor t(L"t", bra{L"a_1", L"a_2"}, ket{L"i_1"});
    const Tensor plain = t;
    t.set_slot_variance(SlotType::Bra, 1, X);
    REQUIRE(t.slot_variances() == SlotVariances{.bra = {U, X}});
    // the variance is part of the tensor's identity
    REQUIRE(t != plain);
    REQUIRE(hash::value(t) != hash::value(plain));
    t.set_slot_variance(SlotType::Bra, 1, U);
    REQUIRE(t == plain);
    REQUIRE(hash::value(t) == hash::value(plain));
    // only a slot that the tensor has can be given a variance
    if (sequant::assert_behavior() != sequant::AssertBehavior::Abort) {
      REQUIRE_THROWS_AS(t.set_slot_variance(SlotType::Bra, 2, X), Exception);
      REQUIRE_THROWS_AS(t.set_slot_variance(SlotType::Aux, 0, X), Exception);
      REQUIRE_THROWS_AS(t.set_slot_variance(SlotType::Proto, 0, X), Exception);
      REQUIRE(t == plain);
    }
  }

  SECTION("SlotVarianceList") {
    const SlotVarianceList none;
    REQUIRE_FALSE(none.specified());
    REQUIRE(none[0] == U);
    REQUIRE(none.fit(3) == none);

    // one entry per slot; the slots past the end of the list are unspecified
    const SlotVarianceList list{X, U, C};
    REQUIRE(list.specified());
    REQUIRE(list[0] == X);
    REQUIRE(list[1] == U);
    REQUIRE(list[2] == C);
    REQUIRE(list[3] == U);
    REQUIRE(list[SlotVarianceList::max_size] == U);
    REQUIRE(list == SlotVarianceList{X, U, C, U});
    REQUIRE(list != SlotVarianceList{X, C, U});
    REQUIRE_FALSE(list.uniform(3));
    REQUIRE(list.uniform(1));
    REQUIRE(list.first(2) == SlotVarianceList{X});
    REQUIRE(list.fit(3) == list);
    REQUIRE(list.fit(5) == list);

    // a single variance means every slot
    const SlotVarianceList all = X;
    REQUIRE(all[0] == X);
    REQUIRE(all[SlotVarianceList::max_size - 1] == X);
    REQUIRE(all.fit(2) == SlotVarianceList{X, X});
    REQUIRE(all.fit(0) == none);
    REQUIRE(SlotVarianceList{X, X}.uniform(2));
    REQUIRE(none.uniform(4));

    SlotVarianceList changed = list;
    changed.set(1, C);
    REQUIRE(changed == SlotVarianceList{X, C, C});
    changed.set(SlotVarianceList::max_size - 1, X);
    REQUIRE(changed[SlotVarianceList::max_size - 1] == X);

    if (assert_behavior() != AssertBehavior::Abort) {
      // a variance for a slot that the bundle does not have
      REQUIRE_THROWS_AS(list.fit(2), Exception);
      REQUIRE_THROWS_AS(all.fit(SlotVarianceList::max_size + 1), Exception);
      REQUIRE_NOTHROW(none.fit(SlotVarianceList::max_size + 1));
      REQUIRE_THROWS_AS(changed.set(SlotVarianceList::max_size, X), Exception);
    }

    const SlotVariances v{.bra = {X, C}, .ket = C, .aux = {}};
    REQUIRE(v.specified());
    REQUIRE(v[SlotType::Bra] == SlotVarianceList{X, C});
    REQUIRE(v[SlotType::Ket] == SlotVarianceList(C));
    REQUIRE(v[SlotType::Aux] == SlotVarianceList{});
    REQUIRE(v[SlotType::Proto] == SlotVarianceList{});
  }

  SECTION("unspecified by default") {
    const Tensor t(L"t", bra{L"a_1"}, ket{L"i_1"});
    REQUIRE(t.slot_variances() == SlotVariances{});
    REQUIRE_FALSE(t.slot_variances().specified());
    REQUIRE(slot_variances(static_cast<const AbstractTensor&>(t)) ==
            SlotVariances{});
  }

  SECTION("each slot has its own") {
    const Tensor t(
        L"B", bra{L"a_1", L"a_2"}, ket{L"i_1"}, aux{L"x_1"},
        TensorSymmetries{.variance = {.bra = {X, C}, .ket = {U}, .aux = {C}}});
    const auto check = [&](auto s) {
      REQUIRE(s.size() == 4);
      REQUIRE(s[0].variance() == X);
      REQUIRE(s[1].variance() == C);
      REQUIRE(s[2].variance() == U);
      REQUIRE(s[3].variance() == C);
      REQUIRE(SlottedIndex(s[1]) ==
              SlottedIndex(Index{L"a_2"}, SlotType::Bra, C));
    };
    check(t.slots());
    check(slots(static_cast<const AbstractTensor&>(t)));

    // a single variance is that of every slot of the type
    const Tensor u(L"B", bra{L"a_1", L"a_2"}, ket{L"i_1"}, aux{L"x_1"},
                   TensorSymmetries{.variance = {.bra = X, .ket = C}});
    REQUIRE(u.slot_variances() ==
            SlotVariances{.bra = {X, X}, .ket = {C}, .aux = {}});
    REQUIRE(u != t);

    // a variance for a slot that the tensor does not have
    if (assert_behavior() != AssertBehavior::Abort)
      REQUIRE_THROWS_AS(Tensor(L"t", bra{L"a_1"}, ket{L"i_1"},
                               TensorSymmetries{.variance = {.bra = {X, C}}}),
                        Exception);

    // the slots of an operator have the variances of its creators and
    // annihilators, none by default
    const auto op = ex<FNOperator>(cre{L"a_1"}, ann{L"i_1"});
    auto op_slots = slots(op->as<AbstractTensor>());
    REQUIRE(op_slots[1].variance() == U);
    const auto marked = ex<FNOperator>(cre{fcre(L"a_1", C)}, ann{fann(L"i_1")});
    auto marked_slots = slots(marked->as<AbstractTensor>());
    REQUIRE(marked_slots[0].variance() == U);
    REQUIRE(marked_slots[1].variance() == C);
    REQUIRE(*marked != *op);
    REQUIRE(marked->hash_value() != op->hash_value());
  }

  SECTION("a symmetry permutes slots with their variances") {
    const auto make = [](TensorSymmetries syms) {
      return Tensor(L"g", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"}, syms);
    };
    const SlotVariances uneven_bra{.bra = {X, C}, .ket = {C, C}};
    const SlotVariances uneven_ket{.bra = {X, X}, .ket = {C, U}};
    const SlotVariances even{.bra = {X, X}, .ket = {C, C}};
    // the slots that a symmetry relates need not have the same variance
    for (const auto& variance : {uneven_bra, uneven_ket, even}) {
      for (const auto perm : {Symmetry::Symm, Symmetry::Antisymm})
        REQUIRE_NOTHROW(make({.perm = perm, .variance = variance}));
      REQUIRE_NOTHROW(
          make({.column = ColumnSymmetry::Symm, .variance = variance}));
      REQUIRE_NOTHROW(
          make({.braket = BraKetSymmetry::Conjugate, .variance = variance}));
      // a plain exchange symmetry is derivable only over a real basis
      auto real_basis = sequant::tests::scoped_real_basis();
      REQUIRE_NOTHROW(
          make({.braket = BraKetSymmetry::Symm, .variance = variance}));
    }

    for (const auto method :
         {CanonicalizationMethod::Topological, CanonicalizationMethod::Complete,
          CanonicalizationMethod::Lexicographic}) {
      auto scope = scoped_canonicalize_options(
          CanonicalizeOptions::default_options().copy_and_set(method));
      const auto canonical = [](std::wstring_view str) {
        auto expr = deserialize(str);
        canonicalize(expr);
        return expr;
      };
      const auto simplified = [](std::wstring_view str) {
        auto expr = deserialize(str);
        simplify(expr);
        return expr;
      };

      // permuting slots moves the variances with the indices ...
      REQUIRE(canonical(L"B{˄a_2,˅a_1;i_1,i_2}:S-N-S") ==
              canonical(L"B{˅a_1,˄a_2;i_1,i_2}:S-N-S"));
      REQUIRE(serialize(canonical(L"B{˄a_2,˅a_1;i_1,i_2}:S-N-S")) ==
              L"B{˅a_1,˄a_2;i_1,i_2}:S-N-S");
      // ... and not the indices alone
      REQUIRE(canonical(L"B{˄a_2,˅a_1;i_1,i_2}:S-N-S") !=
              canonical(L"B{˄a_1,˅a_2;i_1,i_2}:S-N-S"));
      REQUIRE(simplified(L"g{˄a_2,˅a_1;i_1,i_2}:A-N-S + "
                         L"g{˅a_1,˄a_2;i_1,i_2}:A-N-S")
                  ->is_zero());
      REQUIRE(!simplified(L"g{˄a_2,˅a_1;i_1,i_2}:A-N-S + "
                          L"g{˄a_1,˅a_2;i_1,i_2}:A-N-S")
                   ->is_zero());

      // columns move with the variances of both of their slots
      REQUIRE(canonical(L"t{˄a_2,a_1;i_2,˅i_1}:N-N-S") ==
              canonical(L"t{a_1,˄a_2;˅i_1,i_2}:N-N-S"));
      REQUIRE(canonical(L"t{˄a_2,a_1;i_2,˅i_1}:N-N-S") !=
              canonical(L"t{˄a_1,a_2;i_1,˅i_2}:N-N-S"));

      // the bra and the ket of a bra-ket symmetric tensor swap with them
      {
        auto real_basis = sequant::tests::scoped_real_basis();
        REQUIRE(canonical(L"h{˄p_1;p_2}:N-S-N") ==
                canonical(L"h{p_2;˄p_1}:N-S-N"));
        REQUIRE(canonical(L"h{˄p_1;p_2}:N-S-N") !=
                canonical(L"h{˄p_2;p_1}:N-S-N"));
      }

      // tensors of one label whose slots differ in variance are ordered the
      // same before and after their indices are relabeled
      for (const std::wstring_view str :
           {L"B{a_1,a_2;i_3,˄i_4}:S-N-S * B{a_3,a_4;˅i_2,˄i_1}:S-N-S",
            L"B{a_1,a_2;i_3,˄i_4}:S-N-S * B{a_3,a_4;˅i_2,˄i_1}:S-N-S * "
            L"x{i_1,i_2;a_1,a_2}:N-N-N"})
        REQUIRE_NOTHROW(canonical(str));
      // the layout of the slots does not depend on the labels of the indices
      REQUIRE(serialize(canonical(L"B{˄a_1,˅a_2;i_1,i_2}:S-N-S")) ==
              L"B{˅a_2,˄a_1;i_1,i_2}:S-N-S");
      if (method != CanonicalizationMethod::Lexicographic) {
        // in a tensor network, where the indices are relabeled as well
        const auto w = canonical(
            L"W{a_1,a_2;˄i_1,˅i_2}:S-N-S * x{i_1;a_1}:N-N-N * "
            L"y{i_2;a_2}:N-N-N");
        REQUIRE(w ==
                canonical(L"W{a_1,a_2;˅i_2,˄i_1}:S-N-S * x{i_1;a_1}:N-N-N * "
                          L"y{i_2;a_2}:N-N-N"));
        REQUIRE(w ==
                canonical(L"W{a_3,a_4;˅i_3,˄i_4}:S-N-S * x{i_4;a_3}:N-N-N * "
                          L"y{i_3;a_4}:N-N-N"));
        // x is contracted with the other slot of W
        REQUIRE(w !=
                canonical(L"W{a_1,a_2;˅i_1,˄i_2}:S-N-S * x{i_1;a_1}:N-N-N * "
                          L"y{i_2;a_2}:N-N-N"));
        REQUIRE(simplified(L"W{a_1,a_2;˄i_1,˅i_2}:A-N-S * x{i_1;a_1}:N-N-N * "
                           L"y{i_2;a_2}:N-N-N + W{a_1,a_2;˅i_2,˄i_1}:A-N-S * "
                           L"x{i_1;a_1}:N-N-N * y{i_2;a_2}:N-N-N")
                    ->is_zero());
        REQUIRE(!simplified(L"W{a_1,a_2;˄i_1,˅i_2}:A-N-S * x{i_1;a_1}:N-N-N * "
                            L"y{i_2;a_2}:N-N-N + W{a_1,a_2;˅i_1,˄i_2}:A-N-S * "
                            L"x{i_1;a_1}:N-N-N * y{i_2;a_2}:N-N-N")
                     ->is_zero());
      }
      // a power of a tensor permutes the slots of its base
      REQUIRE(canonical(L"B{˄a_2,˅a_1;i_1,i_2}:S-N-S^(2)") ==
              canonical(L"B{˅a_1,˄a_2;i_1,i_2}:S-N-S^(2)"));
    }

    // empty slots of a column-symmetric tensor are moved; the tensor is the
    // same however it was written
    const TensorSymmetries bk{.perm = Symmetry::Nonsymm,
                              .column = ColumnSymmetry::Symm,
                              .variance = {.bra = C, .ket = X}};
    const Tensor moved(L"t", bra{L"i_1", L"", L"i_3"}, ket{L"a_1", L"a_2", L""},
                       bk);
    const Tensor direct(L"t", bra{L"i_1", L"i_3"}, ket{L"a_1", L"", L"a_2"},
                        bk);
    REQUIRE(moved.bra_rank() == 2);
    // an empty slot has no variance
    REQUIRE(moved.slot_variances() ==
            SlotVariances{.bra = {C, C}, .ket = {X, U, X}});
    REQUIRE(moved == direct);
    REQUIRE(moved.hash_value() == direct.hash_value());
    // the variances move with the indices
    const TensorSymmetries column_symm{.perm = Symmetry::Nonsymm,
                                       .column = ColumnSymmetry::Symm};
    auto with_variances = [&column_symm](const SlotVariances& variances) {
      auto symmetries = column_symm;
      symmetries.variance = variances;
      return symmetries;
    };
    REQUIRE(Tensor(L"t", bra{L"a_1", L"a_2"}, ket{L"", L"i_2"},
                   with_variances({.bra = {X, C}})) ==
            Tensor(L"t", bra{L"a_2", L"a_1"}, ket{L"i_2", L""},
                   with_variances({.bra = {C, X}})));
    REQUIRE(Tensor(L"t", bra{L"", L"a_2", L"a_3"}, ket{L"i_1", L"i_2", L"i_3"},
                   with_variances({.ket = {X, C, C}}))
                .slot_variances() == SlotVariances{.ket = {C, C, X}});

    auto real_basis = sequant::tests::scoped_real_basis();
    auto h = ex<Tensor>(
        L"h", bra{L"p_2"}, ket{L"p_1"},
        TensorSymmetries{.braket = BraKetSymmetry::Symm, .variance = contra});
    canonicalize(h);
    REQUIRE(h->as<Tensor>().slot_variances() == contra);
  }

  SECTION("identity") {
    const Tensor t(L"t", bra{L"a_1"}, ket{L"i_1"});
    const Tensor t_contra(L"t", bra{L"a_1"}, ket{L"i_1"},
                          TensorSymmetries{.variance = contra});
    const Tensor t_mixed(L"t", bra{L"a_1"}, ket{L"i_1"},
                         TensorSymmetries{.variance = mixed});
    REQUIRE(t_contra == Tensor(L"t", bra{L"a_1"}, ket{L"i_1"},
                               TensorSymmetries{.variance = contra}));
    REQUIRE(t != t_contra);
    REQUIRE(t_contra != t_mixed);
    REQUIRE(t.hash_value() != t_contra.hash_value());
    REQUIRE(t_contra.hash_value() != t_mixed.hash_value());
    // exactly one of two unequal tensors precedes the other
    REQUIRE((t < t_contra) != (t_contra < t));
    REQUIRE((t_mixed < t_contra) != (t_contra < t_mixed));

    // the variance of one slot is enough to tell two tensors apart
    const auto b = [](SlotVarianceList bra_variances) {
      return Tensor(L"B", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"},
                    TensorSymmetries{.variance = {.bra = bra_variances}});
    };
    REQUIRE(b({X, C}) != b({C, X}));
    REQUIRE(b({X, C}).hash_value() != b({C, X}).hash_value());
    REQUIRE(b({X, C}) != b({X, U}));
    REQUIRE((b({X, C}) < b({C, X})) != (b({C, X}) < b({X, C})));

    // tensors that differ in variance are not like terms
    auto sum = ex<Tensor>(t) + ex<Tensor>(t_contra) + ex<Tensor>(t_contra);
    simplify(sum);
    REQUIRE(sum->is<Sum>());
    REQUIRE(sum->size() == 2);
    auto difference = ex<Tensor>(t_contra) - ex<Tensor>(t_contra);
    simplify(difference);
    REQUIRE(difference->is_zero());
    REQUIRE(diff(t, t_contra) == "Slot variances differ");
    REQUIRE(diff(t_contra, t_contra).empty());

    // nor are they interchangeable in a tensor network
    const auto g = ex<Tensor>(L"g", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"});
    const auto make = [&](const SlotVariances& v1, const SlotVariances& v2) {
      auto p = g *
               ex<Tensor>(L"t", bra{L"a_1"}, ket{L"i_1"},
                          TensorSymmetries{.variance = v1}) *
               ex<Tensor>(L"t", bra{L"a_2"}, ket{L"i_2"},
                          TensorSymmetries{.variance = v2});
      canonicalize(p);
      return p;
    };
    REQUIRE(make(contra, contra) == make(contra, contra));
    REQUIRE(make(contra, contra) != make(contra, mixed));
    REQUIRE(make(contra, {}) != make(contra, contra));
    // canonicalization keeps the variances
    std::size_t n_contra = 0;
    const auto product = make(contra, {});
    for (const auto& factor : *product)
      if (factor->is<Tensor>() && factor->as<Tensor>().label() == L"t")
        n_contra += factor->as<Tensor>().slot_variances() == contra;
    REQUIRE(n_contra == 1);
  }

  SECTION("adjoint") {
    Tensor t(
        L"t", bra{L"a_1", L"a_2"}, ket{L"i_1"}, aux{L"x_1"},
        TensorSymmetries{.variance = {.bra = {X, C}, .ket = {C}, .aux = {C}}});
    const auto before = t.slot_variances();
    REQUIRE(t.adjoint() == 1);
    REQUIRE(t.bra()[0] == Index{L"i_1"});
    REQUIRE(t.slot_variances() ==
            SlotVariances{.bra = {C}, .ket = {X, C}, .aux = {C}});
    REQUIRE(t.adjoint() == 1);
    REQUIRE(t.slot_variances() == before);
  }

  SECTION("replacing the indices of a bundle") {
    Tensor t(L"t", bra{L"a_1"}, ket{L"i_1", L"i_2"},
             TensorSymmetries{.variance = {.bra = {X}, .ket = {C, X}}});
    // a bundle of one variance keeps it at any size
    t.set_bra({Index{L"a_1"}, Index{L"a_2"}});
    REQUIRE(t.slot_variances().bra == SlotVarianceList{X, X});
    // else the slots that remain keep theirs
    t.set_ket({Index{L"i_3"}});
    REQUIRE(t.slot_variances().ket == SlotVarianceList{C});
  }

  SECTION("an index brings the variance of its slot to another tensor") {
    const auto t = deserialize(L"B{˄a_1,a_2;˅i_1;˄x_1}")->as<Tensor>();
    const container::svector<Index> a1a2{L"a_1", L"a_2"}, i1x1{L"i_1", L"x_1"},
        a3{L"a_3"}, none;
    // slots can move between bundles; an index that is not there has none
    REQUIRE(t.slot_variances_of(i1x1, a3, a1a2) ==
            SlotVariances{.bra = {C, X}, .ket = {U}, .aux = {X, U}});
    REQUIRE(t.slot_variances_of(none, none, none) == SlotVariances{});
    REQUIRE(Tensor(L"B", bra{L"a_1"}, ket{L"i_1"})
                .slot_variances_of(a1a2, i1x1, none) == SlotVariances{});
    // an index in a bra and a ket slot: each slot follows that of its type
    const auto tr = deserialize(L"t{˄a_1,a_2;˅a_1,a_3}:N-N-N")->as<Tensor>();
    const container::svector<Index> a1{L"a_1"};
    REQUIRE(tr.slot_variances_of(a1, a1, none) ==
            SlotVariances{.bra = {X}, .ket = {C}});
    // in another type of slot it has no variance, as the two differ
    REQUIRE(tr.slot_variances_of(none, none, a1) == SlotVariances{});
    // the slots of several tensors: in any order, those with a variance count
    // and must agree
    const auto u = deserialize(L"C{a_1;˅a_2}")->as<Tensor>();
    const auto v = deserialize(L"C{˅a_1;˄a_2}")->as<Tensor>();
    for (const Tensor* other : {&u, &v}) {
      const SlotVariances expected = other == &u ? SlotVariances{.bra = {X, C}}
                                                 : SlotVariances{.bra = {U, X}};
      REQUIRE(
          variances_of_indices(ranges::views::concat(other->slots(), t.slots()),
                               a1a2, none, none) == expected);
      REQUIRE(
          variances_of_indices(ranges::views::concat(t.slots(), other->slots()),
                               a1a2, none, none) == expected);
    }
  }

  SECTION("LaTeX") {
    const Tensor t(
        L"B", bra{L"a_1", L"a_2"}, ket{L"i_1"}, aux{L"x_1"},
        TensorSymmetries{.variance = {.bra = {X, U}, .ket = {C}, .aux = {C}}});
    Context ctx = get_default_context();
    ctx.set(BraKetSlotTypesetting::Naive);
    {
      auto resetter = set_scoped_default_context(ctx);
      REQUIRE(to_latex(t) ==
              L"{B^{{\\underline{{i_1}}}}_{{\\overline{{a_1}}}{a_2}}"
              L"[{\\underline{{x_1}}}]}");
    }
    ctx.set(BraKetSlotTypesetting::TensorPackage);
    {
      auto resetter = set_scoped_default_context(ctx);
      REQUIRE(to_latex(t) ==
              L"{\\tensor*{B}{*^{\\underline{{i_1}}}_{\\overline{{a_1}}}*^{}_"
              L"{a_2}}[{\\underline{{x_1}}}]}");
    }
  }

  SECTION("TensorPower") {
    const auto t = ex<Tensor>(L"t", bra{L"a_1"}, ket{L"i_1"},
                              TensorSymmetries{.variance = contra});
    const auto p = ex<TensorPower>(t, 2);
    REQUIRE(slot_variances(p->as<AbstractTensor>()) == contra);
    auto p_slots = slots(p->as<AbstractTensor>());
    REQUIRE(p_slots[0].variance() == X);
  }

  SECTION("serialization") {
    for (const auto* str :
         {L"t{˄a_1;˄i_1}:N-N-N", L"B{˄a_1;˅i_1;˅x_1}:N-N-N",
          L"h{˅p_1;˅p_2}:N-H-N", L"B{a_1;i_1;˄x_1}:N-N-N",
          L"B{˄a_1,˅a_2;i_1,˄i_2}:N-N-N", L"t{˄a_1<i_1,i_2>;˅i_1<;2>}:N-N-N",
          L"t{˄a_1;˄i_1}:N-N-N^(2)",
          L"2 t{˄a_1;˄i_1}:N-N-N * g{˅i_1;˅a_1}:N-N-N"}) {
      CAPTURE(toUtf8(std::wstring(str)));
      REQUIRE(serialize(deserialize(str)) == str);
    }
    REQUIRE(deserialize(L"t{˄a_1;˄i_1}")->as<Tensor>().slot_variances() ==
            contra);
    REQUIRE(deserialize(L"B{˄a_1,˅a_2;i_1,˄i_2}:N-N-N")
                ->as<Tensor>()
                .slot_variances() ==
            SlotVariances{.bra = {X, C}, .ket = {U, X}});
    // ^ and _ are read as ˄ and ˅
    REQUIRE(*deserialize(L"B{^a_1,_a_2;i_1,^i_2}:N-N-N") ==
            *deserialize(L"B{˄a_1,˅a_2;i_1,˄i_2}:N-N-N"));
    // in the other spelling of the slots too
    REQUIRE(*deserialize(L"t_{˄a_1}^{˅i_1}") == *deserialize(L"t{˄a_1;˅i_1}"));
    REQUIRE(*deserialize(L"t^{_i_1}_{^a_1}") == *deserialize(L"t{˄a_1;˅i_1}"));
    // the marks are written whether or not the symmetries are
    REQUIRE(serialize(deserialize(L"t{˄a_1;˅i_1}"), {.annot_symm = false}) ==
            L"t{˄a_1;˅i_1}");
    // a tensor without variances is written as before
    REQUIRE(serialize(deserialize(L"t{a_1;i_1}:N-N-N")) == L"t{a_1;i_1}:N-N-N");

    // only an index in a slot is marked
    REQUIRE_THROWS_AS(deserialize(L"t{a_1<˄i_1>;i_1}"),
                      io::serialization::SerializationError);
    REQUIRE_THROWS_AS(deserialize(L"t{˄˄a_1;i_1}"),
                      io::serialization::SerializationError);
    REQUIRE_THROWS_AS(deserialize(L"t{a_1˄;i_1}"),
                      io::serialization::SerializationError);
    // more slots than a tensor can have variances of
    {
      std::wstring many = L"t{˄a_1";
      for (std::size_t i = 2; i <= SlotVarianceList::max_size + 1; ++i)
        many += L",a_" + std::to_wstring(i);
      REQUIRE_THROWS_AS(deserialize(many + L";}:N-N-N"),
                        io::serialization::SerializationError);
    }
    // the symmetries of the tensor do not constrain the variances
    for (const std::wstring_view str :
         {L"h{˄p_1;˅p_2}:N-H-N", L"g{˄a_1,˅a_2;i_1,i_2}:A-N-S"})
      REQUIRE(serialize(deserialize(str)) == str);
    REQUIRE_NOTHROW(deserialize(L"B{˄a_1,a_2;i_1}"));
    // the creators and annihilators of a normal operator carry them
    for (const std::wstring_view str :
         {L"a{˄i_1;a_1}", L"a{˅i_1,˄i_2;˅a_1,a_2}"})
      REQUIRE(serialize(deserialize(str)) == str);
    REQUIRE(deserialize(L"a{˄i_1;˅a_1}")->as<FNOperator>().creators()[0] ==
            fcre(L"a_1", SlotVariance::Covariant));
    REQUIRE(deserialize(L"a{˄i_1;˅a_1}")->as<FNOperator>().annihilators()[0] ==
            fann(L"i_1", SlotVariance::Contravariant));

    // the head of a result carries them
    const auto r = deserialize<ResultExpr>(L"R{˄a_1;˅i_1}:N-N-N = f{a_1;i_1}");
    REQUIRE(r.slot_variances() == mixed);
    REQUIRE(r.result_as_tensor().slot_variances() == r.slot_variances());
    REQUIRE(r.clone() == r);
    REQUIRE(serialize(r).starts_with(L"R{˄a_1;˅i_1}:N-N-N = "));
    // ... as set, fitted to its slots like those of a Tensor
    {
      auto set = r.clone();
      set.set_slot_variances({.bra = X, .ket = C});
      REQUIRE(set.slot_variances() == mixed);
      REQUIRE(set == r);
      if (assert_behavior() != AssertBehavior::Abort)
        REQUIRE_THROWS_AS(set.set_slot_variances({.bra = {X, C}}), Exception);
    }
    const auto groups =
        r.index_particle_grouping<container::svector<SlottedIndex>>();
    REQUIRE(groups.size() == 1);
    REQUIRE(groups[0][0].variance() == X);
    REQUIRE(groups[0][1].variance() == C);
    const auto ext = external_indices(r.result_as_tensor());
    REQUIRE(ext.size() == 1);
    REQUIRE(ext[0][0].variance() == X);
    REQUIRE(ext[0][1].variance() == C);
  }
}
