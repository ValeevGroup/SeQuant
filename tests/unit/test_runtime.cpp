//
// Created by Eduard Valeyev on 10/12/22.
//

#include <catch2/catch_test_macros.hpp>

#include "catch2_sequant.hpp"

#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/reserved.hpp>
#include <SeQuant/core/runtime.hpp>
#include <SeQuant/core/tensor_canonicalizer.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/scope.hpp>
#include <SeQuant/domain/mbpt/context.hpp>
#include <SeQuant/domain/mbpt/convention.hpp>

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <functional>
#include <iostream>
#include <latch>
#include <memory>
#include <mutex>
#include <new>
#include <numeric>
#include <set>
#include <string>
#include <thread>
#include <type_traits>
#include <vector>

TEST_CASE("context", "[runtime]") {
  using namespace sequant;

  SECTION("constructors") { REQUIRE_NOTHROW(Context{}); }

  SECTION("default context") {
    CHECK_NOTHROW(get_default_context());
    auto initial_ctx = get_default_context();

    // basic set_default_context test
    CHECK_NOTHROW(set_default_context(
        {.index_basis_registry_shared_ptr = mbpt::make_sr_spaces(),
         .vacuum = Vacuum::SingleProduct,
         .spbasis = SPBasis::Spinfree}));
    CHECK(get_default_context().vacuum() == Vacuum::SingleProduct);
    CHECK(get_default_context().spbasis() == SPBasis::Spinfree);

    // the version of the installed default context is the current version
    {
      Context modified({.vacuum = Vacuum::SingleProduct});
      modified.set(SPBasis::Spinfree);
      set_default_context(modified);
      CHECK(current_context_version() == modified.version());
    }

    // set distinct contexts for fermi and bose statistics
    auto [fermi_ibr, bose_ibr] = mbpt::make_fermi_and_bose_spaces();
    CHECK(fermi_ibr->bases() ==
          bose_ibr->bases());  // fermi_ibr and bose_ibr have the same spaces
    CHECK_NOTHROW(set_default_context(
        {{Statistics::FermiDirac,
          Context({.index_basis_registry_shared_ptr = fermi_ibr,
                   .vacuum = Vacuum::SingleProduct})},
         {Statistics::BoseEinstein,
          Context({.index_basis_registry_shared_ptr = bose_ibr,
                   .vacuum = Vacuum::Physical})}}));
    CHECK(get_default_context(Statistics::Arbitrary).vacuum() ==
          Vacuum::SingleProduct);
    CHECK(get_default_context(Statistics::FermiDirac).vacuum() ==
          Vacuum::SingleProduct);
    CHECK(get_default_context(Statistics::BoseEinstein).vacuum() ==
          Vacuum::Physical);

    // reset back to default
    CHECK_NOTHROW(reset_default_context());
    CHECK(get_default_context().vacuum() == Vacuum::Physical);
    CHECK(get_default_context().spbasis() == SPBasis::Spinor);

    // reset back to initial context
    CHECK_NOTHROW(set_default_context(initial_ctx));
    CHECK(get_default_context() == initial_ctx);
    CHECK(!(get_default_context() != initial_ctx));
    CHECK(current_context_version() == initial_ctx.version());

    // scoped changes to default context
    {
      // if we do not save the resetter context is reset back immediately
      CHECK_NOTHROW(set_scoped_default_context(
          {.index_basis_registry_shared_ptr = mbpt::make_sr_spaces(),
           .vacuum = Vacuum::SingleProduct,
           .spbasis = SPBasis::Spinfree}));
      CHECK(get_default_context() == initial_ctx);

      auto ctx = get_default_context();
      ctx.set(mbpt::make_sr_spaces());
      ctx.set(SPBasis::Spinfree);
      const auto ctx_copy = ctx;
      auto resetter = set_scoped_default_context(ctx);
      CHECK(get_default_context() == ctx_copy);
    }
    // leaving scope resets the context back
    CHECK(get_default_context() == initial_ctx);
  }

  SECTION("tensor canonicalizers") {
    const Context ctx(
        {.index_basis_registry_shared_ptr = mbpt::make_sr_spaces()});
    const auto null_canon = std::make_shared<NullTensorCanonicalizer>();

    SECTION("defaults") {
      REQUIRE(ctx.tensor_canonicalizer_ptr(L""));
      CHECK(std::dynamic_pointer_cast<DefaultTensorCanonicalizer>(
          ctx.tensor_canonicalizer_ptr(L"")));
      CHECK(ctx.tensor_canonicalizer_ptr(L"anything") ==
            ctx.tensor_canonicalizer_ptr(L""));
      CHECK(&ctx.tensor_canonicalizer(L"anything") ==
            ctx.tensor_canonicalizer_ptr(L"").get());
      CHECK(ctx.nondefault_tensor_canonicalizer_ptr(L"anything") == nullptr);
      CHECK(ctx.cardinal_tensor_labels() ==
            container::vector<std::wstring>{reserved::antisymm_label(),
                                            reserved::symm_label(),
                                            reserved::transposition_label()});
      {
        const Index i1(L"i_1"), i2(L"i_2"), a1(L"a_1");
        const auto& cmp = ctx.index_comparer();
        REQUIRE(cmp);
        CHECK(cmp(i1, i2));
        CHECK(!cmp(i2, i1));
        CHECK(!cmp(i1, i1));
        CHECK(cmp(i1, a1) == (i1.space() < a1.space()));
        const auto& paircmp = ctx.index_pair_comparer();
        REQUIRE(paircmp);
        CHECK(paircmp({i1, a1}, {i2, a1}));
        CHECK(!paircmp({i2, a1}, {i1, a1}));
      }
    }

    SECTION("equal-defaults") {
      const Context ctx2({.index_basis_registry = *ctx.index_basis_registry()});
      CHECK(ctx == ctx2);
    }

    SECTION("setters-copy-only") {
      auto ctx_q = ctx;
      CHECK(ctx_q == ctx);
      ctx_q.set_tensor_canonicalizer(L"Q", null_canon);
      CHECK(ctx_q.nondefault_tensor_canonicalizer_ptr(L"Q") == null_canon);
      CHECK(ctx_q.tensor_canonicalizer_ptr(L"Q") == null_canon);
      CHECK(ctx_q.tensor_canonicalizer_ptr(L"R") ==
            ctx.tensor_canonicalizer_ptr(L""));
      CHECK(ctx.nondefault_tensor_canonicalizer_ptr(L"Q") == nullptr);
      CHECK(ctx_q != ctx);
      ctx_q.unset_tensor_canonicalizer(L"Q");
      CHECK(ctx_q.nondefault_tensor_canonicalizer_ptr(L"Q") == nullptr);
      CHECK(ctx_q == ctx);
    }

    SECTION("no-canonicalizer") {
      auto ctx_none = ctx;
      ctx_none.unset_tensor_canonicalizer(L"");
      CHECK(ctx_none.tensor_canonicalizer_ptr(L"anything") == nullptr);
      CHECK_THROWS_AS(ctx_none.tensor_canonicalizer(L"anything"), Exception);
      CHECK(ctx_none != ctx);
    }

    SECTION("comparer-identity") {
      auto ctx_cmp = ctx;
      ctx_cmp.set_index_comparer(TensorCanonicalizer::index_comparer_t(
          [](const Index& a, const Index& b) { return a < b; }));
      CHECK(ctx_cmp != ctx);
      const auto ctx_cmp_copy = ctx_cmp;
      CHECK(ctx_cmp_copy == ctx_cmp);
      CHECK(ctx_cmp.index_comparer()(Index(L"i_1"), Index(L"i_2")));
      auto ctx_paircmp = ctx;
      ctx_paircmp.set_index_pair_comparer(
          TensorCanonicalizer::index_pair_comparer_t(
              [](const TensorCanonicalizer::index_pair_t& a,
                 const TensorCanonicalizer::index_pair_t b) {
                return a.first < b.first;
              }));
      CHECK(ctx_paircmp != ctx);
    }

    SECTION("cardinal-labels") {
      auto ctx_card = ctx;
      ctx_card.set_cardinal_tensor_labels({L"X", L"Y"});
      CHECK(ctx_card.cardinal_tensor_labels() ==
            container::vector<std::wstring>{L"X", L"Y"});
      CHECK(ctx_card != ctx);
      ctx_card.set_cardinal_tensor_labels(ctx.cardinal_tensor_labels());
      CHECK(ctx_card == ctx);
    }

    SECTION("copy-only") {
      {
        auto source = ctx;
        const auto moved_to = std::move(source);
        CHECK(source == moved_to);
        CHECK(source.index_comparer());
        CHECK(source.tensor_canonicalizer_ptr(L""));
      }
    }

    SECTION("reinstalled-comparer") {
      auto ctx_same_cmp = ctx;
      ctx_same_cmp.set_index_comparer(ctx.index_comparer_ptr())
          .set_index_pair_comparer(ctx.index_pair_comparer_ptr());
      CHECK(ctx_same_cmp == ctx);
      CHECK(ctx_same_cmp.version() == ctx.version());
      CHECK(Context(ctx).set_index_comparer(ctx.index_comparer()) != ctx);
    }

    SECTION("chaining") {
      auto ctx_chain = ctx;
      CHECK(&ctx_chain.set_tensor_canonicalizer(L"Q", null_canon)
                 .unset_tensor_canonicalizer(L"Q")
                 .set_cardinal_tensor_labels(ctx.cardinal_tensor_labels())
                 .set_index_comparer(ctx.index_comparer())
                 .set_index_pair_comparer(ctx.index_pair_comparer()) ==
            &ctx_chain);
    }

    SECTION("named-parameters") {
      const auto custom_cmp = TensorCanonicalizer::index_comparer_t(
          [](const Index& a, const Index& b) { return a < b; });
      const Context ctx_opts(
          {.index_basis_registry = *ctx.index_basis_registry(),
           .tensor_canonicalizers =
               container::map<std::wstring,
                              std::shared_ptr<TensorCanonicalizer>>{
                   {L"Q", null_canon}},
           .index_comparer = custom_cmp,
           .cardinal_tensor_labels = container::vector<std::wstring>{L"Z"}});
      CHECK(ctx_opts.tensor_canonicalizer_ptr(L"Q") == null_canon);
      // the empty label maps to the default canonicalizer unless given
      CHECK(ctx_opts.tensor_canonicalizer_ptr(L"R") ==
            Context{}.tensor_canonicalizer_ptr(L""));
      CHECK(Context({.tensor_canonicalizers =
                         container::map<std::wstring,
                                        std::shared_ptr<TensorCanonicalizer>>{
                             {L"", null_canon}}})
                .tensor_canonicalizer_ptr(L"R") == null_canon);
      CHECK(ctx_opts.cardinal_tensor_labels() ==
            container::vector<std::wstring>{L"Z"});
      CHECK(ctx_opts.index_comparer());
      CHECK(ctx_opts.index_comparer()(Index(L"i_1"), Index(L"i_2")));
      CHECK(ctx_opts.index_pair_comparer());
      CHECK(ctx_opts != ctx);
    }

    SECTION("null-rejected") {
      CHECK_THROWS_AS(
          Context({.tensor_canonicalizers =
                       container::map<std::wstring,
                                      std::shared_ptr<TensorCanonicalizer>>{
                           {L"Q", nullptr}}}),
          Exception);
      CHECK_THROWS_AS(Context{}.set_tensor_canonicalizer(L"Q", nullptr),
                      Exception);
    }
  }

  SECTION("deprecated index space registry spellings forward") {
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    static_assert(std::is_same_v<IndexSpaceRegistry, IndexBasisRegistry>);
    auto shared = mbpt::make_sr_spaces();
    const Context from_shared({.index_space_registry_shared_ptr = shared,
                               .vacuum = Vacuum::Physical});
    REQUIRE(from_shared.index_space_registry());
    CHECK(from_shared.index_space_registry() ==
          from_shared.index_basis_registry());
    CHECK(*from_shared.index_basis_registry() == *shared);
    CHECK(from_shared.vacuum() == Vacuum::Physical);
    const Context from_object(
        {.index_space_registry = IndexBasisRegistry(*shared)});
    REQUIRE(from_object.index_basis_registry());
    CHECK(*from_object.index_basis_registry() == *shared);
    auto scoped = set_scoped_default_context(from_shared);
    CHECK(get_default_index_space_registry() ==
          get_default_index_basis_registry());
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
  }

  SECTION("index basis registry is owned") {
    // a shared_ptr whose object has other owners is copied, so modifying the
    // object does not affect the context
    auto shared = mbpt::make_sr_spaces();
    Context ctx({.index_basis_registry_shared_ptr = shared});
    CHECK(ctx.index_basis_registry().get() != shared.get());
    CHECK(*ctx.index_basis_registry() == *shared);
    shared->add(L"q", 0b10000);
    CHECK(!ctx.index_basis_registry()->contains(L"q"));
    ctx.set(shared);
    CHECK(ctx.index_basis_registry().get() != shared.get());
    CHECK(ctx.index_basis_registry()->contains(L"q"));

    // the only owner of its object is adopted, without a copy
    {
      auto unique = mbpt::make_sr_spaces();
      const auto* object = unique.get();
      const Context adopted(
          {.index_basis_registry_shared_ptr = std::move(unique)});
      CHECK(adopted.index_basis_registry().get() == object);
      auto set_unique = mbpt::make_sr_spaces();
      const auto* set_object = set_unique.get();
      ctx.set(std::move(set_unique));
      CHECK(ctx.index_basis_registry().get() == set_object);
    }

    // a registry given by value is moved in, keeping its storage
    {
      IndexBasisRegistry by_value = *mbpt::make_sr_spaces();
      const auto* storage = &*by_value.begin();
      const Context from_value({.index_basis_registry = std::move(by_value)});
      CHECK(&*from_value.index_basis_registry()->begin() == storage);
      IndexBasisRegistry set_value = *mbpt::make_sr_spaces();
      const auto* set_storage = &*set_value.begin();
      ctx.set(std::move(set_value));
      CHECK(&*ctx.index_basis_registry()->begin() == set_storage);
    }

    // the Options given to set_default_context() and
    // set_scoped_default_context() hand over their registry the same way
    {
      const Context initial_ctx = get_default_context_snapshot();
      auto unique = mbpt::make_sr_spaces();
      const auto* object = unique.get();
      set_default_context(
          {.index_basis_registry_shared_ptr = std::move(unique)});
      CHECK(get_default_context().index_basis_registry().get() == object);
      IndexBasisRegistry by_value = *mbpt::make_sr_spaces();
      const auto* storage = &*by_value.begin();
      set_default_context({.index_basis_registry = std::move(by_value)});
      CHECK(&*get_default_context().index_basis_registry()->begin() == storage);
      set_default_context(initial_ctx);

      auto scoped_unique = mbpt::make_sr_spaces();
      const auto* scoped_object = scoped_unique.get();
      const auto resetter = set_scoped_default_context(
          {.index_basis_registry_shared_ptr = std::move(scoped_unique)});
      CHECK(get_default_context().index_basis_registry().get() ==
            scoped_object);
    }

    // copies of a context share its registry
    const Context copy(ctx);
    CHECK(copy.index_basis_registry() == ctx.index_basis_registry());

    // to modify a context's registry, modify a copy and set it
    IndexBasisRegistry modified = *ctx.index_basis_registry();
    modified.add(L"q", 0b10000);
    ctx.set(std::move(modified));
    CHECK(ctx.index_basis_registry()->contains(L"q"));
  }

  SECTION("version") {
    Context ctx;
    const auto v0 = ctx.version();
    CHECK(v0 != 0);
    // the version identifies the canonicalization configuration
    CHECK(Context{}.version() == v0);
    CHECK(Context({.vacuum = Vacuum::SingleProduct}).version() == v0);

    // copies keep the version
    const Context copy(ctx);
    CHECK(copy.version() == v0);
    Context assigned;
    assigned = ctx;
    CHECK(assigned.version() == v0);
    const Context with_registry({.index_basis_registry = IndexBasisRegistry{}});
    CHECK(with_registry.version() != v0);
    // contexts that share a registry, such as a copy with another vacuum, share
    // the version
    Context same_registry(with_registry);
    same_registry.set(Vacuum::SingleProduct);
    CHECK(same_registry.version() == with_registry.version());
    // registries are compared by value, the version keys on the registry
    // object; a context need not have one
    CHECK(Context({.index_basis_registry = IndexBasisRegistry{}}) ==
          with_registry);
    CHECK(Context({.index_basis_registry = IndexBasisRegistry{}}).version() !=
          with_registry.version());
    {
      IndexBasisRegistry other;
      other.add(L"q", 0b01);
      CHECK(Context({.index_basis_registry = other}) != with_registry);
      // including the approximate sizes of their spaces
      IndexBasisRegistry resized = other;
      resized.extent(L"q", other.retrieve_space(L"q").dimension() + 1);
      CHECK(Context({.index_basis_registry = std::move(resized)}) !=
            Context({.index_basis_registry = std::move(other)}));
    }
    CHECK(Context{} == Context{});
    CHECK(Context{} != with_registry);

    // the canonicalization options are compared in full, named indices
    // included, as the version does
    {
      Context plain(with_registry);
      plain.set(CanonicalizeOptions::default_options());
      Context named(with_registry);
      named.set(CanonicalizeOptions::default_options().copy_and_set(
          std::optional<container::set<Index>>{container::set<Index>{}}));
      CHECK(named != plain);
      CHECK(named.version() != plain.version());
    }
    // the version of a configuration whose objects are gone is not reused,
    // even if a new object takes the address of a dead one: the registries
    // are constructed in one buffer, so the second has the address of the
    // first; a sole-owner shared_ptr is adopted rather than copied
    {
      alignas(IndexBasisRegistry) std::byte buffer[sizeof(IndexBasisRegistry)];
      auto registry_in_buffer = [&buffer] {
        return std::shared_ptr<const IndexBasisRegistry>(
            new (buffer) IndexBasisRegistry{},
            [](const IndexBasisRegistry* r) { r->~IndexBasisRegistry(); });
      };
      std::uint64_t dead_version = 0;
      {
        const Context dead(
            {.index_basis_registry_shared_ptr = registry_in_buffer()});
        REQUIRE(static_cast<const void*>(dead.index_basis_registry().get()) ==
                static_cast<const void*>(buffer));
        dead_version = dead.version();
      }
      const Context reborn(
          {.index_basis_registry_shared_ptr = registry_in_buffer()});
      REQUIRE(static_cast<const void*>(reborn.index_basis_registry().get()) ==
              static_cast<const void*>(buffer));
      CHECK(reborn.version() != dead_version);
    }

    // the canonicalization settings change the version, the others do not
    auto changes = [&ctx](auto&& set) {
      const auto before = ctx.version();
      set(ctx);
      return ctx.version() != before;
    };
    CHECK(!changes([](Context& c) { c.set(Vacuum::SingleProduct); }));
    CHECK(!changes([](Context& c) { c.set(AssertStrictBraKetSymmetry::No); }));
    CHECK(!changes([](Context& c) { c.set_first_dummy_index_ordinal(200); }));
    CHECK(!changes([](Context& c) { c.set(BraKetTypesetting::KetSub); }));
    CHECK(!changes([](Context& c) { c.set(BraKetSlotTypesetting::Naive); }));
    CHECK(!changes([](Context& c) { c.set(Symmetry::Symm); }));
    CHECK(!changes([](Context& c) { c.set(Hermiticity::Hermitian); }));
    CHECK(!changes([](Context& c) { c.set(ColumnSymmetry::Symm); }));
    CHECK(changes([](Context& c) { c.set(SPBasis::Spinfree); }));
    CHECK(changes([](Context& c) { c.set(IndexBasisRegistry{}); }));
    CHECK(changes(
        [](Context& c) { c.set(std::make_shared<IndexBasisRegistry>()); }));
    CHECK(changes([](Context& c) { c.set(CanonicalizeOptions{}); }));
    CHECK(changes([](Context& c) {
      c.set(CanonicalizeOptions::default_options().copy_and_set(
          CanonicalizeOptions::IgnoreNamedIndexLabel::No));
    }));
    CHECK(changes([](Context& c) {
      c.set(c.canonicalization_options()->copy_and_set(
          std::optional<container::set<Index>>{container::set<Index>{}}));
    }));
    {
      const auto before = ctx.version();
      CHECK(changes([](Context& c) {
        c.set_tensor_canonicalizer(L"Q",
                                   std::make_shared<NullTensorCanonicalizer>());
      }));
      CHECK(changes([](Context& c) { c.unset_tensor_canonicalizer(L"Q"); }));
      // undoing a change restores the version
      CHECK(ctx.version() == before);
    }
    // the version is assigned when read, so the intermediate configurations
    // of a chain of setters get none: versions are assigned in increasing
    // order, and the intermediate one, read after the final one, is newer
    {
      const auto s = std::make_shared<NullTensorCanonicalizer>();
      const auto t = std::make_shared<NullTensorCanonicalizer>();
      Context chained(ctx);
      chained.set_tensor_canonicalizer(L"S", s).set_tensor_canonicalizer(L"T",
                                                                         t);
      const auto final_version = chained.version();
      Context intermediate(ctx);
      intermediate.set_tensor_canonicalizer(L"S", s);
      CHECK(intermediate.version() > final_version);
    }
    CHECK(changes([](Context& c) {
      c.set_index_comparer(TensorCanonicalizer::default_index_comparer());
    }));
    CHECK(changes([](Context& c) {
      c.set_index_pair_comparer(
          TensorCanonicalizer::default_index_pair_comparer());
    }));
    CHECK(!changes(
        [](Context& c) { c.set_index_comparer(c.index_comparer_ptr()); }));
    CHECK(changes([](Context& c) {
      c.set_cardinal_tensor_labels(container::vector<std::wstring>{L"Z"});
    }));

    // the copy was not affected
    CHECK(copy.version() == v0);
  }

  SECTION("snapshot") {
    const auto initial_ctx = get_default_context();
    auto restore = sequant::detail::make_scope_exit(
        [&initial_ctx] { set_default_context(initial_ctx); });

    // the process-wide context is the sole owner of its labels and comparer
    set_default_context(
        Context(initial_ctx)
            .set_cardinal_tensor_labels(container::vector<std::wstring>{L"X"})
            .set_index_comparer(TensorCanonicalizer::index_comparer_t(
                [](const Index& i1, const Index& i2) {
                  return i2.label() < i1.label();
                })));
    const auto snapshot = get_default_context_snapshot();
    CHECK(snapshot == get_default_context());
    CHECK(snapshot.version() == current_context_version());
    const auto& labels = snapshot.cardinal_tensor_labels();
    const auto& comparer = snapshot.index_comparer();

    // replacing the process-wide context leaves the snapshot intact
    set_default_context(initial_ctx);
    CHECK(labels == container::vector<std::wstring>{L"X"});
    CHECK(comparer(Index(L"i_2"), Index(L"i_1")));

    // the next snapshot sees every change of the process-wide context,
    // including one made on another thread
    std::thread([&initial_ctx] {
      set_default_context(Context(initial_ctx)
                              .set_cardinal_tensor_labels(
                                  container::vector<std::wstring>{L"Y"}));
    }).join();
    CHECK(get_default_context_snapshot().cardinal_tensor_labels() ==
          container::vector<std::wstring>{L"Y"});
    std::thread([] { reset_default_context(); }).join();
    CHECK(get_default_context_snapshot().cardinal_tensor_labels() ==
          Context{}.cardinal_tensor_labels());
    set_default_context(initial_ctx);

    // on a thread with a scoped context, a copy of that context
    auto scoped = set_scoped_default_context(snapshot);
    CHECK(get_default_context_snapshot() == snapshot);
  }

  SECTION("first dummy index ordinal") {
    const auto initial_ctx = get_default_context();
    auto restore = sequant::detail::make_scope_exit(
        [&initial_ctx] { set_default_context(initial_ctx); });
    const auto n0 = initial_ctx.first_dummy_index_ordinal();
    auto with_ordinal = [&initial_ctx](std::size_t n) {
      return Context(initial_ctx).set_first_dummy_index_ordinal(n);
    };

    // this thread has read the process-wide context ...
    CHECK(get_default_first_dummy_index_ordinal() == n0);
    CHECK(Index::min_tmp_index() == n0);

    // ... and sees every change of it, including one made on another thread
    std::thread([&] { set_default_context(with_ordinal(n0 + 1)); }).join();
    CHECK(get_default_first_dummy_index_ordinal() == n0 + 1);
    CHECK(Index::min_tmp_index() == n0 + 1);
    CHECK_NOTHROW(Index(L"i_" + std::to_wstring(n0)));
    CHECK_THROWS_AS(Index(L"i_" + std::to_wstring(n0 + 1)), Exception);

    // on a thread with a scoped context, that of the scoped context
    {
      auto scoped = set_scoped_default_context(with_ordinal(n0 + 2));
      CHECK(get_default_first_dummy_index_ordinal() == n0 + 2);
      CHECK(Index::min_tmp_index() == n0 + 2);
    }
    CHECK(get_default_first_dummy_index_ordinal() == n0 + 1);
  }
}

TEST_CASE("scoped contexts", "[runtime]") {
  using namespace sequant;

  auto q_canonicalizer = [] {
    return get_default_context().nondefault_tensor_canonicalizer_ptr(L"Q");
  };
  auto with_q_canonicalizer =
      [](std::shared_ptr<TensorCanonicalizer> canonicalizer) {
        return Context(get_default_context())
            .set_tensor_canonicalizer(L"Q", std::move(canonicalizer));
      };
  REQUIRE(!q_canonicalizer());

  SECTION("each thread sees only its own") {
    constexpr int nthreads = 6;
    std::latch all_scoped(nthreads);
    std::atomic<int> mismatches = 0;
    std::vector<std::thread> threads;
    for (int t = 0; t != nthreads; ++t) {
      threads.emplace_back([&] {
        const auto mine = std::make_shared<NullTensorCanonicalizer>();
        {
          auto scoped = set_scoped_default_context(with_q_canonicalizer(mine));
          all_scoped.arrive_and_wait();
          for (int i = 0; i != 1000; ++i)
            if (q_canonicalizer() != mine) ++mismatches;
        }
        if (q_canonicalizer()) ++mismatches;
      });
    }
    for (auto& thread : threads) thread.join();
    CHECK(mismatches == 0);
    CHECK(!q_canonicalizer());
  }

  SECTION("parallel workers see the scoped context of the caller") {
    const auto mine = std::make_shared<NullTensorCanonicalizer>();
    std::vector<int> items(64);
    std::atomic<int> mismatches = 0;
    {
      auto scoped = set_scoped_default_context(with_q_canonicalizer(mine));
      auto scoped_mbpt = mbpt::set_scoped_default_mbpt_context(
          mbpt::Context({.csv = mbpt::CSV::Yes}));
      sequant::for_each(items, [&](int&) {
        if (q_canonicalizer() != mine) ++mismatches;
        if (mbpt::get_default_mbpt_context().csv() != mbpt::CSV::Yes)
          ++mismatches;
        // nested scopes compose
        const auto inner = std::make_shared<NullTensorCanonicalizer>();
        {
          auto scoped = set_scoped_default_context(with_q_canonicalizer(inner));
          if (q_canonicalizer() != inner) ++mismatches;
        }
        if (q_canonicalizer() != mine) ++mismatches;
      });
      CHECK(sequant::transform_reduce(items, 0, std::plus<int>{}, [&](int) {
              return q_canonicalizer() == mine ? 0 : 1;
            }) == 0);
      CHECK(q_canonicalizer() == mine);
    }
    CHECK(mismatches == 0);

    // after the scope workers see the process-wide context again
    sequant::for_each(items, [&](int&) {
      if (q_canonicalizer()) ++mismatches;
    });
    CHECK(mismatches == 0);
  }

  // unlike for_each, whose execution-policy backend may run serially,
  // parallel_do always runs on num_threads() distinct threads
  SECTION("parallel_do threads see the scoped context of the caller") {
    const auto mine = std::make_shared<NullTensorCanonicalizer>();
    std::atomic<int> invocations = 0;
    std::atomic<int> mismatches = 0;
    std::mutex thread_ids_mtx;
    std::set<std::thread::id> thread_ids;
    {
      auto scoped = set_scoped_default_context(with_q_canonicalizer(mine));
      sequant::parallel_do([&](int) {
        ++invocations;
        {
          std::scoped_lock lock(thread_ids_mtx);
          thread_ids.insert(std::this_thread::get_id());
        }
        if (q_canonicalizer() != mine) ++mismatches;
      });
      CHECK(q_canonicalizer() == mine);
    }
    CHECK(invocations == num_threads());
    CHECK(mismatches == 0);
    if (num_threads() > 1) CHECK(thread_ids.size() > 1);

    sequant::parallel_do([&](int) {
      if (q_canonicalizer()) ++mismatches;
    });
    CHECK(mismatches == 0);
  }

  SECTION("a modification applies to the context of every statistics") {
    const auto labels = [](Statistics s) {
      return get_default_context(s).cardinal_tensor_labels();
    };
    const container::vector<std::wstring> arbitrary_labels{L"A"};
    const container::vector<std::wstring> fermi_labels{L"F"};
    auto scoped =
        set_scoped_default_context(container::map<Statistics, Context>{
            {Statistics::Arbitrary,
             Context(get_default_context())
                 .set_cardinal_tensor_labels(arbitrary_labels)},
            {Statistics::FermiDirac,
             Context(get_default_context())
                 .set_cardinal_tensor_labels(fermi_labels)}});
    const auto mine = std::make_shared<NullTensorCanonicalizer>();
    auto q_canonicalizer_of = [](Statistics s) {
      return get_default_context(s).nondefault_tensor_canonicalizer_ptr(L"Q");
    };
    {
      auto modified = set_scoped_modified_default_context(
          [&mine](Context& ctx) { ctx.set_tensor_canonicalizer(L"Q", mine); });
      CHECK(labels(Statistics::Arbitrary) == arbitrary_labels);
      CHECK(labels(Statistics::FermiDirac) == fermi_labels);
      CHECK(labels(Statistics::BoseEinstein) == arbitrary_labels);
      CHECK(q_canonicalizer_of(Statistics::Arbitrary) == mine);
      CHECK(q_canonicalizer_of(Statistics::FermiDirac) == mine);
    }
    CHECK(labels(Statistics::Arbitrary) == arbitrary_labels);
    CHECK(labels(Statistics::FermiDirac) == fermi_labels);
    CHECK(!q_canonicalizer_of(Statistics::Arbitrary));
    CHECK(!q_canonicalizer_of(Statistics::FermiDirac));
  }

  SECTION("mbpt::load refuses to run under a scoped context") {
    const auto process_wide_version = current_context_version();
    {
      auto scoped = set_scoped_default_context(
          with_q_canonicalizer(std::make_shared<NullTensorCanonicalizer>()));
      CHECK_THROWS_AS(mbpt::load(), Exception);
    }
    CHECK(current_context_version() == process_wide_version);
    CHECK(!q_canonicalizer());
  }

  // e.g. the scopes of successive top-level WickTheorems, which map the
  // normal operator labels to one shared NullTensorCanonicalizer
  SECTION("equal modifications of a context scope equal versions") {
    const auto& shared = NullTensorCanonicalizer::instance();
    REQUIRE(shared == NullTensorCanonicalizer::instance());
    auto scoped_version = [](std::shared_ptr<TensorCanonicalizer> c) {
      auto modified = set_scoped_modified_default_context(
          [&c](Context& ctx) { ctx.set_tensor_canonicalizer(L"Q", c); });
      return current_context_version();
    };
    const auto v1 = scoped_version(shared);
    CHECK(v1 != current_context_version());
    CHECK(scoped_version(shared) == v1);
    CHECK(scoped_version(std::make_shared<NullTensorCanonicalizer>()) != v1);
  }

  SECTION("the current version follows the effective context") {
    const auto v0 = current_context_version();
    CHECK(v0 == get_default_context().version());

    const Context other;
    {
      auto scoped = set_scoped_default_context(other);
      CHECK(current_context_version() == other.version());
      CHECK(current_context_version() != v0);
      {
        auto modified = set_scoped_modified_default_context([](Context& ctx) {
          ctx.set_cardinal_tensor_labels(container::vector<std::wstring>{L"Z"});
        });
        CHECK(current_context_version() != other.version());
        CHECK(current_context_version() != v0);
        CHECK(current_context_version(Statistics::FermiDirac) ==
              current_context_version());
      }
      CHECK(current_context_version() == other.version());

      // a thread without the scope sees the process-wide default
      std::uint64_t seen = 0;
      std::thread([&seen] { seen = current_context_version(); }).join();
      CHECK(seen == v0);
    }
    CHECK(current_context_version() == v0);
  }
}

TEST_CASE("parallel exceptions", "[runtime]") {
  using namespace sequant;

  struct ItemError : Exception {
    explicit ItemError(int item)
        : Exception("item " + std::to_string(item)), item(item) {}
    int item;
  };
  auto rethrown_item = [](const std::exception_ptr& e) {
    try {
      std::rethrow_exception(e);
    } catch (const ItemError& error) {
      return error.item;
    } catch (...) {
    }
    return -1;
  };

  const auto nthreads = num_threads();
  set_num_threads(4);
  auto restore_nthreads = sequant::detail::make_scope_exit(
      [nthreads] { set_num_threads(nthreads); });

  std::vector<int> items(16);
  std::iota(items.begin(), items.end(), 0);

  SECTION("for_each rethrows a single exception as is") {
    std::atomic<int> ran = 0;
    CHECK_THROWS_AS(sequant::for_each(items,
                                      [&ran](int& i) {
                                        ++ran;
                                        if (i == 5) throw ItemError(i);
                                      }),
                    ItemError);
    // the other items were not abandoned
    CHECK(ran == 16);
  }

  SECTION("for_each collects several exceptions, by item") {
    try {
      sequant::for_each(items, [](int& i) {
        if (i % 5 == 1) throw ItemError(i);
      });
      FAIL("no exception");
    } catch (const ParallelExceptions& e) {
      REQUIRE(e.exceptions().size() == 3);
      for (std::size_t k = 0; k != 3; ++k) {
        CHECK(e.exceptions()[k].first == 5 * k + 1);
        CHECK(rethrown_item(e.exceptions()[k].second) ==
              static_cast<int>(5 * k + 1));
      }
      CHECK(std::string(e.what()).find("item 1") != std::string::npos);
    }
  }

  SECTION("nested exceptions are attributed to the outer item") {
    std::vector<int> outer{0, 1, 2};
    try {
      sequant::for_each(outer, [&items](int& o) {
        if (o == 0) return;
        sequant::for_each(items, [o](int& i) {
          if (i < o) throw ItemError(i);
        });
      });
      FAIL("no exception");
    } catch (const ParallelExceptions& e) {
      // item 1 throws once (rethrown as is), item 2 twice (ParallelExceptions)
      REQUIRE(e.exceptions().size() == 3);
      CHECK(e.exceptions()[0].first == 1);
      CHECK(e.exceptions()[1].first == 2);
      CHECK(e.exceptions()[2].first == 2);
    }
  }

  SECTION("transform_reduce") {
    CHECK(sequant::transform_reduce(items, 0, std::plus<int>{},
                                    [](int i) { return i; }) == 120);
    CHECK_THROWS_AS(sequant::transform_reduce(items, 0, std::plus<int>{},
                                              [](int i) {
                                                if (i == 7) throw ItemError(i);
                                                return i;
                                              }),
                    ItemError);
    CHECK_THROWS_AS(sequant::transform_reduce(items, 0, std::plus<int>{},
                                              [](int i) {
                                                if (i > 13) throw ItemError(i);
                                                return i;
                                              }),
                    ParallelExceptions);
  }

  SECTION("parallel_do") {
    CHECK_THROWS_AS(sequant::parallel_do([](int thread_id) {
                      if (thread_id == 0) throw ItemError(thread_id);
                    }),
                    ItemError);
    try {
      sequant::parallel_do([](int thread_id) { throw ItemError(thread_id); });
      FAIL("no exception");
    } catch (const ParallelExceptions& e) {
      REQUIRE(e.exceptions().size() == 4);
      for (std::size_t k = 0; k != 4; ++k)
        CHECK(rethrown_item(e.exceptions()[k].second) == static_cast<int>(k));
    }
  }
}

// the helper changes the canonicalization options of the context in effect
// for every Statistics and nothing else, i.e. a context specific to one
// Statistics keeps its other settings
TEST_CASE("scoped_canonicalize_options", "[runtime]") {
  using namespace sequant;
  auto fermi = get_default_context(Statistics::FermiDirac);
  fermi.set(Vacuum::Physical);
  auto arbitrary = get_default_context();
  arbitrary.set(Vacuum::SingleProduct);
  auto outer = set_scoped_default_context(container::map<Statistics, Context>{
      {Statistics::FermiDirac, fermi}, {Statistics::Arbitrary, arbitrary}});
  const auto opts = CanonicalizeOptions::default_options().copy_and_set(
      container::set<Index>{Index{L"i_1"}});
  REQUIRE(
      get_default_context(Statistics::FermiDirac).canonicalization_options() !=
      opts);
  {
    auto inner = tests::scoped_canonicalize_options(opts);
    CHECK(get_default_context(Statistics::FermiDirac).vacuum() ==
          Vacuum::Physical);
    CHECK(get_default_context().vacuum() == Vacuum::SingleProduct);
    CHECK(get_default_context(Statistics::FermiDirac)
              .canonicalization_options() == opts);
    CHECK(get_default_context().canonicalization_options() == opts);
  }
  CHECK(get_default_context(Statistics::FermiDirac).vacuum() ==
        Vacuum::Physical);
  CHECK(
      get_default_context(Statistics::FermiDirac).canonicalization_options() !=
      opts);
}

// a pin scopes a copy of the contexts in effect, with their versions, that a
// change of the process-wide contexts made meanwhile does not reach; under a
// scoped context it installs nothing
TEST_CASE("pin_default_contexts", "[runtime]") {
  using namespace sequant;
  using Contexts = container::map<Statistics, Context>;
  REQUIRE(detail::implicit_context_overlay<Contexts>() == nullptr);
  const auto version = current_contexts_version();
  const auto vacuum = get_default_context().vacuum();
  const auto other_vacuum =
      vacuum == Vacuum::Physical ? Vacuum::SingleProduct : Vacuum::Physical;
  {
    auto pin = pin_default_contexts();
    const auto* overlay = detail::implicit_context_overlay<Contexts>();
    REQUIRE(overlay != nullptr);
    CHECK(current_contexts_version() == version);
    auto changed = get_default_context();
    changed.set(other_vacuum);
    set_default_context(changed);
    CHECK(get_default_context().vacuum() == vacuum);
    auto inner = pin_default_contexts();
    CHECK(detail::implicit_context_overlay<Contexts>() == overlay);
  }
  CHECK(get_default_context().vacuum() == other_vacuum);
  auto restored = get_default_context();
  restored.set(vacuum);
  set_default_context(restored);
  CHECK(current_contexts_version() == version);
}
