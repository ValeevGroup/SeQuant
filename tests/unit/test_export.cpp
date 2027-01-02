#include <catch2/catch_all.hpp>
#include <catch2/catch_test_macros.hpp>

#include "test_export.hpp"

#include <SeQuant/core/export/export.hpp>
#include <SeQuant/core/export/export_expr.hpp>
#include <SeQuant/core/export/export_node.hpp>
#include <SeQuant/core/export/expression_group.hpp>
#include <SeQuant/core/export/generation_optimizer.hpp>
#include <SeQuant/core/export/itf.hpp>
#include <SeQuant/core/export/julia_itensor.hpp>
#include <SeQuant/core/export/julia_tensor_kit.hpp>
#include <SeQuant/core/export/julia_tensor_operations.hpp>
#include <SeQuant/core/export/name_recycling.hpp>
#include <SeQuant/core/export/python_einsum.hpp>
#include <SeQuant/core/export/reordering_context.hpp>
#include <SeQuant/core/export/stack_checker.hpp>
#include <SeQuant/core/export/text_generator.hpp>
#include <SeQuant/core/index_basis_registry.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/irreps/any.hpp>
#include <SeQuant/core/irreps/propagation.hpp>
#include <SeQuant/core/irreps/z2_algebra.hpp>
#include <SeQuant/core/optimize/optimize.hpp>
#include <SeQuant/core/rational.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/string.hpp>

#include "catch2_sequant.hpp"

#include <boost/algorithm/string.hpp>

#include <filesystem>
#include <fstream>
#include <optional>
#include <ranges>
#include <string>
#include <tuple>
#include <vector>

using namespace sequant;

std::vector<std::vector<std::size_t>> twoElectronIntegralSymmetries() {
  // Symmetries of spin-summed (skeleton) two-electron integrals
  return {
      // g^{pq}_{rs}
      {0, 1, 2, 3},
      // g^{ps}_{rq}
      {0, 3, 2, 1},
      // g^{rq}_{ps}
      {2, 1, 0, 3},
      // g^{rs}_{pq}
      {2, 3, 0, 1},

      // g^{qp}_{sr}
      {1, 0, 3, 2},
      // g^{qr}_{sp}
      {1, 2, 3, 0},
      // g^{sp}_{qr}
      {3, 0, 1, 2},
      // g^{sr}_{qp}
      {3, 2, 1, 0},
  };
}

std::vector<std::filesystem::path> enumerate_export_tests() {
#ifndef SEQUANT_UNIT_TESTS_SOURCE_DIR
#error \
    "Need source dir for unit tests in order to locate directory for export test files"
#endif
  std::filesystem::path base_dir = SEQUANT_UNIT_TESTS_SOURCE_DIR;
  base_dir /= "export_tests";

  if (!std::filesystem::is_directory(base_dir)) {
    throw sequant::Exception("Invalid base dir for export tests");
  }

  std::vector<std::filesystem::path> files;

  for (std::filesystem::path current :
       std::filesystem::directory_iterator(base_dir)) {
    if (current.extension() == ".export_test") {
      files.push_back(std::move(current));
    }
  }

  return files;
}

// clang-format off
using KnownGenerators = std::tuple<
    TextGenerator<TextGeneratorContext>,
    JuliaITensorGenerator<JuliaITensorGeneratorContext>,
    JuliaTensorKitGenerator<JuliaTensorKitGeneratorContext>,
    JuliaTensorOperationsGenerator<JuliaTensorOperationsGeneratorContext>,
    NumPyEinsumGenerator,
    PyTorchEinsumGenerator,
    ItfGenerator<ItfContext>
>;
// clang-format on

template <typename Generator>
std::string get_format_name() {
  Generator g;

  return g.get_format_name();
}

template <typename... Generator>
std::set<std::string> known_format_names(std::tuple<Generator...>) {
  std::set<std::string> names;

  (names.insert(get_format_name<Generator>()), ...);

  return names;
}

void configure_context_defaults(TextGeneratorContext &) {}

void configure_context_defaults(ItfContext &ctx) {
  auto registry = get_default_context().index_basis_registry();
  IndexSpace occ = registry->retrieve_space("i");
  IndexSpace virt = registry->retrieve_space("a");
  IndexSpace aux = registry->retrieve_space("x");
  IndexSpace act = registry->retrieve_space("u");

  ctx.set_tag(occ, "c");
  ctx.set_tag(virt, "e");
  ctx.set_tag(aux, "x");
  ctx.set_tag(act, "a");

  ctx.set_name(occ, "Closed");
  ctx.set_name(virt, "External");
  ctx.set_name(aux, "Auxiliary");
  ctx.set_name(act, "Active");
}

void configure_context_defaults(JuliaTensorOperationsGeneratorContext &ctx) {
  auto registry = get_default_context().index_basis_registry();
  IndexSpace occ = registry->retrieve_space("i");
  IndexSpace virt = registry->retrieve_space("a");
  IndexSpace aux = registry->retrieve_space("x");

  ctx.set_dim(occ, "nocc");
  ctx.set_dim(virt, "nv");
  ctx.set_dim(aux, "naux");

  ctx.set_tag(occ, "o");
  ctx.set_tag(virt, "v");
  ctx.set_tag(aux, "x");
}

void configure_context_defaults(NumPyEinsumGeneratorContext &ctx) {
  auto registry = get_default_context().index_basis_registry();
  IndexSpace occ = registry->retrieve_space("i");
  IndexSpace virt = registry->retrieve_space("a");
  IndexSpace aux = registry->retrieve_space("x");

  ctx.set_shape(occ, "nocc");
  ctx.set_shape(virt, "nvirt");
  ctx.set_shape(aux, "naux");

  ctx.set_tag(occ, "o");
  ctx.set_tag(virt, "v");
  ctx.set_tag(aux, "x");
}

void configure_context_defaults(PyTorchEinsumGeneratorContext &ctx) {
  auto registry = get_default_context().index_basis_registry();
  IndexSpace occ = registry->retrieve_space("i");
  IndexSpace virt = registry->retrieve_space("a");
  IndexSpace aux = registry->retrieve_space("x");

  ctx.set_shape(occ, "nocc");
  ctx.set_shape(virt, "nvirt");
  ctx.set_shape(aux, "naux");

  ctx.set_tag(occ, "o");
  ctx.set_tag(virt, "v");
  ctx.set_tag(aux, "x");
}

void add_to_context(TextGeneratorContext &ctx, std::string_view key,
                    std::string_view value) {
  if (key == "batch_indices") {
    std::vector<Index> indices;
    for (auto current : std::ranges::views::split(value, ',')) {
      Index idx(std::string(current.begin(), current.end()));
      indices.push_back(idx);
    }

    ctx.set_batch_indices(indices);
  } else {
    throw Exception(
        "Unsupported key in TextGenerator context specification: '" +
        std::string(key) + "'");
  }
}
/// Sets the IRREPs of tensors based on a specification of the form
/// "t:B1|Gx, f:A" (IRREP sets of tensors by label) if the context's IRREP
/// algebra uses the given group
template <typename Group>
bool set_irreps_by_label(ItfContext &ctx, std::string_view spec) {
  using Irrep = Z2Irrep<Group>;

  if (!ctx.has_irrep_context() ||
      ctx.irrep_context().as<Z2Algebra<Group>>() == nullptr) {
    return false;
  }

  container::map<std::wstring, IrrepSet<Irrep>> irreps;
  for (auto entry : std::ranges::views::split(spec, ',')) {
    std::string current(entry.begin(), entry.end());
    boost::trim(current);
    auto pos = current.find(':');
    if (pos == std::string::npos) {
      throw Exception("Malformed IRREP specification '" + current + "'");
    }

    IrrepSet<Irrep> set;
    for (auto name : std::ranges::views::split(
             std::string_view(current).substr(pos + 1), '|')) {
      set.insert(make_irrep<Group>(std::string_view(name.begin(), name.end())));
    }

    irreps.emplace(toUtf16(current.substr(0, pos)), std::move(set));
  }

  ctx.set_irrep_context(IrrepContext<Z2Algebra<Group>>(
      resolve_by_label<Irrep>(std::move(irreps))));

  return true;
}

template <typename Group>
void set_point_group(ItfContext &ctx) {
  ctx.set_irrep_context(
      IrrepContext<Z2Algebra<Group>>(resolve_by_label<Z2Irrep<Group>>({})));
}

void add_to_context(ItfContext &ctx, std::string_view key,
                    std::string_view value) {
  if (key == "point_group") {
    if (value == "symbolic") {
      set_point_group<NoConcreteGroup>(ctx);
    } else if (value == "D2") {
      set_point_group<point_groups::D2>(ctx);
    } else if (value == "D2h") {
      set_point_group<point_groups::D2h>(ctx);
    } else {
      throw Exception("Unsupported point group '" + std::string(value) + "'");
    }
  } else if (key == "irreps") {
    if (!set_irreps_by_label<NoConcreteGroup>(ctx, value) &&
        !set_irreps_by_label<point_groups::D2>(ctx, value) &&
        !set_irreps_by_label<point_groups::D2h>(ctx, value)) {
      throw Exception("'irreps' requires a preceding 'point_group'");
    }
  } else if (key == "batch_indices") {
    std::vector<Index> indices;
    for (auto current : std::ranges::views::split(value, ',')) {
      Index idx(std::string(current.begin(), current.end()));
      indices.push_back(idx);
    }

    ctx.set_batch_indices(indices);
  } else {
    throw Exception("Unsupported key in ITF context specification: '" +
                    std::string(key) + "'");
  }
}
void add_to_context(PythonEinsumGeneratorContext &, std::string_view,
                    std::string_view) {
  // PythonEinsumGeneratorContext doesn't support context specifications
}
void add_to_context(JuliaTensorOperationsGeneratorContext &ctx,
                    std::string_view key, std::string_view value) {
  auto parse_space_map = [](std::string_view spec) {
    auto pos = spec.find("->");
    if (pos == std::string_view::npos) {
      throw sequant::Exception("Malformed space map");
    }

    std::string space(spec.substr(0, pos));
    std::string map(spec.substr(pos + 2));

    boost::trim(space);
    boost::trim(map);

    return std::make_pair(
        get_default_context().index_basis_registry()->retrieve_space(space),
        std::string(map));
  };

  if (key == "tag") {
    auto [space, tag] = parse_space_map(value);
    ctx.set_tag(space, tag);
  } else if (key == "dim") {
    auto [space, dim] = parse_space_map(value);
    ctx.set_dim(space, dim);
  } else {
    throw sequant::Exception(
        "Unsupported key in Julia context specification '" + std::string(key) +
        "'");
  }
}

template <typename Context>
void add_to_context(Context &ctx, const std::string &line) {
  auto pos = line.find(":");
  if (pos == std::string::npos) {
    throw sequant::Exception(
        "Malformed context specification: missing ':' in '" + line + "'");
  }

  std::string key = line.substr(0, pos);
  boost::trim(key);
  std::string value = line.substr(pos + 1);
  boost::trim(value);

  if (key.empty()) {
    throw sequant::Exception("Malformed context specification: Empty key");
  }
  if (value.empty()) {
    throw sequant::Exception("Malformed context specification: Empty value");
  }

  add_to_context(ctx, key, value);
}

std::vector<ExpressionGroup<>> parse_expression_spec(const std::string &spec,
                                                     bool retain_braket) {
  std::vector<ExpressionGroup<>> groups;

  std::istringstream in(spec);

  for (std::string line; std::getline(in, line);) {
    boost::trim(line);
    if (line.empty()) {
      continue;
    }

    if (line.starts_with("section") && line.ends_with(":")) {
      std::string name = line.substr(7, line.size() - 7 - 1);
      boost::trim(name);
      SEQUANT_ASSERT(!name.empty());
      groups.emplace_back(std::move(name));
      continue;
    }

    if (groups.empty()) {
      groups.emplace_back();
    }

    try {
      ResultExpr res = deserialize<ResultExpr>(
          line, {.def_perm_symm = Symmetry::Nonsymm,
                 .def_braket_symm = BraKetSymmetry::Nonsymm,
                 .def_col_symm = ColumnSymmetry::Nonsymm});
      groups.back().add(to_export_tree(res, retain_braket));
    } catch (...) {
      ExprPtr expr =
          deserialize(line, {.def_perm_symm = Symmetry::Nonsymm,
                             .def_braket_symm = BraKetSymmetry::Nonsymm,
                             .def_col_symm = ColumnSymmetry::Nonsymm});
      groups.back().add(to_export_tree(expr, retain_braket));
    }
  }

  return groups;
}

TEMPLATE_LIST_TEST_CASE("export_tests", "[export]", KnownGenerators) {
  using CurrentGen = TestType;
  using CurrentCtx = CurrentGen::Context;

  auto resetter = to_export_context();
  // the generated code is real arithmetic: the test tensors live over a real
  // basis, where the `S` braket letter is derivable
  auto real_basis = tests::scoped_real_basis();

  REQUIRE(Index(L"i_1") < Index(L"a_1"));

  // Safe-guard that template magic works
  const std::size_t n_generators = 7;

  const std::set<std::string> known_formats =
      known_format_names(KnownGenerators{});
  REQUIRE(known_formats.size() == n_generators);

  const std::vector<std::filesystem::path> test_files =
      enumerate_export_tests();
  REQUIRE(!test_files.empty());

  for (const std::filesystem::path &current : test_files) {
    const std::string section_name =
        current.filename().string() + " - " + CurrentGen{}.get_format_name();

    SECTION(section_name) {
      StackCheckingGenerator<CurrentGen> generator{CurrentGen{}};
      CurrentCtx context;

      configure_context_defaults(context);

      // Parse test file
      std::optional<std::string> expected_output;
      std::string expression_spec;
      {
        std::ifstream in(current.native());
        bool finished_expr = false;
        bool inside_meta = false;
        bool set_format = false;
        std::string current_format;
        for (std::string line; std::getline(in, line);) {
          if (line.starts_with("=====")) {
            finished_expr = true;
            set_format = false;
            inside_meta = !inside_meta;
          } else if (!finished_expr) {
            expression_spec += line;
            expression_spec += "\n";
          } else if (inside_meta) {
            if (line.starts_with("#")) {
              // Comment
              continue;
            }
            if (!set_format) {
              current_format = boost::trim_copy(line);
              if (known_formats.find(current_format) == known_formats.end()) {
                FAIL("Unknown format '" + current_format + "'");
              }
              set_format = true;
            } else if (current_format == generator.get_format_name()) {
              // Context definition
              add_to_context(context, line);
            }
          } else if (current_format == generator.get_format_name()) {
            if (expected_output.has_value()) {
              expected_output.value() += "\n";
              expected_output.value() += line;
            } else {
              expected_output = line;
            }
          }
        }
      }

      if (!expected_output.has_value()) {
        // This is not a test case for the current generator
        continue;
      }

      REQUIRE(!expression_spec.empty());

      auto groups = parse_expression_spec(
          expression_spec, std::same_as<CurrentGen, JuliaTensorKitGenerator<>>);
      REQUIRE(!groups.empty());

      export_groups<>(groups, generator, context);

      REQUIRE_THAT(generator.get_generated_code(),
                   DiffedStringEquals(expected_output.value()));
    }
  }
}

TEST_CASE("export", "[export]") {
  auto resetter = to_export_context();

  SECTION("reordering_context") {
    // the `S` braket letters below are derivable only over a real basis
    auto real_basis = tests::scoped_real_basis();
    REQUIRE(Index(L"i_1").space().dimension() >
            Index(L"u_1").space().dimension());
    REQUIRE(Index(L"a_1").space().dimension() >
            Index(L"i_1").space().dimension());

    std::vector<std::pair<std::wstring, std::array<std::string, 3>>> tests = {
        // Unchanged
        {L"t{a1;i1}:N-N-N",
         {"t{a1;i1}:N-N-N", "t{a1;i1}:N-N-N", "t{a1;i1}:N-N-N"}},
        {L"t{a1,a2;i1,i2}:N-N-S",
         {"t{a1,a2;i1,i2}:N-N-S", "t{a1,a2;i1,i2}:N-N-S",
          "t{a1,a2;i1,i2}:N-N-S"}},
        // Bra resorting
        {L"t{a1,i1}:S-N-S",
         {"t{;;i1,a1}:N-N-N", "t{a1,i1}:S-N-S", "t{a1,i1}:S-N-S"}},
        {L"t{i1,a1}:S-N-S",
         {"t{i1,a1}:S-N-S", "t{;;a1,i1}:N-N-N", "t{i1,a1}:S-N-S"}},
        // Ket resorting
        {L"t{;a1,i1}:S-N-S",
         {"t{;;i1,a1}:N-N-N", "t{;a1,i1}:S-N-S", "t{;a1,i1}:S-N-S"}},
        {L"t{;i1,a1}:S-N-S",
         {"t{;i1,a1}:S-N-S", "t{;;a1,i1}:N-N-N", "t{;i1,a1}:S-N-S"}},
        {L"t{;u1,a1}:S-N-S",
         {"t{;u1,a1}:S-N-S", "t{;;a1,u1}:N-N-N", "t{;u1,a1}:S-N-S"}},
        // BraKet swapping
        {L"t{a1;i1}:N-S-N",
         {"t{;;i1,a1}:N-N-N", "t{a1;i1}:N-S-N", "t{a1;i1}:N-S-N"}},
        {L"t{i1;a1}:N-S-N",
         {"t{i1;a1}:N-S-N", "t{;;a1,i1}:N-N-N", "t{i1;a1}:N-S-N"}},
        // Aux prioritization
        {L"t{i1;;a1}:N-N-N",
         {"t{i1;;a1}:N-N-N", "t{;;a1,i1}:N-N-N", "t{i1;;a1}:N-N-N"}},
        {L"t{a1;;i1}:N-N-N",
         {"t{;;i1,a1}:N-N-N", "t{a1;;i1}:N-N-N", "t{a1;;i1}:N-N-N"}},
        // Column-resorting (particle-symmetry)
        {L"t{i1,i2;u1,a1}:N-N-S",
         {"t{i1,i2;u1,a1}:N-N-S", "t{;;i2,i1,a1,u1}:N-N-N",
          "t{i1,i2;u1,a1}:N-N-S"}},
        {L"t{u1,a1;i1,i2}:N-N-S",
         {"t{u1,a1;i1,i2}:N-N-S", "t{;;a1,u1,i2,i1}:N-N-N",
          "t{u1,a1;i1,i2}:N-N-S"}},
        {L"t{u1,a1;i1,u2}:N-N-S",
         {"t{u1,a1;i1,u2}:N-N-S", "t{;;a1,u1,u2,i1}:N-N-N",
          "t{u1,a1;i1,u2}:N-N-S"}},
        {L"t{i1,u2;u1,a1}:N-N-S",
         {"t{i1,u2;u1,a1}:N-N-S", "t{;;u2,i1,a1,u1}:N-N-N",
          "t{i1,u2;u1,a1}:N-N-S"}},
        // combined
        {L"t{u1,a1;u2,i1}:N-S-S",
         {"t{;;u2,i1,u1,a1}:N-N-N", "t{;;a1,u1,i1,u2}:N-N-N",
          "t{u1,a1;u2,i1}:N-S-S"}},
    };

    ReorderingContext ctx(MemoryLayout::Unspecified);

    for (MemoryLayout layout :
         {MemoryLayout::RowMajor, MemoryLayout::ColumnMajor,
          MemoryLayout::Unspecified}) {
      CAPTURE(layout);

      ctx.set_memory_layout(layout);

      for (const auto &[input, candidates] : tests) {
        CAPTURE(toUtf8(input));

        const std::string &expected =
            candidates.at(static_cast<std::size_t>(layout));

        Tensor tensor =
            deserialize(input, {.def_perm_symm = Symmetry::Nonsymm,
                                .def_braket_symm = BraKetSymmetry::Nonsymm,
                                .def_col_symm = ColumnSymmetry::Nonsymm})
                ->as<Tensor>();
        bool rewritten = ctx.rewrite(tensor);
        REQUIRE_THAT(tensor, EquivalentTo(expected));
        REQUIRE(rewritten == (toUtf8(input) != expected));
      }
    }
  }

  SECTION("reordering_context with a named basis") {
    // ã: a basis of a (extent 100) of extent 1000; the slot in ã, not the
    // space, is the one moved to the fastest position
    auto reg = *get_default_context().index_basis_registry();
    const IndexSpace virt = reg.retrieve_space(L"a");
    reg.add(L"ã", virt, 1, {.extent = 1000});
    // the Symm braket pins below are derivable only over a real basis
    tests::declare_real_basis(reg);
    auto ctx_resetter = set_scoped_default_context(
        get_default_context_snapshot().set(std::move(reg)));
    const Index a1(L"a_1"), ã1(L"ã_1");
    REQUIRE(ã1.basis().extent() > a1.basis().extent());
    REQUIRE(ã1.space() == a1.space());

    auto symm = [](const Index &b, const Index &k) {
      return Tensor(L"t", bra{b}, ket{k}, Symmetry::Nonsymm,
                    BraKetSymmetry::Symm, ColumnSymmetry::Nonsymm);
    };
    auto flat = [](const Index &i1, const Index &i2) {
      return Tensor(L"t", bra{}, ket{}, aux{i1, i2}, Symmetry::Nonsymm,
                    BraKetSymmetry::Nonsymm, ColumnSymmetry::Nonsymm);
    };
    // {input, {RowMajor, ColumnMajor}}: the largest slot goes last (row
    // major) or first (column major)
    const std::vector<std::pair<Tensor, std::array<Tensor, 2>>> tests = {
        {symm(a1, ã1), {symm(a1, ã1), flat(ã1, a1)}},
        {symm(ã1, a1), {flat(a1, ã1), symm(ã1, a1)}},
    };
    ReorderingContext ctx(MemoryLayout::Unspecified);
    for (MemoryLayout layout :
         {MemoryLayout::RowMajor, MemoryLayout::ColumnMajor}) {
      CAPTURE(layout);
      ctx.set_memory_layout(layout);
      for (const auto &[input, candidates] : tests) {
        CAPTURE(to_latex(input));
        const Tensor &expected =
            candidates.at(static_cast<std::size_t>(layout));
        Tensor tensor = input;
        const bool rewritten = ctx.rewrite(tensor);
        CHECK(tensor == expected);
        CHECK(rewritten == (input != expected));
      }
    }
  }

  SECTION("reordering_context with densities") {
    // a density is reordered into the aux-only layout like any other tensor
    ReorderingContext ctx(MemoryLayout::ColumnMajor);
    for (const auto &[density, like] :
         {std::pair{L"γ{u1,a1;u2,i1}", L"t{u1,a1;u2,i1}:A-H-S"},
          std::pair{L"Γ{u1,a1;u2,i1}", L"t{u1,a1;u2,i1}:N-H-S"}}) {
      CAPTURE(toUtf8(density));
      Tensor tensor = deserialize(density)->as<Tensor>();
      Tensor reference = deserialize(like)->as<Tensor>();
      bool rewritten = false;
      REQUIRE_NOTHROW(rewritten = ctx.rewrite(tensor));
      REQUIRE(rewritten == ctx.rewrite(reference));
      REQUIRE(rewritten);
      REQUIRE(tensor.bra_rank() == 0);
      REQUIRE(tensor.ket_rank() == 0);
      REQUIRE(tensor.aux() == reference.aux());
    }

    // ... also when exporting
    JuliaTensorOperationsGenerator<> generator;
    JuliaTensorOperationsGeneratorContext julia_ctx;
    for (const auto *space : {"i", "a", "u"})
      julia_ctx.set_tag(
          get_default_context().index_basis_registry()->retrieve_space(space),
          space);
    REQUIRE_NOTHROW(export_expression(
        to_export_tree(deserialize<ResultExpr>(
            L"R{u1,a1;u2,i1} = γ{u1,a1;u2,i1} + Γ{u1,a1;u2,i1}")),
        generator, julia_ctx));
  }

  SECTION("generation_optimizer") {
    StackCheckingGenerator<TextGenerator<TextGeneratorContext>> textgen{
        TextGenerator<TextGeneratorContext>{}};
    GenerationOptimizer<decltype(textgen)> generator(textgen);
    TextGeneratorContext ctx;

    Variable v1{L"v1"};
    Variable v2{L"v2"};
    Variable v3{L"v3"};

    SECTION("unchanged") {
      export_expression(to_export_tree(deserialize<ResultExpr>(L"v1 = 2 v2")),
                        generator, ctx);

      REQUIRE_THAT(generator.get_generated_code(),
                   DiffedStringEquals("Declare variable v1\n"
                                      "Declare variable v2\n"
                                      "\n"
                                      "Create v1 and initialize to zero\n"
                                      "Load v2\n"
                                      "Compute v1 += 2 v2\n"
                                      "Unload v2\n"
                                      "Persist v1\n"));
    }
    SECTION("elided load/unload") {
      SECTION("single") {
        export_expression(
            to_export_tree(deserialize<ResultExpr>(L"v1 = 2 v2 + 4 v2 v3")),
            generator, ctx);

        REQUIRE_THAT(generator.get_generated_code(),
                     DiffedStringEquals("Declare variable v1\n"
                                        "Declare variable v2\n"
                                        "Declare variable v3\n"
                                        "\n"
                                        "Create v1 and initialize to zero\n"
                                        "Load v2\n"
                                        "Load v3\n"
                                        "Compute v1 += 4 v2 v3\n"
                                        "Unload v3\n"
                                        "Compute v1 += 2 v2\n"
                                        "Unload v2\n"
                                        "Persist v1\n"));
      }
      SECTION("multiple") {
        export_expression(to_export_tree(deserialize<ResultExpr>(
                              L"ECC = 2 g{i1,i2;a1,a2} t{a1,a2;i1,i2} "
                              "- g{i1,i2;a1,a2} t{a2,a1;i1,i2}",
                              {.def_braket_symm = Hermiticity::NonHermitian})),
                          generator, ctx);

        REQUIRE_THAT(
            generator.get_generated_code(),
            DiffedStringEquals(
                "Declare index i_1\n"
                "Declare index i_2\n"
                "Declare index a_1\n"
                "Declare index a_2\n"
                "\n"
                "Declare variable ECC\n"
                "\n"
                "Declare tensor g[i_1, i_2, a_1, a_2]\n"
                "Declare tensor t[a_1, a_2, i_1, i_2]\n"
                "\n"
                "Create ECC and initialize to zero\n"
                "Load g[i_1, i_2, a_1, a_2]\n"
                "Load t[a_1, a_2, i_1, i_2]\n"
                "Compute ECC += 2 g[i_1, i_2, a_1, a_2] t[a_1, a_2, i_1, i_2]\n"
                "Compute ECC += -1 g[i_1, i_2, a_1, a_2] t[a_2, a_1, i_1, "
                "i_2]\n"
                "Unload t[a_2, a_1, i_1, i_2]\n"
                "Unload g[i_1, i_2, a_1, a_2]\n"
                "Persist ECC\n"

                ));
      }
      SECTION("index batching") {
        ctx.set_batch_indices(std::vector<Index>{"i_1", "i_2"});

        export_expression(
            to_export_tree(deserialize<ResultExpr>(
                L"R{a1,a2;i1,i2} = A{a1,a2;i1,i2} + A{a3,a4;i1,i2} "
                L"B{a1,a2;a3,a4} + A{a1,a2;i3,i4} B{a3,a4;i1,i2}")),
            generator, ctx);
        REQUIRE_THAT(
            generator.get_generated_code(),
            DiffedStringEquals(
                "Declare index i_1\n"
                "Declare index i_2\n"
                "Declare index i_3\n"
                "Declare index i_4\n"
                "Declare index a_1\n"
                "Declare index a_2\n"
                "Declare index a_3\n"
                "Declare index a_4\n"
                "\n"
                "Declare tensor A[a_3, a_4, i_1, i_2]\n"
                "Declare tensor B[a_3, a_4, i_1, i_2]\n"
                "Declare tensor B[a_1, a_2, a_3, a_4]\n"
                "Declare tensor R[a_1, a_2, i_1, i_2]\n"
                "\n"
                "Start batching over i_1, i_2\n"
                "Create R[a_1, a_2, i_1, i_2] and initialize to zero\n"
                "Load A[a_3, a_4, i_1, i_2]\n"
                "Load B[a_1, a_2, a_3, a_4]\n"
                "Compute R[a_1, a_2, i_1, i_2] += A[a_3, a_4, i_1, i_2] B[a_1, "
                "a_2, a_3, a_4]\n"
                "Unload B[a_1, a_2, a_3, a_4]\n"
                "Compute R[a_1, a_2, i_1, i_2] += A[a_1, a_2, i_1, i_2]\n"
                // Note: this pair of unload/load A must not be eliminated due
                // to differences in their use of batching vs. non-batching
                // indices Hence, the former refers to only a multidimensional
                // slice of A, whereas the latter refers to the full A tensor.
                "Unload A[a_1, a_2, i_1, i_2]\n"
                "Load A[a_1, a_2, i_3, i_4]\n"
                "Load B[a_3, a_4, i_1, i_2]\n"
                "Compute R[a_1, a_2, i_1, i_2] += A[a_1, a_2, i_3, i_4] B[a_3, "
                "a_4, i_1, i_2]\n"
                "Unload B[a_3, a_4, i_1, i_2]\n"
                "Unload A[a_1, a_2, i_3, i_4]\n"
                "Persist R[a_1, a_2, i_1, i_2]\n"
                "End batching\n"));
      }
    }
  }

  SECTION("itf") {
    std::wstring int_label = L"g";
    ItfContext ctx;
    ctx.set_two_electron_integral_label(int_label);

    SECTION("remap_integrals") {
      SECTION("Unchanged") {
        Tensor tensor = deserialize(L"t{i1;a1}:N-N-N")->as<Tensor>();
        bool rewritten = ctx.rewrite(tensor);
        REQUIRE_THAT(tensor, EquivalentTo("t{i1;a1}:N-N-N"));
        REQUIRE_FALSE(rewritten);

        tensor = deserialize(int_label + L"{a1;i1}:N-N-N")->as<Tensor>();
        rewritten = ctx.rewrite(tensor);
        REQUIRE_THAT(tensor, EquivalentTo("g{a1;i1}:N-N-N"));
      }

      // {name, index order of the symmetry-unpermuted integral, expected}
      using Row = std::tuple<const char *, std::vector<Index>, const char *>;
      const auto check_rewrites = [&](const std::vector<Row> &rows) {
        for (const auto &[name, indices, expected] : rows) {
          REQUIRE(indices.size() == 4);

          for (const std::vector<std::size_t> &indexPerm :
               twoElectronIntegralSymmetries()) {
            CAPTURE(name, indexPerm);
            REQUIRE(indexPerm.size() == 4);

            Tensor integral(int_label,
                            bra{indices[indexPerm[0]], indices[indexPerm[1]]},
                            ket{indices[indexPerm[2]], indices[indexPerm[3]]});

            bool rewritten = ctx.rewrite(integral);
            REQUIRE_THAT(integral, EquivalentTo(expected));
            REQUIRE(rewritten);
          }
        }
      };

      SECTION("K") {
        check_rewrites({
            {"occ,occ,occ,occ",
             {L"i_1", L"i_2", L"i_3", L"i_4"},
             "K{i1,i2;i3,i4}"},
            {"virt,virt,occ,occ",
             {L"a_1", L"a_2", L"i_1", L"i_2"},
             "K{a1,a2;i1,i2}"},
            {"virt,virt,virt,virt",
             {L"a_1", L"a_2", L"a_3", L"a_4"},
             "K{a1,a2;a3,a4}"},
        });
      }

      SECTION("J") {
        check_rewrites({
            {"virt,occ,virt,occ",
             {L"a_1", L"i_1", L"a_2", L"i_2"},
             "J{a1,a2;i1,i2}"},
            {"virt,occ,virt,virt",
             {L"a_1", L"i_1", L"a_2", L"a_3"},
             "J{a1,a2;a3,i1}"},
        });
      }
    }
  }
}

TEST_CASE("export reuse-zero not applied to repeated leaf operand",
          "[export]") {
  using Catch::Matchers::ContainsSubstring;

  // Regression test: a tensor that carries ZeroStrategy::ZeroOnReuse (as common
  // subexpression intermediates do - the CSE step marks them overwrite_previous
  // and the exporter translates that into ZeroOnReuse | ZeroOnCreate) and that
  // appears twice within a single contraction (i.e. is contracted with itself)
  // must not be zeroed between its two reads. Previously the second occurrence
  // was mistaken for a result being reused and emitted `.X := 0 * One[]`,
  // wiping the operand immediately before it was read, so the term evaluated to
  // zero.
  auto resetter = to_export_context();

  ItfGenerator<ItfContext> generator;
  ItfContext ctx;
  configure_context_defaults(ctx);

  // The intermediate carries its single index in the aux slot, mirroring a
  // density-fitting-style common subexpression that is contracted with itself.
  const Tensor intermediate = deserialize(L"X{;;x1}")->as<Tensor>();
  ctx.setZeroStrategy(intermediate,
                      ZeroStrategy::ZeroOnReuse | ZeroStrategy::ZeroOnCreate);

  export_expression(
      to_export_tree(deserialize<ResultExpr>(L"ECC = 2 X{;;x1} X{;;x1}")),
      generator, ctx);

  const std::string code = generator.get_generated_code();
  CAPTURE(code);

  // The operand must not be zeroed anywhere in the generated code ...
  CHECK_THAT(code, !ContainsSubstring(":= 0"));
  // ... and the self-contraction must still be computed from the loaded value.
  CHECK_THAT(code, ContainsSubstring("ECC[] += 2 * X:x[") &&
                       ContainsSubstring("] X:x["));
}

TEST_CASE("export-tensor-power-itf", "[export]") {
  // ITF has no element-wise power, so the snapshot files carry no ITF section
  // for a TensorPower; the refusal is asserted here instead
  auto resetter = to_export_context();
  // the `S` braket letter below is derivable only over a real basis
  auto real_basis = tests::scoped_real_basis();

  ItfGenerator<ItfContext> generator;
  ItfContext ctx;
  configure_context_defaults(ctx);

  REQUIRE_THROWS_WITH(
      export_expression(
          to_export_tree(deserialize<ResultExpr>(
              L"I{i_1,i_2;a_1,a_2} = D{i_1,i_2;a_1,a_2}:S-S-S^(-1)")),
          generator, ctx),
      "ITF has no element-wise tensor power");
}

TEST_CASE("export-tensor-power-julia", "[export]") {
  using Catch::Matchers::ContainsSubstring;

  // ITensor and TensorKit have no element-wise power, so the snapshot files
  // carry no section for them on a TensorPower; the refusal is asserted here
  auto resetter = to_export_context();
  // the `S` braket letter below is derivable only over a real basis
  auto real_basis = tests::scoped_real_basis();

  const auto expr = GENERATE(
      as<std::wstring>{}, L"I{i_1,i_2;a_1,a_2} = D{i_1,i_2;a_1,a_2}:S-S-S^(-1)",
      L"R{i_1;a_1} = 2 D{i_1;a_1}:S-S-S^(-1)");
  CAPTURE(toUtf8(expr));

  SECTION("ITensor") {
    JuliaITensorGenerator<> generator;
    JuliaITensorGeneratorContext ctx;
    configure_context_defaults(ctx);

    REQUIRE_THROWS_WITH(
        export_expression(to_export_tree(deserialize<ResultExpr>(expr)),
                          generator, ctx),
        "Julia (ITensor) cannot express an element-wise tensor power");
    // nothing of the refused computation is emitted
    CHECK_THAT(generator.get_generated_code(), !ContainsSubstring("+="));
  }

  SECTION("TensorKit") {
    JuliaTensorKitGenerator<> generator;
    JuliaTensorKitGeneratorContext ctx;
    configure_context_defaults(ctx);

    REQUIRE_THROWS_WITH(
        export_expression(to_export_tree(deserialize<ResultExpr>(expr),
                                         /*retain_braket=*/true),
                          generator, ctx),
        "Julia (TensorKit) cannot express an element-wise tensor power");
    // nothing of the refused computation is emitted
    CHECK_THAT(generator.get_generated_code(), !ContainsSubstring("+="));
  }

  SECTION("TensorOperations: power inside a contraction") {
    JuliaTensorOperationsGenerator<> generator;
    JuliaTensorOperationsGeneratorContext ctx;
    configure_context_defaults(ctx);

    const auto D = deserialize(L"D{i_1;a_1}:S-S-S");
    const auto f = deserialize(L"f{i_1;a_1}");
    const Tensor R = deserialize(L"R{i_1;a_1}")->as<Tensor>();
    const auto prod = ex<Constant>(2) * ex<TensorPower>(D, rational{-1}) * f;
    REQUIRE(prod->is<Product>());

    REQUIRE_THROWS_WITH(
        generator.compute(*prod, R, ctx),
        "Julia TensorOperations: an element-wise power cannot be part of a "
        "contraction");
    CHECK(generator.get_generated_code().empty());
  }
}

TEST_CASE("export-broadcast-sum", "[export]") {
  using Catch::Matchers::ContainsSubstring;

  // ITF, ITensor and TensorKit cannot broadcast a summand over the modes it
  // lacks, so the snapshot files carry no section for them on a broadcast sum
  auto resetter = to_export_context();

  // ε{a_1;} rather than ε{;a_1}: TensorKit cannot load a tensor without bra
  const auto expr =
      GENERATE(as<std::wstring>{}, L"D{i_1;a_1} = ε{a_1;} - ε{i_1;}",
               L"D{i_1;a_1} = ε{a_1;} - ε{i_1;} - E");
  CAPTURE(toUtf8(expr));

  SECTION("ITF") {
    ItfGenerator<ItfContext> generator;
    ItfContext ctx;
    configure_context_defaults(ctx);

    REQUIRE_THROWS_WITH(
        export_expression(to_export_tree(deserialize<ResultExpr>(expr)),
                          generator, ctx),
        "ITF cannot broadcast a summand");
  }

  SECTION("ITensor") {
    JuliaITensorGenerator<> generator;
    JuliaITensorGeneratorContext ctx;
    configure_context_defaults(ctx);

    REQUIRE_THROWS_WITH(
        export_expression(to_export_tree(deserialize<ResultExpr>(expr)),
                          generator, ctx),
        "Julia (ITensor) cannot broadcast a summand");
    CHECK_THAT(generator.get_generated_code(), !ContainsSubstring("+="));
  }

  SECTION("TensorKit") {
    JuliaTensorKitGenerator<> generator;
    JuliaTensorKitGeneratorContext ctx;
    configure_context_defaults(ctx);

    REQUIRE_THROWS_WITH(
        export_expression(to_export_tree(deserialize<ResultExpr>(expr),
                                         /*retain_braket=*/true),
                          generator, ctx),
        "Julia (TensorKit) cannot broadcast a summand");
    CHECK_THAT(generator.get_generated_code(), !ContainsSubstring("+="));
  }

  SECTION("TensorOperations: diagonal of a summand") {
    JuliaTensorOperationsGenerator<> generator;
    JuliaTensorOperationsGeneratorContext ctx;
    configure_context_defaults(ctx);

    REQUIRE_THROWS_WITH(
        export_expression(to_export_tree(deserialize<ResultExpr>(
                              L"D{i_1;a_1} = f{i_1;i_1} + g{i_1;a_1}")),
                          generator, ctx),
        "Julia TensorOperations: cannot take the diagonal of f over index "
        "i_1");
  }

  SECTION("GenerationOptimizer forwards the broadcast") {
    GenerationOptimizer<StackCheckingGenerator<TextGenerator<>>> generator{
        StackCheckingGenerator<TextGenerator<>>{TextGenerator<>{}}};
    TextGeneratorContext ctx;

    export_expression(to_export_tree(deserialize<ResultExpr>(expr)), generator,
                      ctx);
    CHECK_THAT(generator.get_generated_code(),
               ContainsSubstring("+= ε[a_1] (broadcast over i_1)") &&
                   ContainsSubstring("+= -1 ε[i_1] (broadcast over a_1)"));
  }
}

TEST_CASE("generation_optimizer with crossing unload/load pairs", "[export]") {
  // The second term loads its operands in the opposite order of the first one,
  // so that the pairs (Unload v2, Load v2) and (Unload v3, Load v3) cross.
  GenerationOptimizer<
      StackCheckingGenerator<TextGenerator<TextGeneratorContext>>>
      generator{StackCheckingGenerator<TextGenerator<TextGeneratorContext>>{
          TextGenerator<TextGeneratorContext>{}}};
  TextGeneratorContext ctx;

  export_expression(
      to_export_tree(deserialize<ResultExpr>(L"v1 = v3 v2 + v2 v3")), generator,
      ctx);

  REQUIRE_THAT(generator.get_generated_code(),
               DiffedStringEquals("Declare variable v1\n"
                                  "Declare variable v2\n"
                                  "Declare variable v3\n"
                                  "\n"
                                  "Create v1 and initialize to zero\n"
                                  "Load v2\n"
                                  "Load v3\n"
                                  "Compute v1 += v3 v2\n"
                                  "Unload v3\n"
                                  "Load v3\n"
                                  "Compute v1 += v2 v3\n"
                                  "Unload v3\n"
                                  "Unload v2\n"
                                  "Persist v1\n"));
}

TEST_CASE("StackCheckingGenerator", "[export]") {
  const Variable a{L"a"};
  const Variable b{L"b"};
  const Tensor t{L"t", bra{L"i_1"}, ket{L"a_1"}};

  SECTION("stack-like order") {
    MemoryStack stack;
    stack.allocate(a);
    stack.allocate(t);
    stack.allocate(b);
    REQUIRE_NOTHROW(stack.release(b, "unload"));
    REQUIRE_NOTHROW(stack.release(t, "unload"));
    // Allocating again changes the order
    stack.allocate(b);
    REQUIRE_NOTHROW(stack.release(b, "unload"));
    REQUIRE_NOTHROW(stack.release(a, "persist"));
    REQUIRE_NOTHROW(stack.require_empty());
  }

  SECTION("violations") {
    MemoryStack stack;
    REQUIRE_THROWS_AS(stack.release(a, "unload"), Exception);

    stack.allocate(a);
    stack.allocate(b);
    REQUIRE_THROWS_AS(stack.release(a, "unload"), Exception);
    REQUIRE_THROWS_AS(stack.release(t, "unload"), Exception);
    REQUIRE_THROWS_AS(stack.require_empty(), Exception);
  }

  SECTION("generator") {
    StackCheckingGenerator<TextGenerator<TextGeneratorContext>> generator{
        TextGenerator<TextGeneratorContext>{}};
    TextGeneratorContext ctx;

    generator.load(a, false, ctx);
    generator.load(b, false, ctx);
    REQUIRE_THROWS_AS(generator.unload(a, ctx), Exception);
  }
}

TEST_CASE("ExportExpr", "[export]") {
  SECTION("id & equality") {
    Variable v(L"V");

    ExportExpr e1(v);
    ExportExpr e2(v);

    REQUIRE(e1.id() != e2.id());
    REQUIRE(e1 != e2);

    ExportExpr e3 = e1;
    REQUIRE(e1.id() == e3.id());
    REQUIRE(e1 == e3);
  }
}

TEST_CASE("JuliaTensorOperationsGenerator", "[export]") {
  SECTION("load scalar and set to zero") {
    JuliaTensorOperationsGenerator<> generator;
    JuliaTensorOperationsGeneratorContext ctx;
    generator.set_to_zero(Variable(L"x"), ctx);
    generator.load(Variable(L"y"), /*set_to_zero=*/true, ctx);

    REQUIRE(generator.get_generated_code() == "x = 0.0\ny = 0.0\n");
  }

  SECTION("represent element-wise power") {
    auto resetter = to_export_context();
    JuliaTensorOperationsGenerator<> generator;
    JuliaTensorOperationsGeneratorContext ctx;
    configure_context_defaults(ctx);

    const auto D = deserialize(L"D{i_1;a_1}");
    REQUIRE(generator.represent(TensorPower(D, rational{1, 2}), ctx) ==
            "D_ov.^(1//2)");
    REQUIRE(generator.represent(TensorPower(D, rational{-1}), ctx) ==
            "D_ov.^(-1)");
  }
}

TEST_CASE("PythonEinsumGenerator", "[export]") {
  auto resetter = to_export_context();

  auto registry = get_default_context().index_basis_registry();
  IndexSpace occ = registry->retrieve_space("i");
  IndexSpace virt = registry->retrieve_space("a");

  SECTION("NumPy backend - simple contraction") {
    // Create tensors: T[a1, a2] = F[a1, i1] * t[i1, a2]
    auto F = ex<Tensor>(L"F", bra{L"a_1"}, ket{L"i_1"});
    auto t = ex<Tensor>(L"t", bra{L"i_1"}, ket{L"a_2"});
    Tensor T(L"T", bra{L"a_1"}, ket{L"a_2"});

    // Build the expression
    ResultExpr result_expr(T, F * t);

    // Convert to export tree
    auto export_tree = to_export_tree(result_expr);

    // Set up context
    NumPyEinsumGeneratorContext ctx;
    ctx.set_shape(occ, "nocc");
    ctx.set_shape(virt, "nvirt");
    ctx.set_tag(occ, "o");
    ctx.set_tag(virt, "v");

    // Generate code
    NumPyEinsumGenerator generator;
    export_expression(export_tree, generator, ctx);

    std::string code = generator.get_generated_code();

    // Verify generated code contains expected elements
    REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("np.zeros"));
    REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("np.load"));
    REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("np.einsum"));
    REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("optimize=True"));
    REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("T_vv +="));
    REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("np.save"));
  }

  SECTION("PyTorch backend - simple contraction") {
    // Create tensors: T[a1, a2] = F[a1, i1] * t[i1, a2]
    auto F = ex<Tensor>(L"F", bra{L"a_1"}, ket{L"i_1"});
    auto t = ex<Tensor>(L"t", bra{L"i_1"}, ket{L"a_2"});
    Tensor T(L"T", bra{L"a_1"}, ket{L"a_2"});

    ResultExpr result_expr(T, F * t);
    auto export_tree = to_export_tree(result_expr);

    // Set up PyTorch context
    PyTorchEinsumGeneratorContext ctx;
    ctx.set_shape(occ, "nocc");
    ctx.set_shape(virt, "nvirt");
    ctx.set_tag(occ, "o");
    ctx.set_tag(virt, "v");

    PyTorchEinsumGenerator generator;
    export_expression(export_tree, generator, ctx);

    std::string code = generator.get_generated_code();

    // Verify PyTorch-specific code
    REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("torch.zeros"));
    REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("torch.load"));
    REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("torch.einsum"));
    REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("torch.save"));
    REQUIRE_THAT(code, !Catch::Matchers::ContainsSubstring("optimize=True"));
  }

  SECTION("Scalar factor") {
    // Test with scalar prefactor: R = 0.5 * t1 * t2
    Index i1(L"i_1", occ);
    Index i2(L"i_2", occ);
    Index a1(L"a_1", virt);
    Index a2(L"a_2", virt);

    auto t1 = ex<Tensor>(L"t1", bra{L"i_1"}, ket{L"a_1"});
    auto t2 = ex<Tensor>(L"t2", bra{L"i_2"}, ket{L"a_2"});
    Tensor R(L"R", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"});

    ResultExpr result_with_scalar(R, rational(1, 2) * t1 * t2);
    auto export_tree_scalar = to_export_tree(result_with_scalar);

    PyTorchEinsumGeneratorContext ctx;
    ctx.set_shape(occ, "nocc");
    ctx.set_shape(virt, "nvirt");
    ctx.set_tag(occ, "o");
    ctx.set_tag(virt, "v");

    PyTorchEinsumGenerator generator;
    export_expression(export_tree_scalar, generator, ctx);

    std::string code = generator.get_generated_code();

    // Verify scalar factor is included
    REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("1/2"));
    REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("*"));
    REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring(".einsum('"));
  }

  SECTION("Scalar result - energy expression") {
    auto g = ex<Tensor>(L"g", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"});
    auto t = ex<Tensor>(L"t", bra{L"a_1", L"a_2"}, ket{L"i_1", L"i_2"});
    Variable E(L"E");

    ResultExpr result_expr(E, g * t);
    auto export_tree = to_export_tree(result_expr);

    PyTorchEinsumGeneratorContext ctx;
    ctx.set_shape(occ, "nocc");
    ctx.set_shape(virt, "nvirt");
    ctx.set_tag(occ, "o");
    ctx.set_tag(virt, "v");

    PyTorchEinsumGenerator generator;
    export_expression(export_tree, generator, ctx);

    std::string code = generator.get_generated_code();

    // Verify scalar result (einsum ending with "->")
    REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("E +="));
    REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("->'"));
    REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring(".einsum('"));
  }
}

TEST_CASE("export-slot-variance", "[export]") {
  using Catch::Matchers::ContainsSubstring;
  auto resetter = to_export_context();
  auto registry = get_default_context().index_basis_registry();
  const IndexSpace occ = registry->retrieve_space("i");
  const IndexSpace virt = registry->retrieve_space("a");
  auto tensor = [](std::wstring_view spec) {
    return deserialize(spec)->as<Tensor>();
  };
  const Tensor overlap = tensor(L"s{˅a1;˅a2}");
  const Tensor inverse = tensor(L"s{˄a1;˄a2}");
  const Tensor unmarked = tensor(L"s{a1;a2}");
  const Tensor mixed = tensor(L"t{˄a1;i1}");

  // tensors that differ in the variance of a slot have different data, hence
  // different names; a tensor without variances is named as before
  SECTION("ITF") {
    ItfContext ctx;
    ctx.set_tag(occ, "o");
    ctx.set_tag(virt, "v");
    const ItfGenerator<ItfContext> generator;
    CHECK_THAT(generator.represent(overlap, ctx),
               ContainsSubstring("s:vv_dd["));
    CHECK_THAT(generator.represent(inverse, ctx),
               ContainsSubstring("s:vv_uu["));
    CHECK_THAT(generator.represent(unmarked, ctx), ContainsSubstring("s:vv["));
    CHECK_THAT(generator.represent(mixed, ctx), ContainsSubstring("t:vo_un["));
  }
  SECTION("Julia") {
    JuliaTensorOperationsGeneratorContext ctx;
    ctx.set_tag(occ, "o");
    ctx.set_tag(virt, "v");
    const JuliaTensorOperationsGenerator<> generator;
    CHECK_THAT(generator.represent(inverse, ctx),
               ContainsSubstring("s_vv_uu["));
    CHECK_THAT(generator.represent(unmarked, ctx), ContainsSubstring("s_vv["));
  }
  SECTION("text") {
    const TextGenerator<TextGeneratorContext> generator;
    CHECK(generator.represent(inverse, TextGeneratorContext{}) ==
          "s_uu[a_1, a_2]");
    CHECK(generator.represent(unmarked, TextGeneratorContext{}) ==
          "s[a_1, a_2]");
  }
  // the two forms of one label and block are two tensors of an expression
  SECTION("Python einsum") {
    NumPyEinsumGenerator generator;
    NumPyEinsumGeneratorContext ctx;
    ctx.set_shape(occ, "nocc");
    ctx.set_shape(virt, "nvirt");
    ctx.set_tag(occ, "o");
    ctx.set_tag(virt, "v");
    ResultExpr result(Tensor(L"R", bra{L"a_1"}, ket{L"a_4"}),
                      deserialize(L"s{˄a1;˄a2} * f{˅a2;˅a3} * s{˄a3;˄a4} + "
                                  L"s{˅a1;˅a2} * g{˄a2;˄a3} * s{˅a3;˅a4}"));
    export_expression(to_export_tree(result), generator, ctx);
    const auto code = generator.get_generated_code();
    CHECK_THAT(code,
               ContainsSubstring("s_vv_uu") && ContainsSubstring("s_vv_dd") &&
                   ContainsSubstring("f_vv_dd") &&
                   ContainsSubstring("g_vv_uu") && ContainsSubstring("R_vv"));
    CHECK_THAT(code, !ContainsSubstring("R_vv_"));
  }
}

TEST_CASE("export-basis-instance", "[export][basis]") {
  using Catch::Matchers::ContainsSubstring;
  auto resetter = to_export_context();
  const Index y = Index(L"a_7").replace_basis_instance(1);

  auto registry = get_default_context().index_basis_registry();
  const IndexSpace occ = registry->retrieve_space("i");
  const IndexSpace virt = registry->retrieve_space("a");
  const Tensor t(L"t", bra{y}, ket{L"i_1"});
  const Tensor t_null(L"t", bra{L"a_7"}, ket{L"i_1"});

  // a mode in a basis instance appends the instance to its block tag; the
  // generic block is named as before
  SECTION("ITF") {
    ItfContext ctx;
    ctx.set_tag(occ, "o");
    ctx.set_tag(virt, "v");
    const ItfGenerator<ItfContext> generator;
    CHECK_THAT(generator.represent(t, ctx), ContainsSubstring("t:v1o["));
    CHECK_THAT(generator.represent(t_null, ctx), ContainsSubstring("t:vo["));
  }
  SECTION("Julia") {
    JuliaTensorOperationsGeneratorContext ctx;
    ctx.set_tag(occ, "o");
    ctx.set_tag(virt, "v");
    const JuliaTensorOperationsGenerator<> generator;
    CHECK_THAT(generator.represent(t, ctx),
               ContainsSubstring("t_v1o[") && ContainsSubstring("a_7_1"));
    CHECK_THAT(generator.represent(t_null, ctx),
               ContainsSubstring("t_vo[") && ContainsSubstring("a_7"));
  }
  SECTION("Julia TensorKit") {
    // the domain shows the extent the tensor is allocated with
    JuliaTensorKitGeneratorContext ctx;
    ctx.set_tag(occ, "o");
    ctx.set_tag(virt, "v");
    JuliaTensorKitGenerator<> generator;
    generator.create(t, true, ctx);
    const auto code = generator.get_generated_code();
    const auto nv1 = ctx.get_dim(virt) + "_1";
    CHECK_THAT(code, ContainsSubstring("zeros(Float64, " + nv1) &&
                         ContainsSubstring("ℝ^" + nv1));
  }
  SECTION("text") {
    const TextGenerator<TextGeneratorContext> generator;
    CHECK(generator.represent(t, TextGeneratorContext{}) == "t[a_7<;1>, i_1]");
    CHECK(generator.represent(t_null, TextGeneratorContext{}) == "t[a_7, i_1]");
  }
  // the einsum exporters name blocks and shapes per mode, too
  SECTION("Python einsum") {
    auto exported = [&](auto generator, auto ctx) {
      ctx.set_shape(occ, "nocc");
      ctx.set_shape(virt, "nvirt");
      ctx.set_tag(occ, "o");
      ctx.set_tag(virt, "v");
      // the result is in basis 1, so its allocation shows the basis' extent
      ResultExpr result(Tensor(L"R", bra{y}, ket{L"i_1"}),
                        ex<Tensor>(L"f", bra{y}, ket{L"a_1"}) *
                            ex<Tensor>(L"t", bra{L"a_1"}, ket{L"i_1"}));
      export_expression(to_export_tree(result), generator, ctx);
      return generator.get_generated_code();
    };
    for (auto const &code :
         {exported(NumPyEinsumGenerator{}, NumPyEinsumGeneratorContext{}),
          exported(PyTorchEinsumGenerator{}, PyTorchEinsumGeneratorContext{})})
      CHECK_THAT(code, ContainsSubstring("f_v1v") &&
                           ContainsSubstring("t_vo") &&
                           ContainsSubstring("R_v1o") &&
                           ContainsSubstring("(nvirt_1, nocc)"));
  }
  // a tag ending in a digit or `_`, or a dimension name ending in `_`, would
  // make an appended instance ambiguous (v1 + "" vs v + 1, nvirt_ + _1 vs
  // nvirt + _ + 1), so an instance-bearing mode in such a space is refused
  SECTION("ambiguous space tag") {
    const Index z = Index(L"a_7").replace_basis_instance(1);
    const Tensor tz(L"t", bra{z}, ket{L"i_1"});
    const Tensor t0(L"t", bra{L"a_7"}, ket{L"i_1"});
    ItfContext itf_ctx;
    itf_ctx.set_tag(occ, "o");
    itf_ctx.set_tag(virt, "v1");
    const ItfGenerator<ItfContext> itf;
    CHECK_NOTHROW(itf.represent(t0, itf_ctx));
    CHECK_THROWS_AS(itf.represent(tz, itf_ctx), Exception);
    itf_ctx.set_tag(virt, "v_");
    CHECK_THROWS_AS(itf.represent(tz, itf_ctx), Exception);
    JuliaTensorOperationsGeneratorContext julia_ctx;
    julia_ctx.set_tag(occ, "o");
    julia_ctx.set_tag(virt, "v");
    julia_ctx.set_dim(occ, "nocc");
    julia_ctx.set_dim(virt, "nvirt_");
    JuliaTensorOperationsGenerator<JuliaTensorOperationsGeneratorContext> julia;
    CHECK_NOTHROW(julia.create(t0, true, julia_ctx));
    CHECK_THROWS_AS(julia.create(tz, true, julia_ctx), Exception);
    NumPyEinsumGeneratorContext py_ctx;
    py_ctx.set_shape(occ, "nocc");
    py_ctx.set_shape(virt, "nvirt_");
    CHECK_NOTHROW(py_ctx.get_shape_tuple(t0));
    CHECK_THROWS_AS(py_ctx.get_shape_tuple(tz), Exception);
  }

  // a negative instance is spelled with an `_` in place of the minus sign,
  // which no identifier may contain; a letter would read as the tag of a space
  SECTION("negative instance") {
    const Index z = Index(L"a_7").replace_basis_instance(-12);
    const Tensor tz(L"t", bra{z}, ket{L"i_1"});
    ItfContext itf_ctx;
    itf_ctx.set_tag(occ, "o");
    itf_ctx.set_tag(virt, "v");
    CHECK_THAT(ItfGenerator<ItfContext>{}.represent(tz, itf_ctx),
               ContainsSubstring("t:v_12o["));
    // with a space tagged `m`, a letter for the sign would make t{a<;-1>;i}
    // and t{a,u<;1>;i} one block
    const IndexSpace u = registry->retrieve_space("u");
    itf_ctx.set_tag(u, "m");
    const Tensor t_neg(L"t", bra{Index(L"a_1").replace_basis_instance(-1)},
                       ket{L"i_1"});
    const Tensor t_m(
        L"t", bra{Index(L"a_1"), Index(L"u_1").replace_basis_instance(1)},
        ket{L"i_1"});
    const ItfGenerator<ItfContext> itf;
    CHECK(itf.get_name(t_neg, itf_ctx) != itf.get_name(t_m, itf_ctx));
    JuliaTensorOperationsGeneratorContext julia_ctx;
    julia_ctx.set_tag(occ, "o");
    julia_ctx.set_tag(virt, "v");
    CHECK_THAT(JuliaTensorOperationsGenerator<>{}.represent(tz, julia_ctx),
               ContainsSubstring("t_v_12o[") && ContainsSubstring("a_7__12"));
    NumPyEinsumGeneratorContext py_ctx;
    py_ctx.set_shape(occ, "nocc");
    py_ctx.set_shape(virt, "nvirt");
    py_ctx.set_tag(occ, "o");
    py_ctx.set_tag(virt, "v");
    NumPyEinsumGenerator py;
    ResultExpr result(Tensor(L"R", bra{z}, ket{L"i_1"}),
                      ex<Tensor>(L"f", bra{z}, ket{L"a_1"}) *
                          ex<Tensor>(L"t", bra{L"a_1"}, ket{L"i_1"}));
    export_expression(to_export_tree(result), py, py_ctx);
    CHECK_THAT(py.get_generated_code(),
               ContainsSubstring("R_v_12o") && ContainsSubstring("f_v_12v"));
    CHECK_THAT(py.get_generated_code(), !ContainsSubstring("-12"));
    CHECK(py_ctx.get_shape_tuple(tz) == "(nvirt__12, nocc)");
  }
}

TEST_CASE("exported names of marked tensors", "[export]") {
  using namespace sequant;
  auto resetter = to_export_context();
  Tensor t(L"t", bra{L"a_1"}, ket{L"i_1"},
           TensorSymmetries{.conjugation_parity = ConjugationParity::None});
  Tensor ta = t;
  REQUIRE(ta.adjoint() == 1);
  Tensor tk = t;
  REQUIRE(tk.kconjugate() == 1);
  TextGenerator<TextGeneratorContext> gen;
  TextGeneratorContext ctx;
  REQUIRE(gen.represent(t, ctx) == "t[a_1, i_1]");
  REQUIRE(gen.represent(ta, ctx) == "t_adj[i_1, a_1]");
  REQUIRE(gen.represent(tk, ctx) == "t_conj[a_1, i_1]");
}

TEST_CASE("exported names of reordered marked tensors", "[export]") {
  using namespace sequant;
  auto resetter = to_export_context();

  ItfContext ctx;
  configure_context_defaults(ctx);
  ItfGenerator<ItfContext> gen;

  // the array name that the generator produces, without the index-space tags
  auto array_name = [&](const Tensor &tensor) {
    const std::string name = gen.get_name(tensor, ctx);
    return name.substr(0, name.find(':'));
  };

  const Tensor t(
      L"t", bra{L"i_1", L"a_1"}, ket{L"i_2", L"a_2"},
      TensorSymmetries{.perm = Symmetry::Symm,
                       .conjugation_parity = ConjugationParity::None});

  Tensor adjointed = t;
  REQUIRE(adjointed.adjoint() == 1);
  REQUIRE(adjointed.adjointed());
  REQUIRE(array_name(adjointed) == "t_adj");

  Tensor kconjugated = t;
  REQUIRE(kconjugated.kconjugate() == 1);
  REQUIRE(kconjugated.kconjugated());
  REQUIRE(array_name(kconjugated) == "t_conj");

  // the index reordering must leave the array name of a marked tensor alone
  Tensor reordered = t;
  REQUIRE(ctx.rewrite(reordered));
  REQUIRE(array_name(reordered) == "t");

  Tensor reordered_adjointed = adjointed;
  REQUIRE(ctx.rewrite(reordered_adjointed));
  REQUIRE(array_name(reordered_adjointed) == "t_adj");

  Tensor reordered_kconjugated = kconjugated;
  REQUIRE(ctx.rewrite(reordered_kconjugated));
  REQUIRE(array_name(reordered_kconjugated) == "t_conj");

  // the import-name map tells the marked arrays apart from the bare one
  ctx.set_import_name(reordered, "T");
  ctx.set_import_name(reordered_adjointed, "TADJ");
  ctx.set_import_name(reordered_kconjugated, "TCONJ");
  REQUIRE(ctx.import_name(reordered).value() == "T");
  REQUIRE(ctx.import_name(reordered_adjointed).value() == "TADJ");
  REQUIRE(ctx.import_name(reordered_kconjugated).value() == "TCONJ");
}

TEST_CASE("full export of marked tensors", "[export]") {
  using namespace sequant;
  auto resetter = to_export_context();

  const auto t = ex<Tensor>(L"t", bra{L"i_1"}, ket{L"a_2"});
  const auto t_adj = ex<Tensor>(L"t⁺", bra{L"i_1"}, ket{L"a_2"});
  REQUIRE(t_adj->as<Tensor>().adjointed());
  const auto f = ex<Tensor>(L"f", bra{L"a_2"}, ket{L"a_1"});
  const Tensor R(L"R", bra{L"i_1"}, ket{L"a_1"});
  const ResultExpr result(R, t * f + t_adj * f);

  SECTION("itf tells a marked tensor apart from its bare twin") {
    // the reordering leaves these Nonsymm, aux-less tensors alone, so only the
    // marks can keep the two arrays apart
    for (bool rewriting : {true, false}) {
      CAPTURE(rewriting);

      ItfContext ctx;
      configure_context_defaults(ctx);
      ctx.enable_rewriting(rewriting);
      ItfGenerator<ItfContext> gen;
      export_expression(to_export_tree(result), gen, ctx);
      const std::string code = gen.get_generated_code();
      CAPTURE(code);

      // two declarations under two names
      REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("tensor: t:ce["));
      REQUIRE_THAT(code,
                   Catch::Matchers::ContainsSubstring("tensor: t_adj:ce["));
      // and two terminals in the load-strategy bookkeeping: the marked array
      // is one the host code supplies, not one the generated code builds
      REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("load t:ce["));
      REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("load t_adj:ce["));
    }
  }

  SECTION("the text generator tells them apart as well") {
    TextGeneratorContext ctx;
    TextGenerator<TextGeneratorContext> gen;
    export_expression(to_export_tree(result), gen, ctx);
    const std::string code = gen.get_generated_code();
    CAPTURE(code);

    REQUIRE_THAT(
        code, Catch::Matchers::ContainsSubstring("Declare tensor t[i_1, a_2]"));
    REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring(
                           "Declare tensor t_adj[i_1, a_2]"));
    // the marked array is contracted under its own name, in the slot order
    // the `⁺` denotes
    REQUIRE_THAT(code,
                 Catch::Matchers::ContainsSubstring(
                     "Compute R[i_1, a_1] += t_adj[i_1, a_2] f[a_2, a_1]"));
  }

  SECTION("an import name set on the marked tensor as written is honoured") {
    // the name is registered on the tensor that still carries its `⁺`, before
    // any rewrite; the map is keyed on the folded label, which is the name the
    // rest of the pipeline looks up
    ItfContext ctx;
    configure_context_defaults(ctx);
    ctx.set_import_name(t_adj->as<Tensor>(), "TADJ");
    REQUIRE(ctx.import_name(t_adj->as<Tensor>()).value() == "TADJ");

    ItfGenerator<ItfContext> gen;
    export_expression(to_export_tree(ResultExpr(R, t_adj * f)), gen, ctx);
    const std::string code = gen.get_generated_code();
    CAPTURE(code);

    REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("TADJ"));
  }

  SECTION("a K-conjugated terminal is imported under its own name") {
    // over a complex basis a `꙳` is a leaf of its own, so both arrays are
    // terminals and both are imported
    const TensorSymmetries syms{.conjugation_parity = ConjugationParity::None};
    const auto tp = ex<Tensor>(L"t", bra{L"i_1"}, ket{L"a_2"}, syms);
    const auto tc = ex<Tensor>(L"t꙳", bra{L"i_1"}, ket{L"a_2"}, syms);
    REQUIRE(tc->as<Tensor>().kconjugated());

    ItfContext ctx;
    configure_context_defaults(ctx);
    ItfGenerator<ItfContext> gen;
    export_expression(to_export_tree(ResultExpr(R, tp * f + tc * f)), gen, ctx);
    const std::string code = gen.get_generated_code();
    CAPTURE(code);

    REQUIRE_THAT(code,
                 Catch::Matchers::ContainsSubstring("tensor: t:ce[jc], t:ce"));
    REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring(
                           "tensor: t_conj:ce[jc], t_conj:ce"));
    REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("load t:ce[jc]"));
    REQUIRE_THAT(code,
                 Catch::Matchers::ContainsSubstring("load t_conj:ce[jc]"));
  }

  SECTION("the integral remap does not see a marked integral") {
    // the marks are folded into the label before any context rewrite, so a
    // marked integral reaches the g->J/K remap under its own name and is not
    // recognized by it
    const auto g = ex<Tensor>(L"g", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"});
    const auto g_adj =
        ex<Tensor>(L"g⁺", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"});
    REQUIRE(g_adj->as<Tensor>().adjointed());
    const auto t2 = ex<Tensor>(L"t2", bra{L"a_1", L"a_2"}, ket{L"i_2", L"a_3"});
    const Tensor R2(L"R2", bra{L"i_1"}, ket{L"a_3"});

    ItfContext ctx;
    configure_context_defaults(ctx);
    ctx.set_two_electron_integral_label(L"g");
    ItfGenerator<ItfContext> gen;
    export_expression(to_export_tree(ResultExpr(R2, g * t2 + g_adj * t2)), gen,
                      ctx);
    const std::string code = gen.get_generated_code();
    CAPTURE(code);

    // the bare integral is still remapped
    REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("tensor: K:eecc["));
    // the marked one is not
    REQUIRE_THAT(code,
                 Catch::Matchers::ContainsSubstring("tensor: g_adj:ccee["));
    REQUIRE_THAT(code, !Catch::Matchers::ContainsSubstring("K_adj"));
    REQUIRE_THAT(code, !Catch::Matchers::ContainsSubstring("J_adj"));
  }
}

TEST_CASE("a conjugated scalar leaf is named by its folded name throughout",
          "[export]") {
  using namespace sequant;
  auto resetter = to_export_context();

  // ITF has no conjugation spelling for a scalar operand, so a conjugated
  // variable is an object of its own there: the preprocessing materializes a
  // surviving scalar leaf's denoted spelling, and the generator names that
  // object `x_conj[]` wherever it appears -- declaration, load, value, drop
  auto x = ex<Variable>(L"x");
  auto y = ex<Variable>(L"y");
  REQUIRE(x->as<Variable>().conjugate() == 1);
  REQUIRE(y->as<Variable>().conjugate() == 1);
  const auto f = ex<Tensor>(L"f", bra{L"a_1"}, ket{L"a_2"});
  const auto w = ex<Tensor>(L"w", bra{L"a_2"}, ket{L"i_1"});
  const Tensor R(L"R", bra{L"a_1"}, ket{L"i_1"});

  ItfContext ctx;
  configure_context_defaults(ctx);
  REQUIRE((ItfGenerator<ItfContext>{}.prunable_scalars() &
           PrunableScalars::Variables) == PrunableScalars::None);
  ItfGenerator<ItfContext> gen;
  export_expression(
      to_export_tree(ResultExpr(
          R, ex<Product>(ExprPtrList{x, y, f, w}, Product::Flatten::No))),
      gen, ctx);
  const std::string code = gen.get_generated_code();
  CAPTURE(code);

  REQUIRE_THAT(code,
               Catch::Matchers::ContainsSubstring("tensor: x_conj[], x_conj"));
  REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("load x_conj[]"));
  REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("load y_conj[]"));
  // the value position names the same object, so the loaded operand and the
  // one the computation reads are one array
  REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("x_conj[] y_conj[]"));
  REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("drop y_conj[]"));
  REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("drop x_conj[]"));
  // and the array the leaf stores is nowhere in the generated code
  REQUIRE_THAT(code, !Catch::Matchers::ContainsSubstring(" x[]"));
}

TEST_CASE("a marked leaf reaches the generator as the array it denotes",
          "[export]") {
  using namespace sequant;
  auto resetter = to_export_context();

  auto generate = [](const ResultExpr &result) {
    TextGeneratorContext ctx;
    TextGenerator<TextGeneratorContext> gen;
    export_expression(to_export_tree(result), gen, ctx);
    return gen.get_generated_code();
  };

  const auto f = ex<Tensor>(L"f", bra{L"a_1"}, ket{L"a_2"});
  const Tensor R(L"R", bra{L"i_1"}, ket{L"a_2"});

  SECTION("an adjointed leaf is named _adj") {
    Tensor t(L"t", bra{L"a_1"}, ket{L"i_1"});
    REQUIRE(t.adjoint() == 1);
    REQUIRE(t.adjointed());

    const std::string code = generate(ResultExpr(R, ex<Tensor>(t) * f));
    CAPTURE(code);

    // the `⁺` is spelled by the array name, over the slots it denotes
    REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("t_adj[i_1, a_1]"));
    // and the array the leaf stores is nowhere in the generated code
    REQUIRE_THAT(code, !Catch::Matchers::ContainsSubstring(" t["));
  }

  SECTION("a K-conjugated leaf is named _conj") {
    // over this complex basis a `꙳` whose parity leaves it unresolved names
    // an array of its own, which the leaf stores as written
    const TensorSymmetries no_parity{.conjugation_parity =
                                         ConjugationParity::None};
    Tensor r(L"r", bra{L"a_1"}, ket{L"i_1"}, no_parity);
    REQUIRE(r.kconjugate() == 1);
    REQUIRE(r.kconjugated());

    // the dummy pairs r's bra with a ket, as the network requires
    const auto w = ex<Tensor>(L"w", bra{L"a_2"}, ket{L"a_1"});
    const std::string code = generate(ResultExpr(R, ex<Tensor>(r) * w));
    CAPTURE(code);

    REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("r_conj[a_1, i_1]"));
    REQUIRE_THAT(code, !Catch::Matchers::ContainsSubstring(" r["));
  }

  SECTION("an adjointed and K-conjugated leaf is named _adj_conj") {
    // over a complex basis the leaf stores t꙳ (an array of its own) under the
    // adjoint channel's {conj, braket_swap}, and denotes t⁺꙳
    const TensorSymmetries no_parity{.conjugation_parity =
                                         ConjugationParity::None};
    Tensor t(L"t", bra{L"a_1"}, ket{L"i_1"}, no_parity);
    REQUIRE(t.kconjugate() == 1);
    REQUIRE(t.adjoint() == 1);
    REQUIRE(t.adjointed());
    REQUIRE(t.kconjugated());

    const auto w = ex<Tensor>(L"w", bra{L"a_2"}, ket{L"i_1"});
    const Tensor R2(L"R", bra{L"a_2"}, ket{L"a_1"});
    const std::string code = generate(ResultExpr(R2, ex<Tensor>(t) * w));
    CAPTURE(code);

    REQUIRE_THAT(code,
                 Catch::Matchers::ContainsSubstring("t_adj_conj[i_1, a_1]"));
    REQUIRE_THAT(code, !Catch::Matchers::ContainsSubstring(" t["));
    REQUIRE_THAT(code, !Catch::Matchers::ContainsSubstring(" t_conj["));
  }
}

TEST_CASE("a reordered leaf's canonicalization sign reaches the coefficient",
          "[export]") {
  using namespace sequant;
  auto resetter = to_export_context();

  auto generate = [](const ResultExpr &result) {
    TextGeneratorContext ctx;
    TextGenerator<TextGeneratorContext> gen;
    export_expression(to_export_tree(result), gen, ctx);
    return gen.get_generated_code();
  };

  // the block canonicalizer stores the mixed-space bra of an antisymmetric
  // tensor in slot order, i_3,a_1, with the reorder's sign on the leaf's
  // transform; the generated code names the stored array and must carry the
  // sign, which no spelling does
  auto t = [](std::wstring_view b0, std::wstring_view b1) {
    return ex<Tensor>(L"t", bra{Index{b0}, Index{b1}},
                      ket{Index{L"i_1"}, Index{L"i_2"}}, Symmetry::Antisymm,
                      BraKetSymmetry::Nonsymm, ColumnSymmetry::Symm);
  };
  const auto v = ex<Tensor>(L"v", bra{L"i_1", L"i_2"}, ket{L"a_1", L"i_3"});
  const auto u = ex<Tensor>(L"u", bra{L"i_1", L"i_2"}, ket{L"i_3", L"a_1"});

  SECTION("as an operand of a product") {
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
    auto const leaf = binarize(t(L"a_1", L"i_3"));
    SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
    REQUIRE(leaf->canon_phase() == -1);
    REQUIRE(leaf->as_tensor().bra()[0].label() == L"i_3");

    const std::string code =
        generate(ResultExpr(Variable(L"E"), t(L"a_1", L"i_3") * v));
    CAPTURE(code);
    REQUIRE_THAT(
        code, Catch::Matchers::ContainsSubstring("-1 t[i_3, a_1, i_1, i_2]"));
    REQUIRE_THAT(code, !Catch::Matchers::ContainsSubstring("t[a_1"));

    // the spelling already in slot order carries no sign
    const std::string canon =
        generate(ResultExpr(Variable(L"E"), t(L"i_3", L"a_1") * u));
    CAPTURE(canon);
    REQUIRE_THAT(canon,
                 Catch::Matchers::ContainsSubstring(" t[i_3, a_1, i_1, i_2]"));
    REQUIRE_THAT(canon, !Catch::Matchers::ContainsSubstring("-1"));
  }

  SECTION("as a summand") {
    const Tensor R(L"R", bra{L"i_3", L"a_1"}, ket{L"i_1", L"i_2"});
    const std::string code =
        generate(ResultExpr(R, t(L"a_1", L"i_3") + t(L"i_3", L"a_1")));
    CAPTURE(code);
    REQUIRE_THAT(
        code, Catch::Matchers::ContainsSubstring("-1 t[i_3, a_1, i_1, i_2]"));
  }
}

TEST_CASE("a pruned scalar prefactor keeps its conjugation", "[export]") {
  using namespace sequant;
  auto resetter = to_export_context();

  // the text generator prunes every scalar it can
  REQUIRE(TextGenerator<TextGeneratorContext>{}.prunable_scalars() ==
          PrunableScalars::All);

  auto generate = [](const ResultExpr &result) {
    TextGeneratorContext ctx;
    TextGenerator<TextGeneratorContext> gen;
    export_expression(to_export_tree(result), gen, ctx);
    return gen.get_generated_code();
  };

  const auto t = ex<Tensor>(L"t", bra{L"i_1"}, ket{L"a_1"});
  const auto f = ex<Tensor>(L"f", bra{L"a_1"}, ket{L"a_2"});

  // a scalar leaf stores the unmarked spelling, its conjugation riding the
  // node's transform
  auto conjugated_power = []() {
    auto p = ex<Power>(L"x", rational(2));
    REQUIRE(p->as<Power>().conjugate() == 1);
    return p;
  };

  SECTION("pruned out of the tree") {
    // two tensor factors leave the product a subtree to hold the pruned
    // scalar, so the prefactor is taken out of the tree
    const Tensor R(L"R", bra{L"i_1"}, ket{L"a_2"});
    const std::string code =
        generate(ResultExpr(R, conjugated_power() * t * f));
    CAPTURE(code);

    REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("conj(x^2)"));
  }

  SECTION("kept in the tree") {
    // one tensor factor: pruning the scalar would make the tree vanish, so it
    // reaches the generator through the computation instead
    const Tensor R(L"R", bra{L"i_1"}, ket{L"a_1"});
    const std::string code = generate(ResultExpr(R, conjugated_power() * t));
    CAPTURE(code);

    REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("conj(x^2)"));
  }

  SECTION("a conjugated power base is spelled as written") {
    // the base's own marker is part of the stored spelling, not of the
    // transform, and survives the pruning unchanged
    auto x = ex<Variable>(L"x");
    REQUIRE(x->as<Variable>().conjugate() == 1);
    const auto p = ex<Power>(std::move(x), rational(2));

    const Tensor R(L"R", bra{L"i_1"}, ket{L"a_2"});
    const ResultExpr result(R, p * t * f);
    const std::string code = generate(result);
    CAPTURE(code);

    REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("conj(x)^2"));

    // the base is wrapped by the same value-string funnel in every generator,
    // so each spells the power over the wrapped base
    {
      JuliaTensorOperationsGeneratorContext ctx;
      configure_context_defaults(ctx);
      JuliaTensorOperationsGenerator<JuliaTensorOperationsGeneratorContext> gen;
      export_expression(to_export_tree(result), gen, ctx);
      const std::string julia = gen.get_generated_code();
      CAPTURE(julia);
      REQUIRE_THAT(julia, Catch::Matchers::ContainsSubstring("conj(x)^2"));
    }
    {
      auto registry = get_default_context().index_basis_registry();
      NumPyEinsumGeneratorContext ctx;
      ctx.set_shape(registry->retrieve_space("i"), "nocc");
      ctx.set_shape(registry->retrieve_space("a"), "nvirt");
      ctx.set_tag(registry->retrieve_space("i"), "o");
      ctx.set_tag(registry->retrieve_space("a"), "v");
      NumPyEinsumGenerator gen;
      export_expression(to_export_tree(result), gen, ctx);
      const std::string python = gen.get_generated_code();
      CAPTURE(python);
      REQUIRE_THAT(python, Catch::Matchers::ContainsSubstring("np.conj(x)**2"));
    }
  }
}

TEST_CASE("a bare conjugated variable is spelled conj(...)", "[export]") {
  using namespace sequant;
  auto resetter = to_export_context();

  auto registry = get_default_context().index_basis_registry();
  const IndexSpace occ = registry->retrieve_space("i");
  const IndexSpace virt = registry->retrieve_space("a");

  // a conjugated variable's label is the unconjugated one, so the conjugation
  // reaches the generated code only through the wrapping
  auto conjugated_variable = []() {
    auto x = ex<Variable>(L"x");
    REQUIRE(x->as<Variable>().conjugate() == 1);
    return x;
  };
  REQUIRE(conjugated_variable()->as<Variable>().label() == L"x");

  const auto t = ex<Tensor>(L"t", bra{L"i_1"}, ket{L"a_1"});
  const auto f = ex<Tensor>(L"f", bra{L"a_1"}, ket{L"a_2"});
  const Tensor R(L"R", bra{L"i_1"}, ket{L"a_2"});
  const ResultExpr result(R, conjugated_variable() * t * f);

  SECTION("text") {
    TextGeneratorContext ctx;
    configure_context_defaults(ctx);
    TextGenerator<TextGeneratorContext> gen;
    export_expression(to_export_tree(result), gen, ctx);
    const std::string code = gen.get_generated_code();
    CAPTURE(code);

    REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("conj(x)"));
  }

  SECTION("Julia") {
    JuliaTensorOperationsGeneratorContext ctx;
    configure_context_defaults(ctx);
    JuliaTensorOperationsGenerator<JuliaTensorOperationsGeneratorContext> gen;
    export_expression(to_export_tree(result), gen, ctx);
    const std::string code = gen.get_generated_code();
    CAPTURE(code);

    REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("conj(x)"));
  }

  SECTION("Python einsum") {
    NumPyEinsumGeneratorContext ctx;
    ctx.set_shape(occ, "nocc");
    ctx.set_shape(virt, "nvirt");
    ctx.set_tag(occ, "o");
    ctx.set_tag(virt, "v");
    NumPyEinsumGenerator gen;
    export_expression(to_export_tree(result), gen, ctx);
    const std::string code = gen.get_generated_code();
    CAPTURE(code);

    REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("np.conj(x)"));
  }
}

TEST_CASE("a folded name must come from one tensor", "[export]") {
  using namespace sequant;
  auto resetter = to_export_context();

  // `t⁺` is exported as `t_adj`, so a tensor already written `t_adj` would
  // share every label-keyed map with it and the generated code would read one
  // buffer under two readings
  const auto t_adj_written = ex<Tensor>(L"t_adj", bra{L"i_1"}, ket{L"a_2"});
  REQUIRE_FALSE(t_adj_written->as<Tensor>().adjointed());
  const auto t_marked = ex<Tensor>(L"t⁺", bra{L"i_1"}, ket{L"a_2"});
  REQUIRE(t_marked->as<Tensor>().adjointed());
  REQUIRE(export_label(t_marked->as<Tensor>()) ==
          export_label(t_adj_written->as<Tensor>()));
  const auto f = ex<Tensor>(L"f", bra{L"a_2"}, ket{L"a_1"});
  const Tensor R(L"R", bra{L"i_1"}, ket{L"a_1"});

  SECTION("the collision is refused") {
    TextGeneratorContext ctx;
    TextGenerator<TextGeneratorContext> gen;
    REQUIRE_THROWS_AS(
        export_expression(
            to_export_tree(ResultExpr(R, t_adj_written * f + t_marked * f)),
            gen, ctx),
        Exception);
  }

  SECTION("distinct folded names are fine") {
    const auto t = ex<Tensor>(L"t", bra{L"i_1"}, ket{L"a_2"});
    TextGeneratorContext ctx;
    TextGenerator<TextGeneratorContext> gen;
    REQUIRE_NOTHROW(export_expression(
        to_export_tree(ResultExpr(R, t * f + t_marked * f)), gen, ctx));
    const std::string code = gen.get_generated_code();
    CAPTURE(code);
    REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring(
                           "Declare tensor t_adj[i_1, a_2]"));
  }

  SECTION("one tensor used twice is not a collision") {
    TextGeneratorContext ctx;
    TextGenerator<TextGeneratorContext> gen;
    REQUIRE_NOTHROW(export_expression(
        to_export_tree(ResultExpr(R, t_marked * f + t_marked * f)), gen, ctx));
  }

  SECTION("the guard spans every tree of one export") {
    // the declarations of all trees are merged into one global block, so two
    // trees are as much a collision as two factors of one tree
    const Tensor S(L"S", bra{L"i_1"}, ket{L"a_1"});
    std::vector<ExpressionGroup<>> groups;
    groups.emplace_back();
    groups.back().add(to_export_tree(ResultExpr(R, t_adj_written * f)));
    groups.back().add(to_export_tree(ResultExpr(S, t_marked * f)));

    TextGeneratorContext ctx;
    TextGenerator<TextGeneratorContext> gen;
    REQUIRE_THROWS_AS(export_groups<>(std::move(groups), gen, ctx), Exception);
  }
}

TEST_CASE("a folded name must come from one variable", "[export]") {
  using namespace sequant;
  auto resetter = to_export_context();

  // ITF prunes no variable, so a scalar leaf survives and reaches the guard
  ItfContext ctx;
  configure_context_defaults(ctx);
  REQUIRE((ItfGenerator<ItfContext>{}.prunable_scalars() &
           PrunableScalars::Variables) == PrunableScalars::None);

  const auto f = ex<Tensor>(L"f", bra{L"a_1"}, ket{L"a_2"});
  const auto w = ex<Tensor>(L"w", bra{L"a_2"}, ket{L"i_1"});
  const Tensor R(L"R", bra{L"a_1"}, ket{L"i_1"});
  auto product = [](ExprPtrList factors) {
    return ex<Product>(std::move(factors), Product::Flatten::No);
  };

  SECTION("two variables under one folded name are refused") {
    // a conjugated `x` is exported as `x_conj`, so a variable already written
    // `x_conj` would be the same imported scalar under two readings
    auto x = ex<Variable>(L"x");
    REQUIRE(x->as<Variable>().conjugate() == 1);
    const auto x_conj_written = ex<Variable>(L"x_conj");
    REQUIRE_FALSE(x_conj_written->as<Variable>().conjugated());
    REQUIRE(export_label(x->as<Variable>()) ==
            export_label(x_conj_written->as<Variable>()));

    ItfGenerator<ItfContext> gen;
    REQUIRE_THROWS_AS(
        export_expression(
            to_export_tree(
                ResultExpr(R, product(ExprPtrList{x, x_conj_written, f, w}))),
            gen, ctx),
        Exception);
  }

  SECTION("one name from two conjugation parities is refused") {
    // a real `x` and a complex `x` are two variables, which the generated
    // code could only name alike
    const auto x_real = ex<Variable>(L"x", ConjugationParity::Even);
    const auto x_complex = ex<Variable>(L"x");
    REQUIRE(*x_real != *x_complex);
    REQUIRE(export_label(x_real->as<Variable>()) ==
            export_label(x_complex->as<Variable>()));

    ItfGenerator<ItfContext> gen;
    REQUIRE_THROWS_WITH(
        export_expression(
            to_export_tree(
                ResultExpr(R, product(ExprPtrList{x_real, x_complex, f, w}))),
            gen, ctx),
        Catch::Matchers::ContainsSubstring("\"x:E\""));
  }

  SECTION("a variable of definite parity is exported under its name") {
    const auto x_real = ex<Variable>(L"x", ConjugationParity::Even);
    ItfGenerator<ItfContext> gen;
    REQUIRE_NOTHROW(export_expression(
        to_export_tree(ResultExpr(R, product(ExprPtrList{x_real, f, w}))), gen,
        ctx));
    const std::string code = gen.get_generated_code();
    CAPTURE(code);
    REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("load x[]"));
  }

  SECTION("a tensor and a variable of one folded name coexist") {
    // the two are different objects under one name: a scalar operand is never
    // the array a tensor of the same label names, so each keeps its own name
    const auto t_marked = ex<Tensor>(L"T⁺", bra{L"a_1"}, ket{L"a_2"});
    REQUIRE(t_marked->as<Tensor>().adjointed());
    const auto t_adj_written = ex<Variable>(L"T_adj");
    REQUIRE(export_label(t_marked->as<Tensor>()) ==
            export_label(t_adj_written->as<Variable>()));

    ItfGenerator<ItfContext> gen;
    REQUIRE_NOTHROW(export_expression(
        to_export_tree(
            ResultExpr(R, product(ExprPtrList{t_adj_written, t_marked, w}))),
        gen, ctx));
    const std::string code = gen.get_generated_code();
    CAPTURE(code);

    // the scalar under its own name, the array under its tags
    REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("load T_adj[]"));
    REQUIRE_THAT(code, Catch::Matchers::ContainsSubstring("T_adj:ee[bc]"));
  }
}

TEST_CASE("a context rewrite folds a tensor's marks into its label",
          "[export]") {
  using namespace sequant;
  auto resetter = to_export_context();

  ItfContext ctx;
  configure_context_defaults(ctx);
  ctx.set_two_electron_integral_label(L"g");

  // a plain Nonsymm, aux-less tensor gives the reordering nothing to do, so
  // only the fold can report a change
  Tensor bare(L"t", bra{L"i_1"}, ket{L"a_1"});
  REQUIRE_FALSE(ctx.rewrite(bare));
  REQUIRE(bare.label() == L"t");

  Tensor marked(L"t⁺", bra{L"i_1"}, ket{L"a_1"});
  REQUIRE(marked.adjointed());
  REQUIRE(ctx.rewrite(marked));
  REQUIRE(marked.label() == L"t_adj");
  REQUIRE_FALSE(marked.adjointed());
  REQUIRE_FALSE(marked.kconjugated());
  REQUIRE_THAT(marked, EquivalentTo("t_adj{i_1;a_1}"));

  // the fold precedes the two-electron integral remap, which matches on the
  // bare label
  Tensor bare_integral(L"g", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"});
  REQUIRE(ctx.rewrite(bare_integral));
  REQUIRE((bare_integral.label() == L"J" || bare_integral.label() == L"K"));

  Tensor marked_integral(L"g⁺", bra{L"i_1", L"i_2"}, ket{L"a_1", L"a_2"});
  REQUIRE(marked_integral.adjointed());
  REQUIRE(ctx.rewrite(marked_integral));
  REQUIRE(marked_integral.label() == L"g_adj");
  REQUIRE_FALSE(marked_integral.adjointed());
}

namespace {

/// ITF context spelling out (concrete) D2 IRREPs by their 1-based number
class NumberedIrrepItfContext : public ItfContext {
 public:
  std::string irrep_name(const AnyIrrep &irrep) const override {
    const auto *typed = irrep.as<Z2Irrep<point_groups::D2>>();
    REQUIRE(typed != nullptr);
    return std::to_string(typed->concrete() + 1);
  }
};

}  // namespace

TEST_CASE("export-irrep-name", "[export][irreps]") {
  using Catch::Matchers::ContainsSubstring;
  using Irrep = Z2Irrep<point_groups::D2>;
  auto resetter = to_export_context();

  NumberedIrrepItfContext ctx;
  configure_context_defaults(ctx);
  ctx.set_irrep_context(IrrepContext<Z2Algebra<point_groups::D2>>(
      resolve_by_label<Irrep>({{L"t", {make_irrep<point_groups::D2>("B1")}},
                               {L"v", {make_irrep<point_groups::D2>("B2")}},
                               {L"f", {make_irrep<point_groups::D2>("A")}}})));

  auto groups =
      parse_expression_spec("R{a1;i1} = t{a1;i2} f{i2;i3} v{i3;i1}", false);
  ItfGenerator<NumberedIrrepItfContext> generator;
  export_groups<>(groups, generator, ctx);

  const std::string code = generator.get_generated_code();
  // B1 is the 4th IRREP of D2, B3 the 2nd
  CHECK_THAT(code, ContainsSubstring("!Create{type:plain; irrep:4}"));
  CHECK_THAT(code, ContainsSubstring("R:ec // irrep:2"));
  CHECK_THAT(code, ContainsSubstring("v:cc // irrep:3"));
  // f is totally symmetric and therefore not annotated
  CHECK_THAT(code, ContainsSubstring("f:cc[kl], f:cc\n"));
  CHECK_THAT(code, !ContainsSubstring("f:cc //"));
}

TEST_CASE("export-name-recycling-irreps", "[export][irreps]") {
  using point_groups::D2;
  using Irrep = Z2Irrep<D2>;
  auto resetter = to_export_context();

  // X1 is defined in both groups, with the IRREP of its first factor
  auto setup = [](std::wstring first, std::wstring second) {
    ItfContext ctx;
    configure_context_defaults(ctx);
    ctx.set_irrep_context(IrrepContext<Z2Algebra<D2>>(
        resolve_by_label<Irrep>({{L"t", {make_irrep<D2>("B1")}},
                                 {L"v", {make_irrep<D2>("B2")}},
                                 {L"f", {make_irrep<D2>("A")}},
                                 {L"g", {make_irrep<D2>("A")}}})));
    auto groups = parse_expression_spec(
        "section G1:\nX1{a1;i1} = " + toUtf8(first) +
            "{a1;i2} f{i2;i1}\nR1{a1;i1} = X1{a1;i2} g{i2;i1}\n"
            "section G2:\nX1{a1;i1} = " +
            toUtf8(second) +
            "{a1;i2} f{i2;i1}\nR2{a1;i1} = X1{a1;i2} g{i2;i1}\n",
        false);
    return std::make_pair(std::move(ctx), std::move(groups));
  };
  auto overwrites = [](const ExportNode<> &tree) {
    return tree->is_tensor() && tree->as_tensor().label().starts_with(L"X");
  };
  auto label_of = [](const ExpressionGroup<> &group, std::size_t pos) {
    return std::wstring((*std::next(group.begin(), pos))->as_tensor().label());
  };
  auto uses_label = [](const ExpressionGroup<> &group, std::size_t pos,
                       const std::wstring &label) {
    return to_expr(*std::next(group.begin(), pos))->to_latex().find(label) !=
           std::wstring::npos;
  };

  const bool conflicts_only = GENERATE(false, true);
  CAPTURE(conflicts_only);
  const auto compat = opt::ShapeCompatibility::ExactBlock;
  const auto labels = opt::IntermediateNamePool::default_label_generator();

  SECTION("different IRREPs") {
    auto [ctx, groups] = setup(L"t", L"v");
    recycle_intermediate_names(groups, ctx, overwrites, compat, labels,
                               conflicts_only);
    CHECK(label_of(groups[0], 0) != label_of(groups[1], 0));
    // Uses follow the definition
    CHECK(uses_label(groups[0], 1, label_of(groups[0], 0)));
    CHECK(uses_label(groups[1], 1, label_of(groups[1], 0)));
  }

  SECTION("redefinition with conflicting and matching IRREPs") {
    auto [ctx, groups] = setup(L"t", L"v");
    // Redefine X1 in the second group with the IRREPs it has in the first
    groups[1].add(to_export_tree(
        deserialize<ResultExpr>("X1{a1;i1} = t{a1;i2} f{i2;i1}")));
    groups[1].add(to_export_tree(
        deserialize<ResultExpr>("R3{a1;i1} = X1{a1;i2} g{i2;i1}")));
    recycle_intermediate_names(groups, ctx, overwrites, compat, labels,
                               conflicts_only);
    // Only the definition with the other IRREPs must not share the name
    CHECK(label_of(groups[1], 0) != label_of(groups[0], 0));
    CHECK(uses_label(groups[1], 1, label_of(groups[1], 0)));
    CHECK(uses_label(groups[1], 3, label_of(groups[1], 2)));
  }

  SECTION("same IRREPs") {
    auto [ctx, groups] = setup(L"t", L"t");
    recycle_intermediate_names(groups, ctx, overwrites, compat, labels,
                               conflicts_only);
    CHECK(label_of(groups[0], 0) == label_of(groups[1], 0));
  }
}

TEST_CASE("export-irreps", "[export][irreps]") {
  using point_groups::D2;
  using Irrep = Z2Irrep<D2>;
  using Set = IrrepSet<Irrep>;
  auto resetter = to_export_context();
  auto irrep = [](std::string_view name) { return make_irrep<D2>(name); };

  SECTION("registry") {
    ExportContext ctx;
    REQUIRE(!ctx.has_irrep_context());
    REQUIRE_THROWS_AS(ctx.irrep_context(), Exception);

    const Tensor t = deserialize(L"t{a1;i1}")->as<Tensor>();
    // Same tensor block as t
    const Tensor t_other = deserialize(L"t{a2;i2}")->as<Tensor>();

    REQUIRE(ctx.irreps_of(t) == nullptr);
    ctx.register_irreps(t, Set{irrep("B1")}, IrrepOrigin::Input);
    REQUIRE(ctx.irreps_of(t_other) != nullptr);
    REQUIRE(*ctx.irreps_of(t_other) == AnyIrrepSet(Set{irrep("B1")}));
    REQUIRE(ctx.computed_irreps_of(t) == nullptr);

    REQUIRE_NOTHROW(
        ctx.register_irreps(t_other, Set{irrep("B1")}, IrrepOrigin::Input));
    REQUIRE_THROWS_AS(
        ctx.register_irreps(t, Set{irrep("B2")}, IrrepOrigin::Input),
        Exception);
    REQUIRE_THROWS_AS(
        ctx.register_irreps(t, Set{irrep("B2")}, IrrepOrigin::Intermediate),
        Exception);

    ctx.register_irreps(t, Set{irrep("B2")}, IrrepOrigin::Result);
    const AnyIrrepSet merged(Set{irrep("B1"), irrep("B2")});
    REQUIRE(*ctx.irreps_of(t) == merged);
    REQUIRE(ctx.computed_irreps_of(t) != nullptr);

    // Copies are independent of each other
    ExportContext copy(ctx);
    copy.register_irreps(t, Set{irrep("B3")}, IrrepOrigin::Result);
    REQUIRE(*ctx.irreps_of(t) == merged);
    REQUIRE(*copy.irreps_of(t) ==
            AnyIrrepSet(Set{irrep("B1"), irrep("B2"), irrep("B3")}));
  }

  SECTION("conflicting leaf IRREPs") {
    // A resolver that (inconsistently) assigns different IRREPs to the same
    // tensor block on subsequent calls
    std::size_t calls = 0;
    ItfContext ctx;
    configure_context_defaults(ctx);
    ctx.set_irrep_context(
        IrrepContext<Z2Algebra<D2>>([&](const Tensor &tensor) -> Set {
          if (tensor.label() == L"t") {
            return {calls++ == 0 ? irrep("B1") : irrep("B2")};
          }
          return {irrep("A")};
        }));

    // Conflict across different expressions
    auto groups = parse_expression_spec(
        "R{a1;i1} = t{a1;i2} f{i2;i1}\nS{a1;i1} = t{a1;i2} f{i2;i1}", false);
    ItfGenerator<ItfContext> generator;
    REQUIRE_THROWS_AS(export_groups<>(groups, generator, ctx), Exception);

    // Conflict within the same expression
    calls = 0;
    groups =
        parse_expression_spec("R{a1;i1} = t{a1;i2} f{i2;a2} t{a2;i1}", false);
    REQUIRE_THROWS_AS(export_groups<>(groups, generator, ctx), Exception);
  }

  SECTION("empty IRREP set") {
    ItfContext ctx;
    configure_context_defaults(ctx);
    ctx.set_irrep_context(IrrepContext<Z2Algebra<D2>>(
        resolve_by_label<Irrep>({{L"t", Set{}}, {L"f", Set{irrep("A")}}})));

    auto groups =
        parse_expression_spec("R{a1;i1} = t{a1;i2} f{i2;i3} f{i3;i1}", false);
    ItfGenerator<ItfContext> generator;
    REQUIRE_THROWS_AS(export_groups<>(groups, generator, ctx), Exception);
  }
}

TEST_CASE("export-leaf-reordered-with-a-sign", "[export]") {
  using Catch::Matchers::ContainsSubstring;

  // The generated code reads a leaf in its canonical spelling; a leaf written
  // in another order of an antisymmetric bundle (D{a_1,i_3;i_1,i_2} for
  // D{i_3,a_1;i_1,i_2}) must be read with the sign of the reordering.
  auto resetter = to_export_context();
  // the `S` braket letters below are derivable only over a real basis
  auto real_basis = tests::scoped_real_basis();

  const auto code_of = [](std::wstring_view input) {
    TextGenerator<TextGeneratorContext> generator;
    TextGeneratorContext ctx;
    export_expression(to_export_tree(deserialize<ResultExpr>(input)), generator,
                      ctx);
    return generator.get_generated_code();
  };
  const std::string D = "D[i_3, a_1, i_1, i_2]";
  const std::string R4 = "Compute R[a_1, i_3, i_1, i_2] += ";
  const std::string R2 = "Compute R[a_1, i_1] += ";

  SECTION("alone") {
    CHECK_THAT(code_of(L"R{a_1,i_3;i_1,i_2} = D{a_1,i_3;i_1,i_2}:A-S-S"),
               ContainsSubstring(R4 + "-1 " + D + "\n"));
    CHECK_THAT(code_of(L"R{a_1,i_3;i_1,i_2} = D{i_3,a_1;i_1,i_2}:A-S-S"),
               ContainsSubstring(R4 + D + "\n"));
  }
  SECTION("scaled") {
    CHECK_THAT(code_of(L"R{a_1,i_3;i_1,i_2} = 2 D{a_1,i_3;i_1,i_2}:A-S-S"),
               ContainsSubstring(R4 + "-2 " + D + "\n"));
  }
  SECTION("power") {
    CHECK_THAT(code_of(L"R{a_1,i_3;i_1,i_2} = D{a_1,i_3;i_1,i_2}:A-S-S^(-1)"),
               ContainsSubstring(R4 + "-1 " + D + "^(-1)\n"));
    CHECK_THAT(code_of(L"R{a_1,i_3;i_1,i_2} = D{a_1,i_3;i_1,i_2}:A-S-S^(-2)"),
               ContainsSubstring(R4 + D + "^(-2)\n"));
  }
  SECTION("contracted") {
    CHECK_THAT(code_of(L"R{a_1;i_1} = D{a_1,i_3;i_1,i_2}:A-S-S t{i_2;i_3}"),
               ContainsSubstring(R2 + "-1 " + D + " t[i_2, i_3]\n"));
    CHECK_THAT(code_of(L"R{a_1;i_1} = 3 D{a_1,i_3;i_1,i_2}:A-S-S t{i_2;i_3}"),
               ContainsSubstring(R2 + "-3 " + D + " t[i_2, i_3]\n"));
    // the signs of two such leaves cancel
    CHECK_THAT(
        code_of(L"R = D{a_1,i_3;i_1,i_2}:A-S-S "
                L"E{i_1,i_2;a_1,i_3}:A-S-S"),
        ContainsSubstring("Compute R += " + D + " E[i_3, a_1, i_1, i_2]\n"));
  }
  SECTION("summed") {
    const auto both = code_of(
        L"R{a_1,i_3;i_1,i_2} = D{a_1,i_3;i_1,i_2}:A-S-S "
        L"+ 2 D{i_3,a_1;i_1,i_2}:A-S-S");
    CHECK_THAT(both, ContainsSubstring(R4 + "-1 " + D + "\n") &&
                         ContainsSubstring(R4 + "2 " + D + "\n"));
    CHECK_THAT(code_of(L"R{a_1,i_3;i_1,i_2} = D{a_1,i_3;i_1,i_2}:A-S-S + "
                       L"B{a_1;i_1} C{i_3;i_2}"),
               ContainsSubstring(R4 + "-1 " + D + "\n") &&
                   ContainsSubstring(R4 + "B[a_1, i_1] C[i_3, i_2]\n"));
  }
}
