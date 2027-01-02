#include <catch2/catch_test_macros.hpp>

#include "catch2_sequant.hpp"

#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/eval/eval_expr.hpp>
#include <SeQuant/core/eval/eval_node.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/optimize/common_subexpression_elimination.hpp>
#include <SeQuant/core/optimize/name_recycling.hpp>
#include <SeQuant/core/runtime.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/string.hpp>

#include <algorithm>
#include <cstddef>
#include <functional>
#include <string>
#include <string_view>
#include <vector>

namespace {

using namespace sequant;

using Tree = EvalNode<EvalExpr>;

const io::serialization::DeserializationOptions nonsymm_opts{
    .def_perm_symm = Symmetry::Nonsymm,
    .def_braket_symm = BraKetSymmetry::Nonsymm,
    .def_col_symm = ColumnSymmetry::Nonsymm};

std::vector<Tree> parse_trees(const std::vector<std::wstring>& inputs) {
  std::vector<Tree> trees;
  for (const std::wstring& current : inputs) {
    trees.push_back(binarize(deserialize<ResultExpr>(current, nonsymm_opts)));
  }
  return trees;
}

std::vector<ResultExpr> parse_results(const std::vector<std::wstring>& inputs) {
  std::vector<ResultExpr> results;
  for (const std::wstring& current : inputs) {
    results.push_back(deserialize<ResultExpr>(current, nonsymm_opts));
  }
  return results;
}

std::vector<ResultExpr> to_results(const std::vector<Tree>& trees) {
  std::vector<ResultExpr> results;
  for (const Tree& current : trees) {
    if (current->is_tensor()) {
      results.emplace_back(current->as_tensor(), to_expr(current));
    } else {
      results.emplace_back(current->as_variable(), to_expr(current));
    }
  }
  return results;
}

auto binarizer = [](auto&& expr) {
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_BEGIN
  return binarize(expr);
  SEQUANT_PRAGMA_IGNORE_DEPRECATED_END
};

/// Considers every result whose label starts with one of the given prefixes as
/// recyclable
auto recyclable_prefixes(std::vector<std::wstring> prefixes) {
  return [prefixes = std::move(prefixes)](std::size_t, const Tree& tree) {
    const std::wstring label(tree->is_tensor() ? tree->as_tensor().label()
                                               : tree->as_variable().label());
    return std::ranges::any_of(prefixes, [&](const std::wstring& prefix) {
      return label.starts_with(prefix);
    });
  };
}

}  // namespace

TEST_CASE("intermediate name recycling", "[optimize]") {
  using namespace sequant;
  using opt::NameRecyclingOptions;
  using opt::ShapeCompatibility;

  IndexBasisRegistry registry;
  registry.add("a", 0b01);
  registry.add("i", 0b10);
  auto ctx_resetter = set_scoped_default_context(
      get_default_context_snapshot().set(std::move(registry)));

  auto check = [](const std::vector<std::wstring>& inputs,
                  const std::vector<std::wstring>& outputs,
                  const NameRecyclingOptions<Tree>& opts,
                  std::size_t expected_values, std::size_t expected_names) {
    std::string described;
    for (const auto& input : inputs) described += sequant::toUtf8(input) + "\n";
    CAPTURE(described);
    std::vector<Tree> trees = parse_trees(inputs);

    opt::NameRecyclingResult stats =
        opt::recycle_intermediate_names(trees, binarizer, opts);

    REQUIRE(to_results(trees) == parse_results(outputs));
    REQUIRE(stats.num_values == expected_values);
    REQUIRE(stats.num_names == expected_names);
  };

  SECTION("scalars") {
    const NameRecyclingOptions<Tree> opts{.is_recyclable =
                                              recyclable_prefixes({L"X"})};

    // Disjoint lifetimes
    check({L"X1 = A B", L"R1 = X1 C", L"X2 = D E", L"R2 = X2 F"},
          {L"X1 = A B", L"R1 = X1 C", L"X1 = D E", L"R2 = X1 F"}, opts, 2, 1);

    // Overlapping lifetimes
    check({L"X1 = A B", L"X2 = D E", L"R = X1 X2"},
          {L"X1 = A B", L"X2 = D E", L"R = X1 X2"}, opts, 2, 2);

    // Last use of X1 is in the definition of X2
    check({L"X1 = A B", L"X2 = X1 C", L"R = X2 D"},
          {L"X1 = A B", L"X2 = X1 C", L"R = X2 D"}, opts, 2, 2);

    // Names are compacted
    check({L"X3 = A B", L"R1 = X3 C", L"X7 = D E", L"R2 = X7 F"},
          {L"X1 = A B", L"R1 = X1 C", L"X1 = D E", L"R2 = X1 F"}, opts, 2, 1);
  }

  SECTION("accumulation") {
    // By default, later definitions add to the existing value
    check({L"X1 = A B", L"X1 = C D", L"R1 = X1 E", L"X2 = F G", L"R2 = X2 H"},
          {L"X1 = A B", L"X1 = C D", L"R1 = X1 E", L"X1 = F G", L"R2 = X1 H"},
          {.is_recyclable = recyclable_prefixes({L"X"})}, 2, 1);

    // A value that is also written by a non-recyclable tree keeps its name
    check({L"X1 = A B", L"X1 = C D", L"R1 = X1 E", L"X3 = F G", L"R2 = X3 H"},
          {L"X1 = A B", L"X1 = C D", L"R1 = X1 E", L"X2 = F G", L"R2 = X2 H"},
          {.is_recyclable =
               [](std::size_t pos, const Tree& tree) {
                 return pos != 1 && recyclable_prefixes({L"X"})(pos, tree);
               }},
          1, 1);
  }

  SECTION("redefinitions") {
    const NameRecyclingOptions<Tree> opts{
        .is_recyclable = recyclable_prefixes({L"CSE"}),
        .starts_new_value = [](std::size_t, const Tree&) { return true; }};

    // The same label is used for unrelated values
    check({L"CSE1 = A B", L"CSE2 = C D", L"R1 = CSE1 CSE2", L"CSE2 = E F",
           L"R2 = CSE2 G"},
          {L"CSE1 = A B", L"CSE2 = C D", L"R1 = CSE1 CSE2", L"CSE1 = E F",
           L"R2 = CSE1 G"},
          opts, 3, 2);

    // Redefinition while the previous value is still in use in the same tree
    check({L"CSE1 = A B", L"CSE1 = CSE1 C", L"R = CSE1 D"},
          {L"CSE1 = A B", L"CSE2 = CSE1 C", L"R = CSE2 D"}, opts, 2, 2);
  }

  SECTION("tensors") {
    const std::vector<std::wstring> inputs = {
        L"I1{;;a1,i1} = A{a1;i2} B{i2;i1}",
        L"R1{a1;i1} = I1{;;a1,i2} F{i2;i1}",
        L"I2{;;i1,a1} = C{i1;a2} D{a2;a1}",
        L"R2{a1;i1} = I2{;;i1,a2} G{a2;a1}",
    };

    // Same block
    check({L"I1{;;a1,i1} = A{a1;i2} B{i2;i1}",
           L"R1{a1;i1} = I1{;;a1,i2} F{i2;i1}",
           L"I2{;;a1,i1} = C{a1;a2} D{a2;i1}",
           L"R2{a1;i1} = I2{;;a2,i1} G{a2;a1}"},
          {L"I1{;;a1,i1} = A{a1;i2} B{i2;i1}",
           L"R1{a1;i1} = I1{;;a1,i2} F{i2;i1}",
           L"I1{;;a1,i1} = C{a1;a2} D{a2;i1}",
           L"R2{a1;i1} = I1{;;a2,i1} G{a2;a1}"},
          {.is_recyclable = recyclable_prefixes({L"I"})}, 2, 1);

    // Same index spaces in different order. Tensors of different blocks are
    // different objects and may thus share the same label.
    check(inputs,
          {L"I1{;;a1,i1} = A{a1;i2} B{i2;i1}",
           L"R1{a1;i1} = I1{;;a1,i2} F{i2;i1}",
           L"I1{;;i1,a1} = C{i1;a2} D{a2;a1}",
           L"R2{a1;i1} = I1{;;i1,a2} G{a2;a1}"},
          {.is_recyclable = recyclable_prefixes({L"I"})}, 2, 2);
    check(inputs,
          {L"I1{;;a1,i1} = A{a1;i2} B{i2;i1}",
           L"R1{a1;i1} = I1{;;a1,i2} F{i2;i1}",
           L"I1{;;a1,i1} = C{i1;a2} D{a2;a1}",
           L"R2{a1;i1} = I1{;;a2,i1} G{a2;a1}"},
          {.is_recyclable = recyclable_prefixes({L"I"}),
           .shape_compatibility = ShapeCompatibility::IndexMultiset},
          2, 1);

    // Index spaces may only be permuted within bra, ket and aux
    check(
        {
            L"I1{a1;i1} = A{a1;i2} B{i2;i1}",
            L"R1{a1;i1} = I1{a1;i2} F{i2;i1}",
            L"I2{i1;a1} = C{i1;a2} D{a2;a1}",
            L"R2{a1;i1} = I2{i1;a2} G{a2;a1}",
        },
        {
            L"I1{a1;i1} = A{a1;i2} B{i2;i1}",
            L"R1{a1;i1} = I1{a1;i2} F{i2;i1}",
            L"I1{i1;a1} = C{i1;a2} D{a2;a1}",
            L"R2{a1;i1} = I1{i1;a2} G{a2;a1}",
        },
        {.is_recyclable = recyclable_prefixes({L"I"}),
         .shape_compatibility = ShapeCompatibility::IndexMultiset},
        2, 2);

    // Different index spaces
    check(
        {
            L"I1{;;a1,i1} = A{a1;i2} B{i2;i1}",
            L"R1{a1;i1} = I1{;;a1,i2} F{i2;i1}",
            L"I2{;;a1,a2} = C{a1;i1} D{i1;a2}",
            L"R2{a1;i1} = I2{;;a1,a2} G{a2;i1}",
        },
        {
            L"I1{;;a1,i1} = A{a1;i2} B{i2;i1}",
            L"R1{a1;i1} = I1{;;a1,i2} F{i2;i1}",
            L"I1{;;a1,a2} = C{a1;i1} D{i1;a2}",
            L"R2{a1;i1} = I1{;;a1,a2} G{a2;i1}",
        },
        {.is_recyclable = recyclable_prefixes({L"I"}),
         .shape_compatibility = ShapeCompatibility::IndexMultiset},
        2, 2);

    // Overlapping lifetimes with different blocks
    check(
        {
            L"I3{;;a1,i1} = A{a1;i2} B{i2;i1}",
            L"I4{;;a1,a2} = C{a1;i1} D{i1;a2}",
            L"R{a1;i1} = I3{;;a2,i1} I4{;;a1,a2}",
        },
        {
            L"I1{;;a1,i1} = A{a1;i2} B{i2;i1}",
            L"I1{;;a1,a2} = C{a1;i1} D{i1;a2}",
            L"R{a1;i1} = I1{;;a2,i1} I1{;;a1,a2}",
        },
        {.is_recyclable = recyclable_prefixes({L"I"})}, 2, 2);
  }

  SECTION("normalized identity") {
    // Tensors of different blocks that become the same object once normalized
    // must not share a label while both are alive
    const std::vector<std::wstring> inputs = {
        L"I1{;;a1,i1} = A{a1;i2} B{i2;i1}",
        L"I2{;;i1,a1} = C{i1;a2} D{a2;a1}",
        L"R{a1;a2} = I1{;;a1,i1} I2{;;i1,a2}",
    };

    check(
        inputs,
        {L"I1{;;a1,i1} = A{a1;i2} B{i2;i1}", L"I1{;;i1,a1} = C{i1;a2} D{a2;a1}",
         L"R{a1;a2} = I1{;;a1,i1} I1{;;i1,a2}"},
        {.is_recyclable = recyclable_prefixes({L"I"})}, 2, 2);

    auto sort_aux = [](Tensor& tensor) {
      container::svector<Index> indices(tensor.aux().begin(),
                                        tensor.aux().end());
      std::ranges::stable_sort(indices, std::less<>{},
                               [](const Index& idx) { return idx.basis(); });
      tensor = Tensor(std::wstring(tensor.label()), bra(), ket(),
                      aux(std::move(indices)), Symmetry::Nonsymm,
                      BraKetSymmetry::Nonsymm, ColumnSymmetry::Nonsymm);
    };

    check(inputs, inputs,
          {.is_recyclable = recyclable_prefixes({L"I"}), .normalize = sort_aux},
          2, 2);
  }

  SECTION("conjugated and adjoint uses") {
    auto leaf_objects = [](const Tree& tree) {
      std::vector<ExprPtr> objects;
      (void)to_expr(tree, [&](const ExprPtr& leaf) {
        objects.push_back(leaf);
        return leaf;
      });
      return objects;
    };

    // Conjugated power of a recyclable scalar
    {
      std::vector<Tree> trees = parse_trees({L"X5 = A B"});
      Power power(ex<Variable>(L"X5"), 2);
      REQUIRE(power.conjugate() == 1);
      trees.push_back(binarize(ResultExpr(
          Variable(L"R"),
          ex<Product>(ExprPtrList{ex<Power>(power), ex<Variable>(L"C")}))));

      opt::recycle_intermediate_names(
          trees, binarizer, {.is_recyclable = recyclable_prefixes({L"X"})});

      REQUIRE(trees.front()->as_variable().label() == L"X1");
      const std::vector<ExprPtr> leaves = leaf_objects(trees.back());
      auto it = std::ranges::find_if(
          leaves, [](const ExprPtr& leaf) { return leaf->is<Power>(); });
      REQUIRE(it != leaves.end());
      CHECK((*it)->as<Power>().conjugated());
      CHECK((*it)->as<Power>().base()->as<Variable>().label() == L"X1");
    }

    // X5{a_1;i_1} with the given core states: its adjoint is X5⁺{i_1;a_1}.
    // Over the complex basis of this test, with no definite trait, each state
    // is kept
    const Tensor x5(
        L"X5", bra{L"a_1"}, ket{L"i_1"},
        TensorSymmetries{.conjugation_parity = ConjugationParity::None});
    auto marked = [&x5](bool adjointed, bool kconjugated) {
      Tensor result = x5;
      if (adjointed) REQUIRE(result.adjoint() == 1);
      if (kconjugated) REQUIRE(result.kconjugate() == 1);
      REQUIRE(result.adjointed() == adjointed);
      REQUIRE(result.kconjugated() == kconjugated);
      return result;
    };

    for (bool adjointed : {false, true}) {
      for (bool kconjugated : {false, true}) {
        CAPTURE(adjointed, kconjugated);
        const Tensor use = marked(adjointed, kconjugated);
        Tensor renamed_use = use;
        renamed_use.set_label(L"X1");

        // A use of a recyclable tensor in the given states is a use of that
        // tensor: it is renamed along with it and keeps the states
        {
          std::vector<Tree> trees =
              parse_trees({L"X5{a1;i1} = A{a1;i2} B{i2;i1}"});
          trees.push_back(binarize(ResultExpr(
              deserialize(adjointed ? L"R{i1;i2}" : L"R{a1;a2}", nonsymm_opts)
                  ->as<Tensor>(),
              ex<Product>(
                  ExprPtrList{ex<Tensor>(use),
                              deserialize(adjointed ? L"C{a1;i2}" : L"C{i1;a2}",
                                          nonsymm_opts)}))));

          const auto stats = opt::recycle_intermediate_names(
              trees, binarizer, {.is_recyclable = recyclable_prefixes({L"X"})});
          CHECK(stats.num_values == 1);

          REQUIRE(trees.front()->as_tensor().label() == L"X1");
          const std::vector<ExprPtr> leaves = leaf_objects(trees.back());
          CHECK(std::ranges::any_of(leaves, [&](const ExprPtr& leaf) {
            return *leaf == renamed_use;
          }));
          CHECK(std::ranges::none_of(leaves, [](const ExprPtr& leaf) {
            return leaf->as<Tensor>().label() == L"X5";
          }));
        }

        // The base of an element-wise power; the visitor is given the array
        // the label names
        {
          ExprPtr mapped = opt::detail::map_leaf_objects(
              pow(ex<Tensor>(use), rational{-1}), [&](const ExprPtr& object) {
                REQUIRE(*object == x5);
                ExprPtr renamed = object->clone();
                renamed->as<Tensor>().set_label(L"X1");
                return renamed;
              });

          REQUIRE(mapped->is<TensorPower>());
          const TensorPower& power = mapped->as<TensorPower>();
          CHECK(power.exponent() == rational{-1});
          CHECK(*power.base() == renamed_use);
        }
      }
    }
  }

  SECTION("renaming keeps what the tensor is") {
    const auto up = SlotVariance::Contravariant;
    const auto down = SlotVariance::Covariant;
    // an adjointed tensor of odd conjugation parity: X5⁺{a_2,i_2;a_1,i_1}
    Tensor tensor(
        L"X5", bra{L"a_1", L"i_1"}, ket{L"a_2", L"i_2"},
        TensorSymmetries{.conjugation_parity = ConjugationParity::Odd,
                         .variance = {.bra = {up, down}, .ket = down}});
    REQUIRE(tensor.adjoint() == 1);
    REQUIRE(tensor.adjointed());

    // slots are swapped within the bra and within the ket
    const Tensor renamed = opt::detail::relabeled(tensor, L"X1", {1, 0, 3, 2});
    CHECK(renamed.label() == L"X1");
    CHECK(renamed.adjointed());
    CHECK_FALSE(renamed.kconjugated());
    CHECK(renamed.conjugation_parity() == ConjugationParity::Odd);
    CHECK(renamed.hermiticity() == Hermiticity::NonHermitian);
    CHECK(renamed.bra()[0].label() == L"i_2");
    CHECK(renamed.bra()[1].label() == L"a_2");
    CHECK(renamed.ket()[0].label() == L"i_1");
    CHECK(renamed.ket()[1].label() == L"a_1");
    // the variance of a slot moves with its index
    CHECK(renamed.slot_variances() ==
          SlotVariances{.bra = {down, down}, .ket = {down, up}});
  }

  SECTION("conjugation parity") {
    // The parity is part of what a variable is, but not of its name: a complex
    // variable does not take over the name of a real one ...
    check({L"X1:E = A B", L"R1 = X1:E C", L"X2 = D E", L"R2 = X2 F"},
          {L"X1:E = A B", L"R1 = X1:E C", L"X2 = D E", L"R2 = X2 F"},
          {.is_recyclable = recyclable_prefixes({L"X"})}, 2, 2);
    // ... which another real one does
    check({L"X1:E = A B", L"R1 = X1:E C", L"X2:E = D E", L"R2 = X2:E F"},
          {L"X1:E = A B", L"R1 = X1:E C", L"X1:E = D E", L"R2 = X1:E F"},
          {.is_recyclable = recyclable_prefixes({L"X"})}, 2, 1);

    opt::IntermediateNamePool pool;
    const Variable complex_x(L"X1");
    const Variable real_x(L"X7", ConjugationParity::Even);
    pool.occupy(complex_x);
    pool.release(complex_x);
    CHECK_FALSE(pool.acquire(real_x).has_value());
    CHECK(pool.lowest_available(L"X", real_x).label == L"X2");
    CHECK(pool.lowest_available(L"X", Variable(L"X7")).label == L"X1");
    const auto acquired = pool.acquire(Variable(L"X7"));
    REQUIRE(acquired.has_value());
    CHECK(acquired->label() == L"X1");

    // Nor is an array that is real taken for one that is not, which only a
    // real basis tells apart
    auto real_basis = tests::scoped_real_basis();
    auto tensor = [](std::wstring_view label, ConjugationParity parity) {
      return Tensor(label, bra{L"a_1"}, ket{L"i_1"},
                    TensorSymmetries{.conjugation_parity = parity});
    };
    const Tensor real_array = tensor(L"X1", ConjugationParity::Even);
    for (auto compatibility :
         {ShapeCompatibility::ExactBlock, ShapeCompatibility::IndexMultiset}) {
      CHECK(opt::detail::slot_map_onto(real_array,
                                       tensor(L"X2", ConjugationParity::Even),
                                       compatibility)
                .has_value());
      CHECK_FALSE(
          opt::detail::slot_map_onto(
              real_array, tensor(L"X2", ConjugationParity::None), compatibility)
              .has_value());
    }
  }

  SECTION("name pool") {
    opt::IntermediateNamePool pool([](std::wstring_view basename,
                                      std::size_t counter) {
      return counter == 1 ? std::wstring(basename)
                          : std::wstring(basename) + std::to_wstring(counter);
    });

    // A variable and its conjugate are the same object and every use counts
    Variable variable(L"I");
    Variable conjugated = variable;
    REQUIRE(conjugated.conjugate() == 1);

    pool.occupy(variable);
    pool.occupy(conjugated);
    pool.release(variable);
    auto allocation = pool.lowest_available(L"I", variable);
    CHECK(allocation.label == L"I2");
    CHECK_FALSE(allocation.recycled);

    pool.release(conjugated);
    allocation = pool.lowest_available(L"I", variable);
    CHECK(allocation.label == L"I");
    CHECK(allocation.recycled);

    // lowest_available doesn't occupy
    CHECK(pool.lowest_available(L"I", variable).label == L"I");
  }

  SECTION("slot variances") {
    // a name freed by a tensor is not reused as that tensor by one whose
    // slots have other variances: the two are different blocks
    check({L"I1{˄a1;˄a2} = A{˄a1;i1} B{i1;˄a2}",
           L"R1{a1;a2} = I1{˄a1;˄a3} F{˅a3;a2}",
           L"I2{˅a1;˅a2} = C{˅a1;i1} D{i1;˅a2}",
           L"R2{a1;a2} = I2{˅a1;˅a3} G{˄a3;a2}",
           L"I3{˅a1;˅a2} = C{˅a1;i1} E{i1;˅a2}",
           L"R3{a1;a2} = I3{˅a1;˅a3} G{˄a3;a2}"},
          {L"I1{˄a1;˄a2} = A{˄a1;i1} B{i1;˄a2}",
           L"R1{a1;a2} = I1{˄a1;˄a3} F{˅a3;a2}",
           L"I1{˅a1;˅a2} = C{˅a1;i1} D{i1;˅a2}",
           L"R2{a1;a2} = I1{˅a1;˅a3} G{˄a3;a2}",
           L"I1{˅a1;˅a2} = C{˅a1;i1} E{i1;˅a2}",
           L"R3{a1;a2} = I1{˅a1;˅a3} G{˄a3;a2}"},
          {.is_recyclable = recyclable_prefixes({L"I"})}, 3, 2);

    // slots are rearranged onto slots of the same variance
    check({L"I1{;;˄a1,˅a2} = A{˄a1;i1} B{i1;˅a2}",
           L"R1{a1;a2} = I1{;;˄a1,˅a3} F{˄a3;a2}",
           L"I2{;;˅a1,˄a2} = C{˅a1;i1} D{i1;˄a2}",
           L"R2{a1;a2} = I2{;;˅a1,˄a3} G{˅a3;a2}"},
          {L"I1{;;˄a1,˅a2} = A{˄a1;i1} B{i1;˅a2}",
           L"R1{a1;a2} = I1{;;˄a1,˅a3} F{˄a3;a2}",
           L"I1{;;˄a2,˅a1} = C{˅a1;i1} D{i1;˄a2}",
           L"R2{a1;a2} = I1{;;˄a3,˅a1} G{˅a3;a2}"},
          {.is_recyclable = recyclable_prefixes({L"I"}),
           .shape_compatibility = ShapeCompatibility::IndexMultiset},
          2, 1);
  }

  SECTION("extra compatibility") {
    const std::vector<std::wstring> inputs = {L"X1 = A B", L"R1 = X1 C",
                                              L"X2 = D E", L"R2 = X2 F"};
    check(inputs, inputs,
          {.is_recyclable = recyclable_prefixes({L"X"}),
           .extra_compatible = [](const Tree&, const Tree&) { return false; }},
          2, 2);
  }

  SECTION("repeated regions") {
    const std::vector<std::wstring> inputs = {L"X1 = A B", L"R1 = X1 C",
                                              L"X2 = D E", L"R2 = X2 F"};

    // X1 is used inside a loop it isn't defined in
    check(inputs, inputs,
          {.is_recyclable = recyclable_prefixes({L"X"}),
           .repeated_regions = {{1, 3}}},
          2, 2);

    // Definition and uses inside the same loop
    check(inputs, {L"X1 = A B", L"R1 = X1 C", L"X1 = D E", L"R2 = X1 F"},
          {.is_recyclable = recyclable_prefixes({L"X"}),
           .repeated_regions = {{0, 4}}},
          2, 1);
  }

  SECTION("reserved names") {
    // X1 is not a recyclable intermediate
    check({L"X5 = A X1", L"R = X5 B"}, {L"X2 = A X1", L"R = X2 B"},
          {.is_recyclable = recyclable_prefixes({L"X5"})}, 1, 1);
  }

  SECTION("after common subexpression elimination") {
    std::vector<Tree> trees = parse_trees(
        {L"R1 = (A B) C", L"R2 = D (A B)", L"R3 = (E F) G", L"R4 = H (E F)"});

    std::vector<std::size_t> cse_positions =
        opt::eliminate_common_subexpressions(trees, binarizer);
    REQUIRE(cse_positions.size() == 2);

    opt::NameRecyclingResult stats = opt::recycle_intermediate_names(
        trees, binarizer,
        {.is_recyclable =
             [&](std::size_t pos, const Tree&) {
               return std::ranges::find(cse_positions, pos) !=
                      cse_positions.end();
             },
         .starts_new_value = [](std::size_t, const Tree&) { return true; },
         .label_gen =
             [](std::wstring_view, std::size_t counter) {
               return L"CSE" + std::to_wstring(counter);
             }});

    REQUIRE(to_results(trees) ==
            parse_results({L"CSE1 = A B", L"R1 = CSE1 C", L"R2 = D CSE1",
                           L"CSE1 = E F", L"R3 = CSE1 G", L"R4 = H CSE1"}));
    REQUIRE(stats.num_values == 2);
    REQUIRE(stats.num_names == 1);
  }
}
