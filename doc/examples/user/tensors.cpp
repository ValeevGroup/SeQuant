#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/op.hpp>
#include <SeQuant/core/slotted_index.hpp>
#include <SeQuant/core/utility/macros.hpp>

#include <utility>

int main() {
  using namespace sequant;

  // start-snippet-1
  // the antisymmetrized two-particle integral <p_1 p_2||p_3 p_4>
  const TensorSymmetries g_symmetries{.perm = Symmetry::Antisymm,
                                      .braket = BraKetSymmetry::Conjugate,
                                      .column = ColumnSymmetry::Symm};
  const Tensor g(L"g", bra{L"p_1", L"p_2"}, ket{L"p_3", L"p_4"}, g_symmetries);
  SEQUANT_ASSERT(g.bra_rank() == 2 && g.ket_rank() == 2 && g.aux_rank() == 0);
  // end-snippet-1

  // start-snippet-2
  const auto up = SlotVariance::Contravariant;
  const auto down = SlotVariance::Covariant;

  // matrix elements are projections onto the functions of the basis: over a
  // basis with a general metric every slot of g is covariant
  auto with_variance = [&](SlotVariances variance) {
    auto symmetries = g_symmetries;
    symmetries.variance = std::move(variance);
    return symmetries;
  };
  const Tensor g_cov(L"g", bra{L"p_1", L"p_2"}, ket{L"p_3", L"p_4"},
                     with_variance({.bra = down, .ket = down}));
  for (const IndexSlot slot : g_cov.slots()) {
    SEQUANT_ASSERT(slot.variance() == down);
  }

  // the variance of a slot is part of what the tensor is
  SEQUANT_ASSERT(!g.slot_variances().specified());
  SEQUANT_ASSERT(g_cov != g);
  // end-snippet-2

  // start-snippet-3
  // a symmetry permutes slots with their indices and variances: swapping the
  // bra slots of g, each with its index and variance, only changes the sign
  auto g1 = ex<Tensor>(L"g", bra{L"p_1", L"p_2"}, ket{L"p_3", L"p_4"},
                       with_variance({.bra = {up, down}, .ket = down}));
  auto g2 = ex<Tensor>(L"g", bra{L"p_2", L"p_1"}, ket{L"p_3", L"p_4"},
                       with_variance({.bra = {down, up}, .ket = down}));
  auto sum = g1 + g2;
  simplify(sum);
  SEQUANT_ASSERT(sum == ex<Constant>(0));
  // end-snippet-3

  // start-snippet-4
  // the forms of the metric tensor
  const Index a1(L"a_1"), a2(L"a_2");
  auto overlap = make_overlap(a1, a2, down, down);
  auto inverse_overlap = make_overlap(a1, a2, up, up);
  auto identity = make_kronecker(a1, a2, up, down);
  SEQUANT_ASSERT(overlap.as<Tensor>().label() == reserved::overlap_label());
  SEQUANT_ASSERT(inverse_overlap.as<Tensor>().label() ==
                 reserved::overlap_label());
  SEQUANT_ASSERT(overlap != inverse_overlap);
  SEQUANT_ASSERT(identity.as<Tensor>().label() == reserved::kronecker_label());

  // end-snippet-4

  // start-snippet-5
  // a creator of a particle in an element of the basis, and one of a
  // particle in an element of its dual
  const auto create = fcre(Index(L"a_1"), down);
  const auto create_dual = fcre(Index(L"a_1"), up);
  SEQUANT_ASSERT(create.variance() == down);
  SEQUANT_ASSERT(create != create_dual);
  // end-snippet-5

  return 0;
}
