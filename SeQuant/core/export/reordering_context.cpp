#include <SeQuant/core/export/reordering_context.hpp>

#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/export/marked_name.hpp>
#include <SeQuant/core/utility/macros.hpp>

#include <algorithm>
#include <ranges>

#include <range/v3/algorithm/is_sorted.hpp>
#include <range/v3/algorithm/sort.hpp>
#include <range/v3/view/subrange.hpp>
#include <range/v3/view/zip.hpp>

namespace sequant {

template <typename Range>
  requires std::ranges::range<Range> &&
           std::is_same_v<std::ranges::range_value_t<Range>, Index>
IndexBasis max_extent_basis(Range &&rng) {
  IndexBasis max;

  for (const Index &idx : rng) {
    if (idx.basis().extent() > max.extent()) {
      max = idx.basis();
    }
  }

  return max;
}

template <typename Range>
  requires std::ranges::range<Range> &&
           std::is_same_v<std::ranges::range_value_t<Range>, Index>
IndexBasis relevant_basis(Range &&rng, MemoryLayout layout) {
  if (std::ranges::empty(rng)) {
    return {};
  }

  switch (layout) {
    case MemoryLayout::RowMajor:
      // Get last element
      return (--std::ranges::end(rng))->basis();
    case MemoryLayout::ColumnMajor:
      // Get first element
      return std::ranges::begin(rng)->basis();
    case MemoryLayout::Unspecified:
      return {};
  }

  SEQUANT_UNREACHABLE;
}

template <typename Comp>
struct PairComparator {
  const Comp &cmp;
  bool prioritize_first;

  PairComparator(const Comp &cmp, bool prioritize_first)
      : cmp(cmp), prioritize_first(prioritize_first) {}

  bool operator()(const auto &lhs, const auto &rhs) const {
    const auto &[lhs_first, lhs_second] = lhs;
    const auto &[rhs_first, rhs_second] = rhs;

    if (prioritize_first) {
      if (cmp(lhs_first, rhs_first)) {
        return true;
      } else if (!cmp(rhs_first, lhs_first)) {
        // lhs_first and rhs_first considered equal -> check second
        if (cmp(lhs_second, rhs_second)) {
          return true;
        } else if (cmp(rhs_second, lhs_second)) {
          return false;
        }
      }

      // The pairings are equal
      return false;
    }

    if (cmp(lhs_second, rhs_second)) {
      return true;
    } else if (!cmp(rhs_second, lhs_second)) {
      // lhs_second and rhs_second considered equal -> check second
      if (cmp(lhs_first, rhs_first)) {
        return true;
      } else if (cmp(rhs_first, lhs_first)) {
        return false;
      }
    }

    // The pairings are equal
    return false;
  }
};

bool ReorderingContext::rewrite(Tensor &tensor) const {
  using std::ranges::begin;
  using std::ranges::end;

  // a marked tensor is an array of its own; folding the marks into the label
  // names it apart from its bare twin for every caller of this API, whether or
  // not the reordering below fires and whether or not rewriting is enabled
  const bool folded = tensor.adjointed() || tensor.kconjugated();
  fold_marks_into_label(tensor);

  if (!m_rewrite) {
    return folded;
  }

  auto comparator = [this](const Index &lhs, const Index &rhs) {
    return this->is_less(lhs.basis(), rhs.basis());
  };

  const IndexBasis max_bra_basis = max_extent_basis(tensor.bra());
  const IndexBasis max_ket_basis = max_extent_basis(tensor.ket());
  const bool bra_over_ket = max_bra_basis.extent() >= max_ket_basis.extent();

  const PairComparator pair_comp(comparator, bra_over_ket);

  // Note: In theory we could apply the same logic to antisymmetric index
  // groups but reordering those might incur a sign change, which we can't
  // represent by simply changing the Tensor object
  bool sort_bra = tensor.symmetry() == Symmetry::Symm &&
                  !std::ranges::is_sorted(tensor.bra(), comparator);
  bool sort_ket = tensor.symmetry() == Symmetry::Symm &&
                  !std::ranges::is_sorted(tensor.ket(), comparator);

  // Note: Sorting bra and ket individually is more powerful than doing
  // particle-wise sorting. Hence, if we do the former, we don't have to do the
  // latter
  bool sort_particles =
      !sort_bra && !sort_ket && !tensor.bra().empty() &&
      tensor.bra().size() == tensor.ket().size() &&
      tensor.column_symmetry() == ColumnSymmetry::Symm &&
      !std::ranges::is_sorted(ranges::views::zip(tensor.bra(), tensor.ket()),
                              pair_comp);

  IndexBasis relevant_bra = sort_bra || (sort_particles && bra_over_ket)
                                ? max_extent_basis(tensor.bra())
                                : relevant_basis(tensor.bra(), m_layout);
  IndexBasis relevant_ket = sort_ket || (sort_particles && !bra_over_ket)
                                ? max_extent_basis(tensor.ket())
                                : relevant_basis(tensor.ket(), m_layout);

  // Same as for antisymmetry: We can't deal with conjugation at the tensor
  // level
  bool swap_braket = !tensor.bra().empty() && !tensor.ket().empty() &&
                     tensor.braket_symmetry() == BraKetSymmetry::Symm &&
                     needs_swap(relevant_bra, relevant_ket);
  bool prioritize_aux = !tensor.aux().empty() &&
                        needs_swap((swap_braket ? relevant_ket : relevant_bra),
                                   relevant_basis(tensor.aux(), m_layout));

  if (!sort_bra && !sort_ket && !swap_braket && !prioritize_aux &&
      !sort_particles) {
    return folded;
  }

  container::svector<Index> indices;
  indices.reserve(tensor.num_indices());

  if (prioritize_aux) {
    indices.insert(end(indices), begin(tensor.aux()), end(tensor.aux()));

    // We only have to retain relative order of indices that belong to the same
    // basis
    std::ranges::stable_sort(indices, comparator);
  }

  std::size_t first_begin_idx;
  std::size_t second_begin_idx;
  if (swap_braket) {
    first_begin_idx = indices.size();
    indices.insert(end(indices), begin(tensor.ket()), end(tensor.ket()));
    second_begin_idx = indices.size();
    indices.insert(end(indices), begin(tensor.bra()), end(tensor.bra()));
  } else {
    first_begin_idx = indices.size();
    indices.insert(end(indices), begin(tensor.bra()), end(tensor.bra()));
    second_begin_idx = indices.size();
    indices.insert(end(indices), begin(tensor.ket()), end(tensor.ket()));
  }

  auto bra_range = [&]() {
    if (swap_braket) {
      return ranges::make_subrange(indices.begin() + second_begin_idx,
                                   indices.end());
    }

    return ranges::make_subrange(indices.begin() + first_begin_idx,
                                 indices.begin() + second_begin_idx);
  }();

  auto ket_range = [&]() {
    if (swap_braket) {
      return ranges::make_subrange(indices.begin() + first_begin_idx,
                                   indices.begin() + second_begin_idx);
    }

    return ranges::make_subrange(indices.begin() + second_begin_idx,
                                 indices.end());
  }();

  if (sort_bra) {
    std::sort(bra_range.begin(), bra_range.end(), comparator);
  }
  if (sort_ket) {
    std::sort(ket_range.begin(), ket_range.end(), comparator);
  }

  if (sort_particles) {
    SEQUANT_ASSERT(!bra_range.empty());
    SEQUANT_ASSERT(bra_range.size() == ket_range.size());

    ranges::sort(ranges::views::zip(bra_range, ket_range), pair_comp);
  }

  if (!prioritize_aux) {
    auto aux_begin = end(indices);
    indices.insert(end(indices), begin(tensor.aux()), end(tensor.aux()));

    // We only have to retain relative order of indices that belong to the same
    // basis
    std::stable_sort(aux_begin, indices.end(), comparator);
  }

  // besides the variance each index brings with it, the rebuild carries the
  // label alone: it holds every index in an aux slot, so it states none of the
  // traits the core states are normalized against and could not carry a state
  // anyway. The fold above already moved any mark into the label, which is why
  // the rebuild loses nothing.
  const container::svector<Index> none;
  const SlotVariances variances = tensor.slot_variances_of(none, none, indices);
  Tensor reordered(tensor.label(), bra(), ket(), aux(std::move(indices)),
                   TensorSymmetries{.perm = Symmetry::Nonsymm,
                                    .braket = BraKetSymmetry::Nonsymm,
                                    .column = ColumnSymmetry::Nonsymm,
                                    .variance = variances});
  tensor = std::move(reordered);

  return true;
}

bool ReorderingContext::is_less(const IndexBasis &lhs,
                                const IndexBasis &rhs) const {
  switch (m_layout) {
    case MemoryLayout::RowMajor:
      // Fastest index is right-most in [abcd]
      return lhs.extent() < rhs.extent();
    case MemoryLayout::ColumnMajor:
      // Fastest index is left-most in [abcd]
      return lhs.extent() > rhs.extent();
    case MemoryLayout::Unspecified:
      return false;
  }

  SEQUANT_UNREACHABLE;
}

bool ReorderingContext::is_ordered(const IndexBasis &lhs,
                                   const IndexBasis &rhs) const {
  return is_less(lhs, rhs) || lhs.extent() == rhs.extent();
}

bool ReorderingContext::needs_swap(const IndexBasis &lhs,
                                   const IndexBasis &rhs) const {
  return lhs != rhs && !is_ordered(lhs, rhs);
}

}  // namespace sequant
