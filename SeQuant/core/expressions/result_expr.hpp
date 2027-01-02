#ifndef SEQUANT_EXPRESSIONS_RESULT_EXPR_HPP
#define SEQUANT_EXPRESSIONS_RESULT_EXPR_HPP

#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/expressions/tensor.hpp>
#include <SeQuant/core/expressions/variable.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/slotted_index.hpp>
#include <SeQuant/core/utility/macros.hpp>

#include <range/v3/view/concat.hpp>
#include <range/v3/view/filter.hpp>

#include <initializer_list>
#include <optional>
#include <string>
#include <type_traits>

namespace sequant {

/// Represents an expression containing a left-hand-side of the form
/// `<lhs> = <expression>`
/// Thus, objects of this class are used to keep track of the result
/// of a given expression as well as the expression itself.
///
/// This is particularly important when it comes to tracking the exact
/// pairing (and symmetry) of external indices in cases the given
/// expression computes a tensorial property.
///
/// Importantly, it is possible to track the result without giving
/// an explicit name (label) to it.
///
/// @note see AbstractTensor for the description of the model of slots/indices
class ResultExpr {
 public:
  using IndexContainer = container::svector<Index>;

  struct ResultCmp {
    bool operator()(const ResultExpr &lhs, const ResultExpr &rhs) const;
  };

  ResultExpr(const Tensor &tensor, ExprPtr expression);
  /// @param variable the result, of which the label and the conjugation
  ///        parity are kept
  ResultExpr(const Variable &variable, ExprPtr expression);

  template <typename Range1, typename Range2, typename Range3>
  ResultExpr(bra<Range1> &&bra, ket<Range2> &&ket, aux<Range3> &&aux,
             Symmetry symm, BraKetSymmetry braket_symm,
             ColumnSymmetry column_symm, std::optional<std::wstring> label,
             ExprPtr expr)
      : ResultExpr(std::forward<Range1>(bra), std::forward<Range2>(ket),
                   std::forward<Range3>(aux), symm, braket_symm, column_symm,
                   std::move(label), std::move(expr)) {}

  ResultExpr(const ResultExpr &other) = default;
  ResultExpr(ResultExpr &&other) = default;

  ResultExpr &operator=(const ResultExpr &other) = default;
  ResultExpr &operator=(ResultExpr &&other) = default;

  /// Assigns a new expression to this result
  ResultExpr &operator=(ExprPtr expression);

  bool has_label() const;
  const std::wstring &label() const;

  void set_label(std::wstring label);

  Symmetry symmetry() const;
  void set_symmetry(Symmetry symm);

  BraKetSymmetry braket_symmetry() const;
  void set_braket_symmetry(BraKetSymmetry symm);

  ColumnSymmetry column_symmetry() const;
  void set_column_symmetry(ColumnSymmetry symm);

  /// @return the conjugation parity of the variable of a scalar result
  ConjugationParity conjugation_parity() const;

  /// @return the variances of each bra, ket and aux slot of the result
  /// @sa SlotVariance
  SlotVariances slot_variances() const;
  /// @param variances the variances of the bra, ket and aux slots; a list made
  /// from a single variance gives it to every slot of its bundle
  /// @throw Exception if @p variances gives a variance to a slot that the
  /// result does not have (see SlotVarianceList::fit())
  void set_slot_variances(SlotVariances variances);

  /// @return bra slots
  const IndexContainer &bra() const;
  /// @return ket slots
  const IndexContainer &ket() const;
  /// @return aux slots
  const IndexContainer &aux() const;

  /// @return view of all slots, bra then ket then aux, each an IndexSlot that
  /// refers to the Index in the slot and converts to it
  auto slots() const {
    return detail::index_slots(m_braIndices, m_ketIndices, m_auxIndices,
                               m_variances);
  }

  /// @return view of all non-null indices across all slots (bra, ket, aux)
  auto indices() const {
    return ranges::views::filter(
        ranges::views::concat(m_braIndices, m_ketIndices, m_auxIndices),
        [](const Index &idx) { return idx.nonnull(); });
  }

  const ExprPtr &expression() const;
  ExprPtr &expression();

  ResultExpr clone() const;

  /// Obtains the exact grouping (pairing) of indices in the result. Typically,
  /// this represents particle-assignments (i.e. indices in the same group are
  /// associated with the same particle in the underlying theory).
  /// This corresponds to columns of indices in the typical tensor notation.
  ///
  /// Note: auxiliary indices are ignored by this function (the assumption
  /// being that they don't belong to this kind of pairings).
  ///
  /// @tparam Group The type of the object to represent an index group. Must be
  /// constructible from an initializer_list<Index> or from a set of two
  /// indices. This allows for pair/tuple and vector-like types.
  template <typename Group>
  container::svector<Group> index_particle_grouping() const {
    container::svector<Group> groups;

    SEQUANT_ASSERT(m_braIndices.size() == m_ketIndices.size() &&
                   "Not yet generalized to particle non-conserving results");

    groups.reserve(m_braIndices.size());

    // Note that the assumption is that indices are sorted
    // based on the particle they belong to and that bra and
    // ket indices are assigned to the same set of particles.
    for (std::size_t i = 0; i < m_braIndices.size(); ++i) {
      if constexpr (std::is_constructible_v<
                        Group, std::initializer_list<SlottedIndex>>) {
        groups.emplace_back(std::initializer_list<SlottedIndex>{
            {m_braIndices.at(i), SlotType::Bra, m_variances.bra[i]},
            {m_ketIndices.at(i), SlotType::Ket, m_variances.ket[i]}});
      } else if constexpr (std::is_constructible_v<
                               Group, std::initializer_list<Index>>) {
        groups.emplace_back(std::initializer_list<Index>{m_braIndices.at(i),
                                                         m_ketIndices.at(i)});
      } else if constexpr (std::is_constructible_v<Group, SlottedIndex,
                                                   SlottedIndex>) {
        groups.emplace_back(
            SlottedIndex{m_braIndices.at(i), SlotType::Bra, m_variances.bra[i]},
            SlottedIndex{m_ketIndices.at(i), SlotType::Ket,
                         m_variances.ket[i]});
      } else {
        static_assert(
            std::is_constructible_v<Group, Index, Index>,
            "Group is expected to be constructible from two (slotted) indices "
            "or from an initializer_list of (slotted) indices");
        groups.emplace_back(m_braIndices.at(i), m_ketIndices.at(i));
      }
    }

    return groups;
  }

  Tensor result_as_tensor(std::wstring default_label = L"Unnamed") const {
    return Tensor(m_label.has_value() ? m_label.value() : default_label,
                  sequant::bra(m_braIndices), sequant::ket(m_ketIndices),
                  sequant::aux(m_auxIndices),
                  TensorSymmetries{.perm = m_symm,
                                   .braket = m_bksymm,
                                   .column = m_csymm,
                                   .variance = m_variances});
  }

  Variable result_as_variable(std::wstring default_label = L"Unnamed") const {
    SEQUANT_ASSERT(!produces_tensor());
    return Variable(m_label.has_value() ? m_label.value() : default_label,
                    m_parity);
  }

  bool produces_tensor() const {
    return !m_braIndices.empty() || !m_ketIndices.empty() ||
           !m_auxIndices.empty();
  }

  bool operator==(const ResultExpr &other) const = default;

 private:
  ExprPtr m_expr;

  template <typename Range1, typename Range2, typename Range3>
    requires(!std::is_constructible_v<IndexContainer, Range1> ||
             !std::is_constructible_v<IndexContainer, Range2> ||
             !std::is_constructible_v<IndexContainer, Range3>)
  ResultExpr(Range1 &&bra, Range2 &&ket, Range3 &&aux, Symmetry symm,
             BraKetSymmetry braket_symm, ColumnSymmetry column_symm,
             std::optional<std::wstring> label, ExprPtr expression)
      : ResultExpr(IndexContainer(bra.begin(), bra.end()),
                   IndexContainer(ket.begin(), ket.end()),
                   IndexContainer(aux.begin(), aux.end()), symm, braket_symm,
                   column_symm, std::move(label), std::move(expression)) {}

  ResultExpr(IndexContainer bra, IndexContainer ket, IndexContainer aux,
             Symmetry symm, BraKetSymmetry braket_symm,
             ColumnSymmetry column_symm, std::optional<std::wstring> label,
             ExprPtr expression);

  Symmetry m_symm = Symmetry::Nonsymm;
  BraKetSymmetry m_bksymm = BraKetSymmetry::Nonsymm;
  ColumnSymmetry m_csymm = ColumnSymmetry::Nonsymm;
  ConjugationParity m_parity = Variable::Defaults::conjugation_parity;
  SlotVariances m_variances = {};
  IndexContainer m_braIndices;
  IndexContainer m_ketIndices;
  IndexContainer m_auxIndices;
  std::optional<std::wstring> m_label;
};

}  // namespace sequant

#endif  // SEQUANT_EXPRESSIONS_RESULT_EXPR_HPP
