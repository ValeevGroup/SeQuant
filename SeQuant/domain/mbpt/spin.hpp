//
// Created by Eduard Valeyev on 2019-02-27.
//

#ifndef SEQUANT_DOMAIN_MBPT_SPIN_HPP
#define SEQUANT_DOMAIN_MBPT_SPIN_HPP

#include <SeQuant/domain/mbpt/fwd.hpp>

#include <SeQuant/domain/mbpt/space_qns.hpp>

#include <SeQuant/core/container.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/utility/aggregate.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/overloads.hpp>
#include <SeQuant/core/utility/string.hpp>

#include <range/v3/algorithm/contains.hpp>

#include <cstdint>
#include <string>
#include <vector>

namespace sequant::mbpt {

// Spin is a scoped enum, hence not implicitly convertible to
// QuantumNumbersAttr::bitset_t
static_assert(!std::is_convertible_v<sequant::mbpt::Spin, bitset_t>);
// QuantumNumbersAttr::bitset_t cannot be constructed from Spin
static_assert(!std::is_constructible_v<bitset_t, sequant::mbpt::Spin>);
// but Spin can be cast to QuantumNumbersAttr::bitset_t
static_assert(meta::is_statically_castable_v<sequant::mbpt::Spin, bitset_t>);
// Spin cannot be cast to nonsense ...
static_assert(
    !meta::is_statically_castable_v<sequant::mbpt::Spin, std::string>);

inline Spin operator~(Spin s) {
  return static_cast<Spin>(~(static_cast<bitset_t>(s)));
}
inline Spin operator|(Spin s1, Spin s2) {
  return static_cast<Spin>(static_cast<bitset_t>(s1) |
                           static_cast<bitset_t>(s2));
}
inline Spin operator&(Spin s1, Spin s2) {
  return static_cast<Spin>(static_cast<bitset_t>(s1) &
                           static_cast<bitset_t>(s2));
}

/// converts QuantumNumbersAttr to Spin
/// @note this filters out all bits not used in Spin
inline Spin to_spin(const QuantumNumbersAttr& t) {
  SEQUANT_ASSERT((t.to_int32() & mask_v<Spin>) != 0);
  return static_cast<Spin>(t.to_int32() & mask_v<Spin>);
}

/// removes spin annotation in QuantumNumbersAttr by unsetting the bits used by
/// Spin
inline QuantumNumbersAttr spinannotation_remove(const QuantumNumbersAttr& t) {
  static_assert((~(~mask_v<Spin> & ~bitset::reserved) & ~bitset::reserved) ==
                    mask_v<Spin>,
                "Spin bitmask uses reserved bits");
  return t.intersection(QuantumNumbersAttr(~mask_v<Spin> & ~bitset::reserved));
}

/// removes spin annotation, if any
template <typename WS, typename = std::enable_if_t<
                           meta::is_wstring_or_view_v<std::decay_t<WS>>>>
std::wstring spinannotation_remove(WS&& label) {
  auto view = to_basic_string_view(label);
  SEQUANT_ASSERT(!ranges::contains(view, L'_'));
  const auto has_annotation = view.back() == L'↑' || view.back() == L'↓';
  return std::wstring{view.data(),
                      view.data() + view.size() - (has_annotation ? 1 : 0)};
}

/// adds spin annotation to IndexSpace base label or Index (full) label
template <typename WS, typename = std::enable_if_t<
                           meta::is_wstring_or_view_v<std::decay_t<WS>>>>
std::wstring spinannotation_add(WS&& label, Spin s) {
  [[maybe_unused]] auto view = to_basic_string_view(label);
  SEQUANT_ASSERT(!ranges::contains(view, L'_'));
  SEQUANT_ASSERT(view.back() != L'↑' && view.back() != L'↓');
  switch (s) {
    case Spin::any:
      return std::wstring(std::forward<WS>(label));
    case Spin::alpha:
      return std::wstring(std::forward<WS>(label)) + L'↑';
    case Spin::beta:
      return std::wstring(std::forward<WS>(label)) + L'↓';
    case Spin::null:
      SEQUANT_ABORT("Invalid spin quantum number");
  }

  SEQUANT_UNREACHABLE;
}

/// replaces spin annotation to
template <typename WS, typename = std::enable_if_t<
                           meta::is_wstring_or_view_v<std::decay_t<WS>>>>
std::wstring spinannotation_replacе(WS&& label, Spin s) {
  auto label_sf = spinannotation_remove(std::forward<WS>(label));
  return spinannotation_add(label_sf, s);
}

/// @name spin-casing of indices
/// An index in a named basis instance is moved to the registry's entry for
/// that instance in the spin-cased space, which carries that basis's own
/// metadata (e.g. the extents of the α and β bases differ in a spin-polarized
/// state); the entry is not derived from the index's own basis.
/// Only the index itself is spin-cased: its protoindices are indices of their
/// own and keep their spins, e.g. `make_spinbeta` takes `a_1<i↑_1,i_2>` to
/// `a↓_1<i↑_1,i_2>`.
/// @throw Exception if the index is in a named basis instance that the default
///        registry does not name in the spin-cased space
/// @{

// make alpha-spin idx
[[nodiscard]] Index make_spinalpha(const Index& idx);

// make beta-spin idx
[[nodiscard]] Index make_spinbeta(const Index& idx);

// make null-spin idx
[[nodiscard]] Index make_spinfree(const Index& idx);

/// @}

/// @brief Preserving particle symmetry, swaps bra and ket labels on all tensors
/// in an expression
/// @param expr ExprPtr to transform
/// @return transformed expression
ExprPtr swap_bra_ket(const ExprPtr& expr);

/// @brief Adds spins to indices in an expression with a replacement map
/// @param expr an expression pointer
/// @param index_replacements a map of pairs containing the index and the
/// corresponding replacement
/// @return expr the ExprPtr with substituted indices
ExprPtr append_spin(const ExprPtr& expr,
                    const container::map<Index, Index>& index_replacements);

/// @brief Removes spin label from all indices in an expression
/// @param expr an ExprPtr with spin indices
/// @return expr an ExprPtr with spin labels removed
ExprPtr remove_spin(const ExprPtr& expr);

/// @brief Checks that columns conserve Ms (azimuthal spin qn); only
/// filled columns (with 2 non-null indices) are considered
/// @param tensor a tensor
/// @return true if  columns conserve Ms
bool ms_conserving_columns(const AbstractTensor& tensor);

/// @brief Checks if all indices have same ms
/// @param tensor a tensor
/// @return true if all indices have same ms
bool ms_uniform_tensor(const AbstractTensor& tensor);

/// @brief Check if the number of alpha spins in bra and ket are equal;
/// beta spins will match if total number of indices is the same
/// @param tensor with spin indices
/// @return true if number of alpha spins match in bra and ket
bool can_expand(const AbstractTensor& tensor);

/// @brief expand an antisymmetric tensor
///
/// @details For spin-indices, the tensor is NOT expanded if all spin-labels
/// are either alpha or beta
/// @param[in] tensor a tensor
/// @param[in] skip_spinsymm is true, will not expand tensors whose indices
///            all have the same spin [default=false]
/// @return an ExprPtr containing the sum of expanded terms, if antisymmetric
ExprPtr expand_antisymm(const Tensor& tensor, bool skip_spinsymm = false);

/// @brief expands all antisymmetric tensors in an expression
/// @param expr an expression to expand
/// @param skip_spinsymm is true, will not expand tensors whose indices all have
/// same spin [default=false]
/// @return an expression pointer with expanded tensors as a sum
ExprPtr expand_antisymm(const ExprPtr& expr, bool skip_spinsymm = false);

/// @brief Generates a vector of replacement maps for antisymmetrization (A)
/// tensor
/// @param A An antisymmetrizer tensor (A) (with > 2 particle indices)
/// @return Vector of replacement maps
container::svector<container::map<Index, Index>> A_maps(const Tensor& A);

/// @brief Expand a product containing the antisymmetrization (A) tensor
/// @param product a Product that may or may not include the antisymmetrizer
/// @return an ExprPtr containing sum of expanded terms if A is present
/// @throw Exception if @p product has several antisymmetrizers
/// @throw Exception if a term has indices with protoindices and a permutation
/// does not map the indices of the antisymmetrizer onto themselves (an
/// index takes the images of its protoindices), or the term has two indices of
/// one label (see enforce_one_index_per_label())
ExprPtr expand_A_op(const ProductPtr& product);

/// @brief Write expression in terms of Symmetrizer (S operator)
/// @param product
/// @return expression pointer with Symmstrizer operator
/// @throw Exception if @p product has several antisymmetrizers
/// @throw Exception if a term has indices with protoindices and a permutation
/// does not map the indices of the antisymmetrizer onto themselves (an
/// index takes the images of its protoindices), or the term has two indices of
/// one label (see enforce_one_index_per_label())
ExprPtr symmetrize_expr(const ProductPtr& product);

/// @brief Writes the antisymmetrizer (A) of each term in terms of the
/// symmetrizer (S)
///
/// A is expanded in part, over the permutations of the indices of one of its
/// bundles; the symmetrizer stands for the rest. Products of sums are expanded
/// first (see expand()), so that an antisymmetrizer anywhere in @p expr is
/// found: the result has none.
/// @param expr any ExprPtr
/// @return @p expr, expanded, with the antisymmetrizer of each term replaced
/// @throw Exception if @p expr, expanded, is a sum with two terms whose
/// antisymmetrizers differ (see expand_A_op(const ExprPtr&))
ExprPtr symmetrize_expr(const ExprPtr& expr);

/// @brief Expand an expression containing the antisymmetrization (A) tensor
///
/// The antisymmetrizer of a term holds the indices of the result, each in its
/// slot, and the expansion drops it: the expanded terms can be told apart by
/// the names of these indices only. The terms of a sum must therefore have
/// the same antisymmetrizer, with the same indices in the same slots.
/// Canonicalization is sure to keep it only if its indices are named (see
/// CanonicalizeOptions::named_indices); otherwise they count as summed, and
/// may be renamed and reordered term by term.
/// Products of sums are expanded first (see expand()), so that an
/// antisymmetrizer anywhere in @p expr is found: the result has none.
/// @param expr any ExprPtr
/// @return an ExprPtr containing sum of expanded terms if A is present
/// @throw Exception if @p expr, expanded, is a sum with two terms whose
/// antisymmetrizers differ
ExprPtr expand_A_op(const ExprPtr& expr);

/// @brief Generates a vector of replacement maps for particle permutation
/// operator
/// @param P a particle permutation operator (with > 2 particle indices)
/// @return Vector of replacement maps
container::svector<container::map<Index, Index>> P_maps(const Tensor& P);

/// @brief Expand a product containing the particle permutation (P) tensor
/// @param product a Product that may or may not contain P tensor
/// @return an ExprPtr containing sum of expanded terms if P is present
/// @throw Exception if a term has indices with protoindices and a permutation
/// does not map the indices of the operator onto themselves (an
/// index takes the images of its protoindices), or the term has two indices of
/// one label (see enforce_one_index_per_label())
ExprPtr expand_P_op(const ProductPtr& product);

/// @brief Expand an expression containing the particle permutation (P) tensor
/// @param expr any ExprPtr
/// @return an ExprPtr containing sum of expanded terms if P is present
ExprPtr expand_P_op(const ExprPtr& expr);

container::svector<container::map<Index, Index>> S_replacement_maps(
    const Tensor& S);

/// @brief Expand S operator
/// @throw Exception if a term has indices with protoindices and a permutation
/// does not map the indices of the symmetrizer onto themselves (an
/// index takes the images of its protoindices), or the term has two indices of
/// one label (see enforce_one_index_per_label())
ExprPtr S_maps(const ExprPtr& expr);

// clang-format off
/// @brief Traces out spin degrees of freedom from fermionic operator moments
/// @details This function is designed for integrating spin out of
/// expressions obtained as (k,k)-moment of a fermionic operator:
/// A_{p_1 .. p_k}^{q_1 .. q_k} <a^{p_1 .. p_k}_{q_1 .. q_k} op>
/// with A antisymmetric tensor, op an arbitrary fermionic operator, and
/// the expectation value is with respect to a closed-shell Fermi vacuum.
/// @param expr an input expression
/// @param ext_index_groups groups of external indices
/// @param full_expansion if true, we first fully expand the
/// antisymmetrizer, which makes spintracing expensive because of the large
/// number of terms. If false, we expand it in terms of the symmetrizer,
/// which results in a partial expansion.
/// @return the spin-free form of expr
/// @warning the "antisymmetrizer" tensor A is assumed to be at the front of each tensor
/// network, hence must use "complete" canonicalization to produce the input expression.
// clang-format on
ExprPtr closed_shell_spintrace(
    const ExprPtr& expr,
    const container::svector<container::svector<SlottedIndex>>&
        ext_index_groups = {},
    bool full_expansion = false);
ExprPtr closed_shell_spintrace(const ExprPtr& expr, EmptyInitializerList,
                               bool full_expansion = false);
ExprPtr closed_shell_spintrace(
    const ExprPtr& expr,
    const container::svector<container::svector<Index>>& ext_index_groups,
    bool full_expansion = false);

container::svector<ResultExpr> closed_shell_spintrace(
    const ResultExpr& expr, bool full_expansion = false);

// clang-format off
/// biorthogonalization variants
enum class BiorthogonalizationMethod : std::uint8_t {
  /// standard biorthogonalization method
  V1,
  /// improved Wang-Knizia biorthogonalization (DOI 10.48550/arXiv.1805.00565), with factored out the Non-Null-Space (NNS) projector (expressed as a linear combination of permutations)
  V2
};
// clang-format on

/// controls behavior of biorthogonal closed-shell spin-tracing
struct ClosedShellCCSpintraceOptions {
  SEQUANT_DESIGNATED_INIT_ONLY;
  BiorthogonalizationMethod method = BiorthogonalizationMethod::V2;
  /// set to true to use sequant::spintrace which does not assume closed-shell
  /// (spin-free) basis and thus has an exponential cost;
  /// the default is to use closed_shell_spintrace, which is more efficient
  /// @note the V2 method does not spin-trace, hence ignores this
  bool naive_spintrace = false;
};

// clang-format off
/// @brief like closed_shell_spintrace but transforms spin-free moments to biorthogonal form
///
/// The V1 method:
/// - factors out symmetrizer from the antisymmetrizer,
///   "sets it aside" (removes from the expression), and
///   expands the rest of the antisymmetrizer,
/// - spin-traces the resulting expression assuming spin-restricted basis and
///   closed-shell reference,
/// - biorthogonalizes,
/// - applies the particle symmetrizer and simplifies.
///
/// The V2 method produces an expression that becomes equivalent to that of V1
/// if the biorthogonal NNS projector (particular linear combination of
/// permutation operators) is applied. The biorthogonal NNS projection should be
/// performed numerically.
///
/// The V2 expression is the column-symmetrized set of coefficients of the
/// expansion of the ket in the (linearly dependent) spin-free basis;
/// biorthogonalization of its spin-free moments yields the NNS projection of
/// these coefficients. The coefficients follow from each term by the rules of
/// spin-free diagrammatics, with no need to spin-trace or to biorthogonalize:
/// - omit the antisymmetrizer and expand the antisymmetric tensors,
/// - every external index is connected through the tensor columns (each
///   column is a fermion line segment) to exactly one other external index;
///   permute the external bra indices so that every line connects the two
///   indices of the same column of the result,
/// - scale by the parity of that permutation and by 2 per closed loop,
/// - apply the particle symmetrizer and simplify.
///
/// V2 requires each external index to be paired (particle-conserving
/// residuals), every tensor to have as many bra as ket indices, and, unless
/// there are fewer than 2 external columns, every term to include the
/// antisymmetrizer (which pairs the external indices into columns). Like
/// expand_A_op, it requires the permutations of the antisymmetrizer to be
/// permutations of labels, i.e. to permute an index together with its
/// protoindices.
/// @warning the antisymmetrizer is assumed to be at the front of each tensor
/// network, hence must use "complete" canonicalization to produce the input expression.
/// @param expr input expression; products of sums are expanded first (see
///             expand())
/// @throw Exception if @p expr, expanded, is a sum with two terms whose
///        antisymmetrizers differ (see expand_A_op(const ExprPtr&)), or if a
///        term has several; V2 only: if @p expr does not meet its requirements
/// @param options optional parameter controlling the algorithm selection and
///                other traits; the default is to use
///                the V2 method
// clang-format on
ExprPtr closed_shell_CC_spintrace(ExprPtr const& expr,
                                  ClosedShellCCSpintraceOptions options = {});

/// @sa closed_shell_CC_spintrace
ExprPtr closed_shell_CC_spintrace_v1(
    ExprPtr const& expr,
    ClosedShellCCSpintraceOptions options = {
        .method = BiorthogonalizationMethod::V1, .naive_spintrace = false});

/// @sa closed_shell_CC_spintrace
ExprPtr closed_shell_CC_spintrace_v2(
    ExprPtr const& expr,
    ClosedShellCCSpintraceOptions options = {
        .method = BiorthogonalizationMethod::V2, .naive_spintrace = false});

namespace detail {

/// @brief the V2 method of closed_shell_CC_spintrace as it was implemented
///        originally; kept to validate closed_shell_CC_spintrace_v2
///
/// Spin-traces like the V1 method, biorthogonalizes, collects the terms that
/// differ only by a permutation of the external indices (i.e. have same
/// colored graph hash), and of each group keeps the terms with the largest
/// coefficient.
/// @warning unlike closed_shell_CC_spintrace_v2, is correct only if the
///          indices of the antisymmetrizer are in the canonical order (that
///          of a canonicalized expression)
/// @sa closed_shell_CC_spintrace
ExprPtr closed_shell_CC_spintrace_v2_via_biorthogonalization(
    ExprPtr const& expr,
    ClosedShellCCSpintraceOptions options = {
        .method = BiorthogonalizationMethod::V2, .naive_spintrace = false});

}  // namespace detail

/// @brief Swap spin labels in a tensor
/// @details flips the spin of every index of the tensor (aux indices
/// included) and of each of their protoindices; an index or a protoindex
/// without a spin is left as is
Tensor swap_spin(const Tensor& t);

/// @brief Swap spin labels in an expression
ExprPtr swap_spin(const ExprPtr& expr);

/// @brief Merge operators into a single operator (designed for P operator)
/// @warning Repetition of indices is allowed in a bra or a ket
ExprPtr merge_tensors(const Tensor& O1, const Tensor& O2);

/// @brief Vector of Anti-symmetrizers for spin-traced open-shell expr
std::vector<ExprPtr> open_shell_A_op(const Tensor& A);

/// @brief Generate a vector of permutation operators for partial expansion of
/// antisymmstrizer
/// @details The antisymmetrizer need not be fully expanded to spin-trace for
/// open-shell case. By expanding only the unlike spin terms, the
/// antisymmetrizer is pereserved for same-spin particle indices.
/// @param A Antisymmetrizer tensor produced in Coupled Cluster
/// @return a vector of expression pointers containing permutation operators as
/// a sum
/// @warning This function assumes the antisymmetrizer (A) has a canonical form
std::vector<ExprPtr> open_shell_P_op_vector(const Tensor& A);

// clang-format off
/// @brief Traces out spin degrees of freedom from fermionic operator moments
/// @details This function is designed for integrating spin out of
/// expressions obtained as (k,k)-moment of a fermionic operator:
/// A_{p_1 .. p_k}^{q_1 .. q_k} <a^{p_1 .. p_k}_{q_1 .. q_k} op>
/// with A antisymmetric tensor, op an arbitrary fermionic operator, and
/// the expectation value is with respect to an open-shell Fermi vacuum.
/// @param expr an input expression
/// @param ext_index_groups groups of external indices
/// @param target_spin_case if non-null specifies the target spin case of the external indices, else produces equations for all spin cases
/// @return vector of spin-traced expressions for each spincase
/// @warning the "antisymmetrizer" tensor A is assumed to be at the front of each tensor
/// network, hence must use "complete" canonicalization to produce the input expression.
/// @note this performs full expansion of the antisymmetrizer
/// @sa open_shell_CC_spintrace
// clang-format on
std::vector<ExprPtr> open_shell_spintrace(
    const ExprPtr& expr,
    const container::svector<container::svector<SlottedIndex>>&
        ext_index_groups,
    const std::optional<std::size_t>& target_spin_case = std::nullopt);
std::vector<ExprPtr> open_shell_spintrace(
    const ExprPtr& expr, EmptyInitializerList,
    const std::optional<std::size_t>& target_spin_case = std::nullopt);
std::vector<ExprPtr> open_shell_spintrace(
    const ExprPtr& expr,
    const container::svector<container::svector<Index>>& ext_index_groups,
    const std::optional<std::size_t>& target_spin_case = std::nullopt);

// clang-format off
/// @brief Like open_shell_spintrace but uses minimal expansion of the antisymmetrizer
/// @details This function is designed for integrating spin out of
/// expressions obtained as (k,k)-moment of a fermionic operator:
/// A_{p_1 .. p_k}^{q_1 .. q_k} <a^{p_1 .. p_k}_{q_1 .. q_k} op>
/// with A antisymmetric tensor, op an arbitrary fermionic operator, and
/// the expectation value is with respect to an open-shell Fermi vacuum.
/// Antisymmetrizer is expanded partially to produce antisymmetrizer for
/// spin-up and spin-down columns.
/// Expressions without a leading antisymmetrizer (e.g. a CC energy expression)
/// collapse to a single expression which sums over all spin combinations
/// @param expr the input expression; products of sums are expanded first (see
/// expand())
/// @return vector of spin-traced expressions for each spincase
/// @throw Exception if @p expr, expanded, is a sum with two terms whose
/// antisymmetrizers differ (see expand_A_op(const ExprPtr&)), or if a term has
/// several
/// @warning when an "antisymmetrizer" tensor A is present it is assumed to be at the
/// front of each tensor network, hence must use "complete" canonicalization to produce
/// the input expression.
// clang-format on
std::vector<ExprPtr> open_shell_CC_spintrace(const ExprPtr& expr);

/// @brief Transforms an expression from spin orbital to spin-free (spatial)
/// orbital form
/// @details Given an expression, this function extracts all indices and adds a
/// spin attribute to all the indices in the expression. A map is generated with
/// all possible spin permutations and substituted in the expression. Based on
/// spin symmetry of particle indices: the non-zero terms are expanded, the spin
/// labels removed and a sum of all non-zero expressions is returned.
/// @param expr ExprPtr with spin orbital indices
/// @param ext_index_groups groups of external indices
/// @param spinfree_index_spaces if true, will assume that all index spaces are
/// spin-free and will remove spin from all indices of the result before
/// returning
/// @return an expression with spin integrated/adapted
/// @warning The result of this function is not simplified since this is a
/// building block for more specialized spin-tracing functions
ExprPtr spintrace(const ExprPtr& expr,
                  const container::svector<container::svector<SlottedIndex>>&
                      ext_index_groups = {},
                  bool spinfree_index_spaces = true);
ExprPtr spintrace(const ExprPtr& expr, EmptyInitializerList,
                  bool spinfree_index_spaces = true);
ExprPtr spintrace(
    const ExprPtr& expr,
    const container::svector<container::svector<Index>>& ext_index_groups,
    bool spinfree_index_spaces = true);

container::svector<ResultExpr> spintrace(const ResultExpr& expr,
                                         bool spinfree_index_spaces = true);

}  // namespace sequant::mbpt

#endif  // SEQUANT_DOMAIN_MBPT_SPIN_HPP
