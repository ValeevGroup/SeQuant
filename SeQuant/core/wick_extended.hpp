#ifndef SEQUANT_CORE_WICK_EXTENDED_HPP
#define SEQUANT_CORE_WICK_EXTENDED_HPP

#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/density.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/op.hpp>
#include <SeQuant/core/rational.hpp>

#include <cstddef>
#include <optional>
#include <utility>

namespace sequant {

template <Statistics S>
class WickTheorem;

/// Gives the indices in the slots of the (anti)symmetrizers of the terms of
/// @p expr one basis per space. Such an index is the same index of the result
/// in every term, but a contraction pins it to a basis (see
/// detail::deduced_variance()) only in the terms where its operator is
/// contracted with one that has a basis. In every other term the index, still
/// without a basis instance, is replaced by one in that basis, and each slot
/// without a variance that it is summed with is given the variance that such
/// slots have in the terms where the index was pinned. A term also pins such an
/// index if it keeps it, without a basis instance but with a variance, in an
/// overlap with an index that has one: this is what a contraction that is
/// not an identity (e.g. between indices with different protoindices) leaves.
/// The variance is kept apart for the indices in the bra, ket and aux slots
/// of the (anti)symmetrizers.
///
/// WickTheorem::compute() does this for its result. A sum of results, or a
/// result that tensors holding such indices are multiplied into afterwards
/// (as when the theorem is given an operator sequence), needs it done again.
/// @param[in,out] expr an expression; its terms are the summands of its Sums,
/// and only the terms that are Products are examined
/// @throw Exception if, for one space, the indices in the slots of the
/// (anti)symmetrizers are in more than one basis instance, or the slots that
/// they are summed with differ in variance
void pin_symmetrizer_bases(ExprPtr &expr);

class IndexBasisRegistry;

namespace detail {

/// asserts that @p a and @p b, which meet in @p sp, do not reach the active
/// space if either carries protoindices: under a MultiProduct vacuum the
/// active orbitals are shared by every basis
void assert_protoindexed_not_active(const IndexBasisRegistry &ibr,
                                    const IndexSpace &sp, const Index &a,
                                    const Index &b);

/// @param own the variance of an operator
/// @param partner the variance of the operator it is contracted with
/// @param index the index of the operator
/// @return the variance that the operator is taken to have where its
/// contraction is an identity: @p own , unless it has none, @p partner has
/// one, and @p index has no basis yet (no basis instance). Such an operator
/// gets its basis from its partner and with it the opposite variance, so
/// that the contraction is the identity. This pins @p index to the basis of
/// the partner in one term only; see sequant::pin_symmetrizer_bases() for the
/// indices that the terms of a result share
SlotVariance deduced_variance(SlotVariance own, SlotVariance partner,
                              const Index &index);

/// controls extended_wick() and cumulant_expand(); see the WickTheorem setters
/// of the same names
struct ExtendedWickOptions {
  /// keep only terms with no surviving operators
  bool full_contractions = true;
  /// largest cumulant rank to form; nullopt = no bound; 0 or 1 = no cumulants
  std::optional<std::size_t> max_cumulant_rank = std::nullopt;
  /// rewrite every η as δ - γ
  bool eta_as_delta_minus_gamma = false;
  /// prune the contractions of topologically equivalent operators
  bool use_topology = true;
  /// pairs of input NormalOperator ordinals that must end up connected
  container::svector<std::pair<std::size_t, std::size_t>> nop_connections = {};
  /// pairs of input NormalOperator ordinals that must not be connected
  container::svector<std::pair<std::size_t, std::size_t>>
      nop_avoided_connections = {};
};

/// maps the index of a surviving Op to the ordinal of the input
/// NormalOperator it came from
using OpProvenance = container::map<Index, std::size_t>;

/// the value of a cumulant block; a spin-free variant would override this
template <Statistics S>
ExprPtr block_value(const NormalOperator<S> &block) {
  return density::make_cumulant(block);
}

/// a per-term scalar weight (1 for spin-orbital); a spin-free variant would
/// put its cycle factor here
template <Statistics S>
rational term_weight(
    const NormalOperator<S> & /*survivors*/,
    const container::svector<container::svector<std::size_t>> & /*blocks*/) {
  return 1;
}

/// expands the surviving operators of each term of the standard theorem's
/// MultiProduct-vacuum output (partial contractions) into cumulant blocks
/// @param wick_output the standard theorem's output
/// @param provenance the input NormalOperator ordinal of every surviving Op
/// @param opts `full_contractions`, `max_cumulant_rank`, `nop_connections`
///        and `nop_avoided_connections` are used
/// @note a block has k creators and k annihilators, 2 <= k <=
///       `max_cumulant_rank`, all active, and legs from at least two input
///       NormalOperators; its sign is the parity of moving each block's legs,
///       in order, to the front of the surviving operator string, and the
///       remaining operators (if `!opts.full_contractions`) are kept as a
///       MultiProduct-vacuum NormalOperator
/// @pre every γ/η index is pure-active, and every surviving index is
///      pure-active, pure core or pure virtual
template <Statistics S>
ExprPtr cumulant_expand(const ExprPtr &wick_output,
                        const OpProvenance &provenance,
                        const ExtendedWickOptions &opts);

extern template ExprPtr cumulant_expand<Statistics::FermiDirac>(
    const ExprPtr &, const OpProvenance &, const ExtendedWickOptions &);

/// applies the extended (generalized-normal-order) Wick theorem to @p input;
/// this is WickTheorem::compute() under a MultiProduct vacuum
/// @param input a Product or Sum of Products with NormalOperator<S> factors
///        normal-ordered relative to Vacuum::MultiProduct, or an
///        ExprPtr to a NormalOperatorSequence<S>
/// @param stats_sink the WickTheorem whose stats() accumulate those of the
///        standard theorem's runs
/// @return the result in which every γ, η and κ index is active; the
///         core (virtual) part of a contraction is a Kronecker delta, applied
///         unless both of its indices are external
/// @pre the default context's vacuum is MultiProduct
/// @throw Exception if an ordinal of `opts.nop_connections` or
///        `opts.nop_avoided_connections` is not that of an input
///        NormalOperator of a term with operators; a term without operators
///        is kept as it is
template <Statistics S>
ExprPtr extended_wick(ExprPtr input, const ExtendedWickOptions &opts,
                      WickTheorem<S> &stats_sink);

extern template ExprPtr extended_wick<Statistics::FermiDirac>(
    ExprPtr, const ExtendedWickOptions &,
    WickTheorem<Statistics::FermiDirac> &);

}  // namespace detail

}  // namespace sequant

#endif  // SEQUANT_CORE_WICK_EXTENDED_HPP
