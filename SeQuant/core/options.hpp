//
// Created by Eduard Valeyev on 8/25/25.
//

#ifndef SEQUANT_CORE_OPTIONS_HPP
#define SEQUANT_CORE_OPTIONS_HPP

#include <SeQuant/core/index.hpp>
#include <SeQuant/core/utility/aggregate.hpp>

#include <cstdint>
#include <optional>
#include <string>
#include <vector>

namespace sequant {

/// canonicalization methods
enum class CanonicalizationMethod : std::uint8_t {
  /// Enables use of expression topology in the canonicalization, may be
  /// expensive.
  /// @note Canonicalization of tensor networks must take into account the
  ///       topology of the TN; this enables the use of canonical graph
  ///       sort of all TN elements. By itself it leaves the order of named
  ///       indices in (anti)symmetric slots to the graph, so its result
  ///       depends on how an expression is spelled (e.g. a lone tensor vs the
  ///       same tensor scaled) and may be aesthetically poor; Complete
  ///       canonicalization does not.
  Topological = 0b01,
  /// Enables the use of rapid canonicalization based on lexicographic sort.
  /// @note for TN this performs lexicographic sort of tensors, slots and
  /// slot bundles, and indices. Produces aesthetically pleasing result,
  /// but incomplete if some tensors are identical
  Lexicographic = 0b10,
  /// Enables use of Topological, then Lexicographic. Guaranteed to work even
  /// if some tensors are identical, and the result is aesthetically pleasing.
  Complete = Topological | Lexicographic,
  /// Lexicographic = quick-and-dirty
  Rapid = Lexicographic
};

CanonicalizationMethod operator&(CanonicalizationMethod m1,
                                 CanonicalizationMethod m2);
CanonicalizationMethod operator|(CanonicalizationMethod m1,
                                 CanonicalizationMethod m2);
std::wstring to_wstring(CanonicalizationMethod m);

/// @brief options that control behavior of `canonicalize()`
struct CanonicalizeOptions {
  SEQUANT_DESIGNATED_INIT_ONLY;
  enum class IgnoreNamedIndexLabel : bool { Yes = true, No = false };
  enum class FoldKramers : bool { Yes = true, No = false };
  enum class FoldKramersEvalLeaves : bool { Yes = true, No = false };

  /// TN canonicalization method
  /// @internal
  /// TODO revert to CanonicalizationMethod::Topological once issues with
  /// external index handling exemplified by
  /// https://github.com/ValeevGroup/SeQuant/pull/406
  /// https://github.com/ValeevGroup/SeQuant/issues/426
  /// and https://github.com/ValeevGroup/SeQuant/issues/287
  /// is fixed
  /// @endinternal
  CanonicalizationMethod method = CanonicalizationMethod::Complete;
  /// specifies named indices; by default all indices that appear only once are
  /// deduced to be named, but this may be misleading if e.g. single
  /// summed-over dummy index appears in an expression. A named index is not
  /// summed over; since it depends on its protoindices, they must be named
  /// too: its users reject a set that does not include them (see
  /// enforce_protoindices_named()). Any other index that occurs only as a
  /// protoindex is summed over.
  std::optional<container::set<Index>> named_indices = std::nullopt;
  /// whether the graph-based canonicalization ignores the labels of named
  /// indices, so that the structure of the result does not depend on them;
  /// named indices that an automorphism of the network can exchange are then
  /// placed in the order of their labels, as the context's index comparer
  /// orders them; the result is determined only if that comparer orders every
  /// two named indices of the network. A Sum canonicalizes its summands with
  /// labels distinguished regardless.
  IgnoreNamedIndexLabel ignore_named_index_labels = IgnoreNamedIndexLabel::Yes;
  /// whether to apply the Kramers (time-reversal) network fold: every
  /// connected component of KramersSymmetry::TimeReversal tensors joined by
  /// shared flavored dummy indices is given one orientation (the one with
  /// fewer down-first tensors), flipped tensors acquiring the conjugation
  /// marker and the phase; components touching a named index are pinned.
  /// Engaged only when the default context's registry has Kramers partner
  /// spaces (IndexBasisRegistry::add_kramers_partners).
  FoldKramers fold_kramers = FoldKramers::No;
  /// whether an EvalExpr LEAF applies the single-tensor Kramers fold (a
  /// down-first leaf shares the up-first partner's hash/cache slot with a
  /// {conj, phase} transform). Off by default: the leaf provider serves the
  /// leaf's own spelling and the transform cannot relabel flavors, so this
  /// is only correct when the provider aliases the Kramers partner block
  /// (serving-level aliasing).
  FoldKramersEvalLeaves fold_kramers_eval_leaves = FoldKramersEvalLeaves::No;

  enum class FoldConjugatePairs : bool { Yes = true, No = false };
  /// whether simplify() folds complex-conjugate-related summand pairs
  /// (A + A꙳ -> 2 Re(A), A - A꙳ -> 2i Im(A)) after canonicalization;
  /// engaged only when the default context's registry contains a
  /// complex-field base space (in a real field conjugation is trivial and
  /// plain canonicalization already merges such pairs). Read by simplify()
  /// only; canonicalize() does not fold.
  /// @note the folded `Re`/`Im` nodes are evaluated by the evaluation engine
  ///       (EvalOp::RealPart/ImagPart) but are not accepted by spin tracing
  ///       or by export, hence the default is No
  FoldConjugatePairs fold_conjugate_pairs = FoldConjugatePairs::No;

  static CanonicalizeOptions default_options();
  CanonicalizeOptions copy_and_set(CanonicalizationMethod) const;
  CanonicalizeOptions copy_and_set(std::optional<container::set<Index>>) const;
  CanonicalizeOptions copy_and_set(IgnoreNamedIndexLabel) const;
  CanonicalizeOptions copy_and_set(FoldConjugatePairs) const;
  CanonicalizeOptions copy_and_set(FoldKramers) const;
  CanonicalizeOptions copy_and_set(FoldKramersEvalLeaves) const;

  /// @return true if @p a and @p b agree in every member
  friend bool operator==(const CanonicalizeOptions& a,
                         const CanonicalizeOptions& b) {
    // the bindings name every member (guard is the SEQUANT_DESIGNATED_INIT_ONLY
    // tag), so that a member added to CanonicalizeOptions fails to compile here
    // until it is compared
    const auto& [guard_a, method_a, named_indices_a, ignore_labels_a,
                 fold_kramers_a, fold_kramers_leaves_a, fold_a] = a;
    const auto& [guard_b, method_b, named_indices_b, ignore_labels_b,
                 fold_kramers_b, fold_kramers_leaves_b, fold_b] = b;
    (void)guard_a;
    (void)guard_b;
    return method_a == method_b && named_indices_a == named_indices_b &&
           ignore_labels_a == ignore_labels_b &&
           fold_kramers_a == fold_kramers_b &&
           fold_kramers_leaves_a == fold_kramers_leaves_b && fold_a == fold_b;
  }
};

}  // namespace sequant

#endif  // SEQUANT_CORE_OPTIONS_HPP
