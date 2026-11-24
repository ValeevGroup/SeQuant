#ifndef SEQUANT_TESTS_UNIT_DERIV_IDENTITIES_HPP
#define SEQUANT_TESTS_UNIT_DERIV_IDENTITIES_HPP

#include <SeQuant/core/container.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index.hpp>
#include "evaluator.hpp"

#include <cstddef>
#include <cstdint>
#include <functional>
#include <initializer_list>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace sequant::deriv::test {

// the CC variants

/// a CC variant
struct CCVariant {
  bool csv = false;
  /// closed-shell spin-traced
  bool traced = false;
  /// open-shell spin-traced
  bool open_shell = false;
  /// 0: every test over the CC variants runs all its checks on this one.
  /// n > 0: only a reduced part runs on it: the reference equations in full
  /// and the identities over pairs on reduced_pairs() only, by its amplitudes
  /// only; the other tests over the CC variants leave it out
  std::size_t reduced_stride = 0;
};

std::string name_of(const CCVariant& variant);

/// CC{2}: canonical and CSV, spin-orbital and closed-shell traced, and
/// canonical open-shell. Under SEQUANT_SKIP_LONG_TESTS the spin-orbital
/// variants run every check, the others the reduced part: every equation of
/// canonical traced and open-shell (stride 1) and every fourth of CSV traced
/// (stride 4, which leaves out its Lagrangians) by one amplitude each. CSV
/// open-shell is left out until core is fixed: core's open_shell_CC_spintrace
/// under CSV gives a protoindex the spin of the slot that carries it, so the
/// index of a mixed-spin pair holds two spins within a term
container::svector<CCVariant> cc_variants();

/// the equations of a CC variant and the differentiation variables to take
/// their derivatives by
struct VariantEquations {
  CCVariant variant = {};
  std::vector<std::pair<std::wstring, ExprPtr>> equations = {};
  /// those leaves_as_diff_vars() makes and those generated_equations() names
  Expressions diff_vars = {};
};

/// calls @p f with the equations of @p variant , made once per process and
/// used under its context
void with_variant_equations(
    const CCVariant& variant,
    const std::function<void(const VariantEquations&)>& f);

/// the equation of @p variant_equations named @p name ; it must exist
ExprPtr equation_named(const VariantEquations& variant_equations,
                       std::wstring_view name);

/// the pairs (k, l) of the k-th equation of @p variant_equations and the l-th
/// of the n @p amplitudes that @p variant , marked reduced, checks
/// the identities over pairs on: the j-th pair (from 0) is the last of the j-th
/// run of variant.reduced_stride equations, by the (j mod m)-th of the m
/// amplitudes, in their order, of whose symbol the equation holds a leaf; by
/// the (j mod n)-th amplitude if there is none
container::svector<std::pair<std::size_t, std::size_t>> reduced_pairs(
    const CCVariant& variant, const VariantEquations& variant_equations,
    const Expressions& amplitudes);

// the inputs

/// the elements J the evaluator reads per (equation, differentiation variable)
/// pair
inline constexpr std::size_t samples_per_pair = 1;

/// the draws I1 takes per pair on its second try
inline constexpr std::size_t retry_draws = 64;

/// the differentiation variables other than amplitudes a CC variant is checked
/// by
inline constexpr std::size_t sampled_diff_vars = 4;

/// a hash of @p text that is the same on every platform
std::uint64_t stable_hash(std::string_view text);

/// whether @p x is an amplitude: t or λ, perturbed or conjugated
bool is_amplitude(const ExprPtr& x);

/// the differentiation variables the identities run by, and those diff rejects
struct CheckedDiffVars {
  /// every amplitude, and the sampled_diff_vars others (integrals, overlaps)
  /// of least stable_hash()
  Expressions diff_vars;
  /// those diff rejects with some equation of the CC variant, by the text
  /// of the first rejection
  container::map<std::string, Expressions> rejected;
};

/// the differentiation variables of @p variant_equations diff accepts with
/// every equation, and those it rejects; anything else diff throws propagates
CheckedDiffVars checked_diff_vars(const VariantEquations& variant_equations);

/// @p x with the label @p label , its symmetries and indices kept; written as
/// a conjugate or an adjoint (x^*, t⁺), it stays so
ExprPtr relabeled(const ExprPtr& x, std::wstring_view label);

/// @p x with each index and protoindex renamed to the ordinal @p by higher
ExprPtr renamed_apart(const ExprPtr& x, std::size_t by);

/// @p e without the factors Â, Ŝ whose slots are all among @p indices
ExprPtr without_projectors_over(const ExprPtr& e,
                                const container::set<Index>& indices);

/// the terms of @p e , in order, for which @p keep is true, called once per
/// term in that order: their sum, the term itself if one is kept,
/// Constant(0) if none is
ExprPtr terms_where(const ExprPtr& e,
                    const std::function<bool(const ExprPtr& term)>& keep);

/// @p e without its terms that hold a leaf labelled one of @p labels
ExprPtr without_terms_of(const ExprPtr& e,
                         std::initializer_list<std::wstring_view> labels);

/// the first factor Â or Ŝ of a term of @p e ; none if no term has one
const AbstractTensor* projector_of(const ExprPtr& e);

/// a leaf of @p e labelled @p label whose bra has the spaces of @p indices ,
/// in any order
const Tensor* leaf_over(const ExprPtr& e, std::wstring_view label,
                        const container::svector<Index>& indices);

/// the occupied and the virtual free indices of the first product of @p e ,
/// each ordered by spin, then label: SeQuant writes the ↑ column of a
/// mixed-spin amplitude first. Indices of the perturbation space z are left
/// out
std::pair<container::svector<Index>, container::svector<Index>> free_indices(
    const ExprPtr& e);

/// SeQuant's biorthogonal transform of the closed-shell moment @p r over the
/// external pairs (ket, bra) of the projector @p p , as
/// closed_shell_CC_spintrace_v2 applies it
ExprPtr biorthogonal(const ExprPtr& r, const AbstractTensor& p);

/// the differentiation variable by which @p L is differentiated to give the
/// residual @p e : λ if @p amplitude_equation , else t, written like its leaf
/// in L with the external indices of e, bra and ket as the projector of e holds
/// them; without one, the free occupied indices of e are the bra of λ and the
/// ket of t
ExprPtr residual_variable(const ExprPtr& L, const ExprPtr& e,
                          bool amplitude_equation);

/// Â{bra of x; ket of x} @p e if the differentiation variable @p x is
/// antisymmetric of rank above 1, else e: the Â that an open-shell same-spin
/// residual by x lacks
ExprPtr with_same_spin_antisymmetrizer(const ExprPtr& e, const ExprPtr& x);

// the identities

/// I1, definition: compare_tangents() of @p r = diff(f, x), at
/// samples_per_pair nonzero elements drawn with @p seed ; where r is not 0
/// and no draw finds a nonzero element, in retry_draws draws over three
/// occupied values, then at every element
Comparison definition(const ExprPtr& f, const ExprPtr& x, const ExprPtr& r,
                      std::uint64_t seed);

/// I3, Taylor about x = 0: f with every leaf of the block of x replaced by h
/// (x⁺ by h⁺) equals Σ (1/(n! m! |B|^(n+m))) ⟨diff(f, x…x x⁺…x⁺) at x = 0,
/// h…h h⁺…h⁺⟩ over n derivatives by x and m by x⁺ up to f's degree in each,
/// exactly; h is x relabelled ζ, |B| is @p order , 0: block_order(x). Where
/// x⁺ holds the elements of x, m is 0. The arrays are compared at
/// samples_per_pair elements drawn with @p seed
Comparison taylor(const ExprPtr& f, const ExprPtr& x, std::uint64_t seed,
                  std::size_t order = 0);

/// I4, mixed partials: diff(diff(f, {x}), {z}) and
/// @p scale diff(diff(f, {z}), {x}) are the same array, z being @p y renamed
/// apart from x; @p scale other than 1 is a wrong result
Comparison schwarz(const ExprPtr& f, const ExprPtr& x, const ExprPtr& y,
                   std::uint64_t seed, Constant::scalar_type scale = 1);

/// the first amplitude after @p x in @p amplitudes , cyclically, by which
/// @p r = diff(f, {x}) has a derivative not identically zero, written as
/// schwarz() writes it; the one right after x if there is none
const ExprPtr& schwarz_partner(const ExprPtr& r, const ExprPtr& x,
                               const Expressions& amplitudes);

/// one comparison of I2: an equation SeQuant generates against the derivative
/// that gives it
struct ReferenceEquation {
  std::wstring name = {};
  /// the generated equation, as compared
  ExprPtr generated = {};
  /// the derivative, as compared
  ExprPtr expected = {};
  container::set<Index> free = {};
};

/// I2, SeQuant's reference equations of @p variant_equations : t()[k] against
/// diff(ℒ, λ_k), λ()[k] against diff(ℒ, t_k) (closed-shell: after SeQuant's
/// biorthogonal transform), and tʼ[k], λʼ[k] without their h¹ and ω terms
/// against the ε-derivative of t[k], λ[k] at t + ε t¹ (λ + ε λ¹), at ε = 0
container::svector<ReferenceEquation> reference_equations(
    const VariantEquations& variant_equations);

}  // namespace sequant::deriv::test

#endif  // SEQUANT_TESTS_UNIT_DERIV_IDENTITIES_HPP
