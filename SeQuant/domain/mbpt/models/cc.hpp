#ifndef SEQUANT_DOMAIN_MBPT_MODELS_CC_HPP
#define SEQUANT_DOMAIN_MBPT_MODELS_CC_HPP

#include <SeQuant/core/op.hpp>
#include <SeQuant/core/utility/aggregate.hpp>
#include <SeQuant/domain/mbpt/op.hpp>
#include <SeQuant/domain/mbpt/utils.hpp>
#include <SeQuant/domain/mbpt/vac_av.hpp>

#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <utility>
#include <vector>

namespace sequant {
class ExprPtr;
}

namespace sequant::mbpt {

/// CC is a derivation engine for the coupled-cluster method
class CC {
 public:
  enum class Ansatz : std::uint8_t {
    /// traditional ansatz
    T,
    /// traditional orbital-optimized (singles-free) ansatz
    oT,
    /// unitary ansatz
    U,
    /// unitary orbital-optimized (singles-free) ansatz
    oU
  };

  enum class HbarExpansion : std::uint8_t {
    /// standard Baker-Campbell-Hausdorff commutator expansion
    BCH,
    /// Bernoulli expansion, 10.1063/1.5030344 (U ansatz only)
    Bernoulli
  };

  /// Configuration options for CC class
  struct Options {
    SEQUANT_DESIGNATED_INIT_ONLY;
    /// type of CC ansatz. see CC::Ansatz
    Ansatz ansatz = Ansatz::T;
    /// if true, singles amplitudes are excluded from \f$ \hat{T} \f$ and \f$
    /// \hat{\Lambda} \f$; if not specified, defaults to true for
    /// orbital-optimized ansätze (oT, oU) and false otherwise. Must be true
    /// for orbital-optimized ansätze.
    std::optional<bool> skip_singles = std::nullopt;
    /// if true, uses Operator level screening before applying WickTheorem.
    /// This propagates to all ref_av() calls
    bool screen = true;
    /// if true, uses topological optimizations in WickTheorem
    bool use_topology = true;
    /// maximum order of nested commutators in H̄; must be specified for a
    /// unitary ansatz or when the reference differs from the Wick vacuum,
    /// since the expansion does not terminate in either case. Otherwise
    /// defaults to 4, which is exact for a two-body Hamiltonian.
    std::optional<size_t> hbar_comm_rank = std::nullopt;
    /// maximum order of the additional singles-only similarity transform
    /// applied to H̄ using \f$ \sigma_1 = T_1 - T_1^\dagger \f$.
    /// Zero disables the transform; a positive rank requires a unitary BCH
    /// ansatz with singles amplitudes enabled
    size_t hbar_singles_comm_rank = 0;
    /// maximum order of nested commutators in the similarity transformed
    /// perturbation operator; must be specified if unitary ansatz is used in
    /// perturbed amplitude derivation
    std::optional<size_t> pertbar_comm_rank = std::nullopt;
    /// choice of H̄ expansion; Bernoulli requires the U ansatz, not merely a
    /// unitary one, and ignores `screen` and `use_topology`, see `hbar()`
    HbarExpansion hbar_expansion = HbarExpansion::BCH;
  };

  /// @brief constructs CC engine with default options (traditional ansatz,
  /// screening enabled, topological optimization enabled)
  /// @param n coupled cluster excitation rank
  explicit CC(size_t n);

  /// @brief constructs CC engine with custom options
  /// @param n coupled cluster excitation rank
  /// @param opts configuration options @see CC::Options
  /// @throw Exception if `hbar_comm_rank` is not set for a unitary ansatz or
  /// when the reference differs from the Wick vacuum (the context at
  /// construction decides), if an orbital-optimized ansatz includes singles,
  /// if the Bernoulli expansion
  /// is requested with an ansatz other than `Ansatz::U`, or if a positive
  /// `hbar_singles_comm_rank` is used with a non-unitary ansatz, Bernoulli,
  /// or excluded singles
  explicit CC(size_t n, const Options& opts);

  /// @return the type of ansatz
  [[nodiscard]] Ansatz ansatz() const;

  /// @return true if the ansatz is unitary
  [[nodiscard]] bool unitary() const;

  /// @return the maximum of nested commutators in H̄; returns std::nullopt if
  /// not set
  [[nodiscard]] std::optional<size_t> hbar_comm_rank() const;

  /// @return the choice of H̄ expansion
  [[nodiscard]] HbarExpansion hbar_expansion() const;

  /// @brief returns a validated copy with @p mutate applied to its options
  /// @param mutate callable taking `Options&`
  /// @return the mutated copy
  template <typename F>
  [[nodiscard]] CC with(F&& mutate) const {
    auto o = opts_;
    std::forward<F>(mutate)(o);
    return CC(N, o);
  }

  /// @return true if singles amplitudes are excluded from \f$ \hat{T} \f$ and
  /// \f$ \hat{\Lambda} \f$
  [[nodiscard]] bool skip_singles() const;

  /// @return whether screening is on or not
  [[nodiscard]] bool screen() const;

  /// @return whether topological optimization is used in WickTheorem
  [[nodiscard]] bool use_topology() const;

  /// @brief computes similarity transformed Hamiltonian, \f$ \bar{H} =
  /// e^{-\hat{\sigma}} \hat{H} e^{\hat{\sigma}} \f$. The form of \f$ \sigma \f$
  /// depends on the Ansatz choice.
  /// @param truncation_rank maximum order of nested commutators to include in
  /// the expansion; if not specified, will use the value of member
  /// `hbar_comm_rank`. If that is also not specified, will use 4 as the default
  /// value. If provided, will override all defaults. The optional singles-only
  /// transform is applied afterward regardless of this rank.
  /// @note When the reference differs from the Wick vacuum the amplitude
  /// operators do not commute with each other, so the expansion does not
  /// terminate and grows exponentially with the rank (CCSD amplitudes at rank
  /// 4 exceed several GB); the constructor therefore requires
  /// `hbar_comm_rank` there, as for a unitary ansatz.
  /// @note The returned expression depends on the ansatz and expansion:
  ///   - When the reference is the Wick vacuum, a non-unitary ansatz represents
  ///     each commutator as a connected product,
  ///     \f$ (\hat{A}\hat{B})_c \f$. It is equivalent to \f$
  ///     [\hat{A},\hat{B}] \f$ only when operator connectivity is supplied
  ///     downstream. With a differing reference it uses explicit commutators.
  ///   - A unitary BCH ansatz uses explicit commutators and empty connectivity.
  ///   - `HbarExpansion::Bernoulli` returns a tensor-level expression for use
  ///     with `op::tensor` projectors and `op::tensor::ref_av`. It never
  ///     reaches `CC::ref_av`, so `screen` and `use_topology` have no effect.
  /// @pre for `HbarExpansion::Bernoulli`, the reference is the Wick vacuum
  /// @warning A connected-product H̄ is not self-contained: evaluated with
  ///   empty connectivity, e.g. `op::ref_av(P(nₚ(2)) * cc.hbar())`, it retains
  ///   disconnected terms. An explicit-commutator H̄ (unitary ansatz, or a
  ///   reference that differs from the Wick vacuum) is self-contained, and
  ///   imposing connectivity on it drops terms that must survive. Pass
  ///   `hbar_connections()` as `EVOptions::connect`; it is correct for every
  ///   ansatz and reference. See the "Using H̄ outside the CC class" section
  ///   of the user guide.
  /// @note ref_av requires empty connect and do_not_connect when the reference
  ///   differs from the Wick vacuum and the vacuum is not MultiProduct.
  [[nodiscard]] ExprPtr hbar(
      std::optional<size_t> truncation_rank = std::nullopt) const;

  /// @return the connectivity that, passed as `EVOptions::connect` to
  /// `ref_av`/`vac_av`, makes `hbar()` equal to the commutator expansion:
  /// `default_op_connections()` when H̄ is built from connected products
  /// (non-unitary ansatz, reference equal to the Wick vacuum), empty otherwise.
  /// The class uses it, or a superset, for its own equations.
  [[nodiscard]] OpConnections<std::wstring> hbar_connections() const;

  /// @brief derives the CC energy expression \f$ \langle 0|\bar{H}|0 \rangle
  /// \f$ at the requested commutator truncation, WITHOUT deriving the
  /// projected amplitude equations (avoids deriving the full `t()` manifold
  /// just to read `t().at(0)`).
  /// @param comm_rank optional H̄ commutator-truncation override, forwarded to
  ///   @ref hbar (defaults to the engine's `hbar_comm_rank`, else 4).
  /// @return the energy expression \f$ \langle 0|\bar{H}|0 \rangle \f$
  [[nodiscard]] ExprPtr energy(
      std::optional<size_t> comm_rank = std::nullopt) const;

  /// @brief derives t amplitude equations, \f$ \langle P|\bar{H}|0 \rangle = 0
  /// \f$
  /// @param pmax highest particle rank of the projector manifold `\f \langle P
  /// | \f`; the default value is to use
  ///   the cluster operator rank of this engine
  /// @param pmin lowest particle rank of the projector manifold `\f \langle P |
  /// \f`; the default value is 0
  /// @return vector of t amplitude equations, with element `k` containing
  /// equation
  ///   \f$ \langle k |\bar{H}|0 \rangle = 0 \f$ for `k` in the [\p pmin,\p
  ///   pmax] range, and null value otherwise
  [[nodiscard]] std::vector<ExprPtr> t(
      size_t pmax = std::numeric_limits<size_t>::max(), size_t pmin = 0) const;

  /// @brief derives λ amplitude equations,
  /// \f$ \langle 0| (1 + \hat{\Lambda}) \frac{d \bar{H}}{d \hat{T}_P} |0
  /// \rangle = 0 \f$
  /// @return vector of λ amplitude equations, with element `k` containing
  /// equation
  ///   \f$ \langle 0| (1 + \hat{\Lambda}) \frac{d \bar{H}}{d \hat{T}_k} |0
  ///   \rangle = 0 \f$ for `k` in
  /// the [1,N] range; element 0 contains the λ pseudoenergy, computed as the
  /// CC energy with \f$ \hat{T} \f$ replaced by \f$ \hat{\Lambda}^{\dagger} \f$
  /// @pre the reference is the Wick vacuum (enforced in every build)
  [[nodiscard]] std::vector<ExprPtr> λ() const;

  // clang-format off
  /// @brief derives perturbed t amplitude equations
  /// @param rank rank of perturbation operator. r = 1 means one-body perturbation operator
  /// @param order order of perturbation
  /// @param nbatch optional batching index rank for perturbation operators
  /// @pre `rank==1 && order==1`, only first order perturbation and one-body perturbation operator is supported now
  /// @throw Exception if `hbar_singles_comm_rank` is positive
  /// @pre the reference is the Wick vacuum (enforced in every build)
  /// @return std::vector of perturbed t amplitude equations
  // clang-format on
  [[nodiscard]] std::vector<ExprPtr> tʼ(
      size_t rank = 1, size_t order = 1,
      std::optional<size_t> nbatch = std::nullopt) const;

  // clang-format off
  /// @brief derives perturbed λ amplitude equations
  /// @param rank rank of perturbation operator. r = 1 means one-body perturbation operator
  /// @param order order of perturbation
  /// @param nbatch optional batching index rank for perturbation operators
  /// @pre `rank==1 && order==1`, only first order perturbation and one-body perturbation operator is supported now
  /// @pre the reference is the Wick vacuum (enforced in every build)
  /// @return std::vector of perturbed λ amplitude equations
  // clang-format on
  [[nodiscard]] std::vector<ExprPtr> λʼ(
      size_t rank = 1, size_t order = 1,
      std::optional<size_t> nbatch = std::nullopt) const;

  /// @return the coupled-cluster quasienergy Lagrangian at one time,
  /// simplified [Helgaker et al., Chem. Rev. 112, 543 (2012), eq 494]:
  /// ⟨0|(1+Λ) e^(−T) (H + Σ_z ε_z h¹_z − i∂/∂t) e^T|0⟩ = ℋ − ⟨λ, iṫ⟩
  /// @details The terms. z numbers the perturbations, ε_z is the element z of
  /// @p strength , and h¹_z is `Hʼ(1, {.order = 1, .batch_ordinals = {k}})`,
  /// k the ordinal of the index of @p strength , so that the two share that
  /// index. ℋ is the same expectation value without −i∂/∂t, and ⟨λ, iṫ⟩ sums
  /// over unique excitations. iṫ (U+0069 U+1E6B) is a tensor with the slots
  /// of t that stands for i times the time derivative of t; it has no entry
  /// in the operator registry. The result is a polynomial in f, g, h¹, ε, t,
  /// λ and iṫ.
  ///
  /// What is left to the caller. The result holds no reference value
  /// ⟨0|V|0⟩ of the perturbation V = Σ_z ε_z h¹_z, as the ground-state
  /// Lagrangian holds no reference energy. The theory defines the Lagrangian
  /// as the real part of this expression; taking it is left to the evaluator.
  ///
  /// Truncation. The options `hbar_comm_rank` and `pertbar_comm_rank`
  /// truncate the two similarity transformations inside ℋ, of H and of h¹_z;
  /// with the defaults nothing is truncated. The equations derived from a
  /// truncated Lagrangian are its derivatives, which are not those of tʼ()
  /// and λʼ() under a user-set `hbar_comm_rank`: those build their
  /// transformations differently.
  /// @param strength ε{;;z_k}: a tensor with one auxiliary index and no other
  /// slot, labelled neither with an adjoint label nor like another tensor of
  /// the result; the index is in the batching index space `z` (see
  /// mbpt::add_batching_spaces()), has no protoindices and an ordinal below
  /// Index::min_tmp_index()
  /// @throw Exception unless the ansatz is `Ansatz::T` and the reference is
  /// the Wick vacuum, and for any other @p strength
  [[nodiscard]] ExprPtr quasienergy_lagrangian(const ExprPtr& strength) const;

  // clang-format off
  /// @brief derives right-side sigma equations for EOM-CC
  /// @param np number of particle creators in R operator
  /// @param nh number of hole creators in R operator
  /// @param block_ranks optional per-block H̄ truncation ranks:
  ///   - A `K`×`K` matrix is read row by row in ascending manifold rank. For
  ///     singles+doubles it is
  ///     | H_SS  H_SD |    e.g.  | 2  1 |
  ///     | H_DS  H_DD |          | 1  0 |
  ///     Thus `{2,1,1,0}` uses [[H,σ],σ] for H_SS, [H,σ] for H_SD and
  ///     H_DS, and zeroth-order H̄ for H_DD. With a positive
  ///     `hbar_singles_comm_rank`, even a rank-0 block includes the additional
  ///     singles-only transform.
  ///   - The same ordering serves EE, IP, and EA: read S as 1h/1p and D as
  ///     2h1p/1h2p (10.1021/acs.jctc.5c01991, Fig. 1).
  ///   - Under `Bernoulli`, each rank is a Bernoulli order H̄^k whose
  ///     commutators are in V alone. These are the Bernoulli qUCCSD ranks
  ///     UCCSD[2|2,1,0] of 10.1063/5.0062090, Eqs. (29), (41), (44), (48). Its
  ///     BCH scheme needs F one rank above V, which one rank per block cannot
  ///     express.
  ///   - Empty uses the configured H̄ rank for every block.
  /// @note UCC always uses Hamiltonian-matrix assembly. Traditional CC uses
  ///   its connected H̄R product and does not support block ranks.
  /// @pre the reference is the Wick vacuum (enforced in every build)
  /// @throw Exception if non-empty `block_ranks` is used with a traditional
  ///   ansatz, or if `block_ranks` is not `K`×`K`
  /// @return projected sigma equations in a vector of size `min(np, nh) + 1`,
  ///   indexed by the smaller particle/hole count of each projection manifold:
  ///   - Element 0 is null iff `np == nh`.
  ///   - With UCC Hamiltonian-matrix assembly, each diagonal subtracts the
  ///     scalar carried by the same temporary \f$ \bar{H}^{(k)} \f$ used for
  ///     that block, leaving the per-block normal-ordered components of
  ///     Eq. (10), not distinct physical energy zeros.
  // clang-format on
  [[nodiscard]] std::vector<ExprPtr> eom_r(
      nₚ np, nₕ nh, const std::vector<std::size_t>& block_ranks = {}) const;

  /// @brief derives left-side sigma equations for EOM-CC
  /// @param np number of particle annihilators in L operator
  /// @param nh number of hole annihilators in L operator
  /// @pre the reference is the Wick vacuum (enforced in every build)
  /// @return vector of left side sigma equations, element 0 is always null
  [[nodiscard]] std::vector<ExprPtr> eom_l(nₚ np, nₕ nh) const;

  /// @brief derives the reduced density matrix (RDM) of particle rank @p rank
  /// as the reference expectation value of a similarity-transformed
  /// replacement operator, whose free-index ordinals are fixed by op::ã.
  /// Traditional ansatz:
  /// \f$ \gamma^{p_1 \dots p_r}_{p_{r+1} \dots p_{2r}} = \langle 0| (1 +
  /// \hat{\Lambda}) e^{-\hat{T}} \{ \tilde{a}^{p_1 \dots p_r}_{p_{r+1} \dots
  /// p_{2r}} \} e^{\hat{T}} |0 \rangle \f$; unitary ansatz drops \f$
  /// \hat{\Lambda} \f$ and uses \f$ e^{-\hat{\sigma}} \dots e^{\hat{\sigma}}
  /// \f$ with \f$ \hat{\sigma} = \hat{T} - \hat{T}^\dagger \f$.
  /// @note Only the correlation contribution is returned: op::ã is
  ///   normal-ordered, so the reference contractions are absent.
  /// @note For @p rank >= 2 the result is not manifestly antisymmetric: the
  ///   replacement operator carries no antisymmetrizer.
  /// @note For the traditional ansatz this is the *linked* density; the
  ///   unitary ansatz uses no connectivity.
  /// @param rank particle rank of the RDM (1 = one-particle \f$ \gamma \f$,
  ///   2 = two-particle \f$ \Gamma \f$, ...)
  /// @param comm_rank maximum order of nested commutators in the
  ///   similarity transform of the replacement operator;
  ///   if not specified, defaults to `min(2*rank, rank + N)` for the
  ///   traditional ansatz (where the expansion terminates exactly) and to
  ///   `hbar_comm_rank` for the unitary ansatz (where it does not). Pass an
  ///   explicit value to truncate earlier.
  /// @throw Exception if `hbar_singles_comm_rank` is positive
  /// @pre the reference is the Wick vacuum (enforced in every build)
  /// @return the RDM expression (Fermi-vacuum normal-ordered / correlation
  /// part)
  [[nodiscard]] ExprPtr rdm(
      size_t rank = 1, std::optional<size_t> comm_rank = std::nullopt) const;

 private:
  size_t N;
  Options opts_;

  /// @brief assembles the right-hand UCC EOM equations
  /// @param block_ranks see `eom_r`; empty uses the configured H̄ rank
  /// @pre a unitary ansatz and the Symmetric normalization convention
  /// @note under the Bernoulli expansion each block's H̄ has its N part removed.
  ///   Where a block's rank equals `hbar_comm_rank` the removed terms vanish at
  ///   converged amplitudes, so its equations change but its values do not;
  ///   below that rank the values change too. `BCH` keeps them.
  [[nodiscard]] std::vector<ExprPtr> eom_r_ucc(
      nₚ np, nₕ nh, const std::vector<std::size_t>& block_ranks) const;

  /// @return the `LSTOptions` this engine uses for every `mbpt::lst()` call
  /// @note Non-unitary paths use connected products only when the reference is
  /// the Wick vacuum; see hbar_connections().
  [[nodiscard]] LSTOptions lst_options() const;

  /// @return the perturbation `Hʼ(rank, params)` similarity-transformed by the
  /// cluster operator (see `mbpt::lst()`), truncated at `pertbar_comm_rank`
  /// nested commutators (default: 2 for a one-body perturbation, else 4)
  [[nodiscard]] ExprPtr pertbar(size_t rank, const OpParams& params) const;

  /// @brief computes reference expectation value of an expression. Dispatches
  /// to `mbpt::op::ref_av()`
  /// @param[in] expr input expression
  /// @param[in] connect list of operator label pairs to connect; must be empty
  /// when the reference differs from the Wick vacuum and the vacuum is not
  /// MultiProduct
  /// @note Uses use_topology() and screen() from the CC instance to set other
  /// EVOptions
  auto ref_av(const ExprPtr& expr,
              const OpConnections<std::wstring>& connect) const {
    return op::ref_av(expr, {.connect = connect,
                             .screen = this->screen(),
                             .use_topology = this->use_topology()});
  }
};  // class CC

}  // namespace sequant::mbpt

#endif  // SEQUANT_DOMAIN_MBPT_MODELS_CC_HPP
