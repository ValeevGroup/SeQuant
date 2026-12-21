#include <SeQuant/domain/mbpt/bernoulli.hpp>

#include <SeQuant/core/context.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/index_basis_registry.hpp>
#include <SeQuant/core/index_projection.hpp>
#include <SeQuant/core/math.hpp>
#include <SeQuant/core/op.hpp>
#include <SeQuant/core/rational.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/expr.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/wick.hpp>
#include <SeQuant/domain/mbpt/context.hpp>
#include <SeQuant/domain/mbpt/op.hpp>

#include <range/v3/algorithm/all_of.hpp>
#include <range/v3/algorithm/any_of.hpp>
#include <range/v3/algorithm/none_of.hpp>
#include <range/v3/range/primitives.hpp>

#include <algorithm>
#include <string>
#include <string_view>
#include <utility>

// Bernoulli expansion of the unitary-CC similarity-transformed Hamiltonian
// H̄ = e^{−σ} H e^{σ}, σ = T − T† (anti-Hermitian). For UCC the plain BCH
// series does not terminate, because σ mixes excitation and de-excitation.
// This file implements the expansion of 10.1063/1.5030344 for finite
// truncation. H splits as F (Fock) + V (fluctuation potential);
// every operator O splits into O_N (its pure excitation/de-excitation part) and
// O_R = O − O_N.
//
// Equation numbers below are all from 10.1063/1.5030344, Sec. II B.
//
// The F-cancellation: at an HF reference F has no occupied-virtual block
// (Brillouin, Eq. (32)), so H̄² and higher contain no F (stated just below
// Eq. (50)). H̄⁰ and H̄¹ do. They use the general one-body operator, so terms
// like f{a_1;i_1} stay in the derived equations; they are zero only once HF
// Fock elements are substituted for them.

namespace {

/// Returns the residual fermionic NormalOperator in @p term, if any.
/// @throws Exception if @p term contains more than one.
const sequant::NormalOperator<sequant::Statistics::FermiDirac>* find_nop(
    const sequant::ExprPtr& term) {
  using namespace sequant;
  if (term.is<NormalOperator<Statistics::FermiDirac>>())
    return &term.as<NormalOperator<Statistics::FermiDirac>>();

  if (term.is<Product>()) {
    const NormalOperator<Statistics::FermiDirac>* found = nullptr;
    for (const auto& f : term.as<Product>().factors())
      if (f.is<NormalOperator<Statistics::FermiDirac>>()) {
        if (found)
          throw Exception("find_nop: term contains multiple NormalOperators");
        found = &f.as<NormalOperator<Statistics::FermiDirac>>();
      }

    return found;
  }
  return nullptr;
}

/// Classifies one block-resolved term as @f$N@f$ or @f$R@f$, per the
/// @f$O_N/O_R@f$ split above Eq. (43) of 10.1063/1.5030344. A term is @f$N@f$
/// iff its single residual
/// NormalOperator is a pure excitation (all creators pure-unoccupied AND all
/// annihilators pure-occupied) or a pure de-excitation (the reverse), with
/// rank in @f$[\mathtt{min\_rank},\mathtt{cutoff}]@f$, rank being the larger
/// of its creator and annihilator counts. A term with no residual
/// NormalOperator is rank-preserving, hence @f$R@f$.
///
/// Rank outside the range falls to @f$R@f$ rather than being dropped: dropping
/// is justified only by @f$\bar{V}_N=0@f$ (Eq. (43)), which holds exactly over
/// the ranks @f$\sigma@f$ carries. Above @p cutoff @f$\sigma@f$ is truncated;
/// below @p min_rank, as with skipped singles, there is no amplitude to solve
/// for.
bool is_N_term(const sequant::ExprPtr& term, std::size_t cutoff,
               std::size_t min_rank) {
  using namespace sequant;
  auto ibr = get_default_context().index_basis_registry();

  const auto* nop = find_nop(term);
  if (!nop) return false;

  const auto ncre = ranges::distance(nop->creators());
  const auto nann = ranges::distance(nop->annihilators());
  const auto rank = static_cast<std::size_t>(std::max(ncre, nann));
  if (rank > cutoff || rank < min_rank) return false;

  auto all_unocc = [&](auto&& ops) {
    return ranges::all_of(ops, [&](const auto& o) {
      return ibr->is_pure_unoccupied(o.index().space());
    });
  };
  auto all_occ = [&](auto&& ops) {
    return ranges::all_of(ops, [&](const auto& o) {
      return ibr->is_pure_occupied(o.index().space());
    });
  };

  const bool pure_exc =
      all_unocc(nop->creators()) && all_occ(nop->annihilators());
  const bool pure_deexc =
      all_occ(nop->creators()) && all_unocc(nop->annihilators());

  return pure_exc || pure_deexc;
}

}  // namespace

namespace sequant::mbpt::bernoulli {

namespace {

/// Returns @f$b_0,\ldots,b_{\mathrm{max\_order}}@f$ in
/// @f$x/(\exp(x)-1)=\sum_n b_n x^n@f$.
///
/// These are the Bernoulli numbers with the factorial absorbed,
/// @f$b_n=B_n/n!@f$. The recurrence is the coefficient identity obtained by
/// multiplying this series by @f$(\exp(x)-1)/x@f$.
container::svector<rational> series_coefficients(std::size_t max_order) {
  container::svector<rational> inverse_factorial(max_order + 2, 1);
  for (std::size_t n = 0; n < inverse_factorial.size(); ++n)
    inverse_factorial[n] = rational{1, factorial(n)};

  container::svector<rational> bernoulli(max_order + 1, 0);
  bernoulli[0] = 1;
  for (std::size_t n = 1; n <= max_order; ++n) {
    for (std::size_t k = 0; k < n; ++k)
      bernoulli[n] -= bernoulli[k] * inverse_factorial[n - k + 1];
  }
  return bernoulli;
}

/// Replaces @f$c\,As-c\,Rs@f$ with @f$c\,Ns@f$ for paths sharing the suffix
/// @f$s@f$, using @f$A-R=N@f$.
void apply_normal_partition_identity(detail::PartitionPathCoefficients& terms) {
  container::svector<std::pair<std::string, rational>> replacements;

  for (const auto& [path, coefficient] : terms) {
    if (path.front() != 'A' || coefficient == 0) continue;
    auto remainder_path = path;
    remainder_path.front() = 'R';
    const auto remainder = terms.find(remainder_path);
    if (remainder != terms.end() && remainder->second == -coefficient)
      replacements.emplace_back(path, coefficient);
  }

  for (const auto& [path, coefficient] : replacements) {
    auto remainder_path = path;
    remainder_path.front() = 'R';
    auto normal_path = path;
    normal_path.front() = 'N';
    terms.erase(path);
    terms.erase(remainder_path);
    terms[normal_path] += coefficient;
  }
}

}  // namespace

namespace detail {

container::svector<PartitionPathCoefficients> nested_commutator_coefficients(
    std::size_t max_order) {
  const auto bernoulli = series_coefficients(max_order);
  container::svector<PartitionPathCoefficients> coefficients(max_order + 1);
  coefficients[0].emplace("A", 1);

  for (std::size_t order = 1; order <= max_order; ++order) {
    auto& terms = coefficients[order];
    const auto source_coefficient =
        order % 2 == 0 ? bernoulli[order] : -bernoulli[order];
    terms[std::string(order + 1, 'A')] += source_coefficient;

    for (std::size_t nested_rank = 1; nested_rank <= order; ++nested_rank) {
      const auto coefficient = -bernoulli[nested_rank];
      if (coefficient == 0) continue;
      for (const auto& [path, path_coefficient] :
           coefficients[order - nested_rank]) {
        auto extended = path;
        extended.back() = 'R';
        extended.append(nested_rank, 'A');
        terms[extended] += coefficient * path_coefficient;
      }
    }

    apply_normal_partition_identity(terms);
    for (auto term = terms.begin(); term != terms.end();)
      if (term->second == 0)
        term = terms.erase(term);
      else
        ++term;
  }
  return coefficients;
}

ExprPtr wick_reduce(const ExprPtr& expr_in) {
  auto expr = expr_in->clone();
  simplify(expr);
  FWickTheorem wick{expr};
  // use_topology (on by default) is exact for partial contractions too: it only
  // permutes ops whose stand-alone swap is a symmetry of the input
  wick.full_contractions(false);
  auto result = wick.compute(/*count_only=*/false,
                             /*skip_input_canonicalization=*/true);
  simplify(result);
  return result;
}

ExprPtr wick_commutator(const ExprPtr& A, const ExprPtr& B) {
  // A and B are built independently, so shared labels (both a block-resolved
  // part and sigma carry a/i) would fuse two independent summations in A*B.
  // Reindex B to fresh temporaries; canonicalization restores tidy labels.
  container::map<Index, Index> repl;
  for (const auto& idx : get_used_indices(B))
    repl.emplace(idx, Index::make_tmp_index(idx.basis()));
  const auto Bd = repl.empty() ? B : transform_expr(B, repl);
  return wick_reduce(A * Bd - Bd * A);
}

namespace {

/// Core of expand_to_blocks for input already in wick_reduce'd form; reducing
/// again would be an identity. @p expr is not mutated.
ExprPtr expand_to_blocks_reduced(const ExprPtr& expr) {
  auto ibr = get_default_context().index_basis_registry();
  const auto& bases = ibr->base_spaces();

  auto is_base_space = [&](const IndexSpace& sp) {
    return ranges::any_of(bases, [&](const auto& b) { return b == sp; });
  };

  // Split each general index over the hole and particle base spaces only; see
  // the @warning on hbar for the others. 2-way per index instead of 4-way,
  // which compounds across the nested commutators.
  const auto& hole_t = ibr->hole_space();
  const auto& particle_t = ibr->particle_space();
  auto physical = [&](const IndexSpace& b) {
    return hole_t.includes(b.type()) || particle_t.includes(b.type());
  };

  auto expand_term = [&](const ExprPtr& term) -> ExprPtr {
    // collect the residual NormalOperator's distinct general (non-base) indices
    const auto* nop = find_nop(term);
    if (!nop)
      return term->clone();  // pure scalar/contraction: nothing to split
    container::svector<Index> gens;
    for (const auto& op : nop->creann()) {
      if (!is_base_space(op.index().space()) &&
          ranges::none_of(gens, [&](const auto& g) { return g == op.index(); }))
        gens.push_back(op.index());
    }
    if (gens.empty()) return term->clone();
    // candidate base spaces per general index: a hole/particle base b qualifies
    // when g's type bits include b's and their quantum numbers match.
    container::svector<container::svector<IndexSpace>> choices;
    for (const auto& g : gens) {
      container::svector<IndexSpace> c;
      for (const auto& b : bases)
        if (physical(b) && b.qns() == g.space().qns() &&
            g.space().type().includes(b.type()))
          c.push_back(b);
      SEQUANT_ASSERT(!c.empty(),
                     "bernoulli: general index spans no hole/particle base "
                     "space with matching quantum numbers");
      choices.push_back(std::move(c));
    }
    // cartesian product of assignments => sum of transformed terms. Sum::append
    // is linear; operator+ would deep-copy the accumulated Sum on every call.
    auto sum = std::make_shared<Sum>();
    container::svector<std::size_t> idx(gens.size(), 0);
    for (;;) {
      container::map<Index, Index> repl;
      for (std::size_t k = 0; k < gens.size(); ++k) {
        // fresh ordinal: reusing gens[k]'s would collide with a definite index
        // of the same base space already in the term, e.g. from an amplitude
        const Index block_idx = sequant::detail::tmp_projected_on(
            *ibr, choices[k][idx[k]], gens[k]);
        // the sum over the blocks resolves the identity only in an
        // orthonormal basis that has a part in each
        if (gens[k].basis().metric() != IndexBasisMetric::Unit ||
            block_idx.basis().metric() != IndexBasisMetric::Unit ||
            ibr->is_projection_on_own_basis(gens[k].basis(), block_idx.basis()))
          throw Exception(
              "bernoulli: index " + toUtf8(gens[k].full_label()) +
              " cannot be split over the hole and particle spaces: its basis "
              "is not orthonormal or has no registered part in the space " +
              toUtf8(choices[k][idx[k]].base_key()));
        repl.emplace(gens[k], block_idx);
      }
      sum->append(transform_expr(term, repl));
      // increment mixed-radix counter over the assignments
      std::size_t k = 0;
      for (; k < gens.size(); ++k) {
        if (++idx[k] < choices[k].size()) break;
        idx[k] = 0;
      }
      if (k == gens.size()) break;
    }
    return ExprPtr{sum};
  };

  ExprPtr out;
  if (expr.is<Sum>()) {
    out = transform_sum_expr(expr.as<Sum>().summands(), expand_term);
  } else {
    out = expand_term(expr);
  }
  simplify(out);
  return out;
}

/// Keeps only the N terms of block-resolved @p bx (shared tail of N_part and
/// N_part_reduced).
ExprPtr keep_N_terms(const ExprPtr& bx, std::size_t cutoff,
                     std::size_t min_rank) {
  if (bx.is<Sum>()) {
    auto out = std::make_shared<Sum>();
    for (const auto& t : bx.as<Sum>())
      if (is_N_term(t, cutoff, min_rank)) out->append(t);
    return out->empty() ? ex<Constant>(0) : simplify(ExprPtr{out});
  }
  return is_N_term(bx, cutoff, min_rank) ? bx : ex<Constant>(0);
}

/// N_part for input already in wick_reduce'd form.
ExprPtr N_part_reduced(const ExprPtr& reduced, std::size_t cutoff,
                       std::size_t min_rank) {
  return keep_N_terms(expand_to_blocks_reduced(reduced), cutoff, min_rank);
}

/// R_part for input already in wick_reduce'd form.
ExprPtr R_part_reduced(const ExprPtr& reduced, std::size_t cutoff,
                       std::size_t min_rank) {
  return simplify(reduced - N_part_reduced(reduced, cutoff, min_rank));
}

}  // namespace

ExprPtr expand_to_blocks(const ExprPtr& expr_in) {
  return expand_to_blocks_reduced(wick_reduce(expr_in));
}

ExprPtr N_part(const ExprPtr& expr, std::size_t cutoff, std::size_t min_rank) {
  return keep_N_terms(expand_to_blocks(expr), cutoff, min_rank);
}

// For the supported single-reference projections, expand_to_blocks preserves
// the projected expression. Subtracting its block-resolved N part from the
// compact expression therefore gives the same projected remainder with fewer
// terms.
ExprPtr R_part(const ExprPtr& expr, std::size_t cutoff, std::size_t min_rank) {
  auto reduced = wick_reduce(expr);
  return R_part_reduced(reduced, cutoff, min_rank);
}

}  // namespace detail

ExprPtr hbar(std::size_t N, std::size_t rank, bool skip1) {
  if (get_default_mbpt_context().csv() == CSV::Yes)
    throw Exception("bernoulli::hbar: CSV is not supported");
  mbpt::detail::enforce_reference_is_vacuum();

  using namespace detail;
  // σ carries ranks [min_rank, cutoff]; V̄_N = 0 holds over exactly that range
  const auto cutoff = N;
  const std::size_t min_rank = skip1 ? 2 : 1;
  const auto F = op::tensor::F();
  const auto V = op::tensor::h(2);
  const auto T = op::tensor::T(N, skip1);
  const auto sigma = simplify(T - adjoint(T));

  // Applies one partition tag; 'A' is no filter. `reduced` skips the
  // wick_reduce inside N_part/R_part, which commutator output has had already.
  auto part = [&](char tag, const ExprPtr& e, bool reduced) -> ExprPtr {
    SEQUANT_ASSERT(tag == 'A' || tag == 'N' || tag == 'R',
                   "bernoulli::hbar: partition tag must be one of A, N, R");
    if (tag == 'A') return e;
    if (tag == 'N')
      return reduced ? N_part_reduced(e, cutoff, min_rank)
                     : N_part(e, cutoff, min_rank);
    return reduced ? R_part_reduced(e, cutoff, min_rank)
                   : R_part(e, cutoff, min_rank);
  };

  // Every term of H̄^k is a nested commutator [[..[V_{p0},σ]_{f0}..],σ]_{f_k},
  // one partition tag per level. nest memoizes each prefix (key = p0 + tags so
  // far); prefixes repeat within a rank and across ranks.
  container::map<std::string, ExprPtr> memo;
  auto nest = [&](std::string_view path) -> ExprPtr {
    // grow `key` in place rather than deriving it from the memo iterator:
    // container::map is a flat_map, whose insertions invalidate iterators
    std::string key{path.front()};
    auto it = memo.find(key);
    if (it == memo.end())
      it = memo.emplace(key, part(path.front(), V, /*reduced=*/false)).first;
    ExprPtr cur = it->second;
    for (const char tag : path.substr(1)) {
      key += tag;
      it = memo.find(key);
      if (it == memo.end()) {
        auto cx = wick_commutator(cur, sigma);
        it = memo.emplace(key, part(tag, cx, /*reduced=*/true)).first;
      }
      cur = it->second;
    }
    return cur;
  };

  HashingAccumulator acc;
  auto add = [&acc](rational num, const ExprPtr& e) {
    if (e.is<Sum>()) {
      for (const auto& term : e.as<Sum>()) {
        auto scaled = ex<Product>(ExprPtrList{term});
        scaled.as<Product>().scale(num);
        acc.append(std::move(scaled), /*flatten=*/false);
      }
    } else {
      auto scaled = ex<Product>(ExprPtrList{e});
      scaled.as<Product>().scale(num);
      acc.append(std::move(scaled), /*flatten=*/false);
    }
  };

  add(1, simplify(F + V));  // H̄⁰ = F + V   [Eq. (46)]
  if (rank >= 1) {
    // Eq. (44) generates the V commutators; the F commutator occurs only in
    // H̄¹. Generate paths before Wick expansion so exact zero coefficients and
    // duplicate paths disappear before the expensive work begins.
    add(1, wick_commutator(F, sigma));
    const auto coefficients = nested_commutator_coefficients(rank);
    for (std::size_t order = 1; order <= rank; ++order)
      for (const auto& [path, coefficient] : coefficients[order])
        add(coefficient, nest(path));
  }
  auto result = acc.make_expr();
  return simplify(result);
}

}  // namespace sequant::mbpt::bernoulli
