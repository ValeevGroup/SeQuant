#include <SeQuant/core/density.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/domain/mbpt/rdm.hpp>

#include <algorithm>
#include <cstddef>
#include <vector>

namespace sequant::mbpt::decompositions {

namespace {
// the placeholder tensors standing in for as-yet-undecomposed products of
// densities and cumulants are column symmetric too, but their Hermiticity is
// not a property we can assert, so it stays at the conservative default
constexpr TensorSymmetries particle_symmetric{.column = ColumnSymmetry::Symm};

/// @return the density tensor @p label over the particles
/// [ @p first , @p first + @p n ) of @p t , a tensor or a normal operator;
/// each of its slots has the variance of the slot of @p t that holds its
/// index
ExprPtr density_of(std::wstring_view label, const AbstractTensor& t,
                   std::size_t first, std::size_t n) {
  auto t_bra = t._bra();
  auto t_ket = t._ket();
  const SlotVariances t_variances = t._slot_variances();
  std::vector<Index> bra_indices, ket_indices;
  SlotVariances variances;
  for (std::size_t i = 0; i != n; ++i) {
    bra_indices.push_back(t_bra[first + i]);
    ket_indices.push_back(t_ket[first + i]);
    if (t_variances.bra[first + i] != SlotVariance::Unspecified)
      variances.bra.set(i, t_variances.bra[first + i]);
    if (t_variances.ket[first + i] != SlotVariance::Unspecified)
      variances.ket.set(i, t_variances.ket[first + i]);
  }
  return density::make_density(label, bra(std::move(bra_indices)),
                               ket(std::move(ket_indices)), variances);
}

/// @return the cumulant over the particles [ @p first , @p first + @p n ) of
/// @p nop
ExprPtr cumulant_of(const FNOperator& nop, std::size_t first, std::size_t n) {
  return density_of(density::cumulant_label(), nop, first, n);
}

/// @return the normal operator over the particles
/// [ @p first , @p first + @p n ) of @p nop
ExprPtr particles_of(const FNOperator& nop, std::size_t first, std::size_t n) {
  container::svector<FOp> creators, annihilators;
  for (std::size_t i = first; i != first + n; ++i) {
    creators.push_back(nop.creators()[i]);
    annihilators.push_back(nop.annihilators()[i]);
  }
  return ex<FNOperator>(cre(std::move(creators)), ann(std::move(annihilators)));
}
}  // namespace

ExprPtr cumulant_to_density(ExprPtr ex_) {
  SEQUANT_ASSERT(ex_->is<Tensor>());
  SEQUANT_ASSERT(ex_->as<Tensor>().label() == density::cumulant_label());
  const auto& kappa = ex_->as<Tensor>();
  SEQUANT_ASSERT(kappa.bra_rank() == kappa.ket_rank());
  const std::size_t k = kappa.bra_rank();
  SEQUANT_ASSERT(k >= 1);

  // γ over particles [first, first + n) of κ
  auto gamma = [&kappa](std::size_t first, std::size_t n) -> ExprPtr {
    return density_of(density::rdm_label(), kappa, first, n);
  };

  // κ_k = Σ_λ (-1)^(m-1) (m-1)! A[γ_λ₁ ⋯ γ_λₘ] over the integer partitions λ
  // of k into m parts; antisymmetrize() generates each distinct term of A once
  auto result = ex<Constant>(0);
  std::vector<std::size_t> parts;
  auto add_terms = [&](auto&& self, std::size_t remaining,
                       std::size_t max_part) -> void {
    if (remaining == 0) {
      const auto m = parts.size();
      if (m == 1) {
        result = result + gamma(0, k);
        return;
      }
      rational coeff = (m % 2 == 1) ? 1 : -1;
      for (std::size_t f = 2; f < m; ++f) coeff *= f;
      auto product = gamma(0, parts[0]);
      std::size_t first = parts[0];
      for (std::size_t b = 1; b < m; ++b) {
        product = product * gamma(first, parts[b]);
        first += parts[b];
      }
      result = result + ex<Constant>(coeff) * antisymmetrize(product).result;
      return;
    }
    for (auto n = std::min(remaining, max_part); n >= 1; --n) {
      parts.push_back(n);
      self(self, remaining - n, n);
      parts.pop_back();
    }
  };
  add_terms(add_terms, k, k);
  expand(result);
  return result;
}

ExprPtr cumulant2_to_density(ExprPtr ex_) {
  SEQUANT_ASSERT(ex_->is<Tensor>());
  SEQUANT_ASSERT(ex_->as<Tensor>().rank() == 2);
  return cumulant_to_density(ex_);
}

ExprPtr cumulant3_to_density(ExprPtr ex_) {
  SEQUANT_ASSERT(ex_->is<Tensor>());
  SEQUANT_ASSERT(ex_->as<Tensor>().rank() == 3);
  return cumulant_to_density(ex_);
}

ExprPtr cumulants_to_densities(ExprPtr expr) {
  auto replace = [](ExprPtr& e) {
    if (!e->is<Tensor>() ||
        e->as<Tensor>().label() != density::cumulant_label())
      return;
    e = cumulant_to_density(e);
  };

  expr = expr->clone();
  // visit() does not replace the expression it is called on
  if (expr->is_atom())
    replace(expr);
  else
    expr->visit(replace, /*atoms_only=*/true);
  expand(expr);
  simplify(expr);
  [[maybe_unused]] auto no_cumulant = [&expr] {
    bool found = false;
    auto check = [&found](const ExprPtr& e) {
      found |= e->is<Tensor>() &&
               e->as<Tensor>().label() == density::cumulant_label();
    };
    if (expr->is_atom())
      check(expr);
    else
      expr->visit(check, /*atoms_only=*/true);
    return !found;
  };
  SEQUANT_ASSERT(no_cumulant());
  return expr;
}

ExprPtr one_body_sub(ExprPtr ex_) {  // J. Chem. Phys. 132, 234107 (2010);
  // https://doi.org/10.1063/1.3439395 eqn 15 for
  SEQUANT_ASSERT(ex_->is<FNOperator>());
  SEQUANT_ASSERT(ex_->as<FNOperator>().rank() == 1);
  const auto& nop = ex_->as<FNOperator>();

  const auto a = particles_of(nop, 0, 1);
  const auto cumu1 = cumulant_of(nop, 0, 1);

  auto result = a + (ex<Constant>(-1) * cumu1);
  return (result);
}

ExprPtr two_body_decomp(
    ExprPtr ex_, bool /*approx*/) {  // J. Chem. Phys. 132, 234107 (2010);
  // https://doi.org/10.1063/1.3439395
  // eqn 16 for \tilde{a}^{pr}_{qs}
  SEQUANT_ASSERT(ex_->is<FNOperator>());
  SEQUANT_ASSERT(ex_->as<FNOperator>().rank() == 2);

  const auto& nop = ex_->as<FNOperator>();

  const auto cumu1 = cumulant_of(nop, 0, 1);
  const auto cumu2 = cumulant_of(nop, 1, 1);
  const auto a = particles_of(nop, 1, 1);
  const auto a2 = particles_of(nop, 0, 2);
  const auto double_cumu = cumulant_of(nop, 0, 2);

  auto term1 = cumu1 * a;
  auto term2 = cumu1 * cumu2;
  auto term3 = double_cumu;

  auto sum_of_terms = antisymmetrize(term1 + term2 + term3);
  sum_of_terms.result = ex<Constant>(-1) * sum_of_terms.result;
  auto result = a2 + sum_of_terms.result;
  return (result);
}

std::pair<ExprPtr, std::pair<std::vector<Index>, std::vector<Index>>>
three_body_decomp(ExprPtr ex_, bool approx) {
  SEQUANT_ASSERT(ex_->is<FNOperator>());
  SEQUANT_ASSERT(ex_->as<FNOperator>().rank() == 3);

  auto down_0 = ex_->as<FNOperator>().annihilators()[0].index();
  auto down_1 = ex_->as<FNOperator>().annihilators()[1].index();
  auto down_2 = ex_->as<FNOperator>().annihilators()[2].index();

  std::vector<Index> initial_lower{down_0, down_1, down_2};

  auto up_0 = ex_->as<FNOperator>().creators()[0].index();
  auto up_1 = ex_->as<FNOperator>().creators()[1].index();
  auto up_2 = ex_->as<FNOperator>().creators()[2].index();

  std::vector<Index> initial_upper{up_0, up_1, up_2};

  const auto& nop = ex_->as<FNOperator>();
  const auto cumulant = cumulant_of(nop, 0, 1);
  const auto a = particles_of(nop, 1, 2);
  auto a_cumulant = cumulant * a;

  auto cumulant2 = cumulant_of(nop, 1, 1);
  auto cumulant3 = cumulant_of(nop, 2, 1);
  auto cumulant_3x = cumulant * cumulant2 * cumulant3;

  auto a1 = particles_of(nop, 0, 1);
  auto a1_cumu1_cumu2 = a1 * cumulant2 * cumulant3;

  auto two_body_cumu = cumulant_of(nop, 1, 2);
  auto a1_cumu2 = a1 * two_body_cumu;

  auto cumu1_cumu2 = cumulant * two_body_cumu;
  auto sum_of_terms = antisymmetrize(a_cumulant + cumulant_3x + a1_cumu1_cumu2 +
                                     a1_cumu2 + cumu1_cumu2);

  if (!approx) {
    auto cumu3 = cumulant_of(nop, 0, 3);

    sum_of_terms.result = cumu3 + sum_of_terms.result;
  }

  auto temp_result = sum_of_terms.result;
  simplify(temp_result);
  // std::wcout << "result before substitiutions: " <<
  // to_latex_align(temp_result) << std::endl;

  for (auto&& product :
       temp_result->as<Sum>().summands()) {  // replace all the two body terms
    // with one body terms.
    if (product->is<Product>()) {
      for (auto&& factor : product->as<Product>().factors()) {
        if (factor->is<FNOperator>() && factor->as<FNOperator>().rank() == 2) {
          factor = two_body_decomp(factor);
        }
      }
    } else {
    }
  }
  simplify(temp_result);
  for (auto&& product :
       temp_result->as<Sum>().summands()) {  // replace the one body terms with
    // the substituted expression
    if (product->is<Product>()) {
      for (auto&& factor : product->as<Product>().factors()) {
        if (factor->is<FNOperator>() && factor->as<FNOperator>().rank() == 1) {
          factor = one_body_sub(factor);
        }
      }
    }
  }
  std::pair<std::vector<Index>, std::vector<Index>> initial_pairing(
      initial_lower, initial_upper);
  std::pair<ExprPtr, std::pair<std::vector<Index>, std::vector<Index>>> result(
      temp_result, initial_pairing);
  // simplify(temp_result);
  // std::wcout << "result before substitiutions: " <<
  // to_latex_align(temp_result,20,7) << std::endl;
  return result;
}

std::pair<ExprPtr, std::pair<std::vector<Index>, std::vector<Index>>>
three_body_decomposition(ExprPtr ex_, int rank, bool fast) {
  std::pair<std::vector<Index>, std::vector<Index>> initial_pairing;
  if (rank == 3) {
    auto ex_pair = three_body_decomp(ex_);
    ex_ = ex_pair.first;
    initial_pairing = ex_pair.second;
    simplify(ex_);
    for (auto&& product : ex_->as<Sum>().summands()) {
      if (product->is<Product>()) {
        for (auto&& factor : product->as<Product>().factors()) {
          if (factor->is<Tensor>()) {
            if (factor->as<Tensor>().label() == density::cumulant_label() &&
                factor->as<Tensor>().rank() == 3) {
              factor = cumulant3_to_density(factor);
            } else if (factor->as<Tensor>().label() ==
                           density::cumulant_label() &&
                       factor->as<Tensor>().rank() == 2) {
              factor = cumulant2_to_density(factor);
            } else if (factor->as<Tensor>().label() ==
                           density::cumulant_label() &&
                       factor->as<Tensor>().rank() == 1) {
              factor = cumulant_to_density(factor);
            } else {
              SEQUANT_ASSERT(factor->as<Tensor>().label() !=
                             density::cumulant_label());
            }
          }
        }
      }
    }
    simplify(ex_);

  } else if (rank == 2) {
    if (fast) {
      SEQUANT_ASSERT(ex_->is<FNOperator>());
      // FNOp does not store a list of indices so I have to do this
      auto down_0 = ex_->as<FNOperator>().annihilators()[0].index();
      auto down_1 = ex_->as<FNOperator>().annihilators()[1].index();
      auto down_2 = ex_->as<FNOperator>().annihilators()[2].index();

      std::vector<Index> initial_lower{down_0, down_1, down_2};

      auto up_0 = ex_->as<FNOperator>().creators()[0].index();
      auto up_1 = ex_->as<FNOperator>().creators()[1].index();
      auto up_2 = ex_->as<FNOperator>().creators()[2].index();

      std::vector<Index> initial_upper{up_0, up_1, up_2};
      initial_pairing.first = initial_lower;
      initial_pairing.second = initial_upper;
      // make tensors which can be decomposed into the constituent pieces later
      // in the procedure.
      // the placeholders stand for products of densities and operators over
      // the indices of the operator, each in a slot of its variance
      auto symmetries = particle_symmetric;
      symmetries.variance = slot_variances(ex_->as<FNOperator>());
      auto DE2 = ex<Tensor>(L"DE2", bra{down_0, down_1, down_2},
                            ket{up_0, up_1, up_2}, symmetries);
      auto DDE = ex<Tensor>(L"DDE", bra{down_0, down_1, down_2},
                            ket{up_0, up_1, up_2}, symmetries);
      auto D2E = ex<Tensor>(L"D2E", bra{down_0, down_1, down_2},
                            ket{up_0, up_1, up_2}, symmetries);
      auto result = DE2 + D2E - ex<Constant>(2) * DDE;
      return {result, initial_pairing};
    }
    auto ex_pair = three_body_decomp(ex_, true);
    ex_ = ex_pair.first;
    initial_pairing = ex_pair.second;
    simplify(ex_);
    for (auto&& product : ex_->as<Sum>().summands()) {
      if (product->is<Product>()) {
        for (auto&& factor : product->as<Product>().factors()) {
          if (factor->is<Tensor>()) {
            if (factor->as<Tensor>().label() == density::cumulant_label() &&
                factor->as<Tensor>().rank() > 2) {
              factor = ex<Constant>(0);
            } else if (factor->as<Tensor>().label() ==
                           density::cumulant_label() &&
                       factor->as<Tensor>().rank() == 2) {
              factor = cumulant2_to_density(factor);
            } else if (factor->as<Tensor>().label() ==
                       density::cumulant_label()) {
              factor = cumulant_to_density(factor);
            } else {
              SEQUANT_ASSERT(factor->as<Tensor>().label() !=
                             density::cumulant_label());
            }
          }
        }
      }
    }
    simplify(ex_);
    // std::wcout << " cumulant replacment: " << to_latex_align(_ex,20, 7) <<
    // std::endl;
  } else if (rank == 1) {
    auto ex_pair = three_body_decomp(ex_, true);
    ex_ = ex_pair.first;
    initial_pairing = ex_pair.second;
    simplify(ex_);
    for (auto&& product : ex_->as<Sum>().summands()) {
      if (product->is<Product>()) {
        for (auto&& factor : product->as<Product>().factors()) {
          if (factor->is<Tensor>()) {
            if (factor->as<Tensor>().label() == density::cumulant_label() &&
                factor->as<Tensor>().rank() > 1) {
              factor = ex<Constant>(0);
            } else if (factor->as<Tensor>().label() ==
                       density::cumulant_label()) {
              factor = cumulant_to_density(factor);
            } else {
              SEQUANT_ASSERT(factor->as<Tensor>().label() !=
                             density::cumulant_label());
            }
          }
        }
      }
    }
    simplify(ex_);
  } else {
    throw Exception("rank not supported!");
  }
  return {ex_, initial_pairing};
}

ExprPtr three_body_substitution(ExprPtr& input, int rank, bool fast) {
  // just return back if the input is zero.
  if (input == ex<Constant>(0)) {
    return input;
  }
  if (fast) {
    SEQUANT_ASSERT(rank == 2);
    if (input->is<Sum>()) {
      for (auto&& product : input->as<Sum>().summands()) {
        if (product->is<Product>()) {
          for (auto&& factor : product->as<Product>().factors()) {
            if (factor->is<FNOperator>() && (factor->as<FNOperator>().rank() ==
                                             3)) {  // find the 3-body terms
              auto fac_pair = decompositions::three_body_decomposition(
                  factor, rank,
                  fast);  // decompose that term and replace the existing term.
              factor = fac_pair.first;
            }
          }
        }
      }
      simplify(input);
      return input;
    } else if (input->is<Product>()) {
      for (auto&& factor : input->as<Product>().factors()) {
        if (factor->is<FNOperator>() &&
            (factor->as<FNOperator>().rank() == 3)) {  // find the 3-body terms
          auto fac_pair = decompositions::three_body_decomposition(
              factor, rank,
              fast);  // decompose that term and replace the existing term.
          factor = fac_pair.first;
        }
      }
      simplify(input);
      return input;
    } else if (input->is<FNOperator>()) {
      auto fac_pair = decompositions::three_body_decomposition(
          input, rank,
          fast);  // decompose that term and replace the existing term.
      input = fac_pair.first;
      simplify(input);
      return input;
    }
  }
  std::pair<std::vector<Index>, std::vector<Index>> initial_pairing;
  if (input->is<Sum>()) {
    for (auto&& product : input->as<Sum>().summands()) {
      if (product->is<Product>()) {
        for (auto&& factor : product->as<Product>().factors()) {
          if (factor->is<FNOperator>() && (factor->as<FNOperator>().rank() ==
                                           3)) {  // find the 3-body terms
            auto fac_pair = decompositions::three_body_decomposition(
                factor,
                rank);  // decompose that term and replace the existing term.
            factor = fac_pair.first;
            initial_pairing = fac_pair.second;
            if (get_default_context().spbasis() == SPBasis::Spinfree) {
              factor = antisymm::spin_sum(initial_pairing.second,
                                          initial_pairing.first, factor);
              non_canon_simplify(factor);
            } else {
              throw Exception("wrong spin basis");
            }
          }
        }
      }
    }
  } else if (input->is<Product>()) {
    for (auto&& factor : input->as<Product>().factors()) {
      if (factor->is<FNOperator>() &&
          (factor->as<FNOperator>().rank() == 3)) {  // find the 3-body terms
        auto fac_pair = decompositions::three_body_decomposition(
            factor,
            rank);  // decompose that term and replace the existing term.
        factor = fac_pair.first;
        initial_pairing =
            fac_pair
                .second;  // decompose that term and replace the existing term.
        if (get_default_context().spbasis() == SPBasis::Spinfree) {
          factor = antisymm::spin_sum(initial_pairing.second,
                                      initial_pairing.first, factor);
          non_canon_simplify(factor);
        }
      }
    }
  } else if (input->is<FNOperator>()) {
    auto fac_pair = decompositions::three_body_decomposition(
        input, rank);  // decompose that term and replace the existing term.
    input = fac_pair.first;
    initial_pairing = fac_pair.second;
    if (get_default_context().spbasis() == SPBasis::Spinfree) {
      // std::wcout << to_latex_align(input,20) << std::endl;
      input = antisymm::spin_sum(initial_pairing.second, initial_pairing.first,
                                 input);
      non_canon_simplify(input);
    }
  } else {
    throw Exception("cannot handle this type");
  }

  return input;
}

}  // namespace sequant::mbpt::decompositions
