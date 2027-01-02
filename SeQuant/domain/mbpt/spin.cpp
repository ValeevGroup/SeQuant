#include <SeQuant/domain/mbpt/biorthogonalization.hpp>
#include <SeQuant/domain/mbpt/detail/concepts.hpp>
#include <SeQuant/domain/mbpt/spin.hpp>

#include <SeQuant/core/algorithm.hpp>
#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/io/shorthands.hpp>
#include <SeQuant/core/math.hpp>
#include <SeQuant/core/rational.hpp>
#include <SeQuant/core/reserved.hpp>
#include <SeQuant/core/slotted_index.hpp>
#include <SeQuant/core/space.hpp>
#include <SeQuant/core/tensor_canonicalizer.hpp>
#include <SeQuant/core/tensor_network.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/expr.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/overloads.hpp>
#include <SeQuant/core/utility/permutation.hpp>
#include <SeQuant/core/utility/string.hpp>
#include <SeQuant/core/utility/swap.hpp>

#include <range/v3/algorithm/all_of.hpp>
#include <range/v3/algorithm/any_of.hpp>
#include <range/v3/algorithm/contains.hpp>
#include <range/v3/algorithm/count_if.hpp>
#include <range/v3/algorithm/find_if.hpp>
#include <range/v3/algorithm/for_each.hpp>
#include <range/v3/detail/variant.hpp>
#include <range/v3/functional/identity.hpp>
#include <range/v3/iterator/basic_iterator.hpp>
#include <range/v3/range/primitives.hpp>
#include <range/v3/utility/get.hpp>
#include <range/v3/view/concat.hpp>
#include <range/v3/view/interface.hpp>
#include <range/v3/view/transform.hpp>
#include <range/v3/view/view.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <iterator>
#include <memory>
#include <numeric>
#include <optional>
#include <ranges>
#include <string_view>
#include <unordered_map>
#include <utility>

namespace sequant::mbpt {

namespace detail {

Index make_index_with_spincase(const Index& idx, mbpt::Spin s) {
  // sanity check: make sure have only one spin label
  SEQUANT_ASSERT(!(idx.label().find(L'↑') != std::wstring::npos &&
                   idx.label().find(L'↓') != std::wstring::npos));

  // to preserve rest of bits first unset spin bit, then set them to the desired
  // state
  auto qns = mbpt::spinannotation_remove(idx.space().qns()).unIon(s);

  IndexSpace space;
  // try looking up space in registry
  const auto label = mbpt::spinannotation_replacе(idx.space().base_key(), s);
  if (auto ibr = get_default_context().index_basis_registry()) {
    auto* space_ptr = ibr->retrieve_space_ptr(label);
    if (space_ptr && space_ptr->type() == idx.space().type() &&
        space_ptr->qns() == qns) {
      space = *space_ptr;
    }
  }
  // if space not found, construct
  if (!space) {
    space = IndexSpace{label, idx.space().type(), qns,
                       // N.B. assume size does not depend on spin
                       idx.space().dimension()};
  }
  // the basis: the registry's entry for the instance in that space. A named
  // basis is not derived from the index's own: its spin-cased counterparts
  // are bases of their own (with extents of their own, e.g. in a
  // spin-polarized state), so they must be registered
  IndexBasis basis = default_registry_resolved(
      IndexBasis{space, idx.basis().basis_instance()});
  if (idx.basis().has_name() && !basis.has_name())
    throw Exception(
        "make_index_with_spincase: the basis " + toUtf8(idx.basis().name()) +
        " of index " + toUtf8(idx.full_label()) +
        " has no registered counterpart in space " + toUtf8(space.base_key()) +
        "; register it (e.g. as " +
        toUtf8(mbpt::spinannotation_replacе(idx.basis().name(), s)) +
        ") before spin-casing");
  return Index{std::move(basis), idx.ordinal(), idx.proto_indices(),
               idx.symmetric_proto_indices()};
}

/// @return @p idx with @p spincase applied to it and to each of its
///         protoindices
template <typename SpinCase>
Index spincase_with_proto_indices(const Index& idx, SpinCase&& spincase) {
  auto proto_indices = idx.proto_indices();
  for (auto& pidx : proto_indices) pidx = spincase(pidx);
  const Index image = spincase(idx);
  return Index(image, std::move(proto_indices), idx.symmetric_proto_indices());
}

/// @return true if every protoindex of the keys of @p spincases is a key
bool spincases_proto_indices(const container::map<Index, Index>& spincases) {
  return ranges::all_of(spincases, [&](const auto& spincase) {
    return ranges::all_of(
        spincase.first.proto_indices(),
        [&](const Index& pidx) { return spincases.contains(pidx); });
  });
}

template <typename Container, typename TraceFunction, typename... Args>
[[nodiscard]] Container wrap_trace(const ResultExpr& expr,
                                   TraceFunction&& tracer, Args&&... args) {
  bool searchForNonEquivalentResults = expr.symmetry() != Symmetry::Nonsymm;
  searchForNonEquivalentResults &=
      expr.bra().size() > 1 || expr.ket().size() > 1;
  const bool brasSameSpace = std::all_of(
      expr.bra().begin(), expr.bra().end(),
      [&](const Index& idx) { return idx.space() == expr.bra()[0].space(); });
  const bool ketsSameSpace = std::all_of(
      expr.ket().begin(), expr.ket().end(),
      [&](const Index& idx) { return idx.space() == expr.ket()[0].space(); });
  searchForNonEquivalentResults &= !brasSameSpace && !ketsSameSpace;

  if (!searchForNonEquivalentResults) {
    ResultExpr traced = expr.clone();
    traced.expression() = tracer(
        traced.expression(),
        traced.index_particle_grouping<container::svector<SlottedIndex>>(),
        std::forward<Args>(args)...);

    traced.set_symmetry(Symmetry::Nonsymm);

    return {std::move(traced)};
  }

  SEQUANT_ASSERT(expr.symmetry() == Symmetry::Antisymm ||
                 expr.symmetry() == Symmetry::Symm);

  const bool permuteBra = expr.bra().size() >= expr.ket().size();
  auto permIndices = permuteBra ? expr.bra() : expr.ket();
  const std::size_t unchangedSize =
      permuteBra ? expr.ket().size() : expr.bra().size();

  [[maybe_unused]] auto get_phase = [](auto container) {
    return bubble_sort_parity(container, std::less<Index>{});
  };

  const int initialSign = bubble_sort_parity(permIndices, std::less<Index>{});

  container::svector<container::set<std::pair<IndexSpace, IndexSpace>>>
      idxPairings;

  Container resultSet;

  // For next_permutation to work in this context, permIndices must be sorted
  SEQUANT_ASSERT(std::is_sorted(permIndices.begin(), permIndices.end()));

  int parity = 0;
  do {
    const int permutationSign = parity == 0 ? initialSign : -initialSign;
    SEQUANT_ASSERT(permutationSign == get_phase(permIndices) * initialSign);
    const int currentSign =
        expr.symmetry() == Symmetry::Antisymm ? permutationSign : 1;

    container::set<std::pair<IndexSpace, IndexSpace>> currentPairing;

    for (std::size_t i = 0; i < unchangedSize; ++i) {
      if (permuteBra) {
        currentPairing.insert(
            std::make_pair(permIndices[i].space(), expr.ket()[i].space()));
      } else {
        currentPairing.insert(
            std::make_pair(expr.bra()[i].space(), permIndices[i].space()));
      }
    }

    for (std::size_t i = unchangedSize; i < permIndices.size(); ++i) {
      currentPairing.insert(
          std::make_pair(permIndices[i].space(), IndexSpace::null));
    }

    if (std::find(idxPairings.begin(), idxPairings.end(), currentPairing) !=
        idxPairings.end()) {
      continue;
    }

    // Found a new index pairing
    idxPairings.push_back(currentPairing);

    ExprPtr expression = expr.expression().clone();

    expression *= ex<Constant>(currentSign);
    expression = simplify(expression);

    ResultExpr result = [&]() {
      SEQUANT_ASSERT(expr.has_label());
      if (permuteBra) {
        return ResultExpr(bra(permIndices), ket(expr.ket()), aux(expr.aux()),
                          expr.symmetry(), expr.braket_symmetry(),
                          expr.column_symmetry(), expr.label(),
                          std::move(expression));
      } else {
        return ResultExpr(bra(expr.bra()), ket(permIndices), aux(expr.aux()),
                          expr.symmetry(), expr.braket_symmetry(),
                          expr.column_symmetry(), expr.label(),
                          std::move(expression));
      }
    }();
    // the permuted indices bring the variances of their slots with them
    if (expr.slot_variances().specified())
      result.set_slot_variances(variances_of_indices(
          expr.slots(), result.bra(), result.ket(), result.aux()));

    result.expression() = tracer(
        result.expression(),
        result.index_particle_grouping<container::svector<SlottedIndex>>(),
        std::forward<Args>(args)...);

    result.set_symmetry(Symmetry::Nonsymm);

    resultSet.push_back(std::move(result));
  } while (next_permutation_parity(parity, permIndices.begin(),
                                   permIndices.end(), std::less<Index>{}));

  return resultSet;
}

}  // namespace detail

Index make_spinalpha(const Index& idx) {
  return detail::make_index_with_spincase(idx, mbpt::Spin::alpha);
};

Index make_spinbeta(const Index& idx) {
  return detail::make_index_with_spincase(idx, mbpt::Spin::beta);
};

Index make_spinfree(const Index& idx) {
  return detail::make_index_with_spincase(idx, mbpt::Spin::any);
};

ExprPtr swap_bra_ket(const ExprPtr& expr) {
  if (expr->is<Constant>() || expr->is<Variable>()) return expr;

  // Lambda for tensor
  auto tensor_swap = [](const Tensor& tensor) {
    return ex<Tensor>(
        tensor.label(), bra(tensor.ket().value()), ket(tensor.bra().value()),
        aux(tensor.aux().value()),
        TensorSymmetries{.perm = tensor.symmetry(),
                         .braket = tensor.braket_symmetry(),
                         .column = tensor.column_symmetry(),
                         .variance = {.bra = tensor.slot_variances().ket,
                                      .ket = tensor.slot_variances().bra,
                                      .aux = tensor.slot_variances().aux}});
  };

  // Lambda for product
  auto product_swap = [&tensor_swap](const Product& product) {
    auto result = std::make_shared<Product>();
    result->scale(product.scalar());
    for (auto&& term : product) {
      if (term->is<Tensor>()) {
        result->append(1, tensor_swap(term->as<Tensor>()),
                       Product::Flatten::No);
      } else if (term->is<Variable>() || term->is<Constant>()) {
        result->append(1, term);
      } else {
        throw Exception("Invalid Expr type in product_swap: " +
                        term->type_name());
      }
    }
    return result;
  };

  if (expr->is<Tensor>())
    return tensor_swap(expr->as<Tensor>());
  else if (expr->is<Product>())
    return product_swap(expr->as<Product>());
  else if (expr->is<Sum>()) {
    auto result = std::make_shared<Sum>();
    for (auto&& term : *expr) {
      result->append(swap_bra_ket(term));
    }
    return result;
  } else {
    throw Exception("Invalid Expr type in swap_bra_ket: " + expr->type_name());
  }
}

ExprPtr append_spin(const ExprPtr& expr,
                    const container::map<Index, Index>& index_replacements) {
  return transform_expr(expr, index_replacements);
}

ExprPtr remove_spin(const ExprPtr& expr) {
  auto remove_spin_from_tensor = [](const Tensor& tensor) {
    container::svector<Index> b(tensor.bra().begin(), tensor.bra().end());
    container::svector<Index> k(tensor.ket().begin(), tensor.ket().end());
    {
      for (auto&& idx : ranges::views::concat(b, k)) {
        idx = detail::spincase_with_proto_indices(idx, make_spinfree);
      }
    }
    return ex<Tensor>(tensor.label(), bra(std::move(b)), ket(std::move(k)),
                      tensor.aux(),
                      TensorSymmetries{.perm = tensor.symmetry(),
                                       .braket = tensor.braket_symmetry(),
                                       .column = tensor.column_symmetry(),
                                       .variance = tensor.slot_variances()});
  };

  auto remove_spin_from_product =
      [&remove_spin_from_tensor](const Product& product) {
        auto result = std::make_shared<Product>();
        result->scale(product.scalar());
        for (auto&& term : product) {
          if (term->is<Tensor>()) {
            result->append(1, remove_spin_from_tensor(term->as<Tensor>()));
          } else if (term->is<Constant>() || term->is<Variable>()) {
            result->append(1, term);
          } else {
            throw Exception(
                "Invalid Expr type in remove_spin::remove_spin_from_product: " +
                term->type_name());
          }
        }
        return result;
      };

  if (expr->is<Tensor>()) {
    return remove_spin_from_tensor(expr->as<Tensor>());
  } else if (expr->is<Product>()) {
    return remove_spin_from_product(expr->as<Product>());
  } else if (expr->is<Sum>()) {
    auto result = std::make_shared<Sum>();
    for (auto&& summand : *expr) {
      result->append(remove_spin(summand));
    }
    return result;
  } else if (expr->is<Constant>() || expr->is<Variable>()) {
    return expr;
  } else {
    throw Exception("Invalid Expr type in remove_spin: " + expr->type_name());
  }
}

bool ms_conserving_columns(const AbstractTensor& tensor) {
  for (const auto& [bra, ket] :
       ranges::zip_view(tensor._bra(), tensor._ket())) {
    if (bra.nonnull() && ket.nonnull()) {
      const auto bra_ms = mbpt::to_spin(bra.space().qns());
      ;
      const auto ket_ms = mbpt::to_spin(ket.space().qns());
      ;
      if (bra_ms != ket_ms) return false;
    }
  }
  return true;
}

bool ms_uniform_tensor(const AbstractTensor& tensor) {
  auto braket = tensor._braket();
  SEQUANT_ASSERT(ranges::empty(braket) == false);
  std::optional<mbpt::Spin> ms;
  return ranges::all_of(braket, [&ms](const auto& idx) {
    if (idx.nonnull()) {
      const auto idx_ms = mbpt::to_spin(idx.space().qns());
      if (ms.has_value())
        return idx_ms == *ms;
      else {
        ms = idx_ms;
        return true;
      }
    } else
      return true;
  });
}

bool can_expand(const AbstractTensor& tensor) {
  SEQUANT_ASSERT(tensor._bra_rank() == tensor._ket_rank() &&
                 "can_expand(Tensor) failed.");
  if (tensor._bra_rank() != tensor._ket_rank()) return false;

  // indices must have specific spin
  [[maybe_unused]] auto all_have_spin =
      ranges::all_of(tensor._braket(), [](const auto& idx) {
        auto idx_spin = mbpt::to_spin(idx.space().qns());
        return idx_spin == mbpt::Spin::alpha || idx_spin == mbpt::Spin::beta;
      });
  SEQUANT_ASSERT(ranges::all_of(tensor._braket(), [](const auto& idx) {
    auto idx_spin = mbpt::to_spin(idx.space().qns());
    return idx_spin == mbpt::Spin::alpha || idx_spin == mbpt::Spin::beta;
  }));

  // count alpha indices in bra
  auto is_alpha = [](const Index& idx) {
    return mbpt::to_spin(idx.space().qns()) == mbpt::Spin::alpha;
  };

  // count alpha indices in bra
  auto a_bra = ranges::count_if(tensor._bra(), is_alpha);

  // count alpha indices in ket
  auto a_ket = ranges::count_if(tensor._ket(), is_alpha);

  return a_bra == a_ket;
}

ExprPtr expand_antisymm(const Tensor& tensor, bool skip_spinsymm) {
  SEQUANT_ASSERT(tensor.bra_rank() == tensor.ket_rank());
  // Return non-symmetric tensor if rank is 1
  if (tensor.bra_rank() <= 1) {
    Tensor new_tensor(tensor.label(), tensor.bra(), tensor.ket(), tensor.aux(),
                      TensorSymmetries{.perm = Symmetry::Nonsymm,
                                       .braket = tensor.braket_symmetry(),
                                       .column = tensor.column_symmetry(),
                                       .variance = tensor.slot_variances()});
    return std::make_shared<Tensor>(new_tensor);
  }

  // If all indices have the same spin label,
  // return the antisymm tensor
  if (skip_spinsymm && ms_uniform_tensor(tensor)) {
    return std::make_shared<Tensor>(tensor);
  }

  SEQUANT_ASSERT(tensor.bra_rank() > 1 && tensor.ket_rank() > 1);

  auto get_phase = [](const Tensor& t) {
    container::svector<Index> bra(t.bra().begin(), t.bra().end());
    container::svector<Index> ket(t.ket().begin(), t.ket().end());
    return bubble_sort_parity(bra) * bubble_sort_parity(ket);
  };

  // Generate a sum of asymmetric tensors if the input tensor is antisymmetric
  // and greater than one body otherwise, return the tensor
  if (tensor.symmetry() == Symmetry::Antisymm) {
    const auto prefactor = get_phase(tensor);
    container::svector<Index> bra_list(tensor.bra().begin(),
                                       tensor.bra().end());
    container::svector<Index> ket_list(tensor.ket().begin(),
                                       tensor.ket().end());
    std::ranges::sort(bra_list);
    std::ranges::sort(ket_list);
    auto expr_sum = std::make_shared<Sum>();
    do {
      // N.B. must copy
      auto new_tensor =
          Tensor(tensor.label(), bra(bra_list), ket(ket_list), tensor.aux(),
                 TensorSymmetries{.perm = Symmetry::Nonsymm,
                                  .braket = tensor.braket_symmetry(),
                                  .column = tensor.column_symmetry(),
                                  .variance = tensor.slot_variances_of(
                                      bra_list, ket_list, tensor.aux())});

      if (ms_conserving_columns(new_tensor)) {
        auto new_tensor_product = std::make_shared<Product>();
        new_tensor_product->append(get_phase(new_tensor),
                                   ex<Tensor>(new_tensor));
        new_tensor_product->scale(prefactor);
        expr_sum->append(new_tensor_product);
      }
    } while (std::next_permutation(bra_list.begin(), bra_list.end()));

    return expr_sum;
  } else {
    return std::make_shared<Tensor>(tensor);
  }
}

ExprPtr expand_antisymm(const ExprPtr& expr, bool skip_spinsymm) {
  if (expr->is<Constant>() || expr->is<Variable>())
    return expr;
  else if (expr->is<Tensor>())
    return expand_antisymm(expr->as<Tensor>(), skip_spinsymm);

  // Product lambda
  auto expand_product = [&skip_spinsymm](const Product& expr) {
    Product temp{};
    temp.scale(expr.scalar());
    for (auto&& term : expr) {
      if (term->is<Tensor>()) {
        temp.append(1, expand_antisymm(term->as<Tensor>(), skip_spinsymm),
                    Product::Flatten::No);
      } else if (term->is<Variable>() || term->is<Constant>()) {
        temp.append(1, term, Product::Flatten::No);
      } else {
        throw Exception(
            "Invalid Expr type in expand_antisymm::expand_product: " +
            term->type_name());
      }
    }
    ExprPtr result = std::make_shared<Product>(temp);
    rapid_simplify(result);
    return result;
  };

  if (expr->is<Product>())
    return expand_product(expr->as<Product>());
  else if (expr->is<Sum>()) {
    auto result = std::make_shared<Sum>();
    for (auto&& term : *expr) {
      result->append(expand_antisymm(term, skip_spinsymm));
    }
    return result;
  } else {
    throw Exception("Invalid Expr type in expand_antisymm: " +
                    expr->type_name());
  }
}

container::svector<container::map<Index, Index>> A_maps(const Tensor& A) {
  SEQUANT_ASSERT(A.label() == reserved::antisymm_label());

  container::svector<std::size_t> bra_indices(A.bra_rank());
  container::svector<std::size_t> ket_indices(A.ket_rank());
  std::iota(bra_indices.begin(), bra_indices.end(), 0);
  std::iota(ket_indices.begin(), ket_indices.end(), 0);

  container::svector<container::map<Index, Index>> result;

  do {
    do {
      container::map<Index, Index> current_replacements;

      for (std::size_t i = 0; i < bra_indices.size(); ++i) {
        current_replacements.emplace(A.bra()[i], A.bra()[bra_indices[i]]);
      }
      for (std::size_t i = 0; i < ket_indices.size(); ++i) {
        current_replacements.emplace(A.ket()[i], A.ket()[ket_indices[i]]);
      }

      result.push_back(std::move(current_replacements));
    } while (std::next_permutation(bra_indices.begin(), bra_indices.end()));
  } while (std::next_permutation(ket_indices.begin(), ket_indices.end()));

  return result;
}

namespace {

/// @return true if expand() would rewrite @p expr: it has a product with a
/// factor that is a sum or a product, or a sum with a summand that is a sum
bool has_nested_sum_or_product(const Expr& expr) {
  if (expr.is<Sum>()) {
    for (auto&& summand : expr.as<Sum>().summands()) {
      if (summand->is<Sum>() || has_nested_sum_or_product(*summand))
        return true;
    }
  } else if (expr.is<Product>()) {
    for (auto&& factor : expr.as<Product>().factors()) {
      if (factor->is<Sum>() || factor->is<Product>()) return true;
    }
  }
  return false;
}

/// expand() rewrites the expression that its argument points to, which is
/// the caller's if the argument is a copy of the pointer only.
/// @return @p expr if it has nothing to expand (the usual case), else an
/// expanded copy of it
ExprPtr expanded(const ExprPtr& expr) {
  if (!has_nested_sum_or_product(*expr)) return expr;
  return expand(expr->clone());
}

/// @param caller the name of the calling function, for the message
/// @return the antisymmetrizer among the factors of @p product, if any
/// @throw Exception if there are several: the callers handle one
const Tensor* antisymmetrizer(const Product& product,
                              const std::string& caller) {
  const Tensor* A = nullptr;
  for (auto&& factor : product.factors()) {
    if (!factor->is<Tensor>() ||
        factor->as<Tensor>().label() != reserved::antisymm_label())
      continue;
    if (A)
      throw Exception(caller + ": a product with several antisymmetrizers, " +
                      toUtf8(serialize(*A)) + " and " +
                      toUtf8(serialize(factor->as<Tensor>())) +
                      ", is not supported");
    A = &factor->as<Tensor>();
  }
  return A;
}

/// The antisymmetrizer of a term says which index is in which slot of the
/// result, so a function that drops or rewrites it term by term needs it to
/// be the same in all terms.
/// @param caller the name of that function, for the message
/// @throw Exception if two terms of @p sum have different antisymmetrizers
void require_common_antisymmetrizer(const Sum& sum, const std::string& caller) {
  const Tensor* A = nullptr;
  for (auto&& summand : sum.summands()) {
    if (!summand->is<Product>()) continue;
    const Tensor* A_of_summand =
        antisymmetrizer(summand->as<Product>(), caller);
    if (!A_of_summand) continue;
    if (!A)
      A = A_of_summand;
    else if (*A != *A_of_summand)
      throw Exception(
          caller + ": the terms of the sum have different antisymmetrizers, " +
          toUtf8(serialize(*A)) + " and " + toUtf8(serialize(*A_of_summand)) +
          "; the terms must have one result. If they do, and "
          "canonicalization renamed or reordered the indices of the "
          "antisymmetrizer, give them as CanonicalizeOptions::named_indices");
  }
}

/// A (anti)symmetrizer permutes labels, in every index of its term, the
/// protoindices included: an index takes the label of its image and the images
/// of its protoindices. The replacement maps of a symmetrizer are that
/// permutation only if it maps the indices of the symmetrizer onto themselves,
/// e.g. `i_1 <-> i_2` turns `a_1<i_1>` into `a_1<i_2>`, so `a_1<i_1>` and
/// `a_2<i_2>` can be permuted together with `i_1` and `i_2`, and not without
/// them.
/// @param product a term
/// @param symmetrizer a (anti)symmetrizer among the factors of @p product
/// @param make_maps makes the replacement maps of the permutations of
/// @p symmetrizer; not called if @p product has no index with protoindices
/// @throw Exception (see SEQUANT_ENFORCE) if @p product has two indices of one
/// label (see enforce_one_index_per_label()) or if a map takes an index of
/// @p symmetrizer to an index that is not one of its indices
template <typename MakeMaps>
void enforce_label_permutations(const Product& product,
                                const Tensor& symmetrizer,
                                MakeMaps&& make_maps) {
  auto for_each_index = [&](auto&& visit) {
    for (const auto& factor : product.factors()) {
      if (!factor->template is<AbstractTensor>()) continue;
      for (const IndexSlot slot :
           factor->template as<AbstractTensor>()._slots())
        if (slot.index().nonnull() && !visit(slot.index())) return;
    }
  };
  bool have_proto_indices = false;
  for_each_index([&](const Index& idx) {
    have_proto_indices = idx.has_proto_indices();
    return !have_proto_indices;
  });
  if (!have_proto_indices) return;

  container::svector<Index> indices;
  for_each_index([&](const Index& idx) {
    indices.push_back(idx);
    return true;
  });
  enforce_one_index_per_label(indices);

  const container::svector<container::map<Index, Index>> maps = make_maps();
  const auto symmetrizer_indices =
      symmetrizer.const_braket_indices() | ranges::to<container::set<Index>>;
  for (const auto& map : maps) {
    for (const Index& idx : symmetrizer_indices) {
      Index renamed = idx;
      renamed.transform_proto_indices(map);
      const auto it = map.find(idx);
      SEQUANT_ENFORCE(
          it != map.end()
              ? renamed.proto_indices() == it->second.proto_indices()
              : symmetrizer_indices.contains(renamed),
          "a permutation of " + toUtf8(serialize(symmetrizer)) + " takes " +
              toUtf8(idx.full_label()) +
              " to an index that is not among its indices: its protoindices "
              "are permuted without it, or it without them");
    }
  }
}

}  // namespace

ExprPtr expand_A_op(const ProductPtr& product) {
  const Tensor* A = antisymmetrizer(*product, "expand_A_op");
  if (!A) return product;
  if (A->bra_rank() <= 1 && A->ket_rank() <= 1)
    return remove_tensor(product, reserved::antisymm_label());

  const Tensor& A_tensor = *A;
  const auto map_list = A_maps(A_tensor);
  enforce_label_permutations(*product, A_tensor, [&] { return map_list; });

  const auto nf = rational{
      1, (factorial(A_tensor.bra_rank()) * factorial(A_tensor.ket_rank()))};

  auto new_result = std::make_shared<Sum>();
  const auto temp_product = remove_tensor(product, reserved::antisymm_label());
  for (auto&& map : map_list) {
    // Get phase of the transformation
    int phase;
    {
      container::svector<Index> transformed_list;
      for (const auto& [key, val] : map) transformed_list.push_back(val);

      phase = bubble_sort_parity(transformed_list);
    }

    new_result->append(transform_expr(temp_product, map, rational{phase * nf}));
  }  // map_list

  return new_result;
}

ExprPtr symmetrize_expr(const ProductPtr& product) {
  auto result = std::make_shared<Sum>();

  // Drops canonical-order assumption; handles arbitrary sequence and variables.
  const Tensor* A = antisymmetrizer(*product, "symmetrize_expr");
  if (!A) return product;
  const Tensor& A_tensor = *A;

  auto A_is_nconserving = A_tensor.bra_rank() == A_tensor.ket_rank();

  SEQUANT_ASSERT(A_tensor.aux_rank() == 0);

  if (A_is_nconserving && A_tensor.rank() == 1) {
    return remove_tensor(product, reserved::antisymm_label());
  }

  std::optional<Tensor> S;
  if (A_is_nconserving) {
    SEQUANT_ASSERT(A_tensor.rank() > 1);
    auto symmetries = symmetrizer_symmetries;
    symmetries.variance = A_tensor.slot_variances();
    S = Tensor(reserved::symm_label(), A_tensor.bra(), A_tensor.ket(),
               A_tensor.aux(), symmetries);
  } else {  // A is N-nonconserving
    auto n = std::min(A_tensor.bra_rank(), A_tensor.ket_rank());

    if (n > 0) {
      container::svector<Index> bra_list(A_tensor.bra().begin(),
                                         A_tensor.bra().begin() + n);
      container::svector<Index> ket_list(A_tensor.ket().begin(),
                                         A_tensor.ket().begin() + n);
      auto symmetries = symmetrizer_symmetries;
      symmetries.variance = A_tensor.slot_variances();
      symmetries.variance.bra = symmetries.variance.bra.first(n);
      symmetries.variance.ket = symmetries.variance.ket.first(n);
      S = Tensor(reserved::symm_label(), bra(std::move(bra_list)),
                 ket(std::move(ket_list)), A_tensor.aux(), symmetries);
    }
  }

  const rational nf = rational{
      1, factorial(std::max(A_tensor.bra_rank(), A_tensor.ket_rank()))};

  // Generate replacement maps from a list of Index type (could be a bra or a
  // ket)
  // Uses a permuted list of int to generate permutations
  // TODO factor out for reuse
  auto maps_from_list = [](const container::svector_base<Index>& list) {
    container::svector<std::size_t> int_list(list.size());
    std::iota(int_list.begin(), int_list.end(), 0);
    container::svector<container::map<Index, Index>> result;
    do {
      container::map<Index, Index> map;
      auto list_ptr = list.begin();
      for (std::size_t i : int_list) {
        map.emplace(*list_ptr, list[i]);
        list_ptr++;
      }
      result.push_back(map);
    } while (std::ranges::next_permutation(int_list).found);

    SEQUANT_ASSERT(result.size() ==
                   boost::numeric_cast<size_t>(factorial(list.size())));

    return result;
  };

  // Get phase relative to the canonical order
  // TODO factor out for reuse
  auto get_phase = [](const container::map<Index, Index>& map) {
    container::svector<Index> idx_list;
    auto indices = map | std::ranges::views::values;
    idx_list.insert(idx_list.end(), indices.begin(), indices.end());

    return bubble_sort_parity(idx_list);
  };

  container::svector<container::map<Index, Index>> maps;
  // CASE 1: n_bra = n_ket on all tensors
  if (A_is_nconserving) {
    maps = maps_from_list(A_tensor.bra());
  } else {
    SEQUANT_ASSERT(A_tensor.bra_rank() != A_tensor.ket_rank());

    maps = A_tensor.bra_rank() > A_tensor.ket_rank()
               ? maps_from_list(A_tensor.bra())
               : maps_from_list(A_tensor.ket());
  }

  SEQUANT_ASSERT(!maps.empty());
  // the symmetrizer stands for the permutations that are not in maps
  enforce_label_permutations(*product, A_tensor,
                             [&] { return A_maps(A_tensor); });

  for (auto&& map : maps) {
    Product new_product{};
    new_product.scale(product->scalar() * nf * get_phase(map));
    if (S) {
      new_product.append(ex<Tensor>(S.value()));
    }

    auto temp_product = remove_tensor(product, reserved::antisymm_label());
    for (auto&& term : *temp_product) {
      if (term->is<Tensor>()) {
        auto new_tensor = term->as<Tensor>();
        new_tensor.transform_indices(map);
        new_product.append(1, ex<Tensor>(new_tensor));
      } else if (term->is<Constant>() || term->is<Variable>()) {
        new_product.append(1, term);
      } else {
        throw Exception("Invalid Expr type in symmetrize_expr: " +
                        term->type_name());
      }
    }

    result->append(ex<Product>(new_product));
  }

  return result;
}

ExprPtr symmetrize_expr(const ExprPtr& expression) {
  // an antisymmetrizer in a factor that is a sum is a factor of terms only
  // once the products of sums are expanded
  ExprPtr expr = expanded(expression);

  if (expr->is<Constant>() || expr->is<Variable>() || expr->is<Tensor>())
    return expr;

  if (expr->is<Product>())
    return symmetrize_expr(expr.as_shared_ptr<Product>());
  else if (expr->is<Sum>()) {
    require_common_antisymmetrizer(expr->as<Sum>(), "symmetrize_expr");
    auto result = std::make_shared<Sum>();
    for (auto&& summand : *expr) {
      result->append(symmetrize_expr(summand));
    }
    return result;
  } else {
    throw Exception("Invalid Expr type in symmetrize_expr: " +
                    expr->type_name());
  }
}

ExprPtr expand_A_op(const ExprPtr& expression) {
  // an antisymmetrizer in a factor that is a sum is a factor of terms only
  // once the products of sums are expanded
  ExprPtr expr = expanded(expression);

  if (expr->is<Constant>() || expr->is<Variable>() || expr->is<Tensor>())
    return expr;

  if (expr->is<Product>())
    return expand_A_op(expr.as_shared_ptr<Product>());
  else if (expr->is<Sum>()) {
    require_common_antisymmetrizer(expr->as<Sum>(), "expand_A_op");
    auto result = std::make_shared<Sum>();
    for (auto&& summand : *expr) {
      result->append(expand_A_op(summand));
    }
    return result;
  }

  throw Exception("Invalid Expr type in expand_A_op: " + expr->type_name());
}

container::svector<container::map<Index, Index>> P_maps(const Tensor& P) {
  SEQUANT_ASSERT(P.label() == reserved::transposition_label());

  // Return pair-wise replacements
  // P_ij -> {{i,j},{j,i}}
  // P_ijkl \equiv P_ij P_kl -> {{i,j},{j,i},{k,l},{l,k}}
  // P_ij^ab \equiv P_ij P^ab -> {{i,j},{j,i},{a,b},{b,a}}
  SEQUANT_ASSERT(P.bra_rank() % 2 == 0 && P.ket_rank() % 2 == 0);
  container::map<Index, Index> idx_rep;
  auto indices = P.const_braket_indices();
  for (auto it = indices.begin(); it != indices.end(); ranges::advance(it, 2)) {
    auto& idx1 = *it;
    auto it_next = it;
    ++it_next;
    SEQUANT_ASSERT(it_next != indices.end());
    auto& idx2 = *it_next;
    idx_rep.emplace(idx1, idx2);
    idx_rep.emplace(idx2, idx1);
  }

  SEQUANT_ASSERT(idx_rep.size() == (P.bra_net_rank() + P.ket_net_rank()));
  return container::svector<container::map<Index, Index>>{idx_rep};
}

ExprPtr expand_P_op(const ProductPtr& product) {
  bool has_P_operator = false;

  // Check P and build a replacement map
  // Assuming a product can have multiple P operators
  container::svector<container::map<Index, Index>> map_list;
  for (auto& term : product) {
    if (term->is<Tensor>()) {
      const auto& P = term->as<Tensor>();
      if ((P.label() == reserved::transposition_label()) &&
          (P.bra_rank() > 1 || (P.ket_rank() > 1))) {
        has_P_operator = true;
        auto map = P_maps(P);
        enforce_label_permutations(*product, P, [&] { return map; });
        map_list.insert(map_list.end(), map.begin(), map.end());
      } else if ((P.label() == reserved::transposition_label()) &&
                 (P.bra_rank() == 1 && (P.ket_rank() == 1))) {
        return remove_tensor(product, reserved::transposition_label());
      }
    }
  }

  if (!has_P_operator) return product;

  auto result = std::make_shared<Sum>();
  const auto temp_product =
      remove_tensor(product, reserved::transposition_label());
  for (auto&& map : map_list) {
    result->append(transform_expr(temp_product, map));
  }

  return result;
}

ExprPtr expand_P_op(const ExprPtr& expr) {
  if (expr->is<Constant>() || expr->is<Variable>() || expr->is<Tensor>())
    return expr;
  else if (expr->is<Product>())
    return expand_P_op(expr.as_shared_ptr<Product>());
  else if (expr->is<Sum>()) {
    auto result = std::make_shared<Sum>();
    for (auto& summand : *expr) {
      result->append(expand_P_op(summand));
    }
    return result;
  } else {
    throw Exception("Invalid Expr type in expand_P_op: " + expr->type_name());
  }
}

container::svector<container::map<Index, Index>> S_replacement_maps(
    const Tensor& S) {
  SEQUANT_ASSERT(S.label() == reserved::symm_label());
  SEQUANT_ASSERT(S.bra_rank() > 1);
  SEQUANT_ASSERT(S.bra().size() == S.ket().size());
  container::svector<int> int_list(S.bra().size());
  std::iota(std::begin(int_list), std::end(int_list), 0);

  container::svector<container::map<Index, Index>> maps;
  do {
    container::map<Index, Index> map;
    auto S_bra_ptr = S.bra().begin();
    auto S_ket_ptr = S.ket().begin();
    for (auto&& i : int_list) {
      map.emplace(*S_bra_ptr, S.bra()[i]);
      ++S_bra_ptr;
      map.emplace(*S_ket_ptr, S.ket()[i]);
      ++S_ket_ptr;
    }
    maps.push_back(map);
  } while (std::next_permutation(int_list.begin(), int_list.end()));

  return maps;
}

ExprPtr S_maps(const ExprPtr& expr) {
  if (expr->is<Constant>() || expr->is<Variable>() || expr->is<Tensor>())
    return expr;

  auto result = std::make_shared<Sum>();

  // Check if S operator is present
  if (!has_tensor(expr, reserved::symm_label())) return expr;

  // Lambda for applying S on products
  auto expand_S_product = [](const ProductPtr& product) -> ExprPtr {
    // check if S is present
    if (!has_tensor(product, reserved::symm_label())) return product;

    container::svector<container::map<Index, Index>> maps;
    // supports arbitrary sequence and variables
    std::size_t S_tensor_rank;
    for (auto&& factor : product->factors()) {
      if (factor->is<Tensor>() &&
          factor->as<Tensor>().label() == reserved::symm_label()) {
        auto factor_as_tensor = factor.as<Tensor>();
        S_tensor_rank = factor_as_tensor.ket_rank();
        maps = S_replacement_maps(factor_as_tensor);
        enforce_label_permutations(*product, factor_as_tensor,
                                   [&] { return maps; });
        break;
      }
    }
    SEQUANT_ASSERT(!maps.empty());
    const auto nf = rational{1, factorial(S_tensor_rank)};

    Sum sum{};
    for (auto&& map : maps) {
      ProductPtr new_product = std::make_shared<Product>();
      new_product->scale(product->scalar() * nf);
      auto temp_product = remove_tensor(product, reserved::symm_label())
                              .as_shared_ptr<Product>();
      for (auto&& term : temp_product) {
        if (term->is<Tensor>()) {
          auto new_tensor = term->as<Tensor>();
          new_tensor.transform_indices(map);
          new_product->append(1, ex<Tensor>(new_tensor));
        } else {
          new_product->append(1, term);
        }
      }
      sum.append(new_product);
    }
    ExprPtr result = std::make_shared<Sum>(sum);
    return result;
  };

  if (expr->is<Product>()) {
    result->append(expand_S_product(expr.as_shared_ptr<Product>()));
  } else if (expr->is<Sum>()) {
    for (auto&& term : *expr) {
      if (term->is<Product>()) {
        result->append(expand_S_product(term.as_shared_ptr<Product>()));
      } else if (term->is<Tensor>() || term->is<Constant>() ||
                 expr->is<Variable>()) {
        result->append(term);
      }
    }
  }

  return result;
}

template <detail::index_group_range IdxGroups>
ExprPtr closed_shell_spintrace_impl(const ExprPtr& expression,
                                    IdxGroups&& ext_index_groups,
                                    bool full_expansion) {
  // Symmetrize and expression
  // Partially expand the antisymmetrizer and write it in terms of S operator.
  // See symmetrize_expr(expr) function for implementation details. We want an
  // expression with non-symmetric tensors, hence we are partially expanding the
  // antisymmetrizer (A) and fully expanding the anti-symmetric tensors to
  // non-symmetric.
  // full_expansion: it fully expands the antisymmetrizer directly (can be used
  // for v2 eqs, however it is not an optimized way).
  ExprPtr expr = expanded(expression);

  if (has_tensor(expr, reserved::antisymm_label())) {
    if (full_expansion) {
      expr = expand_A_op(expr);
    } else {
      expr = symmetrize_expr(expr);
    }
  }

  expr = expand_antisymm(expr);

  simplify(expr);  // full simplify to combine terms before count_cycles

  // Lambda for spin-tracing a product term
  // For closed-shell case, a spin-traced result is a product term scaled by
  // 2^{n_cycles}, where n_cycles are counted by the lambda function described
  // above. For every product term, the bra indices on all tensors are merged
  // into a single list, so are the ket indices. External indices are
  // substituted with either one of the index (because the two vectors should be
  // permutations of each other to count cycles). All tensors must be nonsymm.
  auto trace_product = [&ext_index_groups](const Product& product) {
    // Remove S if present in a product
    Product temp_product{};
    temp_product.scale(product.scalar());
    const auto& factors = product.factors();
    auto is_symm_tensor = [](const auto& factor) {
      return factor->template is<Tensor>() &&
             factor->template as<Tensor>().label() == reserved::symm_label();
    };

    if (std::ranges::any_of(factors, is_symm_tensor)) {
      for (auto&& factor : factors) {
        if (!is_symm_tensor(factor)) {
          temp_product.append(1, factor, Product::Flatten::No);
        }
      }
    } else {
      temp_product = product;
    }

    const bool collect_symmetrizer_indices = ext_index_groups.empty();

    auto get_ket_indices = [&](const Product& prod) {
      container::svector<Index> ket_idx;
      for (auto&& t : prod) {
        if (t->is<Tensor>() &&
            (collect_symmetrizer_indices ||
             (t->as<Tensor>().label() != reserved::antisymm_label() &&
              t->as<Tensor>().label() != reserved::symm_label()))) {
          const Tensor& tensor = t->as<Tensor>();
          ket_idx.insert(ket_idx.end(), tensor.ket().begin(),
                         tensor.ket().end());
        }
      }
      return ket_idx;
    };
    auto product_kets = get_ket_indices(temp_product);

    auto get_bra_indices = [&](const Product& prod) {
      container::svector<Index> bra_idx;
      for (auto&& t : prod) {
        if (t->is<Tensor>() &&
            (collect_symmetrizer_indices ||
             (t->as<Tensor>().label() != reserved::antisymm_label() &&
              t->as<Tensor>().label() != reserved::symm_label()))) {
          const Tensor& tensor = t->as<Tensor>();
          bra_idx.insert(bra_idx.end(), tensor.bra().begin(),
                         tensor.bra().end());
        }
      }
      return bra_idx;
    };
    auto product_bras = get_bra_indices(temp_product);

    auto substitute_ext_idx = [&product_bras,
                               &product_kets](const auto& idx_pair) {
      SEQUANT_ASSERT(idx_pair.size() == 2);
      const auto& what = get_bra_idx(idx_pair);
      const auto& with = get_ket_idx(idx_pair);
      std::replace(product_bras.begin(), product_bras.end(), what, with);
      std::replace(product_kets.begin(), product_kets.end(), what, with);
    };

    // Substitute indices from external index list
    ranges::for_each(ext_index_groups, substitute_ext_idx);

    auto n_cycles = count_cycles(product_kets, product_bras);

    auto result = std::make_shared<Product>(product);
    result->scale(pow2(n_cycles));
    return result;
  };

  if (expr->is<Constant>() || expr->is<Variable>())
    return expr;
  else if (expr->is<Tensor>())
    return trace_product(
        (ex<Constant>(1) * expr)->as<Product>());  // expand_all(expr);
  else if (expr->is<Product>())
    return trace_product(expr->as<Product>());
  else if (expr->is<Sum>()) {
    auto result = std::make_shared<Sum>();
    for (auto&& summand : *expr) {
      if (summand->is<Product>()) {
        result->append(trace_product(summand->as<Product>()));
      } else if (summand->is<Tensor>()) {
        result->append(
            trace_product((ex<Constant>(1) * summand)->as<Product>()));
      } else {
        SEQUANT_ASSERT(summand->is<Constant>() || summand->is<Variable>());
        result->append(summand);
      }
    }
    return result;
  } else {
    throw Exception("Invalid Expr type in closed_shell_spintrace: " +
                    expr->type_name());
  }
}

ExprPtr closed_shell_spintrace(
    const ExprPtr& expression,
    const container::svector<container::svector<SlottedIndex>>&
        ext_index_groups,
    bool full_expansion) {
  return closed_shell_spintrace_impl(
      expression, as_view_of_index_groups(ext_index_groups), full_expansion);
}

ExprPtr closed_shell_spintrace(const ExprPtr& expression, EmptyInitializerList,
                               bool full_expansion) {
  return closed_shell_spintrace_impl(
      expression, container::svector<container::svector<Index>>{},
      full_expansion);
}

ExprPtr closed_shell_spintrace(
    const ExprPtr& expression,
    const container::svector<container::svector<Index>>& ext_index_groups,
    bool full_expansion) {
  return closed_shell_spintrace_impl(expression, ext_index_groups,
                                     full_expansion);
}

container::svector<ResultExpr> closed_shell_spintrace(const ResultExpr& expr,
                                                      bool full_expansion) {
  using TraceFunction = ExprPtr (*)(
      const ExprPtr&,
      const container::svector<container::svector<SlottedIndex>>&, bool);

  return detail::wrap_trace<container::svector<ResultExpr>>(
      expr, static_cast<TraceFunction>(&closed_shell_spintrace),
      full_expansion);
}

ExprPtr closed_shell_CC_spintrace_v1(ExprPtr const& expression,
                                     ClosedShellCCSpintraceOptions options) {
  SEQUANT_ASSERT(options.method == BiorthogonalizationMethod::V1);
  // an antisymmetrizer in a factor that is a sum is a factor of terms only
  // once the products of sums are expanded
  ExprPtr expr = expanded(expression);
  if (expr->is<Sum>())
    require_common_antisymmetrizer(expr->as<Sum>(),
                                   "closed_shell_CC_spintrace");
  using ranges::views::transform;

  auto const ext_idxs = external_indices(expr);
  auto st_expr = options.naive_spintrace
                     ? spintrace(expr, ext_idxs)
                     : closed_shell_spintrace(expr, ext_idxs);
  canonicalize(st_expr);

  if (!ext_idxs.empty()) {
    // Biorthogonal transformation without factoring out NNS projector
    st_expr = biorthogonal_transform_pre_nnsproject(st_expr, ext_idxs, false);
  }
  simplify(st_expr);

  return st_expr;
}

ExprPtr detail::closed_shell_CC_spintrace_v2_via_biorthogonalization(
    ExprPtr const& expression, ClosedShellCCSpintraceOptions options) {
  SEQUANT_ASSERT(options.method == BiorthogonalizationMethod::V2);
  // an antisymmetrizer in a factor that is a sum is a factor of terms only
  // once the products of sums are expanded
  ExprPtr expr = expanded(expression);
  if (expr->is<Sum>())
    require_common_antisymmetrizer(expr->as<Sum>(),
                                   "closed_shell_CC_spintrace");
  using ranges::views::transform;
  auto const ext_idxs = external_indices(expr);
  ExprPtr st_expr;
  if (expr->is<Sum>()) {
    // Canonicalize and merge each traced contribution before retaining the
    // next one, so equivalent terms do not accumulate across input summands.
    st_expr = transform_sum_expr(
        *expr,
        [&](const ExprPtr& term) {
          auto contribution = options.naive_spintrace
                                  ? spintrace(term, ext_idxs)
                                  : closed_shell_spintrace(term, ext_idxs);
          return canonicalize(std::move(contribution));
        },
        {.canonicalize = false});
  } else {
    st_expr = options.naive_spintrace ? spintrace(expr, ext_idxs)
                                      : closed_shell_spintrace(expr, ext_idxs);
  }
  canonicalize(st_expr);

  if (!ext_idxs.empty()) {
    // Biorthogonal transformation with factoring out NNS projector
    st_expr = biorthogonal_transform_pre_nnsproject(st_expr, ext_idxs);
  }

  simplify(st_expr);
  // std::wcout << "final eqs after symm: "
  //            << sequant::to_latex_align(
  //                   sequant::ex<sequant::Sum>(
  //                       sequant::opt::reorder(st_expr->as<sequant::Sum>())),
  //                   0, 4)
  //            << std::endl;

  return st_expr;
}

namespace {

/// The fermion lines of a product of tensors that have no bra or ket
/// antisymmetry: column `c` of a tensor joins its `c`-th bra and ket indices,
/// a dummy index joins 2 columns, and an external index ends a line.
struct FermionLines {
  /// `end[n]` is the ordinal of the external column at whose bra index the
  /// line from the ket index of external column `n` ends
  container::svector<std::size_t> end;
  /// the number of closed lines
  std::size_t nloops = 0;
};

/// @param product a product of tensors without bra or ket antisymmetry (and,
///        optionally, scalars)
/// @param ext_bra,ext_ket the bra and ket indices of the external columns
/// @throw Exception if @p product is not composed of fermion lines that either
///        close or join the ket index of one external column to the bra index
///        of another (or same)
FermionLines trace_fermion_lines(const Product& product,
                                 const container::svector<Index>& ext_bra,
                                 const container::svector<Index>& ext_ket) {
  const std::string caller = "closed_shell_CC_spintrace (V2): ";
  using Edge = std::pair<Index, Index>;
  container::svector<Edge> edges;
  for (auto&& factor : product.factors()) {
    if (!factor->is<Tensor>()) {
      if (factor->is<Constant>() || factor->is<Variable>()) continue;
      throw Exception(caller + "unsupported factor " +
                      toUtf8(serialize(*factor)));
    }
    const Tensor& tensor = factor->as<Tensor>();
    if (tensor.bra_rank() != tensor.ket_rank())
      throw Exception(caller + "tensor " + toUtf8(serialize(tensor)) +
                      " has different numbers of bra and ket indices");
    for (std::size_t c = 0; c != tensor.bra_rank(); ++c)
      edges.emplace_back(tensor.bra()[c], tensor.ket()[c]);
  }

  // the (at most 2) edges that each index ends
  container::map<Index, container::svector<std::size_t>> edges_of;
  for (std::size_t e = 0; e != edges.size(); ++e) {
    edges_of[edges[e].first].push_back(e);
    edges_of[edges[e].second].push_back(e);
  }
  auto is_external = [&](const Index& idx) {
    return ranges::contains(ext_bra, idx) || ranges::contains(ext_ket, idx);
  };
  for (auto&& [idx, es] : edges_of) {
    if (es.size() != (is_external(idx) ? 1 : 2))
      throw Exception(caller + "index " + toUtf8(idx.full_label()) + " is in " +
                      std::to_string(es.size()) + " bra/ket slots of " +
                      toUtf8(serialize(product)));
  }

  container::svector<bool> visited(edges.size(), false);
  auto other_end = [&](std::size_t e, const Index& idx) -> const Index& {
    return edges[e].first == idx ? edges[e].second : edges[e].first;
  };
  // @return the edge that continues, past \p idx, the line that arrived at it
  // by edge \p e
  auto next_edge = [&](std::size_t e, const Index& idx) {
    const auto& es = edges_of.at(idx);
    return es[0] == e ? es[1] : es[0];
  };

  FermionLines lines;
  lines.end.reserve(ext_ket.size());
  for (auto&& start : ext_ket) {
    auto it = edges_of.find(start);
    if (it == edges_of.end())
      throw Exception(caller + "external index " + toUtf8(start.full_label()) +
                      " is missing from " + toUtf8(serialize(product)));
    std::size_t e = it->second.front();
    const Index* idx = &start;
    while (true) {
      visited[e] = true;
      idx = &other_end(e, *idx);
      if (edges_of.at(*idx).size() == 1) break;  // reached an external index
      e = next_edge(e, *idx);
    }
    const auto end = ranges::find(ext_bra, *idx);
    if (end == ext_bra.end())
      throw Exception(caller + "the fermion line from " +
                      toUtf8(start.full_label()) + " ends at " +
                      toUtf8(idx->full_label()) +
                      ", which is not the index of the opposite kind of an "
                      "external column, in " +
                      toUtf8(serialize(product)));
    lines.end.push_back(end - ext_bra.begin());
  }

  // the rest are closed
  for (std::size_t e0 = 0; e0 != edges.size(); ++e0) {
    if (visited[e0]) continue;
    std::size_t e = e0;
    const Index* idx = &edges[e0].second;
    visited[e] = true;
    while (*idx != edges[e0].first) {
      e = next_edge(e, *idx);
      if (visited[e])
        throw Exception(caller +
                        "an external index is in no external "
                        "column in " +
                        toUtf8(serialize(product)));
      visited[e] = true;
      idx = &other_end(e, *idx);
    }
    ++lines.nloops;
  }
  return lines;
}

}  // namespace

ExprPtr closed_shell_CC_spintrace_v2(
    ExprPtr const& expression,
    [[maybe_unused]] ClosedShellCCSpintraceOptions options) {
  SEQUANT_ASSERT(options.method == BiorthogonalizationMethod::V2);
  const std::string caller = "closed_shell_CC_spintrace (V2): ";
  // an antisymmetrizer in a factor that is a sum is a factor of terms only
  // once the products of sums are expanded
  ExprPtr expr = expanded(expression);
  if (expr->is<Sum>())
    require_common_antisymmetrizer(expr->as<Sum>(),
                                   "closed_shell_CC_spintrace");

  auto const ext_idxs = external_indices(expr);
  const std::size_t next = ext_idxs.size();
  container::svector<Index> ext_bra, ext_ket;
  for (auto&& group : ext_idxs) {
    if (group.size() != 2 || ranges::any_of(group, [](const SlottedIndex& idx) {
          return idx.slot_type() == SlotType::Aux;
        }))
      throw Exception(caller +
                      "every external index must be paired with an external "
                      "index of the opposite (bra/ket) kind");
    ext_bra.push_back(get_bra_idx(group));
    ext_ket.push_back(get_ket_idx(group));
  }

  auto result = std::make_shared<Sum>();
  auto trace_term = [&](const ExprPtr& term) {
    if (term->is<Constant>() || term->is<Variable>()) {
      if (next != 0)
        throw Exception(caller + "a scalar term in a tensor expression");
      result->append(term);
      return;
    }
    ProductPtr product =
        term->is<Product>() ? term.as_shared_ptr<Product>()
                            : (ex<Constant>(1) * term).as_shared_ptr<Product>();
    if (has_tensor(product, reserved::symm_label()))
      throw Exception(caller + "a term with a symmetrizer is not supported");
    const Tensor* A = antisymmetrizer(*product, "closed_shell_CC_spintrace");
    const bool has_A = A != nullptr;
    // the terms traced below are terms of the expansion of the antisymmetrizer
    if (has_A)
      enforce_label_permutations(*product, *A, [&] { return A_maps(*A); });
    // the antisymmetrizer is what pairs the external indices into columns
    if (!has_A && next > 1)
      throw Exception(caller + "a term with " + std::to_string(next) +
                      " external columns must include the antisymmetrizer");
    ExprPtr core =
        has_A ? remove_tensor(product, reserved::antisymm_label()) : product;
    core = expanded(expand_antisymm(core));

    auto trace_product = [&](const ExprPtr& summand) {
      if (summand->is<Constant>() && summand->is_zero()) return;
      ProductPtr p = summand->is<Product>()
                         ? summand.as_shared_ptr<Product>()
                         : (ex<Constant>(1) * summand).as_shared_ptr<Product>();
      const auto lines = trace_fermion_lines(*p, ext_bra, ext_ket);
      // relabel the external bra indices so that the line from the ket index
      // of each external column ends at its bra index
      container::map<Index, Index> replacements;
      int parity = 1;
      for (std::size_t n = 0; n != next; ++n) {
        if (lines.end[n] != n)
          replacements.emplace(ext_bra[lines.end[n]], ext_bra[n]);
        for (std::size_t m = n + 1; m != next; ++m)
          if (lines.end[n] > lines.end[m]) parity = -parity;
      }
      result->append(transform_expr(
          p, replacements,
          rational{parity * static_cast<std::int64_t>(pow2(lines.nloops))}));
    };
    if (core->is<Sum>())
      for (auto&& summand : *core) trace_product(summand);
    else
      trace_product(core);
  };
  if (expr->is<Sum>())
    for (auto&& term : *expr) trace_term(term);
  else
    trace_term(expr);

  ExprPtr st_expr = result;
  simplify(st_expr);

  if (next != 0) {
    // the antisymmetrizer of n columns, normalized to be idempotent, includes
    // n! permutations, each with weight 1/(n!)^2, that send a term to a
    // column permutation of the above; the symmetrizer includes the average
    // over the column permutations
    ExprPtr S_tensor = make_symmetrizer(bra(ext_ket), ket(ext_bra));
    st_expr = ex<Constant>(rational{1, factorial(next)}) * S_tensor * st_expr;
    simplify(st_expr);
  }

  return st_expr;
}

ExprPtr closed_shell_CC_spintrace(ExprPtr const& expr,
                                  ClosedShellCCSpintraceOptions options) {
  switch (options.method) {
    case BiorthogonalizationMethod::V1:
      return closed_shell_CC_spintrace_v1(expr, options);
    case BiorthogonalizationMethod::V2:
      return closed_shell_CC_spintrace_v2(expr, options);
  }

  SEQUANT_UNREACHABLE;
}

Tensor swap_spin(const Tensor& t) {
  // the index in the opposite spin state, with the spin of each protoindex
  // flipped; an index (or protoindex) without a spin is left as is
  auto spin_flipped_idx = [](const Index& idx) {
    if (!idx.nonnull()) return idx;
    return detail::spincase_with_proto_indices(idx, [](const Index& i) {
      // N.B. not to_spin, which rejects a space without spin bits
      switch (static_cast<mbpt::Spin>(i.space().qns().to_int32() &
                                      mask_v<mbpt::Spin>)) {
        case mbpt::Spin::alpha:
          return make_spinbeta(i);
        case mbpt::Spin::beta:
          return make_spinalpha(i);
        default:
          return i;
      }
    });
  };
  auto spin_flipped = [&](const auto& indices) {
    return indices | ranges::views::transform(spin_flipped_idx) |
           ranges::to<container::svector<Index>>;
  };

  return {t.label(), bra(spin_flipped(t.bra())), ket(spin_flipped(t.ket())),
          aux(spin_flipped(t.aux())),
          TensorSymmetries{.perm = t.symmetry(),
                           .braket = t.braket_symmetry(),
                           .column = t.column_symmetry(),
                           .variance = t.slot_variances()}};
}

ExprPtr swap_spin(const ExprPtr& expr) {
  if (expr->is<Constant>() || expr->is<Variable>()) return expr;

  auto swap_tensor = [](const Tensor& t) { return ex<Tensor>(swap_spin(t)); };

  auto swap_product = [&swap_tensor](const Product& p) {
    Product result{};
    result.scale(p.scalar());
    for (auto& t : p) {
      if (t->is<Tensor>()) {
        result.append(1, swap_tensor(t->as<Tensor>()), Product::Flatten::No);
      } else if (t->is<Constant>() || t->is<Variable>()) {
        result.append(1, t, Product::Flatten::No);
      } else {
        throw Exception("Invalid Expr type in swap_spin::swap_product: " +
                        t->type_name());
      }
    }
    return ex<Product>(result);
  };

  if (expr->is<Tensor>())
    return swap_tensor(expr->as<Tensor>());
  else if (expr->is<Product>())
    return swap_product(expr->as<Product>());
  else if (expr->is<Sum>()) {
    Sum result;
    for (auto& term : *expr) {
      result.append(swap_spin(term));
    }
    return ex<Sum>(result);
  } else {
    throw Exception("Invalid Expr type in swap_spin: " + expr->type_name());
  }
}

ExprPtr merge_tensors(const Tensor& O1, const Tensor& O2) {
  SEQUANT_ASSERT(O1.label() == O2.label());
  SEQUANT_ASSERT(O1.symmetry() == O2.symmetry());
  auto b = ranges::views::concat(O1.bra(), O2.bra());
  auto k = ranges::views::concat(O1.ket(), O2.ket());
  auto a = ranges::views::concat(O1.aux(), O2.aux());
  // preserve O1's braket and column symmetry, not just its perm symmetry: all
  // three take part in the tensor hash. Forward the braket symmetry itself
  // rather than the Hermiticity back-filled from it -- re-deriving would flip
  // an explicitly pinned Conjugate to Symm over a real field, the same
  // corruption v1/ast_conversions.hpp declines to risk. The cost is only the
  // AntiHermitian preimage, which is outside the hash and derives to the same
  // braket-Nonsymm anyway.
  const SlotVariances variances =
      O1.slot_variances().specified() || O2.slot_variances().specified()
          ? variances_of_indices(ranges::views::concat(O1.slots(), O2.slots()),
                                 b, k, a)
          : SlotVariances{};
  return ex<Tensor>(Tensor(O1.label(), bra(b), ket(k), aux(a),
                           TensorSymmetries{.perm = O1.symmetry(),
                                            .braket = O1.braket_symmetry(),
                                            .column = O1.column_symmetry(),
                                            .variance = variances}));
}

std::vector<ExprPtr> open_shell_A_op(const Tensor& A) {
  SEQUANT_ASSERT(A.label() == reserved::antisymm_label());
  SEQUANT_ASSERT(A.bra_rank() == A.ket_rank());
  auto rank = A.bra_rank();

  std::vector<ExprPtr> result(rank + 1);
  result.at(0) = ex<Constant>(1);
  result.at(rank) = ex<Constant>(1);

  for (std::size_t i = 1; i < rank; ++i) {
    // the first rank - i particles are alpha, the rest are beta
    container::map<Index, Index> spincases;
    for (std::size_t p = 0; p != rank; ++p) {
      for (const Index& idx : {A.bra().at(p), A.ket().at(p)})
        spincases.emplace(
            idx, p < rank - i ? make_spinalpha(idx) : make_spinbeta(idx));
    }
    spincases = replace_proto_indices_of_images(spincases);
    auto spin_bra = A.bra();
    auto spin_ket = A.ket();
    for (auto& idx : ranges::views::concat(spin_bra, spin_ket))
      idx = spincases.at(idx);
    result.at(i) = ex<Tensor>(Tensor(reserved::antisymm_label(), spin_bra,
                                     spin_ket, A.aux(), Symmetry::Antisymm));
    // std::wcout << to_latex(result.at(i)) << " ";
  }
  // std::wcout << "\n" << std::endl;
  return result;
}

std::vector<ExprPtr> open_shell_P_op_vector(const Tensor& A) {
  SEQUANT_ASSERT(A.label() == reserved::antisymm_label());

  // N+1 spin-cases for corresponding residual
  std::vector<ExprPtr> result_vector(A.bra_rank() + 1);

  // List of indices
  const auto rank = A.bra_rank();
  container::svector<int> idx(rank);
  std::iota(idx.begin(), idx.end(), 0);

  // Anti-symmetrizer is preserved for all identical spin cases,
  // So return a constant
  result_vector.at(0) = ex<Constant>(1);     // all alpha
  result_vector.at(rank) = ex<Constant>(1);  // all beta

  // This loop generates all the remaining spin cases
  for (std::size_t i = 1; i < rank; ++i) {
    container::svector<int> alpha_spin(idx.begin(), idx.end() - i);
    container::svector<int> beta_spin(idx.end() - i, idx.end());

    container::svector<Tensor> P_bra_list, P_ket_list;
    for (auto& j : alpha_spin) {
      for (auto& k : beta_spin) {
        if (!alpha_spin.empty() && !beta_spin.empty()) {
          P_bra_list.emplace_back(Tensor(reserved::transposition_label(),
                                         bra{A.bra().at(j), A.bra().at(k)},
                                         ket{}, Symmetry::Symm));
          P_ket_list.emplace_back(Tensor(reserved::transposition_label(), bra{},
                                         ket{A.ket().at(j), A.ket().at(k)},
                                         Symmetry::Symm));
        }
      }
    }

    // The P4 terms
    if (alpha_spin.size() > 1 && beta_spin.size() > 1) {
      for (std::size_t a = 0; a != alpha_spin.size() - 1; ++a) {
        auto i1 = alpha_spin[a];
        for (std::size_t b = a + 1; b != alpha_spin.size(); ++b) {
          auto i2 = alpha_spin[b];
          for (std::size_t c = 0; c != beta_spin.size() - 1; ++c) {
            auto i3 = beta_spin[c];
            for (std::size_t d = c + 1; d != beta_spin.size(); ++d) {
              auto i4 = beta_spin[d];
              P_bra_list.emplace_back(
                  Tensor(reserved::transposition_label(),
                         bra{A.bra().at(i1), A.bra().at(i3), A.bra().at(i2),
                             A.bra().at(i4)},
                         ket{}, Symmetry::Symm));
              P_ket_list.emplace_back(
                  Tensor(reserved::transposition_label(), bra{},
                         ket{A.ket().at(i1), A.ket().at(i3), A.ket().at(i2),
                             A.ket().at(i4)},
                         Symmetry::Symm));
            }
          }
        }
      }
    }

    Sum bra_permutations{};
    bra_permutations.append(ex<Constant>(1));
    Sum ket_permutations{};
    ket_permutations.append(ex<Constant>(1));

    for (auto& p : P_bra_list) {
      int prefactor = (p.bra_rank() + p.ket_rank() == 4) ? 1 : -1;
      bra_permutations.append(ex<Constant>(prefactor) * ex<Tensor>(p));
    }

    for (auto& p : P_ket_list) {
      int prefactor = (p.bra_rank() + p.ket_rank() == 4) ? 1 : -1;
      ket_permutations.append(ex<Constant>(prefactor) * ex<Tensor>(p));
    }

    ExprPtr spin_case_result =
        ex<Sum>(bra_permutations) * ex<Sum>(ket_permutations) /
        (bra_permutations.size() * ket_permutations.size());
    expand(spin_case_result);

    // Merge P operators if it encounters alpha_spin product of operators
    for (auto& term : *spin_case_result) {
      if (term->is<Product>()) {
        const auto& P = term->as<Product>();
        const auto nfactors = P.factors().size();
        SEQUANT_ASSERT(
            nfactors <=
            2);  // constant, single P, or 2 P's (one for alpha, one for beta)
        if (nfactors == 2) {
          const auto scalar = P.scalar();
          auto P1 = P.factor(0)->as<Tensor>();
          auto P2 = P.factor(1)->as<Tensor>();
          term = ex<Constant>(scalar) * merge_tensors(P1, P2);
        }
      }
    }
    result_vector.at(i) = spin_case_result;
  }
  return result_vector;
}

template <detail::index_group_range IdxGroups>
std::vector<ExprPtr> open_shell_spintrace_impl(
    const ExprPtr& expr, IdxGroups&& ext_index_groups,
    const std::optional<std::size_t>& target_spin_case) {
  if (expr->is<Constant>() || expr->is<Variable>()) {
    return std::vector<ExprPtr>{expr};
  }

  // Expand 'A' operator and 'antisymm' tensors; the indices are collected
  // from the result, since simplify() renumbers the dummies
  auto expanded_expr = expand_A_op(expr);
  expand(expanded_expr);
  simplify(expanded_expr);

  // Grand index list contains both internal and external indices; the
  // external ones are added explicitly, since an input that simplifies to
  // zero uses none
  container::set<Index, Index::FullLabelCompare> grand_idxlist =
      get_used_indices<decltype(grand_idxlist),
                       SlotType::Bra | SlotType::Ket | SlotType::Proto>(
          expanded_expr);

  container::set<Index> ext_idxlist;
  for (const auto& idxgrp : ext_index_groups) {
    for (const Index& idx : idxgrp) ext_idxlist.insert(idx);
  }
  grand_idxlist.insert(ext_idxlist.begin(), ext_idxlist.end());

  container::set<Index> int_idxlist;
  for (auto&& gidx : grand_idxlist) {
    if (ext_idxlist.find(gidx) == ext_idxlist.end()) {
      int_idxlist.insert(gidx);
    }
  }

  using IndexGroup = container::svector<Index>;
  container::svector<IndexGroup> int_index_groups;
  for (auto&& i : int_idxlist) {
    int_index_groups.emplace_back(IndexGroup(1, i));
  }

  SEQUANT_ASSERT(grand_idxlist.size() ==
                 int_idxlist.size() + ext_idxlist.size());

  // make a spin-specific index, orientation is given by spin_bit: 0 =
  // spin-down/beta, 1 = spin-up/alpha
  auto make_spinspecific = [](const Index& idx, const long int& spin_bit) {
    return spin_bit == 0 ? make_spinalpha(idx) : make_spinbeta(idx);
  };

  // Generate index replacement maps
  auto spin_cases = [&make_spinspecific](
                        const container::svector<IndexGroup>& idx_group) {
    const auto ncases = pow2(idx_group.size());
    container::svector<container::map<Index, Index>> all_replacements(ncases);

    for (uint64_t i = 0; i != ncases; ++i) {
      container::map<Index, Index> idx_rep;
      for (size_t idxg = 0; idxg != idx_group.size(); ++idxg) {
        auto spin_bit = (i << (64 - idxg - 1)) >> 63;
        SEQUANT_ASSERT((spin_bit == 0) || (spin_bit == 1));
        for (auto& idx : idx_group[idxg]) {
          auto spin_idx = make_spinspecific(idx, spin_bit);
          idx_rep.emplace(idx, spin_idx);
        }
      }
      all_replacements[i] = idx_rep;
    }
    return all_replacements;
  };

  // External index replacement maps
  auto ext_spin_cases = [&make_spinspecific](const auto& idx_groups) {
    container::svector<container::map<Index, Index>> all_replacements;

    // container::svector<int> spins(idx_group.size(), 0);
    for (std::size_t i = 0; i <= idx_groups.size(); ++i) {
      container::svector<int> spins(idx_groups.size(), 0);
      std::fill(spins.end() - i, spins.end(), 1);

      container::map<Index, Index> idx_rep;
      for (std::size_t j = 0; j != idx_groups.size(); ++j) {
        for (const Index& idx : idx_groups[j]) {
          auto spin_idx = make_spinspecific(idx, spins[j]);
          idx_rep.emplace(idx, spin_idx);
        }
      }
      all_replacements.push_back(idx_rep);
    }
    return all_replacements;
  };

  // Internal and external index replacements are independent
  auto i_rep = spin_cases(int_index_groups);
  auto e_rep = ext_spin_cases(ext_index_groups);

  // For a single spin case, keep only the relevant spin case
  // PS: all alpha indexing start at 0
  if (target_spin_case) {
    auto external_replacement_map = e_rep.at(*target_spin_case);
    e_rep.clear();
    e_rep.push_back(external_replacement_map);
  }

  std::vector<ExprPtr> result{};

  // return true if a product is spin-symmetric
  auto spin_symm_product = [](const Product& product) {
    container::svector<Index> cBra, cKet;  // concat Bra and concat Ket
    for (auto& term : product) {
      if (term->is<Tensor>()) {
        auto tnsr = term->as<Tensor>();
        cBra.insert(cBra.end(), tnsr.bra().begin(), tnsr.bra().end());
        cKet.insert(cKet.end(), tnsr.ket().begin(), tnsr.ket().end());
      } else if (term->is<Product>() || term->is<Sum>()) {
        throw Exception(
            "Nested Product and Sum not supported in spin_symm_product");
      }
    }
    SEQUANT_ASSERT(cKet.size() == cBra.size());

    auto i_ket = cKet.begin();
    for (auto& b : cBra) {
      if (b.space().qns() != i_ket->space().qns()) return false;
      ++i_ket;
    }
    return true;
  };

  //
  // SPIN-TRACING algorithm begins here
  //

  // Loop over external index replacement maps
  for (auto& e : e_rep) {
    Sum e_result{};

    // Loop over internal index replacement maps
    for (auto& i : i_rep) {
      // Add spin labels, expand antisymmetric tensors. The labels of the
      // external and the internal indices are appended at once: appending
      // those of an index renames the protoindices of the others, which the
      // replacements of these would then not match
      auto replacements = e;
      replacements.insert(i.begin(), i.end());
      SEQUANT_ENFORCE(detail::spincases_proto_indices(replacements),
                      "open_shell_spintrace: an external index has a "
                      "protoindex that is not external");
      ExprPtr spin_expr_i = append_spin(
          expanded_expr, replace_proto_indices_of_images(replacements));
      spin_expr_i = expand_antisymm(spin_expr_i, true);
      expand(spin_expr_i);
      Sum i_result{};

      if (spin_expr_i->is<Tensor>() || spin_expr_i->is<Constant>() ||
          spin_expr_i->is<Variable>()) {
        e_result.append(spin_expr_i);
      } else if (spin_expr_i->is<Product>()) {
        if (spin_symm_product(spin_expr_i->as<Product>()))
          e_result.append(spin_expr_i);
      } else if (spin_expr_i->is<Sum>()) {
        for (auto& pr : *spin_expr_i) {
          if (pr->is<Product>()) {
            if (spin_symm_product(pr->as<Product>())) i_result.append(pr);
          } else if (pr->is<Tensor>()) {
            if (ms_conserving_columns(pr->as<Tensor>())) i_result.append(pr);
          } else if (pr->is<Constant>() || pr->is<Variable>()) {
            i_result.append(pr);
          } else
            throw Exception("Unknown ExprPtr type.");
        }
        e_result.append(std::make_shared<Sum>(i_result));
      }

    }  // loop over internal indices
    result.push_back(std::make_shared<Sum>(e_result));
  }  // loop over external indices

  if (target_spin_case) {
    SEQUANT_ASSERT(result.size() == 1 &&
                   "Spin-specific case must return one expression.");
  }

  // Canonicalize and simplify all expressions
  for (auto& expression : result) {
    canonicalize(expression);
    rapid_simplify(expression);
  }
  return result;
}

std::vector<ExprPtr> open_shell_spintrace(
    const ExprPtr& expr,
    const container::svector<container::svector<SlottedIndex>>&
        ext_index_groups,
    const std::optional<std::size_t>& target_spin_case) {
  return open_shell_spintrace_impl(
      expr, as_view_of_index_groups(ext_index_groups), target_spin_case);
}

std::vector<ExprPtr> open_shell_spintrace(
    const ExprPtr& expr, EmptyInitializerList,
    const std::optional<std::size_t>& target_spin_case) {
  return open_shell_spintrace_impl(
      expr, container::svector<container::svector<Index>>{}, target_spin_case);
}

std::vector<ExprPtr> open_shell_spintrace(
    const ExprPtr& expr,
    const container::svector<container::svector<Index>>& ext_index_groups,
    const std::optional<std::size_t>& target_spin_case) {
  return open_shell_spintrace_impl(expr, ext_index_groups, target_spin_case);
}

std::vector<ExprPtr> open_shell_CC_spintrace(const ExprPtr& expression) {
  // an antisymmetrizer in a factor that is a sum is a factor of terms only
  // once the products of sums are expanded
  ExprPtr expr = expanded(expression);
  if (expr->is<Constant>() || expr->is<Variable>()) return {expr};
  SEQUANT_ASSERT(expr->is<Sum>() || expr->is<Product>());
  if (expr->is<Sum>())
    require_common_antisymmetrizer(expr->as<Sum>(), "open_shell_CC_spintrace");
  else if (expr->is<Product>())
    (void)antisymmetrizer(expr->as<Product>(), "open_shell_CC_spintrace");
  // Pop the antisymmetrizer A off a copy of the leading term to detect and
  // retrieve it. Energy-like expressions (e.g. CC energy) have none.
  // The input is assumed homogeneous: either every term carries a leading
  // antisymmetrizer (residual) or none does (energy), so inspecting the
  // leading term alone suffices to classify the whole expression.
  ExprPtr leading_term =
      (expr->is<Sum>() ? expr->as<Sum>().summand(0) : expr).clone();
  const auto A_opt = pop_tensor(leading_term, reserved::antisymm_label());

  // Expressions without a leading antisymmetrizer (e.g. CC energy) collapse
  // to a single expression. They are spin-traced directly, but term-by-term.
  if (!A_opt) {
    auto trace_term = [](const ExprPtr& term) -> ExprPtr {
      if (term->is<Constant>() || term->is<Variable>()) return term;
      return open_shell_spintrace(term, {}).at(0);
    };
    const auto terms =
        expr.is<Sum>() ? expr->as<Sum>().summands() : Sum::summands_type{expr};
    auto result = ex<Sum>(terms | ranges::views::transform(trace_term));
    simplify(result);
    return {result};
  }

  const Tensor& A = A_opt.value()->as<Tensor>();
  size_t const i = A.rank();
  auto P_vec = open_shell_P_op_vector(A);
  auto A_vec = open_shell_A_op(A);
  SEQUANT_ASSERT(P_vec.size() == i + 1);
  std::vector<Sum> concat_terms(i + 1);
  [[maybe_unused]] size_t n_spin_orbital_term = 0;
  for (auto& product_term : expr.is<Sum>()
                                ? std::span{expr.as<Sum>().summands()}
                                : std::span{&expr, 1}) {
    auto term = remove_tensor(product_term.as_shared_ptr<Product>(),
                              reserved::antisymm_label());
    std::vector<ExprPtr> os_st(i + 1);

    // Apply the P operators on the product term without the A,
    // Expand the P operators and spin-trace the expression
    // Then apply A operator, canonicalize and remove A operator
    for (std::size_t s = 0; s != os_st.size(); ++s) {
      os_st.at(s) = P_vec.at(s) * term;
      expand(os_st.at(s));
      os_st.at(s) = expand_P_op(os_st.at(s));
      os_st.at(s) =
          open_shell_spintrace(os_st.at(s), external_indices(A), s).at(0);
      if (i > 2) {
        os_st.at(s) = A_vec.at(s) * os_st.at(s);
        simplify(os_st.at(s));
        os_st.at(s) = remove_tensor(os_st.at(s), reserved::antisymm_label());
      }
    }

    for (size_t j = 0; j != os_st.size(); ++j) {
      concat_terms.at(j).append(os_st.at(j));
    }
    ++n_spin_orbital_term;
  }

  // Combine spin-traced terms for the current residual
  std::vector<ExprPtr> expr_vec;
  for (auto& spin_case : concat_terms) {
    auto ptr = sequant::ex<Sum>(spin_case);
    expr_vec.push_back(ptr);
  }

  return expr_vec;
}

template <bool check_ext_indices, detail::index_group_range IdxGroups>
ExprPtr spintrace_impl(const ExprPtr& expression, IdxGroups&& ext_index_groups,
                       bool spinfree_index_spaces) {
  // Escape immediately if expression is a constant
  if (expression->is<Constant>() || expression->is<Variable>()) {
    return expression;
  }

  if constexpr (check_ext_indices && assert_enabled()) {
    // Verify that the number of external indices matches the number of indices
    // in ext_index_groups, UNLESS user overrode external definitions in default
    // context
    const auto& copts = get_default_context().canonicalization_options();
    if (!copts.has_value() || !copts->named_indices) {
      auto count_indices = [](const auto& range) {
        auto sizes = range | ranges::views::transform(
                                 [](const auto& list) { return list.size(); });
        return std::accumulate(sizes.begin(), sizes.end(),
                               static_cast<std::size_t>(0));
      };
      auto determined_externals = external_indices(expression);

      SEQUANT_ASSERT(count_indices(ext_index_groups) ==
                     count_indices(determined_externals));
    }
  }

  // This function must be used for tensors with spin-specific indices only. If
  // the spin-symmetry is conserved: the tensor is expanded; else: zero is
  // returned.
  auto spintrace_tensor = [](const Tensor& tensor) {
    return can_expand(tensor) ? expand_antisymm(tensor) : ex<Constant>(0);
  };

  // This function is used to spin-trace a product terms with spin-specific
  // indices. It checks if all tensors can be expanded and spintraces individual
  // tensors by call to the spin_trace_tensor lambda.
  auto spintrace_product =
      [&spintrace_tensor](const ProductPtr& product) -> ExprPtr {
    ProductPtr spin_product = std::make_shared<Product>();

    // Check if all tensors in this product can be expanded
    // If NOT all tensors can be expanded, return zero
    for (const ExprPtr& expr : product->factors()) {
      if (expr.is<Tensor>()) {
        if (!can_expand(expr.as<Tensor>())) {
          return ex<Constant>(0);
        }
      } else if (expr.is<Sum>() || expr.is<Product>()) {
        throw Exception(
            "Nested sums/products not supported in spin_trace_product");
      }
    }

    spin_product->scale(product->scalar());
    for (const ExprPtr& expr : product->factors()) {
      if (expr.is<Tensor>()) {
        spin_product->append(1, spintrace_tensor(expr.as<Tensor>()));
      } else if (expr.is<Variable>() || expr.is<Constant>()) {
        spin_product->append(1, expr.clone());
      } else {
        // Would need some sort of recursion but it is not clear how that would
        // interact with other code in here yet so prefer to error instead.
        throw Exception(
            "spin_trace_product: Nested products or sums inside of a Product "
            "not supported (yet)");
      }
    }

    ExprPtr result = spin_product;
    expand(result);
    rapid_simplify(result);
    return result;
  };

  // Most important lambda of this function
  auto trace_product = [&ext_index_groups, &spintrace_tensor,
                        &spintrace_product,
                        spinfree_index_spaces](const ProductPtr& product) {
    ExprPtr expr = product->clone();
    // List of all indices in the expression
    container::set<Index, Index::FullLabelCompare> grand_idxlist =
        get_used_indices<decltype(grand_idxlist),
                         SlotType::Bra | SlotType::Ket | SlotType::Proto>(expr);

    // List of external indices, i.e. indices that are not summed over Einstein
    // style (indices that are not repeated in an expression)
    container::set<Index> ext_idxlist;
    for (const auto& idxgrp : ext_index_groups) {
      for (const Index& idx : idxgrp) ext_idxlist.insert(idx);
    }

    // List of internal indices, i.e. indices that are contracted over
    container::set<Index> int_idxlist;
    for (auto&& gidx : grand_idxlist) {
      if (ext_idxlist.find(gidx) == ext_idxlist.end()) {
        int_idxlist.insert(gidx);
      }
    }

    // EFV: generate the grand list of index groups by concatenating list of
    // external index groups with the groups of internal indices (each
    // internal index = 1 group)
    // TODO some internal indices can be a priori placed in the same group, if
    // they refer to the same particle of a spin-free non-antisymmetrized Tensor
    //      so visit all Tensors in the expression and locate such groups of
    //      internal indices before placing the rest into separate groups
    using IndexGroup = container::svector<Index>;
    container::svector<IndexGroup> index_groups;
    for (auto&& i : int_idxlist) index_groups.emplace_back(IndexGroup(1, i));
    for (const auto& group : ext_index_groups) {
      IndexGroup target;
      target.reserve(group.size());
      for (const Index& current : group) {
        target.emplace_back(current);
      }
      index_groups.emplace_back(std::move(target));
    }

    // EFV: for each spincase (loop over integer from 0 to 2^n-1, n=#of index
    // groups)
    SEQUANT_ASSERT(index_groups.size() <= 64);
    const uint64_t nspincases = pow2(index_groups.size());

    auto result = std::make_shared<Sum>();
    for (uint64_t spincase_bitstr = 0; spincase_bitstr != nspincases;
         ++spincase_bitstr) {
      // EFV:  assign spin to each index group => make a replacement list
      container::map<Index, Index> index_replacements;

      uint64_t index_group_count = 0;
      for (auto&& index_group : index_groups) {
        auto spin_bit = (spincase_bitstr << (64 - index_group_count - 1)) >> 63;
        SEQUANT_ASSERT(spin_bit == 0 || spin_bit == 1);

        for (auto&& index : index_group) {
          index_replacements.emplace(index, spin_bit == 0
                                                ? make_spinalpha(index)
                                                : make_spinbeta(index));
        }
        ++index_group_count;
      }
      SEQUANT_ENFORCE(
          detail::spincases_proto_indices(index_replacements),
          "spintrace: an external index has a protoindex that is not external");

      // Append spin labels to indices in the expression
      auto spin_expr = append_spin(
          expr, replace_proto_indices_of_images(index_replacements));
      rapid_simplify(spin_expr);  // This call is required for Tensor case

      // NB: There are temporaries in the following code to enable
      // printing intermediate expressions.
      if (spin_expr->is<Tensor>()) {
        auto st_expr = spintrace_tensor(spin_expr->as<Tensor>());
        result->append(spinfree_index_spaces ? remove_spin(st_expr) : st_expr);
      } else if (spin_expr->is<Product>()) {
        ExprPtr st_expr = spintrace_product(spin_expr.as_shared_ptr<Product>());
        if (!st_expr->is<Constant>() || st_expr->as<Constant>().value() != 0) {
          result->append(spinfree_index_spaces ? remove_spin(st_expr)
                                               : st_expr);
        }
      } else if (spin_expr->is<Sum>()) {
        for (auto&& summand : *spin_expr) {
          Sum st_expr{};
          if (summand->is<Tensor>())
            st_expr.append(spintrace_tensor(summand->as<Tensor>()));
          else if (summand->is<Product>())
            st_expr.append(spintrace_product(summand.as_shared_ptr<Product>()));
          else {
            st_expr.append(summand);
          }
          auto st_expr_ptr = ex<Sum>(st_expr);
          result->append(spinfree_index_spaces ? remove_spin(st_expr_ptr)
                                               : st_expr_ptr);
        }
      } else {
        result->append(expr);
      }
    }  // Permutation FOR loop
    return result;
  };

  // Expand antisymmetrizer operator (A) if present in the expression
  ExprPtr expr = expanded(expression);

  if (has_tensor(expr, reserved::antisymm_label())) expr = expand_A_op(expr);

  if (expr->is<Tensor>()) expr = ex<Constant>(1) * expr;

  ExprPtr result;
  if (expr->is<Product>()) {
    result = trace_product(expr.as_shared_ptr<Product>());
  } else if (expr->is<Sum>()) {
    auto result_sum = std::make_shared<Sum>();
    for (auto&& term : *expr) {
      if (term->is<Product>())
        result_sum->append(trace_product(term.as_shared_ptr<Product>()));
      else if (term->is<Tensor>()) {
        auto term_as_product = ex<Constant>(1) * term;
        result_sum->append(
            trace_product(term_as_product.as_shared_ptr<Product>()));
      } else
        result_sum->append(term);
      result = result_sum;
    }
  } else {
    throw Exception("Invalid Expr type in spintrace: " + expr->type_name());
  }

  SEQUANT_ASSERT(result);

  simplify(result);

  return result;
}

ExprPtr spintrace(const ExprPtr& expression,
                  const container::svector<container::svector<SlottedIndex>>&
                      ext_index_groups,
                  bool spinfree_index_spaces) {
  return spintrace_impl<true>(expression,
                              as_view_of_index_groups(ext_index_groups),
                              spinfree_index_spaces);
}

ExprPtr spintrace(const ExprPtr& expression, EmptyInitializerList,
                  bool spinfree_index_spaces) {
  return spintrace_impl<true>(expression,
                              container::svector<container::svector<Index>>{},
                              spinfree_index_spaces);
}

ExprPtr spintrace(
    const ExprPtr& expression,
    const container::svector<container::svector<Index>>& ext_index_groups,
    bool spinfree_index_spaces) {
  return spintrace_impl<true>(expression, ext_index_groups,
                              spinfree_index_spaces);
}

ExprPtr resultexpr_spintrace_delegate(
    const ExprPtr& expression,
    const container::svector<container::svector<SlottedIndex>>&
        ext_index_groups,
    bool spinfree_index_spaces) {
  return spintrace_impl<false>(expression,
                               as_view_of_index_groups(ext_index_groups),
                               spinfree_index_spaces);
}

container::svector<ResultExpr> spintrace(const ResultExpr& expr,
                                         bool spinfree_index_spaces) {
  return detail::wrap_trace<container::svector<ResultExpr>>(
      expr, &resultexpr_spintrace_delegate, spinfree_index_spaces);
}

}  // namespace sequant::mbpt
