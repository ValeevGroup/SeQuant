//
// Created by Robert Adam on 2023-09-22
//

#ifndef SEQUANT_CORE_PARSE_AST_CONVERSIONS_HPP
#define SEQUANT_CORE_PARSE_AST_CONVERSIONS_HPP

#include <SeQuant/core/attr.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/density.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/expressions/tensor_power.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/io/serialization/v1/ast.hpp>
#include <SeQuant/core/op.hpp>
#include <SeQuant/core/reserved.hpp>
#include <SeQuant/core/space.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/string.hpp>

#include <boost/variant.hpp>

#include <range/v3/algorithm/contains.hpp>
#include <range/v3/algorithm/find.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <optional>
#include <string>
#include <tuple>
#include <type_traits>
#include <variant>

namespace sequant::io::serialization::v1::transform {

using DefaultSymmetries =
    std::tuple<Symmetry, std::variant<BraKetSymmetry, Hermiticity>,
               ColumnSymmetry>;

template <typename AST, typename PositionCache, typename Iterator>
std::tuple<std::size_t, std::size_t> get_pos(const AST &ast,
                                             const PositionCache &cache,
                                             const Iterator &begin) {
  const auto range = cache.position_of(ast);

  return {std::distance(begin, range.begin()),
          std::distance(range.begin(), range.end())};
}

/// @return @p x as an int64 if it is an integer within the range of int64
inline std::optional<std::int64_t> exact_int64(double x) {
  // casting a value outside [-2^63, 2^63) (or NaN) to int64 is undefined
  constexpr double bound = 9223372036854775808.0;  // 2^63
  if (!(x >= -bound && x < bound)) return std::nullopt;
  const auto i = static_cast<std::int64_t>(x);
  if (static_cast<double>(i) != x) return std::nullopt;
  return i;
}

/// @return the basis that @p label, with the optional explicit @p instance,
/// denotes; a label that names a basis instance takes no explicit instance
/// @throw IndexSpace::bad_key if @p label is not registered
/// @throw SerializationError if @p label names a basis instance and
/// @p instance is given
template <typename LabelAST, typename PositionCache, typename Iterator>
IndexBasis to_basis(const LabelAST &label_ast, const std::wstring &label,
                    const boost::optional<IndexBasis::instance_type> &instance,
                    const PositionCache &position_cache,
                    const Iterator &begin) {
  const auto registry = get_default_context().index_basis_registry();
  const IndexBasis &basis = registry->retrieve(label);
  if (!instance) return basis;
  if (basis.has_basis_instance()) {
    auto [offset, length] = get_pos(label_ast, position_cache, begin);
    throw SerializationError(
        offset, length,
        "label '" + toUtf8(label) +
            "' names a basis instance; an explicit ';N' is not allowed");
  }
  return registry->resolve(IndexBasis{basis.space(), *instance});
}

template <typename PositionCache, typename Iterator>
Index to_index(const io::serialization::v1::ast::Index &index,
               const PositionCache &position_cache, const Iterator &begin) {
  const io::serialization::v1::ast::IndexDomain no_domain;
  const auto &domain = index.domain ? *index.domain : no_domain;

  if (index.domain && domain.protoLabels.empty() && !domain.instance) {
    auto [offset, length] = get_pos(index.label, position_cache, begin);
    throw SerializationError(offset, length, "empty index domain");
  }

  container::vector<Index> protoIndices;
  protoIndices.reserve(domain.protoLabels.size());

  for (const io::serialization::v1::ast::ProtoLabel &current :
       domain.protoLabels) {
    try {
      Index proto(to_basis(current.label, current.label.label, current.instance,
                           position_cache, begin),
                  current.label.id);
      protoIndices.push_back(std::move(proto));
    } catch (const SerializationError &) {
      throw;
    } catch (const IndexSpace::bad_key &) {
      auto [offset, length] = get_pos(current.label, position_cache, begin);
      throw SerializationError(offset, length,
                               "Unknown index space '" +
                                   toUtf8(current.label.label) +
                                   "' in proto index specification");
    } catch (const Exception &e) {
      auto [offset, length] = get_pos(current.label, position_cache, begin);
      throw SerializationError(offset, length,
                               "Invalid index '" + toUtf8(current.label.label) +
                                   "_" + std::to_string(current.label.id) +
                                   ": " + e.what());
    }
  }

  try {
    Index idx(to_basis(index.label, index.label.label, domain.instance,
                       position_cache, begin),
              index.label.id, std::move(protoIndices));
    return idx;
  } catch (const SerializationError &) {
    throw;
  } catch (const IndexSpace::bad_key &e) {
    auto [offset, length] = get_pos(index.label, position_cache, begin);
    throw SerializationError(offset, length,
                             "Unknown index space '" +
                                 toUtf8(index.label.label) +
                                 "' in index specification");
  } catch (const Exception &e) {
    auto [offset, length] = get_pos(index.label, position_cache, begin);
    throw SerializationError(offset, length,
                             "Invalid index '" + toUtf8(index.label.label) +
                                 "_" + std::to_string(index.label.id) + ": " +
                                 e.what());
  }
}

template <typename PositionCache, typename Iterator>
std::tuple<container::vector<Index>, container::vector<Index>,
           container::vector<Index>>
make_indices(const io::serialization::v1::ast::IndexGroups &groups,
             const PositionCache &position_cache, const Iterator &begin) {
  container::vector<Index> braIndices;
  container::vector<Index> ketIndices;
  container::vector<Index> auxiliaries;
  container::vector<Index> auxIndices;

  static_assert(std::is_same_v<decltype(groups.bra), decltype(groups.ket)>,
                "Types for bra and ket indices must be equal for pointer "
                "aliasing to work");

  const auto *bra = &groups.bra;
  const auto *ket = &groups.ket;
  if (groups.reverse_bra_ket) {
    bra = &groups.ket;
    ket = &groups.bra;
  }

  braIndices.reserve(bra->size());
  ketIndices.reserve(ket->size());

  for (const io::serialization::v1::ast::Index &current : *bra) {
    braIndices.push_back(to_index(current, position_cache, begin));
  }
  for (const io::serialization::v1::ast::Index &current : *ket) {
    ketIndices.push_back(to_index(current, position_cache, begin));
  }
  for (const io::serialization::v1::ast::Index &current : groups.auxiliaries) {
    auxiliaries.push_back(to_index(current, position_cache, begin));
  }

  return {std::move(braIndices), std::move(ketIndices), std::move(auxiliaries)};
}

/// @return the variances of the slots that hold the indices of @p groups ,
/// as the variance marks of the indices give them
/// @throw SerializationError if an index is marked in a list of more slots
/// than a tensor can record the variances of
template <typename PositionCache, typename Iterator>
SlotVariances make_variances(
    const io::serialization::v1::ast::IndexGroups &groups,
    const PositionCache &position_cache, const Iterator &begin) {
  using io::serialization::v1::ast::Index;
  const auto to_list = [&](const std::vector<Index> &indices) {
    SlotVarianceList list;
    for (std::size_t slot = 0; slot != indices.size(); ++slot) {
      if (indices[slot].variance == Index::unmarked) continue;
      if (indices.size() > SlotVarianceList::max_size) {
        auto [offset, length] =
            get_pos(indices[slot].label, position_cache, begin);
        throw SerializationError(
            offset, length,
            "The variance of a slot can be given only if the tensor has at "
            "most " +
                std::to_string(SlotVarianceList::max_size) +
                " bra, ket or aux slots");
      }
      list.set(slot, indices[slot].variance == Index::contravariant
                         ? SlotVariance::Contravariant
                         : SlotVariance::Covariant);
    }
    return list;
  };
  return {.bra = to_list(groups.reverse_bra_ket ? groups.ket : groups.bra),
          .ket = to_list(groups.reverse_bra_ket ? groups.bra : groups.ket),
          .aux = to_list(groups.auxiliaries)};
}

/// @return the creators or annihilators (as @p action says) that hold
/// @p indices , in order, with @p variances
template <Statistics S, typename Indices>
container::svector<Op<S>> make_ops(Indices &&indices, Action action,
                                   const SlotVarianceList &variances) {
  container::svector<Op<S>> ops;
  std::size_t slot = 0;
  for (auto &index : indices)
    ops.emplace_back(std::move(index), action, variances[slot++]);
  return ops;
}

template <typename Iterator>
Symmetry to_perm_symmetry(char c, std::size_t offset, const Iterator &,
                          Symmetry default_symmetry) {
  if (c == io::serialization::v1::ast::SymmetrySpec::unspecified) {
    return default_symmetry;
  }

  switch (c) {
    case 'A':
    case 'a':
      return Symmetry::Antisymm;
    case 'S':
    case 's':
      return Symmetry::Symm;
    case 'N':
    case 'n':
      return Symmetry::Nonsymm;
  }

  throw SerializationError(
      offset, 1, std::string("Invalid symmetry specifier '") + c + "'");
}

template <typename Iterator>
std::variant<BraKetSymmetry, Hermiticity> to_braket_symmetry(
    char c, std::size_t offset, const Iterator &,
    std::variant<BraKetSymmetry, Hermiticity> default_symmetry) {
  if (c == io::serialization::v1::ast::SymmetrySpec::unspecified) {
    return default_symmetry;
  }

  // The v1 serialized form historically encodes BraKetSymmetry directly:
  // 'C' / 'S' / 'N' are concrete BraKetSymmetry::{Conjugate, Symm, Nonsymm}
  // values, not Hermiticity traits — Tensor's hermiticity_ is back-filled
  // from the BraKetSymmetry via to_hermiticity at construction. Round-tripping
  // through Hermiticity here would corrupt that encoding: 'C' field-resolved
  // against Real-field indices would silently flip to Symm, and 'N' would
  // round-trip as NonHermitian losing the AntiHermitian preimage.
  //
  // The explicit Hermiticity letters 'H' (Hermitian) and 'A' (AntiHermitian)
  // are the *new* abstract-trait spellings that intentionally defer to
  // field resolution at Tensor construction time; use those when serializing
  // tensors whose adjoint symmetry should be expressed independently of the
  // computation's scalar field.
  switch (c) {
    case 'C':
    case 'c':
      return BraKetSymmetry::Conjugate;
    case 'S':
    case 's':
      return BraKetSymmetry::Symm;
    case 'N':
    case 'n':
      return BraKetSymmetry::Nonsymm;
    case 'H':
    case 'h':
      return Hermiticity::Hermitian;
    case 'A':
    case 'a':
      return Hermiticity::AntiHermitian;
  }

  throw SerializationError(
      offset, 1,
      std::string("Invalid BraKet symmetry / Hermiticity specifier '") + c +
          "'");
}

template <typename Iterator>
ColumnSymmetry to_column_symmetry(char c, std::size_t offset, const Iterator &,
                                  ColumnSymmetry default_symmetry) {
  if (c == io::serialization::v1::ast::SymmetrySpec::unspecified) {
    return default_symmetry;
  }

  switch (c) {
    case 'S':
    case 's':
      return ColumnSymmetry::Symm;
    case 'N':
    case 'n':
      return ColumnSymmetry::Nonsymm;
  }

  throw SerializationError(
      offset, 1,
      std::string("Invalid particle symmetry specifier '") + c + "'");
}

template <typename PositionCache, typename Iterator>
Constant to_constant(const io::serialization::v1::ast::Number &number,
                     const PositionCache &position_cache,
                     const Iterator &begin) {
  if (number.denominator == 0) {
    auto [offset, length] = get_pos(number, position_cache, begin);
    throw SerializationError(offset, length, "Division by zero");
  }
  // the grammar's floating-point parser also reads "inf" and "nan"
  if (!std::isfinite(number.numerator / number.denominator)) {
    auto [offset, length] = get_pos(number, position_cache, begin);
    throw SerializationError(offset, length, "Number is not finite");
  }
  const auto numerator = exact_int64(number.numerator);
  const auto denominator = exact_int64(number.denominator);
  if (numerator && denominator) {
    // Integer fraction
    return Constant(::sequant::rational(*numerator, *denominator));
  } else {
    // Construct from floating point value
    return Constant(::sequant::rational(number.numerator / number.denominator));
  }
}

template <typename PositionCache, typename Iterator>
std::tuple<Symmetry, std::variant<BraKetSymmetry, Hermiticity>, ColumnSymmetry>
to_symmetries(
    const boost::optional<io::serialization::v1::ast::SymmetrySpec> &symm_spec,
    const DefaultSymmetries &default_symms, const PositionCache &cache,
    const Iterator &begin) {
  if (!symm_spec.has_value()) {
    return {std::get<0>(default_symms), std::get<1>(default_symms),
            std::get<2>(default_symms)};
  }

  const ast::SymmetrySpec &spec = symm_spec.get();

  auto [offset, length] = get_pos(spec, cache, begin);

  // Note: symmetry specifications are a separator (colon or dash) followed by
  // an uppercase letter each (no whitespace allowed in-between)
  Symmetry perm_symm = to_perm_symmetry(spec.perm_symm, offset + 1, begin,
                                        std::get<0>(default_symms));
  std::variant<BraKetSymmetry, Hermiticity> braket_symm = to_braket_symmetry(
      spec.braket_symm, offset + 3, begin, std::get<1>(default_symms));
  ColumnSymmetry column_symm = to_column_symmetry(
      spec.column_symm, offset + 5, begin, std::get<2>(default_symms));

  return {perm_symm, braket_symm, column_symm};
}

template <typename PositionCache, typename Iterator>
ExprPtr ast_to_expr(const io::serialization::v1::ast::Product &product,
                    const PositionCache &position_cache, const Iterator &begin,
                    const DefaultSymmetries &default_symms);
template <typename PositionCache, typename Iterator>
ExprPtr ast_to_expr(const io::serialization::v1::ast::Sum &sum,
                    const PositionCache &position_cache, const Iterator &begin,
                    const DefaultSymmetries &default_symms);

/// the vacuum of a tilde-labelled NormalOperator: NormalOperator::label()
/// is the tilde label for every non-Physical vacuum
inline Vacuum tilde_vacuum(Statistics s) {
  const auto vac = get_default_context(s).vacuum();
  return vac == Vacuum::Physical ? Vacuum::SingleProduct : vac;
}

template <typename PositionCache, typename Iterator>
struct Transformer {
  std::reference_wrapper<const PositionCache> position_cache;
  std::reference_wrapper<const Iterator> begin;
  std::reference_wrapper<const DefaultSymmetries> default_symms;

  ExprPtr operator()(const io::serialization::v1::ast::Product &product) const {
    return ast_to_expr<PositionCache>(product, position_cache.get(),
                                      begin.get(), default_symms.get());
  }

  ExprPtr operator()(const io::serialization::v1::ast::Sum &sum) const {
    return ast_to_expr<PositionCache>(sum, position_cache.get(), begin.get(),
                                      default_symms.get());
  }

  ExprPtr operator()(const io::serialization::v1::ast::Tensor &tensor) const {
    auto [braIndices, ketIndices, auxiliaries] =
        make_indices(tensor.indices, position_cache.get(), begin.get());

    auto [perm_symm, braket_symm, column_symm] =
        to_symmetries(tensor.symmetry, default_symms.get(),
                      position_cache.get(), begin.get());

    // create NormalOperator or Tensor
    decltype(ranges::begin(FNOperator::labels())) fit;
    if ((fit = ranges::find(FNOperator::labels(), tensor.name)) !=
        ranges::end(FNOperator::labels())) {
      SEQUANT_ASSERT(ranges::size(auxiliaries) == 0);
      SEQUANT_ASSERT(!tensor.symmetry.has_value() ||
                     ((tensor.symmetry.value().perm_symm ==
                           ast::SymmetrySpec::unspecified ||
                       tensor.symmetry.value().perm_symm == 'A') &&
                      (tensor.symmetry.value().column_symm ==
                           ast::SymmetrySpec::unspecified ||
                       tensor.symmetry.value().column_symm == 'S')));
      const SlotVariances variances =
          make_variances(tensor.indices, position_cache.get(), begin.get());
      Vacuum vac = fit == ranges::begin(FNOperator::labels())
                       ? Vacuum::Physical
                       : tilde_vacuum(Statistics::FermiDirac);
      return ex<FNOperator>(
          cre(make_ops<Statistics::FermiDirac>(std::move(ketIndices),
                                               Action::Create, variances.ket)),
          ann(make_ops<Statistics::FermiDirac>(
              std::move(braIndices), Action::Annihilate, variances.bra)),
          vac);
    }
    decltype(ranges::begin(BNOperator::labels())) bit;
    if ((bit = ranges::find(BNOperator::labels(), tensor.name)) !=
        ranges::end(BNOperator::labels())) {
      SEQUANT_ASSERT(ranges::size(auxiliaries) == 0);
      SEQUANT_ASSERT(!tensor.symmetry.has_value() ||
                     ((tensor.symmetry.value().perm_symm ==
                           ast::SymmetrySpec::unspecified ||
                       tensor.symmetry.value().perm_symm == 'S') &&
                      (tensor.symmetry.value().column_symm ==
                           ast::SymmetrySpec::unspecified ||
                       tensor.symmetry.value().column_symm == 'S')));
      const SlotVariances variances =
          make_variances(tensor.indices, position_cache.get(), begin.get());
      Vacuum vac = bit == ranges::begin(BNOperator::labels())
                       ? Vacuum::Physical
                       : tilde_vacuum(Statistics::BoseEinstein);
      return ex<BNOperator>(
          cre(make_ops<Statistics::BoseEinstein>(
              std::move(ketIndices), Action::Create, variances.ket)),
          ann(make_ops<Statistics::BoseEinstein>(
              std::move(braIndices), Action::Annihilate, variances.bra)),
          vac);
    }

    const SlotVariances variances =
        make_variances(tensor.indices, position_cache.get(), begin.get());

    // whether the input spelled a symmetry out, as opposed to inheriting it
    // from the Context/DeserializationOptions defaults. Only a *spelled-out*
    // value may contradict a symmetry that is fixed by definition -- a
    // defaulted one is silently replaced by the correct value below, since the
    // ambient default says nothing about this particular tensor.
    const auto specified = [&tensor](char ast::SymmetrySpec::*field) {
      return tensor.symmetry.has_value() &&
             tensor.symmetry.value().*field != ast::SymmetrySpec::unspecified;
    };
    const bool perm_symm_specified = specified(&ast::SymmetrySpec::perm_symm);
    const bool braket_symm_specified =
        specified(&ast::SymmetrySpec::braket_symm);
    const bool column_symm_specified =
        specified(&ast::SymmetrySpec::column_symm);

    // (Anti)symmetry in bra and ket implies column symmetry, and the Tensor
    // ctor rejects an *explicit* ColumnSymmetry that contradicts it. Apply the
    // implication here for a column symmetry that merely came from the
    // defaults, so that only a genuinely contradicting explicit spec reaches
    // (and is rejected by) the ctor.
    if (!column_symm_specified &&
        (perm_symm == Symmetry::Symm || perm_symm == Symmetry::Antisymm))
      column_symm = ColumnSymmetry::Symm;

    // Force the defining symmetries of the reserved (anti)symmetrization
    // operators; see sequant::{anti,}symmetrizer_symmetries.
    const bool is_reserved_symmetrizer =
        tensor.name == reserved::antisymm_label() ||
        tensor.name == reserved::symm_label();
    // Â antisymmetrizes within bra and within ket, Ŝ only across the
    // {bra,ket} particle columns (i.e. it is perm-Nonsymm). Supply the
    // defining value only when none was spelled out, so that a contradicting
    // explicit spec reaches the Tensor ctor and is rejected there rather than
    // silently overwritten here.
    if (is_reserved_symmetrizer && !perm_symm_specified)
      perm_symm = tensor.name == reserved::antisymm_label() ? Symmetry::Antisymm
                                                            : Symmetry::Nonsymm;
    // (anti)symmetrization operators act on indistinguishable particles, hence
    // are always column symmetric; supply that rather than passing the
    // Context's column default through, which the Tensor ctor would reject as
    // a contradicting *explicit* request
    if (is_reserved_symmetrizer && !column_symm_specified)
      column_symm = ColumnSymmetry::Symm;
    // likewise, force braket-Nonsymm rather than inheriting the Context's
    // default Hermiticity, which could derive a non-Nonsymm braket and make a
    // plain "Ŝ{...}"/"Â{...}" fail to construct; an explicit braket spec is
    // left untouched so that the Tensor ctor still rejects it
    if (is_reserved_symmetrizer && !braket_symm_specified)
      braket_symm = BraKetSymmetry::Nonsymm;

    // the reserved metric tensor is Hermitian by definition and the Kronecker
    // delta, being 0 or 1, bra-ket symmetric whatever the field; force that
    // rather than inheriting the Context's default Hermiticity, so that a
    // deserialized s/δ equals the one make_overlap()/make_kronecker() builds
    // (they participate in the tensor hash, so a mismatch would keep
    // otherwise-equal terms from merging)
    if (tensor.name == reserved::overlap_label() && !braket_symm_specified)
      braket_symm = Hermiticity::Hermitian;
    if (tensor.name == reserved::kronecker_label() && !braket_symm_specified)
      braket_symm = BraKetSymmetry::Symm;

    // a reference density's symmetries are fixed by its label and rank (see
    // density::symmetries()); supply them where none was spelled out, and let
    // the Tensor ctor reject a spelled-out one that contradicts them. An
    // aux-only tensor is a layout representation, not a density.
    if (ranges::contains(reserved::density_labels(), tensor.name) &&
        !(braIndices.empty() && ketIndices.empty())) {
      auto syms = density::symmetries(tensor.name, braIndices.size());
      if (perm_symm_specified) syms.perm = perm_symm;
      if (column_symm_specified) syms.column = column_symm;
      if (braket_symm_specified)
        std::visit(
            [&syms](auto symm) {
              if constexpr (std::is_same_v<decltype(symm), BraKetSymmetry>) {
                syms.braket = symm;
                syms.hermiticity = std::nullopt;
              } else
                syms.hermiticity = symm;
            },
            braket_symm);
      syms.variance = variances;
      return ex<Tensor>(tensor.name, bra(std::move(braIndices)),
                        ket(std::move(ketIndices)), aux(std::move(auxiliaries)),
                        syms);
    }

    TensorSymmetries syms{
        .perm = perm_symm, .column = column_symm, .variance = variances};
    std::visit(
        [&syms](auto symm) {
          if constexpr (std::is_same_v<decltype(symm), BraKetSymmetry>) {
            syms.braket = symm;
          } else {
            syms.hermiticity = symm;
          }
        },
        braket_symm);
    return ex<Tensor>(tensor.name, bra(std::move(braIndices)),
                      ket(std::move(ketIndices)), aux(std::move(auxiliaries)),
                      syms);
  }

  ExprPtr operator()(
      const io::serialization::v1::ast::Variable &variable) const {
    ExprPtr var = ex<Variable>(variable.name);

    if (variable.conjugated) {
      var->as<Variable>().conjugate();
    }

    return var;
  }

  ExprPtr operator()(const io::serialization::v1::ast::Number &number) const {
    return ex<Constant>(to_constant(number, position_cache.get(), begin.get()));
  }

  ExprPtr operator()(const io::serialization::v1::ast::Power &power) const {
    // build base from Number, Variable or Tensor
    ExprPtr base = boost::apply_visitor(*this, power.base);

    // exponent must be a rational, reject otherwise
    const auto numerator = exact_int64(power.exponent.numerator);
    const auto denominator = exact_int64(power.exponent.denominator);
    if (!numerator || !denominator) {
      auto [offset, length] = get_pos(power, position_cache.get(), begin.get());
      throw SerializationError(
          offset, length,
          "Power exponent must be a rational number (integer numerator and "
          "denominator)");
    }
    if (*denominator == 0) {
      auto [offset, length] = get_pos(power, position_cache.get(), begin.get());
      throw SerializationError(offset, length,
                               "Power exponent has a zero denominator");
    }
    sequant::rational exponent(*numerator, *denominator);

    if (power.conjugated && base->is<AbstractTensor>()) {
      auto [offset, length] = get_pos(power, position_cache.get(), begin.get());
      throw SerializationError(offset, length,
                               "a conjugated tensor power is not supported; "
                               "adjoint the base instead");
    }

    auto [offset, length] = get_pos(power, position_cache.get(), begin.get());
    ExprPtr pw;
    try {
      pw = pow(std::move(base), std::move(exponent));
    } catch (const Exception &e) {
      throw SerializationError(offset, length, e.what());
    }
    if (power.conjugated) pw->adjoint();
    return pw;
  }
};

template <typename PositionCache, typename Iterator>
ExprPtr ast_to_expr(const io::serialization::v1::ast::NullaryValue &value,
                    const PositionCache &position_cache, const Iterator &begin,
                    DefaultSymmetries default_symms) {
  return boost::apply_visitor(
      Transformer<PositionCache, Iterator>{
          std::ref(position_cache), std::ref(begin), std::ref(default_symms)},
      value);
}

template <typename T, typename... Ts>
bool holds_alternative(const boost::variant<Ts...> &v) noexcept {
  return boost::get<T>(&v) != nullptr;
}

template <typename PositionCache, typename Iterator>
ExprPtr ast_to_expr(const io::serialization::v1::ast::Product &product,
                    const PositionCache &position_cache, const Iterator &begin,
                    const DefaultSymmetries &default_symms) {
  if (product.factors.empty()) {
    SEQUANT_ABORT("Product factors must not be empty");
  }

  if (product.factors.size() == 1) {
    return ast_to_expr(product.factors.front(), position_cache, begin,
                       default_symms);
  }

  std::vector<ExprPtr> factors;
  factors.reserve(product.factors.size());
  Constant prefactor(1);

  // We perform constant folding
  for (const io::serialization::v1::ast::NullaryValue &value :
       product.factors) {
    if (holds_alternative<io::serialization::v1::ast::Number>(value)) {
      prefactor *=
          to_constant(boost::get<io::serialization::v1::ast::Number>(value),
                      position_cache, begin);
    } else {
      factors.push_back(
          ast_to_expr(value, position_cache, begin, default_symms));
    }
  }

  if (factors.empty()) {
    // Only constants
    return ex<Constant>(std::move(prefactor));
  }

  if (factors.size() == 1 && prefactor.value() == 1) {
    return factors.front();
  }

  return ex<Product>(prefactor.value(), std::move(factors),
                     Product::Flatten::No);
}

template <typename PositionCache, typename Iterator>
ExprPtr ast_to_expr(const io::serialization::v1::ast::Sum &sum,
                    const PositionCache &position_cache, const Iterator &begin,
                    const DefaultSymmetries &default_symms) {
  if (sum.summands.empty()) {
    return {};
  }
  if (sum.summands.size() == 1) {
    return ast_to_expr(sum.summands.front(), position_cache, begin,
                       default_symms);
  }

  std::vector<ExprPtr> summands;
  summands.reserve(sum.summands.size());
  std::transform(
      sum.summands.begin(), sum.summands.end(), std::back_inserter(summands),
      [&](const io::serialization::v1::ast::Product &product) {
        return ast_to_expr(product, position_cache, begin, default_symms);
      });

  return ex<Sum>(std::move(summands));
}

template <typename PositionCache, typename Iterator>
ResultExpr ast_to_result(const io::serialization::v1::ast::ResultExpr &result,
                         const PositionCache &position_cache,
                         const Iterator &begin,
                         DefaultSymmetries default_symms) {
  ExprPtr lhs = std::visit(
      Transformer<PositionCache, Iterator>{
          std::ref(position_cache), std::ref(begin), std::ref(default_symms)},
      result.lhs);
  ExprPtr rhs = ast_to_expr(result.rhs, position_cache, begin, default_symms);

  if (lhs.is<Tensor>()) {
    return {std::move(lhs.as<Tensor>()), std::move(rhs)};
  } else if (lhs.is<Variable>()) {
    return {std::move(lhs.as<Variable>()), std::move(rhs)};
  } else {
    auto [offset, length] = get_pos(result.lhs, position_cache, begin);
    throw SerializationError(
        offset, length, "LHS of a ResultExpr must be a Tensor or a Variable");
  }
}

}  // namespace sequant::io::serialization::v1::transform

#endif  // SEQUANT_CORE_PARSE_AST_CONVERSIONS_HPP
