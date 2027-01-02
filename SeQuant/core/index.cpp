//
// Created by Eduard Valeyev on 4/30/20.
//

#include <SeQuant/core/context.hpp>
#include <SeQuant/core/index.hpp>
#include <SeQuant/core/io/latex/latex.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/string.hpp>

#include <format>
#include <unordered_map>

namespace sequant {

std::size_t Index::min_tmp_index() noexcept {
  return get_default_first_dummy_index_ordinal();
}

void Index::reset_tmp_index() noexcept {
  tmp_index_accessor() = min_tmp_index() - 1;
}

std::wstring Index::to_latex() const noexcept {
  std::wstring protos{};
  const auto instance = basis_->unnamed_instance();
  if (has_proto_indices() || instance) {
    protos += L"^{";
    for (auto&& pidx : proto_indices()) protos += pidx.to_latex();
    if (instance) protos += basis_->instance_suffix();
    protos += L"}";
  }
  std::wstring sfx;
  if (has_ordinal())
    sfx = std::format(L"_{}", ordinal_ < 10 ? std::to_wstring(ordinal_)
                                            : std::format(L"{{{}}}", ordinal_));
  return std::format(L"{{{}{}{}}}",
                     io::latex::utf_to_string(basis_->base_key()), sfx, protos);
}

std::string Index::ascii_label() const {
  static const std::unordered_map<wchar_t, std::string> greek_to_english_name =
      {{L'Α', "ALPHA"},   {L'Β', "BETA"},  {L'Γ', "GAMMA"},   {L'Δ', "DELTA"},
       {L'Ε', "EPSILON"}, {L'Ζ', "ZETA"},  {L'Η', "ETA"},     {L'Θ', "THETA"},
       {L'Ι', "IOTA"},    {L'Κ', "KAPPA"}, {L'Λ', "LAMBDA"},  {L'Μ', "MU"},
       {L'Ν', "NU"},      {L'Ξ', "XI"},    {L'Ο', "OMICRON"}, {L'Π', "PI"},
       {L'Ρ', "RHO"},     {L'Σ', "SIGMA"}, {L'Τ', "TAU"},     {L'Υ', "UPSILON"},
       {L'Φ', "PHI"},     {L'Χ', "CHI"},   {L'Ψ', "PSI"},     {L'Ω', "OMEGA"},
       {L'α', "alpha"},   {L'β', "beta"},  {L'γ', "gamma"},   {L'δ', "delta"},
       {L'ε', "epsilon"}, {L'ζ', "zeta"},  {L'η', "eta"},     {L'θ', "theta"},
       {L'ι', "iota"},    {L'κ', "kappa"}, {L'λ', "lambda"},  {L'μ', "mu"},
       {L'ν', "nu"},      {L'ξ', "xi"},    {L'ο', "omicron"}, {L'π', "pi"},
       {L'ρ', "rho"},     {L'σ', "sigma"}, {L'τ', "tau"},     {L'υ', "upsilon"},
       {L'φ', "phi"},     {L'χ', "chi"},   {L'ψ', "psi"},     {L'ω', "omega"}};

  std::wstring label(this->label());

  std::replace(label.begin(), label.end(), L'↑', L'a');
  std::replace(label.begin(), label.end(), L'↓', L'b');
  std::string label_ascii;
  for (auto it = label.begin(); it != label.end(); ++it) {
    auto pos = greek_to_english_name.find(*it);
    if (pos != greek_to_english_name.end()) {
      label_ascii.append(pos->second);
    } else {
      label_ascii.push_back(*it);
    }
  }
  return label_ascii;
}

std::string Index::to_string() const { return toUtf8(this->label()); }

std::shared_ptr<const IndexBasisRegistry>
Index::obtain_default_index_registry() {
  return get_default_index_basis_registry();
}

const IndexBasis& Index::normalized(const IndexBasis& basis) {
  // the basis of a space, without an instance, has nothing to look up
  if (!basis.has_basis_instance()) return intern(basis);
  // the name and the metadata are the registry's to give, whatever @p basis
  // carries
  IndexBasis known = default_registry_resolved(
      IndexBasis(basis.space(), basis.basis_instance()));
  if (basis.has_name() && !known.has_name())
    throw Exception("Index: the basis '" + toUtf8(basis.name()) +
                    "' is not known to the index basis registry of the "
                    "default Context");
  return intern(known);
}

Index Index::replace_basis_instance(
    IndexBasis::optional_instance basis_instance) const {
  Index result(*this);
  result.basis_ =
      &intern(default_registry_resolved(IndexBasis(space(), basis_instance)));
  result.labels_.reset();
  return result;
}

void Index::rebase(IndexSpace space) {
  // a name and the metadata belong to the instance of the old space; in
  // another space the instance is whatever the default registry knows it as
  if (space != basis_->space())
    basis_ = &intern(default_registry_resolved(
        IndexBasis(std::move(space), basis_->basis_instance())));
  labels_.reset();
}

}  // namespace sequant
