#include <SeQuant/core/container.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/density.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/expressions/tensor.hpp>
#include <SeQuant/core/index_projection.hpp>
#include <SeQuant/core/io/latex/latex.hpp>
#include <SeQuant/core/math.hpp>
#include <SeQuant/core/op.hpp>
#include <SeQuant/core/reserved.hpp>
#include <SeQuant/core/slotted_index.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/string.hpp>
#include <SeQuant/core/wick.hpp>
#include <SeQuant/domain/mbpt/context.hpp>
#include <SeQuant/domain/mbpt/op.hpp>
#include <SeQuant/domain/mbpt/op_registry.hpp>

#include <range/v3/algorithm/contains.hpp>
#include <range/v3/algorithm/for_each.hpp>
#include <range/v3/algorithm/is_sorted.hpp>
#include <range/v3/view/iota.hpp>
#include <range/v3/view/reverse.hpp>
#include <range/v3/view/transform.hpp>

#include <algorithm>
#include <memory>
#include <mutex>

namespace sequant::mbpt {

std::vector<std::wstring> cardinal_tensor_labels() {
  return {reserved::antisymm_label(),
          reserved::symm_label(),
          reserved::transposition_label(),
          L"κ",
          L"γ",
          L"η",
          L"Γ",
          L"L",
          L"λ",
          L"λ¹",
          L"h",
          L"f",
          L"f̃",
          L"g",
          L"θ",
          L"t",
          L"t¹",
          L"R",
          L"F",
          L"X",
          L"μ",
          L"V",
          L"Ṽ",
          L"B",
          L"U",
          L"GR",
          L"C",
          reserved::overlap_label(),
          reserved::kronecker_label(),
          L"a",
          L"ã",
          L"b",
          L"b̃",
          L"E"};
}

namespace {

/// Builds the quantum numbers of an operator with up to @p particle_rank
/// quasiparticle creators (excitation) or annihilators (deexcitation) in
/// @p particle_space and up to @p hole_rank quasiparticle annihilators
/// (excitation) or creators (deexcitation) in @p hole_space, restricted to the
/// base spaces with quantum numbers @p SQN. Unless @p interval, the lower
/// bound of a block equals its rank if the active particle (hole) space is a
/// base space. Empty @p particle_space / @p hole_space default to the active
/// particle / hole spaces for @p SQN; they are only consulted for a
/// non-physical vacuum.
qns_t make_qp_qns(std::size_t particle_rank, std::size_t hole_rank,
                  std::optional<IndexSpace> particle_space,
                  std::optional<IndexSpace> hole_space, bool deexcitation,
                  bool interval, const IndexSpace::QuantumNumbers SQN) {
  qnc_t result;
  if (get_default_context().vacuum() == Vacuum::Physical) {
    result[0] = {0ul, deexcitation ? particle_rank : hole_rank};
    result[1] = {0ul, deexcitation ? hole_rank : particle_rank};
  } else {
    auto ibr = get_default_context().index_basis_registry();
    const auto& base_spaces = ibr->base_spaces();
    if (!particle_space) particle_space = ibr->particle_space(SQN);
    if (!hole_space) hole_space = ibr->hole_space(SQN);
    // are the active qp spaces base spaces?
    const bool aps_base = !interval && ibr->is_base(ibr->particle_space(SQN));
    const bool ahs_base = !interval && ibr->is_base(ibr->hole_space(SQN));
    // ex: creators in particle space, annihilators in hole space
    // deex: annihilators in particle space, creators in hole space
    for (std::size_t i = 0; i < base_spaces.size(); i++) {
      const auto& base_space = base_spaces[i];
      const auto cre = qnc_t::cre_slot(i);
      const auto ann = qnc_t::ann_slot(i);
      result[cre] = {0ul, 0ul};
      result[ann] = {0ul, 0ul};
      if (base_space.qns() != SQN) continue;

      if (includes(particle_space->type(), base_space.type())) {
        result[deexcitation ? ann : cre] = {aps_base ? particle_rank : 0ul,
                                            particle_rank};
      }
      if (includes(hole_space->type(), base_space.type())) {
        result[deexcitation ? cre : ann] = {ahs_base ? hole_rank : 0ul,
                                            hole_rank};
      }
    }
  }
  return result;
}

}  // namespace

// Excitation type QNs will have quasiparticle annihilators in every space which
// intersects with the active hole space. The active particle space will have
// quasiparticle creators. The presence of additional blocks depends on whether
// the corresponding active hole or active particle space is a base space.
qns_t excitation_type_qns(std::size_t K, const IndexSpace::QuantumNumbers SQN) {
  return make_qp_qns(K, K, std::nullopt, std::nullopt, /*deexcitation=*/false,
                     /*interval=*/false, SQN);
}

qns_t interval_excitation_type_qns(std::size_t K,
                                   const IndexSpace::QuantumNumbers SQN) {
  return make_qp_qns(K, K, std::nullopt, std::nullopt, /*deexcitation=*/false,
                     /*interval=*/true, SQN);
}

qns_t deexcitation_type_qns(std::size_t K,
                            const IndexSpace::QuantumNumbers SQN) {
  return make_qp_qns(K, K, std::nullopt, std::nullopt, /*deexcitation=*/true,
                     /*interval=*/false, SQN);
}

qns_t interval_deexcitation_type_qns(std::size_t K,
                                     const IndexSpace::QuantumNumbers SQN) {
  return make_qp_qns(K, K, std::nullopt, std::nullopt, /*deexcitation=*/true,
                     /*interval=*/true, SQN);
}

qns_t general_type_qns(std::size_t K) {
  qnc_t result;
  const auto n = result.size();
  for (int i = 0; i < n; i++) {
    result[i] = {0, K};
  }
  return result;
}

qns_t generic_excitation_qns(std::size_t particle_rank, std::size_t hole_rank,
                             IndexSpace particle_space, IndexSpace hole_space,
                             const IndexSpace::QuantumNumbers SQN) {
  return make_qp_qns(particle_rank, hole_rank, std::move(particle_space),
                     std::move(hole_space), /*deexcitation=*/false,
                     /*interval=*/false, SQN);
}

qns_t generic_deexcitation_qns(std::size_t particle_rank, std::size_t hole_rank,
                               IndexSpace particle_space, IndexSpace hole_space,
                               const IndexSpace::QuantumNumbers SQN) {
  return make_qp_qns(particle_rank, hole_rank, std::move(particle_space),
                     std::move(hole_space), /*deexcitation=*/true,
                     /*interval=*/false, SQN);
}

// By counting the number of contractions between indices of proper type, we can
// know the quantum numbers of a combined result.
qns_t combine(qns_t a, const qns_t& b) {
  SEQUANT_ASSERT(a.size() == b.size());

  // Reuse the by-value first input's storage; compute both counts in each
  // pair before overwriting either, since both depend on the original values.
  if (get_default_context().vacuum() == Vacuum::Physical) {
    const auto ncontr = qninterval_t{0, std::min(b[0].upper(), a[1].upper())};
    const auto nc = nonnegative(a[0] + b[0] - ncontr);
    const auto na = nonnegative(a[1] + b[1] - ncontr);
    a[0] = nc;
    a[1] = na;
    return a;
  } else if (get_default_context().vacuum() == Vacuum::SingleProduct ||
             get_default_context().vacuum() == Vacuum::MultiProduct) {
    const bool multiproduct =
        get_default_context().vacuum() == Vacuum::MultiProduct;
    auto ibr = get_default_context().index_basis_registry();
    const auto& base_spaces = ibr->base_spaces();
    for (auto i = 0; i < base_spaces.size(); i++) {
      const auto cre = qns_t::cre_slot(i);
      const auto ann = qns_t::ann_slot(i);
      const auto qns = base_spaces[i].qns();
      // an active space is both reference-occupied and vacuum-unoccupied; its
      // ops can also end up in cumulants, which take any equal number of
      // creators and annihilators from the two sides
      const bool active =
          multiproduct &&
          ibr->intersection(base_spaces[i], ibr->active_space(qns));
      auto base_is_fermi_occupied = ibr->is_pure_occupied(
          base_spaces[i]);  // need to distinguish particle and hole
                            // contractions.
      auto ncontr_space =
          active ? qninterval_t{0, std::min(a[cre].upper() + b[cre].upper(),
                                            a[ann].upper() + b[ann].upper())}
          : base_is_fermi_occupied
              ? qninterval_t{0, std::min(b[ann].upper(), a[cre].upper())}
              : qninterval_t{0, std::min(b[cre].upper(), a[ann].upper())};
      auto nc_space = nonnegative(b[cre] + a[cre] - ncontr_space);
      auto na_space = nonnegative(b[ann] + a[ann] - ncontr_space);
      a[cre] = nc_space;
      a[ann] = na_space;
    }
    return a;
  } else {
    throw Exception("Unsupported vacuum context.");
  }
}

// must be defined including op.ipp since it's used there
template <>
bool is_vacuum<qns_t>(qns_t qns) {
  return std::all_of(qns.begin(), qns.end(), [](const auto& interval) {
    return boost::numeric::equal(interval, qninterval_t{0});
  });
}

}  // namespace sequant::mbpt

namespace sequant {

mbpt::qns_t adjoint(mbpt::qns_t qns) {
  mbpt::qns_t new_qnst;
  const auto n = qns.size();
  new_qnst.resize(n);
  auto is_even = [](int i) { return i % 2 == 0; };
  for (int i = 0; i < n; i++) {
    if (is_even(i)) {
      new_qnst[i + 1] = qns[i];
    } else {
      new_qnst[i - 1] = qns[i];
    }
  }
  return new_qnst;
}

template <Statistics S>
std::wstring to_latex(const mbpt::Operator<mbpt::qns_t, S>& op) {
  using namespace sequant::mbpt;

  // base_lbl is used for registry check, it should not have state marks or
  // perturbation order
  auto base_lbl = std::wstring(op.label());
  SEQUANT_ASSERT(!base_lbl.empty());
  const auto [is_adjoint, is_kconjugated] = split_state_marks(base_lbl);

  // now remove perturbation order decoration if any
  SEQUANT_ASSERT(!base_lbl.empty());
  base_lbl = std::wstring(mbpt::detail::strip_pert_order(base_lbl));

  auto registry = mbpt::get_default_mbpt_context().op_registry();
  // if it is not a reserved label, make sure it is registered
  if (reserved::is_nonreserved(base_lbl)) {
    SEQUANT_ASSERT(registry->contains(base_lbl) &&
                   "to_latex(mbpt::Operator): "
                   "unregistered operator label");
  }
  // find the `class` of Operator
  OpClass opclass = mbpt::to_op_class(base_lbl);

  // special handling for general operators
  // - Ops like f and g does not need ranks, it is implied
  // - Ops like A, S, θ are general, but need rank information
  // - θ needs to be treated differently because it can have variable number of
  // quantum numbers
  auto skip_rank_info = [opclass](const auto& label) {
    return opclass == OpClass::Gen && label != reserved::antisymm_label() &&
           label != reserved::symm_label() && label != L"θ";
  };

  // labels like Â and Ŝ already have a hat, so skip wrapping in \hat{}.
  // NOTE: for a general solution, we would need a way to normalize Unicode
  // strings (using ICU, utf8proc, etc.) and check for the combining
  // hat/circumflex (U+0302). See: https://unicode.org/reports/tr15/
  const bool has_hat = base_lbl == reserved::antisymm_label() ||
                       base_lbl == reserved::symm_label();

  // now start building the output. The state marks are not LaTeX, so the
  // states print as a superscript on the hatted bare label, as on a Tensor.
  std::wstring decorated_label(op.label());
  split_state_marks(decorated_label);
  std::wstring label = io::latex::utf_to_string(decorated_label);
  std::wstring base = has_hat ? label : L"\\hat{" + label + L"}";
  if (is_adjoint || is_kconjugated) {
    base += L"^{" + latex_state_marks(is_adjoint, is_kconjugated) + L"}";
    // where a rank sub/superscript follows, the hat-and-states is braced as a
    // group of its own, so that the rank attaches to the group instead of
    // forming a second superscript on the same base
    if (!skip_rank_info(base_lbl)) base = L"{" + base + L"}";
  }
  std::wstring result = L"{" + base;

  auto op_qns = op();  // operator action i.e. quantum number change

  // batch index handling
  const auto has_batching = op.batch_ordinals();
  auto add_batch_suffix = [&op](const std::wstring& inp) {
    SEQUANT_ASSERT(op.batch_ordinals() && "Op has no batch ordinals");
    std::wstring str = inp;
    using namespace ranges::views;

    const auto ordinals = op.batch_ordinals().value();
    str += L"{[";
    str += ordinals | transform([](const auto& ord) {
             return L"{z}_{" + std::to_wstring(ord) + L"}";
           }) |
           join(L',') | ranges::to<std::wstring>();
    str += L"]}";
    return str;
  };

  if (skip_rank_info(base_lbl)) {
    result += L"}";  // close the brace
    return has_batching ? add_batch_suffix(result) : result;
  }
  // specially handle θ operator
  if (base_lbl == L"θ") {
    result += L"_{" + std::to_wstring(op_qns[0].upper()) + L"}";
    result += L"}";  // close the brace
    return has_batching ? add_batch_suffix(result) : result;
  }

  if (get_default_context().vacuum() == Vacuum::Physical) {
    if (op_qns[0] == op_qns[1]) {  // particle conserving
      result += L"_{" + std::to_wstring(op_qns[0].lower()) + L"}";
    } else {  // non-particle conserving
      result += L"_{" + std::to_wstring(op_qns[1].lower()) + L"}^{" +
                std::to_wstring(op_qns[0].lower()) + L"}";
    }
  } else {  // single product vacuum
    auto nann_p =
        is_adjoint ? op_qns.ncre_particles() : op_qns.nann_particles();
    auto ncre_h = is_adjoint ? op_qns.nann_holes() : op_qns.ncre_holes();
    auto ncre_p =
        is_adjoint ? op_qns.nann_particles() : op_qns.ncre_particles();
    auto nann_h = is_adjoint ? op_qns.ncre_holes() : op_qns.nann_holes();

    if (!is_definite(nann_p) || !is_definite(ncre_h) || !is_definite(ncre_p) ||
        !is_definite(nann_h)) {
      throw Exception(
          "to_latex(const Operator<qns_t, S>& op): "
          "can only handle generic operators with definite cre/ann numbers");
    }

    // check if the Op is a projector (A or S)
    // projectors can have negative ranks, need special handling
    [[maybe_unused]] const bool is_projector =
        base_lbl == reserved::antisymm_label() ||
        base_lbl == reserved::symm_label();

    // pure quasiparticle creator/annihilator?
    const auto qprank_cre = ncre_p.lower() + nann_h.lower();
    const auto qprank_ann = nann_p.lower() + ncre_h.lower();
    const auto qppure = qprank_cre == 0 || qprank_ann == 0;
    if (qppure) {
      const std::wstring baseline_char = is_adjoint ? L"^" : L"_";
      if (qprank_cre) {
        // here there is no need for sign, positive ranks of projectors
        if (ncre_p.lower() == nann_h.lower()) {  // q-particle conserving
          result +=
              baseline_char + L"{" + std::to_wstring(nann_h.lower()) + L"}";
        } else {  // particle non-conserving
          result += baseline_char + L"{" + std::to_wstring(nann_h.lower()) +
                    L"," + std::to_wstring(ncre_p.lower()) + L"}";
        }
      } else {
        // if projector, add negative sign to ranks
        const std::wstring sign = is_projector ? L"-" : L"";
        if (ncre_h.lower() == nann_p.lower()) {  // q-particle conserving
          result += baseline_char + L"{" + sign +
                    std::to_wstring(ncre_h.lower()) + L"}";
        } else {  // q-particle non-conserving
          result += baseline_char + L"{" + sign +
                    std::to_wstring(ncre_h.lower()) + L"," + sign +
                    std::to_wstring(nann_p.lower()) + L"}";
        }
      }
    } else {  // not pure qp creator/annihilator
      result += L"_{" + std::to_wstring(nann_h.lower()) + L"," +
                std::to_wstring(ncre_p.lower()) + L"}^{" +
                std::to_wstring(ncre_h.lower()) + L"," +
                std::to_wstring(nann_p.lower()) + L"}";
    }
  }
  result += L"}";
  return has_batching ? add_batch_suffix(result) : result;
}

}  // namespace sequant

#include <SeQuant/domain/mbpt/op.ipp>

namespace {
/// @brief Make batching indices from a vector of IndexSpaces. IndexSpaces must
/// be batching spaces. Indexing starts from 1 up to the size of \p spaces.
/// @param spaces The vector of Auxiliary IndexSpaces
/// @return A vector of Index objects
sequant::container::svector<sequant::Index> make_batch_indices(
    const sequant::container::svector<sequant::IndexSpace>& spaces) {
  using namespace sequant;
  auto validator = [](const Index& idx) {
    return idx.space().base_key() ==
           L"z";  // for now only z is allowed, i.e. batching index space
  };

  IndexFactory aux_factory{validator, 1};
  return spaces |
         ranges::views::transform([&aux_factory](const IndexSpace& space) {
           return aux_factory.make(space);
         }) |
         ranges::to<container::svector<Index>>();
}
}  // namespace

namespace sequant::mbpt {

namespace detail {
namespace {
bool symmetric_convention() {
  return get_default_mbpt_context().normalization_convention() ==
         NormalizationConvention::Symmetric;
}
}  // namespace

Normalization normalization(OpClass opclass) {
  return symmetric_convention() && opclass != OpClass::Gen
             ? Normalization::SquareRoot
             : Normalization::Default;
}

Normalization normalization(const std::wstring& label) {
  if (label == reserved::antisymm_label() || label == reserved::symm_label())
    return symmetric_convention() ? Normalization::SquareRoot
                                  : Normalization::Implicit;
  return normalization(to_op_class(label));
}
}  // namespace detail

template <Statistics S>
OpMaker<S>::OpMaker(const std::wstring& label) : label_(label) {}

template <Statistics S>
OpMaker<S>::OpMaker(const std::wstring& label, ncre nc, nann na) {
  label_ = label;
  SEQUANT_ASSERT(nc > 0 || na > 0);
  auto registry = get_default_mbpt_context().op_registry();

  switch (registry->to_class(label_)) {
    case OpClass::Ex:
      cre_spaces_ = IndexSpaceContainer(nc, get_particle_space(Spin::any));
      ann_spaces_ = IndexSpaceContainer(na, get_hole_space(Spin::any));
      break;
    case OpClass::Deex:
      cre_spaces_ = IndexSpaceContainer(nc, get_hole_space(Spin::any));
      ann_spaces_ = IndexSpaceContainer(na, get_particle_space(Spin::any));
      break;
    case OpClass::Gen:
      cre_spaces_ = IndexSpaceContainer(nc, get_complete_space(Spin::any));
      ann_spaces_ = IndexSpaceContainer(na, get_complete_space(Spin::any));
      break;
  }
}

template <Statistics S>
OpMaker<S>::OpMaker(const std::wstring& label, std::size_t rank)
    : OpMaker(label, ncre(rank), nann(rank)) {}

template <Statistics S>
OpMaker<S>::OpMaker(const std::wstring& label, ncre nc, nann na,
                    const cre<IndexSpace>& cre_space,
                    const ann<IndexSpace>& ann_space) {
  label_ = label;
  SEQUANT_ASSERT(nc > 0 || na > 0);
  cre_spaces_ = IndexSpaceContainer(nc, cre_space);
  ann_spaces_ = IndexSpaceContainer(na, ann_space);
}

template <Statistics S>
OpMaker<S>::OpMaker(const std::wstring& label, ncre nc, nann na,
                    const OpParams& params)
    : OpMaker<S>(label, nc, na) {
  params.validate();

  // set perturbation order
  order_ = params.order;

  // Handle batching indices if specified
  if (!params.batch_ordinals.empty()) {
    SEQUANT_ASSERT(ranges::is_sorted(params.batch_ordinals) &&
                   "OpMaker: batch_ordinals must be sorted");
    mbpt::check_for_batching_space();
    const auto batch_space =
        get_default_context().index_basis_registry()->retrieve_space(L"z");

    container::svector<Index> batch_indices;
    for (const auto& ord : params.batch_ordinals) {
      auto idx = Index(batch_space, ord);
      batch_indices.push_back(idx);
    }
    batch_indices_ = std::move(batch_indices);
  } else if (params.nbatch) {
    SEQUANT_ASSERT(params.nbatch.value() != 0 &&
                   "OpMaker: nbatch cannot be zero");
    mbpt::check_for_batching_space();
    const auto batch_space =
        get_default_context().index_basis_registry()->retrieve_space(L"z");
    batch_indices_ = make_batch_indices(
        IndexSpaceContainer(params.nbatch.value(), batch_space));
  }
}

template <Statistics S>
ExprPtr OpMaker<S>::make_nop(const ExprPtr& t, const IndexContainer& creidxs,
                             const IndexContainer& annidxs) {
  const auto vacuum = get_default_context().vacuum();
  container::svector<IndexSlot> slots;
  bool permutes_labels = false;
  t->visit(
      [&](const ExprPtr& e) {
        if (!e->is<Tensor>()) return;
        const auto& tensor = e->as<Tensor>();
        if (tensor.label() == reserved::antisymm_label() ||
            tensor.label() == reserved::symm_label())
          permutes_labels = true;
        if (tensor.slot_variances().specified())
          for (const IndexSlot slot : tensor.slots()) slots.push_back(slot);
      },
      /* atoms_only = */ true);
  if (slots.empty() && !permutes_labels)
    return ex<NormalOperator<S>>(cre(creidxs), ann(annidxs), vacuum);

  // t holds creidxs in its bra and annidxs in its ket
  const SlotVariances summed_with =
      variances_of_indices(slots, creidxs, annidxs, IndexContainer{});
  auto make_ops = [permutes_labels](const IndexContainer& idxs, Action action,
                                    const SlotVarianceList& variances) {
    container::svector<Op<S>> ops;
    std::size_t slot = 0;
    for (const auto& idx : idxs) {
      // the slots of an (anti)symmetrizer have no variances; its operators
      // create and annihilate functions of the basis, as those of an
      // amplitude operator do
      const SlotVariance variance =
          permutes_labels ? (idx.basis().metric() == IndexBasisMetric::General
                                 ? SlotVariance::Covariant
                                 : SlotVariance::Unspecified)
                          : opposite(variances[slot]);
      ops.emplace_back(idx, action, variance);
      ++slot;
    }
    return ops;
  };
  return ex<NormalOperator<S>>(
      cre(make_ops(creidxs, Action::Create, summed_with.bra)),
      ann(make_ops(annidxs, Action::Annihilate, summed_with.ket)), vacuum);
}

namespace {

/// @return the variances of the slots of the tensor of an operator of class
/// @p opclass that hold @p idxs : a slot whose index is in a basis with a
/// general metric is covariant if the tensor holds matrix elements of the
/// operator (OpClass::Gen) and contravariant if it holds the amplitudes of an
/// expansion (OpClass::Ex, OpClass::Deex); the slots of the (anti)symmetrizers
/// and all other slots have no variance
template <typename Indices>
SlotVarianceList tensor_slot_variances(const std::wstring& label,
                                       OpClass opclass, const Indices& idxs) {
  SlotVarianceList variances;
  if (label == reserved::antisymm_label() || label == reserved::symm_label())
    return variances;
  const auto variance = opclass == OpClass::Gen ? SlotVariance::Covariant
                                                : SlotVariance::Contravariant;
  std::size_t slot = 0;
  for (const Index& idx : idxs) {
    if (idx.basis().metric() == IndexBasisMetric::General)
      variances.set(slot, variance);
    ++slot;
  }
  return variances;
}

}  // namespace

template <Statistics S>
ExprPtr OpMaker<S>::operator()(std::optional<UseDepIdx> dep,
                               std::optional<Symmetry> opsymm_opt,
                               std::optional<std::wstring> grants_of) const {
  auto ibr = get_default_context(Statistics::FermiDirac).index_basis_registry();

  // if not given dep, use mbpt::Context::CSV to determine whether to use
  // dependent indices for pure (de)excitation ops
  const auto csv = get_default_mbpt_context().csv() == mbpt::CSV::Yes;
  const auto opclass = mbpt::to_op_class(label_);

  // The operator tensor's abstract bra<->ket adjoint symmetry is a
  // field-agnostic fact carried by the OpRegistry: general operators are
  // matrix elements of (anti-)Hermitian operators (Hermitian by default),
  // (de)excitation operators (cluster amplitudes etc.) are not. The concrete
  // BraKetSymmetry (Symm vs Conjugate) is derived from the bra/ket indices'
  // IndexBasis::field() (see sequant::base_field) when the Tensor is built, so
  // a real computation sees Hermitian integrals as bra<->ket symmetric while
  // amplitudes stay nonsymmetric.
  const auto op_herm = op_hermiticity(label_);

  if (!dep && csv) {
    if (opclass == OpClass::Ex) {
      if constexpr (assert_enabled()) {
        for ([[maybe_unused]] const auto& s : cre_spaces_) {
          SEQUANT_ASSERT(ibr->contains_unoccupied(s));
        }
      }
      dep = UseDepIdx::Bra;
    } else if (opclass == OpClass::Deex) {
      if constexpr (assert_enabled()) {
        for ([[maybe_unused]] const auto& s : ann_spaces_) {
          SEQUANT_ASSERT(ibr->contains_unoccupied(s));
        }
      }
      dep = UseDepIdx::Ket;
    } else {
      dep = UseDepIdx::None;
    }
  }
  const auto full_label = detail::decorate_with_pert_order(label_, order_);
  const auto normalization = detail::normalization(label_);

  BasisGrant grant;
  // only (de)excitation operators carry grants; a projector names one
  if (grants_of || opclass != OpClass::Gen) {
    const auto registry = get_default_mbpt_context().op_registry();
    const std::wstring& grant_label = grants_of ? *grants_of : full_label;
    if (registry->has_basis_grants(grant_label))
      grant = [registry, grant_label](const IndexSpace& space) {
        return registry->basis_grant(grant_label, space);
      };
  }

  // Builds the operator's tensor for the given slots. Trailing state marks
  // on full_label are stripped and applied via set_states() ourselves,
  // rather than left for the Tensor constructor's own mark adoption: that
  // throws when the mark's normalization would consume a sign (an
  // anti-Hermitian operator's adjoint), which no Tensor can hold but the
  // Product this returns instead can.
  auto make_tensor = [op_herm, opclass, this](
                         std::wstring_view lbl, auto&& b, auto&& k, auto&& a,
                         Symmetry symm, ColumnSymmetry column) -> ExprPtr {
    std::wstring base_label(lbl);
    const auto [adjointed, kconjugated] =
        sequant::split_state_marks(base_label);
    const SlotVariances variances{
        .bra = tensor_slot_variances(label_, opclass, b.value()),
        .ket = tensor_slot_variances(label_, opclass, k.value()),
        .aux = {}};
    Tensor t(std::move(base_label), std::forward<decltype(b)>(b),
             std::forward<decltype(k)>(k), std::forward<decltype(a)>(a),
             TensorSymmetries{.perm = symm,
                              .hermiticity = op_herm,
                              .column = column,
                              .variance = variances});
    if (!adjointed && !kconjugated) return ex<Tensor>(std::move(t));
    const auto sign = t.set_states(adjointed, kconjugated);
    return sign == 1 ? ex<Tensor>(std::move(t))
                     : ex<Product>(sign, ExprPtrList{ex<Tensor>(std::move(t))});
  };

  // if batching indices are present, use them
  if (batch_indices_) {
    return make(
        cre_spaces_, ann_spaces_, batch_indices_.value(),
        [opsymm_opt, full_label, make_tensor](
            const auto& creidxs, const auto& annidxs, const auto& batchidxs,
            Symmetry opsymm) {
          // mbpt operators act on indistinguishable particles, hence are
          // particle (column) symmetric
          return make_tensor(full_label, bra(creidxs), ket(annidxs),
                             aux(batchidxs), opsymm_opt ? *opsymm_opt : opsymm,
                             ColumnSymmetry::Symm);
        },
        dep ? *dep : UseDepIdx::None, normalization, grant);
  }
  // else no batching
  return make(
      cre_spaces_, ann_spaces_,
      [opsymm_opt, full_label, make_tensor](
          const auto& creidxs, const auto& annidxs, Symmetry opsymm) {
        // mbpt operators act on indistinguishable particles, hence are
        // particle (column) symmetric
        return make_tensor(full_label, bra(creidxs), ket(annidxs),
                           sequant::aux{}, opsymm_opt ? *opsymm_opt : opsymm,
                           ColumnSymmetry::Symm);
      },
      dep ? *dep : UseDepIdx::None, normalization, grant);
}

template class OpMaker<Statistics::FermiDirac>;
template class OpMaker<Statistics::BoseEinstein>;

template class Operator<qns_t, Statistics::FermiDirac>;
template class Operator<qns_t, Statistics::BoseEinstein>;

inline namespace op {

namespace tensor {
ExprPtr h(std::size_t k) {
  SEQUANT_ASSERT(k > 0 && k <= 2);
  auto registry = get_default_mbpt_context().op_registry();
  switch (k) {
    case 1:
      switch (get_default_context().vacuum()) {
        case Vacuum::Physical:
          SEQUANT_ASSERT(registry->contains(L"h"));
          return OpMaker<Statistics::FermiDirac>(L"h", 1)();
        case Vacuum::SingleProduct:
          SEQUANT_ASSERT(registry->contains(L"f"));
          return OpMaker<Statistics::FermiDirac>(L"f", 1)();
        case Vacuum::MultiProduct:
          SEQUANT_ASSERT(registry->contains(L"f"));
          return OpMaker<Statistics::FermiDirac>(L"f", 1)();
      }
      SEQUANT_UNREACHABLE;

    case 2:
      SEQUANT_ASSERT(registry->contains(L"g"));
      return OpMaker<Statistics::FermiDirac>(L"g", 2)();
  }

  SEQUANT_ABORT("Unhandled k value");
}

ExprPtr H(std::size_t k) {
  SEQUANT_ASSERT(k > 0 && k <= 2);
  return k == 1 ? tensor::h(1) : tensor::h(1) + tensor::h(2);
}

ExprPtr F(bool use_tensor, const IndexSpace& reference_occupied) {
  auto registry = get_default_mbpt_context().op_registry();
  using sequant::reserved::kronecker_label;
  SEQUANT_ASSERT(registry->contains(L"f"));
  if (use_tensor) {
    return OpMaker<Statistics::FermiDirac>(L"f", 1)();
  } else {  // explicit density matrix construction
    SEQUANT_ASSERT(
        reference_occupied);  // cannot explicitly instantiate fock operator
                              // without providing an occupied indexspace
    // add \bar{g}^{\kappa x}_{\lambda y} \gamma^y_x with x,y in occ_space_type
    auto make_g_contribution = [](const auto& occ_space) {
      auto ibr = get_default_context().index_basis_registry();
      return mbpt::OpMaker<Statistics::FermiDirac>::make(
          OpClass::Gen, {ibr->complete_space(Spin::any)},
          {ibr->complete_space(Spin::any)},
          [=](auto braidxs, auto ketidxs, Symmetry opsymm) {
            auto m1 = Index::make_tmp_index(occ_space);
            auto m2 = Index::make_tmp_index(occ_space);
            SEQUANT_ASSERT(opsymm == Symmetry::Antisymm ||
                           opsymm == Symmetry::Nonsymm);
            if (opsymm == Symmetry::Antisymm) {
              braidxs.push_back(m1);
              ketidxs.push_back(m2);
              return ex<Tensor>(L"g", bra(std::move(braidxs)),
                                ket(std::move(ketidxs)), Symmetry::Antisymm) *
                     make_identity(m2, m1);
            } else {  // opsymm == Symmetry::Nonsymm
              auto braidx_J = braidxs;
              braidx_J.push_back(m1);
              auto ketidxs_J = ketidxs;
              ketidxs_J.push_back(m2);
              auto braidx_K = braidxs;
              braidx_K.push_back(m1);
              auto ketidxs_K = ketidxs;
              using std::begin;
              ketidxs_K.emplace(begin(ketidxs_K), m2);
              // g is an integral over indistinguishable particles, hence is
              // particle (column) symmetric (which the Antisymm branch above
              // gets implicitly, but Nonsymm perm does not)
              return (ex<Tensor>(L"g", bra(std::move(braidx_J)),
                                 ket(std::move(ketidxs_J)), Symmetry::Nonsymm,
                                 std::nullopt, ColumnSymmetry::Symm) -
                      ex<Tensor>(L"g", bra(std::move(braidx_K)),
                                 ket(std::move(ketidxs_K)), Symmetry::Nonsymm,
                                 std::nullopt, ColumnSymmetry::Symm)) *
                     make_identity(m2, m1);
            }
          });
    };
    auto ibr = get_default_context().index_basis_registry();
    SEQUANT_ASSERT(registry->contains(L"h"));
    return OpMaker<Statistics::FermiDirac>(L"h", 1)() +
           make_g_contribution(reference_occupied);
  }
}

ExprPtr θ(std::size_t K) {
  SEQUANT_ASSERT(get_default_mbpt_context().op_registry()->contains(L"θ"));
  return OpMaker<Statistics::FermiDirac>(L"θ", K)();
}

ExprPtr t(std::size_t K) {
  SEQUANT_ASSERT(get_default_mbpt_context().op_registry()->contains(L"t"));
  return OpMaker<Statistics::FermiDirac>(L"t", K)();
}

ExprPtr T(std::size_t K, bool skip1) {
  SEQUANT_ASSERT(K > (skip1 ? 1 : 0));
  SEQUANT_ASSERT(get_default_mbpt_context().op_registry()->contains(L"t"));
  ExprPtr result;
  for (auto k = skip1 ? 2ul : 1ul; k <= K; ++k) {
    result += tensor::t(k);
  }
  return result;
}

ExprPtr λ(std::size_t K) {
  SEQUANT_ASSERT(get_default_mbpt_context().op_registry()->contains(L"λ"));
  return OpMaker<Statistics::FermiDirac>(L"λ", K)();
}

ExprPtr Λ(std::size_t K, bool skip1) {
  SEQUANT_ASSERT(K > (skip1 ? 1 : 0));
  SEQUANT_ASSERT(get_default_mbpt_context().op_registry()->contains(L"λ"));
  ExprPtr result;
  for (auto k = (skip1 ? 2ul : 1ul); k <= K; ++k) {
    result += tensor::λ(k);
  }
  return result;
}

ExprPtr r(nann na, ncre nc, const cre<IndexSpace>& cre_space,
          const ann<IndexSpace>& ann_space) {
  SEQUANT_ASSERT(get_default_mbpt_context().op_registry()->contains(L"R"));
  return OpMaker<Statistics::FermiDirac>(L"R", nc, na, cre_space, ann_space)();
}
ExprPtr r(nₚ np, nₕ nh) {
  SEQUANT_ASSERT(np >= 0 && nh >= 0);
  SEQUANT_ASSERT(get_default_mbpt_context().op_registry()->contains(L"R"));
  return OpMaker<Statistics::FermiDirac>(L"R", ncre(np.value()),
                                         nann(nh.value()))();
}

ExprPtr l(nann na, ncre nc, const cre<IndexSpace>& cre_space,
          const ann<IndexSpace>& ann_space) {
  SEQUANT_ASSERT(get_default_mbpt_context().op_registry()->contains(L"L"));
  return OpMaker<Statistics::FermiDirac>(L"L", nc, na, cre_space, ann_space)();
}

ExprPtr l(nₚ np, nₕ nh) {
  SEQUANT_ASSERT(np >= 0 && nh >= 0);
  SEQUANT_ASSERT(get_default_mbpt_context().op_registry()->contains(L"L"));
  return OpMaker<Statistics::FermiDirac>(L"L", ncre(nh.value()),
                                         nann(np.value()))();
}

ExprPtr P(nₚ np, nₕ nh, std::optional<std::wstring> grants_of) {
  if (np != nh)
    SEQUANT_ASSERT(
        get_default_context().spbasis() != SPBasis::Spinfree &&
        "Spinfree basis does not support non-particle conserving projectors");
  return get_default_context().spbasis() == SPBasis::Spinfree
             ? tensor::S(-nh /* nh == np */, std::move(grants_of))
             : tensor::A(-np, -nh, std::move(grants_of));
}

ExprPtr A(nₚ np, nₕ nh, std::optional<std::wstring> grants_of) {
  SEQUANT_ASSERT(!(np == 0 && nh == 0));
  // if one of them is not zero, nh and np should have the same sign
  if (np != 0 && nh != 0) {
    SEQUANT_ASSERT((np > 0 && nh > 0) || (np < 0 && nh < 0));
  }

  container::svector<IndexSpace> creators;
  container::svector<IndexSpace> annihilators;
  if (nh > 0)  // ex
    for ([[maybe_unused]] auto i : ranges::views::iota(0, nh))
      annihilators.emplace_back(get_hole_space(Spin::any));
  else if (nh < 0)  // deex
    for ([[maybe_unused]] auto i : ranges::views::iota(0, -nh))
      creators.emplace_back(get_hole_space(Spin::any));
  if (np > 0)  // ex
    for ([[maybe_unused]] auto i : ranges::views::iota(0, np))
      creators.emplace_back(get_particle_space(Spin::any));
  else if (np < 0)  // deex
    for ([[maybe_unused]] auto i : ranges::views::iota(0, -np))
      annihilators.emplace_back(get_particle_space(Spin::any));
  // don't populate if rank is zero

  std::optional<OpMaker<Statistics::FermiDirac>::UseDepIdx> dep;
  if (get_default_mbpt_context().csv() == mbpt::CSV::Yes)
    dep = (np > 0 || nh > 0) ? OpMaker<Statistics::FermiDirac>::UseDepIdx::Bra
                             : OpMaker<Statistics::FermiDirac>::UseDepIdx::Ket;
  return OpMaker<Statistics::FermiDirac>(reserved::antisymm_label(),
                                         cre(creators), ann(annihilators))(
      dep, {Symmetry::Antisymm}, std::move(grants_of));
}

ExprPtr S(std::int64_t K, std::optional<std::wstring> grants_of) {
  SEQUANT_ASSERT(K != 0);
  container::svector<IndexSpace> creators;
  container::svector<IndexSpace> annihilators;
  if (K > 0)  // ex
    for ([[maybe_unused]] auto i : ranges::views::iota(0, K))
      annihilators.emplace_back(get_hole_space(Spin::any));
  else  // deex
    for ([[maybe_unused]] auto i : ranges::views::iota(0, -K))
      creators.emplace_back(get_hole_space(Spin::any));
  if (K > 0)  // ex
    for ([[maybe_unused]] auto i : ranges::views::iota(0, K))
      creators.emplace_back(get_particle_space(Spin::any));
  else  // deex
    for ([[maybe_unused]] auto i : ranges::views::iota(0, -K))
      annihilators.emplace_back(get_particle_space(Spin::any));

  std::optional<OpMaker<Statistics::FermiDirac>::UseDepIdx> dep;
  if (get_default_mbpt_context().csv() == mbpt::CSV::Yes)
    dep = K > 0 ? OpMaker<Statistics::FermiDirac>::UseDepIdx::Bra
                : OpMaker<Statistics::FermiDirac>::UseDepIdx::Ket;
  return OpMaker<Statistics::FermiDirac>(reserved::symm_label(), cre(creators),
                                         ann(annihilators))(
      dep, {Symmetry::Nonsymm}, std::move(grants_of));
}

ExprPtr Hʼ(std::size_t R, const OpParams& params) {
  params.validate();
  SEQUANT_ASSERT(R > 0 && "Operator rank must be > 0");
  SEQUANT_ASSERT(get_default_mbpt_context().op_registry()->contains(L"h"));
  return OpMaker<Statistics::FermiDirac>(L"h", ncre(R), nann(R), params)();
}

ExprPtr tʼ(std::size_t K, const OpParams& params) {
  params.validate();
  SEQUANT_ASSERT(K > 0 && "Operator rank must be > 0");
  SEQUANT_ASSERT(get_default_mbpt_context().op_registry()->contains(L"t"));
  return OpMaker<Statistics::FermiDirac>(L"t", ncre(K), nann(K), params)();
}

ExprPtr Tʼ(std::size_t K, const OpParams& params) {
  params.validate();
  if (params.skip1) SEQUANT_ASSERT(K > 1);
  SEQUANT_ASSERT(get_default_mbpt_context().op_registry()->contains(L"t"));
  ExprPtr result;
  for (auto k = (params.skip1 ? 2ul : 1ul); k <= K; ++k) {
    result += tensor::tʼ(k, {.order = params.order,
                             .nbatch = params.nbatch,
                             .batch_ordinals = params.batch_ordinals,
                             .skip1 = false});
  }
  return result;
}

ExprPtr λʼ(std::size_t K, const OpParams& params) {
  params.validate();
  SEQUANT_ASSERT(K > 0 && "Operator rank must be > 0");
  SEQUANT_ASSERT(get_default_mbpt_context().op_registry()->contains(L"λ"));
  return OpMaker<Statistics::FermiDirac>(L"λ", ncre(K), nann(K), params)();
}

ExprPtr Λʼ(std::size_t K, const OpParams& params) {
  params.validate();
  if (params.skip1) SEQUANT_ASSERT(K > 1);
  SEQUANT_ASSERT(get_default_mbpt_context().op_registry()->contains(L"λ"));
  ExprPtr result;
  for (auto k = (params.skip1 ? 2ul : 1ul); k <= K; ++k) {
    result += tensor::λʼ(k, {.order = params.order,
                             .nbatch = params.nbatch,
                             .batch_ordinals = params.batch_ordinals,
                             .skip1 = false});
  }
  return result;
}
}  // namespace tensor

ExprPtr h(std::size_t k) {
  SEQUANT_ASSERT(k > 0 && k <= 2);
  auto registry = get_default_mbpt_context().op_registry();
  switch (k) {
    case 1:
      return ex<op_t>(
          [vacuum = get_default_context().vacuum(),
           registry]() -> std::wstring_view {
            switch (vacuum) {
              case Vacuum::Physical:
                SEQUANT_ASSERT(registry->contains(L"h"));
                return L"h";
              case Vacuum::SingleProduct:
                SEQUANT_ASSERT(registry->contains(L"f"));
                return L"f";
              case Vacuum::MultiProduct:
                SEQUANT_ASSERT(registry->contains(L"f"));
                return L"f";
            }

            SEQUANT_UNREACHABLE;
          },
          [=]() -> ExprPtr { return tensor::h(1); },
          [=](qnc_t& qns) {
            qnc_t op_qnc_t = general_type_qns(1);
            qns = combine(op_qnc_t, qns);
          });

    case 2:
      SEQUANT_ASSERT(registry->contains(L"g"));
      return ex<op_t>([]() -> std::wstring_view { return L"g"; },
                      [=]() -> ExprPtr { return tensor::h(2); },
                      [=](qnc_t& qns) {
                        qnc_t op_qnc_t = general_type_qns(2);
                        qns = combine(op_qnc_t, qns);
                      });
  }

  SEQUANT_ABORT("Unhandled k value");
}

ExprPtr H(std::size_t k) {
  SEQUANT_ASSERT(k > 0 && k <= 2);
  return k == 1 ? h(1) : h(1) + h(2);
}

ExprPtr θ(std::size_t K) {
  SEQUANT_ASSERT(K > 0);
  SEQUANT_ASSERT(get_default_mbpt_context().op_registry()->contains(L"θ"));
  return ex<op_t>([]() -> std::wstring_view { return L"θ"; },
                  [=]() -> ExprPtr { return tensor::θ(K); },
                  [=](qnc_t& qns) {
                    qnc_t op_qnc_t = general_type_qns(K);
                    qns = combine(op_qnc_t, qns);
                  });
}

ExprPtr ã(std::size_t rank) {
  SEQUANT_ASSERT(rank > 0, "mbpt::op::ã: rank must be >= 1");
  SEQUANT_ASSERT(get_default_mbpt_context().op_registry()->contains(L"ã"));

  // {ã^{p_1..p_r}_{p_{r+1}..p_{2r}}} over the complete space (general,
  // particle-conserving qns).
  return ex<op_t>([]() -> std::wstring_view { return L"ã"; },
                  [rank]() -> ExprPtr {
                    const auto space = get_complete_space(Spin::any);
                    container::svector<Index> cres, anns;
                    cres.reserve(rank);
                    anns.reserve(rank);
                    for (std::size_t i = 0; i < rank; ++i) {
                      cres.emplace_back(space, i + 1);
                      anns.emplace_back(space, rank + i + 1);
                    }
                    return ex<FNOperator>(cre(cres), ann(anns));
                  },
                  [rank](qnc_t& qns) {
                    qnc_t op_qnc_t = general_type_qns(rank);
                    qns = combine(op_qnc_t, qns);
                  });
}

ExprPtr t(std::size_t K) {
  SEQUANT_ASSERT(K > 0);
  SEQUANT_ASSERT(get_default_mbpt_context().op_registry()->contains(L"t"));
  return ex<op_t>([]() -> std::wstring_view { return L"t"; },
                  [=]() -> ExprPtr { return tensor::t(K); },
                  [=](qnc_t& qns) {
                    qnc_t op_qnc_t = excitation_type_qns(K);
                    qns = combine(op_qnc_t, qns);
                  });
}

ExprPtr T(std::size_t K, bool skip1) {
  SEQUANT_ASSERT(K > (skip1 ? 1 : 0));
  SEQUANT_ASSERT(get_default_mbpt_context().op_registry()->contains(L"t"));
  ExprPtr result;
  for (auto k = skip1 ? 2ul : 1ul; k <= K; ++k) {
    result += t(k);
  }
  return result;
}

ExprPtr λ(std::size_t K) {
  SEQUANT_ASSERT(K > 0);
  SEQUANT_ASSERT(get_default_mbpt_context().op_registry()->contains(L"λ"));
  return ex<op_t>([]() -> std::wstring_view { return L"λ"; },
                  [=]() -> ExprPtr { return tensor::λ(K); },
                  [=](qnc_t& qns) {
                    qnc_t op_qnc_t = deexcitation_type_qns(K);
                    qns = combine(op_qnc_t, qns);
                  });
}

ExprPtr Λ(std::size_t K, bool skip1) {
  SEQUANT_ASSERT(K > (skip1 ? 1 : 0));
  SEQUANT_ASSERT(get_default_mbpt_context().op_registry()->contains(L"λ"));
  ExprPtr result;
  for (auto k = (skip1 ? 2ul : 1ul); k <= K; ++k) {
    result += λ(k);
  }
  return result;
}

ExprPtr F(bool use_f_tensor, const IndexSpace& occupied_density) {
  SEQUANT_ASSERT(get_default_mbpt_context().op_registry()->contains(L"f"));
  if (use_f_tensor) {
    return ex<op_t>(
        []() -> std::wstring_view { return L"f"; },
        [=]() -> ExprPtr { return tensor::F(true, occupied_density); },
        [=](qnc_t& qns) {
          qnc_t op_qnc_t = general_type_qns(1);
          qns = combine(op_qnc_t, qns);
        });
  } else {
    throw Exception("non-tensor use at operator level not yet supported");
  }
}

ExprPtr A(nₚ np, nₕ nh, std::optional<std::wstring> grants_of) {
  SEQUANT_ASSERT(!(nh == 0 && np == 0));
  // if one of them is not zero, nh and np should have the same sign
  if (nh != 0 && np != 0) {
    SEQUANT_ASSERT((nh > 0 && np > 0) || (nh < 0 && np < 0));
  }
  // if np or nh is negative, it's a deexcitation operator
  const auto deexcitation = (np < 0 || nh < 0);

  auto particle_space = get_particle_space(Spin::any);
  auto hole_space = get_hole_space(Spin::any);
  return ex<op_t>(
      []() -> std::wstring_view { return reserved::antisymm_label(); },
      [=]() -> ExprPtr { return tensor::A(np, nh, grants_of); },
      [=](qnc_t& qns) {
        const std::size_t abs_nh = std::abs(nh);
        const std::size_t abs_np = std::abs(np);
        if (deexcitation) {
          qnc_t op_qnc_t = generic_deexcitation_qns(abs_np, abs_nh,
                                                    particle_space, hole_space);
          qns = combine(op_qnc_t, qns);
        } else {
          qnc_t op_qnc_t = generic_excitation_qns(abs_np, abs_nh,
                                                  particle_space, hole_space);
          qns = combine(op_qnc_t, qns);
        }
      });
}

ExprPtr S(std::int64_t K, std::optional<std::wstring> grants_of) {
  SEQUANT_ASSERT(K != 0);
  return ex<op_t>([]() -> std::wstring_view { return reserved::symm_label(); },
                  [=]() -> ExprPtr { return tensor::S(K, grants_of); },
                  [=](qnc_t& qns) {
                    const std::size_t abs_K = std::abs(K);
                    if (K < 0) {
                      qnc_t op_qnc_t = deexcitation_type_qns(abs_K);
                      qns = combine(op_qnc_t, qns);
                    } else {
                      qnc_t op_qnc_t = excitation_type_qns(abs_K);
                      qns = combine(op_qnc_t, qns);
                    }
                  });
}

ExprPtr P(nₚ np, nₕ nh, std::optional<std::wstring> grants_of) {
  if (get_default_context().spbasis() == SPBasis::Spinfree) {
    SEQUANT_ASSERT(
        nh == np &&
        "Only particle number conserving cases are supported with spinfree "
        "basis for now");
    const auto K = np;  // K = np = nh
    return S(-K, std::move(grants_of));
  } else {
    SEQUANT_ASSERT(get_default_context().spbasis() == SPBasis::Spinor);
    return A(-np, -nh, std::move(grants_of));
  }
}

ExprPtr Hʼ(std::size_t R, const OpParams& params) {
  SEQUANT_ASSERT(R > 0);
  SEQUANT_ASSERT(get_default_mbpt_context().op_registry()->contains(L"h"));
  return ex<op_t>([]() -> std::wstring_view { return L"h"; },
                  [R, params]() -> ExprPtr { return tensor::Hʼ(R, params); },
                  [R](qnc_t& qns) { qns = combine(general_type_qns(R), qns); },
                  params);
}

ExprPtr tʼ(std::size_t K, const OpParams& params) {
  SEQUANT_ASSERT(K > 0);
  SEQUANT_ASSERT(get_default_mbpt_context().op_registry()->contains(L"t"));
  return ex<op_t>(
      []() -> std::wstring_view { return L"t"; },
      [K, params]() -> ExprPtr { return tensor::tʼ(K, params); },
      [K](qnc_t& qns) { qns = combine(excitation_type_qns(K), qns); }, params);
}

ExprPtr Tʼ(std::size_t K, const OpParams& params) {
  params.validate();
  SEQUANT_ASSERT(K > (params.skip1 ? 1 : 0));
  SEQUANT_ASSERT(get_default_mbpt_context().op_registry()->contains(L"t"));
  ExprPtr result;
  for (auto k = (params.skip1 ? 2ul : 1ul); k <= K; ++k) {
    result += tʼ(k, {.order = params.order,
                     .nbatch = params.nbatch,
                     .batch_ordinals = params.batch_ordinals,
                     .skip1 = false});
  }
  return result;
}

ExprPtr λʼ(std::size_t K, const OpParams& params) {
  SEQUANT_ASSERT(K > 0);
  SEQUANT_ASSERT(get_default_mbpt_context().op_registry()->contains(L"λ"));
  return ex<op_t>(
      []() -> std::wstring_view { return L"λ"; },
      [K, params]() -> ExprPtr { return tensor::λʼ(K, params); },
      [K](qnc_t& qns) { qns = combine(deexcitation_type_qns(K), qns); },
      params);
}

ExprPtr Λʼ(std::size_t K, const OpParams& params) {
  params.validate();
  SEQUANT_ASSERT(K > (params.skip1 ? 1 : 0));
  SEQUANT_ASSERT(get_default_mbpt_context().op_registry()->contains(L"λ"));
  ExprPtr result;
  for (auto k = (params.skip1 ? 2ul : 1ul); k <= K; ++k) {
    result += λʼ(k, {.order = params.order,
                     .nbatch = params.nbatch,
                     .batch_ordinals = params.batch_ordinals,
                     .skip1 = false});
  }
  return result;
}

ExprPtr r(nann na, ncre nc, const cre<IndexSpace>& cre_space,
          const ann<IndexSpace>& ann_space) {
  SEQUANT_ASSERT(get_default_mbpt_context().op_registry()->contains(L"R"));
  return ex<op_t>(
      []() -> std::wstring_view { return L"R"; },
      [=]() -> ExprPtr { return tensor::r(na, nc, cre_space, ann_space); },
      [=](qnc_t& qns) {
        // ex -> creators in particle_space, annihilators in
        // hole_space
        qns = combine(
            generic_excitation_qns(/*particle_rank*/ nc,
                                   /*hole_rank*/ na, cre_space, ann_space),
            qns);
      });
}

ExprPtr r(nₚ np, nₕ nh) {
  return r(nann(nh), ncre(np), cre(get_particle_space(Spin::any)),
           ann(get_hole_space(Spin::any)));
}

ExprPtr l(nann na, ncre nc, const cre<IndexSpace>& cre_space,
          const ann<IndexSpace>& ann_space) {
  SEQUANT_ASSERT(get_default_mbpt_context().op_registry()->contains(L"L"));
  return ex<op_t>(
      []() -> std::wstring_view { return L"L"; },
      [=]() -> ExprPtr { return tensor::l(na, nc, cre_space, ann_space); },
      [=](qnc_t& qns) {
        // deex -> creators in hole_space, annihilators in
        // particle_space
        qns = combine(
            generic_deexcitation_qns(
                /*particle_rank*/ na, /*hole_rank*/ nc, ann_space, cre_space),
            qns);
      });
}

ExprPtr l(nₚ np, nₕ nh) {
  return l(nann(np), ncre(nh), cre(get_hole_space(Spin::any)),
           ann(get_particle_space(Spin::any)));
}

ExprPtr R(nann na, ncre nc, const cre<IndexSpace>& cre_space,
          const ann<IndexSpace>& ann_space) {
  SEQUANT_ASSERT(na > 0 || nc > 0);
  SEQUANT_ASSERT(get_default_mbpt_context().op_registry()->contains(L"R"));
  ExprPtr result;
  for (const auto& [ra, rc] : detail::descending_rank_pairs(na, nc))
    result += r(nann(ra), ncre(rc), cre_space, ann_space);
  return result;
}

ExprPtr R(nₚ np, nₕ nh) {
  return R(nann(nh), ncre(np), cre(get_particle_space(Spin::any)),
           ann(get_hole_space(Spin::any)));
}

ExprPtr L(nann na, ncre nc, const cre<IndexSpace>& cre_space,
          const ann<IndexSpace>& ann_space) {
  SEQUANT_ASSERT(na > 0 || nc > 0);
  SEQUANT_ASSERT(get_default_mbpt_context().op_registry()->contains(L"L"));
  ExprPtr result;
  for (const auto& [ra, rc] : detail::descending_rank_pairs(na, nc))
    result += l(nann(ra), ncre(rc), cre_space, ann_space);
  return result;
}

ExprPtr L(nₚ np, nₕ nh) {
  return L(nann(np), ncre(nh), cre(get_hole_space(Spin::any)),
           ann(get_particle_space(Spin::any)));
}

qns_t apply_to_vac(const ExprPtr& expr) {
  SEQUANT_ASSERT(expr.is<op_t>() || expr.is<Product>());
  qns_t qns;
  if (expr.is<op_t>()) {
    qns = expr.as<op_t>()();
  } else if (expr.is<Product>()) {
    const auto& op_product = expr.as<Product>();
    for (auto& op_ptr :
         ranges::views::reverse(op_product.nonscalar_factors())) {
      SEQUANT_ASSERT(op_ptr->template is<op_t>());
      const auto& op = op_ptr->template as<op_t>();
      qns = op(qns);
    }
  }
  return qns;
}

bool can_change_qns(const ExprPtr& op_or_op_product, const qns_t& target_qns,
                    const qns_t& source_qns) {
  qns_t qns = source_qns;
  if (op_or_op_product.is<Product>() || op_or_op_product.is<op_t>()) {
    auto qnc = apply_to_vac(op_or_op_product);
    qns = combine(qnc, qns);  // apply the operator qnc on the source qns
    return qns.overlaps_with(target_qns);
  } else
    throw Exception(
        "sequant::mbpt::sr::contains_rank(op_or_op_product): op_or_op_product "
        "must be mbpt::sr::op_t or Product thereof");
}

bool raises_vacuum_up_to_rank(const ExprPtr& op_or_op_product,
                              const unsigned long k) {
  SEQUANT_ASSERT(op_or_op_product.is<op_t>() || op_or_op_product.is<Product>());

  return can_change_qns(op_or_op_product, interval_excitation_type_qns(k));
}

bool lowers_rank_or_lower_to_vacuum(const ExprPtr& op_or_op_product,
                                    const unsigned long k) {
  SEQUANT_ASSERT(op_or_op_product.is<op_t>() || op_or_op_product.is<Product>());
  return can_change_qns(op_or_op_product, qns_t{},
                        interval_excitation_type_qns(k));
}

bool raises_vacuum_to_rank(const ExprPtr& op_or_op_product,
                           const unsigned long k) {
  SEQUANT_ASSERT(op_or_op_product.is<op_t>() || op_or_op_product.is<Product>());
  return can_change_qns(op_or_op_product, excitation_type_qns(k));
}

bool lowers_rank_to_vacuum(const ExprPtr& op_or_op_product,
                           const unsigned long k) {
  SEQUANT_ASSERT(op_or_op_product.is<op_t>() || op_or_op_product.is<Product>());
  return can_change_qns(op_or_op_product, qns_t{}, excitation_type_qns(k));
}

namespace tensor {

namespace {

/// @return the space that the RDMs of ref_av are restricted to, for the
/// context in effect: the part of the reference-occupied space that the Wick
/// vacuum does not occupy, i.e. all of it relative to Vacuum::Physical
const IndexSpace& rdm_space() {
  const auto& ctx = get_default_context();
  const auto ibr = ctx.index_basis_registry();
  return ctx.vacuum() == Vacuum::Physical
             ? ibr->reference_occupied_space(Spin::any)
             : ibr->active_space(Spin::any);
}

/// @return the Index comparer that moves the indices of rdm_space() to the
/// front and otherwise defers to @p base ; one object per @p base , so that the
/// scopes of successive calls have the same canonicalization configuration,
/// hence the same Context::version()
std::shared_ptr<const tensor_index_comparer_t> active_first_index_comparer(
    std::shared_ptr<const tensor_index_comparer_t> base) {
  static std::mutex mtx;
  // a comparer holds its base alive, so the key cannot come to denote another
  static container::map<const tensor_index_comparer_t*,
                        std::shared_ptr<const tensor_index_comparer_t>>
      comparers;
  std::scoped_lock lock(mtx);
  auto& result = comparers[base.get()];
  if (!result)
    result = std::make_shared<const tensor_index_comparer_t>(
        [base](const Index& idx1, const Index& idx2) -> bool {
          // for the context in effect, i.e. of the scope that installs this
          // comparer
          const auto active_type = rdm_space().type();
          const auto idx1_active = idx1.space().type() == active_type;
          const auto idx2_active = idx2.space().type() == active_type;
          if (idx1_active) {
            if (idx2_active)
              return (*base)(idx1, idx2);
            else
              return true;
          } else {
            if (idx2_active)
              return false;
            else
              return (*base)(idx1, idx2);
          }
        });
  return result;
}

}  // namespace

ExprPtr expectation_value_impl(ExprPtr expr, OpConnections<int> connect,
                               OpConnections<int> avoid, bool use_top,
                               bool full_contractions) {
  // Pull scalar factors  out of a Product before WickTheorem sees it.
  // Extracted factors are reattached to the result after Wick evaluation.
  container::svector<ExprPtr> scalar_factors;
  if (expr.is<Product>()) {
    const auto& prod = expr.as<Product>();
    scalar_factors =
        prod.scalar_factors() | ranges::to<container::svector<ExprPtr>>;
    if (!scalar_factors.empty()) {
      expr = ex<Product>(prod.scalar(), prod.nonscalar_factors());
    }
  }

  simplify(expr);

  auto restore_scalars = [&scalar_factors](ExprPtr& r) {
    if (!scalar_factors.empty()) {
      ranges::for_each(scalar_factors, [&r](const auto& s) { r = r * s; });
      simplify(r);
    }
  };

  // relative to a MultiProduct vacuum WickTheorem expresses the reference
  // expectation value in γ, η and κ, leaving no operators to replace by RDMs
  const bool multiproduct =
      get_default_context().vacuum() == Vacuum::MultiProduct;

  auto ibr = get_default_context().index_basis_registry();
  const auto spinor = get_default_context().spbasis() == SPBasis::Spinor;
  // convention is to use different label for spin-orbital and spin-free RDM
  const auto& rdm_label =
      spinor ? density::rdm_label() : density::spinfree_rdm_label();

  // N.B. reference < vacuum is not yet supported
  const auto vacuum_occupied = detail::vacuum_occupied_type();
  const auto reference_occupied =
      ibr->reference_occupied_space(/* nulltype_ok = */ true);
  if (reference_occupied.intersection(vacuum_occupied) != vacuum_occupied) {
    throw Exception(
        "mbpt::tensor::expectation_value_impl: vacuum occupied orbitals must "
        "be same as or "
        "subset of the reference orbital set.");
  }

  // the operators that connect and avoid name are fermionic
  WickTheorem<Statistics::Arbitrary> wick{expr};
  wick.use_topology(use_top).set_nop_connections(connect,
                                                 Statistics::FermiDirac);
  if (!avoid.empty())
    wick.set_nop_avoided_connections(avoid, Statistics::FermiDirac);
  // the bosonic reference is the bosonic vacuum, so the bosonic operators are
  // fully contracted
  wick.full_contractions(full_contractions, Statistics::FermiDirac);
  auto result = wick.compute(/* count_only = */ false,
                             /* skip_input_canonicalization? true since already
                                did simplification above */
                             true);
  simplify(result);

  if (Logger::instance().wick_stats) {
    std::wcout << "WickTheorem stats: # of contractions attempted = "
               << wick.stats().num_attempted_contractions
               << " # of useful contractions = "
               << wick.stats().num_useful_contractions << std::endl;
  }
  // only need to handle the special case where the dense(at least partially
  // occupied) states, contain additional functions to the vacuum_occupied.
  // including a density occupied partition using a "single-reference" method
  // will replace FNOPs with RDMs. i.e. "multi-reference" RDM replacement rules
  // work in the limit of one reference.
  const bool physical = get_default_context().vacuum() == Vacuum::Physical;
  if (multiproduct || !reference_occupied ||
      (!physical && ibr->reference_occupied_space(Spin::any) ==
                        ibr->vacuum_occupied_space(Spin::any))) {
    restore_scalars(result);
    return result;
  } else {
    const auto target_rdm_space_type = rdm_space();

    // STEP1. replace NOPs by RDM
    auto replace_nop_with_rdm = [&rdm_label](ExprPtr& exptr) {
      auto replace = [&rdm_label](const auto& nop) -> ExprPtr {
        // the reference has a definite number of particles
        if (nop.ncreators() != nop.nannihilators()) return ex<Constant>(0);
        return density::rdm_from_nop(nop, rdm_label);
      };

      if (exptr.template is<FNOperator>()) {
        exptr = replace(exptr.template as<FNOperator>());
      } else if (exptr.template is<BNOperator>()) {
        exptr = replace(exptr.template as<BNOperator>());
      }
    };
    result->visit(replace_nop_with_rdm, true);
    replace_nop_with_rdm(result);

    // STEP 2: project RDM indices onto the target RDM subspace
    // since RDM indices only make sense within a single TN expand + flatten
    // first, then do the projection individually for each TN
    expand(result);
    // flatten(result);  // TODO where is flatten?
    auto project_rdm_indices_to_target = [&](ExprPtr& exptr) {
      const auto named_indices =
          CanonicalizeOptions::default_options().named_indices;
      auto impl_for_single_tn = [&](const ExprPtr& term) -> ExprPtr {
        auto product_ptr =
            term.is<Product>()
                ? term.as<Product>().clone().as_shared_ptr<Product>()
                : std::make_shared<Product>(ExprPtrList{term->clone()});
        // visit every bra and ket slot of every tensor in the TN
        auto for_each_slot_in_tn = [](const auto& product_ptr, const auto& op) {
          ranges::for_each(product_ptr->factors(), [&](auto& factor) {
            auto tensor_ptr = std::dynamic_pointer_cast<AbstractTensor>(factor);
            if (tensor_ptr) {
              for (const IndexSlot slot : tensor_ptr->_slots())
                if (slot.type() != SlotType::Aux) op(slot, *tensor_ptr);
            }
          });
        };

        // extract RDM-only (with their slot) and all indices
        struct RDMSlot {
          bool in_bra;
          SlotVariance variance;
        };
        container::map<Index, RDMSlot> rdm_slots;
        container::set<Index> rdm_indices_in_bra_and_ket;
        std::set<Index, Index::LabelCompare> all_indices;
        auto retrieve_rdm_and_all_indices =
            [&rdm_slots, &rdm_indices_in_bra_and_ket, &all_indices, &rdm_label](
                const IndexSlot& slot, const auto& tensor) {
              all_indices.insert(slot.index());
              if (tensor._label() == rdm_label) {
                const bool in_bra = slot.type() == SlotType::Bra;
                const auto [it, inserted] = rdm_slots.emplace(
                    slot.index(), RDMSlot{in_bra, slot.variance()});
                if (!inserted && it->second.in_bra != in_bra)
                  rdm_indices_in_bra_and_ket.insert(slot.index());
              }
            };
        for_each_slot_in_tn(product_ptr, retrieve_rdm_and_all_indices);
        if (rdm_slots.empty()) return product_ptr;

        // compute RDM->target replacement rules. An RDM index is external if
        // it is named in the context or, without named indices, occurs in a
        // single bra or ket slot of the term. A dummy index is summed over the
        // target space, so it is replaced by a target-space index. An external
        // index keeps its label: the RDM vanishes outside the target space, so
        // if the index's space extends beyond it the RDM gets a target-space
        // index instead and a Kronecker delta ties the two (bra/ket placement
        // as in WickTheorem's contractions). The target-space index is in the
        // basis of the index it replaces. An index in a named basis that has
        // no registered part in the target space is projected on the target
        // space's own basis instead (see detail::projected_on()): dummy or
        // not, it keeps its label outside the RDM, to which its overlap with
        // the target-space index ties it
        const auto index_counts = get_used_indices_with_counts(product_ptr);
        // an index in a single bra or ket slot cannot be summed over, so the
        // named indices must include it; aux slots carry no such constraint
        auto in_single_braket_slot = [](const IndexSlotCounters& counts) {
          return counts.bra + counts.ket == 1;
        };
        if (named_indices) {
          for (const auto& [idx, counts] : index_counts) {
            if (in_single_braket_slot(counts) && !named_indices->contains(idx))
              enforce_failed(
                  "ref_av: index " + toUtf8(idx.full_label()) +
                  " occurs in a single bra or ket slot of a term, so it is "
                  "external, but it is not among the context's named indices");
          }
        }
        auto is_external = [&](const Index& idx) {
          if (named_indices) return named_indices->contains(idx);
          const auto count_it = index_counts.find(idx);
          SEQUANT_ASSERT(count_it != index_counts.end());
          return in_single_braket_slot(count_it->second);
        };
        container::map<Index, Index> replacement_rules;
        container::map<Index, Index> rdm_replacement_rules;
        container::svector<ExprPtr> restrictions;
        for (const auto& [idx, rdm_slot] : rdm_slots) {
          const auto target_type =
              ibr->intersection(idx.space(), target_rdm_space_type);
          // the RDM vanishes outside the target space
          if (!target_type) return ex<Constant>(0);
          const bool external = is_external(idx);
          if (external && target_type == idx.space()) continue;
          using sequant::detail::projection_relation;
          const Index target =
              sequant::detail::tmp_projected_on(*ibr, target_type, idx);
          const bool projected =
              ibr->is_projection_on_own_basis(idx.basis(), target.basis());
          if (projected && rdm_indices_in_bra_and_ket.contains(idx))
            throw Exception(
                "ref_av: index " + toUtf8(idx.full_label()) +
                " is in the bra and the ket of an RDM, in a basis that has "
                "no registered part in the space the RDM is restricted to");
          const bool keeps_label = external || projected;
          (keeps_label ? rdm_replacement_rules : replacement_rules)
              .emplace(idx, target);
          // the slot of idx stands for the RDM's slot, that of target is
          // summed with it
          if (keeps_label) {
            const SlotVariance variance = rdm_slot.variance;
            restrictions.emplace_back(
                rdm_slot.in_bra
                    ? projection_relation(*ibr, idx, target, variance,
                                          opposite(variance))
                    : projection_relation(*ibr, target, idx, opposite(variance),
                                          variance));
          }
        }

        if (!replacement_rules.empty()) {
          sequant::detail::apply_index_replacement_rules(
              product_ptr, replacement_rules, all_indices);
        }
        // an external or a projected index keeps its label in any other
        // slot, e.g. an aux one
        if (!rdm_replacement_rules.empty()) {
          for (auto& factor : product_ptr->factors()) {
            if (!factor->is<AbstractTensor>()) continue;
            auto& tensor = factor->as<AbstractTensor>();
            if (tensor._label() != rdm_label) continue;
            transform_indices(tensor, rdm_replacement_rules);
          }
        }
        for (auto& restriction : restrictions)
          product_ptr->append(1, std::move(restriction));
        return product_ptr;
      };

      if (!exptr.template is<Sum>()) {
        exptr = impl_for_single_tn(exptr);
      } else {
        auto result = std::make_shared<Sum>();
        for (auto& summand : exptr.template as<Sum>().summands()) {
          result->append(impl_for_single_tn(summand));
        }
        exptr = result;
      }
    };
    project_rdm_indices_to_target(result);

    // rename dummy indices that might have been generated by
    // project_rdm_indices_to_target
    // + may combine terms

    // within this scope tensor canonicalizers use a custom comparer that moves
    // active indices to the front; the external-vs-internal trait still takes
    // precedence
    {
      auto scoped_ctx =
          set_scoped_modified_default_context([](sequant::Context& ctx) {
            ctx.set_index_comparer(
                active_first_index_comparer(ctx.index_comparer_ptr()));
          });
      simplify(result);
    }

    restore_scalars(result);
    return result;
  }
}

ExprPtr ref_av(ExprPtr expr, EVOptions<int> opts) {
  const bool full_contractions = detail::ref_av_full_contractions();
  detail::validate_ref_av_connections(opts, full_contractions);
  return expectation_value_impl(expr, opts.connect, opts.do_not_connect,
                                opts.use_topology, full_contractions);
}

ExprPtr vac_av(ExprPtr expr, EVOptions<int> opts) {
  return expectation_value_impl(expr, opts.connect, opts.do_not_connect,
                                opts.use_topology,
                                /* full_contractions*/ true);
}

}  // namespace tensor
}  // namespace op

}  // namespace sequant::mbpt
