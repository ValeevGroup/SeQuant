#include <SeQuant/version.hpp>

#include <SeQuant/core/logger.hpp>
#include <SeQuant/core/runtime.hpp>
#include <SeQuant/core/tensor_canonicalizer.hpp>
#include <SeQuant/core/utility/exception.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/timer.hpp>
#include <SeQuant/domain/mbpt/context.hpp>
#include <SeQuant/domain/mbpt/convention.hpp>
#include <SeQuant/domain/mbpt/models/cc.hpp>
#include <SeQuant/domain/mbpt/spin.hpp>

#include <range/v3/algorithm/transform.hpp>

#include <sstream>

using namespace sequant;
using namespace sequant::mbpt;

namespace {
#define runtime_assert(tf)                                   \
  if (!(tf)) {                                               \
    std::ostringstream oss;                                  \
    oss << "failed assert at line " << __LINE__              \
        << " in equation-of-motion coupled cluster example"; \
    throw Exception(oss.str());                              \
  }

TimerPool<32> timer_pool;

std::pair<size_t, size_t> parse_excitation_manifold(std::string& str) {
  std::pair<size_t, size_t> result;

  ranges::transform(str, str.begin(), ::tolower);
  const auto h_pos = str.find('h');
  const auto p_pos = str.find('p');

  if (h_pos == std::string::npos && p_pos == std::string::npos) {
    throw Exception(
        "Invalid excitation manifold string: must contain 'h' or 'p'");
  }

  if (h_pos != std::string::npos && p_pos == std::string::npos) {
    // holes only
    result.first = std::stoi(str.substr(0, h_pos));
    result.second = 0;
  } else if (p_pos != std::string::npos && h_pos == std::string::npos) {
    // particles only
    result.first = 0;
    result.second = std::stoi(str.substr(0, p_pos));
  } else {
    // hp/ph cases
    if (h_pos < p_pos) {
      result.first = std::stoi(str.substr(0, h_pos));
      result.second = std::stoi(str.substr(h_pos + 1, p_pos - h_pos - 1));
    } else {
      result.first = std::stoi(str.substr(p_pos + 1, h_pos - p_pos - 1));
      result.second = std::stoi(str.substr(0, p_pos));
    }
  }

  if (result.first == 0 && result.second == 0)
    throw Exception(
        "Invalid excitation manifold: both particle and hole ranks cannot be "
        "zero");

  return result;
}

enum class EqnType { left, right };

inline const container::map<std::string, EqnType> str2type = {
    {"L", EqnType::left}, {"R", EqnType::right}};

inline const container::map<EqnType, std::wstring> type2wstr = {
    {EqnType::left, L"L"}, {EqnType::right, L"R"}};

class compute_eomcc_openshell {
  size_t N, np, nh;
  std::string manifold;
  EqnType type;

 public:
  compute_eomcc_openshell(size_t n, const std::string& exc_manifold,
                          EqnType t = EqnType::right)
      : N(n), manifold(exc_manifold), type(t) {
    std::tie(nh, np) = parse_excitation_manifold(manifold);
  }

  void operator()(bool print) {
    SEQUANT_ASSERT(get_default_context().spbasis() == SPBasis::Spinor);
    // generate spin-orbital EOM equations
    timer_pool.start(N);
    std::vector<ExprPtr> eqvec;
    switch (type) {
      case EqnType::right:
        eqvec = CC{N}.eom_r(nₚ(np), nₕ(nh));
        break;
      case EqnType::left:
        eqvec = CC{N}.eom_l(nₚ(np), nₕ(nh));
        break;
    }
    timer_pool.stop(N);

    std::wcout << std::boolalpha
               << "EOM-CC Equations [type=" << type2wstr.at(type)
               << ", CC rank=" << N
               << ", manifold=" << sequant::toUtf16(manifold) << "]"
               << " computed in " << timer_pool.read(N) << " s\n";

    for (size_t i = 0; i < eqvec.size(); ++i) {
      if (eqvec[i] == nullptr) continue;

      // the first factor that actually is a Tensor
      auto first_tensor = [](const ExprPtr& term) -> Tensor {
        if (term->is<Tensor>()) return term->as<Tensor>();
        SEQUANT_ASSERT(term->is<Product>());
        for (const auto& factor : *term)
          if (factor->is<Tensor>()) return factor->as<Tensor>();
        throw Exception("os_eom: no Tensor factor in first term");
      };
      Tensor A = first_tensor(eqvec[i].is<Sum>() ? eqvec[i]->at(0) : eqvec[i]);
      std::wcout << "\n R[" << i << "]: A tensor (first tensor): \n"
                 << to_latex_align(ex<Tensor>(A)) << "\n";
      std::wcout << "R[" << i << "] has " << eqvec[i].size() << " terms\n";

      // open-shell spin adaptation: one expression per external spin case
      auto os_st = open_shell_CC_spintrace(eqvec[i]);
      std::wcout << "number of spin cases " << os_st.size() << "\n";

      for (size_t sc = 0; sc < os_st.size(); ++sc) {
        std::wcout << "open-shell spin case [" << sc << "] R[" << i
                   << "]: " << os_st[sc].size() << " terms\n";
        if (print) std::wcout << to_latex_align(os_st[sc], 0, 4) << "\n";
      }

      // validated term counts for open-shell residual, per spin case
      // 2h2p
      if (N == 2 && type == EqnType::right && np == 2 && nh == 2) {
        if (i == 1) {
          runtime_assert(os_st.size() == 2);
          runtime_assert(os_st[0].size() == 42 && os_st[1].size() == 42);
        }
        if (i == 2) {
          runtime_assert(os_st.size() == 3);
          runtime_assert(os_st[0].size() == 78 && os_st[1].size() == 176 &&
                         os_st[2].size() == 78);
        }
      }
      // 3h3p
      if (N == 3 && type == EqnType::right && np == 3 && nh == 3) {
        if (i == 1) {
          runtime_assert(os_st.size() == 2);
          runtime_assert(os_st[0].size() == 46 && os_st[1].size() == 46);
        }
        if (i == 2) {
          runtime_assert(os_st.size() == 3);
          runtime_assert(os_st[0].size() == 111 && os_st[1].size() == 232 &&
                         os_st[2].size() == 111);
        }
        if (i == 3) {
          runtime_assert(os_st.size() == 4);
          runtime_assert(os_st[0].size() == 160 && os_st[1].size() == 466 &&
                         os_st[2].size() == 466 && os_st[3].size() == 160);
        }
      }
    }
  }
};
}  // namespace

int main(int argc, char* argv[]) {
  std::wcout.precision(std::numeric_limits<double>::max_digits10);
  std::wcerr.precision(std::numeric_limits<double>::max_digits10);
  sequant::set_locale();

  std::cout << "SeQuant revision: " << sequant::git_revision() << "\n";
  std::cout << "Number of threads: " << sequant::num_threads() << "\n\n";

#ifndef NDEBUG
  constexpr size_t DEFAULT_NMAX = 3;
#else
  constexpr size_t DEFAULT_NMAX = 4;
#endif

  // read command line arguments
  const size_t NMAX = argc > 1 ? std::stoi(argv[1]) : DEFAULT_NMAX;
  SEQUANT_ASSERT(NMAX > 0 && "Invalid NMAX");
  const std::string exc_manifold =
      argc > 2 ? argv[2]
               : (std::to_string(NMAX) + "h" + std::to_string(NMAX) + "p");
  SEQUANT_ASSERT(!exc_manifold.empty() && "Invalid excitation manifold");
  const std::string eqn_type = argc > 3 ? argv[3] : "R";
  const std::string print_str = argc > 4 ? argv[4] : "noprint";
  const bool print = print_str == "print";

  sequant::set_default_context(sequant::Context(
      {.index_basis_registry_shared_ptr = make_min_sr_spaces(),
       .vacuum = Vacuum::SingleProduct,
       // .assert_strict_braket_symmetry = false,
       .canonicalization_options = CanonicalizeOptions().copy_and_set(
           CanonicalizationMethod::Complete)}));
  mbpt::set_default_mbpt_context(
      {.op_registry_ptr = mbpt::make_minimal_registry()});

  // change to true to print stats
  Logger::instance().wick_stats = false;

  compute_eomcc_openshell{NMAX, exc_manifold, str2type.at(eqn_type)}(print);
}
