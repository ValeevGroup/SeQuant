#include <SeQuant/core/optimize/global/detail.hpp>

#include <cmath>
#include <random>

namespace sequant::opt::detail::global {

void Acceptor::heat(std::size_t sweep) {
  temperature_ = sweep < hot_sweeps() ? annealing_->temperature *
                                            std::pow(annealing_->cooling,
                                                     static_cast<double>(sweep))
                                      : 0.0;
}

// Uphill moves are accepted with the Metropolis criterion of simulated
// annealing (N. Metropolis et al., J. Chem. Phys. 21, 1087 (1953),
// doi:10.1063/1.1699114) or up to a threshold (G. Dueck and T. Scheuer,
// J. Comput. Phys. 90, 161 (1990), doi:10.1016/0021-9991(90)90201-B), under a
// geometric cooling schedule (S. Kirkpatrick et al., Science 220, 671 (1983),
// doi:10.1126/science.220.4598.671).
bool Acceptor::keep(const cost_t& before, const cost_t& after) {
  if (after < before) return true;
  if (!hot()) return false;
  if (after == before) return true;
  const double percent = 100.0 * (after - before).convert_to<double>() /
                         before.convert_to<double>();
  if (annealing_->rule == Annealing::Rule::Threshold)
    return percent < temperature_;
  std::uniform_real_distribution<double> uniform(0.0, 1.0);
  return uniform(rng_) < std::exp(-percent / temperature_);
}

}  // namespace sequant::opt::detail::global
