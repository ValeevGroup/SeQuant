#ifndef SEQUANT_CORE_OPTIMIZE_FACTORIZE_SEARCH_HPP
#define SEQUANT_CORE_OPTIMIZE_FACTORIZE_SEARCH_HPP

// The moves of factorize(); internal to factorize().
// See doc/developer/fusion.rst

#include <SeQuant/core/optimize/factorize/cost.hpp>
#include <SeQuant/core/optimize/factorize/level.hpp>
#include <SeQuant/core/optimize/factorize/recombine.hpp>
#include <deque>
#include <memory>
#include <optional>
#include <random>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace sequant::opt::detail::factorization {

/// One result and the best way found to compute it
struct Work {
  ResultExpr input;
  std::optional<ExprPtr> symmetrizer = {};
  /// see detail::images_of(), empty without a symmetrizer
  std::vector<detail::Image> images = {};
  /// the factorization of the flat summands; null: nothing to factorize
  std::unique_ptr<Level> level = {};
  /// the other summands, optimized
  std::vector<ExprPtr> others = {};
  /// the best found so far, without the symmetrizer
  std::optional<ResultExpr> best = {};
  /// the factors that the best takes out of the sum, empty if it is not a
  /// factorization of level
  std::vector<Step> steps = {};
  /// what the best costs on top of the intermediates of other results
  double cost = 0;
  /// the trial that found it, to break ties
  std::size_t trial = 0;
};

/// @returns the result of @p w with @p summands as its factorization
ResultExpr assemble(const Work &w, std::vector<ExprPtr> summands);

/// @returns the binary contractions of tensors in @p result whose value has at
/// least @p threshold elements, with the hashes of their values
std::vector<std::pair<Tensors, std::size_t>> contractions_of(
    const ResultExpr &result, double threshold, const Prices &prices);

/// How results are recombined
struct Recombination {
  /// ways tried to group a table, see FactorizationOptions::groupings; none
  /// without recombination
  std::size_t groupings = 0;
  std::uint64_t seed = 0;
};

/// Prices @p result on top of @p computed, and puts it into its recombined()
/// form if @p search has it recombine and that costs less
/// @returns the cost
double settle(ResultExpr &result,
              const std::unordered_set<std::size_t> &computed,
              const Prices &prices, const Recombination &recombine,
              Images images);

/// What the search of one result needs to know about another
struct Profile {
  /// of the result; building it modifies the expression, hence it can not be
  /// done by several threads
  std::optional<Node> tree = {};
  /// the hashes of the values it is charged for, see SharedCost::values()
  std::vector<std::size_t> values = {};
  /// its expensive binary contractions
  std::vector<Computed> expensive = {};
  /// its cost on its own
  double cost = 0;
};

Profile profile_of(const ResultExpr &result, double threshold,
                   const Prices &prices, Networks &networks);

/// The values that results could share, found by what their sums have in common
class Targets {
 public:
  /// a group of factors of the sum of a result, see Level::Candidate::group
  using Group = std::pair<std::size_t, std::size_t>;

  /// A change of several results at once
  struct Target {
    std::vector<std::size_t> results;
    /// the groups to take out of them, for a shared sum
    std::vector<Group> groups;
    /// the product to take as computed, for a shared product
    std::optional<Computed> product;
  };

  /// results that are affected by one target at most
  static constexpr std::size_t max_results = 16;

  Targets(const std::deque<Work> &work, Networks &networks);

  /// @returns a target picked at random, or nothing if none was found
  std::optional<Target> pick(std::mt19937_64 &rng) const;

 private:
  struct SharedProduct {
    Tensors tensors;
    std::optional<Computed> computed = {};
    std::size_t uses = 0;
    std::vector<std::size_t> results = {};
  };

  std::vector<SharedProduct> products_;
  std::vector<std::pair<Group, std::vector<std::size_t>>> groups_;
  /// the groups that leave a network over, in ascending order
  std::unordered_map<std::size_t, std::vector<Group>> by_rest_;
};

/// Changes several results at once, such that they share a value that may not
/// pay off for any of them alone
///
/// @param moves the number of factorizations that may be tried; reduced by
/// those that were
void share(std::deque<Work> &work, std::vector<Profile> &profiles,
           const Targets &targets, std::size_t &moves, std::size_t &trial,
           std::mt19937_64 &rng, std::uint64_t seed, double threshold,
           const Prices &prices, Networks &networks,
           const Recombination &recombine);

/// Improves the best of the results by undoing some of the factors taken out of
/// one of them and choosing others. A change is kept if the cost of all results
/// together does not grow.
///
/// This is a large neighborhood search (P. Shaw, CP 1998,
/// doi:10.1007/3-540-49481-2_30; S. Ropke, D. Pisinger, Transp. Sci. 40, 455
/// (2006), doi:10.1287/trsc.1050.0135).
///
/// @param moves the number of factorizations to try
/// @param threshold see contractions_of()
void improve(std::deque<Work> &work, std::size_t moves, std::uint64_t seed,
             double threshold, const Prices &prices, Networks &networks,
             const Recombination &recombine);

}  // namespace sequant::opt::detail::factorization

#endif  // SEQUANT_CORE_OPTIMIZE_FACTORIZE_SEARCH_HPP
