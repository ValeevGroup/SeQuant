#ifndef SEQUANT_CORE_OPTIMIZE_FACTORIZE_LEVEL_HPP
#define SEQUANT_CORE_OPTIMIZE_FACTORIZE_LEVEL_HPP

// The factorization of one sum; internal to factorize().
// See doc/developer/fusion.rst

#include <SeQuant/core/optimize/factorize/network.hpp>
#include <map>
#include <mutex>
#include <utility>
#include <vector>

namespace sequant::opt::detail::factorization {

/// Which indices every part of a product leaves open
struct Shape {
  /// the indices of the product
  container::svector<Index> indices;
  container::svector<double> extents;
  /// per subset of the tensors: its open indices and their volume
  std::vector<Mask> open;
  std::vector<double> volume;
  /// the tensors that are volatile, and what a contraction with one of them
  /// weighs
  Subset volatile_tensors = 0;
  double volatile_weight = 1;

  Shape(const Tensors &tensors, const Externals &externals,
        const Prices &prices);

  double volume_of(Mask mask) const;

  bool is_open(Subset m, const Index &idx) const;

  IndexSet open_indices(Subset m) const;

  /// the cost of contracting the values of @p a and @p b
  double contraction(Subset a, Subset b, const RooflineParams &roofline) const;
};

/// The cheapest contraction order of every part of a product
struct Order {
  /// per subset: the cost of its cheapest order, and the first operand of its
  /// last contraction
  std::vector<double> cost;
  std::vector<Subset> split;

  /// finds the orders; what @p available has costs nothing
  Order(const Shape &shape, const Tensors &tensors, const Prices &prices,
        Available *available);

  /// @returns the product of the subset @p m, contracted in this order
  ExprPtr expr(const Tensors &tensors, Subset m) const;
};

/// One way to write a term
struct Variant {
  Scalar coefficient;
  Tensors tensors;
};

/// A term, with its permuted forms if it is under a symmetrizer
using Term = std::vector<Variant>;

/// How to rank the factors
struct Ranking {
  /// the weight of the cost of forming a factor
  double factor_weight = 1;
  /// the spread of the random weights of the factors
  double noise = 0;
  /// a factor's gain is weighted by this power of the number of its terms
  double size_power = 0;
  /// a further weight of the factors without Hamiltonian tensors, see
  /// OptimizeOptions::is_hamiltonian_tensor
  double preference = 1;
  std::uint64_t seed = 0;

  /// @returns the ranking of trial @p trial; some rankings prefer factors if
  /// @p prefers
  static Ranking of(std::size_t trial, std::uint64_t seed, bool prefers);
};

/// A factor taken out of a sum
struct Step {
  /// see Level::Candidate::group
  std::size_t group;
  /// the trial whose ranking factorized the sum of what was left
  std::size_t ranking;
  /// prescribed for what other sums get out of it, hence it need not pay off
  /// for this one alone. Not so when replayed: keeping such steps for good
  /// gets the search stuck.
  bool shared = false;
};

/// How to factorize a sum, as far as it is prescribed, and what was done
struct Plan {
  /// factors to take first, in this order, as far as two terms have them and,
  /// unless shared, they still pay off
  std::vector<Step> forced = {};
  /// factors not to take
  std::vector<std::size_t> banned = {};
  /// the factors taken
  std::vector<Step> taken = {};
};

/// The factorization of one sum
class Level {
 public:
  /// @param terms the summands
  /// @param externals the open indices of the sum
  /// @param forbidden indices that the factors enclosing the sum sum over
  Level(std::vector<Term> terms, Externals externals, IndexSet forbidden,
        const Prices &prices);

  /// A product of some of the tensors of a term
  struct Part {
    std::size_t term;
    Tensors tensors;
    /// see network_id()
    std::size_t id;
  };

  /// What taking out the factors of a group leaves over
  struct Rest {
    std::size_t group;
    std::size_t id;
  };

  /// appends to @p parts the products within the terms, and to @p rests what
  /// the factors leave of them
  void networks(fusion::ValueTable &values, std::vector<Part> &parts,
                std::vector<Rest> &rests) const;

  /// per term and variant
  using Orders = std::vector<std::vector<Order>>;

  /// The factors formed already, for solve() calls that have the same orders
  struct Cache {
    std::mutex mutex;
    /// by the ranking and the members of the group
    std::map<std::vector<std::size_t>, ExprPtr> products;
  };

  /// @returns the cheapest orders, given what @p available has
  Orders orders(Available *available) const;

  /// @param orders see orders()
  /// @param trial the trial whose ranking chooses the factors beyond those
  /// prescribed by @p plan
  /// @returns the summands of the factorized sum
  std::vector<ExprPtr> solve(const Orders &orders, std::size_t trial,
                             std::uint64_t seed, Available *available,
                             Plan &plan, Cache *cache = nullptr) const;

  /// @returns @p expr times @p factor
  static ExprPtr scaled(ExprPtr expr, const Scalar &factor);

 private:
  /// A part of a term in the role of the factor
  struct Candidate {
    std::size_t term;
    std::size_t variant;
    Subset factor;
    /// equal for factors that can be taken out together
    std::size_t group;
    std::int8_t phase;
    /// the open indices of the factor, in canonical order
    container::svector<std::uint8_t> slots;
  };

  /// @returns a copy of what @p form returns for these arguments
  template <typename Form>
  ExprPtr cached(Cache *cache, const std::vector<const Candidate *> &members,
                 std::size_t trial, const Form &form) const {
    if (!cache) return form();
    std::vector<std::size_t> key{trial};
    for (const Candidate *m : members)
      key.push_back(static_cast<std::size_t>(m - candidates_.data()));
    {
      const std::lock_guard lock(cache->mutex);
      if (const auto it = cache->products.find(key);
          it != cache->products.end())
        return it->second ? it->second->clone() : nullptr;
    }
    // equal keys give equal results, hence a race only repeats work
    ExprPtr product = form();
    const std::lock_guard lock(cache->mutex);
    cache->products.emplace(std::move(key),
                            product ? product->clone() : nullptr);
    return product;
  }

  /// @returns the open indices of the factor of @p c, in canonical order
  container::svector<Index> slot_indices(const Candidate &c) const;

  /// @returns what identifies the factor @p value together with what the rest
  /// of the term, @p rest, does with its indices
  std::vector<std::size_t> interface(const fusion::Value &value,
                                     const Tensors &tensors, Subset rest,
                                     const Shape &shape,
                                     const fusion::IndexColors &colors) const;

  /// per group, whether its factor has no Hamiltonian tensor; empty if
  /// which tensors are such is not known
  std::vector<char> preferred_;

  /// @returns the factor of @p members times the factorized sum of what is
  /// left of them, or null if that sum vanishes
  ExprPtr take_out(const std::vector<const Candidate *> &members,
                   const Orders &orders, std::size_t trial, std::uint64_t seed,
                   Available *available) const;

  std::vector<Term> terms_;
  Externals externals_;
  IndexSet forbidden_;
  const Prices &prices_;
  /// per term and variant
  std::vector<std::vector<Shape>> shapes_;
  std::vector<Candidate> candidates_;
  std::size_t num_groups_ = 0;
};

}  // namespace sequant::opt::detail::factorization

#endif  // SEQUANT_CORE_OPTIMIZE_FACTORIZE_LEVEL_HPP
