//
// Created by Eduard Valeyev on 3/23/18.
//

#ifndef SEQUANT_WICK_HPP
#define SEQUANT_WICK_HPP

#include <SeQuant/core/algorithm.hpp>
#include <SeQuant/core/container.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/density.hpp>
#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/index_projection.hpp>
#include <SeQuant/core/io/latex/latex.hpp>
#include <SeQuant/core/logger.hpp>
#include <SeQuant/core/math.hpp>
#include <SeQuant/core/op.hpp>
#include <SeQuant/core/ranges.hpp>
#include <SeQuant/core/runtime.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/string.hpp>
#include <SeQuant/core/wick_extended.hpp>

#include <range/v3/algorithm/adjacent_find.hpp>
#include <range/v3/algorithm/any_of.hpp>
#include <range/v3/algorithm/contains.hpp>
#include <range/v3/algorithm/fill.hpp>
#include <range/v3/algorithm/find.hpp>
#include <range/v3/algorithm/find_if.hpp>
#include <range/v3/algorithm/for_each.hpp>
#include <range/v3/algorithm/is_sorted.hpp>
#include <range/v3/algorithm/sort.hpp>
#include <range/v3/iterator/basic_iterator.hpp>
#include <range/v3/view/enumerate.hpp>
#include <range/v3/view/iota.hpp>
#include <range/v3/view/reverse.hpp>
#include <range/v3/view/transform.hpp>
#include <range/v3/view/zip.hpp>

#include <bitset>
#include <cstdint>
#include <mutex>
#include <optional>
#include <ranges>
#include <span>
#include <string>
#include <string_view>
#include <utility>

namespace sequant {

namespace detail {

/// @return an object that scopes a default context in which the tensors
/// labeled by @p labels are not canonicalized; it installs nothing, and is
/// empty, if the current context already does that
[[nodiscard]] ImplicitContextResetter<container::map<Statistics, Context>>
disable_tensor_canonicalization(const container::svector<std::wstring> &labels);

}  // namespace detail

/// Applies Wick's theorem to a sequence of normal-ordered operators.
///
/// Under a Vacuum::MultiProduct default context the operators, which need
/// not conserve particle number, are normal-ordered relative to a
/// multideterminantal reference that commutes with the number operator (a
/// state of definite particle number or an ensemble of such states) and
/// compute() applies the extended (generalized-normal-order) theorem, whose
/// result is expressed in terms of the reference's densities γ, η and
/// cumulants κ.
///
/// The normal operators of the other statistics in an expression input
/// commute with those of @p S , so they are kept as they are, in their order.
/// Use
/// WickTheorem<Statistics::Arbitrary> to contract the operators of every
/// statistics.
///
/// @tparam S particle statistics
template <Statistics S>
class WickTheorem {
 public:
  // see
  // https://softwareengineering.stackexchange.com/questions/257705/unit-test-private-method-in-c-using-a-friend-class?answertab=votes#tab-top
  template <class T>
  struct access_by;
  template <class T>
  friend struct access_by;

  static constexpr const Statistics statistics = S;

  WickTheorem(WickTheorem &&) = default;
  WickTheorem &operator=(WickTheorem &&) = default;

 private:
  // make copying private to be able to adjust state
  WickTheorem(const WickTheorem &) = default;
  WickTheorem &operator=(const WickTheorem &) = default;

 public:
  /// @param input normal operator sequence
  /// @note the external (nonsummed) indices are the named indices of the
  /// CanonicalizeOptions of the context (for arbitrary statistics, as read by
  /// canonicalization) in effect at each use, if it has them (name every index
  /// that must survive, any other is a dummy), else the indices that appear
  /// once in the input; see external_indices()
  explicit WickTheorem(
      const std::shared_ptr<NormalOperatorSequence<S>> &input) {
    init_input(input);
    SEQUANT_ASSERT(input_->size() <= max_input_size);
    if constexpr (statistics == Statistics::BoseEinstein) {
      SEQUANT_ASSERT(input_->empty() || input_->vacuum() == Vacuum::Physical);
    }

    extract_indices(*input);
  }

  /// @param input normal operator sequence
  /// @note see WickTheorem(const std::shared_ptr<NormalOperatorSequence<S>>&)
  /// for which indices are external
  explicit WickTheorem(NormalOperatorSequence<S> input)
      : WickTheorem(
            std::make_shared<NormalOperatorSequence<S>>(std::move(input))) {}

  /// @param expr_input input expression
  /// @note see WickTheorem(const std::shared_ptr<NormalOperatorSequence<S>>&)
  /// for which indices are external
  explicit WickTheorem(ExprPtr expr_input) {
    if (expr_input->is<NormalOperatorSequence<S>>()) {
      *this = WickTheorem(
          expr_input.template as_shared_ptr<NormalOperatorSequence<S>>());
    } else
      expr_input_ = std::move(expr_input);
  }

  /// @param ops operator sequence
  /// @note see WickTheorem(const std::shared_ptr<NormalOperatorSequence<S>>&)
  /// for which indices are external
  explicit WickTheorem(const std::initializer_list<Op<S>> &ops)
      : WickTheorem(NormalOperatorSequence<S>{ops}) {}

  /// constructs WickTheorem from @p other with expression input set to
  /// @p expr_input
  WickTheorem(ExprPtr expr_input, const WickTheorem &other)
      : WickTheorem(other) {
    input_ = {};  // reset input_ so that it is deduced from expr_input_
    // copy ctor does not do anything useful, so this is OK
    expr_input_ = expr_input;
    // counted from expr_input_, not from other's input: its external indices
    // are the same, but which of its dummies are noncovariant is not
    input_index_counts_.reset();
    reset_stats();
  }

  /// Controls whether next call to compute() will full contractions only or all
  /// (including partial) contractions. By default compute() generates full
  /// contractions only.
  /// @param fc if false, will evaluate all contractions.
  /// @return reference to @c *this , for daisy-chaining
  WickTheorem &full_contractions(bool fc) {
    full_contractions_ = fc;
    return *this;
  }

  /// Controls the largest cumulant formed by the next call to compute();
  /// only matters under a Vacuum::MultiProduct vacuum. By default cumulants of
  /// every rank are formed.
  /// @param rank the largest rank of a cumulant; std::nullopt means no bound,
  /// 0 or 1 means that no cumulant is formed
  /// @note without a bound, the number of cumulant blocks tried grows
  /// combinatorially with the number of uncontracted active operators
  /// @return reference to @c *this , for daisy-chaining
  WickTheorem &max_cumulant_rank(std::optional<std::size_t> rank) {
    max_cumulant_rank_ = rank;
    return *this;
  }

  /// Controls whether the next call to compute() spells every one-body hole
  /// density η as δ - γ; only matters under a Vacuum::MultiProduct vacuum. By
  /// default η is kept. A multi-body η of the input is kept either way.
  /// @param edmg if true, will rewrite every one-body η as δ - γ
  /// @return reference to @c *this , for daisy-chaining
  WickTheorem &eta_as_delta_minus_gamma(bool edmg) {
    eta_as_delta_minus_gamma_ = edmg;
    return *this;
  }

  /// Controls whether next call to compute() will assume spin-free or
  /// spin-orbital normal-ordered operators By default compute() assumes
  /// spin-orbital operators.
  /// @param sf if true, will complete full contractions only.
  /// @throw Exception if @c sf does not match the contents of
  /// get_default_context().spbasis()
  [[deprecated(
      "get_default_context().spbasis() should be used to specify spin-free "
      "basis")]] WickTheorem &
  spinfree(bool sf) {
    if (!((sf && get_default_context(S).spbasis() == SPBasis::Spinfree) ||
          (!sf && get_default_context(S).spbasis() == SPBasis::Spinor))) {
      throw Exception(
          "WickTheorem<S>::Spinfree(sf): sf must match the contents of "
          "get_default_context(S).spbasis() (N.B. WickTheorem::Spinfree() is "
          "deprecated, no longer should be used)");
    }
    return *this;
  }

  /// Controls whether:
  /// - Op's of the same type within each NormalOperator are
  /// assumed topologically equivalent, and
  /// - (<b>if an Expr is given as input</b>) NormalOperator objects attached to
  /// Tensor objects are
  ///   considered equivalent. (If a NormalOperatorSequence is given as input,
  ///   such use of topological equivalence if enabled by invoking
  ///   set_nop_partitions() ).
  ///
  /// This is useful to to eliminate the topologically-equivalent contractions
  /// when fully-contracted result (i.e. the vacuum average) is sought.
  /// By default the use of topology is enabled.
  /// @note two Op objects are treated as equivalent only if swapping them
  /// alone is a symmetry of the input
  /// @note under a Vacuum::MultiProduct vacuum the equivalences are those of
  /// each input term, in which an index shared by two operators is a dummy
  /// @param ut if true, will utilize the topology to minimize work.
  WickTheorem &use_topology(bool ut) {
    use_topology_ = ut;
    return *this;
  }

  /// @name operator connectivity specifiers
  ///
  /// Ensures that the given pairs of normal operators are connected; by default
  /// will not constrain connectivity
  /// @param op_index_pairs the list of pairs of op indices to be connected in
  /// the result
  /// @note under a Vacuum::MultiProduct vacuum a cumulant connects every
  /// operator its indices come from
  /// @note the ordinals count the NormalOperator objects of each term of an
  /// (expanded) expression input, so compute() throws on a term whose
  /// operators are fewer than an ordinal names; a term without operators is
  /// kept as it is, as under every vacuum
  /// @throw Exception if @p op_index_pairs contains duplicates
  ///@{

  /// @tparam IndexPairContainer a sequence of std::pair<Integer,Integer>
  template <typename IndexPairContainer>
  WickTheorem &set_nop_connections(IndexPairContainer &&op_index_pairs) {
    if (auto nconnections =
            set_nop_pair_mask(op_index_pairs, nop_connections_,
                              nop_connections_input_, "set_nop_connections")) {
      nop_nconnections_total_ = *nconnections;
    }
    return *this;
  }

  /// @tparam Integer an integral type
  template <typename Integer = long>
  WickTheorem &set_nop_connections(
      std::initializer_list<std::pair<Integer, Integer>> op_index_pairs) {
    return this->set_nop_connections<const decltype(op_index_pairs) &>(
        op_index_pairs);
  }
  ///@}

  /// @name avoided-connectivity specifiers
  ///
  /// Ensures that no contraction is ever made between the given pairs of
  /// normal operators; every individual contraction attempt between an
  /// avoided pair is rejected.
  /// @param op_index_pairs the list of pairs of op indices that must not be
  /// directly contracted
  /// @note under a Vacuum::MultiProduct vacuum a cumulant connects every
  /// operator its indices come from
  /// @throw Exception if @p op_index_pairs contains duplicates
  ///@{

  /// @tparam IndexPairContainer a sequence of std::pair<Integer,Integer>
  template <typename IndexPairContainer>
  WickTheorem &set_nop_avoided_connections(
      IndexPairContainer &&op_index_pairs) {
    set_nop_pair_mask(op_index_pairs, nop_avoided_connections_,
                      nop_avoided_connections_input_,
                      "set_nop_avoided_connections");
    return *this;
  }

  /// @tparam Integer an integral type
  template <typename Integer = long>
  WickTheorem &set_nop_avoided_connections(
      std::initializer_list<std::pair<Integer, Integer>> op_index_pairs) {
    return this->template set_nop_avoided_connections<
        const decltype(op_index_pairs) &>(op_index_pairs);
  }
  ///@}

  /// @name specifiers of partitions composed of topologically-equivalent
  ///       normal operators
  ///
  /// Specifies topological partition of normal operators; free (non-connected)
  /// operators in the same partition are considered topologically equivalent,
  /// hence if only full contractions are needed only contractions to the first
  /// available operator in a partition is needed (multiplied by the degeneracy)
  /// @param nop_partitions list of normal operator partitions
  /// @note if this partitions are not given, every operator is assumed to be in
  /// its own partition
  /// @note not consulted under a Vacuum::MultiProduct vacuum: there the
  /// partitions are those of each input term's topology (see use_topology())
  /// @internal this performs only the first phase of initialization of
  /// nop_topological_partition_
  ///           since the number of operators is not guaranteed to be known
  ///           until compute() is called (e.g. if op product is given as an
  ///           Expr ). The second initialization phase (i.e. resizing to make
  ///           sure every operator is assigned to a partition, including those
  ///           not mentioned in @c op_partitions) will be completed in
  ///           compute_nopseq().
  ///

  /// @{

  /// @tparam IndexListContainer a sequence of sequences of Integer types
  template <typename IndexListContainer>
  auto &set_nop_partitions(IndexListContainer &&nop_partitions) const {
    using std::size;
    size_t partition_cnt = 0;
    auto current_nops = size(nop_partition_idx_);
    for (auto &&partition : nop_partitions) {
      for (auto &&nop_ord : partition) {
        SEQUANT_ASSERT(nop_ord >= 0);
        if (static_cast<std::size_t>(nop_ord) >= current_nops) {
          current_nops = upsize_topological_partitions(
              nop_ord + 1, TopologicalPartitionType::NormalOperator);
        }
        nop_partition_idx_[nop_ord] = partition_cnt + 1;
      }
      ++partition_cnt;
    }
    nop_npartitions_ = size(nop_partitions);
    SEQUANT_ASSERT(partition_cnt == nop_npartitions_);
    return *this;
  }

  /// @tparam Integer an integral type
  template <typename Integer = long>
  auto &set_nop_partitions(std::initializer_list<std::initializer_list<Integer>>
                               nop_partitions) const {
    return this->set_nop_partitions<const decltype(nop_partitions) &>(
        nop_partitions);
  }

  /// @}

  /// @name specifiers of partitions composed of topologically-equivalent
  ///       normal operators
  ///
  /// Specifies sets of topologically-equivalent indices that can be used to
  /// produce topologically-unique Wick contractions
  /// @param op_partitions list of index partitions
  /// @note if this partitions are not given, every Index is assumed to be in
  /// its own partition
  /// @note not consulted under a Vacuum::MultiProduct vacuum: there the
  /// partitions are those of each input term's topology (see use_topology())
  ///
  ///@{

  /// @tparam IndexListContainer a sequence of sequences of Integer types
  template <typename IndexListContainer>
  auto &set_op_partitions(IndexListContainer &&op_partitions) const {
    using std::size;
    // assert that we don't have empty partitions due to broken logic upstream
    SEQUANT_ASSERT(ranges::any_of(op_partitions, [](auto &&partition) {
                     return size(partition) == 0;
                   }) == false);

    // every op needs to be in a partition AND partitions need to be sorted
    // if op_partitions only specifies nontrivial partitions, may need to add
    // more partitions create initial set of partitions, then update if needed
    op_npartitions_ = size(op_partitions);
    op_partitions_.clear();
    op_partitions_.resize(op_npartitions_);
    auto partition_idx = 0;
    ranges::for_each(op_partitions, [&](auto &&op_partition) {
      ranges::for_each(op_partition, [&](auto &&idx) {
        op_partitions_[partition_idx].emplace(idx);
      });
      partition_idx++;
    });
    SEQUANT_ASSERT(
        ranges::is_sorted(op_partitions_, [](const auto &x, const auto &y) {
          return *(x.begin()) < *(y.begin());
        }));

    bool done = false;
    while (!done) {
      op_partition_idx_.resize(input_->opsize());
      ranges::fill(op_partition_idx_, 0);
      for (auto &&[partition_idx, partition] :
           ranges::views::enumerate(op_partitions_)) {
        for (auto &&op_ord : partition) {
          SEQUANT_ASSERT(op_ord >= 0);
          SEQUANT_ASSERT(op_ord < input_->opsize());
          SEQUANT_ASSERT(op_partition_idx_[op_ord] == 0);
          op_partition_idx_[op_ord] = partition_idx + 1;
        }
      }

      // assert that every op is in a partition
      if (ranges::contains(op_partition_idx_, 0)) {
        for (auto &&[ord, partition_idx] :
             ranges::views::enumerate(op_partition_idx_)) {
          if (partition_idx == 0) {
            op_partitions_.emplace_back(container::set<std::size_t>{ord});
          }
        }
        ranges::sort(op_partitions_, [](const auto &x, const auto &y) {
          return *(x.begin()) < *(y.begin());
        });
        op_npartitions_ = size(op_partitions_);
      } else {
        done = true;
      }
    }

    return *this;
  }

  /// @tparam Integer an integral type
  template <typename Integer = long>
  auto &set_op_partitions(std::initializer_list<std::initializer_list<Integer>>
                              op_partitions) const {
    return this->set_op_partitions<const decltype(op_partitions) &>(
        op_partitions);
  }

  /// makes a default set of partitions with each Op is in its own partition
  /// @note not consulted under a Vacuum::MultiProduct vacuum, like
  /// set_op_partitions()
  auto &make_default_op_partitions() const {
    return set_op_partitions(ranges::views::iota(0ul, input_->opsize()) |
                             ranges::views::transform([](const std::size_t v) {
                               return std::array<std::size_t, 1>{{v}};
                             }) |
                             ranges::to_vector);
  }
  ///@}

  /// Computes and returns the result
  /// @param count_only if true, will return the total number of terms, as a
  /// Constant; the default is false.
  /// @param skip_input_canonicalization whether to skip initial
  /// canonicalization of the input expression; the default is false.
  /// @return the result of applying Wick's theorem; either a Constant, a
  /// Product, or a Sum
  /// @note the canonicalization method is controlled by the default Context
  /// @warning this is not reentrant, but is optionally threaded internally
  /// @note under a Vacuum::MultiProduct vacuum the input is always
  /// canonicalized
  /// @throw Exception if input's vacuum does not match the current
  /// context vacuum
  /// @throw Exception under a Vacuum::MultiProduct vacuum if @p count_only is
  /// true, @p S is Statistics::BoseEinstein or the context's SPBasis is
  /// Spinfree
  ExprPtr compute(bool count_only = false,
                  bool skip_input_canonicalization = false);

  /// Collects compute statistics
  class Stats {
   public:
    Stats() : num_attempted_contractions(0), num_useful_contractions(0) {}
    Stats(const Stats &other) noexcept {
      num_attempted_contractions.store(other.num_attempted_contractions.load());
      num_useful_contractions.store(other.num_useful_contractions.load());
    }
    Stats &operator=(const Stats &other) noexcept {
      num_attempted_contractions.store(other.num_attempted_contractions.load());
      num_useful_contractions.store(other.num_useful_contractions.load());
      return *this;
    }

    void reset() {
      num_attempted_contractions = 0;
      num_useful_contractions = 0;
    }

    Stats &operator+=(const Stats &other) {
      num_attempted_contractions += other.num_attempted_contractions;
      num_useful_contractions += other.num_useful_contractions;
      return *this;
    }

    std::atomic<size_t> num_attempted_contractions;
    std::atomic<size_t> num_useful_contractions;
  };

  /// Statistics accessor
  /// @return statistics of compute calls since creation, or since the last call
  /// to reset_stats()
  const Stats &stats() const { return stats_; }

  /// Statistics accessor
  /// @return statistics of compute calls since creation, or since the last call
  /// to reset_stats()
  Stats &stats() { return stats_; }

  /// Statistics reset
  void reset_stats() { stats_.reset(); }

 private:
  static constexpr size_t max_input_size =
      32;  // max # of operators in the input sequence

  // if nonnull, apply wick to the whole expression recursively, else input_ is
  // set this is mutated by compute
  mutable ExprPtr expr_input_;

  /// @return the variance that @p op is taken to have in its contraction
  /// with @p partner (see detail::deduced_variance()). Under a MultiProduct
  /// vacuum the contraction is a density, which is an identity outside the
  /// active space only, so the operator keeps its own variance here and the
  /// extended theorem applies the rule to the part that is an identity (see
  /// detail::extended_wick()).
  SlotVariance deduced_variance(const Op<S> &op, const Op<S> &partner,
                                Vacuum vacuum) const {
    if (vacuum == Vacuum::MultiProduct) return op.variance();
    return detail::deduced_variance(op.variance(), partner.variance(),
                                    op.index());
  }

  mutable std::shared_ptr<NormalOperatorSequence<S>> input_;
  mutable ExprPtr prefactor_;
  bool full_contractions_ = true;
  bool use_topology_ = true;
  std::optional<std::size_t> max_cumulant_rank_;
  bool eta_as_delta_minus_gamma_ = false;
  mutable Stats stats_;

  // the standard theorem's contractions under any vacuum
  ExprPtr compute_contractions(bool count_only,
                               bool skip_input_canonicalization);

  /// partitions of topologically equivalent objects, in the form
  /// set_nop_partitions() and set_op_partitions() take
  struct TopologicalPartitions {
    /// true if the product is zero by symmetry, i.e. has an automorphism of
    /// phase -1; the partitions are then not computed
    bool zero = false;
    /// partitions of NormalOperator ordinals; empty if none is nontrivial
    container::svector<container::svector<size_t>> nop_partitions;
    /// partitions of Op ordinals in the flattened operator sequence; empty
    /// if there are none
    container::svector<container::svector<size_t>> op_partitions;
  };

  /// @return the partitions of the topologically equivalent NormalOperator
  /// and Op objects of @p product, deduced from the automorphisms of its
  /// tensor network; an Op partition only holds Op objects of the bra or the
  /// ket of one (anti)symmetric NormalOperator
  /// @param declared_external_indices if non-null, the external indices of
  /// the product, which no automorphism may permute even if contracted; if
  /// null they are deduced as the indices that appear once
  static TopologicalPartitions analyze_topology(
      const Product &product,
      const container::set<Index> *declared_external_indices = nullptr);

  // the extended theorem runs the standard one on its operators
  friend ExprPtr detail::extended_wick<S>(ExprPtr,
                                          const detail::ExtendedWickOptions &,
                                          WickTheorem &);

  // the index counts of the input, see extract_indices(); the input, not a
  // result, since the kronecker deltas of a result double every external
  // index. external_indices() and noncovariant_indices() derive from them
  mutable std::optional<container::map<Index, IndexSlotCounters>>
      input_index_counts_;
  container::svector<std::pair<Index, Index>>
      input_partner_indices_;  //!< list of {cre,ann} pairs of Index objects in
                               //!< input_ whose corresponding Op<S> objects
                               //!< act on the same particle

  /// for each operator specifies the reverse bitmask of target connections
  /// (0 = must connect, 1 = not required or already satisfied)
  container::svector<std::bitset<max_input_size>> nop_connections_;
  std::size_t nop_nconnections_total_ =
      0;  // # of pairs given to set_nop_connections (a pair and its reverse
          // count separately); only compared against 0
  container::svector<std::pair<size_t, size_t>>
      nop_connections_input_;  // only used to cache input to
                               // set_nop_connections_

  /// for each operator specifies the reverse bitmask of avoided connections
  /// (0 = must not directly contract, 1 = allowed)
  container::svector<std::bitset<max_input_size>> nop_avoided_connections_;
  container::svector<std::pair<size_t, size_t>>
      nop_avoided_connections_input_;  // only used to cache input to
                                       // set_nop_avoided_connections_

  /// validates the pairs of normal operator indices in @p op_index_pairs
  /// and, once the input is resolved, records them in @p mask as a reverse
  /// bitmask (0 = pair listed, 1 = not listed); until then, replaces the
  /// contents of @p cache with them
  /// @param caller name of the public setter, used in exception messages
  /// @return the number of pairs recorded in @p mask, or std::nullopt if
  /// @p op_index_pairs were cached
  /// @throw Exception if @p op_index_pairs contains duplicates or out-of-range
  /// indices
  template <typename IndexPairContainer>
  std::optional<std::size_t> set_nop_pair_mask(
      const IndexPairContainer &op_index_pairs,
      container::svector<std::bitset<max_input_size>> &mask,
      container::svector<std::pair<size_t, size_t>> &cache,
      std::string_view caller) {
    if (has_duplicates(op_index_pairs)) {
      throw Exception("WickTheorem::" + std::string(caller) +
                      "(arg): arg contains duplicates");
    }

    // process now if input is resolved; compute_nopseq replays the cached
    // list once it is
    if (input_) {
      // N.B. op_index_pairs is cache itself when called from compute_nopseq
      const std::size_t npairs = op_index_pairs.size();
      for (const auto &opidx_pair : op_index_pairs) {
        constexpr bool signed_indices =
            std::is_signed_v<typename std::ranges::range_value_t<
                IndexPairContainer>::first_type>;
        if (static_cast<std::size_t>(opidx_pair.first) >= input_->size() ||
            static_cast<std::size_t>(opidx_pair.second) >= input_->size()) {
          throw Exception("WickTheorem::" + std::string(caller) +
                          ": nop index out of range");
        }
        if constexpr (signed_indices) {
          if (opidx_pair.first < 0 || opidx_pair.second < 0) {
            throw Exception("WickTheorem::" + std::string(caller) +
                            ": nop index out of range");
          }
        }
      }
      if (npairs != 0ul) {
        mask.resize(input_->size());
        for (auto &v : mask) {
          v.set();
        }
        for (const auto &opidx_pair : op_index_pairs) {
          mask[opidx_pair.first].reset(opidx_pair.second);
          mask[opidx_pair.second].reset(opidx_pair.first);
        }
      }
      cache.clear();
      return npairs;
    } else {
      cache.clear();
      ranges::for_each(op_index_pairs, [&cache](const auto &idxpair) {
        cache.push_back(idxpair);
      });
      return std::nullopt;
    }
  }

  /// @return the pairs given to set_nop_connections (@p mask =
  /// nop_connections_, @p cache = nop_connections_input_) or to
  /// set_nop_avoided_connections, whether or not they were recorded in
  /// @p mask yet; set_nop_pair_mask records a pair {i,j} by clearing bit j of
  /// mask[i] and bit i of mask[j]
  static container::svector<std::pair<std::size_t, std::size_t>> nop_pairs(
      const container::svector<std::bitset<max_input_size>> &mask,
      const container::svector<std::pair<size_t, size_t>> &cache) {
    if (!cache.empty()) return cache;
    container::svector<std::pair<std::size_t, std::size_t>> pairs;
    for (std::size_t i = 0; i != mask.size(); ++i)
      for (std::size_t j = i + 1; j != mask.size(); ++j)
        if (!mask[i].test(j)) pairs.emplace_back(i, j);
    return pairs;
  }

  /// @return whether the engine applies the required-connectivity filter
  /// given by set_nop_connections; under a MultiProduct vacuum connectivity is
  /// a property of the cumulant-expanded result (cumulant blocks connect
  /// operators that no pair does), so the filter is applied by
  /// cumulant_expand instead. Avoided pairs (set_nop_avoided_connections) are
  /// rejected by the engine under every vacuum: a pair contraction between
  /// them is fatal no matter what a cumulant adds later.
  bool pairwise_connectivity() const {
    return input_->vacuum() != Vacuum::MultiProduct;
  }

  enum class TopologicalPartitionType : std::uint8_t { NormalOperator, Index };

  /// the number of partitions of the topologically equivalent NormalOperator's
  /// objects in the NormalOperatorSequence
  mutable std::size_t nop_npartitions_ = 0;
  /// for each NormalOperator specifies its topological partition (0 =
  /// topologically unique)
  mutable container::svector<size_t> nop_partition_idx_;

  /// the number of partitions of the topologically equivalent Op<S>'s in the
  /// NormalOperatorSequence
  mutable std::size_t op_npartitions_ = 0;
  /// sequence of topological partitions of Op<S> objects
  mutable container::vector<container::set<size_t>> op_partitions_;
  /// for each op specifies its topological partition (1-based, 0 =
  /// topologically unique)
  mutable container::svector<size_t> op_partition_idx_;
  /// to map op object to the topological partitions need to be able to map them
  /// to their ordinals in input_
  mutable container::map<Op<S>, std::size_t> op_to_input_ordinal_;
  friend class NontensorWickState;  // NontensorWickState needs to access
                                    // members of this

  /// @brief counts the index occurrences of an input and memoizes them
  /// @param expr an expression
  /// @pre @p expr has been expanded (i.e. cannot contain a Sum as a
  /// subexpression)
  void extract_indices(const Expr &expr) const;

  /// @brief counts the index occurrences of the input, if not done yet: of
  /// the operator sequence, or of the expression (the first Product summand
  /// of a Sum; every summand of an expanded Sum has the same external
  /// indices)
  /// @throw Exception if the expression input is not expanded, or is a Sum
  /// without a Product summand
  void extract_indices() const;

  /// @return the external indices: the named indices of the context's
  /// CanonicalizeOptions if it has them, else the indices of the input that
  /// appear once in a nonproto slot or are pure protoindices, and the
  /// protoindices of these
  /// @pre the context names indices or extract_indices() has been called
  container::set<Index> external_indices() const;

  /// @return the noncovariant indices of the input with respect to
  /// @p external_indices: those that have protoindices, are protoindices, or
  /// do not appear exactly twice in nonproto slots, and are not external. A
  /// covariant index (a dummy that appears exactly twice) can be relabeled
  /// freely by reduce(), a noncovariant one cannot
  /// @pre extract_indices() has been called
  container::set<Index> noncovariant_indices(
      const container::set<Index> &external_indices) const;

  /// reduce() with the external indices, the noncovariant indices and the
  /// context given, for the contraction engine, which derives them once per
  /// compute() rather than once per term
  void reduce(ExprPtr &expr, const container::set<Index> &external_indices,
              const container::set<Index> &noncovariant_indices,
              const Context &ctx) const;

  /// upsizes `{nop,index}_topological_partition_`, filling new entries with
  /// zeroes noop if current size > new_size
  /// @param new_size the number of items in
  /// `{nop,index}_topological_partition_`
  /// @param type the type of partitions to update; if
  /// `type==TopologicalPartitionType::NormalOperator` updates
  /// `nop_partition_idx_`, else updates `op_topological_partitions_`
  /// @return the (updated) size of `{nop,index}_topological_partition_`
  size_t upsize_topological_partitions(size_t new_size,
                                       TopologicalPartitionType type) const {
    auto &topological_partitions =
        type == TopologicalPartitionType::NormalOperator ? nop_partition_idx_
                                                         : op_partition_idx_;
    using std::size;
    const auto current_size = size(topological_partitions);
    if (new_size > current_size) {
      topological_partitions.resize(new_size);
      for (size_t i = current_size; i != new_size; ++i)
        topological_partitions[i] = 0;
      return new_size;
    } else
      return current_size;
  }

  /// initializes input_
  /// @param nopseq the NormalOperatorSequence to initialize input_ with
  WickTheorem &init_input(
      const std::shared_ptr<NormalOperatorSequence<S>> &nopseq) {
    input_ = nopseq;

    if (input_->vacuum() != get_default_context(S).vacuum())
      throw Exception(
          "WickTheorem<S>::init_input(): input vacuum "
          "must match the default context vacuum");
    if constexpr (S == Statistics::BoseEinstein) {
      if (!input_->empty() && input_->vacuum() != Vacuum::Physical)
        throw Exception(
            "WickTheorem<S>::init_input(): bosonic operators must be "
            "normal-ordered relative to the physical vacuum");
    }

    // need to be able to look up ordinals of ops in the input expression to
    // make index partitions usable
    using nopseq_view_type = flattened_rangenest<NormalOperatorSequence<S>>;
    auto nopseq_view = nopseq_view_type(input_.get());
    std::size_t op_ord = 0;
    op_to_input_ordinal_.clear();
    op_to_input_ordinal_.reserve(input_->opsize());
    ranges::for_each(nopseq_view, [&](const auto &op) {
      op_to_input_ordinal_.emplace(op, op_ord);
      ++op_ord;
    });

    // populates input_partner_indices_
    {
      input_partner_indices_.clear();
      // for each NormalOperator
      for (auto &nop : *input_) {
        using ranges::views::reverse;
        using ranges::views::zip;

        // zip in reverse order to handle non-number-conserving ops (i.e.
        // nop.creators().size() != nop.annihilators().size()) reverse after
        // insertion to restore canonical partner index order (in the order of
        // particle indices in the normal operators) 7/18/2022 N.B. reverse(zip)
        // for some reason is broken, hence the ugliness
        std::size_t ninserted = 0;
        for (auto &&[cre, ann] :
             zip(reverse(nop.creators()), reverse(nop.annihilators()))) {
          input_partner_indices_.emplace_back(cre.index(), ann.index());
          ++ninserted;
        }
        std::reverse(input_partner_indices_.rbegin(),
                     input_partner_indices_.rbegin() + ninserted);
      }
    }

    return *this;
  }

  /// Evaluates wick_ theorem for a single NormalOperatorSequence
  /// @return the result of applying Wick's theorem
  ExprPtr compute_nopseq(const bool count_only) const {
    // precondition 1: spin-free version only supported for physical and Fermi
    // vacua
    if (get_default_context(S).spbasis() == SPBasis::Spinfree &&
        !(get_default_context(S).vacuum() == Vacuum::Physical ||
          (S == Statistics::FermiDirac &&
           get_default_context(S).vacuum() == Vacuum::SingleProduct)))
      throw Exception(
          "WickTheorem::compute: spinfree=true supported only for physical "
          "vacuum and for Fermi vacuum");

    extract_indices();

    // process cached nop_connections_input_, if needed
    if (!nop_connections_input_.empty())
      const_cast<WickTheorem<S> &>(*this).set_nop_connections(
          nop_connections_input_);
    // process cached nop_avoided_connections_input_, if needed
    if (!nop_avoided_connections_input_.empty())
      const_cast<WickTheorem<S> &>(*this).set_nop_avoided_connections(
          nop_avoided_connections_input_);
    // size nop_topological_partition_ to match input_, if needed
    upsize_topological_partitions(input_->size(),
                                  TopologicalPartitionType::NormalOperator);
    // initialize op partitions, if not done so
    if (input_->opsize() > 0 && op_npartitions_ == 0)
      make_default_op_partitions();

    // now compute
    auto result = compute_nontensor_wick(count_only);
    return result;
  }

  /// carries state down the stack of recursive calls
  struct NontensorWickState {
   public:
    /// @return the number of elements in a lower triangle of an `n` by `n`
    /// matrix
    template <typename T>
    static auto ntri(T n) {
      SEQUANT_ASSERT(n > 0);
      return n * (n - 1) / 2;
    }

    template <typename T>
    static auto lowtri_idx(T i, T j) {
      SEQUANT_ASSERT(i > j);
      return i * (i - 1) / 2 + j;
    }

    template <typename T, typename U>
    static auto uptri_idx(T i, T j, U n) {
      SEQUANT_ASSERT(i >= 0);
      SEQUANT_ASSERT(j >= 0);
      SEQUANT_ASSERT(i < static_cast<T>(n));
      SEQUANT_ASSERT(j < static_cast<T>(n));
      SEQUANT_ASSERT(i < j);
      return i * (2 * n - i - 1) / 2 + j - i - 1;
    }

    template <typename T>
    auto uptri_nop(T i, T j) const {
      return uptri_idx(i, j, this->nopseq.size());
    }

    template <typename T>
    auto uptri_op(T i, T j) const {
      return uptri_idx(i, j, this->wick.op_npartitions_);
    }

    /// @return the 0-based topological partition indices of @p op1 and
    /// @p op2
    /// @pre op partitions are defined, and @p op1 precedes @p op2 in the input
    auto op_partition_pair(const Op<S> &op1, const Op<S> &op2) const {
      auto ordinal_and_partition = [this](const Op<S> &op) {
        SEQUANT_ASSERT(wick.op_to_input_ordinal_.contains(op));
        const auto ord = wick.op_to_input_ordinal_[op];
        const auto partition_idx = wick.op_partition_idx_[ord];
        SEQUANT_ASSERT(partition_idx > 0);
        return std::pair{ord, partition_idx - 1};  // partition index 0-based
      };
      [[maybe_unused]] const auto [op1_ord, op1_partition_idx] =
          ordinal_and_partition(op1);
      [[maybe_unused]] const auto [op2_ord, op2_partition_idx] =
          ordinal_and_partition(op2);

      // op ordinals and partition indices are in increasing order
      SEQUANT_ASSERT(op1_ord < op2_ord);
      SEQUANT_ASSERT(op1_partition_idx < op2_partition_idx);
      return std::pair{op1_partition_idx, op2_partition_idx};
    }

    NontensorWickState(const WickTheorem<S> &wt,
                       const NormalOperatorSequence<S> &nopseq)
        : wick(wt),
          nopseq(nopseq),
          nopseq_size(nopseq.opsize()),
          ctx(get_default_context_snapshot(S)),
          external_indices(wt.external_indices()),
          noncovariant_indices(wt.noncovariant_indices(external_indices)),
          level(0),
          left_op_offset(0),
          count_only(false),
          count(0),
          nop_connections(nopseq.size()),
          nop_adjacency_matrix(ntri(nopseq.size()), 0),
          nop_nconnections(nopseq.size(), 0) {
      init_topological_partitions();
      // Cache map lookups outside recursion, preserving the map's treatment
      // of equivalent operator keys rather than numbering occurrences anew.
      op_input_ordinals.reserve(nopseq_size);
      auto operators =
          flattened_rangenest<NormalOperatorSequence<S>>(&this->nopseq);
      for (const auto &op : operators) {
        const auto it = wick.op_to_input_ordinal_.find(op);
        SEQUANT_ASSERT(it != wick.op_to_input_ordinal_.end());
        op_input_ordinals.push_back(it->second);
      }
    }

    NontensorWickState(const NontensorWickState &) = delete;
    NontensorWickState(NontensorWickState &&) = delete;
    NontensorWickState &operator=(const NontensorWickState &) = delete;
    NontensorWickState &operator=(NontensorWickState &&) = delete;

    const WickTheorem<S> &wick;        //!< the WickTheorem object using this
    NormalOperatorSequence<S> nopseq;  //!< current state of operator sequence
    // Original input positions, erased and restored alongside the active ops.
    container::svector<std::size_t> op_input_ordinals;
    std::size_t nopseq_size;                 //!< current size of nopseq
    Context ctx;                             //!< current context
    container::set<Index> external_indices;  //!< external indices of the input
    container::set<Index>
        noncovariant_indices;         //!< noncovariant indices of the input
    Product sp;                       //!< current prefactor
    std::size_t sp_initial_size = 0;  //!< size of prefactor at the start
    container::svector<std::pair<Op<S>, Op<S>>>
        contractions;  //!< current list of indices of contracted {qpann,qpcre}
                       //!< ops
    int level;         //!< level in recursive wick call stack
    size_t left_op_offset;  //!< where to start looking for contractions
                            //!< (ordinal in the current state of nopseq)
    bool count_only;  //!< if true, only track the total number of summands in
                      //!< the result (i.e. 1 (the normal product) + the number
                      //!< of contractions (if normal wick result is wanted) or
                      //!< the number of complete constractions (if want
                      //!< complete contractions only)
    std::atomic<size_t> count;  //!< if count_only is true, will count the
                                //!< total number of terms
    container::svector<std::bitset<max_input_size>>
        nop_connections;  //!< bitmask of connections for each nop (1 =
                          //!< connected)
    container::svector<size_t>
        nop_adjacency_matrix;  //!< number of connections between each nop, only
                               //!< lower triangle is kept

    /// for each NormalOperator specifies how many connections it currently has
    /// @note exists to avoid the need to traverse nop_adjacency_matrix
    container::svector<size_t> nop_nconnections;
    /// current state of nop partitions (will only match contents of
    /// nop_to_partition before any contractions have occurred)
    /// - when a normal operator is connected it's removed from the partition
    /// - when it is disconnected fully it's re-added to the partition
    container::svector<container::set<size_t>> nop_partitions;

    container::svector<size_t>
        op_partition_cdeg_matrix;  //!< contraction degree
                                   //!< (number of contractions) between
                                   //!< each topologically-equivalent group
                                   //!< of Op<S> objects, only the upper
                                   //!< triangle is kept

    /// for each Op<S> partition specifies how many contractions it currently
    /// has
    /// @note exists to avoid the need to traverse op_partition_cdeg_matrix
    container::svector<size_t> op_partition_ncontractions;

    /// "applies" this->contractions to the partner index pairs from
    /// this->wick.input_partner_indices_ to produce the current target list of
    /// partner indices
    /// @return std::pair `{target_partner_indices, ncycles}`, where
    ///         `target_partner_indices` is the current target list of
    ///          partner indices and `ncycles` is the number of contraction
    ///          cycles
    auto make_target_partner_indices() const {
      // copy all pairs in the input product
      container::svector<std::pair<Index, Index>> result(
          this->wick.input_partner_indices_);
      std::size_t ncycles = 0;
      // for every contraction so far encountered ...
      for (auto &[qpann_op, qpcre_op] : contractions) {
        // N.B. contractions contains indices of _quasiparticle_
        // annihilators/creators which might have been in either
        // bra (physical annihilators) or ket (physical creators) of
        // the input nops  ... hence when matching qp indices to the
        // input partner indices must check operator action
        // ... if both qpann and qpcre ops were in the input list, "merge" their
        // pairs
        const auto *qpann_op_ptr = &qpann_op;
        const auto *qpcre_op_ptr = &qpcre_op;

        //        std::wcout << "make_target_partner_indices: qpann_op="
        //                   << qpann_op_ptr->to_latex()
        //                   << " qpcre_op=" << qpcre_op_ptr->to_latex() <<
        //                   "\n";
        auto ann_it = ranges::find_if(result, [&](const auto &p) {
          return (qpann_op_ptr->action() == Action::Annihilate &&
                  p.second == qpann_op_ptr->index()) ||
                 (qpcre_op_ptr->action() == Action::Annihilate &&
                  p.second == qpcre_op_ptr->index());
        });
        if (ann_it != result.end()) {
          //          std::wcout << "make_target_partner_indices: found ann_it =
          //          {"
          //                     << ann_it->first.to_latex() << ", "
          //                     << ann_it->second.to_latex() << "}\n";
          auto cre_it = ranges::find_if(result, [&](const auto &p) {
            return (qpcre_op_ptr->action() == Action::Create &&
                    p.first == qpcre_op_ptr->index()) ||
                   (qpann_op_ptr->action() == Action::Create &&
                    p.first == qpann_op_ptr->index());
          });
          if (cre_it != result.end()) {
            //            std::wcout << "make_target_partner_indices: found
            //            cre_it = {"
            //                       << cre_it->first.to_latex() << ", "
            //                       << cre_it->second.to_latex() << "}\n";
            if (ann_it == cre_it) {
              result.erase(cre_it);
              ncycles++;
            } else if (cre_it > ann_it) {
              ann_it->second = std::move(cre_it->second);
              result.erase(cre_it);
            } else {  // cre_it < ann_it
              cre_it->first = std::move(ann_it->first);
              result.erase(ann_it);
            }
          }
        }
      }
      return std::make_pair(result, ncycles);
    }

    // populates partitions using the data from nop_topological_partition
    void init_topological_partitions() {
      // nop partitions
      {
        // partition indices in wick.nop_partition_idx_ are 1-based
        const auto npartitions = wick.nop_npartitions_;
        nop_partitions.resize(npartitions);
        size_t cnt = 0;
        ranges::for_each(wick.nop_partition_idx_,
                         [this, &cnt](size_t partition_idx) {
                           if (partition_idx > 0) {  // in a partition
                             nop_partitions.at(partition_idx - 1).insert(cnt);
                           }
                           ++cnt;
                         });
        // assert that we don't have empty partitions due to broken logic
        // upstream
        SEQUANT_ASSERT(ranges::any_of(nop_partitions, [](auto &&partition) {
                         return partition.empty();
                       }) == false);
      }

      // op partitions
      {
        // partition indices in nop_to_partition are 1-based
        // unlike nops, each op is in a partition
        const auto npartitions = wick.op_npartitions_;
        op_partition_cdeg_matrix.resize(ntri(npartitions));
        ranges::fill(op_partition_cdeg_matrix, 0);
        op_partition_ncontractions.resize(npartitions);
        ranges::fill(op_partition_ncontractions, 0);
      }
    }

    /// @brief Updates connectivity if contraction satisfies target connectivity

    /// If the target connectivity will be violated by this contraction, keep
    /// the state unchanged and return false.
    /// Also rejects contractions between operator pairs specified via
    /// set_nop_avoided_connections().
    template <typename Cursor>
    inline bool connect(const container::svector<std::bitset<max_input_size>>
                            &target_nop_connections,
                        const container::svector<std::bitset<max_input_size>>
                            &avoided_nop_connections,
                        const Cursor &op1_cursor, const Cursor &op2_cursor) {
      SEQUANT_ASSERT(op1_cursor.ordinal() < op2_cursor.ordinal());

      // reject if this pair of normal operators is forbidden from contracting
      {
        const auto nop1_idx = op1_cursor.range_ordinal();
        const auto nop2_idx = op2_cursor.range_ordinal();
        if (!avoided_nop_connections.empty() &&
            !avoided_nop_connections[nop1_idx].test(nop2_idx)) {
          return false;
        }
      }

      // add contraction to the grand list
      auto register_contraction = [&]() {
        SEQUANT_ASSERT(ranges::contains(
                           this->contractions,
                           std::make_pair(*(op1_cursor.elem_iter()),
                                          *(op2_cursor.elem_iter()))) == false);
        this->contractions.emplace_back(*op1_cursor.elem_iter(),
                                        *op2_cursor.elem_iter());
      };

      auto update_nop_metadata = [this](size_t nop_idx) {
        const auto nconnections = nop_nconnections[nop_idx];
        // if using topological partitions for normal ops, and this operator is
        // in one of them, remove it on first connection
        if (!nop_partitions.empty()) {
          auto partition_idx = wick.nop_partition_idx_[nop_idx];
          if (nconnections == 0 && partition_idx > 0) {
            --partition_idx;  // to 0-based
            SEQUANT_ASSERT(nop_partitions.at(partition_idx).size() > 0);
            [[maybe_unused]] auto removed =
                nop_partitions[partition_idx].erase(nop_idx);
            SEQUANT_ASSERT(removed);
          }
        }
        ++nop_nconnections[nop_idx];
      };

      auto update_op_metadata = [this](const Op<S> &op1, const Op<S> &op2) {
        if (!this->wick.op_partition_idx_.empty()) {
          const auto [op1_partition_idx, op2_partition_idx] =
              op_partition_pair(op1, op2);

          SEQUANT_ASSERT(op_partition_cdeg_matrix.size() >
                         uptri_op(op1_partition_idx, op2_partition_idx));
          op_partition_cdeg_matrix[uptri_op(op1_partition_idx,
                                            op2_partition_idx)] += 1;
          ++op_partition_ncontractions[op1_partition_idx];
          ++op_partition_ncontractions[op2_partition_idx];
        }
      };

      // local vars
      const auto nop1_idx = op1_cursor.range_ordinal();
      const auto nop2_idx = op2_cursor.range_ordinal();
      if (target_nop_connections
              .empty()) {  // if no constraints, all is fair game
        update_nop_metadata(nop1_idx);
        update_nop_metadata(nop2_idx);
        update_op_metadata(*op1_cursor.elem_iter(), *op2_cursor.elem_iter());
        register_contraction();
        return true;
      }
      const auto nop1_nop2_connected = nop_connections[nop1_idx].test(nop2_idx);

      // update the connectivity
      if (!nop1_nop2_connected) {
        nop_connections[nop1_idx].set(nop2_idx);
        nop_connections[nop2_idx].set(nop1_idx);
      }

      // test if nop1 has enough remaining indices to satisfy
      const auto nidx_nop1_remain =
          op1_cursor.range_iter()->size() -
          1;  // how many indices nop1 has minus this index
      const auto nidx_nop1_needs =
          (nop_connections[nop1_idx] | target_nop_connections[nop1_idx])
              .flip()
              .count();
      if (nidx_nop1_needs > nidx_nop1_remain) {
        if (!nop1_nop2_connected) {
          nop_connections[nop1_idx].reset(nop2_idx);
          nop_connections[nop2_idx].reset(nop1_idx);
        }
        return false;
      }

      // test if nop2 has enough remaining indices to satisfy
      const auto nidx_nop2_remain =
          op2_cursor.range_iter()->size() -
          1;  // how many indices nop2 has minus this index
      const auto nidx_nop2_needs =
          (nop_connections[nop2_idx] | target_nop_connections[nop2_idx])
              .flip()
              .count();
      if (nidx_nop2_needs > nidx_nop2_remain) {
        if (!nop1_nop2_connected) {
          nop_connections[nop1_idx].reset(nop2_idx);
          nop_connections[nop2_idx].reset(nop1_idx);
        }
        return false;
      }

      nop_adjacency_matrix[uptri_nop(nop1_idx, nop2_idx)] += 1;
      update_nop_metadata(nop1_idx);
      update_nop_metadata(nop2_idx);
      update_op_metadata(*op1_cursor.elem_iter(), *op2_cursor.elem_iter());

      register_contraction();
      return true;
    }

    /// @brief Updates connectivity when contraction is reversed
    template <typename Cursor>
    inline void disconnect(const container::svector<std::bitset<max_input_size>>
                               &target_nop_connections,
                           const Cursor &op1_cursor, const Cursor &op2_cursor) {
      SEQUANT_ASSERT(op1_cursor.ordinal() < op2_cursor.ordinal());

      auto unregister_contraction = [&]() {
        // remove contraction from the grand list
        const auto found_contraction_it = ranges::find(
            this->contractions, std::make_pair(*(op1_cursor.elem_iter()),
                                               *(op2_cursor.elem_iter())));
        SEQUANT_ASSERT(found_contraction_it != ranges::end(this->contractions));
        this->contractions.erase(found_contraction_it);
      };

      auto update_nop_metadata = [this](size_t nop_idx) {
        SEQUANT_ASSERT(nop_nconnections.at(nop_idx) > 0);
        const auto nconnections = --nop_nconnections[nop_idx];
        if (!nop_partitions.empty()) {
          auto partition_idx = wick.nop_partition_idx_[nop_idx];
          if (nconnections == 0 && partition_idx > 0) {
            --partition_idx;  // to 0-based
            [[maybe_unused]] auto inserted =
                nop_partitions.at(partition_idx).insert(nop_idx);
            SEQUANT_ASSERT(inserted.second);
          }
        }
      };

      auto update_op_metadata = [this](const Op<S> &op1, const Op<S> &op2) {
        if (!this->wick.op_partition_idx_.empty()) {
          const auto [op1_partition_idx, op2_partition_idx] =
              op_partition_pair(op1, op2);

          SEQUANT_ASSERT(op_partition_cdeg_matrix.size() >
                         uptri_op(op1_partition_idx, op2_partition_idx));
          SEQUANT_ASSERT(op_partition_cdeg_matrix[uptri_op(
                             op1_partition_idx, op2_partition_idx)] > 0);
          op_partition_cdeg_matrix[uptri_op(op1_partition_idx,
                                            op2_partition_idx)] -= 1;
          SEQUANT_ASSERT(op_partition_ncontractions[op1_partition_idx] > 0);
          SEQUANT_ASSERT(op_partition_ncontractions[op2_partition_idx] > 0);
          --op_partition_ncontractions[op1_partition_idx];
          --op_partition_ncontractions[op2_partition_idx];
        }
      };

      // local vars
      const auto nop1_idx = op1_cursor.range_ordinal();
      const auto nop2_idx = op2_cursor.range_ordinal();
      update_nop_metadata(nop1_idx);
      update_nop_metadata(nop2_idx);
      update_op_metadata(*op1_cursor.elem_iter(), *op2_cursor.elem_iter());
      unregister_contraction();
      if (target_nop_connections.empty())  // if no constraints, we don't keep
                                           // track of individual connections
        return;
      SEQUANT_ASSERT(nop_connections[nop1_idx].test(nop2_idx));

      auto &adjval = nop_adjacency_matrix[uptri_nop(nop1_idx, nop2_idx)];
      SEQUANT_ASSERT(adjval > 0);
      adjval -= 1;
      if (adjval == 0) {
        nop_connections[nop1_idx].reset(nop2_idx);
        nop_connections[nop2_idx].reset(nop1_idx);
      }
    }
  };  // NontensorWickState

  /// Applies most naive version of Wick's theorem, where the sign rule involves
  /// counting Ops
  /// @return the result
  ExprPtr compute_nontensor_wick(const bool count_only) const {
    HashingAccumulator result;  //!< current value of the result
    std::mutex mtx;             // used in critical sections updating the result
    auto result_plus_mutex = std::make_pair(&result, &mtx);
    NontensorWickState state(*this, *input_);
    state.count_only = count_only;
    if (prefactor_) {
      state.sp = this->prefactor_.template as<Product>().deep_copy();
      state.sp_initial_size = state.sp.size();
    }

    // TODO extract index->particle maps

    if (Logger::instance().wick_contract) {
      std::wcout << "nop topological partitions: {\n";
      for (auto &&toppart : state.nop_partitions) {
        std::wcout << "{" << std::endl;
        for (auto &&op_idx : toppart) {
          std::wcout << op_idx << std::endl;
        }
        std::wcout << "}" << std::endl;
      }
      std::wcout << "}" << std::endl;
    }

    recursive_nontensor_wick(result_plus_mutex, state);

    // if computing everything, and the user does not insist on some
    // target contractions, include the contraction-free term
    if (!full_contractions_ &&
        (nop_nconnections_total_ == 0 || !pairwise_connectivity())) {
      if (count_only) {
        ++state.count;
      } else {
        auto [phase, normop] = normalize(*input_, input_partner_indices_);
        ExprPtr summand = normop;
        if (phase != 1) summand *= ex<Constant>(phase);
        if (prefactor_) {
          summand *= prefactor_;
          auto bp = summand->canonicalize();
          summand *= bp;
        }
        if (!summand.template is<Product>()) {
          summand = ex<Product>(summand);
        }

        result_plus_mutex.first->append(std::move(summand));
      }
    }

    // convert result to an Expr
    // if result.size() == 0, return null ptr
    ExprPtr result_expr;
    if (count_only) {  // count only? return the total number as a Constant
      SEQUANT_ASSERT(result.empty());
      result_expr = ex<Constant>(state.count.load());
    } else
      result_expr = result.make_expr(true);
    return result_expr;
  }

 public:
  virtual ~WickTheorem();

 private:
  void recursive_nontensor_wick(
      std::pair<HashingAccumulator *, std::mutex *> &result,
      NontensorWickState &state) const {
    using nopseq_view_type = flattened_rangenest<NormalOperatorSequence<S>>;
    auto nopseq_view = nopseq_view_type(&state.nopseq);
    using std::begin;
    using std::end;

    const auto &ctx = state.ctx;
    const auto &ibr = ctx.index_basis_registry();

    static const container::svector<std::bitset<max_input_size>> unconstrained;
    const auto &target_connections =
        pairwise_connectivity() ? nop_connections_ : unconstrained;
    const auto &avoided_connections = nop_avoided_connections_;

    // if full contractions needed, make contractions involving first index with
    // another index, else contract any index i with index j (i<j)
    auto left_op_offset = state.left_op_offset;
    auto op_left_iter = ranges::next(begin(nopseq_view),
                                     left_op_offset);  // left op to contract

    // optimization: can't contract fully if first op is not a qp annihilator
    if (full_contractions_ &&
        !is_qpannihilator(*op_left_iter, input_->vacuum(), ibr))
      return;

    const auto op_left_iter_fence =
        full_contractions_ ? ranges::next(op_left_iter) : end(nopseq_view);
    for (; op_left_iter != op_left_iter_fence;
         ++op_left_iter, ++left_op_offset) {
      auto &op_left_cursor = ranges::get_cursor(op_left_iter);
      const auto op_left_ordinal = op_left_cursor.ordinal();
      const auto op_left_input_ordinal =
          state.op_input_ordinals[op_left_ordinal];
      SEQUANT_ASSERT(op_left_input_ordinal ==
                     op_to_input_ordinal_.find(*op_left_iter)->second);

      auto op_right_iter = ranges::next(op_left_iter);
      for (; op_right_iter != end(nopseq_view);) {
        auto &op_right_cursor = ranges::get_cursor(op_right_iter);
        const auto op_right_ordinal = op_right_cursor.ordinal();
        const auto op_right_input_ordinal =
            state.op_input_ordinals[op_right_ordinal];
        SEQUANT_ASSERT(op_right_input_ordinal ==
                       op_to_input_ordinal_.find(*op_right_iter)->second);

        if (op_right_iter != op_left_iter &&
            op_left_cursor.range_iter() !=
                op_right_cursor
                    .range_iter()  // can't contract within same normop
        ) {
          // clang-format off
          /// reports whether the contraction specified by `op_{left,right}_cursors` is unique;
          /// @return `{is_unique, nop_topological_weight}` where `is_unique` is true if the contraction is unique;
          ///         for unique_contractions `nop_topological_weight` specifies the topological weight for the contraction due to equivalences of NormalOperator's
          // clang-format on
          auto is_topologically_unique = [&]() {
            // with current way I exploit op symmetry, equivalence of nops is
            // not exploitable for pruning search tree early ... this is due to
            // the fact that nonuniqueness of contractions due to nop symmetry
            // can only be decided when final contraction matrix order is
            // available
            constexpr bool use_nop_symmetry = false;
            std::size_t nop_topological_weight = 1;

            bool is_unique = true;
            if (use_topology_) {
              auto &nop_right = *(op_right_cursor.range_iter());
              auto op_right_it = op_right_cursor.elem_iter();

              // check against the degeneracy deduced by index partition
              constexpr bool use_op_partition_groups = true;
              constexpr bool test_vs_old_code = false;

              [[maybe_unused]] size_t ref_op_psymm_weight = 1;
              if constexpr (test_vs_old_code) {
                auto op_right_idx_in_opseq =
                    op_right_it - ranges::begin(nop_right);
                auto &hug_right = nop_right.hug();
                auto &group_right = hug_right->group(op_right_idx_in_opseq);
                if (group_right.second.find(op_right_idx_in_opseq) ==
                    group_right.second.begin())
                  ref_op_psymm_weight =
                      hug_right->group_size(op_right_idx_in_opseq);
                else
                  ref_op_psymm_weight = 0;
              }

              {
                const auto op_left_partition_idx =
                    state.wick.op_partition_idx_[op_left_input_ordinal] - 1;
                const auto op_right_partition_idx =
                    state.wick.op_partition_idx_[op_right_input_ordinal] - 1;
                const auto past_op_right_partition_idx =
                    op_right_partition_idx + 1;

                // contract only the first free op in left partition
                // this is ensured automatically if full_contractions_==true
                if (!full_contractions_) {
                  const std::size_t left_partition_ncontr_total =
                      state.op_partition_ncontractions[op_left_partition_idx];
                  const auto &op_left_partition =
                      state.wick.op_partitions_[op_left_partition_idx];
                  const std::size_t op_left_ord_in_partition =
                      op_left_partition.find(op_left_input_ordinal) -
                      op_left_partition.begin();
                  is_unique =
                      left_partition_ncontr_total == op_left_ord_in_partition;
                }

                // also skip contractions that would connect op1_partition with
                // op2_partition (op1_partition<op2_partition) if there is
                // another partition p>op2_partition that op1_partition
                // is connected to
                if (use_op_partition_groups && is_unique &&
                    past_op_right_partition_idx < this->op_npartitions_) {
                  const auto left_partition_ncontr_past_right_partition =
                      std::span<size_t>(
                          state.op_partition_cdeg_matrix.data() +
                              state.uptri_op(op_left_partition_idx,
                                             past_op_right_partition_idx),
                          op_npartitions_ - past_op_right_partition_idx);

                  if (ranges::any_of(
                          left_partition_ncontr_past_right_partition,
                          [](auto x) {
                            return x > 0;
                          })) {  // only contract with a partition if had not
                                 // already contracted to partitions past it
                    is_unique = false;
                  }
                }

                // contract to the first free op in the right partition
                if (is_unique) {
                  const std::size_t right_partition_ncontr_total =
                      state.op_partition_ncontractions[op_right_partition_idx];
                  const auto &op_right_partition =
                      state.wick.op_partitions_[op_right_partition_idx];
                  const std::size_t op_right_ord_in_partition =
                      op_right_partition.find(op_right_input_ordinal) -
                      op_right_partition.begin();
                  is_unique =
                      right_partition_ncontr_total == op_right_ord_in_partition;

                  if (is_unique && test_vs_old_code) {
                    // old code assumes bra/ket of each NormalOperator forms
                    // a single partition
                    const auto nop_right_input =
                        input_->at(op_right_cursor.range_ordinal());
                    const auto op_right_ord_in_nop_input =
                        ranges::find(nop_right_input, *op_right_it) -
                        ranges::begin(nop_right_input);
                    if (op_right_partition.size() ==
                        nop_right_input.hug()->group_size(
                            op_right_ord_in_nop_input)) {
                      SEQUANT_ASSERT(ref_op_psymm_weight ==
                                     op_right_partition.size() -
                                         op_right_ord_in_partition);
                    }
                  }
                }
              }

              // account for topologically-equivalent normal operators
              if (use_nop_symmetry && is_unique &&
                  !state.nop_partitions.empty()) {
                auto nop_right_idx =
                    ranges::get_cursor(op_right_iter)
                        .range_ordinal();  // the index of normal operator
                auto nop_right_partition_idx = state.wick.nop_partition_idx_.at(
                    nop_right_idx);  // the partition to which this normal
                                     // operator belongs to (0 = none)
                if (nop_right_partition_idx >
                    0) {                      // if part of a partition ...
                  --nop_right_partition_idx;  // to 0-based
                  const auto &nop_right_partition =
                      state.nop_partitions.at(nop_right_partition_idx);
                  if (!nop_right_partition.empty()) {  // ... and the partition
                                                       // is not empty ...
                    const auto it = nop_right_partition.find(nop_right_idx);
                    // .. and not missing from the partition (because then it's
                    // topologically unique) ...
                    if (it != nop_right_partition.end()) {
                      // ... and first in the partition
                      if (it == nop_right_partition.begin()) {
                        // account for the entire partition by scaling the
                        // contribution from the first contraction from this
                        // normal operator
                        nop_topological_weight = nop_right_partition.size();
                      } else
                        is_unique = false;
                    }
                  }
                }
              }  // use_nop_symmetry

            }  // use_topology
            return std::make_tuple(is_unique, nop_topological_weight);
          };

          // clang-format off
          /// @return the permutational symmetry factor of a contraction order matrix
          // clang-format on
          auto op_permutational_degeneracy = [&]() {
            rational result = 1;
            const auto &contraction_order_matrix_uptri =
                state.op_partition_cdeg_matrix;
            for (auto i :
                 ranges::views::iota(std::size_t{0}, op_npartitions_)) {
              const auto partition_i_size = op_partitions_[i].size();
              if (partition_i_size > 1) {
                result *= factorial(partition_i_size);
                for (auto j : ranges::views::iota(i + 1, op_npartitions_)) {
                  const auto ncontr_ij =
                      contraction_order_matrix_uptri[state.uptri_op(i, j)];
                  if (ncontr_ij > 1) result /= factorial(ncontr_ij);
                }
                // if partially contracted account for non-contracted ops in the
                // partition # of currently contracted
                const auto partition_i_ncontr =
                    state.op_partition_ncontractions[i];
                // # of currently non-contracted ops
                const auto partition_i_noncontr =
                    partition_i_size - partition_i_ncontr;
                // sanity check: only full contractions encountered
                // if full_contractions_==true
                SEQUANT_ASSERT(!full_contractions_ ||
                               partition_i_noncontr == 0);
                if (partition_i_noncontr > 1)
                  result /= factorial(partition_i_noncontr);
              }
            }
            return result;
          };

          // check if can contract these indices and
          // check connectivity constraints (if needed)
          if (can_contract(*op_left_iter, *op_right_iter, ctx.vacuum(),
                           ctx.index_basis_registry())) {
            auto &&[is_unique, nop_top_degen] = is_topologically_unique();
            if (is_unique) {
              if (state.connect(target_connections, avoided_connections,
                                ranges::get_cursor(op_left_iter),
                                ranges::get_cursor(op_right_iter))) {
                if (Logger::instance().wick_contract) {
                  std::wcout << "level " << state.level << ":contracting "
                             << io::latex::to_string(*op_left_iter) << " with "
                             << io::latex::to_string(*op_right_iter)
                             << " (nop_top_degen=" << nop_top_degen << ")"
                             << std::endl;
                  std::wcout << " current nopseq = "
                             << io::latex::to_string(state.nopseq) << std::endl;
                }

                // update the phase, if needed
                int64_t phase = 1;
                if (statistics == Statistics::FermiDirac) {
                  const auto distance =
                      ranges::get_cursor(op_right_iter).ordinal() -
                      ranges::get_cursor(op_left_iter).ordinal() - 1;
                  if (distance % 2) {
                    phase *= -1;
                  }
                }

                // update the prefactor and nopseq
                Product sp_copy = state.sp;
                state.sp.append(
                    static_cast<int64_t>(nop_top_degen) * phase,
                    contract(*op_left_iter, *op_right_iter,
                             deduced_variance(*op_left_iter, *op_right_iter,
                                              ctx.vacuum()),
                             deduced_variance(*op_right_iter, *op_left_iter,
                                              ctx.vacuum()),
                             ctx.vacuum(), ctx.index_basis_registry()));

                // update the stats
                ++stats_.num_attempted_contractions;

                // remove from back to front
                Op<S> right = *op_right_iter;
                ranges::get_cursor(op_right_iter).erase();
                state.op_input_ordinals.erase(state.op_input_ordinals.begin() +
                                              op_right_ordinal);
                --state.nopseq_size;
                Op<S> left = *op_left_iter;
                ranges::get_cursor(op_left_iter).erase();
                state.op_input_ordinals.erase(state.op_input_ordinals.begin() +
                                              op_left_ordinal);
                --state.nopseq_size;

                // std::wcout << "  nopseq after contraction = " <<
                // io::latex::to_string(state.nopseq) << std::endl;

                // if have a nonzero result ...
                if (state.sp.size() != state.sp_initial_size) {
                  // update the result if nothing left to contract and
                  if (!full_contractions_ ||
                      (full_contractions_ && state.nopseq_size == 0)) {
                    if (!state.count_only) {
                      // clang-format off
                      // this will include:
                      // - topological factor, i.e. op_permutational_degeneracy()
                      // - (optional) cycle prefactor (for spin-free Fermi-vacuum wick)
                      // - (optional) phase due to reordering the uncontracted ops to the original order
                      // clang-format on
                      auto scalar_prefactor = op_permutational_degeneracy();

                      if (full_contractions_) {
                        // for spinfree Wick over Fermi vacuum, we need to
                        // include extra x2 factor for each cycle
                        if (S == Statistics::FermiDirac &&
                            ctx.vacuum() == Vacuum::SingleProduct &&
                            ctx.spbasis() == SPBasis::Spinfree) {
                          auto [target_partner_indices, ncycles] =
                              state.make_target_partner_indices();
                          SEQUANT_ASSERT(
                              target_partner_indices
                                  .empty());  // all ops are contracted out
                          scalar_prefactor *= 1 << ncycles;
                        }
                        auto prefactor = state.sp.clone();
                        prefactor.template as<Product>().scale(
                            std::move(scalar_prefactor));
                        this->reduce(prefactor, state.external_indices,
                                     state.noncovariant_indices, state.ctx);
                        auto bp = prefactor->canonicalize();
                        prefactor *= bp;

                        result.second->lock();
                        //              std::wcout << "got " <<
                        //              io::latex::to_string(state.sp)
                        //              << std::endl;
                        result.first->append(std::move(prefactor));
                        //              std::wcout << "now up to " <<
                        //              result.first->size()
                        //              << " terms" << std::endl;
                        result.second->unlock();
                      } else {
                        auto [target_partner_indices, ncycles] =
                            state.make_target_partner_indices();

                        // for spinfree Wick over Fermi vacuum, we need to
                        // include extra x2 factor for each cycle
                        if (ncycles > 0 &&
                            ctx.vacuum() == Vacuum::SingleProduct &&
                            ctx.spbasis() == SPBasis::Spinfree) {
                          scalar_prefactor *= 1 << ncycles;
                        }

                        // restore the index pairings into as original order
                        // as possible to make the results as simple as possible
                        // p.s. Kutzelnigg refers to this as generalized Wick
                        //      theorem
                        auto [phase, op] =
                            normalize(state.nopseq, target_partner_indices);
                        scalar_prefactor *= phase;

                        auto summand = state.sp.clone();
                        summand.template as<Product>().scale(
                            std::move(scalar_prefactor));
                        if (!op->empty()) summand *= std::move(op);
                        if (state.sp_initial_size > 0) {
                          this->reduce(summand, state.external_indices,
                                       state.noncovariant_indices, state.ctx);
                          auto bp = summand->canonicalize();
                          summand *= bp;
                        }
                        if (!summand.template is<Product>()) {
                          summand = ex<Product>(summand);
                        }

                        result.second->lock();
                        result.first->append(std::move(summand));
                        result.second->unlock();
                      }
                    } else
                      ++state.count;

                    // update the stats: count this contraction as useful
                    ++stats_.num_useful_contractions;
                  }
                }

                if (state.nopseq_size != 0) {
                  const auto current_num_useful_contractions =
                      stats_.num_useful_contractions.load();
                  ++state.level;
                  state.left_op_offset = left_op_offset;
                  recursive_nontensor_wick(result, state);
                  --state.level;
                  // this contraction is useful if it leads to useful
                  // contractions as a result ... thus same contraction
                  // can be useful multiple times
                  if (current_num_useful_contractions !=
                      stats_.num_useful_contractions.load())
                    ++stats_.num_useful_contractions;
                }

                // restore the prefactor and nopseq
                state.sp = std::move(sp_copy);
                // restore from front to back
                ranges::get_cursor(op_left_iter).insert(std::move(left));
                state.op_input_ordinals.insert(
                    state.op_input_ordinals.begin() + op_left_ordinal,
                    op_left_input_ordinal);
                ++state.nopseq_size;
                ranges::get_cursor(op_right_iter).insert(std::move(right));
                state.op_input_ordinals.insert(
                    state.op_input_ordinals.begin() + op_right_ordinal,
                    op_right_input_ordinal);
                ++state.nopseq_size;
                state.disconnect(target_connections,
                                 ranges::get_cursor(op_left_iter),
                                 ranges::get_cursor(op_right_iter));
                //            std::wcout << "  restored nopseq = " <<
                //            io::latex::to_string(state.opseq) << std::endl;
              }  // connect succeeded
            }    // topologically-unique contraction
          }      // can_contract
          ++op_right_iter;
        } else {
          ++op_right_iter;
        }
      }  // right op iter
    }    // left op iter
  }

 public:
  static bool can_contract(
      const Op<S> &left, const Op<S> &right,
      Vacuum vacuum = get_default_context(S).vacuum(),
      const std::shared_ptr<const IndexBasisRegistry> &ibr =
          get_default_context(S).index_basis_registry()) {
    // for bosons can only do Wick's theorem for physical vacuum (or similar)
    if constexpr (statistics == Statistics::BoseEinstein)
      SEQUANT_ENFORCE(vacuum == Vacuum::Physical);
    return sequant::can_contract(left, right, vacuum, ibr);
  }

  /// the value of a single contraction between @p bra (the annihilator's
  /// index) and @p ket (the creator's index), both already projected onto
  /// the common quasiparticle space: their overlap, which is a Kronecker
  /// delta if both are in one basis instance and either its metric is unit or
  /// one operator is covariant and the other contravariant, unless the vacuum
  /// is a multiproduct; this is where a spin-free variant would substitute its
  /// own tensors. An index without a basis instance may yet be narrowed to one
  /// by a delta of the input, so its overlap is left to reduce().
  /// @param bra_variance,ket_variance the variances of the annihilator and of
  /// the creator, which become those of the bra and ket slots of the value
  static ExprPtr contraction_value(const Index &bra, const Index &ket,
                                   SlotVariance bra_variance,
                                   SlotVariance ket_variance,
                                   bool left_is_annihilator, Vacuum vacuum) {
    if (vacuum != Vacuum::MultiProduct)
      return bra.basis().has_basis_instance() &&
                     ket.basis().has_basis_instance()
                 ? make_identity(bra, ket, bra_variance, ket_variance)
                 : make_overlap(bra, ket, bra_variance, ket_variance);
    return left_is_annihilator
               ? density::make_hole_rdm(bra, ket, bra_variance, ket_variance)
               : density::make_rdm(bra, ket, bra_variance, ket_variance);
  }

  static ExprPtr contract(const Op<S> &left, const Op<S> &right,
                          Vacuum vacuum = get_default_context(S).vacuum(),
                          const std::shared_ptr<const IndexBasisRegistry> &ibr =
                              get_default_context(S).index_basis_registry()) {
    return contract(left, right, left.variance(), right.variance(), vacuum,
                    ibr);
  }

  /// @param left_variance,right_variance the variances that @p left and
  /// @p right are taken to have
  static ExprPtr contract(
      const Op<S> &left, const Op<S> &right, SlotVariance left_variance,
      SlotVariance right_variance, Vacuum vacuum,
      const std::shared_ptr<const IndexBasisRegistry> &ibr) {
    SEQUANT_ASSERT(can_contract(left, right, vacuum, ibr));
    // contraction result depends on whether the left/right (L, R) spaces
    // are pure qp annihilator (hole, H) or qp creator (particle, P) subspaces
    // or not, i.e. on whether L ⊆ H and R ⊆ P. The either of the conditions
    // does not hold need to "project" either L or R to the corresponding
    // intersection with the hole/particle spaces (l = L ∩ H, r = R ∩ P)
    // before adding the contraction result, i.e. overlap:
    // - both pure (L ⊆ H and R ⊆ P): result = s(L,R)
    // - neither pure: result = δ(L,l) s(l,r) δ(R,r)
    // - only L ⊆ H: result = s(L,r) δ(R,r)
    // - only R ⊆ P: result = δ(L,l) s(l,R)
    // where δ(L,l) is the overlap s(L,l) if the basis of L has no part in
    // the subspace (see detail::projected_on())
    // N.B. This is a simplified version of the reality, since qp character
    // depends on the Op's action, so the H/P depend on whether left/right is
    // a creator/annihilator
    const auto left_is_pure = is_pure_qpannihilator<S>(left, vacuum, ibr);
    const auto right_is_pure = is_pure_qpcreator<S>(right, vacuum, ibr);

    IndexSpace qpspace_common;
    if (!left_is_pure || !right_is_pure) {
      const auto qpspace_left = qpannihilator_space<S>(left, vacuum, ibr);
      const auto qpspace_right = qpcreator_space<S>(right, vacuum, ibr);
      qpspace_common = ibr->intersection(qpspace_left, qpspace_right);
    }

    if constexpr (S == Statistics::FermiDirac) {
      if (vacuum == Vacuum::MultiProduct) {
        detail::assert_protoindexed_not_active(
            *ibr,
            left_is_pure && right_is_pure
                ? ibr->intersection(left.index().space(), right.index().space())
                : qpspace_common,
            left.index(), right.index());
      }
    }

    auto project = [&](const Index &idx) {
      return detail::tmp_projected_on(*ibr, qpspace_common, idx);
    };

    std::optional<Index> left_qp_idx;
    if (!left_is_pure) left_qp_idx = project(left.index());

    std::optional<Index> right_qp_idx;
    if (!right_is_pure) right_qp_idx = project(right.index());

    // preserve bra/ket positions of left & right
    const auto left_is_ann = left.action() == Action::Annihilate;
    SEQUANT_ASSERT(left_is_ann || right.action() == Action::Annihilate);
    const auto bra_is_pure = left_is_ann ? left_is_pure : right_is_pure;
    const auto ket_is_pure = left_is_ann ? right_is_pure : left_is_pure;
    const auto &bra_idx = left_is_ann ? left.index() : right.index();
    const auto &ket_idx = left_is_ann ? right.index() : left.index();
    const auto &bra_qp_idx_opt = left_is_ann ? left_qp_idx : right_qp_idx;
    const auto &ket_qp_idx_opt = left_is_ann ? right_qp_idx : left_qp_idx;
    const SlotVariance bra_variance =
        left_is_ann ? left_variance : right_variance;
    const SlotVariance ket_variance =
        left_is_ann ? right_variance : left_variance;

    if (bra_is_pure && ket_is_pure) {
      return contraction_value(bra_idx, ket_idx, bra_variance, ket_variance,
                               left_is_ann, vacuum);
    } else {
      auto result = std::make_shared<Product>();
      SEQUANT_ASSERT(bra_is_pure || bra_qp_idx_opt);
      SEQUANT_ASSERT(ket_is_pure || ket_qp_idx_opt);
      result->append(
          1, contraction_value(bra_qp_idx_opt.value_or(bra_idx),
                               ket_qp_idx_opt.value_or(ket_idx), bra_variance,
                               ket_variance, left_is_ann, vacuum));
      // a delta that binds an operator's index to its projection stands for
      // the operator where the index is summed, and is summed with the value
      // of the contraction over the projection
      if (!bra_is_pure)
        result->append(1, detail::projection_relation(
                              *ibr, bra_idx, *bra_qp_idx_opt, bra_variance,
                              opposite(bra_variance)));
      if (!ket_is_pure)
        result->append(1, detail::projection_relation(
                              *ibr, *ket_qp_idx_opt, ket_idx,
                              opposite(ket_variance), ket_variance));
      return result;
    }
  }

  /// @param[in,out] expr on input, Wick's theorem result, on output the result
  /// of reducing the kroneckers/overlaps
  void reduce(ExprPtr &expr) const;
};

extern template class WickTheorem<Statistics::BoseEinstein>;
extern template class WickTheorem<Statistics::FermiDirac>;

using BWickTheorem = WickTheorem<Statistics::BoseEinstein>;
using FWickTheorem = WickTheorem<Statistics::FermiDirac>;

/// Applies Wick's theorem to an expression whose normal operators can be of
/// either statistics: the fermionic operators are contracted by
/// WickTheorem<Statistics::FermiDirac>, then the bosonic ones by
/// WickTheorem<Statistics::BoseEinstein>, each relative to the vacuum of the
/// context for its statistics. An operator of one statistics commutes with
/// the operators of the other, so each theorem keeps the operators of the
/// other statistics as they are.
template <>
class WickTheorem<Statistics::Arbitrary> {
 public:
  using Stats = WickTheorem<Statistics::FermiDirac>::Stats;

  /// @param expr_input input expression
  /// @note see WickTheorem<S>::WickTheorem(const
  /// std::shared_ptr<NormalOperatorSequence<S>>&) for which indices are
  /// external
  explicit WickTheorem(ExprPtr expr_input);

  /// Controls whether next call to compute() will full contractions only or all
  /// (including partial) contractions, of the operators of every statistics.
  /// By default compute() generates full contractions only.
  /// @param fc if false, will evaluate all contractions.
  /// @return reference to @c *this , for daisy-chaining
  WickTheorem &full_contractions(bool fc) {
    fermi_options_.full_contractions = fc;
    bose_options_.full_contractions = fc;
    return *this;
  }

  /// Like full_contractions(bool), for the operators of statistics @p s only
  /// @param fc if false, will evaluate all contractions.
  /// @param s the statistics of the operators, Statistics::FermiDirac or
  /// Statistics::BoseEinstein
  /// @return reference to @c *this , for daisy-chaining
  /// @throw Exception if @p s is Statistics::Arbitrary
  WickTheorem &full_contractions(bool fc, Statistics s) {
    options(s, "full_contractions").full_contractions = fc;
    return *this;
  }

  /// Controls the use of topological equivalence, see
  /// WickTheorem<S>::use_topology(). By default the use of topology is enabled.
  /// @param ut if true, will utilize the topology to minimize work.
  /// @return reference to @c *this , for daisy-chaining
  WickTheorem &use_topology(bool ut) {
    use_topology_ = ut;
    return *this;
  }

  /// @name operator connectivity specifiers
  ///
  /// Ensures that the given pairs of normal operators of statistics @p s are
  /// connected, see WickTheorem<S>::set_nop_connections(). Operators of
  /// different statistics do not contract with each other, so they cannot be
  /// required to connect.
  /// @param op_index_pairs the list of pairs of op indices to be connected in
  /// the result; the ordinals count the NormalOperator<s> objects of each term
  /// of the (expanded) input, since canonicalization can reorder operators of
  /// different statistics
  /// @param s the statistics of the operators, Statistics::FermiDirac or
  /// Statistics::BoseEinstein
  /// @throw Exception if @p op_index_pairs contains duplicates or negative
  /// ordinals, or @p s is Statistics::Arbitrary
  ///@{

  /// @tparam IndexPairContainer a sequence of std::pair<Integer,Integer>
  template <typename IndexPairContainer>
  WickTheorem &set_nop_connections(const IndexPairContainer &op_index_pairs,
                                   Statistics s) {
    options(s, "set_nop_connections").connect =
        validated(op_index_pairs, "set_nop_connections");
    return *this;
  }

  /// @tparam Integer an integral type
  template <typename Integer = long>
  WickTheorem &set_nop_connections(
      std::initializer_list<std::pair<Integer, Integer>> op_index_pairs,
      Statistics s) {
    return this->set_nop_connections<decltype(op_index_pairs)>(op_index_pairs,
                                                               s);
  }
  ///@}

  /// @name avoided-connectivity specifiers
  ///
  /// Ensures that no contraction is ever made between the given pairs of
  /// normal operators of statistics @p s, see
  /// WickTheorem<S>::set_nop_avoided_connections().
  /// @param op_index_pairs the list of pairs of op indices that must not be
  /// directly contracted; the ordinals are those of set_nop_connections()
  /// @param s the statistics of the operators, Statistics::FermiDirac or
  /// Statistics::BoseEinstein
  /// @throw Exception if @p op_index_pairs contains duplicates or negative
  /// ordinals, or @p s is Statistics::Arbitrary
  ///@{

  /// @tparam IndexPairContainer a sequence of std::pair<Integer,Integer>
  template <typename IndexPairContainer>
  WickTheorem &set_nop_avoided_connections(
      const IndexPairContainer &op_index_pairs, Statistics s) {
    options(s, "set_nop_avoided_connections").avoid =
        validated(op_index_pairs, "set_nop_avoided_connections");
    return *this;
  }

  /// @tparam Integer an integral type
  template <typename Integer = long>
  WickTheorem &set_nop_avoided_connections(
      std::initializer_list<std::pair<Integer, Integer>> op_index_pairs,
      Statistics s) {
    return this->set_nop_avoided_connections<decltype(op_index_pairs)>(
        op_index_pairs, s);
  }
  ///@}

  /// Computes and returns the result
  /// @param count_only if true, will return the total number of terms, as a
  /// Constant; the default is false.
  /// @param skip_input_canonicalization whether to skip initial
  /// canonicalization of the input expression; the default is false.
  /// @return the result of applying Wick's theorem; either a Constant, a
  /// Product, or a Sum
  /// @warning this is not reentrant, but is optionally threaded internally
  /// @throw Exception if a term of the (expanded) input has operators of both
  /// statistics and @p count_only is true
  /// @throw Exception whenever WickTheorem<S>::compute() does, for the
  /// statistics of the operators of the input
  ExprPtr compute(bool count_only = false,
                  bool skip_input_canonicalization = false);

  /// Statistics accessor
  /// @return statistics of compute calls since creation
  const Stats &stats() const { return stats_; }

 private:
  using nop_pairs_type =
      container::svector<std::pair<std::size_t, std::size_t>>;

  /// how the operators of one statistics are contracted
  struct Options {
    bool full_contractions = true;
    /// the pairs given to set_nop_connections()
    nop_pairs_type connect;
    /// the pairs given to set_nop_avoided_connections()
    nop_pairs_type avoid;
  };

  /// @param caller name of the public setter, used in exception messages
  /// @return the options for the operators of statistics @p s
  /// @throw Exception if @p s is Statistics::Arbitrary
  Options &options(Statistics s, std::string_view caller);

  /// @param caller name of the public setter, used in exception messages
  /// @return @p op_index_pairs
  /// @throw Exception if @p op_index_pairs contains duplicates or negative
  /// ordinals
  template <typename IndexPairContainer>
  static nop_pairs_type validated(const IndexPairContainer &op_index_pairs,
                                  std::string_view caller) {
    nop_pairs_type result;
    for (const auto &[first, second] : op_index_pairs) {
      if (std::cmp_less(first, 0) || std::cmp_less(second, 0))
        throw Exception("WickTheorem::" + std::string(caller) +
                        ": nop index out of range");
      result.emplace_back(first, second);
    }
    if (has_duplicates(result))
      throw Exception("WickTheorem::" + std::string(caller) +
                      "(arg): arg contains duplicates");
    return result;
  }

  /// applies WickTheorem<S>, configured by @p opts, to @p input
  template <Statistics S>
  ExprPtr contract(ExprPtr input, const Options &opts, bool count_only,
                   bool skip_input_canonicalization);

  ExprPtr expr_input_;
  bool use_topology_ = true;
  Options fermi_options_;
  Options bose_options_;
  Stats stats_;
};

}  // namespace sequant

#include <SeQuant/core/wick.impl.hpp>

#endif  // SEQUANT_WICK_HPP
