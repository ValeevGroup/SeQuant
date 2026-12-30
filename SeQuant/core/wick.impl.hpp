//
// Created by Eduard Valeyev on 3/31/18.
//

#ifndef SEQUANT_WICK_IMPL_HPP
#define SEQUANT_WICK_IMPL_HPP

#include <SeQuant/core/bliss.hpp>
#include <SeQuant/core/context.hpp>
#include <SeQuant/core/io/latex/latex.hpp>
#include <SeQuant/core/logger.hpp>
#include <SeQuant/core/reserved.hpp>
#include <SeQuant/core/tensor_canonicalizer.hpp>
#include <SeQuant/core/tensor_network.hpp>
#include <SeQuant/core/tensor_network/vertex.hpp>
#include <SeQuant/core/utility/debug.hpp>
#include <SeQuant/core/utility/indices.hpp>
#include <SeQuant/core/utility/macros.hpp>
#include <SeQuant/core/utility/string.hpp>

#include <algorithm>

#include <range/v3/algorithm/all_of.hpp>
#include <range/v3/algorithm/any_of.hpp>
#include <range/v3/algorithm/contains.hpp>
#include <range/v3/algorithm/find.hpp>
#include <range/v3/algorithm/find_if.hpp>
#include <range/v3/algorithm/for_each.hpp>
#include <range/v3/algorithm/none_of.hpp>
#include <range/v3/algorithm/sort.hpp>
#include <range/v3/view/filter.hpp>
#include <range/v3/view/transform.hpp>

#include <cstdint>
#include <numeric>
#include <utility>
#include <vector>

#ifdef SEQUANT_HAS_EXECUTION_HEADER
#include <execution>
#endif

namespace sequant {

namespace detail {

/// index replacements are many-to-one, i.e. multiple source indices may be
/// mapped to the same destination index. This serves the role of a single
/// destination to avoid representing each destination index by multiple copies
/// of itself. This is needed to be able to "merge" multiple replacements
/// efficiently. e.g. consider adding replacement p1->i1 to the current list
/// {p1->I1, p2->I1} this means that we need to replace I1 by i1 (since i1
/// represents a subset of I1). With 1-to-1 representation changing I1 to i1
/// will require searching through all replacements. This struct makes sure that
/// I1 will need to be replaced in 1 spot. Note that destination index may or
/// may not have protonindices.
class index_repl_dst_t {
 public:
  explicit index_repl_dst_t(Index dst, Index src)
      : dst_(std::move(dst)), src_{std::move(src)} {
    if (Logger::instance().wick_reduce) {
      sequant::wprintf("index_repl_dst_t: ctor, src=", src.to_latex(),
                       " dst=", dst_.to_latex(), "\n");
    }
  }

  const Index &dst() const { return dst_; }
  void update_dst(Index idx) {
    if (Logger::instance().wick_reduce) {
      sequant::wprintf("index_repl_dst_t: changing dst=", dst_.to_latex(),
                       " to dst=", idx.to_latex(), "\n");
    }
    dst_ = std::move(idx);
  }

  const container::svector<Index> &src() const { return src_; }
  index_repl_dst_t &append_src(Index src) {
    SEQUANT_ASSERT(ranges::contains(src_, src) == false);
    if (Logger::instance().wick_reduce) {
      sequant::wprintf("index_repl_dst_t: appended src=", src.to_latex(),
                       " -> dst=", dst_.to_latex(), "\n");
    }
    src_.emplace_back(std::move(src));
    return *this;
  }

 private:
  Index dst_;  // does not have proto indices
  container::svector<Index> src_;
};

/// @brief computes index replacement rules

/// Kronecker deltas are translated into index replacement rules.
/// Overlaps between indices in one orthonormal basis are Kronecker deltas
/// (see is_kronecker_equivalent), hence such overlaps are also used to
/// produce replacement rules.
/// (N.B. dependent bases are not one basis if their protoindices differ).
/// Summations are then reduced by index replacements.
/// Reducing sums over dummy
/// (internal) indices uses 2 rules:
/// - if a Kronecker delta binds 2 internal indices I and J, replace them with a
///   new internal index representing intersection of spaces of I and J,
///   !!remove delta!!
/// - if a Kronecker delta binds an internal index J and an external index I:
///   - if space of J includes space of I, replace J with I, !!remove delta!!
///   - if space of J is a subset of space of I, replace J with a new internal
///     index representing intersection of spaces of I and J, !!keep the delta!!
/// A basis instance (IndexBasis) is reduced like a subspace: an index without
/// one is in its space's own basis, which includes every instance of the
/// space, and a delta or overlap between two different instances yields no
/// rule, nor does an overlap between a named instance and a subspace in
/// which its part is not registered. With a basis instance present the deltas
/// are applied first, then the overlaps, those between two indices without one
/// last, so that the rules do not depend on the order of the factors.
/// @return index replacement map + whether found any kronecker tensors or
/// overlaps equivalent to them; the
/// former may be empty even if the latter is true, if, e.g., contain trivial
/// self-overlaps with identical indices; return null
/// if @c product is zero for any reason, e.g. because
/// it includes an overlap of 2 indices from nonoverlapping spaces
/// @param noncovariant_indices the noncovariant indices, including those made
/// so by a Kronecker delta (or an overlap equivalent to one) with another
/// @param unpaired_indices the internal indices that do not appear exactly
/// twice in nonproto slots, i.e. appear once or more than twice
/// @throw Exception if a Kronecker delta binds indices of intersecting spaces
/// whose bases resolve to different basis instances
template <Statistics S>
std::optional<std::pair<container::map<Index, Index>, bool>>
compute_index_replacement_rules(
    std::shared_ptr<Product> &product,
    const container::set<Index> &external_indices,
    const container::set<Index> &noncovariant_indices,
    const container::set<Index> &unpaired_indices,
    const std::set<Index, Index::LabelCompare> &all_indices,
    const std::shared_ptr<const IndexBasisRegistry> &ibr) {
  bool zero_result_status = false;
  auto zero_result = [&zero_result_status]() -> void {
    zero_result_status = true;
  };
#define SEQUANT_WICK_IMPL_HPP_CIRR_EARLY_RETURN_VOID_IF_ZERO_RESULT(x) \
  { x; }                                                               \
  if (zero_result_status) return;

  expr_range exrng(product);

  bool have_kroneckers = false;

  /// this ensures that all temporary indices have unique *labels* (not just
  /// unique *full labels*)
  auto index_validator = [&all_indices](const Index &idx) {
    return all_indices.find(idx) == all_indices.end();
  };
  IndexFactory idxfac(index_validator);
  container::map<Index /* src */, std::shared_ptr<index_repl_dst_t> /* dst */>
      src2dst;  // src->dst, will be converted to
  container::svector<std::shared_ptr<index_repl_dst_t>>
      dst_list;  // unsorted list of dst indices

  // transfers proto indices from src (if any) to dst
  // which proto-indices should dst inherit from src? a dst index without
  // proto indices will inherit its src counterpart's indices, unless it
  // already has its own protoindices: <a_ij|p> = <a_ij|a_ij> (hence replace p
  // with a_ij), but <a_ij|p_kl> = <a_ij|a_kl> != <a_ij|a_ij> (hence replace
  // p_kl with a_kl)
  auto proto = [](const Index &dst, const Index &src) {
    if (src.has_proto_indices()) {
      if (dst.has_proto_indices()) {
        SEQUANT_ASSERT(dst.proto_indices() == src.proto_indices());
        return dst;
      } else
        return Index(dst, src.proto_indices());
    } else {
      return dst;
    }
  };

  // the basis of the index that a delta/overlap between indices in bases b1
  // and b2 reduces to: the intersection of their spaces (null if disjoint) in
  // their basis instance, as registered (so a named one carries its name). A
  // null instance is the space's own basis and
  // includes every instance of the space; two different instances are not
  // related by an identity, so the caller never asks for their intersection
  auto intersection = [&ibr](const IndexBasis &b1,
                             const IndexBasis &b2) -> IndexBasis {
    SEQUANT_ASSERT(!different_instances(b1, b2));
    return ibr->resolve(IndexBasis(
        b1.space() == b2.space() ? b1.space()
                                 : ibr->intersection(b1.space(), b2.space()),
        b1.has_basis_instance() ? b1.basis_instance() : b2.basis_instance()));
  };

  // the basis of idx as far as the rules collected so far go: its own space,
  // in the instance of its current destination (a rule can only sharpen a
  // source's instance, never drop it)
  auto resolved_basis = [&src2dst](const Index &idx) -> IndexBasis {
    auto it = src2dst.find(idx);
    return IndexBasis(idx.space(),
                      it == src2dst.end()
                          ? idx.basis().basis_instance()
                          : it->second->dst().basis().basis_instance());
  };

  // the space of idx as far as the rules collected so far go: that of its
  // current destination, which a rule only ever narrows
  auto resolved_space = [&src2dst](const Index &idx) -> const IndexSpace & {
    auto it = src2dst.find(idx);
    return it == src2dst.end() ? idx.space() : it->second->dst().space();
  };

  // the metric of the basis of idx: that of its current destination, whose
  // basis (unlike resolved_basis(), which keeps the instance only) carries
  // the name and the metadata
  auto resolved_metric = [&src2dst](const Index &idx) {
    auto it = src2dst.find(idx);
    return (it == src2dst.end() ? idx : it->second->dst()).basis().metric();
  };

  // adds src->dst, optionally assigning proto indices from protosrc
  auto add_src_to_existing_dst = [&src2dst](const Index &src, auto srd2dst_it) {
    SEQUANT_ASSERT(srd2dst_it != ranges::end(src2dst));
    srd2dst_it->second->append_src(src);
    src2dst.emplace(src, srd2dst_it->second);
  };

  // change dst index
  auto replace_dst_index = [&src2dst](const Index &new_dst, auto srd2dst_it) {
    SEQUANT_ASSERT(srd2dst_it != ranges::end(src2dst));
    srd2dst_it->second->update_dst(new_dst);
  };

  // merges dst2 into dst1
  auto merge_dst2_into_dst1 = [&src2dst, &dst_list](auto srd2dst_it1,
                                                    auto srd2dst_it2) {
    SEQUANT_ASSERT(
        srd2dst_it1->second !=
        srd2dst_it2->second);  // caller should ensure no self-merges,
                               // indicates faulty logic upstream
    SEQUANT_ASSERT(srd2dst_it1 != ranges::end(src2dst));
    SEQUANT_ASSERT(srd2dst_it2 != ranges::end(src2dst));
    const auto dst1 = srd2dst_it1->second;
    const auto dst2 = srd2dst_it2->second;

    // repoint all source indices of dst2 to dst1
    for (const auto &src2 : srd2dst_it2->second->src()) {
      auto it = src2dst.find(src2);
      SEQUANT_ASSERT(it != src2dst.end());
      it->second = dst1;
      dst1->append_src(src2);
    }

    // there should be no refs to dst2 in src2dst
    SEQUANT_ASSERT(ranges::contains(src2dst, dst2, [](const auto &it) {
                     return it.second;
                   }) == false);

    // erase dst2 from dst_list
    auto it2 = ranges::find(dst_list, dst2);
    SEQUANT_ASSERT(it2 != ranges::end(dst_list));
    dst_list.erase(it2);
    // there should be no "viewers" of dst2
    SEQUANT_ASSERT(dst2.use_count() == 1);
  };

  // adds src->dst, optionally assigning proto indices from protosrc
  auto add_rule = [&src2dst, &dst_list, &proto](
                      const Index &src, const Index &dst,
                      std::optional<const Index> protosrc = std::nullopt) {
    auto real_dst = protosrc ? proto(dst, protosrc.value()) : proto(dst, src);
    auto it = ranges::find_if(
        dst_list, [&real_dst](const auto &d) { return d->dst() == real_dst; });
    if (it != ranges::end(dst_list)) {
      (*it)->append_src(src);
      src2dst.emplace(src, *it);
    } else {
      [[maybe_unused]] auto insertion_result = src2dst.emplace(
          src, std::make_shared<index_repl_dst_t>(real_dst, src));
      SEQUANT_ASSERT(insertion_result.second);
      dst_list.emplace_back(insertion_result.first->second);
    }
  };

  // changes src->current_dst to src->intersection(dst,current_dst)
  auto update_rule = [&src2dst, &proto, &intersection, &idxfac, &zero_result](
                         auto src_it, const Index &src, const Index &dst,
                         std::optional<const Index> protosrc = std::nullopt) {
    SEQUANT_ASSERT(src_it != src2dst.end());
    auto &old_dst = src_it->second->dst();

    // do we need to change basis of dst?
    const bool change_dst_basis = (dst.basis() != old_dst.basis());
    const IndexBasis new_dst_basis =
        change_dst_basis ? intersection(old_dst.basis(), dst.basis())
                         : dst.basis();
    if (!new_dst_basis.space()) return zero_result();

    // do we need to change protoindices?
    bool change_dst_protoindices = false;
    // already have protoindices?
    if (old_dst.has_proto_indices()) {
      // same index should never be mapped to indices with
      // different protoindices, this is what the logic dealing with
      // noncovariant indices is meant to avoid
      if (protosrc.value_or(src).has_proto_indices()) {
        SEQUANT_ASSERT(protosrc.value_or(src).proto_indices() ==
                       old_dst.proto_indices());
      }
    } else {
      change_dst_protoindices = protosrc.value_or(src).has_proto_indices();
    }

    if (change_dst_basis || change_dst_protoindices) {
      auto plain_dst = idxfac.make(new_dst_basis);
      const auto real_dst = change_dst_protoindices
                                ? proto(plain_dst, protosrc.value_or(src))
                                : proto(plain_dst, old_dst);
      src_it->second->update_dst(real_dst);
    }
  };

  // adds src->dst or changes src->current_dst to
  // src->intersection(dst,current_dst)
  auto add_or_update_rule = [&add_rule, &update_rule, &src2dst,
                             &zero_result_status](const Index &src,
                                                  const Index &dst) {
    auto src_it = src2dst.find(src);
    if (src_it == src2dst.end()) {
      add_rule(src, dst);
    } else {
      SEQUANT_WICK_IMPL_HPP_CIRR_EARLY_RETURN_VOID_IF_ZERO_RESULT(
          update_rule(src_it, src, dst));
    }
  };

  // adds src1->dst and src2->dst; if src1->dst1 and/or src2->dst2 already
  // exist the existing rules are updated to map to the intersection of dst1,
  // dst2 and dst
  auto add_or_update_rules = [&add_rule, &update_rule, &add_src_to_existing_dst,
                              &replace_dst_index, &merge_dst2_into_dst1,
                              &src2dst, &idxfac, &proto, &zero_result,
                              &zero_result_status, &intersection](
                                 const Index &src1, const Index &src2,
                                 const Index &dst) {
    // are there replacement rules already for src{1,2}?
    auto src1_it = src2dst.find(src1);
    auto src2_it = src2dst.find(src2);
    const auto has_src1_rule = src1_it != src2dst.end();
    const auto has_src2_rule = src2_it != src2dst.end();

    // which proto-indices should dst1 and dst2 inherit? a destination index
    // without proto indices will inherit its source counterpart's indices,
    // unless it already has its own protoindices: <a_ij|p> = <a_ij|a_ij> (hence
    // replace p with a_ij), but <a_ij|p_kl> = <a_ij|a_kl> != <a_ij|a_ij> (hence
    // replace p_kl with a_kl)
    const auto &dst1_proto =
        !src1.has_proto_indices() && src2.has_proto_indices() ? src2 : src1;
    const auto &dst2_proto =
        !src2.has_proto_indices() && src1.has_proto_indices() ? src1 : src2;

    if (!has_src1_rule && !has_src2_rule) {  // if brand new, add the rules
      add_rule(src1, dst, dst1_proto);
      add_rule(src2, dst, dst2_proto);
    } else if (has_src1_rule && !has_src2_rule) {
      // update the existing rule for src1
      SEQUANT_WICK_IMPL_HPP_CIRR_EARLY_RETURN_VOID_IF_ZERO_RESULT(
          update_rule(src1_it, src1, dst, dst1_proto));
      // create new rule: src2->dst1
      add_src_to_existing_dst(src2, src2dst.find(src1));
    } else if (!has_src1_rule && has_src2_rule) {
      // update the existing rule for src2
      SEQUANT_WICK_IMPL_HPP_CIRR_EARLY_RETURN_VOID_IF_ZERO_RESULT(
          update_rule(src2_it, src2, dst, dst2_proto));
      // create new rule: src1->dst2
      add_src_to_existing_dst(src1, src2dst.find(src2));
    } else {
      // merge the existing rules
      // - compute new target index space
      // - compute new target index
      // - repoint old rules to the new target
      const auto &old_dst1 = src1_it->second->dst();
      const auto &old_dst2 = src2_it->second->dst();
      const auto new_dst_basis =
          (dst.basis() != old_dst1.basis() || dst.basis() != old_dst2.basis())
              ? intersection(intersection(old_dst1.basis(), old_dst2.basis()),
                             dst.basis())
              : dst.basis();
      if (!new_dst_basis.space()) return zero_result();
      Index new_dst;
      if (new_dst_basis == old_dst1.basis()) {
        new_dst = old_dst1;
        if (new_dst_basis == old_dst2.basis() && old_dst2 < new_dst) {
          new_dst = old_dst2;
        }
        if (new_dst_basis == dst.basis() && dst < new_dst) {
          new_dst = dst;
        }
      } else if (new_dst_basis == old_dst2.basis()) {
        new_dst = old_dst2;
        if (new_dst_basis == dst.basis() && dst < new_dst) {
          new_dst = dst;
        }
      } else if (new_dst_basis == dst.basis()) {
        new_dst = dst;
      } else
        new_dst = idxfac.make(new_dst_basis);

      // update dst1 and dst2 with new_dst, then merge them
      auto new_real_dst = proto(new_dst, dst1_proto);
      SEQUANT_ASSERT(
          new_real_dst ==
          proto(new_dst, dst2_proto));  // don't know how to handle this yet
      auto src2dst_it1 = src2dst.find(src1);
      replace_dst_index(new_real_dst, src2dst_it1);
      // if src1 and src2 were pointing to same destination, we are done, else
      // merge their destinations
      auto src2dst_it2 = src2dst.find(src2);
      if (src2dst_it1->second != src2dst_it2->second) {
        replace_dst_index(new_real_dst, src2dst_it2);
        merge_dst2_into_dst1(src2dst_it1, src2dst_it2);
      }
    }
  };

  using sequant::reserved::kronecker_label;
  using sequant::reserved::overlap_label;

  /// this makes the list of replacements ... we do not mutate the expressions
  /// to keep the information about which indices are related
  enum class Outcome : std::uint8_t { Done, Deferred, Zero };
#define SEQUANT_WICK_IMPL_HPP_CIRR_EARLY_RETURN_OUTCOME_IF_ZERO_RESULT(x) \
  { x; }                                                                  \
  if (zero_result_status) return Outcome::Zero;
  // adds the rule(s) a delta or overlap implies. With @p defer_generic_overlaps
  // an overlap between two indices that resolve to no basis instance is not
  // applied (Outcome::Deferred): it is an identity only if both ends are in
  // the same basis, which is known only once every delta and every overlap
  // with a specific index has been applied
  auto process = [&](const Tensor &tensor,
                     bool defer_generic_overlaps) -> Outcome {
    const auto is_overlap = tensor.label() == overlap_label();
    const auto is_kronecker = tensor.label() == kronecker_label();
    SEQUANT_ASSERT(is_overlap || is_kronecker);
    SEQUANT_ASSERT(tensor.bra().size() == 1);
    SEQUANT_ASSERT(tensor.ket().size() == 1);
    const auto &bra = tensor.bra().at(0);
    const auto &ket = tensor.ket().at(0);

    const SlotVariance bra_variance = tensor.slot_variances().bra[0];
    const SlotVariance ket_variance = tensor.slot_variances().ket[0];
    // one covariant and one contravariant slot
    const bool mixed_variance = bra_variance != SlotVariance::Unspecified &&
                                ket_variance == opposite(bra_variance);

    // skip if
    // - self-kronecker (fold_deltas decides whether it is 1 or a standing sum)
    bool do_skip = bra == ket;
    // - nontrivial overlap between 2 noncovariant modes
    if (is_overlap) {
      // N.B. noncovariant bra or ket is OK because we can always rotate it
      // to match the basis of the other. An overlap equivalent to a
      // Kronecker delta (its indices in one basis) is one, whatever makes
      // its indices noncovariant, so only unpaired indices keep it
      const bool kronecker_equivalent =
          is_kronecker_equivalent(bra, ket, bra_variance, ket_variance);
      auto keeps_overlap = [&](const Index &idx) {
        return kronecker_equivalent ? unpaired_indices.contains(idx)
                                    : noncovariant_indices.contains(idx);
      };
      do_skip = do_skip || (keeps_overlap(bra) && keeps_overlap(ket));
    }
    // - overlap between 2 different basis instances: not an identity, the
    //   overlap stands. A Kronecker delta between them is an error: basis
    //   functions of different bases cannot be compared for equality. Either
    //   is zero if their spaces are disjoint, whatever the bases
    const auto bra_basis = resolved_basis(bra);
    const auto ket_basis = resolved_basis(ket);
    if (different_instances(bra_basis, ket_basis)) {
      if (!do_skip &&
          !ibr->intersection(resolved_space(bra), resolved_space(ket)))
        return Outcome::Zero;
      if (is_kronecker)
        throw Exception("WickTheorem::reduce: Kronecker delta between " +
                        toUtf8(bra.full_label()) + " and " +
                        toUtf8(ket.full_label()) +
                        ", whose bases resolve to different basis instances (" +
                        std::to_string(*bra_basis.basis_instance()) + " and " +
                        std::to_string(*ket_basis.basis_instance()) + ")");
      do_skip = true;
    }
    // - overlap inside a non-orthonormal basis: the metric, not an identity,
    //   so it stands (zero if the spaces are disjoint); a Kronecker delta in
    //   it, or an overlap whose slots differ in variance, is still an
    //   identity between basis functions
    if (is_overlap && !do_skip && !mixed_variance &&
        (resolved_metric(bra) != IndexBasisMetric::Unit ||
         resolved_metric(ket) != IndexBasisMetric::Unit)) {
      if (!ibr->intersection(resolved_space(bra), resolved_space(ket)))
        return Outcome::Zero;
      do_skip = true;
    }
    // - overlap between a named basis and a subspace in which its part is not
    //   registered: the basis has no part there to identify the other index
    //   with, so the overlap stands
    if (is_overlap && !do_skip &&
        (bra_basis.has_basis_instance() || ket_basis.has_basis_instance())) {
      const auto &common =
          ibr->intersection(resolved_space(bra), resolved_space(ket));
      if (!common) return Outcome::Zero;
      do_skip = ibr->is_unregistered_part(IndexBasis(
          common, bra_basis.has_basis_instance() ? bra_basis.basis_instance()
                                                 : ket_basis.basis_instance()));
    }
    if (do_skip) return Outcome::Done;
    if (defer_generic_overlaps && is_overlap &&
        !bra_basis.has_basis_instance() && !ket_basis.has_basis_instance())
      return Outcome::Deferred;

    const auto bra_is_ext =
        ranges::find(external_indices, bra) != ranges::end(external_indices);
    const auto ket_is_ext =
        ranges::find(external_indices, ket) != ranges::end(external_indices);

    const auto intersection_basis = intersection(bra_basis, ket_basis);

    // if overlap's indices are from non-overlapping spaces, return zero
    if (!intersection_basis.space()) return Outcome::Zero;

    if (!bra_is_ext && !ket_is_ext) {
      // int + int
      const auto new_dummy = idxfac.make(intersection_basis);
      SEQUANT_WICK_IMPL_HPP_CIRR_EARLY_RETURN_OUTCOME_IF_ZERO_RESULT(
          add_or_update_rules(bra, ket, new_dummy));
    } else if (bra_is_ext && !ket_is_ext) {  // ext + int
      if (includes(ket_basis, bra_basis)) {
        SEQUANT_WICK_IMPL_HPP_CIRR_EARLY_RETURN_OUTCOME_IF_ZERO_RESULT(
            add_or_update_rule(ket, bra));
      } else {
        SEQUANT_WICK_IMPL_HPP_CIRR_EARLY_RETURN_OUTCOME_IF_ZERO_RESULT(
            add_or_update_rule(ket, idxfac.make(intersection_basis)));
      }
    } else if (!bra_is_ext && ket_is_ext) {  // int + ext
      if (includes(bra_basis, ket_basis)) {
        SEQUANT_WICK_IMPL_HPP_CIRR_EARLY_RETURN_OUTCOME_IF_ZERO_RESULT(
            add_or_update_rule(bra, ket));
      } else {
        SEQUANT_WICK_IMPL_HPP_CIRR_EARLY_RETURN_OUTCOME_IF_ZERO_RESULT(
            add_or_update_rule(bra, idxfac.make(intersection_basis)));
      }
    }
    // ext + ext => leave overlap as is
    return Outcome::Done;
  };
#undef SEQUANT_WICK_IMPL_HPP_CIRR_EARLY_RETURN_OUTCOME_IF_ZERO_RESULT

  // the deltas and overlaps, in product order; with a basis instance among
  // their indices the deltas (hard identities) go first, then the overlaps,
  // of which those between two generic indices are applied last, so that the
  // rules do not depend on the order of the factors
  container::svector<const Tensor *> worklist;
  bool has_instances = false;
  for (auto it = ranges::begin(exrng); it != ranges::end(exrng); ++it) {
    const auto &factor = *it;
    if (!factor.template is<Tensor>()) continue;
    const auto &tensor = factor.template as<Tensor>();
    if (tensor.label() != overlap_label() &&
        tensor.label() != kronecker_label())
      continue;
    worklist.push_back(&tensor);
    has_instances = has_instances ||
                    tensor.bra().at(0).basis().has_basis_instance() ||
                    tensor.ket().at(0).basis().has_basis_instance();
  }
  have_kroneckers = !worklist.empty();
  if (has_instances)
    std::stable_partition(
        worklist.begin(), worklist.end(),
        [](const Tensor *t) { return t->label() == kronecker_label(); });

  container::svector<const Tensor *> deferred;
  for (const Tensor *tensor : worklist) {
    switch (process(*tensor, has_instances)) {
      case Outcome::Zero:
        return std::nullopt;
      case Outcome::Deferred:
        deferred.push_back(tensor);
        break;
      case Outcome::Done:
        break;
    }
  }
  for (const Tensor *tensor : deferred)
    if (process(*tensor, false) == Outcome::Zero) return std::nullopt;

  // make 1-to-1 version of src->dst
  container::map<Index /* src */, Index /* dst */> result;
  for (auto &&[src, d] : src2dst) {
    result.emplace(src, d->dst());
  }
  return std::make_pair(result, have_kroneckers);

#undef SEQUANT_WICK_IMPL_HPP_CIRR_EARLY_RETURN_VOID_IF_ZERO_RESULT
}

/// A slot without a variance whose index is summed with a slot of a Kronecker
/// delta or an overlap that has one is given the opposite variance, the only
/// one for which the sum does not depend on the basis. This is how a slot
/// whose index has no basis yet (e.g. a slot of the integrals of an operator
/// that is written over a whole space) gets its variance when a contraction
/// ties it to a basis. A Kronecker delta without variances that is summed so
/// is an identity all the same: it gets the opposite variance in that slot
/// and the other one in its other slot, and hence passes the variance on to
/// the slot that its other index is summed with. The slots of the
/// (anti)symmetrizers, which are not summed with the indices in them, are
/// left alone, as are those of overlaps and of Kronecker deltas with a
/// variance.
/// @return true if made any changes
inline bool complete_slot_variances(std::shared_ptr<Product> &product) {
  using sequant::reserved::antisymm_label;
  using sequant::reserved::kronecker_label;
  using sequant::reserved::overlap_label;
  using sequant::reserved::symm_label;

  struct Use {
    Tensor *tensor;  // null if the slot cannot be given a variance
    SlotType type;
    std::size_t ordinal;
    SlotVariance variance;
    bool of_metric;
  };
  auto is_metric = [](const AbstractTensor &t) {
    return t._label() == kronecker_label() || t._label() == overlap_label();
  };
  auto is_unmarked_delta = [](const AbstractTensor &t) {
    return t._label() == kronecker_label() && t._bra_rank() == 1 &&
           t._ket_rank() == 1 && !t._slot_variances().specified();
  };
  expr_range exrng(product);

  bool mutated = false;
  // a variance travels one delta per pass
  for (bool pass_mutated = true; pass_mutated;) {
    pass_mutated = false;
    // nothing to do unless a delta or an overlap has a variance
    bool have_marked_metric = false;
    for (auto it = ranges::begin(exrng);
         it != ranges::end(exrng) && !have_marked_metric; ++it) {
      if (!(*it)->is<AbstractTensor>()) continue;
      const auto &t = (*it)->as<AbstractTensor>();
      have_marked_metric = is_metric(t) && t._slot_variances().specified();
    }
    if (!have_marked_metric) return mutated;

    container::map<Index, container::svector<Use, 2>> uses;
    for (auto it = ranges::begin(exrng); it != ranges::end(exrng); ++it) {
      if (!(*it)->is<AbstractTensor>()) continue;
      auto &t = (*it)->as<AbstractTensor>();
      const bool of_metric = is_metric(t);
      const bool can_take_variance =
          (*it)->is<Tensor>() && (of_metric ? is_unmarked_delta(t)
                                            : t._label() != antisymm_label() &&
                                                  t._label() != symm_label());
      Tensor *tensor = can_take_variance ? &(*it)->as<Tensor>() : nullptr;
      for (const IndexSlot slot : t._slots()) {
        if (!slot.index().nonnull()) continue;
        uses[slot.index()].push_back(
            {tensor, slot.type(), slot.ordinal(), slot.variance(), of_metric});
      }
    }

    for (auto &[idx, slots] : uses) {
      if (slots.size() != 2) continue;
      for (std::size_t i = 0; i != 2; ++i) {
        const Use &from = slots[i];
        const Use &to = slots[1 - i];
        if (!from.of_metric || from.variance == SlotVariance::Unspecified ||
            to.variance != SlotVariance::Unspecified || !to.tensor)
          continue;
        // a delta may have been given its variances through its other index
        // earlier in this pass
        if (to.of_metric && to.tensor->slot_variances().specified()) continue;
        to.tensor->set_slot_variance(to.type, to.ordinal,
                                     opposite(from.variance));
        if (to.of_metric)
          to.tensor->set_slot_variance(
              to.type == SlotType::Bra ? SlotType::Ket : SlotType::Bra, 0,
              from.variance);
        pass_mutated = true;
      }
    }
    mutated |= pass_mutated;
  }
  return mutated;
}

/// applies the replacement rules to every tensor of @p product and updates
/// @p all_indices accordingly. The rules rename protoindices too, which can
/// make an index that no rule replaces coincide with another index of the
/// product, e.g. `i_2 -> i_1` turns `a_1<i_2>` into `a_1<i_1>`: indices that
/// have one label and differ by their protoindices are distinct only while
/// the protoindices are. The rules do not identify such indices, so one that
/// would coincide with another is given a fresh label.
inline void apply_index_replacement_rules(
    std::shared_ptr<Product> &product,
    const container::map<Index, Index> &const_replrules,
    std::set<Index, Index::LabelCompare> &all_indices) {
  expr_range exrng(product);

  // a rule applies to an index only once, but to the protoindices of its
  // image too
  auto rules = replace_proto_indices_of_images(const_replrules);

  // update all_indices
  std::set<Index, Index::LabelCompare> all_indices_new;
  ranges::for_each(
      all_indices, [&const_replrules, &all_indices_new](const Index &idx) {
        auto dst_it = const_replrules.find(idx);
        [[maybe_unused]] auto insertion_result = all_indices_new.emplace(
            dst_it != const_replrules.end() ? dst_it->second : idx);
      });

  // the indices that the rules reach only through their protoindices, by
  // what they become
  container::map<Index, container::svector<Index, 1>> renamed_by_proto;
  // what the other indices become: the images of those that a rule replaces,
  // and those that stay as they are
  container::set<Index> taken;
  {
    container::set<Index> indices;
    for (auto it = ranges::begin(exrng); it != ranges::end(exrng); ++it) {
      if (!(*it)->is<AbstractTensor>()) continue;
      for (const IndexSlot slot : (*it)->as<AbstractTensor>()._slots())
        if (slot.index().nonnull()) indices.emplace(slot.index());
    }
    for (const Index &idx : indices) {
      if (const auto it = rules.find(idx); it != rules.end()) {
        taken.emplace(it->second);
        continue;
      }
      Index renamed = idx;
      if (renamed.transform_proto_indices(rules))
        renamed_by_proto[std::move(renamed)].emplace_back(idx);
      else
        taken.emplace(idx);
    }
  }
  // all_indices holds one index per label, so its update can miss an image
  for (const auto &[src, dst] : rules) all_indices_new.emplace(dst);
  IndexFactory idxfac([&all_indices_new](const Index &idx) {
    return !all_indices_new.contains(idx);
  });
  for (const auto &[renamed, sources] : renamed_by_proto) {
    // one of them can be the renamed index, unless another index is it
    // already, or a rule would replace it in turn
    const bool free = !taken.contains(renamed) && !rules.contains(renamed);
    for (std::size_t i = free ? 1 : 0; i < sources.size(); ++i) {
      const Index fresh = idxfac.make(renamed);
      all_indices_new.emplace(fresh);
      rules.emplace(sources[i], fresh);
    }
  }

  for (auto it = ranges::begin(exrng); it != ranges::end(exrng); ++it) {
    const auto &factor = *it;
    if (factor->is<AbstractTensor>())
      factor->as<AbstractTensor>()._transform_indices(rules);
  }

  std::swap(all_indices_new, all_indices);
}

/// folds the Kronecker deltas (and Kronecker-equivalent overlaps) of
/// @p product, which are real and idempotent:
/// - a self-delta (between an index and itself) is 1 if its index is bound
///   elsewhere: it is external, or appears in another slot of the product.
///   Otherwise it is the only occurrence of a dummy index, hence the sum over
///   it (the extent of its space), and one self-delta per such index is kept;
/// - a delta between two external indices that the deltas kept so far already
///   identify is redundant (δ_ij δ_ji = δ_ij, δ_ij δ_jk δ_ki = δ_ij δ_jk) and
///   becomes 1. A delta with a dummy index is left to the replacement rules,
///   since dropping it would change the slots the dummy is summed over.
/// A Kronecker-equivalent overlap that is kept becomes a Kronecker delta: the
/// bases of its indices are final, since neither a lone dummy nor an external
/// index is replaced by a rule.
/// @return true if made any changes
inline bool fold_deltas(std::shared_ptr<Product> &product,
                        const container::set<Index> &external_indices) {
  using sequant::reserved::kronecker_label;
  using sequant::reserved::overlap_label;

  // the delta factor, null for any other factor
  auto delta = [](const ExprPtr &factor) -> AbstractTensor * {
    if (!factor->is<AbstractTensor>()) return nullptr;
    auto &t = factor->as<AbstractTensor>();
    if (t._label() != kronecker_label() && t._label() != overlap_label())
      return nullptr;
    SEQUANT_ASSERT(t._bra_rank() == 1 && t._ket_rank() == 1);
    const SlotVariances variances = t._slot_variances();
    const bool is_kronecker =
        t._label() == kronecker_label() ||
        is_kronecker_equivalent(t._bra()[0], t._ket()[0], variances.bra[0],
                                variances.ket[0]);
    return is_kronecker ? &t : nullptr;
  };
  // the index of a self-delta factor, null for any other factor
  auto self_delta_index = [&delta](const ExprPtr &factor) -> const Index * {
    const auto *t = delta(factor);
    if (!t) return nullptr;
    // the views are temporaries, the indices they refer to are the tensor's
    auto bra = t->_bra();
    auto ket = t->_ket();
    return bra[0] == ket[0] ? &bra[0] : nullptr;
  };

  expr_range exrng(product);
  bool have_deltas = false;
  container::map<Index, std::int64_t> self_delta_counts;
  for (auto it = ranges::begin(exrng); it != ranges::end(exrng); ++it) {
    if (!delta(*it)) continue;
    have_deltas = true;
    if (const Index *idx = self_delta_index(*it)) ++self_delta_counts[*idx];
  }
  if (!have_deltas) return false;

  const auto index_counts = get_used_indices_with_counts(product);
  bool mutated = false;
  container::set<Index> kept;
  // the union-find forest of the external indices that the kept deltas
  // identify
  container::map<Index, Index> parent;
  auto root = [&parent](Index idx) {
    for (auto it = parent.find(idx); it != parent.end(); it = parent.find(idx))
      idx = it->second;
    return idx;
  };
  for (auto it = ranges::begin(exrng); it != ranges::end(exrng); ++it) {
    bool redundant;
    if (const Index *idx = self_delta_index(*it)) {
      // a self-delta contributes 2 to the index count
      const bool bound_elsewhere =
          external_indices.contains(*idx) ||
          index_counts.at(*idx).total() > 2 * self_delta_counts.at(*idx);
      redundant = bound_elsewhere || !kept.insert(*idx).second;
    } else if (const auto *t = delta(*it);
               t && external_indices.contains(t->_bra()[0]) &&
               external_indices.contains(t->_ket()[0])) {
      const Index bra_root = root(t->_bra()[0]);
      const Index ket_root = root(t->_ket()[0]);
      redundant = bra_root == ket_root;
      if (!redundant) parent.emplace(bra_root, ket_root);
    } else  // not a delta, or one with a dummy index
      continue;

    auto &t = (*it)->as<AbstractTensor>();
    if (redundant) {
      *it = ex<Constant>(1);
      mutated = true;
    } else if (t._label() != kronecker_label()) {
      auto bra = t._bra();
      auto ket = t._ket();
      const SlotVariances variances = t._slot_variances();
      *it = make_kronecker(bra[0], ket[0], variances.bra[0], variances.ket[0]);
      mutated = true;
    }
  }
  return mutated;
}

/// resolves Kronecker deltas (and overlaps between indices in one
/// orthonormal basis, see is_kronecker_equivalent) in summations; an overlap
/// inside a non-orthonormal basis is its metric and stands
/// @return false if @c expr is zero
template <Statistics S>
bool reduce_wick_impl(std::shared_ptr<Product> &expr,
                      const container::set<Index> &external_indices,
                      const container::set<Index> &noncovariant_indices,
                      const Context &ctx) {
  // if have noncovariant indices, will need to update them at the beginning of
  // every pass
  const auto have_noncovariant_indices = !noncovariant_indices.empty();
  using sequant::reserved::kronecker_label;
  using sequant::reserved::overlap_label;

  if (Logger::instance().wick_reduce) {
    sequant::wprintf(
        "reduce_wick_impl(expr, external_indices):\n input expr = ",
        expr->to_latex(), "\n  external_indices = ");
    ranges::for_each(external_indices, [](auto &index) {
      sequant::wprintf(index.full_label(), " ");
    });
    sequant::wprintf("\n");
  }

  std::int64_t pass = -1;
  bool pass_mutated = false;
  do {
    pass_mutated = false;
    ++pass;

    // before a delta that states the variance of a slot is applied
    complete_slot_variances(expr);

    // extract current indices
    auto idx_counter = get_used_indices_with_counts(expr);

    auto all_indices =
        idx_counter |
        ranges::views::transform([](const auto &v) { return v.first; }) |
        ranges::to<std::set<Index, Index::LabelCompare>>;

    // update list of noncovariant indices every iteration
    container::set<Index> all_noncovariant_indices;
    container::set<Index> unpaired_indices;
    if (have_noncovariant_indices) {
      // see WickTheorem::noncovariant_indices: an unpaired index is
      // noncovariant, as is one that has or is a protoindex
      unpaired_indices =
          idx_counter |
          ranges::views::filter([&external_indices](const auto &v) {
            return v.second.nonproto() != 2 &&
                   !external_indices.contains(v.first);
          }) |
          ranges::views::transform([](const auto &v) { return v.first; }) |
          ranges::to<container::set<Index>>;
      all_noncovariant_indices =
          idx_counter |
          ranges::views::filter([&external_indices](const auto &v) {
            return (v.first.has_proto_indices() || v.second.proto != 0) &&
                   !external_indices.contains(v.first);
          }) |
          ranges::views::transform([](const auto &v) { return v.first; }) |
          ranges::to<container::set<Index>>;
      all_noncovariant_indices.insert(unpaired_indices.begin(),
                                      unpaired_indices.end());
      // augment list of noncovariant indices:
      // - any index with protoindices is noncovariant
      // - if kronecker delta has a noncovariant index, the other index is also
      // noncovariant
      expr->visit([&all_noncovariant_indices](const ExprPtr &ex) {
        if (ex.is<AbstractTensor>()) {
          auto &t = ex.template as<AbstractTensor>();
          for (const Index &idx : slots(t)) {
            if (idx.has_proto_indices()) all_noncovariant_indices.emplace(idx);
          }
          const auto tlabel = t._label();
          const SlotVariances variances = t._slot_variances();
          const auto is_kronecker =
              tlabel == kronecker_label() ||
              (tlabel == overlap_label() &&
               is_kronecker_equivalent(t._bra()[0], t._ket()[0],
                                       variances.bra[0], variances.ket[0]));
          if (is_kronecker) {
            SEQUANT_ASSERT(t._bra_rank() == 1);
            Index b = t._bra()[0];
            SEQUANT_ASSERT(t._ket_rank() == 1);
            Index k = t._ket()[0];
            if (all_noncovariant_indices.contains(b)) {
              auto it = all_noncovariant_indices.find(k);
              if (it == all_noncovariant_indices.end()) {
                all_noncovariant_indices.emplace_hint(it, std::move(k));
              }
            } else if (all_noncovariant_indices.contains(k)) {
              auto it = all_noncovariant_indices.find(b);
              if (it == all_noncovariant_indices.end()) {
                all_noncovariant_indices.emplace_hint(it, std::move(b));
              }
            }
          }
        }
      });
      if (Logger::instance().wick_reduce) {
        sequant::wprintf("all_noncovariant_indices = ");
        for (auto &idx : all_noncovariant_indices) {
          sequant::wprintf(" ", idx.to_latex());
        }
        sequant::wprintf("\n");
      }
    }

    auto nonnull_result_opt = compute_index_replacement_rules<S>(
        expr, external_indices, all_noncovariant_indices, unpaired_indices,
        all_indices, ctx.index_basis_registry());
    if (!nonnull_result_opt) return false;
    const auto &[replacement_rules, found_kroneckers] = *nonnull_result_opt;

    if (Logger::instance().wick_reduce) {
      sequant::wprintf("reduce_wick_impl(expr, external_indices) pass=", pass,
                       ":\n  expr = ", expr->to_latex(),
                       "\n  external_indices = ");
      ranges::for_each(external_indices, [](auto &index) {
        sequant::wprintf(index.full_label(), " ");
      });
      sequant::wprintf("\n  replrules = ");
      ranges::for_each(replacement_rules, [](auto &index) {
        sequant::wprintf(io::latex::to_string(index.first), "\\to",
                         io::latex::to_string(index.second), "\\,");
      });
    }

    // N.B. even if replacement list is empty, but have trivial kroneckers
    // invoke apply_index_replacement_rules. A pass makes progress only if it
    // eliminates a delta: a rule can rename a dummy to a fresh one of the same
    // basis, which another pass would do again
    if (found_kroneckers) {
      [[maybe_unused]] std::set<Index, Index::LabelCompare> all_indices_before;
      if constexpr (assert_enabled()) all_indices_before = all_indices;
      apply_index_replacement_rules(expr, replacement_rules, all_indices);
      pass_mutated = fold_deltas(expr, external_indices);
      // a rule whose destination is an index of the product identifies two
      // of its indices, and the delta it comes from folds once applied: so a
      // pass that folds nothing only renamed dummies to fresh ones
      if constexpr (assert_enabled()) {
        if (!pass_mutated)
          for (const auto &[src, dst] : replacement_rules)
            SEQUANT_ASSERT(!all_indices_before.contains(dst));
      }
    }

    if (Logger::instance().wick_reduce) {
      sequant::wprintf("\n  result = ", expr->to_latex(), "\n");
    }
  } while (pass_mutated);  // keep reducing until stop changing

  return true;
}

}  // namespace detail

template <Statistics S>
void WickTheorem<S>::extract_indices(const Expr &expr) const {
  input_index_counts_ = get_used_indices_with_counts(expr);
}

template <Statistics S>
void WickTheorem<S>::extract_indices() const {
  if (input_index_counts_) return;
  if (input_) return extract_indices(*input_);
  SEQUANT_ASSERT(expr_input_);
  // an expression input: its first Product summand if a Sum (every summand of
  // an expanded Sum has the same external indices), else the expression itself
  ExprPtr input = expr_input_;
  if (input->is<Sum>()) {
    const auto it = ranges::find_if(
        *input, [](const ExprPtr &summand) { return summand->is<Product>(); });
    if (it == ranges::end(*input))
      throw Exception(
          "WickTheorem::extract_indices: the expression input is a Sum without "
          "a Product summand, its indices cannot be counted");
    input = *it;
  }
  bool expanded = true;
  input->visit([&expanded](const ExprPtr &subexpr) {
    if (subexpr->is<Sum>()) expanded = false;
  });
  if (!expanded)
    throw Exception(
        "WickTheorem::extract_indices: the input must be expanded (contains a "
        "Sum as a subexpression)");
  extract_indices(*input);
}

template <Statistics S>
container::set<Index> WickTheorem<S>::external_indices() const {
  const auto &copts = get_default_context().canonicalization_options();
  if (copts && copts->named_indices) return *copts->named_indices;
  SEQUANT_ASSERT(input_index_counts_);
  auto result = *input_index_counts_ | ranges::views::filter([](const auto &v) {
    return v.second.nonproto() <= 1;
  }) | ranges::views::transform([](const auto &v) { return v.first; }) |
                ranges::to<container::set<Index>>;
  // an external index depends on its protoindices, which are then external
  // too, also where one occurs in more than one slot
  container::set<Index> proto_indices;
  for (const Index &idx : result)
    proto_indices.insert(idx.proto_indices().begin(),
                         idx.proto_indices().end());
  result.insert(proto_indices.begin(), proto_indices.end());
  return result;
}

template <Statistics S>
container::set<Index> WickTheorem<S>::noncovariant_indices(
    const container::set<Index> &external_indices) const {
  SEQUANT_ASSERT(input_index_counts_);
  return *input_index_counts_ |
         ranges::views::filter([&external_indices](const auto &v) {
           return (v.first.has_proto_indices() || v.second.proto != 0 ||
                   v.second.nonproto() != 2) &&
                  !external_indices.contains(v.first);
         }) |
         ranges::views::transform([](const auto &v) { return v.first; }) |
         ranges::to<container::set<Index>>;
}

template <Statistics S>
typename WickTheorem<S>::TopologicalPartitions WickTheorem<S>::analyze_topology(
    const Product &product,
    const container::set<Index> *declared_external_indices) {
  NormalOperatorSequence<S> nopseq;
  for (const auto &factor : product)
    if (factor->template is<NormalOperator<S>>())
      nopseq.push_back(factor->template as<NormalOperator<S>>());
  TopologicalPartitions result;

  if (Logger::instance().wick_topology)
    std::wcout << "WickTheorem<S>::compute: input to topology computation = "
               << io::latex::to_string(product) << std::endl;

  // construct graph representation of the tensor product
  using TN = TensorNetwork;
  // index-free factors (e.g. Variable) are not tensors and cannot affect the
  // graph
  TN tn(product.factors() | ranges::views::filter([](const ExprPtr &factor) {
          return factor->is<AbstractTensor>();
        }) |
        ranges::to<container::svector<ExprPtr>>);
  // the declared external indices are the named indices of the graph (a
  // declared one that appears twice is not a dummy); without a declaration
  // the network deduces them
  TN::NamedIndexSet declared_external;
  if (declared_external_indices)
    declared_external.insert(declared_external_indices->begin(),
                             declared_external_indices->end());
  auto g = tn.create_graph({.named_indices = declared_external_indices
                                                 ? &declared_external
                                                 : nullptr,
                            .distinct_named_indices = true});
  const auto &graph = g.bliss_graph;
  const auto &vlabels = g.vertex_labels;
  const auto &vcolors = g.vertex_colors;
  const auto &vtypes = g.vertex_types;
  const auto n = vtypes.size();
  SEQUANT_ASSERT(vcolors.size() == n);
  SEQUANT_ASSERT(vlabels.size() == n);
  const auto &tn_edges = tn.edges();
  const auto &tn_tensors = tn.tensors();
  auto idx_vertex_to_edge_ptr = [&](const auto idx_vertex) -> const TN::Edge * {
    SEQUANT_ASSERT(idx_vertex < n);
    const auto edge_idx = g.vertex_to_index_idx(idx_vertex);
    if (edge_idx < tn_edges.size())
      return &tn_edges[edge_idx];
    else  // indices without matching edges are pure protoindices
      return nullptr;
  };

  if (Logger::instance().wick_topology) {
    std::basic_ostringstream<wchar_t> oss;
    graph->write_dot(oss, {.labels = vlabels});
    std::wcout << "WickTheorem<S>::compute: colored graph produced from TN = "
               << std::endl
               << oss.str() << std::endl;
  }

  // identify vertex indices of NormalOperator objects and Indices
  // 1. list of vertex indices corresponding to NormalOperator objects
  //    on the TN graph and their ordinals in NormalOperatorSequence
  //    N.B. for NormalOperators the vertex indices coincide with
  //    the ordinals
  container::map<size_t, size_t> nop_vidx_ord;
  // 2. list of vertex indices corresponding to Index objects on the TN
  //    graph that appear in NormalOperatorsSequence and
  //    their ordinals therein
  //    N.B. for Index objects the vertex indices do NOT coincide with
  //         the ordinals
  container::map<size_t, size_t> index_vidx_ord;
  {
    const auto &nop_labels = NormalOperator<S>::labels();
    const auto nop_labels_begin = begin(nop_labels);
    const auto nop_labels_end = end(nop_labels);

    using opseq_view_type = flattened_rangenest<NormalOperatorSequence<S>>;
    auto opseq_view = opseq_view_type(&nopseq);
    const auto opseq_view_begin = ranges::begin(opseq_view);
    const auto opseq_view_end = ranges::end(opseq_view);

    // NormalOperators are not reordered by canonicalization, hence the
    // ordinal can be computed by counting
    std::size_t nop_ord = 0;
    for (size_t v = 0; v != n; ++v) {
      if (vtypes[v] == VertexType::TensorCore &&
          (std::find(nop_labels_begin, nop_labels_end, vlabels[v]) !=
           nop_labels_end)) {
        [[maybe_unused]] auto insertion_result =
            nop_vidx_ord.emplace(v, nop_ord++);
        SEQUANT_ASSERT(insertion_result.second);
      }
      if (vtypes[v] == VertexType::Index && !nopseq.empty()) {
        auto *edge_ptr = idx_vertex_to_edge_ptr(v);
        if (edge_ptr) {  // do not consider pure protoindices
          auto &idx = edge_ptr->idx();
          auto idx_it_in_opseq = ranges::find_if(
              opseq_view, [&idx](const auto &v) { return v.index() == idx; });
          if (idx_it_in_opseq != opseq_view_end) {
            const auto ord =
                ranges::distance(opseq_view_begin, idx_it_in_opseq);
            [[maybe_unused]] auto insertion_result =
                index_vidx_ord.emplace(v, ord);
            SEQUANT_ASSERT(insertion_result.second);
          }
        }
      }
    }
  }

  // compute and save graph automorphism generators
  std::vector<std::vector<unsigned int>> aut_generators;
  {
    bliss::Stats stats;
    graph->set_splitting_heuristic(bliss::Graph::shs_fsm);

    auto save_aut = [&aut_generators](const unsigned int n,
                                      const unsigned int *aut) {
      aut_generators.emplace_back(aut, aut + n);
    };

    graph->find_automorphisms(stats, &bliss::aut_hook<decltype(save_aut)>,
                              &save_aut);

    if (Logger::instance().wick_topology) {
      std::basic_ostringstream<wchar_t> oss2;
      bliss::print_auts(aut_generators, oss2, vlabels);
      std::wcout << "WickTheorem<S>::compute: colored graph "
                    "automorphism generators = \n"
                 << oss2.str() << std::endl;
    }
  }

  // the product is zero if it has an automorphism of phase -1. Declared
  // external indices are not permuted (Graph::automorphism_phase also fixes the
  // network's own external indices), even if contracted.
  {
    if (ranges::any_of(aut_generators, [&](const auto &aut) {
          return g.automorphism_phase(aut.data(), &declared_external) == -1;
        })) {
      result.zero = true;
      return result;
    }
  }

  // Use automorphisms to determine groups of topologically equivalent
  // NormalOperator and Op objects.
  // @param vertices maps vertex indices of the objects to their
  //        ordinals in the sequence of such objects within
  //        the NormalOperatorSequence
  // @param nontrivial_partitions_only if true, only partitions with
  // more than one element, are reported, else even trivial
  // partitions with a single partition will be reported
  // @param vertex_pair_exclude a callable that accepts 2 vertex
  // indices and returns true if the automorphism of this pair
  // of indices is to be ignored; this is used to disregard
  // automorphisms of Index objects unless connected to same bra/ket
  // of an (anti)symmetric NormalOperator.
  // @return the \c {vertex_to_partition_idx,npartitions} pair in
  // which \c vertex_to_partition_idx maps vertex indices that are
  // part of nontrivial partitions to their (1-based) partition indices
  auto compute_partitions = [&aut_generators](
                                const container::map<size_t, size_t> &vertices,
                                bool nontrivial_partitions_only,
                                auto &&vertex_pair_exclude) {
    container::map<size_t, size_t> vertex_to_partition_idx;
    int next_partition_idx = -1;

    // using each automorphism generator
    for (auto &&aut : aut_generators) {
      // skip automorphism generators that do not involve vertices
      // in `vertices` list
      bool aut_contains_other_vertices = true;
      for (auto &&[v, ord] : vertices) {
        (void)ord;
        const auto v_is_in_aut = v != aut[v];
        if (v_is_in_aut) {
          aut_contains_other_vertices = false;
          break;
        }
      }
      if (aut_contains_other_vertices) continue;

      // update partitions
      for (auto &&[v1, ord1] : vertices) {
        const auto v2 = aut[v1];
        if (v2 != v1 &&
            !vertex_pair_exclude(v1, v2)) {  // if the automorphism maps this
                                             // vertex to another ... they both
                                             // must be in the same partition
          SEQUANT_ASSERT(vertices.find(v2) != vertices.end());
          auto v1_partition_it = vertex_to_partition_idx.find(v1);
          auto v2_partition_it = vertex_to_partition_idx.find(v2);
          const bool v1_has_partition =
              v1_partition_it != vertex_to_partition_idx.end();
          const bool v2_has_partition =
              v2_partition_it != vertex_to_partition_idx.end();
          if (v1_has_partition &&
              v2_has_partition) {  // both are in partitions? make sure
                                   // they are in the same partition.
                                   // N.B. this may leave gaps in
                                   // partition indices ... no biggie
            const auto v1_part_idx = v1_partition_it->second;
            const auto v2_part_idx = v2_partition_it->second;
            if (v1_part_idx !=
                v2_part_idx) {  // if they have different partition
                                // indices, change the larger of the two
                                // indices to match the lower
              const auto target_part_idx = std::min(v1_part_idx, v2_part_idx);
              for (auto &v : vertex_to_partition_idx) {
                if (v.second == v1_part_idx || v.second == v2_part_idx)
                  v.second = target_part_idx;
              }
            }
          } else if (v1_has_partition) {  // only v1 is in a partition?
                                          // place v2 in it
            const auto v1_part_idx = v1_partition_it->second;
            vertex_to_partition_idx.emplace(v2, v1_part_idx);
          } else if (v2_has_partition) {  // only v2 is in a partition?
                                          // place v1 in it
            const auto v2_part_idx = v2_partition_it->second;
            vertex_to_partition_idx.emplace(v1, v2_part_idx);
          } else {  // neither is in a partition? place both in the next
                    // available partition
            const size_t target_part_idx = ++next_partition_idx;
            vertex_to_partition_idx.emplace(v1, target_part_idx);
            vertex_to_partition_idx.emplace(v2, target_part_idx);
          }
        }
      }
    }
    if (!nontrivial_partitions_only) {
      ranges::for_each(vertices, [&](const auto &vidx_ord) {
        auto &&[vidx, ord] = vidx_ord;
        if (vertex_to_partition_idx.find(vidx) ==
            vertex_to_partition_idx.end()) {
          vertex_to_partition_idx.emplace(vidx, ++next_partition_idx);
        }
      });
    }
    const auto npartitions = next_partition_idx + 1;
    return std::make_tuple(vertex_to_partition_idx, npartitions);
  };

  // compute NormalOperator->partition map, convert to partition lists
  // (if any), and register via set_nop_partitions to be used in full
  // contractions
  auto do_not_skip_elements = [](size_t, size_t) { return false; };
  auto [nop_vidx2pidx, nop_npartitions] =
      compute_partitions(nop_vidx_ord, /* nontrivial_partitions_only = */ true,
                         do_not_skip_elements);

  // converts vertex ordinal to partition key map into a sequence of
  // partitions, each composed of the corresponding ordinals of the
  // vertices in the vertex_list sequence
  // @param vidx2pidx a map from vertex index (in TN) to its
  //        (1-based) partition index
  // @param npartitions the total number of partitions
  // @param vidx_ord ordered sequence of vertex indices, object
  // with vertex index `vidx` will be mapped to ordinal
  // `vidx_ord[vidx]`
  // @return sequence of partitions, sorted by the smallest ordinal
  auto extract_partitions = [](const auto &vidx2pidx, const auto npartitions,
                               const auto &vidx_ord) {
    container::svector<container::svector<size_t>> partitions;

    SEQUANT_ASSERT(npartitions > -1);
    const size_t max_pidx = npartitions;
    partitions.reserve(max_pidx);

    // iterate over all partition indices ... note that there may be
    // gaps so count the actual partitions
    size_t partition_cnt = 0;
    for (size_t p = 0; p <= max_pidx; ++p) {
      bool p_found = false;
      for (const auto &[vidx, pidx] : vidx2pidx) {
        if (pidx == p) {
          // !!remember to map the vertex index into the operator
          // index!!
          SEQUANT_ASSERT(vidx_ord.find(vidx) != vidx_ord.end());
          const auto ordinal = vidx_ord.find(vidx)->second;
          if (p_found == false) {  // first time this is found
            partitions.emplace_back(
                container::svector<size_t>{static_cast<size_t>(ordinal)});
          } else
            partitions[partition_cnt].emplace_back(ordinal);
          p_found = true;
        }
      }
      if (p_found) ++partition_cnt;
    }

    // sort each partition
    for (auto &partition : partitions) {
      ranges::sort(partition);
    }

    // sort partitions in the order of increasing first element
    ranges::sort(partitions, [](const auto &p1, const auto &p2) {
      return p1.front() < p2.front();
    });

    return partitions;
  };

  if (!nop_vidx2pidx.empty()) {
    container::svector<container::svector<size_t>> nop_partitions;

    nop_partitions =
        extract_partitions(nop_vidx2pidx, nop_npartitions, nop_vidx_ord);

    if (Logger::instance().wick_topology) {
      std::wcout << "WickTheorem<S>::compute: topological nop partitions:{\n";
      ranges::for_each(nop_partitions, [](auto &&part) {
        std::wcout << "{";
        ranges::for_each(part, [](auto &&p) { std::wcout << p << " "; });
        std::wcout << "}";
      });
      std::wcout << "}" << std::endl;
    }

    result.nop_partitions = std::move(nop_partitions);
  }

  // compute Index->partition map, and convert to partition lists (if
  // any), and check that use_topology_ is compatible with index
  // partitions
  // Index partitions are constructed to *only* include Index
  // objects attached to the bra/ket of any NormalOperator! hence
  // need to use filter in computing partitions
  auto exclude_index_vertex_pair = [&tn_tensors, &idx_vertex_to_edge_ptr, &g,
                                    &vcolors, &graph, n](size_t v1, size_t v2) {
    const auto *edge1_ptr = idx_vertex_to_edge_ptr(v1);
    const auto *edge2_ptr = idx_vertex_to_edge_ptr(v2);
    if (!edge1_ptr || !edge2_ptr) return true;
    const auto &edge1 = *edge1_ptr;
    const auto &edge2 = *edge2_ptr;
    auto connected_to_bra_or_ket_of_same_symmetric_nop =
        [&tn_tensors](const auto &edge1, const auto &edge2) -> bool {
      const auto nt1 = edge1.vertex_count();
      SEQUANT_ASSERT(nt1 <= 2);
      const auto nt2 = edge2.vertex_count();
      SEQUANT_ASSERT(nt2 <= 2);
      for (auto i1 = 0; i1 != nt1; ++i1) {
        const auto tensor1_ord = edge1.vertex(i1).getTerminalIndex();
        for (auto i2 = 0; i2 != nt2; ++i2) {
          const auto tensor2_ord = edge2.vertex(i2).getTerminalIndex();

          // do not skip if connected to same ...
          if (tensor1_ord == tensor2_ord) {
            auto tensor_ord = tensor1_ord;
            const std::shared_ptr<AbstractTensor> &tensor_ptr =
                tn_tensors.at(tensor_ord);

            // ... (anti)symmetric ...
            if (tensor_ptr->_symmetry() != Symmetry::Nonsymm) {
              const auto tensor1_slot_type = edge1.vertex(i1).getOrigin();
              const auto tensor2_slot_type = edge2.vertex(i2).getOrigin();

              // ... bra/ket of ...
              if (tensor1_slot_type == tensor2_slot_type) {
                // ... NormalOperator!
                if (std::dynamic_pointer_cast<NormalOperator<S>>(tensor_ptr)) {
                  return true;
                }
              }
            }
          }
        }
      }
      return false;
    };
    if (!connected_to_bra_or_ket_of_same_symmetric_nop(edge1, edge2))
      return true;

    // the pruning permutes the ops of a partition independently of anything
    // else, so swapping the two ops alone must be a symmetry: each index must
    // belong to that op only, and swapping the two index vertices together
    // with the slots they occupy on each tensor, every other vertex fixed,
    // must be an automorphism
    auto nnop_slots = [&tn_tensors](const auto &edge) {
      std::size_t count = 0;
      for (auto i = 0; i != edge.vertex_count(); ++i)
        if (std::dynamic_pointer_cast<NormalOperator<S>>(
                tn_tensors.at(edge.vertex(i).getTerminalIndex())))
          ++count;
      return count;
    };
    if (nnop_slots(edge1) != 1 || nnop_slots(edge2) != 1) return true;
    std::vector<unsigned int> swap(n);
    std::iota(swap.begin(), swap.end(), 0u);
    auto transpose = [&swap](unsigned int a, unsigned int b) {
      swap[a] = b;
      swap[b] = a;
    };
    transpose(v1, v2);
    const auto &slots2 = graph->get_edges(v2);
    for (const auto slot1 : graph->get_edges(v1)) {
      const auto tensor = g.vertex_to_tensor_idx(slot1);
      const auto slot2 = ranges::find_if(slots2, [&](const auto slot) {
        return g.vertex_to_tensor_idx(slot) == tensor;
      });
      if (slot2 == ranges::end(slots2)) return true;
      if (*slot2 != slot1) transpose(slot1, *slot2);
    }
    for (std::size_t v = 0; v != n; ++v)
      if (vcolors[v] != vcolors[swap[v]]) return true;
    return !graph->is_automorphism(swap);
  };

  // index_vidx2pidx maps vertex index (see
  // index_vidx_ord) to partition index
  container::map<size_t, size_t> index_vidx2pidx;
  int index_npartitions = -1;
  std::tie(index_vidx2pidx, index_npartitions) = compute_partitions(
      index_vidx_ord, /* nontrivial_partitions_only = */ false,
      /* this is to ensure that each index partition only involves
         indices attached to bra or to ket of same
         symmetric/antisymmetric nop.*/
      exclude_index_vertex_pair);

  if (!index_vidx2pidx.empty()) {
    container::svector<container::svector<size_t>> index_partitions;

    index_partitions =
        extract_partitions(index_vidx2pidx, index_npartitions, index_vidx_ord);

    if (Logger::instance().wick_topology) {
      std::wcout << "WickTheorem<S>::compute: topological index "
                    "partitions:{\n";
      ranges::for_each(index_vidx2pidx,
                       [&idx_vertex_to_edge_ptr](auto &&vidx_pidx) {
                         auto &&[vidx, pidx] = vidx_pidx;
                         auto *edge_ptr = idx_vertex_to_edge_ptr(vidx);
                         // skip pure proto indices
                         if (edge_ptr) {
                           auto &idx = edge_ptr->idx();
                           std::wcout << "Index " << idx.full_label()
                                      << " -> partition " << pidx << "\n";
                         }
                       });
      std::wcout << "}" << std::endl;
    }

    result.op_partitions = std::move(index_partitions);

    // TODO determine partitions of braket index pairs to be able to
    // exploit topology for spin-free WT note that right now indices
    // attached to bra/ket of spin-free normal operators are excluded
    // from index partitions above
  }
  return result;
}

template <Statistics S>
ExprPtr WickTheorem<S>::compute(const bool count_only,
                                const bool skip_input_canonicalization) {
  // the canonicalization options are read from the context at several points
  // of this call
  const auto contexts_in_effect = pin_default_contexts();

  // the terms must agree on the bases of the indices that they share (see
  // pin_symmetrizer_bases())
  auto with_shared_bases = [](ExprPtr result) {
    pin_symmetrizer_bases(result);
    return result;
  };

  if (get_default_context(S).vacuum() == Vacuum::MultiProduct) {
    if (count_only)
      throw Exception(
          "WickTheorem<S>::compute: count_only is not supported under a "
          "MultiProduct vacuum");
    if (get_default_context(S).spbasis() == SPBasis::Spinfree)
      throw Exception(
          "WickTheorem<S>::compute: spin-free operators are not supported "
          "under a MultiProduct vacuum");
    if constexpr (S == Statistics::FermiDirac) {
      return with_shared_bases(detail::extended_wick<S>(
          expr_input_ ? expr_input_ : ExprPtr(input_),
          {.full_contractions = full_contractions_,
           .max_cumulant_rank = max_cumulant_rank_,
           .eta_as_delta_minus_gamma = eta_as_delta_minus_gamma_,
           .use_topology = use_topology_,
           .nop_connections =
               nop_pairs(nop_connections_, nop_connections_input_),
           .nop_avoided_connections = nop_pairs(
               nop_avoided_connections_, nop_avoided_connections_input_)},
          *this));
    } else {
      throw Exception(
          "WickTheorem<S>::compute: bosons are not supported under a "
          "MultiProduct vacuum");
    }
  }
  return with_shared_bases(
      compute_contractions(count_only, skip_input_canonicalization));
}

template <Statistics S>
ExprPtr WickTheorem<S>::compute_contractions(
    const bool count_only, const bool skip_input_canonicalization) {
  // canonicalization of the operators produced by WickTheorem would undo
  // what NormalOperator<S>::normalize did, so the returned object scopes a
  // context in which they are not canonicalized; it installs nothing if the
  // current context already does that, as in the per-summand WickTheorems,
  // whose parallel workers see the scope of the top-level one
  auto disable_nop_canonicalization = []() {
    const auto nop_labels = NormalOperator<S>::labels();
    SEQUANT_ASSERT(nop_labels.size() == 2);
    // the canonicalizers are looked up in the context for arbitrary statistics
    const auto current_ctx = get_default_context_snapshot();
    if (ranges::all_of(nop_labels, [&current_ctx](const auto &label) {
          return std::dynamic_pointer_cast<NullTensorCanonicalizer>(
                     current_ctx.nondefault_tensor_canonicalizer_ptr(label)) !=
                 nullptr;
        }))
      return detail::ImplicitContextResetter<
          container::map<Statistics, Context>>{};
    // the shared instance, so that the scopes of successive calls have the
    // same canonicalization configuration, hence the same Context::version()
    return set_scoped_modified_default_context([&nop_labels](Context &ctx) {
      for (const auto &label : nop_labels)
        ctx.set_tensor_canonicalizer(label,
                                     NullTensorCanonicalizer::instance());
    });
  };

  // have an Expr as input? Apply recursively ...
  if (expr_input_) {
    /// expand, then apply recursively to products
    if (Logger::instance().wick_harness)
      std::wcout << "WickTheorem<S>::compute: input (before expand) = "
                 << to_latex_align(expr_input_) << std::endl;
    expand(expr_input_);
    if (Logger::instance().wick_harness)
      std::wcout << "WickTheorem<S>::compute: input (after expand) = "
                 << to_latex_align(expr_input_) << std::endl;
    // if sum, canonicalize and apply to each summand ...
    if (expr_input_->is<Sum>()) {
      if (!skip_input_canonicalization) {
        // initial full canonicalization; it replaces a Sum of at most one
        // summand by that summand, or by 0 if every summand canonicalized to
        // zero
        canonicalize(expr_input_);
        if (expr_input_->is<Constant>()) return expr_input_;
        if (!expr_input_->is<Sum>())
          expr_input_ = ex<Sum>(ExprPtrList{expr_input_});
      }

      // NOW disable canonicalization of normal operators
      // N.B. even if skipped initial input canonicalization need to disable
      // subsequent nop canonicalization
      const auto nop_canonicalization_disabled = disable_nop_canonicalization();

      // parallelize over summands
      HashingAccumulator result_acc;
      std::mutex result_mtx;  // serializes updates of result
      auto summands = expr_input_->as<Sum>().summands();

      if (Logger::instance().wick_harness)
        std::wcout << "WickTheorem<S>::compute: input (after canonicalize) has "
                   << summands.size()
                   << " terms = " << to_latex_align(expr_input_) << std::endl;

      auto wick_task = [&result_acc, &result_mtx, this,
                        &count_only](const ExprPtr &input) {
        WickTheorem wt(input->clone(), *this);
        auto task_result = wt.compute_contractions(
            count_only, /* definitely skip input canonicalization */ true);
        stats() += wt.stats();
        if (task_result) {
          std::scoped_lock<std::mutex> lock(result_mtx);
          result_acc.append(task_result);
        }
      };
      sequant::for_each(summands, wick_task);

      // if the sum is empty return zero
      // if the sum has 1 summand, return it directly
      return result_acc.make_expr();
    }
    // ... else if a product, find NormalOperatorSequence, if any, and compute
    // ...
    else if (expr_input_->is<Product>()) {
      if (!skip_input_canonicalization) {  // canonicalize, unless told to skip
        // canonicalization replaces a Product of one factor with a unit
        // scalar by that factor
        canonicalize(expr_input_);
        if (!expr_input_->is<Product>())
          expr_input_ = ex<Product>(1, ExprPtrList{expr_input_});
      }
      // NOW disable canonicalization of normal operators
      // N.B. even if skipped initial input canonicalization need to disable
      // subsequent nop canonicalization
      const auto nop_canonicalization_disabled = disable_nop_canonicalization();

      // the input was expanded and may have been canonicalized, so counts
      // taken by an earlier reduce() describe an input that is gone; counted
      // from the product, since input_ holds the operator sequence that an
      // earlier compute() split off from it
      extract_indices(*expr_input_);

      // split off NormalOperators into input_
      auto first_nop_it = ranges::find_if(
          *expr_input_,
          [](const ExprPtr &expr) { return expr->is<NormalOperator<S>>(); });
      // if have ops, split into nop sequence and cnumber "prefactor"
      if (first_nop_it != ranges::end(*expr_input_)) {
        // extract into prefactor and op sequence
        ExprPtr prefactor =
            ex<CProduct>(expr_input_->as<Product>().scalar(), ExprPtrList{});
        auto nopseq = std::make_shared<NormalOperatorSequence<S>>();
        for (const auto &factor : *expr_input_) {
          if (factor->template is<NormalOperator<S>>()) {
            nopseq->push_back(factor->template as<NormalOperator<S>>());
          } else {
            SEQUANT_ASSERT(factor->is_cnumber());
            prefactor.as<Product>() *= *factor;
          }
        }
        init_input(nopseq);

        // compute and record/analyze topological NormalOperator and Index
        // partitions
        if (use_topology_) {
          const auto external = external_indices();
          const auto partitions =
              analyze_topology(expr_input_->as<Product>(), &external);
          // pruning by its topology would not preserve that the input is
          // zero by symmetry
          if (partitions.zero) return ex<Constant>(0);
          if (!partitions.nop_partitions.empty())
            this->set_nop_partitions(partitions.nop_partitions);
          if (!partitions.op_partitions.empty())
            this->set_op_partitions(partitions.op_partitions);
        }

        if (!input_->empty()) {
          if (Logger::instance().wick_contract) {
            std::wcout
                << "WickTheorem<S>::compute: input to compute_nopseq = {\n";
            for (auto &&nop : input_)
              std::wcout << io::latex::to_string(nop) << "\n";
            std::wcout << "}" << std::endl;
          }

          prefactor_ = prefactor;
          auto result = compute_nopseq(count_only);
          prefactor_.reset();

          if (result) {  // simplify if obtained nonzero ...
            // rapid_simplify(result);
            // canonicalize(result);
            rapid_simplify(
                result);  // rapid_simplify again since canonization may produce
                          // new opportunities (e.g. terms cancel, etc.)
          } else
            result = ex<Constant>(0);
          return result;
        }
      } else {  // product does not include ops
        return expr_input_;
      }
    }  // expr_input_->is<Product>()
    // ... else if NormalOperatorSequence already, compute ...
    else if (expr_input_->is<NormalOperatorSequence<S>>()) {
      SEQUANT_ABORT(
          "expr_input_ should no longer be nonnull if constructed with an "
          "expression that's a NormalOperatorSequence<S>");
    } else  // ... else do nothing
      return expr_input_;
  } else {
    // given a NormalOperatorSequence instead of an expression
    auto result = compute_nopseq(count_only);
    if (result) {  // simplify if obtained nonzero ...
      this->reduce(result);
      // N.B. DO NOT CANONICALIZE to preserve index pairings if doing partial
      // contraction
      rapid_simplify(result);
    } else
      result = ex<Constant>(0);
    return result;
  }
  SEQUANT_UNREACHABLE;
}

template <Statistics S>
void WickTheorem<S>::reduce(ExprPtr &expr) const {
  // see compute()
  const auto contexts_in_effect = pin_default_contexts();

  extract_indices();
  const auto external = external_indices();
  reduce(expr, external, noncovariant_indices(external),
         get_default_context_snapshot(S));
}

template <Statistics S>
void WickTheorem<S>::reduce(ExprPtr &expr,
                            const container::set<Index> &external,
                            const container::set<Index> &noncovariant,
                            const Context &ctx) const {
  if (Logger::instance().wick_reduce) {
    std::wcout << "WickTheorem<S>::reduce: input = "
               << to_latex_align(expr, 20, 1) << std::endl;
  }

  // there are 2 possibilities: expr is a single Product, or it's a Sum of
  // Products
  if (expr.is<Product>()) {
    auto expr_cast = std::static_pointer_cast<Product>(expr);
    if (detail::reduce_wick_impl<S>(expr_cast, external, noncovariant, ctx)) {
      expr = expr_cast;
    } else {
      expr = std::make_shared<Constant>(0);
    }
  } else if (expr.is<Sum>()) {
    for (auto &&subexpr : *expr) {
      SEQUANT_ASSERT(subexpr->is<Product>());
      auto subexpr_cast = std::static_pointer_cast<Product>(subexpr);
      if (detail::reduce_wick_impl<S>(subexpr_cast, external, noncovariant,
                                      ctx))
        subexpr = subexpr_cast;
      else
        subexpr = std::make_shared<Constant>(0);
    }
  }

  if (Logger::instance().wick_reduce) {
    sequant::wprintf(
        "WickTheorem<S>::reduce: result = ", to_latex_align(expr, 20, 1), "\n");
  }
}
template <Statistics S>
WickTheorem<S>::~WickTheorem() {}

}  // namespace sequant

#endif  // SEQUANT_WICK_IMPL_HPP
