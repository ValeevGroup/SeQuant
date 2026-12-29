#include <SeQuant/core/optimize/fusion/sum_pool.hpp>

#include <SeQuant/core/utility/macros.hpp>

#include <algorithm>
#include <utility>

// The canonical form of a sum: its open indices that are not external are
// ordered as in one of the summands that are least in an order not depending on
// their names; of these candidate orders the one is taken which gives the least
// list of canonicalized summands.

namespace sequant::opt::fusion {

namespace {

/// @returns @p kinds of @p idx, with the side that the @p summands fix: a
/// tensor that is not bra-ket symmetric has it in its bra or in its ket,
/// whereas the side on a symmetric one says nothing
std::uint8_t on_fixed_side(const std::vector<Term> &summands, const Index &idx,
                           std::uint8_t kinds) {
  if (!(kinds & (Bra | Ket))) return kinds;
  for (const Term &term : summands)
    for (const ExprPtr &expr : term.root->tensors) {
      const auto &tensor = expr->as<Tensor>();
      if (tensor.braket_symmetry() == BraKetSymmetry::Symm) continue;
      std::uint8_t side = 0;
      if (std::ranges::find(tensor.bra(), idx) != tensor.bra().end())
        side |= Bra;
      if (std::ranges::find(tensor.ket(), idx) != tensor.ket().end())
        side |= Ket;
      if (side) return static_cast<std::uint8_t>((kinds & ~(Bra | Ket)) | side);
    }
  return kinds;
}

/// @returns the scalar factors of @p term, as one string
std::wstring scalars_key(const Term &term) {
  std::vector<std::wstring> scalars;
  for (const ExprPtr &scalar : term.scalars)
    scalars.push_back(scalar->to_latex());
  std::ranges::sort(scalars);
  std::wstring key;
  for (const std::wstring &scalar : scalars) key += scalar + L" ";
  return key;
}

}  // namespace

SumPool::SumPool(IndexColors externals) : externals_(std::move(externals)) {}

const SumPool::Entry *SumPool::find(const Tensor &tensor) const {
  auto it = entries_.find(tensor.label());
  return it == entries_.end() ? nullptr : &it->second;
}

std::optional<SumPool::Reference> SumPool::intern(
    std::vector<Term> summands, const container::svector<Index> &open) {
  const std::size_t n_external = externals_.size();

  // summands that cancel must have no say in how the sum is laid out. Only
  // ones of the same tensors can, which spares canonicalizing all the others
  {
    using Like = std::pair<std::size_t, std::wstring>;
    std::map<std::wstring, std::vector<std::size_t>> same_tensors;
    for (std::size_t i = 0; i < summands.size(); ++i) {
      std::vector<std::wstring> labels;
      for (const ExprPtr &t : summands[i].root->tensors)
        labels.emplace_back(t->as<Tensor>().label());
      std::ranges::sort(labels);
      std::wstring key = scalars_key(summands[i]);
      for (const std::wstring &label : labels) key += label + L" ";
      same_tensors[std::move(key)].push_back(i);
    }

    // every open index has its own color here, as X(p,q) - X(q,p) is not zero
    IndexColors distinct = externals_;
    for (const Index &idx : open)
      distinct.try_emplace(idx, distinct.size() + 1);
    std::vector<char> cancels(summands.size(), false);
    for (const auto &[_, members] : same_tensors) {
      if (members.size() < 2) continue;
      std::map<Like, std::vector<std::size_t>> equal;
      std::map<Like, Constant::scalar_type> totals;
      for (const std::size_t i : members) {
        const Term &term = summands[i];
        const Value value = values_.value(*term.root, *term.root, distinct);
        const Like like{value.id, scalars_key(term)};
        equal[like].push_back(i);
        totals.try_emplace(like, 0).first->second +=
            term.coefficient * static_cast<int>(value.phase);
      }
      for (const auto &[like, total] : totals)
        if (total == Constant::scalar_type{0})
          for (const std::size_t i : equal.at(like)) cancels[i] = true;
    }

    std::vector<Term> remaining;
    for (std::size_t i = 0; i < summands.size(); ++i)
      if (!cancels[i]) remaining.push_back(std::move(summands[i]));
    if (remaining.empty()) return std::nullopt;
    summands = std::move(remaining);
  }

  IndexColors colors = externals_;
  for (const Index &idx : open) colors.try_emplace(idx, n_external + 1);

  // the candidate orders of the open indices that are not external
  std::vector<container::svector<Index>> orders;
  {
    std::optional<std::size_t> least;
    for (const Term &term : summands) {
      const Value value = values_.value(*term.root, *term.root, colors);
      if (least && value.id > *least) continue;
      if (!least || value.id < *least) orders.clear();
      least = value.id;
      container::svector<Index> order;
      for (const Index &idx : value.slots)
        if (!externals_.contains(idx)) order.push_back(idx);
      if (std::ranges::find(orders, order) == orders.end())
        orders.push_back(std::move(order));
    }
  }
  SEQUANT_ASSERT(!orders.empty());

  struct Form {
    std::vector<Summand> list;
    std::vector<Term> summands;
    Constant::scalar_type leading{0};
    container::svector<Index> order;
    container::svector<std::uint8_t> kinds;
  };
  std::optional<Form> best;
  for (const container::svector<Index> &order : orders) {
    for (std::size_t k = 0; k < order.size(); ++k)
      colors[order[k]] = n_external + 1 + k;

    // equal summands add up
    std::map<std::pair<std::size_t, std::wstring>,
             std::pair<Constant::scalar_type, const Term *>>
        merged;
    std::map<std::size_t, container::svector<std::pair<Index, std::uint8_t>>>
        kinds_of;
    std::map<const Term *, std::int8_t> phases;
    for (const Term &term : summands) {
      const Value value = values_.value(*term.root, *term.root, colors);
      auto [it, inserted] = merged.try_emplace({value.id, scalars_key(term)},
                                               Constant::scalar_type{0}, &term);
      it->second.first += term.coefficient * static_cast<int>(value.phase);
      if (inserted) phases.emplace(&term, value.phase);
      for (std::size_t i = 0; i < value.slots.size(); ++i)
        kinds_of[value.id].emplace_back(value.slots[i], value.kinds[i]);
    }
    std::erase_if(merged, [](const auto &entry) {
      return entry.second.first == Constant::scalar_type{0};
    });
    if (merged.empty()) return std::nullopt;

    Form form;
    form.leading = merged.begin()->second.first;
    form.order = order;
    for (const auto &[key, value] : merged) {
      const auto &[coefficient, term] = value;
      const Constant::scalar_type ratio = coefficient / form.leading;
      form.list.emplace_back(key.first, key.second, ratio.real(), ratio.imag());
      Term kept = *term;
      kept.coefficient = coefficient * static_cast<int>(phases.at(term));
      form.summands.push_back(std::move(kept));
    }
    // the slots of the placeholder pair with the factor as the summands do
    for (const Index &idx : order) {
      std::uint8_t kind = 0;
      for (const auto &[slot, k] : kinds_of.begin()->second)
        if (slot == idx) kind = k;
      form.kinds.push_back(on_fixed_side(form.summands, idx, kind));
    }
    for (const Index &idx : open) {
      if (!externals_.contains(idx)) continue;
      std::uint8_t kind = 0;
      for (const auto &[slot, k] : kinds_of.begin()->second)
        if (slot == idx) kind = k;
      form.order.push_back(idx);
      form.kinds.push_back(on_fixed_side(form.summands, idx, kind));
    }
    if (!best || form.list < best->list) best = std::move(form);
  }

  const auto [it, inserted] = ids_.try_emplace(best->list, ids_.size());
  // '@' keeps the label apart from those of the input
  const std::wstring label = L"@__fusion_" + std::to_wstring(it->second);

  // the externals come in the order of their colors
  std::vector<std::pair<std::size_t, std::size_t>> trailing;
  const std::size_t n_contracted = orders.front().size();
  for (std::size_t i = n_contracted; i < best->order.size(); ++i)
    trailing.emplace_back(externals_.at(best->order[i]), i);
  std::ranges::sort(trailing);
  container::svector<Index> slots(best->order.begin(),
                                  best->order.begin() + n_contracted);
  container::svector<std::uint8_t> kinds(best->kinds.begin(),
                                         best->kinds.begin() + n_contracted);
  for (const auto &[color, i] : trailing) {
    slots.push_back(best->order[i]);
    kinds.push_back(best->kinds[i]);
  }
  container::svector<Index> bra_slots, ket_slots, aux_slots;
  container::svector<std::pair<int, std::size_t>> place;
  for (std::size_t i = 0; i < slots.size(); ++i) {
    auto &group = kinds[i] & Bra   ? bra_slots
                  : kinds[i] & Ket ? ket_slots
                                   : aux_slots;
    place.emplace_back(kinds[i] & Bra   ? 0
                       : kinds[i] & Ket ? 1
                                        : 2,
                       group.size());
    group.push_back(slots[i]);
  }
  container::svector<std::size_t> positions;
  for (const auto &[group, i] : place) {
    positions.push_back(i + (group > 0 ? bra_slots.size() : 0) +
                        (group > 1 ? ket_slots.size() : 0));
  }

  if (inserted) {
    entries_.emplace(label, Entry{.summands = std::move(best->summands),
                                  .slots = slots,
                                  .positions = positions,
                                  .leading = best->leading});
  }
  return Reference{
      .placeholder = ex<Tensor>(
          label, bra(bra_slots), ket(ket_slots), aux(aux_slots),
          Symmetry::Nonsymm, BraKetSymmetry::Nonsymm, ColumnSymmetry::Nonsymm),
      .scale = best->leading / entries_.at(label).leading};
}

}  // namespace sequant::opt::fusion
