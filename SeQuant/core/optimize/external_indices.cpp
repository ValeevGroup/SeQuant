#include <SeQuant/core/expr.hpp>
#include <SeQuant/core/optimize/external_indices.hpp>
#include <SeQuant/core/utility/indices.hpp>

#include <algorithm>

namespace sequant::opt {

IndexSet head_indices(ResultExpr const& result) {
  IndexSet atoms;
  carried_atoms(atoms, result.indices());
  return atoms;
}

IndexSet used_atoms(Expr const& expr) {
  return get_used_indices<IndexSet>(expr);
}

IndexSet exposed_atoms(ExprPtr const& expr) {
  const auto groups = get_unique_indices(expr);
  IndexSet atoms;
  carried_atoms(atoms, groups.bra);
  carried_atoms(atoms, groups.ket);
  carried_atoms(atoms, groups.aux);
  return atoms;
}

ExprPtr placeholder_tensor(std::wstring label, ExprPtr const& factor,
                           IndexSet const& rest, IndexSet const* externals) {
  auto groups = get_unique_indices(factor);
  if (externals) {
    // atoms that are open but not carried by the slots found so far
    IndexSet carried;
    carried_atoms(carried, groups.bra);
    carried_atoms(carried, groups.ket);
    carried_atoms(carried, groups.aux);
    for (const Index& k : open_atoms(used_atoms(*factor), rest, *externals))
      if (!carried.contains(k)) groups.aux.push_back(k);
  }
  return ex<Tensor>(std::move(label), bra(groups.bra), ket(groups.ket),
                    aux(groups.aux));
}

}  // namespace sequant::opt
